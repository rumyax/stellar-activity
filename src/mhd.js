import { ideal } from './eos.js';
import { alphas, chis, losses, tops } from './thread.js';
import { k as boltzmann } from './constants.js';
import { shellHeating } from './shell-lines.js';
import { grouped, parts, shell } from './shell.js';
import { bend, drain, foot, footing, halfway, reaching, sinks } from './transition.js';

// The MHD core (stage 5), the reference in JS: ideal MHD on a Cartesian grid in 1, 2 or 3 dimensions, in units with p_B = B²/2,
// an axis cut into equal cells or into cells of given `widths` (smoothly stretched: the reconstruction goes from cell to cell). A
// direction with a single cell has no fluxes, and the field along it lives at cell centers; in the others the field lives on the
// faces. Finite volumes: primitive variables reconstructed by quartics under the limiter of Suresh & Huynh (1997) (`limiter`
// 'mp5'), HLLD fluxes (Miyoshi & Kusano 2005), the face field kept divergence-free to round-off by constrained transport with the
// upwinded edge EMFs of Gardiner & Stone (2005), which carry its energy too, SSP-RK3 in four stages; or, to compare with, by lines
// under the limiter 'mc' or 'vanLeer' and SSP-RK2. The equation of state is plugged in (eos.js). Boundaries per axis: periodic,
// outflow, wall (closed and perfectly conducting, the field along it), or hydrostatic (closed, with the atmosphere continued in
// balance under gravity). Gravity uniform, or falling as 1/(1 + x/`fall`)² with the height x along it, with the pressure
// reconstructed about the local hydrostatic balance along it so that a stratified atmosphere stays at rest to round-off. The
// internal energy is what the total leaves, but where the field or the flow holds many times more it follows an equation of its
// own, outside shocks and thin current sheets (`share`). A potential field that does not change, that of the sunspots under a
// corona, may be split off as `background` (Tanaka 1994): it presses and pulls on nothing by itself, and as the core then holds
// and moves only what is added to it, its steep slopes make no false forces. `friction` = { rate, until } slows the flow by
// e^(−rate dt) up to that time, its energy taken away and none of what the grid smears off the field given to the gas: to let a
// state settle into balance. Optically thin radiation (the losses of Klimchuk, Patsourakos & Cargill 2008, n_e n_H Λ(T) of fully
// ionized hydrogen with or without helium) and heating in physical units (units.js), implicitly in each cell after the step, the
// temperature kept above a floor. Spitzer conduction along the field with its flux saturated (Cowie & McKee 1977), the transverse
// gradients limited as Sharma & Hammett (2007) do so that heat never flows from cold to hot, advanced by RKL1 super steps (Meyer,
// Balsara & Aslam 2014), two to a step, of at most a given number of stages, the step kept within what they can carry. Ohmic
// resistivity η after the step: E = ηJ on the edges (J = ∇×B from the faces) moving the face field by Stokes and the energy by the
// resistive Poynting flux ηJ × B, so the field stays divergence-free and the magnetic energy it loses becomes heat.
//
// With `sphere`: [r₀, θ₀, φ₀], where the box begins, the three axes are the radius, the colatitude and the longitude (stage 6; shell.js has the
// measures of the cells): a piece of a shell or the whole, over its poles (`pole` at an end of the colatitude), in a frame that turns at
// `rotation` about the axis. Along the radius it stands or ends on a `foot`, `linetied`, on a `reservoir`: { rho(r), p(r) } that feeds a wind,
// with `outflow`, `open`, `hydrostatic`, or `held` as it was set; gravity is given at r₀ and falls as 1/r². Around a pole the cells go in groups as wide
// as `narrow` of their height or wider. What heats it may follow the lines of the field (`radiation.heating.lines`; shell-lines.js)
//
// Arrays hold the grid with three ghost cells (the lines: two) on each side of an active direction, indexed c = i + sy j + sz k
// with one spare layer in each direction for the high faces; a face array at c holds the face on the low side of cell c, an edge
// array at c (an edge along e) the edge at the low corner of cell c in the two other directions

// the two limiters of the lines, and the least of numbers of one sign (zero if the signs differ)
const mc = (a, b) => a * b > 0 ? Math.sign(a) * Math.min(2 * Math.abs(a), 2 * Math.abs(b), 0.5 * Math.abs(a + b)) : 0;
const vanLeer = (a, b) => a * b > 0 ? 2 * a * b / (a + b) : 0;
const minmod = (a, b, c, d) => Math.max(0, Math.min(a, b, c, d)) + Math.min(0, Math.max(a, b, c, d));

// of a jump between two neighbors, from those on either side of it, what alternates from cell to cell: none unless all three in a row turn
// their sign, and then the least of them
export const teeth = (before, here, after) => before * here < 0 && here * after < 0 ? Math.sign(here) * Math.min(Math.abs(before), Math.abs(here), Math.abs(after)) : 0;

// how far the value on a face of a cell lies from the mean of the cell, from the differences to that mean of the cells two and one
// behind it (A, B) and one and two ahead, beyond the face (D, E): what the quartic over the five gives, to the fifth order,
// (2A − 13B + 27D − 3E)/60, unless that leaves the range that keeps a monotonic profile monotonic, between the cell and the least
// of D and −`bound` B, and then within bounds that take in the curvature, so that a smooth extremum is not cut off (MP5, Suresh &
// Huynh 1997). Their bounds weigh the second differences of neighboring cells against each other by a factor of 4, which hands the
// noise of the neighbors on more than five times as strong: a sheet two cells thick began to flutter by itself, at 10⁻³. With 2
// nothing grows. A profile carried over ν of a cell in a stage stays monotonic if ν (1 + bound) ≤ 1; Suresh & Huynh take 4
export const quartic = (A, B, D, E, bound = 4) => {
    const v = (2 * A - 13 * B + 27 * D - 3 * E) / 60, back = -bound * B;
    if (B * D < 0 && v * (v - (Math.abs(D) < Math.abs(back) ? D : back)) <= 0) return v;
    const before = A - 2 * B, here = B + D, after = E - 2 * D; // the second differences behind, in and ahead of the cell
    const flat = 0.5 * (D - minmod(2 * here - after, 2 * after - here, here, after)), steep = 4 / 3 * minmod(2 * here - before, 2 * before - here, here, before) - 0.5 * B;
    return Math.min(Math.max(v, Math.min(0, D, flat), Math.min(0, back, steep)), Math.max(0, D, flat), Math.max(0, back, steep));
};

// the ends that a field is tied to
const tied = kind => kind === 'linetied' || kind === 'foot' || kind === 'reservoir';

export const mhd = ({ cells, extent = [], widths = [], eos = ideal(), boundary = ['periodic', 'periodic', 'periodic'], limiter = 'mp5', courant = limiter === 'mp5' ? 0.7 : 0.4, floor = { rho: 1e-10, p: 1e-12 }, gravity = [0, 0, 0], fall = 0, radiation = null, conduction = null, resistivity = 0, open = null, start = 0, share = 0.125, background = null, friction = null, passive = false, sphere = null, rotation = 0, reservoir = null, narrow = 0.35 }) => {
    const n = [cells[0], cells[1] ?? 1, cells[2] ?? 1], L = [0, 1, 2].map(d => widths[d] ? widths[d].reduce((a, b) => a + b, 0) : extent[d] ?? 1);
    const fifth = limiter === 'mp5', reach = fifth ? 3 : 2; // the cells on either side of a face that its states are made from
    if (n.some((v, d) => v > 1 && v < ([].concat(boundary[d]).some(tied) ? 3 : reach))) throw new Error(`an axis needs ${reach} cells or more (three with a tied end), or a single one`);
    const active = n.map(v => v > 1), g = active.map(a => a ? reach : 0), N = n.map((v, d) => v + 2 * g[d]);
    const h = n.map((v, d) => widths[d] ? Math.min(...widths[d]) : L[d] / v); // the width of a cell, on a stretched axis of its narrowest
    const s = [1, N[0] + 1, (N[0] + 1) * (N[1] + 1)], size = s[2] * (N[2] + 1);
    const at = (i, j, k) => i + s[1] * j + s[2] * k;
    const field = () => new Float64Array(size), triple = () => [field(), field(), field()];
    const working = passive ? () => new Float64Array(0) : field, workings = () => [working(), working(), working()]; // a passive core only sets up and measures what the GPU computes: no arrays for steps

    const rho = field(), mom = triple(), en = field(), B = triple(); // B on faces in active directions, at centers in the others
    // `background`: { field: (x, y, z) → [bx, by, bz], a field without currents in the box and in its ghosts, wgsl: the same as
    // `fn background(x: vec3<f32>) -> vec3<f32>` }, or { faces: [B_x, B_y, B_z] on the low faces of the cells, arrays as the core's own }
    // of a field that no formula gives (potential.js). With it B is the rest of the field and the energy holds B²/2 of that rest
    // alone
    const part = [0, 1, 2].map(d => active[d] ? field() : B[d]); // the field of the state at cell centers
    const cb = background ? triple() : part; // the whole field at cell centers
    const vel = triple(), pr = field();
    const rho0 = working(), mom0 = workings(), en0 = working(), B0 = workings();
    const F = [0, 1, 2].map(d => active[d] ? { rho: working(), m: workings(), en: working(), b: workings(), v: working(), e: working() } : null); // and the velocity at the face, the internal energy per mass that crosses it
    const own = working(), own0 = working(); // the internal energy by its own equation, after a stage and at the start of the step
    const E = workings(), Ec = workings(); // EMFs on the edges along each direction, and −v × B at cell centers
    let time = start; // (code units)

    // the grid along each axis, by the index of a cell with its ghosts: its width, its low end and its middle, the way to its
    // middle from that of the cell below (`gap`) and from there to that of the cell above (`straddle`). The ghosts of a periodic
    // axis repeat its cells, those of others are as wide as the last cell
    const periodicAxis = boundary.map(b => (Array.isArray(b) ? b[0] : b) === 'periodic'), begin = sphere ?? [0, 0, 0];
    const poles = [0, 1].map(e => !!sphere && active[1] && (Array.isArray(boundary[1]) ? boundary[1][e] : boundary[1]) === 'pole'); // (the cells beyond a pole are those on its other side)
    const wide = [0, 1, 2].map(d => Float64Array.from({ length: N[d] + 1 }, (_, i) => {
        const q = i - g[d];
        return widths[d] ? widths[d][periodicAxis[d] ? (q + n[d]) % n[d] : d === 1 && poles[0] && q < 0 ? -1 - q : d === 1 && poles[1] && q >= n[1] ? 2 * n[1] - 1 - q : Math.min(Math.max(q, 0), n[d] - 1)] : h[d];
    }));
    const lows = [0, 1, 2].map(d => {
        const x = Float64Array.from({ length: N[d] + 1 }, (_, i) => begin[d] + (i - g[d]) * h[d]);
        if (widths[d]) { x[g[d]] = begin[d]; for (let i = g[d]; i < N[d]; i++) x[i + 1] = x[i] + wide[d][i]; for (let i = g[d]; i > 0; i--) x[i - 1] = x[i] - wide[d][i - 1]; }
        return x;
    });
    const place = (d, i, o) => widths[d] ? lows[d][i] + o * wide[d][i] : begin[d] + (i - g[d] + o) * h[d]; // the point a share o of the way across a cell
    const middle = [0, 1, 2].map(d => Float64Array.from({ length: N[d] + 1 }, (_, i) => place(d, i, 0.5)));
    const gap = wide.map(w => w.map((v, i) => 0.5 * ((i ? w[i - 1] : v) + v)));
    const ball = sphere && shell({ n, N, wide, lows, middle, active, poles }); // the measures of a shell (shell.js)
    const group = grouped({ n, g, N, wide, ball: ball && active[2] && periodicAxis[2] && (poles[0] || poles[1]) ? ball : null, narrow }), rings = []; // and the rows around its poles whose cells go in groups along the longitude
    for (let j = g[1]; j < g[1] + n[1]; j++) if (group[j] > 1) rings.push(j);
    const weight = [0, 1, 2].map(d => Float64Array.from({ length: N[d] + 1 }, (_, i) => { // gravity in each cell, the ghosts' that of the last one
        const at = Math.min(Math.max(i, g[d]), g[d] + n[d] - 1);
        if (ball && d === 0) return gravity[0] * begin[0] ** 2 / (ball.low[at] * ball.high[at]); // (given at the foot of the shell; the mean of 1/r² over a cell is 1/r₋r₊)
        return gravity[d] && fall ? gravity[d] / (1 + middle[d][at] / fall) ** 2 : gravity[d];
    }));
    const pull = ball ? [weight[0].map((w, i) => ball.net(0, w * wide[0][i], 0, i, g[1], g[2], 0.5 * w * wide[0][i])), weight[1], weight[2]] : weight; // as it acts on a cell: in a shell so that it holds against the pressure on its two unequal faces to round-off
    // and its work, by what passes the two faces of the cell and not by the momentum in it, so that it is the change of the potential energy to
    // round-off. (Cold gas that lies on the foot of a corona many of its scale heights high cannot be at rest in the middle of the cell. By that
    // momentum it was given as much energy out of nothing as a quarter of all the heat of a star)
    const depth = ball && gravity[0] ? r => gravity[0] * begin[0] ** 2 / r : null, climbs = depth && [ball.low, ball.high].map(ends => ends.map((r, i) => depth(r) - depth(ball.arm[i])));
    const straddle = wide.map(w => w.map((v, i) => 0.5 * (i ? w[i - 1] : v) + v + 0.5 * (w[i + 1] ?? v)));

    // loops over index ranges [lo, hi) per axis; of a cell's indices (i, j, k) the one along d
    const each = ([i0, i1], [j0, j1], [k0, k1], f) => { for (let k = k0; k < k1; k++) for (let j = j0; j < j1; j++) for (let i = i0; i < i1; i++) f(at(i, j, k), i, j, k); };
    const pick = (d, i, j, k) => d === 0 ? i : d === 1 ? j : k;
    const within = j => ball && active[1] ? j < g[1] ? 2 * g[1] - 1 - j : j >= g[1] + n[1] ? 2 * (g[1] + n[1]) - 1 - j : j : j; // the row that one beyond a pole stands for
    const rowOf = c => [c % s[1], Math.floor(c / s[1]) % (N[1] + 1), Math.floor(c / s[2])];
    // the field of a component q at the middle of a cell from its two faces (in a shell along r by their radii, shell.js), and lengths: of
    // a cell along d, from its middle to that of the cell below, and between the middles of its two neighbors
    const centered = ball ? (a, q, c) => q === 0 ? ball.inner[c % s[1]] * a[c] + ball.outer[c % s[1]] * a[c + 1] : 0.5 * (a[c] + a[c + s[q]]) : (a, q, c) => 0.5 * (a[c] + a[c + s[q]]);
    const size1 = ball ? (d, i, j, k) => wide[d][pick(d, i, j, k)] * ball.scale(d, i, j) : (d, i, j, k) => wide[d][pick(d, i, j, k)];
    const gap1 = ball ? (d, i, j, k) => gap[d][pick(d, i, j, k)] * ball.scale(d, i, j) : (d, i, j, k) => gap[d][pick(d, i, j, k)];
    const straddle1 = ball ? (d, i, j, k) => straddle[d][pick(d, i, j, k)] * ball.scale(d, i, j) * (d === 2 && ball.sin[j] < 0 ? -1 : 1) : // (beyond a pole φ grows against φ̂, where the meridian is taken to go on)
        (d, i, j, k) => straddle[d][pick(d, i, j, k)];

    // the background at the cell centers and, all its components, at the centers of the faces normal to each direction
    const steady = background && { center: triple(), face: [0, 1, 2].map(d => active[d] && !passive ? triple() : null) };
    if (background?.field) each([0, N[0] + 1], [0, N[1] + 1], [0, N[2] + 1], (c, i, j, k) => {
        const at = o => background.field(place(0, i, o[0]), place(1, j, o[1]), place(2, k, o[2]));
        at([0.5, 0.5, 0.5]).forEach((v, q) => { steady.center[q][c] = v; });
        for (let d = 0; d < 3; d++) if (steady.face[d]) at([0, 1, 2].map(q => q === d ? 0 : 0.5)).forEach((v, q) => { steady.face[d][q][c] = v; });
    });
    const all = [0, 1, 2].map(d => [0, N[d]]), inner = [0, 1, 2].map(d => [g[d], g[d] + n[d]]);
    const widened = (by, except) => [0, 1, 2].map(d => d === except ? inner[d] : [inner[d][0] - (active[d] ? by : 0), inner[d][1] + (active[d] ? by : 0)]);

    // of an array over the cells that is no part of the state, its images beyond periodic ends
    const images = a => {
        for (let d = 0; d < 3; d++) if (active[d] && periodicAxis[d]) each(...[0, 1, 2].map(e => e === d ? [0, 1] : [0, N[e]]), base => {
            for (let q = 0; q < g[d]; q++) { a[base + q * s[d]] = a[base + (q + n[d]) * s[d]]; a[base + (g[d] + n[d] + q) * s[d]] = a[base + (g[d] + q) * s[d]]; }
        });
    };

    // ghost cells and faces, axis by axis over the whole extent of the others (so corners are filled too): periodic copies, outflow
    // (the nearest active cell, the outermost face), or a wall (the mirror image of the cells inside, the normal velocity and the
    // normal field reversed: a closed, perfectly conducting wall that the field lies along). Three kinds continue the atmosphere
    // through the ghosts in hydrostatic balance, the field, but for that of a tied wall, as outflow does: `hydrostatic`, a closed
    // wall the plasma slips along; `linetied`, a closed wall the plasma sticks to and the field is tied to (a photosphere: no
    // velocity and no tangential E on it, so the field through it never changes), the field along it carried on beyond it
    // (`beyond`); `open`, the velocity carried out as outflow does (the top of a corona), and with open.straight the field leaves
    // it at right angles (Ruan et al. 2020): its part along the end, in the plane of the grid, is turned over in the ghosts, so
    // that its pressure falls off toward the end and drives plasmoids out
    // A boundary is one kind for both ends of its axis, or [low, high] (periodic only on both)
    const stratified = kind => kind === 'hydrostatic' || (tied(kind) && kind !== 'reservoir') || kind === 'open';
    const conducting = kind => kind === 'wall' || tied(kind); // no tangential E on it
    const ends = boundary.map(b => Array.isArray(b) ? b : [b, b]);
    // A fourth kind of them, `foot`, is the top of the transition region under a corona whose cells are too wide to hold that region and
    // a chromosphere (transition.js). The field is tied to it, and across the field it is as closed as `linetied`; along the field the
    // corona conducts its heat into it, T₁ = 0.3 MK there, and the plasma goes up or down through it as the balance of that heat and of
    // what the region radiates has it (`rise`, `pour`). It takes the place of TRAC
    const feet = active.map((a, d) => [0, 1].map(e => a && ends[d][e] === 'foot')), rooted = feet.some(f => f[0] || f[1]);
    if (rooted && !(conduction && radiation)) throw new Error('a corona stands on a `foot` by its conduction and its losses');
    if (ball && active[2] && (poles[0] || poles[1]) && (widths[2] || Math.abs(L[2] - 2 * Math.PI) > 1e-9)) throw new Error('over a pole the cells are equally wide all around it');
    if (ball && !ends[0].every(kind => tied(kind) || ['held', 'outflow', 'open', 'hydrostatic'].includes(kind))) throw new Error(`a shell knows no end along the radius like ${ends[0].join(' and ')}`);
    if (rotation && ends[0].includes('open')) throw new Error('an `open` end would spin the gas beyond it up in a turning frame: `outflow` keeps its angular momentum');
    if (ball && active[1] && !ends[1].every((kind, e) => kind === 'wall' || (kind === 'pole' && poles[e]))) throw new Error('a shell ends at a pole or at a wall in colatitude');
    if (rooted && conduction.trac) throw new Error('a `foot` takes the place of TRAC');
    if (rooted && !eos.gamma) throw new Error('a `foot` knows the ideal gas alone');
    const region = rooted && { ...foot(conduction.units, conduction.coefficient, eos.gamma), upright: !!conduction.upright };
    const stands = (d, i) => (feet[d][0] && i === g[d]) || (feet[d][1] && i === g[d] + n[d] - 1); // whether the i-th cell along d stands on one
    const fed = ends.map(pair => pair.includes('reservoir') && pair.map(kind => kind === 'reservoir')), nears = (d, i) => stands(d, i) || (fed[d] && ((fed[d][0] && i === g[d]) || (fed[d][1] && i === g[d] + n[d] - 1))); // or on a reservoir, whose temperature as well is that of the wall
    // beyond a tied wall the field along it goes on by its slope between the last two cells, none where it turns there and at most
    // twice that of the two before (`lean`), and so does the pressure where it departs from the hydrostatic balance (`balance`):
    // the q-th cell beyond, `last` the cell at the wall and `sd` the way out. With copies of the last cell the limiter saw no slope
    // and made that cell flat; three quarters of the tension of the field was missing there, plasma ran through the field along the wall, and
    // the lines of a flux rope slipped at its feet at about a hundredth of the Alfvén speed: a rope that should stand sank
    const lean = (one, two) => one * two > 0 ? Math.sign(one) * Math.min(Math.abs(one), 2 * Math.abs(two)) : 0;
    const beyond = (a, last, sd, q) => a[last] + q * lean(a[last] - a[last - sd], a[last - sd] - a[last - 2 * sd]);
    const fill = () => {
        for (let d = 0; d < 3; d++) {
            if (!active[d]) continue;
            if (ball && d === 0) { radial(); continue; }
            if (d === 1 && (poles[0] || poles[1])) { polar(); continue; }
            const [low, high] = ends[d], periodic = low === 'periodic', sd = s[d], gd = g[d], nd = n[d], f = B[d];
            const ranges = [0, 1, 2].map(e => e === d ? [0, 1] : [0, N[e] + 1]);
            const arrays = [rho, ...mom, en, ...[0, 1, 2].filter(e => e !== d).map(e => B[e])];
            each(ranges[0], ranges[1], ranges[2], base => {
                for (let q = 0; q < gd; q++) {
                    const lo = base + q * sd, hi = base + (gd + nd + q) * sd, top = base + (gd + nd + 1 + q) * sd;
                    // the low end, then the high end: periodic copies, a mirror for a wall, the nearest cell and face otherwise
                    const lo0 = periodic ? lo + nd * sd : low === 'wall' ? base + (2 * gd - 1 - q) * sd : base + gd * sd;
                    for (const a of arrays) a[lo] = a[lo0];
                    if (low === 'wall') { mom[d][lo] = -mom[d][lo0]; f[lo] = -f[base + (2 * gd - q) * sd]; }
                    else f[lo] = periodic ? f[lo + nd * sd] : f[base + gd * sd];
                    if (low === 'outflow') en[lo] += 0.5 * (f[base + gd * sd] ** 2 - (0.5 * (f[lo0] + f[lo0 + sd])) ** 2); // the pressure copied, not the total energy: the normal field of the ghosts is the outer face's
                    const hi0 = periodic ? hi - nd * sd : high === 'wall' ? base + (gd + nd - 1 - q) * sd : base + (gd + nd - 1) * sd;
                    for (const a of arrays) a[hi] = a[hi0];
                    if (high === 'wall') { mom[d][hi] = -mom[d][hi0]; f[top] = -f[base + (gd + nd - 1 - q) * sd]; }
                    else f[top] = periodic ? f[top - nd * sd] : f[base + (gd + nd) * sd];
                    if (high === 'outflow') en[hi] += 0.5 * (f[base + (gd + nd) * sd] ** 2 - (0.5 * (f[hi0] + f[hi0 + sd])) ** 2);
                    // the field leaves an open end `straight`: its part along the end, in the plane of the grid, turned over beyond it
                    if (open?.straight) for (let e = 0; e < 3; e++) if (e !== d && active[e]) { if (low === 'open') B[e][lo] = -B[e][base + (2 * gd - 1 - q) * sd]; if (high === 'open') B[e][hi] = -B[e][base + (gd + nd - 1 - q) * sd]; }
                }
                for (const side of [-1, 1]) if (tied(ends[d][side < 0 ? 0 : 1])) for (let e = 0; e < 3; e++) if (e !== d) {
                    const last = base + (side < 0 ? gd : gd + nd - 1) * sd;
                    for (let q = 1; q <= gd; q++) B[e][last + side * q * sd] = beyond(B[e], last, side * sd, q);
                }
                if (stratified(low)) balance(base, d, -1);
                if (stratified(high)) balance(base, d, 1);
            });
        }
    };

    // the ghosts of a shell along the radius: first the field in all of them, its normal part carrying the same flux through wider and
    // wider faces, that along the sphere going on by its slope at a tied end and falling off as 1/r beyond an open one; then the gas, at the
    // kinds that continue the atmosphere as `balance` has it; beyond an `outflow` with ρ falling as 1/r² at the same velocity, as in a wind
    // far out, that along φ by the angular momentum that the gas keeps, the temperature falling on as between the last two cells, so that heat
    // is conducted out, and nothing coming in; and below a `reservoir`, which feeds a wind without a corona under it, ρ and p as they are given by
    // the radius, the flow along the field going on into it, one that falls back with the same flux of mass: what is so dense hardly gives way
    const keeps = ball && ends[0].includes('held') ? new Float64Array(size) : null; // the heat of the cells beyond a `held` end
    const radial = () => {
        const columns = [[0, 1], [0, N[1] + 1], [0, N[2] + 1]], g0 = g[0];
        for (const side of [-1, 1]) {
            const kind = ends[0][side < 0 ? 0 : 1], last = side < 0 ? g0 : g0 + n[0] - 1, wall = side < 0 ? g0 : g0 + n[0];
            if (kind === 'held') { // as they were set, but for the field on the end itself, which moves: what heat they have stays theirs
                if (poles[0] || poles[1]) axial();
                each([0, 1], [0, N[1]], [0, N[2]], base => { for (let q = 1; q <= g0; q++) { const c = base + last + side * q; if (!(keeps[c] > 0)) continue; let twice = (mom[0][c] ** 2 + mom[1][c] ** 2 + mom[2][c] ** 2) / rho[c]; for (let e = 0; e < 3; e++) twice += (active[e] ? centered(B[e], e, c) : B[e][c]) ** 2; en[c] = keeps[c] + 0.5 * twice; } });
                continue;
            }
            each(...columns, base => {
                for (let q = 1; q <= g0; q++) {
                    B[0][base + wall + side * q] = B[0][base + wall] * (ball.low[wall] / ball.low[wall + side * q]) ** 2;
                    for (const e of [1, 2]) B[e][base + last + side * q] = tied(kind) ? beyond(B[e], base + last, side, q) : B[e][base + last] * ball.arm[last] / ball.arm[last + side * q];
                }
            });
            if (poles[0] || poles[1]) axial(); // (for the energies below, which hold the field as it will be)
            each([0, 1], [0, N[1]], [0, N[2]], (base, _, j) => {
                if (stratified(kind)) { balance(base, 0, side); return; }
                const from = base + last, pressure = c => { let bb = 0; for (let e = 0; e < 3; e++) bb += (active[e] ? centered(B[e], e, c) : B[e][c]) ** 2; return Math.max(eos.pressure(rho[c], en[c] - 0.5 * (mom[0][c] ** 2 + mom[1][c] ** 2 + mom[2][c] ** 2) / rho[c] - 0.5 * bb), floor.p); };
                const p0 = pressure(from), steep = kind === 'outflow' ? Math.min(4 / 3, Math.max(0, Math.log(eos.temperature(rho[from - side], pressure(from - side)) / eos.temperature(rho[from], p0)) / Math.log(ball.arm[last] / ball.arm[last - side]))) : 0;
                for (let q = 1; q <= g0; q++) {
                    const ghost = from + side * q, fall = (ball.arm[last] / ball.arm[last + side * q]) ** 2, r = middle[0][last + side * q], given = kind === 'reservoir';
                    const mirror = given ? from - side * (q - 1) : from, p = given ? reservoir.p(r) : p0 * fall ** (1 + steep / 2), v = [0, 1, 2].map(e => mom[e][mirror] / rho[mirror]), fieldAt = c => [0, 1, 2].map(e => active[e] ? centered(B[e], e, c) : B[e][c]), b = fieldAt(ghost);
                    rho[ghost] = given ? reservoir.rho(r) : Math.max(rho[from] * fall, floor.rho);
                    if (given) { const whole = fieldAt(mirror).map((v, e) => v + (background ? steady.center[e][mirror] : 0)), b2 = whole[0] ** 2 + whole[1] ** 2 + whole[2] ** 2, along = b2 > 0 ? (v[0] * whole[0] + v[1] * whole[1] + v[2] * whole[2]) / b2 : 0, back = side * (b2 > 0 ? along * whole[0] : v[0]) > 0 ? Math.min(1, rho[mirror] / rho[ghost]) : 1; for (let e = 0; e < 3; e++) v[e] = (1 + back) * along * whole[e] - v[e]; if (!b2) v[0] *= -back; }
                    else { v[0] = side * Math.max(0, side * v[0]); v[2] = (v[2] + rotation * ball.arm[last] * ball.sine[j]) * ball.arm[last] / ball.arm[last + side * q] - rotation * ball.arm[last + side * q] * ball.sine[j]; }
                    for (let e = 0; e < 3; e++) mom[e][ghost] = rho[ghost] * v[e];
                    en[ghost] = eos.energy(rho[ghost], p) + 0.5 * rho[ghost] * (v[0] ** 2 + v[1] ** 2 + v[2] ** 2) + 0.5 * (b[0] ** 2 + b[1] ** 2 + b[2] ** 2);
                }
            });
        }
    };

    // and along the colatitude: beyond a pole are the cells on its other side, half a turn away in longitude, where θ̂ and φ̂ point the other
    // way; on the pole itself, a face without an area through which nothing passes, B_θ is the mean of its values on the two sides (`axial`).
    // A cone that is a `wall` mirrors, as along the other axes
    const opposite = k => active[2] ? g[2] + ((k - g[2] + n[2] / 2) % n[2] + n[2]) % n[2] : k;
    const axial = () => each([0, N[0] + 1], [0, 1], [0, N[2] + 1], (base, i, j, k) => {
        const over = at(i, 0, opposite(k));
        if (poles[0]) B[1][base + g[1] * s[1]] = 0.5 * (B[1][base + (g[1] + 1) * s[1]] - B[1][over + (g[1] + 1) * s[1]]);
        if (poles[1]) B[1][base + (g[1] + n[1]) * s[1]] = 0.5 * (B[1][base + (g[1] + n[1] - 1) * s[1]] - B[1][over + (g[1] + n[1] - 1) * s[1]]);
    });
    const polar = () => {
        axial();
        each([0, N[0] + 1], [0, 1], [0, N[2] + 1], (base, i, j, k) => {
            for (const e of [0, 1]) {
                const from = poles[e] ? at(i, 0, opposite(k)) : base, first = e ? g[1] + n[1] : g[1], way = e ? 1 : -1; // the face at this end
                for (let q = 1; q <= g[1]; q++) {
                    const ghost = base + (e ? first + q - 1 : first - q) * s[1], image = from + (e ? first - q : first + q - 1) * s[1];
                    for (const a of [rho, mom[0], en, B[0]]) a[ghost] = a[image];
                    mom[1][ghost] = -mom[1][image];
                    mom[2][ghost] = poles[e] ? -mom[2][image] : mom[2][image]; B[2][ghost] = poles[e] ? -B[2][image] : B[2][image];
                    B[1][base + (first + way * q) * s[1]] = -B[1][from + (first - way * q) * s[1]];
                }
            }
        });
    };

    // the low (side −1) or high (+1) end of axis d of the column at `base`, the atmosphere continued through the ghosts in the
    // trapezoidal hydrostatic balance at the temperature (p/ρ) of the last active cell; the velocity of the mirror cell with its
    // normal part reversed (hydrostatic) or all of it (linetied; at a foot all but the part along the field), or that of the last cell (open)
    const balance = (base, d, side) => {
        const sd = s[d], gd = g[d], nd = n[d], edge = base + (side < 0 ? gd : gd + nd - 1) * sd, kind = ends[d][side < 0 ? 0 : 1];
        const bb = q => { let sum = 0; for (let e = 0; e < 3; e++) sum += (active[e] ? centered(B[e], e, q) : B[e][q]) ** 2; return sum; };
        const kinetic = q => 0.5 * (mom[0][q] ** 2 + mom[1][q] ** 2 + mom[2][q] ** 2) / rho[q];
        const p0 = Math.max(eos.pressure(rho[edge], en[edge] - kinetic(edge) - 0.5 * bb(edge)), floor.p), theta = p0 / Math.max(rho[edge], floor.rho), w = wide[d][side < 0 ? gd : gd + nd - 1], half = side * weight[d][side < 0 ? gd : gd + nd - 1] * w / 2;
        // (with the floors: a stage may have left the cell without heat, and 0/0 is no number)
        // the field of the q-th ghost: its normal faces are copies of the wall's, the rest copies of the last cell's, at a tied wall
        // carried on from there, or at a `straight` open end the image of the q-th cell from it (worked out anew: the ghosts of the next
        // column, whose faces this one shares, may not be filled yet)
        const along = (e, c, q) => { const v = c => tied(kind) ? beyond(B[e], c, side * sd, q) : B[e][c]; return (active[e] ? 0.5 * (v(c) + v(c + s[e])) : v(c)) ** 2; };
        const ghostField = q => { if (ball) return bb(edge + side * q * sd); let sum = B[d][base + (side < 0 ? gd : gd + nd) * sd] ** 2; for (let e = 0; e < 3; e++) if (e !== d) sum += along(e, kind === 'open' && open?.straight && active[e] ? edge - side * (q - 1) * sd : edge, q); return sum; };
        // an open end hotter than open.above lets the temperature of its ghosts fall off as θ (1 − s/open.scale) (at most by half), so
        // that conduction carries heat out through it (Ruan et al. 2020 at their top); otherwise the ghosts keep the edge's
        const falls = kind === 'open' && open && theta > open.above, at = q => falls ? theta * Math.max(0.5, 1 - q * w / open.scale) : theta;
        // (a cell so cold that it would outweigh its own pressure, k ≥ 1, has no such balance; a flow that expands can cool one that
        // far within a step, so k stays below 3/4)
        const k = T => Math.max(-0.75, Math.min(0.75, half / T));
        // at a tied wall the pressure's departure from the balance goes on as the field does: where the two share in it, a field that
        // went on alone would push on the last cell
        let more = 0;
        if (tied(kind)) {
            const inward = o => edge - side * o * sd, own = o => o ? eos.pressure(rho[inward(o)], en[inward(o)] - kinetic(inward(o)) - 0.5 * bb(inward(o))) : p0, last = side < 0 ? gd : gd + nd - 1, weigh = o => rho[inward(o)] * weight[d][last - side * o] * wide[d][last - side * o];
            const off = o => own(o) - own(o + 1) - side * (weigh(o) + weigh(o + 1)) / 2; // of the o-th cell from the wall against the next one
            more = lean(off(0), off(1));
        }
        let still = p0;
        for (let q = 1; q <= gd; q++) {
            const ghost = edge + side * q * sd, mirror = kind === 'open' ? edge : edge - side * (q - 1) * sd;
            still *= (1 + k(at(q - 1))) / (1 - k(at(q)));
            const p = more ? Math.max(still + q * more, 0.1 * p0) : still;
            rho[ghost] = p / at(q);
            for (let e = 0; e < 3; e++) mom[e][ghost] = (tied(kind) || (kind === 'hydrostatic' && e === d) ? -1 : 1) * mom[e][mirror] / rho[mirror] * rho[ghost];
            if (kind === 'foot') { // but the flow along the field goes on through a foot
                const b = [0, 1, 2].map(e => (active[e] ? centered(B[e], e, mirror) : B[e][mirror]) + (background ? steady.center[e][mirror] : 0)), b2 = b[0] ** 2 + b[1] ** 2 + b[2] ** 2;
                const along = b2 > 0 ? 2 * (mom[0][mirror] * b[0] + mom[1][mirror] * b[1] + mom[2][mirror] * b[2]) / b2 / rho[mirror] * rho[ghost] : 0;
                for (let e = 0; e < 3; e++) mom[e][ghost] += along * b[e];
            }
            en[ghost] = eos.energy(rho[ghost], p) + kinetic(ghost) + 0.5 * ghostField(q);
        }
    };

    // the cell-centered field and the primitive variables everywhere, with the floors: of the density, of the pressure and, if
    // floor.alfven is given, the density that keeps the Alfvén speed below it (the momentum and the internal energy as they were)
    const primitives = () => {
        for (let d = 0; d < 3; d++) if (active[d]) { const f = B[d], c2 = part[d], sd = s[d]; if (ball && d === 0) for (let c = 0; c < size - sd; c++) c2[c] = centered(f, 0, c); else for (let c = 0; c < size - sd; c++) c2[c] = 0.5 * (f[c] + f[c + sd]); }
        if (background) for (let d = 0; d < 3; d++) { const whole = cb[d], own = part[d], fixed = steady.center[d]; for (let c = 0; c < size; c++) whole[c] = own[c] + fixed[c]; }
        for (let c = 0; c < size; c++) {
            let r = Math.max(rho[c], floor.rho);
            if (floor.alfven) r = Math.max(r, (cb[0][c] ** 2 + cb[1][c] ** 2 + cb[2][c] ** 2) / floor.alfven ** 2);
            if (r > rho[c]) { if (rho[c] > 0) en[c] -= 0.5 * (mom[0][c] ** 2 + mom[1][c] ** 2 + mom[2][c] ** 2) * (1 / rho[c] - 1 / r); rho[c] = r; }
            const vx = mom[0][c] / r, vy = mom[1][c] / r, vz = mom[2][c] / r;
            vel[0][c] = vx; vel[1][c] = vy; vel[2][c] = vz;
            const bb = part[0][c] ** 2 + part[1][c] ** 2 + part[2][c] ** 2, kinetic = 0.5 * r * (vx * vx + vy * vy + vz * vz);
            let p = eos.pressure(r, en[c] - kinetic - 0.5 * bb);
            if (p <= floor.p) { p = floor.p; en[c] = eos.energy(r, p) + kinetic + 0.5 * bb; } // (what is no number stays, to be noticed)
            pr[c] = p;
        }
    };

    // HLLD between two states along a direction, the normal field bn given; l, r: [ρ, vn, vt1, vt2, p, bt1, bt2]; out: the fluxes
    // of [ρ, mn, mt1, mt2, E, bt1, bt2]; returns the velocity at the face
    const U = new Float64Array(7), UL = new Float64Array(7), UR = new Float64Array(7), FL = new Float64Array(7), FR = new Float64Array(7);
    const conserved = (w, bn, u) => {
        u[0] = w[0]; u[1] = w[0] * w[1]; u[2] = w[0] * w[2]; u[3] = w[0] * w[3];
        u[4] = eos.energy(w[0], w[4]) + 0.5 * w[0] * (w[1] ** 2 + w[2] ** 2 + w[3] ** 2) + 0.5 * (bn * bn + w[5] ** 2 + w[6] ** 2);
        u[5] = w[5]; u[6] = w[6];
    };
    const physical = (w, u, bn, f) => {
        const pt = w[4] + 0.5 * (bn * bn + w[5] ** 2 + w[6] ** 2), vb = w[1] * bn + w[2] * w[5] + w[3] * w[6];
        f[0] = u[1]; f[1] = u[1] * w[1] + pt - bn * bn; f[2] = u[2] * w[1] - bn * w[5]; f[3] = u[3] * w[1] - bn * w[6];
        f[4] = (u[4] + pt) * w[1] - bn * vb; f[5] = w[1] * w[5] - w[2] * bn; f[6] = w[1] * w[6] - w[3] * bn;
    };
    // the fast speed from a², b_n²/ρ and b_t²/ρ: its discriminant (a² + b²)² − 4a²b_n²/ρ written as (a² − b²)² + 4a²b_t²/ρ, without
    // the cancellation that would amplify round-off to its square root where the sound and Alfvén speeds meet along the field
    const fastSpeed = (a2, n2, t2) => { const b2 = n2 + t2; return Math.sqrt(0.5 * (a2 + b2 + Math.sqrt((a2 - b2) ** 2 + 4 * a2 * t2))); };
    const fast = (w, bn) => fastSpeed(eos.sound2(w[0], w[4]), bn * bn / w[0], (w[5] ** 2 + w[6] ** 2) / w[0]);
    const hlld = (l, r, bn, out) => {
        conserved(l, bn, UL); conserved(r, bn, UR); physical(l, UL, bn, FL); physical(r, UR, bn, FR);
        const cf = Math.max(fast(l, bn), fast(r, bn)), sl = Math.min(l[1], r[1]) - cf, sr = Math.max(l[1], r[1]) + cf;
        if (sl >= 0) { out.set(FL); return l[1]; }
        if (sr <= 0) { out.set(FR); return r[1]; }
        const ptl = l[4] + 0.5 * (bn * bn + l[5] ** 2 + l[6] ** 2), ptr = r[4] + 0.5 * (bn * bn + r[5] ** 2 + r[6] ** 2);
        const dl = (sl - l[1]) * l[0], dr = (sr - r[1]) * r[0];
        const sm = (dr * r[1] - dl * l[1] - ptr + ptl) / (dr - dl), pt = (dr * ptl - dl * ptr + dl * dr * (r[1] - l[1])) / (dr - dl);
        // a contact outside the fan or a total pressure that is not positive (the wave speeds too poor an estimate, in violent flows)
        // would give star states of negative density: the HLL flux instead
        if (!(sm > sl && sm < sr && pt > 0)) {
            for (let q = 0; q < 7; q++) out[q] = (sr * FL[q] - sl * FR[q] + sl * sr * (UR[q] - UL[q])) / (sr - sl);
            return out[0] / (out[0] > 0 ? l[0] : r[0]);
        }
        // the star states on each side
        const star = (w, u, sx, out7) => {
            const rs = w[0] * (sx - w[1]) / (sx - sm), den = w[0] * (sx - w[1]) * (sx - sm) - bn * bn;
            let vt1 = w[2], vt2 = w[3], bt1 = w[5], bt2 = w[6];
            if (Math.abs(den) > 1e-12 * (w[0] * (sx - w[1]) ** 2 + bn * bn)) {
                const fv = bn * (sm - w[1]) / den, fb = (w[0] * (sx - w[1]) ** 2 - bn * bn) / den;
                vt1 = w[2] - w[5] * fv; vt2 = w[3] - w[6] * fv; bt1 = w[5] * fb; bt2 = w[6] * fb;
            }
            const vb = w[1] * bn + w[2] * w[5] + w[3] * w[6], vbs = sm * bn + vt1 * bt1 + vt2 * bt2;
            const e = ((sx - w[1]) * u[4] - (w[4] + 0.5 * (bn * bn + w[5] ** 2 + w[6] ** 2)) * w[1] + pt * sm + bn * (vb - vbs)) / (sx - sm);
            out7[0] = rs; out7[1] = rs * sm; out7[2] = rs * vt1; out7[3] = rs * vt2; out7[4] = e; out7[5] = bt1; out7[6] = bt2;
            return [vt1, vt2, bt1, bt2, vbs];
        };
        const SL = new Float64Array(7), SR = new Float64Array(7);
        const [lv1, lv2, lb1, lb2, lvb] = star(l, UL, sl, SL), [rv1, rv2, rb1, rb2, rvb] = star(r, UR, sr, SR);
        const ql = Math.sqrt(SL[0]), qr = Math.sqrt(SR[0]), sign = Math.sign(bn), ssl = sm - Math.abs(bn) / ql, ssr = sm + Math.abs(bn) / qr;
        const flux = (f, s1, u1, ux) => { for (let q = 0; q < 7; q++) out[q] = f[q] + s1 * (u1[q] - ux[q]); };
        if (sl <= 0 && ssl >= 0) { flux(FL, sl, SL, UL); return sm; }
        if (ssr <= 0 && sr >= 0) { flux(FR, sr, SR, UR); return sm; }
        // the double-star states
        const v1 = (ql * lv1 + qr * rv1 + (rb1 - lb1) * sign) / (ql + qr), v2 = (ql * lv2 + qr * rv2 + (rb2 - lb2) * sign) / (ql + qr);
        const b1 = (ql * rb1 + qr * lb1 + ql * qr * (rv1 - lv1) * sign) / (ql + qr), b2 = (ql * rb2 + qr * lb2 + ql * qr * (rv2 - lv2) * sign) / (ql + qr);
        const vbb = sm * bn + v1 * b1 + v2 * b2;
        if (ssl <= 0 && sm >= 0) {
            U[0] = SL[0]; U[1] = SL[0] * sm; U[2] = SL[0] * v1; U[3] = SL[0] * v2; U[4] = SL[4] - ql * (lvb - vbb) * sign; U[5] = b1; U[6] = b2;
            for (let q = 0; q < 7; q++) out[q] = FL[q] + ssl * U[q] - (ssl - sl) * SL[q] - sl * UL[q];
        } else {
            U[0] = SR[0]; U[1] = SR[0] * sm; U[2] = SR[0] * v1; U[3] = SR[0] * v2; U[4] = SR[4] + qr * (rvb - vbb) * sign; U[5] = b1; U[6] = b2;
            for (let q = 0; q < 7; q++) out[q] = FR[q] + ssr * U[q] - (ssr - sr) * SR[q] - sr * UR[q];
        }
        return sm;
    };

    // the fluxes across the faces normal to d, over the faces of the active cells and one layer beyond them across d
    const wl = new Float64Array(7), wr = new Float64Array(7), out = new Float64Array(7), limit2 = limiter === 'vanLeer' ? vanLeer : mc;
    const around = Array.from({ length: 2 * reach }, () => new Float64Array(7)); // the cells about the face at hand, from the lowest up
    // the bound of the quartics for the density and the pressure, by what the flow may cross in a stage of half a step, over all the
    // axes together (`limit`): with 4 the thin gas beside a dense slab was undershot by up to 40%, and cells there lost their matter
    // and their heat. The velocity and the field keep 4, for the shocks across a strong field heat the gas better so, and what they
    // undershoot is not lost. And for the same reason neither is on a face more than 1 + that bound times what the cell holds: at a
    // minimum the bounds for smooth extrema put on it whatever the curvature says, and a cell a tenth as dense as its neighbors at
    // the foot of a flare, drained through a face fifteen times denser than itself, was empty within a second
    const careful = Math.min(4, 2 / courant - 1);
    let fn = 0, f1 = 0, f2 = 0; // the background at that face, normal and along it: the same for the cells on both sides, so that what is reconstructed is the rest of the field alone
    const state = (c, d, w) => { // [ρ, vn, vt1, vt2, p, bt1, bt2] in the frame of d
        const t1 = (d + 1) % 3, t2 = (d + 2) % 3;
        w[0] = rho[c]; w[1] = vel[d][c]; w[2] = vel[t1][c]; w[3] = vel[t2][c]; w[4] = pr[c]; w[5] = part[t1][c]; w[6] = part[t2][c];
    };
    // where flows converge on a cell, the slope of the normal velocity moves its faces inward, at v against its middle, while the
    // fluxes let its total pressure P = p + b_t²/2 move them outward at (P − P*) / (ρ (v + c_f)) at most (S_M in hlld; P* is the
    // pressure around it, c_f the faster of the two sides). A cell pressed harder than both its neighbors that could not expand
    // even at P = 2P* gets no such slope: a single cold cell between two flows, the heat of its compression radiated away, would
    // swallow them both without end. Inside an ordinary shock the pressure is monotonic, so the shock keeps its slopes
    const push = w => w[4] + 0.5 * ((w[5] + f1) ** 2 + (w[6] + f2) ** 2);
    const signal = (w, bn) => fastSpeed(eos.sound2(w[0], w[4]), (bn + fn) ** 2 / w[0], ((w[5] + f1) ** 2 + (w[6] + f2) ** 2) / w[0]);
    const held = (c, sd, bn, own, ahead, behind, v) => { // sd the way to the cell ahead
        const P = push(own);
        if (P <= 1.001 * push(ahead) || P <= 1.001 * push(behind)) return false; // (a cell by a wall is as pressed as its image, to the rounding)
        return 2 * own[0] * v * (v + Math.max(signal(ahead, bn[c + sd]), signal(own, bn[c]), signal(behind, bn[c - sd]))) > P;
    };
    // the state on the high (way 1) or the low (−1) face of the cell c, the at-th along d and the o-th of those around the face;
    // `plain`, the mean of the cell, the pressure with half the weight of the cell
    const rebuild = (c, d, at, o, way, w, plain) => {
        const own = around[o], ahead = around[o + way], behind = around[o - way], far = around[o + 2 * way], last = around[o - 2 * way]; // ahead: beyond the face
        if (plain) { w.set(own); if (gravity[d]) w[4] += way * own[0] * weight[d][at] * wide[d][at] / 2; }
        else for (let q = 0; q < 7; q++) {
            const B = behind[q] - own[q], D = ahead[q] - own[q];
            let r = fifth ? quartic(last[q] - own[q], B, D, far[q] - own[q], q % 4 ? 4 : careful) : 0.5 * limit2(-B, D); // (ρ and p, 0 and 4)
            if (q === 4 && gravity[d]) { // the pressure about the balance p_{i+1} − p_i = (G_i + G_{i+1}) / 2, G the weight of a cell, carried out from this one: how far the others depart from it
                const weigh = m => way * around[o + m * way][0] * weight[d][at + m * way] * wide[d][at + m * way], G = weigh(0), Ga = weigh(1), Gb = weigh(-1);
                const DG = D - (G + Ga) / 2, BG = B + (G + Gb) / 2;
                r = G / 2 + (fifth ? quartic(last[4] - own[4] + G / 2 + Gb + weigh(-2) / 2, BG, DG, far[4] - own[4] - G / 2 - Ga - weigh(2) / 2, careful) : 0.5 * limit2(-BG, DG));
            }
            w[q] = own[q] + (fifth && q % 4 === 0 ? Math.min(r, careful * own[q]) : r); // (as much as `careful` allows where the profile is monotonic)
        }
        const v = plain ? 0 : 0.5 * limit2(own[1] - behind[1], ahead[1] - own[1]) * -way; // how fast the faces close in on the middle
        if (v > 0 && held(c, way * s[d], part[d], own, ahead, behind, v)) w[1] = own[1];
        if (!(w[0] > 0.25 * own[0] && w[4] > 0)) w.set(own); // (less than a quarter of the density on a face would carry waves twice as fast as the step allows for: heat came out of nothing in strong fields)
        w[5] += f1; w[6] += f2;
    };
    // What a scheme takes from the field it takes by the jumps between the two sides of the faces, and the heat it leaves there goes
    // as each jump times the difference between the two cells. By quartics that product is not always positive: at the edge of a
    // rope, where the field drops within a cell, some jumps ran the other way and took heat out, up to all that a plasma of low β
    // had, while the next cells got it. So the jump of the field is kept between none and that difference; ENO reconstructions have
    // this property by themselves, others have not (Fjordholm, Mishra & Tadmor 2013)
    //
    // The field on the face of a foot, the c-th normal to d: its direction, up from the foot into the corona (`way` 1 at a low end, −1 at
    // a high one), into `lean3`, and the share of the normal in it; and the heat that comes down along it to the top of the region under
    // the foot, from the cell that stands there, at the temperature T (in T₀) in its middle, the way h along the field from the wall: q₀ =
    // (2/7) κ₀ (T^(7/2) − T₁^(7/2))/h if nothing were lost on the way (saturated as in `conduct`), and with nothing going through the foot
    // more by what the lower half of the cell is heated with and less by what it radiates (transition.js, `halfway`), the more so the
    // nearer to the wall; `rest` may come out below zero, and then gas has to fall and bring the heat. `warm` is what a gram that comes up
    // takes to be warmed, and one that falls gives, over its enthalpy at T₁
    const lean3 = new Float64Array(3);
    const aim = (c, d, way) => {
        const m = c - s[d];
        lean3[d] = B[d][c];
        for (let e = 0; e < 3; e++) { if (e !== d) lean3[e] = 0.5 * (part[e][m] + part[e][c]); if (background) lean3[e] += steady.face[d][e][c]; }
        const size2 = Math.hypot(lean3[0], lean3[1], lean3[2]) * (lean3[d] * way < 0 ? -1 : 1);
        if (size2) for (let e = 0; e < 3; e++) lean3[e] /= size2;
        return size2 ? lean3[d] * way : 0;
    };
    const pour = (c, d, way, T, up) => { // { rest, warm, sink: how fast it can cool its way down (transition.js), plain: q₀, part: of it lost }
        const own = way > 0 ? c : c - s[d], at = [own % s[1], Math.floor(own / s[1]) % (N[1] + 1), Math.floor(own / s[2])], h = 0.5 * wide[d][at[d]] / up, T1 = region.T / heat.T0;
        let plain = heat.kappa * 2 / 7 * Math.max(0, T ** 3.5 - T1 ** 3.5) / h; // (none comes up into colder gas)
        if (heat.saturation) { const Tf = 0.5 * (T + T1); plain /= 1 + (plain + (heat.reach ? heat.kappa * Tf ** 3.5 / heat.reach : 0)) / heat.saturated(rho[own] * T / Tf, Tf); }
        const [heating, cooling] = sources(own, ...at, ahead), light = cooling * losses(T * heat.T0), lost = h * light * halfway(T * heat.T0)[0], part = Math.min(0.5, plain > 0 ? lost / plain : 0);
        let net = h * 0.5 * heating - lost * (1 + bend[0] * part);
        if (net < 0 && lost > plain) net *= 1 - Math.min(1, heating / light) * (1 - Math.sqrt(plain / lost)); // (on so long a way gas that its heating holds in balance takes no part but near the wall)
        const rest = plain + net;
        return { rest, warm: 5 / 7 * Math.max(0, T / T1 - 1), plain, part, sink: region.settle * sinks(T * heat.T0) * h };
    };
    // and what passes it: across the field nothing, by the mirror image; along it the mass that the region under it sends up or lets
    // down, with the enthalpy of T₁ (or of the gas, where it is colder), its pressure and its momentum. What goes through it over the heat
    // that reaches it, and the most of it that the region takes, are kept for `conduct`
    const passed = rooted && [0, 1, 2].map(d => feet[d][0] || feet[d][1] ? { through: working(), spends: working() } : null);
    let ahead = 0; // the time at the end of the step
    const rise = (c, d, way, w, f) => { // w: the state of the corona on the face
        const t1 = (d + 1) % 3, t2 = (d + 2) % 3, own = way > 0 ? c : c - s[d], up = aim(c, d, way);
        const [bn, b1, b2] = [lean3[d], lean3[t1], lean3[t2]], u = w[1] * bn + w[2] * b1 + w[3] * b2, [vn, v1, v2] = [w[1], w[2], w[3]];
        w[1] -= u * bn; w[2] -= u * b1; w[3] -= u * b2;
        return () => {
            f.b[t1][c] = 0; f.b[t2][c] = 0; f.v[c] = 0;
            if (!up) return;
            // (an `upright` region is as wide as the surface over it, as the field stands on the Sun, whatever the slant of the lines here)
            const T = eos.temperature(rho[own], pr[own]), { rest, warm, sink } = pour(c, d, way, T / heat.T0, up), [p, J, through, spends] = footing(region.upright ? { ...region, down: region.down / Math.max(up, 0.05) } : region, w[0], u, w[4], Math.sqrt(eos.sound2(w[0], w[4])), rest, warm, sink);
            const theta = J <= 0 && w[4] < region.theta * w[0] ? w[4] / w[0] : region.theta, v = J / (J < 0 ? w[0] : p / region.theta), more = p + J * v - w[4], share = way * up;
            f.rho[c] += share * J; f.m[d][c] += share * more * bn; f.m[t1][c] += share * more * b1; f.m[t2][c] += share * more * b2;
            f.en[c] += share * J * (region.hot / region.theta * theta + 0.5 * v * v);
            f.v[c] = share * J * theta / (J < 0 ? w[4] : p); f.e[c] = region.hot / region.theta * theta - theta; // (the volume that goes with that enthalpy)
            passed[d].through[c] = through; passed[d].spends[c] = spends;
            // Gas colder than the top of the region is chromosphere already. Under lines that graze the surface it would lie on the wall for
            // good, for the tube is narrow there: from T₁ on, and wholly from half of it, it sinks over all the width of the region
            if (region.upright && J <= 0 && T < region.T) {
                const wide = up * (1 / Math.max(up, 0.05) - 1) * Math.min(1, 2 - 2 * T / region.T), a2 = eos.sound2(w[0], w[4]), [flux, push, speed] = drain(w[0], way * vn, w[4], Math.sqrt(a2), sink * up, region.gamma);
                // (the closed wall has answered the motion of the gas already, `wall`; where the hole is the gas' share of that goes, c² of c_f²)
                const n2 = (B[d][c] + fn) ** 2, t = w[5] ** 2 + w[6] ** 2, wall = f.m[d][c] - share * more * bn - (w[4] + 0.5 * (t - n2) - 0.5 * (f1 * f1 + f2 * f2 - fn * fn)), answered = wall * a2 / fastSpeed(a2, n2 / w[0], t / w[0]) ** 2;
                f.rho[c] += way * wide * flux; f.m[d][c] += wide * (push - answered); f.m[t1][c] += way * wide * flux * v1; f.m[t2][c] += way * wide * flux * v2;
                f.en[c] += way * wide * flux * (region.hot / region.theta * theta + 0.5 * (speed * speed + v1 * v1 + v2 * v2)); f.v[c] += way * wide * flux * theta / w[4];
            }
        };
    };
    // below a `reservoir` are the density and the pressure given at the wall, and the flow along the field goes on through it: one that falls
    // back with the same flux of mass, as slow as the gas there is dense. (At its own speed, thin gas that once fell faster than sound
    // would go on falling through the dense gas below for ever, and no wind could rise)
    const feed = (c, d, way, w) => { // w: the mirror image of the state within
        aim(c, d, way);
        const r = lows[0][rowOf(c)[0]], t1 = (d + 1) % 3, t2 = (d + 2) % 3, along = w[1] * lean3[d] + w[2] * lean3[t1] + w[3] * lean3[t2], led = lean3[0] || lean3[1] || lean3[2], dense = reservoir.rho(r);
        const back = way * (led ? along * lean3[d] : w[1]) > 0 ? Math.min(1, w[0] / dense) : 1, turn = (1 + back) * along;
        if (led) { w[1] -= turn * lean3[d]; w[2] -= turn * lean3[t1]; w[3] -= turn * lean3[t2]; } else w[1] *= -back; // (without a field as it comes)
        w[0] = dense; w[4] = reservoir.p(r);
    };
    const cross = (c, d, at, plain) => { // the flux through the face on the low side of the cell c, the at-th along d
        const t1 = (d + 1) % 3, t2 = (d + 2) % 3, f = F[d], sd = s[d];
        if (background) { fn = steady.face[d][d][c]; f1 = steady.face[d][t1][c]; f2 = steady.face[d][t2][c]; }
        for (let m = 0; m < 2 * reach; m++) state(c + (m - reach) * sd, d, around[m]);
        rebuild(c - sd, d, at - 1, reach - 1, 1, wl, plain); rebuild(c, d, at, reach, -1, wr, plain);
        // on a tied wall the state beyond is the mirror image of the one within, so that nothing passes it, to the rounding: neither
        // mass nor heat, nor in 1D and 2D the field along the other axes. The cells beyond only give the last ones their slopes
        const below = feet[d][0] && at === g[d], over = feet[d][1] && at === g[d] + n[d], through = below ? rise(c, d, 1, wr, f) : over ? rise(c, d, -1, wl, f) : null;
        if (at === g[d] && tied(ends[d][0])) { wl.set(wr); for (let q = 1; q < 4; q++) wl[q] = -wr[q]; if (ends[d][0] === 'reservoir') feed(c, d, 1, wl); }
        if (at === g[d] + n[d] && tied(ends[d][1])) { wr.set(wl); for (let q = 1; q < 4; q++) wr[q] = -wl[q]; if (ends[d][1] === 'reservoir') feed(c, d, -1, wr); }
        if (fifth && !plain) for (let q = 5; q < 7; q++) {
            const D = around[reach][q] - around[reach - 1][q], jump = wr[q] - wl[q], kept = Math.min(Math.max(jump, Math.min(D, 0)), Math.max(D, 0)), middle = 0.5 * (wl[q] + wr[q]);
            if (kept !== jump) { wl[q] = middle - kept / 2; wr[q] = middle + kept / 2; }
        }
        const v = hlld(wl, wr, B[d][c] + fn, out), up = out[0] > 0 ? wl : wr;
        if (background) { // less the stress of the background alone, whose divergence is zero, and the work on it, E × B₀: the energy without it
            out[1] -= 0.5 * (f1 * f1 + f2 * f2 - fn * fn); out[2] += fn * f1; out[3] += fn * f2;
            out[4] -= out[5] * f1 + out[6] * f2;
        }
        f.rho[c] = out[0]; f.m[d][c] = out[1]; f.m[t1][c] = out[2]; f.m[t2][c] = out[3]; f.en[c] = out[4];
        f.b[t1][c] = out[5]; f.b[t2][c] = out[6]; f.b[d][c] = 0;
        f.v[c] = v; f.e[c] = eos.energy(up[0], up[4]) / up[0];
        if (fed[d] && (at === g[d] && fed[d][0] || at === g[d] + n[d] && fed[d][1])) { f.en[c] -= f.b[t1][c] * (0.5 * (wl[5] + wr[5]) - f1) + f.b[t2][c] * (0.5 * (wl[6] + wr[6]) - f2); f.b[t1][c] = f.b[t2][c] = 0; } // (the field is tied to a reservoir, whatever the gas on both sides of its wall does, and no work is done on it there)
        if (through) through();
    };
    const faces = d => widened(1, d).map((r, q) => q === d ? [r[0], r[1] + 1] : r);
    const fluxes = d => each(...faces(d), (c, i, j, k) => cross(c, d, pick(d, i, j, k), false));

    // where these fluxes would take more than three quarters of its mass out of a cell within a stage, or of its pressure by the
    // equation of the internal energy, all the fluxes through its faces are worked out again from the means of the cells, at the
    // first order (Lemaster & Stone 2009). A thin cell beside a dense one has much of the other's density on the face between them,
    // and a flow through it could carry out more than there is: clumps a hundred times denser than what they fly through emptied
    // their neighbors within a few steps. And in flows faster than the waves cells lost all their heat, which the floor of the
    // pressure hid. `mended`: how many cells a run needed it for
    const drained = new Uint8Array(passive ? 0 : size);
    let mended = 0;
    const mend = dt => {
        let any = 0;
        drained.fill(0);
        each(...inner, (c, i, j, k) => {
            let left = rho[c], heat = eos.energy(rho[c], pr[c]);
            for (let d = 0; d < 3; d++) if (active[d]) {
                const f = F[d], up = c + s[d], per = dt / wide[d][pick(d, i, j, k)];
                if (ball) { left -= dt * ball.net(d, f.rho[up], f.rho[c], i, j, k); heat -= dt * (ball.net(d, f.rho[up] * f.e[up], f.rho[c] * f.e[c], i, j, k) + pr[c] * ball.net(d, f.v[up], f.v[c], i, j, k)); continue; }
                left -= (f.rho[up] - f.rho[c]) * per; heat -= (f.rho[up] * f.e[up] - f.rho[c] * f.e[c] + pr[c] * (f.v[up] - f.v[c])) * per;
            }
            if (!(left > 0.25 * rho[c] && eos.pressure(left, heat) > 0.25 * pr[c])) { drained[c] = 1; any++; }
        });
        if (!any) return;
        mended += any;
        images(drained);
        for (let d = 0; d < 3; d++) if (active[d]) each(...faces(d), (c, i, j, k) => { if (drained[c] || drained[c - s[d]]) cross(c, d, pick(d, i, j, k), true); });
    };

    // the EMF on edges along e from the face fluxes, upwinded as in Gardiner & Stone (2005) by the mass flux across each face, the
    // side weighted as Athena++ weighs it, 1/2 + 1024 × the Courant number of the flux kept within [0, 1]: fully upwind for any real
    // flow, an even mean where there is none, and never a choice made by the sign of round-off (which would break the symmetries
    // of a symmetric problem)
    const emf = (e, dt) => {
        const a = (e + 1) % 3, b = (e + 2) % 3, sa = s[a], sb = s[b], Fa = F[a], Fb = F[b], out2 = E[e], ec = Ec[e];
        each(...widened(1, -1), c => { ec[c] = -(vel[a][c] * cb[b][c] - vel[b][c] * cb[a][c]); });
        const up = (flux, c, sd, hd, left, right) => { const w = 0.5 + Math.max(-0.5, Math.min(0.5, 1024 * dt * flux / (hd * (rho[c - sd] + rho[c])))); return w * left + (1 - w) * right; };
        const range = inner.map((r, d) => d === a || d === b ? [r[0], r[1] + 1] : r);
        each(range[0], range[1], range[2], (c, i, j, k) => {
            const ha = gap1(a, i, j, k), hb = gap1(b, i, j, k); // between the middles of the cells (they cancel out but for the weights of `up`, each by those of its own cell)
            const hab = ball ? gap1(a, b === 0 ? i - 1 : i, b === 1 ? j - 1 : j, k) : ha, hba = ball ? gap1(b, a === 0 ? i - 1 : i, a === 1 ? j - 1 : j, k) : hb;
            const ea1 = -Fa.b[b][c], ea0 = -Fa.b[b][c - sb], eb1 = Fb.b[a][c], eb0 = Fb.b[a][c - sa];
            const dbHigh = up(Fa.rho[c], c, sa, ha, 2 * (ec[c - sa] - eb0) / hb, 2 * (ec[c] - eb1) / hb);
            const dbLow = up(Fa.rho[c - sb], c - sb, sa, hab, 2 * (eb0 - ec[c - sa - sb]) / hb, 2 * (eb1 - ec[c - sb]) / hb);
            const daHigh = up(Fb.rho[c], c, sb, hb, 2 * (ec[c - sb] - ea0) / ha, 2 * (ec[c] - ea1) / ha);
            const daLow = up(Fb.rho[c - sa], c - sa, sb, hba, 2 * (ea0 - ec[c - sa - sb]) / ha, 2 * (ea1 - ec[c - sa]) / ha);
            out2[c] = 0.25 * (ea1 + ea0 + eb1 + eb0) + hb / 8 * (dbLow - dbHigh) + ha / 8 * (daLow - daHigh);
            // A field on the faces that alternates from cell to cell has next to no part in the middle of any cell, where it is the mean of two
            // faces: it meets hardly any force and, where nothing flows, none of the smearing that goes by the jumps between the cells. At rest
            // in an atmosphere beside a field split off it grew by itself, in waves of two cells on all grids tried, e-fold in some three times
            // that a sound takes through a radius. So a shell wears it down, at a sixteenth of the fast speed, and nothing that is smoother
            if (ball) {
                const q = c - sa - sb, r = 0.25 * (rho[c] + rho[c - sa] + rho[c - sb] + rho[q]), p = 0.25 * (pr[c] + pr[c - sa] + pr[c - sb] + pr[q]), b2 = [cb[0], cb[1], cb[2]].reduce((sum, f) => sum + (f[c] + f[c - sa] + f[c - sb] + f[q]) ** 2, 0) / 16;
                const one = B[b], two = B[a], across = teeth(one[c - sa] - one[c - 2 * sa], one[c] - one[c - sa], one[c + sa] - one[c]) - teeth(two[c - sb] - two[c - 2 * sb], two[c] - two[c - sb], two[c + sb] - two[c]);
                if (across) out2[c] += Math.sqrt(eos.sound2(r, p) + b2 / r) / 16 * across;
            }
        });
        for (const d of [a, b]) if (active[d]) each(...range.map((r, q) => q === d ? [0, 1] : r), c => { // no tangential E on a conductor
            if (conducting(ends[d][0])) out2[c + g[d] * s[d]] = 0;
            if (conducting(ends[d][1])) out2[c + (g[d] + n[d]) * s[d]] = 0;
        });
        // the axis of a shell is one edge for all longitudes: along it there is one EMF, the mean of what they have for it
        if (e === 0) for (const pole of [0, 1]) if (poles[pole]) for (let i = g[0]; i < g[0] + n[0]; i++) {
            const row = at(i, pole ? g[1] + n[1] : g[1], 0);
            let sum = 0;
            for (let k = g[2]; k < g[2] + n[2]; k++) sum += out2[row + k * s[2]];
            for (let k = g[2]; k <= g[2] + n[2]; k++) out2[row + k * s[2]] = sum / n[2];
        }
    };

    // the energy of the field crosses the faces normal to d by the EMFs on their edges, which move the field, and not by those of
    // the faces' own Riemann problems. The two differ by no more than the errors of the scheme, but times B: where the field holds
    // hundreds of times the heat of the gas, energy enough to boil one cell and to leave the next less than none, and as none is
    // the least a cell can have, only the excess would stay. Carried along with the field, the difference heats the gas by no more
    // than itself times the jump of B
    const poynting = d => {
        const t1 = (d + 1) % 3, t2 = (d + 2) % 3, f = F[d], sd = s[d], s1 = s[t1], s2 = s[t2], range = inner.map((r, q) => q === d ? [r[0], r[1] + 1] : r);
        each(range[0], range[1], range[2], (c, i, j, k) => { // f.b: −E_t2 and E_t1 of the face
            if (ball) { // (in a shell with the field along the face weighted by its lever, so that Stokes and the energy go together: shell.js)
                const beside = q => d === 0 ? (ball.arm[i - 1] * part[q][c - sd] + ball.arm[i] * part[q][c]) / (2 * ball.low[i]) : d === 1 && q === 2 ? (ball.from[j] ? (ball.sine[j - 1] * part[q][c - sd] + ball.sine[j] * part[q][c]) / (2 * ball.from[j]) : 0) : 0.5 * (part[q][c - sd] + part[q][c]);
                if (active[t1]) f.en[c] -= (0.5 * (E[t2][c] + E[t2][c + s1]) + f.b[t1][c]) * beside(t1);
                if (active[t2]) f.en[c] += (0.5 * (E[t1][c] + E[t1][c + s2]) - f.b[t2][c]) * beside(t2);
                return;
            }
            if (active[t1]) f.en[c] -= (0.5 * (E[t2][c] + E[t2][c + s1]) + f.b[t1][c]) * 0.5 * (part[t1][c - sd] + part[t1][c]);
            if (active[t2]) f.en[c] += (0.5 * (E[t1][c] + E[t1][c + s2]) - f.b[t2][c]) * 0.5 * (part[t2][c - sd] + part[t2][c]);
        });
    };

    // the stages of a step, X = keep X₀ + (1 − keep)(X + piece dt L(X)) each: for the quartics the SSP-RK3 of four halves of a step
    // (Kraaijevanger 1991; Spiteri & Ruuth 2002), which bears a step twice as long as the one of three whole ones for a third more
    // work; for the lines SSP-RK2 (Shu & Osher 1988)
    const turns = fifth ? [[0, 1 / 2], [0, 1 / 2], [2 / 3, 1 / 2], [0, 1 / 2]] : [[0, 1], [1 / 2, 1]];
    const stage = (whole, turn) => {
        const [keep, piece] = turns[turn], dt = piece * whole;
        fill();
        primitives();
        if (share > 0 && turn === 0) { settling = !!friction && time + whole <= friction.until; curls(); watch(); if (ball) marks(); } // once a step: a shock crosses less than a cell in it, and the cells beside it are taken too
        for (let d = 0; d < 3; d++) if (active[d]) fluxes(d);
        mend(dt);
        if (!active[2]) for (const pole of [0, 1]) if (poles[pole]) for (let i = g[0]; i < g[0] + n[0]; i++) F[1].b[2][at(i, pole ? g[1] + n[1] : g[1], 0)] = 0; // (no EMF on the axis of what is the same all around it)
        for (let e = 0; e < 3; e++) if (active[(e + 1) % 3] && active[(e + 2) % 3]) emf(e, whole);
        for (let d = 0; d < 3; d++) if (active[d]) poynting(d);
        const calm = friction && turn === turns.length - 1 && time + whole <= friction.until ? Math.exp(-friction.rate * whole) : 1; // once a step, in its last stage
        const mix = (a, a0, c, rate) => { a[c] = keep * a0[c] + (1 - keep) * (a[c] + dt * rate); };
        each(...inner, (c, i, j, k) => {
            let dr = 0, dm0 = 0, dm1 = 0, dm2 = 0, de = 0, inflow = 0, div = 0, press = 0;
            const db = [0, 0, 0];
            if (ball) { // the pressure of the cell, and what its stresses along the sphere do on a curved one: in a turning frame with the whole velocity about the axis, so that the centrifugal and the Coriolis force are in them (that along φ is in the fluxes, `swing`)
                const b = [part[0][c], part[1][c], part[2][c]], b0 = background ? [steady.center[0][c], steady.center[1][c], steady.center[2][c]] : [0, 0, 0], R = ball.arm[i] * ball.sine[j], swift = vel[2][c] + rotation * R;
                press = pr[c] + 0.5 * (b[0] ** 2 + b[1] ** 2 + b[2] ** 2) + b[0] * b0[0] + b[1] * b0[1] + b[2] * b0[2];
                const t1 = rho[c] * vel[1][c] ** 2 - b[1] * (b[1] + 2 * b0[1]), t2 = rho[c] * swift ** 2 - b[2] * (b[2] + 2 * b0[2]);
                dm0 += (t1 + t2) / ball.arm[i]; dm1 += t2 * ball.cot[j] / ball.arm[i];
                if (ball.polar[j]) dm2 -= (rho[c] * vel[1][c] * vel[2][c] - b[1] * b[2] - b0[1] * b[2] - b[1] * b0[2]) * ball.cot[j] / ball.arm[i];
            }
            for (let d = 0; d < 3; d++) {
                if (!active[d]) continue;
                const f = F[d], up = c + s[d], per = 1 / wide[d][pick(d, i, j, k)];
                if (ball) { // (shell.js; the momentum along the axis less the pressure of the cell, the rest by its lever)
                    const net = (a, less = 0) => ball.net(d, a[up], a[c], i, j, k, less), turned = a => ball.turned(d, a[up], a[c], i, j, k);
                    dr -= net(f.rho); de -= net(f.en); inflow -= ball.net(d, f.rho[up] * f.e[up], f.rho[c] * f.e[c], i, j, k); div += net(f.v);
                    dm0 -= d ? net(f.m[0]) : net(f.m[0], press); dm1 -= d === 1 ? net(f.m[1], press) : d ? net(f.m[1]) : turned(f.m[1]); dm2 -= d === 1 && ball.polar[j] ? net(f.m[2]) : turned(f.m[2]);
                    if (rotation) { const swing = ball.swing(d, f.rho[up], f.rho[c], i, j, k); dm2 -= rotation * (!ball.polar[j] ? swing : d === 2 ? 0 : ball.sine[j] * (d ? ball.cot[j] : 1) * (f.rho[up] + f.rho[c])); de += 0.5 * rotation ** 2 * ball.arm[i] * ball.sine[j] * swing; } // (with the work of the centrifugal force, as that of gravity)
                    for (let q = 0; q < 3; q++) if (!active[q]) db[q] -= ball.around(q, d, f.b[q][up], f.b[q][c], i, j, k, false);
                    continue;
                }
                dr -= (f.rho[up] - f.rho[c]) * per; dm0 -= (f.m[0][up] - f.m[0][c]) * per; dm1 -= (f.m[1][up] - f.m[1][c]) * per;
                dm2 -= (f.m[2][up] - f.m[2][c]) * per; de -= (f.en[up] - f.en[c]) * per;
                for (let q = 0; q < 3; q++) if (!active[q]) db[q] -= (f.b[q][up] - f.b[q][c]) * per;
                inflow -= (f.rho[up] * f.e[up] - f.rho[c] * f.e[c]) * per; div += (f.v[up] - f.v[c]) * per;
            }
            const e = eos.energy(rho[c], pr[c]); // ∂e/∂t = −∇·(e v) − p ∇·v
            if (turn === 0) own0[c] = e;
            own[c] = keep * own0[c] + (1 - keep) * (e + dt * (inflow - pr[c] * div));
            const g0 = pull[0][i], g1 = pull[1][j], g2 = pull[2][k];
            dm0 += rho[c] * g0; dm1 += rho[c] * g1; dm2 += rho[c] * g2;
            de += climbs ? ball.share(0, -1, i, j, k) * F[0].rho[c] * climbs[0][i] - ball.share(0, 1, i, j, k) * F[0].rho[c + 1] * climbs[1][i] : mom[0][c] * g0 + mom[1][c] * g1 + mom[2][c] * g2;
            mix(rho, rho0, c, dr); mix(mom[0], mom0[0], c, dm0); mix(mom[1], mom0[1], c, dm1); mix(mom[2], mom0[2], c, dm2); mix(en, en0, c, de);
            for (let q = 0; q < 3; q++) if (!active[q]) mix(B[q], B0[q], c, db[q]);
            if (calm < 1) { en[c] -= 0.5 * (mom[0][c] ** 2 + mom[1][c] ** 2 + mom[2][c] ** 2) / rho[c] * (1 - calm * calm); for (let q = 0; q < 3; q++) mom[q][c] *= calm; }
        });
        // the face field by Stokes: ∂B_d/∂t = −(∂E_{d+2}/∂x_{d+1} − ∂E_{d+1}/∂x_{d+2})
        for (let d = 0; d < 3; d++) {
            if (!active[d]) continue;
            const d1 = (d + 1) % 3, d2 = (d + 2) % 3, range = inner.map((r, q) => q === d ? [r[0], r[1] + 1] : r);
            each(range[0], range[1], range[2], (c, i, j, k) => {
                let rate = 0;
                if (ball) {
                    if (d === 1 && !ball.from[j]) return; // (on the axis: `axial`)
                    if (active[d1]) rate -= ball.around(d, d1, E[d2][c + s[d1]], E[d2][c], i, j, k);
                    if (active[d2]) rate += ball.around(d, d2, E[d1][c + s[d2]], E[d1][c], i, j, k);
                    mix(B[d], B0[d], c, rate);
                    return;
                }
                if (active[d1]) rate -= (E[d2][c + s[d1]] - E[d2][c]) / wide[d1][pick(d1, i, j, k)];
                if (active[d2]) rate += (E[d1][c + s[d2]] - E[d1][c]) / wide[d2][pick(d2, i, j, k)];
                mix(B[d], B0[d], c, rate);
            });
        }
        if (poles[0] || poles[1]) axial();
        if (share > 0) settle();
        if (rings.length) gather();
    };

    // The pressure at strong field. What the total energy leaves the gas holds whatever the grid smears off the field and the flow
    // as it carries them: a force-free field that turns once in 16 cells loses 0.26% of its energy with each such length it moves,
    // at β = 10⁻³ nearly twice the heat of the gas (by lines one that turns once in 32 cells lost 1.3%, nine times that heat). So
    // where the gas pressure is less than `share` of the magnetic and kinetic energy of the cell or a neighbor, the internal energy
    // follows its own equation, ∂e/∂t = −∇·(e v) − p ∇·v, and the total follows it (the dual energy of Bryan et al. 1995). But not
    // where energy is truly lost to heat, in and beside a cell
    // - in a shock across the field, by the compression: as a weak shock it would turn Δv³/4c_f per mass to heat, more than about
    //   a hundredth of what the gas has, (Δv/c_s)² Δv/c_f > 0.01, and more than the grid smears meanwhile, by lines 0.27 θ⁴ of the
    //   energy of a field that turns by θ a cell for each cell it crosses (measured), so ρΔv³ > 1.6 B² θ⁴ |v|; by quartics it is 40
    //   to 90 times less, and the bound is kept, on the safe side;
    // - in a shock along the field: the flow runs into itself and the pressure changes, beyond the weight of the gas, along the
    //   field line (across it a pressure held by the field may jump without a shock);
    // - in a current sheet as thin as the grid keeps one: the current changes within a few cells, h² |∇²J| > 0.2 |∇B|, as it does
    //   in a sheet of half-width under 3 cells whatever the field along it, and in a field that turns smoothly only if it turns
    //   within some 15 cells; and not at a null of the field, where |∇B| is large and the current that noise makes there small.
    //   Its field, |∇B| h, must also weigh against the gas, (|∇B| h)² > 0.01 p.
    // `watch` finds these by differences across each cell at the start of a step; `settle` sets the energy after each stage. All is
    // judged by pressures: the zero of the internal energy, which for a gas being ionized is a choice, must not matter
    const lossy = new Uint8Array(passive ? 0 : size), strong = working(), curl = workings();
    const inside = c => { const i = c % s[1], j = Math.floor(c / s[1]) % (N[1] + 1), k = Math.floor(c / s[2]); return i >= inner[0][0] && i < inner[0][1] && j >= inner[1][0] && j < inner[1][1] && k >= inner[2][0] && k < inner[2][1]; };
    const turnUp = new Float64Array(3), turnDown = new Float64Array(3), plainly = new Float64Array(3);
    const vectorAt = (a, c, d, j, k, way, out) => { plainly[0] = a[0][c]; plainly[1] = a[1][c]; plainly[2] = a[2][c]; return ball.beside(plainly, d, j, k, way, out); }; // of a neighbor in a shell, by the directions of the cell
    const curls = () => each(...widened(1, -1), (c, i, j, k) => { // ∇ × B of the field of the state, in the cells and one ring of ghosts
        for (let e = 0; e < 3; e++) curl[e][c] = 0;
        if (ball) { // (the parts of the cells beside by the directions of this one)
            for (let d = 0; d < 3; d++) {
                if (!active[d]) continue;
                const d1 = (d + 1) % 3, d2 = (d + 2) % 3, per = 1 / straddle1(d, i, j, k), up = vectorAt(part, c + s[d], d, j, k, 1, turnUp), down = vectorAt(part, c - s[d], d, j, k, -1, turnDown);
                curl[d2][c] += (up[d1] - down[d1]) * per;
                curl[d1][c] -= (up[d2] - down[d2]) * per;
            }
            return;
        }
        for (let d = 0; d < 3; d++) {
            if (!active[d]) continue;
            const d1 = (d + 1) % 3, d2 = (d + 2) % 3, per = 1 / straddle[d][pick(d, i, j, k)];
            curl[d2][c] += (part[d1][c + s[d]] - part[d1][c - s[d]]) * per;
            curl[d1][c] -= (part[d2][c + s[d]] - part[d2][c - s[d]]) * per;
        }
    });
    let settling = false; // while friction acts, what the grid smears off a state on its way to balance is no heat
    const watch = () => each(...widened(1, -1), (c, i, j, k) => {
        const size3 = ball ? [0, 1, 2].map(d => size1(d, i, j, k) * (d === 2 ? Math.min(group[within(j)], 2) : 1)) : [wide[0][i], wide[1][j], wide[2][k]]; // the cell
        let narrow = Infinity; // (two cells of a group as one: as needles they hide a thin sheet, and with the group taken whole the jumps between its parts, which are drawn apart, pass for shocks)
        for (let d = 0; d < 3; d++) if (active[d]) narrow = Math.min(narrow, size3[d]);
        const bx = cb[0][c], by = cb[1][c], bz = cb[2][c], b2 = bx * bx + by * by + bz * bz, a2 = eos.sound2(rho[c], pr[c]), b = [bx, by, bz];
        let most = 0.5 * (rho[c] * (vel[0][c] ** 2 + vel[1][c] ** 2 + vel[2][c] ** 2) + b2), around = 0;
        let div = 0, change = 0, steep = 0, smear = 0, inverse = 0, push = 0, meet = 0; // the last two along the field, times |B| and B²
        for (let d = 0; d < 3; d++) {
            if (!active[d]) continue;
            const m = c - s[d], p = c + s[d], per = 1 / straddle1(d, i, j, k);
            const dv = [vel[0][p] - vel[0][m], vel[1][p] - vel[1][m], vel[2][p] - vel[2][m]], db = [part[0][p] - part[0][m], part[1][p] - part[1][m], part[2][p] - part[2][m]];
            if (ball && d) for (const [a, out] of [[vel, dv], [part, db]]) { const up = vectorAt(a, p, d, j, k, 1, turnUp), down = vectorAt(a, m, d, j, k, -1, turnDown); for (let q = 0; q < 3; q++) out[q] = up[q] - down[q]; }
            const turn = db[0] ** 2 + db[1] ** 2 + db[2] ** 2, before = cb[0][m] ** 2 + cb[1][m] ** 2 + cb[2][m] ** 2, after = cb[0][p] ** 2 + cb[1][p] ** 2 + cb[2][p] ** 2;
            const own = background ? Math.max(part[0][m] ** 2 + part[1][m] ** 2 + part[2][m] ** 2, part[0][p] ** 2 + part[1][p] ** 2 + part[2][p] ** 2) : Math.max(before, after);
            div += dv[d] * per;
            change += dv[0] ** 2 + dv[1] ** 2 + dv[2] ** 2;
            steep += turn * per * per;
            smear += Math.max(Math.abs(vel[d][m]), Math.abs(vel[d][p])) * turn * turn;
            inverse += (b[d] / size3[d]) ** 2;
            push += b[d] * ((pr[p] - pr[m]) * per - rho[c] * weight[d][pick(d, i, j, k)]);
            meet += b[d] * (b[0] * dv[0] + b[1] * dv[1] + b[2] * dv[2]) * per;
            around = Math.max(around, own);
            most = Math.max(most, 0.5 * (rho[m] * (vel[0][m] ** 2 + vel[1][m] ** 2 + vel[2][m] ** 2) + before), 0.5 * (rho[p] * (vel[0][p] ** 2 + vel[1][p] ** 2 + vel[2][p] ** 2) + after));
        }
        const loss = -2 * narrow * div, length = inverse > 0 ? 2 / Math.sqrt(inverse) : 0; // across the cell: the compression; the way along the field, over |B|
        const across = loss > 0 && change * loss > 0.01 * a2 * Math.sqrt(a2 + b2 / rho[c]) + (around > 0 ? 0.1 * smear / (around * rho[c]) : 0);
        const along = b2 > 0 && -meet * length > 0.1 * Math.sqrt(a2 * b2) && Math.abs(push) * length > 0.2 * pr[c];
        let bend = 0; // |h² ∇²J|²
        if (narrow ** 2 * steep > 0.01 * pr[c] && inside(c)) for (let e = 0; e < 3; e++) {
            let sum = 0;
            for (let d = 0; d < 3; d++) if (active[d]) sum += (curl[e][c + s[d]] - 2 * curl[e][c] + curl[e][c - s[d]]) * (narrow / size3[d]) ** 2;
            bend += sum * sum;
        }
        const sheet = bend > 0.04 * steep;
        lossy[c] = !settling && (across || along || sheet) ? 1 : 0;
        strong[c] = most;
    });
    // what stands beyond a pole or beyond longitude 0 is marked as the cell that it stands for is, sheets being sought inside alone
    const marks = () => {
        for (const e of [0, 1]) if (poles[e]) { const own = e ? g[1] + n[1] - 1 : g[1]; for (let k = g[2]; k < g[2] + n[2]; k++) for (let i = g[0]; i < g[0] + n[0]; i++) lossy[at(i, own + (e ? 1 : -1), k)] = lossy[at(i, own, opposite(k))]; }
        images(lossy);
    };
    const settle = () => each(...inner, c => {
        let magnetic = 0, lost = lossy[c], cold = Infinity;
        for (let q = 0; q < 3; q++) {
            magnetic += 0.5 * (active[q] ? centered(B[q], q, c) : B[q][c]) ** 2;
            if (!active[q]) continue;
            lost |= lossy[c - s[q]] | lossy[c + s[q]];
            cold = Math.min(cold, pr[c - s[q]] / rho[c - s[q]], pr[c + s[q]] / rho[c + s[q]]);
        }
        const rest = 0.5 * (mom[0][c] ** 2 + mom[1][c] ** 2 + mom[2][c] ** 2) / rho[c] + magnetic, p = eos.pressure(rho[c], en[c] - rest);
        if (p >= share * Math.max(rest, strong[c])) return;
        // a lossy cell takes what the total leaves, unless that is spuriously cold: less than its own equation gives and than half its coldest neighbor
        if (lost && p > Math.min(eos.pressure(rho[c], own[c]), 0.5 * rho[c] * cold)) return;
        en[c] = rest + own[c];
    });

    // The rows around the poles, after each stage: the means of every group of cells (shell.js, `grouped`), and the state within the groups
    // drawn anew from those of five, each part by a parabola between its values at the two ends of the group, which are found under the
    // limiter of the quartics. So are the density, the velocity (by its parts along x, y and z, so that a flow straight over the pole stays one;
    // then shifted so that the momentum of the group is kept), the internal energy, and the field on the faces along r and θ; that on the
    // faces along φ within a group follows from the divergence, which stays none in every cell. What energy of the flow and the field is
    // evened out is given to the gas, unless it is as thin beside them as `settle` has it
    const drawn = (means, count, m, bound, out) => { // the means of `count` groups all around → those of their m parts, in `out`
        const shares = parts(m);
        for (let q = 0; q < count; q++) {
            const Q = means[q], A = means[(q + count - 2) % count] - Q, L = means[(q + count - 1) % count] - Q, R = means[(q + 1) % count] - Q, D = means[(q + 2) % count] - Q;
            let to = quartic(A, L, R, D, bound), from = quartic(D, R, L, A, bound); // the two ends, over the mean
            if (L * R < -1e-5 * (L * L + R * R)) { // (between its neighbors, and not by a rounding: no turn within the group)
                if (to * from >= 0) to = from = 0;
                else if (Math.abs(to) > 2 * Math.abs(from)) to = -2 * from; else if (Math.abs(from) > 2 * Math.abs(to)) from = -2 * to;
            }
            const step = to - from, bulge = -3 * (from + to);
            for (let o = 0; o < m; o++) out[q * m + o] = Q + from + step * shares[o][0] + bulge * shares[o][1];
        }
    };
    const ring = Array.from({ length: 6 }, () => new Float64Array(n[2])), fine = Array.from({ length: 6 }, () => new Float64Array(n[2])), turns3 = Array.from({ length: n[2] }, (_, k) => { const a = middle[2][g[2] + k] ?? 0; return [Math.cos(a), Math.sin(a)]; });
    const energies = c => 0.5 * (mom[0][c] ** 2 + mom[1][c] ** 2 + mom[2][c] ** 2) / rho[c] + 0.5 * (centered(B[0], 0, c) ** 2 + centered(B[1], 1, c) ** 2 + centered(B[2], 2, c) ** 2);
    const evened = [working(), working()]; // what the averages change of the field on the faces along r and along θ
    const evenOut = (e, i, j, m) => { // the field on a ring of faces normal to e
        const row = at(i, j, g[2]), sk = s[2], count = n[2] / m, f = B[e];
        for (let q = 0; q < count; q++) { let sum = 0; for (let o = 0; o < m; o++) sum += f[row + (q * m + o) * sk]; ring[0][q] = sum / m; }
        drawn(ring[0], count, m, 4, fine[0]);
        for (let k = 0; k < n[2]; k++) { const c = row + k * sk; evened[e][c] = fine[0][k] - f[c]; f[c] = fine[0][k]; }
    };
    const gather = () => {
        const sk = s[2], energy = evened[0]; // (borrowed for the internal energies until the field is at hand)
        for (const j of rings) for (let i = g[0]; i < g[0] + n[0]; i++) for (let k = 0; k < n[2]; k++) { const c = at(i, j, g[2] + k); energy[c] = energies(c); en[c] -= energy[c]; } // `en`: the internal energy from here on
        const kept = rings.map(j => { const m = group[j], all = []; for (let i = g[0]; i < g[0] + n[0]; i++) for (let q = 0; q < n[2] / m; q++) { let sum = 0; for (let o = 0; o < m; o++) sum += energy[at(i, j, g[2] + q * m + o)]; all.push(sum / m); } return all; });
        evened[0].fill(0); evened[1].fill(0);
        for (const j of rings) for (let i = g[0]; i <= g[0] + n[0]; i++) evenOut(0, i, j, group[j]);
        for (let j = g[1]; j <= g[1] + n[1]; j++) { // a ring of faces between two rows goes by the smaller of their groups
            const m = j === g[1] ? poles[0] ? 1 : group[j] : j === g[1] + n[1] ? poles[1] ? 1 : group[j - 1] : Math.min(group[j - 1], group[j]);
            if (m > 1) for (let i = g[0]; i < g[0] + n[0]; i++) evenOut(1, i, j, m);
        }
        rings.forEach(j => {
            const m = group[j], count = n[2] / m, sin = ball.sin[j], cos = ball.cos[j];
            for (let i = g[0]; i < g[0] + n[0]; i++) {
                const row = at(i, j, g[2]), per = 1 / ball.share(2, 1, i, j, g[2]);
                // the field along φ on the faces within each group, from its first face on
                for (let q = 0; q < count; q++) { let more = 0; for (let o = 0; o < m - 1; o++) { const c = row + (q * m + o) * sk; more -= per * (ball.net(0, evened[0][c + 1], evened[0][c], i, j, g[2]) + ball.net(1, evened[1][c + s[1]], evened[1][c], i, j, g[2])); B[2][c + sk] += more; } }
                for (let q = 0; q < count; q++) {
                    const sum = [0, 0, 0, 0, 0];
                    for (let o = 0; o < m; o++) {
                        const k = q * m + o, c = row + k * sk, [x, y] = turns3[k], flat = mom[0][c] * sin + mom[1][c] * cos;
                        sum[0] += rho[c]; sum[1] += flat * x - mom[2][c] * y; sum[2] += flat * y + mom[2][c] * x; sum[3] += mom[0][c] * cos - mom[1][c] * sin; sum[4] += en[c];
                    }
                    ring[0][q] = sum[0] / m; for (let v = 1; v < 4; v++) ring[v][q] = sum[v] / sum[0]; ring[4][q] = sum[4] / m;
                }
                for (let v = 0; v < 5; v++) drawn(ring[v], count, m, v % 4 ? 4 : careful, fine[v]);
                for (let q = 0; q < count; q++) {
                    const shift = [0, 0, 0];
                    for (const v of [0, 4]) { // no part above or below all three of the group and the two beside it: density and heat drawn apart would make the gas hotter, or colder, than any was
                        const Q = ring[v][q], sides = [Q, ring[v][(q + count - 1) % count], ring[v][(q + 1) % count]], most = Math.max(...sides), least = Math.min(...sides); let high = Q, low = Q;
                        for (let o = 0; o < m; o++) { const x = fine[v][q * m + o]; high = Math.max(high, x); low = Math.min(low, x); }
                        const a = Math.min(high > most ? (most - Q) / (high - Q) : 1, low < least ? (Q - least) / (Q - low) : 1);
                        if (a < 1) for (let o = 0; o < m; o++) fine[v][q * m + o] = Q + a * (fine[v][q * m + o] - Q);
                    }
                    for (let o = 0; o < m; o++) for (let v = 1; v < 4; v++) shift[v - 1] += fine[0][q * m + o] * fine[v][q * m + o];
                    for (let v = 0; v < 3; v++) shift[v] = ring[v + 1][q] - shift[v] / (m * ring[0][q]);
                    for (let o = 0; o < m; o++) {
                        const k = q * m + o, c = row + k * sk, [x, y] = turns3[k], r = fine[0][k], vx = fine[1][k] + shift[0], vy = fine[2][k] + shift[1], vz = fine[3][k] + shift[2], flat = vx * x + vy * y;
                        rho[c] = r; mom[0][c] = r * (flat * sin + vz * cos); mom[1][c] = r * (flat * cos - vz * sin); mom[2][c] = r * (vy * x - vx * y); en[c] = fine[4][k];
                    }
                }
            }
        });
        images(B[2]); if (poles[0] || poles[1]) axial();
        rings.forEach((j, which) => { // what the averages took from the flow and the field
            const m = group[j], count = n[2] / m;
            for (let i = g[0]; i < g[0] + n[0]; i++) for (let q = 0; q < count; q++) {
                const first = at(i, j, g[2] + q * m), before = kept[which][(i - g[0]) * count + q];
                let after = 0, heat = 0;
                for (let o = 0; o < m; o++) { const c = first + o * sk, e = energies(c); energy[c] = e; after += e / m; heat += en[c] / m; }
                const more = before - after, give = heat + more > 0.5 * heat && eos.pressure(rho[first], heat) >= share * before ? more : 0;
                for (let o = 0; o < m; o++) { const c = first + o * sk; en[c] += energy[c] + give; }
            }
        });
    };

    // the largest stable step for the state as it is (its primitives up to date): the fastest signal crosses at most `courant` of
    // a cell along any axis, and at most twice that over all of them, Σ |v_d| / h_d + √Σ (c_d / h_d)². In the linear theory a
    // wave may cross 1.74 cells in 1D and 0.99 along each axis on the diagonal of a 3D grid; but beyond 0.7 the quartics
    // overshoot at shocks, and where the field holds thousands of times the pressure that is too much heat behind them. The flow
    // alone crosses at most `courant` over all the axes together, which matters where it runs obliquely and faster than the
    // waves: a dense clump carried so along a diagonal would else leave the thin gas beside it up to half too thin. The explicit
    // limit of conduction is kept for the stages of conduction of the step, with a little to spare: at the very edge of what they
    // carry they leave a wave two cells long as it is
    const spare = 1.02;
    let lastDiffusive = 0, stagesUsed = 0;
    const limit = () => {
        let fastest = 0, diffusive = 0;
        if (conduction) {
            // the explicit limit of conduction: 1 / (2 Σ D/h²), D = κ / c_v, κ that of the hottest of the cell and its neighbors, whose
            // heat may reach it within the step; and where the flux saturates the effective D/(1 + |q|/q_sat) of the limited flux (|q|
            // from the gradient along the field by central differences), so that a saturated cell no longer asks for the stages and the
            // short steps of the full Spitzer flux
            for (let c = 0; c < size; c++) temperature[c] = eos.temperature(rho[c], pr[c]) / heat.T0;
            each(...inner, (c, i, j, k) => {
                let sum = 0, T = temperature[c];
                for (let d = 0; d < 3; d++) if (active[d]) { sum += (nears(d, pick(d, i, j, k)) ? 1.5 : 1) / (size1(d, i, j, k) * (d === 2 ? group[j] : 1)) ** 2; T = Math.max(T, temperature[c - s[d]], temperature[c + s[d]]); }
                const k0 = heat.kappa * (trac ? Math.max(T, cutoff[c]) : T) ** 2.5;
                let rate = 2 * k0 / capacity(rho[c], temperature[c]) * sum;
                if (heat.saturation) {
                    const size2 = Math.hypot(cb[0][c], cb[1][c], cb[2][c]);
                    let along = 0;
                    for (let d = 0; d < 3; d++) if (active[d] && size2 > 0) along += cb[d][c] / size2 * (temperature[c + s[d]] - temperature[c - s[d]]) / straddle1(d, i, j, k);
                    rate /= 1 + k0 * (Math.abs(along) + (heat.reach ? T / heat.reach : 0)) / (heat.csat * rho[c] * T ** 1.5);
                }
                diffusive = Math.max(diffusive, rate);
            });
        }
        each(...inner, (c, i, j, k) => {
            let flow = 0, waves = 0;
            for (let d = 0; d < 3; d++) {
                if (!active[d]) continue;
                const cf = fastSpeed(eos.sound2(rho[c], pr[c]), cb[d][c] ** 2 / rho[c], (cb[(d + 1) % 3][c] ** 2 + cb[(d + 2) % 3][c] ** 2) / rho[c]), h = size1(d, i, j, k) * (d === 2 ? group[j] : 1);
                flow += Math.abs(vel[d][c]) / h; waves += (cf / h) ** 2;
                fastest = Math.max(fastest, (Math.abs(vel[d][c]) + cf) / h);
            }
            fastest = Math.max(fastest, flow, (flow + Math.sqrt(waves)) / 2);
        });
        const half = Math.floor((conduction?.stages ?? 0) / 2), ohmic = etaMax > 0 ? 0.45 / (etaMax * h.reduce((sum, v, d) => sum + (active[d] ? 1 / (v * v) : 0), 0)) : Infinity;
        lastDiffusive = diffusive *= spare;
        return Math.min(courant / fastest, diffusive ? (half * half + half) / diffusive : Infinity, ohmic);
    };

    // a heating that follows the lines of the field in a shell: { law (heating.js), every: how often it is made anew (code time), and what
    // shellLines takes }; its map is `radiation.heating.map`
    let begun = false, warm = start;
    const warming = () => { const { law, every, ...options } = radiation.heating.lines; radiation.heating.map = shellHeating(whole, radiation.units, law, options).heating; };
    const step = (dtMax = Infinity) => {
        if (passive) throw new Error('a passive core makes no steps');
        if (!begun) { begun = true; if (ohm.anomalous) etaMax = Math.max(etaMax, resistivityAt(time).stiff); } // (no step before the first tells how steep the resistivity is)
        if (radiation?.heating?.lines && time >= warm) { warming(); while (warm <= time) warm += radiation.heating.lines.every; }
        const dt = Math.min(dtMax, limit());
        ahead = time + dt;
        rho0.set(rho); en0.set(en);
        for (let q = 0; q < 3; q++) { mom0[q].set(mom[q]); B0[q].set(B[q]); }
        turns.forEach((_, turn) => stage(dt, turn));
        fill();
        primitives();
        if (resistive) resist(dt);
        if (trac) { fill(); primitives(); tracCutoff(time + dt); }
        if (conduction) diffuse(dt);
        if (radiation) { radiate(dt); fill(); primitives(); }
        time += dt;
        return dt;
    };

    // the state from a function of the position (x, y, z) → { rho, vx, vy, vz, p, bx, by, bz }, at cell centers (the field at
    // face centers; over a background, what is added to it); with `potential` (x, y, z) → [Ax, Ay, Az], the face field is its
    // curl by Stokes over each face (A at the middles of its edges), divergence-free to round-off
    const position = (i, j, k, o = [0.5, 0.5, 0.5]) => [place(0, i, o[0]), place(1, j, o[1]), place(2, k, o[2])];
    const set = (f, potential = null) => {
        for (let k = 0; k < N[2]; k++) for (let j = 0; j < N[1]; j++) for (let i = 0; i < N[0]; i++) {
            const c = at(i, j, k), w = f(...position(i, j, k));
            rho[c] = w.rho; mom[0][c] = w.rho * (w.vx ?? 0); mom[1][c] = w.rho * (w.vy ?? 0); mom[2][c] = w.rho * (w.vz ?? 0);
            for (let d = 0; d < 3; d++) {
                const name = ['bx', 'by', 'bz'][d];
                if (!active[d]) { B[d][c] = w[name] ?? 0; continue; }
                const d1 = (d + 1) % 3, d2 = (d + 2) % 3, o = [0.5, 0.5, 0.5];
                o[d] = 0;
                if (!potential) { B[d][c] = f(...position(i, j, k, o))[name] ?? 0; continue; }
                const A = (o1, o2) => { const q = [...o]; q[d1] = o1; q[d2] = o2; return potential(...position(i, j, k, q)); };
                let b = 0;
                if (ball) {
                    if (d === 1 && !ball.from[j]) continue;
                    if (active[d1]) b += ball.around(d, d1, A(1, 0.5)[d2], A(0, 0.5)[d2], i, j, k);
                    if (active[d2]) b -= ball.around(d, d2, A(0.5, 1)[d1], A(0.5, 0)[d1], i, j, k);
                    B[d][c] = b;
                    continue;
                }
                if (active[d1]) b += (A(1, 0.5)[d2] - A(0, 0.5)[d2]) / wide[d1][pick(d1, i, j, k)];
                if (active[d2]) b -= (A(0.5, 1)[d1] - A(0.5, 0)[d1]) / wide[d2][pick(d2, i, j, k)];
                B[d][c] = b;
            }
        }
        fill();
        primitives();
        for (let k = 0; k < N[2]; k++) for (let j = 0; j < N[1]; j++) for (let i = 0; i < N[0]; i++) {
            const c = at(i, j, k), w = f(...position(i, j, k)), bb = part[0][c] ** 2 + part[1][c] ** 2 + part[2][c] ** 2;
            en[c] = eos.energy(rho[c], w.p) + 0.5 * (mom[0][c] ** 2 + mom[1][c] ** 2 + mom[2][c] ** 2) / rho[c] + 0.5 * bb;
            if (keeps) keeps[c] = eos.energy(rho[c], w.p);
        }
        fill();
        primitives();
    };

    // another gas at rest in the field there is: ρ and p from arrays over the cells (those of the ghosts are not used)
    const refill = (density, pressure) => {
        each(...inner, c => {
            rho[c] = density[c];
            for (let q = 0; q < 3; q++) mom[q][c] = 0;
            en[c] = eos.energy(density[c], pressure[c]) + 0.5 * (part[0][c] ** 2 + part[1][c] ** 2 + part[2][c] ** 2);
        });
        fill();
        primitives();
    };

    // optically thin radiation and heating over dt in each active cell, implicitly: e(T) − e₀ = dt (H − f n_e n_H Λ(T)) by Newton's
    // method kept within [floor, the temperature the heating alone would give]. radiation: { units, floor (K), heating, losses }:
    // heating { rate (erg cm⁻³ s⁻¹), scale (code lengths, 0 for none), axis }, H = rate e^(−x_axis / scale); or { profile, axis },
    // profile[i] (erg cm⁻³ s⁻¹) in the i-th active cell along the axis; or { map }, map[c] in cell c — and with any of them
    // `added`: { map, from (code time) }, a map more from that time on; losses: the share f of the losses left in each cell (map[c],
    // else 1). Below a TRAC cutoff losses and heating both scaled by (T/T_c)^{5/2}
    const sources = (c, i, j, k, when) => { // [the heating, n_e n_H f] of a cell, per unit of time and over the unit of the rates
        const { units: u, heating: { rate = 0, scale = 0, axis = 1, profile = null, map = null, added = null } = {}, losses = null } = radiation;
        const at = pick(axis, i, j, k), n = rho[c] * u.n0;
        const heating = (map ? map[c] : profile ? profile[at - g[axis]] : scale > 0 ? rate * Math.exp(-middle[axis][at] / scale) : rate) + (added && when >= added.from ? added.map[c] : 0);
        return [heating / u.rate, (u.ne ?? 1) * n * n * (losses ? losses[c] : 1) / u.rate];
    };
    // what a cell that stands on a foot radiates over what its mean temperature gives (transition.js, `halfway`), as far as heat comes down
    // through it: where the field lies along the wall none does, and nothing makes the gas near the wall colder than that above
    const steeper = (c, at, cooling) => {
        const T = eos.temperature(rho[c], pr[c]);
        if (T <= 1.02 * region.T || !(cooling > 0)) return 1;
        let down = 0, part = 0;
        for (let d = 0; d < 3; d++) for (const way of [1, -1]) if (feet[d][way > 0 ? 0 : 1] && at[d] === (way > 0 ? g[d] : g[d] + n[d] - 1)) { const face = way > 0 ? c : c + s[d], up = aim(face, d, way); if (up) { const w = pour(face, d, way, T / heat.T0, up); down += w.plain * up * (ball ? ball.share(d, -way, ...at) : 1 / wide[d][at[d]]); part = Math.max(part, w.part); } }
        return 1 + (halfway(T)[1] * (1 + bend[1] * part * part) - 1) * Math.min(1, down / (cooling * losses(T)));
    };
    const radiate = dt => {
        const { floor: Tfloor = 2e4 } = radiation, when = time + dt; // (the time at the end of the step, as on the GPU)
        each(...inner, (c, i, j, k) => {
            const r = rho[c], kinetic = 0.5 * (mom[0][c] ** 2 + mom[1][c] ** 2 + mom[2][c] ** 2) / r;
            const magnetic = 0.5 * (part[0][c] ** 2 + part[1][c] ** 2 + part[2][c] ** 2), e0 = en[c] - kinetic - magnetic;
            const [heating, cooling] = sources(c, i, j, k, when), heat = heating * dt, cool = cooling * dt * (rooted && [i, j, k].some((at, d) => stands(d, at)) ? steeper(c, [i, j, k], cooling) : 1);
            const Tc = trac ? cutoff[c] * trac.T0 : 0; // TRAC: H − n²Λ scaled by (T/T_c)^{5/2} below the cutoff
            const f = T => {
                let q = 0;
                while (T > tops[q]) q++;
                const L = chis[q] * T ** alphas[q], slope = (eos.energyT(r, T * 1.000001) - eos.energyT(r, T)) / (T * 1e-6), sc = T < Tc ? (T / Tc) ** 2.5 : 1, net = heat - cool * L;
                return [eos.energyT(r, T) - e0 - sc * net, slope - (T < Tc ? 2.5 * sc / T : 0) * net + sc * cool * L * alphas[q] / T];
            };
            let lo = Tfloor, hi = Math.max(eos.temperature(r, pr[c]), Tfloor) * (1 + heat / Math.max(e0, 1e-300)) + Tfloor, T = Math.min(Math.max(eos.temperature(r, pr[c]), lo), hi);
            if (f(lo)[0] >= 0) T = lo;
            else {
                while (f(hi)[0] < 0) hi *= 2;
                for (let it = 0; it < 50; it++) {
                    const [value, slope] = f(T);
                    if (value > 0) hi = T; else lo = T;
                    let next = T - value / slope;
                    if (!(next > lo && next < hi)) next = 0.5 * (lo + hi);
                    if (Math.abs(next - T) < 1e-10 * T) { T = next; break; }
                    T = next;
                }
            }
            en[c] = eos.energyT(r, T) + kinetic + magnetic;
        });
    };

    // conduction: κ in code units (κ₀ T₀^(7/2) / (L₀ p₀ v₀) times T'^(5/2), T' = T / T₀) and the saturated flux, 0.4 n_e k T
    // (2kT / π m_e)^(1/2) (Cowie & McKee 1977), in units of p₀ v₀. In thin hot plasma, where the electrons fly farther than the
    // structure is long, Spitzer's κ means nothing even at a gradient too small to saturate the flux, but would hold the step down:
    // with `reach` (a length) the flux saturates as if the temperature fell off over no more than that. conduction: { units,
    // coefficient (κ₀, cgs), stages, saturation, reach }
    const heat = conduction && (() => {
        const u = conduction.units, kappa0 = conduction.coefficient ?? 1e-6;
        return { T0: u.temperature, kappa: kappa0 * u.temperature ** 3.5 / (u.length * u.pressure * u.velocity), saturation: conduction.saturation !== false, reach: conduction.reach ?? 0,
            csat: 0.4 * (u.ne ?? 1) * u.n0 * boltzmann * u.temperature * Math.sqrt(2 * boltzmann * u.temperature / (Math.PI * 9.1093837e-28)) / (u.pressure * u.velocity), // q_sat = csat ρ T'^(3/2)
            saturated: (r, T) => 0.4 * r * (u.ne ?? 1) * u.n0 * boltzmann * T * u.temperature * Math.sqrt(2 * boltzmann * T * u.temperature / (Math.PI * 9.1093837e-28)) / (u.pressure * u.velocity) };
    })();
    if (conduction && !(conduction.stages >= 2)) throw new Error('conduction takes two halves a step, of a stage each at least: `stages` of 2 or more');
    const temperature = working(), Y0 = working(), change = working();

    // TRAC (Johnston & Bradshaw 2019; Johnston et al. 2020) along every field line, as thread.js has it along its one line: below
    // the cutoff T_c — the hottest temperature at which the grid fails to put two cells across T/|b·∇T|, at most `fraction` (a
    // fifth) of the line's hottest, never below `floor` — κ stays κ(T_c) and the losses and the heating are scaled by
    // (T/T_c)^{5/2}, which spreads an unresolved transition region over the grid without changing the energy it passes on. The
    // lines: in a 1D column the column itself; in a plane (x, y) with z invariant the contours of A_z (A_z at the corners summed
    // up from the field, the cells binned by A_z in bins fixed at the first call; two lines mirror to each other share a bin).
    // The cutoff of each cell, in T₀, from the state after the hydrodynamic and resistive parts of a step: conduction and
    // radiation use it in that step, the limit of the next. conduction.trac: true or { fraction, floor (K, else the radiation's
    // floor) } In 3D there is no such shortcut to the lines, and with { local: true } each cell finds a cutoff of its own from
    // what is in it alone (Johnston et al. 2021): the κ′ at which the gradient that carries the enthalpy of the flow along the
    // field and what the losses take beyond the heating, dT/ds = (a + √(a² + 4 (κ/T) (n²Λ − H))) / (2κ/T) with a = (5/2) (p/T)
    // |v∥|, would spread T over two cells, κ′ = ℓ (a + √(a² + 4 (κ/T) (n²Λ − H))), ℓ the way through the cell along the field;
    // where the temperature is spread over more than four cells already, without the flow. The cutoff is the temperature whose κ
    // is κ′, if that is above the cell's own
    const trac = heat && conduction.trac ? { fraction: conduction.trac.fraction ?? 0.2, floor: (conduction.trac.floor ?? radiation?.floor ?? 2e4) / heat.T0, T0: heat.T0, local: !!conduction.trac.local } : null;
    const cutoff = working(), binOf = new Int32Array(passive ? 0 : size);
    const plane = active[0] && active[1] && !active[2], column = active.filter(Boolean).length === 1;
    if (trac && !trac.local && !plane && !column) throw new Error('TRAC along lines needs a 1D column or a plane (x, y) with z invariant: use { local: true }');
    if (trac?.local && !radiation) throw new Error('the local TRAC needs the losses');
    if (ball && trac && !trac.local && !column) throw new Error('in a shell TRAC goes cell by cell: { local: true }');
    if (trac && !trac.local && plane && background) throw new Error('TRAC finds the field lines of a plane from the whole field: no background');
    const corners = trac && !trac.local && plane ? new Float64Array((n[0] + 1) * (n[1] + 1)) : null;
    let bins = null; // { lo, width, count } of A_z, code units
    const localCutoff = when => each(...inner, (c, i, j, k) => {
        const T = temperature[c], size2 = Math.hypot(cb[0][c], cb[1][c], cb[2][c]);
        cutoff[c] = T;
        if (!(size2 > 0) || T <= 1.001 * trac.floor) return;
        let along = 0, inverse = 0, flow = 0;
        for (let d = 0; d < 3; d++) {
            const b = cb[d][c] / size2, at = pick(d, i, j, k);
            flow += b * vel[d][c];
            if (!active[d]) continue;
            along += b * (temperature[c + s[d]] - temperature[c - s[d]]) / straddle1(d, i, j, k);
            inverse += (b / size1(d, i, j, k)) ** 2;
        }
        if (!(inverse > 0)) return;
        const way = 1 / Math.sqrt(inverse), [heating, cooling] = sources(c, i, j, k, when);
        let q = 0;
        while (T * trac.T0 > tops[q]) q++;
        const lost = Math.max(0, cooling * chis[q] * (T * trac.T0) ** alphas[q] - heating), a = way * Math.abs(along) < 0.25 * T ? 0 : 2.5 * pr[c] / T * Math.abs(flow);
        cutoff[c] = Math.max(T, (way * (a + Math.sqrt(a * a + 4 * heat.kappa * T ** 1.5 * lost)) / heat.kappa) ** 0.4);
    });
    const tracCutoff = (when = time) => {
        for (let c = 0; c < size; c++) temperature[c] = eos.temperature(rho[c], pr[c]) / heat.T0;
        if (trac.local) { localCutoff(when); images(cutoff); return; }
        const w = n[0] + 1;
        if (plane) { // A_z at the corners: along the bottom from B_y, then up each column from B_x
            let a = 0;
            corners[0] = 0;
            for (let i = 0; i < n[0]; i++) { a -= B[1][at(g[0] + i, g[1], 0)] * wide[0][g[0] + i]; corners[i + 1] = a; }
            for (let j = 0; j < n[1]; j++) for (let i = 0; i <= n[0]; i++) corners[(j + 1) * w + i] = corners[j * w + i] + B[0][at(g[0] + i, g[1] + j, 0)] * wide[1][g[1] + j];
            if (!bins) {
                let lo = Infinity, hi = -Infinity;
                for (const v of corners) { lo = Math.min(lo, v); hi = Math.max(hi, v); }
                const span = Math.max(hi - lo, 1e-30), count = 4 * Math.max(n[0], n[1]);
                bins = { lo: lo - 0.05 * span, width: 1.1 * span / count, count };
            }
        }
        const count = plane ? bins.count : 1, cut = new Float64Array(count), peak = new Float64Array(count);
        each(...inner, (c, ci, cj, ck) => {
            const T = temperature[c], size2 = Math.hypot(cb[0][c], cb[1][c], cb[2][c]);
            let along = 0, inverse = 0;
            for (let d = 0; d < 3; d++) {
                if (!active[d] || !(size2 > 0)) continue;
                const b = cb[d][c] / size2, at = pick(d, ci, cj, ck);
                along += b * (temperature[c + s[d]] - temperature[c - s[d]]) / straddle[d][at];
                inverse += (b / wide[d][at]) ** 2;
            }
            const jump = inverse > 0 ? Math.abs(along) / Math.sqrt(inverse) : 0; // the change of T across the cell along the field
            let k = 0;
            if (plane) {
                const i = ci - g[0], j = cj - g[1];
                const A = 0.25 * (corners[j * w + i] + corners[j * w + i + 1] + corners[(j + 1) * w + i] + corners[(j + 1) * w + i + 1]);
                k = Math.min(count - 1, Math.max(0, Math.floor((A - bins.lo) / bins.width)));
            }
            binOf[c] = k;
            if (jump > 0.5 * T) cut[k] = Math.max(cut[k], T + 0.5 * jump);
            peak[k] = Math.max(peak[k], T);
        });
        each(...inner, c => { const k = binOf[c]; cutoff[c] = Math.min(Math.max(cut[k], trac.floor), Math.max(trac.fraction * peak[k], trac.floor)); });
        images(cutoff);
    };

    // Stage j of one half of conduction, RKL1 written by what passes the faces: with q the heat flux of the state as it is
    // (ghosts and primitives refreshed here) and w the time that a stage of weight one spans, a face has sent Q_j = Q_{j−1} + (2j
    // − 1) w q since the half began, and the cells gain −∇·Q_j / j by the stage. Two rules go with it, for κ follows T as steeply
    // as T^(5/2). No face conducts better than the stages carry, c_v / (2 w Σ 1/h²) of either cell beside it: their number was
    // chosen for the state at the start of the step, and a flow that presses plasma together may heat it past that within the
    // step. And a face whose sum has come to run from the cold to the hot side, having sent more than the two could even out,
    // starts it anew: or a hot spot a cell or two wide would fall under its surroundings, and under zero. Not where T changes
    // along the field by less than a fifth over a cell, for what is smoother than that the stages even out as fast as they do by
    // overshooting; nor at that bound, where κ does not follow T and is never higher: RKL1 makes no new extremes there by itself,
    // and a sum begun anew would. (The rule judges by T as the stage begins: a spot with sharp edges at the pressure of the
    // plasma around it, some five times hotter if it is one cell wide, ten to fifteen if two or three, may still fall under that
    // in a step of an unlucky length, and comes back in the next ones)
    const capacity = (r, T) => (eos.energyT(r, heat.T0 * T * 1.000001) - eos.energyT(r, heat.T0 * T)) / (T * 1e-6); // c_v per volume, for T in T₀
    const sent = workings(), gain = working(), bears = working(), bare = working();
    const stock = heat && rings.length ? working() : null; // the heat of the cells in groups as a half of the step begins
    const conduct = (stage, w) => {
        fill();
        for (let c = 0; c < size; c++) bare[c] = Math.max(rho[c], floor.rho); // (what the Alfvén floor adds to a ghost must not cool it: the cells have it already)
        primitives();
        for (let c = 0; c < size; c++) temperature[c] = eos.temperature(bare[c], pr[c]) / heat.T0;
        each(...widened(1, -1), (c, i, j, k) => {
            let sum = 0;
            for (let d = 0; d < 3; d++) if (active[d]) sum += (nears(d, pick(d, i, j, k)) ? 1.5 : 1) / (size1(d, i, j, k) * (d === 2 ? group[j] : 1)) ** 2; // (half the way to a foot; the cells of a group as one)
            bears[c] = capacity(bare[c], temperature[c]) / (2 * spare * w * sum);
        });
        each(...inner, c => { gain[c] = 0; });
        for (let d = 0; d < 3; d++) {
            if (!active[d]) continue;
            const sd = s[d], others = [0, 1, 2].filter(e => e !== d && active[e]), range = inner.map((r, q) => q === d ? [r[0], r[1] + 1] : r);
            each(range[0], range[1], range[2], (c, ci, cj, ck) => {
                const m = c - sd, T = temperature, b = [0, 0, 0], own = pick(d, ci, cj, ck);
                if ((feet[d][0] && own === g[d]) || (feet[d][1] && own === g[d] + n[d])) { // into a foot
                    const way = own === g[d] ? 1 : -1, cell = way > 0 ? c : m, up = aim(c, d, way), width = wide[d][way > 0 ? own : own - 1];
                    if (!up) { sent[d][c] = 0; return; }
                    const { rest, warm } = pour(c, d, way, T[cell], up), q = Math.min(reaching(rest, warm, passed[d].through[c])[0], passed[d].spends[c]), above = T[cell] - region.T / heat.T0;
                    const down = Math.min(q * up, bears[cell] * 2 * Math.abs(above) / width * up * up), room = stage * width * capacity(rho[cell], T[cell]) * Math.max(0, T[cell] - (radiation.floor ?? 2e4) / heat.T0); // (no more than the stages carry, nor than what the cell has)
                    const Q = way * Math.max(way * (stage > 1 ? sent[d][c] : 0) - (2 * stage - 1) * w * down, -room);
                    sent[d][c] = Q;
                    gain[cell] += way * Q / stage * (ball ? ball.share(d, -way, ...rowOf(cell)) : 1 / width);
                    return;
                }
                b[d] = B[d][c];
                for (let e = 0; e < 3; e++) { if (e !== d) b[e] = 0.5 * (part[e][m] + part[e][c]); if (background) b[e] += steady.face[d][e][c]; }
                const size2 = Math.hypot(b[0], b[1], b[2]);
                if (!(size2 > 0)) return;
                // around a pole the heat goes along φ from group to group, by the temperatures in their middles
                const many = d === 2 ? group[cj] : 1;
                if (many > 1 && (ck - g[2]) % many) { sent[d][c] = 0; return; }
                const mean = c => 0.5 * (T[c + (many / 2 - 1) * sd] + T[c + many / 2 * sd]); let [Tm, Tc] = many > 1 ? [mean(ck === g[2] ? c + (n[2] - many) * sd : c - many * sd), mean(ck === g[2] + n[2] ? c - n[2] * sd : c)] : [T[m], T[c]], way = gap1(d, ci, cj, ck) * many;
                if (fed[d] && ((fed[d][0] && own === g[d]) || (fed[d][1] && own === g[d] + n[d]))) { const wall = eos.temperature(reservoir.rho(lows[0][own]), reservoir.p(lows[0][own])) / heat.T0; if (own === g[d]) { Tm = wall; way = 0.5 * wide[d][own]; } else { Tc = wall; way = 0.5 * wide[d][own - 1]; } }
                let along = b[d] / size2 * (Tc - Tm) / way;
                for (const e of others) { // the transverse gradient at the face, limited twice (Sharma & Hammett 2007)
                    const se = s[e], i = pick(e, ci, cj, ck), at = (q, by) => limit2((T[q] - T[q - se]) / (by * gap[e][i]), (T[q + se] - T[q]) / (by * gap[e][i + 1]));
                    along += b[e] / size2 * limit2(at(m, ball ? ball.scale(e, d ? ci : ci - 1, d === 1 ? cj - 1 : cj) : 1), at(c, ball ? ball.scale(e, ci, cj) : 1)); // (each by the lengths of its own cell)
                }
                const Tf = 0.5 * (Tm + Tc), across = b[d] / size2 * along; // (of the gradient along the field what points across the face)
                const most = Math.min(bears[m], bears[c]);
                let k = heat.kappa * (trac ? Math.max(Tf, cutoff[m], cutoff[c]) : Tf) ** 2.5;
                if (heat.saturation) k /= 1 + k * (Math.abs(along) + (heat.reach ? Tf / heat.reach : 0)) / heat.saturated(0.5 * (bare[m] + bare[c]), Tf); // (the flux along the field saturates, whatever part of it the face sees)
                let Q = (stage > 1 ? sent[d][c] : 0) - (2 * stage - 1) * w * Math.min(k, most) * across;
                if (Q * across > 0 && Math.abs(along) * way > Tf / 5 && k < most) Q = 0;
                sent[d][c] = Q;
                if (ball) { gain[c] += Q / stage * ball.share(d, -1, ci, cj, ck); gain[m] -= Q / stage * ball.share(d, 1, d === 0 ? ci - 1 : ci, d === 1 ? cj - 1 : cj, d === 2 ? ck - 1 : ck); return; }
                gain[c] += Q / stage / wide[d][own]; // the low face of c, the high face of m
                gain[m] -= Q / stage / wide[d][own - 1];
            });
        }
        if (stage === 1) for (const j of rings) for (let i = g[0]; i < g[0] + n[0]; i++) for (let k = g[2]; k < g[2] + n[2]; k++) { const c = at(i, j, k); stock[c] = eos.energy(rho[c], pr[c]); }
        for (const j of rings) for (let i = g[0]; i < g[0] + n[0]; i++) for (let q = 0; q < n[2]; q += group[j]) { // the cells of a group gain or lose each by the heat that it began with, so that none loses more than it has
            const first = at(i, j, g[2] + q);
            let sum = 0, all = 0;
            for (let o = 0; o < group[j]; o++) { sum += gain[first + o * s[2]]; all += stock[first + o * s[2]]; }
            for (let o = 0; o < group[j]; o++) gain[first + o * s[2]] = sum * stock[first + o * s[2]] / all;
        }
    };

    // conduction over dt in two halves, each by RKL1 (Meyer, Balsara & Aslam 2012, 2014) in s stages over τ = dt/2, the fewest that
    // carry it, (s² + s)/2 explicit limits (at most half of `stages`, which the step was kept within): Y_j = μ_j (Y_{j−1} + w L(Y_{j−1})) +
    // ν_j Y_{j−2} with μ_j = (2j − 1)/j, ν_j = (1 − j)/j and w = 2τ/(s² + s), the same as Y_j = Y_{j−1} − ∇·Q_j/j in `conduct`. Of what
    // conduction should even out many times over within the step this leaves a twentieth on average and about a sixth at most (more
    // of a wave two cells long, in a column, where the stages are few and just carry the step); RKL2, of the second order and as many
    // stages in one piece, left half of everything. The stages sum up the change since Y₀ and not the energy itself, for that is the total one,
    // and a rounding of it is one of the magnetic energy, at low β many times the thermal (in float32 on the GPU, 128 stages on it
    // took a static corona at β = 0.02 down by a fifth in a thousand steps)
    const diffuse = dt => {
        const S = Math.min(Math.floor(conduction.stages / 2), Math.max(1, Math.ceil((-1 + Math.sqrt(1 + 4 * dt * lastDiffusive * (1 - 1e-12))) / 2)));
        stagesUsed = 2 * S;
        for (let half = 0; half < 2; half++) {
            for (let j = 1; j <= S; j++) {
                conduct(j, dt / (S * S + S));
                if (j === 1) { Y0.set(en); change.fill(0); }
                each(...inner, c => { change[c] += gain[c]; en[c] = Y0[c] + change[c]; });
            }
        }
        fill();
        primitives();
    };

    // resistivity η per cell, as in Yokoyama & Shibata (2001) and Ruan, Xia & Keppens (2020): a uniform part; a trigger that places
    // the first X point, η₀ (2(r/R)³ − 3(r/R)² + 1) within R of `center` until the time `until`; and from the time `from` an anomalous
    // part switched on by the current, coefficient (v_d/v_c − 1) up to `max` once the drift speed v_d, |J|/ρ in code units, passes
    // `threshold` = v_c, weighted by exp(−((x_axis − center)/scale)²) if `height` = { axis, center, scale } is given; with `drift`
    // false |J| itself stands in place of v_d, so that sheets of the same field are held at the same thickness, B/v_c, whatever their
    // density. `resistivity` is a number (uniform) or { uniform, trigger: { eta, center, radius, until }, anomalous: { coefficient,
    // threshold, max, from, height, drift } } in code units; |J| at the cell centers from the cell field
    const ohm = typeof resistivity === 'number' ? { uniform: resistivity } : resistivity;
    const resistive = !!(ohm.uniform || ohm.anomalous || ohm.trigger);
    if (ball && resistive) throw new Error('a shell knows no resistivity yet');
    const eta = working();
    // what the last resistive step tells the next one's limit: the largest η, and with it a quarter of J ∂η/∂J where the current
    // sets it, for ηJ grows steeper than η there and near the threshold η alone, next to nothing, would let the step overshoot it
    // and come back (a quarter: η follows the current at cell centers, blind to what alternates from cell to cell)
    let etaMax = (ohm.uniform ?? 0) + (ohm.trigger?.eta ?? 0);
    // in a plane, ∫ηJ_z dt on every edge along z since the start: what the resistivity has added to −A_z there. (ηJ_z itself, read now
    // and then, would not do: it is highest at the end of a long step, which has let the flow thin the sheet, and lowest in one cut short)
    const tally = resistive && active[0] && active[1] && !active[2] ? working() : null;
    const resistivityAt = when => {
        let top = 0, stiff = 0;
        each(...widened(1, -1), (c, i, j, k) => {
            const x = d => middle[d][pick(d, i, j, k)];
            const slope = (q, a) => active[a] ? (part[q][c + s[a]] - part[q][c - s[a]]) / straddle[a][pick(a, i, j, k)] : 0; // ∂B_q/∂x_a
            let value = ohm.uniform ?? 0, coming = 0;
            const anomalous = ohm.anomalous;
            if (anomalous) {
                const drift = Math.hypot(slope(2, 1) - slope(1, 2), slope(0, 2) - slope(2, 0), slope(1, 0) - slope(0, 1)) / (anomalous.drift === false ? 1 : rho[c]);
                if (drift > anomalous.threshold) {
                    const height = anomalous.height ? Math.exp(-(((x(anomalous.height.axis) - anomalous.height.center) / anomalous.height.scale) ** 2)) : 1;
                    const grown = Math.min(anomalous.max, anomalous.coefficient * (drift / anomalous.threshold - 1) * height), steep = grown < anomalous.max ? anomalous.coefficient * drift / anomalous.threshold * height : 0; // J ∂η/∂J
                    if (when >= (anomalous.from ?? 0)) { value += grown; coming = steep / 4; } else coming = grown + steep / 4; // (before its time it bounds the step already, or the one that crosses it would be too long)
                }
            }
            if (ohm.trigger && when < ohm.trigger.until) {
                let r2 = 0;
                for (let d = 0; d < 3; d++) if (active[d]) r2 += (x(d) - (ohm.trigger.center[d] ?? 0)) ** 2;
                const r = Math.sqrt(r2) / ohm.trigger.radius;
                if (r < 1) value += ohm.trigger.eta * (1 - r) ** 2 * (1 + 2 * r); // 2r³ − 3r² + 1
            }
            eta[c] = value;
            top = Math.max(top, value);
            stiff = Math.max(stiff, value + coming);
        });
        return { top, stiff };
    };

    // resistivity over dt, explicitly: J on the edges, E = ηJ there (η the mean of the cells around the edge), the faces by Stokes,
    // the field components kept at cell centers by their fluxes (∂B/∂t = −∇×E), the energy by −∇·(E × B) with E and B at the face
    // centers; on a conducting boundary no tangential E
    const J = workings(), Fq = workings();
    const resist = dt => {
        fill();
        primitives();
        etaMax = resistivityAt(time + dt).stiff;
        const component = (q, c) => B[q][c]; // a face value in an active direction, the cell value in another
        for (let e = 0; e < 3; e++) {
            const a = (e + 1) % 3, b = (e + 2) % 3, range = inner.map((r, q) => q === a || q === b ? (active[q] ? [r[0], r[1] + 1] : r) : r);
            each(range[0], range[1], range[2], (c, i, j, k) => {
                const current = (active[a] ? (component(b, c) - component(b, c - s[a])) / gap[a][pick(a, i, j, k)] : 0) - (active[b] ? (component(a, c) - component(a, c - s[b])) / gap[b][pick(b, i, j, k)] : 0);
                let sum = eta[c], count = 1;
                if (active[a]) { sum += eta[c - s[a]]; count++; }
                if (active[b]) { sum += eta[c - s[b]]; count++; }
                if (active[a] && active[b]) { sum += eta[c - s[a] - s[b]]; count++; }
                J[e][c] = sum / count * current;
            });
            for (const d of [a, b]) if (active[d]) each(...range.map((r, q) => q === d ? [0, 1] : r), c => {
                if (conducting(ends[d][0])) J[e][c + g[d] * s[d]] = 0;
                if (conducting(ends[d][1])) J[e][c + (g[d] + n[d]) * s[d]] = 0;
            });
            if (tally && e === 2) each(...range, c => { tally[c] += dt * J[2][c]; });
        }
        // the energy flux across the faces of each direction, (E × B)_d at the face center
        for (let d = 0; d < 3; d++) {
            if (!active[d]) continue;
            const t1 = (d + 1) % 3, t2 = (d + 2) % 3, range = inner.map((r, q) => q === d ? [r[0], r[1] + 1] : r);
            each(range[0], range[1], range[2], c => {
                const j1 = active[t2] ? 0.5 * (J[t1][c] + J[t1][c + s[t2]]) : J[t1][c], j2 = active[t1] ? 0.5 * (J[t2][c] + J[t2][c + s[t1]]) : J[t2][c];
                const b1 = 0.5 * (part[t1][c - s[d]] + part[t1][c]), b2 = 0.5 * (part[t2][c - s[d]] + part[t2][c]);
                Fq[d][c] = j1 * b2 - j2 * b1;
            });
        }
        each(...inner, (c, i, j, k) => {
            for (let d = 0; d < 3; d++) if (active[d]) en[c] -= dt * (Fq[d][c + s[d]] - Fq[d][c]) / wide[d][pick(d, i, j, k)];
            for (let q = 0; q < 3; q++) { // a component at cell centers: ∂B_q/∂t = −(∇ × E)_q
                if (active[q]) continue;
                const q1 = (q + 1) % 3, q2 = (q + 2) % 3;
                let curl = 0;
                if (active[q1]) curl += (J[q2][c + s[q1]] - J[q2][c]) / wide[q1][pick(q1, i, j, k)];
                if (active[q2]) curl -= (J[q1][c + s[q2]] - J[q1][c]) / wide[q2][pick(q2, i, j, k)];
                B[q][c] -= dt * curl;
            }
        });
        for (let d = 0; d < 3; d++) {
            if (!active[d]) continue;
            const d1 = (d + 1) % 3, d2 = (d + 2) % 3, range = inner.map((r, q) => q === d ? [r[0], r[1] + 1] : r);
            each(range[0], range[1], range[2], (c, i, j, k) => {
                let curl = 0;
                if (active[d1]) curl += (J[d2][c + s[d1]] - J[d2][c]) / wide[d1][pick(d1, i, j, k)];
                if (active[d2]) curl -= (J[d1][c + s[d2]] - J[d1][c]) / wide[d2][pick(d2, i, j, k)];
                B[d][c] -= dt * curl;
            });
        }
        fill();
        primitives();
    };

    // the largest |∇·B| over the active cells, in units of |B| / h
    const divergence = () => {
        let worst = 0, scale = 0;
        each(...inner, (c, i, j, k) => {
            let div = 0;
            for (let d = 0; d < 3; d++) if (active[d]) div += ball ? ball.net(d, B[d][c + s[d]], B[d][c], i, j, k) : (B[d][c + s[d]] - B[d][c]) / wide[d][pick(d, i, j, k)];
            worst = Math.max(worst, Math.abs(div));
            scale = Math.max(scale, Math.hypot(cb[0][c], cb[1][c], cb[2][c]));
        });
        return worst * Math.min(...h.filter((_, d) => active[d])) / (scale || 1);
    };

    // sums over the active cells of a function of the cell (c) times the cell volume
    const total = f => { let sum = 0; if (ball) { each(...inner, (c, i, j, k) => { sum += f(c, i, j, k) * ball.volume(i, j, k); }); return sum; } each(...inner, (c, i, j, k) => { sum += f(c) * (wide[0][i] / h[0]) * (wide[1][j] / h[1]) * (wide[2][k] / h[2]); }); return sum * h[0] * h[1] * h[2]; };

    if (background?.faces) { // its ghosts are those that the boundaries give a field of the state; along a face it is the mean of the two cells beside it
        for (let d = 0; d < 3; d++) B[d].set(background.faces[d]);
        rho.fill(1); en.fill(1);
        fill();
        each(...all, c => { for (let q = 0; q < 3; q++) steady.center[q][c] = active[q] ? centered(B[q], q, c) : B[q][c]; });
        for (let d = 0; d < 3; d++) if (steady.face[d]) each(...[0, 1, 2].map(q => q === d ? [1, N[q]] : [0, N[q]]), c => { for (let q = 0; q < 3; q++) steady.face[d][q][c] = q === d ? B[d][c] : 0.5 * (steady.center[q][c - s[d]] + steady.center[q][c]); });
        steady.normal = B.map(a => Float32Array.from(a));
        for (const a of [rho, en, ...mom, ...B]) a.fill(0);
    }

    const whole = {
        n, h, g, N, s, at, active, widths, wide, middle, lows, sphere: ball, rotation, poles, rings, group, reservoir, pull, background, steady, part, rho, mom, en, B, cb, vel, pr, eos, boundary, courant, limiter, floor, size, gravity, fall, weight, friction, radiation, conduction, heat, resistivity, ohm, eta, tally, open, share,
        foot: region || null, // the transition region under a `foot`, if the corona stands on one
        diffuse, limit,
        step, set, refill, divergence, total, primitives, fill,
        get time() { return time; },
        get etaMax() { return etaMax; }, // what bounds the next step
        resistivityAt, // η of every cell into `eta` for the state as it is (primitives up to date) at a time: { top (the largest), stiff (as etaMax) }
        get stages() { return stagesUsed; }, // the stages of conduction of the last step
        get mended() { return mended; }, // the cells, stage by stage, that the first order had to step in for
        trac, cutoff, tracCutoff, get tracBins() { return bins; }, // TRAC: its settings, the cutoff of each cell (T₀), its update, the bins of A_z
        // the value of a cell-centered array at active cell (i, j, k), counted from 0
        value: (a, i, j = 0, k = 0) => a[at(i + g[0], j + g[1], k + g[2])],
    };
    return whole;
};
