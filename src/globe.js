import { G, Mm, k, mp } from './constants.js';
import { axis } from './axis.js';
import { remap } from './corona.js';
import { ideal } from './eos.js';
import { brightness, sampler } from './globe-views.js';
import { mhd } from './mhd.js';
import { potential } from './potential.js';
import { shellLines } from './shell-lines.js';
import { losses } from './thread.js';
import { halfway } from './transition.js';
import { units } from './units.js';

// The corona of the whole star and its wind (stage 6) on the MHD core: a shell from the top of the transition region (`foot`) to where the wind
// has long left the star behind, over the poles, in the frame that turns with the star, on a map of the photosphere. The potential field of
// that map is split off; the run starts from the field drawn out straight beyond a source surface and from a wind of one temperature, and the
// heat that the law of heating (heating.js) sends up every line, anew as the lines move, makes of it the corona and the wind that the star has

// the radii of the shell's cells: some `base` cm high over the surface, growing by `growth` of the way out, with a face at the source surface
const radii = ({ base, growth }, source, top, R) => {
    const inner = axis({ low: 1, high: source, zones: [{ to: 1, cell: base / R }], growth });
    return [...inner, ...axis({ low: source, high: top, zones: [{ to: source, cell: inner.at(-1) }], growth })];
};

// a map averaged around the axis (B_r by rows, G) with field of both signs laid over it in rings, the small-scale field that it lacks as a star
// has it that is the same all around its axis: sin(180 λ/width) of the latitude λ from pole to pole, `field` G strong on average, each row getting
// the mean over it. With 180/width an even number 2q the rings bring no net flux and nothing large: what they are made of begins at l = 2q − 1
export const ringed = (map, { field, width }) => {
    const rows = map.length, w = 180 / width, sum = y => -0.5 * (Math.cos((w - 1) * y) / (w - 1) + Math.cos((w + 1) * y) / (w + 1)); // ∫ sin(wλ) cos λ dλ
    if (Math.abs(w / 2 - Math.round(w / 2)) > 1e-9) throw new Error(`rings ${width}° wide do not go into a quarter of a turn`);
    return Float64Array.from(map, (b, j) => { const up = Math.PI * (0.5 - j / rows), down = Math.PI * (0.5 - (j + 1) / rows); return b + field * Math.PI / 2 * (sum(up) - sum(down)) / (Math.sin(up) - Math.sin(down)); });
};

// B_r (G) of a map of stage 1 on the rows and columns of the shell, each cell the mean of what it covers, without a net flux; for a shell
// of one cell in longitude the mean around the axis
export const onShell = (field, sphere, [, rows, columns]) => {
    const np = Math.max(columns ?? 1, 1), sFace = Float64Array.from({ length: rows + 1 }, (_, j) => j === 0 ? 1 : j === rows ? -1 : Math.cos(Math.PI * j / rows)), out = remap(field, sphere, { ns: rows, np, sFace });
    let net = 0;
    for (let j = 0; j < rows; j++) for (let q = 0; q < np; q++) net += out[j * np + q] * (sFace[j] - sFace[j + 1]) / (2 * np);
    return out.map(v => v - net);
};

// the wind of one temperature (Parker 1958) in units of the sound a and of the radius r_c = GM/2a² where it reaches it: v at x = r/r_c
const isothermal = x => {
    const want = 4 * Math.log(x) + 4 / x - 3; // v² − ln v²
    let lo = x < 1 ? 1e-9 : 1, hi = x < 1 ? 1 : 40;
    for (let q = 0; q < 100; q++) { const v = x < 1 ? Math.sqrt(lo * hi) : (lo + hi) / 2, more = v * v - 2 * Math.log(v) > want; if (more === (x < 1)) lo = v; else hi = v; }
    return (lo + hi) / 2;
};

// cfg: the block `globe` of config.json; star: { M, R, frame } (star.js); law: heating(…); map: onShell(…); passive: for the GPU to work on; from:
// the core of a star that is the same all around its axis, which has settled: then this one starts from its gas and its field, with what hangs
// on the longitude in the field of its own map beside them → { m: the core, set up, u: its units, map, potential: the unsigned flux (Mx) that
// the field drawn out straight beyond the source surface lets out }
export const globe = (cfg, star, law, map, { passive = true, from = null } = {}) => {
    const { M, R, frame } = star, { cells, top, source, start, conduction, heating, alfven } = cfg;
    const u = units({ length: R, density: 1e8 * mp, temperature: 1e6 }), g = G * M / R ** 2, widths = [radii({ base: cells.base * Mm, growth: cells.growth }, source, top, R)];
    const make = background => mhd({
        cells: [widths[0].length, cells.colatitude, ...(cells.longitude > 1 ? [cells.longitude] : [])], widths, extent: [0, Math.PI, 2 * Math.PI], sphere: [1, 0, 0], boundary: [['foot', 'outflow'], 'pole', 'periodic'],
        gravity: [-g / (u.velocity / u.time), 0, 0], rotation: frame * u.time, eos: ideal({ T0: u.temperature }), background, passive,
        floor: { rho: 1e-8, p: 1e-10, alfven: alfven * 1e5 / u.velocity },
        conduction: { units: u, coefficient: conduction.coefficient, saturation: conduction.saturation, stages: conduction.stages, upright: true }, // (as the law gives the foot of a line the heat of all the surface that its flux comes out of)
        radiation: { units: u, floor: 2e4, heating: { map: new Float64Array(1), lines: { law, every: heating.every * 60 / u.time, base: 1, far: heating.far * top, step: heating.step, most: 2000 } } },
    });
    const bare = make(null), far = potential(bare, map).map(a => a.map(v => v / u.field)), near = potential(bare, map, { source }).map(a => a.map(v => v / u.field)), m = make({ faces: far });
    const a = Math.sqrt(2 * k * start.temperature * 1e6 / mp), critical = G * M / (2 * a * a) / R, flow = r => isothermal(r / critical) * a, base = flow(1);
    m.set(r => { const v = flow(Math.max(r, 0.5)), n = start.density * base / (v * r * r), rho = n * mp / u.density; return { rho, p: rho * start.temperature, vx: v / u.velocity }; });
    // the field beside the one split off, and the energy that it holds
    const pressure = Float64Array.from(m.pr), [g0, g1, g2] = m.g, [nr, nt, np] = m.n;
    for (let d = 0; d < 3; d++) for (let c = 0; c < m.size; c++) m.B[d][c] = near[d][c] - far[d][c];
    if (from) {
        if (from.n[0] !== nr || from.n[1] !== nt || from.n[2] !== 1) throw new Error('the star to start from has other cells');
        for (let j = 0; j <= m.N[1]; j++) for (let i = 0; i <= m.N[0]; i++) {
            const own = from.at(i, j, 0), row = m.at(i, j, 0), each = f => { for (let q = 0; q <= m.N[2]; q++) f(row + q * m.s[2]); };
            for (let d = 0; d < 3; d++) { let mean = 0; for (let q = g2; q < g2 + np; q++) mean += m.B[d][row + q * m.s[2]] / np; each(c => { m.B[d][c] += from.B[d][own] - mean; }); }
            each(c => { m.rho[c] = from.rho[own]; for (let d = 0; d < 3; d++) m.mom[d][c] = from.mom[d][own]; m.en[c] = m.eos.energy(from.rho[own], from.pr[own]) + 0.5 * (m.mom[0][c] ** 2 + m.mom[1][c] ** 2 + m.mom[2][c] ** 2) / m.rho[c]; pressure[c] = from.pr[own]; });
        }
    }
    m.fill(); m.primitives();
    for (let c = 0; c < m.size; c++) if (m.rho[c] > 0) m.en[c] += m.eos.energy(m.rho[c], pressure[c]) - m.eos.energy(m.rho[c], m.pr[c]);
    m.fill(); m.primitives();
    let out = 0;
    const last = g0 + nr;
    for (let q = g2; q < g2 + np; q++) for (let j = g1; j < g1 + nt; j++) out += Math.abs(near[0][m.at(last, j, q)]) * u.field * (m.lows[0][last] * R) ** 2 * m.sphere.sine[j] * m.wide[1][j] * (np > 1 ? m.wide[2][q] : 2 * Math.PI);
    return { m, u, map, potential: out };
};

// What a state of the star is, to be held against the Sun (docs/architecture.md, "The corona of the whole star"): m, u of `globe`, star, and what the law of
// heating makes of its lines just now, { map: H, open: 0 on a closed line, 1 on an open one } (mhd-device.js, `heating`). In cgs:
//   mass, power: what the wind takes away (the lift out of the star in it), at `at` radii, conducted: the heat that goes out with it there by
//   conduction, and over the latitudes there, `round` (`last`: how fast the gas would be far out if all its energy went into motion); torque: the angular momentum that gas and field take away through the sphere of 10 radii;
//   flux: the unsigned flux through the spheres of `spheres` radii, gone: the share of that through the surface which stands on open places;
//   holes: the share of the surface that is open around the north pole as far as no closed place breaks it off, the same in the south, what is
//   open elsewhere, and of all that is open what lies within 65° of the equator (as Lowder et al. 2014 count);
//   gas: all that there is, and what of it is colder than 0.3 MK, in grams, and the light of this (erg/s), which `light` leaves out; press: the pressure of the gas over that of the field, B²/8π, in the
//   median of the closed cells between 1.05 and 1.5 radii;
//   heat: what the lines get, closed and open; light: what all of it radiates above 0.3 MK; cusp: up to where closed lines are still 10° of
//   latitude wide, on average over the longitudes (single ones in the sheet above it go on for as long as the grid is fine);
//   electrons: how many there are between 1.5 and 3.7 R; dem: the emission measure by log T (`bins`) of all that is seen of the star from one
//   side, the corona over its limb from behind with it;
//   feet: at 1.055 R of the lines of the holes, of closed ones that rise over 1.25 R and of lower ones the density, the mean temperature
//   between 1.02 and 1.25 R, as tomography sorts them (Lloveras et al. 2022), and how much of all they are; rise: how the temperature goes with
//   the height along the legs of such closed lines, high ones with their feet beyond 40° of latitude and low ones within 50°, as tomography has it
//   (Lloveras et al. 2020, section 2.3): one value for each 0.01 R between 1.02 and 1.25 R, a straight line through them, legs left out on which
//   the two hang together by less than a half; the median slope of those that rise (K for a radius), and their share; warmth: the mean temperature of all closed gas by the square of its
//   density, as light shows it, at `heights` radii;
//   by height: n, v, T over the poles (within 20°), the same along the axis of the belt, which is the densest place of every longitude, n on
//   average, v within 20° of the equator; bright: how bright the electrons around it make the sky at `lights` radii beside the star, over
//   its north and its south pole and on either side of the equator, in units of the middle of its disk
export const bins = { lo: 5.5, width: 0.05, count: 26 }, spheres = [2.5, 5, 10, 20], heights = [1.05, 1.1, 1.2, 1.35, 1.5, 2, 2.5], lights = [1.1, 1.15, 1.2, 1.25, 1.3, 1.4, 1.5, 1.625, 1.75, 2, 2.25, 2.5, 3, 4];
export const measure = (m, u, star, { map: H, open }, at = 20) => {
    const { sphere: S, lows, middle, wide } = m, [g0, g1, g2] = m.g, [nr, nt, np] = m.n, R = star.R, lift = G * star.M / R, turn = np > 1 ? wide[2][g2] : 2 * Math.PI, flux = m.cb[0];
    const shell = r => { let i = g0; while (i < g0 + nr - 1 && lows[0][i + 1] <= r) i++; return i; }, area = (i, j) => (S.arm[i] * R) ** 2 * S.sine[j] * wide[1][j] * turn, volume = (i, j) => S.volume(i, j, g2) * R ** 3, north = j => 90 - middle[1][j] * 180 / Math.PI;
    const n = c => m.rho[c] * u.n0, v = c => m.vel[0][c] * u.velocity, T = c => m.eos.temperature(m.rho[c], m.pr[c]);
    const over = (i, f) => { for (let q = g2; q < g2 + np; q++) for (let j = g1; j < g1 + nt; j++) f(m.at(i, j, q), j, q); }, tidy = (x, d = 4) => +x.toPrecision(d);
    const out = { mass: 0, power: 0, conducted: 0, torque: 0, flux: [], gone: 0, holes: [0, 0, 0, 0], gas: [0, 0, 0], press: 0, heat: [0, 0], light: 0, cusp: 0, electrons: 0, dem: new Array(bins.count).fill(0), round: null, feet: null, height: null, bright: null };
    const i1 = shell(at), round = Array.from({ length: nt }, () => ({ v: 0, flow: 0, b: 0, energy: 0 })), { heat } = m;
    over(i1, (c, j) => {
        const flow = m.rho[c] * u.density * v(c), a = area(i1, j), v2 = (m.vel[0][c] ** 2 + m.vel[1][c] ** 2 + m.vel[2][c] ** 2) * u.velocity ** 2, row = round[j - g1];
        const b = [m.cb[0][c], m.cb[1][c], m.cb[2][c]], size = Math.hypot(...b), t = T(c) / heat.T0, slope = (b[0] * (T(c + 1) - T(c - 1)) / (middle[0][i1 + 1] - middle[0][i1 - 1]) + b[1] * (T(c + m.s[1]) - T(c - m.s[1])) / (middle[1][j + 1] - middle[1][j - 1]) / S.arm[i1]) / size / heat.T0, free = heat.kappa * t ** 2.5 * slope; // (along φ it is next to nothing)
        const warm = -free / (heat.saturation ? 1 + (Math.abs(free) + (heat.reach ? heat.kappa * t ** 3.5 / heat.reach : 0)) / heat.saturated(m.rho[c], t) : 1) * b[0] / size * u.pressure * u.velocity; out.conducted += a * warm;
        row.energy += (flow * (v2 / 2 + 5 * k * T(c) / mp - lift / S.arm[i1]) + warm) / flow / np;
        out.mass += flow * a; out.power += flow * a * (v2 / 2 + 5 * k * T(c) / mp + lift * (1 - 1 / S.arm[i1])); row.v += v(c) / np; row.flow += n(c) * v(c) * S.arm[i1] ** 2 / np; row.b += flux[c] * u.field * S.arm[i1] ** 2 / np;
    });
    out.round = { latitude: round.map((_, j) => tidy(north(g1 + j))), v: round.map(r => tidy(r.v)), flow: round.map(r => tidy(r.flow)), b: round.map(r => tidy(r.b)), last: round.map(r => tidy(Math.sqrt(Math.max(0, 2 * r.energy)))) }; // (n v r² and B_r r² on the sphere of one radius)
    over(shell(10), (c, j) => { const i = shell(10), lever = S.arm[i] * S.sine[j]; out.torque += area(i, j) * lever * R * (m.rho[c] * m.vel[0][c] * (m.vel[2][c] + m.rotation * lever) - m.cb[0][c] * m.cb[2][c]) * u.pressure; });
    for (const r of spheres) { const i = shell(r); let sum = 0; over(i, (c, j) => { sum += Math.abs(flux[c]) * u.field * area(i, j); }); out.flux.push(tidy(sum)); }
    let ground = 0, all = 0; const belt = Math.sin(65 * Math.PI / 180), within = j => { const [a, b] = [Math.cos(lows[1][j]), Math.cos(lows[1][j] + wide[1][j])]; return Math.max(0, Math.min(a, belt) - Math.max(b, -belt)) / (a - b); };
    for (let q = g2; q < g2 + np; q++) { // from either pole as far as it is open without a break
        const at = j => open[m.at(g0, j, q)]; let n = g1, s = g1 + nt - 1; while (n < g1 + nt && at(n)) n++; while (s >= n && at(s)) s--;
        for (let j = g1; j < g1 + nt; j++) { const a = area(g0, j), through = a * Math.abs(flux[m.at(g0, j, q)]); ground += a; all += through; if (!at(j)) continue; out.holes[j < n ? 0 : j > s ? 1 : 2] += a; out.holes[3] += a * within(j); out.gone += through; }
    }
    out.gone /= all;
    const held = []; for (let i = shell(1.05); i <= shell(1.5); i++) over(i, c => { if (!open[c]) held.push(2 * m.pr[c] / (m.cb[0][c] ** 2 + m.cb[1][c] ** 2 + m.cb[2][c] ** 2)); }); out.press = held.length ? tidy(held.sort((a, b) => a - b)[held.length >> 1]) : 0;
    for (let i = g0; i < g0 + nr; i++) over(i, (c, j) => {
        const dv = volume(i, j), t = T(c), r = S.arm[i]; out.heat[open[c] ? 1 : 0] += H[c] * dv; if (t > 3e5) out.light += n(c) ** 2 * losses(t) * dv * (i === g0 ? halfway(t)[1] : 1); // (the lowest cells as they stand on their foot: transition.js)
        const grams = m.rho[c] * u.density * dv; out.gas[0] += grams; if (t < 3e5) { out.gas[1] += grams; if (t > 1.05 * (m.radiation?.floor ?? 0)) out.gas[2] += n(c) ** 2 * losses(t) * dv; } if (r > 1.5 && r < 3.7) out.electrons += n(c) * dv; const b = Math.floor((Math.log10(t) - bins.lo) / bins.width); if (b >= 0 && b < bins.count) out.dem[b] += n(c) ** 2 * dv * (1 + Math.sqrt(Math.max(0, 1 - r ** -2))) / 2; // (the rest is behind the disk)
    });
    for (let q = g2; q < g2 + np; q++) { let top = 1; for (let i = g0; i < g0 + nr; i++) { let wide = 0; for (let j = g1; j < g1 + nt; j++) if (!open[m.at(i, j, q)] && Math.abs(north(j)) < 60) wide += m.wide[1][j] * 180 / Math.PI; if (wide >= 10) top = S.arm[i]; } out.cusp += top / np; }
    // by height
    const rows = Array.from({ length: nr }, (_, q) => {
        const i = g0 + q, pole = [0, 0, 0, 0], mean = [0, 0], belt = [0, 0], axis = [0, 0, 0], best = new Int32Array(np).fill(-1);
        over(i, (c, j, k) => { const a = area(i, j), y = Math.abs(north(j)); if (y > 70) { pole[0] += a; pole[1] += a * n(c); pole[2] += a * v(c); pole[3] += a * T(c); } mean[0] += a; mean[1] += a * n(c); if (y < 20) { belt[0] += a; belt[1] += a * v(c); } if (y < 40 && (best[k - g2] < 0 || m.rho[c] > m.rho[best[k - g2]])) best[k - g2] = c; });
        best.forEach(c => { axis[0] += n(c) / np; axis[1] += v(c) / np; axis[2] += T(c) / np; });
        return [S.arm[i], ...pole.slice(1).map(x => x / pole[0]), ...axis, mean[1] / mean[0], belt[1] / belt[0]].map(x => tidy(x));
    });
    out.height = Object.fromEntries(['r', 'nPole', 'vPole', 'tPole', 'nAxis', 'vAxis', 'tAxis', 'nMean', 'vBelt'].map((name, q) => [name, rows.map(row => row[q])]));
    // the feet
    const walk = shellLines(m, { base: 1, far: 0.9 * lows[0][g0 + nr] }), read = sampler(m), thick = Float64Array.from(m.rho, r => Math.log(Math.max(r, 1e-30) * u.n0)), warm = Float64Array.from(m.rho, (_, c) => m.rho[c] > 0 ? T(c) : 0), kinds = [0, 1, 2].map(() => [0, 0, 0]), low = 1.055;
    for (let q = 0; q < np; q += 4) for (let j = g1; j < g1 + nt; j++) {
        const th = middle[1][j], ph = np > 1 ? middle[2][g2 + q] : 0, from = [low * Math.sin(th) * Math.cos(ph), low * Math.sin(th) * Math.sin(ph), low * Math.cos(th)], a = S.sine[j];
        let high = 0, sum = 0, way = 0, feet = 0;
        for (const sign of [1, -1]) {
            let last = 0;
            const end = walk.follow(...from, sign, (x, y, z, s) => { const r = Math.hypot(x, y, z); high = Math.max(high, r); if (r > 1.02 && r < 1.25) { sum += (s - last) * read(warm, r, Math.acos(z / r), Math.atan2(y, x)); way += s - last; } last = s; });
            if (end.way < Infinity) feet++;
        }
        const kind = feet === 2 ? high > 1.25 ? 1 : 2 : Math.abs(north(j)) > 45 ? 0 : -1;
        if (kind >= 0 && way > 0) { kinds[kind][0] += a; kinds[kind][1] += a * Math.exp(read(thick, low, th, ph)); kinds[kind][2] += a * sum / way; }
    }
    const K = brightness(m, thick.map(x => x / Math.LN10), R); out.bright = lights.map(b => [[0, b], [0, -b], [b, 0], [-b, 0]].map(([x, z]) => tidy(K(x, z))));
    out.feet = kinds.map(([a, d, t]) => a ? [tidy(d / a), tidy(t / a), tidy(a / kinds.reduce((s, o) => s + o[0], 0))] : null);
    const slopes = [[], []];
    for (const r0 of [1.025, 1.065, 1.105, 1.145, 1.185, 1.225]) for (let q = 0; q < np; q += 8) for (let j = g1; j < g1 + nt; j++) {
        const th = middle[1][j], ph = np > 1 ? middle[2][g2 + q] : 0, from = [r0 * Math.sin(th) * Math.cos(ph), r0 * Math.sin(th) * Math.sin(ph), r0 * Math.cos(th)];
        const [up, down] = [1, -1].map(sign => { const way = []; return walk.follow(...from, sign, (x, y, z) => way.push([x, y, z, Math.hypot(x, y, z)])).way < Infinity ? way : null; }); if (!up || !down) continue;
        const line = [...down.slice(1).reverse(), ...up]; let top = 0; line.forEach((p, i) => { if (p[3] > line[top][3]) top = i; }); const high = line[top][3] > 1.25;
        for (const leg of [line.slice(0, top + 1), line.slice(top).reverse()]) { // from either foot to the top
            const foot = Math.abs(90 - Math.acos(leg[0][2] / leg[0][3]) * 180 / Math.PI), steps = new Map(); if (high ? foot <= 40 : foot >= 50) continue;
            for (const [x, y, z, r] of leg) if (r > 1.02 && r < 1.25) { const at = Math.floor((r - 1) / 0.01), own = steps.get(at) ?? [0, 0, 0]; own[0]++; own[1] += r; own[2] += read(warm, r, Math.acos(z / r), Math.atan2(y, x)); steps.set(at, own); }
            const points = [...steps.values()].map(([count, r, t]) => [r / count, t / count]), N = points.length, lo = points[0]?.[0], third = (points.at(-1)?.[0] - lo) / 3; if (N < 5 || ![0, 1, 2].every(k => points.some(([r]) => r >= lo + k * third - 1e-9 && r <= lo + (k + 1) * third + 1e-9))) continue;
            const [mr, mt] = [0, 1].map(k => points.reduce((s, p) => s + p[k], 0) / N); let rr = 0, tt = 0, rt = 0; for (const [r, t] of points) { rr += (r - mr) ** 2; tt += (t - mt) ** 2; rt += (r - mr) * (t - mt); }
            if (rt * rt > 0.25 * rr * tt) slopes[high ? 0 : 1].push(rt / rr);
        }
    }
    out.rise = slopes.map(all => { const up = all.filter(s => s > 0).sort((a, b) => a - b); return all.length ? [up.length ? tidy(up[up.length >> 1]) : 0, tidy(up.length / all.length)] : null; });
    out.warmth = heights.map(h => { const i = shell(h); let all = 0, hot = 0; over(i, (c, j) => { if (!open[c]) { const w = area(i, j) * n(c) ** 2; all += w; hot += w * T(c); } }); return all ? tidy(hot / all) : null; });
    out.holes = out.holes.map(a => tidy(a / ground)); out.dem = out.dem.map(x => tidy(x));
    for (const name of ['mass', 'power', 'conducted', 'torque', 'gone', 'light', 'cusp', 'electrons']) out[name] = tidy(out[name]);
    for (const name of ['heat', 'gas']) out[name] = out[name].map(x => tidy(x));
    return out;
};
