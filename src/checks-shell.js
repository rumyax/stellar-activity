import { axis } from './axis.js';
import { G, Msun, Rsun, k, mp } from './constants.js';
import { ideal } from './eos.js';
import { brightness, scattered } from './globe-views.js';
import { heating, upright } from './heating.js';
import { mhd } from './mhd.js';
import { potential } from './potential.js';
import { random } from './random.js';
import { shellHeating, shellLines } from './shell-lines.js';
import { spread, steadyLine } from './steady.js';
import { units } from './units.js';
import { parker, weberDavis } from './wind.js';

// The checks of stage 6, the MHD core in a spherical shell (`npm run checks:shell`; `npm run checks` runs them after the others): every line
// is for the eye, with what it should be beside it; but a line with a number that is none fails the suite
const say = console.log, only = process.argv[2];
console.log = line => { say(line); if (/NaN|Infinity|undefined/.test(line)) process.exitCode = 1; };
const part = (name, run) => { if (!only || only.split(',').includes(name)) run(); }; // (one part alone: node src/checks-shell.js rest,flow)
const e = (x, d = 1) => x.toExponential(d), percent = (x, d = 2) => `${(100 * x).toFixed(d)}%`;
const turned = (v, t, p) => { const flat = v[0] * Math.cos(p) + v[1] * Math.sin(p); return [flat * Math.sin(t) + v[2] * Math.cos(t), flat * Math.cos(t) - v[2] * Math.sin(t), v[1] * Math.cos(p) - v[0] * Math.sin(p)]; }; // a vector by r̂, θ̂ and φ̂
const even = (B, r, t, p) => { const x = [r * Math.sin(t) * Math.cos(p), r * Math.sin(t) * Math.sin(p), r * Math.cos(t)]; return turned([0, 1, 2].map(q => 0.5 * (B[(q + 1) % 3] * x[(q + 2) % 3] - B[(q + 2) % 3] * x[(q + 1) % 3])), t, p); }; // the vector potential of a uniform field
const each = (m, f) => { for (let q = 0; q < m.n[2]; q++) for (let j = 0; j < m.n[1]; j++) for (let i = 0; i < m.n[0]; i++) f(m.at(i + m.g[0], j + m.g[1], q + m.g[2]), i, j, q); };
const whole = { extent: [0, Math.PI, 2 * Math.PI], sphere: [1, 0, 0] };

// an isothermal atmosphere of 14 scale heights around the whole star, on cells that widen outward, under a dipole laid on its side whose field
// holds up to 10⁸ times the pressure and is split off, tied below and open above: it must stay at rest to round-off, over the poles too; and for
// longer, without the field that makes the steps so short
part('rest', () => {
    const widths = [axis({ low: 0, high: 7, zones: [{ to: 0.5, cell: 0.1 }], growth: 0.1 })], tilted = (r, t, p) => { const b = 50 * 343 / r ** 3; return [2 * b * Math.sin(t) * Math.cos(p), -b * Math.cos(t) * Math.cos(p), b * Math.sin(p)]; };
    const m = mhd({ cells: [widths[0].length, 12, 24], widths, extent: whole.extent, sphere: [7, 0, 0], boundary: [['linetied', 'open'], 'pole', 'periodic'], gravity: [-4, 0, 0], eos: ideal(), background: { field: tilted } });
    const rho = new Float64Array(m.N[0] + 1), g0 = m.g[0], half = a => m.weight[0][a] * m.wide[0][a] / 2;
    rho[g0] = 1; for (let i = g0 + 1; i < m.N[0]; i++) rho[i] = rho[i - 1] * (1 + half(i - 1)) / (1 - half(i));
    m.set(r => { let i = g0; while (i < g0 + m.n[0] - 1 && m.middle[0][i] < r - 1e-9) i++; return { rho: rho[i], p: rho[i] }; });
    const mass = m.total(c => m.rho[c]); for (let q = 0; q < 60; q++) m.step();
    let most = 0; each(m, c => { most = Math.max(most, Math.hypot(m.vel[0][c], m.vel[1][c], m.vel[2][c])); });
    const bare = mhd({ cells: [widths[0].length, 12, 24], widths, extent: whole.extent, sphere: [7, 0, 0], boundary: [['linetied', 'open'], 'pole', 'periodic'], gravity: [-4, 0, 0], eos: ideal() }); let later = 0;
    bare.set(r => { let i = g0; while (i < g0 + m.n[0] - 1 && m.middle[0][i] < r - 1e-9) i++; return { rho: rho[i], p: rho[i] }; }); for (let q = 0; q < 60; q++) bare.step(); each(bare, c => { later = Math.max(later, Math.hypot(bare.vel[0][c], bare.vel[1][c], bare.vel[2][c])); });
    console.log(`A layered shell of 14 scale heights, ${m.n.join(' × ')} cells, 60 steps: under a dipole on its side, β down to 10⁻⁸, the fastest plasma has ${e(most)} of the sound (0), the mass is off by ${e(Math.abs(m.total(c => m.rho[c]) / mass - 1))} (0); without the field, for ${(bare.time / 0.25).toFixed(0)} times that a sound takes through a scale height, ${e(later)}`);
    // and gas that falls down in a closed shell of thick cells and bounces: what it has of energy, that of its place with it, must stay
    const fall = mhd({ cells: [20], widths: [axis({ low: 0, high: 7, zones: [{ to: 0.5, cell: 0.2 }], growth: 0.05 }).slice(0, 20)], extent: [0, 0.01, 1], sphere: [7, Math.PI / 2 - 0.005, 0], boundary: [['linetied', 'linetied'], 'wall', 'periodic'], gravity: [-4, 0, 0], eos: ideal(), share: 0 });
    fall.set(r => { const p = Math.exp(196 * (1 / r - 1 / 7)); return { rho: p * (r > 7.5 ? 3 : 1), p, bx: 0.1 * (7 / r) ** 2 }; }); const held = () => fall.total((c, i) => fall.en[c] - 4 * 49 * fall.rho[c] / fall.sphere.arm[i]), start = held(), kinetic = () => fall.total(c => 0.5 * fall.mom[0][c] ** 2 / fall.rho[c]); let swift = 0;
    for (let q = 0; q < 400; q++) { fall.step(); swift = Math.max(swift, kinetic()); }
    console.log(`Heavy gas let fall through light in a closed shell: its energy, that of its place with it, moves by ${e((held() - start) / swift)} (0) of the most that it had in motion`);
});

// a uniform flow and field straight through a shell and over its poles, which must stay as they are; what the cells make of them falls as h². The
// cells around the poles go in groups: that must cost no accuracy and save steps
part('flow', () => {
    const V = [0.8, 0.3, 0.5], B = [0.6, -0.3, 0.8], run = (nr, nt, narrow) => {
        const m = mhd({ cells: [nr, nt, 2 * nt], ...whole, extent: [1, Math.PI, 2 * Math.PI], boundary: [['held', 'held'], 'pole', 'periodic'], eos: ideal(), narrow }); let steps = 0, sum = 0, size = 0, worst = 0;
        m.set((r, t, p) => { const v = turned(V, t, p), b = turned(B, t, p); return { rho: 1, p: 0.6, vx: v[0], vy: v[1], vz: v[2], bx: b[0], by: b[1], bz: b[2] }; }, (r, t, p) => even(B, r, t, p));
        while (m.time < 0.3) { m.step(0.3 - m.time); steps++; }
        each(m, (c, i, j, q) => { const t = m.middle[1][j + m.g[1]], p = m.middle[2][q + m.g[2]], v = turned(V, t, p), b = turned(B, t, p), off = Math.hypot(...v.map((x, d) => m.vel[d][c] - x)) + Math.hypot(...b.map((x, d) => m.part[d][c] - x)), dv = m.sphere.volume(i + m.g[0], j + m.g[1], q + m.g[2]); sum += off * dv; size += dv; worst = Math.max(worst, off); });
        return { off: sum / size, worst, steps, div: m.divergence() };
    };
    const coarse = run(8, 16, 0.35), single = run(8, 16, 0), fine = run(12, 24, 0.35);
    const shut = mhd({ cells: [8, 12, 32], ...whole, extent: [1, Math.PI, 2 * Math.PI], boundary: [['linetied', 'linetied'], 'pole', 'periodic'], eos: ideal(), share: 0 }); // a blast beside a pole of a closed shell
    shut.set((r, t, p) => { const d = (r * Math.sin(t) * Math.cos(p) - 0.2) ** 2 + (r * Math.sin(t) * Math.sin(p) - 0.1) ** 2 + (r * Math.cos(t) - 1.4) ** 2; return { rho: 1 + 0.5 * Math.exp(-d / 0.05), p: 1 + 4 * Math.exp(-d / 0.05) }; }, (r, t, p) => even([0.5, -0.3, 0.6], r, t, p));
    const mass = shut.total(c => shut.rho[c]), energy = shut.total(c => shut.en[c]); for (let q = 0; q < 30; q++) shut.step();
    console.log(`A blast beside a pole of a closed shell: mass and energy kept to ${e(shut.total(c => shut.rho[c]) / mass - 1)} and ${e(shut.total(c => shut.en[c]) / energy - 1)} (0), what the groups of cells even out given to the gas`);
    // gas that streams along the axis in a field along it, from a frame that turns: it must go on so, at every latitude
    const seen = (nr, nt) => {
        const m = mhd({ cells: [nr, nt], ...whole, extent: [1, Math.PI, 2 * Math.PI], boundary: [['held', 'held'], 'pole', 'periodic'], eos: ideal(), rotation: 0.5 }), exact = (r, t) => [0.3 * Math.cos(t), -0.3 * Math.sin(t), -0.5 * r * Math.sin(t)]; let sum = 0, size = 0;
        m.set((r, t) => { const [vx, vy, vz] = exact(r, t); return { rho: 1, p: 0.6, vx, vy, vz }; }, (r, t, p) => even([0, 0, 0.5], r, t, p)); while (m.time < 0.3) m.step(0.3 - m.time);
        each(m, (c, i, j) => { const w = exact(m.middle[0][i + 3], m.middle[1][j + 3]), dv = m.sphere.volume(i + 3, j + 3, m.g[2]); sum += Math.hypot(...w.map((x, d) => m.vel[d][c] - x)) * dv; size += dv; }); return sum / size;
    };
    const [wide, close] = [seen(8, 16), seen(16, 32)];
    console.log(`A stream along the axis seen from a frame that turns: off by ${e(wide)} on 8 × 16 cells and ${e(close)} on 16 × 32, order ${Math.log2(wide / close).toFixed(1)} (2)`);
    // and gas that streams straight across it: in that frame it turns as a whole, by −Ω × V, in the row at the axis as elsewhere (one tiny step)
    const swung = nt => {
        const m = mhd({ cells: [4, 6, 2 * nt], extent: [4 * Math.PI / nt, 6 * Math.PI / nt, 2 * Math.PI], sphere: [1, 0, 0], boundary: [['held', 'held'], ['pole', 'wall'], 'periodic'], eos: ideal(), rotation: 1, narrow: 0, share: 0 });
        m.set((r, t, p) => { const v = turned([1, 0, 0], t, p); return { rho: 1, p: 1, vx: v[0], vy: v[1], vz: v[2] - r * Math.sin(t) }; }); const before = Float64Array.from(m.mom[2]), want = k => turned([0, -1, 0], m.middle[1][3], m.middle[2][k])[2], dt = 1e-7; m.step(dt);
        let got = 0, all = 0; for (let k = 3; k < 3 + 2 * nt; k++) { const c = m.at(4, 3, k); got += (m.mom[2][c] - before[c]) / dt * want(k); all += want(k) ** 2; } return got / all;
    };
    console.log(`A stream across the axis seen from a frame that turns: in the row at the axis it turns at ${[16, 32].map(n => swung(n).toFixed(3)).join(' and ')} of the true rate on 16 and 32 colatitudes (1)`);
    console.log(`A uniform flow over the poles of a shell, as fast as sound, in an oblique field: off by ${e(coarse.off)} on 8 × 16 × 32 cells and ${e(fine.off)} on 12 × 24 × 48 on average, order ${(Math.log(coarse.off / fine.off) / Math.log(1.5)).toFixed(1)} (2), at worst ${e(fine.worst)}; without the groups ${e(single.off)} in ${single.steps} steps for ${coarse.steps}; ∇·B ${e(Math.max(coarse.div, fine.div))} (0)`);
});

// a flow in a field that are their own image in the plane of the equator, over both poles, must stay so; and gas of two temperatures in threads
// along the field around a pole may not come out hotter or colder than they are, drawn anew within the groups of cells
part('poles', () => {
    const m = mhd({ cells: [6, 12, 32], ...whole, extent: [0.5, Math.PI, 2 * Math.PI], boundary: [['held', 'held'], 'pole', 'periodic'], eos: ideal(), share: 0.125 });
    m.set((r, t, p) => ({ rho: 1 + 0.3 * Math.sin(t) ** 2 * Math.cos(2 * p + 0.3), p: 0.3 + 0.1 * Math.sin(t) * Math.cos(p), vx: 0.4 * Math.sin(t) * Math.sin(p), vy: 0.3 * Math.sin(2 * t) * Math.cos(p - 0.5), vz: 0.5 * Math.sin(t) }), (r, t, p) => even([0, 0, 1], r, t, p)); for (let q = 0; q < 20; q++) m.step();
    let off = 0, top = 0; each(m, (c, i, j, q) => { const o = m.at(i + m.g[0], m.g[1] + m.n[1] - 1 - j, q + m.g[2]); off = Math.max(off, Math.abs(m.rho[c] - m.rho[o]), Math.abs(m.vel[0][c] - m.vel[0][o]), Math.abs(m.vel[1][c] + m.vel[1][o]), Math.abs(m.vel[2][c] - m.vel[2][o]), Math.abs(m.part[1][c] - m.part[1][o])); top = Math.max(top, Math.abs(m.vel[1][c])); });
    const threads = mhd({ cells: [6, 16, 32], ...whole, extent: [0.5, Math.PI, 2 * Math.PI], boundary: [['held', 'held'], 'pole', 'periodic'], eos: ideal(), share: 0 }), hot = (t, p) => (Math.floor(8 * Math.sin(t) * Math.cos(p) + 100) + Math.floor(8 * Math.sin(t) * Math.sin(p) + 100)) % 2;
    threads.set((r, t, p) => ({ rho: hot(t, p) ? 1 : 5, p: 1, bx: 4 / r ** 2 })); for (let q = 0; q < 10; q++) threads.step(); let least = Infinity, most = 0; each(threads, c => { const T = threads.pr[c] / threads.rho[c]; least = Math.min(least, T); most = Math.max(most, T); });
    console.log(`Over both poles, groups of ${[...new Set(m.rings.map(j => m.group[j]))].join(' and ')} cells: a flow that is its own image in the equator stays so to ${e(off / top)} (0); threads five times hotter than what lies between them stay at temperatures of ${least.toFixed(2)} to ${most.toFixed(2)} (0.20 to 1)`);
    // a thin sheet over the axis, and the same turned about it by a quarter: what stands beyond a pole or beyond longitude 0 has to know of the sheet
    const sheet = shift => { const turn = shift * Math.PI / 24, b = Math.sqrt(40), w = 0.12, s = mhd({ cells: [6, 24, 48], ...whole, extent: [0.6, Math.PI, 2 * Math.PI], boundary: [['held', 'held'], 'pole', 'periodic'], eos: ideal() }); s.set(() => ({ rho: 1, p: 1 }), (r, t, p) => { const q = (r * Math.sin(t) * Math.sin(p - turn) - 0.03) / w; return turned([b * w * Math.log(Math.cosh(q)), 0, -2 * b * w * Math.atan(Math.tanh(q / 2))], t, p - turn); }); return s; };
    const [one, other] = [sheet(0), sheet(12)]; for (let q = 0; q < 10; q++) { const dt = Math.min(one.limit(), other.limit()); one.step(dt); other.step(dt); } let apart = 0; each(one, (c, i, j, q) => { apart = Math.max(apart, Math.abs(other.pr[one.at(i + 3, j + 3, (q + 12) % 48 + 3)] / one.pr[c] - 1)); });
    console.log(`A thin sheet over the axis and the same turned about it by a quarter: the pressure differs by ${e(apart)} at most (0)`);
});

// the winds of wind.js: the solver against the numbers that Keppens & Goedbloed (1999) print (γ = 1.13, v_esc = 3.3015, Ω = 0.0156 and a radial
// Alfvén speed of 3.69 at the base, all in the speed of sound there), then the core against the solver, whose errors must fall as h²
part('wind', () => {
    const c = Math.sqrt(1.13), theirs = weberDavis({ gamma: 1.13, sound: 1 / 3.3015, omega: 0.0156 * c, field: 3.69 * c });
    console.log(`The wind of Weber & Davis by its algebra: it leaves the base at ${(theirs.F / c).toFixed(5)} (0.01395), is slow-critical at ${theirs.slow[0].toFixed(2)} (7.4) with ${(theirs.slow[1] / c).toFixed(4)} (0.6018), Alfvénic at ${theirs.rA.toFixed(2)} (29.2) and fast-critical at ${theirs.fast[0].toFixed(2)} (31.2) with ${(theirs.fast[1] / c).toFixed(4)} (1.1592)`);
    const gamma = 1.05, set = { gamma, sound: 0.222, omega: 0.5, field: 0.25 }, turning = weberDavis(set), resting = parker({ gamma, sound: 0.25 }); // (by then the gas of either has come from the base to the top)
    const run = (cell, growth, omega) => {
        const exact = omega ? turning : resting, still = omega ? turning.still : resting, GM = still.GM, widths = [axis({ low: 1, high: 20, zones: [{ to: 1, cell }], growth })], below = r => Math.max(1e-3, 1 + (gamma - 1) / gamma * (GM * (1 / r - 1) + omega ** 2 * (r * r - 1) / 2)) ** (1 / (gamma - 1));
        const m = mhd({ cells: [widths[0].length], widths, extent: [0, 1e-3, 1], sphere: [1, Math.PI / 2 - 0.5e-3, 0], boundary: [['reservoir', 'outflow'], 'wall', 'periodic'], gravity: [-GM, 0, 0], eos: ideal({ gamma }), reservoir: { rho: below, p: r => below(r) ** gamma }, rotation: omega, share: 0 });
        m.set(r => { const w = still.at(Math.max(r, 1)), rho = r < 1 ? below(r) : w.rho; return { rho, p: rho ** gamma, vx: w.v, bx: omega ? set.field / r ** 2 : 0 }; });
        while (m.time < 120) m.step(120 - m.time);
        let flux = 0, count = 0, rA = 0, twist = 0; const M = i => m.value(m.vel[0], i) * Math.sqrt(m.value(m.rho, i)) / m.value(m.part[0], i);
        for (let i = 1; i < m.n[0]; i++) { const r = m.middle[0][m.g[0] + i], w = exact.at(r); if (r > 2 && r < 15) { flux += Math.abs(m.value(m.rho, i) * m.value(m.vel[0], i) * r * r / (omega ? exact.F : exact.flux) - 1); count++; if (omega) twist = Math.max(twist, Math.abs(m.value(m.part[2], i) / w.b - 1)); } if (omega && !rA && M(i) >= 1) { const a = M(i - 1), b = M(i), x = m.middle[0][m.g[0] + i - 1]; rA = x + (1 - a) / (b - a) * (r - x); } }
        return { flux: flux / count, rA, twist };
    };
    const [a, b, c1, d] = [run(0.04, 0.05, 0), run(0.02, 0.025, 0), run(0.04, 0.05, 0.5), run(0.02, 0.025, 0.5)];
    console.log(`The core against the wind of Parker (γ 1.05, the sound at the base a quarter of the escape speed): the flux of mass off by ${percent(a.flux)} on cells of 0.04 R at the base, ${percent(b.flux)} on 0.02, order ${Math.log2(a.flux / b.flux).toFixed(1)} (2); of a star that turns fast in a radial field by ${percent(c1.flux)} and ${percent(d.flux)}, the Alfvén radius ${c1.rA.toFixed(3)} and ${d.rA.toFixed(3)} (${turning.rA.toFixed(3)}), B_φ off by ${percent(c1.twist)} and ${percent(d.twist)} at most`);
});

// the potential field of a few harmonics on the grid of a shell, going on for ever and under a source surface, against the exact one; and the
// lines of a tilted dipole against their formulas: the ways to the feet, and the heat that the law leaves in the cells against what comes up
part('field', () => {
    const two = (cell, top, source = 2.5) => { const growth = 1.5 * cell, inner = axis({ low: 1, high: source, zones: [{ to: 1, cell }], growth }); return [[...inner, ...axis({ low: source, high: top, zones: [{ to: source, cell: inner.at(-1) }], growth })]]; };
    const waves = [[1, 5, t => Math.cos(t), t => -Math.sin(t), () => 0], [2, 3, (t, p) => Math.sin(t) * Math.cos(t) * Math.cos(p), (t, p) => Math.cos(2 * t) * Math.cos(p), (t, p) => -Math.cos(t) * Math.sin(p)], [3, 2, (t, p) => Math.sin(t) ** 3 * Math.cos(3 * p), (t, p) => 3 * Math.sin(t) ** 2 * Math.cos(t) * Math.cos(3 * p), (t, p) => -3 * Math.sin(t) ** 2 * Math.sin(3 * p)]];
    const run = (nt, cell, source) => {
        const widths = two(cell, 10), make = background => mhd({ cells: [widths[0].length, nt, 2 * nt], widths, ...whole, boundary: [['linetied', 'outflow'], 'pole', 'periodic'], background, passive: true }), bare = make(null), map = new Float64Array(2 * nt * nt);
        for (let j = 0; j < nt; j++) for (let q = 0; q < 2 * nt; q++) for (const [, a, Y] of waves) map[j * 2 * nt + q] += a * Y(bare.middle[1][j + 3], bare.middle[2][q + 3]);
        const faces = potential(bare, map, { source }), m = make({ faces }), deep = l => source ** -(2 * l + 1); let sum = 0, size = 0, div = 0;
        each(m, (c, i, j, q) => {
            const r = m.middle[0][i + 3], t = m.middle[1][j + 3], p = m.middle[2][q + 3], out = source && r > source, s = out ? source : r, b = [0, 0, 0];
            for (const [l, a, Y, Yt, Yp] of waves) { const slope = source ? (l * s ** (l - 1) * deep(l) + (l + 1) * s ** -(l + 2)) / (l + 1 + l * deep(l)) : s ** -(l + 2), phi = source ? (s ** -(l + 1) - s ** l * deep(l)) / (l + 1 + l * deep(l)) : s ** -(l + 1) / (l + 1); b[0] += a * slope * Y(t, p) * (out ? (source / r) ** 2 : 1); if (!out) { b[1] -= a * phi / r * Yt(t, p); b[2] -= a * phi / r * Yp(t, p); } }
            const dv = m.sphere.volume(i + 3, j + 3, q + 3) / r ** 3; sum += Math.hypot(...b.map((x, d) => m.steady.center[d][c] - x)) * dv; size += Math.hypot(...b) * dv;
            div = Math.max(div, Math.abs([0, 1, 2].reduce((s, d) => s + m.sphere.net(d, faces[d][c + m.s[d]], faces[d][c], i + 3, j + 3, q + 3), 0)) * m.wide[0][i + 3] / Math.hypot(...b));
        });
        return [sum / size, div];
    };
    const far = [run(32, 0.04, null), run(64, 0.02, null)], near = [run(32, 0.04, 2.5), run(64, 0.02, 2.5)];
    console.log(`The potential field on the grid of a shell, l = 1–3: off by ${percent(far[0][0], 3)} and ${percent(far[1][0], 3)} on 32 and 64 colatitudes, under a source surface ${percent(near[0][0], 3)} and ${percent(near[1][0], 3)}, order ${Math.log2(far[0][0] / far[1][0]).toFixed(1)} and ${Math.log2(near[0][0] / near[1][0]).toFixed(1)} (2); ∇·B ${e(Math.max(far[1][1], near[1][1]))} (0)`);

    const u = units({ length: Rsun, density: 1e8 * mp }), law = heating({ perFlux: 5e4, network: 3, within: 126, open: 490 }), tilt = 0.6, st = Math.sin(tilt), ct = Math.cos(tilt), polar = 5 / u.field, widths = [axis({ low: 1, high: 15, zones: [{ to: 1, cell: 0.03 }], growth: 0.08 })];
    const m = mhd({ cells: [widths[0].length, 32, 64], widths, ...whole, boundary: [['linetied', 'outflow'], 'pole', 'periodic'], passive: true, background: { field: (r, t, p) => { const b = polar / 2 / r ** 3; return [2 * b * (ct * Math.cos(t) + st * Math.sin(t) * Math.cos(p)), b * (ct * Math.sin(t) - st * Math.cos(t) * Math.cos(p)), b * st * Math.sin(p)]; } } });
    m.set(() => ({ rho: 1, p: 1 }));
    const walk = shellLines(m, { base: 1 }), length = (L, t) => { const q = Math.sqrt(3) * Math.cos(t); return L / (2 * Math.sqrt(3)) * (Math.asinh(q) + q * Math.sqrt(1 + q * q)); }; let off = 0;
    for (let q = 0; q < 200; q++) { // from places spread over r = L sin²θ
        const L = 1.03 + 8 * ((q * 0.618034) % 1) ** 2, t0 = Math.asin(Math.sqrt(1 / L)), t = t0 + (Math.PI - 2 * t0) * ((q * 0.7548777) % 1), p = 2 * Math.PI * ((q * 0.5698403) % 1), r = L * Math.sin(t) ** 2, v = [r * Math.sin(t) * Math.cos(p), r * Math.sin(t) * Math.sin(p), r * Math.cos(t)];
        for (const sign of [1, -1]) off += Math.abs(walk.follow(v[0] * ct + v[2] * st, v[1], v[2] * ct - v[0] * st, sign).way - length(L, t0) - sign * length(L, t)) / 400;
    }
    const { heating: H, open } = shellHeating(m, u, law, { base: 1, far: 12 }), got = [0, 0], sent = [0, 0], bound = Math.sqrt(1 - 1 / 12); each(m, (c, i, j, q) => { got[open[c] ? 1 : 0] += H[c] * m.sphere.volume(i + 3, j + 3, q + 3) * Rsun ** 3; });
    for (let q = 0; q < 20000; q++) { const mu = (q + 0.5) / 10000 - 1, B = Math.abs(5 * mu); sent[Math.abs(mu) > bound ? 1 : 0] += law.power(B) * B * 4 * Math.PI * Rsun ** 2 / 20000; }
    console.log(`The lines of a dipole tilted by 34° in a shell: the ways to their feet off by ${e(off)} R on average (0), and the law of heating leaves in the cells of its closed and its open lines ${[0, 1].map(q => percent(got[q] / sent[q], 1)).join(' and ')} of what comes up through the surface under them (100)`);
});

// heat along an oblique uniform field out of a spot beside the axis, a hundredth hotter than the rest, so that it spreads like a Gaussian along every
// line and not at all across: what the grid makes of it over a pole must be no worse than elsewhere, and less on finer cells
part('heat', () => {
    const u = units({ length: 7e10, density: 1e8 * mp }), hat = (v => v.map(x => x / Math.hypot(...v)))([0.5, -0.3, 0.8]), spot = [0.1, 0.05, 1.5], w2 = 0.06;
    const run = (tip, narrow, nr, nt) => {
        const own = v => tip ? [v[1], v[2], v[0]] : v, back = v => tip ? [v[2], v[0], v[1]] : v, B = own(hat.map(v => 5 * v)), from = (r, t, p) => { const x = back([r * Math.sin(t) * Math.cos(p), r * Math.sin(t) * Math.sin(p), r * Math.cos(t)]).map((v, q) => v - spot[q]), s = x.reduce((a, v, q) => a + v * hat[q], 0); return [s, x.reduce((a, v) => a + v * v, 0) - s * s]; };
        const m = mhd({ cells: [nr, nt, 2 * nt], ...whole, extent: [1, Math.PI, 2 * Math.PI], boundary: [['held', 'held'], 'pole', 'periodic'], eos: ideal({ T0: 1e6 }), narrow, conduction: { units: u, stages: 60, saturation: false } });
        const warmer = (r, t, p, time) => { const [s, d2] = from(r, t, p), W = w2 + 4 * m.heat.kappa * (2 / 3) * time; return 0.01 * Math.sqrt(w2 / W) * Math.exp(-s * s / W - d2 / w2); };
        m.set((r, t, p) => { const b = turned(B, t, p); return { rho: 1, p: 1 + warmer(r, t, p, 0), bx: b[0], by: b[1], bz: b[2] }; }, (r, t, p) => even(B, r, t, p));
        let stages = 0; for (let q = 0; q < 4; q++) { m.limit(); m.diffuse(0.25); stages += m.stages; }
        let off = 0, moved = 0; each(m, (c, i, j, q) => { const at = [m.middle[0][i + 3], m.middle[1][j + 3], m.middle[2][q + 3]], dv = m.sphere.volume(i + 3, j + 3, q + 3), want = warmer(...at, 1); off += Math.abs(m.pr[c] - 1 - want) * dv; moved += Math.abs(want - warmer(...at, 0)) * dv; });
        return { off: off / moved, stages };
    };
    const over = run(false, 0.35, 16, 24), single = run(false, 0, 16, 24), beside = run(true, 0.35, 16, 24), fine = run(false, 0.35, 32, 48);
    console.log(`Heat along a field out of a spot beside a pole, 16 × 24 × 48 cells: off by ${percent(over.off, 0)} of all that it should change, with the axis of the grid elsewhere by ${percent(beside.off, 0)}, without groups of cells by ${percent(single.off, 0)} in ${single.stages} stages for ${over.stages}; on cells half as wide by ${percent(fine.off, 0)} (alike, and less on the finer)`);
    // a spot thirty times hotter than the rest beside a pole, in whole steps: no cell of a group may lose more heat than it has
    const B = [0.44, 0.22, 4.44], box = mhd({ cells: [10, 24, 48], extent: [0.7, Math.PI, 2 * Math.PI], sphere: [1, 0, 0], boundary: [['linetied', 'linetied'], 'pole', 'periodic'], eos: ideal({ T0: 1e6 }), share: 0, conduction: { units: u, stages: 60, saturation: false } });
    box.set((r, t, p) => { const b = turned(B, t, p); return { rho: 1, p: Math.hypot(r * Math.sin(t) * Math.cos(p) - 0.1, r * Math.sin(t) * Math.sin(p) - 0.04, r * Math.cos(t) - 1.35) < 0.14 ? 30 : 1, bx: b[0], by: b[1], bz: b[2] }; }, (r, t, p) => even(B, r, t, p));
    const had = box.total(c => box.en[c]), heat0 = box.total(c => 1.5 * box.pr[c]); box.step(); let coldest = Infinity; each(box, c => { coldest = Math.min(coldest, box.pr[c] / box.rho[c]); });
    console.log(`A spot of thirty times the heat beside a pole, one step: the coldest cell has ${coldest.toFixed(2)} (1, but for what the gas moves), and ${e((box.total(c => box.en[c]) - had) / heat0)} of the heat is made out of nothing (0)`);
});

// a field on the faces that alternates from cell to cell has no part in the middle of any cell, and nothing but `teeth` (mhd.js) takes it away: on a
// shell at rest it must die out, and a smooth field as weak must not
part('teeth', () => {
    const run = (e, rough) => { // from a potential along e, which goes up and down across it: from cell to cell, or in waves of eight cells
        const h = [0.05, 0.1, 0.1], others = [0, 1, 2].filter(q => q !== e), m = mhd({ cells: [12, 12, 8], ...whole, extent: [0.6, 1.2, 0.8], sphere: [1, 1, 0], boundary: [['held', 'held'], 'wall', 'periodic'], eos: ideal(), narrow: 0 });
        m.set(() => ({ rho: 1, p: 1, bx: e ? 0 : 3 }), (...x) => { const a = [0, 0, 0]; a[e] = 1e-3 * others.reduce((w, d) => w * Math.cos(Math.PI * (x[d] - m.middle[d][3] + h[d] / 2) / h[d] / (rough ? 1 : 4)), 1); return a; });
        const size = () => { let sum = 0; each(m, (c, i, j) => { if (i > 2 && i < 9 && j > 2 && j < 9) for (const q of others) sum += m.B[q][c] ** 2; }); return Math.sqrt(sum); }, before = size(); for (let q = 0; q < 40; q++) m.step(); return size() / before;
    };
    console.log(`A field that alternates from cell to cell on the faces of a shell, in the planes across r, θ and φ, keeps ${[0, 1, 2].map(e => percent(run(e, true), 1)).join(', ')} of its size over 40 steps (next to none), a smooth one, in waves of eight cells, ${percent(run(0, false), 1)} (100, but for the waves that it sets going)`);
});

// an open tube on the foot of the corona (transition.js), heated by 5·10⁵ erg cm⁻² s⁻¹ left within 0.7 R, with all losses: what it loses must not hang
// on the cells. (On cells of 0.25 Mm over a chromosphere, by TRAC, it loses 9.00·10¹² g/s, taken for the whole star, and is 1.90 MK hot at most)
part('tube', () => {
    const u = units({ length: Rsun, density: 1e8 * mp }), Mm = 1e8 / Rsun, GM = G * Msun, run = cell => {
        const widths = [axis({ low: 1, high: 15, zones: [{ to: 1, cell: cell * Mm }], growth: 0.08 })], heating = { map: new Float64Array(200) };
        const m = mhd({ cells: [widths[0].length], widths, extent: [0, 0.01, 1], sphere: [1, Math.PI / 2 - 0.005, 0], boundary: [['foot', 'outflow'], 'wall', 'periodic'], gravity: [-GM / Rsun ** 2 / (u.velocity / u.time), 0, 0], eos: ideal({ T0: u.temperature }), share: 0, conduction: { units: u, stages: 60 }, radiation: { units: u, floor: 2e4, heating }, floor: { rho: 1e-12, p: 1e-14 } });
        for (let i = m.g[0]; i < m.g[0] + m.n[0]; i++) { const a = m.sphere.low[i], b = m.sphere.high[i]; heating.map[i] = 5e5 * (Math.exp(-(a - 1) / 0.7) - Math.exp(-(b - 1) / 0.7)) / ((b ** 3 - a ** 3) / 3) / Rsun; }
        const depth = 2 * k * 1.2e6 / mp / (GM / Rsun); m.set(r => { const n = Math.max(3 * Math.exp((1 / r - 1) / depth), 0.03 / r ** 2); return { rho: n, p: 1.2 * n, vx: 2e7 * (1 - Math.exp((1 - Math.max(r, 1)) / 4)) / u.velocity, bx: 0.01 / r ** 2 }; });
        while (m.time < 45 * 3600 / u.time) m.step();
        let i = m.g[0]; while (m.sphere.arm[i] < 5) i++; let hot = 0; each(m, c => { hot = Math.max(hot, m.eos.temperature(m.rho[c], m.pr[c])); });
        let low = m.g[0]; while (m.sphere.arm[low + 1] < 1.05) low++; const w = (1.05 - m.sphere.arm[low]) / (m.sphere.arm[low + 1] - m.sphere.arm[low]);
        return [m.rho[i] * u.density * m.vel[0][i] * u.velocity * 4 * Math.PI * (m.sphere.arm[i] * Rsun) ** 2 / 1e12, hot / 1e6, m.rho[low] ** (1 - w) * m.rho[low + 1] ** w];
    };
    // and a loop of 300 Mm at 17° to the surface, 5·10⁶ erg cm⁻² s⁻¹ in it, on a foot as wide as the surface: against the steady state of a tube that
    // narrows to its own width right above its feet
    const L = 300 * 1e8, lean = 0.3, H = 5e6 / L, leaning = units({ length: 1e9, density: 1e9 * mp }), loop = mhd({ cells: [18], extent: [L * lean / leaning.length], boundary: [['foot', 'foot']], eos: ideal({ T0: leaning.temperature }), conduction: { units: leaning, stages: 60, upright: true }, radiation: { units: leaning, floor: 2e4, heating: { map: new Float64Array(200).fill(H) } }, share: 0 });
    loop.set(() => ({ rho: 1, p: 2, bx: 10 * lean / leaning.field, by: 10 * Math.sqrt(1 - lean * lean) / leaning.field })); while (loop.time < 8 * 3600 / leaning.time) loop.step();
    const { s } = spread([0, L], [], 400), width = upright(L, [10, 10], [10 * lean, 10 * lean], 0, 2e6), still = steadyLine({ s, B: s.map(x => width(x, 10)), z: s.map(() => 0), H: s.map(() => H) });
    console.log(`A loop at a slant on a foot as wide as the surface: ${(loop.value(loop.rho, 8) * 10).toFixed(2)}·10⁸ cm⁻³ and ${loop.eos.temperature(loop.value(loop.rho, 8), loop.value(loop.pr, 8)).toPrecision(3) / 1e6} MK at its top (${(still.n[200] / 1e8).toFixed(2)}, ${(still.T[200] / 1e6).toFixed(2)})`);
    // and 3·10⁻⁵ g cm⁻² of gas at 20 000 K laid on a foot under lines that rise by 1° only, where a tube is a fiftieth as wide as the surface under it
    const grazing = [axis({ low: 1, high: 1.6, zones: [{ to: 1, cell: 8.5 * Mm }], growth: 0.06 })], lying = upright => { const pond = mhd({ cells: [grazing[0].length], widths: grazing, extent: [0, 0.01, 1], sphere: [1, Math.PI / 2 - 0.005, 0], boundary: [['foot', 'hydrostatic'], 'wall', 'periodic'], gravity: [-GM / Rsun ** 2 / (u.velocity / u.time), 0, 0], eos: ideal({ T0: u.temperature }), conduction: { units: u, stages: 60, upright }, radiation: { units: u, floor: 2e4, heating: { map: new Float64Array(200).fill(1e-6) } }, floor: { rho: 1e-10, p: 1e-12 } });
    const scale = 2 * k * 1.2e6 / mp / (GM / Rsun), cold = () => { let sum = 0; each(pond, (c, i) => { if (pond.eos.temperature(pond.rho[c], pond.pr[c]) < 3e5) sum += pond.rho[c] * pond.sphere.volume(i + 3, 0, 0); }); return sum; };
    pond.set(r => { const n = 1.5 * Math.exp((1 / r - 1) / scale), lies = r < 1 + 8.5 * Mm; return { rho: lies ? 200 : n, p: lies ? 4 : 1.2 * n, bx: 0.06 / u.field / r ** 2, bz: 3 / u.field / r }; }); pond.fill(); pond.primitives(); const laid = cold(); while (pond.time < 2 * 3600 / u.time) pond.step(); return cold() / laid; };
    console.log(`Cold gas laid on a foot under lines that rise by 1°: ${percent(lying(true), 0)} of it still lies there two hours later, where only the tube lets it down ${percent(lying(false), 0)}`);
    const [a, b, c] = [4, 8.5, 17].map(run);
    console.log(`An open tube on a foot of the corona, on cells of 4, 8.5 and 17 Mm there: ${[a, b, c].map(v => v[0].toFixed(2)).join(', ')}·10¹² g/s (9.00), at most ${[a, b, c].map(v => v[1].toFixed(2)).join(', ')} MK (1.90), ${[a, b, c].map(v => v[2].toFixed(2)).join(', ')}·10⁸ cm⁻³ at 1.05 R (0.95)`);
});

// a radial wind by heat and classical conduction alone, from a base held at 3·10⁸ cm⁻³ and 0.5 MK, heated by 5·10⁵ erg cm⁻² s⁻¹ left within 0.7 R, against
// Sandbæk, Leer & Hansteen (1994), Table 1
part('conduction', () => {
    const u = units({ length: Rsun, density: 1e8 * mp }), GM = G * Msun, depth = 2 * k * 5e5 / mp / (GM / Rsun), below = r => 3 * Math.exp((1 / r - 1) / depth), run = top => {
        const widths = [axis({ low: 1, high: top, zones: [{ to: 1, cell: 0.01 }], growth: 0.12 })], heating = { map: new Float64Array(200) };
        const m = mhd({ cells: [widths[0].length], widths, extent: [0, 0.01, 1], sphere: [1, Math.PI / 2 - 0.005, 0], boundary: [['reservoir', 'outflow'], 'wall', 'periodic'], gravity: [-GM / Rsun ** 2 / (u.velocity / u.time), 0, 0], eos: ideal({ T0: u.temperature }), reservoir: { rho: below, p: r => 0.5 * below(r) }, share: 0, conduction: { units: u, coefficient: 7.8e-7, stages: 60, saturation: false }, radiation: { units: u, floor: 2e4, heating, losses: new Float64Array(200) }, floor: { rho: 1e-12, p: 1e-14 } });
        for (let i = m.g[0]; i < m.g[0] + m.n[0]; i++) { const a = m.sphere.low[i], b = m.sphere.high[i]; heating.map[i] = 5e5 * (Math.exp(-(a - 1) / 0.7) - Math.exp(-(b - 1) / 0.7)) / ((b ** 3 - a ** 3) / 3) / Rsun; }
        m.set(r => { const T = r < 1 ? 0.5 : 1.2 * Math.min(1, 0.42 + 8 * (r - 1)), v = 3e7 * (1 - Math.exp((1 - Math.max(r, 1)) / 4)) + 1e4, n = r < 1 ? below(r) : Math.min(3, 2e8 * 215 ** 2 / r ** 2 / v / 1e8 * 10); return { rho: n, p: n * T, vx: v / u.velocity, bx: 0.01 / r ** 2 }; });
        while (m.time < 1.5 * 86400 / u.time) m.step();
        const T = i => m.eos.temperature(m.rho[i], m.pr[i]), at = r => { let i = m.g[0]; while (m.sphere.arm[i + 1] < r) i++; const w = (r - m.sphere.arm[i]) / (m.sphere.arm[i + 1] - m.sphere.arm[i]); return (T(i) * (1 - w) + T(i + 1) * w) / 1e6; }; return { m, T, at };
    };
    const { m, T, at } = run(30), near = run(14); let hot = 0, sonic = 0; const last = m.g[0] + m.n[0] - 4; for (let i = m.g[0]; i <= last; i++) { hot = Math.max(hot, T(i)); if (!sonic && m.sphere.arm[i] > 1.2 && m.vel[0][i] * u.velocity > Math.sqrt(2 * k * T(i) / mp)) sonic = m.sphere.arm[i]; }
    console.log(`A wind by heat and conduction alone: ${(m.rho[last] * m.vel[0][last] * u.velocity * (m.sphere.arm[last] / 215.03) ** 2).toFixed(1)}·10⁸ cm⁻² s⁻¹ at 1 AU (18.2), at most ${(hot / 1e6).toFixed(2)} MK (1.96), as fast as the sound of one temperature at ${sonic.toFixed(1)} R (2.8); ${near.at(12).toFixed(3)} MK at 12 R with the end at 14 (${at(12).toFixed(3)} with it at 30)`);
});

// the light of a disk dark at its limb that an electron over it scatters: by the formulas against a sum over the disk; and the brightness of a
// corona n ∝ r⁻⁶ on the cells of a shell, seen past the star, against a fine sum along the lines of sight
part('light', () => {
    const disk = (r, chi) => { // the phase function (1 + cos²)/2 over all that the electron sees of the disk, in units of π r_e²/2
        const top = Math.asin(1 / r), N = 300, M = 60; let sum = 0;
        for (let i = 0; i < N; i++) { const w = top * (i + 0.5) / N, mu = Math.sqrt(Math.max(0, 1 - (r * Math.sin(w)) ** 2)); for (let j = 0; j < M; j++) { const c = Math.sin(w) * Math.cos(2 * Math.PI * (j + 0.5) / M) * Math.sin(chi) + Math.cos(w) * Math.cos(chi); sum += (0.4 + 0.6 * mu) * (1 + c * c) / 2 * Math.sin(w) * top / N * 2 * Math.PI / M; } }
        return 2 * sum / Math.PI;
    };
    let worst = 0; for (const r of [1.05, 1.5, 4]) for (const chi of [0, 0.6, Math.PI / 2]) { const [t, p] = scattered(r); worst = Math.max(worst, Math.abs((2 * t - Math.sin(chi) ** 2 * p) / disk(r, chi) - 1)); }
    const widths = [axis({ low: 1, high: 25, zones: [{ to: 1, cell: 0.012 }], growth: 0.06 })], m = mhd({ cells: [widths[0].length, 64], widths, ...whole, boundary: [['linetied', 'outflow'], 'pole', 'periodic'], passive: true }), n = new Float64Array(m.size);
    for (let j = 0; j < m.N[1]; j++) for (let i = 0; i < m.N[0]; i++) n[m.at(i, j, 0)] = Math.log10(1e8 * m.middle[0][i] ** -6);
    const K = brightness(m, n, Rsun), fine = b => { let sum = 0; for (let q = 0; q < 40000; q++) { const s = b * Math.sinh(6 * (q + 0.5) / 40000), r = Math.hypot(b, s), [t, p] = scattered(r); sum += 1e8 * r ** -6 * (2 * t - (b / r) ** 2 * p) * b * Math.cosh(6 * (q + 0.5) / 40000) * 6 / 40000; } return Math.PI * 2.8179403e-13 ** 2 / 2 * Rsun * 2 * sum; };
    console.log(`The light that electrons scatter: by its formulas off by ${e(worst)} at most from a sum over the disk (0); a corona of n ∝ r⁻⁶ seen on the cells of a star off by ${[1.1, 1.5, 2.5].map(b => percent(Math.max(...[[0, b], [b, 0]].map(([x, z]) => Math.abs(K(x, z) / fine(b) - 1))), 1)).join(', ')} at 1.1, 1.5 and 2.5 R (0)`);
});
