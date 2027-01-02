import { axis } from './axis.js';
import { births } from './births.js';
import { browser } from './browser.js';
import { corona } from './corona.js';
import { ideal } from './eos.js';
import { flare, measure as flareMeasure, sheet as flareSheet } from './flare.js';
import { friction } from './friction.js';
import { gem, measure } from './gem.js';
import { globe } from './globe.js';
import { heating } from './heating.js';
import { mhd } from './mhd.js';
import { mhdDevice } from './mhd-device.js';
import { foot, measure as prominenceMeasure, pour, prominence2d } from './prominence2d.js';
import { Msun, Rsun, k, mp } from './constants.js';
import { setup } from './setup.js';
import { shellHeating } from './shell-lines.js';
import { spread, steadyLine } from './steady.js';
import { units } from './units.js';
import { dipoleWind, through } from './wind.js';

// every line is for the eye, with the JS core or what it should be beside it; but a line with a number that is none fails the suite
const say = console.log;
console.log = line => { say(line); if (/NaN|Infinity|undefined/.test(line)) process.exitCode = 1; };

// The corona of stage 3 on the GPU (friction-gpu.js) against friction.js: a dipole of 5 G with a region of ±100 G in it, whose poles
// turn while the wind blows, the same steps by both
{
    const c = corona({ grid: [16, 48, 128], source: 2.5 }), settings = { relaxation: { surface: 3.2e15, power: 2 }, polar: 45, hyperdiffusion: 1e31, outflow: { speed: 100, width: 0.1 } }, { ns, np, layer: L } = c, F = (ns + 1) * np;
    const state = { flux: 2 * Math.PI * (0.1 * Rsun) ** 2 * 100, width: 0.1, poles: [{ latitude: 0.35, longitude: 1, sign: 1 }, { latitude: 0.35, longitude: 1.3, sign: -1 }] }, dot = (th, ph, p) => Math.cos(th) * Math.sin(p.latitude) + Math.sin(th) * Math.cos(p.latitude) * Math.cos(ph - p.longitude);
    const own = Float64Array.from({ length: L }, (_, n) => state.poles.reduce((sum, p) => sum + 100 * p.sign * Math.exp(-0.5 * (Math.acos(Math.min(1, dot(Math.acos(c.sCell[Math.floor(n / np)]), (n % np + 0.5) * c.dp, p))) / 0.1) ** 2), 0));
    c.solve(own.map((v, n) => v + 5 * c.sCell[Math.floor(n / np)]));
    const field = c.volume(), chi = c.stream(new Float64Array(L)), cpu = friction(c, settings, Rsun), gpu = friction(c, settings, Rsun, { single: true }), still = [new Float64Array(L), new Float64Array(F)], turned = [new Float64Array(L), new Float64Array(F)];
    births(c, Rsun).turn(state, 0.1 * state.flux ** 2, own, ...turned);
    cpu.fromField(field, chi);
    gpu.fromField(field, chi);
    const device = await browser('src/friction-gpu.html'), { geometry, offsets, constants } = gpu.device(), edges = [still, turned].map(([T, P]) => { const a = new Float64Array(L), b = new Float64Array(F); gpu.setBoundary(chi, T, P, a, b); return [a, b]; }), steps = 60, dt = 0.8 * cpu.dtMax;
    await device.call({ task: 'init', grid: { nr: c.nr, ns, np }, constants, offsets }, [geometry, gpu.Ar, gpu.At, gpu.Ap]);
    const { arrays } = await device.call({ task: 'day', steps, dt, read: 'B' }, [edges[0][0], edges[1][0], edges[0][1], edges[1][1]].map(a => Float32Array.from(a)));
    await device.close();
    for (let s = 1; s <= steps; s++) { cpu.setBoundary(chi, turned[0].map(v => v * s / steps), turned[1].map(v => v * s / steps)); cpu.advance(dt); }
    cpu.curlA();
    const apart = [cpu.Br, cpu.Bt, cpu.Bp].map((b, q) => { let most = 0; for (let n = 0; n < b.length; n++) most = Math.max(most, Math.abs(b[n] - arrays[q][n])); return most; }), moved = Math.max(...cpu.Bp.map((v, n) => Math.abs(v - field.Bp[n])));
    console.log(`Magnetofriction on the GPU against the JS core, 16 × 48 × 128 cells, ${steps} steps while the poles of a region of ±100 G turn: B_r, B_θ, B_φ within ${apart.map(v => v.toExponential(1)).join(', ')} G; B_φ has changed by up to ${moved.toFixed(0)} G`);
}

// The MHD core on the GPU against the JS core (`npm run checks:gpu`, Chrome with WebGPU): the same problems from the same states,
// the GPU in single precision. Brio–Wu (1D), the Orszag–Tang vortex (2D), the field loop (2D) and a circularly polarized Alfvén
// wave along (1, 1, 1) on 16³, 32³ and 64³ (3D), which must converge as h² on the GPU too

const typical = (a, b, array) => { // the mean of |a − b| over the active cells, over the largest |a|
    let sum = 0, top = 0;
    for (let k = 0; k < a.n[2]; k++) for (let j = 0; j < a.n[1]; j++) for (let i = 0; i < a.n[0]; i++) { sum += Math.abs(a.value(a[array], i, j, k) - b.value(b[array], i, j, k)); top = Math.max(top, Math.abs(a.value(a[array], i, j, k))); }
    return sum / (a.n[0] * a.n[1] * a.n[2]) / top;
};
const until = (m, t) => { const t0 = performance.now(); while (m.time < t - 1e-12) m.step(t - m.time); return (performance.now() - t0) / 1e3; };
const difference = (a, b, array) => { // the largest |a − b| over the active cells, over the largest |a|
    let worst = 0, top = 0;
    for (let k = 0; k < a.n[2]; k++) for (let j = 0; j < a.n[1]; j++) for (let i = 0; i < a.n[0]; i++) {
        const x = a.value(a[array], i, j, k), y = b.value(b[array], i, j, k);
        worst = Math.max(worst, Math.abs(x - y));
        top = Math.max(top, Math.abs(x));
    }
    return worst / top;
};
const pair = async (make, t) => {
    const cpu = make(), gpu = make(), device = await mhdDevice(gpu), run = await device.run(t);
    await device.pull();
    await device.close();
    return { cpu, gpu, run, cpuSeconds: until(cpu, t), adapter: device.adapter };
};

const brio = await pair(() => {
    const m = mhd({ cells: [400], extent: [1], eos: ideal({ gamma: 2 }), boundary: ['outflow'] });
    m.set(x => x < 0.5 ? { rho: 1, p: 1, bx: 0.75, by: 1 } : { rho: 0.125, p: 0.1, bx: 0.75, by: -1 });
    return m;
}, 0.1);
console.log(`The MHD core on the GPU (${brio.adapter}) against the JS core:`);
console.log(`  Brio–Wu, 400 cells, t = 0.1: ρ within ${difference(brio.cpu, brio.gpu, 'rho').toExponential(1)}, p within ${difference(brio.cpu, brio.gpu, 'pr').toExponential(1)}`);

const B0 = 1 / Math.sqrt(4 * Math.PI), tp = 2 * Math.PI;
const ot = await pair(() => {
    const m = mhd({ cells: [128, 128], extent: [1, 1] });
    m.set((x, y) => ({ rho: 25 / (36 * Math.PI), p: 5 / (12 * Math.PI), vx: -Math.sin(tp * y), vy: Math.sin(tp * x) }), (x, y) => [0, 0, B0 * (Math.cos(tp * y) / tp + Math.cos(2 * tp * x) / (2 * tp))]);
    return m;
}, 0.5);
console.log(`  Orszag–Tang, 128², t = 0.5: ρ within ${typical(ot.cpu, ot.gpu, 'rho').toExponential(1)} on average and ${difference(ot.cpu, ot.gpu, 'rho').toExponential(1)} in the worst cell, at a shock, ∇·B ${ot.gpu.divergence().toExponential(1)}; ` +
    `${ot.run.seconds.toFixed(2)} s against ${ot.cpuSeconds.toFixed(1)} s in JS`);

const loop = await pair(() => {
    const m = mhd({ cells: [128, 64], extent: [2, 1] });
    m.set(() => ({ rho: 1, p: 1, vx: 2, vy: 1 }), (x, y) => { const r = Math.hypot(x - 1, y - 0.5); return [0, 0, r < 0.3 ? 1e-3 * (0.3 - r) : 0]; });
    return m;
}, 2);
const magnetic = m => m.total(c => 0.5 * (m.cb[0][c] ** 2 + m.cb[1][c] ** 2));
console.log(`  the field loop, 128×64, t = 2: magnetic energy ${magnetic(loop.gpu).toExponential(4)} against ${magnetic(loop.cpu).toExponential(4)}, ∇·B ${loop.gpu.divergence().toExponential(1)}`);

const kh = [1, 1, 1].map(v => v / Math.sqrt(3)), e1 = [1, -1, 0].map(v => v / Math.sqrt(2)), e2 = [1, 1, -2].map(v => v / Math.sqrt(6)), amp = 0.1, K = Math.PI * Math.sqrt(3), waves = [];
for (const N of [16, 32, 64]) {
    const m = mhd({ cells: [N, N, N], extent: [2, 2, 2] }), phase = (x, y, z) => Math.PI * (x + y + z);
    m.set((x, y, z) => { const f = phase(x, y, z), w = [0, 1, 2].map(q => amp * (Math.sin(f) * e1[q] + Math.cos(f) * e2[q])); return { rho: 1, p: 0.1, vx: w[0], vy: w[1], vz: w[2], bx: kh[0] + w[0], by: kh[1] + w[1], bz: kh[2] + w[2] }; },
        (x, y, z) => { const f = phase(x, y, z), r = [x, y, z], cross = [kh[1] * r[2] - kh[2] * r[1], kh[2] * r[0] - kh[0] * r[2], kh[0] * r[1] - kh[1] * r[0]]; return [0, 1, 2].map(q => 0.5 * cross[q] + amp / K * (Math.sin(f) * e1[q] + Math.cos(f) * e2[q])); });
    const before = [0, 1, 2].map(q => Float64Array.from(m.cb[q])), device = await mhdDevice(m), run = await device.run(2 / Math.sqrt(3));
    await device.pull();
    await device.close();
    let err = 0;
    for (let z = 0; z < N; z++) for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) { const c = m.at(i + m.g[0], j + m.g[1], z + m.g[2]); for (let q = 0; q < 3; q++) err += Math.abs(m.cb[q][c] - before[q][c]) / N ** 3; }
    waves.push({ N, err, div: m.divergence(), ns: run.seconds / run.steps / N ** 3 * 1e9 });
}
console.log(`  the Alfvén wave along (1, 1, 1) after a period: L1 errors ${waves.map(w => `${w.err.toExponential(2)} on ${w.N}³`).join(', ')} (orders ${waves.slice(1).map((w, q) => Math.log2(waves[q].err / w.err).toFixed(2)).join(', ')}), ` +
    `∇·B ≤ ${Math.max(...waves.map(w => w.div)).toExponential(1)}; ${waves.at(-1).ns.toFixed(0)} ns a cell-step on 64³`);

const nx = 16, ny = 64, gy = -1, hy = 8 / ny, rows = [1];
for (let j = 1; j < ny; j++) rows.push(rows[j - 1] * (1 + gy * hy / 2) / (1 - gy * hy / 2));
const stratified = mhd({ cells: [nx, ny], extent: [2, 8], boundary: ['periodic', 'hydrostatic', 'periodic'], gravity: [0, gy, 0] }), row = y => rows[Math.min(ny - 1, Math.floor(y / hy))];
stratified.set((x, y) => ({ rho: row(y), p: row(y), bx: 0.5 }));
const held = await mhdDevice(stratified);
await held.run(5);
await held.pull();
await held.close();
let fastest = 0, moved = 0;
for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) { fastest = Math.max(fastest, Math.hypot(stratified.value(stratified.vel[0], i, j), stratified.value(stratified.vel[1], i, j))); moved = Math.max(moved, Math.abs(stratified.value(stratified.rho, i, j) / rows[j] - 1)); }
console.log(`  an atmosphere of 8 scale heights in hydrostatic balance after 5 sound times: |v| ≤ ${fastest.toExponential(1)}, the density moved by ${moved.toExponential(1)}`);

const u = units(), eos = ideal({ T0: u.temperature }), chi = 3.53e-13, exact = t => (3e6 ** 2.5 - 2.5 * 1e9 * chi * t / (3 * k)) ** (1 / 2.5), temperatures = [];
for (const [start, rate] of [[3e6, 0], [2e6, 1e18 * chi * 2e6 ** -1.5]]) {
    const m = mhd({ cells: [8, 8], extent: [1, 1], eos, radiation: { units: u, heating: { rate } } });
    m.set(() => ({ rho: 1, p: start / u.temperature }));
    const device = await mhdDevice(m);
    await device.run((rate ? 3000 : 600) / u.time);
    await device.pull();
    await device.close();
    temperatures.push(eos.temperature(m.value(m.rho, 3, 3), m.value(m.pr, 3, 3)));
}
console.log(`  radiation: from 3 MK after 600 s ${(temperatures[0] / 1e6).toFixed(5)} MK, exactly ${(exact(600) / 1e6).toFixed(5)}; heated by its losses at 2 MK, after 3000 s ${(temperatures[1] / 1e6).toFixed(5)} MK`);

const along = [];
for (const across of [false, true]) {
    const m = mhd({ cells: [32, 32], extent: [1, 1], eos, conduction: { units: u, stages: 9, saturation: false } });
    const mode = (x, y) => Math.sin(2 * Math.PI * (across ? x - y : x + y));
    m.set((x, y) => ({ rho: 1, p: 1 + 1e-3 * mode(x, y) }), (x, y) => [0, 0, (y - x) / Math.SQRT2]);
    const device = await mhdDevice(m);
    await device.run(0.7 / (m.heat.kappa / 1.5 * 8 * Math.PI ** 2));
    await device.pull();
    await device.close();
    let a = 0;
    for (let j = 0; j < 32; j++) for (let i = 0; i < 32; i++) a += 2 * (m.value(m.pr, i, j) - 1) * mode((i + 0.5) / 32, (j + 0.5) / 32) / (1024 * 1e-3);
    along.push(across ? a : a / Math.exp(-0.7));
}
console.log(`  conduction along a field at 45° on 32²: a mode along it decays as it should to ${((along[0] - 1) * 100).toFixed(2)}%, one across it keeps ${along[1].toFixed(4)} of itself`);

// a static corona of β = 0.02 (2.5 MK, 10⁹ cm⁻³, a vertical 36 G) beside a static band at 30 MK that drives conduction to 128 stages:
// nothing may change. Rounding in the stages of the total energy, here fifty times the thermal, once took it down by a fifth
{
    const cu = units({ length: 1e9, density: 1e9 * mp, temperature: 1e6 }), h = 0.0488e8 / cu.length;
    const m = mhd({ cells: [128, 32], extent: [128 * h, 32 * h], eos: ideal({ T0: cu.temperature }), conduction: { units: cu, coefficient: 8e-7, stages: 128, saturation: false } });
    const hot = x => x > 96 * h && x < 112 * h;
    m.set(x => hot(x) ? { rho: 2.5 / 30, p: 2.5 } : { rho: 1, p: 2.5 }, x => [0, 0, -36 / cu.field * x]);
    const device = await mhdDevice(m), run = await device.run(0.004);
    await device.pull();
    await device.close();
    let drift = 0;
    for (let j = 0; j < 32; j++) for (let i = 4; i < 88; i++) drift = Math.max(drift, Math.abs(m.value(m.pr, i, j) / 2.5 - 1));
    console.log(`  a static corona at β = 0.02 beside a 30 MK band, ${run.steps} steps of ${run.stages.toFixed(0)} stages: the temperature kept to ${drift.toExponential(1)}`);
}

// conduction where T changes much within the step, as checks.js has it: a hot spot a cell wide along the field, a front of 30 MK running
// into 3 MK, and plasma pressed together at 600 km/s; and the spot along the diagonal of a plane, its flux saturated
{
    const cu = units({ length: 1e9, density: 1e9 * mp, temperature: 1e6 }), ceos = ideal({ T0: cu.temperature });
    const line = (N, cell, B, T, v = () => 0, rho = at => 2 / T(at)) => { const m = mhd({ cells: [N], extent: [N * cell * 1e5 / cu.length], eos: ceos, boundary: ['outflow'], conduction: { units: cu, coefficient: 8e-7, stages: 128, saturation: false } });
        m.set(x => { const at = x * cu.length / (cell * 1e5) - N / 2; return { rho: rho(at), p: rho(at) * T(at), vx: v(at) * 1e5 / cu.velocity, bx: B / cu.field }; }); return m; };
    const plane = () => { const m = mhd({ cells: [32, 32], extent: [0.624, 0.624], eos: ceos, boundary: ['outflow', 'outflow', 'periodic'], conduction: { units: cu, coefficient: 8e-7, stages: 128, saturation: true, reach: 100 } });
        m.set((x, y) => ({ rho: 2 / (2 + 18 * Math.exp(-((x - 0.312) ** 2 + (y - 0.312) ** 2) / 0.03 ** 2)), p: 2 }), (x, y) => [0, 0, 15 * (y - x) / Math.SQRT2]); return m; };
    const spot = await pair(() => line(65, 195, 35, at => 2 + 18 * Math.exp(-at * at)), 4e-4), front = await pair(() => line(200, 195, 35, at => at < -50 ? 30 : 3, undefined, () => 1), 0.002);
    const pressed = await pair(() => line(64, 50, 5, () => 2, at => -600 * Math.tanh(at / 8)), 0.02), flat = await pair(plane, 1e-3);
    const T = m => { let top = 0; for (let j = 0; j < m.n[1]; j++) for (let i = 0; i < m.n[0]; i++) top = Math.max(top, m.eos.temperature(m.value(m.rho, i, j), m.value(m.pr, i, j)) / 1e6); return top.toFixed(3); };
    const reach = m => Array.from({ length: m.n[0] }, (_, i) => m.eos.temperature(m.value(m.rho, i), m.value(m.pr, i)) / 1e6).findIndex(v => v < 6) - 50;
    console.log(`  conduction where T changes much within the step: a spot of 20 MK ${T(spot.gpu)} MK (JS ${T(spot.cpu)}) after ${spot.run.steps} steps, a front ${reach(front.gpu)} cells on (${reach(front.cpu)}) after ${front.run.steps}, plasma pressed together ${T(pressed.gpu)} MK (${T(pressed.cpu)}) after ${pressed.run.steps}, ` +
        `a spot in a plane with a saturated flux ${T(flat.gpu)} (${T(flat.cpu)}) after ${flat.run.steps}; p within ${[spot, front, pressed, flat].map(q => difference(q.cpu, q.gpu, 'pr').toExponential(1)).join(', ')} of JS`);
}

const ohmic = mhd({ cells: [32, 4], extent: [1, 0.125], resistivity: 0.01 });
ohmic.set(x => ({ rho: 1, p: 1, bz: Math.cos(2 * Math.PI * x) }), x => [0, 0, -Math.cos(2 * Math.PI * x) / (2 * Math.PI)]);
const before = ohmic.total(c => ohmic.en[c]), decay = await mhdDevice(ohmic);
await decay.run(1 / (0.01 * 4 * Math.PI ** 2));
await decay.pull();
await decay.close();
let amplitude = 0;
for (let i = 0; i < 32; i++) amplitude -= 2 * ohmic.value(ohmic.cb[1], i, 1) * Math.sin(2 * Math.PI * (i + 0.5) / 32) / 32;
console.log(`  resistivity: a force-free field after one e-folding time off by ${(100 * (amplitude / Math.exp(-1) - 1)).toFixed(3)}% on 32 cells, the total energy kept to ${(ohmic.total(c => ohmic.en[c]) / before - 1).toExponential(1)}`);

const reconnection = await pair(() => gem({ cells: [128, 64] }), 5), start = measure(gem({ cells: [128, 64] })), [a, b] = [reconnection.cpu, reconnection.gpu].map(measure);
console.log(`  GEM, 128×64, t = 5: the reconnected flux ${b.flux.toFixed(5)} against ${a.flux.toFixed(5)}, J_z at the X line ${b.jX.toFixed(4)} against ${a.jX.toFixed(4)}; ` +
    `on the GPU the mass kept to ${(b.mass / start.mass - 1).toExponential(1)}, the energy to ${(b.energy / start.energy - 1).toExponential(1)}, the field across the walls ${b.wall.toExponential(1)}`);

const varying = await pair(() => {
    const m = mhd({ cells: [64], extent: [1], resistivity: { uniform: 0.002, trigger: { eta: 0.01, center: [0.5], radius: 0.1, until: Infinity } } });
    m.set(x => ({ rho: 1e6, p: 1e3, by: -Math.sin(2 * Math.PI * x), bz: Math.cos(2 * Math.PI * x) }));
    return m;
}, 2);
let apart = 0;
for (let i = 0; i < 64; i++) for (const q of [1, 2]) apart = Math.max(apart, Math.abs(varying.cpu.value(varying.cpu.cb[q], i) - varying.gpu.value(varying.gpu.cb[q], i)));
console.log(`  resistivity varying in space, 64 cells, t = 2: B within ${apart.toExponential(1)} of JS`);

// fast reconnection at a spot of resistivity that stays: the inflow beside the sheet, over the Alfvén speed there, must settle near
// M = (η₀/(l v_A))^½ [5(1 + β)/(2(4 + 5β))]^¼, which Baty, Forbes & Priest (2014, Phys. Plasmas 21, 112111, eq. 34) derived for η₀
// exp(−y²/l²) along the sheet, v_A and β just beside it; their own runs lie 5% under and 8% over it. The core's trigger has this
// curvature at the X point for R = √3 l
{
    const eta0 = 5e-4, l = 0.3, w = 0.1;
    const across = axis({ high: 1, zones: [{ to: 0.05, cell: 0.003 }], growth: 0.08, symmetric: true }), along = axis({ high: 2, zones: [{ to: 0.4, cell: 0.02 }], growth: 0.04, symmetric: true });
    const m = mhd({ cells: [across.length, along.length], widths: [across, along], boundary: ['outflow', 'outflow', 'periodic'], resistivity: { trigger: { eta: eta0, center: [1, 2], radius: Math.sqrt(3) * l, until: Infinity } } });
    m.set(x => ({ rho: 1, p: 0.175 + (1 - Math.tanh((x - 1) / w) ** 2) / 2 }), x => [0, 0, -w * Math.log(Math.cosh((x - 1) / w))]);
    const device = await mhdDevice(m), row = Array.from({ length: across.length / 2 }, (_, i) => m.at(m.g[0] + across.length / 2 + i, m.g[1] + along.length / 2, 0)), seen = [];
    for (const t of [8, 10, 12]) {
        await device.run(t);
        const v = await device.sample(row), current = i => (v[i + 1][6] - v[i - 1][6]) / (m.middle[0][m.g[0] + across.length / 2 + i + 1] - m.middle[0][m.g[0] + across.length / 2 + i - 1]);
        let i = 1;
        while (current(i) > current(1) / 20) i++; // the edge of the sheet
        const [rho, flow, , , e, bx, by] = v[i], field2 = bx * bx + by * by, vA = Math.sqrt(field2 / rho), beta = 2 * (m.eos.gamma - 1) * e / field2;
        seen.push([-flow / rho / vA, Math.sqrt(eta0 / l / vA) * (5 * (1 + beta) / (2 * (4 + 5 * beta))) ** 0.25]);
    }
    await device.close();
    console.log(`  reconnection at a fixed spot of resistivity, ${across.length}×${along.length}: the inflow at t = 8, 10, 12 ${seen.map(q => q[0].toFixed(4)).join(', ')} of the Alfvén speed beside the sheet, by the formula ${seen.map(q => q[1].toFixed(4)).join(', ')}`);
}

// the flare of stage 5e in a small box for 3 s, its physics at once: gravity, a photosphere below and an open top, the trigger,
// conduction along the field in as many stages as it takes, radiation and the heating that holds the atmosphere, the rows above 51.2 Mm
// widening. The anomalous resistivity is tried by itself on a quarter of the cells, the trigger over at once and the threshold low
// enough for it to reconnect: set in by the drift speed, as Yokoyama & Shibata have it; and with the trigger that of sheets
// thinner than a given thickness, on columns that widen away from the sheet, there also the electric field that the two give up the
// sheet, as read back from the last step, and its sum over the time, which must be the flux reconnected
const { cfg } = setup('config.json', 'flare', true), box = { ...cfg, cells: [64, 128], width: 12.8, height: 51.2, reach: 70, growth: 0.05, trigger: { ...cfg.trigger, height: 58 } }; // (the trigger among the widening rows, so that they are tried)
const alone = { ...box, cells: [32, 64], trigger: { ...box.trigger, until: 1e-3 } }, drift = { ...alone, anomalous: { coefficient: 1e-4, threshold: 1, max: 0.1, scale: 10 } };
const thin = { ...box, cells: [32, 64], columns: { cell: 0.3, within: 1.5, growth: 0.05 }, anomalous: { thickness: 2, strength: 0.3 } };
const fu = flare(box).u, three = 3 / fu.time, small = await pair(() => flare(box).m, three), switched = await pair(() => flare(drift).m, three), narrow = await pair(() => flare(thin).m, three);
const [fa, fb, da, db, ta, tb] = [small.cpu, small.gpu, switched.cpu, switched.gpu, narrow.cpu, narrow.gpu].map(m => flareMeasure(m, fu, 3));
const given = await (async () => { // up the middle of the sheet: ηJ_z against what JS makes of the same state, and its sum over the time against that of JS
    const { m } = flare(thin), device = await mhdDevice(m), column = Array.from({ length: m.n[1] }, (_, j) => m.at(m.g[0] + m.n[0] / 2, m.g[1] + j, 0)), [sx, sy] = m.s;
    await device.run(three);
    await device.run(three); // (a step of no length, which takes the field anew)
    const read = await device.sample(column);
    await device.pull();
    await device.close();
    m.resistivityAt(three);
    const way = (d, i) => m.middle[d][i] - m.middle[d][i - 1], X = flareSheet(m, fu, read.map(v => v[5])).principal, off = [0, 0], top = [0, 0];
    column.forEach((c, j) => {
        if (!j) return; // (no field on the photosphere)
        const current = (m.B[1][c] - m.B[1][c - sx]) / way(0, m.g[0] + m.n[0] / 2) - (m.B[0][c] - m.B[0][c - sy]) / way(1, m.g[1] + j), field = (m.eta[c] + m.eta[c - sx] + m.eta[c - sy] + m.eta[c - sx - sy]) / 4 * current;
        [[read[j][10], field], [read[j][12], narrow.cpu.tally[c]]].forEach(([mine, js], q) => { off[q] = Math.max(off[q], Math.abs(mine - js)); top[q] = Math.max(top[q], Math.abs(js)); });
    });
    return { field: off[0] / top[0], sum: off[1] / top[1], share: read[X.row][12] / -X.a };
})();
let hotter = 0, faster = 0;
for (let j = 0; j < small.cpu.n[1]; j++) for (let i = 0; i < 64; i++) {
    hotter = Math.max(hotter, Math.abs(small.cpu.value(small.cpu.pr, i, j) / small.cpu.value(small.cpu.rho, i, j) - small.gpu.value(small.gpu.pr, i, j) / small.gpu.value(small.gpu.rho, i, j)));
    faster = Math.max(faster, Math.abs(small.cpu.value(small.cpu.vel[0], i, j) - small.gpu.value(small.gpu.vel[0], i, j)), Math.abs(small.cpu.value(small.cpu.vel[1], i, j) - small.gpu.value(small.gpu.vel[1], i, j)));
}
console.log(`  a small flare, 64×128 over 12.8 × 51.2 Mm and ${small.cpu.n[1] - 128} rows more up to 70, 3 s: T_max ${(fb.Tmax / 1e6).toFixed(3)} MK against ${(fa.Tmax / 1e6).toFixed(3)}, reconnected flux ${fb.flux.toExponential(3)} against ${fa.flux.toExponential(3)} Mx/cm, ` +
    `T within ${(hotter * fu.temperature / 1e6).toFixed(4)} MK and v within ${(faster * fu.velocity / 1e5).toFixed(2)} km/s of JS; ${small.run.seconds.toFixed(1)} s against ${small.cpuSeconds.toFixed(0)} s in JS; by the anomalous resistivity alone, on 32×64: ${db.flux.toExponential(3)} against ${da.flux.toExponential(3)} Mx/cm, η up to ${db.eta.toExponential(3)} against ${da.eta.toExponential(3)} cm²/s; ` +
    `by the trigger and that of thin sheets, on ${narrow.cpu.n[0]} columns that widen: ${tb.flux.toExponential(3)} against ${ta.flux.toExponential(3)} Mx/cm, η up to ${tb.eta.toExponential(3)} against ${ta.eta.toExponential(3)} cm²/s, the field that they give up the sheet within ${given.field.toExponential(1)} of JS, summed over the time within ${given.sum.toExponential(1)}: ${(100 * given.share).toFixed(1)}% of the flux at the X point`);

// TRAC along a column (the flare above runs it in a plane): the flare's atmosphere on 256 cells for 20 s, saturated conduction
{
    const atm = flare({ ...cfg, reach: 0, cells: [4, 256] }, { relax: false }), au = atm.u, rows = 256, height = cfg.height * 1e8 / au.length;
    const col = await pair(() => {
        const m = mhd({ cells: [rows], extent: [height], eos: atm.eos, boundary: [['linetied', 'open']], gravity: [-cfg.gravity * au.length / au.velocity ** 2, 0, 0],
            radiation: { units: au, floor: cfg.chromosphere.temperature, heating: { profile: atm.heating, axis: 0 } },
            conduction: { units: au, coefficient: cfg.conduction.coefficient, stages: 128, saturation: true, trac: true } });
        m.set(x => { const j = Math.min(rows - 1, Math.floor(x / (height / rows))); return { rho: atm.density[j] / au.n0, p: atm.density[j] / au.n0 * atm.temperature[j] / au.temperature, bx: cfg.field / au.field }; });
        return m;
    }, 20 / au.time);
    let apart = 0;
    for (let j = 0; j < rows; j++) apart = Math.max(apart, Math.abs(Math.log10(col.cpu.value(col.cpu.pr, j) / col.cpu.value(col.cpu.rho, j) / (col.gpu.value(col.gpu.pr, j) / col.gpu.value(col.gpu.rho, j)))));
    console.log(`  TRAC along a column, the flare's atmosphere on 256 cells for 20 s: T within ${apart.toExponential(1)} dex of JS`);

    // the same column with its top quarter at 10 MK: the open end hotter than 5 MK lets the temperature of its ghosts fall off over
    // 20 Mm (Ruan et al. 2020), so heat leaves through it
    const hot = open => {
        const m = mhd({ cells: [rows], extent: [height], eos: atm.eos, boundary: [['linetied', 'open']], gravity: [-cfg.gravity * au.length / au.velocity ** 2, 0, 0],
            radiation: { units: au, floor: cfg.chromosphere.temperature, heating: { profile: atm.heating, axis: 0 } },
            conduction: { units: au, coefficient: cfg.conduction.coefficient, stages: 128, saturation: true, trac: true }, open });
        m.set(x => { const j = Math.min(rows - 1, Math.floor(x / (height / rows))), p = atm.density[j] / au.n0 * atm.temperature[j] / au.temperature; return { rho: p / (j > 0.75 * rows ? 10 : atm.temperature[j] / au.temperature), p, bx: cfg.field / au.field }; });
        return m;
    };
    const out = { above: 5e6 / au.temperature, scale: 20e8 / au.length }, top = await pair(() => hot(out), 10 / au.time), shut = hot(null);
    until(shut, 10 / au.time);
    const Ttop = m => m.eos.temperature(m.value(m.rho, rows - 1), m.value(m.pr, rows - 1)) / 1e6;
    let off = 0;
    for (let j = 0; j < rows; j++) off = Math.max(off, Math.abs(Math.log10(top.cpu.value(top.cpu.pr, j) / top.cpu.value(top.cpu.rho, j) / (top.gpu.value(top.gpu.pr, j) / top.gpu.value(top.gpu.rho, j)))));
    console.log(`  an open top at 10 MK after 10 s: ${Ttop(top.gpu).toFixed(2)} MK letting heat out (JS ${Ttop(top.cpu).toFixed(2)}), ${Ttop(shut).toFixed(2)} MK without; GPU within ${off.toExponential(1)} dex of JS`);
}

// the prominence of stage 5f as Xia et al. set it up in a small box (96 × 128 over 30 × 20 Mm) from 10 s before the heating at the
// feet starts to 10 s after it: the heating maps and the one added at t = 0, the share of the losses, helium, boundaries tied on all four sides, TRAC
{
    const { cfg: pcfg } = setup('config.json', 'prominence2d', true), pbox = { ...pcfg, cells: [96, 128], width: 30, height: 20, relax: 10 };
    const pu = prominence2d(pbox).u, prom = await pair(() => prominence2d(pbox).m, 10 / pu.time), [pa, pb] = [prom.cpu, prom.gpu].map(m => prominenceMeasure(m, pu, pbox, 10));
    let apart = 0, faster = 0;
    for (let j = 0; j < 128; j++) for (let i = 0; i < 96; i++) {
        apart = Math.max(apart, Math.abs(Math.log10(prom.cpu.value(prom.cpu.pr, i, j) / prom.cpu.value(prom.cpu.rho, i, j) / (prom.gpu.value(prom.gpu.pr, i, j) / prom.gpu.value(prom.gpu.rho, i, j)))));
        faster = Math.max(faster, Math.hypot(prom.cpu.value(prom.cpu.vel[0], i, j) - prom.gpu.value(prom.gpu.vel[0], i, j), prom.cpu.value(prom.cpu.vel[1], i, j) - prom.gpu.value(prom.gpu.vel[1], i, j)));
    }
    console.log(`  a small prominence box, 96×128 over 30 × 20 Mm, from −10 s to 10 s: the hottest ${(pb.Tmax / 1e6).toFixed(4)} MK against ${(pa.Tmax / 1e6).toFixed(4)}, ` +
        `T within ${apart.toExponential(1)} dex and v within ${(faster * pu.velocity / 1e5).toFixed(3)} km/s of JS; ${prom.run.seconds.toFixed(1)} s against ${prom.cpuSeconds.toFixed(0)} s in JS`);
    // the channel of the law with a stream poured into it every 5 s: the state goes from the GPU to the core and back each time
    const { cfg: ccfg, law: claw } = setup('config.json', 'prominence2d'), cbox = { ...ccfg, cells: [96, 48], supply: null, conduction: { ...ccfg.conduction, stages: 2 } }, [ca, cb] = [0, 1].map(() => prominence2d(cbox, { law: claw })), cu = ca.u, at = { x: foot(ccfg), top: ccfg.chromosphere.top, T: ccfg.chromosphere.temperature };
    const stream = { density: 3.26e10 * mp, events: [{ time: 0, lasts: 30, speed: 1.2e7, wide: 5e8 }] }, cd = await mhdDevice(cb.m), whole = m => m.total(c => m.rho[c]) * cu.density * cu.length ** 2, had = whole(ca.m);
    let came = 0;
    for (let now = 0; now < 40; now += 5) {
        until(ca.m, (now + 5) / cu.time); await cd.run((now + 5) / cu.time); await cd.pull();
        came += pour(ca.m, cu, stream, now, now + 5, at); ca.m.fill(); ca.m.primitives();
        pour(cb.m, cu, stream, now, now + 5, at); await cd.push();
    }
    until(ca.m, 60 / cu.time); await cd.run(60 / cu.time); await cd.pull(); await cd.close();
    console.log(`  the channel of the law, 96×48, a stream of 120 km/s poured in for 30 s: ${(came / 1e3).toFixed(3)}·10³ g/cm along it, by which the box is heavier: ${(whole(ca.m) - had).toExponential(3)}; after a minute rho and p within ${typical(ca.m, cb.m, 'rho').toExponential(1)} and ${typical(ca.m, cb.m, 'pr').toExponential(1)} of JS on average, ${difference(ca.m, cb.m, 'rho').toExponential(1)} and ${difference(ca.m, cb.m, 'pr').toExponential(1)} at worst`);
}

// flows that meet in one cell of cold gas which radiates the heat of their collision away, along 20 G (checks.js has the exact
// answers): two streams of 10⁴ K at 100 km/s build the slab of two isothermal shocks, 12 cells of 7.6·10¹¹ cm⁻³; a sheet of one
// cold cell in balance with a corona of 1 MK coming at it at 10 km/s must widen and stay near the balance. The noise of single
// precision breaks the symmetry that the sheet keeps in JS, so the two agree on that alone and not cell by cell
{
    const cu = units({ length: 1e9, density: 1.4e9 * mp, temperature: 1e6, helium: 0.1 }), v = 1e7 / cu.velocity, out = [];
    for (const [cells, km, seconds, state] of [[81, 39, 175, i => ({ rho: 10, p: 0.1, vx: -v * Math.sign(i) })], [41, 156, 1200, i => ({ rho: i ? 1 : 100, p: 1, vx: -v / 10 * Math.sign(i) })]]) {
        const both = await pair(() => {
            const h = km * 1e5 / cu.length, m = mhd({ cells: [cells], extent: [cells * h], eos: ideal({ T0: cu.temperature }), boundary: ['outflow'], radiation: { units: cu, floor: 1e4 } });
            m.set(x => ({ ...state(Math.floor(x / h) - (cells - 1) / 2), bx: 20 / cu.field }));
            return m;
        }, seconds / cu.time);
        out.push([both.gpu, both.cpu].map(m => {
            const n = Array.from({ length: cells }, (_, i) => m.value(m.rho, i)), top = Math.max(...n), dense = n.map((r, i) => r > top / 2 ? i : -1).filter(i => i >= 0);
            const outside = i => m.value(m.pr, i) + n[i] * m.value(m.vel[0], i) ** 2, balance = 100 * Math.max(outside(dense[0] - 3), outside(dense.at(-1) + 3));
            return { cells: dense.length, top, over: top / balance };
        }));
    }
    const [[a, b], [c, d]] = out;
    console.log(`  flows meeting in one cold cell: two streams of 10⁴ K build ${a.cells} cells of ${(a.top / 100).toFixed(2)}·10¹¹ cm⁻³ at most (JS ${b.cells} of ${(b.top / 100).toFixed(2)}); a sheet of one cell under a corona coming at 10 km/s becomes ` +
        `${c.cells} cells of ${c.over.toFixed(2)} of the density in balance at most (JS ${d.cells} of ${d.over.toFixed(2)})`);
}

// plasma of 1 MK and 10⁹ cm⁻³ in a strong field, in single precision: the force-free field of checks.js carried 100 Mm across the grid,
// and the periodic flux ropes A_z ∝ cos kx + cos ky, B_z = k A_z of 100 G in balance, flying obliquely over cells of 0.78 Mm at 220 km/s
// for 100 s (taken from the total energy, the pressure broke them down within a minute): the temperature must stay 1 MK. And a
// force-free sheet at β = 0.02 that only the grid reconnects, alone and with a field twice as strong along it: the energy that the
// field loses must be found in the flow and in the heat
{
    const cu = units({ length: 1e9, density: 1e9 * mp, temperature: 1e6 }), ceos = ideal({ T0: cu.temperature }), v = 2e7 / cu.velocity, B = 100 / cu.field;
    const flown = async (m, time) => { const device = await mhdDevice(m), run = await device.run(time); await device.pull(); await device.close(); return run; };
    const temperatures = m => { const out = []; for (let j = 0; j < m.n[1]; j++) for (let i = 0; i < m.n[0]; i++) out.push(m.value(m.pr, i, j) / m.value(m.rho, i, j)); return out.sort((a, b) => a - b); };
    const wave = 2.5, k = 2 * Math.PI / wave, turning = mhd({ cells: [32], extent: [wave], eos: ceos });
    turning.set(x => ({ rho: 1, p: 1, vx: v, by: B * Math.sin(k * x), bz: B * Math.cos(k * x) }));
    await flown(turning, 4 * wave / v);
    const L = 5, q = 2 * Math.PI / L, az = (x, y) => B / q / 2 * (Math.cos(q * x) + Math.cos(q * y)), ropes = mhd({ cells: [64, 64], extent: [L, L], eos: ceos });
    ropes.set((x, y) => ({ rho: 1, p: 1, vx: v, vy: v / 2, bz: q * az(x, y) }), (x, y) => [0, 0, az(x, y)]);
    const flight = await flown(ropes, 100 / cu.time), Tr = temperatures(ropes), Tt = temperatures(turning);
    const w = 0.5, Lx = 25.6, Ly = 12.8, found = [];
    for (const guide of [0, 2]) {
        const sheet = mhd({ cells: [128, 64], extent: [Lx, Ly], boundary: ['periodic', 'wall', 'periodic'] });
        sheet.set((x, y) => ({ rho: 1, p: 0.01, bz: Math.hypot(guide, 1 / Math.cosh((y - Ly / 2) / w)) }), (x, y) => [0, 0, w * Math.log(Math.cosh((y - Ly / 2) / w)) + 0.1 * Math.cos(2 * Math.PI * (x - Lx / 2) / Lx) * Math.cos(Math.PI * (y - Ly / 2) / Ly)]);
        const field = () => sheet.total(c => 0.5 * (sheet.cb[0][c] ** 2 + sheet.cb[1][c] ** 2 + sheet.cb[2][c] ** 2)), energy = () => sheet.total(c => sheet.en[c]), field0 = field(), energy0 = energy();
        await flown(sheet, 30);
        found.push(`${(100 * (1 + (energy() - energy0) / (field0 - field()))).toFixed(0)}% of the ${(field0 - field()).toFixed(3)}`);
    }
    console.log(`  strong field: carried 100 Mm, a force-free field of 100 G leaves 1 MK at ${Tt[0].toFixed(4)}–${Tt.at(-1).toFixed(4)} MK; ropes of 100 G flying obliquely for 100 s, ${flight.steps} steps: ${Tr[0].toFixed(3)}–${Tr.at(-1).toFixed(3)}, the median ${Tr[Tr.length >> 1].toFixed(4)}; ` +
        `the flow and the heat get ${found[0]} that the field of a sheet torn by the grid loses, ${found[1]} with a field along it`);
}

// cold clumps a thousand times denser than what they fly through (as checks.js), in which the first order must step in for the same
// cells as in JS
{
    const clumps = [[0.2, 0.3, 0.09, 2, 1], [0.7, 0.25, 0.06, -3, 2], [0.45, 0.7, 0.08, 1, -3], [0.8, 0.8, 0.05, -2, -1]], wrap = d => d - Math.round(d);
    let start = 0;
    const both = await pair(() => {
        const m = mhd({ cells: [48, 48], extent: [1, 1] });
        m.set((x, y) => { const c = clumps.find(([a, b, r]) => Math.hypot(wrap(x - a - 39 / 48), wrap(y - b - 33 / 48)) < r); return { rho: c ? 1000 : 1, p: 0.05, vx: c?.[3], vy: c?.[4], bz: 0.03 }; }, (x, y) => [0, 0, 0.1 * (0.8 * y - 0.6 * x)]);
        start = m.total(c => m.rho[c]);
        return m;
    }, 0.02);
    console.log(`  clumps a thousand times denser than what they fly through, ${both.run.steps} steps: ρ within ${difference(both.cpu, both.gpu, 'rho').toExponential(1)}, the mass kept to ${(both.gpu.total(c => both.gpu.rho[c]) / start - 1).toExponential(1)}, the first order needed ${both.run.mended} times (JS ${both.cpu.mended})`);
}

// the floors at work: an arcade tied to its walls in which the largest Alfvén speed raises the density of a third of the cells at the
// start, and of a fifth to a tenth of them again after every step. Both cores must raise it at the same point of a step
{
    const arcade = { field: (x, y) => [8 * Math.cos(5 * x) * Math.exp(-5 * y), -8 * Math.sin(5 * x) * Math.exp(-5 * y), 1], wgsl: 'fn background(x: vec3<f32>) -> vec3<f32> { let e = 8.0 * exp(-5.0 * x.y); return vec3<f32>(e * cos(5.0 * x.x), -e * sin(5.0 * x.x), 1.0); }' };
    const both = await pair(() => {
        const m = mhd({ cells: [32, 32], extent: [1, 1], boundary: ['linetied', 'linetied', 'periodic'], background: arcade, floor: { rho: 1e-8, p: 0.02, alfven: 2 } });
        m.set((x, y) => ({ rho: 1, p: 0.03, vx: 0.5 * Math.sin(6 * y), vy: 0.8 * Math.cos(5 * x) }), (x, y) => [0, 0, 0.3 * Math.exp(-(((x - 0.5) ** 2 + (y - 0.4) ** 2) / 0.02))]);
        return m;
    }, 0.1), raised = both.cpu.total(c => +((both.cpu.cb[0][c] ** 2 + both.cpu.cb[1][c] ** 2 + both.cpu.cb[2][c] ** 2) / both.cpu.rho[c] > 3.99));
    console.log(`  floors at work, ${both.run.steps} steps, ${(100 * raised).toFixed(0)}% of the cells at the largest Alfvén speed: ρ within ${difference(both.cpu, both.gpu, 'rho').toExponential(1)}, p within ${difference(both.cpu, both.gpu, 'pr').toExponential(1)} of JS`);
}

// what the eruption in 3D asks of the core (before stage 5g), all of it at once against JS: unequal cells on every axis, a potential
// arcade split off the state, a stratified atmosphere tied to a photosphere, resistivity, losses and heating; the heating by a map
// over the cells, as the one law of the chain gives it, so strong that it rules the gas; then one step with that map, conduction and
// TRAC cell by cell, as the eruption has them (a short one: with more heat in a step than the gas holds TRAC's share of it leaves two
// answers, a cold and a hot one, and the first step on the GPU takes more stages than it needs); and the state read back in single
// cells. And the same box twice on more cells, each time in four calls, first with every step sent to the GPU alone, as a slow one
// gets them, then in whole groups, which must come out the same to the last bit: where two threads of a kernel write to one place, or
// one reads what another writes, the answer hangs on which of them comes first. So the ghosts at the low end of an axis, while they
// were written twice, were wrong now and then, and no run could be repeated. GEM does the same for walls and a periodic axis
{
    const cu = units({ length: 1e9, density: 1e9 * mp, temperature: 1e6 }), ceos = ideal({ T0: cu.temperature }), g = -27400 * cu.length / cu.velocity ** 2, tau = 2 * Math.PI;
    const uneven = (n, L, by) => { const w = Array.from({ length: n }, (_, i) => 1 + by * Math.sin(tau * (i + 0.5) / n)), sum = w.reduce((a, b) => a + b); return w.map(v => v * L / sum); };
    const arcade = { field: (x, y, z) => [8 * Math.cos(5 * x) * Math.exp(-5 * z), 0.3, -8 * Math.sin(5 * x) * Math.exp(-5 * z)],
        wgsl: 'fn background(x: vec3<f32>) -> vec3<f32> { let e = 8.0 * exp(-5.0 * x.z); return vec3<f32>(e * cos(5.0 * x.x), 0.3, -e * sin(5.0 * x.x)); }' };
    const box = (more, nx = 16, ny = 18, cell = 0.04) => { const up = axis({ high: 1.3, zones: [{ to: 0.2, cell }] }), m = mhd({ cells: [nx, ny, up.length], widths: [uneven(nx, 1, 0.3), uneven(ny, 1.1, 0.4), up], eos: ceos, gravity: [0, 0, g], background: arcade, floor: { rho: 1e-10, p: 1e-12, alfven: 20 },
        boundary: [['linetied', 'outflow'], 'hydrostatic', ['linetied', 'open']], open: { above: 1.1, scale: 2 }, radiation: { units: cu, floor: 1e4, heating: { rate: 1e-3, scale: 1, axis: 2 } }, ...more });
        m.set((x, y, z) => { const T = 0.02 + 1.2 / (1 + Math.exp((0.35 - z) / 0.05)), p = Math.exp(-0.3 * z); return { rho: p / T, p, vx: 0.3 * Math.sin(tau * y), vy: 0.1, vz: 0.4 * Math.exp(-(((z - 0.4) / 0.2) ** 2)) }; },
            (x, y, z) => [0.1 * y, 0.6 * Math.exp(-(((x - 0.5) ** 2 + (z - 0.5) ** 2) / 0.05)), 0.1 * Math.sin(tau * y)]);
        return m; };
    const ohm = { uniform: 0.001, anomalous: { coefficient: 1e-3, threshold: 1, max: 0.02, from: 0, height: { axis: 2, center: 0.5, scale: 1 } } };
    const off = p => Math.max(...['rho', 'pr'].map(a => difference(p.cpu, p.gpu, a)), ...[0, 1, 2].flatMap(q => [['vel', q], ['cb', q]]).map(([a, q]) => { p.cpu.one = p.cpu[a][q]; p.gpu.one = p.gpu[a][q]; return difference(p.cpu, p.gpu, 'one'); }));
    const mapping = m => { m.radiation.heating = { map: Float64Array.from({ length: m.size }, (_, c) => { const z = m.middle[2][Math.floor(c / m.s[2])], x = m.middle[0][c % m.s[1]]; return 5 * Math.exp(-z) * (1 + 0.5 * Math.sin(tau * x)); }) }; return m; };
    const mapped = await pair(() => mapping(box({})), 0.02);
    const long = await pair(() => box({ resistivity: ohm, open: { above: 1.1, scale: 2, straight: true } }), 0.05), step = await pair(() => mapping(box({ resistivity: ohm, conduction: { units: cu, coefficient: 8e-7, stages: 16, saturation: true, reach: 5, trac: { local: true } } })), 3e-4);
    const chilled = await pair(() => { const m = mhd({ cells: [24], extent: [9.6], boundary: [['linetied', 'open']], gravity: [-1, 0, 0] }); m.set(x => { const p = Math.exp(-2 * x); return { rho: 2 * p, p: x < 0.4 ? 0.3 * p : p, bx: 0.05 }; }); return m; }, 1);
    const m = box(), device = await mhdDevice(m), list = [m.at(5, 6, 7), m.at(12, 3, 15)], cells = await device.sample(list);
    await device.close();
    const apart = Math.max(...list.map((c, q) => Math.abs(cells[q][0] / m.rho[c] - 1) + Math.abs(cells[q][3] / m.mom[2][c] - 1) + Math.abs(cells[q][5] / m.B[0][c] - 1)));
    console.log(`  a 3D box of unequal cells, 16×18×${m.n[2]}, over an arcade split off, with gravity, resistivity, losses and heating, to t = 0.05 (${long.run.steps} steps): every quantity within ${off(long).toExponential(1)} of JS, ∇·B ${long.gpu.divergence().toExponential(1)}; ` +
        `heated by a map of its cells within ${off(mapped).toExponential(1)}; a step with the map, conduction and TRAC cell by cell within ${off(step).toExponential(1)}; two cells read back alone to ${apart.toExponential(1)}; a cell over the photosphere too cold to bear its own weight, a sound time on: ρ within ${difference(chilled.cpu, chilled.gpu, 'rho').toExponential(1)}`);
    const all = { resistivity: ohm, conduction: { units: cu, coefficient: 8e-7, stages: 16, saturation: true, reach: 5, trac: { local: true } } }, arrays = m => [m.rho, ...m.mom, m.en, ...m.B], said = [];
    for (const [name, make, t] of [['the same box with all of it', () => box(all, 28, 30, 0.03), 0.05], ['GEM between its walls', () => gem({ cells: [96, 48], resistivity: 0.005 }), 1]]) {
        const [first, second] = await (async () => { const out = []; for (let q = 0; q < 2; q++) { const m = make(), device = await mhdDevice(m); m.steps = 0; for (let part = 1; part <= 4; part++) m.steps += (await device.run(part / 4 * t, { patience: q ? 1e9 : 0 })).steps; await device.pull(); await device.close(); out.push(m); } return out; })();
        let unlike = 0;
        for (let k = 0; k < first.n[2]; k++) for (let j = 0; j < first.n[1]; j++) for (let i = 0; i < first.n[0]; i++) { const c = first.at(i + first.g[0], j + first.g[1], k + first.g[2]), theirs = arrays(second); if (arrays(first).some((a, q) => a[c] !== theirs[q][c])) unlike++; }
        if (unlike) process.exitCode = 1;
        said.push(`${name}, ${first.n.join('×')}, ${first.steps} steps: ${unlike ? `${unlike} CELLS DIFFER` : 'the same to the last bit'}`);
    }
    console.log(`  run twice, a step at a time and in groups: ${said.join('; ')}`);
}

// the foot of the corona (before stage 6): in 3D, on unequal cells, a floor from which a field of two waves goes up at every slant, split
// off the state or in it, with gravity that falls with the height and uneven heating by a map, against JS (with as many stages of
// conduction in both, two, for each core picks its own number); and half a loop heated for five seconds so strongly that the flow through
// the foot meets its bound. And what JS is too slow for: a potential arcade 200 Mm from foot to foot, 10 G, on cells of 10 × 8.3 Mm, begun
// as an atmosphere of 1 MK with a third of its density, for half a day: at the tops of its lines the density and the temperature over
// those of the steady state of each line
{
    const u = units({ length: 1e9, density: 1e9 * mp, temperature: 1e6 }), eos = ideal({ T0: u.temperature }), g = -27400 * u.length / u.velocity ** 2, fall = Rsun / u.length, tau = 2 * Math.PI, wide = [14, 12], [a, b] = wide.map(v => tau / v), h = Math.hypot(a, b), tall = Array.from({ length: 10 }, (_, i) => 0.6 * 1.12 ** i);
    // B = −∇φ, φ = (B₀/h) cos ax cos by e^(−hz) and a uniform part that leans; and a vector potential of it
    const lean = [2.5, 1.5].map(v => v / u.field), e = (z, more = 1) => 12 / u.field * Math.exp(-h * z) / h ** more, field = (x, y, z) => [e(z) * a * Math.sin(a * x) * Math.cos(b * y) + lean[0], e(z) * b * Math.cos(a * x) * Math.sin(b * y) + lean[1], e(z, 0) * Math.cos(a * x) * Math.cos(b * y)];
    const box = split => () => {
        const m = mhd({ cells: [14, 12, 10], extent: wide, widths: [null, null, tall], gravity: [0, 0, g], fall, boundary: ['periodic', 'periodic', ['foot', split ? 'open' : 'hydrostatic']], eos, radiation: { units: u, floor: 2e4 }, conduction: { units: u, coefficient: 1e-6, stages: 2, saturation: !split },
            ...(split ? { background: { field, wgsl: `fn background(p: vec3<f32>) -> vec3<f32> { let e = ${12 / u.field / h} * exp(-${h} * p.z); return vec3<f32>(e * ${a} * sin(${a} * p.x) * cos(${b} * p.y) + ${lean[0]}, e * ${b} * cos(${a} * p.x) * sin(${b} * p.y) + ${lean[1]}, e * ${h} * cos(${a} * p.x) * cos(${b} * p.y)); }` } } : {}) });
        m.radiation.heating = { map: Float64Array.from({ length: m.size }, (_, c) => 2e-5 * (1 + 0.5 * Math.sin(c))) };
        m.set((x, y, z) => { const T = 0.6 + 1.2 * (1 - Math.exp(-z / 4)) * (1 + 0.2 * Math.sin(a * x)), rho = 0.4 * Math.exp(-z / 9); return { rho, p: 2 * rho * u.density / mp * k * T * 1e6 / u.pressure, vx: 0.02 * Math.sin(a * x), vy: 0.01, vz: 0.01 }; },
            split ? null : (x, y, z) => [-e(z, 2) * b * Math.cos(a * x) * Math.sin(b * y) + lean[1] * z, e(z, 2) * a * Math.sin(a * x) * Math.cos(b * y) - lean[0] * z, 0]);
        return m;
    };
    const off = p => Math.max(...['rho', 'pr'].map(q => difference(p.cpu, p.gpu, q)), ...[0, 1, 2].flatMap(q => [['vel', q], ['cb', q]]).map(([q, d]) => { p.cpu.one = p.cpu[q][d]; p.gpu.one = p.gpu[q][d]; return difference(p.cpu, p.gpu, 'one'); }));
    const [held, apart] = [await pair(box(false), 20 / u.time), await pair(box(true), 20 / u.time)];
    const v = units({ length: 1e8, density: 1e9 * mp, temperature: 1e6 }), cells = [4.6, 5, 5.5, 6.1, 6.7, 7.4, 8.1, 3.6], burst = await pair(() => { const m = mhd({ cells: [8], widths: [cells], boundary: [['foot', 'linetied']], eos, radiation: { units: v, floor: 2e4, heating: { rate: 2 } }, conduction: { units: v, coefficient: 1e-6, stages: 2, saturation: false } }); m.set(x => { const T = (3.5 * 2e13 * (x + 0.2) / 1e-6 + 1e5 ** 3.5) ** (2 / 7) / 1e6; return { rho: 0.6 / T, p: 0.6, bx: 5 }; }); return m; }, 5 / v.time);
    // the arcade, B = B₀ (cos Kx, −sin Kx) e^(−Ky): along a line cos Kx e^(−Ky) = C, and the way along it from its top is asinh(tan Kx)/K
    const Mm = 1e8, B0 = 10, K = tau / 400, law = heating({ perFlux: 5e4, network: 3, within: 139, open: 490 }), way = v => Math.asinh(Math.tan(v)) / K, [nx, ny, dx, dy] = [40, 30, 10, 250 / 30], fold = x => K * (((x + 100) % 200 + 200) % 200 - 100);
    const top = height => { // of the steady state of the line whose top is that high: T, n
        const C = Math.exp(-K * height), v = Array.from({ length: 401 }, (_, i) => -Math.acos(C) * Math.cos(Math.PI * i / 400)), B = v.map(q => B0 * C / Math.cos(q)), { s, arrays: [through, z] } = spread(Float64Array.from(v, q => (way(q) - way(v[0])) * Mm), [B, B.map(q => Math.max(0, -Math.log(q / B0) / K) * Mm)]);
        const state = steadyLine({ s, B: through, z, H: law.along(s, through) });
        return [state.T[100], state.n[100]];
    };
    const m = mhd({ cells: [nx, ny], extent: [40, 25], gravity: [0, g, 0], fall, boundary: ['periodic', ['foot', 'hydrostatic']], eos, radiation: { units: u, floor: 2e4 }, conduction: { units: u, coefficient: 1e-6, stages: 64, saturation: false },
        background: { field: (x, y) => { const f = B0 / u.field * Math.exp(-10 * K * y); return [f * Math.cos(10 * K * x), -f * Math.sin(10 * K * x), 0]; }, wgsl: `fn background(p: vec3<f32>) -> vec3<f32> { let f = ${B0 / u.field} * exp(-${10 * K} * p.y); return vec3<f32>(f * cos(${10 * K} * p.x), -f * sin(${10 * K} * p.x), 0.0); }` } });
    const map = new Float64Array(m.size), tops = Array.from({ length: 17 }, (_, j) => [j + 1, ...top((j + 1.5) * dy - Math.log(Math.cos(K * dx / 2)) / K)]);
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) { const v = fold((i + 0.5) * dx), B = B0 * Math.exp(-K * (j + 0.5) * dy), foot = way(Math.acos(Math.cos(v) * B / B0)); map[m.at(i + m.g[0], j + m.g[1], 0)] = law.rate(B, (foot + way(v)) * Mm, B0, (foot - way(v)) * Mm, B0); }
    m.radiation.heating = { map };
    m.set((x, y) => { const rho = 0.33 * tops[5][2] / 1e9 * Math.exp((55 / (1 + 55 / 695.7) - 10 * y / (1 + 10 * y / 695.7)) / 60.3); return { rho, p: 2 * rho * u.density / mp * k * 1e6 / u.pressure }; });
    const device = await mhdDevice(m), said = [];
    for (const hours of [3, 12]) {
        await device.run(hours * 3600 / u.time);
        await device.pull();
        const over = tops.map(([j, T, n]) => [m.value(m.rho, 0, j) * 1e9 / n, m.eos.temperature(m.value(m.rho, 0, j), m.value(m.pr, 0, j)) / T]), ends = q => `${Math.min(...over.map(v => v[q])).toFixed(2)}–${Math.max(...over.map(v => v[q])).toFixed(2)}`;
        said.push(`after ${hours} h n ${ends(0)}, T ${ends(1)}`);
    }
    await device.close();
    console.log(`  the foot of the corona in 3D, 14×12×10, ${held.run.steps} steps: every quantity within ${off(held).toExponential(1)} of JS, with the field split off ${off(apart).toExponential(1)}; half a loop heated to ${(eos.temperature(burst.cpu.value(burst.cpu.rho, 7), burst.cpu.value(burst.cpu.pr, 7)) / 1e6).toFixed(0)} MK in 5 s, ${burst.run.steps} steps: the density, the pressure and the flow within ${['rho', 'pr'].map(q => difference(burst.cpu, burst.gpu, q).toExponential(1)).join(', ')}, ${(() => { burst.cpu.one = burst.cpu.vel[0]; burst.gpu.one = burst.gpu.vel[0]; return difference(burst.cpu, burst.gpu, 'one').toExponential(1); })()}; an arcade of 10 G on cells of 10 × 8.3 Mm begun with a third of its density, of the steady states of its lines with tops from 12 to 146 Mm: ${said.join('; ')}`);
}

// the shell of stage 6 against JS (checks-shell.js has it against exact answers): a wind over a tilted dipole that is split off, over both poles, in
// the frame of a star that turns, from a dense base into which the gas of every other hemisphere falls; and the whole of the star's corona as
// globe.js sets it up, on few cells: the foot, the law of heating by the lines of the field, losses, saturated conduction over the poles and
// the floors, what the law leaves in the cells beside it
{
    const gamma = 1.05, GM = 10.65, widths = [axis({ low: 1, high: 4, zones: [{ to: 1, cell: 0.08 }], growth: 0.14 })], below = r => Math.max(1e-3, 1 + (gamma - 1) / gamma * GM * (1 / r - 1)) ** (1 / (gamma - 1)), [s, c] = [Math.sin(0.7), Math.cos(0.7)], f = v => v.toFixed(9);
    const wind = limiter => pair(() => {
        const m = mhd({
            cells: [widths[0].length, 12, 24], widths, extent: [0, Math.PI, 2 * Math.PI], sphere: [1, 0, 0], boundary: [['reservoir', 'outflow'], 'pole', 'periodic'], gravity: [-GM, 0, 0], eos: ideal({ gamma }), reservoir: { rho: below, p: r => below(r) ** gamma }, rotation: 0.5, limiter,
            background: { field: (r, t, p) => { const b = 0.5 / r ** 3; return [2 * b * (c * Math.cos(t) + s * Math.sin(t) * Math.cos(p)), b * (c * Math.sin(t) - s * Math.cos(t) * Math.cos(p)), b * s * Math.sin(p)]; }, wgsl: `fn background(x: vec3<f32>) -> vec3<f32> { let b = 0.5 / (x.x * x.x * x.x); return vec3<f32>(2.0 * b * (${f(c)} * cos(x.y) + ${f(s)} * sin(x.y) * cos(x.z)), b * (${f(c)} * sin(x.y) - ${f(s)} * cos(x.y) * cos(x.z)), b * ${f(s)} * sin(x.z)); }` },
        });
        m.set((r, t, p) => { const rho = below(r) * (1 + 0.2 * Math.sin(3 * t) * Math.cos(2 * p)); return { rho, p: below(r) ** gamma, vx: 0.6 * Math.sin(2 * p) / r, vy: 0.1 * Math.sin(2 * t) * Math.sin(p), vz: 0.1 * Math.sin(t), bz: 0.02 * Math.sin(t) / r }; });
        return m;
    }, 0.04);
    const all = ['rho', 'pr'], say = ({ cpu, gpu, run }) => `ρ and p within ${all.map(a => difference(cpu, gpu, a).toExponential(1)).join(' and ')}, v ${Math.max(...[0, 1, 2].map(d => difference({ ...cpu, v: cpu.vel[d] }, { ...gpu, v: gpu.vel[d] }, 'v'))).toExponential(1)}, B ${Math.max(...[0, 1, 2].map(d => difference({ ...cpu, b: cpu.part[d] }, { ...gpu, b: gpu.part[d] }, 'b'))).toExponential(1)} after ${run.steps} steps`;
    console.log(`  a wind in a shell over both poles, ${widths[0].length} × 12 × 24 cells, a tilted dipole split off, turning: ${say(await wind('mp5'))}; with the second limiter ${say(await wind('mc'))}`);

    const star = { M: Msun, R: Rsun, frame: 2.9e-6 }, cells = { base: 30, growth: 0.16, colatitude: 12, longitude: 32 }, { outward, ...lines } = { outward: 7e4, every: 20, far: 0.9, step: 0.5 };
    const cfg = { cells, top: 12, source: 2.5, start: { temperature: 1.4, density: 1.5e8 }, conduction: { coefficient: 1e-6, saturation: true, stages: 60 }, heating: lines, alfven: 3000 };
    const map = Float64Array.from({ length: 12 * 32 }, (_, q) => { const t = Math.PI * (Math.floor(q / 32) + 0.5) / 12, p = 2 * Math.PI * (q % 32 + 0.5) / 32; return 8 * Math.cos(t) + 6 * Math.sin(t) ** 2 * Math.cos(2 * p); }), own = heating({ perFlux: 5e4, network: 3, within: 126, open: 490, outward });
    const chill = m => { // gas of 20 000–180 000 K, forty times as dense as the corona, on the foot in the four rows about the equator and elsewhere, as rain would leave it
        for (let j = 0; j < 12; j++) for (let k = 0; k < 32; k++) if ((j >= 4 && j < 8) || k % 8 === 0) { const c = m.at(m.g[0], m.g[1] + j, m.g[2] + k), more = 40 / m.rho[c]; m.en[c] += m.eos.energy(40, 0.8 * (1 + 2 * (k % 5))) - m.eos.energy(m.rho[c], m.pr[c]) + 0.5 * (more - 1) * (m.mom[0][c] ** 2 + m.mom[1][c] ** 2 + m.mom[2][c] ** 2) / m.rho[c]; for (const a of m.mom) a[c] *= more; m.rho[c] = 40; }
        m.fill(); m.primitives(); return m;
    };
    const cpu = chill(globe(cfg, star, own, map, { passive: false }).m), { m: gpu, u } = globe(cfg, star, own, map), { heating: H } = shellHeating(gpu, u, own, { base: 1, far: 0.9 * 12, step: 0.5 }), device = await mhdDevice(chill(gpu)), run = await device.run(600 / u.time), got = await device.heating(); // (the map is that of the start)
    await device.pull(); await device.close(); until(cpu, 600 / u.time);
    const apart = gpu.total(c => Math.abs(got.map[c] - H[c])) / gpu.total(c => H[c]), worst = Math.max(...Array.from(H, (h, c) => h > 0 ? Math.abs(got.map[c] / h - 1) : 0));
    console.log(`  the corona of a whole star, ${cpu.n.join(' × ')} cells, its first ten minutes, with cold gas laid on its foot: ${say({ cpu, gpu, run })}; what the law leaves in its cells by their lines within ${apart.toExponential(1)} of all, at most ${worst.toExponential(1)} of what a cell gets`);

    // and what JS is too slow for: the wind of a star like the Sun through a dipole, the case 13 of Pantolmos & Matt (2017; on another grid
    // Finley & Matt 2018 had 1.20·10⁻³), which closes half of the star off: the loss of mass over 4πρR²v_esc, the share of the flux that gets out
    // and the radius up to which the field turns the wind with the star, by the angular momentum lost
    const dipole = dipoleWind({ gamma: 1.05, sound: 0.25, alfven: 0.953, turning: 0.00393, cells: { base: 0.05, growth: 0.08, colatitude: 48 }, top: 30 }), outflow = await mhdDevice(dipole.m), { seconds } = await outflow.run(240);
    await outflow.pull(); await outflow.close();
    const far = through(dipole).filter(r => r.r > 8 && r.r < 25), mean = key => far.reduce((sum, r) => sum + r[key], 0) / far.length, lost = mean('mass');
    console.log(`  a wind through a dipole, ${dipole.m.n[0]} × 48 cells, t = 240, ${seconds.toFixed(0)} s: it takes ${lost.toExponential(2)} (1.01–1.20e-3) of 4πρR²v_esc and ${mean('open').toFixed(3)} (0.258–0.275) of the flux away, and turns with the star up to ${Math.sqrt(mean('torque') / (dipole.m.rotation * lost * 4 * Math.PI * dipole.escape)).toFixed(1)} R (9.7–9.8)`);
}
