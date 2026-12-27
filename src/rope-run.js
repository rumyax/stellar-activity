import { appendFileSync, mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { parseArgs } from 'node:util';
import { axis } from './axis.js';
import { middleLine } from './eruption.js';
import { ideal } from './eos.js';
import { mhd } from './mhd.js';
import { mhdDevice } from './mhd-device.js';
import { titovDemoulin } from './rope.js';
import { writeReport } from './rope-report.js';

// Stage 5g: at which distance of the spots the flux rope of Titov & Démoulin lets go, `npm run rope [-- config.json]`, against
// Chen, Kliem & Liu (2026), whose setting it is: lengths in heights of the ring's axis over the photosphere, the field and the
// density in those at that place, so that the unit of time is the Alfvén time τ_A; a density |B|^{3/2}, a box closed on all sides
// and tied to its walls; next to no pressure, and an index γ near 1, at which heat makes none (they have neither). The formulas of
// the rope are an equilibrium only for a thin one: a thick one starts with a jolt, which can throw it over the barrier that would
// hold it at rest. So it is let go at once, as theirs, or first settles under a friction (`calm`: { rate, until }; null for none).
// The plasma at the top of its magnetic axis is followed every `sample` τ_A up to `until`, or until it has left, past the height
// `stop`, or has sunk by `fall` below its start. Each case has distances of the spots to try (`spots`), or two `between` which the
// threshold is looked for, by halves, to `within`, and its own `calm` if it should differ. Writes runs/<start>-rope/: config.json
// and a line of runs.jsonl for each rope as it ends, then the page (rope-report.js)

const { values: options, positionals } = parseArgs({ allowPositionals: true, options: { into: { type: 'string' } } }); // --into runs/<dir>: more cases into an earlier run
const config = JSON.parse(readFileSync(positionals[0] ?? 'config.json', 'utf8')), cfg = config.rope;
const stamp = new Date(Date.now() - new Date().getTimezoneOffset() * 60000).toISOString().slice(0, 19).replace('T', '_').replaceAll(':', '-');
const dir = options.into ?? join('runs', `${stamp}-rope`);
if (!options.into) { mkdirSync(dir, { recursive: true }); writeFileSync(join(dir, 'config.json'), JSON.stringify(config, null, 4)); }

// the field at a point as the curl of a vector potential
const curl = (A, x, y, z, h = 1e-4) => { const d = (q, i) => { const p = [x, y, z], m = [x, y, z]; p[i] += h; m[i] -= h; return (A(...p)[q] - A(...m)[q]) / (2 * h); }; return [d(2, 1) - d(1, 2), d(0, 2) - d(2, 0), d(1, 0) - d(0, 1)]; };

// the core over the rope of one case: { depth d, radius a, guide B_et/B_ep, smooth: the power by which its current falls off (rope.js), spots L }
export const ropeCore = ({ depth, radius, guide = 0, smooth = 0, spots }, { cell, near: [nx, ny, nz], box: [side, top], growth = 0.08, gamma = 1.01, pressure = 1e-4, alfven = 3, courant, calm }) => {
    const ring = { R: 1 + depth, a: radius, d: depth, L: spots, guide, smooth }, rope = titovDemoulin({ ...ring, scale: 1 / Math.hypot(...curl(titovDemoulin(ring).potential, 0, 0, 1)) });
    const widths = [axis({ high: side, zones: [{ to: nx, cell }], growth, symmetric: true }), axis({ high: side, zones: [{ to: ny, cell }], growth, symmetric: true }), axis({ high: top, zones: [{ to: nz, cell }], growth })];
    const m = mhd({ cells: widths.map(w => w.length), widths, eos: ideal({ gamma }), courant, boundary: ['linetied', 'linetied', 'linetied'], floor: { rho: 1e-8, p: 1e-10, alfven }, passive: true,
        friction: calm && { rate: calm.rate, until: calm.until }, background: { field: (x, y, z) => rope.external(x - side, y - side, z), wgsl: rope.wgsl(side, side) } });
    m.set(() => ({ rho: 1, p: 1 }), (x, y, z) => rope.own(x - side, y - side, z));
    for (let c = 0; c < m.size; c++) { const b2 = m.cb[0][c] ** 2 + m.cb[1][c] ** 2 + m.cb[2][c] ** 2; m.rho[c] = Math.max(b2 ** 0.75, 1e-8); m.en[c] = m.eos.energy(m.rho[c], pressure) + 0.5 * (m.part[0][c] ** 2 + m.part[1][c] ** 2 + m.part[2][c] ** 2); }
    m.fill();
    m.primitives();
    // the magnetic axis over the middle at the start
    let lo = 1, hi = 1 + 0.9 * radius;
    for (let q = 0; q < 50; q++) { const mid = (lo + hi) / 2; if (curl(rope.potential, 0, 0, mid)[0] > 0) lo = mid; else hi = mid; }
    return { m, rope, side, axis: lo };
};

// one rope, followed until it has left, has sunk, or the time is over: whether it left. A rope whose run fails is written down so and
// gives no answer (undefined); the others go on
const run = async (ring, L) => {
    const calm = ('calm' in ring ? ring : cfg).calm ?? null, sample = cfg.sample ?? 0.1, track = [], energy = []; // (a rope may wear down and keep its height: the energy of its field at the start, at the end of the friction and at the end, [τ_A, B²h³])
    let height, last = null, steps = 0, seconds = 0, failed, device, core;
    try {
        core = ropeCore({ ...ring, spots: L }, { ...cfg, calm });
        const line = middleLine(core), start = height = core.axis;
        const weigh = async t => { if (t) await device.pull(); energy.push([+t.toFixed(3), +core.m.total(c => 0.5 * (core.m.part[0][c] ** 2 + core.m.part[1][c] ** 2 + core.m.part[2][c] ** 2)).toPrecision(6)]); };
        track.push([0, start, 0]);
        await weigh(0);
        device = await mhdDevice(core.m);
        for (let q = 1; q <= Math.round(cfg.until / sample) && height < cfg.stop && height > start - cfg.fall; q++) {
            const run = await device.run(q * sample), now = line.profile(await device.sample(line.cells)), v0 = last ? line.at(last, height) : 0, v1 = line.at(now, height + sample * v0);
            height += sample * (v0 + v1) / 2; last = now; steps += run.steps; seconds += run.seconds;
            track.push([+(q * sample).toFixed(3), +height.toFixed(5), +v1.toFixed(6)]);
            if (calm && q === Math.round(calm.until / sample)) await weigh(q * sample);
        }
        if (track.at(-1)[0] > energy.at(-1)[0]) await weigh(track.at(-1)[0]);
    } catch (error) { failed = error.message; }
    await device?.close();
    const cells = core?.m.n;
    if (failed) {
        appendFileSync(join(dir, 'runs.jsonl'), JSON.stringify({ ...ring, spots: L, calm, cell: cfg.cell, cells, steps, failed, track }) + '\n');
        console.log(`  d ${ring.depth}, a ${ring.radius}, guide ${ring.guide ?? 0}, L ${L}: failed after t = ${track.at(-1)?.[0] ?? 0}: ${failed}`);
        process.exitCode = 1;
        return;
    }
    appendFileSync(join(dir, 'runs.jsonl'), JSON.stringify({ ...ring, spots: L, calm, cell: cfg.cell, cells, steps, seconds: +seconds.toFixed(1), decay: core.rope.decay(height), energy, track }) + '\n');
    console.log(`  d ${ring.depth}, a ${ring.radius}, guide ${ring.guide ?? 0}, L ${L}${calm ? ' settled' : ''}: ${height >= cfg.stop ? `left at t = ${track.at(-1)[0]}` : `at ${height.toFixed(3)} at t = ${track.at(-1)[0]}, v ${track.at(-1)[2].toExponential(1)}`}, its field at ${energy.map(e => (100 * e[1] / energy[0][1]).toFixed(1)).slice(1).join('% and ')}% of its energy; ${steps} steps on ${cells.join('×')} cells in ${seconds.toFixed(0)} s`);
    return height >= cfg.stop;
};
for (const { spots = [], between, ...ring } of cfg.cases) {
    const left = new Map();
    for (const L of spots) left.set(L, await run(ring, L));
    if (!between) continue;
    // the threshold: the ends first, each moved out by the width until the rope leaves at the near one and not at the far one, then
    // the middle again and again
    let [near, far] = between, moves = 0;
    const width = far - near, leaves = async L => { const at = +L.toFixed(4); if (!left.has(at)) left.set(at, await run(ring, at)); if (left.get(at) === undefined) throw new Error('no answer'); return left.get(at); };
    try {
        while (!await leaves(near) && moves++ < 2) { far = near; near -= width; }
        while (await leaves(far) && moves++ < 2) { near = far; far += width; }
        while (far - near > cfg.within * 1.001) { const middle = (near + far) / 2; if (await leaves(middle)) near = middle; else far = middle; }
    } catch (error) { if (error.message !== 'no answer') throw error; console.log(`  the search between ${+near.toFixed(4)} and ${+far.toFixed(4)} ends without an answer`); }
}
writeReport(dir);
