import { appendFileSync, existsSync, mkdirSync, readFileSync, renameSync, rmSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { parseArgs } from 'node:util';
import { mhdDevice } from './mhd-device.js';
import { foot, measure, pour, prominence2d, sags } from './prominence2d.js';
import { writeReport } from './prominence2d-report.js';
import { setup } from './setup.js';
import { random } from './random.js';
import { quickest, restore } from './state.js';
import { streams } from './supply.js';

// Stage 5f: a prominence in 2.5D (prominence2d.js) on the GPU, `npm run prominence2d [-- config.json] [--lifted | --thrown | --none |
// --published]`: a channel heated by the law, with cool gas in its dips from t = 0 or thrown up one of its feet in streams (supply.js), or
// without any; or the arcade of Xia et al. (2012), which relaxes under its background heating from −relax to 0 and is then heated at its
// feet too, and whose tops condense; every
// `every` seconds up to `until` the measures of prominence2d.js and pictures of the temperature, the density and the flux function (square
// blocks of cells, at most ~400 across), written as they come; the whole state every `save` outputs, so that `npm run prominence2d
// -- --resume runs/<dir> [--until s] [--every s]` carries a run on. Writes runs/<start>-prominence2d/: config.json, history.json,
// frames.bin (float32 per frame: log₁₀ T, log₁₀ n, A_z at the corners of the picture's grid), state.bin, then the page and the
// video (prominence2d-report.js). A run whose state goes non-finite stops with where it did in failure.json

const { values: options, positionals } = parseArgs({ allowPositionals: true, options: { resume: { type: 'string' }, until: { type: 'string' }, every: { type: 'string' }, published: { type: 'boolean' }, lifted: { type: 'boolean' }, thrown: { type: 'boolean' }, none: { type: 'boolean' } } });
if (options.resume && (options.published || options.lifted || options.thrown || options.none)) throw new Error('a run carried on keeps the setup that it has: --published, --lifted, --thrown and --none are for new ones');
const resume = options.resume, file = resume ? join(resume, 'config.json') : positionals[0] ?? 'config.json';
const { config, cfg, law } = setup(file, 'prominence2d', options.published), until = +(options.until ?? cfg.until), every = +(options.every ?? cfg.every);
if (options.lifted) cfg.supply = 'lifted'; else if (options.thrown) cfg.supply = 'thrown'; else if (options.none) cfg.supply = null;
if (cfg.supply && !['lifted', 'thrown'].includes(cfg.supply)) throw new Error(`cool gas comes to the channel lifted or thrown (or null), not ${cfg.supply}`);
if (cfg.supply && !cfg[cfg.supply]) throw new Error(`${file} has no \`prominence2d.${cfg.supply}\`, which says how much cool gas comes`);
if (cfg.supply && (cfg.heating || !sags(cfg))) throw new Error('cool gas is for a channel heated by the law whose lines sag over the neutral line from 1 Mm over the chromosphere on: `--published` has none');
const stamp = new Date(Date.now() - new Date().getTimezoneOffset() * 60000).toISOString().slice(0, 19).replace('T', '_').replaceAll(':', '-');
const dir = resume ?? join('runs', `${stamp}-prominence2d`);
if (!resume) { mkdirSync(dir, { recursive: true }); writeFileSync(join(dir, 'config.json'), JSON.stringify(config, null, 4)); }

const { m, u, corona } = prominence2d(cfg, { law }), [nx, ny] = m.n, [gx, gy] = m.g, relax = cfg.relax ?? 0;
if (corona?.raised > 0.01) console.log(`the largest Alfvén speed, ${cfg.alfven} km/s, adds gas to ${(100 * corona.raised).toFixed(0)}% of the cells from the start, so this is not the corona that the law of heating gives: raise \`alfven\`, or set it to null`);
// the streams up the left foot of the lines that sag, the same however the run is cut up: each is poured in every `slice` seconds
const thrown = cfg.supply === 'thrown' ? { ...streams(cfg.thrown.from, Math.max(cfg.until, until) / 3600, random(cfg.seed ?? 1)), at: { x: foot(cfg), top: cfg.chromosphere.top, T: cfg.chromosphere.temperature } } : null, slice = 5;
if (thrown) console.log(`${thrown.events.length} streams within ${(Math.max(cfg.until, until) / 3600).toFixed(0)} h, ${thrown.at.x.toFixed(1)} Mm from the neutral line`);
// the picture's grid: square blocks of b × b cells, b the smallest that divides both counts and leaves at most ~400 across
let b = Math.max(1, Math.ceil(nx / 400));
while (nx % b || ny % b) b++;
const px = nx / b, py = ny / b;
const picture = () => {
    const T = new Float32Array(px * py), n = new Float32Array(px * py), az = new Float32Array((px + 1) * (py + 1));
    for (let j = 0; j < py; j++) for (let i = 0; i < px; i++) {
        let t = 0, d = 0;
        for (let q = 0; q < b; q++) for (let a = 0; a < b; a++) { const c = m.at(gx + i * b + a, gy + j * b + q, 0); t += m.eos.temperature(m.rho[c], m.pr[c]); d += m.rho[c]; }
        T[j * px + i] = Math.log10(t / (b * b)); n[j * px + i] = Math.log10(d / (b * b) * u.n0);
    }
    // A_z (G cm) at the corners: along the photosphere from B_y, then up each column from B_x
    let row = 0;
    for (let i = 0; i <= px; i++) {
        if (i) for (let a = 0; a < b; a++) row -= m.B[1][m.at(gx + (i - 1) * b + a, gy, 0)] * m.h[0];
        let a = row;
        az[i] = a * u.field * u.length;
        for (let j = 1; j <= py; j++) { for (let q = 0; q < b; q++) a += m.B[0][m.at(gx + i * b, gy + (j - 1) * b + q, 0)] * m.h[1]; az[j * (px + 1) + i] = a * u.field * u.length; }
    }
    return [T, n, az];
};

// the state of the core in float32: ρ, ρv, E, B; the snapshot before kept as state-previous.bin
const arrays = () => [m.rho, ...m.mom, m.en, ...m.B];
const save = time => {
    for (const name of ['state.bin', 'state.json']) if (existsSync(join(dir, name))) renameSync(join(dir, name), join(dir, name.replace('state', 'state-previous')));
    writeFileSync(join(dir, 'state.bin'), Buffer.concat(arrays().map(a => Buffer.from(Float32Array.from(a).buffer))));
    writeFileSync(join(dir, 'state.json'), JSON.stringify({ time, cells: m.n, ghosts: m.g }));
};
let start = -relax, history = [], steps = 0, gpu = 0, stageSum = 0, mended = 0, brought = 0; // (mended: how many times cells needed the first order, stage by stage)
if (resume) {
    const { time } = JSON.parse(readFileSync(join(dir, 'state.json'), 'utf8'));
    restore(m, join(dir, 'state.bin'));
    start = time;
    const before = JSON.parse(readFileSync(join(dir, 'history.json'), 'utf8'));
    history = before.history.filter(s => s.time <= time + 1e-6);
    ({ steps, gpu, stageSum, mended = 0 } = history.at(-1)?.work ?? { steps: 0, gpu: 0, stageSum: 0 }); // the work up to the snapshot
    brought = history.at(-1)?.brought ?? 0;
    // the outputs and the frames past the snapshot go, and what an earlier run left of its failure
    const per = 4 * (2 * px * py + (px + 1) * (py + 1)), frames = readFileSync(join(dir, 'frames.bin'));
    writeFileSync(join(dir, 'history.json'), JSON.stringify({ ...before, history, steps, gpu, stages: steps ? stageSum / steps : 0 }));
    writeFileSync(join(dir, 'frames.bin'), frames.subarray(0, history.length * per));
    for (const file of ['failure.json', 'failure.bin']) rmSync(join(dir, file), { force: true });
    console.log(`continuing ${dir} from ${time.toFixed(1)} s (${history.length} outputs kept)`);
}

const mendedBefore = mended, started = performance.now(), device = await mhdDevice(m, { start: start / u.time });
console.log(`GPU: ${device.adapter}; ${nx} × ${ny} cells of ${(cfg.width / nx * 1000).toFixed(0)} × ${(cfg.height / ny * 1000).toFixed(0)} km, from ${start.toFixed(0)} s to ${until} s`);
const write = () => writeFileSync(join(dir, 'history.json'), JSON.stringify({ history, picture: [px, py], cells: [nx, ny], steps, stages: steps ? stageSum / steps : 0, gpu, seconds: (performance.now() - started) / 1e3 }));
const record = () => {
    const s = measure(m, u, cfg, device.time * u.time); // (the JS core's clock stays at the start; the GPU keeps the time)
    s.work = { steps, gpu, stageSum, mended };
    if (thrown) s.brought = brought; // g per cm along the neutral line
    history.push(s);
    appendFileSync(join(dir, 'frames.bin'), Buffer.concat(picture().map(a => Buffer.from(a.buffer))));
    write();
    const p = s.probe;
    console.log(`t ${(s.time / 60).toFixed(1)} min: at 20 Mm ${(p.T / 1e6).toFixed(2)} MK, ${p.n.toExponential(2)} cm⁻³, β ${p.beta.toFixed(2)}; v ≤ ${s.vmax.toFixed(1)} km/s; T ≤ ${(s.Tmax / 1e6).toFixed(2)} MK, ` +
        `coolest above ${cfg.prominence.above} Mm ${s.Tcool ? (s.Tcool / 1e3).toFixed(0) : '–'} kK; TR at ${s.tr?.toFixed(1) ?? '–'} Mm; prominence ${s.mass.toExponential(2)} g/cm` +
        (s.bottom !== null ? ` from ${s.bottom.toFixed(1)} to ${s.top.toFixed(1)} Mm, ${s.width.toFixed(1)} Mm wide` : '') + `; dip ${s.dip?.toFixed(2) ?? '–'} Mm`);
};
if (!resume) { record(); save(start); }
for (let k = Math.floor((start + relax) / every + 1e-3) + 1; k * every - relax <= until + 1e-9; k++) {
    try {
        const end = k * every - relax;
        for (let now = device.time * u.time; now < end - 1e-6;) {
            // while a stream is up a slice at a time, else on to the next one
            const on = thrown?.events.some(e => e.time <= now + 1e-6 && e.time + e.lasts > now + 1e-6), next = Math.min(end, on ? now + slice : Math.min(...(thrown?.events ?? []).map(e => e.time).filter(t => t > now + 1e-6), Infinity));
            const run = await device.run(next / u.time);
            steps += run.steps; gpu += run.seconds; stageSum += run.stages * run.steps; mended = mendedBefore + run.mended;
            if (on) { await device.pull(); brought += pour(m, u, thrown, now, next, thrown.at); await device.push(); }
            now = next;
        }
        await device.pull();
    } catch (error) {
        // where the state went bad: the box around the cells without matter or numbers
        const { count, box } = await device.pull({ wreck: true }), where = box && box.slice(0, 2).map(([lo, hi], q) => [lo, hi].map(i => ((i + 0.5) * m.h[q] * u.length / 1e8 - (q === 0 ? cfg.width / 2 : 0)).toFixed(2)));
        // or else the cells that hold the step down the most, and the state itself for a closer look
        const worst = quickest(m, u).map(({ cell: [i, j], ...rest }) => ({ x: m.middle[0][m.g[0] + i] * u.length / 1e8 - cfg.width / 2, y: m.middle[1][m.g[1] + j] * u.length / 1e8, ...rest })), [slow] = worst;
        writeFileSync(join(dir, 'failure.json'), JSON.stringify({ message: error.message, time: device.time * u.time, cells: count, box, where, quickest: worst }, null, 1));
        writeFileSync(join(dir, 'failure.bin'), Buffer.concat(arrays().map(a => Buffer.from(Float32Array.from(a).buffer))));
        console.error(`${error.message} near ${(device.time * u.time).toFixed(2)} s: ${count ? `${count} cells without matter or numbers within x ${where[0].join('…')} Mm, y ${where[1].join('…')} Mm` : `every cell still holds matter and numbers, the step is held down at x ${slow.x.toFixed(2)}, y ${slow.y.toFixed(2)} Mm (${slow.n.toExponential(1)} cm⁻³, ${slow.T.toExponential(1)} K)`}; the last snapshot is in state.bin, the state itself in failure.bin`);
        await device.close();
        process.exit(1);
    }
    record();
    if (k % (cfg.save ?? 10) === 0) save(device.time * u.time);
}
await device.close();
write();
await writeReport(dir);
console.log(`${dir}: ${steps} steps (${(stageSum / steps).toFixed(1)} stages of conduction a step, the first order needed ${mended} times) in ${gpu.toFixed(0)} s on the GPU, ${((performance.now() - started) / 1e3).toFixed(0)} s in all`);
