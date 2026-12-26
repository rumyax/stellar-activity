import { appendFileSync, existsSync, mkdirSync, readFileSync, renameSync, rmSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { parseArgs } from 'node:util';
import { flare, goesClass, measure } from './flare.js';
import { writeReport } from './flare-report.js';
import { mhdDevice } from './mhd-device.js';
import { quickest, restore } from './state.js';

// Stage 5e: the standard flare in 2.5D (flare.js) on the GPU, `npm run flare [-- config.json]`: every `every` seconds up to `until`
// the measures of flare.js and pictures of the temperature, the density and the flux function (at most 512 × 512, averaged over
// blocks of cells), written as they come; the whole state every `save` outputs, so that `npm run flare -- --resume runs/<dir>
// [--until s] [--every s]` carries a run on (or looks closely into a stretch of it). Writes runs/<start>-flare/: config.json,
// history.json, frames.bin (float32 per frame: log₁₀ T, log₁₀ n, A_z at the corners of the picture's grid), state.bin, then the
// page and the video (flare-report.js). A run whose state goes non-finite stops with where it did in failure.json

const { values: options, positionals } = parseArgs({ allowPositionals: true, options: { resume: { type: 'string' }, until: { type: 'string' }, every: { type: 'string' } } });
const resume = options.resume, file = resume ? join(resume, 'config.json') : positionals[0] ?? 'config.json';
const config = JSON.parse(readFileSync(file, 'utf8')), cfg = config.flare, until = +(options.until ?? cfg.until), every = +(options.every ?? cfg.every);
const stamp = new Date(Date.now() - new Date().getTimezoneOffset() * 60000).toISOString().slice(0, 19).replace('T', '_').replaceAll(':', '-');
const dir = resume ?? join('runs', `${stamp}-flare`);
if (!resume) { mkdirSync(dir, { recursive: true }); writeFileSync(join(dir, 'config.json'), JSON.stringify(config, null, 4)); }

const { m, u, density } = flare(cfg, { relax: !resume }), [nx, ny] = cfg.cells, [gx, gy] = m.g; // (a run carried on needs no relaxed atmosphere)
let densityAtX = density[Math.max(0, density.findIndex((_, j) => (m.middle[1][gy + j] + m.wide[1][gy + j] / 2) * u.length / 1e8 > cfg.trigger.height))]; // the starting density where the X point is put
const bx = Math.max(1, Math.ceil(nx / 512)), by = Math.max(1, Math.ceil(ny / 512)), px = nx / bx, py = ny / by; // the picture's grid
const picture = () => {
    const T = new Float32Array(px * py), n = new Float32Array(px * py), az = new Float32Array((px + 1) * (py + 1));
    for (let j = 0; j < py; j++) for (let i = 0; i < px; i++) {
        let t = 0, d = 0;
        for (let b = 0; b < by; b++) for (let a = 0; a < bx; a++) { const c = m.at(gx + i * bx + a, gy + j * by + b, 0); t += m.eos.temperature(m.rho[c], m.pr[c]); d += m.rho[c]; }
        T[j * px + i] = Math.log10(t / (bx * by)); n[j * px + i] = Math.log10(d / (bx * by) * u.n0);
    }
    // A_z (G cm) at the corners: along the photosphere from B_y, then up each column from B_x
    let row = 0;
    for (let i = 0; i <= px; i++) {
        if (i) for (let a = 0; a < bx; a++) row -= m.B[1][m.at(gx + (i - 1) * bx + a, gy, 0)] * m.h[0];
        let a = row;
        az[i] = a * u.field * u.length;
        for (let j = 1; j <= py; j++) { for (let b = 0; b < by; b++) a += m.B[0][m.at(gx + i * bx, gy + (j - 1) * by + b, 0)] * m.wide[1][gy + (j - 1) * by + b]; az[j * (px + 1) + i] = a * u.field * u.length; }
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
let start = 0, history = [], steps = 0, gpu = 0, stageSum = 0, mended = 0; // (mended: how many times cells needed the first order, stage by stage)
if (resume) {
    const { time } = JSON.parse(readFileSync(join(dir, 'state.json'), 'utf8'));
    restore(m, join(dir, 'state.bin'));
    start = time;
    const before = JSON.parse(readFileSync(join(dir, 'history.json'), 'utf8'));
    densityAtX = before.densityAtX ?? densityAtX;
    history = before.history.filter(s => s.time <= time + 1e-6);
    // the work done up to the snapshot, as the last output kept counted it (not the work past it, which is thrown away)
    const kept = history.at(-1)?.work ?? { steps: before.steps ?? 0, gpu: before.gpu ?? 0, stageSum: (before.stages ?? 0) * (before.steps ?? 0) };
    ({ steps, gpu, stageSum, mended = 0 } = kept);
    // the outputs and the frames past the snapshot go, and what an earlier run left of its failure
    const per = 4 * (2 * px * py + (px + 1) * (py + 1)), frames = readFileSync(join(dir, 'frames.bin'));
    writeFileSync(join(dir, 'history.json'), JSON.stringify({ ...before, history, steps, gpu, stages: steps ? stageSum / steps : 0 }));
    writeFileSync(join(dir, 'frames.bin'), frames.subarray(0, history.length * per));
    for (const file of ['failure.json', 'failure.bin']) rmSync(join(dir, file), { force: true });
    console.log(`continuing ${dir} from ${time.toFixed(1)} s (${history.length} outputs kept)`);
}

const mendedBefore = mended, started = performance.now(), device = await mhdDevice(m, { start: start / u.time });
const write = () => writeFileSync(join(dir, 'history.json'), JSON.stringify({ history, picture: [px, py], cells: m.n.slice(0, 2), densityAtX, steps, stages: steps ? stageSum / steps : 0, gpu, seconds: (performance.now() - started) / 1e3 }));
const record = () => {
    const s = measure(m, u, device.time * u.time, cfg.height); // (the JS core's clock stays at the start; the GPU keeps the time)
    s.work = { steps, gpu, stageSum, mended };
    history.push(s);
    appendFileSync(join(dir, 'frames.bin'), Buffer.concat(picture().map(a => Buffer.from(a.buffer))));
    write();
    console.log(`t ${s.time.toFixed(1)} s: flux ${s.flux.toExponential(2)} Mx/cm at the X point at ${s.principal?.toFixed(1) ?? '–'} Mm, ${s.plasmoids} plasmoids; η up to ${s.eta.toExponential(1)} cm²/s over ${s.resistiveArea.toFixed(2)} Mm²; ` +
        `T_max ${(s.Tmax / 1e6).toFixed(1)} MK at (${s.hottest.map(v => v.toFixed(1)).join(', ')}) Mm; outflows ${s.up.toFixed(0)}/${s.down.toFixed(0)} km/s; evaporation ${s.evaporation.toFixed(0)} km/s, ` +
        `loops ${s.loopDensity.toExponential(1)} cm⁻³; GOES ${goesClass(s.long * cfg.depth * 1e8 / (4 * Math.PI * 1.496e13 ** 2) * 1e-3)} (depth ${cfg.depth} Mm), ${(s.goesT / 1e6).toFixed(1)} MK`);
};
if (!resume) { record(); save(0); }
for (let k = Math.floor(start / every + 1e-3) + 1; k * every <= until + 1e-9; k++) {
    try {
        const run = await device.run(k * every / u.time);
        steps += run.steps; gpu += run.seconds; stageSum += run.stages * run.steps; mended = mendedBefore + run.mended;
        await device.pull();
    } catch (error) {
        // where the state went bad: the box around the cells without matter or numbers
        const { count, box } = await device.pull({ wreck: true }), where = box && box.slice(0, 2).map(([a, b], q) => [a, b].map(i => (m.middle[q][m.g[q] + i] * u.length / 1e8 - (q === 0 ? cfg.width / 2 : 0)).toFixed(2)));
        // or else the cells that hold the step down the most, and the state itself for a closer look
        const worst = quickest(m, u).map(({ cell: [i, j], ...rest }) => ({ x: m.middle[0][m.g[0] + i] * u.length / 1e8 - cfg.width / 2, y: m.middle[1][m.g[1] + j] * u.length / 1e8, ...rest })), [slow] = worst;
        writeFileSync(join(dir, 'failure.json'), JSON.stringify({ message: error.message, time: device.time * u.time, cells: count, box, where, quickest: worst }, null, 1));
        writeFileSync(join(dir, 'failure.bin'), Buffer.concat(arrays().map(a => Buffer.from(Float32Array.from(a).buffer))));
        console.error(`${error.message} near ${(device.time * u.time).toFixed(2)} s: ${count ? `${count} cells without matter or numbers within x ${where[0].join('…')} Mm, y ${where[1].join('…')} Mm` : `every cell still holds matter and numbers, the step is held down at x ${slow.x.toFixed(2)}, y ${slow.y.toFixed(2)} Mm (${slow.n.toExponential(1)} cm⁻³, ${slow.T.toExponential(1)} K)`}; the last snapshot is in state.bin, the state itself in failure.bin`);
        await device.close();
        process.exit(1);
    }
    record();
    if (k % (cfg.save ?? 4) === 0) save(device.time * u.time);
}
await device.close();
write();
await writeReport(dir);
console.log(`${dir}: ${steps} steps (${(stageSum / steps).toFixed(1)} RKL2 stages a step, the first order needed ${mended} times) in ${gpu.toFixed(0)} s on the GPU, ${((performance.now() - started) / 1e3).toFixed(0)} s in all`);
