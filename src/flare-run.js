import { appendFileSync, existsSync, mkdirSync, readFileSync, renameSync, rmSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { parseArgs } from 'node:util';
import { flare, measure, sheet } from './flare.js';
import { writeReport } from './flare-report.js';
import { goesClass, xrays } from './goes.js';
import { mhdDevice } from './mhd-device.js';
import { setup } from './setup.js';
import { quickest, restore } from './state.js';

// Stage 5e: the standard flare in 2.5D (flare.js) on the GPU, `npm run flare [-- config.json] [--published]` (in the corona of Ruan et
// al. 2020 instead of the law's): every `every` seconds up to `until` the measures of flare.js and pictures of the temperature, the
// density and the flux function (at most 512 × 512, averaged over blocks of cells), written as they come; the whole state every `save`
// outputs, so that `npm run flare -- --resume runs/<dir> [--until s] [--every s]` carries a run on (or looks closely into a stretch of
// it). Writes runs/<start>-flare/: config.json, history.json, frames.bin (float32 per frame: log₁₀ T, log₁₀ n, A_z at the corners of
// the picture's grid), state.bin, then the page and the video (flare-report.js). A run whose state goes non-finite stops with where it
// did in failure.json

const { values: options, positionals } = parseArgs({ allowPositionals: true, options: { resume: { type: 'string' }, until: { type: 'string' }, every: { type: 'string' }, published: { type: 'boolean' } } });
if (options.resume && options.published) throw new Error('a run carried on keeps the setup that it has: --published is for new ones');
const resume = options.resume, file = resume ? join(resume, 'config.json') : positionals[0] ?? 'config.json';
const { config, cfg, law } = setup(file, 'flare', options.published), until = +(options.until ?? cfg.until), every = +(options.every ?? cfg.every);
const stamp = new Date(Date.now() - new Date().getTimezoneOffset() * 60000).toISOString().slice(0, 19).replace('T', '_').replaceAll(':', '-');
const dir = resume ?? join('runs', `${stamp}-flare`);
if (!resume) { mkdirSync(dir, { recursive: true }); writeFileSync(join(dir, 'config.json'), JSON.stringify(config, null, 4)); }

const { m, u, density } = flare(cfg, { relax: !resume, law }), nx = m.n[0], ny = cfg.cells[1], [gx, gy] = m.g; // (a run carried on needs no relaxed atmosphere)
let densityAtX = density[Math.max(0, density.findIndex((_, j) => (m.middle[1][gy + j] + m.wide[1][gy + j] / 2) * u.length / 1e8 > cfg.trigger.height))]; // the starting density where the X point is put

// the picture: equal cells, at most 512 × 512 up to `height`, each the mean of what lies under it. Equal columns of the grid go into it
// whole, by blocks; unequal ones by their shares of its columns, as wide as its rows are tall
const by = Math.max(1, Math.ceil(ny / 512)), py = ny / by, px = cfg.columns ? Math.min(512, 2 * Math.round(cfg.width / 2 / cfg.height * py)) : nx / Math.max(1, Math.ceil(nx / 512));
const broad = m.wide[0].subarray(gx, gx + nx), left = new Float64Array(nx + 1), edge = a => left[nx] * a / px;
broad.forEach((w, i) => { left[i + 1] = left[i] + w; });
const shares = Array.from({ length: px }, (_, a) => Array.from(broad, (_, i) => [i, (Math.min(edge(a + 1), left[i + 1]) - Math.max(edge(a), left[i])) / (edge(a + 1) - edge(a))]).filter(([, share]) => share > 1e-9));
const corners = Array.from({ length: px + 1 }, (_, a) => { const next = left.findIndex(x => x > edge(a) - 1e-9 * broad[0]), i = Math.max(0, next - 1); return [i, Math.min(1, (edge(a) - left[i]) / broad[i])]; });
const picture = () => {
    const T = new Float32Array(px * py), n = new Float32Array(px * py), az = new Float32Array((px + 1) * (py + 1));
    for (let j = 0; j < py; j++) for (let a = 0; a < px; a++) {
        let t = 0, d = 0;
        for (let b = 0; b < by; b++) for (const [i, share] of shares[a]) { const c = m.at(gx + i, gy + j * by + b, 0); t += m.eos.temperature(m.rho[c], m.pr[c]) * share; d += m.rho[c] * share; }
        T[j * px + a] = Math.log10(t / by); n[j * px + a] = Math.log10(d / by * u.n0);
    }
    // A_z (G cm) at the corners: along the photosphere from B_y, then up the edges of the columns from B_x, in a straight line between them
    const line = new Float64Array(nx + 1);
    for (let i = 0; i < nx; i++) line[i + 1] = line[i] - m.B[1][m.at(gx + i, gy, 0)] * broad[i];
    for (let j = 0; j <= py; j++) {
        if (j) for (let b = 0; b < by; b++) for (let i = 0, row = gy + (j - 1) * by + b; i <= nx; i++) line[i] += m.B[0][m.at(gx + i, row, 0)] * m.wide[1][row];
        corners.forEach(([i, share], a) => { az[j * (px + 1) + a] = (line[i] + (line[i + 1] - line[i]) * share) * u.field * u.length; });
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

// between the outputs the X point is followed up the middle of the sheet, every `follow` seconds: what ηJ_z has added since the last
// look to the flux function on the edge of the grid where it lies is the flux that the resistivity has reconnected (Mx cm⁻¹); what
// more has reconnected, the grid has. (A run carried on from before this was followed does not know it: NaN, null in the file)
const column = Array.from({ length: m.n[1] }, (_, j) => m.at(gx + nx / 2, gy + j, 0)), follow = cfg.follow ?? 0.5;
let resistive = resume ? history.at(-1)?.resistive ?? NaN : 0, given = column.map(() => 0);
const look = async () => {
    const cells = await device.sample(column), { principal } = sheet(m, u, cells.map(v => v[5])), now = cells.map(v => v[12]);
    if (principal) { resistive += (now[principal.row] - given[principal.row]) * u.field * u.length; given = now; } // (until there is an X point its edge gathers for the first look that finds one)
};
const record = () => {
    const s = measure(m, u, device.time * u.time, cfg.height); // (the JS core's clock stays at the start; the GPU keeps the time)
    s.resistive = resistive;
    s.work = { steps, gpu, stageSum, mended };
    history.push(s);
    appendFileSync(join(dir, 'frames.bin'), Buffer.concat(picture().map(a => Buffer.from(a.buffer))));
    write();
    console.log(`t ${s.time.toFixed(1)} s: flux ${s.flux.toExponential(2)} Mx/cm, ${s.resistive.toExponential(2)} by the resistivity, at the X point at ${s.principal?.toFixed(1) ?? '–'} Mm, ${s.plasmoids} plasmoids; η up to ${s.eta.toExponential(1)} cm²/s over ${s.resistiveArea.toFixed(2)} Mm²; ` +
        `T_max ${(s.Tmax / 1e6).toFixed(1)} MK at (${s.hottest.map(v => v.toFixed(1)).join(', ')}) Mm; outflows ${s.up.toFixed(0)}/${s.down.toFixed(0)} km/s; evaporation ${s.evaporation.toFixed(0)} km/s, ` +
        `loops ${s.loopDensity.toExponential(1)} cm⁻³; GOES ${goesClass(xrays(s).long * cfg.depth * 1e8 / (4 * Math.PI * 1.496e13 ** 2) * 1e-3)} (depth ${cfg.depth} Mm), ${(xrays(s).goesT / 1e6).toFixed(1)} MK`);
};
if (!resume) { record(); save(0); }
for (let k = Math.floor(start / every + 1e-3) + 1; k * every <= until + 1e-9; k++) {
    try {
        for (let q = 1, pieces = Math.max(1, Math.round(every / follow)); q <= pieces; q++) {
            const run = await device.run((k - 1 + q / pieces) * every / u.time);
            steps += run.steps; gpu += run.seconds; stageSum += run.stages * run.steps; mended = mendedBefore + run.mended;
            await look();
        }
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
console.log(`${dir}: ${steps} steps (${(stageSum / steps).toFixed(1)} stages of conduction a step, the first order needed ${mended} times) in ${gpu.toFixed(0)} s on the GPU, ${((performance.now() - started) / 1e3).toFixed(0)} s in all`);
