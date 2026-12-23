import { appendFileSync, existsSync, mkdirSync, readFileSync, renameSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { parseArgs } from 'node:util';
import { mhdDevice } from './mhd-device.js';
import { measure, prominence2d } from './prominence2d.js';
import { writeReport } from './prominence2d-report.js';

// Stage 5f: a prominence formed in 2.5D by evaporation and condensation (prominence2d.js) on the GPU, `npm run prominence2d [--
// config.json]`: the arcade relaxes under its background heating from −relax to 0, then the feet are heated too; every `every`
// seconds up to `until` the measures of prominence2d.js and pictures of the temperature, the density and the flux function (square
// blocks of cells, at most ~400 across), written as they come; the whole state every `save` outputs, so that `npm run prominence2d
// -- --resume runs/<dir> [--until s] [--every s]` carries a run on. Writes runs/<start>-prominence2d/: config.json, history.json,
// frames.bin (float32 per frame: log₁₀ T, log₁₀ n, A_z at the corners of the picture's grid), state.bin, then the page and the
// video (prominence2d-report.js). A run whose state goes non-finite stops with where it did in failure.json

const { values: options, positionals } = parseArgs({ allowPositionals: true, options: { resume: { type: 'string' }, until: { type: 'string' }, every: { type: 'string' } } });
const resume = options.resume, file = resume ? join(resume, 'config.json') : positionals[0] ?? 'config.json';
const config = JSON.parse(readFileSync(file, 'utf8')), cfg = config.prominence2d, until = +(options.until ?? cfg.until), every = +(options.every ?? cfg.every);
const stamp = new Date(Date.now() - new Date().getTimezoneOffset() * 60000).toISOString().slice(0, 19).replace('T', '_').replaceAll(':', '-');
const dir = resume ?? join('runs', `${stamp}-prominence2d`);
if (!resume) { mkdirSync(dir, { recursive: true }); writeFileSync(join(dir, 'config.json'), JSON.stringify(config, null, 4)); }

const { m, u } = prominence2d(cfg), [nx, ny] = m.n, [gx, gy] = m.g, relax = cfg.relax ?? 0;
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

// the state of the core as the GPU holds it (float32): ρ, ρv, E, B; the snapshot before kept as state-previous.bin
const arrays = () => [m.rho, ...m.mom, m.en, ...m.B];
const save = time => {
    for (const name of ['state.bin', 'state.json']) if (existsSync(join(dir, name))) renameSync(join(dir, name), join(dir, name.replace('state', 'state-previous')));
    writeFileSync(join(dir, 'state.bin'), Buffer.concat(arrays().map(a => Buffer.from(Float32Array.from(a).buffer))));
    writeFileSync(join(dir, 'state.json'), JSON.stringify({ time, size: m.size }));
};
let start = -relax, history = [], steps = 0, gpu = 0, stageSum = 0;
if (resume) {
    const { time, size } = JSON.parse(readFileSync(join(dir, 'state.json'), 'utf8')), bin = readFileSync(join(dir, 'state.bin'));
    const all = new Float32Array(bin.buffer.slice(bin.byteOffset, bin.byteOffset + bin.byteLength));
    arrays().forEach((a, q) => a.set(all.subarray(q * size, (q + 1) * size)));
    m.fill();
    m.primitives();
    start = time;
    const before = JSON.parse(readFileSync(join(dir, 'history.json'), 'utf8'));
    history = before.history.filter(s => s.time <= time + 1e-6);
    ({ steps, gpu, stageSum } = history.at(-1)?.work ?? { steps: 0, gpu: 0, stageSum: 0 }); // the work up to the snapshot
    const per = 4 * (2 * px * py + (px + 1) * (py + 1)), frames = readFileSync(join(dir, 'frames.bin'));
    writeFileSync(join(dir, 'frames.bin'), frames.subarray(0, history.length * per)); // the frames past the snapshot go
    console.log(`continuing ${dir} from ${time.toFixed(1)} s (${history.length} outputs kept)`);
}

const started = performance.now(), device = await mhdDevice(m, { start: start / u.time });
console.log(`GPU: ${device.adapter}; ${nx} × ${ny} cells of ${(cfg.width / nx * 1000).toFixed(0)} × ${(cfg.height / ny * 1000).toFixed(0)} km, from ${start.toFixed(0)} s to ${until} s`);
const write = () => writeFileSync(join(dir, 'history.json'), JSON.stringify({ history, picture: [px, py], cells: [nx, ny], steps, stages: steps ? stageSum / steps : 0, gpu, seconds: (performance.now() - started) / 1e3 }));
const record = () => {
    const s = measure(m, u, cfg, device.time * u.time); // (the JS core's clock stays at the start; the GPU keeps the time)
    s.work = { steps, gpu, stageSum };
    history.push(s);
    appendFileSync(join(dir, 'frames.bin'), Buffer.concat(picture().map(a => Buffer.from(a.buffer))));
    write();
    const p = s.probe;
    console.log(`t ${(s.time / 60).toFixed(1)} min: at 20 Mm ${(p.T / 1e6).toFixed(2)} MK, ${p.n.toExponential(2)} cm⁻³, β ${p.beta.toFixed(2)}; v ≤ ${s.vmax.toFixed(1)} km/s; T ≤ ${(s.Tmax / 1e6).toFixed(2)} MK, ` +
        `coolest above ${cfg.prominence.above} Mm ${s.Tcool ? (s.Tcool / 1e3).toFixed(0) : '–'} kK; TR at ${s.tr?.toFixed(1) ?? '–'} Mm; prominence ${s.mass.toExponential(2)} g/cm` +
        (s.bottom !== null ? ` from ${s.bottom.toFixed(1)} to ${s.top.toFixed(1)} Mm, ${s.width.toFixed(1)} Mm wide` : '') + `; dip ${s.dip?.toFixed(2) ?? '–'} Mm`);
};
if (!resume) { record(); save(start); }
for (let k = Math.floor((start + relax) / every + 1e-6) + 1; k * every - relax <= until + 1e-9; k++) {
    try {
        const run = await device.run((k * every - relax) / u.time);
        steps += run.steps; gpu += run.seconds; stageSum += run.stages * run.steps;
    } catch (error) {
        // where the state went bad: the box around the non-finite cells
        await device.pull();
        const bad = [];
        for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) { const c = m.at(gx + i, gy + j, 0); if (![m.rho[c], m.en[c], m.mom[0][c], m.mom[1][c], m.B[0][c], m.B[1][c]].every(Number.isFinite)) bad.push([i, j]); }
        const box = bad.length ? [0, 1].map(q => [Math.min(...bad.map(p => p[q])), Math.max(...bad.map(p => p[q]))]) : null;
        const where = box && box.map(([lo, hi], q) => [lo, hi].map(i => ((i + 0.5) * m.h[q] * u.length / 1e8 - (q === 0 ? cfg.width / 2 : 0)).toFixed(2)));
        writeFileSync(join(dir, 'failure.json'), JSON.stringify({ message: error.message, time: device.time * u.time, cells: bad.length, box, where }, null, 1));
        console.error(`${error.message} near ${(device.time * u.time).toFixed(2)} s: ${bad.length} non-finite cells within x ${where?.[0].join('…')} Mm, y ${where?.[1].join('…')} Mm; the last snapshot is in state.bin`);
        await device.close();
        process.exit(1);
    }
    await device.pull();
    record();
    if (k % (cfg.save ?? 10) === 0 && Number.isFinite(history.at(-1).Tmax) && history.at(-1).Tmax > 0) save(device.time * u.time);
}
await device.close();
write();
await writeReport(dir);
console.log(`${dir}: ${steps} steps (${(stageSum / steps).toFixed(1)} RKL2 stages a step) in ${gpu.toFixed(0)} s on the GPU, ${((performance.now() - started) / 1e3).toFixed(0)} s in all`);
