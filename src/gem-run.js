import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { gem, measure } from './gem.js';
import { writeReport } from './gem-report.js';
import { mhdDevice } from './mhd-device.js';

// Stage 5d: the GEM reconnection challenge (gem.js) in resistive MHD on the GPU, `npm run gem [-- config.json]`. Each grid of
// `gem.cells` at the resistivity `gem.resistivity`, then the grid of `gem.scan` at each of its resistivities, and each of `gem.thin`,
// the resistivity of thin sheets ({ cells, thickness, strength }), from t = 0 to `until`
// (in Ω_i⁻¹): the reconnected flux, the flux function and the current at the X and O lines and the energies every `every`; on the
// finest grid also the current and the flux function at the times of `frames`. Writes runs/<start>-gem/: config.json,
// history.json, frames.bin (float32, for each frame J_z at the cell centers and then A_z at the corners), report.html

const file = process.argv[2] ?? 'config.json', config = JSON.parse(readFileSync(file, 'utf8')), cfg = config.gem;
const stamp = new Date(Date.now() - new Date().getTimezoneOffset() * 60000).toISOString().slice(0, 19).replace('T', '_').replaceAll(':', '-');
const dir = join('runs', `${stamp}-gem`);
mkdirSync(dir, { recursive: true });
writeFileSync(join(dir, 'config.json'), JSON.stringify(config, null, 4));

// J_z at the cell centers (the mean of the four edges around each) and the flux function A_z at the corners, B = ∇ × (A_z ẑ),
// summed from the low corner of the box (exact: the face field is divergence-free)
const picture = m => {
    const [nx, ny] = m.n, [hx, hy] = m.h, [gx, gy] = m.g, B = m.B, at = (i, j) => m.at(gx + i, gy + j, 0);
    const edge = (i, j) => (B[1][at(i, j)] - B[1][at(i - 1, j)]) / hx - (B[0][at(i, j)] - B[0][at(i, j - 1)]) / hy;
    const jz = new Float32Array(nx * ny), az = new Float32Array((nx + 1) * (ny + 1));
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) jz[j * nx + i] = 0.25 * (edge(i, j) + edge(i + 1, j) + edge(i, j + 1) + edge(i + 1, j + 1));
    let row = 0;
    for (let i = 0; i <= nx; i++) {
        if (i) row -= B[1][at(i - 1, 0)] * hx;
        let a = row;
        az[i] = a;
        for (let j = 1; j <= ny; j++) { a += B[0][at(i, j - 1)] * hy; az[j * (nx + 1) + i] = a; }
    }
    return { jz, az };
};

const started = performance.now(), runs = [], frames = [], pictures = [];
const jobs = [...cfg.cells.map(cells => ({ cells, resistivity: cfg.resistivity })), ...(cfg.scan?.resistivity ?? []).map(resistivity => ({ cells: cfg.scan.cells, resistivity })),
    ...(cfg.thin ?? []).map(({ cells, ...resistivity }) => ({ cells, resistivity }))];
for (const { cells, resistivity } of jobs) {
    const m = gem({ cells, resistivity }), finest = cells === cfg.cells.at(-1) && resistivity === cfg.resistivity, series = [{ ...measure(m), time: 0 }];
    const keep = t => { if (finest && cfg.frames.some(f => Math.abs(f - t) < 1e-9)) { frames.push(t); pictures.push(picture(m)); } };
    keep(0);
    const device = await mhdDevice(m);
    let steps = 0, seconds = 0;
    for (let k = 1; k * cfg.every <= cfg.until + 1e-9; k++) {
        const time = k * cfg.every, run = await device.run(time);
        steps += run.steps;
        seconds += run.seconds;
        await device.pull();
        series.push({ ...measure(m), time });
        keep(time);
    }
    await device.close();
    runs.push({ cells, resistivity, h: m.h.slice(0, 2), steps, seconds, series });
    const thin = resistivity.thickness !== undefined, at = t => series.find(s => Math.abs(s.time - t) < 1e-9)?.[thin ? 'between' : 'flux'].toFixed(3) ?? '–';
    console.log(`${cells.join('×')}, ${thin ? `the resistivity of sheets thinner than ${resistivity.thickness}, strength ${resistivity.strength}` : `η = ${resistivity}`}: the reconnected flux ${[10, 20, 30, 40].map(t => `${at(t)} at t = ${t}`).join(', ')}; ${steps} steps in ${seconds.toFixed(0)} s on the GPU ` +
        `(${(seconds / steps / cells[0] / cells[1] * 1e9).toFixed(0)} ns a cell-step), the energy kept to ${(series.at(-1).energy / series[0].energy - 1).toExponential(1)}`);
}
const seconds = (performance.now() - started) / 1e3;
writeFileSync(join(dir, 'history.json'), JSON.stringify({ runs, frames, cells: cfg.cells.at(-1), seconds }));
writeFileSync(join(dir, 'frames.bin'), Buffer.concat(pictures.flatMap(p => [p.jz, p.az].map(a => Buffer.from(a.buffer)))));
writeReport(dir);
console.log(`${dir}: ${seconds.toFixed(0)} s`);
