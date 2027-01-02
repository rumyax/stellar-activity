import { existsSync, mkdirSync, readFileSync, renameSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { globe, measure, onShell, ringed } from './globe.js';
import { pictures, writeReport } from './globe-report.js';
import { heating } from './heating.js';
import { mhdDevice } from './mhd-device.js';
import { photosphere } from './photosphere.js';
import { quickest } from './state.js';
import { setup } from './setup.js';

// Stage 6, the corona of the whole star and its wind (globe.js) on the GPU: `npm run globe [-- other.json | --resume runs/<start>-globe]`. Runs the
// photosphere of stage 1 again up to the day `globe.day` (the same config and seed give the same Sun). On its map stands the star, the same all
// around its axis, for `hours`: under the law of heating, and under each of `globe.rivals` in its place. And if `cells.longitude` is over 1 the
// star under the law goes on from there in all three dimensions, for `round` hours more. Every `every` hours it is measured and its state
// saved, from which a run that was stopped goes on. Writes runs/<start>-globe/: config.json, history.json, state-<run>.f32 (float32: ρ, ρv, the energy and B
// beside the field split off, over all the cells of the core) and report.html. With `--rings` the field of `globe.rings` lies on the map around the
// axis, in place of as much of the network in the law (globe.js, `ringed`), and the star stays the same all around

const args = process.argv.slice(2).filter(a => a !== '--rings'), resumed = args[0] === '--resume' ? args[1] : null, { config, cfg } = setup(resumed ? join(resumed, 'config.json') : args[0] ?? 'config.json', 'globe');
if (process.argv.includes('--rings')) { if (resumed) throw new Error('a run goes on as it was begun, with rings or without'); cfg.ringed = true; cfg.cells.longitude = 1; }
const stamp = new Date(Date.now() - new Date().getTimezoneOffset() * 60000).toISOString().slice(0, 19).replace('T', '_').replaceAll(':', '-'), dir = resumed ?? join('runs', `${stamp}-globe`), file = name => join(dir, name);
mkdirSync(dir, { recursive: true });
const put = (name, data) => { writeFileSync(`${file(name)}.part`, data); renameSync(`${file(name)}.part`, file(name)); }; // (every file takes the place of the last one whole)
if (!resumed) put('config.json', JSON.stringify(config, null, 4));
const sun = photosphere(config), { star, sphere } = sun;
for (let t = 0; t < cfg.day; t += config.surface.step) sun.step(t);

const runs = resumed && existsSync(file('history.json')) ? JSON.parse(readFileSync(file('history.json'), 'utf8')).runs : [];
const flat = onShell(sun.field, sphere, [0, cfg.cells.colatitude, 1]), through = map => map.reduce((sum, b, j, { length }) => sum + Math.abs(b) * 2 * Math.PI * star.R ** 2 * (Math.cos(Math.PI * j / length) - Math.cos(Math.PI * (j + 1) / length)), 0); // the flux of a map that is the same around the axis
const note = () => put('history.json', JSON.stringify({ unsigned: sun.model.flux().unsigned, even: through(flat), laid: cfg.ringed ? through(ringed(flat, cfg.rings)) : undefined, runs }));
// (behind the arrays of a state stands the hour that it belongs to)
const arrays = m => [m.rho, ...m.mom, m.en, ...m.B], save = (m, n, t) => put(`state-${n + 1}.f32`, Buffer.concat([...arrays(m), [t]].map(a => Buffer.from(Float32Array.from(a).buffer))));
const load = (m, n) => { const all = readFileSync(file(`state-${n + 1}.f32`)), a = new Float32Array(all.buffer.slice(all.byteOffset, all.byteOffset + all.byteLength)); if (a.length !== 8 * m.size + 1) throw new Error(`state-${n + 1}.f32 is not of this star`); arrays(m).forEach((x, q) => x.set(a.subarray(q * m.size, (q + 1) * m.size))); m.fill(); m.primitives(); return a[8 * m.size]; };
const laws = [{ name: 'the law', ...config.heating }, ...(cfg.rivals ?? []).map(rival => ({ ...config.heating, ...rival }))].map(({ name, ...numbers }) => ({ name, own: { ...numbers, network: numbers.network - (cfg.ringed ? cfg.rings.field : 0), outward: cfg.heating.outward, open: cfg.heating.open } })), onRows = (rows, columns) => { const map = onShell(sun.field, sphere, [0, rows, columns]); return cfg.ringed ? ringed(map, cfg.rings) : map; };
let settled = null; // the star under the law as it has come to rest around its axis
for (const [n, { name, own, longitude, began, until }] of [...laws.map(law => ({ ...law, longitude: 1, began: 0, until: cfg.hours })), ...(cfg.cells.longitude > 1 ? [{ ...laws[0], longitude: cfg.cells.longitude, began: cfg.hours, until: cfg.round }] : [])].entries()) {
    const cells = { ...cfg.cells, longitude }, { m, u, potential } = globe({ ...cfg, cells }, star, heating(own), onRows(cells.colatitude, longitude), { from: longitude > 1 ? settled : null }), hour = 3600 / u.time;
    const run = runs[n] ??= { name, longitude, cells: m.n, law: own, potential, began, records: [], steps: 0, seconds: 0, mended: 0 }, done = existsSync(file(`state-${n + 1}.f32`)) ? load(m, n) - began : 0;
    run.records = run.records.filter(r => r.t < began + done + 1e-9);
    if (done < until - 1e-9 || run.records.at(-1)?.t !== began + done) {
        const device = await mhdDevice(m, { start: 0 }), before = run.mended, known = run.records.length ? run.records.at(-1).t - began : 0; // (a run stopped between its state and its history is measured once more where it stood, after a few milliseconds of the star, for which its lines are followed)
        for (let t = known + cfg.every; t <= until + 1e-9; t += cfg.every) {
            let did;
            try { did = await device.run(Math.max(t - done, 1e-6) * hour); } catch (error) { // what holds the step down the most, and where
                await device.pull({ wreck: true }); console.error(`\n${name}, ${longitude} in longitude: ${error.message} before ${began + t} h`, JSON.stringify(quickest(m, u, 4))); await device.close(); process.exit(1);
            }
            await device.pull(); run.steps += did.steps; run.seconds += did.seconds; run.mended = before + did.mended;
            const now = measure(m, u, star, await device.heating()); run.records.push({ t: began + t, ...now }); save(m, n, began + t); note();
            process.stdout.write(`\r${name}, ${longitude > 1 ? 'in 3D' : 'round its axis'}: ${began + t} h, ${(now.mass / 1e12).toFixed(2)}e12 g/s, ${(now.flux.at(-1) / 1e22).toFixed(2)}e22 Mx open, ${run.seconds.toFixed(0)} s   `);
        }
        await device.close(); console.log(); run.pictures = null;
    }
    if (!run.pictures) { run.pictures = pictures(m, u, star); note(); }
    if (n === 0) settled = m;
}
writeReport(dir);
console.log(`→ ${dir}`);
