import { mkdirSync, readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { Worker } from 'node:worker_threads';
import { writeReport } from './prominence-report.js';
import { random } from './random.js';
import { pickLines, readFriction, tube } from './threads.js';

// Stage 4: the plasma along field lines through the dips of the filaments of a stage-3 corona (`prominence.from`, else the newest
// friction run), each line a 1D run of thread.js in a pool of worker threads. `npm run prominence [-- config.json]`. Writes
// runs/<start>-prominence/: config.json, history.json (the lines and their samples), pictures.bin (T and n along each line in
// time, float32 log10), final.bin (the points of each line in space, then T, n and v along it at the end), report.html, prominence.mp4

const file = process.argv[2] ?? 'config.json', config = JSON.parse(readFileSync(file, 'utf8')), cfg = config.prominence;
const from = cfg.from ?? join('runs', readdirSync('runs').filter(d => d.endsWith('-friction')).sort().at(-1));
const stamp = new Date(Date.now() - new Date().getTimezoneOffset() * 60000).toISOString().slice(0, 19).replace('T', '_').replaceAll(':', '-');
const dir = join('runs', `${stamp}-prominence`);
mkdirSync(dir, { recursive: true });
writeFileSync(join(dir, 'config.json'), JSON.stringify({ ...config, prominence: { ...cfg, from } }, null, 4));

const started = performance.now();
const corona = readFriction(from), rng = random(cfg.seed), fcfg = corona.config.friction;
const { lines, filaments, dips } = pickLines(corona, { dips: fcfg.dips, smallest: fcfg.dips.smallest },
    { count: cfg.lines, perFilament: cfg.perFilament, shortest: cfg.shortest, longest: cfg.longest }, rng);
const { heating: h, chromosphere } = cfg;
const tubes = lines.map(line => {
    const swap = rng.uniform() < 0.5;
    return { swap, ...tube(line, { ds: cfg.cell * 1e5, depth: chromosphere.depth * 1e8, heating: { background: h.background, foot: h.foot, share: h.share, scale: h.scale * 1e8 } }, swap) };
});
const cells = tubes.reduce((sum, t) => sum + t.s.length, 0);
console.log(`the corona of ${from} on day ${corona.day}: ${dips} dips in ${filaments} filaments; ${tubes.length} lines through them, ` +
    `${(lines.reduce((sum, l) => sum + l.length, 0) / lines.length).toFixed(0)} Mm long on average, ${cells} cells (${((performance.now() - started) / 1e3).toFixed(0)} s)`);

const settings = { chromosphere: chromosphere.temperature, courant: cfg.courant, cool: cfg.cool, ramp: cfg.ramp, hours: cfg.hours, every: cfg.every, points: cfg.points, pressure: cfg.pressure };
const results = new Array(tubes.length), hours = new Float64Array(tubes.length);
let next = 0, done = 0, lastPrint = 0;
await new Promise((resolve, reject) => {
    const workers = Array.from({ length: Math.min(cfg.workers, tubes.length) }, () => new Worker(new URL('./prominence-worker.js', import.meta.url), { workerData: { settings } }));
    const give = worker => {
        if (next >= tubes.length) { worker.terminate(); return; }
        const index = next++, { ds, s, L, area, gravity, heating } = tubes[index];
        worker.postMessage({ index, tube: { ds, s, L, area, gravity, heating } });
    };
    for (const worker of workers) {
        worker.on('error', reject);
        worker.on('message', ({ index, hour, result }) => {
            if (hour !== undefined) hours[index] = hour;
            if (result) { results[index] = result; hours[index] = cfg.hours; done++; give(worker); }
            const now = performance.now();
            if (now - lastPrint > 5000 || done === tubes.length) {
                lastPrint = now;
                const share = hours.reduce((a, b) => a + b, 0) / (cfg.hours * tubes.length);
                process.stdout.write(`\r${done} of ${tubes.length} lines done, ${(100 * share).toFixed(1)}% of the work, ${((now - started) / 1e3).toFixed(0)} s   `);
            }
            if (done === tubes.length) resolve();
        });
        give(worker);
    }
});
const seconds = (performance.now() - started) / 1e3;
console.log(`\n${tubes.length} lines for ${cfg.hours} h in ${seconds.toFixed(0)} s → ${dir}`);

// the lines and their samples; the pictures and the final state as float32 in the order of the lines
const history = {
    from, day: corona.day, filaments, dips, seconds,
    lines: lines.map((line, n) => ({
        filament: line.filament, latitude: line.latitude, longitude: line.longitude, volume: line.volume, chirality: line.chirality, length: line.length, dip: line.dip,
        feet: [line.points[0][3], line.points.at(-1)[3]], top: Math.max(...line.points.map(p => Math.hypot(p[0], p[1], p[2]) - 1)) * 696.34,
        swap: tubes[n].swap, cells: tubes[n].s.length, ds: tubes[n].ds, depth: tubes[n].depth, steps: results[n].steps, seconds: results[n].seconds, samples: results[n].samples,
    })),
};
writeFileSync(join(dir, 'history.json'), JSON.stringify(history));
const buffers = (pick) => Buffer.concat(results.map(r => { const a = pick(r); return Buffer.from(a.buffer, a.byteOffset, a.byteLength); }));
writeFileSync(join(dir, 'pictures.bin'), buffers(r => r.pictures));
writeFileSync(join(dir, 'final.bin'), Buffer.concat(results.map((r, n) => Buffer.concat([tubes[n].xyz, r.final.T, r.final.n, r.final.v].map(a => Buffer.from(a.buffer, a.byteOffset, a.byteLength))))));
await writeReport(dir, seconds);
