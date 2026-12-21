import { isMainThread, parentPort, Worker, workerData } from 'node:worker_threads';
import { parseArgs } from 'node:util';
import { box } from './mhd.js';

// The cost of a cell-step of 3D MHD on this machine: `npm run bench [-- --size 64 --steps 6 --float32 --threads 1]`. With several
// threads every one runs a box of its own, as a domain split without its exchanges would: the sum shows what the memory and the
// clock of the busy chip allow
const run = ({ size, steps, float32 }) => {
    const b = box(size, float32 ? Float32Array : Float64Array), m0 = b.mass();
    b.step(); b.step(); // the compiler warms up
    const cpu = process.cpuUsage(), t0 = performance.now();
    for (let s = 0; s < steps; s++) b.step();
    const wall = (performance.now() - t0) / 1e3, user = process.cpuUsage(cpu).user / 1e6, cells = steps * b.cells;
    return { wall: wall / cells * 1e9, cpu: user / cells * 1e9, drift: (b.mass() - m0) / m0, megabytes: b.bytes / 2 ** 20 };
};

if (isMainThread) {
    const { values } = parseArgs({
        options: { size: { type: 'string', default: '64' }, steps: { type: 'string', default: '6' }, float32: { type: 'boolean', default: false }, threads: { type: 'string', default: '1' } }
    });
    const options = { size: Number(values.size), steps: Number(values.steps), float32: values.float32 }, threads = Number(values.threads);
    const results = threads === 1 ? [run(options)] : await Promise.all(Array.from({ length: threads }, () => new Promise((resolve, reject) => {
        const worker = new Worker(new URL(import.meta.url), { workerData: options });
        worker.once('message', resolve);
        worker.once('error', reject);
    })));
    const wall = results.reduce((sum, r) => sum + r.wall, 0) / threads;
    console.log(`${options.size}³ ${options.float32 ? 'float32' : 'float64'}, ${threads} thread${threads > 1 ? 's' : ''}, ${Math.round(results[0].megabytes)} MB each: ` +
        `${Math.round(wall)} ns per cell-step on a thread (cpu ${Math.round(results.reduce((sum, r) => sum + r.cpu, 0) / threads)}), ` +
        `${(threads / wall * 1e3).toFixed(2)} million cell-steps/s in all; mass drift ${results[0].drift.toExponential(1)}`);
} else parentPort.postMessage(run(workerData));
