import { parentPort, workerData } from 'node:worker_threads';
import { hydrostatic, thread } from './thread.js';

// A worker of stage 4: runs each tube it is handed (threads.js, thread.js) and posts what the plasma did. A tube heated by the law
// starts from the state it would stand in if it could; one with a heating of its own from a 1 MK corona, `pressure` in the middle, over
// its chromospheres, under the background heating, and the heating of the feet comes on over `ramp` seconds; either in hydrostatic
// balance. Every `every` minutes a sample: the hottest temperature, the hot coronal mass, each condensation (a run of cells
// under `cool` in the corona touching neither chromosphere: its middle, length, mass, coolest temperature and mean velocity), and
// T and n at `points` places along the corona for the time–distance pictures. Masses are ∫ρA ds over A = 1 at the first foot.

const { settings: { chromosphere, courant, cool, ramp, hours, every, points, pressure } } = workerData;

const run = ({ ds, s, L, area, gravity, heating: target, start }, report) => {
    const n = s.length, background = Math.min(...target), heating = start ? target : Float64Array.from(target, () => background);
    const t = thread({ ds, area, gravity, heating }, { chromosphere, courant });
    const temperature = start ? start.T : Float64Array.from(s, x => x < 0 || x > L ? chromosphere : chromosphere + (1e6 - chromosphere) * Math.sin(Math.PI * x / L) ** 0.3);
    let middle = 0;
    for (let i = 0; i < n; i++) if (Math.abs(s[i] - L / 2) < Math.abs(s[middle] - L / 2)) middle = i;
    t.set(hydrostatic({ ds, gravity }, temperature, start ? start.pressure : pressure, middle), temperature);
    const volume = Float64Array.from({ length: n }, (_, i) => ds * (area[i] + area[i + 1]) / 2);
    const where = Int32Array.from({ length: points }, (_, q) => { // cells sampled for the pictures, evenly over the corona
        const x = (q + 0.5) / points * L;
        return Math.min(n - 1, Math.max(0, Math.round((x - s[0]) / ds)));
    });
    const samples = [], pictures = new Float32Array(Math.round(hours * 60 / every) * points * 2);
    let time = 0, steps = 0;
    for (let k = 1; k <= Math.round(hours * 60 / every); k++) {
        while (time < k * every * 60) {
            if (!start) { const f = Math.min(time / ramp, 1); for (let i = 0; i < n; i++) heating[i] = background + f * (target[i] - background); }
            time += t.step(k * every * 60 - time);
            steps++;
        }
        t.primitives();
        let hot = 0, peak = 0;
        const condensations = [];
        for (let i = 0; i < n; i++) {
            peak = Math.max(peak, t.T[i]);
            if (s[i] >= 0 && s[i] <= L && t.T[i] >= cool) hot += t.rho[i] * volume[i];
        }
        for (let i = 0; i < n;) {
            if (t.T[i] >= cool) { i++; continue; }
            let j = i, mass = 0, coolest = Infinity, momentum = 0;
            for (; j < n && t.T[j] < cool; j++) { mass += t.rho[j] * volume[j]; coolest = Math.min(coolest, t.T[j]); momentum += t.mom[j] * volume[j]; }
            if (i > 0 && j < n) condensations.push([+((s[i] + s[j - 1]) / 2e8).toFixed(3), +((j - i) * ds / 1e8).toFixed(3), +mass.toPrecision(4), Math.round(coolest), +(momentum / mass / 1e5).toFixed(2)]);
            i = j;
        }
        samples.push({ t: +(time / 3600).toFixed(4), peak: Math.round(peak), hot: +hot.toPrecision(4), condensations });
        const at = (k - 1) * points * 2;
        for (let q = 0; q < points; q++) { pictures[at + q] = Math.log10(t.T[where[q]]); pictures[at + points + q] = Math.log10(t.rho[where[q]] / 1.67262192e-24); }
        if (k % Math.round(60 / every) === 0) report(time / 3600);
    }
    t.primitives();
    return { samples, steps, pictures, final: { T: Float32Array.from(t.T), n: Float32Array.from(t.rho, r => r / 1.67262192e-24), v: Float32Array.from(t.velocity) } };
};

parentPort.on('message', ({ index, tube }) => {
    const started = performance.now(), result = run(tube, hour => parentPort.postMessage({ index, hour }));
    result.seconds = (performance.now() - started) / 1e3;
    parentPort.postMessage({ index, result }, [result.pictures.buffer, result.final.T.buffer, result.final.n.buffer, result.final.v.buffer]);
});
