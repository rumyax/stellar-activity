import { parentPort, workerData } from 'node:worker_threads';
import { lift, pieces, pour } from './supply.js';
import { hydrostatic, thread } from './thread.js';

// A worker of stage 4: runs each tube it is handed (threads.js, thread.js) and posts what the plasma did. A tube heated by the law
// starts from the state it would stand in if it could; one with a heating of its own from a 1 MK corona, `pressure` in the middle, over
// its chromospheres, under the background heating, and the heating of the feet comes on over `ramp` seconds; either in hydrostatic
// balance. What cool gas it gets (supply.js) lies in its dip from the start or comes up a foot. Every `every` minutes a sample: the
// hottest temperature, the hot coronal mass, each condensation (a run of cells under `cool` in the corona touching neither chromosphere:
// its middle, length, mass, coolest temperature, mean velocity, what share of it has never been hot, and its mass with its edges up to
// TRAC's cutoff), and T and n at `points` places along the corona for the time–distance pictures. Masses are ∫ρA ds over A = 1 at the
// first foot.

const { settings: { chromosphere, courant, cool, ramp, hours, every, points, pressure } } = workerData;

const run = ({ ds, s, L, area, gravity, heating: target, start, supply }, report) => {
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
    let time = 0, steps = 0, brought = supply?.column ?? 0;
    if (supply?.column) lift(t, ds, supply.at, supply.column, chromosphere);
    const last = supply?.side, up = [...s.keys()].filter(i => s[i] >= 0 && s[i] <= L), over = last ? up.reverse() : up, foot = supply?.events && { into: over.filter((i, q) => !q || (last ? L - s[i] : s[i]) < 1e8), way: last ? -1 : 1, area: area[last ? n : 0], T: chromosphere }; // (into the lowest megameter over it, one cell at least)
    for (let k = 1; k <= Math.round(hours * 60 / every); k++) {
        while (time < k * every * 60) {
            if (!start) { const f = Math.min(time / ramp, 1); for (let i = 0; i < n; i++) heating[i] = background + f * (target[i] - background); }
            const before = time;
            time += t.step(k * every * 60 - time);
            if (foot) brought += pour(t, supply, before, time, foot);
            steps++;
        }
        t.primitives();
        let hot = 0, peak = 0;
        const condensations = [];
        for (let i = 0; i < n; i++) {
            peak = Math.max(peak, t.T[i]);
            if (s[i] >= 0 && s[i] <= L && t.T[i] >= cool) hot += t.rho[i] * volume[i];
        }
        for (const { from, to, first, last } of pieces(t.T, cool, t.cutoff)) {
            let mass = 0, coolest = Infinity, momentum = 0, never = 0, whole = 0;
            for (let i = from; i < to; i++) { mass += t.rho[i] * volume[i]; coolest = Math.min(coolest, t.T[i]); momentum += t.mom[i] * volume[i]; never += t.rho[i] * t.cold[i] * volume[i]; }
            for (let i = first; i < last; i++) whole += t.rho[i] * volume[i];
            condensations.push([+((s[from] + s[to - 1]) / 2e8).toFixed(3), +((to - from) * ds / 1e8).toFixed(3), +mass.toPrecision(4), Math.round(coolest), +(momentum / mass / 1e5).toFixed(2), +(never / mass).toFixed(3), +whole.toPrecision(4)]);
        }
        samples.push({ t: +(time / 3600).toFixed(4), peak: Math.round(peak), hot: +hot.toPrecision(4), condensations });
        const at = (k - 1) * points * 2;
        for (let q = 0; q < points; q++) { pictures[at + q] = Math.log10(t.T[where[q]]); pictures[at + points + q] = Math.log10(t.rho[where[q]] / 1.67262192e-24); }
        if (k % Math.round(60 / every) === 0) report(time / 3600);
    }
    t.primitives();
    return { samples, steps, brought, pictures, final: { T: Float32Array.from(t.T), n: Float32Array.from(t.rho, r => r / 1.67262192e-24), v: Float32Array.from(t.velocity) } };
};

parentPort.on('message', ({ index, tube }) => {
    const started = performance.now(), result = run(tube, hour => parentPort.postMessage({ index, hour }));
    result.seconds = (performance.now() - started) / 1e3;
    parentPort.postMessage({ index, result }, [result.pictures.buffer, result.final.T.buffer, result.final.n.buffer, result.final.v.buffer]);
});
