import { appendFileSync, existsSync, mkdirSync, readFileSync, readdirSync, renameSync, rmSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { parseArgs } from 'node:util';
import { deflateSync } from 'node:zlib';
import { axisHeight, eruption, measure, middleLine } from './eruption.js';
import { goesClass } from './flare.js';
import { follower } from './lines3d.js';
import { mhdDevice } from './mhd-device.js';
import { restore } from './state.js';

// Stage 5g: the eruption of a flux rope in 3D (eruption.js) on the GPU, `npm run eruption [-- config.json]`. The plasma at the
// top of the rope is followed every `sample` seconds; every `every` seconds up to `until` come the measures of eruption.js, the
// lines of the field from the same places of the photosphere, which holds them, and the density and the temperature of the whole
// box in a byte each; every `trace` outputs, where the lines that leave the positive field on a grid of the photosphere now end,
// for a line whose other end has moved, or which has opened, must have reconnected; every `save` outputs the whole state, so that
// `npm run eruption -- --resume runs/<dir> [--until s]` carries a run on. Writes runs/<start>-eruption/: config.json, grid.json,
// history.json, track.csv, frames/<tenths of seconds since the start>.bin, ends/<the same>.bin, state.bin, then the page and the
// video (eruption-report.js). A run whose state goes non-finite or whose time stops ends with where in failure.json, failure.bin

const { values: options, positionals } = parseArgs({ allowPositionals: true, options: { resume: { type: 'string' }, until: { type: 'string' }, every: { type: 'string' } } });
const resume = options.resume, config = JSON.parse(readFileSync(resume ? join(resume, 'config.json') : positionals[0] ?? 'config.json', 'utf8')), cfg = config.eruption;
const until = +(options.until ?? cfg.until), every = +(options.every ?? cfg.every);
const stamp = new Date(Date.now() - new Date().getTimezoneOffset() * 60000).toISOString().slice(0, 19).replace('T', '_').replaceAll(':', '-');
const dir = resume ?? join('runs', `${stamp}-eruption`);
if (!resume) { mkdirSync(join(dir, 'frames'), { recursive: true }); mkdirSync(join(dir, 'ends')); writeFileSync(join(dir, 'config.json'), JSON.stringify(config, null, 4)); }

const e = eruption(cfg, { relax: !resume }), { m, u, side, rope, rows } = e, [nx, ny, nz] = m.n, [gx, gy, gz] = m.g, Mm = u.length / 1e8, arrays = [m.rho, ...m.mom, m.en, ...m.B];
const middles = [0, 1, 2].map(d => Array.from(m.middle[d].subarray(m.g[d], m.g[d] + m.n[d]), x => +((d < 2 ? x - side : x) * Mm).toFixed(4)));
console.log(`The eruption of a flux rope: ${m.n.join(' × ')} cells of ${middles.map((_, d) => (m.h[d] * Mm).toFixed(2)).join(', ')} Mm at the least, ${(nx * ny * nz / 1e6).toFixed(2)} million`);

// the grid of the photosphere from which the lines' other ends are looked for: `points` × `points` of them, `reach` times the
// spots' distance on either side of the middle
const net = { points: cfg.net?.points ?? 96, reach: (cfg.net?.reach ?? 2) * rope.L }, spot = q => net.reach * (2 * (q + 0.5) / net.points - 1);
const normalField = () => { const f = follower(m); return Array.from({ length: net.points ** 2 }, (_, q) => +(f.field(side + spot(q % net.points), side + spot(Math.floor(q / net.points)), 1e-4 * m.h[2])[2] * u.field).toPrecision(4)); }; // G

let history = [], time = -(cfg.calm?.seconds ?? 0), track = { height: axisHeight(e), last: null };
if (resume) {
    history = JSON.parse(readFileSync(join(dir, 'history.json'), 'utf8'));
    const saved = JSON.parse(readFileSync(join(dir, 'state.json'), 'utf8'));
    time = saved.time;
    track = saved.track;
    history = history.filter(row => row.time <= time + 1e-6);
    restore(m, join(dir, 'state.bin'));
    // what an earlier run wrote past the snapshot goes, and what it left of its failure
    writeFileSync(join(dir, 'history.json'), JSON.stringify(history));
    const rows = readFileSync(join(dir, 'track.csv'), 'utf8').trim().split('\n');
    writeFileSync(join(dir, 'track.csv'), rows.filter((row, q) => q === 0 || parseFloat(row) <= time + 1e-6).join('\n') + '\n');
    for (const part of ['frames', 'ends']) for (const file of readdirSync(join(dir, part))) if (parseInt(file, 10) > Math.round((time + (cfg.calm?.seconds ?? 0)) * 10)) rmSync(join(dir, part, file)); // (named by tenths of seconds from the start of the settling)
    for (const file of ['failure.json', 'failure.bin']) rmSync(join(dir, file), { force: true });
} else {
    writeFileSync(join(dir, 'grid.json'), JSON.stringify({ cells: m.n, middles, widths: [0, 1, 2].map(d => Array.from(m.wide[d].subarray(m.g[d], m.g[d] + m.n[d]), w => +(w * Mm).toFixed(5))), side: side * Mm, rope: { apex: cfg.rope.apex, R: rope.R * Mm, a: rope.a * Mm, d: rope.d * Mm, L: rope.L * Mm }, rows, net: { points: net.points, reach: net.reach * Mm, Bz: normalField() } }));
    writeFileSync(join(dir, 'track.csv'), 'seconds,height (Mm),speed (km/s)\n');
}

// the places of the photosphere that the drawn lines start from: rings about the foot of the rope's axis and a row on either side
// of the inversion line, under the arcade that holds the rope
const foot = Math.sqrt(rope.R ** 2 - rope.d ** 2), starts = [];
for (const [ring, count] of [[0.08, 5], [0.4, 9], [0.75, 13]]) for (let q = 0; q < count; q++) { const a = 2 * Math.PI * (q + ring) / count; starts.push({ kind: ring === 0.08 ? 'core' : ring === 0.4 ? 'inner' : 'outer', at: [ring * rope.a * Math.cos(a), -foot + ring * rope.a * Math.sin(a)] }); }
for (let q = 0; q < 11; q++) for (const share of [0.35, 0.7, 1.05]) starts.push({ kind: 'arcade', at: [share * rope.L, (q - 5) * 0.28 * rope.R] });
const linesNow = () => { // [kind, x, y, z, … (Mm)], each line whole, thinned to a point every half cell or so of its drawing
    const f = follower(m, { step: 0.5 }), eps = 1e-4 * m.h[2];
    return starts.map(({ kind, at: [x, y] }) => {
        const from = [side + x, side + y, eps], way = f.field(...from)[2] > 0 ? 1 : -1, line = f.trace(from, way), out = [];
        for (let q = 0; q < line.points.length; q += 3) if (q === 0 || q + 3 >= line.points.length || q % 6 === 0) out.push(line.points[q] - side, line.points[q + 1] - side, line.points[q + 2]);
        return { kind, left: line.left, points: Float32Array.from(out, v => v * Mm) };
    });
};
// where the lines from a grid of the photosphere's positive field end: for each point [x, y, side it leaves by (0 none, 1 the
// bottom, 2 a side, 3 the top)] (Mm), NaN where the field is not positive
const endsNow = () => {
    const f = follower(m, { step: 0.7 }), out = new Float32Array(3 * net.points ** 2).fill(NaN), eps = 1e-4 * m.h[2];
    for (let j = 0; j < net.points; j++) for (let i = 0; i < net.points; i++) {
        const from = [side + spot(i), side + spot(j), eps];
        if (!(f.field(...from)[2] > 0)) continue;
        const { end, left } = f.trace(from, 1, 3000);
        out.set([(end[0] - side) * Mm, (end[1] - side) * Mm, left === 'bottom' ? 1 : left === 'side' ? 2 : left === 'top' ? 3 : 0], 3 * (j * net.points + i));
    }
    return out;
};
// a frame: a header (JSON: the time, the ranges of the bytes, the lines' kinds and lengths), then deflated the bytes of log n and
// log T and the points of the lines
const ranges = { n: [6.5, 14], T: [3.8, 8] }, name = seconds => String(Math.round((seconds + (cfg.calm?.seconds ?? 0)) * 10)).padStart(6, '0'); // (tenths of seconds from the start of the settling)
const frame = seconds => {
    const cube = Buffer.alloc(2 * nx * ny * nz), code = (v, [lo, hi]) => Math.max(0, Math.min(255, Math.round(255 * (Math.log10(v) - lo) / (hi - lo))));
    for (let k = 0, q = 0; k < nz; k++) for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++, q++) { const c = m.at(gx + i, gy + j, gz + k); cube[q] = code(m.rho[c] * u.n0, ranges.n); cube[nx * ny * nz + q] = code(m.pr[c] / m.rho[c] * u.temperature, ranges.T); }
    const lines = linesNow(), header = Buffer.from(JSON.stringify({ time: seconds, ranges, cells: m.n, lines: lines.map(l => [l.kind, l.left, l.points.length]) })), size = Buffer.alloc(4);
    size.writeUInt32LE(header.length);
    writeFileSync(join(dir, 'frames', `${name(seconds)}.bin`), Buffer.concat([size, header, deflateSync(Buffer.concat([cube, ...lines.map(l => Buffer.from(l.points.buffer))]), { level: 5 })]));
};

const device = await mhdDevice(m, { start: time / u.time }), line = middleLine(e);
console.log(`  on ${device.adapter}`);
const store = row => { history.push(row); writeFileSync(join(dir, 'history.json'), JSON.stringify(history)); };
const look = (seconds, work) => {
    const row = { ...measure(e, cfg, seconds), axis: (axisHeight(e) ?? 0) * Mm, height: track.height * Mm, speed: (track.last ? line.at(track.last, track.height) : 0) * u.velocity / 1e5, ...work };
    store(row);
    frame(seconds);
    if ((history.length - 1) % (cfg.trace ?? 4) === 0) writeFileSync(join(dir, 'ends', `${name(seconds)}.bin`), Buffer.from(endsNow().buffer));
    console.log(`  ${seconds.toFixed(0)} s: the top at ${row.height.toFixed(1)} Mm, ${row.speed.toFixed(0)} km/s; free energy ${row.free.toExponential(3)}, motion ${row.kinetic.toExponential(2)} erg; the hottest ${(row.Tmax / 1e6).toFixed(1)} MK at ${row.hottest}; ${goesClass(row.long / (4 * Math.PI * 1.496e13 ** 2) / 1e3)}` + (work ? `; ${work.steps} steps in ${work.seconds.toFixed(0)} s, ${work.stages.toFixed(0)} stages` : ''));
};
if (!resume) look(time);
const whole = file => writeFileSync(join(dir, file), Buffer.concat(arrays.map(a => Buffer.from(Float32Array.from(a).buffer))));
const started = performance.now(), sample = cfg.sample ?? 1;
let mended = 0; // (how many times cells needed the first order, stage by stage, since this start)
try {
    for (let next = time + every; next <= until + 1e-6; next += every) {
        const work = { steps: 0, seconds: 0, stages: 0, mended: 0 }, pieces = Math.max(1, Math.round(every / sample)), dt = every / pieces / u.time;
        for (let q = 1; q <= pieces; q++) {
            const run = await device.run((next - every + q * every / pieces) / u.time), now = line.profile(await device.sample(line.cells));
            work.steps += run.steps; work.seconds += run.seconds; work.stages += run.stages * run.steps; work.mended += run.mended - mended; mended = run.mended;
            const v0 = track.last ? line.at(track.last, track.height) : 0, v1 = line.at(now, track.height + dt * v0);
            track = { height: track.height + dt * (v0 + v1) / 2, last: now };
            appendFileSync(join(dir, 'track.csv'), `${(next - every + q * every / pieces).toFixed(2)},${(track.height * Mm).toFixed(4)},${(v1 * u.velocity / 1e5).toFixed(3)}\n`);
        }
        work.stages /= work.steps;
        await device.pull();
        look(next, work);
        if ((history.length - 1) % cfg.save === 0 || next + every > until + 1e-6) {
            // (the snapshot before is kept)
            for (const file of ['state.bin', 'state.json']) if (existsSync(join(dir, file))) renameSync(join(dir, file), join(dir, file.replace('state', 'state-previous')));
            whole('state.bin');
            writeFileSync(join(dir, 'state.json'), JSON.stringify({ time: next, cells: m.n, ghosts: m.g, track: { height: track.height, last: Array.from(track.last) } }));
        }
    }
} catch (error) {
    console.log(`  ${error.message}`);
    const broken = await device.pull({ wreck: true });
    // where cells hold no matter or no numbers, or else the cells that hold the step down the most, and the state itself for a closer look
    const first = broken.first.map(([i, j, k]) => [middles[0][i], middles[1][j], middles[2][k]]), quickest = [];
    for (let k = 0; k < nz; k++) for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
        const c = m.at(gx + i, gy + j, gz + k), at = [middles[0][i], middles[1][j], middles[2][k]];
        if (arrays.some(a => !Number.isFinite(a[c]))) continue;
        const b2 = m.cb[0][c] ** 2 + m.cb[1][c] ** 2 + m.cb[2][c] ** 2, wave = Math.sqrt((m.eos.gamma * m.pr[c] + b2) / m.rho[c]), rate = Math.max(...[0, 1, 2].map(d => (Math.abs(m.vel[d][c]) + wave) / m.wide[d][m.g[d] + [i, j, k][d]]));
        if (quickest.length < 8 || rate > quickest.at(-1).rate) { quickest.push({ rate, at, n: m.rho[c] * u.n0, T: m.pr[c] / m.rho[c] * u.temperature, v: [0, 1, 2].map(d => m.vel[d][c] * u.velocity / 1e5), B: Math.sqrt(b2) * u.field }); quickest.sort((a, b) => b.rate - a.rate); quickest.length = Math.min(quickest.length, 8); }
    }
    writeFileSync(join(dir, 'failure.json'), JSON.stringify({ message: error.message, time: device.time * u.time, cells: broken.count, box: broken.box, first, quickest }, null, 1));
    whole('failure.bin');
    process.exitCode = 1;
}
await device.close();
console.log(`  ${((performance.now() - started) / 60e3).toFixed(1)} min in all; ${dir}`);
if (existsSync(join(dir, 'history.json')) && !process.exitCode) { const { writeReport } = await import('./eruption-report.js').catch(() => ({})); if (writeReport) await writeReport(dir); }
