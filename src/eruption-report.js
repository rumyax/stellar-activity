import { existsSync, readFileSync, readdirSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { inflateSync } from 'node:zlib';
import { chart, escape, format, logTicks } from './charts.js';
import { encoder } from './encoder.js';
import { write } from './font.js';
import { goesClass, xrays, xraysContinuum } from './goes.js';
import { follower } from './lines3d.js';
import { described } from './heating.js';
import { figure, legend, page } from './page.js';
import { png } from './png.js';
import { camera, canvas3d, glow, ground, shrink, tubes } from './scene.js';

// The page and the video of an eruption (stage 5g): the lines of the rope and of the arcade over the magnetogram, the light of the
// plasma at 1.6 and 11 MK, cuts across the rope, the rise of the rope beside the soft X-rays, the energies, the flux that has
// reconnected and where on the photosphere it stands. `node src/eruption-report.js runs/<start>-eruption` draws them again

const AU = 1.496e13, Mm = 1e8, dataUri = buffer => `data:image/png;base64,${buffer.toString('base64')}`;
const ticks = (max, about = 5) => { const raw = max / about, e = 10 ** Math.floor(Math.log10(raw)), step = [1, 2, 5, 10].map(f => f * e).find(s => s >= raw); return Array.from({ length: Math.floor(max / step + 1e-9) + 1 }, (_, k) => +(k * step).toPrecision(6)); };
const mix = (stops, f) => { const x = Math.min(Math.max(f, 0), 1) * (stops.length - 1), k = Math.min(Math.floor(x), stops.length - 2), w = x - k; return stops[k].map((v, c) => v + (stops[k + 1][c] - v) * w); };
const gold = [[0, 0, 0], [48, 26, 6], [128, 78, 18], [206, 144, 54], [246, 212, 140], [255, 250, 232]], blue = [[0, 0, 0], [6, 40, 70], [20, 110, 170], [90, 190, 240], [200, 240, 255], [255, 255, 255]];
const hot = [[0, 0, 0], [60, 0, 0], [170, 20, 0], [240, 110, 0], [255, 200, 60], [255, 255, 255]], viridis = [[68, 1, 84], [59, 82, 139], [33, 145, 140], [94, 201, 98], [253, 231, 37]];
const colors = { core: [255, 110, 60], inner: [250, 190, 70], outer: [70, 190, 200], arcade: [150, 165, 190] };

export const load = dir => {
    const read = name => JSON.parse(readFileSync(join(dir, name), 'utf8')), names = kind => readdirSync(join(dir, kind)).filter(f => f.endsWith('.bin')).sort(), grid = read('grid.json'), [nx, ny, nz] = grid.cells;
    const frame = name => { // { time, log n, log T, lines }
        const buffer = readFileSync(join(dir, 'frames', name)), length = buffer.readUInt32LE(0), header = JSON.parse(buffer.subarray(4, 4 + length).toString()), body = inflateSync(buffer.subarray(4 + length)), count = nx * ny * nz;
        const decode = (from, [lo, hi]) => Float32Array.from(body.subarray(from, from + count), b => lo + b / 255 * (hi - lo));
        let at = 2 * count;
        const lines = header.lines.map(([kind, left, size]) => { const points = new Float32Array(body.buffer.slice(body.byteOffset + at, body.byteOffset + at + 4 * size)); at += 4 * size; return { kind, left, points }; });
        return { time: header.time, n: decode(0, header.ranges.n), T: decode(count, header.ranges.T), lines };
    };
    // the grid alone as lines3d.js takes it, lengths in Mm
    const space = follower({ g: [0, 0, 0], n: grid.cells, s: [1, nx, nx * ny], middle: grid.middles, wide: grid.widths, cb: null });
    const config = read('config.json'), cfg = config.eruption, whole = readFileSync(join(dir, 'track.csv'), 'utf8').trim().split('\n').slice(1).map(l => l.split(',').map(Number)), gone = whole.findIndex(t => t[1] > cfg.box.top - 5);
    return { config, cfg, history: read('history.json').map(s => ({ ...s, ...xrays(s) })), grid, space, track: gone < 0 ? whole : whole.slice(0, gone), // (the plasma followed, until it leaves the box)
        frames: names('frames'), frame, ends: names('ends').map(name => ({ time: +name.slice(0, 6) / 10 - (cfg.calm?.seconds ?? 0), data: () => { const b = readFileSync(join(dir, 'ends', name)); return new Float32Array(b.buffer.slice(b.byteOffset, b.byteOffset + b.byteLength)); } })) };
};

// the two views, from the same place, rising after the rope: the lines over the magnetogram, and the light of the plasma
export const views = ({ grid, space, cfg, history, frames, frame: open }, { width, height, fine = 2, rough = 1 }) => {
    const { apex, L, d, a } = grid.rope, far = 9.5 * apex, eye = [0.5 * far, -0.8 * far, 0.45 * far], target = [0, 0, 1.6 * apex], fov = 44;
    const net = grid.net, Bz = (x, y) => { const i = Math.floor((x / net.reach + 1) / 2 * net.points), j = Math.floor((y / net.reach + 1) / 2 * net.points); return i < 0 || j < 0 || i >= net.points || j >= net.points ? 0 : net.Bz[j * net.points + i]; };
    const top = Math.max(...net.Bz.map(Math.abs)), smooth = (x, y) => { const h = 2 * net.reach / net.points, u = (x / net.reach + 1) / 2 * net.points - 0.5, v = (y / net.reach + 1) / 2 * net.points - 0.5, wu = u - Math.floor(u), wv = v - Math.floor(v), at = (p, q) => Bz((p + 0.5) * h - net.reach, (q + 0.5) * h - net.reach), i = Math.floor(u), j = Math.floor(v); return (at(i, j) * (1 - wu) + at(i + 1, j) * wu) * (1 - wv) + (at(i, j + 1) * (1 - wu) + at(i + 1, j + 1) * wu) * wv; };
    const big = camera({ width: fine * width, height: fine * height, eye, target, fov }), small = camera({ width: width / rough, height: height / rough, eye, target, fov }), square = 0.98 * net.reach;
    let plane = null;
    const lines = frame => {
        if (!plane) { plane = canvas3d(big, [12, 14, 20]); ground(plane, [-square, square], [-square, square], (x, y) => { const g = 118 + 118 * Math.sign(smooth(x, y)) * Math.min(1, Math.abs(smooth(x, y)) / (0.6 * top)) ** 0.6; return [g * 0.95, g * 0.95, g]; }); }
        const view = { cam: big, image: plane.image.slice(), depth: plane.depth.slice() };
        tubes(view, frame.lines.map(l => ({ points: l.points, color: colors[l.kind] })), { radius: 0.014 * apex, near: 0.6 * far, far: 1.6 * far });
        return shrink(view, fine);
    };
    const responses = [T => Math.exp(-((T - 6.2) ** 2) / (2 * 0.15 ** 2)), T => Math.exp(-((T - 7.05) ** 2) / (2 * 0.17 ** 2))]; // around 1.6 and 11 MK
    const shine = (frame, cam, step) => glow(cam, responses.map(G => Float32Array.from(frame.n, (n, c) => 10 ** (2 * n - 18) * G(frame.T[c]))), space, step).map(a => a.map(v => Math.log10(v + 1e-9)));
    let most = null; // the scales reach up to the light of the flare at its brightest in X-rays, so that it does not drown in white
    const light = frame => {
        most ??= shine(open(frames[Math.min(frames.length - 1, history.indexOf(history.reduce((a, b) => b.long > a.long ? b : a)))]), camera({ width: 120, height: 100, eye, target, fov }), 1.2).map((a, q) => Math.max(3 + 0.5 * q, a.sort()[Math.floor(0.995 * a.length)]));
        const [warm, flare] = shine(frame, small, 1.2), image = Buffer.alloc(3 * small.width * small.height);
        for (let p = 0; p < warm.length; p++) { const a = mix(gold, warm[p] / most[0]), b = mix(blue, (flare[p] - 0.3) / (most[1] - 0.3)); for (let c = 0; c < 3; c++) image[3 * p + c] = Math.min(255, a[c] + b[c]); }
        return image;
    };
    return { lines, light, size: [width, height], lightSize: [small.width, small.height] };
};

// a cut of the box through its middle: the plane y = 0 (across the rope) or x = 0 (along it), |s| ≤ reach, z ≤ up, `per` pixels a
// Mm
const cut = ({ grid, space }, values, along, reach, up, per, stops, [lo, hi]) => {
    const w = Math.round(2 * reach * per), h = Math.round(up * per), image = Buffer.alloc(3 * w * h);
    for (let y = 0; y < h; y++) for (let x = 0; x < w; x++) { const s = (x + 0.5) / per - reach, z = (h - y - 0.5) / per, v = along ? space.value(values, 0, s, z) : space.value(values, s, 0, z), rgb = mix(stops, (v - lo) / (hi - lo)); for (let c = 0; c < 3; c++) image[3 * (y * w + x) + c] = rgb[c]; }
    return `<img class="map" alt="" src="${dataUri(png(w, h, image))}">`;
};

// where on the positive photosphere the field has reconnected and when first, and the flux of all that (Mx) at each time. The
// photosphere holds the feet of the lines, so only reconnection can set the far end of one down on it elsewhere than at the start
// (by more than `far` Mm), or close a line that was open. The sides and the top hold nothing: a line may leave through them, and its
// end slide along them, by itself. So one that has opened counts only if its far end had moved before; the flux of all that has
// opened comes beside. A line whose tracing ran out of steps inside the box stands as it was last known
export const reconnected = ({ ends: all, grid }, far) => {
    const ends = all.filter(e => e.time >= -1e-6); // since the rope was let go: the settling before it is no part of the eruption
    if (!ends.length) return null;
    const { points, reach, Bz } = grid.net, count = points ** 2, when = new Float32Array(count).fill(NaN), area = (2 * reach / points * Mm) ** 2, flux = [];
    const first = new Float32Array(3 * count).fill(NaN), counts = new Uint8Array(count), opened = new Uint8Array(count); // (each line as it was first followed to its end, and what became of it by its last known end)
    for (const { time, data } of ends) {
        const now = data();
        for (let q = 0; q < count; q++) {
            const side = now[3 * q + 2];
            if (!(side > 0)) continue; // (no line from here, or its tracing ran out of steps inside the box: nothing new is known)
            if (Number.isNaN(first[3 * q])) first.set(now.subarray(3 * q, 3 * q + 3), 3 * q);
            const closed = side === 1, was = first[3 * q + 2] === 1, moved = closed && (!was || Math.hypot(first[3 * q] - now[3 * q], first[3 * q + 1] - now[3 * q + 1]) > far);
            if (moved && Number.isNaN(when[q])) when[q] = time;
            counts[q] = moved || !closed && !Number.isNaN(when[q]) ? 1 : 0;
            opened[q] = !closed && was ? 1 : 0;
        }
        let sum = 0, open = 0;
        for (let q = 0; q < count; q++) { sum += counts[q] * Math.abs(Bz[q]) * area || 0; open += opened[q] * Math.abs(Bz[q]) * area || 0; }
        flux.push([time, sum, open]);
    }
    return { when, flux };
};

export const eruptionReport = run => {
    const { config, cfg, history, grid, frames, track } = run, until = history.at(-1).time, since = history[0].time, start = history.find(s => s.time >= 0) ?? history[0], goes = s => [s.long, s.short].map(v => v / (4 * Math.PI * AU * AU) * 1e-3), xTicks = ticks(until), x = { min: since, max: until, ticks: xTicks, format: v => String(v), label: 'time, s' };
    const hoverAt = f => ({ columns: history.map(s => ({ x: s.time, rows: [[null, `t = ${s.time.toFixed(0)} s`, ''], ...f(s)] })) });
    const cell = grid.widths.map(w => Math.min(...w)), far = Math.max(8, 3 * cell[0]), cutLoose = reconnected(run, far), peak = history.reduce((a, b) => b.long > a.long ? b : a), last = history.at(-1);

    const turned = history.filter(s => s.axis), hTop = Math.max(...track.map(t => t[1])), heightChart = chart({ x, y: { min: 0, max: hTop * 1.05, ticks: ticks(hTop), format: v => String(v), label: 'height, Mm' }, series: [{ name: 'the plasma', slot: 1, points: track.map(t => [t[0], t[1]]) }, ...(turned.length ? [{ name: 'the axis', slot: 2, points: turned.map(s => [s.time, s.axis]) }] : [])], hover: hoverAt(s => [[1, s.height.toFixed(0), 'Mm, the plasma'], ...(s.axis ? [[2, s.axis.toFixed(0), 'Mm, the axis']] : []), [null, s.speed.toFixed(0), 'km/s']]), label: 'the height of the rope in time' });
    const smoothed = track.map((t, k) => { const near = track.slice(Math.max(0, k - 2), k + 3); return [t[0], near.reduce((s, q) => s + q[2], 0) / near.length]; }), vTop = Math.max(100, ...smoothed.map(t => t[1])), vLow = Math.min(0, ...smoothed.map(t => t[1]));
    const speedChart = chart({ x, y: { min: vLow * 1.05, max: vTop * 1.05, ticks: ticks(vTop), format: v => String(v), label: 'speed, km/s' }, series: [{ name: 'the top of the rope', slot: 1, points: smoothed }], hover: hoverAt(s => [[1, s.speed.toFixed(0), 'km/s'], [null, s.fastest.toFixed(0), 'the fastest plasma, km/s']]), label: 'the speed of the rope in time' });
    const fluxes = history.map(goes), low = Math.max(1e-10, Math.min(...fluxes.map(f => f[0]).filter(v => v > 0))), high = Math.max(...fluxes.map(f => f[0]), 10 * low), decades = [Math.floor(Math.log10(low)), Math.ceil(Math.log10(high))];
    const goesChart = chart({ x, y: { min: 10 ** decades[0], max: 10 ** decades[1], log: true, ticks: logTicks(10 ** decades[0], 10 ** decades[1]), format: v => format(v, 1), label: 'flux at Earth, W m⁻²' }, series: [{ name: '1–8 Å', slot: 1, points: history.map((s, k) => [s.time, Math.max(fluxes[k][0], 10 ** decades[0])]) }, { name: '0.5–4 Å', slot: 2, points: history.map((s, k) => [s.time, Math.max(fluxes[k][1], 10 ** decades[0])]) }], hover: hoverAt(s => [[1, format(goes(s)[0]), '1–8 Å'], [2, format(goes(s)[1]), '0.5–4 Å'], [null, `${goesClass(goes(s)[0])}, ${(s.goesT / 1e6).toFixed(1)} MK`, '']]), label: 'GOES fluxes' });
    const parts = [['free energy of the field spent', 1, s => start.free - s.free], ['motion', 2, s => s.kinetic - start.kinetic], ['heat gained', 3, s => s.thermal - start.thermal], ['work against gravity', 4, s => s.lifted - start.lifted]].filter(([, , f]) => history.every(s => Number.isFinite(f(s)))), eTop = Math.max(...history.flatMap(s => parts.map(p => p[2](s)))), eLow = Math.min(0, ...history.flatMap(s => parts.map(p => p[2](s))));
    const energyChart = chart({ x, y: { min: eLow * 1.05, max: eTop * 1.05, ticks: ticks(eTop), format: v => format(v, 2), label: 'erg' }, series: parts.map(([name, slot, f]) => ({ name, slot, points: history.map(s => [s.time, f(s)]) })), hover: hoverAt(s => parts.map(([name, slot, f]) => [slot, format(f(s)), name])), label: 'energies' });
    const fluxTop = cutLoose ? Math.max(1e18, ...cutLoose.flux.flatMap(f => [f[1], f[2]])) : 0, fluxChart = cutLoose ? chart({ x, y: { min: 0, max: fluxTop * 1.05, ticks: ticks(fluxTop), format: v => format(v, 2), label: 'flux, Mx' }, series: [{ name: 'reconnected', slot: 1, points: cutLoose.flux.map(f => [f[0], f[1]]), dots: true }, { name: 'opened', slot: 2, points: cutLoose.flux.map(f => [f[0], f[2]]), dots: true }], hover: { columns: cutLoose.flux.map(f => ({ x: f[0], rows: [[null, `t = ${f[0]} s`, ''], [1, format(f[1]), 'reconnected, Mx'], [2, format(f[2]), 'opened, Mx']] })) }, label: 'the reconnected flux' }) : '';
    const tTop = Math.max(...history.map(s => s.Tmax)) / 1e6, tempChart = chart({ x, y: { min: 0, max: tTop * 1.05, ticks: ticks(tTop), format: v => String(v), label: 'temperature, MK' }, series: [{ name: 'hottest', slot: 1, points: history.map(s => [s.time, s.Tmax / 1e6]) }, { name: 'GOES ratio', slot: 2, points: history.map(s => [s.time, s.goesT / 1e6]) }], hover: hoverAt(s => [[1, (s.Tmax / 1e6).toFixed(1), 'hottest, MK'], [2, (s.goesT / 1e6).toFixed(1), 'GOES ratio, MK'], [null, format(s.em), 'emission measure over 5 MK, cm⁻³']]), label: 'temperatures' });

    // the pictures at six times from the release on
    const free = Math.max(0, history.findIndex(s => s.time >= 0)), picks = [...new Set([0, 0.2, 0.4, 0.6, 0.8, 1].map(f => Math.round(free + f * (frames.length - 1 - free))))], view = views(run, { width: 480, height: 400 }), scenes = [], lights = [], acrossT = [], acrossN = [], reach = Math.min(cfg.box.side, 3.2 * grid.rope.apex), up = Math.min(cfg.box.top, 7 * grid.rope.apex), per = 280 / (2 * reach);
    for (const k of picks) {
        const frame = run.frame(frames[k]), panel = body => `<div class="panel"><h3>t = ${frame.time.toFixed(0)} s</h3>${body}</div>`, picture = (image, [w, h]) => `<img class="map" alt="" src="${dataUri(png(w, h, image))}">`;
        scenes.push(panel(picture(view.lines(frame), view.size))); lights.push(panel(picture(view.light(frame), view.lightSize)));
        acrossT.push(panel(cut(run, frame.T, false, reach, up, per, hot, [5.5, 7.5]))); acrossN.push(panel(cut(run, frame.n, false, reach, up, per, viridis, [7, 11])));
    }
    let ribbons = '';
    if (cutLoose) {
        const { points, reach: r, Bz } = grid.net, zoom = 5, image = Buffer.alloc(3 * (points * zoom) ** 2), top = Math.max(...Bz.map(Math.abs));
        for (let j = 0; j < points; j++) for (let i = 0; i < points; i++) { const q = j * points + i, g = 128 + 110 * Math.sign(Bz[q]) * Math.min(1, Math.abs(Bz[q]) / (0.6 * top)) ** 0.6, rgb = Number.isNaN(cutLoose.when[q]) ? [g, g, g] : mix(viridis, cutLoose.when[q] / until); for (let b = 0; b < zoom; b++) for (let a = 0; a < zoom; a++) for (let c = 0; c < 3; c++) image[3 * (((points - 1 - j) * zoom + b) * points * zoom + i * zoom + a) + c] = rgb[c]; }
        ribbons = figure('Where it reconnected', `The photosphere, ${(2 * r).toFixed(0)} Mm across, gray by its field; colored from violet (at the start) to yellow (at ${until.toFixed(0)} s) by when the lines that leave the positive field first came down elsewhere on it, more than ${far.toFixed(0)} Mm from where they did. The photosphere holds the feet of the lines, so only reconnection can move them there; lines that only left the box do not count`, `<img class="view" alt="" src="${dataUri(png(points * zoom, points * zoom, image))}">`);
    }
    const best = history.reduce((a, b) => b.ejecta.kinetic > a.ejecta.kinetic ? b : a), after = smoothed.filter(t => t[0] >= 0), v = Math.max(...after.map(t => t[1])), span = 20, gain = after.map(t => { const from = after.find(q => q[0] >= t[0] - span); return t[0] >= span ? (t[1] - from[1]) / (t[0] - from[0]) : 0; }); // over 20 s
    const rise = history.map(s => { const from = history.findLast(q => q.time <= s.time - 20); return from && from.time >= 0 && from.axis && s.axis ? (s.axis - from.axis) / (s.time - from.time) * 1e3 : null; }).filter(q => q !== null); // (the axis: the highest place over the middle where the field across it turns)
    const rows = [
        ['Speed of the plasma that began at the top of the rope\'s axis', `${v.toFixed(0)} km/s at most`], ['Speed of the axis itself', rise.length ? `${Math.max(...rise).toFixed(0)} km/s at most, over 20 s` : '—'], ['Acceleration of that plasma', `${Math.max(...gain).toFixed(1)} km/s² at most, over 20 s`],
        ['Ejecta (rising faster than 100 km/s above the start)', `${format(best.ejecta.mass, 2)} g at ${best.ejecta.speed.toFixed(0)} km/s, ${format(best.ejecta.kinetic, 2)} erg`],
        ['Free energy of the field', `${format(start.free, 3)} erg, of which ${(100 * (1 - last.free / start.free)).toFixed(0)}% spent by ${until.toFixed(0)} s`],
        ['Soft X-rays', `${goesClass(goes(peak)[0])} at ${peak.time.toFixed(0)} s, ${(peak.goesT / 1e6).toFixed(1)} MK by the ratio of the channels; ${goesClass(goes(xraysContinuum(peak))[0])} by the continuum alone`],
        ['Reconnected flux of one sign (twice that for both together)', cutLoose ? `${format(cutLoose.flux.at(-1)[1], 2)} Mx; the lines of ${format(cutLoose.flux.at(-1)[2], 2)} have left the box` : '—'],
    ];
    const table = `<div class="scroll"><table><thead><tr><th class="text">Quantity</th><th class="text">This model</th></tr></thead><tbody>${rows.map(r => `<tr>${r.map(c => `<td class="text wrap">${escape(c)}</td>`).join('')}</tr>`).join('')}</tbody></table></div>`;
    const body = `<header><h1>The eruption of a flux rope</h1><p>A flux rope of Titov &amp; Démoulin (1999), its top at ${grid.rope.apex} Mm, held down by two spots ${(2 * grid.rope.L).toFixed(0)} Mm apart, too close
        together for it to stay; gravity, Spitzer conduction with TRAC, optically thin losses, ${cfg.corona ? 'heated in its rows by what they radiate' : `${described(config.heating)} (at the start each line is in its steady state, or in the nearest to it)`}, a chromosphere below, on ${grid.cells.join(' × ')} cells, ${cell.map(c => c.toFixed(1)).join(', ')} Mm at the least, for ${until.toFixed(0)} s.</p></header>
        ${figure('In numbers', '', table)}
        ${figure('The field', 'Lines from the same places of the photosphere at six times: the core of the rope (orange), its inside (yellow) and outside (teal), the arcade over it (gray), over the magnetogram', `<div class="panels">${scenes.join('')}</div>`)}
        ${figure('Its light', 'The same view: plasma around 1.6 MK (gold, as the 193 Å band of AIA) and around 11 MK (blue, as the hot line of the 131 Å band), summed along the line of sight, logarithmic; the responses are plain Gaussians in log T', `<div class="panels">${lights.join('')}</div>`)}
        <div class="pair">${figure('Height', `The plasma that began at the top of the rope's magnetic axis${turned.length ? ', and the axis itself: the highest place over the middle where the field across it turns' : ''}`, `${legend([['line s1', 'the plasma'], ...(turned.length ? [['line s2', 'the axis']] : [])])}${heightChart}`)}${figure('Speed', 'Of that plasma', speedChart)}
        ${figure('GOES', 'The two channels at Earth, as GOES 15 reads a plasma of photospheric abundances, from the whole box', `${legend([['line s1', '1–8 Å'], ['line s2', '0.5–4 Å']])}${goesChart}`)}${figure('Temperatures', 'The hottest plasma and what the ratio of the channels gives', `${legend([['line s1', 'hottest'], ['line s2', 'GOES ratio']])}${tempChart}`)}
        ${figure('Energies', 'What the field has spent beyond the spots\' own energy, and where it went', `${legend(parts.map(([name, slot]) => [`line s${slot}`, name]))}${energyChart}`)}${cutLoose ? figure('Reconnected flux', 'The flux of the positive photosphere whose lines come down elsewhere on it than at the start, or did before they left the box; and the flux of all the lines that have left it', `${legend([['line s1', 'reconnected'], ['line s2', 'has left the box']])}${fluxChart}`) : ''}</div>
        ${ribbons}
        ${figure('Temperature across the rope', `The plane across the middle, ${(2 * reach).toFixed(0)} × ${up.toFixed(0)} Mm; log₁₀ T from 5.5 (black) to 7.5 (white)`, `<div class="panels">${acrossT.join('')}</div>`)}
        ${figure('Density across the rope', 'The same plane; log₁₀ n from 7 (violet) to 11 (yellow), cm⁻³', `<div class="panels">${acrossN.join('')}</div>`)}`;
    return page('Eruption', body);
};

// the video: the lines on the left, the light on the right, the time and the height
export const writeVideo = async (dir, run) => {
    const w = 640, h = 540, view = views(run, { width: w, height: h, rough: 1 }), video = encoder(join(dir, 'eruption.mp4'), 2 * w, h, 12), out = Buffer.alloc(6 * w * h);
    for (const name of run.frames) {
        const frame = run.frame(name), left = view.lines(frame), right = view.light(frame), row = run.history.find(s => Math.abs(s.time - frame.time) < 0.05);
        for (let y = 0; y < h; y++) { left.copy(out, 6 * w * y, 3 * w * y, 3 * w * (y + 1)); right.copy(out, 6 * w * y + 3 * w, 3 * w * y, 3 * w * (y + 1)); }
        write(out, 2 * w, `t = ${frame.time.toFixed(0)} s   h = ${row.height.toFixed(0)} Mm`, 12, 12, 3);
        await video.frame(out);
    }
    await video.close();
};

export const writeReport = async dir => {
    const run = load(dir);
    writeFileSync(join(dir, 'report.html'), eruptionReport(run));
    await writeVideo(dir, run);
};
if (process.argv[1] && import.meta.url === pathToFileURL(process.argv[1]).href && existsSync(process.argv[2] ?? '')) await writeReport(process.argv[2]);
