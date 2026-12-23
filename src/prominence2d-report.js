import { readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { chart, escape, format, logTicks } from './charts.js';
import { encoder } from './encoder.js';
import { write } from './font.js';
import { figure, legend, page } from './page.js';
import { png } from './png.js';

// The page and the video of a run of the prominence in 2.5D (stage 5f): the temperature and the density with the field lines at a
// few times; the prominence's mass, its extent and the dip of the field lines through it in time; the corona over the neutral
// line; the numbers against Xia, Chen & Keppens (2012). `node src/prominence2d-report.js runs/<start>-prominence2d` draws them again

const dataUri = buffer => `data:image/png;base64,${buffer.toString('base64')}`;
// ticks from 0 to max at 1, 2 or 5 times a power of ten, about five of them
const ticks = (max, min = 0) => {
    const raw = (max - min) / 5, e = 10 ** Math.floor(Math.log10(raw)), step = [1, 2, 5, 10].map(f => f * e).find(s => s >= raw);
    return Array.from({ length: Math.floor((max - Math.ceil(min / step) * step) / step + 1e-9) + 1 }, (_, k) => +((Math.ceil(min / step) + k) * step).toPrecision(6));
};
const hot = [[0, 0, 0], [60, 0, 0], [170, 20, 0], [240, 110, 0], [255, 200, 60], [255, 255, 255]]; // black through red and yellow to white
const viridis = [[68, 1, 84], [59, 82, 139], [33, 145, 140], [94, 201, 98], [253, 231, 37]];
const paint = (stops, f, image, p) => { const x = Math.min(Math.max(f, 0), 1) * (stops.length - 1), k = Math.min(Math.floor(x), stops.length - 2), w = x - k; for (let c = 0; c < 3; c++) image[p + c] = stops[k][c] + (stops[k + 1][c] - stops[k][c]) * w; };
const scales = { T: [hot, [4, 6.4]], n: [viridis, [8, 11.5]] }; // log₁₀ T (K) and log₁₀ n (cm⁻³)
const span = a => { let lo = Infinity, hi = -Infinity; for (const v of a) { lo = Math.min(lo, v); hi = Math.max(hi, v); } return hi - lo; }; // (arrays too long to spread)

// a map of the whole picture's grid, `values` (log₁₀) from lo to hi in `stops`, with the field lines (contours of A_z every `step`)
// in white, `scale` pixels a cell
const map = (values, az, [px, py], stops, [lo, hi], step, scale = 1) => {
    const w = px * scale, h = py * scale, image = Buffer.alloc(3 * w * h);
    const A = (i, j) => 0.25 * (az[j * (px + 1) + i] + az[j * (px + 1) + i + 1] + az[(j + 1) * (px + 1) + i] + az[(j + 1) * (px + 1) + i + 1]);
    for (let j = 0; j < py; j++) for (let i = 0; i < px; i++) {
        const a = A(i, j), right = i + 1 < px ? A(i + 1, j) : a, up = j + 1 < py ? A(i, j + 1) : a, line = Math.floor(a / step) !== Math.floor(right / step) || Math.floor(a / step) !== Math.floor(up / step);
        for (let b = 0; b < scale; b++) for (let c = 0; c < scale; c++) {
            const p = 3 * ((h - 1 - (j * scale + b)) * w + i * scale + c);
            paint(stops, (values[j * px + i] - lo) / (hi - lo), image, p);
            if (line) for (let q = 0; q < 3; q++) image[p + q] += (255 - image[p + q]) * 0.5;
        }
    }
    return { image, w, h };
};

// Xia, Chen & Keppens (2012), ApJ 748, L26: their numbers, times from the start of the heating at the feet
const xia = { relaxed: { T: 1.6e6, n: 2.6e8, beta: 0.1, vmax: 4.7 }, hottest: { T: 2.2e6, time: 6 }, onset: { time: 84, y: 25.4, n: 6.3e10, speeds: '60–77 km/s (inflows of 70)' },
    at: 143, bottom: 15.3, top: 27.3, width: 2.7, T: 18600, n: [7.3e10, 4.3e10], B: [6.8, 3.7], beta: [0.22, 0.47], rates: [764, 519], tr: 7 };

export const prominenceReport = ({ config, run, frames }) => {
    const cfg = config.prominence2d, { history, picture } = run, [px, py] = picture, per = 2 * px * py + (px + 1) * (py + 1);
    const at = (k, q) => frames.subarray(k * per + q * px * py, k * per + (q === 2 ? per : (q + 1) * px * py));
    const minutes = history.map(s => s.time / 60), first = minutes[0], last = minutes.at(-1);
    const nearest = t => history.reduce((best, s, k) => Math.abs(s.time / 60 - t) < Math.abs(history[best].time / 60 - t) ? k : best, 0);
    const xTicks = ticks(last, first);
    const xAxis = { min: first, max: last, ticks: xTicks, format: v => String(v), label: 'time from the start of the heating at the feet, min' };

    // the onset: the first output with a prominence; the growth of its mass over its first ten minutes and after (a least-squares
    // line), g cm⁻¹ min⁻¹
    const onsetIndex = history.findIndex(s => s.time > 0 && s.mass > 0), onset = onsetIndex >= 0 ? history[onsetIndex] : null;
    const massAt = t => { const k = nearest(t); return history[k].mass; };
    const early = onset ? (massAt(onset.time / 60 + 10) - onset.mass) / Math.min(10, last - onset.time / 60) : null;
    const later = (() => {
        if (!onset) return null;
        const pts = history.filter(s => s.time / 60 >= onset.time / 60 + 10 && s.time / 60 <= Math.max(onset.time / 60 + 20, xia.at)).map(s => [s.time / 60, s.mass]);
        if (pts.length < 3) return null;
        const mx = pts.reduce((a, p) => a + p[0], 0) / pts.length, my = pts.reduce((a, p) => a + p[1], 0) / pts.length;
        return pts.reduce((a, p) => a + (p[0] - mx) * (p[1] - my), 0) / pts.reduce((a, p) => a + (p[0] - mx) ** 2, 0);
    })();
    const zero = history[nearest(0)], heated = history.filter(s => s.time > 0 && s.time <= 1800), hottest = heated.reduce((best, s) => !best || s.Tmax > best.Tmax ? s : best, null);
    const mature = history[nearest(xia.at)], end = history.at(-1);
    const onsetSpeed = onset ? Math.max(...history.filter(s => Math.abs(s.time - onset.time) <= 300).map(s => s.vmax)) : null;
    const MK = v => `${(v / 1e6).toFixed(2)} MK`, cm3 = v => `${format(v, 2)} cm⁻³`, pair = (a, b, f) => a && b ? `${f(a)} / ${f(b)}` : '—';
    const rows = [
        ['Relaxed corona at 20 Mm over the neutral line, t = 0', `${MK(zero.probe.T)}, ${cm3(zero.probe.n)}, β ${zero.probe.beta.toFixed(2)}`, `${MK(xia.relaxed.T)}, ${cm3(xia.relaxed.n)}, β ${xia.relaxed.beta}`],
        ['Fastest flow at t = 0', `${zero.vmax.toFixed(1)} km/s`, `${xia.relaxed.vmax} km/s`],
        ['Hottest corona once the feet are heated', hottest ? `${MK(hottest.Tmax)} at ${(hottest.time / 60).toFixed(0)} min` : '—', `${MK(xia.hottest.T)} at ~${xia.hottest.time} min`],
        ['First condensation (denser than 4.2·10¹⁰ cm⁻³ above 8 Mm)', onset ? `${(onset.time / 60).toFixed(0)} min, at ${onset.densest[1].toFixed(1)} Mm, ${cm3(onset.nmax)}` : 'none yet', `${xia.onset.time} min, at ${xia.onset.y} Mm, ${cm3(xia.onset.n)}`],
        ['Fastest flows as it condenses', onsetSpeed ? `${onsetSpeed.toFixed(0)} km/s` : '—', xia.onset.speeds],
        [`The prominence's body at ${(mature.time / 60).toFixed(0)} min: bottom – top`, mature.bottom !== null ? `${mature.touches ? 'the chromosphere' : `${mature.bottom.toFixed(1)} Mm`} – ${mature.top.toFixed(1)} Mm` : '—', `${xia.bottom} – ${xia.top} Mm`],
        ['its middle, its tilt from the vertical', mature.x !== null ? `${Math.abs(mature.x).toFixed(1)} Mm ${mature.x < 0 ? 'left' : 'right'} of the neutral line, ${mature.tilt !== null ? `${Math.abs(mature.tilt).toFixed(0)}°` : '—'}` : '—', 'over the neutral line, upright (their half box mirrored about it)'],
        ['its width at mid-height', mature.bottom !== null ? `${mature.width.toFixed(1)} Mm` : '—', `${xia.width} Mm`],
        ['its temperature (mass-weighted)', mature.Tprom ? `${(mature.Tprom / 1e3).toFixed(1)} kK` : '—', `${(xia.T / 1e3).toFixed(1)} kK`],
        ['its densest 0.5 Mm inside its bottom / top: density', pair(mature.base, mature.summit, s => cm3(s.n)), `${cm3(xia.n[0])} / ${cm3(xia.n[1])}`],
        ['field', pair(mature.base, mature.summit, s => `${s.B.toFixed(1)} G`), `${xia.B[0]} / ${xia.B[1]} G`],
        ['β', pair(mature.base, mature.summit, s => s.beta.toFixed(2)), `${xia.beta[0]} / ${xia.beta[1]}`],
        ['Mass growth, its first 10 min / after', early !== null ? `${early.toFixed(0)} / ${later !== null ? later.toFixed(0) : '—'} g cm⁻¹ min⁻¹` : '—', `${xia.rates[0]} / ${xia.rates[1]} g cm⁻¹ min⁻¹`],
        ['The field line through its middle, 3 Mm to either side', mature.dip !== null ? `${mature.dip >= 0 ? 'dipped' : 'arched'}: ${Math.abs(mature.dip).toFixed(2)} Mm ${mature.dip >= 0 ? 'higher' : 'lower'} than in the prominence` : '—', 'bent into dips by the mass'],
        ['Transition region over the neutral line', `${zero.tr?.toFixed(1) ?? '—'} Mm at t = 0, ${mature.tr?.toFixed(1) ?? '—'} Mm at ${(mature.time / 60).toFixed(0)} min`, `~${xia.tr} Mm`],
    ];
    const table = `<div class="scroll"><table><thead><tr><th class="text">Quantity</th><th class="text">This model</th><th class="text">Xia et al. (2012)</th></tr></thead><tbody>${rows.map(r => `<tr>${r.map(v => `<td class="text">${escape(v)}</td>`).join('')}</tr>`).join('')}</tbody></table></div>`;

    // the maps at five times: the start of the heating at the feet, halfway to the onset, the onset, three minutes on, and 143 min
    const on = onset ? onset.time / 60 : last / 2, picks = [...new Set([0, on / 2, on, on + 3, Math.min(xia.at, last)].map(nearest))];
    const step = span(at(0, 2)) / 24;
    const panels = q => picks.map(k => { const { image, w, h } = map(at(k, q), at(k, 2), picture, ...scales[q === 0 ? 'T' : 'n'], step); return `<div class="panel"><h3>t = ${(history[k].time / 60).toFixed(1)} min</h3><img class="map" alt="" src="${dataUri(png(w, h, image))}"></div>`; }).join('');

    // the charts
    const massChart = chart({
        x: xAxis, y: { min: 0, max: Math.max(1, ...history.map(s => s.mass)) * 1.05, ticks: ticks(Math.max(1, ...history.map(s => s.mass)) * 1.05), format: v => format(v, 2), label: 'mass per cm along z, g cm⁻¹' },
        series: [{ name: 'prominence', slot: 1, points: history.map(s => [s.time / 60, s.mass]) },
            ...(onset ? [{ name: `Xia et al.: ${xia.rates[1]} g cm⁻¹ min⁻¹`, slot: 'ref', points: [[onset.time / 60, onset.mass], [last, onset.mass + xia.rates[1] * (last - onset.time / 60)]] }] : [])],
        hover: { columns: history.map(s => ({ x: s.time / 60, rows: [[null, `t = ${(s.time / 60).toFixed(1)} min`, ''], [1, format(s.mass, 3), 'g cm⁻¹'], [null, s.area.toFixed(2), 'area, Mm²']] })) },
        label: 'the prominence\'s mass in time',
    });
    const tTop = Math.max(...history.map(s => s.Tmax)) / 1e6;
    const tempChart = chart({
        x: xAxis, y: { min: 0.01, max: Math.ceil(tTop * 2) / 2, log: true, ticks: logTicks(0.01, Math.ceil(tTop * 2) / 2), format: v => String(v), label: 'temperature, MK' },
        series: [{ name: 'hottest', slot: 1, points: history.map(s => [s.time / 60, s.Tmax / 1e6]) }, { name: 'at 20 Mm over the neutral line', slot: 2, points: history.map(s => [s.time / 60, s.probe.T / 1e6]) },
            { name: 'coolest above 8 Mm', slot: 3, points: history.filter(s => s.Tcool).map(s => [s.time / 60, Math.max(0.01, s.Tcool / 1e6)]) }],
        hover: { columns: history.map(s => ({ x: s.time / 60, rows: [[null, `t = ${(s.time / 60).toFixed(1)} min`, ''], [1, (s.Tmax / 1e6).toFixed(2), 'hottest, MK'], [2, (s.probe.T / 1e6).toFixed(2), 'at 20 Mm, MK'], [3, s.Tcool ? (s.Tcool / 1e6).toFixed(3) : '—', 'coolest above 8 Mm, MK']] })) },
        label: 'temperatures in time',
    });
    const nLo = Math.min(...history.map(s => s.probe.n)), nHi = Math.max(...history.map(s => s.nmax));
    const densityChart = chart({
        x: xAxis, y: { min: 10 ** Math.floor(Math.log10(nLo)), max: 10 ** Math.ceil(Math.log10(nHi)), log: true, ticks: logTicks(10 ** Math.floor(Math.log10(nLo)), 10 ** Math.ceil(Math.log10(nHi))), format: v => format(v, 1), label: 'density of hydrogen, cm⁻³' },
        series: [{ name: 'densest above 8 Mm', slot: 1, points: history.map(s => [s.time / 60, s.nmax]) }, { name: 'at 20 Mm over the neutral line', slot: 2, points: history.map(s => [s.time / 60, s.probe.n]) }],
        hover: { columns: history.map(s => ({ x: s.time / 60, rows: [[null, `t = ${(s.time / 60).toFixed(1)} min`, ''], [1, format(s.nmax, 3), 'densest above 8 Mm'], [2, format(s.probe.n, 3), 'at 20 Mm']] })) },
        label: 'densities in time',
    });
    const yTop = cfg.height, shape = history.filter(s => s.bottom !== null);
    const extentChart = chart({
        x: xAxis, y: { min: 0, max: yTop, ticks: ticks(yTop), format: v => String(v), label: 'height, Mm' },
        series: [{ name: 'top', slot: 1, points: shape.map(s => [s.time / 60, s.top]), dots: true }, { name: 'bottom', slot: 2, points: shape.map(s => [s.time / 60, s.bottom]), dots: true },
            { name: 'transition region over the neutral line', slot: 3, points: history.filter(s => s.tr !== null).map(s => [s.time / 60, s.tr]) }],
        hover: { columns: history.map(s => ({ x: s.time / 60, rows: [[null, `t = ${(s.time / 60).toFixed(1)} min`, ''], [1, s.top?.toFixed(1) ?? '—', 'top, Mm'], [2, s.bottom?.toFixed(1) ?? '—', 'bottom, Mm'], [null, s.width.toFixed(1), 'width at mid-height, Mm'], [null, s.x?.toFixed(1) ?? '—', 'middle, x from the neutral line, Mm'], [null, s.tilt?.toFixed(0) ?? '—', 'tilt, °'], [3, s.tr?.toFixed(1) ?? '—', 'transition region, Mm']] })) },
        label: 'the prominence\'s extent in time',
    });
    const dips = history.filter(s => s.dip !== null), dLo = Math.min(0, ...dips.map(s => s.dip)), dHi = Math.max(0.1, ...dips.map(s => s.dip));
    const dipChart = chart({
        x: xAxis, y: { min: dLo * 1.1, max: dHi * 1.1, ticks: ticks(dHi * 1.1, dLo * 1.1), format: v => String(v), label: 'height 3 Mm aside less over the line, Mm' },
        series: [{ name: 'dip', slot: 1, points: dips.map(s => [s.time / 60, s.dip]) }],
        hover: { columns: dips.map(s => ({ x: s.time / 60, rows: [[null, `t = ${(s.time / 60).toFixed(1)} min`, ''], [1, s.dip.toFixed(3), 'Mm'], [null, s.middle.toFixed(1), 'through the height, Mm']] })) },
        label: 'the dip of the field line through the prominence in time',
    });
    const vTop = Math.max(...history.map(s => s.vmax));
    const speedChart = chart({
        x: xAxis, y: { min: 0, max: vTop * 1.05, ticks: ticks(vTop * 1.05), format: v => String(v), label: 'speed, km/s' },
        series: [{ name: 'fastest flow', slot: 1, points: history.map(s => [s.time / 60, s.vmax]) }],
        hover: { columns: history.map(s => ({ x: s.time / 60, rows: [[null, `t = ${(s.time / 60).toFixed(1)} min`, ''], [1, s.vmax.toFixed(1), 'km/s']] })) },
        label: 'the fastest flow in time',
    });

    const body = `<header><h1>A prominence in 2.5D</h1><p>A sheared arcade of ${cfg.field.strength} G (Low 1977, shear ${cfg.field.shear}) over a chromosphere of
        ${(cfg.chromosphere.temperature / 1e3).toFixed(0)} kK in a corona heated as c₀B², relaxed for ${((cfg.relax ?? 0) / 60).toFixed(0)} min, then heated at the feet
        (${cfg.heating.foot.rate} erg cm⁻³ s⁻¹), which evaporates the chromosphere until the tops of the loops condense; Spitzer conduction along the field with
        TRAC, optically thin losses, gravity, 10:1 hydrogen and helium, on ${run.cells.join(' × ')} cells (${(cfg.width / run.cells[0] * 1000).toFixed(0)} km) to
        ${(last).toFixed(0)} min, ${run.steps} steps in ${run.gpu.toFixed(0)} s on the GPU. As Xia, Chen &amp; Keppens (2012) set it up.</p></header>
        ${figure('Against Xia et al. (2012)', 'The numbers of the run against theirs, at their times after the heating at the feet starts', '', table)}
        ${figure('Temperature', 'log₁₀ T from 4 (black: 10 kK) to 6.4 (white: 2.5 MK), the field lines in the plane in white, the whole box', `<div class="panels">${panels(0)}</div>`)}
        ${figure('Density', 'log₁₀ n of hydrogen from 8 (dark blue) to 11.5 (yellow), cm⁻³', `<div class="panels">${panels(1)}</div>`)}
        <div class="pair">
        ${figure('Mass', `The plasma denser than ${format(cfg.prominence.density, 2)} cm⁻³ above ${cfg.prominence.above} Mm per cm along the neutral line; gray: the later rate of Xia et al. from the onset`, `${legend([['line s1', 'prominence'], ['line ref', 'Xia et al.']])}${massChart}`)}
        ${figure('Extent', 'The bottom and the top of the prominence\'s body (its dense cells joined together), and the top of the transition region over the neutral line (where 0.1 MK is first passed)', `${legend([['dot s1', 'top'], ['dot s2', 'bottom'], ['line s3', 'transition region']])}${extentChart}`)}
        ${figure('Temperatures', 'The hottest plasma, the corona 20 Mm over the neutral line, and the coolest plasma above 8 Mm, which drops as the loops condense', `${legend([['line s1', 'hottest'], ['line s2', 'at 20 Mm'], ['line s3', 'coolest above 8 Mm']])}${tempChart}`)}
        ${figure('Densities', 'The densest plasma above 8 Mm and the corona 20 Mm over the neutral line', `${legend([['line s1', 'densest above 8 Mm'], ['line s2', 'at 20 Mm']])}${densityChart}`)}
        ${figure('Dip', 'How much higher the field line through the middle of the prominence (else through 20 Mm over the neutral line) lies 3 Mm to either side than there: negative while it arches, positive once the mass has bent it into a dip', `${legend([['line s1', 'dip']])}${dipChart}`)}
        ${figure('Flows', 'The fastest flow anywhere in the box', `${legend([['line s1', 'fastest flow']])}${speedChart}`)}
        </div>`;
    return page('Prominence', body);
};

// the video: the temperature and the density side by side with the field lines at every frame, labelled with the time
export const writeVideo = async (dir, { run, frames }) => {
    const { history, picture } = run, [px, py] = picture, per = 2 * px * py + (px + 1) * (py + 1), scale = px < 300 ? 2 : 1;
    const step = span(frames.subarray(2 * px * py, per)) / 24, gap = 8;
    const w0 = 2 * px * scale + gap, w = w0 + (w0 % 2), h = py * scale + (py * scale) % 2, video = encoder(join(dir, 'prominence2d.mp4'), w, h, 10), frame = Buffer.alloc(3 * w * h);
    for (let k = 0; k < history.length; k++) {
        frame.fill(0);
        [0, 1].forEach(q => {
            const { image, w: iw, h: ih } = map(frames.subarray(k * per + q * px * py, k * per + (q + 1) * px * py), frames.subarray(k * per + 2 * px * py, (k + 1) * per), picture, ...scales[q === 0 ? 'T' : 'n'], step, scale);
            for (let y = 0; y < ih; y++) image.copy(frame, 3 * (y * w + q * (iw + gap)), 3 * y * iw, 3 * (y + 1) * iw);
        });
        write(frame, w, `t = ${(history[k].time / 60).toFixed(1)} min`, 8, 8, 2);
        await video.frame(frame);
    }
    await video.close();
};

export const writeReport = async dir => {
    const config = JSON.parse(readFileSync(join(dir, 'config.json'), 'utf8')), run = JSON.parse(readFileSync(join(dir, 'history.json'), 'utf8'));
    const b = readFileSync(join(dir, 'frames.bin')), frames = new Float32Array(b.buffer.slice(b.byteOffset, b.byteOffset + b.byteLength));
    writeFileSync(join(dir, 'report.html'), prominenceReport({ config, run, frames }));
    await writeVideo(dir, { run, frames });
};

if (import.meta.url === pathToFileURL(process.argv[1]).href) await writeReport(process.argv[2]);
