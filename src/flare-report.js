import { readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { chart, escape, format, logTicks } from './charts.js';
import { encoder } from './encoder.js';
import { write } from './font.js';
import { demBins, goesClass, xrays, xraysContinuum } from './goes.js';
import { described } from './heating.js';
import { figure, legend, page } from './page.js';
import { png } from './png.js';

// The page and the video of a flare run (stage 5e): the temperature and the density with the field lines at a few times; GOES's
// two channels, the temperatures, the reconnection, the outflows and the evaporation, the plasmoids and the energies in time; the
// numbers against Ruan, Xia & Keppens (2020), the scaling law of Yokoyama & Shibata (1998, 2001) and observations.
// `node src/flare-report.js runs/<start>-flare` draws them again

// what reconnects the sheet besides the trigger, in words
const reconnecting = ({ anomalous, uniform }) => [anomalous?.thickness ? `a resistivity where the sheet is thinner than ${anomalous.thickness} Mm on either side` : anomalous ? 'an anomalous resistivity where the drift speed is high, once the blob is gone' : '',
    uniform ? `a uniform resistivity of ${format(uniform, 2)} cm² s⁻¹` : ''].filter(Boolean).join(' and ');
const dataUri = buffer => `data:image/png;base64,${buffer.toString('base64')}`;
// ticks from 0 to max at 1, 2 or 5 times a power of ten, about five of them
const ticks = max => {
    const raw = max / 5, e = 10 ** Math.floor(Math.log10(raw)), step = [1, 2, 5, 10].map(f => f * e).find(s => s >= raw);
    return Array.from({ length: Math.floor(max / step + 1e-9) + 1 }, (_, k) => +(k * step).toPrecision(6));
};
const AU = 1.496e13, Mm = 1e8;
const hot = [[0, 0, 0], [60, 0, 0], [170, 20, 0], [240, 110, 0], [255, 200, 60], [255, 255, 255]]; // black through red and yellow to white
const viridis = [[68, 1, 84], [59, 82, 139], [33, 145, 140], [94, 201, 98], [253, 231, 37]];
const paint = (stops, f, image, p) => { const x = Math.min(Math.max(f, 0), 1) * (stops.length - 1), k = Math.min(Math.floor(x), stops.length - 2), w = x - k; for (let c = 0; c < 3; c++) image[p + c] = stops[k][c] + (stops[k + 1][c] - stops[k][c]) * w; };

// a map of the picture's grid within the view (|x| ≤ view.x, y ≤ view.y Mm), `values` (log₁₀) from lo to hi in `stops`, with the
// field lines (contours of A_z every `step`) in white, `scale` pixels a cell
const map = (values, az, [px, py], cfg, view, stops, [lo, hi], step, scale = 1) => {
    const cx = cfg.width / px, cy = cfg.height / py, i0 = Math.max(0, Math.floor((cfg.width / 2 - view.x) / cx)), i1 = Math.min(px, Math.ceil((cfg.width / 2 + view.x) / cx)), j1 = Math.min(py, Math.ceil(view.y / cy));
    const w = (i1 - i0) * scale, h = j1 * scale, image = Buffer.alloc(3 * w * h);
    const A = (i, j) => 0.25 * (az[j * (px + 1) + i] + az[j * (px + 1) + i + 1] + az[(j + 1) * (px + 1) + i] + az[(j + 1) * (px + 1) + i + 1]);
    for (let j = 0; j < j1; j++) for (let i = i0; i < i1; i++) {
        const a = A(i, j), right = i + 1 < px ? A(i + 1, j) : a, up = j + 1 < py ? A(i, j + 1) : a, line = Math.floor(a / step) !== Math.floor(right / step) || Math.floor(a / step) !== Math.floor(up / step);
        for (let b = 0; b < scale; b++) for (let c = 0; c < scale; c++) {
            const p = 3 * ((h - 1 - (j * scale + b)) * w + (i - i0) * scale + c);
            paint(stops, (values[j * px + i] - lo) / (hi - lo), image, p);
            if (line) for (let q = 0; q < 3; q++) image[p + q] += (255 - image[p + q]) * 0.5;
        }
    }
    return { image, w, h };
};

export const flareReport = ({ config, run, frames }) => {
    const cfg = config.flare, { history, picture } = run, [px, py] = picture, depth = cfg.depth * Mm;
    const at = (k, q) => frames.subarray(k * (2 * px * py + (px + 1) * (py + 1)) + q * px * py, k * (2 * px * py + (px + 1) * (py + 1)) + (q === 2 ? 2 * px * py + (px + 1) * (py + 1) : (q + 1) * px * py));
    const times = history.map(s => s.time), until = times.at(-1);
    const goes = s => [s.long, s.short].map(v => v * depth / (4 * Math.PI * AU * AU) * 1e-3); // W m⁻² at Earth for the depth taken
    const peak = history.reduce((best, s) => goes(s)[0] > goes(best)[0] ? s : best, history[0]);
    const xTicks = Array.from({ length: Math.floor(until / 20) + 1 }, (_, k) => 20 * k);

    // GOES
    const fluxes = history.map(goes), lo = Math.min(...fluxes.flat().filter(v => v > 0)), hi = Math.max(...fluxes.flat());
    const goesChart = chart({
        x: { min: 0, max: until, ticks: xTicks, format: v => String(v), label: 'time, s' },
        y: { min: 10 ** Math.floor(Math.log10(lo)), max: 10 ** Math.ceil(Math.log10(hi)), log: true, ticks: logTicks(10 ** Math.floor(Math.log10(lo)), 10 ** Math.ceil(Math.log10(hi))), format: v => format(v, 1), label: 'flux at Earth, W m⁻²' },
        series: [{ name: '1–8 Å', slot: 1, points: history.map((s, k) => [s.time, fluxes[k][0]]) }, { name: '0.5–4 Å', slot: 2, points: history.map((s, k) => [s.time, fluxes[k][1]]) }],
        labels: [['A', 1e-8], ['B', 1e-7], ['C', 1e-6], ['M', 1e-5], ['X', 1e-4]].filter(([, v]) => v >= lo && v <= hi * 10).map(([text, v]) => ({ x: until, y: v, text, anchor: 'end', dx: -4, dy: -4, kind: 'direct muted' })),
        hover: { columns: history.map((s, k) => ({ x: s.time, rows: [[null, `t = ${s.time.toFixed(0)} s`, ''], [1, format(fluxes[k][0]), '1–8 Å'], [2, format(fluxes[k][1]), '0.5–4 Å'], [null, goesClass(fluxes[k][0]), 'class']] })) },
        label: 'GOES fluxes in time',
    });
    const tTop = Math.max(...history.map(s => s.Tmax)) / 1e6;
    const tempChart = chart({
        x: { min: 0, max: until, ticks: xTicks, format: v => String(v), label: 'time, s' },
        y: { min: 0, max: Math.ceil(tTop / 5) * 5, ticks: Array.from({ length: Math.ceil(tTop / 5) + 1 }, (_, k) => 5 * k), format: v => String(v), label: 'temperature, MK' },
        series: [{ name: 'hottest', slot: 1, points: history.map(s => [s.time, s.Tmax / 1e6]) }, { name: 'GOES ratio', slot: 2, points: history.map(s => [s.time, s.goesT / 1e6]) }],
        hover: { columns: history.map(s => ({ x: s.time, rows: [[null, `t = ${s.time.toFixed(0)} s`, ''], [1, (s.Tmax / 1e6).toFixed(1), 'hottest, MK'], [2, (s.goesT / 1e6).toFixed(1), 'GOES ratio, MK']] })) },
        label: 'temperatures in time',
    });
    // reconnection: the flux through the principal X point and its rate in units of B₀ v_A (B₀ and the starting density at the X point)
    const vA = cfg.field / Math.sqrt(4 * Math.PI * 1.67262192e-24 * (run.densityAtX ?? cfg.corona.density));
    const over = key => history.slice(1, -1).map((s, k) => [s.time, (history[k + 2][key] - history[k][key]) / (history[k + 2].time - history[k].time) / (cfg.field * vA)]); // over the outputs either side
    const rate = over('flux'), followed = history.every(s => Number.isFinite(s.resistive)), given = followed ? over('resistive') : []; // (runs from before 2026-12-26 did not follow what the resistivity gives)
    const rTop = Math.max(0.01, ...rate.map(r => r[1]), ...history.map(s => s.plasmoids / 100)); // (the dots of the plasmoids too)
    const rateChart = chart({
        x: { min: 0, max: until, ticks: xTicks, format: v => String(v), label: 'time, s' },
        y: { min: Math.min(0, ...rate.map(r => r[1])), max: rTop * 1.1, ticks: ticks(rTop * 1.1), format: v => String(v), label: 'reconnection rate, B₀ v_A' },
        series: [{ name: 'rate', slot: 1, points: rate }, ...(followed ? [{ name: 'by the resistivity', slot: 2, points: given }] : []), { name: 'plasmoids / 100', slot: 3, points: history.map(s => [s.time, s.plasmoids / 100]), dots: true, dotsOnly: true }],
        hover: { columns: history.slice(1, -1).map((s, k) => ({ x: rate[k][0], rows: [[null, `t = ${rate[k][0].toFixed(1)} s`, ''], [1, rate[k][1].toFixed(4), 'rate'], ...(followed ? [[2, given[k][1].toFixed(4), 'by the resistivity']] : []), [3, String(s.plasmoids), 'plasmoids'], [null, (s.flux).toExponential(2), 'flux, Mx cm⁻¹']] })) },
        label: 'the rate of reconnection and the plasmoids',
    });
    const vTop = Math.max(...history.map(s => Math.max(s.up, -s.down, s.evaporation)));
    const speedChart = chart({
        x: { min: 0, max: until, ticks: xTicks, format: v => String(v), label: 'time, s' },
        y: { min: 0, max: Math.ceil(vTop / 500) * 500, ticks: Array.from({ length: Math.ceil(vTop / 500) + 1 }, (_, k) => 500 * k), format: v => String(v), label: 'speed, km/s' },
        series: [{ name: 'upward outflow', slot: 1, points: history.map(s => [s.time, s.up]) }, { name: 'downward outflow', slot: 2, points: history.map(s => [s.time, -s.down]) },
            { name: 'evaporation', slot: 3, points: history.map(s => [s.time, s.rising ?? s.evaporation]) }],
        hover: { columns: history.map(s => ({ x: s.time, rows: [[null, `t = ${s.time.toFixed(0)} s`, ''], [1, s.up.toFixed(0), 'up'], [2, (-s.down).toFixed(0), 'down'], [3, (s.rising ?? s.evaporation).toFixed(0), 'evaporation, mass-weighted'], [null, s.evaporation.toFixed(0), 'evaporation, fastest']] })) },
        label: 'outflows and evaporation',
    });
    const parts = [['magnetic energy released', 1, s => history[0].magnetic - s.magnetic], ['heat gained', 2, s => s.thermal - history[0].thermal], ['kinetic energy', 3, s => s.kinetic - history[0].kinetic]];
    const eTop = Math.max(...history.flatMap(s => parts.map(([, , f]) => f(s))));
    const energyChart = chart({
        x: { min: 0, max: until, ticks: xTicks, format: v => String(v), label: 'time, s' },
        y: { min: Math.min(0, ...history.flatMap(s => parts.map(([, , f]) => f(s)))), max: eTop * 1.05, ticks: ticks(eTop * 1.05), format: v => format(v, 2), label: 'energy per cm along z, erg cm⁻¹' },
        series: parts.map(([name, slot, f]) => ({ name, slot, points: history.map(s => [s.time, f(s)]) })),
        hover: { columns: history.map(s => ({ x: s.time, rows: [[null, `t = ${s.time.toFixed(0)} s`, ''], ...parts.map(([name, slot, f]) => [slot, format(f(s)), name])] })) },
        label: 'energies in time',
    });
    // the emission measure over temperature at four times (kept by runs from 2026-12-22 on), above 0.1 MK and down to a millionth
    // of its peak
    const demPicks = history[0].dem ? [0.25, 0.5, 0.75, 1].map(f => history.reduce((best, s, k) => Math.abs(s.time - f * until) < Math.abs(history[best].time - f * until) ? k : best, 0)) : [];
    const demCurve = s => s.dem.map((v, b) => [demBins.lo + (b + 0.5) * demBins.width, v * depth]).filter(([x, y]) => x >= 5 && y > 0);
    const demTop = Math.max(1, ...demPicks.flatMap(k => demCurve(history[k]).map(p => p[1]))), demLow = demTop * 1e-6;
    const demChart = demPicks.length ? chart({
        x: { min: 5, max: 8, ticks: [5, 5.5, 6, 6.5, 7, 7.5, 8], format: v => String(v), label: 'log₁₀ T' },
        y: { min: 10 ** Math.floor(Math.log10(demLow)), max: 10 ** Math.ceil(Math.log10(demTop)), log: true, ticks: logTicks(10 ** Math.floor(Math.log10(demLow)), 10 ** Math.ceil(Math.log10(demTop))), format: v => format(v, 1), label: `emission measure per ${demBins.width} dex, cm⁻³` },
        series: demPicks.map((k, q) => ({ name: `t = ${history[k].time.toFixed(0)} s`, slot: q + 1, points: demCurve(history[k]).filter(p => p[1] >= demLow) })),
        label: 'the emission measure over temperature',
    }) : '';

    // the maps at five times
    const asked = cfg.view ?? { x: 30, y: 80 }, view = { ...asked, y: Math.min(asked.y, cfg.height) }, picks = [0, 0.25, 0.5, 0.75, 1].map(f => history.reduce((best, s, k) => Math.abs(s.time - f * until) < Math.abs(history[best].time - f * until) ? k : best, 0));
    const step = (cfg.field * cfg.sheet * Mm * Math.log(Math.cosh(cfg.width / 2 / cfg.sheet))) / 25;
    const panels = (q, stops, range) => picks.map(k => { const { image, w, h } = map(at(k, q), at(k, 2), picture, cfg, view, stops, range, step); return `<div class="panel"><h3>t = ${history[k].time.toFixed(0)} s</h3><img class="map" alt="" src="${dataUri(png(w, h, image))}"></div>`; }).join('');

    // the numbers against others
    const after = history.filter(s => s.time > cfg.trigger.until && s.principal), median = key => { const v = after.map(s => s[key]).sort((a, b) => a - b); return v[Math.floor(v.length / 2)]; };
    const heights = after.map(s => s.principal).sort((a, b) => a - b), share = followed && after.length > 1 ? (after.at(-1).resistive - after[0].resistive) / (after.at(-1).flux - after[0].flux) : null;
    // the hottest plasma below the principal X point (the downward jet, the termination shock, the loops: where Ruan et al. measure
    // theirs, and away from the top, where the upward jet piles up); for runs that did not measure it from the pictures (means over
    // blocks of cells on grids over 512)
    let tmax = 0;
    history.forEach((s, k) => { if (s.Tbelow !== undefined) { tmax = Math.max(tmax, s.Tbelow); return; } const T = at(k, 0), top = s.principal ?? cfg.height; for (let j = 0; j < py && (j + 0.5) * cfg.height / py < top; j++) for (let i = 0; i < px; i++) tmax = Math.max(tmax, 10 ** T[j * px + i]); });
    const xHeight = heights.length ? heights[Math.floor(heights.length / 2)] : cfg.trigger.height, n0 = run.densityAtX ?? cfg.corona.density;
    const ys = 3e7 * (cfg.field / 50) ** (6 / 7) * (n0 / 1e9) ** (-1 / 7) * (xHeight * Mm / 1e9) ** (2 / 7);
    const rows = [
        ['Hottest plasma below the X point', `${(tmax / 1e6).toFixed(1)} MK`, '30 MK below the termination shock', `Yokoyama & Shibata: T_max ≈ ${(ys / 1e6).toFixed(0)} MK for B = ${cfg.field} G, n₀ = ${format(n0, 2)} cm⁻³ and L = ${xHeight.toFixed(0)} Mm, the median height of the X point`],
        ['Flare temperature (GOES ratio)', `${(peak.goesT / 1e6).toFixed(1)} MK at the peak`, 'loops ~20 MK; SXR spectrum 17 MK', `T ≈ T_max/3 ≈ ${(ys / 3e6).toFixed(0)} MK (Shibata & Yokoyama 2002)`],
        ...(share === null ? [] : [['Reconnected by the resistivity', `${(100 * share).toFixed(0)}% of the flux after the trigger`, 'not given', 'the rest is the work of the grid']]),
        ...(after.length && after[0].mach !== undefined ? [['Inflow beside the X point', `${median('inflow').toFixed(0)} km/s, ${median('mach').toFixed(3)} of the Alfvén speed there (medians after the trigger)`, '—', 'mostly 0.01–0.07 of an Alfvén speed, uncertain by factors of a few to 50 (Isobe et al. 2005; Narukage & Shibata 2006), but 0.20 falling to 0.055 in one flare (Takasao et al. 2012)']] : []),
        ['Reconnection outflows', `${Math.max(...history.map(s => s.up)).toFixed(0)} up, ${Math.max(...history.map(s => -s.down)).toFixed(0)} down (km/s)`, 'up to 1600 km/s', ''],
        ['Evaporation', `${Math.max(...history.map(s => s.rising ?? 0)).toFixed(0)} km/s mass-weighted at most, the fastest ${Math.max(...history.map(s => s.evaporation)).toFixed(0)}`, '~500 km/s, n ~ 10¹⁰ cm⁻³', 'blueshifts of 100–400 km/s in Fe XXIII–XXIV (Milligan & Dennis 2009)'],
        ['Loop density (over 5 MK)', `${format(Math.max(...history.map(s => s.loopDensity)), 2)} cm⁻³`, '~10¹⁰ cm⁻³', '10¹⁰–10¹¹ cm⁻³ in flare loops'],
        ['GOES peak', `${goesClass(goes(peak)[0])} at ${peak.time.toFixed(0)} s for ${cfg.depth} Mm along z${history[0].dem ? `; ${goesClass(goes(xraysContinuum(peak))[0])}` : ''} by the continuum alone`, '—', 'Druett et al. 2024, by the continuum alone: B1.5–M2.3 for B₀ = 20–65 G, 100 Mm along z'],
        ['Plasmoids along the sheet', `up to ${Math.max(...history.map(s => s.plasmoids))}`, '—', 'Druett et al. 2024: in the stronger flares'],
    ];
    const table = `<div class="scroll"><table><thead><tr><th class="text">Quantity</th><th class="text">This model</th><th class="text">Ruan et al. 2020</th><th class="text">Scaling laws, other models, observations</th></tr></thead><tbody>${rows.map(r => `<tr>${r.map(c => `<td class="text wrap">${escape(c)}</td>`).join('')}</tr>`).join('')}</tbody></table></div>`;

    const body = `<header><h1>The standard flare in 2.5D</h1><p>A vertical force-free current sheet of ${cfg.field} G over a chromosphere, in ${cfg.corona ? 'a corona that conduction shapes' : `the corona that a line of its field has by ${described(config.heating)}, or comes nearest to where it can have none`}, its reconnection set off by a blob of resistivity at ${cfg.trigger.height} Mm${reconnecting(cfg) ? `, with ${reconnecting(cfg)}` : ' and left to the grid after it'}; Spitzer conduction
        along the field, optically thin losses, gravity, in a box of ${cfg.width} × ${run.cells[1] > cfg.cells[1] ? cfg.reach : cfg.height} Mm${cfg.sides === 'wall' ? ' between walls' : ''} on ${run.cells.join(' × ')} cells (${cfg.columns ? `${(cfg.columns.cell * 1000).toFixed(0)} km wide at the sheet, wider away from it, and ${(cfg.height / cfg.cells[1] * 1000).toFixed(0)} km tall` : `${(cfg.width / run.cells[0] * 1000).toFixed(0)} km`}${run.cells[1] > cfg.cells[1] ? `, taller and taller above ${cfg.height} Mm` : ''}) for ${until.toFixed(0)} s,
        ${run.steps} steps in ${run.gpu.toFixed(0)} s on the GPU. After Ruan, Xia &amp; Keppens (2020), without their electron beams${cfg.anomalous && !cfg.anomalous.thickness ? '' : ' and with another resistivity'}.</p></header>
        ${figure('Against others', 'The flare\'s numbers against the model of Ruan et al. (2020), the scaling laws of Yokoyama &amp; Shibata and observations', '', table)}
        ${figure('Temperature', `log₁₀ T from 5.8 (black: 0.6 MK and below) to 7.7 (white: 50 MK), the field lines in white, |x| ≤ ${view.x} Mm, y ≤ ${view.y} Mm`, `<div class="panels">${panels(0, hot, [5.8, 7.7])}</div>`)}
        ${figure('Density', 'log₁₀ n from 8.5 (dark blue) to 11.5 (yellow), cm⁻³', `<div class="panels">${panels(1, viridis, [8.5, 11.5])}</div>`)}
        <div class="pair">
        ${figure('GOES', `The two channels at Earth, as GOES 15 reads a plasma of photospheric abundances, for ${cfg.depth} Mm along the sheet`, `${legend([['line s1', '1–8 Å'], ['line s2', '0.5–4 Å']])}${goesChart}`)}
        ${figure('Temperatures', 'The hottest plasma and the temperature of the ratio of the two channels', `${legend([['line s1', 'hottest'], ['line s2', 'GOES ratio']])}${tempChart}`)}
        ${figure('Reconnection', `The rate at the principal X point, dΦ/dt over B₀ v_A (v_A of ${format(vA / 1e5, 3)} km/s at the starting density there); ${followed ? 'below it what the resistivity gives of it, the rest being the grid\'s; ' : ''}dots: the plasmoids along the sheet, a hundredth of their number`, `${legend([['line s1', 'rate'], ...(followed ? [['line s2', 'by the resistivity']] : []), ['dot s3', 'plasmoids / 100']])}${rateChart}`)}
        ${figure('Outflows and evaporation', 'The fastest flows along the sheet (within 1 Mm), and the evaporation: the mass-weighted mean of the upflows faster than 50 km/s in plasma over 2 MK between 3 and 15 Mm, more than 1 Mm from the sheet', `${legend([['line s1', 'upward outflow'], ['line s2', 'downward outflow'], ['line s3', 'evaporation']])}${speedChart}`)}
        ${figure('Energies', 'The magnetic energy released and where it went, per cm along the sheet', `${legend(parts.map(([name, slot]) => [`line s${slot}`, name]))}${energyChart}`)}
        ${demChart ? figure('Emission measure', `Its distribution over temperature, for ${cfg.depth} Mm along the sheet: any instrument's response turns it into a flux`, `${legend(demPicks.map((k, q) => [`line s${q + 1}`, `t = ${history[k].time.toFixed(0)} s`]))}${demChart}`) : ''}
        </div>`;
    return page('Flare', body);
};

// the video: the temperature map with the field lines at every frame, labelled with the time
export const writeVideo = async (dir, { config, run, frames }) => {
    const cfg = config.flare, { history, picture } = run, [px, py] = picture, view = cfg.view ?? { x: 30, y: 80 };
    const per = 2 * px * py + (px + 1) * (py + 1), step = (cfg.field * cfg.sheet * Mm * Math.log(Math.cosh(cfg.width / 2 / cfg.sheet))) / 25;
    const first = map(frames.subarray(0, px * py), frames.subarray(2 * px * py, per), picture, cfg, view, hot, [5.8, 7.7], step);
    const w = first.w - first.w % 2, h = first.h - first.h % 2, video = encoder(join(dir, 'flare.mp4'), w, h, 8), frame = Buffer.alloc(3 * w * h);
    for (let k = 0; k < history.length; k++) {
        const { image, w: iw } = map(frames.subarray(k * per, k * per + px * py), frames.subarray(k * per + 2 * px * py, (k + 1) * per), picture, cfg, view, hot, [5.8, 7.7], step);
        for (let y = 0; y < h; y++) image.copy(frame, 3 * y * w, 3 * y * iw, 3 * (y * iw + w));
        write(frame, w, `t = ${history[k].time.toFixed(0)} s`, 8, 8, 2);
        await video.frame(frame);
    }
    await video.close();
};

export const writeReport = async dir => {
    const config = JSON.parse(readFileSync(join(dir, 'config.json'), 'utf8')), run = JSON.parse(readFileSync(join(dir, 'history.json'), 'utf8'));
    for (const s of run.history) Object.assign(s, xrays(s));
    const b = readFileSync(join(dir, 'frames.bin')), frames = new Float32Array(b.buffer.slice(b.byteOffset, b.byteOffset + b.byteLength));
    if (run.history.every(s => s.time === 0)) run.history.forEach((s, k) => { s.time = k * config.flare.every; }); // (the first runs kept no time)
    writeFileSync(join(dir, 'report.html'), flareReport({ config, run, frames }));
    await writeVideo(dir, { config, run, frames });
};

if (import.meta.url === pathToFileURL(process.argv[1]).href) await writeReport(process.argv[2]);
