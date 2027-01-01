import { readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { chart, escape, format } from './charts.js';
import { Rsun } from './constants.js';
import { encoder } from './encoder.js';
import { write } from './font.js';
import { described } from './heating.js';
import { figure, legend, page } from './page.js';
import { png } from './png.js';
import { linesView, timeDistance } from './prominence-views.js';
import { pieces } from './supply.js';

// The page of a prominence run (stage 4): what the plasma did along the lines — the cool gas that came up into them or condensed in them,
// threads that stay in dips, blobs that fall, their masses, lengths and speeds, the cycles of evaporation and condensation — against Luna,
// Karpen & DeVore (2012) and observations; the condensed mass in time, the lines over the Sun at the end, and the temperature along chosen lines in
// time. `node src/prominence-report.js runs/<start>-prominence` draws it again from the files of a run

const dataUri = buffer => `data:image/png;base64,${buffer.toString('base64')}`;
const mp = 1.67262192e-24, thread = Math.PI * 1e7 ** 2; // the cross-section of a thread 200 km across (cm²)

// what each line did. Its condensations are followed from sample to sample: one is the same as one of the sample before if it
// lies within `reach` (Mm, and half of where its speed could have carried it) of where that one was or was heading; each keeps its
// birth, its speeds and, once gone (fallen into a chromosphere or merged), its death. A thread: one alive at the end and two hours
// old or more; a blob: one that died. A cycle: from a corona without condensations to the next condensation; its period, the mean
// time between such starts where no thread stays. And the condensed mass in time
export const summarize = ({ lines }, reach = 10) => lines.map(line => {
    const samples = line.samples, gone = [], starts = [];
    let alive = [], last = 0;
    for (const { t, condensations } of samples) {
        const taken = new Set(), dt = (t - last) * 3600;
        if (condensations.length && !alive.length) starts.push(t);
        const next = condensations.map(([at, length, cold, coolest, speed, never = null, mass = cold]) => { // (mass: with its edges)
            let best = null, gap = Infinity;
            for (const c of alive) {
                if (taken.has(c)) continue;
                const d = Math.min(Math.abs(c.at - at), Math.abs(c.at + c.speed * dt / 1e3 - at));
                if (d < reach + 0.5 * Math.abs(c.speed) * dt / 1e3 && d < gap) { gap = d; best = c; }
            }
            if (best) taken.add(best);
            return { at, length, mass, speed, never, born: best ? best.born : t, speeds: [...(best ? best.speeds : []), Math.abs(speed)] };
        });
        for (const c of alive) if (!taken.has(c)) gone.push({ ...c, died: t });
        alive = next;
        last = t;
    }
    const end = samples.at(-1).t, threads = alive.filter(c => end - c.born >= 2), births = [...gone, ...alive].map(c => c.born).sort((a, b) => a - b);
    return { first: births[0] ?? null, births, threads, blobs: gone, holds: threads.length > 0, mass: samples.map(s => s.condensations.reduce((m, c) => m + (c[6] ?? c[2]), 0)),
        period: !threads.length && starts.length >= 2 ? (starts.at(-1) - starts[0]) / (starts.length - 1) : null, cycles: starts.length };
});

const median = list => { const s = [...list].sort((a, b) => a - b); return s.length ? (s[(s.length - 1) >> 1] + s[s.length >> 1]) / 2 : NaN; };
const range = list => list.length ? `${format(Math.min(...list))}–${format(Math.max(...list))}` : '—';
const typical = (list, unit = '', scale = 1) => list.length ? `${format(median(list) / scale)}${unit} (${range(list.map(v => v / scale))})` : '—';

export const prominenceReport = ({ config, history, pictures, final, seconds }) => {
    const cfg = config.prominence, { lines } = history, samples = lines[0].samples.length, points = cfg.points, cool = cfg.cool;
    const summary = summarize(history), hours = cfg.hours, own = cfg.heating; // a heating of the run's own, or the law
    // the final state of each line: its points, temperatures, densities and speeds; the threads in it (runs under `cool` off the
    // chromospheres): their length, mean density and mass for a thread 200 km across
    let offset = 0;
    const ends = lines.map(line => {
        const c = line.cells, xyz = final.subarray(offset, offset + 3 * c), T = final.subarray(offset + 3 * c, offset + 4 * c);
        const n = final.subarray(offset + 4 * c, offset + 5 * c), v = final.subarray(offset + 5 * c, offset + 6 * c);
        offset += 6 * c;
        const threads = pieces(T, cool, 0.2 * T.reduce((a, b) => Math.max(a, b), 0)).map(({ from, to, first, last }) => { // (the share of the hottest up to which TRAC spreads their edges)
            let sum = 0, column = 0;
            for (let i = from; i < to; i++) sum += n[i];
            for (let i = first; i < last; i++) column += n[i] * mp * line.ds;
            // its weight over the strongest pull that the line itself could give it, B²/2π on a unit of area
            const B = line.field?.[Math.min(points - 1, Math.max(0, Math.floor((((from + to) / 2) * line.ds - line.depth) / (line.length * 1e8) * points)))];
            return { length: (to - from) * line.ds / 1e8, density: sum / (to - from), mass: column * thread, column, B, load: B ? column * 27400 / (B * B / (2 * Math.PI)) : null };
        });
        return { xyz, T, n, v, threads };
    });
    const holding = summary.filter(s => s.holds).length, condensing = summary.filter(s => s.first !== null).length;
    const firsts = summary.filter(s => s.first !== null).map(s => s.first), periods = summary.map(s => s.period).filter(p => p !== null);
    const longest = ends.filter((e, q) => summary[q].holds).map(e => Math.max(...e.threads.map(t => t.length), 0)).filter(x => x > 0);
    const densities = ends.flatMap(e => e.threads.filter(t => t.length > 1).map(t => t.density)), totalMass = ends.reduce((m, e, q) => m + (summary[q].holds ? e.threads.reduce((s, t) => s + t.mass, 0) : 0), 0);
    const mean = list => list.reduce((a, b) => a + b, 0) / list.length, blobs = summary.flatMap(s => s.blobs), lasting = blobs.map(b => b.died - b.born);
    const blobSpeeds = blobs.map(b => mean(b.speeds)), threadSpeeds = summary.flatMap(s => s.threads.map(t => Math.max(...t.speeds)));
    // what cool gas was brought to the lines (supply.js), and how much of the threads has come up cold and never was hot; and their corona
    // 30–60 Mm up, where cavities are measured: its temperature and density
    const brought = lines.map(l => l.supply).filter(Boolean), stayed = summary.flatMap(s => s.threads.filter(t => t.never !== null).map(t => t.never)), high = ends.map((e, q) => { let n = 0, T = 0, count = 0; for (let i = 0; i < e.T.length; i++) { const h = (Math.hypot(e.xyz[3 * i], e.xyz[3 * i + 1], e.xyz[3 * i + 2]) - 1) * Rsun / 1e8; if (h > 30 && h < 60 && e.T[i] > 5e5) { n += e.n[i]; T += e.T[i]; count++; } } return count ? { n: n / count, T: T / count } : null; }).filter(Boolean);
    const asked = lines.filter(l => l.exchange?.steady && l.dip >= 1), given = asked.filter(l => l.exchange.rests !== null).map(l => l.exchange.gain);
    const dipped = lines.filter((l, q) => summary[q].holds && l.dip >= 1).length, dips = lines.filter(l => l.dip >= 1).length, loads = ends.flatMap((e, q) => summary[q].holds ? e.threads.filter(t => t.length > 1 && t.load !== null) : []);
    // the mass the filaments would hold if the dips of each (stage 3) were filled with threads of the median density, 0.1–10% of the volume
    const volumes = new Map(lines.filter(l => l.volume).map(l => [l.filament, l.volume * Rsun ** 3])), filled = [...volumes.values()].reduce((a, b) => a + b, 0) * median(densities) * mp;

    const numbers = `<table><thead><tr><th class="text">This model</th><th class="text">Value</th><th class="text">Elsewhere</th></tr></thead><tbody>${[
        ...(own ? [] : [['Lines that have a steady state under the law and would stay without cool gas', `${lines.filter(l => l.steady).length} of ${lines.length}`, 'what makes some dips fill and others stay empty is not known; at any hour filaments lie over 2–15% of the length of the inversion lines (Karachik & Pevtsov 2014)']]),
        ...(brought.length ? [['Cool gas brought to them', brought[0].kind === 'lifted' ? `${format(brought[0].brought * 1e5)} × 10⁻⁵ g cm⁻² of each line, in its dip from the start (at its top where it has none)` : `${typical(brought.map(b => b.brought), ' × 10⁻⁵ g cm⁻²', 1e-5)} of one foot of each, in ${typical(brought.map(b => b.streams))} streams`, brought[0].kind === 'lifted' ? '(2–5) × 10⁻⁵, by our estimate from its thread of 15 Mm, in a model that throws it up (Huang et al. 2021)' : '53 streams seen within 69 hours at one foot of a filament as it grew (Sun et al. 2023): as many an hour, as fast and as long']] : []),
        [brought.length ? 'Lines with cool gas off their feet at some time' : 'Lines that condense', `${condensing} of ${lines.length}`, 'all 125 tubes of Luna, Karpen & DeVore (2012) condense'],
        ['Heat up the feet of the lines', lines[0].flux ? `${typical(lines.flatMap(l => l.flux), ' × 10⁵ erg cm⁻² s⁻¹', 1e5)}` : '—', 'the quiet Sun loses 3 × 10⁵, active regions 10⁷ (Withbroe & Noyes 1977); 10⁷ at the feet of Luna et al. (2012)'],
        ...(brought.length ? [] : [['First condensation', typical(firsts, ' h'), '2 h in the first tubes, 3 h in a deep dip (Luna et al. 2012)']]),
        ['Lines holding a thread at the end (cool gas 2 h old or more)', `${holding} of ${lines.length}: ${dipped} of the ${dips} with a dip of 1 Mm or more, ${holding - dipped} of the others`, '47 of 125, all in deep dips (Luna et al. 2012); nearly horizontal lines hold extended condensations too (Karpen et al. 2006)'],
        ...(stayed.length && brought.length ? [['Share of the threads that came up cold and never was hot', typical(stayed, '%', 0.01), '58–82% and 59–67% in two runs of a box that heats itself (Zessner et al. 2026)']] : []),
        ...(asked.length ? [[`Dips where a thread of ${format((cfg.lifted?.column ?? 3e-5) * 1e5)} × 10⁻⁵ g cm⁻² could lie, by the steady states of its two sides`, `${given.length} of ${asked.length}${given.length < asked.length ? '; out of the others the uneven pressure of the two sides pushes it over the rim' : ''}`, 'where the feet are heated unevenly only slopes steeper than a critical one keep a condensation (Karpen et al. 2003; Luna et al. 2012)']] : []),
        ...(given.length ? [['What it gains there from the corona, or loses to it, in a day', `${typical(given, ' × 10⁻⁵ g cm⁻²', 1e-5)}`, 'under waves a thread loses 1.1 × 10⁻⁵ a day (Yoshihisa et al. 2025), under heat left within 130 Mm it gains 4.8 (Xia et al. 2011); one prominence over an active region renewed all of its gas within some 1.5 h, by the mass and the drainage of Liu, Berger & Low (2012)']] : []),
        ...(high.length ? [['The corona along the lines 30–60 Mm up: temperature, density', `${typical(high.map(h => h.T), ' MK', 1e6)}; ${typical(high.map(h => h.n), ' × 10⁸ cm⁻³', 1e8)}`, 'in the cavities about prominences 1.4–1.7 MK (Kucera et al. 2012; Reeves et al. 2012), (0.6–1.2) × 10⁸ cm⁻³ at 35 Mm (Reeves et al. 2012)']] : []),
        ['Length of their longest thread at the end', typical(longest, ' Mm'), 'threads 26–57 Mm long at most after 28 h, 37 Mm on average (Luna et al. 2012); 5–40 Mm observed (Lin et al. 2005)'],
        ['Density of the cool gas', densities.length ? `${format(median(densities) / 1e10)}×10¹⁰ cm⁻³ (median)` : '—', '10¹⁰–10¹¹ cm⁻³ in prominences (Labrosse et al. 2010)'],
        ['Temperature of the cool gas', `${format(cfg.chromosphere.temperature)} K, the floor of the model`, '7000–9000 K in the cores of prominences'],
        ['Blobs (cool gas that fell, passed through or merged): their lives and mean speeds', blobs.length ? `${blobs.length}; ${typical(lasting, ' h')}; ${typical(blobSpeeds, ' km/s')}` : '—', 'blobs 17–92 km/s, 51 on average (Luna et al. 2012); 10–70 km/s in coronal rain (Antolin et al. 2015)'],
        ['Threads: the fastest each moved', threadSpeeds.length ? typical(threadSpeeds, ' km/s') : '—', 'threads swing about the bottoms of dips (Luna et al. 2012); counterstreaming at 5–20 km/s observed (Zirker et al. 1998)'],
        ...(brought.length ? [] : [['Period of the cycles of evaporation and condensation where no thread stays', periods.length ? `${format(median(periods))} h (${range(periods)}), ${periods.length} lines` : '—', '2.5–18 h, longer in longer tubes (Luna et al. 2012); 3–16 h in EUV pulsations (Froment et al. 2015)']]),
        ['Mass of the threads along their lines, on a unit of area', loads.length ? `${typical(loads.map(t => t.column), ' × 10⁻⁵ g cm⁻²', 1e-5)}` : '—', '(1–11) × 10⁻⁵ in threads fitted to the Lyman lines of prominences, in 4–7 G (Gunár et al. 2011; Berlicki et al. 2011)'],
        ['Weight of the threads over the strongest pull of their own line, B²/2π', loads.length ? `${typical(loads.map(t => t.load))}; under 0.25 for ${loads.filter(t => t.load < 0.25).length}, under 1 for ${loads.filter(t => t.load < 1).length} of ${loads.length}, in ${typical(loads.map(t => t.B), ' G')}` : '—', 'at 0.25 a line bends under them (Zhou et al. 2018), where it gives way is not known; fields of 3–15 G in quiescent prominences (Mackay et al. 2010)'],
        ['Mass of the threads at the end, each 200 km across', `${format(totalMass)} g`, '10¹⁴ g for 125 tubes (Luna et al. 2012)'],
        ['Mass of the filaments, their dips (stage 3) filled 0.1–10% with threads of that density', volumes.size && densities.length ? `${format(0.001 * filled)}–${format(0.1 * filled)} g for ${volumes.size} filaments` : '—', '10¹⁴–2×10¹⁵ g for a whole prominence, filling factors 0.001–0.1 (Labrosse et al. 2010)'],
    ].map(([a, b, c]) => `<tr><td class="text">${escape(a)}</td><td class="text">${escape(b)}</td><td class="text muted wrap">${escape(c)}</td></tr>`).join('')}</tbody></table>`;

    // the condensed mass and the number of condensations in time, summed over the lines
    const times = lines[0].samples.map(s => s.t), xAxis = { min: 0, max: hours, ticks: Array.from({ length: Math.floor(hours / 2) + 1 }, (_, q) => 2 * q), format: v => v.toFixed(0), label: cfg.heating ? 'Hours after the heating of the feet comes on' : 'Hours' };
    const massSum = times.map((t, k) => [t, summary.reduce((m, s) => m + s.mass[k], 0) * 1e4]), countSum = times.map((t, k) => [t, lines.reduce((m, l) => m + l.samples[k].condensations.length, 0)]);
    const topMass = Math.max(1e-9, ...massSum.map(p => p[1])), topCount = Math.max(1, ...countSum.map(p => p[1]));
    const massChart = chart({ width: 560, height: 300, x: xAxis, y: { min: 0, max: topMass * 1.1, ticks: [0, topMass / 2, topMass].map(v => +v.toPrecision(2)), format: v => format(v), label: 'Cool gas, 10⁻⁴ g cm⁻² of foot' },
        series: [{ name: 'cool', slot: 1, points: massSum }] });
    const countChart = chart({ width: 560, height: 300, x: xAxis, y: { min: 0, max: topCount * 1.1, ticks: [0, Math.round(topCount / 2), topCount], format: v => v.toFixed(0), label: 'Pieces of cool gas' },
        series: [{ name: 'condensations', slot: 3, points: countSum }] });
    const firstChart = chart({ width: 560, height: 300, x: { min: 0, max: cfg.longest, ticks: [0, 200, 400, 600].filter(v => v <= cfg.longest), format: v => v.toFixed(0), label: 'Length of the line, Mm' },
        y: { min: 0, max: hours, ticks: xAxis.ticks.filter(v => v % 4 === 0), format: v => v.toFixed(0), label: 'Hours' },
        series: [{ name: 'first condensation', slot: 2, dots: true, dotsOnly: true, points: lines.map((l, q) => [l.length, summary[q].first]).filter(p => p[1] !== null) },
            { name: 'period', slot: 4, dots: true, dotsOnly: true, points: lines.map((l, q) => [l.length, summary[q].period]).filter(p => p[1] !== null) }] });

    // the lines over the Sun at the end, the largest filament seen on the disk and then at the limb
    const views = config.friction?.views ?? { size: 432, inclination: 83 }, size = 520, draw = linesView({ size, scale: 0.42 * size, inclination: views.inclination });
    const counts = new Map();
    for (const l of lines) counts.set(l.filament, (counts.get(l.filament) ?? 0) + 1);
    const main = lines.find(l => l.filament === [...counts].sort((a, b) => b[1] - a[1])[0][0]), drawn = ends.map(e => ({ xyz: e.xyz, T: e.T }));
    const onDisk = dataUri(png(size, size, draw(drawn, -main.longitude, cool))), atLimb = dataUri(png(size, size, draw(drawn, -main.longitude + Math.PI / 2, cool)));
    const mine = ends.filter((e, q) => lines[q].filament === main.filament), focus = [0, 1, 2].map(c => mine.reduce((sum, e) => sum + e.xyz[3 * Math.floor(e.T.length / 2) + c], 0) / mine.length);
    const close = dataUri(png(size, size, draw(drawn, -main.longitude + Math.PI / 2, cool, 4, focus)));

    // the temperature along chosen lines in time: those holding the most condensed mass, then those cycling most
    const byMass = summary.map((s, q) => [s.mass.at(-1), q]).sort((a, b) => b[0] - a[0]).filter(([m]) => m > 0).slice(0, 3).map(([, q]) => q);
    const byCycles = summary.map((s, q) => [s.cycles, q]).filter(([n, q]) => n >= 2 && !byMass.includes(q)).sort((a, b) => b[0] - a[0]).slice(0, 3).map(([, q]) => q);
    const diagrams = [...byMass, ...byCycles].map(q => {
        const l = lines[q], image = dataUri(png(samples, points, timeDistance(pictures, q * samples * points * 2, samples, points)));
        const plot = chart({ width: 560, height: 300, x: xAxis, y: { min: 0, max: l.length, ticks: [0, Math.round(l.length / 2), Math.round(l.length)], format: v => v.toFixed(0), label: 'Along the line, Mm' }, image });
        return figure(`Line ${q + 1}: ${format(l.length)} Mm, a dip of ${format(l.dip)} Mm`, `Filament ${l.filament + 1} at ${format(l.latitude * 180 / Math.PI)}°; the top ${format(l.top)} Mm high; B at the feet ${l.feet.map(b => format(b)).join(' and ')} G${l.through && !own ? `, ${l.through.map(b => format(b)).join(' and ')} through the surface` : ''};${own ? ` the stronger heating at the ${l.swap ? 'second' : 'first'} foot;` : ''} ${summary[q].holds ? `holds ${summary[q].threads.length > 1 ? summary[q].threads.length + ' threads' : 'a thread'}` : `cool gas came ${summary[q].cycles} times, no thread at the end`}`, plot);
    }).join('');

    const warmth = own ? `the heating of Luna, Karpen & DeVore (2012) — ${format(own.background)} erg cm⁻³ s⁻¹ everywhere and ${format(own.foot)} at one foot (${format(own.share)} of it at the other) falling off over ${own.scale} Mm —` :
        `${described(config.heating, true)}, every line starting from its steady state under it or, where it has none that lasts, from the nearest to it`;
    const header = `<header><h1>Prominence threads</h1><p>The plasma along ${lines.length} field lines through the dips of ${history.filaments} filaments of the corona of ${escape(history.from)} (day ${history.day}, year ${format(history.day / 365.25)}), each a tube in 1D: hydrodynamics along the field with gravity, conduction, optically thin radiation and ${warmth}, on cells of ${cfg.cell} km with TRAC, over ${cfg.chromosphere.depth} Mm of chromosphere at ${format(cfg.chromosphere.temperature)} K under each foot, for ${hours} hours${brought.length ? `. ${brought[0].kind === 'lifted' ? 'Each has cool gas in its dip, or at its top where it has none, from the start, as if it had come up there with the field' : 'Cool gas streams up one foot of each, as it was seen to at a filament that grew'} (<code>supply.js</code>)` : ''}; ${seconds ? `${format(seconds / 60)} min on ${cfg.workers} threads` : ''}.</p></header>`;
    const body = [header,
        figure('The numbers', 'Cool gas: under ' + format(cool) + ' K, off the chromospheres. Each piece of it followed from sample to sample: a thread lives two hours or more to the end, a blob falls or merges', numbers),
        figure('Cool gas', 'Summed over the lines, per cm² of the first foot of each', massChart + countChart),
        ...(brought.length ? [] : [figure('When the lines condense', legend([['dot s2', 'first condensation'], ['dot s4', 'period of the cycles where no thread stays']]), firstChart)]),
        figure('The lines at the end', 'Colored by temperature: the corona faint, from blue to white; the cool gas red above the limb, dark on the disk. The largest filament on the disk, at the limb, and at the limb four times closer',
            `<div class="pair"><img class="view" alt="on the disk" src="${onDisk}"><img class="view" alt="at the limb" src="${atLimb}"></div><div class="pair"><img class="view" alt="the largest filament at the limb, four times closer" src="${close}"></div>`),
        diagrams];
    return page('Prominence threads', body.join(''));
};

// prominence.mp4: a frame for each sample, the largest filament four times closer at the limb (left) and on the disk (right),
// each line drawn through the places of its pictures (T from the samples) at their points in space
export const writeVideo = async (dir, { config, history, pictures, final }) => {
    const cfg = config.prominence, { lines } = history, samples = lines[0].samples.length, points = cfg.points, size = 432;
    let offset = 0;
    const tracks = lines.map(line => { // the points of the pictures along each line: cells where[q] of the worker
        const xyz = new Float32Array(3 * points), L = line.length * 1e8;
        for (let q = 0; q < points; q++) {
            const i = Math.min(line.cells - 1, Math.max(0, Math.round(((q + 0.5) / points * L + line.depth - line.ds / 2) / line.ds)));
            for (let c = 0; c < 3; c++) xyz[3 * q + c] = final[offset + 3 * i + c];
        }
        offset += 6 * line.cells;
        return { xyz, T: new Float32Array(points) };
    });
    const counts = new Map();
    for (const l of lines) counts.set(l.filament, (counts.get(l.filament) ?? 0) + 1);
    const main = [...counts].sort((a, b) => b[1] - a[1])[0][0], mine = tracks.filter((_, q) => lines[q].filament === main);
    const focus = [0, 1, 2].map(c => mine.reduce((sum, t) => sum + t.xyz[3 * Math.floor(points / 2) + c], 0) / mine.length);
    const longitude = lines.find(l => l.filament === main).longitude, inclination = config.friction?.views?.inclination ?? 83;
    const limb = linesView({ size, scale: 0.42 * size, inclination }), disk = linesView({ size, scale: 0.42 * size, inclination });
    const video = encoder(join(dir, 'prominence.mp4'), 2 * size, size, 12), frame = Buffer.alloc(3 * 2 * size * size);
    for (let k = 0; k < samples; k++) {
        tracks.forEach((t, q) => { for (let p = 0; p < points; p++) t.T[p] = 10 ** pictures[(q * samples + k) * points * 2 + p]; });
        const left = limb(tracks, -longitude + Math.PI / 2, cfg.cool, 4, focus), right = disk(tracks, -longitude, cfg.cool, 4, focus);
        for (let y = 0; y < size; y++) {
            left.copy(frame, 3 * (y * 2 * size), 3 * y * size, 3 * (y + 1) * size);
            right.copy(frame, 3 * (y * 2 * size + size), 3 * y * size, 3 * (y + 1) * size);
        }
        write(frame, 2 * size, `${lines[0].samples[k].t.toFixed(1)} h`, 12, 12, 2);
        await video.frame(frame);
    }
    await video.close();
};

// the page and the video of a run from its files
export const writeReport = async (dir, seconds) => {
    const config = JSON.parse(readFileSync(join(dir, 'config.json'), 'utf8')), history = JSON.parse(readFileSync(join(dir, 'history.json'), 'utf8'));
    const read = name => { const b = readFileSync(join(dir, name)); return new Float32Array(b.buffer, b.byteOffset, b.byteLength / 4); };
    const pictures = read('pictures.bin'), final = read('final.bin');
    writeFileSync(join(dir, 'report.html'), prominenceReport({ config, history, pictures, final, seconds: seconds ?? history.seconds }));
    await writeVideo(dir, { config, history, pictures, final });
};

if (import.meta.url === pathToFileURL(process.argv[1]).href) await writeReport(process.argv[2]);
