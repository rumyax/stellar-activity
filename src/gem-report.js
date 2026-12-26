import { readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { chart, escape, format } from './charts.js';
import { beside } from './gem.js';
import { figure, legend, page } from './page.js';
import { png } from './png.js';

// The page of a GEM run (stage 5d): the reconnected flux in time on each grid against the resistive runs of two other codes; the
// electric field at the X line against what the resistivity alone gives there (the rest is the scheme's own reconnection); the
// energies; the current with the field lines on the finest grid. `node src/gem-report.js runs/<start>-gem` draws it again

// the resistive runs (η = 0.005, no Hall term) of two other codes: Nazarov, Rodriguez-Velasco & Tomas (2026, arXiv:2607.14286,
// Fig. 3: the points of its vector figure; finite elements with artificial resistivity) and Landinez & Lora-Clavijo (2024, Phys.
// Lett. A, arXiv:2410.06391, Fig. 3: read off its pixels to about ±0.005; 64 × 128 cells, HLLE), and the MHD run of the challenge
// itself (Birn et al. 2001, Fig. 1, read off to about ±0.03)
export const references = [
    { name: 'Nazarov et al. 2026', points: [[0, 0.1999], [0.18, 0.1986], [0.49, 0.1930], [5.67, 0.1959], [7.73, 0.2064], [9.89, 0.2172], [12.10, 0.2390], [13.87, 0.2539],
        [15.16, 0.2678], [21.08, 0.3607], [22.85, 0.3943], [25.53, 0.4457], [27.75, 0.4937], [31.02, 0.5619], [34.22, 0.6264], [35.10, 0.6474], [40, 0.7897]] },
    { name: 'Landinez & Lora-Clavijo 2024', points: [[0, 0.2], [2.5, 0.195], [5, 0.197], [7.5, 0.205], [10, 0.218], [12.5, 0.238], [15, 0.265], [17.5, 0.297], [20, 0.332],
        [22.5, 0.371], [25, 0.412], [27.5, 0.454], [29.5, 0.487]] },
    { name: 'Birn et al. 2001', points: [[0, 0.2], [10, 0.22], [15, 0.25], [20, 0.31], [25, 0.37], [30, 0.43], [39, 0.50]] },
];
// the codes of the challenge that know the motions of the ions apart from those of the electrons, read off Fig. 1 of Birn et al.
// (2001) to about ±0.03
export const collisionless = [
    { name: 'particles (Birn et al. 2001)', points: [[0, 0.2], [10, 0.26], [15, 0.54], [20, 1.94], [25, 2.86], [30, 3.21]] },
    { name: 'Hall MHD (Birn et al. 2001)', points: [[0, 0.2], [10, 0.31], [15, 0.51], [20, 1.11], [25, 2.16], [30, 3.13]] },
];
// a published curve at time t, linearly between its points
const reference = (r, t) => { const p = r.points, k = p.findIndex(q => q[0] >= t); return k < 0 ? null : k === 0 ? p[0][1] : p[k - 1][1] + (p[k][1] - p[k - 1][1]) * (t - p[k - 1][0]) / (p[k][0] - p[k - 1][0]); };

const dataUri = buffer => `data:image/png;base64,${buffer.toString('base64')}`;
// ticks from 0 to max at 1, 2 or 5 times a power of ten, about five of them
const ticks = max => {
    const raw = max / 5, e = 10 ** Math.floor(Math.log10(raw)), step = [1, 2, 5, 10].map(f => f * e).find(s => s >= raw);
    return Array.from({ length: Math.floor(max / step + 1e-9) + 1 }, (_, k) => +(k * step).toPrecision(6));
};
const magma = [[0, 0, 4], [59, 15, 112], [140, 41, 129], [222, 73, 104], [254, 159, 109], [252, 253, 191]];

// |J_z| in magma to `top`, the field lines (contours of A_z every `step`) in white over it, the separatrix (A_z of the X line) in cyan
const currentMap = ({ jz, az }, nx, ny, top, step, separatrix) => {
    const image = Buffer.alloc(3 * nx * ny), A = (i, j) => 0.25 * (az[j * (nx + 1) + i] + az[j * (nx + 1) + i + 1] + az[(j + 1) * (nx + 1) + i] + az[(j + 1) * (nx + 1) + i + 1]);
    const level = a => Math.floor(a / step), side = a => a > separatrix;
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
        const f = Math.min(Math.abs(jz[j * nx + i]) / top, 1) * (magma.length - 1), k = Math.min(Math.floor(f), magma.length - 2), w = f - k, p = 3 * ((ny - 1 - j) * nx + i);
        for (let c = 0; c < 3; c++) image[p + c] = magma[k][c] + (magma[k + 1][c] - magma[k][c]) * w;
        const a = A(i, j), right = i + 1 < nx ? A(i + 1, j) : a, up = j + 1 < ny ? A(i, j + 1) : a;
        if (side(a) !== side(right) || side(a) !== side(up)) { image[p] = 80; image[p + 1] = 220; image[p + 2] = 255; }
        else if (level(a) !== level(right) || level(a) !== level(up)) for (let c = 0; c < 3; c++) image[p + c] += (255 - image[p + c]) * 0.55;
    }
    return png(nx, ny, image);
};

export const gemReport = ({ config, history, pictures }) => {
    // the grids at the resistivity of the challenge, and the resistivities on the grid of the scan (its run at that of the challenge
    // among them)
    const cfg = config.gem, eta = cfg.resistivity, all = history.runs.map(r => ({ ...r, resistivity: r.resistivity ?? eta })), same = (a, b) => a.join() === b.join();
    const runs = all.filter(r => r.resistivity === eta), scan = cfg.scan ? all.filter(r => same(r.cells, cfg.scan.cells) && !r.resistivity.thickness).sort((a, b) => a.resistivity - b.resistivity) : [];
    const slots = [1, 2, 3, 4, 5], label = r => `${r.cells.join(' × ')}`;
    const finest = runs.at(-1), [nx, ny] = finest.cells, at = (r, t) => r.series.find(s => Math.abs(s.time - t) < 1e-9);
    const until = finest.series.at(-1).time, times = [10, 20, 30, 40].filter(t => t <= until + 1e-9);
    const top = Math.max(...runs.flatMap(r => r.series.map(s => s.flux)), ...references.flatMap(r => r.points.map(p => p[1])));
    const flux = chart({
        width: 1120, height: 420,
        x: { min: 0, max: until, ticks: [0, 10, 20, 30, 40].filter(t => t <= until), format: v => String(v), label: 'time, Ω_i⁻¹' },
        y: { min: 0, max: Math.ceil(top * 5) / 5, ticks: Array.from({ length: Math.ceil(top * 5) + 1 }, (_, k) => +(k * 0.2).toFixed(1)), format: v => v.toFixed(1), label: 'reconnected flux Ψ, B₀ d_i' },
        series: [...runs.map((r, q) => ({ name: label(r), slot: slots[q], points: r.series.map(s => [s.time, s.flux]) })),
            { name: references[0].name, slot: 'ref', points: references[0].points },
            { name: references[1].name, slot: 'ref', points: references[1].points, dots: true, dotsOnly: true }],
        hover: { columns: finest.series.filter(s => Number.isInteger(s.time)).map(s => ({ x: s.time, rows: [[null, `t = ${s.time}`, ''],
            ...runs.map((r, q) => [slots[q], at(r, s.time)?.flux.toFixed(3) ?? '–', label(r)]),
            ...references.map(ref => ['ref', reference(ref, s.time)?.toFixed(3) ?? '–', ref.name])] })) },
        label: 'reconnected flux in time on each grid and in two published runs',
    });

    // the electric field at the X line, −E_z = ∂A_X/∂t, from one output to the next, and the resistive part η|J_X| at the middle
    const fields = runs.map(r => r.series.slice(1).map((s, k) => { const p = r.series[k]; return { time: 0.5 * (p.time + s.time), total: (s.aX - p.aX) / (s.time - p.time), ohmic: -eta * 0.5 * (p.jX + s.jX) }; }));
    const fieldTop = Math.max(...fields.flat().map(f => Math.max(f.total, f.ohmic)));
    const electric = chart({
        x: { min: 0, max: until, ticks: [0, 10, 20, 30, 40].filter(t => t <= until), format: v => String(v), label: 'time, Ω_i⁻¹' },
        y: { min: Math.min(0, ...fields.flat().map(f => f.total)), max: fieldTop * 1.05, ticks: ticks(fieldTop * 1.05), format: v => String(v), label: 'electric field at the X line, B₀ V_A' },
        series: runs.flatMap((r, q) => [{ name: label(r), slot: slots[q], points: fields[q].map(f => [f.time, f.total]) },
            { name: `${label(r)}, η|J_X|`, slot: slots[q], points: fields[q].filter((_, k) => k % 2 === 0).map(f => [f.time, f.ohmic]), dots: true, dotsOnly: true }]),
        hover: { columns: fields.at(-1).map((f, k) => ({ x: f.time, rows: [[null, `t = ${f.time}`, ''], ...runs.flatMap((r, q) => [[slots[q], fields[q][k]?.total.toFixed(4) ?? '–', `${label(r)}: all`],
            [null, fields[q][k]?.ohmic.toFixed(4) ?? '–', `${label(r)}: η|J_X|`]])] })) },
        label: 'the electric field at the X line and its resistive part',
    });

    // the energies of the finest grid against their start: the magnetic energy released, the heat and the kinetic energy gained
    const first = finest.series[0], thermal = s => s.energy - s.kinetic - s.magnetic, parts = [
        ['magnetic energy released', 1, s => first.magnetic - s.magnetic], ['heat gained', 2, s => thermal(s) - thermal(first)], ['kinetic energy', 3, s => s.kinetic]];
    const energyTop = Math.max(...finest.series.map(s => first.magnetic - s.magnetic));
    const energies = chart({
        x: { min: 0, max: until, ticks: [0, 10, 20, 30, 40].filter(t => t <= until), format: v => String(v), label: 'time, Ω_i⁻¹' },
        y: { min: 0, max: energyTop * 1.05, ticks: ticks(energyTop * 1.05), format: v => String(v), label: `energy per unit length, B₀² d_i²` },
        series: parts.map(([name, slot, f]) => ({ name, slot, points: finest.series.map(s => [s.time, f(s)]) })),
        hover: { columns: finest.series.filter(s => Number.isInteger(s.time)).map(s => ({ x: s.time, rows: [[null, `t = ${s.time}`, ''], ...parts.map(([name, slot, f]) => [slot, format(f(s)), name])] })) },
        label: 'energies on the finest grid',
    });

    // the current and the field lines at the frames, |J_z| to the largest of the first frame times 1.5
    const size = nx * ny + (nx + 1) * (ny + 1), frames = history.frames.map((t, k) => ({ t, jz: pictures.subarray(k * size, k * size + nx * ny), az: pictures.subarray(k * size + nx * ny, (k + 1) * size) }));
    const jTop = 1.5 * frames[0].jz.reduce((top, j) => Math.max(top, Math.abs(j)), 0), separatrix = t => at(finest, t)?.aX ?? 0;
    const maps = frames.map(f => `<div class="panel"><h3>t = ${f.t}</h3><img class="map" alt="the current and the field lines at t = ${f.t}" src="${dataUri(currentMap(f, nx, ny, jTop, 0.25, separatrix(f.t)))}"></div>`).join('');

    const rows = runs.map((r, q) => {
        const last = r.series.at(-1), share = t => { const f = fields[q].find(g => Math.abs(g.time - t) < 0.6); return f ? `${(100 * f.ohmic / f.total).toFixed(0)}%` : '–'; };
        return `<tr><td class="text">${label(r)}</td><td>${(0.5 / r.h[1]).toFixed(1)}</td>${times.map(t => `<td>${at(r, t)?.flux.toFixed(3) ?? '–'}</td>`).join('')}` +
            `<td>${Math.max(...fields[q].map(f => f.total)).toFixed(4)}</td><td>${share(20)}</td><td>${share(30)}</td><td>${(last.mass / r.series[0].mass - 1).toExponential(0)}</td>` +
            `<td>${(last.energy / r.series[0].energy - 1).toExponential(0)}</td><td>${Math.max(...r.series.map(s => s.wall)).toExponential(0)}</td><td>${r.steps}</td><td>${r.seconds.toFixed(0)}</td></tr>`;
    }).join('') + references.map(ref => `<tr><td class="text">${escape(ref.name)}</td><td class="muted">–</td>${times.map(t => `<td class="muted">${reference(ref, t)?.toFixed(3) ?? '–'}</td>`).join('')}<td class="muted" colspan="8"></td></tr>`).join('');
    const table = `<div class="scroll"><table><thead><tr><th class="text">grid</th><th>cells over λ</th>${times.map(t => `<th>Ψ(${t})</th>`).join('')}<th>largest E_X</th>` +
        `<th>η|J_X| / E_X at 20</th><th>at 30</th><th>mass</th><th>energy</th><th>|B_y| on walls</th><th>steps</th><th>GPU, s</th></tr></thead><tbody>${rows}</tbody></table></div>`;

    // the scan: Ψ in time at each resistivity on one grid; the peak rate of reconnection, dΨ/dt over two outputs about each, and how
    // it grows with η from one resistivity to the next (as η^½ in a Sweet–Parker sheet)
    let scanned = '';
    if (scan.length > 1) {
        const peak = r => { let best = { rate: -Infinity, time: 0 }; for (let k = 1; k + 1 < r.series.length; k++) { const a = r.series[k - 1], b = r.series[k + 1], rate = (b.flux - a.flux) / (b.time - a.time); if (rate > best.rate) best = { rate, time: r.series[k].time }; } return best; };
        const positive = scan.filter(r => r.resistivity > 0), powers = positive.slice(1).map((r, q) => Math.log(peak(r).rate / peak(positive[q]).rate) / Math.log(r.resistivity / positive[q].resistivity));
        const scanTop = Math.max(...scan.flatMap(r => r.series.map(s => s.flux)), ...references[0].points.map(p => p[1]));
        const scanChart = chart({
            width: 1120, height: 420,
            x: { min: 0, max: until, ticks: [0, 10, 20, 30, 40].filter(t => t <= until), format: v => String(v), label: 'time, Ω_i⁻¹' },
            y: { min: 0, max: scanTop * 1.05, ticks: ticks(scanTop * 1.05), format: v => String(v), label: 'reconnected flux Ψ, B₀ d_i' },
            series: [...scan.map((r, q) => ({ name: `η = ${r.resistivity}`, slot: slots[q], points: r.series.map(s => [s.time, s.flux]) })),
                { name: references[0].name, slot: 'ref', points: references[0].points }],
            hover: { columns: scan[0].series.filter(s => Number.isInteger(s.time)).map(s => ({ x: s.time, rows: [[null, `t = ${s.time}`, ''],
                ...scan.map((r, q) => [slots[q], at(r, s.time)?.flux.toFixed(3) ?? '–', `η = ${r.resistivity}`]), ['ref', reference(references[0], s.time)?.toFixed(3) ?? '–', references[0].name]] })) },
            label: 'reconnected flux in time for each resistivity',
        });
        const scanRows = scan.map(r => { const p = peak(r), q = positive.indexOf(r); return `<tr><td>${r.resistivity}</td>${times.map(t => `<td>${at(r, t)?.flux.toFixed(3) ?? '–'}</td>`).join('')}` +
            `<td>${p.rate.toFixed(4)}</td><td>${p.time}</td><td>${q > 0 ? powers[q - 1].toFixed(2) : '–'}</td></tr>`; }).join('');
        scanned = figure('Resistivity', `Ψ on the ${label(scan[0])} grid for each η, in gray the run of Nazarov et al. The peak rate of reconnection grows as η^${powers[0].toFixed(2)} from η = ${positive[0].resistivity} to ${positive[1].resistivity}, near the η^½ of a Sweet–Parker sheet, ` +
            `and more slowly as η grows and the whole sheet diffuses (η^${powers.at(-1).toFixed(2)} from ${positive.at(-2).resistivity} to ${positive.at(-1).resistivity}); at η = 0 only the scheme reconnects, once the X line has collapsed to the size of the cells`,
            `${legend([...scan.map((r, q) => [`line s${slots[q]}`, `η = ${r.resistivity}`]), ['line ref', references[0].name]])}${scanChart}`,
            `<div class="scroll"><table><thead><tr><th>η</th>${times.map(t => `<th>Ψ(${t})</th>`).join('')}<th>peak dΨ/dt</th><th>at t</th><th>power of η from the one above</th></tr></thead><tbody>${scanRows}</tbody></table></div>`);
    }

    // the resistivity of thin sheets against the collisionless codes: the flux between the leading X line and the O line, its fastest
    // growth over about four units of time, and that in units of the Alfvén speed beside the sheet instead of the one in its middle
    const thin = all.filter(r => r.resistivity.thickness);
    let sheets = '';
    if (thin.length) {
        const name = r => `δ = ${r.resistivity.thickness}, ${label(r)}`, span = r => Math.max(1, Math.round(4 / (r.series[1].time - r.series[0].time)));
        const fastest = r => { let best = { rate: 0, time: 0 }; for (let k = span(r); k < r.series.length; k++) { const a = r.series[k - span(r)], b = r.series[k], rate = (b.between - a.between) / (b.time - a.time); if (rate > best.rate) best = { rate, time: (a.time + b.time) / 2 }; } return best; };
        const value = (r, t) => r === finest ? at(r, t)?.flux : at(r, t)?.between, shown = [...thin, finest], names = [...thin.map(name), `uniform η = ${eta}`], most = Math.max(...collisionless.flatMap(c => c.points.map(p => p[1])));
        const thinChart = chart({
            width: 1120, height: 420,
            x: { min: 0, max: until, ticks: [0, 10, 20, 30, 40].filter(t => t <= until), format: v => String(v), label: 'time, Ω_i⁻¹' },
            y: { min: 0, max: most * 1.05, ticks: ticks(most * 1.05), format: v => String(v), label: 'reconnected flux Ψ, B₀ d_i' },
            series: [...shown.map((r, q) => ({ name: names[q], slot: slots[q], points: r.series.map(s => [s.time, value(r, s.time)]) })),
                { name: collisionless[0].name, slot: 'ref', points: collisionless[0].points }, { name: collisionless[1].name, slot: 'ref', points: collisionless[1].points, dots: true, dotsOnly: true }],
            hover: { columns: finest.series.filter(s => Number.isInteger(s.time)).map(s => ({ x: s.time, rows: [[null, `t = ${s.time}`, ''], ...shown.map((r, q) => [slots[q], value(r, s.time)?.toFixed(3) ?? '–', names[q]]),
                ...collisionless.map(ref => ['ref', reference(ref, s.time)?.toFixed(2) ?? '–', ref.name])] })) },
            label: 'reconnected flux in time with the resistivity of thin sheets and in the collisionless codes',
        });
        const thinRows = thin.map(r => { const p = fastest(r); return `<tr><td class="text">${name(r)}</td>${times.map(t => `<td>${at(r, t)?.between.toFixed(3) ?? '–'}</td>`).join('')}<td>${p.rate.toFixed(3)}</td><td>${(p.rate * Math.sqrt(beside)).toFixed(3)}</td><td>${p.time}</td></tr>`; }).join('');
        sheets = figure('A resistivity of thin sheets', `Ψ with a resistivity that sets in where the current passes that of a sheet of the half-thickness δ (d_i), as in the flare of stage 5e, against the uniform one and, in gray, the collisionless codes of the challenge (a line: particles; dots: Hall MHD). Ψ is here the flux between the X line that has reconnected the most and the O line, the largest less the smallest A_z along the midplane, for half the integral of |B_y| would count the small islands between them as well`,
            `${legend([...names.map((n, q) => [`line s${slots[q]}`, n]), ['line ref', collisionless[0].name], ['dot ref', collisionless[1].name]])}${thinChart}`,
            `<div class="scroll"><table><thead><tr><th class="text">δ, grid</th>${times.map(t => `<th>Ψ(${t})</th>`).join('')}<th>fastest dΨ/dt, B₀ V_A</th><th>by V_A beside the sheet</th><th>at t</th></tr></thead><tbody>${thinRows}</tbody></table></div>`);
    }

    const f30 = at(finest, 30)?.flux, f40 = at(finest, 40)?.flux;
    const summary = f30 === undefined ? '' : ` On the finest grid Ψ reaches ${f30.toFixed(3)} at t = 30${f40 === undefined ? '' : ` and ${f40.toFixed(3)} at t = 40`}; ` +
        `the code of Nazarov et al. gives ${reference(references[0], 30).toFixed(3)}${f40 === undefined ? '' : ` and ${reference(references[0], 40).toFixed(3)}`}, that of Landinez & Lora-Clavijo ${reference(references[1], 29.5).toFixed(3)} at t = 29.5, the MHD run of the challenge itself ${reference(references[2], 30).toFixed(2)} at t = 30.`;
    const body = `<header><h1>The GEM reconnection challenge in resistive MHD</h1><p>A Harris sheet of half-width λ = 0.5 d_i in a box of 25.6 × 12.8 d_i, periodic along
        the sheet and closed by conducting walls across it, perturbed into one island (Birn et al. 2001); uniform resistivity η = ${eta}, no Hall term, on the GPU.
        Without the Hall term the sheet reconnects only as fast as the resistivity lets it, some twenty times slower than the codes with it (the point of the
        challenge).${summary}</p></header>
        ${figure('Reconnected flux', `Half the integral of |B_y| along the midplane, the flux between the X and the O line, on each grid; in gray the resistive runs of two other codes (a line: Nazarov, Rodriguez-Velasco & Tomas 2026; dots: Landinez & Lora-Clavijo 2024)`,
            `${legend([...runs.map((r, q) => [`line s${slots[q]}`, label(r)]), ['line ref', references[0].name], ['dot ref', references[1].name]])}${flux}`, table)}
        <div class="pair">
        ${figure('Electric field at the X line', 'Lines: the rate of reconnection, −E_z = ∂A_z/∂t at the X line. Dots: the part the resistivity gives, η|J_z| there; the rest is the reconnection of the scheme itself, which falls with the cell', `${legend(runs.map((r, q) => [`line s${slots[q]}`, label(r)]))}${electric}`)}
        ${figure('Energies', `On the ${label(finest)} grid: the magnetic energy released and where it went. By t = ${until} ${(100 * parts[1][2](finest.series.at(-1)) / parts[0][2](finest.series.at(-1))).toFixed(0)}% of it is heat: the resistivity dissipates the whole sheet, not only at the X line; the jets carry ${(100 * Math.max(...finest.series.map(s => s.kinetic)) / parts[0][2](finest.series.at(-1))).toFixed(1)}% at most`, `${legend(parts.map(([name, slot]) => [`line s${slot}`, name]))}${energies}`)}
        </div>
        ${scanned}
        ${sheets}
        ${figure('Current and field lines', `|J_z| on the ${label(finest)} grid (magma, white at ${jTop.toFixed(1)} B₀/d_i and above), the field lines every 0.25 B₀ d_i of the flux function, the separatrix through the X line in cyan`, `<div class="panels wide">${maps}</div>`)}`;
    return page('GEM reconnection', body);
};

export const writeReport = dir => {
    const config = JSON.parse(readFileSync(join(dir, 'config.json'), 'utf8')), history = JSON.parse(readFileSync(join(dir, 'history.json'), 'utf8'));
    const b = readFileSync(join(dir, 'frames.bin')), pictures = new Float32Array(b.buffer.slice(b.byteOffset, b.byteOffset + b.byteLength));
    writeFileSync(join(dir, 'report.html'), gemReport({ config, history, pictures }));
};

if (import.meta.url === pathToFileURL(process.argv[1]).href) writeReport(process.argv[2]);
