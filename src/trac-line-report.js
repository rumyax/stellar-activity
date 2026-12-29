import { readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { chart, escape, format, logTicks } from './charts.js';
import { figure, legend, page } from './page.js';

// The page of a check of TRAC along a field line of the prominence's arcade (trac-line-run.js): the density and the temperature at
// the apex, the condensed plasma and the cutoff the criterion of TRAC gives, in time, for every cell size with and without TRAC,
// and a table of the onsets, the condensed mass and the densities. The finer the cells, the stronger the shade of the line; a
// dashed one is without TRAC. `node src/trac-line-report.js runs/<start>-trac-line` draws it again

const compared = 143; // min, when the pages of prominence2d.js compare the prominence with that of Xia et al. (2012)

const ticks = (max, min = 0) => {
    const raw = (max - min) / 5, e = 10 ** Math.floor(Math.log10(raw)), step = [1, 2, 5, 10].map(f => f * e).find(s => s >= raw);
    return Array.from({ length: Math.floor((max - Math.ceil(min / step) * step) / step + 1e-9) + 1 }, (_, k) => +((Math.ceil(min / step) + k) * step).toPrecision(6));
};

export const tracLineReport = ({ config, run }) => {
    const cfg = config.prominence2d, runs = run.runs.filter(r => r.history.length);
    const sizes = [...new Set(runs.map(r => r.cell))].sort((a, b) => b - a), name = r => `${r.cell} km, TRAC ${r.trac ? 'on' : 'off'}`;
    const step = cell => `o${Math.max(1, 6 - sizes.length + sizes.indexOf(cell))}`, slot = r => step(r.cell) + (r.trac ? '' : ' dash');
    const first = Math.min(...runs.map(r => r.history[0].time)) / 60, last = Math.max(...runs.map(r => r.history.at(-1).time)) / 60;
    const xAxis = { min: first, max: last, ticks: ticks(last, first), format: v => String(v), label: 'time from the start of the heating at the feet, min' };
    const at = (r, minutes) => r.history.reduce((best, s) => Math.abs(s.time / 60 - minutes) < Math.abs(best.time / 60 - minutes) ? s : best, r.history[0]);
    const onset = r => r.history.find(s => s.time > 0 && s.column > 0);
    const series = (f, keep = () => true) => runs.map(r => ({ name: name(r), slot: slot(r), points: r.history.filter(keep).map(s => [s.time / 60, f(s)]).filter(p => Number.isFinite(p[1])) }));
    const hover = rows => ({ columns: runs[0].history.map((s0, k) => ({ x: s0.time / 60, rows: [[null, `t = ${(s0.time / 60).toFixed(0)} min`, ''], ...runs.map(r => [slot(r), r.history[k] ? rows(r.history[k]) : '—', name(r)])] })) });

    const nAll = runs.flatMap(r => r.history.map(s => s.apex.n)), nLo = 10 ** Math.floor(Math.log10(Math.min(...nAll))), nHi = 10 ** Math.ceil(Math.log10(Math.max(...nAll)));
    const densityChart = chart({ x: xAxis, y: { min: nLo, max: nHi, log: true, ticks: logTicks(nLo, nHi), format, label: 'density of hydrogen at the apex, cm⁻³' },
        series: series(s => s.apex.n), hover: hover(s => format(s.apex.n, 3)), label: 'the density at the apex in time' });
    const tTop = Math.max(...runs.flatMap(r => r.history.map(s => s.apex.T))) / 1e6;
    const tempChart = chart({ x: xAxis, y: { min: 0.01, max: Math.ceil(tTop * 2) / 2, log: true, ticks: logTicks(0.01, Math.ceil(tTop * 2) / 2), format: v => String(v), label: 'temperature at the apex, MK' },
        series: series(s => Math.max(0.01, s.apex.T / 1e6)), hover: hover(s => (s.apex.T / 1e6).toFixed(3)), label: 'the temperature at the apex in time' });
    const cTop = Math.max(1e-4, ...runs.flatMap(r => r.history.map(s => s.column * 1e5)));
    const columnChart = chart({ x: xAxis, y: { min: 0, max: cTop * 1.05, ticks: ticks(cTop * 1.05), format, label: 'condensed plasma, 10⁻⁵ g cm⁻² of the section' },
        series: series(s => s.column * 1e5), hover: hover(s => (s.column * 1e5).toFixed(2)), label: 'the condensed plasma in time' });
    const cutChart = chart({ x: xAxis, y: { min: 0.01, max: 1, log: true, ticks: logTicks(0.01, 1), format: v => String(v), label: 'cutoff of the criterion, MK' },
        series: series(s => Math.max(0.01, s.criterion / 1e6)), hover: hover(s => `${(s.criterion / 1e3).toFixed(0)} kK`), label: 'the cutoff the criterion of TRAC gives in time' });

    const rows = runs.map(r => {
        const o = onset(r), then = at(r, compared);
        return [name(r), o ? `${(o.time / 60).toFixed(0)} min` : `none by ${(r.history.at(-1).time / 60).toFixed(0)} min`, Math.abs(then.time / 60 - compared) < 1 ? (then.column * 1e5).toFixed(1) : '—',
            ...[0, 30, 60].map(m => format(at(r, m).apex.n, 3)), (at(r, 30).apex.T / 1e6).toFixed(2), `${(r.history[0].criterion / 1e3).toFixed(0)} / ${(at(r, 0).criterion / 1e3).toFixed(0)} kK`,
            r.steps ? String(r.steps) : '—', r.seconds ? `${(r.seconds / 60).toFixed(0)} min` : r.stopped ? `stopped at ${r.stopped}` : (r.failed ?? 'running')];
    });
    const table = `<div class="scroll"><table><thead><tr>${['Run', 'First condensation', `Condensed by ${compared} min, 10⁻⁵ g cm⁻²`, 'n at the apex, t = 0', '30 min', '60 min', 'T there at 30 min, MK', 'Cutoff at the start / t = 0', 'Steps', 'Time'].map(h => `<th class="text wrap">${escape(h)}</th>`).join('')}</tr></thead><tbody>${rows.map(r => `<tr>${r.map(v => `<td class="text">${escape(v)}</td>`).join('')}</tr>`).join('')}</tbody></table></div>`;
    const keys = legend([...sizes.map(cell => [`line ${step(cell)}`, `${cell} km`]), ...[true, false].filter(on => runs.some(r => r.trac === on)).map(on => on ? ['line', 'with TRAC'] : ['line dash', 'without'])]);

    const body = `<header><h1>TRAC along a field line of the prominence</h1><p>The field line of the arcade of the prominence in 2.5D, as Xia, Chen &amp; Keppens (2012) set it up, that crosses the
        neutral line ${run.apex} Mm up, in 1D: its length in 3D, gravity along it, the same heating maps, chromosphere, corona and helium; relaxed for
        ${((cfg.relax ?? 0) / 60).toFixed(0)} min, then heated at the feet. Without TRAC on ever finer cells it shows what a resolved transition region gives;
        with TRAC on the cells of the 2.5D run, whether TRAC gives it there.</p></header>
        ${figure('The runs', `The first condensation (plasma denser than ${format(cfg.prominence.density, 2)} cm⁻³ above ${cfg.prominence.above} Mm) and its mass per cm² of the tube's section, the density and the temperature at the apex, and the cutoff TRAC's criterion gives: the hottest temperature the grid fails to put two cells across (the floor when the transition region is resolved)`, '', table)}
        <div class="pair">
        ${figure('Density at the apex', 'Of hydrogen, at the top of the line', `${keys}${densityChart}`)}
        ${figure('Temperature at the apex', 'At the top of the line; it falls to the floor as the top condenses', `${keys}${tempChart}`)}
        ${figure('Condensed plasma', `Denser than ${format(cfg.prominence.density, 2)} cm⁻³ above ${cfg.prominence.above} Mm, per cm² of the tube's section`, `${keys}${columnChart}`)}
        ${figure('How far the grid is from resolving', 'The cutoff of TRAC\'s criterion, used or not', `${keys}${cutChart}`)}
        </div>`;
    return page('TRAC along a line', body);
};

export const writeReport = async dir => {
    const config = JSON.parse(readFileSync(join(dir, 'config.json'), 'utf8')), run = JSON.parse(readFileSync(join(dir, 'history.json'), 'utf8'));
    writeFileSync(join(dir, 'report.html'), tracLineReport({ config, run }));
};

if (import.meta.url === pathToFileURL(process.argv[1]).href) await writeReport(process.argv[2]);
