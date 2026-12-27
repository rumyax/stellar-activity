import { readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { chart, escape } from './charts.js';
import { figure, legend, page } from './page.js';

// The page of the threshold of the torus instability (stage 5g): the height of each rope in time, at which distances of the spots
// it leaves and at which it does not, let go at once and after settling under friction, and where Chen, Kliem & Liu (2026) found
// the threshold for the same ropes. `node src/rope-report.js runs/<start>-rope` draws it again

// Chen, Kliem & Liu (2026): the distances of the spots, in heights of the ring's axis, between which their threshold lies,
// [unstable, stable], by depth, radius and guide field (B_et / B_ep): from the critical heights and decay indices read off the
// vector graphics of their Figs. 6 and 7 through their Eq. 9, which gives back the whole and half megameters of their steps. And
// the height of the plasma at the top of the magnetic axis in two of their runs with d = 0.1, a = 0.75 and no guide field (their
// Fig. 4), by L in Mm
export const published = [
    { depth: 0.1, radius: 0.55, guide: 0, spots: [1.36, 1.37] }, { depth: 0.1, radius: 0.75, guide: 0, spots: [1.26, 1.27] },
    { depth: 2 / 9, radius: 0.55, guide: 0, spots: [1.4, 1.411] }, { depth: 2 / 9, radius: 0.55, guide: 0.268, spots: [1.422, 1.433] },
    { depth: 2 / 9, radius: 0.55, guide: 0.577, spots: [1.211, 1.222] }, { depth: 2 / 9, radius: 0.55, guide: 1, spots: [0.572, 0.576] },
    { depth: 0.375, radius: 0.55, guide: 0, spots: [1.4, 1.4125] }, { depth: 0.375, radius: 0.75, guide: 0, spots: [1.181, 1.1875] },
];
export const publishedRise = {
    1.22: [[0, 1.19], [2.5, 1.28], [4.1, 1.49], [6.4, 1.69], [9.2, 1.89], [12.2, 2.03], [15.2, 2.1], [18.3, 2.14], [21.3, 2.17], [24.4, 2.19], [27.4, 2.22], [30.4, 2.26], [33.5, 2.32], [36.6, 2.39], [39.7, 2.46], [42.7, 2.54], [45.7, 2.68], [48.5, 2.88], [50.4, 3.08], [52.6, 3.39], [53.7, 3.59], [54.7, 3.8], [55.6, 4], [56.4, 4.21], [57.1, 4.41], [57.8, 4.62]],
    1.3: [[0, 1.18], [2.6, 1.29], [4.7, 1.49], [7.8, 1.69], [11.1, 1.79], [19.2, 1.75], [24.5, 1.65], [32.5, 1.56], [40.6, 1.54], [48.7, 1.55], [56.8, 1.58], [64.9, 1.59], [73.1, 1.6], [81.2, 1.59], [89.3, 1.58]],
};
const same = (a, b) => !a.smooth && !b.smooth && Math.abs(a.depth - b.depth) < 2e-3 && Math.abs(a.radius - b.radius) < 1e-6 && Math.abs((a.guide ?? 0) - (b.guide ?? 0)) < 2e-3;

// what became of a rope: 'leaves' if it passed `stop`, 'sinks' if it fell by `fall` below its start, else 'stays'
export const verdict = ({ track }, { stop, fall = Infinity }) => track.at(-1)[1] >= stop ? 'leaves' : track.at(-1)[1] <= track[0][1] - fall ? 'sinks' : 'stays';
// the threshold of a group of ropes: [the farthest spots at which it leaves, the nearest beyond at which it does not]
export const threshold = (runs, cfg) => {
    const leaves = r => verdict(r, cfg) === 'leaves', goes = runs.filter(leaves).map(r => r.spots), most = goes.length ? Math.max(...goes) : null, beyond = runs.filter(r => !leaves(r) && (most === null || r.spots > most)).map(r => r.spots);
    return [most, beyond.length ? Math.min(...beyond) : null];
};

export const ropeReport = ({ config, runs: all }) => {
    const cfg = config.rope, groups = [], runs = all.filter(r => !r.failed), failed = all.length - runs.length;
    for (const run of runs) { const key = `${run.depth} ${run.radius} ${run.guide ?? 0} ${run.smooth ?? 0} ${JSON.stringify(run.calm ?? null)} ${run.cell}`; let group = groups.find(g => g.key === key); if (!group) groups.push(group = { key, runs: [] }); group.runs.push(run); }
    const rows = [], cards = groups.map(({ runs }) => {
        runs.sort((a, b) => a.spots - b.spots);
        const [first] = runs, calm = first.calm, through = calm && calm.until >= cfg.until, theirs = published.find(p => same(p, first)), [goes, rest] = threshold(runs, cfg), name = `d = ${+first.depth.toFixed(3)}, a = ${first.radius}, ${first.guide ? `B_et = ${+first.guide.toFixed(3)} B_ep` : 'no field along the rope from outside'}${first.smooth ? `, a smooth edge (J ∝ (1 − r²/a²)^${first.smooth})` : ''}${first.cell === cfg.cell ? '' : `, cells of ${+first.cell.toFixed(4)}`}`, manner = !calm ? 'at once' : through ? `with a friction of ${calm.rate}/τ_A throughout` : `after ${calm.until} τ_A under a friction of ${calm.rate}/τ_A`;
        // at most five are drawn: the ones their curves are known for, then those nearest to the threshold
        const known = r => (!calm || through) && same(first, published[1]) && publishedRise[r.spots], middle = goes && rest ? (goes + rest) / 2 : first.spots;
        const drawn = [...runs].sort((a, b) => !!known(b) - !!known(a) || Math.abs(a.spots - middle) - Math.abs(b.spots - middle)).slice(0, 5).sort((a, b) => a.spots - b.spots), slot = q => `o${1 + Math.round(4 * q / Math.max(1, drawn.length - 1))}`;
        const until = Math.max(...drawn.map(r => r.track.at(-1)[0])), top = cfg.stop, bottom = Math.min(1, Math.floor(10 * Math.min(...drawn.flatMap(r => r.track.map(p => p[1])))) / 10), rises = drawn.flatMap((r, q) => known(r) ? [[r.spots, publishedRise[r.spots], q]] : []);
        const plot = chart({
            x: { min: 0, max: until, ticks: Array.from({ length: Math.floor(until / 10) + 1 }, (_, k) => 10 * k), format: v => String(v), label: 'time, τ_A' },
            y: { min: bottom, max: top, ticks: Array.from({ length: Math.round((top - 1) / 0.5) + 1 }, (_, k) => 1 + 0.5 * k), format: v => String(v), label: 'height of the top of the rope' },
            bands: calm && !through ? [{ x0: 0, x1: calm.until, kind: 'zone' }] : [], series: [...rises.map(([L, points, q]) => ({ name: `L = ${L}, theirs`, slot: `${slot(q)} dash`, points: points.filter(p => p[0] <= until && p[1] <= top) })), ...drawn.map((r, q) => ({ name: `L = ${r.spots}`, slot: slot(q), points: r.track.filter((p, k) => k % 2 === 0 && p[1] <= top) }))],
            hover: { columns: Array.from({ length: Math.floor(until) + 1 }, (_, t) => ({ x: t, rows: [[null, `t = ${t} τ_A`, ''], ...drawn.flatMap((r, q) => { const p = r.track.find(p => p[0] >= t - 1e-6); return p ? [[slot(q), p[1].toFixed(3), `L = ${r.spots}`]] : []; })] })) }, label: 'the heights of the ropes in time',
        });
        const range = v => v ? v.map(x => x === null ? '…' : +x.toFixed(4)).join('–') : '—';
        rows.push([name, manner, range([goes, rest]), range(theirs?.spots)]);
        return figure(`${name}, let go ${manner}`, `The rope leaves at L up to ${goes ?? '…'}, not at ${rest ?? '…'}${theirs ? `; Chen, Kliem &amp; Liu (2026): between ${theirs.spots[0]} and ${theirs.spots[1]}` : ''}. ${calm && !through ? 'Gray: the settling under friction' : 'It starts with a jolt, for the formulas are an equilibrium only for a thin rope'}`, `${legend([...drawn.map((r, q) => [`line ${slot(q)}`, `L = ${r.spots}`]), ...rises.map(([L, , q]) => [`line ${slot(q)} dash`, `L = ${L} of Chen, Kliem & Liu`])])}${plot}`);
    });
    const table = `<div class="scroll"><table><thead><tr>${['The rope', 'Let go', 'Leaves up to L – not at', 'The same by Chen, Kliem & Liu'].map((h, q) => `<th class="${q < 2 ? 'text ' : ''}wrap">${escape(h)}</th>`).join('')}</tr></thead><tbody>${rows.map(r => `<tr>${r.map((c, q) => `<td class="${q < 2 ? 'text ' : ''}wrap">${escape(c)}</td>`).join('')}</tr>`).join('')}</tbody></table></div>`;
    const body = `<header><h1>When a flux rope lets go</h1><p>The rope of Titov &amp; Démoulin (1999) in the setting of Chen, Kliem &amp; Liu (2026): next to no pressure, a density ∝ |B|<sup>3/2</sup>, a closed box tied to its walls. Lengths in heights of the
        ring's axis over the photosphere, times in the Alfvén time over that height; L is the distance of either spot from the middle: the closer they are, the faster their field, which holds the rope down, falls off with height. Cells of ${cfg.cell} about the rope, each rope followed for up to ${cfg.until} τ_A.</p></header>
        ${figure('In numbers', `A rope leaves if it passes the top of the charts within that time${failed ? `. ${failed === 1 ? 'The run of one more rope failed and is' : `The runs of ${failed} more ropes failed and are`} left out` : ''}`, table)}<div class="pair">${cards.join('')}</div>`;
    return page('Rope', body);
};

export const writeReport = dir => writeFileSync(join(dir, 'report.html'), ropeReport({ config: JSON.parse(readFileSync(join(dir, 'config.json'), 'utf8')), runs: readFileSync(join(dir, 'runs.jsonl'), 'utf8').trim().split('\n').map(l => JSON.parse(l)) }));
if (process.argv[1] && import.meta.url === pathToFileURL(process.argv[1]).href) writeReport(process.argv[2]);
