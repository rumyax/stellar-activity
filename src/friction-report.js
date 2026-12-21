import { chart, escape, format } from './charts.js';
import { figure, legend, page } from './page.js';

// The page of a magnetofriction run (stage 3): the free energy, the open flux against that of the potential field, the power the
// wind carries out through the top and its bursts (eruptions), the filaments by chirality and hemisphere against the hemispheric
// rule, and snapshots: field lines by twist, the Sun in Hα, the synoptic map of the filaments

const year = 365.25;

// the free energy of each day (erg), the potential energy interpolated between its samples
const freeEnergy = days => days.map(d => d.energy - d.potential);

// eruptions: peaks of the power the wind carries out through the source surface, each rising above the lowest power since the
// previous peak by at least the mean power of the run (as Yeates 2024 counts them in the Poynting flux through the top)
export const eruptions = days => {
    const power = days.map(d => d.wind), mean = power.reduce((s, v) => s + v, 0) / power.length, events = [];
    let low = power[0];
    for (let n = 1; n < power.length - 1; n++) {
        low = Math.min(low, power[n]);
        if (power[n] >= power[n - 1] && power[n] > power[n + 1] && power[n] - low >= mean) {
            events.push({ t: days[n].t, power: power[n], rise: power[n] - low });
            low = power[n];
        }
    }
    return { events, mean };
};

// round ticks from 0 to `top`
const ticksTo = top => {
    const step = 10 ** Math.floor(Math.log10(top / 5)), unit = [1, 2, 5, 10].map(m => m * step).find(u => top / u <= 6);
    return Array.from({ length: Math.floor(top / unit + 1e-9) + 1 }, (_, n) => +(n * unit).toPrecision(6));
};
const superscript = n => String(n).split('').map(d => '⁰¹²³⁴⁵⁶⁷⁸⁹'[d] ?? '⁻').join('');

export const frictionReport = ({ config, history, snapshots, seconds }) => {
    const cfg = config.friction, { days, counts, start, end, maxima } = history, free = freeEnergy(days), { events, mean: meanWind } = eruptions(days);
    const xAxis = { min: start / year, max: end / year, ticks: [], format: v => v.toFixed(1), label: 'Time, years from the start of the surface transport' };
    const tick = (end - start) / year > 2 ? 0.5 : 0.2;
    for (let y = Math.ceil(xAxis.min / tick) * tick; y <= xAxis.max + 1e-9; y += tick) xAxis.ticks.push(+y.toFixed(1));
    const bands = maxima.filter(t => t >= start && t <= end).map(t => ({ x0: t / year - 0.003, x1: t / year + 0.003, kind: 'zone' }));
    const columns = rows => days.filter((_, k) => k % 2 === 0).map((d, k) => ({ x: d.t / year, rows: [[null, `year ${(d.t / year).toFixed(2)}`, ''], ...rows(d, 2 * k)] }));

    const top = Math.max(...free) / 1e32;
    const energy = chart({
        width: 1180, height: 320, label: 'Free magnetic energy', x: xAxis,
        y: { min: 0, max: top * 1.1, ticks: ticksTo(top * 1.1), format: v => String(v), label: 'Free energy, 10³² erg' },
        bands: [...bands, ...events.map(e => ({ x0: e.t / year - 0.002, x1: e.t / year + 0.002, kind: 'band' }))],
        series: [{ name: 'free energy', slot: 2, points: days.map((d, n) => [d.t / year, free[n] / 1e32]) }],
        hover: { columns: columns((d, n) => [[2, `${format(free[n] / 1e32)}×10³² erg`, 'free energy'], ['ref', `${format(100 * free[n] / d.potential)}%`, 'of the potential energy'], ['ref', String(d.twisting), 'regions turning']]) }
    });
    const strongest = Math.max(...days.map(d => d.wind)), power = 10 ** Math.floor(Math.log10(strongest)), windTop = strongest / power;
    const wind = chart({
        width: 1180, height: 260, label: 'Power carried out by the wind', x: xAxis,
        y: { min: 0, max: windTop * 1.1, ticks: ticksTo(windTop * 1.1), format: v => String(v), label: `Wind power, 10${superscript(Math.log10(power))} erg/s` },
        bands: events.map(e => ({ x0: e.t / year - 0.002, x1: e.t / year + 0.002, kind: 'band' })),
        series: [{ name: 'wind power', slot: 4, points: days.map(d => [d.t / year, d.wind / power]) }],
        hover: { columns: columns(d => [[4, `${format(d.wind / power)}×10${superscript(Math.log10(power))} erg/s`, 'carried out through the top']]) }
    });
    const openTop = Math.max(...days.flatMap(d => [d.open, d.openPotential])) / 1e22;
    const open = chart({
        width: 1180, height: 280, label: 'Open flux', x: xAxis,
        y: { min: 0, max: openTop * 1.15, ticks: ticksTo(openTop * 1.15), format: v => String(v), label: 'Open flux, 10²² Mx' },
        bands, series: [{ name: 'with currents', slot: 1, points: days.map(d => [d.t / year, d.open / 1e22]) }, { name: 'potential', slot: 'ref', points: days.map(d => [d.t / year, d.openPotential / 1e22]) }],
        hover: { columns: columns(d => [[1, `${format(d.open / 1e22)}×10²² Mx`, 'with currents'], ['ref', `${format(d.openPotential / 1e22)}×10²² Mx`, 'potential']]) }
    });
    const most = Math.max(...counts.map(c => Math.max(c.north.dextral + c.south.sinistral, c.north.sinistral + c.south.dextral)), 1);
    const filamentsChart = chart({
        width: 1180, height: 300, label: 'Filaments by chirality', x: xAxis,
        y: { min: 0, max: most * 1.15, ticks: ticksTo(most * 1.15).filter(v => Number.isInteger(v)), format: v => String(v), label: 'Filaments' },
        series: [{ name: 'keeping the rule', slot: 3, points: counts.map(c => [c.t / year, c.north.dextral + c.south.sinistral]) }, { name: 'against it', slot: 5, points: counts.map(c => [c.t / year, c.north.sinistral + c.south.dextral]) }],
        hover: { columns: counts.map(c => ({ x: c.t / year, rows: [[null, `year ${(c.t / year).toFixed(2)}`, ''], [3, String(c.north.dextral), 'north dextral'], [3, String(c.south.sinistral), 'south sinistral'], [5, String(c.north.sinistral), 'north sinistral'], [5, String(c.south.dextral), 'south dextral'], ['ref', String(c.twisted), 'closed lines twisted a turn or more']] })) }
    });

    // the share keeping the rule over time: the skew over all inversion lines and over the strong ones, and the filaments
    const percent = v => Number.isFinite(v) ? 100 * v : null;
    const ruleChart = chart({
        width: 1180, height: 300, label: 'The hemispheric rule', x: xAxis,
        y: { min: 0, max: 100, ticks: [0, 20, 40, 50, 60, 80, 100], format: v => `${v}%`, label: 'Keeping the rule' },
        bands: [{ x0: xAxis.min, x1: xAxis.max, y0: 80, y1: 90, kind: 'zone' }],
        series: [
            { name: 'inversion lines', slot: 3, points: counts.map(c => [c.t / year, percent(c.skew.rule)]).filter(p => p[1] !== null) },
            { name: 'strong inversion lines', slot: 1, points: counts.map(c => [c.t / year, percent(c.skew.strongRule)]).filter(p => p[1] !== null) },
            { name: 'polar crowns', slot: 4, points: counts.map(c => [c.t / year, percent(c.skew.highRule)]).filter(p => p[1] !== null) },
            { name: 'filaments', slot: 5, points: counts.map(c => [c.t / year, percent(c.rule)]).filter(p => p[1] !== null) }
        ],
        hover: { columns: counts.map(c => ({ x: c.t / year, rows: [[null, `year ${(c.t / year).toFixed(2)}`, ''], [3, `${format(percent(c.skew.rule))}%`, 'inversion lines'], [1, `${format(percent(c.skew.strongRule))}%`, `lines between fields over ${cfg.skew.strong} G apart`], [4, `${format(percent(c.skew.highRule))}%`, `poleward of ${cfg.skew.high ?? 50}°`], [5, `${format(percent(c.rule))}%`, `filaments (${c.all})`]] })) }
    });
    const lines = counts.reduce((sum, c) => ({ nd: sum.nd + c.skew.north.dextral, ns: sum.ns + c.skew.north.sinistral, sd: sum.sd + c.skew.south.dextral, ss: sum.ss + c.skew.south.sinistral }), { nd: 0, ns: 0, sd: 0, ss: 0 });
    const strongLines = counts.reduce((sum, c) => ({ nd: sum.nd + c.skew.strongNorth.dextral, ns: sum.ns + c.skew.strongNorth.sinistral, sd: sum.sd + c.skew.strongSouth.dextral, ss: sum.ss + c.skew.strongSouth.sinistral }), { nd: 0, ns: 0, sd: 0, ss: 0 });
    const highLines = counts.reduce((sum, c) => ({ nd: sum.nd + c.skew.highNorth.dextral, ns: sum.ns + c.skew.highNorth.sinistral, sd: sum.sd + c.skew.highSouth.dextral, ss: sum.ss + c.skew.highSouth.sinistral }), { nd: 0, ns: 0, sd: 0, ss: 0 });
    const ruleOf = t => (t.nd + t.ss) / (t.nd + t.ns + t.sd + t.ss);
    const total = counts.reduce((sum, c) => ({ nd: sum.nd + c.north.dextral, ns: sum.ns + c.north.sinistral, sd: sum.sd + c.south.dextral, ss: sum.ss + c.south.sinistral }), { nd: 0, ns: 0, sd: 0, ss: 0 });
    const kept = total.nd + total.ss, all = kept + total.ns + total.sd, share = all ? kept / all : NaN;
    const table = `<table><thead><tr><th class="text"></th><th>Inversion lines, dextral</th><th>sinistral</th><th>keeping the rule</th><th>Strong lines, keeping the rule</th><th>Polar crowns, keeping the rule</th><th>Filaments, dextral</th><th>sinistral</th><th>keeping the rule</th></tr></thead><tbody>
        <tr><td class="text">North</td><td>${format(100 * lines.nd / (lines.nd + lines.ns))}%</td><td>${format(100 * lines.ns / (lines.nd + lines.ns))}%</td><td>${format(100 * lines.nd / (lines.nd + lines.ns))}%</td><td>${format(100 * strongLines.nd / (strongLines.nd + strongLines.ns))}%</td><td>${format(100 * highLines.nd / (highLines.nd + highLines.ns))}%</td><td>${total.nd}</td><td>${total.ns}</td><td>${format(100 * total.nd / Math.max(total.nd + total.ns, 1))}%</td></tr>
        <tr><td class="text">South</td><td>${format(100 * lines.sd / (lines.sd + lines.ss))}%</td><td>${format(100 * lines.ss / (lines.sd + lines.ss))}%</td><td>${format(100 * lines.ss / (lines.sd + lines.ss))}%</td><td>${format(100 * strongLines.ss / (strongLines.sd + strongLines.ss))}%</td><td>${format(100 * highLines.ss / (highLines.sd + highLines.ss))}%</td><td>${total.sd}</td><td>${total.ss}</td><td>${format(100 * total.ss / Math.max(total.sd + total.ss, 1))}%</td></tr>
        <tr><td class="text">Both</td><td></td><td></td><td>${format(100 * ruleOf(lines))}%</td><td>${format(100 * ruleOf(strongLines))}%</td><td>${format(100 * ruleOf(highLines))}%</td><td>${total.nd + total.sd}</td><td>${total.ns + total.ss}</td><td>${format(100 * share)}%</td></tr></tbody></table>`;
    const mean = days.reduce((s, d, n) => s + free[n] / d.potential, 0) / days.length;
    const numbers = `<table><thead><tr><th class="text">This model</th><th class="text">Value</th><th class="text">Observed or modeled elsewhere</th></tr></thead><tbody>${[
        ['Free energy, mean over the run', `${format(100 * mean)}% of the potential energy`, 'global magnetofrictional models of cycle 24: ~14% with untwisted regions, 20–25% with twisted ones (Yeates 2024)'],
        ['Inversion lines sheared by the hemispheric rule (weighted by the jump of B_r)', `${format(100 * ruleOf(lines))}%; ${format(100 * ruleOf(strongLines))}% of those between fields over ${cfg.skew.strong} G apart`, 'filaments and their channels: ~80–90% (Martin et al. 1994; Pevtsov et al. 2003); the same measure in a model with helicity condensation: ~75–80% (Mackay et al. 2018)'],
        [`Channels of the polar crowns (poleward of ${cfg.skew.high ?? 50}°) keeping the rule`, `${format(100 * ruleOf(highLines))}%`, 'polar crown filaments keep it as well as any (Martin et al. 1994)'],
        ['Filaments (dips over inversion lines) keeping the rule', `${format(100 * share)}% of ${all} (counted every ${cfg.frames} days)`, '~80–90%'],
        ['Eruptions: bursts of the wind power', `${events.length}, ${format(events.length / days.length)} a day`, 'a similar model of cycle 23: up to ~1.5 a day near the maximum and ~0.4 at the minimum, about a third of the coronal mass ejections seen (Yeates 2014)'],
        ['Open flux, mean', `${format(days.reduce((s, d) => s + d.open, 0) / days.length / 1e22)}×10²² Mx with currents, ${format(days.reduce((s, d) => s + d.openPotential, 0) / days.length / 1e22)}×10²² Mx potential`, 'the potential field gives half or less of the open flux measured in the wind; the outflow alone makes up 30–40% of the gap (Rice & Yeates 2021), currents and eruptions more (Yeates et al. 2010)']
    ].map(([a, b, c]) => `<tr><td class="text">${escape(a)}</td><td class="text">${escape(b)}</td><td class="text muted wrap">${escape(c)}</td></tr>`).join('')}</tbody></table>`;

    const views = snapshots.map(s => `<div class="panel"><h3>Year ${(s.t / year).toFixed(2)}</h3>
        <p>${s.groups} filaments (${s.count.north.dextral} dextral and ${s.count.north.sinistral} sinistral in the north, ${s.count.south.dextral} and ${s.count.south.sinistral} in the south); the inversion lines ${format(100 * s.skew.rule)}% sheared by the rule; ${s.twisted} of ${cfg.lines} field lines twisted a turn or more.</p>
        <div class="pair"><img class="view" alt="field lines by twist" src="data:image/png;base64,${s.lines}"><img class="view" alt="H-alpha" src="data:image/png;base64,${s.halpha}"></div>
        <img class="map" alt="filaments" src="data:image/png;base64,${s.map}"></div>`).join('');

    const [nr, ns, np] = cfg.grid;
    const body = [
        `<header><h1>The corona with currents</h1><p>Magnetofriction on the grid of stage 2 (${nr} × ${ns} × ${np} cells) from the potential field of year ${(start / year).toFixed(2)} for ${format(cfg.years)} year${cfg.years === 1 ? '' : 's'}, driven by the photosphere of stage 1: its B_r through the boundary,${cfg.shear ? ' the differential rotation and the meridional flow shearing the field along the polarity inversion lines,' : ''}${cfg.condensation ? ` the vortical flows of the supergranules twisting it there (helicity condensation: vorticity ${format(cfg.condensation.vorticity)} sin λ s⁻¹ in cells of ${cfg.condensation.cell} Mm, ζ = ${format(cfg.condensation.cell ** 2 * 1e16 * cfg.condensation.vorticity / 2 / 1e10)} sin λ km²/s, counterclockwise in the north),` : ''} and each new region turning its footpoints by ${cfg.twist.turn}° over ${cfg.twist.days} days, ${format(100 * cfg.twist.rule)}% of them with the sign of their hemisphere. Relaxation 1/ν = ${format(cfg.relaxation.surface)} cm²/s at the photosphere growing as r${cfg.relaxation.power === 2 ? '²' : '^' + cfg.relaxation.power} to ${format(cfg.relaxation.surface * cfg.source ** cfg.relaxation.power)} cm²/s at the source surface, resistivity ${format(cfg.resistivity)} cm²/s, an outflow of ${cfg.outflow.speed} km/s at the source surface; ${history.steps} steps a day on the ${cfg.device === 'gpu' ? 'GPU' : 'CPU'}, ${format(seconds / 60)} minutes in all.</p></header>`,
        figure('Free energy, open flux and eruptions', `The energy of the field beyond that of the potential field of the same photosphere, stored in sheared and twisted structures; the flux through the source surface; and the power the wind carries out through it, v B_h² / 4π, averaged over each day. An eruption is a flux rope that loses its equilibrium, rises and is blown out through the top: a burst of that power, counted when it rises above the lowest power since the previous burst by the mean power of the run, ${format(meanWind / 10 ** Math.floor(Math.log10(meanWind)))}×10${superscript(Math.floor(Math.log10(meanWind)))} erg/s (the narrow bands).`,
            legend([['line s2', 'free energy'], ['band', 'eruption'], ['zone', 'maximum of the cycle']]) + energy + legend([['line s1', 'with currents'], ['line ref', 'potential field']]) + open + legend([['line s4', 'wind power']]) + wind),
        figure('Filaments and the hemispheric rule', `Dextral filament channels should dominate in the north and sinistral ones in the south (Martin et al. 1994). Two measures: the skew of the low corona (under ${cfg.skew.height} R) over the polarity inversion lines, as Mackay et al. (2018) take it, each piece of line weighted by the jump of B_r across it; and the filaments, dips of field lines over the inversion lines, where prominence plasma can rest, joined into groups, dextral orange and sinistral cyan in the maps. The band marks the observed 80–90%.`,
            legend([['line s3', 'inversion lines'], ['line s1', `strong inversion lines (B_r over ${cfg.skew.strong} G apart)`], ['line s4', `polar crowns (poleward of ${cfg.skew.high ?? 50}°)`], ['line s5', 'filaments'], ['zone', 'observed']]) + ruleChart + legend([['line s3', 'filaments keeping the rule'], ['line s5', 'against it']]) + filamentsChart + table + numbers),
        figure('The corona during the run', 'Left: field lines from footpoints spread evenly over the photosphere, closed ones from white to green with their twist (a turn or more is green), open ones by polarity, over the magnetogram. Right: the Sun in Hα: the dips seen against the disk absorb as filaments, those beyond the limb shine as prominences. Below: the photosphere with the filaments, dextral orange and sinistral cyan.',
            `<div class="panels wide">${views}</div>`)
    ].join('');
    return page('The corona with currents', body);
};
