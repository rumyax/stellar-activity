import { chart, escape, format } from './charts.js';
import { chiralityMap } from './friction-views.js';
import { figure, legend, page } from './page.js';
import { png } from './png.js';

// The page of a magnetofriction run (stage 3): the free energy, what feeds it and what destroys it, the open flux against that of the
// potential field, the power the wind carries out through the top and its bursts; the helicity put in through the photosphere, by what puts it in, and that in the
// corona; the flux ropes and those that let go; the filaments by chirality and hemisphere against the hemispheric rule; and
// snapshots: field lines by twist, the Sun in Hα, the synoptic map of the filaments

const year = 365.25;

// the free energy of each day (erg)
const freeEnergy = days => days.map(d => d.energy - d.potential);

// bursts: peaks of the power the wind carries out through the source surface, each rising above the lowest power since the
// previous peak by at least the mean power of the run (as Yeates 2024 counts them in the Poynting flux through the top)
export const bursts = days => {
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

// The powers (erg/s) over the time between two looks at the whole field, `span` days that end on day `t`: what the friction destroys and the
// wind takes inside the corona, in the mean of both looks, what the wind carries out through the top, what the free energy gains, and what
// the photosphere has to have fed it for that: all of them together. What comes and goes with the potential field, as regions come up and
// their flux cancels, is several times more and left out
export const powers = days => {
    const out = [];
    let last = null, wind = 0, count = 0;
    for (const d of days) {
        wind += d.wind; count++;
        if (d.friction === undefined) continue;
        if (last) {
            const p = { t: d.t, span: d.t - last.t, friction: (d.friction + last.friction) / 2, pull: (d.pull + last.pull) / 2, wind: wind / count, gain: (d.energy - d.potential - last.energy + last.potential) / ((d.t - last.t) * 86400) };
            out.push({ ...p, fed: p.gain + p.friction + p.pull + p.wind });
        }
        last = d; wind = 0; count = 0;
    }
    return out;
};

// helicity by the hemispheric rule: positive if it is negative in the north and positive in the south
const byRule = ([north, south]) => south - north;
const sources = [['condensation', 'helicity condensation', 1], ['shear', 'differential rotation and meridional flow', 2], ['twist', 'twist of new regions', 3], ['births', 'their coming up', 4]];

// round ticks from 0 to `top`
const ticksTo = top => {
    const step = 10 ** Math.floor(Math.log10(top / 5)), unit = [1, 2, 5, 10].map(m => m * step).find(u => top / u <= 6);
    return Array.from({ length: Math.floor(top / unit + 1e-9) + 1 }, (_, n) => +(n * unit).toPrecision(6));
};
const superscript = n => String(n).split('').map(d => '⁰¹²³⁴⁵⁶⁷⁸⁹'[d] ?? '⁻').join('');

export const frictionReport = ({ config, history, snapshots, seconds }) => {
    const cfg = config.friction, { days, counts, start, end, maxima } = history, span = days.length * config.surface.step, // days
         free = freeEnergy(days), { events, mean: meanWind } = bursts(days), ropes = history.ropes, gone = ropes?.gone ?? [];
    const xAxis = { min: start / year, max: end / year, ticks: [], format: v => v.toFixed(1), label: 'Time, years from the start of the surface transport' };
    const tick = (end - start) / year > 2 ? 0.5 : 0.2;
    for (let y = Math.ceil(xAxis.min / tick) * tick; y <= xAxis.max + 1e-9; y += tick) xAxis.ticks.push(+y.toFixed(1));
    const bands = maxima.filter(t => t >= start && t <= end).map(t => ({ x0: t / year - 0.003, x1: t / year + 0.003, kind: 'zone' }));
    const columns = rows => days.filter((_, k) => k % 2 === 0).map((d, k) => ({ x: d.t / year, rows: [[null, `year ${(d.t / year).toFixed(2)}`, ''], ...rows(d, 2 * k)] }));

    const top = Math.max(...free) / 1e32;
    const energy = chart({
        width: 1180, height: 320, label: 'Free magnetic energy', x: xAxis,
        y: { min: 0, max: top * 1.1, ticks: ticksTo(top * 1.1), format: v => String(v), label: 'Free energy, 10³² erg' },
        bands: [...bands, ...gone.map(g => ({ x0: g.day / year - 0.002, x1: g.day / year + 0.002, kind: 'band' }))],
        series: [{ name: 'free energy', slot: 2, points: days.map((d, n) => [d.t / year, free[n] / 1e32]) }],
        hover: { columns: columns((d, n) => [[2, `${format(free[n] / 1e32)}×10³² erg`, 'free energy'], ['ref', `${format(100 * free[n] / d.potential)}%`, 'of the potential energy'], ['ref', String(d.coming), 'regions coming up']]) }
    });
    const strongest = Math.max(...days.map(d => d.wind)), power = 10 ** Math.floor(Math.log10(strongest)), windTop = strongest / power;
    const wind = chart({
        width: 1180, height: 260, label: 'Power carried out by the wind', x: xAxis,
        y: { min: 0, max: windTop * 1.1, ticks: ticksTo(windTop * 1.1), format: v => String(v), label: `Wind power, 10${superscript(Math.log10(power))} erg/s` },
        bands: events.map(e => ({ x0: e.t / year - 0.002, x1: e.t / year + 0.002, kind: 'band' })),
        series: [{ name: 'wind power', slot: 4, points: days.map(d => [d.t / year, d.wind / power]) }],
        hover: { columns: columns(d => [[4, `${format(d.wind / power)}×10${superscript(Math.log10(power))} erg/s`, 'carried out through the top']]) }
    });
    // where the free energy comes from and where it goes (10²⁶ erg/s)
    const flows = powers(days), values = flows.flatMap(p => [p.fed / 1e26, p.friction / 1e26]), low = Math.min(0, ...values), high = Math.max(...values, 1), unit26 = ticksTo(high - low).at(1), sum = f => flows.reduce((s, p) => s + f(p) * p.span, 0) / flows.reduce((s, p) => s + p.span, 0) / 1e26;
    const budget = flows.length > 1 ? chart({
        width: 1180, height: 280, label: 'The free energy fed and destroyed', x: xAxis,
        y: { min: low * 1.05, max: high * 1.05, ticks: Array.from({ length: Math.floor(high * 1.05 / unit26) - Math.ceil(low * 1.05 / unit26) + 1 }, (_, n) => +((Math.ceil(low * 1.05 / unit26) + n) * unit26).toPrecision(6)), format: v => format(v), label: 'Power, 10²⁶ erg/s' },
        bands, series: [{ name: 'fed by the photosphere', slot: 1, points: flows.map(p => [p.t / year, p.fed / 1e26]) }, { name: 'destroyed by the friction', slot: 2, points: flows.map(p => [p.t / year, p.friction / 1e26]) }],
        hover: { columns: flows.filter((_, n) => n % 2 === 0).map(p => ({ x: p.t / year, rows: [[null, `year ${(p.t / year).toFixed(2)}`, ''], [1, `${format(p.fed / 1e26)}×10²⁶ erg/s`, 'fed by the photosphere'], [2, `${format(p.friction / 1e26)}×10²⁶ erg/s`, 'destroyed by the friction'], ['ref', `${format(p.wind / 1e26)}×10²⁶ erg/s`, 'carried out by the wind']] })) }
    }) : '';
    const openTop = Math.max(...days.flatMap(d => [d.open, d.openPotential])) / 1e22;
    const open = chart({
        width: 1180, height: 280, label: 'Open flux', x: xAxis,
        y: { min: 0, max: openTop * 1.15, ticks: ticksTo(openTop * 1.15), format: v => String(v), label: 'Open flux, 10²² Mx' },
        bands, series: [{ name: 'with currents', slot: 1, points: days.map(d => [d.t / year, d.open / 1e22]) }, { name: 'potential', slot: 'ref', points: days.map(d => [d.t / year, d.openPotential / 1e22]) }],
        hover: { columns: columns(d => [[1, `${format(d.open / 1e22)}×10²² Mx`, 'with currents'], ['ref', `${format(d.openPotential / 1e22)}×10²² Mx`, 'potential']]) }
    });

    // the helicity put in since the start, by the rule, and what the corona holds of it
    const put = Object.fromEntries(sources.filter(([name]) => days.some(d => d.put?.[name])).map(([name]) => { let sum = 0; return [name, days.map(d => sum += byRule(d.put[name] ?? [0, 0]))]; })), all = days.map((_, n) => Object.values(put).reduce((s, list) => s + list[n], 0));
    let gathered = 0;
    const left = days.map(d => gathered += byRule(d.left ?? [0, 0])), held = counts.map(c => [c.t / year, byRule(c.helicity) / 1e44]), curves = [...held.map(h => h[1]), ...Object.values(put).flat().map(v => v / 1e44), ...left.map(v => v / 1e44)], least = Math.min(0, ...curves), largest = Math.max(...curves);
    // what has crossed the equator from the north to the south: it counts twice by the rule, for it leaves the one and comes to the other
    const crossed = held.length ? (held.at(-1)[1] - (all.at(-1) - left.at(-1)) / 1e44) / 2 : NaN;
    // the books of both hemispheres together (10⁴⁴ Mx²): what the scheme has made or lost by itself is what is missing
    const both = ([north, south]) => (north + south) / 1e44, books = { put: days.reduce((s, d) => s + Object.values(d.put).reduce((a, v) => a + both(v), 0), 0), left: days.reduce((s, d) => s + both(d.left ?? [0, 0]), 0), held: both(counts.at(-1)?.helicity ?? [NaN, NaN]), moved: days.reduce((s, d) => s + Object.values(d.put).reduce((a, v) => a + Math.abs(v[0]) + Math.abs(v[1]), 0), 0) / 1e44 };
    const unit = ticksTo((largest - least) * 1.1).at(1), helicityTicks = Array.from({ length: Math.floor((largest * 1.1 - Math.floor(least / unit) * unit) / unit + 1e-9) + 1 }, (_, n) => +((Math.floor(least / unit) + n) * unit).toPrecision(6));
    const helicity = chart({
        width: 1180, height: 340, label: 'Helicity put in and held', x: xAxis,
        y: { min: helicityTicks[0], max: Math.max(largest * 1.1, helicityTicks.at(-1)), ticks: helicityTicks, format: v => format(v), label: 'Helicity by the rule, 10⁴⁴ Mx²' },
        bands, series: [...sources.filter(([name]) => put[name]).map(([name, title, slot]) => ({ name: title, slot, points: days.map((d, n) => [d.t / year, put[name][n] / 1e44]) })), { name: 'left through the top', slot: 5, points: days.map((d, n) => [d.t / year, left[n] / 1e44]) }, { name: 'in the corona', slot: 'ref', points: held }],
        hover: { columns: columns((d, n) => [...sources.filter(([name]) => put[name]).map(([name, title, slot]) => [slot, `${format(put[name][n] / 1e44)}×10⁴⁴ Mx²`, title]), ['ref', `${format(all[n] / 1e44)}×10⁴⁴ Mx²`, 'all of them'], [5, `${format(left[n] / 1e44)}×10⁴⁴ Mx²`, 'left through the top']]) }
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
    // the chirality of the channels by time and latitude
    const byLatitude = counts.length > 1 && counts[0].skew.bands ? chart({
        width: 1180, height: 320, label: 'Chirality of the channels by latitude', x: xAxis, y: { min: -90, max: 90, ticks: [-90, -60, -30, 0, 30, 60, 90], format: v => `${v}°`, label: 'Latitude' }, left: 56,
        image: `data:image/png;base64,${png(1000, 288, chiralityMap(counts.map(c => c.skew.bands), 1000, 288)).toString('base64')}`
    }) : '';
    const lines = counts.reduce((sum, c) => ({ nd: sum.nd + c.skew.north.dextral, ns: sum.ns + c.skew.north.sinistral, sd: sum.sd + c.skew.south.dextral, ss: sum.ss + c.skew.south.sinistral }), { nd: 0, ns: 0, sd: 0, ss: 0 });
    const strongLines = counts.reduce((sum, c) => ({ nd: sum.nd + c.skew.strongNorth.dextral, ns: sum.ns + c.skew.strongNorth.sinistral, sd: sum.sd + c.skew.strongSouth.dextral, ss: sum.ss + c.skew.strongSouth.sinistral }), { nd: 0, ns: 0, sd: 0, ss: 0 });
    const highLines = counts.reduce((sum, c) => ({ nd: sum.nd + c.skew.highNorth.dextral, ns: sum.ns + c.skew.highNorth.sinistral, sd: sum.sd + c.skew.highSouth.dextral, ss: sum.ss + c.skew.highSouth.sinistral }), { nd: 0, ns: 0, sd: 0, ss: 0 });
    const ruleOf = t => (t.nd + t.ss) / (t.nd + t.ns + t.sd + t.ss);
    const total = counts.reduce((sum, c) => ({ nd: sum.nd + c.north.dextral, ns: sum.ns + c.north.sinistral, sd: sum.sd + c.south.dextral, ss: sum.ss + c.south.sinistral }), { nd: 0, ns: 0, sd: 0, ss: 0 });
    const kept = total.nd + total.ss, every = kept + total.ns + total.sd, share = every ? kept / every : NaN;
    const table = `<div class="scroll"><table><thead><tr><th class="text"></th>${['Inversion lines, dextral', 'sinistral', 'keeping the rule', 'Strong lines, keeping the rule', 'Polar crowns, keeping the rule', 'Filaments, dextral', 'sinistral', 'keeping the rule'].map(h => `<th class="wrap">${h}</th>`).join('')}</tr></thead><tbody>
        <tr><td class="text">North</td><td>${format(100 * lines.nd / (lines.nd + lines.ns))}%</td><td>${format(100 * lines.ns / (lines.nd + lines.ns))}%</td><td>${format(100 * lines.nd / (lines.nd + lines.ns))}%</td><td>${format(100 * strongLines.nd / (strongLines.nd + strongLines.ns))}%</td><td>${format(100 * highLines.nd / (highLines.nd + highLines.ns))}%</td><td>${total.nd}</td><td>${total.ns}</td><td>${format(100 * total.nd / Math.max(total.nd + total.ns, 1))}%</td></tr>
        <tr><td class="text">South</td><td>${format(100 * lines.sd / (lines.sd + lines.ss))}%</td><td>${format(100 * lines.ss / (lines.sd + lines.ss))}%</td><td>${format(100 * lines.ss / (lines.sd + lines.ss))}%</td><td>${format(100 * strongLines.ss / (strongLines.sd + strongLines.ss))}%</td><td>${format(100 * highLines.ss / (highLines.sd + highLines.ss))}%</td><td>${total.sd}</td><td>${total.ss}</td><td>${format(100 * total.ss / Math.max(total.sd + total.ss, 1))}%</td></tr>
        <tr><td class="text">Both</td><td></td><td></td><td>${format(100 * ruleOf(lines))}%</td><td>${format(100 * ruleOf(strongLines))}%</td><td>${format(100 * ruleOf(highLines))}%</td><td>${total.nd + total.sd}</td><td>${total.ns + total.ss}</td><td>${format(100 * share)}%</td></tr></tbody></table></div>`;
    const mean = days.reduce((s, d, n) => s + free[n] / d.potential, 0) / days.length;
    const numbers = `<table><thead><tr><th class="text">This model</th><th class="text">Value</th><th class="text">Observed or modeled elsewhere</th></tr></thead><tbody>${[
        ['Free energy, mean over the run', `${format(100 * mean)}% of the potential energy`, 'global magnetofrictional models of cycle 24: ~14% with untwisted regions, 20–25% with twisted ones (Yeates 2024)'],
        ...budget ? [['Free energy that the photosphere feeds the corona, on average', `${format(sum(p => p.fed))}×10²⁶ erg/s: ${format(sum(p => p.friction))} that the friction destroys, ${format(sum(p => p.wind))} that the wind carries out through the top, ${format(sum(p => p.gain))} that is kept, less ${format(-sum(p => p.pull))} that the wind brings by drawing the field out`, 'the friction stands for all that turns the energy of the field into heat, flares and moving gas; the corona loses some 2×10²⁸ erg/s even when it is quiet (3×10⁵ erg cm⁻² s⁻¹, Withbroe & Noyes 1977), so the slow moves of the field are not what keeps it hot']] : [],
        ['Inversion lines sheared by the hemispheric rule (weighted by the jump of B_r)', `${format(100 * ruleOf(lines))}%; ${format(100 * ruleOf(strongLines))}% of those between fields over ${cfg.skew.strong} G apart`, 'filaments and their channels: ~80–90% (Martin et al. 1994; Pevtsov et al. 2003); the same measure in a model, in the rise: 56–58% without helicity condensation, 68–70% with 200 km²/s, 76–78% with 500, 83–86% with 1000 (Mackay et al. 2018)'],
        [`Channels of the polar crowns (poleward of ${cfg.skew.high ?? 50}°) keeping the rule`, `${format(100 * ruleOf(highLines))}%`, 'polar crown filaments keep it as well as any (Martin et al. 1994)'],
        ['Filaments (dips over inversion lines) keeping the rule', `${format(100 * share)}% of ${every} (counted every ${cfg.frames} days)`, '~80–90%'],
        ...ropes ? [['Flux ropes at a time, mean', format(ropes.mean), 'by the same recipe 19–48 through a cycle (Yeates & Mackay 2009; Yeates et al. 2010); ~11 by lines of much helicity (Lowder & Yeates 2017)'],
            ['Ropes that let go', `${gone.length}, ${format(gone.length / span)} a day`, 'similar models: 0.24 a day over 1996–2014 (Lowder & Yeates 2017), 0.4 at the minimum and up to 1.5 near the maximum (Yeates 2014); the Sun throws out some thirty times as many, 0.7–0.9 a day at a minimum and 3.7 two years after it (Lamy & Gilardy 2022)']] : [],
        ['Bursts of the wind power', `${events.length}, ${format(events.length / span)} a day`, 'the same count of the Poynting flux through the top gives 0.13 a day over cycle 24, at most 13 in 27 days (Yeates 2024, read off Fig. 7)'],
        ...Number.isFinite(books.held) ? [['The books of helicity, both hemispheres together', `${format(books.put)}×10⁴⁴ Mx² put in, ${format(books.left)} left through the top, ${format(books.held)} held: ${format(books.put - books.left - books.held)} missing, ${format(100 * Math.abs(books.put - books.left - books.held) / books.moved)}% of all that was moved`, 'the scheme should neither make nor lose any; what is missing is the error of a day\'s sums and of the steps in time']] : [],
        ['Helicity put in, by the rule', `${format(all.at(-1) / 1e44)}×10⁴⁴ Mx² in ${format(span / year)} years: ${sources.filter(([name]) => put[name]).map(([name, title]) => `${format(put[name].at(-1) / 1e44)} by ${title}`).join(', ')}; ${format(left.at(-1) / 1e44)} left through the top${held.length ? `, ${format(held.at(-1)[1])} held; ${format(Math.abs(crossed))} carried across the equator from the ${crossed > 0 ? 'north to the south' : 'south to the north'}` : ''}`, 'the regions of a whole cycle bring (0.6–5)×10⁴⁶ Mx² of either sign by the estimates in the literature'],
        ['Open flux, mean', `${format(days.reduce((s, d) => s + d.open, 0) / days.length / 1e22)}×10²² Mx with currents, ${format(days.reduce((s, d) => s + d.openPotential, 0) / days.length / 1e22)}×10²² Mx potential`, 'the potential field gives half or less of the open flux measured in the wind; the outflow alone makes up 30–40% of the gap (Rice & Yeates 2021), currents and eruptions more (Yeates et al. 2010)']
    ].map(([a, b, c]) => `<tr><td class="text wrap">${escape(a)}</td><td class="text wrap">${escape(b)}</td><td class="text muted wrap">${escape(c)}</td></tr>`).join('')}</tbody></table>`;

    const views = snapshots.map(s => `<div class="panel"><h3>Year ${(s.t / year).toFixed(2)}</h3>
        <p>${s.groups} filaments (${s.count.north.dextral} dextral and ${s.count.north.sinistral} sinistral in the north, ${s.count.south.dextral} and ${s.count.south.sinistral} in the south); the inversion lines ${format(100 * s.skew.rule)}% sheared by the rule; ${s.twisted} of ${cfg.lines} field lines twisted a turn or more.</p>
        <div class="pair"><img class="view" alt="field lines by twist" src="data:image/png;base64,${s.lines}"><img class="view" alt="H-alpha" src="data:image/png;base64,${s.halpha}"></div>
        <img class="map" alt="filaments" src="data:image/png;base64,${s.map}"></div>`).join('');

    const [nr, ns, np] = cfg.grid;
    const body = [
        `<header><h1>The corona with currents</h1><p>Magnetofriction on a grid of the kind of stage 2 (${nr} × ${ns} × ${np} cells) from the potential field of year ${(start / year).toFixed(2)} for ${format(cfg.years)} year${cfg.years === 1 ? '' : 's'}, driven by the photosphere of stage 1: its B_r through the boundary,${cfg.shear ? ' the differential rotation and the meridional flow shearing the field along the polarity inversion lines,' : ''}${cfg.condensation ? ` the vortical flows of the supergranules twisting it there (helicity condensation: ζ = ${format(cfg.condensation.strength)} sin λ Ω(λ)/Ω(0) km²/s, counterclockwise in the north${cfg.condensation.strong ? `, and less where the field is strong, over 1 + (B_r / ${cfg.condensation.strong} G)²` : ''}),` : ''} and the regions that come up where they are${cfg.twist ? `, each with a helicity over the square of its flux of ${cfg.twist.scatter} (N(0, 1) − ${cfg.twist.slope} λ), λ its latitude in degrees` : ''}. Relaxation 1/ν = ${format(cfg.relaxation.surface)} cm²/s at the photosphere growing as r${cfg.relaxation.power === 2 ? '²' : '^' + cfg.relaxation.power} to ${format(cfg.relaxation.surface * cfg.source ** cfg.relaxation.power)} cm²/s at the source surface, hyperdiffusion ${format(cfg.hyperdiffusion ?? 0)} cm⁴/s, an outflow of ${cfg.outflow.speed} km/s at the source surface; ${history.steps} steps a day on the ${cfg.device === 'gpu' ? 'GPU' : 'CPU'}, ${format(seconds / 60)} minutes in all.</p></header>`,
        figure('Free energy, open flux and eruptions', `The energy of the field beyond that of the potential field of the same photosphere, stored in sheared and twisted structures; the power with which the moves of the photosphere feed it and that with which the friction destroys it; the flux through the source surface; and the power the wind carries out through it, v B_h² / 4π, averaged over each day. The narrow bands: over the energy, the days a flux rope let go; over the wind, its bursts, counted when the power rises above the lowest since the previous burst by the mean power of the run, ${format(meanWind / 10 ** Math.floor(Math.log10(meanWind)))}×10${superscript(Math.floor(Math.log10(meanWind)))} erg/s.`,
            legend([['line s2', 'free energy'], ['band', 'a rope lets go'], ['zone', 'maximum of the cycle']]) + energy + (budget && legend([['line s1', 'fed by the photosphere'], ['line s2', 'destroyed by the friction']]) + budget) + legend([['line s1', 'with currents'], ['line ref', 'potential field']]) + open + legend([['line s4', 'wind power'], ['band', 'burst']]) + wind),
        figure('Helicity', 'What the moves of the photosphere have put into the corona since the start, by what moves it, what has left through the top, and what the corona holds. Counted by the hemispheric rule, positive where it is negative in the north and positive in the south; what is put in and neither held nor gone through the top has crossed the equator, and counts twice there, as gone from one hemisphere and as come to the other, where its sign is against the rule.',
            legend([...sources.filter(([name]) => put[name]).map(([, title, slot]) => [`line s${slot}`, title]), ['line s5', 'left through the top'], ['line ref', 'in the corona']]) + helicity),
        ...ropes ? [figure('The ropes that let go', `Flux ropes are found every ${cfg.ropes.every === 1 ? 'day' : `${cfg.ropes.every} days`} by the forces on their axes (Yeates 2014) and followed. One has let go when it was twisted by half a turn or more and under 1.25 R within ten days, went up by 25 Mm or more, and then was over 1.4 R, or over 1.3 R when it was last seen and not found for three days more (it rises), or with half of the flux that passed it leaving through the top and not found any more (it opens). The ${Math.min(gone.length, cfg.ropes.keep)} largest by the flux of all the lines that pass them, as they were on the last day near their least height; the corona of that day is kept in the file.`,
            `<div class="scroll"><table><thead><tr><th>Year</th><th>Latitude</th><th>Longitude</th><th>Height, Mm</th><th>Length, Mm</th><th>Flux, 10²⁰ Mx</th><th>Turns, mean</th><th>most</th><th>Decay index</th><th>Known for, days</th><th class="text">Its top from then on, Mm</th><th class="text">It</th><th class="text">File</th></tr></thead><tbody>${[...gone].sort((p, q) => q.flux - p.flux).slice(0, cfg.ropes.keep).map(g => `<tr><td>${(g.day / year).toFixed(2)}</td><td>${g.latitude.toFixed(0)}°</td><td>${g.longitude.toFixed(0)}°</td><td>${g.height.toFixed(0)}</td><td>${g.length.toFixed(0)}</td><td>${format(g.flux / 1e20)}</td><td>${g.turns.toFixed(2)}</td><td>${g.most.toFixed(2)}</td><td>${g.strap >= 0.5 && Number.isFinite(g.index) ? g.index.toFixed(2) : '—'}</td><td>${g.age.toFixed(0)}</td><td class="text">${(g.tops ?? []).map(v => v.toFixed(0)).join(', ')}</td><td class="text">${g.how ?? ''}</td><td class="text">state-${g.call}.bin</td></tr>`).join('')}</tbody></table></div>`)] : [],
        figure('Filaments and the hemispheric rule', `Dextral filament channels should dominate in the north and sinistral ones in the south (Martin et al. 1994). Two measures: the skew of the low corona (under ${cfg.skew.height} R) over the polarity inversion lines, as Mackay et al. (2018) take it, each piece of line weighted by the jump of B_r across it; and the filaments, dips of field lines over the inversion lines, where prominence plasma can rest, joined into groups, dextral orange and sinistral cyan in the maps. The band marks the observed 80–90%. Under the first chart the same skew by time and latitude: orange where dextral channels prevail, blue where sinistral ones do, pale where they balance or there are few; by the rule the north is orange and the south blue.`,
            legend([['line s3', 'inversion lines'], ['line s1', `strong inversion lines (B_r over ${cfg.skew.strong} G apart)`], ['line s4', `polar crowns (poleward of ${cfg.skew.high ?? 50}°)`], ['line s5', 'filaments'], ['zone', 'observed']]) + ruleChart + byLatitude + legend([['line s3', 'filaments keeping the rule'], ['line s5', 'against it']]) + filamentsChart + table + numbers),
        figure('The corona during the run', 'Left: field lines from footpoints spread evenly over the photosphere, closed ones from white to green with their twist (a turn or more is green), open ones by polarity, over the magnetogram. Right: the Sun in Hα: the dips seen against the disk absorb as filaments, those beyond the limb shine as prominences. Below: the photosphere with the filaments, dextral orange and sinistral cyan.',
            `<div class="panels wide">${views}</div>`)
    ].join('');
    return page('The corona with currents', body);
};
