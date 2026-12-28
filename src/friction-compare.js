import { existsSync, readFileSync } from 'node:fs';
import { Rsun } from './constants.js';
import { courses } from './filaments.js';
import { bursts, powers } from './friction-report.js';

// Magnetofriction runs side by side, `npm run compare -- runs/<a> runs/<b> ...`: by half-years and over each run, the filament
// channels keeping the hemispheric rule (all, on strong lines, at the polar crowns), the filaments (dips) keeping it, the free
// energy, the open flux against the potential field's, the wind power and its bursts, the ropes that let go; then the polar crowns by
// phase of the cycle, the channels by latitude; and of several runs the mean and the scatter of each measure, for one draw of the regions is one draw of chance.
// The first year is left out of the phases and of the means: a corona started from the potential field is remembered at high latitudes
// for about a year (Yeates & Mackay 2012). The late rise is the last 16 months before the maximum of the cycle.

const year = 365.25, late = 4 / 3;
const percent = x => Number.isFinite(x) ? `${(100 * x).toFixed(0)}%` : '—';
const mean = (list, f) => list.reduce((sum, x) => sum + f(x), 0) / list.length;

// the share of the channels keeping the rule (dextral in the north, sinistral in the south): kind '' for all, 'strong', 'high'
const rule = (counts, kind) => {
    let keep = 0, all = 0;
    for (const { skew } of counts) {
        if (!skew?.[kind ? `${kind}North` : 'north']) continue;
        const north = skew[kind ? `${kind}North` : 'north'], south = skew[kind ? `${kind}South` : 'south'];
        keep += north.dextral + south.sinistral;
        all += north.dextral + north.sinistral + south.dextral + south.sinistral;
    }
    return keep / all;
};

// the same by latitude, every 10° from the equator; and by how the inversion line runs, on the lines below 45° of latitude and above
const byLatitude = counts => Array.from({ length: 9 }, (_, n) => {
    let keep = 0, all = 0;
    for (const { skew } of counts) for (const m of [2 * n, 2 * n + 1]) {
        const [northDextral, northSinistral] = skew.bands[18 + m], [southDextral, southSinistral] = skew.bands[17 - m];
        keep += northDextral + southSinistral;
        all += northDextral + northSinistral + southDextral + southSinistral;
    }
    return keep / all;
});
const byCourse = (counts, where) => {
    const sums = courses.slice(1).map((_, n) => counts.reduce(([a, b], { skew }) => [a + skew.course[where][n][0], b + skew.course[where][n][1]], [0, 0])), all = sums.reduce((s, [a, b]) => s + a + b, 0);
    return sums.map(([a, b], n) => `${courses[n]}…${courses[n + 1]}° ${percent(a / (a + b))} (of ${percent((a + b) / all)} of them)`).join(', ');
};

// the share of the filaments keeping it
const filaments = counts => {
    let keep = 0, all = 0;
    for (const { north, south } of counts) {
        keep += north.dextral + south.sinistral;
        all += north.dextral + north.sinistral + south.dextral + south.sinistral;
    }
    return keep / all;
};

// the ropes under 1.44 R at a time from a day on, in the mean of the searches
const ropesFrom = (dir, from) => {
    const file = `${dir}/ropes.jsonl`;
    if (!existsSync(file)) return NaN;
    const looks = readFileSync(file, 'utf8').trim().split('\n').map(line => JSON.parse(line)).filter(look => look.t >= from);
    return mean(looks, look => look.ropes.filter(rope => rope.height < 0.44 * Rsun / 1e8).length);
};

// rows of cells into columns, the first one to the left
const table = rows => {
    const widths = rows[0].map((_, n) => Math.max(...rows.map(row => row[n].length)));
    return rows.map(row => row.map((cell, n) => n ? cell.padStart(widths[n]) : cell.padEnd(widths[n])).join('   ')).join('\n');
};

const measures = [], names = ['channels, %', 'strong, %', 'polar crowns, %', 'filaments, %', 'free energy, %', 'open flux over potential', 'open flux, 10²² Mx', 'wind, 10²⁴ erg/s', 'free energy fed, 10²⁶ erg/s', 'destroyed by the friction', 'bursts a year', 'ropes at a time', 'ropes gone a year', 'helicity by the rule a year, 10⁴⁴ Mx²: condensation', 'shear', 'twist', 'births', 'left'];
for (const dir of process.argv.slice(2)) {
    const cfg = JSON.parse(readFileSync(`${dir}/config.json`, 'utf8')).friction, history = JSON.parse(readFileSync(`${dir}/history.json`, 'utf8'));
    const { days, counts, maxima } = history, { events } = bursts(days), gone = history.ropes?.gone.map(g => ({ t: g.day })) ?? null, t0 = days[0].t, end = days.at(-1).t + 1;
    const within = (list, a, b) => list.filter(x => x.t >= a && x.t < b);
    const row = (label, a, b) => {
        const c = within(counts, a, b), d = within(days, a, b), n = within(events, a, b).length, r = gone ? String(within(gone, a, b).length) : '—';
        return [label, percent(rule(c, '')), percent(rule(c, 'strong')), percent(rule(c, 'high')), percent(filaments(c)),
            `${(100 * mean(d, x => (x.energy - x.potential) / x.potential)).toFixed(1)}%`, `×${(mean(d, x => x.open) / mean(d, x => x.openPotential)).toFixed(2)}`,
            mean(d, x => x.wind).toExponential(1), String(n), r];
    };
    const halves = [];
    for (let a = t0; a < end - 2; a += year / 2) halves.push(row(`${(a / year).toFixed(1)}–${(Math.min(a + year / 2, end) / year).toFixed(1)}`, a, Math.min(a + year / 2, end)));
    console.log(`\n${dir}: ${cfg.grid.join(' × ')} cells, ${history.steps} steps a day, ${cfg.resistivity !== undefined ? `resistivity ${cfg.resistivity} cm²/s` : `hyperdiffusion ${cfg.hyperdiffusion ?? 0} cm⁴/s`}, condensation ` +
        `${!cfg.condensation ? 'off' : cfg.condensation.strength ? `${cfg.condensation.strength} km²/s` : `${cfg.condensation.vorticity} s⁻¹`}, shear ${cfg.shear ? 'on' : 'off'}, channels under ${cfg.skew?.height ?? '—'} R`);
    console.log(table([['years', 'channels', 'strong', 'polar crowns', 'filaments', 'free energy', 'open flux', 'wind, erg/s', 'bursts', 'ropes gone'],
        ...halves, row('all', t0, end)]));
    // the maximum of the cycle within the run, or the nearest
    const max = maxima.reduce((best, m) => Math.abs(m - (t0 + end) / 2) < Math.abs(best - (t0 + end) / 2) ? m : best, maxima[0]);
    const phases = [['first year', t0, t0 + year], ['rise', t0 + year, max - late * year], ['late rise', max - late * year, max], ['after the maximum', max, end],
        ['all but the first year', t0 + year, end]].map(([name, a, b], n) => [name, n ? Math.max(a, t0 + year) : a, Math.min(b, end)]).filter(([, a, b]) => b > a);
    console.log(`polar crowns keeping the rule by phase (maximum at ${(max / year).toFixed(2)}): ` +
        phases.map(([name, a, b]) => `${name} (${(a / year).toFixed(2)}–${(Math.min(b, end) / year).toFixed(2)}) ${percent(rule(within(counts, a, b), 'high'))}`).join(', '));
    // over the run but its first year (or all of a shorter one)
    const from = end - t0 > 1.5 * year ? t0 + year : t0, c = within(counts, from, end);
    if (c[0]?.skew?.bands) console.log(`channels keeping the rule by latitude, every 10° from the equator: ${byLatitude(c).map(percent).join(', ')}`);
    if (c[0]?.skew?.course) for (const [where, name] of [['low', 'below'], ['high', 'above']]) console.log(`channels ${name} 45° keeping the rule by how the inversion line runs (0° along the parallel, more where its western end is the nearer to the pole): ${byCourse(c, where)}`);
    const d = within(days, from, end), years = (end - from) / year, byRule = ([north, south]) => (south - north) / 1e44 / years;
    measures.push([100 * rule(c, ''), 100 * rule(c, 'strong'), 100 * rule(c, 'high'), 100 * filaments(c), 100 * mean(d, x => (x.energy - x.potential) / x.potential), mean(d, x => x.open) / mean(d, x => x.openPotential), mean(d, x => x.open) / 1e22, mean(d, x => x.wind) / 1e24, ...['fed', 'friction'].map(name => { const list = powers(d); return list.reduce((sum, p) => sum + p[name] * p.span, 0) / list.reduce((sum, p) => sum + p.span, 0) / 1e26; }),
        within(events, from, end).length / years, ropesFrom(dir, from), gone ? within(gone, from, end).length / years : NaN, ...['condensation', 'shear', 'twist', 'births'].map(name => d.reduce((sum, x) => sum + byRule(x.put?.[name] ?? (x.put ? [0, 0] : [NaN, NaN])), 0)), d.reduce((sum, x) => sum + byRule(x.left ?? [NaN, NaN]), 0)]);
}
if (measures.length > 1) {
    const show = v => Number.isFinite(v) ? String(+v.toPrecision(3)) : '—', spread = q => { const list = measures.map(m => m[q]).filter(Number.isFinite), average = mean(list, v => v); return [show(average), list.length > 1 ? show(Math.sqrt(list.reduce((sum, v) => sum + (v - average) ** 2, 0) / (list.length - 1))) : '—']; };
    console.log(`\nwithout the first year, the runs in the order given, their mean and the scatter of one run about it:\n${table([['', ...measures.map((_, n) => `run ${n + 1}`), 'mean', 'scatter'], ...names.map((name, q) => [name, ...measures.map(m => show(m[q])), ...spread(q)])])}`);
}
