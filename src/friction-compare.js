import { readFileSync } from 'node:fs';
import { eruptions } from './friction-report.js';

// Magnetofriction runs side by side, `npm run compare -- runs/<a> runs/<b> ...`: by half-years and over each run, the filament
// channels keeping the hemispheric rule (all, on strong lines, at the polar crowns), the filaments (dips) keeping it, the free
// energy, the open flux against the potential field's, the wind power and its bursts; then the polar crowns by phase of the
// cycle. The first year is left out of the phases: a corona started from the potential field is remembered at high latitudes for
// about a year (Yeates & Mackay 2012). The late rise is the last 16 months before the maximum of the cycle.

const year = 365.25, late = 4 / 3;
const percent = x => Number.isFinite(x) ? `${(100 * x).toFixed(0)}%` : '—';
const mean = (list, f) => list.reduce((sum, x) => sum + f(x), 0) / list.length;

// the share of the channels keeping the rule (dextral in the north, sinistral in the south): kind '' for all, 'strong', 'high'
const rule = (counts, kind) => {
    let keep = 0, all = 0;
    for (const { skew } of counts) {
        const north = skew[kind ? `${kind}North` : 'north'], south = skew[kind ? `${kind}South` : 'south'];
        keep += north.dextral + south.sinistral;
        all += north.dextral + north.sinistral + south.dextral + south.sinistral;
    }
    return keep / all;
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

// rows of cells into columns, the first one to the left
const table = rows => {
    const widths = rows[0].map((_, n) => Math.max(...rows.map(row => row[n].length)));
    return rows.map(row => row.map((cell, n) => n ? cell.padStart(widths[n]) : cell.padEnd(widths[n])).join('   ')).join('\n');
};

for (const dir of process.argv.slice(2)) {
    const cfg = JSON.parse(readFileSync(`${dir}/config.json`, 'utf8')).friction, history = JSON.parse(readFileSync(`${dir}/history.json`, 'utf8'));
    const { days, counts, maxima } = history, { events } = eruptions(days), t0 = days[0].t, end = days.at(-1).t + 1;
    const within = (list, a, b) => list.filter(x => x.t >= a && x.t < b);
    const row = (label, a, b) => {
        const c = within(counts, a, b), d = within(days, a, b), n = within(events, a, b).length;
        return [label, percent(rule(c, '')), percent(rule(c, 'strong')), percent(rule(c, 'high')), percent(filaments(c)),
            `${(100 * mean(d, x => (x.energy - x.potential) / x.potential)).toFixed(1)}%`, `×${(mean(d, x => x.open) / mean(d, x => x.openPotential)).toFixed(2)}`,
            mean(d, x => x.wind).toExponential(1), String(n)];
    };
    const halves = [];
    for (let a = t0; a < end; a += year / 2) halves.push(row(`${(a / year).toFixed(1)}–${(Math.min(a + year / 2, end) / year).toFixed(1)}`, a, Math.min(a + year / 2, end)));
    console.log(`\n${dir}: ${cfg.grid.join(' × ')} cells, ${history.steps} steps a day, η ${cfg.resistivity} cm²/s, condensation ` +
        `${cfg.condensation ? cfg.condensation.vorticity + ' s⁻¹' : 'off'}, shear ${cfg.shear ? 'on' : 'off'}, channels under ${cfg.skew.height} R`);
    console.log(table([['years', 'channels', 'strong', 'polar crowns', 'filaments', 'free energy', 'open flux', 'wind, erg/s', 'eruptions'],
        ...halves, row('all', t0, end)]));
    // the maximum of the cycle within the run, or the nearest
    const max = maxima.reduce((best, m) => Math.abs(m - (t0 + end) / 2) < Math.abs(best - (t0 + end) / 2) ? m : best, maxima[0]);
    const phases = [['first year', t0, t0 + year], ['rise', t0 + year, max - late * year], ['late rise', max - late * year, max], ['after the maximum', max, end],
        ['all but the first year', t0 + year, end]].filter(([, a, b]) => b > a);
    console.log(`polar crowns keeping the rule by phase (maximum at ${(max / year).toFixed(2)}): ` +
        phases.map(([name, a, b]) => `${name} (${(a / year).toFixed(2)}–${(Math.min(b, end) / year).toFixed(2)}) ${percent(rule(within(counts, a, b), 'high'))}`).join(', '));
}
