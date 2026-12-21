import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { chart, escape, format, logTicks } from './charts.js';
import { Lsun, Mm, Msun, Rsun, day } from './constants.js';
import { figure, legend, page } from './page.js';
import { png } from './png.js';
import { disk, whiteLight } from './render.js';
import { sphereGrid } from './sphere.js';
import { loadStar } from './star.js';

// The page of the star (stage 0): what the activity models take from the stellar model's profile — size, gravity, the
// convective envelope with its mixing length convection, the turnover times and the Rossby number — and a view of the disk.
// `npm run star [-- other.json]` writes runs/<start>-star/report.html
const file = process.argv[2] ?? 'config.json', config = JSON.parse(readFileSync(file, 'utf8'));
const star = loadStar(config.star.profile, config.star), { envelope: e, faces } = star, alpha = config.star.alpha;

const draw = whiteLight(disk({ size: 420, radius: 0.46, inclination: config.spin.inclination }), star.Teff, { grid: config.spin.grid });
const quiet = new Float32Array(2 * 4).fill(1), view = png(420, 420, draw(quiet, sphereGrid(2, 4).sample, null, null, 0)).toString('base64');

// by depth under the surface in a log scale, deep on the left: the layers just under the photosphere, where the velocity peaks and
// convection ends, get room
const depth = f => (1 - f.r) * star.R / Mm;
const dAxis = { min: 0.05, max: 200, log: true, reverse: true, ticks: [0.1, 0.3, 1, 3, 10, 30, 100], format: v => String(v), label: 'Depth under the surface, Mm' };
const hover = f => [[null, `${format(depth(f))} Mm deep, r/R ${format(f.r, 4)}`, ''], [1, `${format(f.v / 100)} m/s`, 'velocity'], [2, `${format(f.hp / Mm)} Mm`, 'H_P'],
    ['ref', `${format(f.rho)} g/cm³`, 'density'], ['ref', `${format(f.T / 1e6)} MK`, 'temperature'], ['ref', format(f.share), 'share of the flux in convection']];
const columns = faces.map(f => ({ x: depth(f), rows: hover(f) }));
const vLocal = faces.reduce((best, f) => Math.abs(f.r - star.local) < Math.abs(best.r - star.local) ? f : best);

const velocity = chart({
    width: 560, height: 360, label: 'Convective velocity across the envelope',
    x: dAxis, y: { min: 5, max: 5000, log: true, ticks: logTicks(5, 5000, [1, 3]), format: v => String(v), label: 'Velocity, m/s' },
    series: [{ name: 'velocity', slot: 1, points: faces.map(f => [depth(f), Math.max(f.v / 100, 5)]) }, { name: 'local turnover', slot: 1, dots: true, dotsOnly: true, points: [[depth(vLocal), vLocal.v / 100]] }],
    labels: [{ x: depth(vLocal), y: vLocal.v / 100, text: `τ local = α H_P / v = ${format(star.tauLocal / day)} d`, dx: 12, dy: 24 }],
    hover: { columns }
});

const heights = chart({
    width: 560, height: 360, label: 'Pressure scale height and mixing length across the envelope',
    x: dAxis, y: { min: 0.03, max: 300, log: true, ticks: logTicks(0.03, 300, [1, 3]), format: v => String(v), label: 'Length, Mm' },
    series: [{ name: 'H_P', slot: 2, points: faces.map(f => [depth(f), f.hp / Mm]) }, { name: 'ℓ = α H_P', slot: 3, points: faces.map(f => [depth(f), alpha * f.hp / Mm]) },
        { name: 'depth', slot: 'ref', points: faces.map(f => [depth(f), depth(f)]) }],
    hover: { columns }
});

const rows = [
    ['Mass', `${format(star.M / Msun)} M☉`, ''],
    ['Radius', `${format(star.R / Rsun, 4)} R☉ = ${format(star.R / Mm)} Mm`, ''],
    ['Luminosity', `${format(star.L / Lsun, 4)} L☉`, ''],
    ['Effective temperature', `${Math.round(star.Teff)} K`, '5772 K'],
    ['Surface gravity', `${format(star.g / 100)} m/s²`, '274 m/s²'],
    ['Envelope base', `${format(e.base)} R, ${format(e.depth / Mm)} Mm deep`, '0.713 R, 200 Mm'],
    ['Envelope mass', `${format(100 * e.mass)}% of M`, ''],
    ['At the base: H_P, T, ρ', `${format(e.hpBase / Mm)} Mm, ${format(e.TBase / 1e6)} MK, ${format(e.rhoBase)} g/cm³`, ''],
    ['Local turnover time', `${format(star.tauLocal / day)} d at r = ${format(star.local)} R`, ''],
    ['Global turnover time ∫ dr/v', `${format(star.tauGlobal / day)} d`, '37.5 d'],
    ['Equator rotation period, sidereal', `${format(star.period)} d`, ''],
    ['Rossby number, local · global', `${format(star.rossby.local)} · ${format(star.rossby.global)}`, '']
];
const table = `<table><thead><tr><th class="text">Quantity</th><th class="text">This model</th><th class="text">Reference</th></tr></thead><tbody>${rows.map(([name, value, ref]) =>
    `<tr><td class="text">${escape(name)}</td><td class="text">${escape(value)}</td><td class="text muted">${escape(ref)}</td></tr>`).join('')}</tbody></table>`;

const { A, B, C } = config.star.rotation;
const body = [
    `<header><h1>The star</h1><p>From the stellar model's profile <code>${escape(config.star.profile)}</code> at ${format(star.age / 1e9)} Gyr, mixing length α = ${alpha}. The activity models take from it the size, the gravity and the convective envelope; the rotation is that of the solar magnetic features, Ω = ${A} ${B} sin²λ ${C} sin⁴λ µrad/s (Snodgrass 1983, sidereal).</p></header>`,
    figure('The star and its numbers', 'The disk in white light, colored as a black body of T<sub>eff</sub>, darkened toward the limb as a grey atmosphere, the axis leaning 7° toward the viewer; lines every 30°. References: the IAU nominal values, the helioseismic base of the convection zone (Christensen-Dalsgaard et al. 1991), the global turnover time of a solar model by Kim & Demarque (1996).',
        `<div class="pair"><div><img class="view" alt="The disk of the star" src="data:image/png;base64,${view}"></div><div class="scroll">${table}</div></div>`),
    figure('Convection by the mixing length theory', 'The velocity follows from the convective flux, v³ = α ∇ad F<sub>conv</sub> / 4ρ: tens of m/s deep down, near 3 km/s 0.1 Mm under the photosphere, where radiation takes the flux over and convection stops. The local turnover time is taken half a mixing length above the base; the global one is the time to rise through the whole envelope.',
        `<div class="pair"><div>${legend([['line s1', 'convective velocity']])}${velocity}</div><div>${legend([['line s2', 'pressure scale height H_P'], ['line s3', 'mixing length'], ['line ref', 'depth itself']])}${heights}</div></div>`)
].join('');

const stamp = new Date(Date.now() - new Date().getTimezoneOffset() * 60000).toISOString().slice(0, 19).replace('T', '_').replaceAll(':', '-');
const dir = join('runs', `${stamp}-star`);
mkdirSync(dir, { recursive: true });
writeFileSync(join(dir, 'report.html'), page('The star', body));
console.log(rows.map(([name, value]) => `${name}: ${value}`).join('\n'));
console.log(`→ ${join(dir, 'report.html')}`);
