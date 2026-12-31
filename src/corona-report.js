import { chart, escape, format } from './charts.js';
import { described } from './heating.js';
import { figure, legend, page } from './page.js';

// The page of a corona run (stage 2): the open flux and the tilt of the current sheet over the cycles; at the minima and maxima the
// field lines, the source surface, the open field on the photosphere and the synthetic EUV and X-ray images; the numbers against
// the observed Sun

const year = 365.25;

export const coronaReport = ({ config, history, snapshots, seconds }) => {
    const cfg = config.corona, { records, first, end, maxima } = history;
    const xAxis = { min: first / year, max: end / year, ticks: [], format: v => String(Math.round(v)), label: 'Time, years from the start of the run' };
    for (let y = Math.ceil(xAxis.min / 2) * 2; y <= xAxis.max; y += 2) xAxis.ticks.push(y);
    const bands = maxima.slice(1).map(t => ({ x0: t / year - 0.04, x1: t / year + 0.04, kind: 'zone' }));
    const columns = rows => records.filter((_, k) => k % 2 === 0).map(r => ({ x: r.t / year, rows: [[null, `year ${format(r.t / year)}`, ''], ...rows(r)] }));

    const openTop = Math.max(...records.map(r => r.open)) / 1e22;
    const open = chart({
        width: 1180, height: 300, label: 'Open flux', x: xAxis,
        y: { min: 0, max: openTop * 1.15, ticks: [0, 1, 2, 3, 4, 5, 6, 8].filter(v => v <= openTop * 1.15), format: v => String(v), label: 'Open flux, 10²² Mx' },
        bands, series: [{ name: 'open flux', slot: 1, points: records.map(r => [r.t / year, r.open / 1e22]) }],
        hover: { columns: columns(r => [[1, `${format(r.open / 1e22)}×10²² Mx`, 'open flux'], [3, `${format(r.dipole)} G`, 'axial dipole'], ['ref', `${format(r.unsigned / 1e23)}×10²³ Mx`, 'unsigned flux of the photosphere']]) }
    });
    const dipoleTop = Math.max(...records.map(r => Math.abs(r.dipole)));
    const dipole = chart({
        width: 1180, height: 260, label: 'Axial dipole', x: xAxis,
        y: { min: -dipoleTop * 1.15, max: dipoleTop * 1.15, ticks: [-4, -3, -2, -1, 0, 1, 2, 3, 4].filter(v => Math.abs(v) <= dipoleTop * 1.15), format: v => String(v), label: 'Axial dipole, G' },
        bands, series: [{ name: 'axial dipole', slot: 3, points: records.map(r => [r.t / year, r.dipole]) }, { name: 'zero', slot: 'ref', points: [[xAxis.min, 0], [xAxis.max, 0]] }],
        hover: { columns: columns(r => [[3, `${format(r.dipole)} G`, 'axial dipole']]) }
    });
    const tilt = chart({
        width: 1180, height: 300, label: 'Tilt of the heliospheric current sheet', x: xAxis,
        y: { min: 0, max: 90, ticks: [0, 15, 30, 45, 60, 75, 90], format: v => `${v}°`, label: 'Tilt of the current sheet' },
        bands, series: [{ name: 'tilt', slot: 2, points: records.map(r => [r.t / year, r.tilt]) }],
        hover: { columns: columns(r => [[2, `${format(r.tilt)}°`, 'highest latitude of the neutral line']]) }
    });

    const edge = latitude => Math.abs(latitude) > 89.9 ? 'none' : `${format(latitude)}°`; // a cap closed at the pole has no hole
    const rows = snapshots.map(s => [s.name, format(s.t / year), format(s.open / 1e22), `${format(s.tilt)}°`, `${format(100 * s.share)}%`, `${edge(s.north)}, ${edge(s.south)}`,
        `${format(s.temperature.median / 1e6)}, ${format(s.temperature.hot / 1e6)}`, `${format(s.heat / 1e27)}, ${format(s.light / 1e27)}`]);
    const table = `<div class="scroll"><table><thead><tr><th class="text">Snapshot</th><th>Year</th><th>Open flux, 10²² Mx</th><th>Tilt of the sheet</th><th>Open area</th><th>Polar holes reach, N and S</th><th>Loops, median and 95%, MK</th><th>Their heat, and what of it they radiate above 0.3 MK, 10²⁷ erg s⁻¹</th></tr></thead><tbody>${rows.map(r =>
        `<tr>${r.map((v, i) => `<td${i ? '' : ' class="text"'}>${escape(v)}</td>`).join('')}</tr>`).join('')}</tbody></table></div>`;
    const observed = `<table><thead><tr><th class="text">The observed Sun</th><th class="text">Value</th></tr></thead><tbody>${[
        ['Tilt of the current sheet (WSO, source surface at 2.5 R)', 'about 5–15° near the minima, 70–80° near the maxima'],
        ['Open flux from the interplanetary field', '4.8–6.2 × 10²² Mx in July 2010 (Linker et al. 2017), 4–10 in 2014 (Heinemann et al. 2024); PFSS models of observed magnetograms give about half of it (the open flux problem)'],
        ['Polar coronal holes at a minimum', 'reaching down to ~60° (the caps above 60° are 13% of the surface)'],
        ['Temperatures of the corona', 'quiet Sun 1.1–1.6 MK, the cores of active regions 3–4 MK'],
        ['Losses of the corona', 'the quiet Sun 3 × 10⁵ erg cm⁻² s⁻¹, active regions 10⁷ (Withbroe & Noyes 1977): 18 × 10²⁷ erg s⁻¹ for a wholly quiet Sun; of them radiated by plasma of 0.3–5 MK 5.8 × 10²⁷ in the second half of 2010 and 10.6 in early 2014 (Schonfeld et al. 2017, 3.4 and 6.4 from the side toward us)']
    ].map(([a, b]) => `<tr><td class="text">${escape(a)}</td><td class="text">${escape(b)}</td></tr>`).join('')}</tbody></table>`;

    const views = snapshots.map(s => `<div class="panel"><h3>${escape(s.name)}, year ${format(s.t / year)}</h3>
        <p>Open flux ${format(s.open / 1e22)}×10²² Mx, current sheet up to ${format(s.tilt)}°, open field over ${format(100 * s.share)}% of the photosphere.</p>
        <div class="pair"><img class="view" alt="field lines" src="data:image/png;base64,${s.lines}"><img class="view" alt="EUV" src="data:image/png;base64,${s.euv}"></div>
        <div class="pair"><img class="view" alt="X-rays" src="data:image/png;base64,${s.xray}"><div><img class="map" alt="source surface" src="data:image/png;base64,${s.source}"><img class="map" alt="open field" src="data:image/png;base64,${s.holes}"></div></div></div>`).join('');

    const [nr, ns, np] = cfg.grid;
    const body = [
        `<header><h1>The potential corona</h1><p>The field above the photosphere of stage 1 (the same config and seed), current-free out to a source surface at ${cfg.source} R where it turns radial (PFSS), on a grid of ${nr} × ${ns} × ${np} cells uniform in ln r, cos θ and φ; the source surface every ${cfg.every} days, the whole volume at the minima and maxima. ${records.length} coronae in ${format(seconds)} s.</p></header>`,
        figure('Open flux and the current sheet', 'The flux through the source surface, which the solar wind carries into the heliosphere, follows the axial dipole of the photosphere: largest near the minima, when the polar fields are strongest, and smallest at the reversals. The neutral line of the source surface, the base of the heliospheric current sheet, lies near the equator at the minima and swings to high latitudes at the maxima.',
            legend([['line s1', 'open flux'], ['zone', 'maximum']]) + open + legend([['line s3', 'axial dipole of the photosphere']]) + dipole + legend([['line s2', 'tilt of the current sheet']]) + tilt + table + observed),
        figure('The corona at the minima and maxima', `Each panel: field lines from footpoints spread evenly over the photosphere out to the source surface, over the magnetogram of the disk (closed white; open orange from positive field and blue from negative); a synthetic image like the 193 Å band of AIA and one of soft X-rays out to 1.6 R, from ${cfg.hot.lines} loops, each in the steady state that it has by ${described(config.heating, true)}, or, where it has none that lasts and evaporates, condenses and drains for ever, in the nearest to it on the way from heat spread evenly (${snapshots.map(s => `${format(100 * s.restless / s.temperature.loops)}%`).join(', ')} of the closed ones in turn); the source surface (B_r, red positive and blue negative, the neutral line in black) and the photosphere with its open field tinted (orange positive, blue negative). The disks face longitude 0.`,
            `<div class="panels wide">${views}</div>`)
    ].join('');
    return page('The potential corona', body);
};
