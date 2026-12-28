import { chart, escape, format } from './charts.js';
import { butterfly as butterflyImage, scatter } from './maps.js';
import { figure, legend, page } from './page.js';
import { png } from './png.js';

// The page of a surface run (stage 1): the cycle in spots and flux, the polar fields and the axial dipole with their reversals,
// the butterfly diagrams of the emergence and of the field, synoptic maps and views of the disk at the minima and maxima, and the
// numbers against the observed Sun

const year = 365.25, rad = 180 / Math.PI, power = x => `<sup>${x}</sup>`;
const dataUri = buffer => `data:image/png;base64,${buffer.toString('base64')}`;

// when a monthly series changes sign within [from, to) days, the first crossing (by linear interpolation), else null
const crossing = (months, key, from, to, month) => {
    for (let k = 1; k < months.length; k++) {
        const t0 = (months[k - 1].m + 0.5) * month, t1 = (months[k].m + 0.5) * month, a = months[k - 1][key], b = months[k][key];
        if (t1 < from || t0 >= to || a * b > 0 || a === b) continue;
        return t0 + (t1 - t0) * a / (a - b);
    }
    return null;
};

export const surfaceReport = ({ config, star, history, butterfly, emerged, snapshots, sphere, seconds, regionsTotal }) => {
    const s = config.surface, { months, month, cycleLength, first, maxima } = history, count = s.cycles.count;
    const shown = months.filter(m => (m.m + 0.5) * month >= first), years = m => (m.m + 0.5) * month / year;
    const xAxis = { min: first / year, max: (count + 1) * cycleLength / year, ticks: [], format: v => String(Math.round(v)), label: 'Time, years from the start of the run' };
    for (let y = Math.ceil(xAxis.min / 2) * 2; y <= xAxis.max; y += 2) xAxis.ticks.push(y);
    const maximumBands = maxima.slice(1).map(t => ({ x0: t / year - 0.04, x1: t / year + 0.04, kind: 'zone' }));
    const columns = rows => shown.filter((_, k) => k % 2 === 0).map(m => ({ x: years(m), rows: [[null, `year ${format(years(m))}`, ''], ...rows(m)] }));

    // the activity: monthly mean spot area and unsigned flux
    const spotTop = Math.max(...shown.map(m => m.spots), 1);
    const activity = chart({
        width: 1180, height: 300, label: 'Monthly mean sunspot area', x: xAxis,
        y: { min: 0, max: spotTop * 1.1, ticks: [0, 500, 1000, 1500, 2000, 2500, 3000, 4000, 5000].filter(v => v <= spotTop * 1.1), format: v => String(v), label: 'Spot area, MSH' },
        bands: maximumBands, series: [{ name: 'spot area', slot: 4, points: shown.map(m => [years(m), m.spots]) }],
        hover: { columns: columns(m => [[4, `${format(m.spots)} MSH`, 'spot area'], ['ref', String(m.regions), 'regions emerged']]) }
    });
    const fluxTop = Math.max(...shown.map(m => m.unsigned)) / 1e23;
    const fluxChart = chart({
        width: 1180, height: 260, label: 'Unsigned flux', x: xAxis,
        y: { min: 0, max: fluxTop * 1.1, ticks: [0, 0.5, 1, 1.5, 2, 2.5, 3, 4, 5].filter(v => v <= fluxTop * 1.1), format: v => String(v), label: 'Unsigned flux, 10²³ Mx' },
        bands: maximumBands, series: [{ name: 'unsigned flux', slot: 1, points: shown.map(m => [years(m), m.unsigned / 1e23]) }],
        hover: { columns: columns(m => [[1, `${format(m.unsigned / 1e23)}×10²³ Mx`, 'unsigned flux'], ['ref', format(m.net / m.unsigned), 'net over unsigned']]) }
    });

    // the polar fields and the axial dipole
    const top = Math.max(...shown.flatMap(m => [Math.abs(m.north), Math.abs(m.south), Math.abs(m.dipole)]));
    const ticks = [];
    for (let v = -Math.ceil(top); v <= Math.ceil(top); v += Math.ceil(top) > 6 ? 2 : 1) ticks.push(v);
    const polar = chart({
        width: 1180, height: 360, label: 'Polar fields and the axial dipole', x: xAxis,
        y: { min: -top * 1.1, max: top * 1.1, ticks, format: v => String(v), label: 'Field, G' },
        bands: maximumBands,
        series: [{ name: 'north cap', slot: 1, points: shown.map(m => [years(m), m.north]) }, { name: 'south cap', slot: 2, points: shown.map(m => [years(m), m.south]) },
            { name: 'axial dipole', slot: 3, points: shown.map(m => [years(m), m.dipole]) }, { name: 'zero', slot: 'ref', points: [[xAxis.min, 0], [xAxis.max, 0]] }],
        hover: { columns: columns(m => [[1, `${format(m.north)} G`, 'north of 60°'], [2, `${format(m.south)} G`, 'south of −60°'], [3, `${format(m.dipole)} G`, 'axial dipole']]) }
    });

    // the butterfly diagrams: where the regions emerge, and the mean field of each ring
    const latAxis = { min: -90, max: 90, ticks: [-90, -60, -30, 0, 30, 60, 90], format: v => `${v}°`, label: 'Latitude' };
    const reported = butterfly.filter(b => b.t >= first);
    const fieldDiagram = chart({
        width: 1180, height: 360, label: 'Butterfly diagram of the field', x: xAxis, y: latAxis, left: 56,
        image: dataUri(png(1000, 300, butterflyImage(reported.map(b => b.column), sphere.nTheta, 1000, 300, s.views.butterfly)))
    });
    const points = emerged.filter(([t]) => t >= first).map(([t, lat]) => [(t / year - xAxis.min) / (xAxis.max - xAxis.min), (lat * rad + 90) / 180]);
    const emergenceDiagram = chart({
        width: 1180, height: 300, label: 'Butterfly diagram of the emergence', x: xAxis, y: { ...latAxis, min: -50, max: 50, ticks: [-45, -30, -15, 0, 15, 30, 45] }, left: 56,
        image: dataUri(png(1000, 240, scatter(points.map(([x, y]) => [x, (y * 180 - 90 + 50) / 100]), 1000, 240)))
    });

    // the cycles one by one: reversals and the field at the end
    const rows = [];
    for (let n = 1; n <= count; n++) {
        const from = n * cycleLength, to = (n + 1) * cycleLength, max = maxima[n];
        const north = crossing(months, 'north', from, to, month), south = crossing(months, 'south', from, to, month), dipole = crossing(months, 'dipole', from, to, month);
        const atEnd = months.filter(m => (m.m + 0.5) * month >= to - 365.25 && (m.m + 0.5) * month < to);
        const mean = key => atEnd.reduce((sum, m) => sum + m[key], 0) / atEnd.length;
        const inCycle = months.filter(m => (m.m + 0.5) * month >= from && (m.m + 0.5) * month < to);
        const after = t => t === null ? 'none' : `${((t - max) / year).toFixed(1)} yr`;
        rows.push([`${n}`, after(north), after(south), after(dipole), format(mean('north')), format(mean('south')), format(mean('dipole')),
            format(Math.max(...inCycle.map(m => m.spots))), format(Math.max(...inCycle.map(m => m.unsigned)) / 1e23), String(inCycle.reduce((sum, m) => sum + m.regions, 0))]);
    }
    const table = `<table><thead><tr><th>Cycle</th><th>North reverses</th><th>South reverses</th><th>Dipole reverses</th><th>North cap at the end, G</th><th>South cap, G</th><th>Dipole, G</th><th>Peak spot area, MSH</th><th>Peak unsigned flux, 10²³ Mx</th><th>Regions</th></tr></thead><tbody>${rows.map(r => `<tr>${r.map(c => `<td>${escape(c)}</td>`).join('')}</tr>`).join('')}</tbody></table>`;
    const observed = `<table><thead><tr><th class="text">The observed Sun</th><th class="text">Value</th></tr></thead><tbody>${[
        ['Polar fields reverse', 'near the maximum, within about a year or two after it'],
        ['Mean field poleward of ~60° at a minimum', 'several G (Jiang et al. 2014)'],
        ['Monthly mean sunspot area at the maxima of cycles 19–24', '~1000–4000 MSH on the side seen; the model\'s is summed over the whole star'],
        ['Total unsigned flux at the maximum of cycle 24', '4.0 × 10²³ Mx on maps as smooth as these (Yeates 2020), 7.9 × 10²³ on pixels of 0.6° (Yoshida et al. 2026): this model leaves out the small scales']
    ].map(([a, b]) => `<tr><td class="text">${escape(a)}</td><td class="text">${escape(b)}</td></tr>`).join('')}</tbody></table>`;

    // the snapshots
    const views = snapshots.map(snap => `<div class="panel"><h3>${escape(snap.name)}, year ${format(snap.t / year)}</h3>
        <div class="pair"><img class="view" alt="white light" src="data:image/png;base64,${snap.white}"><img class="view" alt="magnetogram" src="data:image/png;base64,${snap.field}"></div>
        <img class="map" alt="synoptic map" src="data:image/png;base64,${snap.map}"></div>`).join('');

    const { grid: [nTheta, nPhi], diffusion, flow, decay, cycles: c, regions: r, spots: sp } = s;
    const body = [
        `<header><h1>The magnetic field of the surface</h1><p>Flux transport over ${count} cycles after one of spin-up from a dipole of ${s.initial} G: ${regionsTotal.toLocaleString('en-US')} bipolar regions emerged in all, computed in ${format(seconds)} s on a ${nTheta} × ${nPhi} grid with a step of ${s.step} d. The differential rotation of the magnetic features (Snodgrass 1983), a poleward flow of ${flow.speed} m/s fading out at ${flow.cutoff}° (Jiang et al. 2014), diffusion of ${diffusion} km²/s (the models use 250–600)${decay ? `, decay over ${decay} years` : ''}. Cycles of ${c.period} years with ${c.regions} regions each by the laws of cycle 24: fluxes over ${format(r.flux.least)} Mx a polarity, log-normal about 10${power(r.flux.middle)} with ${r.flux.spread} dex and cut off as exp(−Φ / ${format(r.flux.taper)} Mx); belts from ${r.latitude.start}° drifting to the equator over ${r.latitude.efold} months (Hathaway 2011); poles ${r.separation.at}° log₁₀(Φ / ${format(r.separation.from)} Mx) apart; tilts of ${r.tilt.joy}° sin λ with a wide scatter, ${format(100 * (r.against?.share ?? 0))}% of the regions against Hale's law; ${format(100 * (r.nests?.share ?? 0))}% of them beside one that came up before. Spots of ${format(sp.flux)} Mx a millionth of the hemisphere, each losing ${sp.decay} MSH a day.</p></header>`,
        figure('The cycles', 'Monthly means of the area covered by spots and of the unsigned flux; the gray lines mark the maxima of the emergence. The spots are drawn from the regions, the flux is that of the transported field.',
            legend([['line s4', 'spot area']]) + activity + legend([['line s1', 'unsigned flux']]) + fluxChart),
        figure('Polar fields and the axial dipole', 'The mean radial field poleward of ±60° and the axial dipole D = (3/4π) ∫ B cos θ dΩ. The trailing polarities of each cycle, which emerge closer to the poles by Joy\'s law, are carried poleward and reverse the polar fields; the leading ones cancel across the equator.',
            legend([['line s1', 'north cap'], ['line s2', 'south cap'], ['line s3', 'axial dipole'], ['zone', 'maximum']]) + polar + table + observed),
        figure('Butterfly diagrams', `Top: where the regions emerge, darker where more do. Bottom: the mean radial field of each latitude, red positive and blue negative, saturated at ±${s.views.butterfly} G (square-root scale): the streams of trailing flux surging to the poles.`,
            emergenceDiagram + fieldDiagram),
        figure('The surface at the minima and maxima', `The disk in white light (spots, and faculae near the limb) and its magnetogram B<sub>r</sub>, white positive and black negative, linear and saturated at ±${s.views.saturation} G; below, the synoptic map of the whole surface in the frame of the rotation, longitude 0–360° from the left. The disks face longitude 0.`,
            `<div class="panels wide">${views}</div>`)
    ].join('');
    return page('The magnetic field of the surface', body);
};
