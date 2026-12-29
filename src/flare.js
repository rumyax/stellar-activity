import { axis } from './axis.js';
import { k, mp } from './constants.js';
import { ideal } from './eos.js';
import { mhd } from './mhd.js';
import { thinSheets } from './resistivity.js';
import { spread, steadyLine } from './steady.js';
import { chis, tops, alphas } from './thread.js';
import { units } from './units.js';

// The standard flare in 2.5D (stage 5e), after Yokoyama & Shibata (2001) and Ruan, Xia & Keppens (2020): a vertical current sheet B_y =
// B₀ tanh(x/w) with a guide field B_z = B₀/cosh(x/w), so that |B| = B₀ everywhere and no force acts, rooted in a chromosphere and
// standing through a stratified corona. Reconnection is triggered by a blob of resistivity at the height of the X point and then goes
// on by itself, by a resistivity that sets in where the sheet has thinned to a few cells (resistivity.js); with the constants of Ruan
// et al. it was the grid that reconnected. Gravity, Spitzer conduction along the field (with TRAC, saturated if asked), optically thin
// losses and a steady heating that holds the corona. Either this is the one law of the chain (heating.js) for a line that goes up
// through the top of the box and comes down as far beyond it, and the corona the steady state of such a line or, as it has none that
// lasts, the nearest to it (steady.js). Or, as Ruan et al. have it (config.json `published`), the temperature grows with height as a
// constant conductive flux F_c down to the transition region makes it, T = (3.5 F_c (y − y_tr)/κ₀ + T_tr^{7/2})^{2/7}, and each row
// whose starting temperature is at least `heating.from` is heated by its losses less what conduction brings into it, never below zero;
// none in the transition region and the chromosphere, which the conductive flux from above and the floor of the losses hold. (A heating
// that balanced their rows too, ~10³ times the coronal rate, stayed behind in them as soon as the transition region moved and boiled
// the low corona off within ~100 s, flare or not.) The starting atmosphere is relaxed first as a column of the same cells under the
// same physics (`relax` seconds), so that the flare starts from the discrete balance of the core, the transition region spread by TRAC
// as it will be. Unlike Ruan et al., no electron beams: they found the evaporation driven by conduction all the same; the chromosphere
// isothermal instead of VAL-C, gravity uniform instead of falling off as 1/r², and the losses of Klimchuk, Patsourakos & Cargill (2008)
// instead of Colgan et al. (2008).
//
// The cells are equal up to `height`; from there the box may go on to `reach` in cells that widen upward by `growth` of the way: a
// top as near as theirs, at 100 Mm, comes into the flare itself. The jet from the X point is there at 60 s, and from 75 s on the
// flux reconnected 20–30% faster than under a top twice or three times as high. The sides are open, where theirs let nothing
// through, unless `sides` is 'wall'. The columns are equal too, unless `columns` has them narrow at the sheet and wider away from it.
//
// Units: 10 Mm, 10⁹ cm⁻³ and 1 MK, fully ionized hydrogen, as theirs: velocity 128.5 km/s, time 77.8 s, field 1.86 G, η 1.285·10¹⁶
// cm² s⁻¹. Coordinates of the core run from 0: x = 0 is the left side, the sheet stands at the middle

const Mm = 1e8;
const losses = T => { let q = 0; while (T > tops[q]) q++; return chis[q] * T ** alphas[q]; };

// cfg (config.json `flare`): { cells: [nx, ny up to `height`], columns: { cell, within (Mm), growth } or none for nx equal ones,
// width, height, reach (Mm), growth, sides ('outflow' | 'wall'), field (G), sheet (Mm), chromosphere: { temperature (K), top (Mm),
// smoothing (Mm) }, conduction: { coefficient, saturation, stages, trac }, gravity (cm s⁻²), courant (the core's 0.7 without it),
// relax (s), top: { above (K), scale (Mm), straight }, trigger: { eta, height, radius (Mm), until (s) }, anomalous: { thickness (Mm),
// strength } (resistivity.js), or as Ruan et al. have it { coefficient, threshold, max, scale (Mm; none: the same at any height) }
// once the trigger is over, or null, uniform (cm² s⁻¹) } and law, heating(…) (heating.js); or with a heating of its own, { from (K) },
// and corona: { flux (erg cm⁻² s⁻¹), base (K), density (cm⁻³), at (Mm) } → { m, u, eos, T(y), n(y) after the relaxation, the heating };
// with relax: false the atmosphere as computed (a run carried on from its state needs no relaxing)
export const flare = (cfg, { relax = true, law = null } = {}) => {
    const u = units({ length: 1e9, density: 1e9 * mp, temperature: 1e6 }), eos = ideal({ T0: u.temperature });
    const width = cfg.width * Mm / u.length, height = cfg.height * Mm / u.length, near = cfg.columns;
    const across = near ? axis({ high: width / 2, zones: [{ to: near.within * Mm / u.length, cell: near.cell * Mm / u.length }], growth: near.growth, symmetric: true }) : undefined;
    const equal = cfg.cells[1], nx = across ? across.length : cfg.cells[0], hy = height / equal, taller = cfg.reach * Mm / u.length >= height + hy; // (a row less would be a sliver that holds down the step of all)
    if (nx % 2) throw new Error(`the flare's sheet stands on the face between the two middle columns: ${nx} columns have none`);
    // the rows: their widths, their middles and which of them holds a height
    const up = [...Array(equal).fill(hy), ...(taller ? axis({ low: height, high: cfg.reach * Mm / u.length, zones: [{ to: height, cell: hy }], growth: cfg.growth ?? 0.03 }) : [])], ny = up.length, middle = up.map((_, j) => (j + 0.5) * hy);
    for (let j = equal, y = height; j < ny; y += up[j++]) middle[j] = y + up[j] / 2;
    const row = y => { if (y < height || !taller) return Math.min(equal - 1, Math.floor(y / hy)); let j = equal; while (j + 1 < ny && y > middle[j] + up[j] / 2) j++; return j; }, unequal = taller || across ? { widths: [across, taller ? up : undefined] } : {};
    const { temperature: Tch, top, smoothing } = cfg.chromosphere, kappa = cfg.conduction.coefficient, own = cfg.heating;

    // the corona: its temperature (K) at a height (Mm), its density (cm⁻³) at the height `at`, and by the law its heating
    const corona = own ? (({ flux, base, density, at }) => ({ density, at, T: yMm => (3.5 * flux * Math.max(yMm - top, 0) * Mm / kappa + base ** 3.5) ** (2 / 7) }))(cfg.corona) : (() => {
        const L = 2 * ((middle[ny - 1] + up[ny - 1] / 2) * u.length - top * Mm), at = 10, up2 = s => Math.min(s, L - s), { s } = spread([0, L], []), B = s.map(() => cfg.field);
        const line = steadyLine({ s, B, z: s.map(up2), H: law.along(s, B) }, { conduction: kappa });
        const read = (a, x) => { let q = 0; while (q < s.length - 2 && s[q + 1] < x) q++; return a[q] + (a[q + 1] - a[q]) * (x - s[q]) / (s[q + 1] - s[q]); };
        const way = yMm => Math.min(Math.max((yMm - top) * Mm, 0), L / 2);
        return { density: read(line.n, way(at)), at, T: yMm => read(line.T, way(yMm)), heating: yMm => law.rate(cfg.field, way(yMm), cfg.field, L - way(yMm), cfg.field) };
    })();

    // the temperature of the atmosphere (K) at height y (code units): that corona over an isothermal chromosphere, joined smoothly across
    // the transition region
    const coronal = corona.T;
    const temperature = y => { const yMm = y * u.length / Mm; return Tch + (coronal(yMm) - Tch) * 0.5 * (1 + Math.tanh((yMm - top) / smoothing)); };

    // the pressure of each row in the discrete hydrostatic balance of the core, p_{j+1} − p_j = (ρ_j h_j + ρ_{j+1} h_{j+1}) g/2, from
    // the density asked for at the height `at`
    const g = -cfg.gravity * u.length / u.velocity ** 2, theta = middle.map(y => temperature(y) / u.temperature);
    const p = new Float64Array(ny), anchor = Math.max(0, row(corona.at * Mm / u.length));
    p[anchor] = corona.density / u.n0 * theta[anchor];
    for (let j = anchor; j + 1 < ny; j++) p[j + 1] = p[j] * (1 + g * up[j] / (2 * theta[j])) / (1 - g * up[j + 1] / (2 * theta[j + 1]));
    for (let j = anchor; j > 0; j--) p[j - 1] = p[j] * (1 - g * up[j] / (2 * theta[j])) / (1 + g * up[j - 1] / (2 * theta[j - 1]));
    let rho = Float64Array.from(p, (v, j) => v / theta[j]), pressure = p;

    // the heating that holds the corona, row by row: the law's, or n²Λ(T) less the heat conduction brings into the row along the
    // vertical field, in the rows at `heating.from` and above
    const heating = (() => {
        if (!own) return middle.map(y => corona.heating(y * u.length / Mm));
        const T = theta.map(v => v * u.temperature), q = i => i < 0 || i + 1 >= ny ? 0 : -kappa * ((T[i] + T[i + 1]) / 2) ** 2.5 * (T[i + 1] - T[i]) / ((up[i] + up[i + 1]) / 2 * u.length);
        const from = own.from ?? cfg.corona.base;
        return T.map((t, j) => t < from ? 0 : Math.max(0, (rho[j] * u.n0) ** 2 * losses(t) + (q(j) - q(j - 1)) / (up[j] * u.length)));
    })();

    const B0 = cfg.field / u.field, w = cfg.sheet * Mm / u.length, x0 = width / 2, tr = cfg.trigger, an = cfg.anomalous;
    const radiation = axis => ({ units: u, floor: Tch, heating: { profile: heating, axis } });
    const conduction = { units: u, coefficient: kappa, stages: cfg.conduction.stages, saturation: cfg.conduction.saturation, trac: cfg.conduction.trac ?? false };
    // the open top, where it is hotter than top.above, lets the ghosts' temperature fall off over top.scale (Ruan et al. 2020: −T/20 Mm
    // above 5 MK), so that the jet's heat leaves instead of piling up against it; and with top.straight the field leaves it at right
    // angles, as theirs does. With the field copied outward instead, the tension of a plasmoid that came up to it was not balanced
    // there: it hung on, plasma was drawn in through the top at up to 2900 km/s, and the run broke down
    const open = cfg.top ? { above: cfg.top.above / u.temperature, scale: cfg.top.scale * Mm / u.length, straight: cfg.top.straight ?? false } : null;

    // the resistivity of thin sheets, from the start on, for the Alfvén speed beside the sheet at the trigger's height (before the
    // relaxation, so that a run carried on, which relaxes nothing, has the same); or that of a drift speed once the trigger is over, as
    // Ruan et al. have it
    const beside = B0 / Math.sqrt(rho[row(tr.height * Mm / u.length)]), thin = ({ thickness, strength }) => thinSheets({ thickness: thickness * Mm / u.length, strength }, { field: B0, alfven: beside });
    const drifting = ({ coefficient, threshold, max, scale }) => ({ coefficient, threshold, max, from: tr.until / u.time, ...(scale ? { height: { axis: 1, center: tr.height * Mm / u.length, scale: scale * Mm / u.length } } : {}) });

    // the relaxation: a column of the same rows, the field along it, the same physics
    if (relax && cfg.relax > 0) {
        const column = mhd({ cells: [ny], extent: [height], ...(taller ? { widths: [up] } : {}), eos, boundary: [['linetied', 'open']], gravity: [g, 0, 0], courant: cfg.courant ?? undefined, radiation: radiation(0), conduction, open });
        column.set(x => { const j = row(x); return { rho: rho[j], p: p[j], bx: B0 }; });
        while (column.time < cfg.relax / u.time - 1e-12) column.step(cfg.relax / u.time - column.time);
        rho = Float64Array.from({ length: ny }, (_, j) => column.value(column.rho, j));
        pressure = Float64Array.from({ length: ny }, (_, j) => column.value(column.pr, j));
    }

    const m = mhd({
        cells: [nx, ny], extent: [width, height], ...unequal, eos, boundary: [cfg.sides ?? 'outflow', ['linetied', 'open'], 'periodic'],
        gravity: [0, g, 0], courant: cfg.courant ?? undefined, open,
        radiation: radiation(1), conduction,
        resistivity: {
            uniform: (cfg.uniform ?? 0) / (u.length * u.velocity),
            trigger: { eta: tr.eta, center: [x0, tr.height * Mm / u.length], radius: tr.radius * Mm / u.length, until: tr.until / u.time },
            ...(an ? { anomalous: an.thickness ? thin(an) : drifting(an) } : {}),
        },
    });
    m.set((x, y) => { const j = row(y); return { rho: rho[j], p: pressure[j], bz: B0 / Math.cosh((x - x0) / w) }; },
        (x, y) => [0, 0, -B0 * w * Math.log(Math.cosh((x - x0) / w))]);
    return { m, u, eos, temperature: Array.from(rho, (r, j) => eos.temperature(r, pressure[j])), density: Array.from(rho, v => v * u.n0), heating };
};

// GOES's two channels, 1–8 Å and 0.5–4 Å (keV), and the thermal free-free emission of fully ionized hydrogen into a band, erg cm⁻³
// s⁻¹: the spectrum 6.8·10⁻³⁸ n_e n_i T^{−1/2} e^{−hν/kT} ḡ per Hz (Rybicki & Lightman 1979, 5.14b) integrated over the band,
// 1.42·10⁻²⁷ ḡ √T n² (e^{−ε₁/kT} − e^{−ε₂/kT}), with a Gaunt factor ḡ = 1.2. Lines and recombination left out, so the fluxes are
// lower bounds of what GOES would see (as the continuum-only syntheses of Ruan et al. 2020 and Druett et al. 2024)
export const goesBands = { long: [1.55, 12.4], short: [3.1, 24.8] };
const keV = 8.617333e-8; // kT in keV per K
export const freeFree = (n, T, [e1, e2]) => 1.42e-27 * 1.2 * Math.sqrt(T) * n * n * (Math.exp(-e1 / (keV * T)) - Math.exp(-e2 / (keV * T)));
// the temperature an isothermal plasma needs to give the ratio short/long of the two channels
export const goesTemperature = ratio => {
    let lo = 1e5, hi = 1e9;
    for (let it = 0; it < 80; it++) { const mid = Math.sqrt(lo * hi), r = freeFree(1, mid, goesBands.short) / freeFree(1, mid, goesBands.long); if (r < ratio) lo = mid; else hi = mid; }
    return Math.sqrt(lo * hi);
};
export const goesClass = flux => { const letters = [['X', 1e-4], ['M', 1e-5], ['C', 1e-6], ['B', 1e-7], ['A', 1e-8]], [letter, base] = letters.find(([, v]) => flux >= v) ?? ['A', 1e-8]; return `${letter}${(flux / base).toFixed(1)}`; };

// the X and the O points along the sheet, from the field across it row by row (B_x on the face between the two middle columns, code
// units): the extrema of A_z up that face, A_z zero at the photosphere, where no E_z moves it, each { row (whose low edge it is), y
// (Mm), a (A_z) }; `lowest` and `principal` X point, the latter with the reconnected flux below it
export const sheet = (m, u, across) => {
    const ny = m.n[1], gy = m.g[1], tall = m.wide[1], up = q => (m.middle[1][gy + q] - tall[gy + q] / 2) * u.length / Mm;
    const az = new Float64Array(ny + 1);
    for (let j = 0; j < ny; j++) az[j + 1] = az[j] + across[j] * tall[gy + j];
    // the shallow extrema (a contrast under a thousandth of the deepest) are merged away. With B₀ > 0 the field crosses the sheet
    // leftward in the loops below an X point and rightward above it, so X points are minima of A_z and O points (the plasmoids) maxima
    let extrema = [];
    // (the chromosphere and the transition region, below 5 Mm, ripple A_z without reconnecting anything: skipped)
    for (let j = 1; j < ny; j++) if ((az[j] - az[j - 1]) * (az[j + 1] - az[j]) < 0 && up(j) > 5) extrema.push({ row: j, y: up(j), a: az[j], max: az[j] > az[j - 1] });
    const tol = 1e-3 * Math.max(1e-30, ...extrema.map(e => Math.abs(e.a)));
    for (;;) { // (the shallowest pair first, or a ripple beside a plasmoid would take the plasmoid with it and leave another ripple)
        let least = tol, which = -1;
        for (let q = 0; q + 1 < extrema.length; q++) { const contrast = Math.abs(extrema[q + 1].a - extrema[q].a); if (contrast < least) { least = contrast; which = q; } }
        if (which < 0) break;
        extrema.splice(which, 2);
    }
    // the principal X point is the deepest minimum: all the flux that has passed an X point lies below it, while a lower X point under
    // a plasmoid bounds only the loops
    const xPoints = extrema.filter(e => !e.max), oPoints = extrema.filter(e => e.max);
    return { xPoints, oPoints, lowest: xPoints[0], principal: xPoints.reduce((best, e) => !best || e.a < best.a ? e : best, null) };
};

// what the run follows, from the state of the core: the X and O points along the sheet, the reconnected flux (A_z at the principal X
// point; Mx per cm along z), the plasmoids (the O points), the inflow beside the sheet; the hottest plasma below the principal X point
// (the downward jet, the termination shock, the loops); and all the rest up to `height` (Mm; that of the equal cells), for beyond it
// the jets only run on through thinner gas, so that boxes of any height can be compared: the hottest plasma of all, but for the
// last 5 Mm (where the jets pile up against an open top), and the fastest outflows along the sheet (within 1 Mm of it); the
// evaporation: the mass-weighted speed of the plasma over 2 MK rising at more than 50 km/s between 3 and 15 Mm, away from the
// sheet, and the fastest of it; the density of the plasma over 5 MK below the lowest X point (the flare loops); GOES's two
// channels per cm of depth (erg s⁻¹ cm⁻¹) with the temperature their ratio gives, the emission measure of the plasma over 5 MK and
// the whole distribution of the emission measure over temperature, DEM (cm⁻³ per cm of depth in bins of log₁₀ T, demBins), from
// which any instrument's response gives its flux later; the energies (erg per cm of depth)
export const demBins = { lo: 4, width: 0.05, count: 80 }; // log₁₀ T from 4 to 8, the ends gathering what lies beyond
export const measure = (m, u, time = m.time * u.time, height = Infinity) => {
    const [nx, ny] = m.n, [gx, gy] = m.g, mid = gx + nx / 2, cell = (i, j) => m.at(gx + i, gy + j, 0), L = u.length;
    const tall = j => m.wide[1][gy + j], broad = i => m.wide[0][gx + i], x0 = m.middle[0][mid] - m.wide[0][mid] / 2; // (a row's height, a column's width, the place of the sheet)
    const T = c => m.eos.temperature(m.rho[c], m.pr[c]);
    const { xPoints, oPoints, lowest, principal } = sheet(m, u, Array.from({ length: ny }, (_, j) => m.B[0][m.at(mid, gy + j, 0)])), flux = principal ? -principal.a * u.field * L : 0;
    let Tmax = 0, hottest = [0, 0], Tbelow = 0, up = 0, down = 0, evaporation = 0, rising = 0, risingMass = 0, hotMass = 0, hotVolume = 0, long = 0, short = 0, em = 0;
    const yX = lowest ? lowest.y : 0, dem = new Float64Array(demBins.count), ceiling = Math.min(height, (m.middle[1][gy + ny - 1] + tall(ny - 1) / 2) * L / Mm);
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
        const c = cell(i, j), t = T(c), n = m.rho[c] * u.n0, x = (m.middle[0][gx + i] - x0) * L / Mm, y = m.middle[1][gy + j] * L / Mm, vy = m.vel[1][c] * u.velocity / 1e5;
        if (t > Tmax && y < ceiling - 5) { Tmax = t; hottest = [x, y]; }
        if (t > Tbelow && principal && y < principal.y) Tbelow = t;
        if (Math.abs(x) < 1 && y < ceiling) { up = Math.max(up, vy); down = Math.min(down, vy); }
        else if (y > 3 && y < 15 && t > 2e6 && vy > 50) { evaporation = Math.max(evaporation, vy); rising += n * vy * broad(i) * tall(j); risingMass += n * broad(i) * tall(j); }
        if (t > 5e6 && y < yX) { hotMass += n * broad(i) * tall(j); hotVolume += broad(i) * tall(j); }
        if (y > ceiling) continue;
        const dV = broad(i) * tall(j) * L * L;
        long += freeFree(n, t, goesBands.long) * dV; short += freeFree(n, t, goesBands.short) * dV;
        if (t > 5e6) em += n * n * dV;
        dem[Math.min(demBins.count - 1, Math.max(0, Math.floor((Math.log10(t) - demBins.lo) / demBins.width)))] += n * n * dV;
    }
    // the inflow beside the sheet, level with the principal X point: at the first column on either side where the current across the
    // sheet has fallen to a twentieth of what it was on the way (km/s), and over the Alfvén speed of the field and the density there
    let inflow = 0, mach = 0;
    if (principal) for (const way of [-1, 1]) {
        const at = i => cell(i, principal.row), current = i => Math.abs((m.cb[1][at(i + 1)] - m.cb[1][at(i - 1)]) / (m.middle[0][gx + i + 1] - m.middle[0][gx + i - 1]));
        let i = way > 0 ? nx / 2 : nx / 2 - 1, peak = current(i);
        while (i > 1 && i < nx - 2 && current(i) > peak / 20) { i += way; peak = Math.max(peak, current(i)); }
        const speed = -way * m.vel[0][at(i)];
        inflow += speed * u.velocity / 1e5 / 2; mach += speed * Math.sqrt(m.rho[at(i)]) / Math.hypot(m.cb[0][at(i)], m.cb[1][at(i)]) / 2;
    }
    const energy = f => { let sum = 0; for (let j = 0; j < ny && m.middle[1][gy + j] * L / Mm < ceiling; j++) { let row = 0; for (let i = 0; i < nx; i++) row += f(cell(i, j)) * broad(i); sum += row * tall(j); } return sum * u.pressure * L * L; };
    // the resistivity the GPU would set now (the anomalous part where the current asks for it): its largest value and the area
    const { top } = m.resistivityAt(time / u.time);
    let resistive = 0;
    for (let j = 0; j < ny && m.middle[1][gy + j] * L / Mm < ceiling; j++) for (let i = 0; i < nx; i++) if (m.eta[cell(i, j)] > 0) resistive += broad(i) * tall(j);
    return {
        time, flux, principal: principal ? principal.y : null, xPoints: xPoints.map(e => e.y), oPoints: oPoints.map(e => e.y), plasmoids: oPoints.length,
        loopFlux: lowest ? -lowest.a * u.field * L : 0, inflow, mach,
        Tmax, hottest, Tbelow, up, down, evaporation, rising: risingMass ? rising / risingMass : 0, loopDensity: hotVolume ? hotMass / hotVolume : 0, long, short, goesT: long > 0 ? goesTemperature(short / long) : 0, em,
        dem: Array.from(dem, v => +v.toPrecision(5)),
        magnetic: energy(c => 0.5 * (m.cb[0][c] ** 2 + m.cb[1][c] ** 2 + m.cb[2][c] ** 2)), kinetic: energy(c => 0.5 * m.rho[c] * (m.vel[0][c] ** 2 + m.vel[1][c] ** 2 + m.vel[2][c] ** 2)),
        thermal: energy(c => m.eos.energy(m.rho[c], m.pr[c])),
        eta: top * u.length * u.velocity, resistiveArea: resistive * L * L / (Mm * Mm), // cm² s⁻¹; Mm²
    };
};
