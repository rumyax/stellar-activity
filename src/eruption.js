import { atmosphere, raised } from './atmosphere.js';
import { axis } from './axis.js';
import { mp } from './constants.js';
import { ideal } from './eos.js';
import { demBins, freeFree, goesBands, goesTemperature } from './flare.js';
import { mhd } from './mhd.js';
import { titovDemoulin } from './rope.js';
import { alphas, chis, tops } from './thread.js';
import { units } from './units.js';

// An eruption in 3D (stage 5g): the flux rope of Titov & Démoulin (rope.js) in a corona that stands on a chromosphere, with
// gravity falling with height, Spitzer conduction along the field with TRAC cell by cell, optically thin losses and a steady
// heating. The field of the sunspots is split off as a background. The spots stand closer together than the rope can bear, so
// that it lets go by itself, by the torus instability. The formulas of the rope are an equilibrium only for a thin one, so it is
// first let settle under friction, whose time counts below zero. The heating is the one law of the chain (heating.js) by the lines of
// the starting field, and it stays where it was while they move; each line starts from its steady state under it or, where it has none,
// from the nearest to it (atmosphere.js). Or,
// with a `heating` of its own, the corona is one and the same over the whole box, T = (3.5 F_c (z − z_tr)/κ₀ + T_tr^{7/2})^{2/7} over an
// isothermal chromosphere, heated in its rows by what they radiate, relaxed first as a column of the same cells.
//
// Units: 10 Mm, 10⁹ cm⁻³ and 1 MK, fully ionized hydrogen: velocity 128.5 km/s, time 77.8 s, field 1.86 G. x runs across the rope,
// y along it, z up; the core counts x and y from the corner of the box

const Mm = 1e8, solarRadius = 6.96e10;
const losses = T => { let q = 0; while (T > tops[q]) q++; return chis[q] * T ** alphas[q]; };

// cfg (config.json `eruption`): { rope: { apex (Mm: the height of the ring's axis), depth, radius, spots (in apexes: d, a and L
// of rope.js), guide, smooth, strap (G: the field of the spots at the ring) }, box: { side, top (Mm) }, cells: { rope, low (Mm: about the
// rope and in the low atmosphere), wide, long, high (Mm: how far the first reach across, along and up), deep (Mm: how far up the
// second do), growth }, chromosphere: { temperature (K), top (Mm) }, conduction, gravity, alfven (km/s: the largest Alfvén speed, kept by
// adding mass), calm: { seconds, rate (s⁻¹) } of the friction } and law, heating(…) (heating.js); or with a heating of its own, { from
// (K) }, chromosphere.smoothing, corona and relax (s) as in flare.js → { m, u, eos, rope, side, bound, rows: { z (Mm) and over the
// middle T (K), n (cm⁻³), heating }, corona: what atmosphere.js tells, and `raised`, the
// share of the cells to which the largest Alfvén speed adds gas from the start }
export const eruption = (cfg, { relax = true, passive = true, law = null } = {}) => {
    const u = units({ length: 1e9, density: 1e9 * mp, temperature: 1e6 }), eos = ideal({ T0: u.temperature }), L0 = u.length / Mm;
    const { apex, depth, radius, spots, guide = 0, smooth = 0, strap } = cfg.rope, a = apex / L0;
    const rope = titovDemoulin({ R: a * (1 + depth), a: a * radius, d: a * depth, L: a * spots, guide, smooth, scale: strap / u.field });
    const { rope: fine, low, wide, long, high, deep, growth } = cfg.cells, side = cfg.box.side / L0, top = cfg.box.top / L0;
    const across = axis({ high: side, zones: [{ to: wide / L0, cell: fine / L0 }], growth, symmetric: true }), along = axis({ high: side, zones: [{ to: long / L0, cell: fine / L0 }], growth, symmetric: true });
    const up = axis({ high: top, zones: [{ to: deep / L0, cell: low / L0 }, { to: high / L0, cell: fine / L0 }], growth }), nz = up.length;

    const { temperature: Tch, top: ztr, smoothing } = cfg.chromosphere, kappa = cfg.conduction.coefficient, g0 = -cfg.gravity * u.length / u.velocity ** 2, fall = solarRadius / u.length, own = cfg.heating;
    const middle = [];
    up.reduce((x, w) => { middle.push(x + w / 2); return x + w; }, 0);
    const physics = (d, heating) => ({ eos, fall, courant: cfg.courant ?? undefined, radiation: { units: u, floor: Tch, heating: heating ? { profile: heating, axis: d } : undefined },
        conduction: { units: u, coefficient: kappa, stages: cfg.conduction.stages, saturation: cfg.conduction.saturation, reach: (cfg.conduction.reach ?? 0) / L0, trac: { local: true } } });
    const box = heating => {
        const calm = cfg.calm;
        return mhd({
            cells: [across.length, along.length, nz], widths: [across, along, up], boundary: ['outflow', 'outflow', ['linetied', 'open']], gravity: [0, 0, g0], ...physics(2, heating), passive,
            start: calm ? -calm.seconds / u.time : 0, friction: calm ? { rate: calm.rate * u.time, until: 0 } : null,
            floor: { rho: 1e-6, p: 1e-8, alfven: cfg.alfven ? cfg.alfven * 1e5 / u.velocity : 0 },
            background: { field: (x, y, z) => rope.external(x - side, y - side, z), wgsl: rope.wgsl(side, side) },
        });
    }, twist = (x, y, z) => rope.own(x - side, y - side, z);

    if (!own) { // the gas after the field: the state of each line hangs on it
        const m = box(null), column = Array.from({ length: nz }, (_, k) => m.at(m.g[0] + across.length / 2, m.g[1] + along.length / 2, m.g[2] + k));
        m.set(() => ({ rho: 1, p: 1 }), twist);
        const { heating, rho, p, ...corona } = atmosphere(m, u, law, { up: 2, base: ztr * Mm, chromosphere: Tch, conduction: kappa });
        m.refill(rho, p);
        m.radiation.heating = { map: heating };
        return { m, u, eos, rope, side, bound: footEnergy(m), corona: { ...corona, raised: raised(m, rho) }, rows: { z: middle.map(z => z * L0), T: column.map(c => p[c] / rho[c] * u.temperature), n: column.map(c => rho[c] * u.n0), heating: column.map(c => heating[c]) } };
    }

    // the atmosphere, in the discrete balance of the core, p_{k+1} − p_k = (ρ_k g_k h_k + ρ_{k+1} g_{k+1} h_{k+1}) / 2
    const { flux, base, density, at } = cfg.corona, coronal = z => (3.5 * flux * Math.max(z - ztr, 0) * Mm / kappa + base ** 3.5) ** (2 / 7);
    const T0 = middle.map(z => Tch + (coronal(z * L0) - Tch) * 0.5 * (1 + Math.tanh((z * L0 - ztr) / smoothing))), theta = T0.map(T => T / u.temperature), half = middle.map((z, k) => g0 / (1 + z / fall) ** 2 * up[k] / 2);
    let p = new Float64Array(nz);
    const anchor = Math.max(1, middle.findIndex(z => z * L0 > at));
    p[anchor] = density / u.n0 * theta[anchor];
    for (let k = anchor; k + 1 < nz; k++) p[k + 1] = p[k] * (1 + half[k] / theta[k]) / (1 - half[k + 1] / theta[k + 1]);
    for (let k = anchor; k > 0; k--) p[k - 1] = p[k] * (1 - half[k] / theta[k]) / (1 + half[k - 1] / theta[k - 1]);
    let rho = p.map((v, k) => v / theta[k]);
    const row = z => { let lo = 0, hi = nz - 1; while (lo < hi) { const mid = (lo + hi) >> 1; if (z > middle[mid] + 0.499 * up[mid]) lo = mid + 1; else hi = mid; } return { rho: rho[lo], p: p[lo] }; }; // the state of the cell at a height
    const from = own.from ?? cfg.corona.base, heating = T0.map((T, k) => T < from ? 0 : (rho[k] * u.n0) ** 2 * losses(T));
    if (relax && cfg.relax > 0) { // the column of the same rows, the field along it, until it stands still under the same physics
        const column = mhd({ cells: [nz], widths: [up], boundary: [['linetied', 'open']], gravity: [g0, 0, 0], ...physics(0, heating) }), end = cfg.relax / u.time;
        column.set(x => ({ ...row(x), bx: strap / u.field }));
        while (column.time < end * (1 - 1e-12)) column.step(end - column.time);
        rho = Float64Array.from({ length: nz }, (_, q) => column.value(column.rho, q));
        p = Float64Array.from({ length: nz }, (_, q) => column.value(column.pr, q));
    }
    const m = box(heating);
    m.set((x, y, z) => row(z), twist);
    return { m, u, eos, rope, side, bound: footEnergy(m), corona: null, rows: { z: middle.map(z => z * L0), T: Array.from(p, (v, k) => v / rho[k] * u.temperature), n: Array.from(rho, v => v * u.n0), heating } };
};

// the energy of the potential field of the flux that the rope sends through the photosphere (code units), ½ ∫ φ B_z dS with φ the
// potential of that flux over a plane: the photosphere holds the flux, so this much of the rope's field can never be spent
const footEnergy = m => {
    const [nx, ny] = m.n, [gx, gy, gz] = m.g, feet = [];
    let top = 0, sum = 0;
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) { const b = m.B[2][m.at(gx + i, gy + j, gz)], area = m.wide[0][gx + i] * m.wide[1][gy + j]; feet.push([m.middle[0][gx + i], m.middle[1][gy + j], b * area, area]); top = Math.max(top, Math.abs(b)); }
    const strong = feet.filter(([, , flux, area]) => Math.abs(flux) > 2e-3 * top * area);
    for (let a = 0; a < strong.length; a++) {
        const [x, y, flux, area] = strong[a];
        sum += flux * flux * 2.9732 / Math.sqrt(area); // the mean of 1/r between two points of one square
        for (let b = 0; b < a; b++) sum += 2 * flux * strong[b][2] / Math.hypot(x - strong[b][0], y - strong[b][1]);
    }
    return sum / (4 * Math.PI);
};

// what the run follows, from the state of the core: the energies (erg) of the field, of the motion, of the heat and of the height
// against gravity — of the field the part that can be spent, for the spots' own never changes, what they share with the rope's is
// fixed by the flux through the photosphere, and what that flux itself needs (`bound`) is taken off; the hottest and the fastest
// plasma; the ejecta, what rises at more than 100 km/s above the place where the rope started, its mass (g), kinetic energy and
// mean speed (km/s); GOES's two channels (erg s⁻¹ from the whole box), the temperature their ratio gives, the emission measure
// over 5 MK and its distribution over temperature (flare.js; cm⁻³)
export const measure = ({ m, u, side, bound }, cfg, time) => {
    const [nx, ny, nz] = m.n, [gx, gy, gz] = m.g, L3 = u.length ** 3, dem = new Float64Array(demBins.count), apex = cfg.rope.apex * Mm / u.length, slow = 1e7 / u.velocity;
    let free = 0, kinetic = 0, thermal = 0, height = 0, Tmax = 0, hottest = null, fastest = 0, long = 0, short = 0, em = 0, mass = 0, moving = 0, momentum = 0, all = 0;
    for (let k = 0; k < nz; k++) {
        const z = m.middle[2][gz + k], lift = -m.gravity[2] * z / (1 + z / m.fall); // the work against gravity up to there, for a unit of mass
        for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
            const c = m.at(gx + i, gy + j, gz + k), dV = m.wide[0][gx + i] * m.wide[1][gy + j] * m.wide[2][gz + k], r = m.rho[c], v2 = m.vel[0][c] ** 2 + m.vel[1][c] ** 2 + m.vel[2][c] ** 2, T = m.eos.temperature(r, m.pr[c]), n = r * u.n0;
            free += 0.5 * (m.part[0][c] ** 2 + m.part[1][c] ** 2 + m.part[2][c] ** 2) * dV; kinetic += 0.5 * r * v2 * dV; thermal += m.eos.energy(r, m.pr[c]) * dV; height += r * lift * dV; all += r * dV;
            if (T > Tmax) { Tmax = T; hottest = [m.middle[0][gx + i] - side, m.middle[1][gy + j] - side, z]; }
            fastest = Math.max(fastest, v2);
            if (z > apex && m.vel[2][c] > slow) { mass += r * dV; moving += 0.5 * r * v2 * dV; momentum += r * m.vel[2][c] * dV; }
            if (T > 1e6) { long += freeFree(n, T, goesBands.long) * dV; short += freeFree(n, T, goesBands.short) * dV; }
            if (T > 5e6) em += n * n * dV;
            dem[Math.min(demBins.count - 1, Math.max(0, Math.floor((Math.log10(T) - demBins.lo) / demBins.width)))] += n * n * dV;
        }
    }
    const erg = u.pressure * L3;
    return {
        time, free: (free - bound) * erg, kinetic: kinetic * erg, thermal: thermal * erg, lifted: height * erg, mass: all * u.density * L3,
        Tmax, hottest: hottest.map(x => +(x * u.length / Mm).toFixed(1)), fastest: Math.sqrt(fastest) * u.velocity / 1e5,
        ejecta: { mass: mass * u.density * L3, kinetic: moving * erg, speed: mass ? momentum / mass * u.velocity / 1e5 : 0 },
        long: long * L3, short: short * L3, goesT: long > 0 && short > 0 ? goesTemperature(short / long) : 0, em: em * L3, dem: Array.from(dem, v => +(v * L3).toPrecision(5)),
    };
};

// the plasma that starts at the top of the rope's magnetic axis, over the middle of the box, carried by the flow up the vertical
// there: `cells` to sample (lists of the four columns around the middle), and `profile`, v_z along them from what mhd-device.js
// returns
export const middleLine = ({ m }) => {
    const [nx, ny, nz] = m.n, [gx, gy, gz] = m.g, heights = Array.from({ length: nz }, (_, k) => m.middle[2][gz + k]);
    const cells = [[-1, -1], [0, -1], [-1, 0], [0, 0]].flatMap(([a, b]) => Array.from({ length: nz }, (_, k) => m.at(gx + nx / 2 + a, gy + ny / 2 + b, gz + k)));
    const at = (a, z) => { // linear between the middles of the cells, zero on the photosphere
        if (z <= heights[0]) return a[0] * z / heights[0];
        let k = 1;
        while (k < nz - 1 && heights[k] < z) k++;
        const w = Math.min(1, (z - heights[k - 1]) / (heights[k] - heights[k - 1]));
        return a[k - 1] * (1 - w) + a[k] * w;
    };
    return { cells, heights, at, profile: samples => { const v = new Float64Array(nz); samples.forEach((w, q) => { v[q % nz] += w[3] / w[0] / 4; }); return v; } };
};
// the height of the magnetic axis over the middle: the highest place where the field across the rope turns
export const axisHeight = ({ m }) => {
    const [nx, ny, nz] = m.n, [gx, gy, gz] = m.g, Bx = k => (m.cb[0][m.at(gx + nx / 2 - 1, gy + ny / 2 - 1, gz + k)] + m.cb[0][m.at(gx + nx / 2, gy + ny / 2, gz + k)]) / 2, z = k => m.middle[2][gz + k];
    for (let k = nz - 1; k > 0; k--) if (Bx(k) < 0 && Bx(k - 1) >= 0) return z(k - 1) + (z(k) - z(k - 1)) * Bx(k - 1) / (Bx(k - 1) - Bx(k));
    return null;
};
