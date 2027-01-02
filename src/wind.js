import { axis } from './axis.js';
import { ideal } from './eos.js';
import { mhd } from './mhd.js';

// Winds of a polytropic gas that is hot at its base (stage 6), for which there are exact and published answers, to try the shell of the MHD core
// on: the wind of a star at rest without a field (Parker 1958, 1960), the one in the plane of the equator of a star that turns and has a radial
// field (Weber & Davis 1967), and winds through the field of a dipole. In the units of the star's radius and of the density and the
// pressure at its base; GM follows from the speed of sound at the base over the speed of escape (`sound`)

// { GM, rc: where it passes the speed of sound, flux: r²ρv, energy, at(r) → { v, rho } }
export const parker = ({ gamma, sound }) => {
    const GM = gamma / (2 * sound ** 2);
    const through = rc => { const c2 = GM / (2 * rc), rho = (c2 / gamma) ** (1 / (gamma - 1)); return { flux: rho * Math.sqrt(c2) * rc * rc, energy: c2 / 2 + c2 / (gamma - 1) - GM / rc }; };
    const off = rc => { const { flux, energy } = through(rc); return flux ** 2 / 2 + gamma / (gamma - 1) - GM - energy; }; // at the base, where ρ = 1
    // (from far out inward: by another root close to the base the gas would leave it faster than sound)
    let hi = 1e3, lo = hi;
    const sign = Math.sign(off(hi));
    while (Math.sign(off(lo)) === sign) { hi = lo; lo *= 0.995; if (lo < 1) throw new Error('so cool a gas has no transonic wind'); }
    for (let n = 0; n < 100; n++) { const mid = Math.sqrt(lo * hi); if (Math.sign(off(mid)) === sign) hi = mid; else lo = mid; }
    const rc = Math.sqrt(lo * hi), { flux, energy } = through(rc);
    const wind = {
        GM, rc, flux, energy,
        at: r => {
            const f = v => v * v / 2 + gamma / (gamma - 1) * (flux / (v * r * r)) ** (gamma - 1) - GM / r - energy, least = (gamma * (flux / (r * r)) ** (gamma - 1)) ** (1 / (gamma + 1)); // (f is least where v is the speed of sound)
            let a = r < rc ? 1e-12 : least, b = r < rc ? least : 1e3;
            for (let n = 0; n < 200; n++) { const mid = r < rc ? Math.sqrt(a * b) : (a + b) / 2; if ((f(mid) > 0) === (r < rc)) a = mid; else b = mid; }
            const v = (a + b) / 2; return { v, rho: flux / (v * r * r) };
        },
    };
    if (Math.abs(wind.at(1).rho - 1) > 1e-6) throw new Error('so cool a gas has no transonic wind');
    return wind;
};

// For a star that turns at `omega` with a radial field B₀ at the base (p_B = B²/2): with the flux of mass F = r²ρv and the Alfvén radius r_A a gram
// carries the angular momentum Ω r_A², the density at r_A is F²/B₀², and
//
//   G = v²/2 + w²/2 + γ/(γ − 1) ρ^(γ−1) − GM/r − Ω²r²/2,   w = v_φ − Ωr = Ωr M² (r_A²/r² − 1)/(M² − 1),   M² = F²/(B₀²ρ),
//
// is the same from the base on through the slow and the fast point, at each of which it has no slope either in v or in r. So F and r_A are
// chosen so that its values there are those at the base. → { F, rA, slow, fast ([r, v] each), at(r) → { v, rho, w, b: B_φ } }
export const weberDavis = ({ gamma, sound, omega, field }) => {
    const still = parker({ gamma, sound }), { GM } = still;
    const drift = (r, v, F, rA) => { const M2 = F * v * r * r / (field * field); return omega * r * M2 * ((rA / r) ** 2 - 1) / (M2 - 1); };
    const G = (r, v, F, rA) => v * v / 2 + drift(r, v, F, rA) ** 2 / 2 + gamma / (gamma - 1) * (F / (v * r * r)) ** (gamma - 1) - GM / r - omega * omega * r * r / 2, base = (F, rA) => G(1, F, F, rA);
    // where G has no slope, by Newton's method in the logarithms of r and v, the slopes by differences
    const critical = (F, rA, guess) => {
        const f = ([a, b]) => { const r = Math.exp(a), v = Math.exp(b), h = 1e-5, g = (x, y) => G(x, y, F, rA); return [(g(r * (1 + h), v) - g(r * (1 - h), v)) / (2 * h), (g(r, v * (1 + h)) - g(r, v * (1 - h))) / (2 * h)]; };
        let x = guess.map(Math.log);
        for (let n = 0; n < 200; n++) {
            const y = f(x), J = [0, 1].map(q => { const h = 1e-6, a = f(x.map((v, p) => v + (p === q ? h : 0))), b = f(x.map((v, p) => v - (p === q ? h : 0))); return a.map((v, p) => (v - b[p]) / (2 * h)); });
            const det = J[0][0] * J[1][1] - J[1][0] * J[0][1], dx = [(y[0] * J[1][1] - y[1] * J[1][0]) / det, (y[1] * J[0][0] - y[0] * J[0][1]) / det], most = Math.max(...dx.map(Math.abs));
            x = x.map((v, q) => v - Math.min(1, 0.1 / most) * dx[q]);
            if (most < 1e-9) return x.map(Math.exp);
        }
        return null;
    };
    // r_A for a given F so that the fast point has the energy of the base, looked for from the star outward, then by halves
    const outer = F => {
        let found = null, lo = null, hi = null;
        const gap = rA => { const vA = field * field / (F * rA * rA), beyond = point => point && point[0] > rA * 1.0005 && point[1] > vA; let fast = null; for (const [far, swift] of [[1.2, 1.2], [2, 1.5], [1.03, 1.05], [1.005, 1.01]]) { fast = critical(F, rA, [rA * far, vA * swift]); if (beyond(fast)) break; } if (!beyond(fast)) return null; found = { rA, fast }; return G(...fast, F, rA) - base(F, rA); };
        for (let rA = 1.5; rA < 200; rA *= 1.05) { const g = gap(rA); if (g === null) continue; if (g > 0) lo = rA; else { hi = rA; if (lo) break; } }
        if (!lo || !hi) return null;
        for (let n = 0; n < 60; n++) { const mid = Math.sqrt(lo * hi); if (gap(mid) > 0) lo = mid; else hi = mid; }
        gap(Math.sqrt(lo * hi));
        return found;
    };
    // and F by halves so that the slow one has it too
    let lo = still.flux, hi = still.flux * 100, out = null;
    for (let n = 0; n < 50; n++) {
        const F = Math.sqrt(lo * hi), a = outer(F), slow = a && (critical(F, a.rA, [GM / 2 / (gamma + 0.1) * 0.55, 0.6]) ?? critical(F, a.rA, [3, 0.5]));
        if (!slow) { hi = F; continue; }
        out = { F, ...a, slow };
        if (G(...slow, F, a.rA) > base(F, a.rA)) hi = F; else lo = F;
    }
    if (!out) throw new Error('no wind of this star that passes all three of its critical points was found');
    const { F, rA, slow, fast } = out, E = base(F, rA), vA = field * field / (F * rA * rA);
    if (!(slow[0] > 1 && slow[0] < rA * 0.999 && fast[0] > rA * 1.0005) || [slow, fast].some(point => Math.abs(G(...point, F, rA) - E) > 1e-5 * Math.abs(E))) throw new Error('no wind of this star that passes all three of its critical points was found');
    return {
        GM, still, F, rA, slow, fast, vA,
        at: r => { // the root of G = E on the branch that goes through the three points
            const f = v => G(r, v, F, rA) - E, [a, b] = r < slow[0] ? [1e-9, slow[1]] : r < rA ? [slow[1] * 0.999, vA] : r < fast[0] ? [vA, fast[1] * 1.001] : [fast[1] * 0.999, 50], roots = [];
            let before = null;
            for (let q = 0; q <= 4000; q++) { const v = a * (b / a) ** (q / 4000), g = f(v); if (before && Number.isFinite(g) && Number.isFinite(before[1]) && g * before[1] < 0 && Math.abs(g) + Math.abs(before[1]) < 5) roots.push([before[0], v]); before = [v, g]; }
            if (!roots.length) return null;
            let [l, h] = r < slow[0] ? roots[0] : roots.at(-1);
            const s = Math.sign(f(l));
            for (let n = 0; n < 80; n++) { const mid = (l + h) / 2; if (Math.sign(f(mid)) === s) l = mid; else h = mid; }
            const v = (l + h) / 2, w = drift(r, v, F, rA); return { v, rho: F / (v * r * r), w, b: field / (r * r) * w / v };
        },
    };
};

// A wind through a dipole on the core: { gamma, sound, alfven (the Alfvén speed at the equator of the base over the speed of escape), turning (Ω
// over that of a circular orbit at the base), cells: { base, growth, colatitude, longitude (1: the same all around the axis) }, top, tilt (of
// the dipole's axis against that of the grid, degrees; a tilted star does not turn) }. The base is a `reservoir` at ρ = p = 1, the dipole
// split off, and it starts from the wind without a field. → { m, still, escape, field: B at the equator of the base }
export const dipoleWind = ({ gamma, sound, alfven, turning = 0, cells, top, tilt = 0, passive = true }) => {
    if (tilt && turning) throw new Error('a star turns about the axis of the grid: no turning with a tilted dipole');
    const still = parker({ gamma, sound }), { GM } = still, escape = Math.sqrt(2 * GM), field = alfven * escape, s = Math.sin(tilt * Math.PI / 180), c = Math.cos(tilt * Math.PI / 180), f = v => v.toFixed(9);
    const below = r => Math.max(1e-3, 1 + (gamma - 1) / gamma * GM * (1 / r - 1)) ** (1 / (gamma - 1)); // the atmosphere at rest, under the base
    const widths = [axis({ low: 1, high: top, zones: [{ to: 1, cell: cells.base }], growth: cells.growth })];
    const m = mhd({
        cells: [widths[0].length, cells.colatitude, ...(cells.longitude > 1 ? [cells.longitude] : [])], widths, extent: [0, Math.PI, 2 * Math.PI], sphere: [1, 0, 0], boundary: [['reservoir', 'outflow'], 'pole', 'periodic'],
        gravity: [-GM, 0, 0], rotation: turning * Math.sqrt(GM), eos: ideal({ gamma }), reservoir: { rho: below, p: r => below(r) ** gamma }, floor: { rho: 1e-12, p: 1e-14 }, passive,
        background: {
            field: (r, t, p) => { const b = field / r ** 3; return [2 * b * (c * Math.cos(t) + s * Math.sin(t) * Math.cos(p)), b * (c * Math.sin(t) - s * Math.cos(t) * Math.cos(p)), b * s * Math.sin(p)]; },
            wgsl: `fn background(x: vec3<f32>) -> vec3<f32> { let b = ${f(field)} / (x.x * x.x * x.x); return vec3<f32>(2.0 * b * (${f(c)} * cos(x.y) + ${f(s)} * sin(x.y) * cos(x.z)), b * (${f(c)} * sin(x.y) - ${f(s)} * cos(x.y) * cos(x.z)), b * ${f(s)} * sin(x.z)); }`,
        },
    });
    m.set(r => { const w = still.at(Math.max(r, 1)), rho = r < 1 ? below(r) : w.rho; return { rho, p: rho ** gamma, vx: w.v }; });
    return { m, still, escape, field };
};

// what goes out through every shell of cells of a wind: [{ r, mass (over 4πρR²v_esc), torque (of its angular momentum and its field), open (the
// unsigned flux over that of the star), speed (the mean over the sphere, over v_esc) }]
export const through = ({ m, escape, field }) => {
    const { g, n, sphere: S, wide } = m, round = m.active[2];
    return Array.from({ length: n[0] }, (_, at) => {
        const i = at + g[0], sum = [0, 0, 0, 0];
        for (let k = g[2]; k < g[2] + n[2]; k++) for (let j = g[1]; j < g[1] + n[1]; j++) {
            const c = m.at(i, j, k), R = S.arm[i] * S.sine[j], area = S.arm[i] ** 2 * S.sine[j] * wide[1][j] * (round ? wide[2][k] : 2 * Math.PI), flow = m.rho[c] * m.vel[0][c];
            sum[0] += flow * area; sum[1] += area * R * (flow * (m.vel[2][c] + m.rotation * R) - m.cb[0][c] * m.cb[2][c]); sum[2] += Math.abs(m.cb[0][c]) * area; sum[3] += m.vel[0][c] * area;
        }
        const r = S.arm[i]; return { r, mass: sum[0] / (4 * Math.PI * escape), torque: sum[1], open: sum[2] / (4 * Math.PI * field), speed: sum[3] / (4 * Math.PI * r * r * escape) };
    });
};
