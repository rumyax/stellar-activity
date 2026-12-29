import { G, k, mp, Msun, Rsun } from './constants.js';
import { walker } from './feet.js';
import { spread, steadyLine } from './steady.js';

// The corona that the one law of heating (heating.js) gives a box of the MHD core, over an isothermal chromosphere: what each cell is
// heated with, which hangs on its field and on the ways along its line to the feet, and the temperature and the pressure to start
// from, those of the line's steady state (steady.js) or, where it has none that lasts, of the nearest to it;
// the plasma starts from rest. A line that comes down outside the box has its foot there (feet.js); one that goes up and out of it is
// taken to go on for as long again and to come down to a foot like the one it has. The chromosphere has one pressure at each height, that
// of the middle of the lines at the height `base`, and gives way to the corona of a line where the pressure of that is the higher one:
// under a hot loop the transition region lies lower than under a quiet one. (Its cells are heated like the lowest one of the corona above
// them, and radiate that away.) Lines whose first feet fall into the same half of a cell and their last into the same cell share one state.
//
// m: a core with its field set, u: its units (units.js), law: heating(…); up: the vertical axis, base (cm): where the feet are,
// chromosphere: its temperature (K), conduction: κ₀ → { heating: a map over the cells (erg cm⁻³ s⁻¹), rho, p: in the units of the core,
// lines: of how many a state was looked for, pressure: that of the chromosphere at the base (dyn cm⁻²) }
export const atmosphere = (m, u, law, { up, base, chromosphere, conduction, step, most }) => {
    const { g, n, middle, size } = m, floor = base / u.length, walk = walker(m, { up, base: floor, step, most }), [along, against] = walk.feet();
    const particles = 2 + 3 * u.helium, weight = (1 + 4 * u.helium) * mp / (particles * k), gravity = z => G * Msun / Rsun ** 2 / (1 + z / Rsun) ** 2; // (weight × gravity / T: one over the scale height)
    const heating = new Float64Array(size), T = new Float64Array(size), p = new Float64Array(size), states = new Map(), other = [0, 1, 2].filter(d => d !== up);
    // a place on an axis in halves of its cells, outside the box in halves of the last one
    const half = (d, x) => {
        let lo = g[d], hi = g[d] + n[d] - 1;
        while (lo < hi) { const mid = (lo + hi + 1) >> 1; if (middle[d][mid] - m.wide[d][mid] / 2 <= x) lo = mid; else hi = mid - 1; }
        return 2 * lo + 1 + Math.floor((x - middle[d][lo]) / (m.wide[d][lo] / 2));
    };

    // the steady state of the line through a point: where it is at a share of its length from its first foot
    const solve = (x, y, z) => {
        const line = walk.line(x, y, z), turn = !line.feet[0], whole = line.feet[0] && line.feet[1];
        let s = line.s.map(v => v * u.length), B = line.B.map(v => v * u.field), h = line.z.map(v => Math.max(0, v * u.length - base));
        if (turn) { const L = s.at(-1); s = s.map(v => L - v).reverse(); B.reverse(); h.reverse(); }
        if (!whole) { const L = s.at(-1); s = [...s, ...s.slice(0, -1).reverse().map(v => 2 * L - v)]; B = [...B, ...B.slice(0, -1).reverse()]; h = [...h, ...h.slice(0, -1).reverse()]; }
        const points = spread(s, [B, h], 120), state = steadyLine({ s: points.s, B: points.arrays[0], z: points.arrays[1], H: law.along(points.s, points.arrays[0]) }, { conduction, helium: u.helium });
        return { ...state, count: points.s.length - 1, height: points.arrays[1], length: points.s.at(-1) };
    };

    const feet = [];
    for (let kk = 0; kk < n[2]; kk++) for (let j = 0; j < n[1]; j++) for (let i = 0; i < n[0]; i++) {
        const here = [g[0] + i, g[1] + j, g[2] + kk], c = m.at(...here), field = Math.hypot(m.cb[0][c], m.cb[1][c], m.cb[2][c]) * u.field;
        if (Number.isNaN(along.way[c])) continue;
        const has = [against.way[c] < Infinity, along.way[c] < Infinity], first = has[0] ? against : along, last = has[0] ? along : against;
        if (!has[0] && !has[1]) continue;
        // the ways to both feet; the second as far again as the line goes in the box, if it goes up and out
        const near = first.way[c], length = has[0] && has[1] ? near + last.way[c] : 2 * (near + last.length[c]);
        heating[c] = law.rate(field, near * u.length, first.field[c] * u.field, (length - near) * u.length, (has[0] && has[1] ? last : first).field[c] * u.field);
        const place = (side, by) => other.map(d => m.active[d] ? Math.floor(half(d, side.at[2 * c + d]) / by) : 0).join(' '), key = `${has[0] ? (has[1] ? `closed ${place(last, 2)}` : 'out') : 'in'} ${place(first, 1)}`;
        let state = states.get(key);
        if (!state) { states.set(key, state = solve(...here.map((q, d) => m.active[d] ? middle[d][q] : 0))); feet.push(state.pressure); }
        // the place on the line of the state, by the share of its length: the points stand at s = L (1 − cos πq)/2
        const at = Math.min(state.count - 1e-9, Math.acos(1 - 2 * near / length) / Math.PI * state.count), q = Math.floor(at), w = at - q, warm = state.T[q] * (1 - w) + state.T[q + 1] * w, z = middle[up][here[up]] * u.length - base;
        T[c] = warm;
        p[c] = (state.p[q] * (1 - w) + state.p[q + 1] * w) * Math.exp(-weight * gravity(z) / warm * (z - state.height[q] * (1 - w) - state.height[q + 1] * w));
    }
    // the chromosphere, and what neither has a line nor lies in it: as the cell under it
    const ground = feet.sort((a, b) => a - b)[feet.length >> 1], stride = m.s[up], rho = new Float64Array(size), pressure = new Float64Array(size), top = g[up] + n[up];
    for (let b = 0; b < n[other[1]]; b++) for (let a = 0; a < n[other[0]]; a++) {
        const start = [0, 0, 0];
        start[up] = g[up]; start[other[0]] = g[other[0]] + a; start[other[1]] = g[other[1]] + b;
        const bottom = m.at(...start);
        let first = bottom; // the lowest cell of the column on a line
        while (first < bottom + stride * (n[up] - 1) && !p[first]) first += stride;
        for (let q = g[up], c = bottom; q < top; q++, c += stride) {
            const z = middle[up][q] * u.length - base, dense = ground * Math.exp(-weight * gravity(0) / chromosphere * z);
            let [t, v] = c < first ? [T[first], p[first]] : [T[c], p[c]];
            if (!v && c > bottom) { t = T[c - stride]; v = p[c - stride] * Math.exp(-weight * gravity(z) / t * m.wide[up][q] * u.length); T[c] = t; p[c] = v; heating[c] = heating[c - stride]; }
            if (c < first) heating[c] = heating[first];
            const cold = !(v > dense);
            pressure[c] = (cold ? dense : v) / u.pressure;
            rho[c] = pressure[c] / ((cold ? chromosphere : t) / u.temperature);
        }
    }
    return { heating, rho, p: pressure, lines: states.size, pressure: ground };
};

// the share of the active cells that the floors of the core have made denser than `rho`, what atmosphere() gave them (after m.refill):
// where the largest Alfvén speed is set too low for the field, the corona is not the one that the law gives
export const raised = (m, rho) => {
    let count = 0;
    for (let q = 0; q < m.n[2]; q++) for (let j = 0; j < m.n[1]; j++) for (let i = 0; i < m.n[0]; i++) { const c = m.at(m.g[0] + i, m.g[1] + j, m.g[2] + q); if (m.rho[c] > 1.01 * rho[c]) count++; }
    return count / (m.n[0] * m.n[1] * m.n[2]);
};
