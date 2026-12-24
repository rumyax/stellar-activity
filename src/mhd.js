import { ideal } from './eos.js';
import { alphas, chis, tops } from './thread.js';
import { k as boltzmann } from './constants.js';

// The MHD core (stage 5), the reference in JS: ideal MHD on a uniform Cartesian grid in 1, 2 or 3 dimensions, in units with
// p_B = B²/2. A direction with a single cell has no fluxes, and the field along it lives at cell centers; in the others the field
// lives on the faces. Finite volumes: primitive variables reconstructed linearly under the van Leer limiter, HLLD fluxes (Miyoshi &
// Kusano 2005), the face field kept divergence-free to round-off by constrained transport with the upwinded edge EMFs of Gardiner
// & Stone (2005), the SSP-RK2 step. The equation of state is plugged in (eos.js). Boundaries per axis: periodic, outflow, wall
// (closed and perfectly conducting, the field along it), or hydrostatic (closed, with the atmosphere continued in balance under
// gravity). Uniform gravity, with the pressure reconstructed about the local hydrostatic balance along it so that a stratified
// atmosphere stays at rest to round-off. The internal energy is what the total leaves, but where the field or the flow holds many
// times more it follows an equation of its own, outside shocks and thin current sheets (`share`).
// Optically thin radiation (the losses of Klimchuk, Patsourakos & Cargill 2008, n_e n_H Λ(T) of fully ionized hydrogen with or
// without helium) and heating in physical units (units.js), implicitly in each cell after the step, the temperature kept above
// a floor. Spitzer conduction along the field
// with its flux saturated (Cowie & McKee 1977), the transverse gradients limited as Sharma & Hammett (2007) do so that heat never
// flows from cold to hot, advanced by RKL2 super steps (Meyer, Balsara & Aslam 2014) of a fixed number of stages, the step then
// also kept within what they can carry. Ohmic resistivity η after the step: E = ηJ on the edges (J = ∇×B from the faces) moving
// the face field by Stokes and the energy by the resistive Poynting flux ηJ × B, so the field stays divergence-free and the
// magnetic energy it loses becomes heat.
//
// Arrays hold the grid with two ghost cells on each side of an active direction, indexed c = i + sy j + sz k with one spare layer
// in each direction for the high faces; a face array at c holds the face on the low side of cell c, an edge array at c (an edge
// along e) the edge at the low corner of cell c in the two other directions

const ghosts = 2;

export const mhd = ({ cells, extent, eos = ideal(), boundary = ['periodic', 'periodic', 'periodic'], courant = 0.4, limiter = 'mc', floor = { rho: 1e-10, p: 1e-12 }, gravity = [0, 0, 0], radiation = null, conduction = null, resistivity = 0, open = null, start = 0, share = 0.125 }) => {
    const n = [cells[0], cells[1] ?? 1, cells[2] ?? 1], L = [extent[0], extent[1] ?? 1, extent[2] ?? 1];
    const active = n.map(v => v > 1), g = active.map(a => a ? ghosts : 0), N = n.map((v, d) => v + 2 * g[d]), h = n.map((v, d) => L[d] / v);
    const s = [1, N[0] + 1, (N[0] + 1) * (N[1] + 1)], size = s[2] * (N[2] + 1);
    const at = (i, j, k) => i + s[1] * j + s[2] * k;
    const field = () => new Float64Array(size), triple = () => [field(), field(), field()];

    const rho = field(), mom = triple(), en = field(), B = triple(); // B on faces in active directions, at centers in the others
    const cb = [0, 1, 2].map(d => active[d] ? field() : B[d]); // the field at cell centers
    const vel = triple(), pr = field();
    const rho0 = field(), mom0 = triple(), en0 = field(), B0 = triple();
    const F = [0, 1, 2].map(d => active[d] ? { rho: field(), m: triple(), en: field(), b: triple(), v: field(), e: field() } : null); // and the velocity at the face, the internal energy per mass that crosses it
    const own = field(), own0 = field(); // the internal energy by its own equation, after a stage and at the start of the step
    const E = triple(), Ec = triple(); // EMFs on the edges along each direction, and −v × B at cell centers
    let time = start; // (code units)

    // loops over index ranges [lo, hi) per axis
    const each = ([i0, i1], [j0, j1], [k0, k1], f) => { for (let k = k0; k < k1; k++) for (let j = j0; j < j1; j++) for (let i = i0; i < i1; i++) f(at(i, j, k)); };
    const all = [0, 1, 2].map(d => [0, N[d]]), inner = [0, 1, 2].map(d => [g[d], g[d] + n[d]]);
    const widened = (by, except) => [0, 1, 2].map(d => d === except ? inner[d] : [inner[d][0] - (active[d] ? by : 0), inner[d][1] + (active[d] ? by : 0)]);

    // ghost cells and faces, axis by axis over the whole extent of the others (so corners are filled too): periodic copies, outflow
    // (the nearest active cell, the outermost face), or a wall (the mirror image of the cells inside, the normal velocity and the
    // normal field reversed: a closed, perfectly conducting wall that the field lies along). Three kinds continue the atmosphere
    // through the ghosts in hydrostatic balance, the field as outflow does: `hydrostatic`, a closed wall the plasma slips along;
    // `linetied`, a closed wall the plasma sticks to and the field is tied to (a photosphere: no velocity and no tangential E on
    // it, so the field through it never changes); `open`, the velocity carried out as outflow does (the top of a corona)
    // A boundary is one kind for both ends of its axis, or [low, high] (periodic only on both)
    const stratified = kind => kind === 'hydrostatic' || kind === 'linetied' || kind === 'open';
    const conducting = kind => kind === 'wall' || kind === 'linetied'; // no tangential E on it
    const ends = boundary.map(b => Array.isArray(b) ? b : [b, b]);
    const fill = () => {
        for (let d = 0; d < 3; d++) {
            if (!active[d]) continue;
            const [low, high] = ends[d], periodic = low === 'periodic', sd = s[d], gd = g[d], nd = n[d], f = B[d];
            const ranges = [0, 1, 2].map(e => e === d ? [0, 1] : [0, N[e] + 1]);
            const arrays = [rho, ...mom, en, ...[0, 1, 2].filter(e => e !== d).map(e => B[e])];
            each(ranges[0], ranges[1], ranges[2], base => {
                for (let q = 0; q < gd; q++) {
                    const lo = base + q * sd, hi = base + (gd + nd + q) * sd, top = base + (gd + nd + 1 + q) * sd;
                    // the low end, then the high end: periodic copies, a mirror for a wall, the nearest cell and face otherwise
                    const lo0 = periodic ? lo + nd * sd : low === 'wall' ? base + (2 * gd - 1 - q) * sd : base + gd * sd;
                    for (const a of arrays) a[lo] = a[lo0];
                    if (low === 'wall') { mom[d][lo] = -mom[d][lo0]; f[lo] = -f[base + (2 * gd - q) * sd]; }
                    else f[lo] = periodic ? f[lo + nd * sd] : f[base + gd * sd];
                    const hi0 = periodic ? hi - nd * sd : high === 'wall' ? base + (gd + nd - 1 - q) * sd : base + (gd + nd - 1) * sd;
                    for (const a of arrays) a[hi] = a[hi0];
                    if (high === 'wall') { mom[d][hi] = -mom[d][hi0]; f[top] = -f[base + (gd + nd - 1 - q) * sd]; }
                    else f[top] = periodic ? f[top - nd * sd] : f[base + (gd + nd) * sd];
                }
                if (stratified(low)) balance(base, d, -1);
                if (stratified(high)) balance(base, d, 1);
            });
        }
    };

    // the low (side −1) or high (+1) end of axis d of the column at `base`, the atmosphere continued through the ghosts in the
    // trapezoidal hydrostatic balance at the temperature (p/ρ) of the last active cell; the velocity of the mirror cell with its
    // normal part reversed (hydrostatic) or all of it (linetied), or that of the last cell (open)
    const balance = (base, d, side) => {
        const sd = s[d], gd = g[d], nd = n[d], edge = base + (side < 0 ? gd : gd + nd - 1) * sd, kind = ends[d][side < 0 ? 0 : 1];
        const bb = q => { let sum = 0; for (let e = 0; e < 3; e++) sum += (active[e] ? 0.5 * (B[e][q] + B[e][q + s[e]]) : B[e][q]) ** 2; return sum; };
        const kinetic = q => 0.5 * (mom[0][q] ** 2 + mom[1][q] ** 2 + mom[2][q] ** 2) / rho[q];
        const p0 = eos.pressure(rho[edge], en[edge] - kinetic(edge) - 0.5 * bb(edge)), theta = p0 / rho[edge], half = side * gravity[d] * h[d] / 2;
        // the field of the ghosts: their normal faces are copies of the wall's, the rest copies of the last cell's
        const ghostField = B[d][base + (side < 0 ? gd : gd + nd) * sd] ** 2 + bb(edge) - (0.5 * (B[d][edge] + B[d][edge + sd])) ** 2;
        // an open end hotter than open.above lets the temperature of its ghosts fall off as θ (1 − s/open.scale) (at most by half), so
        // that conduction carries heat out through it (Ruan et al. 2020 at their top); otherwise the ghosts keep the edge's
        const falls = kind === 'open' && open && theta > open.above, at = q => falls ? theta * Math.max(0.5, 1 - q * h[d] / open.scale) : theta;
        let p = p0;
        for (let q = 1; q <= gd; q++) {
            const ghost = edge + side * q * sd, mirror = kind === 'open' ? edge : edge - side * (q - 1) * sd;
            p *= (1 + half / at(q - 1)) / (1 - half / at(q));
            rho[ghost] = p / at(q);
            for (let e = 0; e < 3; e++) mom[e][ghost] = (kind === 'linetied' || (kind === 'hydrostatic' && e === d) ? -1 : 1) * mom[e][mirror] / rho[mirror] * rho[ghost];
            en[ghost] = eos.energy(rho[ghost], p) + kinetic(ghost) + 0.5 * ghostField;
        }
    };

    // the cell-centered field and the primitive variables everywhere
    const primitives = () => {
        for (let d = 0; d < 3; d++) if (active[d]) { const f = B[d], c2 = cb[d], sd = s[d]; for (let c = 0; c < size - sd; c++) c2[c] = 0.5 * (f[c] + f[c + sd]); }
        for (let c = 0; c < size; c++) {
            const r = Math.max(rho[c], floor.rho);
            rho[c] = r;
            const vx = mom[0][c] / r, vy = mom[1][c] / r, vz = mom[2][c] / r;
            vel[0][c] = vx; vel[1][c] = vy; vel[2][c] = vz;
            const bb = cb[0][c] ** 2 + cb[1][c] ** 2 + cb[2][c] ** 2, kinetic = 0.5 * r * (vx * vx + vy * vy + vz * vz);
            let p = eos.pressure(r, en[c] - kinetic - 0.5 * bb);
            if (!(p > floor.p)) { p = floor.p; en[c] = eos.energy(r, p) + kinetic + 0.5 * bb; }
            pr[c] = p;
        }
    };

    // HLLD between two states along a direction, the normal field bn given; l, r: [ρ, vn, vt1, vt2, p, bt1, bt2]; out: the fluxes
    // of [ρ, mn, mt1, mt2, E, bt1, bt2]; returns the velocity at the face
    const U = new Float64Array(7), UL = new Float64Array(7), UR = new Float64Array(7), FL = new Float64Array(7), FR = new Float64Array(7);
    const conserved = (w, bn, u) => {
        u[0] = w[0]; u[1] = w[0] * w[1]; u[2] = w[0] * w[2]; u[3] = w[0] * w[3];
        u[4] = eos.energy(w[0], w[4]) + 0.5 * w[0] * (w[1] ** 2 + w[2] ** 2 + w[3] ** 2) + 0.5 * (bn * bn + w[5] ** 2 + w[6] ** 2);
        u[5] = w[5]; u[6] = w[6];
    };
    const physical = (w, u, bn, f) => {
        const pt = w[4] + 0.5 * (bn * bn + w[5] ** 2 + w[6] ** 2), vb = w[1] * bn + w[2] * w[5] + w[3] * w[6];
        f[0] = u[1]; f[1] = u[1] * w[1] + pt - bn * bn; f[2] = u[2] * w[1] - bn * w[5]; f[3] = u[3] * w[1] - bn * w[6];
        f[4] = (u[4] + pt) * w[1] - bn * vb; f[5] = w[1] * w[5] - w[2] * bn; f[6] = w[1] * w[6] - w[3] * bn;
    };
    // the fast speed from a², b_n²/ρ and b_t²/ρ: its discriminant (a² + b²)² − 4a²b_n²/ρ written as (a² − b²)² + 4a²b_t²/ρ, without
    // the cancellation that would amplify round-off to its square root where the sound and Alfvén speeds meet along the field
    const fastSpeed = (a2, n2, t2) => { const b2 = n2 + t2; return Math.sqrt(0.5 * (a2 + b2 + Math.sqrt((a2 - b2) ** 2 + 4 * a2 * t2))); };
    const fast = (w, bn) => fastSpeed(eos.sound2(w[0], w[4]), bn * bn / w[0], (w[5] ** 2 + w[6] ** 2) / w[0]);
    const hlld = (l, r, bn, out) => {
        conserved(l, bn, UL); conserved(r, bn, UR); physical(l, UL, bn, FL); physical(r, UR, bn, FR);
        const cf = Math.max(fast(l, bn), fast(r, bn)), sl = Math.min(l[1], r[1]) - cf, sr = Math.max(l[1], r[1]) + cf;
        if (sl >= 0) { out.set(FL); return l[1]; }
        if (sr <= 0) { out.set(FR); return r[1]; }
        const ptl = l[4] + 0.5 * (bn * bn + l[5] ** 2 + l[6] ** 2), ptr = r[4] + 0.5 * (bn * bn + r[5] ** 2 + r[6] ** 2);
        const dl = (sl - l[1]) * l[0], dr = (sr - r[1]) * r[0];
        const sm = (dr * r[1] - dl * l[1] - ptr + ptl) / (dr - dl), pt = (dr * ptl - dl * ptr + dl * dr * (r[1] - l[1])) / (dr - dl);
        // a contact outside the fan or a total pressure that is not positive (the wave speeds too poor an estimate, in violent flows)
        // would give star states of negative density: the HLL flux instead
        if (!(sm > sl && sm < sr && pt > 0)) {
            for (let q = 0; q < 7; q++) out[q] = (sr * FL[q] - sl * FR[q] + sl * sr * (UR[q] - UL[q])) / (sr - sl);
            return out[0] / (out[0] > 0 ? l[0] : r[0]);
        }
        // the star states on each side
        const star = (w, u, sx, out7) => {
            const rs = w[0] * (sx - w[1]) / (sx - sm), den = w[0] * (sx - w[1]) * (sx - sm) - bn * bn;
            let vt1 = w[2], vt2 = w[3], bt1 = w[5], bt2 = w[6];
            if (Math.abs(den) > 1e-12 * (w[0] * (sx - w[1]) ** 2 + bn * bn)) {
                const fv = bn * (sm - w[1]) / den, fb = (w[0] * (sx - w[1]) ** 2 - bn * bn) / den;
                vt1 = w[2] - w[5] * fv; vt2 = w[3] - w[6] * fv; bt1 = w[5] * fb; bt2 = w[6] * fb;
            }
            const vb = w[1] * bn + w[2] * w[5] + w[3] * w[6], vbs = sm * bn + vt1 * bt1 + vt2 * bt2;
            const e = ((sx - w[1]) * u[4] - (w[4] + 0.5 * (bn * bn + w[5] ** 2 + w[6] ** 2)) * w[1] + pt * sm + bn * (vb - vbs)) / (sx - sm);
            out7[0] = rs; out7[1] = rs * sm; out7[2] = rs * vt1; out7[3] = rs * vt2; out7[4] = e; out7[5] = bt1; out7[6] = bt2;
            return [vt1, vt2, bt1, bt2, vbs];
        };
        const SL = new Float64Array(7), SR = new Float64Array(7);
        const [lv1, lv2, lb1, lb2, lvb] = star(l, UL, sl, SL), [rv1, rv2, rb1, rb2, rvb] = star(r, UR, sr, SR);
        const ql = Math.sqrt(SL[0]), qr = Math.sqrt(SR[0]), sign = Math.sign(bn), ssl = sm - Math.abs(bn) / ql, ssr = sm + Math.abs(bn) / qr;
        const flux = (f, s1, u1, ux) => { for (let q = 0; q < 7; q++) out[q] = f[q] + s1 * (u1[q] - ux[q]); };
        if (sl <= 0 && ssl >= 0) { flux(FL, sl, SL, UL); return sm; }
        if (ssr <= 0 && sr >= 0) { flux(FR, sr, SR, UR); return sm; }
        // the double-star states
        const v1 = (ql * lv1 + qr * rv1 + (rb1 - lb1) * sign) / (ql + qr), v2 = (ql * lv2 + qr * rv2 + (rb2 - lb2) * sign) / (ql + qr);
        const b1 = (ql * rb1 + qr * lb1 + ql * qr * (rv1 - lv1) * sign) / (ql + qr), b2 = (ql * rb2 + qr * lb2 + ql * qr * (rv2 - lv2) * sign) / (ql + qr);
        const vbb = sm * bn + v1 * b1 + v2 * b2;
        if (ssl <= 0 && sm >= 0) {
            U[0] = SL[0]; U[1] = SL[0] * sm; U[2] = SL[0] * v1; U[3] = SL[0] * v2; U[4] = SL[4] - ql * (lvb - vbb) * sign; U[5] = b1; U[6] = b2;
            for (let q = 0; q < 7; q++) out[q] = FL[q] + ssl * U[q] - (ssl - sl) * SL[q] - sl * UL[q];
        } else {
            U[0] = SR[0]; U[1] = SR[0] * sm; U[2] = SR[0] * v1; U[3] = SR[0] * v2; U[4] = SR[4] + qr * (rvb - vbb) * sign; U[5] = b1; U[6] = b2;
            for (let q = 0; q < 7; q++) out[q] = FR[q] + ssr * U[q] - (ssr - sr) * SR[q] - sr * UR[q];
        }
        return sm;
    };

    // the fluxes across the faces normal to d, over the faces of the active cells and one layer beyond them across d
    const wl = new Float64Array(7), wr = new Float64Array(7), out = new Float64Array(7), slope = new Float64Array(7);
    const vanLeer = (a, b) => a * b > 0 ? 2 * a * b / (a + b) : 0;
    const mc = (a, b) => a * b > 0 ? Math.sign(a) * Math.min(2 * Math.abs(a), 2 * Math.abs(b), 0.5 * Math.abs(a + b)) : 0;
    const limit2 = limiter === 'mc' ? mc : vanLeer;
    const state = (c, d, w) => { // [ρ, vn, vt1, vt2, p, bt1, bt2] in the frame of d
        const t1 = (d + 1) % 3, t2 = (d + 2) % 3;
        w[0] = rho[c]; w[1] = vel[d][c]; w[2] = vel[t1][c]; w[3] = vel[t2][c]; w[4] = pr[c]; w[5] = cb[t1][c]; w[6] = cb[t2][c];
    };
    const wm = new Float64Array(7), w0 = new Float64Array(7), wp = new Float64Array(7);
    // where flows converge on a cell, the slope of the normal velocity moves its faces inward, at v against its middle, while the
    // fluxes let its total pressure P = p + b_t²/2 move them outward at (P − P*) / (ρ (v + c_f)) at most (S_M in hlld; P* is the
    // pressure around it, c_f the faster of the two sides). A cell pressed harder than both its neighbors that could not expand
    // even at P = 2P* gets no such slope: a single cold cell between two flows, the heat of its compression radiated away, would
    // swallow them both without end. Inside an ordinary shock the pressure is monotonic, so the shock keeps its slopes
    const push = w => w[4] + 0.5 * (w[5] ** 2 + w[6] ** 2);
    const held = (c, d) => {
        const P = push(w0), v = -slope[1] / 2, sd = s[d];
        if (P <= push(wm) || P <= push(wp)) return false;
        return 2 * w0[0] * v * (v + Math.max(fast(wm, cb[d][c - sd]), fast(w0, cb[d][c]), fast(wp, cb[d][c + sd]))) > P;
    };
    const face = (c, d, high, w) => { // the reconstructed state of cell c at its high (or low) face along d
        const sd = s[d];
        state(c - sd, d, wm); state(c, d, w0); state(c + sd, d, wp);
        for (let q = 0; q < 7; q++) slope[q] = limit2(w0[q] - wm[q], wp[q] - w0[q]);
        if (slope[1] < 0 && held(c, d)) slope[1] = 0;
        if (gravity[d]) { // p about the balance p_{i+1} − p_i = (ρ_i + ρ_{i+1}) g h / 2: its slope the weight of the cell plus the limited departure
            const gh = gravity[d] * h[d], up = wp[4] - w0[4] - (w0[0] + wp[0]) * gh / 2, down = wm[4] - w0[4] + (wm[0] + w0[0]) * gh / 2;
            slope[4] = w0[0] * gh + limit2(-down, up);
        }
        for (let q = 0; q < 7; q++) w[q] = w0[q] + (high ? 0.5 : -0.5) * slope[q];
        if (!(w[0] > 0 && w[4] > 0)) for (let q = 0; q < 7; q++) w[q] = w0[q];
    };
    const fluxes = d => {
        const range = widened(1, d), t1 = (d + 1) % 3, t2 = (d + 2) % 3, f = F[d], sd = s[d];
        range[d] = [g[d], g[d] + n[d] + 1];
        each(range[0], range[1], range[2], c => {
            face(c - sd, d, true, wl); face(c, d, false, wr);
            const v = hlld(wl, wr, B[d][c], out), up = out[0] > 0 ? wl : wr;
            f.rho[c] = out[0]; f.m[d][c] = out[1]; f.m[t1][c] = out[2]; f.m[t2][c] = out[3]; f.en[c] = out[4];
            f.b[t1][c] = out[5]; f.b[t2][c] = out[6]; f.b[d][c] = 0;
            f.v[c] = v; f.e[c] = eos.energy(up[0], up[4]) / up[0];
        });
    };

    // the EMF on edges along e from the face fluxes, upwinded as in Gardiner & Stone (2005) by the mass flux across each face, the
    // side weighted as Athena++ weighs it, 1/2 + 1024 × the Courant number of the flux kept within [0, 1]: fully upwind for any real
    // flow, an even mean where there is none, and never a choice made by the sign of round-off (which would break the symmetries
    // of a symmetric problem)
    const emf = (e, dt) => {
        const a = (e + 1) % 3, b = (e + 2) % 3, sa = s[a], sb = s[b], ha = h[a], hb = h[b], Fa = F[a], Fb = F[b], out2 = E[e], ec = Ec[e];
        each(...widened(1, -1), c => { ec[c] = -(vel[a][c] * cb[b][c] - vel[b][c] * cb[a][c]); });
        const up = (flux, c, sd, hd, left, right) => { const w = 0.5 + Math.max(-0.5, Math.min(0.5, 1024 * dt * flux / (hd * (rho[c - sd] + rho[c])))); return w * left + (1 - w) * right; };
        const range = inner.map((r, d) => d === a || d === b ? [r[0], r[1] + 1] : r);
        each(range[0], range[1], range[2], c => {
            const ea1 = -Fa.b[b][c], ea0 = -Fa.b[b][c - sb], eb1 = Fb.b[a][c], eb0 = Fb.b[a][c - sa];
            const dbHigh = up(Fa.rho[c], c, sa, ha, 2 * (ec[c - sa] - eb0) / hb, 2 * (ec[c] - eb1) / hb);
            const dbLow = up(Fa.rho[c - sb], c - sb, sa, ha, 2 * (eb0 - ec[c - sa - sb]) / hb, 2 * (eb1 - ec[c - sb]) / hb);
            const daHigh = up(Fb.rho[c], c, sb, hb, 2 * (ec[c - sb] - ea0) / ha, 2 * (ec[c] - ea1) / ha);
            const daLow = up(Fb.rho[c - sa], c - sa, sb, hb, 2 * (ea0 - ec[c - sa - sb]) / ha, 2 * (ea1 - ec[c - sa]) / ha);
            out2[c] = 0.25 * (ea1 + ea0 + eb1 + eb0) + hb / 8 * (dbLow - dbHigh) + ha / 8 * (daLow - daHigh);
        });
        for (const d of [a, b]) if (active[d]) each(...range.map((r, q) => q === d ? [0, 1] : r), c => { // no tangential E on a conductor
            if (conducting(ends[d][0])) out2[c + g[d] * s[d]] = 0;
            if (conducting(ends[d][1])) out2[c + (g[d] + n[d]) * s[d]] = 0;
        });
    };

    // one stage of SSP-RK2: X = keep X₀ + (1 − keep)(X + dt L(X))
    const stage = (dt, keep) => {
        fill();
        primitives();
        if (share > 0 && keep === 0) { curls(); watch(); } // once a step: a shock crosses less than half a cell in it, and the cells beside it are taken too
        for (let d = 0; d < 3; d++) if (active[d]) fluxes(d);
        for (let e = 0; e < 3; e++) if (active[(e + 1) % 3] && active[(e + 2) % 3]) emf(e, dt);
        const mix = (a, a0, c, rate) => { a[c] = keep * a0[c] + (1 - keep) * (a[c] + dt * rate); };
        each(...inner, c => {
            let dr = 0, dm0 = 0, dm1 = 0, dm2 = 0, de = 0, inflow = 0, div = 0;
            const db = [0, 0, 0];
            for (let d = 0; d < 3; d++) {
                if (!active[d]) continue;
                const f = F[d], up = c + s[d], k = 1 / h[d];
                dr -= (f.rho[up] - f.rho[c]) * k; dm0 -= (f.m[0][up] - f.m[0][c]) * k; dm1 -= (f.m[1][up] - f.m[1][c]) * k;
                dm2 -= (f.m[2][up] - f.m[2][c]) * k; de -= (f.en[up] - f.en[c]) * k;
                for (let q = 0; q < 3; q++) if (!active[q]) db[q] -= (f.b[q][up] - f.b[q][c]) * k;
                inflow -= (f.rho[up] * f.e[up] - f.rho[c] * f.e[c]) * k; div += (f.v[up] - f.v[c]) * k;
            }
            const e = eos.energy(rho[c], pr[c]); // ∂e/∂t = −∇·(e v) − p ∇·v
            if (keep === 0) own0[c] = e;
            own[c] = keep * own0[c] + (1 - keep) * (e + dt * (inflow - pr[c] * div));
            dm0 += rho[c] * gravity[0]; dm1 += rho[c] * gravity[1]; dm2 += rho[c] * gravity[2];
            de += mom[0][c] * gravity[0] + mom[1][c] * gravity[1] + mom[2][c] * gravity[2];
            mix(rho, rho0, c, dr); mix(mom[0], mom0[0], c, dm0); mix(mom[1], mom0[1], c, dm1); mix(mom[2], mom0[2], c, dm2); mix(en, en0, c, de);
            for (let q = 0; q < 3; q++) if (!active[q]) mix(B[q], B0[q], c, db[q]);
        });
        // the face field by Stokes: ∂B_d/∂t = −(∂E_{d+2}/∂x_{d+1} − ∂E_{d+1}/∂x_{d+2})
        for (let d = 0; d < 3; d++) {
            if (!active[d]) continue;
            const d1 = (d + 1) % 3, d2 = (d + 2) % 3, range = inner.map((r, q) => q === d ? [r[0], r[1] + 1] : r);
            each(range[0], range[1], range[2], c => {
                let rate = 0;
                if (active[d1]) rate -= (E[d2][c + s[d1]] - E[d2][c]) / h[d1];
                if (active[d2]) rate += (E[d1][c + s[d2]] - E[d1][c]) / h[d2];
                mix(B[d], B0[d], c, rate);
            });
        }
        if (share > 0) settle();
    };

    // The pressure at strong field. What the total energy leaves the gas holds whatever the grid smears off the field and the flow
    // as it carries them: a force-free field that turns once in 32 cells loses 1.3% of its energy with each such length it moves,
    // at β = 10⁻³ nine times the heat of the gas. So where the gas pressure is less than `share` of the magnetic and kinetic energy
    // of the cell or a neighbor, the internal energy follows its own equation, ∂e/∂t = −∇·(e v) − p ∇·v, and the total follows it
    // (the dual energy of Bryan et al. 1995). But not where energy is truly lost to heat, in and beside a cell
    // - in a shock across the field, by the compression: as a weak shock it would turn Δv³/4c_f per mass to heat, more than about
    //   a hundredth of what the gas has, (Δv/c_s)² Δv/c_f > 0.01, and more than the grid smears meanwhile, 0.27 θ⁴ of the energy
    //   of a field that turns by θ a cell for each cell it crosses (measured), so ρΔv³ > 1.6 B² θ⁴ |v|;
    // - in a shock along the field: the flow runs into itself and the pressure changes, beyond the weight of the gas, along the
    //   field line (across it a pressure held by the field may jump without a shock);
    // - in a current sheet as thin as the grid keeps one: the current changes within a few cells, h² |∇²J| > 0.2 |∇B|, as it does
    //   in a sheet of half-width under 3 cells whatever the field along it, and in a field that turns smoothly only if it turns
    //   within some 15 cells; and not at a null of the field, where |∇B| is large and the current that noise makes there small.
    //   Its field, |∇B| h, must also weigh against the gas, (|∇B| h)² > 0.01 p.
    // `watch` finds these by differences across each cell at the start of a step; `settle` sets the energy after each stage. All is
    // judged by pressures: the zero of the internal energy, which for a gas being ionized is a choice, must not matter
    const narrow = Math.min(...h.filter((_, d) => active[d])), lossy = new Uint8Array(size), strong = field(), curl = triple();
    const inside = c => { const i = c % s[1], j = Math.floor(c / s[1]) % (N[1] + 1), k = Math.floor(c / s[2]); return i >= inner[0][0] && i < inner[0][1] && j >= inner[1][0] && j < inner[1][1] && k >= inner[2][0] && k < inner[2][1]; };
    const curls = () => each(...widened(1, -1), c => { // ∇ × B of the cell field, in the cells and one ring of ghosts
        for (let e = 0; e < 3; e++) curl[e][c] = 0;
        for (let d = 0; d < 3; d++) {
            if (!active[d]) continue;
            const d1 = (d + 1) % 3, d2 = (d + 2) % 3, k = 0.5 / h[d];
            curl[d2][c] += (cb[d1][c + s[d]] - cb[d1][c - s[d]]) * k;
            curl[d1][c] -= (cb[d2][c + s[d]] - cb[d2][c - s[d]]) * k;
        }
    });
    const watch = () => each(...widened(1, -1), c => {
        const bx = cb[0][c], by = cb[1][c], bz = cb[2][c], b2 = bx * bx + by * by + bz * bz, a2 = eos.sound2(rho[c], pr[c]), b = [bx, by, bz];
        let most = 0.5 * (rho[c] * (vel[0][c] ** 2 + vel[1][c] ** 2 + vel[2][c] ** 2) + b2), around = 0;
        let div = 0, change = 0, steep = 0, smear = 0, inverse = 0, push = 0, meet = 0; // the last two along the field, times |B| and B²
        for (let d = 0; d < 3; d++) {
            if (!active[d]) continue;
            const m = c - s[d], p = c + s[d], k = 0.5 / h[d];
            const dv = [vel[0][p] - vel[0][m], vel[1][p] - vel[1][m], vel[2][p] - vel[2][m]], db = [cb[0][p] - cb[0][m], cb[1][p] - cb[1][m], cb[2][p] - cb[2][m]];
            const turn = db[0] ** 2 + db[1] ** 2 + db[2] ** 2, before = cb[0][m] ** 2 + cb[1][m] ** 2 + cb[2][m] ** 2, after = cb[0][p] ** 2 + cb[1][p] ** 2 + cb[2][p] ** 2;
            div += dv[d] * k;
            change += dv[0] ** 2 + dv[1] ** 2 + dv[2] ** 2;
            steep += turn * k * k;
            smear += Math.max(Math.abs(vel[d][m]), Math.abs(vel[d][p])) * turn * turn;
            inverse += (b[d] / h[d]) ** 2;
            push += b[d] * ((pr[p] - pr[m]) * k - rho[c] * gravity[d]);
            meet += b[d] * (b[0] * dv[0] + b[1] * dv[1] + b[2] * dv[2]) * k;
            around = Math.max(around, before, after);
            most = Math.max(most, 0.5 * (rho[m] * (vel[0][m] ** 2 + vel[1][m] ** 2 + vel[2][m] ** 2) + before), 0.5 * (rho[p] * (vel[0][p] ** 2 + vel[1][p] ** 2 + vel[2][p] ** 2) + after));
        }
        const loss = -2 * narrow * div, length = inverse > 0 ? 2 / Math.sqrt(inverse) : 0; // across the cell: the compression; the way along the field, over |B|
        const across = loss > 0 && change * loss > 0.01 * a2 * Math.sqrt(a2 + b2 / rho[c]) + (around > 0 ? 0.1 * smear / (around * rho[c]) : 0);
        const along = b2 > 0 && -meet * length > 0.1 * Math.sqrt(a2 * b2) && Math.abs(push) * length > 0.2 * pr[c];
        let bend = 0; // |h² ∇²J|²
        if (narrow ** 2 * steep > 0.01 * pr[c] && inside(c)) for (let e = 0; e < 3; e++) {
            let sum = 0;
            for (let d = 0; d < 3; d++) if (active[d]) sum += (curl[e][c + s[d]] - 2 * curl[e][c] + curl[e][c - s[d]]) * (narrow / h[d]) ** 2;
            bend += sum * sum;
        }
        const sheet = bend > 0.04 * steep;
        lossy[c] = across || along || sheet ? 1 : 0;
        strong[c] = most;
    });
    const settle = () => each(...inner, c => {
        let magnetic = 0, lost = lossy[c], cold = Infinity;
        for (let q = 0; q < 3; q++) {
            magnetic += 0.5 * (active[q] ? 0.5 * (B[q][c] + B[q][c + s[q]]) : B[q][c]) ** 2;
            if (!active[q]) continue;
            lost |= lossy[c - s[q]] | lossy[c + s[q]];
            cold = Math.min(cold, pr[c - s[q]] / rho[c - s[q]], pr[c + s[q]] / rho[c + s[q]]);
        }
        const rest = 0.5 * (mom[0][c] ** 2 + mom[1][c] ** 2 + mom[2][c] ** 2) / rho[c] + magnetic, p = eos.pressure(rho[c], en[c] - rest);
        if (p >= share * Math.max(rest, strong[c])) return;
        // a lossy cell takes what the total leaves, unless that is spuriously cold: less than its own equation gives and than half its coldest neighbor
        if (lost && p > Math.min(eos.pressure(rho[c], own[c]), 0.5 * rho[c] * cold)) return;
        en[c] = rest + own[c];
    });

    // the largest stable step for the state as it is (its primitives up to date); the explicit limit of conduction is kept for the
    // RKL2 stages of the step
    let lastDiffusive = 0, stagesUsed = 0;
    const limit = () => {
        let fastest = 0, diffusive = 0;
        if (conduction) {
            // the explicit limit of conduction: 1 / (2 Σ D/h²), D = κ / c_v, and where the flux saturates the effective D/(1 + |q|/q_sat)
            // of the limited flux (|q| from the gradient along the field by central differences), so that a saturated cell no longer
            // asks for the stages and the short steps of the full Spitzer flux
            if (heat.saturation) for (let c = 0; c < size; c++) temperature[c] = eos.temperature(rho[c], pr[c]) / heat.T0;
            each(...inner, c => {
                const T = eos.temperature(rho[c], pr[c]) / heat.T0, cv = (eos.energyT(rho[c], heat.T0 * T * 1.000001) - eos.energyT(rho[c], heat.T0 * T)) / (T * 1e-6);
                let sum = 0;
                for (let d = 0; d < 3; d++) if (active[d]) sum += 1 / h[d] ** 2;
                const Tk = trac ? Math.max(T, cutoff[c]) : T;
                let rate = 2 * heat.kappa * Tk ** 2.5 / cv * sum;
                if (heat.saturation) {
                    const size2 = Math.hypot(cb[0][c], cb[1][c], cb[2][c]);
                    let along = 0;
                    for (let d = 0; d < 3; d++) if (active[d] && size2 > 0) along += cb[d][c] / size2 * (temperature[c + s[d]] - temperature[c - s[d]]) / (2 * h[d]);
                    rate /= 1 + heat.kappa * Tk ** 2.5 * Math.abs(along) / (heat.csat * rho[c] * T ** 1.5);
                }
                diffusive = Math.max(diffusive, rate);
            });
        }
        each(...inner, c => {
            for (let d = 0; d < 3; d++) {
                if (!active[d]) continue;
                const cf = fastSpeed(eos.sound2(rho[c], pr[c]), cb[d][c] ** 2 / rho[c], (cb[(d + 1) % 3][c] ** 2 + cb[(d + 2) % 3][c] ** 2) / rho[c]);
                fastest = Math.max(fastest, (Math.abs(vel[d][c]) + cf) / h[d]);
            }
        });
        const stages = conduction?.stages ?? 0, ohmic = etaMax > 0 ? 0.45 / (etaMax * h.reduce((sum, v, d) => sum + (active[d] ? 1 / (v * v) : 0), 0)) : Infinity;
        lastDiffusive = diffusive;
        return Math.min(courant / fastest, diffusive ? (stages * stages + stages - 2) / 4 / diffusive : Infinity, ohmic);
    };

    const step = (dtMax = Infinity) => {
        const dt = Math.min(dtMax, limit());
        rho0.set(rho); en0.set(en);
        for (let q = 0; q < 3; q++) { mom0[q].set(mom[q]); B0[q].set(B[q]); }
        stage(dt, 0);
        stage(dt, 0.5);
        fill();
        primitives();
        if (resistive) resist(dt);
        if (trac) { fill(); primitives(); tracCutoff(); }
        if (conduction) diffuse(dt);
        if (radiation) { radiate(dt); fill(); primitives(); }
        time += dt;
        return dt;
    };

    // the state from a function of the position (x, y, z) → { rho, vx, vy, vz, p, bx, by, bz }, at cell centers (the field at face
    // centers); with `potential` (x, y, z) → [Ax, Ay, Az], the face field is its curl by Stokes over each face (A at the middles of
    // its edges), divergence-free to round-off
    const position = (i, j, k, o = [0.5, 0.5, 0.5]) => [(i - g[0] + o[0]) * h[0], (j - g[1] + o[1]) * h[1], (k - g[2] + o[2]) * h[2]];
    const set = (f, potential = null) => {
        for (let k = 0; k < N[2]; k++) for (let j = 0; j < N[1]; j++) for (let i = 0; i < N[0]; i++) {
            const c = at(i, j, k), w = f(...position(i, j, k));
            rho[c] = w.rho; mom[0][c] = w.rho * (w.vx ?? 0); mom[1][c] = w.rho * (w.vy ?? 0); mom[2][c] = w.rho * (w.vz ?? 0);
            for (let d = 0; d < 3; d++) {
                const name = ['bx', 'by', 'bz'][d];
                if (!active[d]) { B[d][c] = w[name] ?? 0; continue; }
                const d1 = (d + 1) % 3, d2 = (d + 2) % 3, o = [0.5, 0.5, 0.5];
                o[d] = 0;
                if (!potential) { B[d][c] = f(...position(i, j, k, o))[name] ?? 0; continue; }
                const A = (o1, o2) => { const q = [...o]; q[d1] = o1; q[d2] = o2; return potential(...position(i, j, k, q)); };
                let b = 0;
                if (active[d1]) b += (A(1, 0.5)[d2] - A(0, 0.5)[d2]) / h[d1];
                if (active[d2]) b -= (A(0.5, 1)[d1] - A(0.5, 0)[d1]) / h[d2];
                B[d][c] = b;
            }
        }
        fill();
        primitives();
        for (let k = 0; k < N[2]; k++) for (let j = 0; j < N[1]; j++) for (let i = 0; i < N[0]; i++) {
            const c = at(i, j, k), w = f(...position(i, j, k)), bb = cb[0][c] ** 2 + cb[1][c] ** 2 + cb[2][c] ** 2;
            en[c] = eos.energy(rho[c], w.p) + 0.5 * (mom[0][c] ** 2 + mom[1][c] ** 2 + mom[2][c] ** 2) / rho[c] + 0.5 * bb;
        }
        fill();
        primitives();
    };

    // optically thin radiation and heating over dt in each active cell, implicitly: e(T) − e₀ = dt (H − f n_e n_H Λ(T)) by Newton's
    // method kept within [floor, the temperature the heating alone would give]. radiation: { units, floor (K), heating, losses }:
    // heating { rate (erg cm⁻³ s⁻¹), scale (code lengths, 0 for none), axis }, H = rate e^(−x_axis / scale); or { profile, axis },
    // profile[i] (erg cm⁻³ s⁻¹) in the i-th active cell along the axis; or { map }, map[c] in cell c — and with any of them
    // `added`: { map, from (code time) }, a map more from that time on; losses: the share f of the losses left in each cell (map[c],
    // else 1). Below a TRAC cutoff losses and heating both scaled by (T/T_c)^{5/2}
    const radiate = dt => {
        const { units: u, floor: Tfloor = 2e4, heating: { rate = 0, scale = 0, axis = 1, profile = null, map = null, added = null } = {}, losses = null } = radiation;
        const extra = added && time + dt >= added.from ? added.map : null, ne = u.ne ?? 1; // (the time at the end of the step, as on the GPU)
        each(...inner, c => {
            const r = rho[c], n = r * u.n0, kinetic = 0.5 * (mom[0][c] ** 2 + mom[1][c] ** 2 + mom[2][c] ** 2) / r;
            const magnetic = 0.5 * (cb[0][c] ** 2 + cb[1][c] ** 2 + cb[2][c] ** 2), e0 = en[c] - kinetic - magnetic;
            const index = [c % s[1], Math.floor(c / s[1]) % (N[1] + 1), Math.floor(c / s[2])][axis] - g[axis], x = (index + 0.5) * h[axis];
            const heat = ((map ? map[c] : profile ? profile[index] : scale > 0 ? rate * Math.exp(-x / scale) : rate) + (extra ? extra[c] : 0)) / u.rate * dt;
            const cool = ne * n * n * (losses ? losses[c] : 1) / u.rate * dt; // in code units over dt
            const Tc = trac ? cutoff[c] * trac.T0 : 0; // TRAC: H − n²Λ scaled by (T/T_c)^{5/2} below the cutoff
            const f = T => {
                let q = 0;
                while (T > tops[q]) q++;
                const L = chis[q] * T ** alphas[q], slope = (eos.energyT(r, T * 1.000001) - eos.energyT(r, T)) / (T * 1e-6), sc = T < Tc ? (T / Tc) ** 2.5 : 1, net = heat - cool * L;
                return [eos.energyT(r, T) - e0 - sc * net, slope - (T < Tc ? 2.5 * sc / T : 0) * net + sc * cool * L * alphas[q] / T];
            };
            let lo = Tfloor, hi = Math.max(eos.temperature(r, pr[c]), Tfloor) * (1 + heat / Math.max(e0, 1e-300)) + Tfloor, T = Math.min(Math.max(eos.temperature(r, pr[c]), lo), hi);
            if (f(lo)[0] >= 0) T = lo;
            else {
                while (f(hi)[0] < 0) hi *= 2;
                for (let it = 0; it < 50; it++) {
                    const [value, slope] = f(T);
                    if (value > 0) hi = T; else lo = T;
                    let next = T - value / slope;
                    if (!(next > lo && next < hi)) next = 0.5 * (lo + hi);
                    if (Math.abs(next - T) < 1e-10 * T) { T = next; break; }
                    T = next;
                }
            }
            en[c] = eos.energyT(r, T) + kinetic + magnetic;
        });
    };

    // conduction: κ in code units (κ₀ T₀^(7/2) / (L₀ p₀ v₀) times T'^(5/2), T' = T / T₀) and the saturated flux, 0.4 n_e k T
    // (2kT / π m_e)^(1/2) (Cowie & McKee 1977), in units of p₀ v₀. conduction: { units, coefficient (κ₀, cgs), stages, saturation }
    const heat = conduction && (() => {
        const u = conduction.units, kappa0 = conduction.coefficient ?? 1e-6;
        return { T0: u.temperature, kappa: kappa0 * u.temperature ** 3.5 / (u.length * u.pressure * u.velocity), saturation: conduction.saturation !== false,
            csat: 0.4 * (u.ne ?? 1) * u.n0 * boltzmann * u.temperature * Math.sqrt(2 * boltzmann * u.temperature / (Math.PI * 9.1093837e-28)) / (u.pressure * u.velocity), // q_sat = csat ρ T'^(3/2)
            saturated: (r, T) => 0.4 * r * (u.ne ?? 1) * u.n0 * boltzmann * T * u.temperature * Math.sqrt(2 * boltzmann * T * u.temperature / (Math.PI * 9.1093837e-28)) / (u.pressure * u.velocity) };
    })();
    const temperature = field(), rate0 = field(), rate = field(), Y0 = field(), Y1 = field(), Y2 = field();

    // TRAC (Johnston & Bradshaw 2019; Johnston et al. 2020) along every field line, as thread.js has it along its one line: below
    // the cutoff T_c — the hottest temperature at which the grid fails to put two cells across T/|b·∇T|, at most `fraction` (a
    // fifth) of the line's hottest, never below `floor` — κ stays κ(T_c) and the losses and the heating are scaled by
    // (T/T_c)^{5/2}, which spreads an unresolved transition region over the grid without changing the energy it passes on. The
    // lines: in a 1D column the column itself; in a plane (x, y) with z invariant the contours of A_z (A_z at the corners summed up
    // from the field, the cells binned by A_z in bins fixed at the first call; two lines mirror to each other share a bin). The
    // cutoff of each cell, in T₀, from the state after the hydrodynamic and resistive parts of a step: conduction and radiation use
    // it in that step, the limit of the next. conduction.trac: true or { fraction, floor (K, else the radiation's floor) }
    const trac = heat && conduction.trac ? { fraction: conduction.trac.fraction ?? 0.2, floor: (conduction.trac.floor ?? radiation?.floor ?? 2e4) / heat.T0, T0: heat.T0 } : null;
    const cutoff = field(), binOf = new Int32Array(size);
    const plane = active[0] && active[1] && !active[2], column = active.filter(Boolean).length === 1;
    if (trac && !plane && !column) throw new Error('TRAC needs a 1D column or a plane (x, y) with z invariant');
    const corners = trac && plane ? new Float64Array((n[0] + 1) * (n[1] + 1)) : null;
    let bins = null; // { lo, width, count } of A_z, code units
    const tracCutoff = () => {
        for (let c = 0; c < size; c++) temperature[c] = eos.temperature(rho[c], pr[c]) / heat.T0;
        const w = n[0] + 1;
        if (plane) { // A_z at the corners: along the bottom from B_y, then up each column from B_x
            let a = 0;
            corners[0] = 0;
            for (let i = 0; i < n[0]; i++) { a -= B[1][at(g[0] + i, g[1], 0)] * h[0]; corners[i + 1] = a; }
            for (let j = 0; j < n[1]; j++) for (let i = 0; i <= n[0]; i++) corners[(j + 1) * w + i] = corners[j * w + i] + B[0][at(g[0] + i, g[1] + j, 0)] * h[1];
            if (!bins) {
                let lo = Infinity, hi = -Infinity;
                for (const v of corners) { lo = Math.min(lo, v); hi = Math.max(hi, v); }
                const span = Math.max(hi - lo, 1e-30), count = 4 * Math.max(n[0], n[1]);
                bins = { lo: lo - 0.05 * span, width: 1.1 * span / count, count };
            }
        }
        const count = plane ? bins.count : 1, cut = new Float64Array(count), peak = new Float64Array(count);
        each(...inner, c => {
            const T = temperature[c], size2 = Math.hypot(cb[0][c], cb[1][c], cb[2][c]);
            let along = 0, inverse = 0;
            for (let d = 0; d < 3; d++) {
                if (!active[d] || !(size2 > 0)) continue;
                const b = cb[d][c] / size2;
                along += b * (temperature[c + s[d]] - temperature[c - s[d]]) / (2 * h[d]);
                inverse += (b / h[d]) ** 2;
            }
            const jump = inverse > 0 ? Math.abs(along) / Math.sqrt(inverse) : 0; // the change of T across the cell along the field
            let k = 0;
            if (plane) {
                const i = c % s[1] - g[0], j = Math.floor(c / s[1]) % (N[1] + 1) - g[1];
                const A = 0.25 * (corners[j * w + i] + corners[j * w + i + 1] + corners[(j + 1) * w + i] + corners[(j + 1) * w + i + 1]);
                k = Math.min(count - 1, Math.max(0, Math.floor((A - bins.lo) / bins.width)));
            }
            binOf[c] = k;
            if (jump > 0.5 * T) cut[k] = Math.max(cut[k], T + 0.5 * jump);
            peak[k] = Math.max(peak[k], T);
        });
        each(...inner, c => { const k = binOf[c]; cutoff[c] = Math.min(Math.max(cut[k], trac.floor), Math.max(trac.fraction * peak[k], trac.floor)); });
    };

    // −∇·q into `out` over the active cells, from the energies as they are (ghosts and primitives refreshed here)
    const flow = out => {
        fill();
        primitives();
        for (let c = 0; c < size; c++) temperature[c] = eos.temperature(rho[c], pr[c]) / heat.T0;
        each(...inner, c => { out[c] = 0; });
        for (let d = 0; d < 3; d++) {
            if (!active[d]) continue;
            const sd = s[d], others = [0, 1, 2].filter(e => e !== d && active[e]), range = inner.map((r, q) => q === d ? [r[0], r[1] + 1] : r);
            each(range[0], range[1], range[2], c => {
                const m = c - sd, T = temperature, b = [0, 0, 0];
                b[d] = B[d][c];
                for (const e of others) b[e] = 0.5 * (cb[e][m] + cb[e][c]);
                for (let e = 0; e < 3; e++) if (e !== d && !active[e]) b[e] = 0.5 * (cb[e][m] + cb[e][c]);
                const size2 = Math.hypot(b[0], b[1], b[2]);
                if (!(size2 > 0)) return;
                let along = b[d] / size2 * (T[c] - T[m]) / h[d];
                for (const e of others) { // the transverse gradient at the face, limited twice (Sharma & Hammett 2007)
                    const se = s[e], at = q => limit2((T[q] - T[q - se]) / h[e], (T[q + se] - T[q]) / h[e]);
                    along += b[e] / size2 * limit2(at(m), at(c));
                }
                const Tf = 0.5 * (T[m] + T[c]), Tk = trac ? Math.max(Tf, cutoff[m], cutoff[c]) : Tf;
                let q = -heat.kappa * Tk ** 2.5 * b[d] / size2 * along;
                if (heat.saturation) q /= 1 + Math.abs(q) / heat.saturated(0.5 * (rho[m] + rho[c]), Tf);
                out[c] += q / h[d]; // the low face of c, the high face of m
                out[m] -= q / h[d];
            });
        }
    };

    // RKL2 over dt in s stages: Y₁ = Y₀ + μ̃₁ τ L(Y₀); Y_j = μ_j Y_{j−1} + ν_j Y_{j−2} + (1 − μ_j − ν_j) Y₀ + μ̃_j τ L(Y_{j−1}) + γ̃_j τ L(Y₀);
    // s the fewest stages that carry dt, (s² + s − 2)/4 explicit limits (at most `stages`, which the step was kept within). Carried
    // as the changes D_j = Y_j − Y₀ (D_j = μ_j D_{j−1} + ν_j D_{j−2} + μ̃_j τ L(Y_{j−1}) + γ̃_j τ L(Y₀)): the recursion amplifies each
    // rounding many times over, and on Y itself, the total energy, a rounding is one of the magnetic energy, which at low β is many
    // times the thermal (in float32 on the GPU, 128 stages took a static corona at β = 0.02 down by a fifth in a thousand steps)
    const diffuse = dt => {
        const S = Math.min(conduction.stages, Math.max(2, Math.ceil((-1 + Math.sqrt(9 + 16 * dt * lastDiffusive * (1 - 1e-12))) / 2)));
        const w = 4 / (S * S + S - 2), b = j => j < 2 ? 1 / 3 : (j * j + j - 2) / (2 * j * (j + 1));
        stagesUsed = S;
        flow(rate0);
        Y0.set(en); Y2.fill(0);
        each(...inner, c => { Y1[c] = w / 3 * dt * rate0[c]; en[c] = Y0[c] + Y1[c]; });
        for (let j = 2; j <= S; j++) {
            flow(rate);
            const mu = (2 * j - 1) / j * b(j) / b(j - 1), nu = -(j - 1) / j * b(j) / b(j - 2), muT = mu * w, gammaT = -(1 - b(j - 1)) * muT;
            each(...inner, c => { const d = mu * Y1[c] + nu * Y2[c] + muT * dt * rate[c] + gammaT * dt * rate0[c]; Y2[c] = Y1[c]; Y1[c] = d; en[c] = Y0[c] + d; });
        }
        fill();
        primitives();
    };

    // resistivity η per cell, as in Yokoyama & Shibata (2001) and Ruan, Xia & Keppens (2020): a uniform part; a trigger that places
    // the first X point, η₀ (2(r/R)³ − 3(r/R)² + 1) within R of `center` until the time `until`; and from the time `from` an anomalous
    // part switched on by the current, coefficient (v_d/v_c − 1) up to `max` once the drift speed v_d, |J|/ρ in code units, passes
    // `threshold` = v_c, weighted by exp(−((x_axis − center)/scale)²) if `height` = { axis, center, scale } is given. `resistivity`
    // is a number (uniform) or { uniform, trigger: { eta, center, radius, until }, anomalous: { coefficient, threshold, max, from,
    // height } } in code units; |J| at the cell centers from the cell field
    const ohm = typeof resistivity === 'number' ? { uniform: resistivity } : resistivity;
    const resistive = !!(ohm.uniform || ohm.anomalous || ohm.trigger);
    const eta = field();
    let etaMax = (ohm.uniform ?? 0) + (ohm.trigger?.eta ?? 0); // the largest η of the last resistive step, for the next step's limit
    const resistivityAt = when => {
        let top = 0;
        each(...widened(1, -1), c => {
            const index = [c % s[1], Math.floor(c / s[1]) % (N[1] + 1), Math.floor(c / s[2])], x = d => (index[d] - g[d] + 0.5) * h[d];
            const slope = (q, a) => active[a] ? (cb[q][c + s[a]] - cb[q][c - s[a]]) / (2 * h[a]) : 0; // ∂B_q/∂x_a
            let value = ohm.uniform ?? 0;
            const anomalous = ohm.anomalous;
            if (anomalous && when >= (anomalous.from ?? 0)) {
                const drift = Math.hypot(slope(2, 1) - slope(1, 2), slope(0, 2) - slope(2, 0), slope(1, 0) - slope(0, 1)) / rho[c];
                if (drift > anomalous.threshold) {
                    const height = anomalous.height ? Math.exp(-(((x(anomalous.height.axis) - anomalous.height.center) / anomalous.height.scale) ** 2)) : 1;
                    value += Math.min(anomalous.max, anomalous.coefficient * (drift / anomalous.threshold - 1) * height);
                }
            }
            if (ohm.trigger && when < ohm.trigger.until) {
                let r2 = 0;
                for (let d = 0; d < 3; d++) if (active[d]) r2 += (x(d) - (ohm.trigger.center[d] ?? 0)) ** 2;
                const r = Math.sqrt(r2) / ohm.trigger.radius;
                if (r < 1) value += ohm.trigger.eta * (2 * r ** 3 - 3 * r * r + 1);
            }
            eta[c] = value;
            top = Math.max(top, value);
        });
        return top;
    };

    // resistivity over dt, explicitly: J on the edges, E = ηJ there (η the mean of the cells around the edge), the faces by Stokes,
    // the field components kept at cell centers by their fluxes (∂B/∂t = −∇×E), the energy by −∇·(E × B) with E and B at the face
    // centers; on a conducting boundary no tangential E
    const J = triple(), Fq = triple();
    const resist = dt => {
        fill();
        primitives();
        etaMax = resistivityAt(time + dt);
        const component = (q, c) => B[q][c]; // a face value in an active direction, the cell value in another
        for (let e = 0; e < 3; e++) {
            const a = (e + 1) % 3, b = (e + 2) % 3, range = inner.map((r, q) => q === a || q === b ? (active[q] ? [r[0], r[1] + 1] : r) : r);
            each(range[0], range[1], range[2], c => {
                const current = (active[a] ? (component(b, c) - component(b, c - s[a])) / h[a] : 0) - (active[b] ? (component(a, c) - component(a, c - s[b])) / h[b] : 0);
                let sum = eta[c], count = 1;
                if (active[a]) { sum += eta[c - s[a]]; count++; }
                if (active[b]) { sum += eta[c - s[b]]; count++; }
                if (active[a] && active[b]) { sum += eta[c - s[a] - s[b]]; count++; }
                J[e][c] = sum / count * current;
            });
            for (const d of [a, b]) if (active[d]) each(...range.map((r, q) => q === d ? [0, 1] : r), c => {
                if (conducting(ends[d][0])) J[e][c + g[d] * s[d]] = 0;
                if (conducting(ends[d][1])) J[e][c + (g[d] + n[d]) * s[d]] = 0;
            });
        }
        // the energy flux across the faces of each direction, (E × B)_d at the face center
        for (let d = 0; d < 3; d++) {
            if (!active[d]) continue;
            const t1 = (d + 1) % 3, t2 = (d + 2) % 3, range = inner.map((r, q) => q === d ? [r[0], r[1] + 1] : r);
            each(range[0], range[1], range[2], c => {
                const j1 = active[t2] ? 0.5 * (J[t1][c] + J[t1][c + s[t2]]) : J[t1][c], j2 = active[t1] ? 0.5 * (J[t2][c] + J[t2][c + s[t1]]) : J[t2][c];
                const b1 = 0.5 * (cb[t1][c - s[d]] + cb[t1][c]), b2 = 0.5 * (cb[t2][c - s[d]] + cb[t2][c]);
                Fq[d][c] = j1 * b2 - j2 * b1;
            });
        }
        each(...inner, c => {
            for (let d = 0; d < 3; d++) if (active[d]) en[c] -= dt * (Fq[d][c + s[d]] - Fq[d][c]) / h[d];
            for (let q = 0; q < 3; q++) { // a component at cell centers: ∂B_q/∂t = −(∇ × E)_q
                if (active[q]) continue;
                const q1 = (q + 1) % 3, q2 = (q + 2) % 3;
                let curl = 0;
                if (active[q1]) curl += (J[q2][c + s[q1]] - J[q2][c]) / h[q1];
                if (active[q2]) curl -= (J[q1][c + s[q2]] - J[q1][c]) / h[q2];
                B[q][c] -= dt * curl;
            }
        });
        for (let d = 0; d < 3; d++) {
            if (!active[d]) continue;
            const d1 = (d + 1) % 3, d2 = (d + 2) % 3, range = inner.map((r, q) => q === d ? [r[0], r[1] + 1] : r);
            each(range[0], range[1], range[2], c => {
                let curl = 0;
                if (active[d1]) curl += (J[d2][c + s[d1]] - J[d2][c]) / h[d1];
                if (active[d2]) curl -= (J[d1][c + s[d2]] - J[d1][c]) / h[d2];
                B[d][c] -= dt * curl;
            });
        }
        fill();
        primitives();
    };

    // the largest |∇·B| over the active cells, in units of |B| / h
    const divergence = () => {
        let worst = 0, scale = 0;
        each(...inner, c => {
            let div = 0;
            for (let d = 0; d < 3; d++) if (active[d]) div += (B[d][c + s[d]] - B[d][c]) / h[d];
            worst = Math.max(worst, Math.abs(div));
            scale = Math.max(scale, Math.hypot(cb[0][c], cb[1][c], cb[2][c]));
        });
        return worst * Math.min(...h.filter((_, d) => active[d])) / (scale || 1);
    };

    // sums over the active cells of a function of the cell (c) times the cell volume
    const total = f => { let sum = 0; each(...inner, c => { sum += f(c); }); return sum * h[0] * h[1] * h[2]; };

    return {
        n, h, g, N, s, at, active, rho, mom, en, B, cb, vel, pr, eos, boundary, courant, limiter, floor, size, gravity, radiation, conduction, heat, resistivity, ohm, eta, open, share,
        diffuse, limit,
        step, set, divergence, total, primitives, fill,
        get time() { return time; },
        get etaMax() { return etaMax; }, // the largest η of the last step
        resistivityAt, // η of every cell into `eta` for the state as it is (primitives up to date) at a time: the largest
        get stages() { return stagesUsed; }, // the RKL2 stages of the last step
        trac, cutoff, tracCutoff, get tracBins() { return bins; }, // TRAC: its settings, the cutoff of each cell (T₀), its update, the bins of A_z
        // the value of a cell-centered array at active cell (i, j, k), counted from 0
        value: (a, i, j = 0, k = 0) => a[at(i + g[0], j + g[1], k + g[2])],
    };
};
