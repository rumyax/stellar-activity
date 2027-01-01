import { k, mp } from './constants.js';

// The plasma along one field line (stage 4): a tube of cross-section A ∝ 1/B with gravity along it, filled with fully ionized
// hydrogen (p = 2nkT) or hydrogen with y helium nuclei to each (ρ = (1 + 4y) m_p n, p = (2 + 3y) nkT, n_e = (1 + 2y) n), heated,
// cooled by optically thin radiation n_e n Λ(T) and conducting heat along the field (κ₀T^{5/2}); both
// ends sink into a chromosphere at T_ch that feeds the corona and drains it. Heated near the feet, such a tube may have no
// static state: then it evaporates, condenses and drains again (thermal non-equilibrium: Antiochos & Klimchuk 1991; Karpen et al. 2001),
// and where the line dips the condensations stay as prominence threads (Luna, Karpen & DeVore 2012).
//
// Finite volumes along s: HLLC fluxes between limited linear states, the pressure reconstructed about the local hydrostatic
// balance (its trapezoidal discrete form) so that a discrete equilibrium stays exactly at rest, SSP-RK2; then conduction
// implicitly (a tridiagonal system, κ from the start of the step) and radiation with heating implicitly cell by cell. TRAC
// (Johnston & Bradshaw 2019; Johnston et al. 2020): below the cutoff T_c, the hottest temperature at which the grid fails to put
// two cells across the temperature scale T/|dT/ds| (at most a fifth of the hottest), κ stays κ(T_c) and losses and heating are
// scaled by (T/T_c)^{5/2}, which spreads an unresolved transition region over the grid without changing the energy it passes on. It has
// to act on the edges of a thread as well: kept to the feet, it let a thread gain, or lose at most a third (cells of 1 Mm) to three fifths
// (0.5 Mm) of what it loses to the corona by the solver of steady states (supply.js, `exchange`) and on cells of 40 km; everywhere, as much.
// `cold` marks the gas that has not been over half a million degrees since the start, the chromosphere's own: carried along with the mass,
// it tells what of a thread was thrown up from below and what condensed out of the corona (gas thrown at 100–200 km/s passes 0.1–0.5 MK
// in its shocks and is cold again within seconds). Units cgs.

const gamma = 5 / 3, hot = 5e5;

// optically thin losses Λ(T) (erg cm³ s⁻¹, of n_e n_H): the piecewise power law of Klimchuk, Patsourakos & Cargill (2008)
export const tops = [10 ** 4.97, 10 ** 5.67, 10 ** 6.18, 10 ** 6.55, 10 ** 6.90, 10 ** 7.63, Infinity];
export const chis = [1.09e-31, 8.87e-17, 1.90e-22, 3.53e-13, 3.46e-25, 5.49e-16, 1.96e-27];
export const alphas = [2, -1, 0, -1.5, 1 / 3, -1, 0.5];
const piece = T => { let p = 0; while (T > tops[p]) p++; return p; };
export const losses = T => { const p = piece(T); return chis[p] * T ** alphas[p]; };

const minmod = (a, b) => a * b <= 0 ? 0 : Math.abs(a) < Math.abs(b) ? a : b;

// geometry: { ds (cm), area: the faces' cross-sections (n + 1, any unit), gravity: its component along +s in each cell (n, cm s⁻²),
// heating: in each cell (n, erg cm⁻³ s⁻¹, may be changed between steps), share: of the losses kept in each cell (n, else all) }; settings: { chromosphere (T_ch, K), courant, trac,
// conduction (κ₀, 0 for none), radiation (false: no losses and no heating), helium (nuclei per hydrogen nucleus) }
export const thread = ({ ds, area, gravity, heating, share = null }, { chromosphere: floor = 2e4, courant = 0.4, trac = true, conduction = 1.0e-6, radiation = true, helium = 0 } = {}) => {
    const n = gravity.length, mass = (1 + 4 * helium) * mp, cv = 1.5 * (2 + 3 * helium) * k, electrons = 1 + 2 * helium; // per hydrogen nucleus
    const volume = Float64Array.from({ length: n }, (_, i) => ds * (area[i] + area[i + 1]) / 2);
    const rho = new Float64Array(n), mom = new Float64Array(n), energy = new Float64Array(n), T = new Float64Array(n);
    const r0 = new Float64Array(n), m0 = new Float64Array(n), e0 = new Float64Array(n), cold = new Float64Array(n), c0 = new Float64Array(n); // (cold: the marked share of each cell's mass)
    const pr = new Float64Array(n), u = new Float64Array(n);
    const fL = [new Float64Array(n), new Float64Array(n), new Float64Array(n)], fR = [new Float64Array(n), new Float64Array(n), new Float64Array(n)];
    const flux = [new Float64Array(n + 1), new Float64Array(n + 1), new Float64Array(n + 1)], carried = new Float64Array(n + 1);
    const lower = new Float64Array(n), diagonal = new Float64Array(n), upper = new Float64Array(n), right = new Float64Array(n), c = new Float64Array(n);
    let Tc = floor, time = 0;

    // the primitive variables (ρ, u, p) and T of the conserved ones, with T kept at or above the floor
    const primitives = () => {
        for (let i = 0; i < n; i++) {
            u[i] = mom[i] / rho[i];
            const internal = Math.max(energy[i] - 0.5 * mom[i] * u[i], cv * rho[i] / mass * floor);
            energy[i] = internal + 0.5 * mom[i] * u[i];
            pr[i] = (gamma - 1) * internal;
            T[i] = internal / (cv * rho[i] / mass);
        }
    };

    // the states at both faces of every cell: ρ and u by limited slopes, p about the hydrostatic balance. A cell across which the
    // flow loses more than its own speed of sound is a shock, not a slope, and gets none in u: a single dense cell between two
    // converging flows would have its faces moving inward at half their speed, and once the flows are supersonic HLLC takes them
    // alone, so that the cell's pressure never acts and it swallows them for ever (up to 10¹⁴ cm⁻³ in a condensation once)
    const reconstruct = () => {
        for (let i = 0; i < n; i++) {
            const w = i > 0 ? i - 1 : i, e = i < n - 1 ? i + 1 : i, g = rho[i] * gravity[i] * ds;
            const sr = i > 0 && i < n - 1 ? minmod(rho[e] - rho[i], rho[i] - rho[w]) : 0;
            let su = i > 0 && i < n - 1 ? minmod(u[e] - u[i], u[i] - u[w]) : 0;
            if (su < 0 && su * su > gamma * pr[i] / rho[i]) su = 0;
            const up = i < n - 1 ? pr[e] - pr[i] - (g + rho[e] * gravity[e] * ds) / 2 : 0; // departures of the neighbors from the balance
            const down = i > 0 ? pr[w] - pr[i] + (rho[w] * gravity[w] * ds + g) / 2 : 0;
            const sp = minmod(up, -down);
            let pl = pr[i] - g / 2 - sp / 2, ph = pr[i] + g / 2 + sp / 2, rl = rho[i] - sr / 2, rh = rho[i] + sr / 2;
            if (!(pl > 0 && ph > 0)) { pl = pr[i] - g / 2; ph = pr[i] + g / 2; if (!(pl > 0 && ph > 0)) pl = ph = pr[i]; }
            if (!(rl > 0 && rh > 0)) rl = rh = rho[i];
            fL[0][i] = rl; fL[1][i] = u[i] - su / 2; fL[2][i] = pl;
            fR[0][i] = rh; fR[1][i] = u[i] + su / 2; fR[2][i] = ph;
        }
    };

    // HLLC (Toro): the flux between the state on the left (high face of cell i − 1) and on the right (low face of cell i)
    const hllc = (face, rl, ul, pl, rr, ur, pp) => {
        const cl = Math.sqrt(gamma * pl / rl), cr = Math.sqrt(gamma * pp / rr);
        const sl = Math.min(ul - cl, ur - cr), sh = Math.max(ul + cl, ur + cr);
        const el = pl / (gamma - 1) + 0.5 * rl * ul * ul, er = pp / (gamma - 1) + 0.5 * rr * ur * ur;
        if (sl >= 0) { flux[0][face] = rl * ul; flux[1][face] = rl * ul * ul + pl; flux[2][face] = ul * (el + pl); return; }
        if (sh <= 0) { flux[0][face] = rr * ur; flux[1][face] = rr * ur * ur + pp; flux[2][face] = ur * (er + pp); return; }
        const star = (pp - pl + rl * ul * (sl - ul) - rr * ur * (sh - ur)) / (rl * (sl - ul) - rr * (sh - ur));
        const [r, v, p, e, s] = star >= 0 ? [rl, ul, pl, el, sl] : [rr, ur, pp, er, sh];
        const q = r * (s - v) / (s - star);
        flux[0][face] = r * v + s * (q - r);
        flux[1][face] = r * v * v + p + s * (q * star - r * v);
        flux[2][face] = v * (e + p) + s * (q * (e / r + (star - v) * (star + p / (r * (s - v)))) - e);
    };

    // the cutoff of TRAC from the present temperatures
    const cutoff = () => {
        if (!trac) return floor;
        let peak = 0, cut = floor;
        for (let i = 0; i < n; i++) peak = Math.max(peak, T[i]);
        for (let i = 0; i < n - 1; i++) if (Math.abs(T[i + 1] - T[i]) > 0.25 * (T[i] + T[i + 1])) cut = Math.max(cut, T[i], T[i + 1]);
        return Math.min(Math.max(cut, floor), Math.max(0.2 * peak, floor));
    };

    // conduction over dt, implicitly: c_v nV dT/dt = the difference of A κ ∂T/∂s across the cell, κ from the temperatures before
    const conduct = dt => {
        for (let i = 0; i < n; i++) {
            const heat = cv * rho[i] / mass * volume[i] / dt;
            const kw = i > 0 ? conduction * Math.max((T[i - 1] + T[i]) / 2, Tc) ** 2.5 * area[i] / ds : 0;
            const ke = i < n - 1 ? conduction * Math.max((T[i] + T[i + 1]) / 2, Tc) ** 2.5 * area[i + 1] / ds : 0;
            lower[i] = -kw; upper[i] = -ke; diagonal[i] = heat + kw + ke; right[i] = heat * T[i];
        }
        for (let i = 0; i < n; i++) { // Thomas
            const pivot = diagonal[i] - (i > 0 ? lower[i] * c[i - 1] : 0);
            c[i] = upper[i] / pivot;
            right[i] = (right[i] - (i > 0 ? lower[i] * right[i - 1] : 0)) / pivot;
        }
        for (let i = n - 2; i >= 0; i--) right[i] -= c[i] * right[i + 1];
        for (let i = 0; i < n; i++) {
            const t = Math.max(right[i], floor);
            energy[i] += cv * rho[i] / mass * (t - T[i]);
            T[i] = t;
        }
    };

    // radiation and heating over dt, implicitly in each cell: c_v n (T − T₀)/dt = s(T) (H − n_e n Λ(T)), s the TRAC scaling, solved by
    // Newton's method kept within [T_ch, the temperature the heating alone would give]
    const radiate = dt => {
        for (let i = 0; i < n; i++) {
            const density = rho[i] / mass, nk = cv * density / dt, H = heating[i], n2 = electrons * density * density * (share ? share[i] : 1), T0 = T[i];
            const f = t => {
                const p = piece(t), L = chis[p] * t ** alphas[p], s = t < Tc ? (t / Tc) ** 2.5 : 1, net = H - n2 * L;
                return [nk * (t - T0) - s * net, nk - (t < Tc ? 2.5 * s / t : 0) * net + s * n2 * L * alphas[p] / t];
            };
            let lo = floor, hi = T0 + H / nk, t = T0;
            if (f(lo)[0] >= 0) t = lo;
            else {
                for (let it = 0; it < 40; it++) {
                    const [value, derivative] = f(t);
                    if (value > 0) hi = t; else lo = t;
                    let next = t - value / derivative;
                    if (!(next > lo && next < hi)) next = (lo + hi) / 2;
                    if (Math.abs(next - t) < 1e-9 * t) { t = next; break; }
                    t = next;
                }
            }
            energy[i] += cv * density * (t - T0);
            T[i] = t;
        }
    };

    // one step, at most dtMax (s); returns the step taken
    const step = dtMax => {
        primitives();
        let fastest = 0;
        for (let i = 0; i < n; i++) fastest = Math.max(fastest, Math.abs(u[i]) + Math.sqrt(gamma * pr[i] / rho[i]));
        const dt = Math.min(dtMax, courant * ds / fastest);
        Tc = cutoff();
        r0.set(rho); m0.set(mom); e0.set(energy); c0.set(cold);
        stage(dt);
        stage(dt, true);
        primitives();
        if (conduction) conduct(dt);
        if (radiation) radiate(dt);
        for (let i = 0; i < n; i++) if (T[i] > hot) cold[i] = 0;
        time += dt;
        return dt;
    };

    // a stage of SSP-RK2: U₁ = U₀ + dt L(U₀); then U = (U₀ + U₁ + dt L(U₁)) / 2. The ends are closed, the walls pushing back with
    // the pressure of the face
    const stage = (dt, second = false) => {
        primitives();
        reconstruct();
        flux[0][0] = 0; flux[1][0] = fL[2][0]; flux[2][0] = 0;
        flux[0][n] = 0; flux[1][n] = fR[2][n - 1]; flux[2][n] = 0;
        for (let i = 1; i < n; i++) hllc(i, fR[0][i - 1], fR[1][i - 1], fR[2][i - 1], fL[0][i], fL[1][i], fL[2][i]);
        for (let i = 0; i <= n; i++) carried[i] = flux[0][i] * (flux[0][i] > 0 ? cold[Math.max(i - 1, 0)] : cold[Math.min(i, n - 1)]);
        for (let i = 0; i < n; i++) {
            const a0 = area[i], a1 = area[i + 1], v = volume[i];
            const r = rho[i] - dt * (flux[0][i + 1] * a1 - flux[0][i] * a0) / v, marked = rho[i] * cold[i] - dt * (carried[i + 1] * a1 - carried[i] * a0) / v;
            const m = mom[i] + dt * ((-(flux[1][i + 1] * a1 - flux[1][i] * a0) + pr[i] * (a1 - a0)) / v + rho[i] * gravity[i]);
            const e = energy[i] + dt * (-(flux[2][i + 1] * a1 - flux[2][i] * a0) / v + mom[i] * gravity[i]);
            if (second) { rho[i] = (r0[i] + r) / 2; mom[i] = (m0[i] + m) / 2; energy[i] = (e0[i] + e) / 2; } else { rho[i] = r; mom[i] = m; energy[i] = e; }
            if (!(rho[i] > 0)) rho[i] = 1e-6 * r0[i];
            cold[i] = Math.min(1, Math.max(0, second ? (r0[i] * c0[i] + marked) / 2 / rho[i] : marked / rho[i]));
        }
    };

    // the state from n (hydrogen, cm⁻³), T (K) and u (cm/s) in each cell
    const set = (density, temperature, velocity = null) => {
        for (let i = 0; i < n; i++) {
            rho[i] = density[i] * mass;
            const v = velocity ? velocity[i] : 0;
            mom[i] = rho[i] * v;
            energy[i] = cv * density[i] * temperature[i] + 0.5 * rho[i] * v * v;
            cold[i] = temperature[i] > hot ? 0 : 1;
        }
        primitives();
    };

    return {
        n, rho, mom, energy, T, cold, pressure: pr, velocity: u, volume,
        step, set, primitives,
        get time() { return time; }, set time(t) { time = t; },
        get cutoff() { return Tc; },
    };
};

// a hydrostatic atmosphere along the tube for the temperatures given, in the trapezoidal balance the scheme keeps at rest:
// p_{i+1} − p_i = (ρ_i g_i + ρ_{i+1} g_{i+1}) ds / 2, with the pressure p0 in cell `at`, with or without helium. Returns the
// densities (of hydrogen, cm⁻³)
export const hydrostatic = ({ ds, gravity }, temperature, p0, at, helium = 0) => {
    const n = gravity.length, p = new Float64Array(n), q = i => (1 + 4 * helium) * mp * gravity[i] * ds / (2 * (2 + 3 * helium) * k * temperature[i]); // ρg ds/2 over p
    for (let i = 0; i < n; i++) if (Math.abs(q(i)) >= 1) throw new Error(`cells of ${(ds / 1e5).toFixed(0)} km are taller than two scale heights of the gas at ${temperature[i].toPrecision(3)} K: there is no hydrostatic balance on them`);
    p[at] = p0;
    for (let i = at; i < n - 1; i++) p[i + 1] = p[i] * (1 + q(i)) / (1 - q(i + 1));
    for (let i = at; i > 0; i--) p[i - 1] = p[i] * (1 - q(i)) / (1 + q(i - 1));
    return Float64Array.from(p, (v, i) => v / ((2 + 3 * helium) * k * temperature[i]));
};
