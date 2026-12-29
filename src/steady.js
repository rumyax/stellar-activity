import { G, k, mp, Msun, Rsun } from './constants.js';
import { alphas, chis, tops } from './thread.js';

// A field line in its steady state: the temperature, the pressure and the flow along a tube of cross-section A ∝ 1/B that is heated by
// H(s), loses n_e n Λ(T) by radiation and conducts heat along itself, fully ionized hydrogen or hydrogen with y helium nuclei to each
// (as thread.js, and by its losses). It is what thread.js settles to within hours of the Sun, found in milliseconds, where there is
// anything to settle to: a line heated near its feet may have no steady state at all (thermal non-equilibrium), or one of balance that
// it does not stay in, and then it evaporates, condenses and drains for ever. Between feet of unequal field the plasma does not rest
// but flows from one to the other, and what heat it carries along decides whether there is a steady state. Its inertia is left out: on
// the loops of the quiet star it goes at some hundredths of the speed of sound, but on many of active regions at 0.2–0.7 of it by the
// stronger foot, where that would count:
//
//   d/ds [A q + J (h T + Φ)] = A (H − n_e n Λ), q = −κ₀T^{5/2} dT/ds, J = ρvA the same all along, h T the enthalpy of a gram and Φ its
//   weight's (the plasma that climbs pays for it with its heat), dp/ds = ρg_∥
//
// The transition regions, thinner than any grid, are taken by their integral: at a constant pressure and with no heat of their own
// they radiate what is conducted into them, F = p (2κ₀ ∫Λ√T dT)^{1/2} n/p·T down into one at T₁ (Rosner, Tucker & Vaiana 1978). With a
// flow through them it is F f(r), r the enthalpy that goes up through T₁ over F, for what comes up has to be heated on the way and
// steepens the climb, and what comes down brings heat along (`climb`). The unknowns are u = T^{7/2} at the points, in which conduction
// is linear, the logarithm of the pressure there, for how it falls with height hangs on the temperatures all the way from the first
// foot, the pressure at that foot and J; Newton's method takes some ten rounds of a system in which each point feels its neighbors
// alone. It starts from the same heat spread evenly over the volume of the tube, for which there nearly always is a steady state, a rough
// one of rest going before (the pressure at which the line radiates all its heat for the temperatures there are, then the temperatures
// for that pressure, and so on), and brings the heat to its places, at once if it can, else step by step.
//
// The way ends short of the heating of the line where no state near the last one follows, halfway for long lines, and where one does
// that would not last: where the flow goes more than ten times as fast as the unlikeness of the feet asks for, for then it feeds on
// itself, the leg that it cools growing heavier and drawing the more (between like feet there are two such balances, one for either way,
// between which rounding would choose); and where the temperature sags by more than a fifth between two maxima, for the cooler gas there
// radiates the more. So `steady` tells of a balance that lasts: of 229 lines followed by the hydrodynamics for hours or days it is right
// about 219 (docs/architecture.md). It ends as well where the flow would pass the speed of sound: such a balance may last, but the
// inertia left out decides what it is.

const T1 = 3e5, start = 2e4; // K: where the points begin, and where the integral of the transition regions does

// ∫ Λ √T dT from `start` to T, piece by piece of the power laws of the losses
const radiated = T => {
    let sum = 0, from = start;
    for (let q = 0; q < tops.length && from < T; q++) {
        const to = Math.min(tops[q], T), a = alphas[q] + 1.5;
        if (to <= from) continue;
        sum += chis[q] * (Math.abs(a) < 1e-9 ? Math.log(to / from) : (to ** a - from ** a) / a);
        from = to;
    }
    return sum;
};

// f(r) of the transition region and its slope: with y the flux at T over that at T₁ at rest, x = T/T₁ and g the share of the integral up
// to there, d(y²)/dx = dg/dx + 2 r y; y at T₁, tabulated for r from −reach to reach. Beyond, f goes as r, and as 1/r where it falls
const reach = 8, fine = 0.05, climbs = (() => {
    const steps = 1500, x = Array.from({ length: steps + 1 }, (_, i) => start / T1 * (T1 / start) ** (i / steps)), whole = radiated(T1), g = x.map(v => radiated(v * T1) / whole);
    return Array.from({ length: 2 * reach / fine + 1 }, (_, n) => {
        const r = n * fine - reach;
        let y = 0;
        for (let i = 1; i <= steps; i++) { const a = r * (x[i] - x[i - 1]); y = (a + Math.sqrt(a * a + 4 * Math.max(0, y * y + g[i] - g[i - 1] + a * y))) / 2; }
        return y;
    });
})();
export const climb = r => {
    const last = climbs.length - 1, at = (r + reach) / fine;
    if (at <= 1) { const f = climbs[1] * (fine - reach) / r; return [f, -f / r]; }
    if (at >= last - 1) { const slope = (climbs[last - 1] - climbs[last - 2]) / fine; return [climbs[last - 1] + slope * (r - reach + fine), slope]; }
    const q = Math.min(Math.floor(at), last - 2), w = at - q, [a, b, c, d] = [-1, 0, 1, 2].map(o => climbs[q + o]), m = (c - a) / 2, n = (d - b) / 2, e = c - b;
    return [b + w * (m + w * (3 * e - 2 * m - n + w * (m + n - 2 * e))), (m + w * (2 * (3 * e - 2 * m - n) + 3 * w * (m + n - 2 * e))) / fine];
};

// the points of a line spread anew, `count` + 1 of them, closest together at the feet, where the temperature climbs within kilometers:
// s from 0 to the length, and each of the other arrays read off between the points there were
export const spread = (s, arrays, count = 200) => {
    const length = s.at(-1), at = Float64Array.from({ length: count + 1 }, (_, i) => length * (0.5 - 0.5 * Math.cos(Math.PI * i / count)));
    let c = 0;
    const place = Array.from(at, x => { while (c < s.length - 2 && s[c + 1] < x) c++; return [c, (x - s[c]) / (s[c + 1] - s[c])]; });
    return { s: at, arrays: arrays.map(a => Float64Array.from(place, ([i, f]) => a[i] + f * (a[i + 1] - a[i]))) };
};

// s (cm, from one foot to the other), B (G), z (cm, the height) and H (erg cm⁻³ s⁻¹) at each point → { steady: whether the line has a
// steady state that lasts, and of it (else of the last such one on the way there, `reached` of it, −1: none) T (K), p (dyn cm⁻²) and n
// (hydrogen nuclei, cm⁻³) at the points, pressure (at the first foot), flow (J over the flux of the tube, g s⁻¹ Mx⁻¹, > 0 from the first
// foot to the second), mach (the fastest flow over the speed of sound), flux (all the heat over the area of both feet, erg cm⁻² s⁻¹) }.
// With `evenly` it stays with the heat spread evenly, whose state is much the same in like lines and there is but one that is hottest in
// its middle. most: rounds of Newton's method, close: what a last one may change; least: the shortest step of the heat to its places;
// leap: how far (as a share) a step may change the temperature, gust: the flow, over the speed of sound; swell: how many times the flow
// may outgrow that with the heat spread evenly, sag: how far (as a share) the temperature may fall between two maxima (Infinity and 1:
// any balance that the way comes to, lasting or not); back: to what share of a way that ends short; from: a state of a line like this one to
// begin with; made: whether this is a line made even for one that found nothing to begin with
export const steadyLine = (line, options = {}) => {
    const { s, B, z, H } = line, { conduction = 1e-6, helium = 0, evenly = false, most = 30, close = 1e-6, least = 0.001, leap = 0.25, gust = 0.1, swell = 10, sag = 0.2, back = 0.98, from = null, made = false } = options;
    const n = s.length, last = n - 1, L = s[last], array = () => new Float64Array(n), mass = (1 + 4 * helium) * mp, particles = 2 + 3 * helium, electrons = 1 + 2 * helium;
    const T = array(), u = array(), share = array(), fall = array(), lost = array(), slope = array(), warmer = array(), h = array(), kept = array(), g = array(), q = array(), piece = new Uint8Array(n);
    const x = array(), y = array(), v = array(), X = array(), Y = array(), V = array();
    const weight = mass * G * Msun / Rsun ** 2 / (particles * k), down = Math.sqrt(2 * conduction * electrons * radiated(T1)) / (particles * k), enthalpy = 2.5 * particles * k / mass, hot = enthalpy * T1;
    const lift = Float64Array.from(z, at => G * Msun / Rsun ** 2 * at / (1 + at / Rsun)); // Φ
    // the volume at each point and the conductance between two of them, for a tube of one Mx
    const w = Float64Array.from(s, (at, i) => ((i < last ? s[i + 1] : at) - (i ? s[i - 1] : at)) / 2 / B[i]);
    const c = Float64Array.from(s, (at, i) => i ? 2 * conduction / 7 * 2 / (B[i] + B[i - 1]) / (at - s[i - 1]) : 0);
    let heat = 0, room = 0;
    for (let i = 0; i < n; i++) { heat += H[i] * w[i]; room += w[i]; }
    const even = new Float64Array(n).fill(heat / room);

    // the scaling laws of Rosner, Tucker & Vaiana for as much heat, to start from
    const flux = heat / (1 / B[0] + 1 / B[last]), first = (flux / (9.8e4 * (L / 2) ** (1 / 6))) ** (6 / 7), top = Math.max(1400 * Math.cbrt(first * L / 2), 2 * T1), base = T1 ** 3.5;
    let p = first, J = 0;
    for (let i = 0; i < n; i++) u[i] = Math.max(top * (4 * s[i] / L * (1 - s[i] / L)) ** (2 / 7), T1) ** 3.5;
    u[0] = u[last] = base;

    // the temperatures, and the pressure along the line over that at its first foot; fall: how its logarithm changes from the point before
    // with the temperature of either
    const look = () => {
        for (let i = 0; i < n; i++) T[i] = u[i] ** (2 / 7);
        share[0] = 1;
        for (let i = 1; i < n; i++) {
            const sum = T[i] + T[i - 1], less = weight * 2 / sum * (z[i] - z[i - 1]) / ((1 + z[i] / Rsun) * (1 + z[i - 1] / Rsun));
            share[i] = share[i - 1] * Math.exp(-less);
            fall[i] = less / sum;
        }
    };
    // Newton's method for the heating in h; true once a round changes nothing any more. A point whose temperature lies where two of the
    // power laws of the losses meet, for they do not quite, keeps the one that it has once little changes
    const settle = (limit = most) => {
        for (let round = 0, change = Infinity; round < limit; round++) {
            look();
            for (let i = 0; i < n; i++) { // the losses for a pressure of 1 at the first foot, and what they and T change by with u
                if (change > 1e-3) { piece[i] = 0; while (T[i] > tops[piece[i]]) piece[i]++; }
                const law = piece[i];
                warmer[i] = 2 / 7 * T[i] / u[i];
                lost[i] = electrons * (share[i] / (particles * k * T[i])) ** 2 * chis[law] * T[i] ** alphas[law] * w[i];
                slope[i] = lost[i] * (alphas[law] - 2) / T[i] * warmer[i];
            }
            // u changes by x + y δ(ln p) + v δJ, p at the first foot, and the logarithm of the pressure by X + Y δ(ln p) + V δJ, less g and q
            // times what u changes by at the next point
            const half = J * enthalpy / 2;
            Y[0] = 1;
            for (let i = 1; i < last; i++) {
                const carried = (enthalpy * (T[i + 1] - T[i - 1]) + lift[i + 1] - lift[i - 1]) / 2; // away from the point, by a flow of 1
                const off = c[i + 1] * (u[i + 1] - u[i]) - c[i] * (u[i] - u[i - 1]) + h[i] * w[i] - p * p * lost[i] - J * carried;
                const below = i > 1 ? c[i] + half * warmer[i - 1] : 0, above = i < last - 1 ? c[i + 1] - half * warmer[i + 1] : 0, before = i > 1 ? fall[i] * warmer[i - 1] : 0, dense = -2 * p * p * lost[i];
                const mx = X[i - 1] + before * x[i - 1], my = Y[i - 1] + before * y[i - 1], mv = V[i - 1] + before * v[i - 1], own = fall[i] * warmer[i] - q[i - 1] - before * g[i - 1];
                const pivot = -c[i] - c[i + 1] - p * p * slope[i] - below * g[i - 1] + dense * own;
                g[i] = above / pivot;
                x[i] = (-off - below * x[i - 1] - dense * mx) / pivot;
                y[i] = (-below * y[i - 1] - dense * my) / pivot;
                v[i] = (carried - below * v[i - 1] - dense * mv) / pivot;
                X[i] = mx + own * x[i]; Y[i] = my + own * y[i]; V[i] = mv + own * v[i];
                q[i] = own * g[i];
            }
            for (let i = last - 2; i > 0; i--) { x[i] -= g[i] * x[i + 1]; y[i] -= g[i] * y[i + 1]; v[i] -= g[i] * v[i + 1]; }
            const end = fall[last] * warmer[last - 1], ex = X[last - 1] + end * x[last - 1], ey = Y[last - 1] + end * y[last - 1], ev = V[last - 1] + end * v[last - 1]; // the pressure at the second foot
            // both feet: what comes down at T₁ is what their transition regions take, and the flow's enthalpy over that at T₁ goes with it
            const take = [down / B[0], down * share[last] / B[last]], r = [J * hot / (take[0] * p), -J * hot / (take[1] * p)], [f1, f2] = r.map(climb);
            const over = [enthalpy * (T[1] - T1) / 2 + (lift[1] - lift[0]) / 2, enthalpy * (T[last - 1] - T1) / 2 + (lift[last - 1] - lift[last]) / 2];
            const off1 = c[1] * (u[1] - base) + h[0] * w[0] - p * p * lost[0] - take[0] * p * f1[0] - J * over[0], off2 = c[last] * (u[last - 1] - base) + h[last] * w[last] - p * p * lost[last] - take[1] * p * f2[0] + J * over[1];
            const d1 = c[1] - half * warmer[1], d2 = c[last] + half * warmer[last - 1];
            const a1 = -2 * p * p * lost[0] - take[0] * p * (f1[0] - r[0] * f1[1]), a11 = a1 + d1 * y[1], a12 = -over[0] - hot * f1[1] + d1 * v[1], b1 = -off1 - d1 * x[1];
            const a2 = -2 * p * p * lost[last] - take[1] * p * (f2[0] - r[1] * f2[1]), a21 = a2 * ey + d2 * y[last - 1], a22 = a2 * ev + over[1] + hot * f2[1] + d2 * v[last - 1], b2 = -off2 - a2 * ex - d2 * x[last - 1];
            const det = a11 * a22 - a12 * a21, dp = (b1 * a22 - b2 * a12) / det, dJ = (a11 * b2 - a21 * b1) / det; // (dp: over p)
            if (!Number.isFinite(dp + dJ)) return false;
            // no more of the step than leaves u and p positive
            const dq = ex + ey * dp + ev * dJ, was = share[last]; // (dq: what dp is, at the second foot)
            let part = Math.min(1, dp < 0 ? -0.5 / dp : 1 / dp, dq < 0 ? -0.5 / dq : 1 / dq);
            change = Math.max(Math.abs(dp), Math.abs(dq));
            for (let i = 1; i < last; i++) { const by = (x[i] + y[i] * dp + v[i] * dJ) / u[i]; change = Math.max(change, Math.abs(by)); part = Math.min(part, by < 0 ? -0.6 / by : 2 / by); }
            for (let i = 1; i < last; i++) u[i] += part * (x[i] + y[i] * dp + v[i] * dJ);
            look();
            p *= (1 + part * (dp + dq) / 2) * Math.sqrt(was / share[last]); // (by both feet alike, so that a line and its mirror image go the same way)
            J += part * dJ;
            if (change < close) return u.every(one => one > 0.3 * base);
        }
        return false;
    };

    // rough rounds without the flow: q follows from what is heated and lost along the way but for a constant, which brings both feet to T₁
    const rough = rounds => {
        for (let round = 0; round < rounds; round++) {
            look();
            let all = 0, sum = 0, one = 0;
            for (let i = 0; i < n; i++) { let q = 0; while (T[i] > tops[q]) q++; lost[i] = electrons * (share[i] / (particles * k * T[i])) ** 2 * chis[q] * T[i] ** alphas[q] * w[i]; all += lost[i]; }
            const feet = down * (1 / B[0] + share[last] / B[last]);
            p = Math.sqrt(p * 2 * heat / (feet + Math.sqrt(feet * feet + 4 * all * heat)));
            for (let i = 0, q = 0; i < last; i++) { q += h[i] * w[i] - p * p * lost[i]; x[i] = q; sum += q / c[i + 1]; one += 1 / c[i + 1]; } // (x: what runs from i to i + 1, u falling by it over c)
            for (let i = 1, to = base; i < last; i++) { to -= (x[i - 1] - sum / one) / c[i]; u[i] = u[i] ** 0.7 * Math.max(to, base) ** 0.3; }
        }
    };

    h.set(even);
    let reached = -1;
    if (from) { for (let i = 1; i < last; i++) u[i] = from.T[i] ** 3.5; p = from.pressure; J = from.flow; if (settle()) reached = 0; }
    for (let tries = 0; tries < 6 && reached < 0 && !from; tries++) {
        rough(12);
        const before = [p, J];
        kept.set(u);
        if (settle()) reached = 0; else { u.set(kept); [p, J] = before; }
    }
    // a line between very unequal feet may give it nothing to begin with, for the rough rounds know no flow: then from the line made even,
    // its field and its heights averaged with those of its mirror image, to the line itself step by step
    if (reached < 0 && !from && !made) {
        const at = q => ({ s, H, B: B.map((b, i) => b ** (0.5 + q / 2) * B[last - i] ** (0.5 - q / 2)), z: z.map((a, i) => a * (0.5 + q / 2) + z[last - i] * (0.5 - q / 2)) });
        let state = steadyLine(at(0), { ...options, evenly: true, made: true });
        for (let q = 0, by = 0.25; state.steady && by > 1e-3;) {
            const to = Math.min(1, q + by), next = steadyLine(at(to), { ...options, evenly: true, from: state });
            if (!next.steady) { by /= 2; continue; }
            state = next; q = to; by *= 1.5;
            if (q === 1) return evenly ? state : steadyLine(line, { ...options, from: state });
        }
    }
    // the flow at its fastest over the speed of sound, one way along the line or the other
    const speed = () => { look(); let top = 0; for (let i = 0; i < n; i++) top = Math.max(top, B[i] / (share[i] * p) * Math.sqrt(3 / 5 * particles * k * T[i] / mass)); return J * top; };
    // how far the temperature sags between two of its maxima, over the lesser of them (after look)
    const sagging = () => {
        let deep = 0;
        for (let i = last, right = 0; i >= 0; i--) { right = Math.max(right, T[i]); v[i] = right; }
        for (let i = 0, left = 0; i < n; i++) { left = Math.max(left, T[i]); deep = Math.max(deep, 1 - T[i] / Math.min(left, v[i])); }
        return deep;
    };
    // the heat brought to its places step by step, each a state near the last one: smooth steps take four to six rounds, leaps to other
    // states more; calm: the flow with the heat spread evenly, or, for that may happen to vanish, what feet so unlike ask for at the least
    const flowing = speed(), hollow = Math.max(sag, sagging()), calm = 1e-4 + Math.max(Math.abs(flowing), 0.02 * Math.abs(Math.log(B[0] / B[last]))), trail = [];
    for (let by = 1, fast = flowing; !evenly && reached >= 0 && reached < 1 && by > least;) {
        const before = [p, J], to = Math.min(1, reached + by), near = 3.5 * Math.min(Math.log1p(leap), 1.5 * Math.sqrt(to - reached));
        kept.set(u);
        for (let i = 0; i < n; i++) h[i] = even[i] + to * (H[i] - even[i]);
        const found = settle(7) && u.every((one, i) => Math.abs(Math.log(one / kept[i])) < near) ? speed() : NaN;
        if (Math.abs(found - fast) < gust && Math.abs(found) < Math.min(1, swell * calm) && sagging() <= hollow) { trail.push([reached, Float64Array.from(kept), before]); reached = to; fast = found; by *= 1.5; } else { u.set(kept); [p, J] = before; by /= 2; }
    }
    if (reached > 0 && reached < 1) { // (toward its end the state changes ever faster along the way: back a little, so that like lines come out alike)
        const end = [Float64Array.from(u), p, J], [, state, before] = trail.findLast(([at]) => at <= back * reached);
        u.set(state); [p, J] = before;
        for (let i = 0; i < n; i++) h[i] = even[i] + back * reached * (H[i] - even[i]);
        if (settle()) reached *= back; else { u.set(end[0]); [, p, J] = end; }
    }
    const mach = Math.abs(speed()), pressure = Float64Array.from(share, v => v * p), density = Float64Array.from(pressure, (v, i) => v / (particles * k * T[i]));
    return { steady: reached === (evenly ? 0 : 1), reached, T: Float64Array.from(T), p: pressure, n: density, pressure: p, flow: J, mach, flux };
};
