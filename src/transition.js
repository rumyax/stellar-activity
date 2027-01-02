import { k, mp } from './constants.js';
import { alphas, chis, tops } from './thread.js';

// The transition region between the chromosphere and the corona by its integral. It is some tens to hundreds of kilometers thick at rest,
// a few megameters where gas comes down through it in a weak field, has next to no inertia, and one pressure from end to end; so what
// comes down into it by conduction, what it radiates at that pressure and what the plasma carries through it keep a balance at every
// moment (Rosner, Tucker & Vaiana 1978; Klimchuk, Patsourakos & Cargill 2008). steady.js ends its lines on it. And the MHD core can stand
// a corona on it (`foot`, a boundary) whose cells are far too wide to hold a chromosphere and a transition region: the plasma goes up
// through it as fast as the heat allows that comes down beyond what is radiated, and down where too little comes (after the jump
// condition of Johnston, Hood, Cargill & De Moortel 2017)

export const T1 = 3e5, start = 2e4; // K: the temperature at its top, where the lines of steady.js and the cells of the core begin, and at its foot

// ∫ Λ √T dT from `start` to T, piece by piece of the power laws of the losses
export const radiated = T => {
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
// to there, d(y²)/dx = dg/dx + 2 r y; y at T₁, tabulated for r from −reach to reach. Beyond, f grows by what a gram takes up
// between `start` and T₁, and goes as 1/r where gas falls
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
    if (at >= last - 1) { const slope = 1 - start / T1; return [climbs[last - 1] + slope * (r - reach + fine), slope]; }
    const q = Math.min(Math.floor(at), last - 2), w = at - q, [a, b, c, d] = [-1, 0, 1, 2].map(o => climbs[q + o]), m = (c - a) / 2, n = (d - b) / 2, e = c - b;
    return [b + w * (m + w * (3 * e - 2 * m - n + w * (m + n - 2 * e))), (m + w * (2 * (3 * e - 2 * m - n) + 3 * w * (m + n - 2 * e))) / fine];
};

// `climb` turned over. z is what the region would radiate at rest over the heat q that comes down to its top, `passing` the enthalpy that
// goes up through it over q, and its slope: 0 at z = 1, 1.071 where next to all the heat lifts gas, and −0.481 z² where next to none comes.
// A fraction, within 1% of `climb` everywhere
export const fraction = [0.157442, 0.002646444, 1.071429, 0.3271432, 0.06878936];
const [a0, a1, a2, b0, b1] = fraction;
export const passing = z => {
    const A = a2 + z * (a1 + z * a0), B = 1 + z * (b1 + z * b0), y = (1 - z) * (1 + z), value = y * A / B;
    return [value, (y * (a1 + 2 * a0 * z) - 2 * z * A - value * (b1 + 2 * b0 * z)) / B];
};

// and the heat that it takes to lift r times what the region radiates at rest (r > 0), over that: 1/z for passing(z) = r z
export const lifting = r => { let z = 1 / (1 + 0.93 * r); for (let n = 0; n < 4; n++) { const [v, dv] = passing(z); z -= (v - r * z) / (dv - r); } return 1 / z; };

// The cell that stands on a foot is tens to hundreds of times thicker than the region under it, and in strong fields radiates more than
// goes on down. T^(7/2) climbs evenly from T₁ at the foot through T (K) in its middle, at one pressure; `halfway` gives by that the losses
// of the way s from the foot to the middle, h long, each weighed by the share of the way that lies above it, ∫ (1 − s/h) n²Λ ds/h,
// for so much they take off the heat that arrives, and what the whole cell radiates, both over n²Λ at the mean temperature: 1.1–1.5 and
// 1.3–1.47 at 0.5–1.5 MK. That is the first order. The losses bend the climb: by the exact balance of a cell at rest, where they take
// the part x of the heat q₀ that would come down without them, q₀ (1 − x − 0.45 x²) arrives and the cell radiates 1 + 0.65 x² times as
// much (`bend`), within 2% up to 1.6 MK in the middle of the cell, x ≤ 0.4; at 3–4 MK a fifth to a third more arrives than should
export const bend = [0.45, 0.65];
export const halfway = T => {
    const t = T / T1;
    if (t <= 1.02) return [0.5, 1];
    const U = t ** 3.5 - 1, top = (1 + 2 * U) ** (2 / 7);
    let low = 0, weighed = 0, all = 0, own = 0, from = 1;
    for (let q = 0; q < tops.length && from < top; q++) {
        const end = tops[q] / T1, chi = chis[q] * T1 ** alphas[q], sum = (to, p) => Math.abs(p) < 1e-9 ? Math.log(to / from) : (to ** p - from ** p) / p; // ∫ x^(p−1) dx, x = T/T₁
        if (end <= from) continue;
        if (from < t) { const to = Math.min(end, t); low += chi * sum(to, alphas[q] + 1.5); weighed += chi * sum(to, alphas[q] + 5); }
        all += chi * sum(Math.min(end, top), alphas[q] + 1.5);
        if (t > from && t <= end) own = chi * t ** (alphas[q] - 2);
        from = end;
    }
    return [3.5 / (U * U) * (t ** 3.5 * low - weighed) / own, 1.75 / U * all / own];
};

// Gas that falls has to cool on its way to the chromosphere, |J| c_p dT/ds = n²Λ, which takes a way ∝ |J|/p² ∫ T²/Λ dT from `start` up to
// its own temperature T (K, T₁ at the most). It is given the lower half of its cell for that: so it sinks at a finite rate where no heat
// comes down to hold it, and does not fall as into a void
export const sinking = T => { let sum = 0, from = start; for (let q = 0; q < tops.length && from < T; q++) { const to = Math.min(tops[q], T); if (to <= from) continue; sum += (to ** (3 - alphas[q]) - from ** (3 - alphas[q])) / (3 - alphas[q]) / chis[q]; from = to; } return sum; };
export const sinks = T => sinking(T1) / Math.max(sinking(Math.min(T, T1)), 1e-4 * sinking(T1)); // how much faster gas of T sinks than gas of T₁ at the same pressure

// the foot of a corona in the units of the core (units.js; conduction: { coefficient }) → { T (K), theta: p/ρ at its top, down: the
// heat that comes down into the region at rest, over its pressure, settle: the flux of mass at which gas of T₁ can cool its way down, for
// a pressure of 1 and a way of 1, hot: the enthalpy of a unit of mass at its top, slow: the pressure at which a
// flux of mass of 1 leaves it at its speed of sound }
export const foot = (units, coefficient = 1e-6, gamma = 5 / 3) => {
    const particles = 2 + 3 * units.helium, theta = T1 / units.temperature;
    return { T: T1, theta, settle: units.length * units.pressure ** 2 / (units.density * units.velocity) * units.ne * (gamma - 1) / gamma * mp * (1 + 4 * units.helium) / (particles * k) ** 3 / sinking(T1), down: Math.sqrt(2 * coefficient * units.ne * radiated(T1)) / (particles * k) / units.velocity, hot: gamma / (gamma - 1) * theta, slow: Math.sqrt(theta / gamma), gamma };
};
// the heat that reaches the region out of the cell above, and its slope, given what goes through: `rest` with nothing going through (below
// zero where the way loses more than comes down it), less by `warm` times the enthalpy at T₁ of what goes up, J h(T₁), for gas that comes
// up is warmed on its way to the middle of the cell and gas that falls brings as much along. `through`: that enthalpy over the heat where
// gas comes up, the enthalpy itself, below zero, where it falls
export const reaching = (rest, warm, through) => {
    if (through >= 0) { const all = Math.max(0, rest); return [all / (1 + warm * through), -all * warm / (1 + warm * through) ** 2]; }
    const q = rest - warm * through; return q > 0 ? [q, -warm] : [0, 0];
};
// how fast the gas goes behind a wave that takes it from the pressure pf to p, and the slope: a shock, or a rarefaction; and the pressure of
// gas (density r, sound c) at a wall that moves into it at w
const pushed = (r, pf, c, gamma, p) => {
    if (p >= pf) { const s = Math.sqrt(2 / ((gamma + 1) * r) / (p + (gamma - 1) / (gamma + 1) * pf)); return [(p - pf) * s, s * (1 - 0.5 * (p - pf) / (p + (gamma - 1) / (gamma + 1) * pf))]; }
    const x = (p / pf) ** ((gamma - 1) / (2 * gamma)); return [2 * c / (gamma - 1) * (x - 1), c / gamma * x / p];
};
const pressed = (r, pf, c, gamma, w) => { const g = (gamma + 1) / 4; return w > 0 ? pf + r * w * (g * w + Math.sqrt(g * g * w * w + c * c)) : pf * Math.max(0, 1 + (gamma - 1) / 2 * w / c) ** (2 * gamma / (gamma - 1)); };
// how gas (density r, pressure pf, sound c) that comes up at v streams out through a hole under it into nothing, or as fast as it can cool on
// its way down (`sink`, for a pressure of 1): the flux of mass J, below zero, what the momentum through the hole has over pf, and J/r, the speed
// that goes with the heat of the gas above (at the speed in the hole itself the gas has cooled by as much as it moves)
export const drain = (r, v, pf, c, sink, gamma) => {
    const star = Math.max(0, 2 / (gamma + 1) * (c - (gamma - 1) / 2 * v)), streams = -v >= c, x = star / c, J = streams ? r * v : -r * star * x ** (2 / (gamma - 1)), most = -sink * pf * pf;
    if (J < most) return [most, most * most / r, most / r];
    return streams ? [J, J * v, v] : [J, pf * (x ** (2 * gamma / (gamma - 1)) - 1) - J * star, J / r];
};
// What goes through a foot: the pressure p in the region, the flux of mass J that goes up (for a unit of area across the field), `through`
// (see `reaching`) and the most heat that the region takes, from the plasma at the foot of the corona, its density r, pressure pf, sound c
// and velocity u up the field, and the heat (`rest`, `warm`; `sink`: the most that can cool its way down, for a pressure of 1). The region
// keeps J hot = K q, K = passing(z), at the pressure p = z q/down, and the corona answers p with a wave, behind which it is taken to go at
// J/r: one equation with one root, sought in z where gas comes up and in p where it falls. No more falls than streams out into nothing.
// No more comes up than 2.35 r c, a bound found by trial that keeps thin hot cells from being overfilled within a step (2.35 times its own
// sound is about the fastest that evaporation can drive a gas, Fisher, Canfield & McClymont 1984); what heat the region then cannot take
// stays above. And the gas leaves the region no faster than its sound, however fast the corona draws away
export const surge = 2.35;
export const footing = ({ down, hot, slow, gamma }, r, u, pf, c, rest, warm, sink, rounds = 24) => {
    const least = 1e-4 * pf * down, R = Math.max(rest, least), bound = surge * r * c;
    if (u + pushed(r, pf, c, gamma, R / down)[0] <= 0) { // less heat comes than is radiated at the pressure by which nothing moves
        // The corona gives the more the lower p is, up to what streams out into nothing; that brings the heat q, and of q and p the region
        // takes the less the lower p is: one root, between no pressure and that at which nothing moves
        const star = 2 / (gamma + 1) * (c - (gamma - 1) / 2 * u), out = -u >= c ? -r * u : r * star * (star / c) ** (2 / (gamma - 1)); // (star: the sound where the gas reaches it)
        let lo = 0, hi = pressed(r, pf, c, gamma, -u), p = 0.7 * hi, J = 0;
        for (let n = 0; n <= rounds; n++) {
            const [w, dw] = pushed(r, pf, c, gamma, p), free = r * (u + w), given = Math.max(-out, Math.min(0, free)), dgiven = free < -out ? 0 : r * dw;
            const [heat, slope] = reaching(rest, warm, given * hot), q = Math.max(least, heat), dq = heat > least ? slope * hot * dgiven : 0, z = p * down / q, [K, dK] = passing(z);
            let taken = q * K / hot, dtaken = (dq * K + dK * (down - z * dq)) / hot;
            if (taken < -sink * p * p) { taken = -sink * p * p; dtaken = -2 * sink * p; } // (no faster than it cools)
            J = given;
            if (given > taken) hi = p; else lo = p;
            let next = p - (given - taken) / (dgiven - dtaken);
            if (Math.abs(next - p) < 1e-9 * p) break;
            if (!(next > lo && next < hi)) next = 0.5 * (lo + hi);
            p = next;
        }
        if (J <= -out) p = -u >= c ? pf : pf * (star / c) ** (2 * gamma / (gamma - 1));
        return [p, J, J * hot, Infinity];
    }
    let lo = 0, hi = 1, p, J, through; const first = Math.min(bound, 0.8 * R / ((1 + 0.8 * warm) * hot)); let z = Math.min(0.9, Math.max(pressed(r, pf, c, gamma, first / r - u), 1e-3 * pf) * down * (1 + 0.8 * warm) / R);
    for (let n = 0; ; n++) {
        const [v, dv] = passing(z), [q, dq] = reaching(R, warm, v), slope1 = (q + z * dq * dv) / down, dJ = (q + v * dq) * dv / hot;
        p = q * z / down; J = q * v / hot; through = v;
        if (n === rounds) break;
        const [w, dw] = pushed(r, pf, c, gamma, p), held = J > bound, off = r * (u + w) - Math.min(J, bound), slope = r * dw * slope1 - (held ? 0 : dJ);
        if (off > 0) hi = z; else lo = z;
        let next = z - off / slope;
        if (Math.abs(next - z) < 1e-9 * z) break;
        if (!(next > lo && next < hi)) next = 0.5 * (lo + hi);
        z = next;
    }
    let spends = Infinity;
    if (J > bound) { J = bound; p = pressed(r, pf, c, gamma, bound / r - u); const P = Math.max(p, J * slow) * down; spends = P * lifting(J * hot / P); through = J * hot / spends; }
    return [Math.max(p, J * slow), J, through, spends];
};
