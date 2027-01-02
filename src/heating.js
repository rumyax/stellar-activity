import { Mm } from './constants.js';

// The heating of the corona, one law for every link of the chain (config.json `heating`; where its numbers come from and what they
// leave open: docs/architecture.md, "The heating"). What shakes and braids the field at its feet sends energy up a line in proportion
// to its flux, so that through a unit of area at a foot of the field B there goes
//
//   F = c (B + B₀),
//
// B₀ standing for the network, the small-scale field that the smooth maps of this model do not hold. It is left behind along the
// line, evenly for each Mx but for the e-folding length λ from its foot, as waves that die out would leave it (Sokolov et al. 2013),
// so that a volume gets the more the stronger the field is there: low down where the field falls steeply, as over active regions,
// nearly evenly where it hardly falls and the line is not much longer than λ:
//
//   H(s) = B(s) Σ over the feet of F/B_foot · e^{−x/λ} / λ(1 − e^{−L/λ}), x the way from that foot, L the length of the line.
//
// All that comes up a closed line stays in it, however short or long it is. Along an open one there is nothing to meet that would stop
// the waves, and λ is a good part of the radius of the Sun.

// The lines of the global field come down at a slant: on its cells, wider than the network by far, the field at the photosphere is
// what is left of it on average. On the Sun what feeds a line stands upright there, and the line takes the heat of all the surface that
// its flux comes out of. So the foot of such a line gets the flux density through the surface, |B_r|, and with it the width of that
// surface, and the line has the width of its own field a few Mm higher: the logarithm of the one over the other falls off e-fold in
// `rise` (cm). Over the lowest `hold` (cm) it keeps the width of the foot, for there TRAC spreads the transition region of the tubes of
// stage 4: in a tube that narrows on the way it would radiate from less of a surface than the real one, which is thin, and the corona
// would come out too dense, by 3–15% on cells of 250 km at feet with |B_r| from 0.6 to 0.1 of |B|. L: the length of the line (cm),
// slanting: |B| at its two feet, through: |B_r| there, no less of it than a thousandth of |B| → the flux density that its heating and its
// section go by, at the way s from the first foot where the field is B
export const upright = (L, slanting, through, hold = 1.5 * Mm, rise = 5 * Mm) => {
    const share = s => Math.exp(-Math.max(0, s - hold) / rise), far = Math.min(share(L), 0.9), [d1, d2] = slanting.map((B, q) => -Math.log(Math.max(through[q] / B, 1e-3)));
    const first = (d1 - far * d2) / (1 - far * far), second = (d2 - far * d1) / (1 - far * far); // each foot feels what is left there of the other's
    return (s, B) => B * Math.exp(-first * share(s) - second * share(L - s));
};

// what it is, for the pages of the reports; slanted: whether its lines are those of the global field
export const described = ({ perFlux, network, within }, slanted = false) => `the one law of heating (${perFlux / 1e4}×10⁴ (B + ${network} G) erg cm⁻² s⁻¹ up a foot, B the ${slanted ? 'flux density through the surface' : 'field'} there, left behind over ${within} Mm)`;

// config.json's `heating`: perFlux c (erg s⁻¹ Mx⁻¹), network B₀ (G), within and open: λ of closed and of open lines (Mm); outward: what goes up
// an open line for each Mx, without the network, if it is not c (B + B₀). And a law of another kind, to hold this one against: with `follows`
// what comes up by the flux itself is left all along a closed line in proportion to B^follows for each Mx, as waves that follow the field
// leave it, and only the share of the network falls off from the feet, within `within` Mm
export const heating = ({ perFlux, network, within, open, outward = null, follows = null }) => {
    for (const [name, value] of Object.entries({ perFlux, network, within, open })) if (!Number.isFinite(value)) throw new Error(`the law of heating needs a number for ${name}, not ${value}`);
    const closedWay = within * Mm, openWay = open * Mm;
    // what a foot where the field is B (G) sends up its line for each Mx, erg s⁻¹
    const power = B => perFlux * (1 + network / B);
    // the share of it left behind per cm at the way x from the foot of a line of length L (cm), Infinity for an open one; over the line it adds up to 1
    const share = (x, L) => L < Infinity ? Math.exp(-x / closedWay) / (-closedWay * Math.expm1(-L / closedWay)) : Math.exp(-x / openWay) / openWay;
    // the heating (erg cm⁻³ s⁻¹) at a place with the field B (G), the ways x1 and x2 (cm) from it along its line to the feet, where the
    // fields are B1 and B2; Infinity for a way that comes to no foot. Sum: ∫ B^follows ds along the whole line, for a law that follows the field
    const rate = (B, x1, B1, x2, B2, sum = null) => x1 + x2 === Infinity && outward !== null ? B * outward * ((x1 < Infinity ? share(x1, Infinity) : 0) + (x2 < Infinity ? share(x2, Infinity) : 0))
        : follows !== null && x1 + x2 < Infinity ? B * perFlux * (2 * B ** follows / sum + network * (share(x1, x1 + x2) / B1 + share(x2, x1 + x2) / B2))
        : B * ((x1 < Infinity ? power(B1) * share(x1, x1 + x2) : 0) + (x2 < Infinity ? power(B2) * share(x2, x1 + x2) : 0));
    return {
        power, share, rate, numbers: { perFlux, network, within: closedWay, open: openWay, outward, follows },
        // along a whole closed line: at each of its points, s (cm) from the first foot, with the field B (G) there
        along: (s, B) => { const last = s.length - 1, L = s[last] - s[0]; let sum = 0; if (follows !== null) for (let i = 1; i <= last; i++) sum += (s[i] - s[i - 1]) / 2 * (B[i] ** follows + B[i - 1] ** follows); return Float64Array.from(s, (at, i) => rate(B[i], at - s[0], B[0], L - at + s[0], B[last], sum)); },
    };
};
