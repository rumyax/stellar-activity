import { random } from './random.js';

// The flux that emerges: bipolar regions drawn at random from the statistics of the solar cycle. A cycle starts every `period`
// years and they overlap; the emergence rate of a cycle rises and falls as t³ / (exp(t² / b²) − 0.71), t in months from its start,
// its maximum 1.08 b after it (Hathaway, Wilson & Reichmann 1994). Regions emerge in two belts that drift toward the equator as
// 28° exp(−t / 90 months) (Hathaway 2011) and narrow as they go. Their fluxes follow a log-normal law cut off among the largest; the
// poles stand the farther apart the more flux there is, with much scatter; the line between them is tilted toward the equator by Joy's
// law, with a scatter smaller for the bigger regions but with long tails; the leading polarity is opposite in the two hemispheres and
// changes from one cycle to the next (Hale's law): in the north it has the sign `north` in the cycles 0, 2, 4… A few regions go against
// it, a population of its own with tilts twice as wide about the same direction. And regions come in nests: a share of them where another of the same cycle has
// come up within the last rotations.
//
// The laws are those of cycle 24, on the scale of HMI: the fluxes and their number of the 1072 regions of Yeates (2024), the separations
// and tilts of Nogueira et al. (2026) and Lemerle, Charbonneau & Carignan-Dugas (2015), the regions against Hale's law of Muñoz-Jaramillo
// et al. (2021), the nests as counted by the criterion of the works that count them, 30–45% of the regions of a cycle against 36% in
// cycle 24.
//
// cycles: { period (years), scale (b, months), regions (in a cycle) }; regions: { latitude: { start, efold (months), spread, least }
// — the belt's middle start · exp(−t / efold) degrees, its width spread · middle + least; flux: { middle, spread, taper, least } — of one
// polarity: log₁₀ Φ normal about `middle` with `spread`, kept if over `least` (Mx) and with the probability exp(−Φ / taper);
// separation: { at, from, scatter } — at · log₁₀(Φ / from) degrees between the poles, times exp(scatter · N(0, 1)); tilt: { joy, scatter:
// [a, b], freedom } — joy · sin λ degrees plus a + b · (Φ / 10²¹ Mx)^(−0.54) times Student's t with that many degrees of freedom; against:
// { share, middle, narrow } — the regions against Hale's law, tilted by a von Mises law about `middle` degrees with κ = `narrow`; nests:
// { share, days, apart: [a, b] } — that share of the regions comes up beside one drawn from the last `days` of the cycle, a and b degrees
// (rms) off in latitude and longitude from where it is by then; growth: { at, power } — a region comes up over at · (Φ / 10²² Mx)^power
// days (null: at once) }; drift(latitude): the rotation in the frame, radians a day
export const emergence = ({ period, scale, regions }, { latitude: belt, flux, separation, tilt, against, nests, growth }, north, seed, drift = () => 0) => {
    const rng = random(seed), month = 30.4375, length = period * 365.25, rad = Math.PI / 180;
    const shape = t => t > 0 ? t ** 3 / (Math.exp((t / scale) ** 2) - 0.71) : 0; // t in months
    let integral = 0;
    for (let t = 0.05; t < 10 * scale; t += 0.1) integral += shape(t) * 0.1 * month; // in days
    const rateOf = (n, t) => regions * shape((t - n * length) / month) / integral; // regions a day of cycle n at day t

    // the cycles active at day t with their rates
    const active = t => {
        const out = [];
        for (let n = Math.max(0, Math.floor(t / length) - 2); n * length <= t; n++) out.push([n, rateOf(n, t)]);
        return out;
    };
    const rate = t => active(t).reduce((sum, [, r]) => sum + r, 0);

    const poisson = mean => { // Knuth's method, fine for the few regions a day
        let k = 0, p = Math.exp(-mean), s = p;
        for (const u = rng.uniform(); u > s; s += p) p *= mean / ++k;
        return k;
    };
    const drawFlux = () => {
        for (;;) {
            const value = 10 ** (flux.middle + flux.spread * rng.normal());
            if (value > flux.least && rng.uniform() < Math.exp(-value / flux.taper)) return value;
        }
    };
    const within = draw => { let angle; do angle = draw(); while (Math.abs(angle) >= 90); return angle; }; // a tilt over 90° is the other polarity ahead
    const vonMises = () => { for (;;) { const angle = Math.PI * (2 * rng.uniform() - 1); if (rng.uniform() < Math.exp(against.narrow * (Math.cos(angle) - 1))) return against.middle + angle / rad; } };
    let recent = [], count = 0; // the regions of the last `nests.days`, and how many there have been

    // the regions emerging within (t, t + dt] days, each tagged with its cycle and the day it emerges
    const draw = (t, dt) => {
        const cycles = active(t + dt / 2), total = cycles.reduce((sum, [, r]) => sum + r, 0), out = [];
        for (let k = poisson(total * dt); k > 0; k--) {
            let pick = rng.uniform() * total, [n] = cycles[0];
            for (const [m, r] of cycles) if ((pick -= r) <= 0) { n = m; break; }
            const age = (t + rng.uniform() * dt - n * length) / month, day = n * length + age * month, middle = belt.start * Math.exp(-age / belt.efold), width = belt.spread * middle + belt.least;
            const nest = nests && rng.uniform() < nests.share ? recent.filter(r => r.cycle === n && r.day > day - nests.days) : [];
            let lat, hemisphere = rng.uniform() < 0.5 ? 1 : -1, longitude = 2 * Math.PI * rng.uniform();
            if (nest.length) {
                const beside = nest[Math.floor(rng.uniform() * nest.length)], place = Math.abs(beside.latitude) / rad;
                do lat = place + nests.apart[0] * rng.normal(); while (lat < 1);
                hemisphere = Math.sign(beside.latitude);
                longitude = beside.longitude + drift(beside.latitude) * (day - beside.day) + nests.apart[1] * rng.normal() * rad / Math.cos(beside.latitude);
            } else do lat = middle + width * rng.normal(); while (lat < 1);
            const size = drawFlux(), odd = against && rng.uniform() < against.share, wide = tilt.scatter[0] + tilt.scatter[1] * (size / 1e21) ** (-1 / (0.8 * Math.LN10));
            out.push({
                number: count++, cycle: n, day, flux: size,
                latitude: hemisphere * lat * rad, longitude: (longitude % (2 * Math.PI) + 2 * Math.PI) % (2 * Math.PI),
                separation: separation.at * Math.log10(size / separation.from) * Math.exp(separation.scatter * rng.normal()) * rad,
                tilt: within(odd ? vonMises : () => tilt.joy * Math.sin(lat * rad) + wide * rng.student(tilt.freedom)) * rad,
                leading: north * hemisphere * (n % 2 ? -1 : 1) * (odd ? -1 : 1), grows: growth ? growth.at * (size / 1e22) ** growth.power : 0
            });
            recent.push(out.at(-1));
        }
        if (nests) recent = recent.filter(r => r.day > t - nests.days);
        return out;
    };

    // the maximum of cycle n, in days
    const maximum = n => n * length + 1.0817 * scale * month;
    return { draw, rate, maximum, length };
};
