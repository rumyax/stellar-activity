import { random } from './random.js';

// The flux that emerges: bipolar regions drawn at random from the statistics of the solar cycle. A cycle starts every `period`
// years and they overlap; the emergence rate of a cycle rises and falls as t³ / (exp(t² / b²) − 0.71), t in months from its start,
// its maximum 1.08 b after it (Hathaway, Wilson & Reichmann 1994). Regions emerge in two belts that drift toward the equator as
// 28° exp(−t / 90 months) (Hathaway 2011) and narrow as they go; their fluxes follow a power law; the line between the polarities
// is tilted toward the equator by Joy's law with a random scatter, smaller for the bigger regions, as observed; the leading
// polarity is opposite in the two hemispheres and changes from one cycle to the next (Hale's law): in the north it has the sign
// `north` in the cycles 0, 2, 4…
//
// cycles: { period (years), scale (b, months), regions (in a cycle) }; regions: { latitude: { start, efold (months), spread, least }
// — the belt's middle start · exp(−t / efold) degrees, its width spread · middle + least; flux: { range: [Mx, Mx] of one polarity,
// index of dN/dΦ ∝ Φ^−index }, separation: { at, power } — at · (Φ / 10²² Mx)^power degrees between the polarities; joy, scatter —
// the tilt joy · √λ degrees, λ in degrees, plus a normal scatter of scatter · (Φ / 10²¹ Mx)^−¼ degrees }
export const emergence = ({ period, scale, regions }, { latitude: belt, flux: { range: [low, high], index }, separation, joy, scatter }, north, seed) => {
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
    const powerLaw = () => {
        const a = low ** (1 - index), b = high ** (1 - index);
        return (a + (b - a) * rng.uniform()) ** (1 / (1 - index));
    };

    // the regions emerging within (t, t + dt] days, each tagged with its cycle and the day it emerges
    const draw = (t, dt) => {
        const cycles = active(t + dt / 2), total = cycles.reduce((sum, [, r]) => sum + r, 0), out = [];
        for (let k = poisson(total * dt); k > 0; k--) {
            let pick = rng.uniform() * total, [n] = cycles[0];
            for (const [m, r] of cycles) if ((pick -= r) <= 0) { n = m; break; }
            const age = (t + rng.uniform() * dt - n * length) / month, middle = belt.start * Math.exp(-age / belt.efold), width = belt.spread * middle + belt.least;
            let lat;
            do lat = middle + width * rng.normal(); while (lat < 1);
            const hemisphere = rng.uniform() < 0.5 ? 1 : -1, flux = powerLaw();
            out.push({
                cycle: n, day: n * length + age * month, flux,
                latitude: hemisphere * lat * rad, longitude: 2 * Math.PI * rng.uniform(),
                separation: separation.at * (flux / 1e22) ** separation.power * rad,
                tilt: (joy * Math.sqrt(lat) + scatter * (flux / 1e21) ** -0.25 * rng.normal()) * rad,
                leading: north * hemisphere * (n % 2 ? -1 : 1)
            });
        }
        return out;
    };

    // the maximum of cycle n, in days
    const maximum = n => n * length + 1.0817 * scale * month;
    return { draw, rate, maximum, length };
};
