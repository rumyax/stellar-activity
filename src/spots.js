import { separation } from './sphere.js';

// Sunspots, for the views in white light. A region strong enough gets a leading and a following spot at its two polarities, with
// areas in proportion to its flux (sunspots average ~1.5 kG, 4.6·10¹⁹ Mx in a millionth of the hemisphere, MSH), and the area
// shrinks at a constant rate (the Gnevyshev–Waldmeier rule, ~10 MSH a day), so big spots live for weeks. A spot rides with the
// rotation of its latitude. Umbra 0.25 of the photosphere within 0.45 of the radius, penumbra 0.75 out to it

const perMSH = 4.6e19, umbra = 0.25, penumbra = 0.75;

// threshold: the least flux (Mx) of a polarity with spots; share: of that flux in the leading spot; following: its area over the
// leading one's; decay: MSH a day
export const spotting = ({ threshold, share, following, decay }, { omega, frame }) => {
    const spots = [];

    // a spot of `area` MSH born on `day` at latitude and longitude (radians, in the frame)
    const place = (latitude, longitude, area, day) => spots.push({ theta: Math.PI / 2 - latitude, longitude, born: day, area, drift: omega(latitude) - frame });

    // the spots of a region at its two polarities, the leading one first
    const add = (region, poles, day) => {
        if (region.flux < threshold) return;
        const area = share * region.flux / perMSH;
        poles.forEach((pole, n) => place(pole.latitude, pole.longitude, n === 0 ? area : following * area, day));
    };

    // drops the spots gone by day t; the area of a spot then
    const prune = t => {
        for (let n = spots.length - 1; n >= 0; n--) if (spots[n].area - decay * (t - spots[n].born) <= 0) spots.splice(n, 1);
    };
    const areaOf = (spot, t) => Math.max(spot.area - decay * (t - spot.born), 0);
    const total = t => spots.reduce((sum, spot) => sum + areaOf(spot, t), 0);

    // the brightness over the quiet photosphere into a map on `sphere` at day t; the edges 5% of the radius wide
    const smooth = (edge, d, width) => Math.min(Math.max((d - edge) / width + 0.5, 0), 1);
    const paint = (map, sphere, t) => {
        const { nTheta, nPhi, dTheta, dPhi, theta, phi } = sphere;
        map.fill(1);
        for (const spot of spots) {
            const radius = Math.sqrt(2e-6 * areaOf(spot, t)); // radians: π ρ² = 2π · 10⁻⁶ A
            if (radius <= 0) continue;
            const lon = spot.longitude + spot.drift * (t - spot.born) * 86400, reach = 1.1 * radius;
            const j0 = Math.max(0, Math.floor((spot.theta - reach) / dTheta)), j1 = Math.min(nTheta - 1, Math.floor((spot.theta + reach) / dTheta));
            for (let j = j0; j <= j1; j++) {
                const wide = reach / Math.max(Math.sin(theta[j]), 1e-3), i0 = Math.floor((lon - wide) / dPhi), i1 = Math.ceil((lon + wide) / dPhi);
                for (let i = i0; i <= i1 && i < i0 + nPhi; i++) {
                    const column = ((i % nPhi) + nPhi) % nPhi, d = separation(theta[j], phi[column], spot.theta, lon) / radius;
                    if (d >= 1.1) continue;
                    const value = umbra + (penumbra - umbra) * smooth(0.45, d, 0.05) + (1 - penumbra) * smooth(1, d, 0.05);
                    if (value < map[j * nPhi + column]) map[j * nPhi + column] = value;
                }
            }
        }
    };

    return { place, add, prune, total, paint, count: () => spots.length };
};
