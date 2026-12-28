import { separation } from './sphere.js';

// Sunspots, for the views in white light. A region gets a leading and a following spot at its two polarities, with areas in proportion
// to its flux: 3.4·10¹⁹ Mx of both polarities in a millionth of the hemisphere (MSH), the 4.7·10¹⁹ of Muñoz-Jaramillo et al. (2015) on
// the scale of MDI, whose fluxes are 1.36 times those of HMI. The area grows with the flux of the region while that comes up and then
// shrinks at a constant rate (a group loses 30–50 MSH a day), so big spots live for weeks. A spot rides with the rotation of its
// latitude. Umbra 0.25 of the photosphere within 0.45 of the radius, penumbra 0.75 out to it

const umbra = 0.25, penumbra = 0.75;

// flux: of both polarities in a MSH of spots (Mx); following: the area of the following spot over the leading one's; decay: MSH a day
// of either spot
export const spotting = ({ flux, following, decay }, { omega, frame }) => {
    const spots = [];

    // a spot of `area` MSH born on `day` at latitude and longitude (radians, in the frame), full-grown after `grows` days
    const place = (latitude, longitude, area, day, grows = 0) => spots.push({ theta: Math.PI / 2 - latitude, longitude, born: day, area, grows, drift: omega(latitude) - frame });

    // the spots of a region, the leading one first; stand(pair, poles, t): where its two polarities have brought them by day t
    const add = (region, day) => {
        const area = 2 * region.flux / flux / (1 + following);
        return [area, following * area].map(size => spots[place(region.latitude, region.longitude, size, day, region.grows) - 1]);
    };
    const stand = (pair, poles, t) => pair.forEach((spot, n) => { const { latitude, longitude } = poles[n], drift = omega(latitude) - frame; Object.assign(spot, { theta: Math.PI / 2 - latitude, drift, longitude: longitude - drift * (t - spot.born) * 86400 }); });

    // drops the spots gone by day t; the area of a spot then
    const prune = t => {
        for (let n = spots.length - 1; n >= 0; n--) if (t > spots[n].born + spots[n].grows && !areaOf(spots[n], t)) spots.splice(n, 1);
    };
    const areaOf = ({ area, born, grows }, t) => t < born + grows ? area * (1 - (1 - Math.max(t - born, 0) / grows) ** 1.5) : Math.max(area - decay * (t - born - grows), 0);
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

    return { place, add, stand, prune, total, paint, count: () => spots.length };
};
