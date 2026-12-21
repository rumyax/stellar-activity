import { emergence } from './emergence.js';
import { spotting } from './spots.js';
import { loadStar } from './star.js';
import { surface } from './surface.js';

// The photosphere over the cycles, as stage 1 runs it and the later stages take it: the flux transport fed by the emerging regions,
// with their spots, from a dipole. The same config and seed give the same Sun. step(t) advances it from day t by config.surface.step
// days and returns the regions born in that step
export const photosphere = config => {
    const s = config.surface, star = loadStar(config.star.profile, config.star), model = surface(star, s), { sphere, field } = model;
    const cycles = emergence(s.cycles, s.regions, Math.sign(s.initial) || 1, s.seed), spots = spotting(s.spots, star);
    for (let j = 0; j < sphere.nTheta; j++) field.fill(s.initial * Math.cos(sphere.theta[j]), j * sphere.nPhi, (j + 1) * sphere.nPhi);

    // each region born comes back with the middles of its two patches (`poles`) and their width (radians)
    const step = t => {
        model.advance();
        const born = cycles.draw(t, s.step);
        for (const region of born) {
            region.width = Math.max(s.regions.patch * region.separation, sphere.dTheta);
            region.poles = model.addRegion(region);
            spots.add(region, region.poles, region.day);
        }
        spots.prune(t + s.step);
        return born;
    };

    // the first reported day (after the cycle of spin-up) and the end, in days
    return { star, model, sphere, field, cycles, spots, step, first: cycles.length, end: (s.cycles.count + 1) * cycles.length };
};
