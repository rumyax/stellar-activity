import { day } from './constants.js';
import { emergence } from './emergence.js';
import { erf } from './erf.js';
import { spotting } from './spots.js';
import { loadStar } from './star.js';
import { meridionalFlow, surface } from './surface.js';

// The photosphere over the cycles, as stage 1 runs it and the later stages take it: the flux transport fed by the emerging regions,
// with their spots, from a dipole. The same config and seed give the same Sun. step(t) advances it from day t by config.surface.step
// days and returns the regions born in that step.
//
// A region does not come up at once. It takes `grows` days (emergence.js), its flux first rising fast and then ever slower, as
// 1 − (1 − x)^1.5 of the share x of that time (the mean of 36 regions of Švanda et al. 2025), while its poles move apart from
// `growth.from` Mm, or half of where they are to stand if that is less, by most of the way in the first half (as the 153 regions of
// Schunker et al. 2019). Until it is up it is a pair of patches that the flows carry along whole and the diffusion leaves alone, for
// the laws of its size are those of regions as they are seen at that time; then the transport takes it over
export const photosphere = config => {
    const s = config.surface, star = loadStar(config.star.profile, config.star), model = surface(star, s), { sphere, field } = model;
    const cycles = emergence(s.cycles, s.regions, Math.sign(s.initial) || 1, s.seed, latitude => (star.omega(latitude) - star.frame) * day), spots = spotting(s.spots, star), flow = meridionalFlow(s.flow);
    for (let j = 0; j < sphere.nTheta; j++) field.fill(s.initial * Math.cos(sphere.theta[j]), j * sphere.nPhi, (j + 1) * sphere.nPhi);

    // the region as it stands `age` days after it began to come up, where the flows have brought it `moved` days after. Its flux and its
    // separation are those that are seen. The inner edges of the two patches lie over each other and cancel, 4.5% of either at four widths
    // apart, so each patch holds that much more flux (`patch`), and their middles stand that much closer than what is left of them
    const stand = (region, age, moved = age) => {
        const { latitude, longitude, grows } = region, x = grows > 0 ? Math.min(age / grows, 1) : 1;
        const first = Math.min((s.regions.growth?.from ?? 0) * 1e8 / star.R, region.separation / 2), apart = x < 1 ? first + (region.separation - first) * (1 - Math.exp(-x / 0.6)) / (1 - Math.exp(-1 / 0.6)) : region.separation;
        const flux = region.flux * (1 - (1 - x) ** 1.5), wide = d => Math.max(s.regions.patch * d, sphere.dTheta), left = d => erf(d / (2 * Math.SQRT2 * wide(d))); // left: the share of a patch that does not cancel
        let between = apart;
        for (let n = 0; n < 30; n++) between = Math.max(apart * left(between), sphere.dTheta);
        const state = { ...region, flux, patch: flux / left(between), separation: between, width: wide(between),
            latitude: latitude - flow(Math.PI / 2 - latitude) / star.R * day * moved, longitude: longitude + (star.omega(latitude) - star.frame) * day * moved };
        state.poles = model.poles(state);
        return state;
    };

    // the regions still coming up, and what the last step brought of each: { region, was, from, to }, the region as it stood before the
    // step (null: not begun), the same moved to where it is now, and as it stands, each with the middles of its two patches (`poles`) and
    // their width (radians)
    let coming = [];
    const changes = [];
    const step = t => {
        for (const { region, now } of coming) if (now) model.addRegion(now, -1);
        model.advance();
        const born = cycles.draw(t, s.step), end = t + s.step;
        for (const region of born) coming.push({ region, now: null, pair: spots.add(region, region.day) });
        changes.length = 0;
        for (const item of coming) {
            const { region } = item, age = end - region.day;
            changes.push({ region, was: item.now, from: item.now && stand(region, age - s.step, age), to: item.now = stand(region, age) });
            model.addRegion(item.now);
            spots.stand(item.pair, item.now.poles, end);
        }
        coming = coming.filter(({ region }) => end - region.day < region.grows);
        spots.prune(end);
        return born;
    };

    // the first reported day (after the cycle of spin-up) and the end, in days
    return { star, model, sphere, field, cycles, spots, changes, step, first: cycles.length, end: (s.cycles.count + 1) * cycles.length };
};
