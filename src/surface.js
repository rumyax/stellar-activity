import { day } from './constants.js';
import { fft } from './fft.js';
import { separation, sphereGrid } from './sphere.js';

// Flux transport on the surface: the radial field B(θ, φ, t), carried by the differential rotation and the meridional flow, spread
// by the random walk of the supergranules, fed by emerging regions (Leighton 1964; Wang, Nash & Sheeley 1989; Jiang et al. 2014):
//
//   ∂B/∂t = −(Ω − Ω_frame) ∂B/∂φ − (1/R sin θ) ∂(v sin θ B)/∂θ + η ∇²B − B/τ
//
// No coefficient depends on φ, so the Fourier modes along a ring go separately. A step is split in three (Strang): half a step of
// the θ part — the meridional flow and the diffusion across latitudes, finite volumes, Crank–Nicolson, one tridiagonal system for
// every column — then a whole step of the φ part, exact for each mode m of each ring: the rotation turns it by m (Ω − Ω_frame) Δt and
// the diffusion along the ring damps it by exp(−η m² Δt / R² sin²θ), so the small cells at the poles set no limit on the step; then
// the other half of the θ part. The fluxes through the poles vanish with sin θ, so the net flux stays zero to round-off.
//
// grid: [rows of colatitude, columns of longitude], the columns a power of two; step in days; diffusion η in km²/s; flow: the
// poleward speed v₀ in m/s of v = v₀ sin(π λ / cutoff) and the cutoff latitude in degrees, beyond which it stops; decay τ in years,
// 0 for none
// the meridional flow (cm/s) at colatitude θ, along θ (southward positive, so poleward in both hemispheres): speed (m/s) times
// sin(π λ / cutoff) within the cutoff latitude, nothing beyond
export const meridionalFlow = ({ speed, cutoff }) => {
    const reach = cutoff * Math.PI / 180;
    return th => {
        const latitude = Math.PI / 2 - th;
        return Math.abs(latitude) < reach ? -speed * 100 * Math.sin(Math.PI * latitude / reach) : 0;
    };
};

export const surface = ({ R, omega, frame }, { grid: [nTheta, nPhi], step, diffusion, flow: { speed, cutoff }, decay = 0 }) => {
    if (nTheta % 2) throw new Error('the rows of the surface grid must be even in number');
    const sphere = sphereGrid(nTheta, nPhi), { dTheta, dPhi, theta, area } = sphere, cells = sphere.cells, half = nPhi / 2;
    const field = new Float64Array(cells), work = new Float64Array(cells), dt = step * day, eta = diffusion * 1e10, R2 = R * R;
    const faceSin = Float64Array.from({ length: nTheta + 1 }, (_, i) => i === 0 || i === nTheta ? 0 : Math.sin(i * dTheta));
    const strip = Float64Array.from(area, a => a / dPhi); // ∫ sin θ dθ over a row
    const flowAt = meridionalFlow({ speed, cutoff });

    // the θ operator L as a tridiagonal matrix: lower, diagonal, upper of each row
    const lower = new Float64Array(nTheta), diagonal = new Float64Array(nTheta), upper = new Float64Array(nTheta);
    for (let j = 0; j < nTheta; j++) {
        const D0 = eta * faceSin[j] / (R2 * dTheta), D1 = eta * faceSin[j + 1] / (R2 * dTheta); // diffusion through the faces above and below
        const A0 = flowAt(j * dTheta) * faceSin[j] / R, A1 = flowAt((j + 1) * dTheta) * faceSin[j + 1] / R; // advection, centered
        lower[j] = (D0 + A0 / 2) / strip[j];
        upper[j] = (D1 - A1 / 2) / strip[j];
        diagonal[j] = (-D0 - D1 + A0 / 2 - A1 / 2) / strip[j];
    }

    // Crank–Nicolson over half a step, (1 − τL) B' = (1 + τL) B with τ = Δt/4, by the Thomas algorithm with its factors kept
    const tau = dt / 4, shrink = new Float64Array(nTheta), inverse = new Float64Array(nTheta);
    for (let j = 0; j < nTheta; j++) {
        inverse[j] = 1 / (1 - tau * diagonal[j] + (j ? tau * lower[j] * shrink[j - 1] : 0));
        shrink[j] = -tau * upper[j] * inverse[j];
    }
    const across = () => {
        for (let j = 0; j < nTheta; j++) {
            const row = j * nPhi, up = row - nPhi, down = row + nPhi, l = tau * lower[j], d = tau * diagonal[j], u = tau * upper[j];
            for (let i = 0; i < nPhi; i++) {
                let rhs = field[row + i] * (1 + d);
                if (j > 0) rhs += l * field[up + i];
                if (j < nTheta - 1) rhs += u * field[down + i];
                work[row + i] = (j > 0 ? rhs + tau * lower[j] * work[up + i] : rhs) * inverse[j];
            }
        }
        for (let i = 0; i < nPhi; i++) field[(nTheta - 1) * nPhi + i] = work[(nTheta - 1) * nPhi + i];
        for (let j = nTheta - 2; j >= 0; j--) {
            const row = j * nPhi, down = row + nPhi;
            for (let i = 0; i < nPhi; i++) field[row + i] = work[row + i] - shrink[j] * field[down + i];
        }
    };

    // the factor of each mode m = 0…n/2 of each ring over a step: rotation, diffusion along the ring, decay; the Nyquist mode is dropped
    const factorRe = new Float64Array(nTheta * (half + 1)), factorIm = new Float64Array(nTheta * (half + 1));
    for (let j = 0; j < nTheta; j++) {
        const shift = (omega(Math.PI / 2 - theta[j]) - frame) * dt, s2 = Math.sin(theta[j]) ** 2;
        for (let m = 0; m <= half; m++) {
            const damping = m === half ? 0 : Math.exp(-eta * m * m * dt / (R2 * s2) - (decay ? dt / (decay * 3.15576e7) : 0));
            factorRe[j * (half + 1) + m] = damping * Math.cos(m * shift);
            factorIm[j * (half + 1) + m] = -damping * Math.sin(m * shift);
        }
    }

    // two real rings in one complex transform: ring j as the real part, ring j + 1 as the imaginary part
    const transform = fft(nPhi), re = new Float64Array(nPhi), im = new Float64Array(nPhi);
    const along = () => {
        for (let j = 0; j < nTheta; j += 2) {
            const a = j * nPhi, b = a + nPhi, fa = j * (half + 1), fb = fa + half + 1;
            re.set(field.subarray(a, a + nPhi));
            im.set(field.subarray(b, b + nPhi));
            transform.forward(re, im);
            re[0] *= factorRe[fa];
            im[0] *= factorRe[fb];
            re[half] = im[half] = 0;
            for (let k = 1; k < half; k++) {
                const q = nPhi - k, zr = re[k], zi = im[k], wr = re[q], wi = im[q];
                const xr = (zr + wr) / 2, xi = (zi - wi) / 2, yr = (zi + wi) / 2, yi = (wr - zr) / 2; // the spectra of the two rings at m = k
                const pr = xr * factorRe[fa + k] - xi * factorIm[fa + k], pi = xr * factorIm[fa + k] + xi * factorRe[fa + k];
                const sr = yr * factorRe[fb + k] - yi * factorIm[fb + k], si = yr * factorIm[fb + k] + yi * factorRe[fb + k];
                re[k] = pr - si; im[k] = pi + sr; // P + iS at m = k, conj(P) + i conj(S) at m = −k
                re[q] = pr + si; im[q] = sr - pi;
            }
            transform.inverse(re, im);
            field.set(re, a);
            field.set(im, b);
        }
    };

    const advance = () => {
        across();
        along();
        across();
    };

    // a bipolar region: two Gaussian patches of ± flux (Mx; or of `patch`, if it is given) a separation apart (radians), the line between them tilted by `tilt`
    // from the east–west toward the equator, the leading one (the western) of the sign `leading`. Each patch is scaled on the grid
    // to carry its flux exactly, so the region adds no net flux. `share` times the region goes into the map (this field, or another
    // of the same grid). Returns the middles of the two patches (`poles`)
    const poles = ({ latitude, longitude, separation: d, tilt, leading }) => {
        const toward = latitude >= 0 ? -1 : 1, ahead = 0.5 * d * Math.cos(tilt), north = 0.5 * d * Math.sin(tilt) * toward;
        return [
            { latitude: latitude + north, longitude: longitude + ahead / Math.cos(latitude), sign: leading },
            { latitude: latitude - north, longitude: longitude - ahead / Math.cos(latitude), sign: -leading }
        ];
    };
    const addRegion = (region, share = 1, map = field) => {
        const { flux, patch = flux, width } = region, middles = poles(region);
        for (const pole of middles) {
            const th = Math.PI / 2 - pole.latitude, cut = 4 * width, cells = [];
            const j0 = Math.max(0, Math.floor((th - cut) / dTheta)), j1 = Math.min(nTheta - 1, Math.floor((th + cut) / dTheta));
            let total = 0;
            for (let j = j0; j <= j1; j++) {
                const wide = Math.min(Math.PI, cut / Math.max(Math.sin(theta[j]), 1e-6)), i0 = Math.floor((pole.longitude - wide) / dPhi), i1 = Math.ceil((pole.longitude + wide) / dPhi);
                for (let i = i0; i <= i1 && i < i0 + nPhi; i++) {
                    const column = ((i % nPhi) + nPhi) % nPhi, delta = separation(theta[j], sphere.phi[column], th, pole.longitude);
                    if (delta > cut) continue;
                    const g = Math.exp(-0.5 * (delta / width) ** 2);
                    cells.push(j * nPhi + column, g);
                    total += g * area[j];
                }
            }
            const peak = share * pole.sign * patch / (R2 * total);
            for (let n = 0; n < cells.length; n += 2) map[cells[n]] += peak * cells[n + 1];
        }
        return middles;
    };

    // measures of the field: the mean B poleward of a latitude (radians, negative for the south), the axial dipole
    // D = (3/4π) ∫ B cos θ dΩ, the unsigned and the net flux (Mx), the mean over each ring into `out`
    const cap = edge => {
        const north = edge > 0, bound = Math.PI / 2 - Math.abs(edge); // the colatitude of the edge from the pole of the cap
        let sum = 0, weight = 0;
        for (let j = 0; j < nTheta; j++) {
            const top = north ? j * dTheta : Math.PI - (j + 1) * dTheta, bottom = top + dTheta; // the row's faces counted from that pole
            if (top >= bound) continue;
            const share = (Math.cos(top) - Math.cos(Math.min(bottom, bound))) / (Math.cos(top) - Math.cos(bottom)); // of the row inside
            let ring = 0;
            for (let i = 0, row = j * nPhi; i < nPhi; i++) ring += field[row + i];
            sum += ring * area[j] * share;
            weight += nPhi * area[j] * share;
        }
        return sum / weight;
    };
    const moment = Float64Array.from({ length: nTheta }, (_, j) => (faceSin[j + 1] ** 2 - faceSin[j] ** 2) / 2); // ∫ cos θ sin θ dθ over a row
    const dipole = () => {
        let sum = 0;
        for (let j = 0; j < nTheta; j++) for (let i = 0, row = j * nPhi; i < nPhi; i++) sum += field[row + i] * moment[j] * dPhi;
        return 3 * sum / (4 * Math.PI);
    };
    const flux = () => {
        let unsigned = 0, net = 0;
        for (let j = 0; j < nTheta; j++) for (let i = 0, row = j * nPhi; i < nPhi; i++) {
            unsigned += Math.abs(field[row + i]) * area[j];
            net += field[row + i] * area[j];
        }
        return { unsigned: unsigned * R2, net: net * R2 };
    };
    const zonal = out => {
        for (let j = 0; j < nTheta; j++) {
            let sum = 0;
            for (let i = 0, row = j * nPhi; i < nPhi; i++) sum += field[row + i];
            out[j] = sum / nPhi;
        }
        return out;
    };

    return { sphere, field, advance, poles, addRegion, cap, dipole, flux, zonal, dt };
};
