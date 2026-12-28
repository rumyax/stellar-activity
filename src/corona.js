import { tridiagonalEigen } from './eigen.js';
import { fft } from './fft.js';

// The potential field of the corona between the photosphere and a source surface, PFSS (Altschuler & Newkirk 1969; Schatten,
// Wilcox & Ness 1969): B = −∇Φ with ∇²Φ = 0, B_r given at the photosphere and Φ = 0 at the source surface, beyond which the field
// is radial. On the grid of the global magnetofrictional models (Yeates, Mackay & van Ballegooijen 2008; also pfsspy): cells
// uniform in ρ = ln r, s = cos θ (cells of equal area) and φ, Φ at the cell centers, each component of B on the faces across it.
// The discrete field is divergence-free and curl-free to round-off, and it will be the start and the reference of stage 3.
//
// The discrete Laplace equation separates: Fourier modes in φ; for each, the eigenvectors of the discrete angular operator in s
// (discrete spherical harmonics, even and odd about the equator, so two problems of half the size); for each of those, a radial
// difference equation with constant coefficients, solved by powers A^i, the discrete r^l and r^−(l+1). With the eigenvalue −λ:
//
//   e^(Δρ/2) (Φ_i+1 − Φ_i) − e^(−Δρ/2) (Φ_i − Φ_i−1) = λ Δρ sinh Δρ Φ_i
//
// grid: [cells in ln r, in s (even), in φ (a power of two)]; source: the radius of the source surface over R. Lengths in R, fields
// in the units of the photospheric B_r given. Rows of s run from the north pole, columns of φ from 0 westward, the way the star turns
export const corona = ({ grid: [nr, ns, np], source }) => {
    if (ns % 2) throw new Error('the cells in s must be even in number');
    const dr = Math.log(source) / nr, ds = 2 / ns, dp = 2 * Math.PI / np, half = ns / 2, modes = np / 2 + 1, layer = ns * np;
    const sFace = Float64Array.from({ length: ns + 1 }, (_, j) => 1 - j * ds), sin2Face = sFace.map(s => Math.max(1 - s * s, 0));
    const sCell = Float64Array.from({ length: ns }, (_, j) => 1 - (j + 0.5) * ds), sinCell = sCell.map(s => Math.sqrt(1 - s * s));
    const dTheta = Float64Array.from({ length: ns }, (_, j) => Math.acos(sFace[j + 1]) - Math.acos(sFace[j]));
    const rFace = Float64Array.from({ length: nr + 1 }, (_, i) => Math.exp(i * dr)), rCell = Float64Array.from({ length: nr }, (_, i) => Math.exp((i + 0.5) * dr));

    // the angular eigenvectors for each m, kept as their northern halves (h values each), even modes first, then odd
    const vectors = [], lambdas = new Float64Array(modes * ns);
    for (let m = 0; m < modes; m++) {
        const mu = (2 / dp * Math.sin(m * dp / 2)) ** 2, diagonal = new Float64Array(half), off = new Float64Array(half - 1);
        for (let j = 0; j < half; j++) diagonal[j] = -(sin2Face[j] + sin2Face[j + 1]) / (ds * ds) - mu * dTheta[j] / (sinCell[j] * ds);
        for (let j = 0; j < half - 1; j++) off[j] = sin2Face[j + 1] / (ds * ds);
        const across = sin2Face[half] / (ds * ds), store = new Float64Array(ns * half);
        [1, -1].forEach((parity, p) => {
            const d = Float64Array.from(diagonal);
            d[half - 1] += parity * across; // the mirror cell beyond the equator holds ±the same value
            const { values, vectors: z } = tridiagonalEigen(d, off);
            for (let n = 0; n < half; n++) {
                lambdas[m * ns + p * half + n] = -values[n];
                for (let j = 0; j < half; j++) store[(p * half + n) * half + j] = z[j * half + n] / Math.SQRT2;
            }
        });
        vectors.push(store);
    }

    // the radial solution of each mode for a unit B_r at the photosphere: Φ_i = C1 P^(i − nr + 1) + C2 M^i, i = −1…nr
    const P = new Float64Array(modes * ns), M = new Float64Array(modes * ns), C1 = new Float64Array(modes * ns), C2 = new Float64Array(modes * ns);
    const a = Math.exp(dr / 2), c = Math.exp(-dr / 2);
    for (let q = 0; q < modes * ns; q++) {
        if (lambdas[q] < 1e-9) continue; // the monopole: no net flux
        const b = a + c + lambdas[q] * dr * Math.sinh(dr), root = Math.sqrt(b * b - 4), plus = (b + root) / (2 * a), minus = (b - root) / (2 * a);
        const c2 = dr / ((1 / minus - 1) - (minus / plus) ** (nr - 1) * (minus + 1) * (1 / plus - 1) / (plus + 1));
        P[q] = plus; M[q] = minus; C2[q] = c2; C1[q] = -c2 * minus ** (nr - 1) * (minus + 1) / (plus + 1);
    }
    const radial = (q, i) => C1[q] * P[q] ** (i - nr + 1) + C2[q] * M[q] ** i;

    // the photospheric field projected on the modes: real and imaginary parts of each (m, mode)
    const transform = fft(np), re = new Float64Array(np), im = new Float64Array(np);
    const coefRe = new Float64Array(modes * ns), coefIm = new Float64Array(modes * ns);
    const spectrumRe = new Float64Array(ns * modes), spectrumIm = new Float64Array(ns * modes); // [j * modes + m]
    const solve = br => {
        for (let j = 0; j < ns; j++) {
            for (let k = 0; k < np; k++) { re[k] = br[j * np + k]; im[k] = 0; }
            transform.forward(re, im);
            for (let m = 0; m < modes; m++) { spectrumRe[j * modes + m] = re[m]; spectrumIm[j * modes + m] = im[m]; }
        }
        const even = new Float64Array(2 * half), odd = new Float64Array(2 * half);
        for (let m = 0; m < modes; m++) {
            for (let j = 0; j < half; j++) {
                const north = j * modes + m, south = (ns - 1 - j) * modes + m;
                even[2 * j] = spectrumRe[north] + spectrumRe[south]; even[2 * j + 1] = spectrumIm[north] + spectrumIm[south];
                odd[2 * j] = spectrumRe[north] - spectrumRe[south]; odd[2 * j + 1] = spectrumIm[north] - spectrumIm[south];
            }
            const store = vectors[m];
            for (let n = 0; n < ns; n++) {
                const data = n < half ? even : odd, base = n * half;
                let sr = 0, si = 0;
                for (let j = 0; j < half; j++) { sr += store[base + j] * data[2 * j]; si += store[base + j] * data[2 * j + 1]; }
                coefRe[m * ns + n] = sr;
                coefIm[m * ns + n] = si;
            }
        }
    };

    // the modes back on the angular grid, each projected coefficient times factor(q), real, into `out` (ns × np); `more` = { re, im,
    // factor }: those of another map added in
    const sumRe = new Float64Array(ns * modes), sumIm = new Float64Array(ns * modes), weightRe = new Float64Array(ns), weightIm = new Float64Array(ns);
    const reconstruct = (factor, out, more) => {
        for (let m = 0; m < modes; m++) {
            const store = vectors[m];
            for (let n = 0; n < ns; n++) {
                const q = m * ns + n, f = factor(q);
                weightRe[n] = coefRe[q] * f;
                weightIm[n] = coefIm[q] * f;
                if (more) { const g = more.factor(q); weightRe[n] += more.re[q] * g; weightIm[n] += more.im[q] * g; }
            }
            for (let j = 0; j < half; j++) {
                let er = 0, ei = 0, or = 0, oi = 0;
                for (let n = 0; n < half; n++) {
                    const ve = store[n * half + j], vo = store[(half + n) * half + j];
                    er += ve * weightRe[n]; ei += ve * weightIm[n];
                    or += vo * weightRe[half + n]; oi += vo * weightIm[half + n];
                }
                sumRe[j * modes + m] = er + or; sumIm[j * modes + m] = ei + oi;
                sumRe[(ns - 1 - j) * modes + m] = er - or; sumIm[(ns - 1 - j) * modes + m] = ei - oi;
            }
        }
        // two real rings per complex inverse transform, the negative frequencies by conjugate symmetry
        for (let j = 0; j < ns; j += 2) {
            for (let k = 0; k < np; k++) {
                const m = k <= np / 2 ? k : np - k, sign = k <= np / 2 ? 1 : -1, x = j * modes + m, y = (j + 1) * modes + m;
                re[k] = sumRe[x] - sign * sumIm[y];
                im[k] = sign * sumIm[x] + sumRe[y];
            }
            transform.inverse(re, im);
            out.set(re, j * np);
            out.set(im, (j + 1) * np);
        }
        return out;
    };

    // Φ at the cells of radial index i (−1…nr)
    const shell = (i, out) => reconstruct(q => P[q] ? radial(q, i) : 0, out);

    // the stream function χ of a photospheric map on the angular cells, B_r = −L χ with L the discrete angular Laplacian: the
    // horizontal vector potential of B_r is the curl of χ r̂ (stage 3 drives the corona with it). solve(br) must come first
    const stream = out => reconstruct(q => lambdas[q] > 1e-9 ? 1 / lambdas[q] : 0, out);

    // the whole field: Φ at every cell (with the ghost shells i = −1 and nr), then B on the faces by differences
    const phi = new Float64Array((nr + 2) * layer);
    const Br = new Float32Array((nr + 1) * layer), Bt = new Float32Array(nr * (ns + 1) * np), Bp = new Float32Array(nr * layer);
    const differences = () => {
        for (let i = 0; i <= nr; i++) { // B_r = −(1/r) ∂Φ/∂ρ on the faces across r
            const inner = i * layer, outer = (i + 1) * layer, f = -1 / (rFace[i] * dr);
            for (let n = 0; n < layer; n++) Br[i * layer + n] = f * (phi[outer + n] - phi[inner + n]);
        }
        for (let i = 0; i < nr; i++) {
            const cells = (i + 1) * layer;
            for (let j = 0; j <= ns; j++) { // B_θ = −(1/r) ∂Φ/∂θ = (sin θ / r) ∂Φ/∂s; none through the poles
                const row = (i * (ns + 1) + j) * np;
                if (j === 0 || j === ns) { Bt.fill(0, row, row + np); continue; }
                const f = -Math.sqrt(sin2Face[j]) / (rCell[i] * ds), above = cells + (j - 1) * np, below = cells + j * np;
                for (let k = 0; k < np; k++) Bt[row + k] = f * (phi[below + k] - phi[above + k]);
            }
            for (let j = 0; j < ns; j++) { // B_φ = −(1/r sin θ) ∂Φ/∂φ on the faces across φ, face k at the west edge of cell k
                const f = -1 / (rCell[i] * sinCell[j] * dp), row = cells + j * np, out = i * layer + j * np;
                for (let k = 0; k < np; k++) Bp[out + k] = f * (phi[row + k] - phi[row + (k + np - 1) % np]);
            }
        }
        return { Br, Bt, Bp };
    };
    const volume = () => {
        for (let i = -1; i <= nr; i++) shell(i, phi.subarray((i + 1) * layer, (i + 2) * layer));
        return differences();
    };

    // the potential field with B_r given on both boundaries (G, no net flux through either): the reference of the relative helicity of
    // a field with currents. It goes into the same arrays; the coefficients of solve are then those of the upper map
    const between = (lowerMap, upperMap) => {
        solve(lowerMap);
        const lowRe = Float64Array.from(coefRe), lowIm = Float64Array.from(coefIm), at = 1 / (rFace[0] * dr), over = 1 / (rFace[nr] * dr);
        solve(upperMap);
        // Φ_i of each mode for a unit B_r below and none above, and the other way round
        const pair = (q, i, b0, b1) => {
            const p = P[q], m = M[q], a1 = p ** -nr * (p - 1), a2 = 1 - 1 / m, c1 = p - 1, c2 = m ** (nr - 1) * (m - 1), det = a1 * c2 - a2 * c1, u0 = -b0 / at, u1 = -b1 / over;
            return ((u0 * c2 - u1 * a2) * p ** (i - nr + 1) + (u1 * a1 - u0 * c1) * m ** i) / det;
        };
        for (let i = -1; i <= nr; i++) reconstruct(q => P[q] ? pair(q, i, 0, 1) : 0, phi.subarray((i + 1) * layer, (i + 2) * layer), { re: lowRe, im: lowIm, factor: q => P[q] ? pair(q, i, 1, 0) : 0 });
        return differences();
    };

    // B_r on the source surface alone (no need of the volume): from the shells nr − 1 and nr
    const top = new Float64Array(layer), below = new Float64Array(layer);
    const sourceSurface = out => {
        shell(nr - 1, below);
        shell(nr, top);
        const f = -1 / (rFace[nr] * dr);
        for (let n = 0; n < layer; n++) out[n] = f * (top[n] - below[n]);
        return out;
    };

    // the flux through the source surface (in G R²): what the solar wind carries away
    const openFlux = field => {
        let sum = 0;
        for (let n = 0; n < layer; n++) sum += Math.abs(field[n]);
        return sum * source * source * ds * dp;
    };

    return { nr, ns, np, dr, ds, dp, source, sFace, sCell, sin2Face, sinCell, dTheta, rFace, rCell, layer, solve, stream, volume, between, sourceSurface, openFlux, Br, Bt, Bp, phi };
};

// a map on the grid of the surface transport (uniform in θ) onto the angular grid of the corona (uniform in s), conserving the flux of
// every column: each row of the corona takes the rows of the map it overlaps, weighted by the overlap's area; the columns of the map
// are averaged in groups if the corona has fewer
export const remap = (map, { nTheta, nPhi, dTheta }, { ns, np, sFace }) => {
    const out = new Float64Array(ns * np), group = nPhi / np;
    if (!Number.isInteger(group)) throw new Error('the columns of the corona must divide those of the map');
    for (let j = 0; j < ns; j++) {
        const thetaTop = Math.acos(sFace[j]), thetaBottom = Math.acos(sFace[j + 1]), area = sFace[j] - sFace[j + 1];
        const r0 = Math.max(0, Math.floor(thetaTop / dTheta)), r1 = Math.min(nTheta - 1, Math.floor(thetaBottom / dTheta));
        for (let row = r0; row <= r1; row++) {
            const a = Math.max(thetaTop, row * dTheta), b = Math.min(thetaBottom, (row + 1) * dTheta);
            if (b <= a) continue;
            const w = (Math.cos(a) - Math.cos(b)) / area / group;
            for (let k = 0; k < np; k++) for (let g = 0; g < group; g++) out[j * np + k] += w * map[row * nPhi + k * group + g];
        }
    }
    return out;
};
