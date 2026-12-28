import { fft } from './fft.js';
import { meridionalFlow } from './surface.js';

// The shear of the photospheric flows (stage 3). The stream function χ of the corona's boundary moves the photospheric B_r as the
// surface transport does, but only by the inductive part of the electric field: it says nothing of the footpoints carried along
// the polarity inversion lines, which leaves B_r as it is and yet shears the arcades above them. That shear, mostly from the
// differential rotation, builds the axial field of the filament channels (van Ballegooijen, Cartledge & Priest 1998). So the
// electric field of the flows, ∂A/∂t = v × B_r r̂ (v_φ of the differential rotation in the frame, v_θ of the meridional flow), is
// taken on the photospheric edges and split into a gradient ∇Φ and the rest; the gradient changes no B_r and is added to the
// photospheric A like the twist of new regions, the rest being already in χ.
//
// Φ lives on the corners of the angular grid (each pole a single corner). With the weights of the edges w = length × the distance
// between the cells it divides (the same distances that turn χ into A), ∇Φ and the rotated gradients of χ are orthogonal, and Φ
// solves ∇ᵀW∇ Φ = ∇ᵀW E: by an FFT in φ and a tridiagonal system along θ for each m.
export const shearing = ({ ns, np, ds, dp, sFace, sCell, sinCell, dTheta }, { omega, frame }, flow, R) => {
    const sinFace = Float64Array.from(sFace, s => Math.sqrt(Math.max(1 - s * s, 0)));
    const along = Float64Array.from(sCell, (s, j) => (omega(Math.asin(s)) - frame) * 86400 * sinCell[j]); // v_φ, R/day, of each row
    const flowAt = meridionalFlow(flow), across = Float64Array.from(sFace, s => flowAt(Math.acos(s)) * 86400 / R); // v_θ of each s face
    const a = Float64Array.from(dTheta, (d, j) => sinCell[j] / d * dp); // the coupling of corners j and j + 1 along θ
    const transform = fft(np), re = new Float64Array((ns + 1) * np), im = new Float64Array((ns + 1) * np);
    const lower = new Float64Array(ns + 1), diagonal = new Float64Array(ns + 1), upper = new Float64Array(ns + 1);
    const gr = new Float64Array(ns + 1), gi = new Float64Array(ns + 1), cr = new Float64Array(ns + 1), ci = new Float64Array(ns + 1);

    // the gradient part of v × B_r r̂ for the photospheric B_r on the cells (ns × np, G): ∂A/∂t on the θ edges (ns × np) and the
    // φ edges ((ns + 1) × np), G R / day
    const rate = br => {
        const T = new Float64Array(ns * np), P = new Float64Array((ns + 1) * np);
        for (let j = 0; j < ns; j++) for (let k = 0; k < np; k++) T[j * np + k] = along[j] * (br[j * np + (k + np - 1) % np] + br[j * np + k]) / 2;
        for (let j = 1; j < ns; j++) for (let k = 0; k < np; k++) P[j * np + k] = -across[j] * (br[(j - 1) * np + k] + br[j * np + k]) / 2;
        re.fill(0);
        im.fill(0);
        for (let j = 0; j <= ns; j++) for (let k = 0; k < np; k++) { // ∇ᵀW E on the corners
            let sum = 0;
            if (j > 0) sum += a[j - 1] * dTheta[j - 1] * T[(j - 1) * np + k];
            if (j < ns) sum -= a[j] * dTheta[j] * T[j * np + k];
            if (j > 0 && j < ns) sum += ds / sinFace[j] * (P[j * np + (k + np - 1) % np] - P[j * np + k]);
            re[j * np + k] = sum;
        }
        for (let j = 0; j <= ns; j++) transform.forward(re.subarray(j * np, (j + 1) * np), im.subarray(j * np, (j + 1) * np));
        for (let m = 0; m < np; m++) {
            // m = 0: rows 1…ns with Φ fixed at the north pole; m ≠ 0: rows 1…ns − 1, nothing at the poles
            const last = m === 0 ? ns : ns - 1, mu = 4 * Math.sin(Math.PI * m / np) ** 2;
            for (let j = 1; j <= last; j++) {
                lower[j] = -a[j - 1];
                upper[j] = j < ns ? -a[j] : 0;
                diagonal[j] = a[j - 1] + (j < ns ? a[j] + ds / (sinFace[j] ** 2 * dp) * mu : 0);
                gr[j] = re[j * np + m];
                gi[j] = im[j * np + m];
            }
            for (let j = 1; j <= last; j++) { // Thomas, the real and imaginary parts together
                const pivot = diagonal[j] - (j > 1 ? lower[j] * cr[j - 1] : 0);
                cr[j] = upper[j] / pivot;
                gr[j] = (gr[j] - (j > 1 ? lower[j] * gr[j - 1] : 0)) / pivot;
                gi[j] = (gi[j] - (j > 1 ? lower[j] * gi[j - 1] : 0)) / pivot;
            }
            for (let j = last - 1; j >= 1; j--) { gr[j] -= cr[j] * gr[j + 1]; gi[j] -= cr[j] * gi[j + 1]; }
            re[m] = 0; im[m] = 0;
            for (let j = 1; j <= ns; j++) {
                re[j * np + m] = j <= last ? gr[j] : 0;
                im[j * np + m] = j <= last ? gi[j] : 0;
            }
        }
        for (let j = 0; j <= ns; j++) transform.inverse(re.subarray(j * np, (j + 1) * np), im.subarray(j * np, (j + 1) * np));
        for (let j = 0; j < ns; j++) for (let k = 0; k < np; k++) T[j * np + k] = (re[(j + 1) * np + k] - re[j * np + k]) / dTheta[j];
        for (let j = 0; j <= ns; j++) for (let k = 0; k < np; k++)
            P[j * np + k] = j === 0 || j === ns ? 0 : (re[j * np + (k + 1) % np] - re[j * np + k]) / (sinFace[j] * dp);
        return { T, P };
    };

    return { rate };
};

// dt days of a rate of the photospheric edges ({ T, P }, G R / day) added to the gradients they hold
export const add = ({ T, P }, dt, twistT, twistP) => {
    for (let n = 0; n < T.length; n++) twistT[n] += dt * T[n];
    for (let n = 0; n < P.length; n++) twistP[n] += dt * P[n];
};

// Helicity condensation (Antiochos 2013). The vortical flows of the supergranules, turned by the Coriolis force (where the flux gathers,
// counterclockwise seen from above in the north, clockwise in the south), twist the footpoints of every small flux element; reconnection
// between neighbors cancels the twist inside unipolar regions and leaves it wherever B_r varies, so it gathers on the polarity inversion
// lines, as the axial field of filament channels. Averaged over the cells (Mackay, DeVore & Antiochos 2014): ∂A_h/∂t = −∇(ζ B_r), a
// gradient, so B_r stays as it is, and ζ > 0 (counterclockwise) puts in a negative helicity, 2 ζ B_r² a unit of area. It opposes the
// differential rotation, which shears every inversion line but a north–south one the other way.
//
// So ζ is what the vortices put in: with the flux of a supergranule of radius R spread over the inner a of the vortex at its corner, which
// turns at v(ρ), ζ = R² ∫₀ᵃ v ρ² dρ / a⁴. At 40° the flow into the corners turns at 12 m/s at most, 5 Mm from the middle (Langfellner,
// Gizon & Birch 2015), which gives some 100 km²/s with R = 15 Mm, a = 8 Mm: a few tens if the flux lay about more evenly, over 200 if all of
// it sat in the middle. The flow follows Ω(λ) sin λ from the equator to 60° at least, hence ζ = strength × Ω(λ) sin λ / Ω(0), some
// 180 km²/s. Mackay et al. (2014, 2018) took 200–2000 km²/s, the same all over a hemisphere, for want of measurements. Where the mean
// field is strong the supergranules fade: in plages the flows are half as fast and the flux spreads at 0.44 of its rate (Title et al.
// 1992; Schrijver & Martin 1990), so ζ is taken over 1 + (B_r / strong)², with 110 G for 0.44 in a plage of 125 G on average
//
// strength: km²/s; strong: G (none: ζ is the same in any field); omega: the rotation at a latitude (star.js)
export const condensing = ({ ns, np, dp, sFace, dTheta }, { strength, strong }, { omega }, R) => {
    const sinFace = Float64Array.from(sFace, s => Math.sqrt(Math.max(1 - s * s, 0)));
    const profile = Float64Array.from(sFace, s => strength * 1e10 * 86400 / (R * R) * s * omega(Math.asin(s)) / omega(0)); // ζ on the corner rows, R²/day: s = cos θ = sin λ
    const twisted = (zeta, b) => zeta * b / (strong ? 1 + (b / strong) ** 2 : 1);
    const psi = new Float64Array((ns + 1) * np);

    // the rate for the photospheric B_r on the cells (ns × np, G): ζ B_r on the corners (B_r the mean of the four cells around, each
    // pole the mean of its ring), its gradient along the edges
    const rate = br => {
        const T = new Float64Array(ns * np), P = new Float64Array((ns + 1) * np);
        let north = 0, south = 0;
        for (let k = 0; k < np; k++) { north += br[k]; south += br[(ns - 1) * np + k]; }
        for (let k = 0; k < np; k++) { psi[k] = twisted(profile[0], north / np); psi[ns * np + k] = twisted(profile[ns], south / np); }
        for (let j = 1; j < ns; j++) for (let k = 0; k < np; k++) {
            const w = (k + np - 1) % np;
            psi[j * np + k] = twisted(profile[j], (br[(j - 1) * np + w] + br[(j - 1) * np + k] + br[j * np + w] + br[j * np + k]) / 4);
        }
        for (let j = 0; j < ns; j++) for (let k = 0; k < np; k++) T[j * np + k] = -(psi[(j + 1) * np + k] - psi[j * np + k]) / dTheta[j];
        for (let j = 1; j < ns; j++) for (let k = 0; k < np; k++) P[j * np + k] = -(psi[j * np + (k + 1) % np] - psi[j * np + k]) / (sinFace[j] * dp);
        return { T, P };
    };

    return { rate };
};
