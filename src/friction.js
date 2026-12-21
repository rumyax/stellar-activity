import { fft } from './fft.js';

// The corona with currents, by magnetofriction (stage 3; van Ballegooijen, Priest & Mackay 2000; Yeates, Mackay & van Ballegooijen
// 2008). The field relaxes toward a force-free state as if the plasma slid along it against a friction, v = (1/ν) J × B / B², while
// the photosphere below drags the footpoints and the solar wind combs the top out radially:
//
//   ∂A/∂t = v × B − ηJ,   v × B = −(1/ν) J⊥ + v_out(r) r̂ × B,   J⊥ = J − (J·B) B / B²
//
// so the vector potential relaxes like a diffusion of the currents across the field with the coefficient 1/ν. On the grid of
// `corona` (cells uniform in ln r, cos θ, φ): A on the edges of the cells, B = ∇×A on the faces by Stokes' theorem (so ∇·B = 0 to
// round-off), J = ∇×B on the edges, and B and J averaged onto each edge for the cross products. The outflow uses the field of the
// cell below (upwind). The relaxation grows outward as r^power: the cells grow as r, so with power 2 every cell relaxes in the same
// number of steps, and the large structures high up about as fast as the small ones low down. Near the poles the cells narrow in φ
// and would shorten the step. A polar filter (as in global atmospheric models) slows there, ring by ring poleward of the latitude
// `polar`, only the modes in φ that would diffuse faster than a ring at `polar` does: the rate of mode m is multiplied by
// min(1, (sin θ / sin θ_polar)² / sin²(π m / n_φ)), so that the large scales relax at full speed up to the poles and none is
// frozen (a sharp cutoff froze the modes above it while the staggered components beside them, cut elsewhere, drove them).
// Code units: lengths in R, time in days, fields in G.
//
// relaxation: { surface: 1/ν at the photosphere in cm²/s, power }; polar: degrees; resistivity η in cm²/s; outflow: speed (km/s)
// at the source surface, falling inward as exp(−(R_ss − r) / width), width in R; softening: the least |B| (G) in ν ∝ B², which
// freezes the relaxation right at the null points (Yang et al. 1986); R: the radius in cm. single: A and B in single precision,
// and J and ∂A/∂t made only when first needed — the lean mirror of a run on the GPU
export const friction = (c, { relaxation: { surface, power }, polar, resistivity, outflow: { speed, width }, softening }, R, { single = false } = {}) => {
    const { nr, ns, np, dr, ds, dp, sFace, sCell, sinCell, dTheta, rFace, rCell, source } = c;
    const toCode = 86400 / (R * R), D0 = surface * toCode, eta = resistivity * toCode, v0 = speed * 1e5 * 86400 / R, eps2 = softening ** 2;
    const L = ns * np, F = (ns + 1) * np; // a shell of cells, a shell of s faces
    const sinFace = Float64Array.from(sFace, s => Math.sqrt(Math.max(1 - s * s, 0)));
    const H = Float64Array.from({ length: nr }, (_, i) => (rFace[i + 1] ** 2 - rFace[i] ** 2) / 2); // r dr over a cell
    const dR = Float64Array.from({ length: nr }, (_, i) => rFace[i + 1] - rFace[i]);
    const rc = i => Math.exp((i + 0.5) * dr); // cell centers, the ghosts below and above included
    const flow = Float64Array.from({ length: nr + 1 }, (_, i) => v0 * Math.exp(-(source - rFace[i]) / width));
    // the relaxation of an edge, D0 × outward: at the cell centers (edges along r) and at the faces (the others)
    const outCell = Float64Array.from({ length: nr }, (_, i) => rCell[i] ** power), outFace = Float64Array.from(rFace, r => r ** power);
    // the polar filter: (sin θ / sin θ_polar)² of the rings of the s faces and of the cell rows (1 or more: left alone)
    const sinPolar = Math.cos(polar * Math.PI / 180), share = s => (s / sinPolar) ** 2;
    const shareFace = Float64Array.from(sinFace, share), shareCell = Float64Array.from(sinCell, share);
    const transform = fft(np), ringRe = new Float64Array(np), ringIm = new Float64Array(np);
    const slowing = Float64Array.from({ length: np }, (_, m) => Math.sin(Math.PI * Math.min(m, np - m) / np) ** 2); // sin²(π m / n_φ)
    const filter = (E, at, q) => { // the ring of np values of E from `at`, each mode slowed to min(1, q / sin²(π m / n_φ))
        if (q >= 1) return;
        for (let k = 0; k < np; k++) { ringRe[k] = E[at + k]; ringIm[k] = 0; }
        transform.forward(ringRe, ringIm);
        for (let m = 1; m < np; m++) { const f = Math.min(1, q / slowing[m]); ringRe[m] *= f; ringIm[m] *= f; }
        transform.inverse(ringRe, ringIm);
        for (let k = 0; k < np; k++) E[at + k] = ringRe[k];
    };

    const Store = single ? Float32Array : Float64Array;
    const Ar = new Store(nr * F), At = new Store((nr + 1) * L), Ap = new Store((nr + 1) * F);
    const Br = new Store((nr + 1) * L), Bt = new Store(nr * F), Bp = new Store(nr * L);
    let Jr, Jt, Jp, Er, Et, Ep; // J and ∂A/∂t, made when first needed
    const currents = () => { Jr ??= new Store(nr * F); Jt ??= new Store((nr + 1) * L); Jp ??= new Store((nr + 1) * F); };
    const rates = () => { Er ??= new Store(nr * F); Et ??= new Store((nr + 1) * L); Ep ??= new Store((nr + 1) * F); };
    const west = k => (k + np - 1) % np, east = k => (k + 1) % np;

    // B = ∇×A: the flux through each face is the circulation of A around it
    const curlA = () => {
        for (let i = 0; i <= nr; i++) for (let j = 0; j < ns; j++) for (let k = 0; k < np; k++) {
            const t0 = At[i * L + j * np + k], t1 = At[i * L + j * np + east(k)], p0 = Ap[i * F + j * np + k], p1 = Ap[i * F + (j + 1) * np + k];
            Br[i * L + j * np + k] = ((t0 - t1) * dTheta[j] + (p1 * sinFace[j + 1] - p0 * sinFace[j]) * dp) / (rFace[i] * ds * dp);
        }
        for (let i = 0; i < nr; i++) for (let j = 0; j <= ns; j++) for (let k = 0; k < np; k++) {
            const n = i * F + j * np + k;
            if (j === 0 || j === ns) { Bt[n] = 0; continue; }
            const flux = (Ar[i * F + j * np + east(k)] - Ar[n]) * dR[i] - sinFace[j] * dp * (rFace[i + 1] * Ap[(i + 1) * F + j * np + k] - rFace[i] * Ap[n]);
            Bt[n] = flux / (sinFace[j] * dp * H[i]);
        }
        for (let i = 0; i < nr; i++) for (let j = 0; j < ns; j++) for (let k = 0; k < np; k++) {
            const flux = (rFace[i + 1] * At[(i + 1) * L + j * np + k] - rFace[i] * At[i * L + j * np + k]) * dTheta[j] - (Ar[i * F + (j + 1) * np + k] - Ar[i * F + j * np + k]) * dR[i];
            Bp[i * L + j * np + k] = flux / (dTheta[j] * H[i]);
        }
    };

    // r B_θ and r B_φ of a shell of cells, constant below the photosphere and above the source surface (the ghost cells)
    const rBt = (i, j, k) => { const g = Math.min(Math.max(i, 0), nr - 1); return rc(g) * Bt[g * F + j * np + k]; };
    const rBp = (i, j, k) => { const g = Math.min(Math.max(i, 0), nr - 1); return rc(g) * Bp[g * L + j * np + k]; };

    // J = ∇×B on the edges, by differences across them in ln r, cos θ and φ as the potential field of `corona` is built, so that its
    // current is zero to round-off; on the axis J_r from the circulation of B_φ around the polar cap. On the photosphere and the
    // source surface the field beyond is unknown, so J_θ and J_φ there are those of the next faces inward
    const curlB = () => {
        currents();
        for (let i = 0; i < nr; i++) {
            const r = rCell[i];
            let north = 0, south = 0;
            for (let k = 0; k < np; k++) { north += Bp[i * L + k]; south += Bp[i * L + (ns - 1) * np + k]; }
            for (let k = 0; k < np; k++) {
                Jr[i * F + k] = sinCell[0] * dp * north / (2 * Math.PI * r * (1 - sCell[0]));
                Jr[i * F + ns * np + k] = -sinCell[ns - 1] * dp * south / (2 * Math.PI * r * (1 + sCell[ns - 1]));
            }
            for (let j = 1; j < ns; j++) for (let k = 0; k < np; k++) {
                const dsinBp = (sinCell[j] * Bp[i * L + j * np + k] - sinCell[j - 1] * Bp[i * L + (j - 1) * np + k]) / ds; // (1/sin θ) ∂θ(sin θ B_φ)
                const dBt = (Bt[i * F + j * np + k] - Bt[i * F + j * np + west(k)]) / (sinFace[j] * dp);
                Jr[i * F + j * np + k] = (dsinBp - dBt) / r;
            }
        }
        for (let i = 0; i <= nr; i++) {
            const gap = rFace[i] * dr; // ∂r = (1/r) ∂ρ
            for (let j = 0; j < ns; j++) for (let k = 0; k < np; k++) {
                const dBr = (Br[i * L + j * np + k] - Br[i * L + j * np + west(k)]) / (sinCell[j] * dp);
                Jt[i * L + j * np + k] = (dBr - (rBp(i, j, k) - rBp(i - 1, j, k)) / gap) / rFace[i];
            }
            for (let j = 0; j <= ns; j++) for (let k = 0; k < np; k++) {
                if (j === 0 || j === ns) { Jp[i * F + j * np + k] = 0; continue; }
                const dBr = sinFace[j] * (Br[i * L + j * np + k] - Br[i * L + (j - 1) * np + k]) / ds; // ∂θ = −sin θ ∂s, s falling with j
                Jp[i * F + j * np + k] = ((rBt(i, j, k) - rBt(i - 1, j, k)) / gap - dBr) / rFace[i];
            }
        }
        Jt.copyWithin(0, L, 2 * L);
        Jt.copyWithin(nr * L, (nr - 1) * L, nr * L);
        Jp.copyWithin(0, F, 2 * F);
        Jp.copyWithin(nr * F, (nr - 1) * F, nr * F);
    };

    // −(1/ν) J⊥ − ηJ for one component, given B and J at the edge
    const drift = (D, b, j, br, bt, bp, jr, jt, jp) => {
        const b2 = br * br + bt * bt + bp * bp;
        return -D * (j * b2 - (jr * br + jt * bt + jp * bp) * b) / Math.max(b2, eps2) - eta * j;
    };

    // ∂A/∂t on every edge that evolves (those on the photosphere are set by the boundary)
    const electric = () => {
        rates();
        for (let i = 0; i < nr; i++) for (let j = 0; j <= ns; j++) for (let k = 0; k < np; k++) {
            const n = i * F + j * np + k;
            if (j === 0 || j === ns) { Er[n] = -eta * Jr[n]; continue; }
            const kw = west(k), a = i * L, b = (i + 1) * L, up = (j - 1) * np, dn = j * np;
            const br = (Br[a + up + kw] + Br[a + up + k] + Br[a + dn + kw] + Br[a + dn + k] + Br[b + up + kw] + Br[b + up + k] + Br[b + dn + kw] + Br[b + dn + k]) / 8;
            const bt = (Bt[n - k + kw] + Bt[n]) / 2, bp = (Bp[a + up + k] + Bp[a + dn + k]) / 2;
            const jt = (Jt[a + up + k] + Jt[a + dn + k] + Jt[b + up + k] + Jt[b + dn + k]) / 4;
            const jp = (Jp[i * F + j * np + kw] + Jp[i * F + j * np + k] + Jp[(i + 1) * F + j * np + kw] + Jp[(i + 1) * F + j * np + k]) / 4;
            Er[n] = drift(D0 * outCell[i], br, Jr[n], br, bt, bp, Jr[n], jt, jp);
        }
        for (let i = 1; i <= nr; i++) {
            const lo = i - 1, hi = Math.min(i, nr - 1), scaleHi = i < nr ? 1 : rc(nr - 1) / rc(nr); // the ghost above keeps r B
            for (let j = 0; j < ns; j++) for (let k = 0; k < np; k++) {
                const n = i * L + j * np + k, kw = west(k);
                const br = (Br[n - k + kw] + Br[n]) / 2;
                const bt = (Bt[lo * F + j * np + kw] + Bt[lo * F + j * np + k] + Bt[lo * F + (j + 1) * np + kw] + Bt[lo * F + (j + 1) * np + k]
                    + scaleHi * (Bt[hi * F + j * np + kw] + Bt[hi * F + j * np + k] + Bt[hi * F + (j + 1) * np + kw] + Bt[hi * F + (j + 1) * np + k])) / 8;
                const bp = (Bp[lo * L + j * np + k] + scaleHi * Bp[hi * L + j * np + k]) / 2;
                const jr = (Jr[lo * F + j * np + k] + Jr[lo * F + (j + 1) * np + k] + Jr[hi * F + j * np + k] + Jr[hi * F + (j + 1) * np + k]) / 4;
                const jp = (Jp[i * F + j * np + kw] + Jp[i * F + j * np + k] + Jp[i * F + (j + 1) * np + kw] + Jp[i * F + (j + 1) * np + k]) / 4;
                Et[n] = drift(D0 * outFace[i], bt, Jt[n], br, bt, bp, jr, Jt[n], jp) - flow[i] * Bp[lo * L + j * np + k];
            }
            for (let j = 0; j <= ns; j++) for (let k = 0; k < np; k++) {
                const n = i * F + j * np + k;
                if (j === 0 || j === ns) { Ep[n] = 0; continue; }
                const ke = east(k), up = (j - 1) * np, dn = j * np;
                const br = (Br[i * L + up + k] + Br[i * L + dn + k]) / 2;
                const bt = (Bt[lo * F + j * np + k] + scaleHi * Bt[hi * F + j * np + k]) / 2;
                const bp = (Bp[lo * L + up + k] + Bp[lo * L + up + ke] + Bp[lo * L + dn + k] + Bp[lo * L + dn + ke]
                    + scaleHi * (Bp[hi * L + up + k] + Bp[hi * L + up + ke] + Bp[hi * L + dn + k] + Bp[hi * L + dn + ke])) / 8;
                const jr = (Jr[lo * F + j * np + k] + Jr[lo * F + j * np + ke] + Jr[hi * F + j * np + k] + Jr[hi * F + j * np + ke]) / 4;
                const jt = (Jt[i * L + up + k] + Jt[i * L + up + ke] + Jt[i * L + dn + k] + Jt[i * L + dn + ke]) / 4;
                Ep[n] = drift(D0 * outFace[i], bp, Jp[n], br, bt, bp, jr, jt, Jp[n]) + flow[i] * Bt[lo * F + j * np + k];
            }
        }
    };

    // the longest stable step (days): the relaxation is a diffusion of A, the outflow an advection at the top
    let dtMax = Infinity;
    for (let i = 0; i < nr; i++) for (let j = 0; j < ns; j++) {
        const D = D0 * outFace[i + 1], r = rCell[i]; // the polar filter keeps the rings no faster than those at `polar` along φ
        const rate = 2 * (D + eta) * (1 / dR[i] ** 2 + 1 / (r * dTheta[j]) ** 2) + 2 * (D + eta) / (r * Math.max(sinCell[j], sinPolar) * dp) ** 2;
        dtMax = Math.min(dtMax, 1 / rate, dR[i] / Math.max(flow[i + 1], 1e-30));
    }

    // one step of dt days (forward Euler); the photospheric edges are left to setBoundary
    const advance = dt => {
        curlA();
        curlB();
        electric();
        for (let i = 0; i < nr; i++) for (let j = 0; j <= ns; j++) filter(Er, i * F + j * np, shareFace[j]);
        for (let i = 1; i <= nr; i++) for (let j = 0; j < ns; j++) filter(Et, i * L + j * np, shareCell[j]);
        for (let i = 1; i <= nr; i++) for (let j = 1; j < ns; j++) filter(Ep, i * F + j * np, shareFace[j]);
        for (let n = 0; n < Ar.length; n++) Ar[n] += dt * Er[n];
        for (let n = L; n < At.length; n++) At[n] += dt * Et[n];
        for (let n = F; n < Ap.length; n++) Ap[n] += dt * Ep[n];
    };

    // the photospheric edges from the stream function χ of B_r (cells of the angular grid) and the twist added so far (edge values):
    // into A, or into the arrays T (ns × np) and P ((ns + 1) × np) given
    const setBoundary = (chi, twistT, twistP, T = At, P = Ap) => {
        for (let j = 0; j < ns; j++) for (let k = 0; k < np; k++)
            T[j * np + k] = (chi[j * np + k] - chi[j * np + west(k)]) / (sinCell[j] * dp) + (twistT ? twistT[j * np + k] : 0);
        for (let j = 0; j <= ns; j++) for (let k = 0; k < np; k++)
            P[j * np + k] = j === 0 || j === ns ? 0 : -sinFace[j] * (chi[j * np + k] - chi[(j - 1) * np + k]) / ds + (twistP ? twistP[j * np + k] : 0);
    };

    // A of a potential field B (the face arrays of `corona`), in the gauge A_r = 0: up from the photosphere, the circulations around
    // the faces across θ and φ give r A_φ and r A_θ shell by shell
    const fromField = ({ Bt: bt, Bp: bp }, chi) => {
        Ar.fill(0);
        setBoundary(chi);
        for (let i = 0; i < nr; i++) for (let j = 0; j < ns; j++) for (let k = 0; k < np; k++)
            At[(i + 1) * L + j * np + k] = (rFace[i] * At[i * L + j * np + k] + bp[i * L + j * np + k] * H[i]) / rFace[i + 1];
        for (let i = 0; i < nr; i++) for (let j = 0; j <= ns; j++) for (let k = 0; k < np; k++)
            Ap[(i + 1) * F + j * np + k] = j === 0 || j === ns ? 0 : (rFace[i] * Ap[i * F + j * np + k] - bt[i * F + j * np + k] * H[i]) / rFace[i + 1];
        curlA();
    };

    // the magnetic energy (erg), B² of a cell from the means of its opposite faces
    const energy = (br = Br, bt = Bt, bp = Bp) => {
        let sum = 0;
        for (let i = 0; i < nr; i++) {
            const volume = (rFace[i + 1] ** 3 - rFace[i] ** 3) / 3 * ds * dp;
            for (let j = 0; j < ns; j++) for (let k = 0; k < np; k++) {
                const a = br[i * L + j * np + k], b = br[(i + 1) * L + j * np + k], t0 = bt[i * F + j * np + k], t1 = bt[i * F + (j + 1) * np + k];
                const p0 = bp[i * L + j * np + k], p1 = bp[i * L + j * np + east(k)];
                sum += ((a * a + b * b) + (t0 * t0 + t1 * t1) + (p0 * p0 + p1 * p1)) / 2 * volume;
            }
        }
        return sum * R ** 3 / (8 * Math.PI);
    };

    // the grid's geometry and the constants in single precision for the GPU (friction-gpu.js), with the offsets of the arrays
    const device = () => {
        const parts = { rFace, rCell, H, dR, flow, sFace, sinFace, sCell, sinCell, dTheta, outCell, outFace, shareFace, shareCell }, offsets = {}, values = [];
        for (const [name, array] of Object.entries(parts)) { offsets[name] = values.length; values.push(...array); }
        return { geometry: Float32Array.from(values), offsets, constants: { dr, ds, dp, D0, eta, eps2, rcTop: rc(nr) } };
    };

    return {
        Ar, At, Ap, Br, Bt, Bp, get Jr() { return Jr; }, get Jt() { return Jt; }, get Jp() { return Jp; },
        curlA, curlB, advance, setBoundary, fromField, energy, device, dtMax, sinFace, H, dR, L, F
    };
};
