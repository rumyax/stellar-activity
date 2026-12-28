import { fft } from './fft.js';

// The corona with currents, by magnetofriction (stage 3; van Ballegooijen, Priest & Mackay 2000; Yeates, Mackay & van Ballegooijen
// 2008). The field relaxes toward a force-free state as if the plasma slid along it against a friction, v = (1/ν) J × B / B², while
// the photosphere below drags the footpoints and the solar wind combs the top out radially:
//
//   ∂A/∂t = v × B = −(1/ν) J⊥ + v_out(r) r̂ × B,   J⊥ = J − (J·B) B / B²,
//
// and a hyperdiffusion η_h ∇·(B² ∇α) B / B², α = J·B / B²,
//
// so the vector potential relaxes like a diffusion of the currents across the field with the coefficient D = 1/ν. On the grid of
// `corona` (cells uniform in ln r, cos θ, φ): A on the edges of the cells, B = ∇×A on the faces by Stokes' theorem (so ∇·B = 0 to
// round-off), J = ∇×B on the edges.
//
// An electric field v × B has no part along B, and so the field keeps its helicity, its twist, but for what goes in and out through
// the boundaries. Averages of B and J onto the edges leave such a part, and by it the grid once took half of the twist of a region
// within days. Here every edge first moves by −D J of its own component, and then each cell takes from the rates X of its twelve
// edges the part along B: X − m μ B, m the relative D of the edge, μ = Σ w X B / Σ w m B² over the cell, every edge getting the mean
// of the cells around it. With B along an edge the mean flux of the faces on its two ends, in the cells around it, over their mean
// area, and w a quarter of its length times that area, Σ w X B is just what the rates change in the helicity of the grid,
// Σ over cells and directions of (the mean of ∫A·dl over the four edges) × (the mean flux of the two faces). The edges on the
// photosphere move as they are driven; what they bring to Σ w X B the other edges of their cells make good, as an oblique field
// whose feet are moved has an electric field up along it. So no step loses any helicity (but for the second order in dt), and what
// the photosphere puts in arrives whole; a force-free field J = αB stays as it is; left alone the energy can only fall; and a
// current that changes within a cell or two dies out, along B as well: that leaves the reconnection at the grid but not the loss of
// twist.
//
// The relaxation grows outward as r^power: the cells grow as r, so with power 2 every cell relaxes in the same number of steps, and
// the large structures high up about as fast as the small ones low down. The outflow uses the field of the cell below (upwind).
// Near the poles the cells narrow in φ and would shorten the step. A polar filter (as in global atmospheric models) slows there,
// ring by ring poleward of the latitude `polar`, only the modes in φ that would diffuse faster than a ring at `polar` does: the rate
// of mode m is multiplied by min(1, (sin θ / sin θ_polar)² / sin²(π m / n_φ)), so that the large scales relax at full speed up to
// the poles and none is frozen (a sharp cutoff froze the modes above it while the staggered components beside them, cut elsewhere,
// drove them). It comes before the part along B is taken out. Code units: lengths in R, time in days, fields in G.
//
// relaxation: { surface: 1/ν at the photosphere in cm²/s, power }; polar: degrees; hyperdiffusion η_h in cm⁴/s, which moves twist about
// and takes none; outflow: speed (km/s) at the source surface, falling inward as exp(−(R_ss − r) / width), width in R; R: the radius in cm.
// single: A and B in single precision, and J and ∂A/∂t made only when first needed — the lean mirror of a run on the GPU
export const friction = (c, { relaxation: { surface, power }, polar, outflow: { speed, width }, hyperdiffusion = 0 }, R, { single = false } = {}) => {
    const { nr, ns, np, dr, ds, dp, sFace, sCell, sinCell, dTheta, rFace, rCell, source } = c;
    const toCode = 86400 / (R * R), D0 = surface * toCode, spreading = hyperdiffusion * 86400 / R ** 4, v0 = speed * 1e5 * 86400 / R;
    const L = ns * np, F = (ns + 1) * np; // a shell of cells, a shell of s faces
    const sinFace = Float64Array.from(sFace, s => Math.sqrt(Math.max(1 - s * s, 0)));
    const H = Float64Array.from({ length: nr }, (_, i) => (rFace[i + 1] ** 2 - rFace[i] ** 2) / 2); // r dr over a cell
    const dR = Float64Array.from({ length: nr }, (_, i) => rFace[i + 1] - rFace[i]);
    const flow = Float64Array.from({ length: nr + 1 }, (_, i) => v0 * Math.exp(-(source - rFace[i]) / width));
    // the relaxation of an edge, D0 × outward: at the cell centers (edges along r) and at the faces (the others)
    const outCell = Float64Array.from({ length: nr }, (_, i) => rCell[i] ** power), outFace = Float64Array.from(rFace, r => r ** power);
    // the polar filter: how much slower than a ring at `polar` the rings of the s faces and of the cell rows are to be (1 or more: left
    // alone), (sin θ / sin θ_polar)², in the rows with Δs / Δθ for one of the two sin θ, as they are coupled along φ on this grid
    const sinPolar = Math.cos(polar * Math.PI / 180);
    const shareFace = Float64Array.from(sinFace, s => (s / sinPolar) ** 2), shareCell = Float64Array.from(sinCell, (s, j) => s * ds / dTheta[j] / sinPolar ** 2);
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
    let Jr, Jt, Jp, Er, Et, Ep, Gr, Gt, Gp, mu, norm, leak, rest, footT, footP; // J, ∂A/∂t, B along the edges, four measures of the cells and the photospheric edges of the last step, made when first needed
    const currents = () => { Jr ??= new Store(nr * F); Jt ??= new Store((nr + 1) * L); Jp ??= new Store((nr + 1) * F); };
    const rates = () => {
        Er ??= new Store(nr * F); Et ??= new Store((nr + 1) * L); Ep ??= new Store((nr + 1) * F);
        Gr ??= new Store(nr * F); Gt ??= new Store((nr + 1) * L); Gp ??= new Store((nr + 1) * F); mu ??= new Store(nr * L); norm ??= new Store(nr * L); leak ??= new Store(nr * L); rest ??= new Store(nr * L);
    };
    const passes = 4, west = k => (k + np - 1) % np, east = k => (k + 1) % np;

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
        for (let i = 1; i < nr; i++) {
            const gap = rFace[i] * dr, up = rCell[i], down = rCell[i - 1]; // ∂r = (1/r) ∂ρ
            for (let j = 0; j < ns; j++) for (let k = 0; k < np; k++) {
                const dBr = (Br[i * L + j * np + k] - Br[i * L + j * np + west(k)]) / (sinCell[j] * dp);
                Jt[i * L + j * np + k] = (dBr - (up * Bp[i * L + j * np + k] - down * Bp[(i - 1) * L + j * np + k]) / gap) / rFace[i];
            }
            for (let j = 0; j <= ns; j++) for (let k = 0; k < np; k++) {
                if (j === 0 || j === ns) { Jp[i * F + j * np + k] = 0; continue; }
                const dBr = sinFace[j] * (Br[i * L + j * np + k] - Br[i * L + (j - 1) * np + k]) / ds; // ∂θ = −sin θ ∂s, s falling with j
                Jp[i * F + j * np + k] = ((up * Bt[i * F + j * np + k] - down * Bt[(i - 1) * F + j * np + k]) / gap - dBr) / rFace[i];
            }
        }
        Jt.copyWithin(0, L, 2 * L);
        Jt.copyWithin(nr * L, (nr - 1) * L, nr * L);
        Jp.copyWithin(0, F, 2 * F);
        Jp.copyWithin(nr * F, (nr - 1) * F, nr * F);
    };

    // the currents' part of the rates, −D J on the edges over the photosphere and under the source surface
    const electric = () => {
        rates();
        Et.fill(0, 0, L); Ep.fill(0, 0, F); Et.fill(0, nr * L); Ep.fill(0, nr * F);
        for (let i = 0; i < nr; i++) for (let n = i * F; n < (i + 1) * F; n++) Er[n] = -D0 * outCell[i] * Jr[n];
        for (let i = 1; i < nr; i++) {
            for (let n = i * L; n < (i + 1) * L; n++) Et[n] = -D0 * outFace[i] * Jt[n];
            for (let n = i * F; n < (i + 1) * F; n++) Ep[n] = -D0 * outFace[i] * Jp[n];
        }
    };

    // what drives them: the wind (upwind), and on the photosphere what the boundary has moved since the last step. The wind has the
    // source surface to itself, for the current is not known there: one copied from below lets the boundary feed the field (without a
    // wind it grew without end). So the field is radial there once at rest, as in Yeates (2024)
    const drive = dt => {
        footT ??= Float64Array.from(At.subarray(0, L)); footP ??= Float64Array.from(Ap.subarray(0, F));
        for (let n = 0; n < L; n++) { Et[n] = (At[n] - footT[n]) / dt; footT[n] = At[n]; }
        for (let n = 0; n < F; n++) { Ep[n] = (Ap[n] - footP[n]) / dt; footP[n] = Ap[n]; }
        for (let i = 1; i <= nr; i++) {
            for (let n = i * L; n < (i + 1) * L; n++) Et[n] -= flow[i] * Bp[n - L];
            for (let n = i * F; n < (i + 1) * F; n++) Ep[n] += flow[i] * Bt[n - F]; // (B_θ is nil on the axis)
        }
    };

    // B along the edges: the mean flux of the faces on either end of the edge in the cells around it, over their mean area. An edge on the
    // axis is one for its whole ring of cells, kept np times
    const along = () => {
        for (let i = 0; i < nr; i++) {
            const q0 = rFace[i] ** 2, q1 = rFace[i + 1] ** 2, a = i * L, b = a + L;
            for (let j = 1; j < ns; j++) for (let k = 0; k < np; k++) {
                const kw = west(k), up = (j - 1) * np, dn = j * np;
                Gr[i * F + dn + k] = (q0 * (Br[a + up + kw] + Br[a + up + k] + Br[a + dn + kw] + Br[a + dn + k]) + q1 * (Br[b + up + kw] + Br[b + up + k] + Br[b + dn + kw] + Br[b + dn + k])) / (4 * (q0 + q1));
            }
            for (const [j, row] of [[0, 0], [ns, (ns - 1) * np]]) {
                let sum = 0;
                for (let k = 0; k < np; k++) sum += q0 * Br[a + row + k] + q1 * Br[b + row + k];
                Gr.fill(sum / (np * (q0 + q1)), i * F + j * np, i * F + (j + 1) * np);
            }
        }
        for (let i = 0; i <= nr; i++) {
            const lo = Math.max(i - 1, 0), hi = Math.min(i, nr - 1), h0 = H[lo] / (H[lo] + H[hi]), h1 = H[hi] / (H[lo] + H[hi]); // the cells below and above (on a boundary the one there is)
            for (let j = 0; j < ns; j++) {
                const s0 = sinFace[j] / (2 * (sinFace[j] + sinFace[j + 1])), s1 = sinFace[j + 1] / (2 * (sinFace[j] + sinFace[j + 1]));
                for (let k = 0; k < np; k++) {
                    const a = lo * F + j * np, b = hi * F + j * np, kw = west(k);
                    Gt[i * L + j * np + k] = h0 * (s0 * (Bt[a + kw] + Bt[a + k]) + s1 * (Bt[a + np + kw] + Bt[a + np + k])) + h1 * (s0 * (Bt[b + kw] + Bt[b + k]) + s1 * (Bt[b + np + kw] + Bt[b + np + k]));
                }
            }
            for (let j = 1; j < ns; j++) {
                const d0 = dTheta[j - 1] / (2 * (dTheta[j - 1] + dTheta[j])), d1 = dTheta[j] / (2 * (dTheta[j - 1] + dTheta[j]));
                for (let k = 0; k < np; k++) {
                    const a = lo * L + (j - 1) * np, b = hi * L + (j - 1) * np, ke = east(k);
                    Gp[i * F + j * np + k] = h0 * (d0 * (Bp[a + k] + Bp[a + ke]) + d1 * (Bp[a + np + k] + Bp[a + np + ke])) + h1 * (d0 * (Bp[b + k] + Bp[b + ke]) + d1 * (Bp[b + np + k] + Bp[b + np + ke]));
                }
            }
        }
    };

    // the weights w (over ds dp / 4 for the edges along r, dp / 4 for the others): what a cell holds of each of its edges
    const weightR = Float64Array.from({ length: nr }, (_, i) => ds * dR[i] * (rFace[i] ** 2 + rFace[i + 1] ** 2) / 2);
    const weightH = Float64Array.from({ length: nr + 1 }, (_, i) => rFace[i] * (H[Math.max(i - 1, 0)] + H[Math.min(i, nr - 1)]) / 2);
    const weightT = Float64Array.from({ length: ns }, (_, j) => dTheta[j] * (sinFace[j] + sinFace[j + 1]) / 2);
    const weightP = Float64Array.from({ length: ns + 1 }, (_, j) => j === 0 || j === ns ? 0 : sinFace[j] * (dTheta[j - 1] + dTheta[j]) / 2);

    // μ of every cell, Σ w X B / Σ w m B² over its edges, and the sum below the line; those on the photosphere and on the source surface
    // cannot give way and count in the first alone
    const gather = () => {
        for (let i = 0; i < nr; i++) for (let j = 0; j < ns; j++) for (let k = 0; k < np; k++) {
            const ke = east(k);
            let up = 0, down = 0;
            for (let q = j; q <= j + 1; q++) {
                const a = i * F + q * np + k, b = a - k + ke, w = weightR[i];
                up += w * (Er[a] * Gr[a] + Er[b] * Gr[b]);
                down += w * outCell[i] * (Gr[a] * Gr[a] + Gr[b] * Gr[b]);
            }
            for (let q = i; q <= i + 1; q++) {
                const a = q * L + j * np + k, b = a - k + ke, c = q * F + j * np + k, d = c + np, w = weightH[q], wt = w * weightT[j], w0 = w * weightP[j], w1 = w * weightP[j + 1];
                up += wt * (Et[a] * Gt[a] + Et[b] * Gt[b]) + w0 * Ep[c] * Gp[c] + w1 * Ep[d] * Gp[d];
                if (q && q < nr) down += outFace[q] * (wt * (Gt[a] * Gt[a] + Gt[b] * Gt[b]) + w0 * Gp[c] * Gp[c] + w1 * Gp[d] * Gp[d]);
            }
            const n = i * L + j * np + k;
            mu[n] = down > 0 ? up / down : 0;
            norm[n] = down;
        }
    };

    // The part along B is taken out `passes` times over. Once leaves what α changes within a few cells, the grid wearing it down as a
    // hyperdiffusion would, D h² (some 10³³ cm⁴/s on cells of 14 Mm, a hundred times that of Yeates 2024: the twist of a rope leaves it
    // within a day); every pass more leaves its share again of what is left, 1 − S of a wave, S its mean over the cells around, so that
    // after four a wave of eight cells lives for weeks and one of two or three still dies within the hour. The edges need not move
    // meanwhile: what a pass leaves in the cells follows from μ alone, μ' = μ − Σ w m B² ⟨μ⟩ / Σ w m B², and mu ends as the sum of all
    const settle = () => {
        rest.set(mu);
        const next = new Store(mu.length), mean = (a, b, p, q) => (rest[a + p] + rest[a + q] + rest[b + p] + rest[b + q]) / 4;
        for (let pass = 1; pass < passes; pass++) {
            for (let i = 0; i < nr; i++) {
                const ring = [0, ns - 1].map(j => { let sum = 0; for (let k = 0; k < np; k++) sum += rest[i * L + j * np + k]; return sum / np; }), wr = weightR[i] * outCell[i];
                for (let j = 0; j < ns; j++) for (let k = 0; k < np; k++) {
                    const ke = east(k), kw = west(k), n = i * L + j * np + k;
                    let sum = 0;
                    for (let q = j; q <= j + 1; q++) for (const m of [k, ke]) {
                        const g = Gr[i * F + q * np + m], row = i * L + q * np;
                        sum += wr * g * g * (q === 0 ? ring[0] : q === ns ? ring[1] : mean(row - np, row, west(m), m));
                    }
                    for (let q = Math.max(i, 1); q <= Math.min(i + 1, nr - 1); q++) {
                        const w = weightH[q] * outFace[q], lo = (q - 1) * L, hi = q * L, row = j * np;
                        const g0 = Gt[q * L + row + k], g1 = Gt[q * L + row + ke], h0 = Gp[q * F + row + k], h1 = Gp[q * F + row + np + k];
                        sum += w * weightT[j] * (g0 * g0 * mean(lo + row, hi + row, kw, k) + g1 * g1 * mean(lo + row, hi + row, k, ke));
                        if (j > 0) sum += w * weightP[j] * h0 * h0 * mean(lo + k, hi + k, row - np, row);
                        if (j + 1 < ns) sum += w * weightP[j + 1] * h1 * h1 * mean(lo + k, hi + k, row, row + np);
                    }
                    next[n] = norm[n] > 0 ? rest[n] - sum / norm[n] : 0;
                }
            }
            rest.set(next);
            for (let n = 0; n < mu.length; n++) mu[n] += rest[n];
        }
    };

    // m μ B taken from every edge, μ the mean of the cells around it
    const release = () => {
        for (let i = 0; i < nr; i++) {
            const m = outCell[i] / 4;
            for (let j = 1; j < ns; j++) for (let k = 0; k < np; k++) {
                const kw = west(k), a = i * L + (j - 1) * np, b = a + np, n = i * F + j * np + k;
                Er[n] -= m * Gr[n] * (mu[a + kw] + mu[a + k] + mu[b + kw] + mu[b + k]);
            }
            for (const [j, row] of [[0, 0], [ns, (ns - 1) * np]]) {
                let sum = 0;
                for (let k = 0; k < np; k++) sum += mu[i * L + row + k];
                for (let k = 0; k < np; k++) Er[i * F + j * np + k] -= outCell[i] * Gr[i * F + j * np + k] * sum / np;
            }
        }
        for (let i = 1; i < nr; i++) {
            const m = outFace[i] / 4, lo = (i - 1) * L, hi = i * L;
            for (let j = 0; j < ns; j++) for (let k = 0; k < np; k++) {
                const kw = west(k), q = j * np, n = i * L + q + k;
                Et[n] -= m * Gt[n] * (mu[lo + q + kw] + mu[lo + q + k] + mu[hi + q + kw] + mu[hi + q + k]);
            }
            for (let j = 1; j < ns; j++) for (let k = 0; k < np; k++) {
                const u = (j - 1) * np + k, d = j * np + k, n = i * F + j * np + k;
                Ep[n] -= m * Gp[n] * (mu[lo + u] + mu[lo + d] + mu[hi + u] + mu[hi + d]);
            }
        }
    };

    // the hyperdiffusion: from the currents' part of the rates alone μ = −D₀ α, α = J·B / B² of the cells. What flows of it between
    // neighbors, B² ∇α, comes back in `leak` over the norm, so that its sum over the cells, the helicity it changes, is nil. Along φ it
    // is slowed near the poles, or it would shorten the step there
    const bulk = Float64Array.from({ length: nr * ns }, (_, n) => 4 * weightR[Math.floor(n / ns)] * outCell[Math.floor(n / ns)]); // Σ w m of the edges of a cell along one direction, so that norm / bulk = B²
    const passR = Float64Array.from({ length: nr + 1 }, (_, i) => i === 0 || i === nr ? 0 : 4 * ds * rFace[i] / dr); // area over distance, over dp / 4 as the weights are
    const passT = Float64Array.from({ length: ns + 1 }, (_, j) => j === 0 || j === ns ? 0 : 4 * sinFace[j] ** 2 / ds), passP = Float64Array.from({ length: ns }, (_, j) => 4 * dTheta[j] / (sinCell[j] * dp * dp) * Math.min(1, shareCell[j]) ** 2);
    const spread = () => {
        const f = -spreading / (2 * D0), b2 = (i, n) => norm[n] / bulk[i * ns + Math.floor(n % L / np)];
        for (let i = 0; i < nr; i++) for (let j = 0; j < ns; j++) for (let k = 0; k < np; k++) {
            const n = i * L + j * np + k, own = b2(i, n), side = H[i] / rCell[i], e = n - k + east(k), w = n - k + west(k);
            let sum = side * passP[j] * ((own + b2(i, e)) * (mu[e] - mu[n]) + (own + b2(i, w)) * (mu[w] - mu[n]));
            if (i > 0) sum += passR[i] * (own + b2(i - 1, n - L)) * (mu[n - L] - mu[n]);
            if (i + 1 < nr) sum += passR[i + 1] * (own + b2(i + 1, n + L)) * (mu[n + L] - mu[n]);
            if (j > 0) sum += side * passT[j] * (own + b2(i, n - np)) * (mu[n - np] - mu[n]);
            if (j + 1 < ns) sum += side * passT[j + 1] * (own + b2(i, n + np)) * (mu[n + np] - mu[n]);
            leak[n] = norm[n] > 0 ? f * sum / norm[n] : 0;
        }
    };

    // the longest stable step (days): the relaxation is a diffusion of A, the outflow an advection at the top, their rates added up
    let dtMax = Infinity;
    for (let i = 0; i < nr; i++) for (let j = 0; j < ns; j++) {
        const D = D0 * outFace[i + 1], r = rCell[i]; // the polar filter keeps the rings no faster than those at `polar` along φ
        const rate = 2 * D * (1 / dR[i] ** 2 + 1 / (r * dTheta[j]) ** 2 + 1 / (r * Math.max(sinCell[j], sinPolar) * dp) ** 2) + flow[i + 1] / dR[i];
        dtMax = Math.min(dtMax, 1 / rate);
    }

    // the currents' part of the rates past the polar filter, B along the edges, and what the hyperdiffusion makes of them
    const relax = () => {
        electric();
        for (let i = 0; i < nr; i++) for (let j = 0; j <= ns; j++) filter(Er, i * F + j * np, shareFace[j]);
        for (let i = 1; i <= nr; i++) for (let j = 0; j < ns; j++) filter(Et, i * L + j * np, shareCell[j]);
        for (let i = 1; i <= nr; i++) for (let j = 1; j < ns; j++) filter(Ep, i * F + j * np, shareFace[j]);
        along();
        gather();
        if (spreading) spread();
    };

    // one step of dt days (forward Euler); the photospheric edges are left to setBoundary
    const advance = dt => {
        curlA();
        curlB();
        relax();
        drive(dt);
        gather();
        settle();
        if (spreading) for (let n = 0; n < mu.length; n++) mu[n] -= leak[n];
        release();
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

    // the relative helicity (Mx²) that a change (T, P) of the photospheric edges puts in, over a photosphere with the stream function χ:
    // 2 ∮ (A₀ × ∂A) · r̂ dS with A₀ = ∇χ × r̂, in the sum that `helicity` takes; by hemisphere, [north, south]
    const injected = (chi, T, P) => {
        const T0 = new Float64Array(L), P0 = new Float64Array(F), sums = [0, 0];
        setBoundary(chi, null, null, T0, P0);
        for (let j = 0; j < ns; j++) for (let k = 0; k < np; k++) {
            const e = east(k), a = j * np + k, b = j * np + e, along = (x) => dTheta[j] * (x[a] + x[b]), across = x => sinFace[j] * x[a] + sinFace[j + 1] * x[a + np];
            sums[j < ns / 2 ? 0 : 1] += along(T0) * across(P) - across(P0) * along(T);
        }
        return sums.map(v => v * dp / 2 * R ** 4);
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
        footT = Float64Array.from(At.subarray(0, L));
        footP = Float64Array.from(Ap.subarray(0, F));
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

    // Where the energy of the field goes just now (erg/s): what the friction destroys, −J · ∂A/∂t / 4π by the rates that the currents alone
    // bring about, over the cells gathered by `rows` of latitude from the north and `columns` of longitude; and what the wind takes inside
    // the corona, v_out r̂ · (J × B) / 4π by its rates on the edges, less than nothing where it draws the field out (through the top it
    // carries v_out B_h² / 4π). What the photosphere feeds is what the field gains and these two
    const losses = (rows, columns) => {
        curlB();
        relax();
        settle();
        if (spreading) for (let n = 0; n < mu.length; n++) mu[n] -= leak[n];
        release();
        const friction = new Float64Array(rows * columns), unit = R ** 3 / (4 * Math.PI) / 86400;
        let pull = 0;
        for (let i = 0; i < nr; i++) {
            for (let j = 0; j < ns; j++) {
                const row = Math.min(rows - 1, Math.floor(Math.acos(sCell[j]) / Math.PI * rows)) * columns;
                for (let k = 0; k < np; k++) {
                    const ke = east(k), r0 = i * F + j * np + k, r1 = r0 - k + ke, r2 = r0 + np, r3 = r1 + np, n = i * L + j * np + k, ne = n - k + ke, p0 = r0 + F, p1 = r2 + F;
                    const lower = weightH[i] * dp / 4, upper = weightH[i + 1] * dp / 4; // the edges on the photosphere and on the source surface have no such rates
                    friction[row + Math.floor(k * columns / np)] -= unit * (weightR[i] * dp / 4 * (Er[r0] * Jr[r0] + Er[r1] * Jr[r1] + Er[r2] * Jr[r2] + Er[r3] * Jr[r3])
                        + (i > 0 ? lower * (weightT[j] * (Et[n] * Jt[n] + Et[ne] * Jt[ne]) + weightP[j] * Ep[r0] * Jp[r0] + weightP[j + 1] * Ep[r2] * Jp[r2]) : 0)
                        + (i + 1 < nr ? upper * (weightT[j] * (Et[n + L] * Jt[n + L] + Et[ne + L] * Jt[ne + L]) + weightP[j] * Ep[p0] * Jp[p0] + weightP[j + 1] * Ep[p1] * Jp[p1]) : 0));
                    if (i > 0) pull += unit * dp * flow[i] * weightH[i] * (weightT[j] * Bp[n - L] * Jt[n] - weightP[j] * Bt[r0 - F] * Jp[r0]);
                }
            }
        }
        return { friction, pull };
    };

    // the relative helicity (Mx²; Berger & Field 1984, in the form of Finn & Antonsen 1985, ∫(A + A₀)·(B − B₀) dV) of the field here
    // against one with the same B_r on both boundaries, held by another `friction` on the same grid: the sum that the steps keep; by
    // hemisphere, [north, south], which hangs on the gauge where field lines cross the equator, the sum does not
    const helicity = ({ Ar: ar, At: at, Ap: ap, Br: br, Bt: bt, Bp: bp }) => {
        const sums = [0, 0];
        for (let i = 0; i < nr; i++) {
            const r0 = rFace[i], r1 = rFace[i + 1], q0 = r0 * r0, q1 = r1 * r1;
            for (let j = 0; j < ns; j++) {
                const s0 = sinFace[j], s1 = sinFace[j + 1];
                let row = 0;
                for (let k = 0; k < np; k++) {
                    const e = east(k), f = i * F + j * np + k, fe = i * F + j * np + e, n = i * L + j * np + k, ne = i * L + j * np + e;
                    const alongR = Ar[f] + ar[f] + Ar[fe] + ar[fe] + Ar[f + np] + ar[f + np] + Ar[fe + np] + ar[fe + np], throughR = q0 * (Br[n] - br[n]) + q1 * (Br[n + L] - br[n + L]);
                    const alongT = r0 * (At[n] + at[n] + At[ne] + at[ne]) + r1 * (At[n + L] + at[n + L] + At[ne + L] + at[ne + L]), throughT = s0 * (Bt[f] - bt[f]) + s1 * (Bt[f + np] - bt[f + np]);
                    const alongP = r0 * (s0 * (Ap[f] + ap[f]) + s1 * (Ap[f + np] + ap[f + np])) + r1 * (s0 * (Ap[f + F] + ap[f + F]) + s1 * (Ap[f + F + np] + ap[f + F + np])), throughP = Bp[n] - bp[n] + Bp[ne] - bp[ne];
                    row += dR[i] * ds * alongR * throughR + dTheta[j] * H[i] * (alongT * throughT + alongP * throughP);
                }
                sums[j < ns / 2 ? 0 : 1] += row;
            }
        }
        return sums.map(v => v * dp / 8 * R ** 4);
    };

    // the grid's geometry and the constants in single precision for the GPU (friction-gpu.js), with the offsets of the arrays
    const device = () => {
        const parts = { rFace, rCell, H, dR, flow, sinFace, sCell, sinCell, dTheta, outCell, outFace, shareFace, shareCell, weightR, weightH, weightT, weightP, bulk, passR, passT, passP }, offsets = {}, values = [];
        for (const [name, array] of Object.entries(parts)) { offsets[name] = values.length; values.push(...array); }
        return { geometry: Float32Array.from(values), offsets, constants: { dr, ds, dp, D0, spreading, passes } };
    };

    return {
        Ar, At, Ap, Br, Bt, Bp, get Jr() { return Jr; }, get Jt() { return Jt; }, get Jp() { return Jp; },
        curlA, curlB, advance, setBoundary, fromField, energy, losses, helicity, injected, device, dtMax, sinFace, H, dR, L, F
    };
};
