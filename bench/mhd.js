// The yardstick of the hardware: one step of 3D ideal MHD in a periodic box, the kind of work the MHD stages will do most. Finite
// volumes with primitive variables reconstructed linearly under the MC limiter, HLL fluxes, the SSP-RK2 step; no constrained
// transport, so a production scheme (HLLD + CT) costs some 1.5–2 times more. Variables by component in typed arrays, two ghost
// cells on every side

export const box = (N, Arr = Float64Array) => {
    const G = 2, n = N + 2 * G, n2 = n * n, n3 = n2 * n, gam = 5 / 3, gm1 = gam - 1, dx = 1 / N, idx = 1 / dx;
    const make = () => Array.from({ length: 8 }, () => new Arr(n3)); // ρ, ρv (or v), E (or p), B
    const U = make(), U0 = make(), W = make(), R = make(), qL = new Float64Array(8), qR = new Float64Array(8);

    // a 3D Orszag–Tang vortex: supersonic eddies that steepen into shocks and current sheets
    const B0 = 1 / Math.sqrt(4 * Math.PI), tp = 2 * Math.PI;
    for (let k = 0; k < n; k++) for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) {
        const x = (i - G + 0.5) * dx, y = (j - G + 0.5) * dx, z = (k - G + 0.5) * dx, c = i + n * j + n2 * k;
        const rho = 25 / (36 * Math.PI), p = 5 / (12 * Math.PI), wave = 1 + 0.2 * Math.sin(tp * z);
        const vx = -Math.sin(tp * y) * wave, vy = Math.sin(tp * x) * wave, vz = 0.2 * Math.sin(tp * z);
        const bx = -B0 * Math.sin(tp * y), by = B0 * Math.sin(2 * tp * x), bz = 0.1 * B0 * Math.sin(tp * (x + y));
        U[0][c] = rho; U[1][c] = rho * vx; U[2][c] = rho * vy; U[3][c] = rho * vz; U[5][c] = bx; U[6][c] = by; U[7][c] = bz;
        U[4][c] = p / gm1 + 0.5 * rho * (vx * vx + vy * vy + vz * vz) + 0.5 * (bx * bx + by * by + bz * bz);
    }

    const ghosts = () => {
        for (const a of U) {
            for (let k = 0; k < n; k++) for (let j = 0; j < n; j++) {
                const row = n * j + n2 * k;
                for (let g = 0; g < G; g++) { a[row + g] = a[row + g + N]; a[row + N + G + g] = a[row + G + g]; }
            }
            for (let k = 0; k < n; k++) for (let g = 0; g < G; g++) for (let i = 0; i < n; i++) {
                const b = i + n2 * k;
                a[b + n * g] = a[b + n * (g + N)]; a[b + n * (N + G + g)] = a[b + n * (G + g)];
            }
            for (let g = 0; g < G; g++) for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) {
                const b = i + n * j;
                a[b + n2 * g] = a[b + n2 * (g + N)]; a[b + n2 * (N + G + g)] = a[b + n2 * (G + g)];
            }
        }
    };

    const primitives = () => {
        const [r, mx, my, mz, e, bx, by, bz] = U, [wr, wx, wy, wz, wp, wbx, wby, wbz] = W;
        for (let c = 0; c < n3; c++) {
            const rho = r[c], ir = 1 / rho, vx = mx[c] * ir, vy = my[c] * ir, vz = mz[c] * ir, Bx = bx[c], By = by[c], Bz = bz[c];
            wr[c] = rho; wx[c] = vx; wy[c] = vy; wz[c] = vz; wbx[c] = Bx; wby[c] = By; wbz[c] = Bz;
            wp[c] = gm1 * (e[c] - 0.5 * rho * (vx * vx + vy * vy + vz * vz) - 0.5 * (Bx * Bx + By * By + Bz * Bz));
        }
    };

    const timestep = () => {
        const [wr, wx, wy, wz, wp, wbx, wby, wbz] = W;
        let fastest = 0;
        for (let k = G; k < N + G; k++) for (let j = G; j < N + G; j++) for (let i = G; i < N + G; i++) {
            const c = i + n * j + n2 * k, cf = Math.sqrt((gam * wp[c] + wbx[c] * wbx[c] + wby[c] * wby[c] + wbz[c] * wbz[c]) / wr[c]);
            fastest = Math.max(fastest, Math.max(Math.abs(wx[c]), Math.abs(wy[c]), Math.abs(wz[c])) + cf);
        }
        return 0.3 * dx / fastest;
    };

    const mc = (a, b) => {
        if (a * b <= 0) return 0;
        const m = Math.min(2 * Math.abs(a), 2 * Math.abs(b), 0.5 * Math.abs(a + b));
        return a > 0 ? m : -m;
    };

    const reconstruct = (v, q, cm2, cm1, c, cp1) => {
        const a = q[cm1] - q[cm2], b = q[c] - q[cm1], e = q[cp1] - q[c];
        qL[v] = q[cm1] + 0.5 * mc(a, b);
        qR[v] = q[c] - 0.5 * mc(b, e);
    };

    // the fluxes through the faces across direction d, into the time derivatives R of the cells on both sides
    const sweep = d => {
        const s = d === 0 ? 1 : d === 1 ? n : n2, t1 = (d + 1) % 3, t2 = (d + 2) % 3;
        const wr = W[0], wn = W[1 + d], wt1 = W[1 + t1], wt2 = W[1 + t2], wp = W[4], wbn = W[5 + d], wbt1 = W[5 + t1], wbt2 = W[5 + t2];
        const rr = R[0], rn = R[1 + d], rt1 = R[1 + t1], rt2 = R[1 + t2], re = R[4], rb1 = R[5 + t1], rb2 = R[5 + t2];
        const hi = [N + G, N + G, N + G];
        hi[d]++;
        for (let k = G; k < hi[2]; k++) for (let j = G; j < hi[1]; j++) for (let i = G, c = G + n * j + n2 * k; i < hi[0]; i++, c++) {
            const cm2 = c - 2 * s, cm1 = c - s, cp1 = c + s;
            reconstruct(0, wr, cm2, cm1, c, cp1); reconstruct(1, wn, cm2, cm1, c, cp1); reconstruct(2, wt1, cm2, cm1, c, cp1);
            reconstruct(3, wt2, cm2, cm1, c, cp1); reconstruct(4, wp, cm2, cm1, c, cp1); reconstruct(5, wbn, cm2, cm1, c, cp1);
            reconstruct(6, wbt1, cm2, cm1, c, cp1); reconstruct(7, wbt2, cm2, cm1, c, cp1);
            const rL = qL[0], vnL = qL[1], vt1L = qL[2], vt2L = qL[3], pL = qL[4], bt1L = qL[6], bt2L = qL[7];
            const rR = qR[0], vnR = qR[1], vt1R = qR[2], vt2R = qR[3], pR = qR[4], bt1R = qR[6], bt2R = qR[7];
            const bn = 0.5 * (qL[5] + qR[5]), bn2 = bn * bn;
            const b2L = bn2 + bt1L * bt1L + bt2L * bt2L, ptL = pL + 0.5 * b2L, vbL = vnL * bn + vt1L * bt1L + vt2L * bt2L;
            const eL = pL / gm1 + 0.5 * rL * (vnL * vnL + vt1L * vt1L + vt2L * vt2L) + 0.5 * b2L, a2L = gam * pL / rL, sumL = a2L + b2L / rL;
            const cfL = Math.sqrt(0.5 * (sumL + Math.sqrt(Math.max(sumL * sumL - 4 * a2L * bn2 / rL, 0))));
            const b2R = bn2 + bt1R * bt1R + bt2R * bt2R, ptR = pR + 0.5 * b2R, vbR = vnR * bn + vt1R * bt1R + vt2R * bt2R;
            const eR = pR / gm1 + 0.5 * rR * (vnR * vnR + vt1R * vt1R + vt2R * vt2R) + 0.5 * b2R, a2R = gam * pR / rR, sumR = a2R + b2R / rR;
            const cfR = Math.sqrt(0.5 * (sumR + Math.sqrt(Math.max(sumR * sumR - 4 * a2R * bn2 / rR, 0))));
            const SL = Math.min(vnL - cfL, vnR - cfR), SR = Math.max(vnL + cfL, vnR + cfR), mL = rL * vnL, mR = rR * vnR;
            const F0L = mL, F1L = mL * vnL + ptL - bn2, F2L = mL * vt1L - bn * bt1L, F3L = mL * vt2L - bn * bt2L;
            const F4L = (eL + ptL) * vnL - bn * vbL, F6L = vnL * bt1L - vt1L * bn, F7L = vnL * bt2L - vt2L * bn;
            const F0R = mR, F1R = mR * vnR + ptR - bn2, F2R = mR * vt1R - bn * bt1R, F3R = mR * vt2R - bn * bt2R;
            const F4R = (eR + ptR) * vnR - bn * vbR, F6R = vnR * bt1R - vt1R * bn, F7R = vnR * bt2R - vt2R * bn;
            let F0, F1, F2, F3, F4, F6, F7;
            if (SL >= 0) { F0 = F0L; F1 = F1L; F2 = F2L; F3 = F3L; F4 = F4L; F6 = F6L; F7 = F7L; }
            else if (SR <= 0) { F0 = F0R; F1 = F1R; F2 = F2R; F3 = F3R; F4 = F4R; F6 = F6R; F7 = F7R; }
            else {
                const iS = 1 / (SR - SL), ss = SL * SR;
                F0 = (SR * F0L - SL * F0R + ss * (rR - rL)) * iS;
                F1 = (SR * F1L - SL * F1R + ss * (mR - mL)) * iS;
                F2 = (SR * F2L - SL * F2R + ss * (rR * vt1R - rL * vt1L)) * iS;
                F3 = (SR * F3L - SL * F3R + ss * (rR * vt2R - rL * vt2L)) * iS;
                F4 = (SR * F4L - SL * F4R + ss * (eR - eL)) * iS;
                F6 = (SR * F6L - SL * F6R + ss * (bt1R - bt1L)) * iS;
                F7 = (SR * F7L - SL * F7R + ss * (bt2R - bt2L)) * iS;
            }
            F0 *= idx; F1 *= idx; F2 *= idx; F3 *= idx; F4 *= idx; F6 *= idx; F7 *= idx;
            rr[cm1] -= F0; rr[c] += F0; rn[cm1] -= F1; rn[c] += F1; rt1[cm1] -= F2; rt1[c] += F2; rt2[cm1] -= F3; rt2[c] += F3;
            re[cm1] -= F4; re[c] += F4; rb1[cm1] -= F6; rb1[c] += F6; rb2[cm1] -= F7; rb2[c] += F7;
        }
    };

    const derivatives = () => {
        ghosts();
        primitives();
        for (const r of R) r.fill(0);
        sweep(0); sweep(1); sweep(2);
    };

    // a step of the given length, or of the longest the fastest signal allows
    const step = fixed => {
        for (let v = 0; v < 8; v++) U0[v].set(U[v]);
        ghosts();
        primitives();
        const dt = fixed ?? timestep();
        derivatives();
        for (let v = 0; v < 8; v++) for (let c = 0, u = U[v], u0 = U0[v], r = R[v]; c < n3; c++) u[c] = u0[c] + dt * r[c];
        derivatives();
        for (let v = 0; v < 8; v++) for (let c = 0, u = U[v], u0 = U0[v], r = R[v]; c < n3; c++) u[c] = 0.5 * (u0[c] + u[c] + dt * r[c]);
        return dt;
    };

    // the total mass, kept to round-off by the fluxes
    const mass = () => {
        let m = 0;
        for (let k = G; k < N + G; k++) for (let j = G; j < N + G; j++) for (let i = G; i < N + G; i++) m += U[0][i + n * j + n2 * k];
        return m * dx ** 3;
    };

    // the density of the cells without the ghosts, x fastest, to compare with the GPU
    const density = () => {
        const out = new Float64Array(N ** 3);
        for (let k = 0; k < N; k++) for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) out[i + N * (j + N * k)] = U[0][i + G + n * (j + G) + n2 * (k + G)];
        return out;
    };

    return { step, mass, density, cells: N ** 3, bytes: 4 * 8 * n3 * Arr.BYTES_PER_ELEMENT };
};
