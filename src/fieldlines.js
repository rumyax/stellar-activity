// Field lines of the corona through the face fields of `corona` (stage 2): B at any point by trilinear interpolation of each
// component on its own staggered grid, then the line followed by RK4 in Cartesian coordinates (no trouble at the poles) with steps
// of a fraction of the local cell, until it comes back to the photosphere (closed) or reaches the source surface (open). Lengths in
// R; the star's axis along z, longitude from x toward y

export const tracer = ({ nr, ns, np, dr, ds, dp, layer, source, Br, Bt, Bp }) => {
    // the value of a field stored as n1 × n2 × np at the fractional indices (a, b, c): clamped in the first two, periodic in the third
    const trilinear = (data, n1, n2, a, b, c) => {
        a = Math.min(Math.max(a, 0), n1 - 1);
        b = Math.min(Math.max(b, 0), n2 - 1);
        c -= np * Math.floor(c / np);
        const i = Math.min(Math.floor(a), n1 - 2), j = Math.min(Math.floor(b), n2 - 2), k = Math.floor(c) % np, k1 = (k + 1) % np;
        const wa = a - i, wb = b - j, wc = c - Math.floor(c), plane = n2 * np;
        const p00 = i * plane + j * np, p01 = p00 + np, p10 = p00 + plane, p11 = p10 + np;
        const lo = (data[p00 + k] * (1 - wc) + data[p00 + k1] * wc) * (1 - wb) + (data[p01 + k] * (1 - wc) + data[p01 + k1] * wc) * wb;
        const hi = (data[p10 + k] * (1 - wc) + data[p10 + k1] * wc) * (1 - wb) + (data[p11 + k] * (1 - wc) + data[p11 + k1] * wc) * wb;
        return lo * (1 - wa) + hi * wa;
    };

    // B at (x, y, z) in Cartesian components into out[0..2], its spherical (B_r, B_θ, B_φ) into out[3..5]
    const field = (x, y, z, out) => {
        const cyl = Math.hypot(x, y), r = Math.hypot(cyl, z), cosT = z / r, sinT = cyl / r;
        const cosP = cyl > 0 ? x / cyl : 1, sinP = cyl > 0 ? y / cyl : 0;
        let ph = Math.atan2(y, x);
        if (ph < 0) ph += 2 * Math.PI;
        const a = Math.log(r) / dr, b = (1 - cosT) / ds, c = ph / dp;
        const br = trilinear(Br, nr + 1, ns, a, b - 0.5, c - 0.5);
        const bt = trilinear(Bt, nr, ns + 1, a - 0.5, b, c - 0.5);
        const bp = trilinear(Bp, nr, ns, a - 0.5, b - 0.5, c);
        out[0] = br * sinT * cosP + bt * cosT * cosP - bp * sinP;
        out[1] = br * sinT * sinP + bt * cosT * sinP + bp * cosP;
        out[2] = br * cosT - bt * sinT;
        out[3] = br; out[4] = bt; out[5] = bp;
        return out;
    };

    const h0 = 0.4 * Math.min(dr, ds, dp), b = new Float64Array(6), k1 = new Float64Array(3), k2 = new Float64Array(3), k3 = new Float64Array(3);
    const direction = (x, y, z, sign, out) => { // the unit vector along ±B
        field(x, y, z, b);
        const m = Math.hypot(b[0], b[1], b[2]) || 1;
        out[0] = sign * b[0] / m; out[1] = sign * b[1] / m; out[2] = sign * b[2] / m;
        return m;
    };

    // the line from a point just above the photosphere (θ, φ), upward (along B where B_r > 0, against it where B_r < 0). Returns
    // { open, sign (of B_r at the start), points: [x, y, z, |B|, …], length (R), end: [θ, φ] of the far footpoint or null }
    const trace = (theta, phi, start = 1.0005, steps = 6000) => {
        let x = start * Math.sin(theta) * Math.cos(phi), y = start * Math.sin(theta) * Math.sin(phi), z = start * Math.cos(theta);
        field(x, y, z, b);
        const sign = b[3] >= 0 ? 1 : -1, points = [x, y, z, Math.hypot(b[0], b[1], b[2])];
        let length = 0, open = false, end = null;
        for (let n = 0; n < steps; n++) {
            const r = Math.hypot(x, y, z), h = h0 * r;
            direction(x, y, z, sign, k1);
            direction(x + 0.5 * h * k1[0], y + 0.5 * h * k1[1], z + 0.5 * h * k1[2], sign, k2);
            direction(x + 0.5 * h * k2[0], y + 0.5 * h * k2[1], z + 0.5 * h * k2[2], sign, k3);
            const ax = k1[0] + 2 * k2[0] + 2 * k3[0], ay = k1[1] + 2 * k2[1] + 2 * k3[1], az = k1[2] + 2 * k2[2] + 2 * k3[2];
            direction(x + h * k3[0], y + h * k3[1], z + h * k3[2], sign, k3);
            x += h * (ax + k3[0]) / 6; y += h * (ay + k3[1]) / 6; z += h * (az + k3[2]) / 6;
            length += h;
            const rn = Math.hypot(x, y, z);
            field(x, y, z, b);
            points.push(x, y, z, Math.hypot(b[0], b[1], b[2]));
            if (rn >= source) { open = true; break; }
            if (rn <= 1) {
                end = [Math.acos(Math.min(Math.max(z / rn, -1), 1)), (Math.atan2(y, x) + 2 * Math.PI) % (2 * Math.PI)];
                break;
            }
        }
        return { open, closed: end !== null, sign, points: Float32Array.from(points), length, end };
    };

    return { field, trace };
};

// footpoints for the lines: `count` points on the photosphere drawn with a probability in proportion to |B_r| + floor over the cells
// of the corona's angular grid (equal areas), each carrying the flux it stands for (G R²), so that the lines fill the volume as the
// flux does. rng: { uniform }
export const seeds = (br, { ns, np, ds, dp }, count, floor, rng) => {
    const weight = Float64Array.from(br, v => Math.abs(v) + floor), total = weight.reduce((s, w) => s + w, 0), cumulative = new Float64Array(weight.length);
    let running = 0;
    weight.forEach((w, n) => cumulative[n] = running += w);
    const out = [];
    for (let s = 0; s < count; s++) {
        const u = rng.uniform() * total;
        let lo = 0, hi = cumulative.length - 1;
        while (lo < hi) { const mid = (lo + hi) >> 1; if (cumulative[mid] < u) lo = mid + 1; else hi = mid; }
        const j = Math.floor(lo / np), k = lo % np, s0 = 1 - (j + rng.uniform()) * ds;
        out.push({ theta: Math.acos(s0), phi: (k + rng.uniform()) * dp, flux: Math.abs(br[lo]) * total / (count * weight[lo]) * ds * dp });
    }
    return out;
};
