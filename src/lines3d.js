// Lines of the magnetic field in a 3D box of the MHD core (stage 5g), its axes stretched or not: the field at a point by
// trilinear interpolation between the middles of the cells (the background, which is steeper, worked out at the point itself),
// the line followed by RK4 with steps of a share of the local cell until it leaves the box. Lengths in the units of the core. For
// its interpolation alone (`value`, scene.js) `m` may be any { g, n, s, middle, wide } of a grid
export const follower = (m, { step = 0.4 } = {}) => {
    const { g, n, middle, wide, s, background } = m, part = background ? m.part : m.cb;
    // the fractional index of a point among the middles of the cells, from a fine table along each axis
    const size = 8192, tables = [0, 1, 2].map(d => {
        const lo = middle[d][g[d]] - 0.5 * wide[d][g[d]], hi = middle[d][g[d] + n[d] - 1] + 0.5 * wide[d][g[d] + n[d] - 1], table = new Float32Array(size + 1);
        for (let q = 0, i = Math.max(g[d] - 1, 0); q <= size; q++) { const x = lo + (hi - lo) * q / size; while (i + 2 < middle[d].length && middle[d][i + 1] <= x) i++; table[q] = Math.min(Math.max(i + (x - middle[d][i]) / (middle[d][i + 1] - middle[d][i]), 0), middle[d].length - 1.001); }
        return { lo, hi, per: size / (hi - lo), table };
    });
    const at = (d, x) => { const { lo, per, table } = tables[d], q = Math.min(Math.max((x - lo) * per, 0), size - 1e-3), i = Math.floor(q); return table[i] + (table[i + 1] - table[i]) * (q - i); };
    const inside = p => [0, 1, 2].every(d => p[d] >= tables[d].lo && p[d] <= tables[d].hi);
    const value = (a, x, y, z) => { // a cell-centered array at a point
        const fx = at(0, x), fy = at(1, y), fz = at(2, z), i = Math.floor(fx), j = Math.floor(fy), k = Math.floor(fz), wx = fx - i, wy = fy - j, wz = fz - k, c = i + s[1] * j + s[2] * k, sy = s[1], sz = s[2];
        const low = (a[c] * (1 - wx) + a[c + 1] * wx) * (1 - wy) + (a[c + sy] * (1 - wx) + a[c + sy + 1] * wx) * wy;
        const high = (a[c + sz] * (1 - wx) + a[c + sz + 1] * wx) * (1 - wy) + (a[c + sz + sy] * (1 - wx) + a[c + sz + sy + 1] * wx) * wy;
        return low * (1 - wz) + high * wz;
    };
    const field = (x, y, z) => { const b = [value(part[0], x, y, z), value(part[1], x, y, z), value(part[2], x, y, z)]; if (background) { const b0 = background.field(x, y, z); for (let q = 0; q < 3; q++) b[q] += b0[q]; } return b; };
    const cell = (x, y, z) => Math.min(wide[0][Math.round(at(0, x))], wide[1][Math.round(at(1, y))], wide[2][Math.round(at(2, z))]);
    // the line from a point along the field (way 1) or against it (−1): { points: [x, y, z, …], end, length, left: the side it
    // left by, 'bottom', 'top' or 'side' (null if it never did) }
    const trace = (from, way = 1, most = 6000) => {
        const unit = (x, y, z) => { const b = field(x, y, z), size2 = way / (Math.hypot(...b) || 1); return [b[0] * size2, b[1] * size2, b[2] * size2]; };
        let p = [...from], length = 0, left = null;
        const points = [...p], bottom = tables[2].lo;
        for (let q = 0; q < most; q++) {
            const h = step * cell(...p), k1 = unit(...p), k2 = unit(p[0] + h / 2 * k1[0], p[1] + h / 2 * k1[1], p[2] + h / 2 * k1[2]), k3 = unit(p[0] + h / 2 * k2[0], p[1] + h / 2 * k2[1], p[2] + h / 2 * k2[2]), k4 = unit(p[0] + h * k3[0], p[1] + h * k3[1], p[2] + h * k3[2]);
            const next = p.map((v, d) => v + h / 6 * (k1[d] + 2 * k2[d] + 2 * k3[d] + k4[d]));
            if (!inside(next)) { // to the wall it crosses
                let share = 1;
                for (let d = 0; d < 3; d++) { if (next[d] < tables[d].lo) share = Math.min(share, (p[d] - tables[d].lo) / (p[d] - next[d])); if (next[d] > tables[d].hi) share = Math.min(share, (tables[d].hi - p[d]) / (next[d] - p[d])); }
                p = p.map((v, d) => v + share * (next[d] - v));
                length += share * h; points.push(...p);
                left = p[2] - bottom < 1e-6 * tables[2].hi ? 'bottom' : tables[2].hi - p[2] < 1e-6 * tables[2].hi ? 'top' : 'side';
                break;
            }
            p = next; length += h; points.push(...p);
        }
        return { points, end: p, length, left };
    };
    return { field, value, cell, trace, tables, wide, s, low: tables.map(t => t.lo), high: tables.map(t => t.hi) };
};
