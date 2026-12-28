import { readFileSync } from 'node:fs';
import { G, Msun, Rsun } from './constants.js';
import { corona } from './corona.js';
import { friction } from './friction.js';
import { tracer } from './fieldlines.js';
import { dips, filaments } from './filaments.js';

// The tubes of stage 4: field lines of the corona of stage 3 through the dips of its filaments, each turned into the geometry of
// a 1D run (thread.js): uniform cells along the line, the cross-section A ∝ 1/B, gravity along the line, a vertical chromosphere
// under each foot, and the heating of Luna, Karpen & DeVore (2012): H0 everywhere, H1 e^(−s/λ) at one foot and a share of it
// at the other, which foot chosen at random.

// the corona of a magnetofriction run at its end, or on the day one of its ropes began to rise (`file`, state-<call>.bin): its grid, the
// magnetofriction with A from that file, and B
export const readFriction = (dir, file = 'state.bin') => {
    const config = JSON.parse(readFileSync(`${dir}/config.json`, 'utf8')), cfg = config.friction;
    const bin = readFileSync(`${dir}/${file}`), end = bin.indexOf(10), head = JSON.parse(bin.subarray(0, end).toString());
    const c = corona({ grid: cfg.grid, source: cfg.source }), mf = friction(c, cfg, Rsun, { single: true });
    let at = end + 1;
    for (const [n, a] of [mf.Ar, mf.At, mf.Ap].entries()) {
        a.set(new Float32Array(bin.buffer.slice(bin.byteOffset + at, bin.byteOffset + at + 4 * head.lengths[n])));
        at += 4 * head.lengths[n];
    }
    mf.curlA();
    return { config, c, mf, day: head.t };
};

// the field line through a point of the corona (R), followed both ways by RK4 down to the photosphere: { points: [x, y, z, |B|]
// from one foot to the other (R, G), through: the index of the point } or null where it opens to the source surface
export const through = (c, field, [x0, y0, z0], steps = 8000) => {
    const b = new Float64Array(6), h0 = 0.4 * Math.min(c.dr, c.ds, c.dp);
    const unit = (x, y, z, sign) => { field(x, y, z, b); const m = Math.hypot(b[0], b[1], b[2]) || 1; return [sign * b[0] / m, sign * b[1] / m, sign * b[2] / m, m]; };
    const halves = [];
    for (const sign of [1, -1]) {
        let x = x0, y = y0, z = z0;
        const points = [];
        for (let n = 0; n < steps; n++) {
            const h = h0 * Math.hypot(x, y, z), k1 = unit(x, y, z, sign), k2 = unit(x + h / 2 * k1[0], y + h / 2 * k1[1], z + h / 2 * k1[2], sign);
            const k3 = unit(x + h / 2 * k2[0], y + h / 2 * k2[1], z + h / 2 * k2[2], sign), k4 = unit(x + h * k3[0], y + h * k3[1], z + h * k3[2], sign);
            x += h * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]) / 6;
            y += h * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]) / 6;
            z += h * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2]) / 6;
            const r = Math.hypot(x, y, z);
            if (r >= c.source) return null;
            if (r <= 1) { // onto the photosphere, between the last point and this one
                const [px, py, pz] = points.length ? points.at(-1) : [x0, y0, z0], rp = Math.hypot(px, py, pz), f = (rp - 1) / (rp - r);
                const fx = px + f * (x - px), fy = py + f * (y - py), fz = pz + f * (z - pz), m = Math.hypot(fx, fy, fz);
                points.push([fx / m, fy / m, fz / m, unit(fx / m, fy / m, fz / m, 1)[3]]);
                break;
            }
            points.push([x, y, z, unit(x, y, z, 1)[3]]);
            if (n === steps - 1) return null;
        }
        halves.push(points);
    }
    return { points: [...halves[1].reverse(), [x0, y0, z0, unit(x0, y0, z0, 1)[3]], ...halves[0]], through: halves[1].length };
};

// the deepest dip of a height profile (any unit): the most a point lies below the lower of the highest points on either side
export const dipDepth = heights => {
    const n = heights.length, left = new Float64Array(n), right = new Float64Array(n);
    for (let i = 0, top = -Infinity; i < n; i++) left[i] = top = Math.max(top, heights[i]);
    for (let i = n - 1, top = -Infinity; i >= 0; i--) right[i] = top = Math.max(top, heights[i]);
    let depth = 0;
    for (let i = 1; i < n - 1; i++) depth = Math.max(depth, Math.min(left[i - 1], right[i + 1]) - heights[i]);
    return depth;
};

// the lines of the run: through dips of the filaments, the largest first, at most `perFilament` from each spread along it,
// `count` in all, closed and between `shortest` and `longest` (Mm) long. rng: { uniform }
export const pickLines = ({ c, mf }, { dips: dipSettings, smallest }, { count, perFilament, shortest, longest }, rng) => {
    const list = dips(mf, c, dipSettings), groups = filaments(list, c, smallest).sort((a, b) => b.volume - a.volume);
    const { field } = tracer({ ...c, Br: mf.Br, Bt: mf.Bt, Bp: mf.Bp }), R = Rsun / 1e8, out = [];
    for (const [g, group] of groups.entries()) {
        const columns = new Set(group.columns.map(m => m.j * c.np + m.k)), cells = list.filter(d => columns.has(d.j * c.np + d.k));
        const order = cells.map(d => [rng.uniform(), d]).sort((a, b) => a[0] - b[0]).map(([, d]) => d);
        let taken = 0;
        for (const d of order) {
            if (taken >= perFilament || out.length >= count) break;
            const r = c.rCell[d.i], theta = Math.acos(c.sCell[d.j]), phi = (d.k + rng.uniform()) * c.dp;
            const line = through(c, field, [r * Math.sin(theta) * Math.cos(phi), r * Math.sin(theta) * Math.sin(phi), r * Math.cos(theta)]);
            if (!line) continue;
            let length = 0;
            for (let n = 1; n < line.points.length; n++) length += Math.hypot(...[0, 1, 2].map(q => line.points[n][q] - line.points[n - 1][q]));
            if (length * R < shortest || length * R > longest) continue;
            out.push({ filament: g, latitude: group.latitude, longitude: group.longitude, volume: group.volume, chirality: d.chirality, points: line.points, length: length * R,
                dip: dipDepth(line.points.map(p => Math.hypot(p[0], p[1], p[2]) - 1)) * R });
            taken++;
        }
        if (out.length >= count) break;
    }
    return { lines: out, filaments: groups.length, dips: list.length };
};

// a line as a tube for thread.js: cells of ds (cm) along it, a chromosphere of `depth` (cm) under each foot, A = B_foot / B (1 at
// the first foot), gravity along the line, the heating: H0 + H1 e^(−s/λ) + H2 e^(−(L−s)/λ) over the corona (s along it from the
// first foot), its value at the foot below. heating: { background, foot, share, scale (cm) }, `swap` puts the stronger at the end
export const tube = ({ points }, { ds, depth, heating: { background, foot, share, scale } }, swap) => {
    const R = Rsun, g0 = G * Msun / R ** 2;
    const along = [0];
    for (let n = 1; n < points.length; n++) along.push(along[n - 1] + Math.hypot(...[0, 1, 2].map(q => points[n][q] - points[n - 1][q])) * R);
    const L = along.at(-1), cells = Math.max(Math.round((L + 2 * depth) / ds), 8), step = (L + 2 * depth) / cells;
    const s = Float64Array.from({ length: cells }, (_, i) => -depth + (i + 0.5) * step);
    // position, height and |B| at a distance x along the corona, interpolated between the points of the line
    let cursor = 0;
    const at = x => {
        const y = Math.min(Math.max(x, 0), L);
        while (cursor > 0 && along[cursor] > y) cursor--;
        while (cursor < along.length - 2 && along[cursor + 1] < y) cursor++;
        const span = along[cursor + 1] - along[cursor] || 1, f = (y - along[cursor]) / span, p = points[cursor], q = points[cursor + 1];
        return [0, 1, 2, 3].map(m => p[m] + f * (q[m] - p[m]));
    };
    const foot0 = points[0][3], foot1 = points.at(-1)[3], footArea = [1, foot0 / foot1];
    const xyz = new Float32Array(3 * cells), height = new Float64Array(cells), field = new Float64Array(cells);
    for (let i = 0; i < cells; i++) {
        const [x, y, z, b] = at(s[i]), r = Math.hypot(x, y, z), below = s[i] < 0 ? s[i] / R : s[i] > L ? (L - s[i]) / R : 0;
        xyz[3 * i] = x * (1 + below / r); xyz[3 * i + 1] = y * (1 + below / r); xyz[3 * i + 2] = z * (1 + below / r);
        height[i] = (r - 1) * R + (below * R);
        field[i] = b;
    }
    const area = Float64Array.from({ length: cells + 1 }, (_, f) => {
        const x = -depth + f * step;
        return x <= 0 ? footArea[0] : x >= L ? footArea[1] : foot0 / at(x)[3];
    });
    const gravity = Float64Array.from({ length: cells }, (_, i) => {
        const up = (height[Math.min(i + 1, cells - 1)] - height[Math.max(i - 1, 0)]) / ((Math.min(i + 1, cells - 1) - Math.max(i - 1, 0)) * step);
        return -g0 / (1 + height[i] / R) ** 2 * up;
    });
    const [h1, h2] = swap ? [foot * share, foot] : [foot, foot * share];
    const heat = Float64Array.from(s, x => { const y = Math.min(Math.max(x, 0), L); return background + h1 * Math.exp(-y / scale) + h2 * Math.exp(-(L - y) / scale); });
    return { ds: step, s, L, depth, area, gravity, heating: heat, height, field, xyz };
};
