// The lines of the field in a box of the MHD core and their feet, in one, two or three dimensions, its axes stretched or not (the
// heating of a place hangs on them, heating.js): from a point above the height `base` a line is followed by the midpoint rule, `step`
// of a cell at a time, the field between the middles of the cells by linear interpolation (a steep background worked out at the point
// itself), until it comes down to that height or leaves the box. One that leaves it on its way down is taken to go straight on to a
// foot outside, in the field that it has there. In a plane the field along the third axis counts for the length but not for the place.
//
// m: a core with its field set; up: the vertical axis; base: in its units, as all lengths and fields here
export const walker = (m, { up, base, step = 1, most = 4000 }) => {
    const { g, n, N, middle, wide, s, size, background, active } = m, [b0, b1, b2] = background ? m.part : m.cb, axes = [0, 1, 2].filter(d => active[d]);
    // the fractional index of a place among the middles of the cells of an axis, from a fine table
    const fine = 8192, low = [0, 0, 0], high = [0, 0, 0], per = [0, 0, 0], tables = [null, null, null];
    for (const d of axes) {
        low[d] = middle[d][g[d]] - wide[d][g[d]] / 2;
        high[d] = middle[d][g[d] + n[d] - 1] + wide[d][g[d] + n[d] - 1] / 2;
        per[d] = fine / (high[d] - low[d]);
        tables[d] = new Float64Array(fine + 2);
        for (let q = 0, i = Math.max(g[d] - 1, 0); q <= fine + 1; q++) {
            const x = low[d] + q / per[d];
            while (i + 2 < N[d] && middle[d][i + 1] <= x) i++;
            tables[d][q] = i + (x - middle[d][i]) / (middle[d][i + 1] - middle[d][i]);
        }
    }
    const index = (d, x) => { const q = (x - low[d]) * per[d], i = q | 0, t = tables[d]; return t[i] + (t[i + 1] - t[i]) * (q - i); };
    const [ax, ay, az] = active, [sx, sy, sz] = s, ox = ax ? 0 : g[0], oy = ay ? 0 : g[1], oz = az ? 0 : g[2];
    let bx = 0, by = 0, bz = 0, B = 0, pace = 0; // the field at the last place looked at, its strength, and how many cells a unit of length along it crosses
    const look = (x, y, z) => {
        const fx = ax ? index(0, x) : ox, fy = ay ? index(1, y) : oy, fz = az ? index(2, z) : oz, i = fx | 0, j = fy | 0, k = fz | 0, wx = fx - i, wy = fy - j, wz = fz - k, c = i * sx + j * sy + k * sz;
        const x1 = ax ? sx : 0, y1 = ay ? sy : 0, a = (1 - wx) * (1 - wy), e = wx * (1 - wy), f = (1 - wx) * wy, h = wx * wy;
        bx = b0[c] * a + b0[c + x1] * e + b0[c + y1] * f + b0[c + x1 + y1] * h;
        by = b1[c] * a + b1[c + x1] * e + b1[c + y1] * f + b1[c + x1 + y1] * h;
        bz = b2[c] * a + b2[c + x1] * e + b2[c + y1] * f + b2[c + x1 + y1] * h;
        if (az) {
            const t = c + sz;
            bx += wz * (b0[t] * a + b0[t + x1] * e + b0[t + y1] * f + b0[t + x1 + y1] * h - bx);
            by += wz * (b1[t] * a + b1[t + x1] * e + b1[t + y1] * f + b1[t + x1 + y1] * h - by);
            bz += wz * (b2[t] * a + b2[t + x1] * e + b2[t + y1] * f + b2[t + x1 + y1] * h - bz);
        }
        if (background) { const o = background.field(x, y, z); bx += o[0]; by += o[1]; bz += o[2]; }
        B = Math.sqrt(bx * bx + by * by + bz * bz);
        pace = Math.max(ax ? Math.abs(bx) / wide[0][i + (wx > 0.5 ? 1 : 0)] : 0, ay ? Math.abs(by) / wide[1][j + (wy > 0.5 ? 1 : 0)] : 0, az ? Math.abs(bz) / wide[2][k + (wz > 0.5 ? 1 : 0)] : 0) / B;
    };
    const inside = (x, y, z) => !((ax && (x < low[0] || x > high[0])) || (ay && (y < low[1] || y > high[1])) || (az && (z < low[2] || z > high[2])));
    const steepest = 0.05; // (a line that comes down by less than this on its way is not taken to come down at all)
    const end = { way: 0, length: 0, field: 0, x: 0, y: 0, z: 0 }; // of the last line followed: the way to its foot (Infinity without one), how long it was in the box, |B| and the place where it ended
    // from a point along the field (sign 1) or against it (−1); each: called with (x, y, z, the length so far, |B|) at every point on the way
    const follow = (x, y, z, sign, each) => {
        let length = 0, gone = false;
        end.way = Infinity;
        for (let q = 0; q < most; q++) {
            look(x, y, z);
            if (each) each(x, y, z, length, B);
            if (!(pace > 1e-6)) break;
            const h = step / pace, r = sign * h / 2 / B, floor = low[up]; // (the middle of the last step may lie under the box, with the foot in it)
            const xm = up === 0 ? Math.max(x + r * bx, floor) : x + r * bx, ym = up === 1 ? Math.max(y + r * by, floor) : y + r * by, zm = up === 2 ? Math.max(z + r * bz, floor) : z + r * bz;
            if (!inside(xm, ym, zm)) { gone = true; break; }
            look(xm, ym, zm);
            if (!(B > 0)) break;
            const t = sign * h / B, xn = ax ? x + t * bx : 0, yn = ay ? y + t * by : 0, zn = az ? z + t * bz : 0, before = up === 0 ? x : up === 1 ? y : z, after = up === 0 ? xn : up === 1 ? yn : zn;
            if (after <= base) { // down: to the height of the feet itself
                const f = (before - base) / (before - after);
                x += f * (xn - x); y += f * (yn - y); z += f * (zn - z);
                if (inside(x, y, z)) look(x, y, z); // (else past the edge of the box on the last step)
                end.way = length += f * h;
                if (each) each(x, y, z, length, B);
                break;
            }
            if (!inside(xn, yn, zn)) { gone = true; break; }
            x = xn; y = yn; z = zn; length += h;
        }
        end.length = length; end.field = B;
        const drop = -sign * (up === 0 ? bx : up === 1 ? by : bz) / B;
        if (gone && drop > steepest) { // out by a side, on the way down
            const far = ((up === 0 ? x : up === 1 ? y : z) - base) / drop, t = sign * far / B, from = [x, y, z];
            if (each) for (let q = 1; q <= 8; q++) each(x + q / 8 * t * bx, y + q / 8 * t * by, z + q / 8 * t * bz, length + q / 8 * far, B);
            end.way = length + far;
            if (ax) x = from[0] + t * bx;
            if (ay) y = from[1] + t * by;
            if (az) z = from[2] + t * bz;
        }
        end.x = x; end.y = y; end.z = z;
        return end;
    };
    return {
        // for the way along the field and the one against it a { way: Float32Array over the cells (the length to the foot; Infinity where
        // the line goes up and out of the box or is never done, NaN for the cells below the base), length (to the foot in the box or to
        // where it left it), field (|B| at the foot), at: the place of the foot along the axes 0 and 1 (Float32Array, two a cell; NaN
        // without one) }
        feet: () => {
            const sides = [1, -1].map(sign => ({ sign, way: new Float32Array(size).fill(NaN), length: new Float32Array(size), field: new Float32Array(size), at: new Float32Array(2 * size).fill(NaN) }));
            for (let k = 0; k < n[2]; k++) for (let j = 0; j < n[1]; j++) for (let i = 0; i < n[0]; i++) {
                const here = [g[0] + i, g[1] + j, g[2] + k], c = m.at(...here);
                if (middle[up][here[up]] <= base) continue;
                for (const side of sides) {
                    const to = follow(ax ? middle[0][here[0]] : 0, ay ? middle[1][here[1]] : 0, az ? middle[2][here[2]] : 0, side.sign);
                    side.way[c] = to.way;
                    side.length[c] = to.length;
                    if (to.way < Infinity) { side.field[c] = to.field; side.at[2 * c] = to.x; side.at[2 * c + 1] = to.y; }
                }
            }
            return sides;
        },
        // the whole line through a point, from where it goes against the field to where it goes along it: { s, B, z (the height) of its
        // points, feet: [whether it has one at the first end, at the last] }
        line: (x, y, z) => {
            const halves = [-1, 1].map(sign => { const points = []; const { way } = follow(x, y, z, sign, (px, py, pz, s, b) => points.push([s, b, up === 0 ? px : up === 1 ? py : pz])); return { points, foot: way < Infinity }; });
            const back = halves[0].points.at(-1)[0], points = [...halves[0].points.slice(1).reverse().map(([s, b, h]) => [back - s, b, h]), ...halves[1].points.map(([s, b, h]) => [back + s, b, h])];
            return { s: points.map(p => p[0]), B: points.map(p => p[1]), z: points.map(p => p[2]), feet: halves.map(h => h.foot) };
        },
    };
};
