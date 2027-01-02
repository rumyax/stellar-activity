// The lines of the field in a shell of the MHD core and their feet (stage 6; feet.js has them in a box): from a point a line is followed by
// the midpoint rule, `step` of a cell at a time, the field between the middles of the cells by linear interpolation of its parts along r̂, θ̂
// and φ̂, until it comes down to the radius `base`, where it has a foot, or gets out to `far`, from where it is taken to go on for ever.
// The places are kept as x, y and z, so that a line goes over a pole like over any other place; of a shell that is the same all around the
// axis the lines run through all longitudes as well. Lengths and fields in the units of the core
export const shellLines = (m, { base = m.lows[0][m.g[0]], far = m.lows[0][m.g[0] + m.n[0]] * 0.95, step = 0.5, most = 3000, follows = 0 } = {}) => {
    const { g, n, N, middle, wide, s, size, active, sphere: ball } = m, [b0, b1, b2] = m.cb;
    if (!ball) throw new Error('shell-lines.js follows lines in a shell, feet.js in a box');
    // the fractional index of a radius or a colatitude among the middles of the cells, from a fine table
    const fine = 16384, tables = [0, 1].map(d => {
        const low = d ? 0 : middle[0][0], high = d ? Math.PI : middle[0][N[0] - 1], per = fine / (high - low), table = new Float64Array(fine + 2);
        if (!active[d]) return { low, per: 0, table };
        for (let q = 0, i = 0; q <= fine + 1; q++) { const x = low + q / per; while (i + 2 < N[d] && middle[d][i + 1] <= x) i++; table[q] = i + (x - middle[d][i]) / (middle[d][i + 1] - middle[d][i]); }
        return { low, per, table };
    });
    const data = new Float32Array(2 * (fine + 2)); // (both, for the GPU)
    tables.forEach(({ table }, d) => data.set(table, d * (fine + 2)));
    const index = ({ low, per, table }, x) => { const q = Math.min(Math.max((x - low) * per, 0), fine), i = q | 0; return table[i] + (table[i + 1] - table[i]) * (q - i); };
    const round = active[2], turn = 2 * Math.PI, dp = wide[2][g[2]], p0 = middle[2][g[2]], sy = s[1], sz = round ? s[2] : 0, oz = round ? 0 : g[2] * s[2];
    const at = { r: 0, br: 0, bt: 0, bp: 0, x: 0, y: 0, z: 0, size: 0, pace: 0 }; // the field at the last place looked at, along the sphere and along the axes, its strength, and how many cells a unit of length along it crosses
    const look = (x, y, z) => {
        const flat = Math.sqrt(x * x + y * y), r = Math.sqrt(flat * flat + z * z), cosT = z / r, sinT = flat / r, cosP = flat > 0 ? x / flat : 1, sinP = flat > 0 ? y / flat : 0;
        const fr = index(tables[0], r), ft = active[1] ? index(tables[1], Math.acos(Math.min(1, Math.max(-1, cosT)))) : g[1], i = Math.min(fr | 0, N[0] - 2), j = ft | 0, wr = fr - i, wt = ft - j;
        let c = i + j * sy + oz, wp = 0;
        if (round) { let fp = (Math.atan2(y, x) - p0) / dp; fp -= n[2] * Math.floor(fp / n[2]); const k = fp | 0; wp = fp - k; c += (k + g[2]) * sz; }
        const up = active[1] ? sy : 0, w00 = (1 - wr) * (1 - wt), w10 = wr * (1 - wt), w01 = (1 - wr) * wt, w11 = wr * wt;
        const level = (b, c) => b[c] * w00 + b[c + 1] * w10 + b[c + up] * w01 + b[c + up + 1] * w11;
        let br = level(b0, c), bt = level(b1, c), bp = level(b2, c);
        if (wp > 0) { const t = c + sz; br += wp * (level(b0, t) - br); bt += wp * (level(b1, t) - bt); bp += wp * (level(b2, t) - bp); }
        const out = br * sinT + bt * cosT;
        at.r = r; at.br = br; at.bt = bt; at.bp = bp; at.x = out * cosP - bp * sinP; at.y = out * sinP + bp * cosP; at.z = br * cosT - bt * sinT;
        at.size = Math.sqrt(br * br + bt * bt + bp * bp);
        at.pace = Math.max(Math.abs(br) / wide[0][Math.round(fr)], active[1] ? Math.sqrt(bt * bt + bp * bp) / (r * wide[1][Math.round(ft)]) : 0) / at.size;
        return at;
    };
    const end = { way: 0, length: 0, field: 0, through: 0, x: 0, y: 0, z: 0, far: false, sum: 0 }; // of the last line followed: the way to its foot (Infinity without one), |B| and |B_r| there, the place, whether it got out, and ∫ B^follows ds
    // from a place along the field (sign 1) or against it (−1); each: called with (x, y, z, the length so far, |B|) at every point on the way
    const follow = (x, y, z, sign, each) => {
        let length = 0, sum = 0;
        end.way = Infinity; end.far = false;
        let here = look(x, y, z), r = here.r;
        for (let q = 0; q < most; q++) {
            if (each) each(x, y, z, length, here.size);
            if (!(here.size > 0)) break;
            const h = step / Math.max(here.pace, 1e-9), a = sign * h / 2 / here.size;
            look(x + a * here.x, y + a * here.y, z + a * here.z);
            if (!(at.size > 0)) break;
            const t = sign * h / at.size, xn = x + t * at.x, yn = y + t * at.y, zn = z + t * at.z, rn = Math.sqrt(xn * xn + yn * yn + zn * zn);
            if (rn <= base) { // down: to the radius of the feet itself
                const f = Math.min(1, Math.max(0, (r - base) / (r - rn || 1)));
                x += f * (xn - x); y += f * (yn - y); z += f * (zn - z); length += f * h; sum += f * h * at.size ** follows;
                look(x, y, z);
                end.way = length;
                if (each) each(x, y, z, length, at.size);
                break;
            }
            x = xn; y = yn; z = zn; r = rn; length += h; sum += h * at.size ** follows;
            here = look(x, y, z);
            if (r >= far) { end.far = true; if (each) each(x, y, z, length, here.size); break; }
        }
        end.length = length; end.field = at.size; end.through = Math.abs(at.br); end.sum = sum; end.x = x; end.y = y; end.z = z;
        return end;
    };
    const place = (i, j, k) => { const r = middle[0][i], t = middle[1][j], p = round ? middle[2][k] : 0; return [r * Math.sin(t) * Math.cos(p), r * Math.sin(t) * Math.sin(p), r * Math.cos(t)]; };
    return {
        look, follow, tables: { fine, data, low: tables.map(t => t.low), per: tables.map(t => t.per), base, far, step, most },
        // of every cell the two ways of its line: along the field and against it { way (Infinity without a foot), through (|B_r| at the foot),
        // field (|B| there), far (1 where it gets out), sum (∫ B^follows ds) }, arrays over the cells
        feet: () => {
            const sides = [1, -1].map(sign => ({ sign, way: new Float32Array(size).fill(NaN), through: new Float32Array(size), field: new Float32Array(size), sum: new Float32Array(size), far: new Uint8Array(size) }));
            for (let k = g[2]; k < g[2] + n[2]; k++) for (let j = g[1]; j < g[1] + n[1]; j++) for (let i = g[0]; i < g[0] + n[0]; i++) {
                const c = m.at(i, j, k), [x, y, z] = place(i, j, k);
                for (const side of sides) { const to = follow(x, y, z, side.sign); side.way[c] = to.way; side.through[c] = to.through; side.field[c] = to.field; side.sum[c] = to.sum; side.far[c] = to.far ? 1 : 0; }
            }
            return sides;
        },
        // the whole line through a place, from where it goes against the field to where it goes along it: { s, B, r of its points, feet: [whether
        // it has one at the first end, at the last], points: [x, y, z] }
        line: (x, y, z) => {
            const halves = [-1, 1].map(sign => { const points = []; const { way } = follow(x, y, z, sign, (px, py, pz, s, b) => points.push([s, b, Math.hypot(px, py, pz), px, py, pz])); return { points, foot: way < Infinity }; });
            const back = halves[0].points.at(-1)[0], all = [...halves[0].points.slice(1).reverse().map(([s, ...rest]) => [back - s, ...rest]), ...halves[1].points.map(([s, ...rest]) => [back + s, ...rest])];
            return { s: all.map(p => p[0]), B: all.map(p => p[1]), r: all.map(p => p[2]), points: all.map(p => p.slice(3)), feet: halves.map(h => h.foot) };
        },
        place,
    };
};

// What the law of heating (heating.js) leaves in every cell of a shell, by its field and the ways along its line to the feet (erg cm⁻³ s⁻¹, for
// u, the units of the core): a closed line gets it from both feet, one that gets out from its foot alone, one without any foot none. What
// goes up a foot goes by the flux through the surface, |B_r|, for that stands upright on the Sun (docs/architecture.md, "The heating"),
// but for no less of it than a twentieth of |B|. A cell gets what is left at its middle, those of the two lowest rows the mean over
// `places` along the radius, the colatitude and the longitude: lines that turn back under the middle of the lowest cell, and the steep
// fall close to the feet, hold a ninth of all the heat of a star at a minimum on cells of 9 Mm → { heating (over the cells), open (1 for a cell
// on a line that gets out, 2 without a foot, by its middle) }
export const places = [4, 2, 1];
export const shellHeating = (m, u, law, options) => {
    const { follows } = law.numbers, lines = shellLines(m, { ...options, follows: follows ?? 0 }), { g, n, middle, wide, lows, active } = m, heating = new Float64Array(m.size), open = new Uint8Array(m.size), spots = places.map((count, d) => d === 2 && !active[2] || d === 1 && !active[1] ? [0] : Array.from({ length: count }, (_, q) => (q + 0.5) / count - 0.5));
    const left = (r, t, p) => { // at a place: [what is left there, whether its line is open]
        const x = r * Math.sin(t) * Math.cos(p), y = r * Math.sin(t) * Math.sin(p), z = r * Math.cos(t), B = lines.look(x, y, z).size * u.field;
        const [one, other] = [1, -1].map(sign => { const { way, through, field, sum } = lines.follow(x, y, z, sign); return { way: way * u.length, through: Math.max(through, 0.05 * field) * u.field, sum }; }), feet = [one, other].filter(end => end.way < Infinity);
        if (feet.length === 2) return [law.rate(B, one.way, one.through, other.way, other.through, follows === null ? null : (one.sum + other.sum) * u.length * u.field ** follows), 0];
        return feet.length ? [law.rate(B, feet[0].way, feet[0].through, Infinity, 1), 1] : [0, 2];
    };
    for (let k = g[2]; k < g[2] + n[2]; k++) for (let j = g[1]; j < g[1] + n[1]; j++) for (let i = g[0]; i < g[0] + n[0]; i++) {
        const c = m.at(i, j, k), r = middle[0][i], t = middle[1][j], p = active[2] ? middle[2][k] : 0;
        [heating[c], open[c]] = left(r, t, p);
        if (i >= g[0] + 2) continue;
        let sum = 0, all = 0;
        for (const a of spots[0]) for (const b of spots[1]) for (const e of spots[2]) { const w = Math.sin(t + b * wide[1][j]); all += w; sum += w * left(lows[0][i] + (a + 0.5) * wide[0][i], t + b * wide[1][j], p + e * wide[2][k])[0]; }
        heating[c] = sum / all;
    }
    return { heating, open };
};
