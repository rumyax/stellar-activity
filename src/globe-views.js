import { shellLines } from './shell-lines.js';

// Pictures of a shell of the MHD core (stage 6): a quantity on a plane through the axis with lines of the field over it, and the star as it is
// seen, by the light of its disk that the electrons around it scatter and by its own in the extreme ultraviolet

// a color scale between 0 and 1 from a few stops
export const ramp = stops => t => { const f = Math.min(Math.max(t, 0), 1) * (stops.length - 1), i = Math.min(Math.floor(f), stops.length - 2), w = f - i; return stops[i].map((v, c) => v + (stops[i + 1][c] - v) * w); };
export const heat = ramp([[16, 14, 24], [70, 20, 60], [150, 40, 50], [220, 100, 40], [248, 190, 90], [255, 248, 220]]); // temperatures
export const dusk = ramp([[10, 16, 32], [18, 50, 90], [30, 100, 140], [90, 160, 180], [180, 215, 220], [250, 252, 252]]); // densities, speeds

// where a place lies among the middles of the cells: the cell below along each axis and the share of the way to the next
const placing = m => {
    const { g, n, N, middle, active } = m, fine = 4096, r0 = middle[0][0], r1 = middle[0][N[0] - 1], tables = [0, 1].map(d => { const lo = d ? 0 : Math.log(r0), hi = d ? Math.PI : Math.log(r1), t = new Float64Array(fine + 2); for (let q = 0, i = 0; q < fine + 2; q++) { const x = lo + (hi - lo) * q / fine, v = d ? x : Math.exp(x); while (i + 2 < N[d] && middle[d][i + 1] <= v) i++; t[q] = i + (v - middle[d][i]) / (middle[d][i + 1] - middle[d][i]); } return v => { const q = Math.min(Math.max(((d ? v : Math.log(v)) - lo) / (hi - lo) * fine, 0), fine), k = q | 0; return t[k] + (t[k + 1] - t[k]) * (q - k); }; });
    const dp = middle[2][g[2] + 1] - middle[2][g[2]], p0 = middle[2][g[2]];
    return (r, th, ph) => { const fr = tables[0](r), ft = tables[1](th), i = Math.min(fr | 0, N[0] - 2), j = Math.min(ft | 0, N[1] - 2); let k = g[2], wp = 0; if (active[2]) { let f = (ph - p0) / dp; f -= n[2] * Math.floor(f / n[2]); k = g[2] + (f | 0); wp = f - (f | 0); } return [i, j, k, fr - i, ft - j, wp]; };
};
// a quantity over the cells (an array) at any place, by lines between the middles
export const sampler = m => {
    const where = placing(m), { s, active } = m, up = active[2] ? s[2] : 0;
    return (a, r, th, ph = 0) => { const [i, j, k, x, y, z] = where(r, th, ph), c = i + s[1] * j + s[2] * k, flat = c => (a[c] * (1 - x) + a[c + 1] * x) * (1 - y) + (a[c + s[1]] * (1 - x) + a[c + s[1] + 1] * x) * y; return z ? flat(c) * (1 - z) + flat(c + up) * z : flat(c); };
};

// a plane through the axis out to `reach` radii (on the right the half at the longitude `phi`, on the left the other one), size × size pixels:
// value(r, θ, φ) → a share of the scale; lines: how many lines of the field are drawn over it from the surface, closed ones and open ones in
// inks of their own
export const meridian = (m, value, scale, { size = 480, reach = 4, phi = 0, lines = 48, inks = [[235, 200, 120], [150, 200, 255]], ground = [30, 30, 34], far } = {}) => {
    const image = Buffer.alloc(3 * size * size), middle = size / 2, per = reach / middle, put = (x, y, ink, w) => { const X = Math.round(x), Y = Math.round(y); if (X < 0 || Y < 0 || X >= size || Y >= size) return; const p = 3 * (Y * size + X); for (let q = 0; q < 3; q++) image[p + q] = image[p + q] * (1 - w) + ink[q] * w; };
    for (let y = 0; y < size; y++) for (let x = 0; x < size; x++) {
        const X = (x + 0.5 - middle) * per, Z = (middle - y - 0.5) * per, r = Math.hypot(X, Z), p = 3 * (y * size + x), rgb = r < 1 ? ground : scale(value(r, Math.acos(Z / r), X >= 0 ? phi : phi + Math.PI));
        for (let q = 0; q < 3; q++) image[p + q] = rgb[q];
    }
    if (!lines) return image;
    const walk = shellLines(m, { base: 1, step: 0.4, far }), cos = Math.cos(phi), sin = Math.sin(phi);
    for (let q = 0; q < lines; q++) { // from evenly spread colatitudes on both sides
        const t = Math.PI * (q + 0.5) / (lines / 2), side = q < lines / 2 ? 1 : -1, th = side > 0 ? t : t - Math.PI, rho = 1.002 * Math.sin(th) * side, from = [rho * cos, rho * sin, 1.002 * Math.cos(th)], b = walk.look(...from), sign = b.br >= 0 ? 1 : -1, points = [];
        const { way, far: out } = walk.follow(...from, sign, (x, y, z) => points.push([m.active[2] ? x * cos + y * sin : side * Math.hypot(x, y), z])), ink = inks[way < Infinity ? 0 : 1]; // (of a star that is the same all around its axis by how far they are from it)
        if (way === Infinity && !out) continue; // (wound up around the axis: followed to no end)
        for (let i = 1; i < points.length; i++) { const [a, b] = [points[i - 1], points[i]], steps = Math.max(1, Math.ceil(Math.hypot(b[0] - a[0], b[1] - a[1]) / per)); if (Math.hypot(...b) > 1.5 * reach) break; for (let k = 0; k < steps; k++) { const w = k / steps; put(middle + (a[0] + (b[0] - a[0]) * w) / per - 0.5, middle - (a[1] + (b[1] - a[1]) * w) / per - 0.5, ink, 0.55); } }
    }
    return image;
};

// What an electron at r radii makes of the light of the disk (Billings 1966, by van de Hulst 1950; `dark`: the darkening of the limb), in units
// of the brightness of the middle of the disk and of π r_e²/2 cm²: [I_t, what its polarized part has at 90°]. Seen at the angle χ between the
// radius and the line of sight it sends out 2 I_t − sin²χ of the second
export const scattered = (r, dark = 0.6) => {
    const s = 1 / r, s2 = s * s, c = Math.sqrt(Math.max(0, 1 - s2));
    if (r > 30) return [s2 * (1 - dark / 3), s2 * (1 - dark / 3)]; // (from so far the disk is a point)
    const l = Math.log((1 + s) / c) * c * c / s, A = c * s2, B = -(1 - 3 * s2 - l * (1 + 3 * s2)) / 8, C = 4 / 3 - c - c ** 3 / 3, D = (5 + s2 - l * (5 - s2)) / 8;
    return [(1 - dark) * C + dark * D, (1 - dark) * A + dark * B];
};
const electron = Math.PI * 2.8179403e-13 ** 2 / 2; // π r_e²/2, cm²

// along a line of sight that passes the middle of the star at b radii: places s (radii, toward the eye) with their shares of the way, close
// together where it comes nearest; in front of the disk from its surface on
const sights = (b, far, steps = 220) => {
    const out = [], front = b < 1, start = front ? Math.sqrt(1 - b * b) : 0, last = Math.sqrt(far * far - b * b), near = 0.02, top = Math.log(1 + (last - start) / near);
    for (let q = 0; q < steps; q++) { const x0 = near * (Math.exp(top * q / steps) - 1), x1 = near * (Math.exp(top * (q + 1) / steps) - 1); out.push([start + (x0 + x1) / 2, x1 - x0]); if (!front) out.push([-(x0 + x1) / 2, x1 - x0]); }
    return out;
};
// the sum of a(r, θ, φ, s, b) along the line of sight through (x, z), in radii, z up along the axis, the longitude `phi` in the middle of the disk
const through = (a, x, z, far, phi) => { const b = Math.hypot(x, z); let sum = 0; for (const [s, ds] of sights(b, far)) { const r = Math.hypot(b, s); sum += a(r, Math.acos(z / r), phi + Math.atan2(x, s), b) * ds; } return sum; };

// n: log₁₀ of the electrons in a cm³ over the cells; length: cm in a radius. The brightness of the corona that the disk lights up, at the place
// (x, z) beside the star, in units of the brightness of the middle of the disk
export const brightness = (m, n, length, { phi = 0, far = 0.9 * m.lows[0][m.g[0] + m.n[0]] } = {}) => {
    const at = sampler(m);
    return (x, z) => electron * length * through((r, th, ph, b) => { const [t, p] = scattered(r); return 10 ** at(n, r, th, ph) * (2 * t - (b / r) ** 2 * p); }, x, z, far, phi);
};
// and what shines by itself, as bright as `shine` over the cells
export const glowing = (m, shine, { phi = 0, far = 3 } = {}) => { const at = sampler(m); return (x, z) => through((r, th, ph) => at(shine, r, th, ph), x, z, far, phi); };
// a picture out to `reach` radii of value(x, z), as a field of numbers
export const seen = (value, { size = 420, reach = 4, least = 0 } = {}) => {
    const out = new Float32Array(size * size), per = 2 * reach / size;
    for (let y = 0; y < size; y++) for (let x = 0; x < size; x++) { const X = (x + 0.5) * per - reach, Z = reach - (y + 0.5) * per, b = Math.hypot(X, Z); out[y * size + x] = b < least ? NaN : value(X, Z); }
    return out;
};
