import { Rsun } from './constants.js';
import { blurrer } from './blur.js';
import { upright } from './heating.js';
import { diverging, grayLevel } from './maps.js';
import { spread, steadyLine } from './steady.js';
import { losses } from './thread.js';

// Pictures of the corona (stage 2): field lines over the disk, the source-surface map with its neutral line, the map of the open
// field, and synthetic EUV and X-ray images of loops whose temperature and density follow from what the law of heating gives them

// Projection of the star frame (axis z, longitude from x toward y) into a view like those of render.js: the axis leaning by
// `inclination` from the line of sight, the star turned by `turn`, `scale` pixels per R. out = [px, py, depth toward the viewer,
// hidden behind the disk 1 or 0]
export const projector = ({ size, scale, inclination }) => {
    const i = inclination * Math.PI / 180, si = Math.sin(i), ci = Math.cos(i), middle = size / 2;
    return turn => {
        const ct = Math.cos(turn), st = Math.sin(turn);
        return (x, y, z, out) => {
            const xr = x * ct - y * st, yr = x * st + y * ct, X = yr, Y = -xr * ci + z * si, Z = xr * si + z * ci;
            out[0] = middle + X * scale;
            out[1] = middle - Y * scale;
            out[2] = Z;
            out[3] = X * X + Y * Y < 1 && Z < 0 ? 1 : 0;
            return out;
        };
    };
};

// light laid along projected segments into an accumulation buffer of `channels` values a pixel, each point split among its four
// nearest pixels
export const canvas = (size, channels, Store = Float32Array) => {
    const acc = new Store(channels * size * size);
    const plot = (x, y, values) => {
        const fx = x - 0.5, fy = y - 0.5, ix = Math.floor(fx), iy = Math.floor(fy), wx = fx - ix, wy = fy - iy;
        for (const [dx, dy, w] of [[0, 0, (1 - wx) * (1 - wy)], [1, 0, wx * (1 - wy)], [0, 1, (1 - wx) * wy], [1, 1, wx * wy]]) {
            const px = ix + dx, py = iy + dy;
            if (px < 0 || py < 0 || px >= size || py >= size || w === 0) continue;
            const p = channels * (py * size + px);
            for (let c = 0; c < channels; c++) acc[p + c] += w * values[c];
        }
    };
    const part = new Store(channels);
    const segment = (x0, y0, x1, y1, values) => { // values: the total over the segment, spread evenly along it
        const steps = Math.max(1, Math.ceil(Math.hypot(x1 - x0, y1 - y0) / 0.7));
        for (let c = 0; c < channels; c++) part[c] = values[c] / steps;
        for (let s = 0; s < steps; s++) {
            const t = (s + 0.5) / steps;
            plot(x0 + (x1 - x0) * t, y0 + (y1 - y0) * t, part);
        }
    };
    return { acc, segment, clear: () => acc.fill(0) };
};

// Field lines over a background image (the magnetogram of the disk): closed ones white, open ones orange where they leave from
// positive field and blue from negative, or as paint(line) says ([r, g, b, α]). Each pixel takes ∑ color·α over the lines and keeps
// 1 − min(∑α, 1) of the background
export const linePaints = { closed: [0.95, 0.95, 0.95, 0.35], positive: [1, 0.55, 0.12, 0.9], negative: [0.25, 0.6, 1, 0.9] };
const byKind = line => line.open ? line.sign > 0 ? linePaints.positive : linePaints.negative : linePaints.closed;
export const lineView = ({ size, scale, inclination }) => {
    const project = projector({ size, scale, inclination }), layer = canvas(size, 4), image = Buffer.alloc(3 * size * size);
    const a = new Float64Array(4), b = new Float64Array(4), color = new Float32Array(4);
    return (lines, background, turn, paint = byKind) => {
        const to = project(turn);
        layer.clear();
        for (const line of lines) {
            const [r, g, bl, alpha] = paint(line), points = line.points;
            to(points[0], points[1], points[2], a);
            for (let n = 4; n < points.length; n += 4) {
                to(points[n], points[n + 1], points[n + 2], b);
                if (!a[3] && !b[3]) {
                    const length = Math.hypot(b[0] - a[0], b[1] - a[1]);
                    color[0] = r * alpha * length; color[1] = g * alpha * length; color[2] = bl * alpha * length; color[3] = alpha * length;
                    layer.segment(a[0], a[1], b[0], b[1], color);
                }
                a.set(b);
            }
        }
        for (let p = 0; p < size * size; p++) {
            const cover = Math.min(layer.acc[4 * p + 3], 1), keep = 1 - cover;
            for (let c = 0; c < 3; c++) image[3 * p + c] = Math.min(255, background[3 * p + c] * keep + 255 * Math.min(layer.acc[4 * p + c], 1));
        }
        return image;
    };
};

// B_r on the source surface as a width × height map (longitude 0–360° from the left, latitude from +90° at the top, rows of the
// corona's s cells by their latitude), red positive and blue negative, square-root scaled to its own largest |B|, the neutral line
// (the heliospheric current sheet) in black
export const sourceMap = (top, { ns, np, sCell }, width, height) => {
    const image = Buffer.alloc(3 * width * height), values = new Float64Array(width * height);
    const peak = top.reduce((m, v) => Math.max(m, Math.abs(v)), 0) || 1;
    for (let y = 0; y < height; y++) {
        const s = Math.sin(Math.PI / 2 - Math.PI * (y + 0.5) / height); // the latitude of the pixel row
        let j = 0;
        while (j < ns - 1 && sCell[j + 1] >= s) j++;
        const j1 = Math.min(j + 1, ns - 1), w = j1 === j ? 0 : Math.min(Math.max((sCell[j] - s) / (sCell[j] - sCell[j1]), 0), 1);
        for (let x = 0; x < width; x++) {
            const k = Math.min(Math.floor((x + 0.5) / width * np), np - 1), v = top[j * np + k] * (1 - w) + top[j1 * np + k] * w;
            values[y * width + x] = v;
            diverging(v, peak, image, 3 * (y * width + x));
        }
    }
    for (let y = 0; y < height; y++) for (let x = 0; x < width; x++) { // the neutral line: a sign change toward the right or below
        const v = values[y * width + x], right = x + 1 < width ? values[y * width + x + 1] : values[y * width], below = y + 1 < height ? values[(y + 1) * width + x] : v;
        if (v * right <= 0 || v * below <= 0) image.fill(0, 3 * (y * width + x), 3 * (y * width + x) + 3);
    }
    return image;
};

// the tilt of the current sheet: the highest |latitude| (degrees) the neutral line of the source surface reaches, scanning each
// column of the corona's grid for sign changes between neighboring rows
export const sheetTilt = (top, { ns, np, sCell }) => {
    let tilt = 0;
    for (let k = 0; k < np; k++) for (let j = 0; j < ns - 1; j++) {
        const a = top[j * np + k], b = top[(j + 1) * np + k];
        if (a * b > 0 || a === b) continue;
        const s = sCell[j] + (sCell[j + 1] - sCell[j]) * a / (a - b);
        tilt = Math.max(tilt, Math.abs(Math.asin(s)) * 180 / Math.PI);
    }
    return tilt;
};

// The open field on the photosphere: a line traced from the middle of each cell of a rows × 2 rows latitude–longitude grid. Returns
// the map (+1 open from positive field, −1 from negative, 0 closed), the open share of the area, and the mean latitude down to which
// the polar caps stay open in each column (north and south, degrees)
export const openField = (trace, rows) => {
    const columns = 2 * rows, map = new Int8Array(rows * columns);
    let open = 0, total = 0;
    for (let j = 0; j < rows; j++) {
        const theta = Math.PI * (j + 0.5) / rows, weight = Math.sin(theta);
        for (let i = 0; i < columns; i++) {
            const line = trace(theta, 2 * Math.PI * (i + 0.5) / columns);
            map[j * columns + i] = line.open ? line.sign : 0;
            total += weight;
            if (line.open) open += weight;
        }
    }
    const capEdge = north => { // the latitude where the cap's open run from the pole ends, averaged over the columns
        let sum = 0;
        for (let i = 0; i < columns; i++) {
            let j = north ? 0 : rows - 1;
            while (j >= 0 && j < rows && map[j * columns + i] !== 0) j += north ? 1 : -1;
            sum += 90 - 180 * (north ? j : rows - 1 - j) / rows;
        }
        return sum / columns * (north ? 1 : -1);
    };
    return { map, rows, columns, share: open / total, north: capEdge(true), south: capEdge(false) };
};

// the open-field map over the photospheric magnetogram (gray, linear to ±saturation G): open from positive field tinted orange,
// from negative blue
export const openMap = ({ map, rows, columns }, field, { nTheta, nPhi }, width, height, saturation) => {
    const image = Buffer.alloc(3 * width * height), tints = { 1: [255, 140, 30], '-1': [60, 140, 255] };
    for (let y = 0; y < height; y++) for (let x = 0; x < width; x++) {
        const j = Math.min(Math.floor((y + 0.5) / height * nTheta), nTheta - 1), i = Math.min(Math.floor((x + 0.5) / width * nPhi), nPhi - 1);
        const gray = 255 * grayLevel(field[j * nPhi + i], saturation), state = map[Math.min(Math.floor((y + 0.5) / height * rows), rows - 1) * columns + Math.min(Math.floor((x + 0.5) / width * columns), columns - 1)];
        const p = 3 * (y * width + x), tint = tints[state];
        for (let c = 0; c < 3; c++) image[p + c] = tint ? 0.45 * gray + 0.55 * tint[c] : gray;
    }
    return image;
};

// Synthetic images of the hot corona. Each traced line stands for a flux tube of the flux of its seed; a closed one is a loop heated by
// the one law of heating (`law`, heating.js) and in its steady state (steady.js), or, where it has none that lasts, in the nearest to it:
// such lines breathe and rain about it. Those shorter than 0.02 R stay in the chromosphere and the transition region. Open lines
// get 1 MK and a base density `open` (cm⁻³) that falls with height on the scale of 50 Mm, a few times below that of the quiet loops,
// so the coronal holes stay dark. The emission of a point is n² G(T) times the tube's cross-section flux / |B|, G the response of a
// channel: one like the 193 Å band of AIA (Fe XII, a Gaussian in log T around 1.6 MK) and one of soft X-rays (rising past 2.5 MK).
// The tubes are wider than a line, so the images are blurred by `blur` pixels. Returns draw(turn) → two Float32Arrays of column
// emission (cm⁻⁵) on the image, the hottest temperature of each line, and the sums over the closed ones: their heat and what of it
// they radiate above 0.3 MK (erg s⁻¹; the rest goes down into the transition regions), and how many of them have no steady state
// that lasts
export const hotCorona = (lines, { size, scale, inclination, law, open, blur }) => {
    const responses = [T => Math.exp(-((Math.log10(T) - 6.2) ** 2) / (2 * 0.15 ** 2)), T => 1 / (1 + (2.5e6 / T) ** 4)], sums = { heat: 0, light: 0, restless: 0 };
    const loops = lines.map(line => {
        const points = Float64Array.from(line.points), count = points.length / 4, weights = new Float64Array(2 * count), tube = line.flux * Rsun * Rsun / (line.closed ? 2 : 1); // (Mx; a loop is drawn from both its feet: half of it to each)
        const shine = (n, density, T, B = points[4 * n + 3]) => {
            const emission = density * density * tube / Math.max(B, 0.1);
            responses.forEach((G, q) => { weights[2 * n + q] = emission * G(T); });
        }, high = n => (Math.hypot(points[4 * n], points[4 * n + 1], points[4 * n + 2]) - 1) * Rsun;
        if (!line.closed) { for (let n = 0; n < count; n++) shine(n, open * Math.exp(-high(n) / 5e9), 1e6); return { points, weights, T: 1e6, closed: false }; }
        if (line.length < 0.02) return { points, weights, T: 0, closed: true };
        // the last step of the tracing ends under the photosphere: back to it along that step
        const last = 4 * (count - 1), over = high(count - 2), part = over / (over - high(count - 1));
        if (part > 0 && part < 1) for (let q = 0; q < 4; q++) points[last + q] = points[last - 4 + q] + part * (points[last + q] - points[last - 4 + q]);
        const s = [0], B = [], z = [];
        for (let n = 0; n < count; n++) {
            if (n) s.push(s[n - 1] + Math.hypot(points[4 * n] - points[4 * n - 4], points[4 * n + 1] - points[4 * n - 3], points[4 * n + 2] - points[4 * n - 2]) * Rsun);
            B.push(points[4 * n + 3]);
            z.push(Math.max(high(n), 0));
        }
        const through = [[0, 1], [count - 1, count - 2]].map(([a, b]) => B[a] * Math.min(1, Math.abs(high(b) - high(a)) / Math.abs(s[b] - s[a]))); // |B_r| at the feet, by the way the line goes
        const stands = upright(s[count - 1], [B[0], B[count - 1]], through), { s: at, arrays: [slanting, height] } = spread(s, [B, z], 120), field = slanting.map((b, q) => stands(at[q], b)), { T, n: density, steady } = steadyLine({ s: at, B: field, z: height, H: law.along(at, field) });
        for (let n = 0, q = 0; n < count; n++) {
            while (q < at.length - 2 && at[q + 1] < s[n]) q++;
            const f = (s[n] - at[q]) / (at[q + 1] - at[q]);
            shine(n, density[q] + f * (density[q + 1] - density[q]), T[q] + f * (T[q + 1] - T[q]), stands(s[n], B[n]));
        }
        for (let q = 1; q < at.length; q++) sums.light += tube * (at[q] - at[q - 1]) / 2 * (density[q] ** 2 * losses(T[q]) / field[q] + density[q - 1] ** 2 * losses(T[q - 1]) / field[q - 1]);
        sums.heat += tube * (law.power(field[0]) + law.power(field.at(-1)));
        if (!steady) sums.restless++;
        return { points, weights, T: Math.max(...T), closed: true };
    });
    const project = projector({ size, scale, inclination }), layer = canvas(size, 2, Float64Array), area = (Rsun / scale) ** 2, smooth = blurrer(size);
    const a = new Float64Array(4), b = new Float64Array(4), values = new Float64Array(2);
    const draw = turn => {
        const to = project(turn);
        layer.clear();
        for (const { points, weights } of loops) {
            to(points[0], points[1], points[2], a);
            for (let n = 1; n < points.length / 4; n++) {
                to(points[4 * n], points[4 * n + 1], points[4 * n + 2], b);
                if (!a[3] && !b[3]) {
                    const dl = Math.hypot(points[4 * n] - points[4 * n - 4], points[4 * n + 1] - points[4 * n - 3], points[4 * n + 2] - points[4 * n - 2]) * Rsun / area;
                    values[0] = 0.5 * (weights[2 * n] + weights[2 * n - 2]) * dl;
                    values[1] = 0.5 * (weights[2 * n + 1] + weights[2 * n - 1]) * dl;
                    layer.segment(a[0], a[1], b[0], b[1], values);
                }
                a.set(b);
            }
        }
        const raw = [new Float64Array(size * size), new Float64Array(size * size)], out = [new Float32Array(size * size), new Float32Array(size * size)];
        for (let p = 0; p < size * size; p++) { raw[0][p] = layer.acc[2 * p]; raw[1][p] = layer.acc[2 * p + 1]; }
        raw.forEach((image, c) => { smooth(image, image, blur); out[c].set(image); });
        return out;
    };
    return { draw, temperatures: loops.map(l => l.T), closed: loops.map(l => l.closed), ...sums };
};

// a column emission image into RGB in a log scale from top/10^decades to top, through a palette of stops
export const palettes = {
    euv: [[0, 0, 0], [52, 20, 6], [140, 62, 18], [214, 128, 52], [245, 200, 140], [255, 255, 240]],
    xray: [[0, 0, 0], [10, 25, 60], [30, 70, 140], [90, 140, 210], [190, 215, 245], [255, 255, 255]]
};
export const shade = (values, top, decades, stops) => {
    const image = Buffer.alloc(3 * values.length), floor = Math.log10(top) - decades;
    for (let p = 0; p < values.length; p++) {
        const t = values[p] > 0 ? Math.min(Math.max((Math.log10(values[p]) - floor) / decades, 0), 1) : 0;
        const f = t * (stops.length - 1), k = Math.min(Math.floor(f), stops.length - 2), w = f - k;
        for (let c = 0; c < 3; c++) image[3 * p + c] = stops[k][c] + (stops[k + 1][c] - stops[k][c]) * w;
    }
    return image;
};

// the value below which a share of the lit pixels lies: for a scale that a few very bright pixels do not set
export const percentile = (values, share) => {
    const lit = Array.from(values).filter(v => v > 0).sort((x, y) => x - y);
    return lit.length ? lit[Math.min(lit.length - 1, Math.floor(share * lit.length))] : 1;
};
