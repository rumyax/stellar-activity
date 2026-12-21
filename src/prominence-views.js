import { canvas, projector } from './corona-views.js';

// Pictures of stage 4: the temperature along a line in time, and the lines over the Sun colored by their temperature at the end,
// the condensed plasma drawn bright red above the limb and dark on the disk, as in Hα

// a color for log10 T: condensed plasma red, the transition region violet, the corona from blue to white
const stops = [[4.3, [150, 20, 10]], [4.6, [220, 70, 30]], [5.0, [70, 30, 110]], [5.6, [30, 70, 160]], [6.0, [90, 160, 230]], [6.3, [210, 230, 250]], [6.6, [255, 255, 255]]];
export const thermal = logT => {
    if (logT <= stops[0][0]) return stops[0][1];
    for (let q = 1; q < stops.length; q++) if (logT <= stops[q][0]) {
        const [t0, c0] = stops[q - 1], [t1, c1] = stops[q], w = (logT - t0) / (t1 - t0);
        return c0.map((v, c) => v + (c1[c] - v) * w);
    }
    return stops.at(-1)[1];
};

// T along the corona of a line (rows: the places from the first foot at the bottom) through the samples (columns), from the
// pictures of a run (float32 log10 T then log10 n for each sample)
export const timeDistance = (pictures, offset, samples, points) => {
    const image = Buffer.alloc(3 * samples * points);
    for (let k = 0; k < samples; k++) for (let q = 0; q < points; q++) {
        const color = thermal(pictures[offset + k * points * 2 + q]), p = 3 * ((points - 1 - q) * samples + k);
        image[p] = color[0]; image[p + 1] = color[1]; image[p + 2] = color[2];
    }
    return image;
};

// the lines over the disk: the photosphere dark gray, each cell of each line a short segment, the corona faint in the color of its
// temperature, the condensed plasma (under `cool`) opaque and three times as wide: red off the disk, near black on it. lines:
// [{ xyz, T }]; zoom: the view magnified about the point `focus` (x, y, z in R) brought to the middle
export const linesView = ({ size, scale, inclination }) => {
    const layer = canvas(size, 4), image = Buffer.alloc(3 * size * size);
    const a = new Float64Array(4), b = new Float64Array(4), color = new Float32Array(4);
    return (lines, turn, cool, zoom = 1, focus = null) => {
        const to = projector({ size, scale: scale * zoom, inclination })(turn), middle = size / 2, center = new Float64Array(4);
        if (focus) to(focus[0], focus[1], focus[2], center); else { center[0] = middle; center[1] = middle; }
        const dx = middle - center[0], dy = middle - center[1], radius = scale * zoom;
        layer.clear();
        for (const { xyz, T } of lines) {
            to(xyz[0], xyz[1], xyz[2], a);
            for (let i = 1; i < T.length; i++) {
                to(xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2], b);
                const condensed = T[i] < cool, onDisk = Math.hypot(b[0] - center[0] + (center[0] - middle), b[1] - center[1] + (center[1] - middle)) < radius;
                if (!a[3] && !b[3]) {
                    const length = Math.hypot(b[0] - a[0], b[1] - a[1]), rgb = condensed && onDisk ? [8, 6, 6] : thermal(Math.log10(T[i]));
                    const alpha = (condensed ? 1 : 0.3) * length;
                    color[0] = rgb[0] / 255 * alpha; color[1] = rgb[1] / 255 * alpha; color[2] = rgb[2] / 255 * alpha; color[3] = alpha;
                    for (const w of condensed ? [-1, 0, 1] : [0]) layer.segment(a[0] + dx + w, a[1] + dy, b[0] + dx + w, b[1] + dy, color);
                }
                a.set(b);
            }
        }
        for (let y = 0; y < size; y++) for (let x = 0; x < size; x++) {
            const p = y * size + x, disk = Math.hypot(x + 0.5 - middle - dx, y + 0.5 - middle - dy) < radius ? 48 : 6;
            const cover = Math.min(layer.acc[4 * p + 3], 1);
            for (let c = 0; c < 3; c++) image[3 * p + c] = Math.min(255, disk * (1 - cover) + 255 * Math.min(layer.acc[4 * p + c], 1));
        }
        return image;
    };
};
