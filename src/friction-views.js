import { blurrer } from './blur.js';
import { canvas, linePaints, projector } from './corona-views.js';
import { grayLevel } from './maps.js';

// Pictures of the corona with currents (stage 3): field lines colored by their twist, the Sun in Hα with its filaments and
// prominences, and the synoptic map of the filaments by chirality

// α = J·B / B² (1/R) at the cell centers, from the edge values of J and the face values of B
export const alphaCells = (mf, { nr, ns, np }) => {
    mf.curlB();
    const { Br, Bt, Bp, Jr, Jt, Jp, L, F } = mf, out = new Float32Array(nr * L);
    for (let i = 0; i < nr; i++) for (let j = 0; j < ns; j++) for (let k = 0; k < np; k++) {
        const n = i * L + j * np + k, e = (k + 1) % np;
        const br = (Br[n] + Br[n + L]) / 2, bt = (Bt[i * F + j * np + k] + Bt[i * F + (j + 1) * np + k]) / 2, bp = (Bp[n] + Bp[i * L + j * np + e]) / 2;
        const jr = (Jr[i * F + j * np + k] + Jr[i * F + j * np + e] + Jr[i * F + (j + 1) * np + k] + Jr[i * F + (j + 1) * np + e]) / 4;
        const jt = (Jt[i * L + j * np + k] + Jt[i * L + j * np + e] + Jt[(i + 1) * L + j * np + k] + Jt[(i + 1) * L + j * np + e]) / 4;
        const jp = (Jp[i * F + j * np + k] + Jp[i * F + (j + 1) * np + k] + Jp[(i + 1) * F + j * np + k] + Jp[(i + 1) * F + (j + 1) * np + k]) / 4;
        out[n] = (jr * br + jt * bt + jp * bp) / (br * br + bt * bt + bp * bp + 1e-4);
    }
    return out;
};

// the twist of a traced line, T_w = (1/4π) ∫ α ds in turns, α of the cell at the middle of each segment
export const twistOf = ({ points }, alpha, { nr, ns, np, dr, ds, dp }) => {
    let sum = 0;
    for (let n = 4; n < points.length; n += 4) {
        const x = (points[n] + points[n - 4]) / 2, y = (points[n + 1] + points[n - 3]) / 2, z = (points[n + 2] + points[n - 2]) / 2;
        const r = Math.hypot(x, y, z), i = Math.min(Math.max(Math.floor(Math.log(r) / dr), 0), nr - 1), j = Math.min(Math.max(Math.floor((1 - z / r) / ds), 0), ns - 1);
        const k = Math.min(Math.floor(((Math.atan2(y, x) + 2 * Math.PI) % (2 * Math.PI)) / dp), np - 1);
        sum += alpha[i * ns * np + j * np + k] * Math.hypot(points[n] - points[n - 4], points[n + 1] - points[n - 3], points[n + 2] - points[n - 2]);
    }
    return sum / (4 * Math.PI);
};

// closed lines from white (untwisted) to green (a turn or more), open ones by polarity as in stage 2
export const byTwist = line => {
    if (line.open) return line.sign > 0 ? linePaints.positive : linePaints.negative;
    const t = Math.min(Math.abs(line.twist), 1);
    return [1 - 0.7 * t, 1, 1 - 0.6 * t, 0.35 + 0.45 * t];
};

// The Sun in Hα: a dark red chromospheric disk, darker toward the limb; the dips seen against the disk absorb (filaments), those
// beyond the limb shine (prominences). A dip cell stands for prominence plasma filling its volume; `opacity` per R of column
export const halpha = ({ size, scale, inclination, opacity }) => {
    const project = projector({ size, scale, inclination }), layer = canvas(size, 2), smooth = blurrer(size), image = Buffer.alloc(3 * size * size);
    const absorb = new Float64Array(size * size), shine = new Float64Array(size * size), point = new Float64Array(4), area = 1 / (scale * scale), middle = size / 2;
    return (list, { rFace, sFace, ds, dp }, turn) => {
        const to = project(turn), n = 4, share = 1 / n ** 3;
        layer.clear();
        for (const d of list) for (let q = 0; q < n ** 3; q++) { // 4 × 4 × 4 points filling the cell, so that it shows whole
            const a = q % n, b = Math.floor(q / n) % n, e = Math.floor(q / n / n);
            const r = rFace[d.i] + (e + 0.5) / n * (rFace[d.i + 1] - rFace[d.i]), s = sFace[d.j] - (a + 0.5) / n * ds, c = Math.sqrt(1 - s * s), phi = (d.k + (b + 0.5) / n) * dp;
            to(r * c * Math.cos(phi), r * c * Math.sin(phi), r * s, point);
            if (point[3]) continue;
            const X = (point[0] - middle) / scale, Y = (middle - point[1]) / scale, onDisk = X * X + Y * Y < 1, column = share * d.volume / area;
            layer.segment(point[0], point[1], point[0] + 0.01, point[1], onDisk ? [column, 0] : [0, column]);
        }
        for (let p = 0; p < size * size; p++) { absorb[p] = layer.acc[2 * p]; shine[p] = layer.acc[2 * p + 1]; }
        smooth(absorb, absorb, 1.2);
        smooth(shine, shine, 1.2);
        for (let py = 0; py < size; py++) for (let px = 0; px < size; px++) {
            const p = py * size + px, X = (px + 0.5 - middle) / scale, Y = (middle - py - 0.5) / scale, d2 = X * X + Y * Y, q = 3 * p;
            if (d2 < 1) {
                const mu = Math.sqrt(1 - d2), light = (0.55 + 0.45 * mu) * Math.exp(-opacity * absorb[p]);
                image[q] = 235 * light; image[q + 1] = 70 * light; image[q + 2] = 45 * light;
            } else {
                const glow = 1 - Math.exp(-0.6 * opacity * shine[p]);
                image[q] = 255 * glow; image[q + 1] = 110 * glow; image[q + 2] = 120 * glow;
            }
        }
        return image;
    };
};

// the chirality of the filament channels by time and latitude, the north at the top: each column a record of [dextral, sinistral] weights
// by bands of latitude from the south pole; orange where the dextral ones prevail, blue where the sinistral, and the paler the more they
// balance or the less there is of either
export const chiralityMap = (columns, width, height) => {
    const image = Buffer.alloc(3 * width * height), sums = columns.flat().map(([d, s]) => d + s).filter(v => v > 0).sort((a, b) => a - b), full = sums[Math.floor(0.8 * sums.length)] ?? 1;
    for (let x = 0; x < width; x++) {
        const column = columns[Math.min(Math.floor((x + 0.5) / width * columns.length), columns.length - 1)];
        for (let y = 0; y < height; y++) {
            const [dextral, sinistral] = column[column.length - 1 - Math.min(Math.floor((y + 0.5) / height * column.length), column.length - 1)], all = dextral + sinistral;
            const share = all ? Math.abs(dextral - sinistral) / all * Math.min(1, Math.sqrt(all / full)) : 0, color = dextral > sinistral ? [230, 105, 10] : [10, 110, 200];
            for (let q = 0; q < 3; q++) image[3 * (y * width + x) + q] = 247 + (color[q] - 247) * share;
        }
    }
    return image;
};

// the synoptic map of the photosphere (gray, linear to ±saturation G) with the filaments of `groups` over it, dextral orange and
// sinistral cyan, their columns of the corona's grid placed by latitude and longitude
export const filamentMap = (groups, field, { nTheta, nPhi }, { ns, np }, width, height, saturation) => {
    const image = Buffer.alloc(3 * width * height);
    for (let y = 0; y < height; y++) for (let x = 0; x < width; x++) {
        const j = Math.min(Math.floor((y + 0.5) / height * nTheta), nTheta - 1), i = Math.min(Math.floor((x + 0.5) / width * nPhi), nPhi - 1);
        image.fill(Math.round(255 * grayLevel(field[j * nPhi + i], saturation)), 3 * (y * width + x), 3 * (y * width + x) + 3);
    }
    const colors = { 1: [255, 150, 30], '-1': [40, 200, 255], 0: [200, 200, 200] };
    for (const g of groups) for (const { j, k } of g.columns) {
        const s0 = 1 - j * 2 / ns, s1 = 1 - (j + 1) * 2 / ns; // the column's s range: rows of the map by latitude
        const y0 = Math.floor((Math.PI / 2 - Math.asin(s0)) / Math.PI * height), y1 = Math.ceil((Math.PI / 2 - Math.asin(s1)) / Math.PI * height);
        const x0 = Math.floor(k / np * width), x1 = Math.ceil((k + 1) / np * width), color = colors[g.chirality];
        for (let y = Math.max(y0, 0); y < Math.min(y1, height); y++) for (let x = x0; x < Math.min(x1, width); x++) image.set(color, 3 * (y * width + x));
    }
    return image;
};
