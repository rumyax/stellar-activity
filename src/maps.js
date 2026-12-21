// Images of maps as raw RGB: the synoptic map (longitude × latitude) and the butterfly diagram (time × latitude), their color
// scales, and the copying of an image into another

// the field to a gray level within [0, 1]: 0.5 at zero, white at +saturation, black at −saturation; linear (power 1), as
// magnetograms are shown, or square-root scaled (power 0.5) so that the weak fields of the streams and the poles show too
export const grayLevel = (B, saturation, power = 1) => 0.5 + 0.5 * Math.sign(B) * Math.min((Math.abs(B) / saturation) ** power, 1);

// a diverging scale, blue negative to red positive through near white (ColorBrewer RdBu), square-root scaled
const rdbu = [[33, 102, 172], [103, 169, 207], [209, 229, 240], [247, 247, 247], [253, 219, 199], [239, 138, 98], [178, 24, 43]];
export const diverging = (B, saturation, image, p) => {
    const f = grayLevel(B, saturation, 0.5) * (rdbu.length - 1), k = Math.min(Math.floor(f), rdbu.length - 2), w = f - k;
    for (let c = 0; c < 3; c++) image[p + c] = rdbu[k][c] + (rdbu[k + 1][c] - rdbu[k][c]) * w;
};

// a synoptic map in gray, linear: longitude 0–360° from the left, latitude from +90° at the top, each pixel the nearest cell
export const synoptic = (field, { nTheta, nPhi }, width, height, saturation) => {
    const image = Buffer.alloc(3 * width * height);
    for (let y = 0; y < height; y++) {
        const j = Math.min(Math.floor((y + 0.5) / height * nTheta), nTheta - 1);
        for (let x = 0; x < width; x++) {
            const i = Math.min(Math.floor((x + 0.5) / width * nPhi), nPhi - 1), level = Math.round(255 * grayLevel(field[j * nPhi + i], saturation)), p = 3 * (y * width + x);
            image[p] = image[p + 1] = image[p + 2] = level;
        }
    }
    return image;
};

// the butterfly diagram: the mean field of each ring (rows from the north) at each sample (columns from the first), stretched to
// width × height pixels, nearest sample and row
export const butterfly = (columns, nTheta, width, height, saturation) => {
    const image = Buffer.alloc(3 * width * height);
    for (let y = 0; y < height; y++) {
        const j = Math.min(Math.floor((y + 0.5) / height * nTheta), nTheta - 1);
        for (let x = 0; x < width; x++) diverging(columns[Math.min(Math.floor((x + 0.5) / width * columns.length), columns.length - 1)][j], saturation, image, 3 * (y * width + x));
    }
    return image;
};

// points (x, y within [0, 1], y up) as a density on width × height pixels, darker where more fall: for where regions emerge
export const scatter = (points, width, height) => {
    const counts = new Float64Array(width * height), image = Buffer.alloc(3 * width * height);
    for (const [x, y] of points) {
        const px = Math.floor(x * width), py = Math.floor((1 - y) * height);
        if (px >= 0 && px < width && py >= 0 && py < height) counts[py * width + px]++;
    }
    const top = counts.reduce((most, n) => Math.max(most, n), 1);
    for (let p = 0; p < width * height; p++) {
        const t = counts[p] ? 0.25 + 0.75 * Math.log1p(counts[p]) / Math.log1p(top) : 0;
        image[3 * p] = 247 - 214 * t; image[3 * p + 1] = 247 - 145 * t; image[3 * p + 2] = 247 - 75 * t; // white to the blue of the scale
    }
    return image;
};

// copies an RGB image into another `width` pixels wide, its top left corner at (x, y)
export const blit = (target, width, source, sourceWidth, sourceHeight, x, y) => {
    for (let row = 0; row < sourceHeight; row++) source.copy(target, 3 * ((y + row) * width + x), 3 * row * sourceWidth, 3 * (row + 1) * sourceWidth);
};
