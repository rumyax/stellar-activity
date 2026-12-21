import { blackbody, encode } from './colors.js';
import { grayLevel } from './maps.js';

// Views of the disk, in orthographic projection from far away. The rotation axis leans by `inclination` from the line of sight
// (90°: the equator edge on, the north pole up); the star turns counterclockwise seen from its north pole, so its features cross
// the disk from the left to the right. The geometry of a pixel is fixed for a view; from frame to frame only the turn of the star
// changes. A view paints a raw RGB image of size × size pixels, black around the disk

// size: the image side in pixels; radius: the star's over the image side
export const disk = ({ size, radius = 0.45, inclination }) => {
    const i = inclination * Math.PI / 180, si = Math.sin(i), ci = Math.cos(i), R = radius * size, middle = size / 2;
    const pixel = [], theta = [], lon = [], mu = [], cover = [];
    for (let py = 0; py < size; py++) for (let px = 0; px < size; px++) {
        const x = (px + 0.5 - middle) / R, y = (middle - py - 0.5) / R, d = Math.hypot(x, y), share = Math.min(Math.max((1 - d) * R + 0.5, 0), 1);
        if (share <= 0) continue;
        const z = Math.sqrt(Math.max(1 - d * d, 0));
        pixel.push(py * size + px);
        theta.push(Math.acos(Math.min(Math.max(y * si + z * ci, -1), 1))); // colatitude
        lon.push(Math.atan2(x, z * si - y * ci)); // longitude from the central meridian
        mu.push(z);
        cover.push(share); // the share of the pixel the disk covers: the edge is antialiased
    }
    return { size, R, count: pixel.length, pixel: Int32Array.from(pixel), theta: Float64Array.from(theta), lon: Float64Array.from(lon), mu: Float64Array.from(mu), cover: Float64Array.from(cover) };
};

// lines of latitude and longitude every `step` degrees, as a factor darkening the pixels under them
const lines = (view, step) => {
    const angle = step * Math.PI / 180, half = 0.6 / view.R, off = a => Math.abs(a - angle * Math.round(a / angle));
    return step ? (th, ph) => off(th) < half || off(ph) * Math.sin(th) < half ? 0.7 : 1 : () => 1;
};

// limb darkening of a grey atmosphere in the Eddington approximation: I(μ)/I(1) = (2 + 3μ)/5
const limb = mu => 0.4 + 0.6 * mu;

// White light in the color of a black body of T_eff: the brightness map (spots, 1 for the quiet photosphere) times faculae, which
// brighten toward the limb where the field is strong, 1 + faculae · (1 − μ) · min(|B| / plage, 1), times the limb darkening.
// draw(brightness, sampleBrightness, field, sampleField, turn) with field null for no faculae
export const whiteLight = (view, Teff, { grid = 0, faculae = 0, plage = 100 } = {}) => {
    const color = blackbody(Teff), image = Buffer.alloc(3 * view.size ** 2), under = lines(view, grid), { count, pixel, theta, lon, mu, cover } = view;
    return (brightness, sampleBrightness, field, sampleField, turn) => {
        image.fill(0);
        for (let n = 0; n < count; n++) {
            const th = theta[n], ph = lon[n] - turn;
            let light = sampleBrightness(brightness, th, ph) * limb(mu[n]) * cover[n] * under(th, ph);
            if (field && faculae) light *= 1 + faculae * (1 - mu[n]) * Math.min(Math.abs(sampleField(field, th, ph)) / plage, 1);
            const p = 3 * pixel[n];
            for (let c = 0; c < 3; c++) image[p + c] = encode(color[c] * light);
        }
        return image;
    };
};

// A magnetogram of the radial field B_r: gray at zero, white positive, black negative, linear up to `saturation` gauss.
// draw(field, sample, turn)
export const magnetogram = (view, { grid = 0, saturation = 50 } = {}) => {
    const image = Buffer.alloc(3 * view.size ** 2), under = lines(view, grid), { count, pixel, theta, lon, cover } = view;
    return (field, sample, turn) => {
        image.fill(0);
        for (let n = 0; n < count; n++) {
            const th = theta[n], ph = lon[n] - turn, level = Math.round(255 * grayLevel(sample(field, th, ph), saturation) * cover[n] * under(th, ph)), p = 3 * pixel[n];
            image[p] = image[p + 1] = image[p + 2] = level;
        }
        return image;
    };
};
