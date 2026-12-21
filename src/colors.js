// Colors of the images: the color of a black body as the eye sees it, and the sRGB encoding of linear light

// the CIE 1931 color matching functions x̄, ȳ, z̄ by the fits of Wyman, Sloan & Shirley (2013), λ in nm
const lobe = (l, mu, below, above) => {
    const t = (l - mu) / (l < mu ? below : above);
    return Math.exp(-0.5 * t * t);
};

const cie = l => [
    1.056 * lobe(l, 599.8, 37.9, 31.0) + 0.362 * lobe(l, 442.0, 16.0, 26.7) - 0.065 * lobe(l, 501.1, 20.4, 26.2),
    0.821 * lobe(l, 568.8, 46.9, 40.5) + 0.286 * lobe(l, 530.9, 16.3, 31.1),
    1.217 * lobe(l, 437.0, 11.8, 36.0) + 0.681 * lobe(l, 459.0, 26.0, 13.8)
];

// a black body at T kelvin in linear sRGB, its brightest channel 1: the Planck spectrum over 380–780 nm into XYZ, then into sRGB
export const blackbody = T => {
    let X = 0, Y = 0, Z = 0;
    for (let l = 380; l <= 780; l += 5) {
        const planck = 1 / (l ** 5 * Math.expm1(1.4388e7 / (l * T))), [x, y, z] = cie(l); // hc/k = 1.4388·10⁷ nm K
        X += planck * x;
        Y += planck * y;
        Z += planck * z;
    }
    const rgb = [3.2406 * X - 1.5372 * Y - 0.4986 * Z, -0.9689 * X + 1.8758 * Y + 0.0415 * Z, 0.0557 * X - 0.2040 * Y + 1.0570 * Z];
    const top = Math.max(...rgb);
    return rgb.map(v => Math.max(v, 0) / top);
};

// linear light within [0, 1] to an 8-bit sRGB value, by a table of 4096 steps
const table = Uint8Array.from({ length: 4096 }, (_, n) => {
    const v = n / 4095;
    return Math.round(255 * (v <= 0.0031308 ? 12.92 * v : 1.055 * v ** (1 / 2.4) - 0.055));
});

export const encode = v => table[Math.round(Math.min(Math.max(v, 0), 1) * 4095)];
