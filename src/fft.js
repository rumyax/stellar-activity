// Fast Fourier transforms of complex sequences whose length is a power of two, in place on two Float64Arrays: the forward
// X_m = Σ x_k e^(−2πi km/n) and the inverse, which divides by n

export const fft = n => {
    const levels = Math.log2(n);
    if (!Number.isInteger(levels)) throw new Error(`the FFT needs a power of two, not ${n}`);
    const cos = Float64Array.from({ length: n / 2 }, (_, k) => Math.cos(2 * Math.PI * k / n));
    const sin = Float64Array.from({ length: n / 2 }, (_, k) => Math.sin(2 * Math.PI * k / n));
    const reverse = Uint32Array.from({ length: n }, (_, k) => {
        let r = 0;
        for (let b = 0; b < levels; b++) r |= ((k >> b) & 1) << (levels - 1 - b);
        return r;
    });

    const transform = (re, im, sign) => {
        for (let k = 0; k < n; k++) {
            const r = reverse[k];
            if (r > k) {
                let t = re[k]; re[k] = re[r]; re[r] = t;
                t = im[k]; im[k] = im[r]; im[r] = t;
            }
        }
        for (let size = 2; size <= n; size *= 2) {
            const half = size / 2, stride = n / size;
            for (let start = 0; start < n; start += size) for (let k = 0; k < half; k++) {
                const c = cos[k * stride], s = sign * sin[k * stride], a = start + k, b = a + half;
                const tr = re[b] * c - im[b] * s, ti = re[b] * s + im[b] * c;
                re[b] = re[a] - tr; im[b] = im[a] - ti;
                re[a] += tr; im[a] += ti;
            }
        }
    };

    return {
        forward: (re, im) => transform(re, im, -1),
        inverse: (re, im) => {
            transform(re, im, 1);
            for (let k = 0; k < n; k++) { re[k] /= n; im[k] /= n; }
        }
    };
};
