// A fast Gaussian blur of a square grid: three box blurs along each axis add up to nearly a Gaussian (Wells 1986), at a cost that does not
// grow with its width

// the odd widths of three boxes whose variances add up to sigma² (Kutskir 2014)
const boxes = sigma => {
    let lower = Math.floor(Math.sqrt(4 * sigma * sigma + 1));
    if (lower % 2 === 0) lower--;
    const many = Math.round((12 * sigma * sigma - 3 * lower * lower - 12 * lower - 9) / (-4 * lower - 4));
    return [0, 1, 2].map(k => k < many ? lower : lower + 2);
};

export const blurrer = size => {
    const a = new Float64Array(size * size), b = new Float64Array(size * size);

    // a running mean of the width 2r + 1 along every row (along) or column of the grid, zeros beyond its ends
    const pass = (source, target, r, along) => {
        const width = 2 * r + 1, step = along ? 1 : size, next = along ? size : 1;

        for (let line = 0; line < size; line++) {
            const first = line * next;
            let sum = 0;
            for (let k = 0; k <= Math.min(r, size - 1); k++) sum += source[first + k * step];

            for (let i = 0; i < size; i++) {
                target[first + i * step] = sum / width;
                if (i + r + 1 < size) sum += source[first + (i + r + 1) * step];
                if (i - r >= 0) sum -= source[first + (i - r) * step];
            }
        }
    };

    return (source, target, sigma) => {
        const [r1, r2, r3] = boxes(sigma).map(width => (width - 1) / 2);
        pass(source, a, r1, true);
        pass(a, b, r2, true);
        pass(b, a, r3, true);
        pass(a, b, r1, false);
        pass(b, a, r2, false);
        pass(a, target, r3, false);
    };
};
