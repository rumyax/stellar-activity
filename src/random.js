// Seeded random numbers, so the same seed gives the same star spot for spot: xoshiro128** seeded by splitmix32

const rotate = (value, bits) => (value << bits) | (value >>> (32 - bits));

export const random = seed => {
    let state = seed >>> 0;

    const split = () => {
        state = (state + 0x9e3779b9) >>> 0;
        let mixed = Math.imul(state ^ (state >>> 16), 0x85ebca6b);
        mixed = Math.imul(mixed ^ (mixed >>> 13), 0xc2b2ae35);
        return (mixed ^ (mixed >>> 16)) >>> 0;
    };

    let a = split(), b = split(), c = split(), d = split();

    const next = () => {
        const result = Math.imul(rotate(Math.imul(b, 5), 7), 9) >>> 0, t = b << 9;
        c ^= a;
        d ^= b;
        b ^= c;
        a ^= d;
        c ^= t;
        d = rotate(d, 11);
        return result;
    };

    const uniform = () => (next() + 0.5) / 4294967296; // within (0, 1), never at its ends
    let spare = null;

    // the standard normal, by Box–Muller two at a time
    const normal = () => {
        if (spare !== null) {
            const value = spare;
            spare = null;
            return value;
        }

        const length = Math.sqrt(-2 * Math.log(uniform())), angle = 2 * Math.PI * uniform();
        spare = length * Math.sin(angle);
        return length * Math.cos(angle);
    };

    // Student's t with ν > 2/3 degrees of freedom, a normal with heavier tails: a normal over √(χ² / ν), χ² by Marsaglia & Tsang (2000)
    const student = freedom => {
        const d = freedom / 2 - 1 / 3, c = 1 / Math.sqrt(9 * d);
        for (;;) {
            const x = normal(), v = (1 + c * x) ** 3;
            if (v > 0 && Math.log(uniform()) < 0.5 * x * x + d * (1 - v + Math.log(v))) return normal() / Math.sqrt(2 * d * v / freedom);
        }
    };

    return { uniform, normal, student };
};
