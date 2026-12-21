// Eigenvalues and eigenvectors of a symmetric tridiagonal matrix by the QL algorithm with implicit shifts (as tqli of Press et al.,
// Numerical Recipes). diagonal: n values, off: n − 1 values (off[j] couples j and j + 1). Returns { values, vectors }: vectors is
// n × n row by row, its column i the unit eigenvector of values[i]; the inputs are left as they were
export const tridiagonalEigen = (diagonal, off) => {
    const n = diagonal.length, d = Float64Array.from(diagonal), e = new Float64Array(n), z = new Float64Array(n * n);
    e.set(off);
    for (let k = 0; k < n; k++) z[k * n + k] = 1;

    for (let l = 0; l < n; l++) {
        for (let iteration = 0; ; iteration++) {
            let m = l;
            for (; m < n - 1; m++) {
                const dd = Math.abs(d[m]) + Math.abs(d[m + 1]);
                if (Math.abs(e[m]) <= Number.EPSILON * dd) break;
            }
            if (m === l) break;
            if (iteration === 60) throw new Error('the tridiagonal eigenproblem did not converge');
            let g = (d[l + 1] - d[l]) / (2 * e[l]), r = Math.hypot(g, 1);
            g = d[m] - d[l] + e[l] / (g + (g >= 0 ? r : -r));
            let s = 1, c = 1, p = 0, i = m - 1, underflow = false;
            for (; i >= l; i--) {
                const f = s * e[i], b = c * e[i];
                r = Math.hypot(f, g);
                e[i + 1] = r;
                if (r === 0) { // recover from underflow
                    d[i + 1] -= p;
                    e[m] = 0;
                    underflow = true;
                    break;
                }
                s = f / r;
                c = g / r;
                g = d[i + 1] - p;
                r = (d[i] - g) * s + 2 * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;
                for (let k = 0, row = 0; k < n; k++, row += n) { // the rotation applied to the columns i and i + 1
                    const zi = z[row + i], zi1 = z[row + i + 1];
                    z[row + i + 1] = s * zi + c * zi1;
                    z[row + i] = c * zi - s * zi1;
                }
            }
            if (underflow) continue;
            d[l] -= p;
            e[l] = g;
            e[m] = 0;
        }
    }
    return { values: d, vectors: z };
};
