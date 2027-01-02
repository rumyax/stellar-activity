import { tridiagonalEigen } from './eigen.js';
import { fft } from './fft.js';

// The potential field over a map of B_r on the grid of a shell of the MHD core (stage 6; corona.js has it on the grid of stages 2 and 3): B =
// −∇Φ on the faces of the cells, Φ at their middles, with the areas, the lengths and the mean radii of shell.js, so that its divergence is
// none in every cell to round-off. Above, either it goes on for ever, falling off as each harmonic does (the field that the core splits off
// as a background), or it is drawn straight out from a source surface at `source`, a face of the grid, and falls as 1/r² beyond it (the
// corona that a wind is to start from).
//
// The equation separates as it does there: Fourier modes in φ, for each of them the eigenvectors of the operator in θ, for cells of any
// heights, and for each of these a difference equation along r, solved by elimination. m: a core of such a grid; radial: its B_r on the
// photosphere, n_θ × n_φ values row by row from the north pole, without a net flux → [B_r, B_θ, B_φ] on the low faces of the cells, in the
// core's own arrays. (With one cell in longitude: of a field that is the same all around the axis)
export const potential = (m, radial, { source = null } = {}) => {
    const { n, g, s, at, wide, middle, lows, sphere: ball, size } = m, [nr, nt, np] = n, [g0, g1, g2] = g;
    if (!ball || !m.poles[0] || !m.poles[1]) throw new Error('the potential field needs a shell over both poles');
    const last = source ? Array.from({ length: nr }, (_, i) => i).find(i => Math.abs(lows[0][g0 + i + 1] - source) < 1e-9 * source) + 1 : nr; // how many shells of cells it reaches through
    if (!(last > 1)) throw new Error(`no face of the grid lies at the source surface, ${source}`);
    const dp = wide[2][g2], transform = fft(np), modes = Math.floor(np / 2) + 1, gap = (d, i) => middle[d][i] - middle[d][i - 1];
    const weight = Float64Array.from({ length: nt }, (_, j) => ball.sine[g1 + j] * wide[1][g1 + j]); // Δμ

    // the map in Fourier modes: re and im for each row and mode
    const re = new Float64Array(np), im = new Float64Array(np), mapRe = new Float64Array(nt * modes), mapIm = new Float64Array(nt * modes);
    for (let j = 0; j < nt; j++) {
        for (let k = 0; k < np; k++) { re[k] = radial[j * np + k]; im[k] = 0; }
        transform.forward(re, im);
        for (let q = 0; q < modes; q++) { mapRe[j * modes + q] = re[q]; mapIm[j * modes + q] = im[q]; }
    }

    // Φ of every mode, row and shell of cells, with the shell below the photosphere (i = −1)
    const phiRe = new Float64Array((last + 1) * nt * modes), phiIm = new Float64Array((last + 1) * nt * modes), up = new Float64Array(last), under = new Float64Array(last), push = new Float64Array(last), line = new Float64Array(last);
    for (let i = 0; i < last; i++) { // what the slopes of Φ above and below a cell weigh in its balance
        const c = g0 + i, by = ball.arm[c] / (ball.mean[c] * wide[0][c]);
        up[i] = by * lows[0][c + 1] ** 2 / gap(0, c + 1); under[i] = by * lows[0][c] ** 2 / gap(0, c);
    }
    for (let q = 0; q < modes; q++) {
        const mu = (2 / dp * Math.sin(q * dp / 2)) ** 2, diagonal = new Float64Array(nt), off = new Float64Array(nt - 1), join = j => ball.from[g1 + j] / gap(1, g1 + j); // (none at the poles)
        for (let j = 0; j < nt; j++) {
            diagonal[j] = -((j ? join(j) : 0) + (j < nt - 1 ? join(j + 1) : 0) + mu * wide[1][g1 + j] / ball.sine[g1 + j]) / weight[j];
            if (j) off[j - 1] = join(j) / Math.sqrt(weight[j - 1] * weight[j]);
        }
        const { values, vectors } = tridiagonalEigen(diagonal, off);
        for (let v = 0; v < nt; v++) {
            const lambda = Math.max(0, -values[v]);
            if (q === 0 && lambda < 1e-6) continue; // the monopole: no net flux
            let a = 0, b = 0;
            for (let j = 0; j < nt; j++) { const w = vectors[j * nt + v] * Math.sqrt(weight[j]); a += w * mapRe[j * modes + q]; b += w * mapIm[j * modes + q]; }
            // along r for a unit B_r below: (up + under + λ) Φ_i − up Φ_i+1 − under Φ_i−1 = 0, at the bottom −(Φ_0 − Φ_−1)/gap = 1, above Φ = 0 on the
            // source surface or falling as r^−(l+1), l (l + 1) = λ
            const l = (Math.sqrt(1 + 4 * lambda) - 1) / 2, end = g0 + last - 1, beyond = source ? 1 - 2 * gap(0, end + 1) / wide[0][end] : (middle[0][end] / middle[0][end + 1]) ** (l + 1);
            let pivot = 0;
            for (let i = 0; i < last; i++) {
                const low = i ? under[i] : 0, high = i < last - 1 ? up[i] : 0, own = up[i] * (i < last - 1 ? 1 : 1 - beyond) + low + lambda, right = i ? 0 : under[0] * gap(0, g0);
                pivot = own - (i ? low * push[i - 1] : 0);
                push[i] = high / pivot; line[i] = (right + (i ? low * line[i - 1] : 0)) / pivot;
            }
            for (let i = last - 2; i >= 0; i--) line[i] += push[i] * line[i + 1];
            for (let i = -1; i < last; i++) {
                const value = i < 0 ? line[0] + gap(0, g0) : line[i], row = (i + 1) * nt;
                for (let j = 0; j < nt; j++) { const w = value * vectors[j * nt + v] / Math.sqrt(weight[j]); phiRe[(row + j) * modes + q] += w * a; phiIm[(row + j) * modes + q] += w * b; }
            }
        }
    }
    // back to longitudes, and the field by differences
    const phi = new Float64Array((last + 1) * nt * np), field = [0, 1, 2].map(() => new Float64Array(size));
    for (let row = 0; row < (last + 1) * nt; row++) {
        for (let k = 0; k < np; k++) { const q = k <= np / 2 ? k : np - k; re[k] = phiRe[row * modes + q]; im[k] = k <= np / 2 ? phiIm[row * modes + q] : -phiIm[row * modes + q]; }
        im[0] = 0; if (np > 1) im[np / 2] = 0;
        transform.inverse(re, im);
        phi.set(re, row * np);
    }
    const P = (i, j, k) => phi[((i + 1) * nt + j) * np + k];
    for (let k = 0; k < np; k++) for (let j = 0; j < nt; j++) {
        for (let i = 0; i <= nr; i++) {
            const c = at(g0 + i, g1 + j, g2 + k);
            field[0][c] = i < last ? (P(i - 1, j, k) - P(i, j, k)) / gap(0, g0 + i) : source ? 2 * P(last - 1, j, k) / wide[0][g0 + last - 1] * (lows[0][g0 + last] / lows[0][g0 + i]) ** 2 : NaN;
            if (i >= last) continue;
            const R = ball.arm[g0 + i];
            if (j) field[1][c] = (P(i, j - 1, k) - P(i, j, k)) / (R * gap(1, g1 + j));
            field[2][c] = (P(i, j, (k + np - 1) % np) - P(i, j, k)) / (R * ball.sine[g1 + j] * dp);
        }
        if (!source) { const c = at(g0 + nr, g1 + j, g2 + k); field[0][c] = 0; } // (below, by the divergence of the last cell)
    }
    for (let k = 0; k < np; k++) for (let i = 0; i < nr; i++) for (let j = 0; j < nt; j++) { const c = at(g0 + i, g1 + j, g2 + k); if (k === 0) field[2][c + np * s[2]] = field[2][c]; }
    if (!source) for (let k = 0; k < np; k++) for (let j = 0; j < nt; j++) { // the last faces along r so that what comes into the last cell leaves it
        const i = g0 + nr - 1, c = at(i, g1 + j, g2 + k), in1 = ball.share(0, -1, i, g1 + j, g2 + k) * field[0][c], out = ball.net(1, field[1][c + s[1]], field[1][c], i, g1 + j, g2 + k) + ball.net(2, field[2][c + s[2]], field[2][c], i, g1 + j, g2 + k);
        field[0][c + 1] = (in1 - out) / ball.share(0, 1, i, g1 + j, g2 + k);
    }
    return field;
};
