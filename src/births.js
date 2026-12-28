import { erf } from './erf.js';
import { random } from './random.js';

// How a region emerges into the corona (stage 3): the electric field on the photosphere that brings its flux up, and none beyond it.
// The boundary of the corona follows B_r by a stream function, the electric field free of divergence, and that one does not end where
// B_r stops changing: a region born on one side of the star would move the feet of the field on the other (Yeates 2017). On the Sun the
// electric field of an emerging region, −v × B, is where its field comes up. Its two patches come from between them and move apart
// along the line that joins them, which is ∂A/∂t across that line, the integral of ∂B_r/∂t along it: A = ŷ ∫ B_r dx, with x along the
// line and y across. As the patches are alike and of opposite sign the integral is nil past the farther one, and to the sides it falls
// off as they do. So brought up a region has no twist of its own; the twist comes on top (`turn`), as its poles turn about their middles
// while it grows: counterclockwise seen from above gives negative helicity (a left-handed twist), the sign that most regions of the
// northern hemisphere carry, and most of those of the southern the opposite (Pevtsov et al. 1995).
//
// On the grid: the integral of that A along every photospheric edge, so that the circulation around a cell is the flux through it; what
// the flux of the cells on the two grids differs by (the patches of stage 1 are sampled on its own grid) is made good inside a box
// around the region by the least field that can, a Neumann problem on its cells.
const root2 = Math.SQRT2;
const vector = (theta, phi) => [Math.sin(theta) * Math.cos(phi), Math.sin(theta) * Math.sin(phi), Math.cos(theta)];
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]], dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const unit = a => { const n = Math.hypot(...a); return a.map(v => v / n); };

export const births = ({ ns, np, ds, dp, sFace, sinCell, dTheta }, R) => {
    const thetaFace = Float64Array.from(sFace, Math.acos), sinFace = Float64Array.from(sFace, s => Math.sqrt(Math.max(1 - s * s, 0)));
    const gauss = [[-Math.sqrt(0.6), 5 / 18], [0, 4 / 9], [Math.sqrt(0.6), 5 / 18]]; // nodes on [−1, 1], weights of the mean

    // A (G R) of a region as it stands, { flux (of either patch, or `patch`), width, poles: [{ latitude, longitude, sign }, …] }, at a point:
    // its parts along θ and φ
    const potential = ({ flux, patch = flux, width, poles }) => {
        const [p, q] = poles[0].sign > 0 ? poles : [poles[1], poles[0]], a = vector(Math.PI / 2 - p.latitude, p.longitude), b = vector(Math.PI / 2 - q.latitude, q.longitude);
        const N = unit(cross(b, a)), C = unit([a[0] + b[0], a[1] + b[1], a[2] + b[2]]), X = cross(N, C), half = Math.acos(Math.min(dot(a, b), 1)) / 2;
        const scale = patch / (2 * Math.PI * width * width * R * R) * width * Math.sqrt(Math.PI / 2);
        return (theta, phi) => {
            const r = vector(theta, phi), sinY = dot(r, N), cosY = Math.sqrt(1 - sinY * sinY), y = Math.asin(sinY), x = Math.atan2(dot(r, X), dot(r, C)), s = Math.sqrt(cosY) / (root2 * width);
            if (Math.abs(y) > 5 * width) return [0, 0];
            const along = scale * Math.sqrt(cosY) * Math.exp(-0.5 * (y / width) ** 2) * (erf((x - half) * s) - erf((x + half) * s)); // cos y ∫ B_r dx, ∫ from the far side of the negative patch
            const Y = [(N[0] - sinY * r[0]) / cosY, (N[1] - sinY * r[1]) / cosY, (N[2] - sinY * r[2]) / cosY], ct = Math.cos(theta), cp = Math.cos(phi), sp = Math.sin(phi);
            return [along * (Y[0] * ct * cp + Y[1] * ct * sp - Y[2] * Math.sin(theta)), along * (Y[1] * cp - Y[0] * sp)];
        };
    };

    // the change of A on the edges as a region goes from one state to the next, { was, from, to } of photosphere.js: its patches grow and
    // move apart where it stands now (`from`, null: from nothing), and the flows have carried it there whole (from where it `was`), which is
    // v × B_r r̂ with one v all over. `before` and `after` are its own B_r on the cells (ns × np, G) as it was and as it stands. Added to T
    // (θ edges, ns × np) and P (φ edges, (ns + 1) × np)
    const add = ({ was, from, to }, before, after, T, P) => {
        const south = was ? was.latitude - to.latitude : 0, east = was ? to.longitude - was.longitude : 0;
        // the box: the cells whose flux changes and one more all round; its columns counted from the one under the region
        const middle = Math.floor(((to.poles[0].longitude + to.poles[1].longitude) / 2) / dp);
        let j0 = ns, j1 = -1, left = 0, right = 0;
        for (let j = 0; j < ns; j++) for (let k = 0; k < np; k++) if (before[j * np + k] || after[j * np + k]) {
            const c = ((k - middle) % np + np + np / 2) % np - np / 2;
            j0 = Math.min(j0, j); j1 = Math.max(j1, j); left = Math.min(left, c); right = Math.max(right, c);
        }
        j0 = Math.max(j0 - 1, 0); j1 = Math.min(j1 + 1, ns - 1); left -= 1; right += 1;
        const rows = j1 - j0 + 1, columns = right - left + 1, column = c => (((middle + left + c) % np) + np) % np;
        if (columns >= np) throw new Error('a region as wide as the star');
        // circulations: along θ at the west side of each cell (the first column's edges are the box's own and stay still), along φ at its north
        const a = new Float64Array(rows * columns), b = new Float64Array((rows + 1) * columns), states = [[to, 1], ...(from ? [[from, -1]] : [])];
        for (const [state, sign] of states) {
            const at = potential(state);
            for (let j = 0; j < rows; j++) for (let c = 1; c < columns; c++) {
                const phi = (middle + left + c) * dp, half = dTheta[j0 + j] / 2, mid = thetaFace[j0 + j] + half;
                let sum = 0;
                for (const [x, w] of gauss) sum += w * at(mid + x * half, phi)[0];
                a[j * columns + c] += sign * sum * dTheta[j0 + j];
            }
            for (let j = 1; j < rows; j++) for (let c = 0; c < columns; c++) {
                const theta = thetaFace[j0 + j], mid = (middle + left + c + 0.5) * dp;
                let sum = 0;
                for (const [x, w] of gauss) sum += w * at(theta, mid + x * dp / 2)[1];
                b[j * columns + c] += sign * sum * sinFace[j0 + j] * dp;
            }
        }
        if (was) {
            const mean = (j, c) => { const n = (j0 + j) * np + column(c); return (before[n] + after[n]) / 2; };
            for (let j = 0; j < rows; j++) for (let c = 1; c < columns; c++) a[j * columns + c] += east * sinCell[j0 + j] * (mean(j, c - 1) + mean(j, c)) / 2 * dTheta[j0 + j];
            for (let j = 1; j < rows; j++) for (let c = 0; c < columns; c++) b[j * columns + c] -= south * (mean(j - 1, c) + mean(j, c)) / 2 * sinFace[j0 + j] * dp;
        }
        // what is missing in the flux of each cell, and the field ∇ψ × r̂ that brings it, by conjugate gradients
        const size = rows * columns, rest = new Float64Array(size), ga = Float64Array.from({ length: rows }, (_, j) => dTheta[j0 + j] / (sinCell[j0 + j] * dp)), gb = Float64Array.from({ length: rows + 1 }, (_, j) => j === 0 || j === rows ? 0 : sinFace[j0 + j] ** 2 * dp / ds);
        let net = 0, most = 0;
        for (let j = 0; j < rows; j++) for (let c = 0; c < columns; c++) {
            const n = j * columns + c, m = (j0 + j) * np + column(c), flux = (after[m] - before[m]) * ds * dp;
            rest[n] = flux - (a[n] - (c + 1 < columns ? a[n + 1] : 0) + b[n + columns] - b[n]);
            net += rest[n]; most = Math.max(most, Math.abs(flux));
        }
        const psi = new Float64Array(size), d = new Float64Array(size), q = new Float64Array(size), diagonal = new Float64Array(size), z = new Float64Array(size);
        for (let n = 0; n < size; n++) { const j = Math.floor(n / columns), c = n % columns; rest[n] -= net / size; diagonal[n] = (c > 0 ? ga[j] : 0) + (c + 1 < columns ? ga[j] : 0) + gb[j] + gb[j + 1]; z[n] = rest[n] / diagonal[n]; d[n] = z[n]; }
        let rz = 0; for (let n = 0; n < size; n++) rz += rest[n] * z[n];
        for (let it = 0; it < 20 * (rows + columns); it++) {
            let worst = 0; for (const v of rest) worst = Math.max(worst, Math.abs(v));
            if (worst <= 1e-13 * most) break;
            let dq = 0;
            for (let j = 0; j < rows; j++) for (let c = 0; c < columns; c++) {
                const n = j * columns + c, v = d[n];
                q[n] = (c > 0 ? ga[j] * (v - d[n - 1]) : 0) + (c + 1 < columns ? ga[j] * (v - d[n + 1]) : 0) + (j > 0 ? gb[j] * (v - d[n - columns]) : 0) + (j + 1 < rows ? gb[j + 1] * (v - d[n + columns]) : 0);
                dq += v * q[n];
            }
            const step = rz / dq; let next = 0;
            for (let n = 0; n < size; n++) { psi[n] += step * d[n]; rest[n] -= step * q[n]; z[n] = rest[n] / diagonal[n]; next += rest[n] * z[n]; }
            for (let n = 0; n < size; n++) d[n] = z[n] + next / rz * d[n];
            rz = next;
        }
        for (let j = 0; j < rows; j++) for (let c = 1; c < columns; c++) { const n = j * columns + c; T[(j0 + j) * np + column(c)] += (a[n] + ga[j] * (psi[n] - psi[n - 1])) / dTheta[j0 + j]; }
        for (let j = 1; j < rows; j++) for (let c = 0; c < columns; c++) { const n = j * columns + c; P[(j0 + j) * np + column(c)] += (b[n] - gb[j] * (psi[n] - psi[n - columns])) / (sinFace[j0 + j] * dp); }
        return { rows: [j0, j1], columns: [middle + left, middle + right] };
    };

    // both poles of a region as it stands turned by one angle Θ (counterclockwise seen from above where positive): Θ ∇ψ added to the edges,
    // ψ = ∫ b ρ dρ of the radial field b(ρ) of a pole, for a Gaussian one −Φ / 2πR² · e^(−ρ²/2w²), brought to nil at four widths (w no less
    // than a cell); a gradient, so B_r stays as it is. By itself the turn would put in −Θ Φ² / π; on the grid it is 2 Θ Σ (flux of a cell)
    // × (mean ψ of its corners), so the angle is the one that puts in `helicity` (Mx²) with the B_r the region has of its own on the cells
    // in the meantime (`own`, G); but no more than four times as large as it would be without a grid, for where the two patches fall into
    // the same cells hardly any flux is left to turn. Returns it (radians)
    const turn = ({ flux, width: seen, poles }, helicity, own, T, P) => {
        const discs = [];
        let whole = 0;
        for (const pole of poles) {
            const th0 = Math.PI / 2 - pole.latitude, ph0 = pole.longitude, row = Math.min(Math.floor((1 - Math.cos(th0)) / ds), ns - 1), width = Math.max(seen, dTheta[row], sinCell[row] * dp), reach = 4 * width, scale = pole.sign * flux / (2 * Math.PI * R * R);
            const j0 = Math.max(0, thetaFace.findIndex(th => th > th0 - reach) - 1), j1 = Math.min(ns, thetaFace.findLastIndex(th => th < th0 + reach) + 1);
            const wide = th0 > reach && Math.PI - th0 > reach ? Math.asin(Math.min(Math.sin(reach) / Math.sin(th0), 1)) : Math.PI, k0 = Math.floor((ph0 - wide) / dp) - 1, w = Math.min(Math.ceil((ph0 + wide) / dp) + 2 - k0, np) + 1;
            const at = vector(th0, ph0), psi = new Float64Array((j1 - j0 + 1) * w), edge = Math.exp(-8);
            for (let j = j0; j <= j1; j++) for (let c = 0; c < w; c++) psi[(j - j0) * w + c] = scale * Math.min(edge - Math.exp(-0.5 * (Math.acos(Math.min(Math.max(dot(at, vector(thetaFace[j], (k0 + c) * dp)), -1), 1)) / width) ** 2), 0);
            for (let j = j0; j < j1; j++) for (let c = 0; c < w - 1; c++) { const n = (j - j0) * w + c; whole += own[j * np + (((k0 + c) % np) + np) % np] * ds * dp * (psi[n] + psi[n + 1] + psi[n + w] + psi[n + w + 1]) / 2; }
            discs.push({ j0, j1, k0, w, psi });
        }
        const most = 4 * Math.PI * Math.abs(helicity) / flux ** 2, angle = Math.min(Math.max(helicity / (whole * R ** 4), -most), most);
        for (const { j0, j1, k0, w, psi } of discs) for (let j = j0; j <= j1; j++) for (let c = 0; c < w - 1; c++) {
            const k = (((k0 + c) % np) + np) % np, n = (j - j0) * w + c;
            if (j < j1) T[j * np + k] += angle * (psi[n + w] - psi[n]) / dTheta[j];
            if (j > 0 && j < ns) P[j * np + k] += angle * (psi[n + 1] - psi[n]) / (sinFace[j] * dp);
        }
        return angle;
    };

    return { add, turn };
};

// The twist that regions bring: their helicity over the square of the flux of one polarity, h = scatter · (N(0, 1) − slope · λ), λ the
// latitude in degrees. The scatter is that of the larger of 136 emerging regions (Sun et al. 2024: |h| 0.035 in the median over 5·10²¹
// Mx, 0.045 for all). The slope makes most regions of the north left-handed and most of the south right-handed: 0.01 a degree gives the
// net helicity over the unsigned that is left in the hemispheres of cycle 23 without what the rotation puts in, −0.21 and +0.17
// (Georgoulis et al. 2009), 56% by the rule at birth; in regions of any age it is twice as large, 63–65% by the rule (Park, Leka &
// Kusano 2020), but there the flows of the model add their own. It goes in with the flux, the poles turning by 3πh times the share of
// the flux that comes up: H = h Φ³(t) / Φ, so that what the first flux gets does not hang on the length of the step, as with Φ²(t), and
// the twist per flux rises to its plateau as α does in regions that come up (Pevtsov, Maleev & Longcope 2003). share(region) is h,
// helicity(change) what a change of photosphere.js is to bring (Mx²). Drawn from the number of the region, so that it does not hang on
// the day a run begins
export const twisting = ({ scatter, slope }, seed) => {
    const share = region => scatter * (random(Math.imul(seed, 0x9e3779b1) ^ region.number).normal() - slope * region.latitude * 180 / Math.PI);
    const helicity = ({ region, from, to }) => share(region) * (to.flux ** 3 - (from?.flux ?? 0) ** 3) / region.flux;
    return { share, helicity };
};
