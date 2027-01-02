// The spherical shell of the MHD core (stage 6): the three axes are the radius r, the colatitude θ and the longitude φ, and a vector has
// its parts along r̂, θ̂ and φ̂ of the place where it sits. What the cells, their faces and their edges measure follows from the two ends of
// a cell along each axis, r₋ and r₊, θ₋ and θ₊, φ₋ and φ₊, so that a few numbers for each index along an axis are all there is to keep.
//
// With r̄ = (r₋ + r₊)/2 and Δμ = cos θ₋ − cos θ₊ the cell has the volume (r₊³ − r₋³)/3 Δμ Δφ, and its faces r² Δμ Δφ, r̄Δr sin θ Δφ and
// r̄Δr Δθ. The radius and the sine that stand for the whole cell are taken as
//
//   R = (r₊³ − r₋³) / (3 r̄Δr),   S = Δμ/Δθ,
//
// off from those of its middle by the square of its size alone. By them the cell is R r̄Δr · S Δθ · Δφ large, and what the field loses
// at an edge comes out as the energy that crosses the faces beside it (`poynting` in mhd.js) to round-off, but along φ. What leaves a cell
// through its two faces along an axis, over its volume, is written as the difference between the two times a mean plus their mean times a
// difference, (F₊ − F₋) m + (F₊ + F₋)/2 · d, for what a uniform pressure does by the second term is just what the curved cell gives back: taken
// off the mean before it is multiplied, as `less`, it leaves nothing but the rounding of a small number
export const shell = ({ n, N, wide, lows, middle, active, poles }) => {
    const size = [0, 1, 2].map(d => N[d] + 1), along = (d, f) => Float64Array.from({ length: size[d] }, (_, i) => f(i));
    // the radius: the two ends of a cell, its middle r̄ and R
    const low = along(0, i => lows[0][i]), high = along(0, i => lows[0][i] + wide[0][i]), mean = middle[0], arm = along(0, i => (high[i] ** 2 + high[i] * low[i] + low[i] ** 2) / (3 * mean[i]));
    if (!(low[0] > 0)) throw new Error('the shell and its ghosts need a radius above zero');
    // the colatitude: the sines of the two ends, none at a pole, S, the sine and the cosine of the middle, of the ghosts beyond a pole as if
    // the meridian went on over it (θ < 0 or θ > π, where the sine is negative; S and the sines of the ends are lengths and stay positive)
    const near = x => Math.abs(x) < 1e-9 ? 0 : x, edge = th => near(Math.sin(th)), width = wide[1];
    const from = along(1, j => Math.abs(edge(lows[1][j]))), to = along(1, j => Math.abs(edge(lows[1][j] + width[j]))), sin = along(1, j => Math.sin(middle[1][j])), cos = along(1, j => near(Math.cos(middle[1][j])));
    const sine = along(1, j => active[1] ? Math.abs(Math.cos(lows[1][j]) - Math.cos(lows[1][j] + width[j])) / width[j] : sin[j]), cot = along(1, j => cos[j] / sin[j]);
    if (poles.some(Boolean) && n[2] % 2 && active[2]) throw new Error('a shell over a pole needs an even number of cells in longitude');

    // the cell's share of what crosses its faces along d (mean m, difference d): through the faces as they are; `turned`: of the momentum
    // along another axis, by its lever, for what is kept is r × ρv: r ρv_θ and r sin θ ρv_φ pass from cell to cell whole. Within 30° of the
    // axis (`polar`) ρv_φ goes along θ as it is, its bending put in from the middle of the cell and the Coriolis force on it from the mean of what passes the faces (mhd.js):
    // by its lever, which goes to nothing there, a flow straight over the pole in an oblique field came out three times as far off in the worst
    // cell, and little of the angular momentum of a star is there
    const m0 = along(0, i => (high[i] ** 2 + low[i] ** 2) / (2 * arm[i] * mean[i] * wide[0][i])), m1 = along(1, j => (to[j] + from[j]) / (2 * sine[j] * width[j])), m2 = along(2, k => 1 / wide[2][k]);
    const d0 = along(0, i => 2 / arm[i]);
    const t0 = along(0, i => (high[i] ** 3 + low[i] ** 3) / (2 * arm[i] ** 2 * mean[i] * wide[0][i])), t1 = along(1, j => (to[j] ** 2 + from[j] ** 2) / (2 * sine[j] ** 2 * width[j])), u1 = along(1, j => (to[j] ** 2 - from[j] ** 2) / (sine[j] ** 2 * width[j]));
    const polar = along(1, j => active[1] && sine[j] < 0.5);
    const net = (d, up, down, i, j, k, less = 0) => d === 0 ? (up - down) * m0[i] + (0.5 * (up + down) - less) * d0[i] : d === 1 ? ((up - down) * m1[j] + (0.5 * (up + down) - less) * cot[j]) / arm[i] : (up - down) * m2[k] / (arm[i] * sine[j]);
    const turned = (d, up, down, i, j, k) => d === 0 ? (up - down) * t0[i] + 1.5 * (up + down) / arm[i] : d === 1 ? ((up - down) * t1[j] + 0.5 * (up + down) * u1[j]) / arm[i] : net(d, up, down, i, j, k);
    // the part of a face's share on its own: what one face, the low (way −1) or the high (1), gives to the cell for a unit of flux through it
    const share = (d, way, i, j, k) => d === 0 ? m0[i] + way * d0[i] / 2 : d === 1 ? (m1[j] + way * cot[j] / 2) / arm[i] : m2[k] / (arm[i] * sine[j]);

    // in a frame that turns at a rate of 1 about the axis: what comes through the faces along d, a flux of mass, brings of the angular
    // momentum that it has by its place, R_f² at the face, over what it has in the cell, R² (R the way to the axis, S times `arm`), by R
    const swing = (d, up, down, i, j, k) => d === 0 ? sine[j] / arm[i] * (share(0, 1, i, j, k) * up * (high[i] ** 2 - arm[i] ** 2) - share(0, -1, i, j, k) * down * (low[i] ** 2 - arm[i] ** 2))
        : d === 1 ? arm[i] / sine[j] * (share(1, 1, i, j, k) * up * (to[j] ** 2 - sine[j] ** 2) - share(1, -1, i, j, k) * down * (from[j] ** 2 - sine[j] ** 2)) : 0;

    // Stokes: what an EMF on the edges (or a flux of the field) that differs from `down` to `up` along d does to the component q of the
    // field, which sits on the low face of the cell along q (`face`) or in its middle. The edges along r are taken r̄/R times as long as
    // they are, those of every cell alike, so that the flux through a closed surface stays none
    const around = (q, d, up, down, i, j, k, face = true) => {
        if (d === 0) return (up - down) / wide[0][i] + 0.5 * (up + down) / mean[i]; // (r₊ E₊ − r₋ E₋) / r̄Δr
        const r = q === 0 && face ? low[i] : arm[i];
        if (d === 1) return q === 0 ? ((up - down) * m1[j] + 0.5 * (up + down) * cot[j]) / r : (up - down) / (r * width[j]);
        return (up - down) * m2[k] / (r * (q === 1 && face ? from[j] : sine[j]));
    };

    // lengths: of a cell along d; from its middle to that of the cell below; and between the middles of its two neighbors
    const scale = (d, i, j) => d === 0 ? 1 : d === 1 ? arm[i] : arm[i] * sine[j];
    // the field at the middle of a cell from its two faces along r: (r₋B₋ + r₊B₊)/2R, so that the energy that comes through the other faces
    // with this part of the field is the energy that it gains; along θ and φ it is the plain mean
    const inner = along(0, i => low[i] / (2 * arm[i])), outer = along(0, i => high[i] / (2 * arm[i]));

    // a vector of the cell beside (d: along which axis, way: up or down) by the directions of this one: along θ and φ they turn from
    // cell to cell
    const beside = (v, d, j, k, way, out) => {
        if (d === 0) { out[0] = v[0]; out[1] = v[1]; out[2] = v[2]; return out; }
        if (d === 1) { const a = middle[1][j + way] - middle[1][j], c = Math.cos(a), s = Math.sin(a); out[0] = c * v[0] - s * v[1]; out[1] = s * v[0] + c * v[1]; out[2] = v[2]; return out; }
        const a = middle[2][k + way] - middle[2][k], c = Math.cos(a), s = Math.sin(a), flat = v[0] * sin[j] + v[1] * cos[j], up = v[0] * cos[j] - v[1] * sin[j], x = c * flat - s * v[2];
        out[0] = x * sin[j] + up * cos[j]; out[1] = x * cos[j] - up * sin[j]; out[2] = s * flat + c * v[2];
        return out;
    };
    const volume = (i, j, k) => arm[i] * mean[i] * wide[0][i] * sine[j] * width[j] * wide[2][k];
    return { low, high, mean, arm, from, to, sin, cos, sine, cot, polar, net, turned, share, swing, around, scale, inner, outer, beside, volume };
};

// Around a pole the cells narrow to needles, which would hold the step of the whole shell down, so on the rows nearest to it the cells go in
// groups of `group[j]` along the longitude (a power of two, so that those of a row fit into those of the next one nearer to the pole), each
// group as wide as `narrow` of the height of its cells or wider, and no fewer than eight around a pole. Of what the faces bring to the cells
// of a group all get their mean, which takes nothing and gives nothing, and the state within a group is drawn anew from the means of five
// groups (the ring average of Zhang et al. 2019)
export const grouped = ({ n, g, N, wide, ball, narrow = 0.35 }) => Int32Array.from({ length: N[1] + 1 }, (_, j) => {
    if (!ball || n[2] < 16 || j < g[1] || j >= g[1] + n[1]) return 1;
    const width = wide[2][g[2]] * ball.sine[j], most = n[2] / 8;
    let m = 1;
    while (2 * m <= most && n[2] % (2 * m) === 0 && m * width < narrow * wide[1][j]) m *= 2;
    return m;
});

// the means of the m parts of a group by the parabola that has the mean of the group and runs from `from` to `to` over it: [the weight of to −
// from, that of 6 (mean − (from + to)/2)] of each part, beside `from` itself
const parabolas = new Map();
export const parts = m => {
    if (!parabolas.has(m)) parabolas.set(m, Array.from({ length: m }, (_, q) => { const a = q / m, b = (q + 1) / m; return [(a + b) / 2, (a + b) / 2 - (a * a + a * b + b * b) / 3]; }));
    return parabolas.get(m);
};
