import { atmosphere, raised } from './atmosphere.js';
import { mp } from './constants.js';
import { ideal } from './eos.js';
import { mhd } from './mhd.js';
import { units } from './units.js';

// A prominence in 2.5D (stage 5f): cool gas over a photospheric neutral line, in a field rooted in an isothermal chromosphere, with TRAC
// along the field lines. The channel of the chain: a potential quadrupole and an even field along the neutral line,
//   A_z = (B₀/k)(cos kx e^{−ky} − b cos 3kx e^{−3ky}), k = π over the width, B_z = `guide`,
// whose lines sag over the neutral line up to the height ln(9b)/2k, every line heated by the one law of the chain (heating.js) and at the
// start in its steady state under it (atmosphere.js). Nothing condenses there by itself; the cool gas is brought (supply.js), lifted
// with the field, in the dips from the start, or thrown up one foot of the dipped lines in the streams that were measured at a filament.
// Or the evaporation and condensation of Xia, Chen & Keppens (2012) (config.json `published`): the nonlinear force-free arcade of Low (1977),
//   B_x = 2B₀(ky + c)/f, B_y = −2B₀kx/f, B_z = 2B₀a/f, f = a² + k²x² + (ky + c)², a = 2μ/(1 + μ²), c = (1 − μ²)/(1 + μ²),
// whose field lines in the plane are arcs of circles about a point c/k under the photosphere (A_z = (B₀/k) ln f), its shear μ
// largest over the neutral line and falling off with height, under a corona whose
// temperature a constant conductive flux shapes, T = (3.5 F_c (y − y_tr)/κ₀ + T_ch^{7/2})^{2/7}, in hydrostatic balance, heated by c₀B²
// (a coronal heating ∝ B², after Mandrini, Démoulin & Klimchuk 2000) and, over the neutral line below 6 Mm, where the horizontal field
// cuts the transition region off from the corona's heat, by a share w = ½ cos(πB_y/2B₀) (1 − tanh((y − y_h)/y_d)) of its own losses
// (here the losses left are 1 − w of themselves); relaxed under that for `relax` seconds; then, from t = 0, heated at the feet as well,
// C₁ (B_y/B₀)² up to y_c and C₁ (B_y/B₀)² e^{−(y−y_c)²/λ} above, which evaporates the chromosphere into the loops until their tops
// condense. The heating maps are fixed by the starting field. Unlike Xia et al.: gravity uniform instead of falling off as 1/r², the
// losses of Klimchuk, Patsourakos & Cargill (2008) instead of Colgan et al. (2008), TRAC, the whole arcade instead of its half with a
// mirror, and λ = 30 Mm² (their λ = 3 in units of 10 Mm, as the contours of the heating in their Figure 1a, which reach 10 Mm, show).
//
// Units: 10 Mm, 10⁹ hydrogen nuclei per cm³ and 1 MK with the helium. Coordinates of the core run from 0: x = 0 is the left side,
// the neutral line stands at the middle; the time of the core starts at −relax

const Mm = 1e8;

// the two fields: B (G) at (X, Y) (Mm) and the flux function A_z (G Mm)
const arcade = ({ strength: B0, shear: mu, concentration: k }) => {
    const a = 2 * mu / (1 + mu * mu), c = (1 - mu * mu) / (1 + mu * mu), fOf = (X, Y) => a * a + (k * X) ** 2 + (k * Y + c) ** 2;
    return { field: (X, Y) => { const f = fOf(X, Y); return [2 * B0 * (k * Y + c) / f, -2 * B0 * k * X / f, 2 * B0 * a / f]; }, flux: (X, Y) => B0 / k * Math.log(fOf(X, Y)) };
};
const channel = ({ strength: B0, sag: b, guide }, width) => {
    const k = Math.PI / width, waves = Y => [Math.exp(-k * Y), 3 * b * Math.exp(-3 * k * Y)];
    return { field: (X, Y) => { const [one, three] = waves(Y); return [B0 * (three * Math.cos(3 * k * X) - one * Math.cos(k * X)), B0 * (one * Math.sin(k * X) - three * Math.sin(3 * k * X)), guide]; },
        flux: (X, Y) => { const [one, three] = waves(Y); return B0 / k * (one * Math.cos(k * X) - three / 3 * Math.cos(3 * k * X)); } };
};
// of the channel: the height (Mm) under which its lines sag over the neutral line
const dipped = ({ sag }, width) => Math.log(9 * sag) * width / (2 * Math.PI);
// whether they do so from 1 Mm over the chromosphere on, so that cool gas has dips to lie in
export const sags = ({ field: { sag, guide }, width, chromosphere: { top } }) => guide !== undefined && dipped({ sag }, width) > top + 1 && Math.log(3 * sag) * width / (2 * Math.PI) < top + 1;
// and where the lines that sag come down to the height `top` on the left, from the lowest of them over `top` + 1 Mm to the highest: the
// middle of that strip (Mm from the neutral line)
export const foot = ({ field: settings, width, chromosphere: { top } }) => {
    const { flux } = channel(settings, width), highest = dipped(settings, width), down = Y => { const A = flux(0, Y); let near = 0, far = 0.5 * width; for (let q = 0; q < 60; q++) { const X = (near + far) / 2; if (flux(X, top) > A) near = X; else far = X; } return near; };
    return -(down(top + 1) + down(highest)) / 2;
};

// what the streams of supply.js bring between two times (s) into the lowest megameter over the chromosphere, about the place x (Mm from the
// neutral line): gas of the temperature `T` that goes up the field at their speed. Returns its mass, g per cm along the neutral line
export const pour = (m, u, { density, events }, from, to, { x, top, T }) => {
    const [nx, ny] = m.n, [hx, hy] = m.h, Mu = Mm / u.length, above = [...Array(ny).keys()].filter(j => (j + 0.5) * hy >= top * Mu), rows = above.filter((j, q) => !q || (j + 0.5) * hy < (top + 1) * Mu);
    let brought = 0;
    for (const { time, lasts, speed, wide } of events) {
        const on = Math.min(to, time + lasts) - Math.max(from, time), v = speed / u.velocity, middle = x * Mu + nx / 2 * hx, half = wide / u.length / 2;
        if (!(on > 0)) continue;
        for (let i = 0; i < nx; i++) {
            const share = Math.max(0, Math.min((i + 1) * hx, middle + half) - Math.max(i * hx, middle - half)) / hx;
            if (!share) continue;
            for (const j of rows) {
                const c = m.at(m.g[0] + i, m.g[1] + j, 0), b = [0, 1, 2].map(d => m.cb[d][c]), size = Math.hypot(...b), up = Math.sign(b[1]), more = share * density / u.density * v * Math.abs(b[1]) / size * (on / u.time) / (rows.length * hy); // (through a level surface)
                m.rho[c] += more;
                for (let d = 0; d < 3; d++) m.mom[d][c] += more * v * up * b[d] / size;
                m.en[c] += more * (0.5 * v * v + 1.5 * T / u.temperature);
                brought += more * hx * hy * u.density * u.length ** 2;
            }
        }
    }
    return brought;
};

// puts a column of cool gas (g cm⁻², along the lines) into the dips over the neutral line, from 1 Mm over the chromosphere to the highest of
// them: at the pressure that is there, as wide on either side as that takes, cells that it fills in part with that part of it
const load = (m, u, rho, p, { column, top, highest, temperature }) => {
    const [nx, ny] = m.n, [hx, hy] = m.h, Mu = Mm / u.length, middle = nx / 2;
    for (let j = 0; j < ny; j++) {
        const Y = (j + 0.5) * hy / Mu;
        if (Y < top + 1 || Y > highest) continue;
        const at = m.at(m.g[0] + middle, m.g[1] + j, 0), [bx, by, bz] = [0, 1, 2].map(d => m.cb[d][at]), dense = p[at] * u.temperature / temperature, half = column / (dense * u.density * u.length) / 2 * Math.abs(bx) / Math.hypot(bx, by, bz);
        for (let i = 0; i < nx; i++) {
            const from = (i - middle) * hx, filled = Math.max(0, Math.min(from + hx, half) - Math.max(from, -half)) / hx, c = m.at(m.g[0] + i, m.g[1] + j, 0);
            rho[c] += filled * (dense - rho[c]);
        }
    }
};

// cfg (config.json `prominence2d`): { cells: [nx, ny], width, height (Mm), field: { strength B₀ (G), sag b, guide B_z (G) } or { strength
// B₀ (G), shear μ, concentration k (Mm⁻¹) }, supply: 'lifted' with lifted: { column (g cm⁻² along the lines) }, 'thrown' (with thrown: {
// from, a file of data/filaments }, by prominence2d-run.js), or null, chromosphere: { temperature (K), top (Mm) }, helium (nuclei per hydrogen nucleus), conduction: { coefficient, saturation,
// stages, trac }, gravity (cm s⁻²), alfven (km/s: the largest Alfvén speed, kept by adding mass where the gas has run off along lines that
// end on the walls; or null), relax (s), prominence: { density (cm⁻³), above, floor (Mm) } } and the law, heating(…) (heating.js); or
// with a heating of its own, { background c₀ (erg cm⁻³ s⁻¹ G⁻²), compensation: { below y_h, width y_d } (Mm), foot: { rate C₁ (erg cm⁻³
// s⁻¹), top y_c (Mm), scale λ (Mm²) } }, and then also chromosphere.smoothing (Mm) and corona: { flux F_c (erg cm⁻² s⁻¹), density
// (hydrogen, cm⁻³) at a height `at` (Mm) } → { m, u, eos, the field (G) of a point, the heating maps, corona: what atmosphere.js
// tells, and `raised`, the share of the cells to which the largest Alfvén speed adds gas from the start }
export const prominence2d = (cfg, { law = null } = {}) => {
    const helium = cfg.helium ?? 0, u = units({ length: 1e9, density: 1e9 * (1 + 4 * helium) * mp, temperature: 1e6, helium }), eos = ideal({ T0: u.temperature });
    const [nx, ny] = cfg.cells, width = cfg.width * Mm / u.length, height = cfg.height * Mm / u.length, [hx, hy] = [width / nx, height / ny];
    const { temperature: Tch, top, smoothing } = cfg.chromosphere, kappa = cfg.conduction.coefficient, own = cfg.heating;

    // the field in G at (X, Y) in Mm from the foot of the neutral line, and its flux function (G Mm)
    const { field, flux: flux0 } = cfg.field.guide === undefined ? arcade(cfg.field) : channel(cfg.field, cfg.width), { strength: B0 } = cfg.field;

    const g = -cfg.gravity * u.length / u.velocity ** 2, conduction = { units: u, coefficient: kappa, stages: cfg.conduction.stages, saturation: cfg.conduction.saturation, trac: cfg.conduction.trac ?? false };
    const m = mhd({ cells: [nx, ny], extent: [width, height], eos, boundary: ['linetied', 'linetied', 'periodic'], gravity: [0, g, 0], courant: cfg.courant ?? undefined, floor: cfg.alfven ? { rho: 1e-10, p: 1e-12, alfven: cfg.alfven * 1e5 / u.velocity } : undefined,
        radiation: { units: u, floor: Tch }, conduction, start: -(cfg.relax ?? 0) / u.time });
    const X = x => (x - width / 2) * u.length / Mm, Y = y => y * u.length / Mm;
    const fill = gas => m.set((x, y) => { const [, , bz] = field(X(x), Y(y)); return { ...gas(y), bz: bz / u.field }; }, (x, y) => [0, 0, flux0(X(x), Y(y)) * Mm / (u.field * u.length)]);
    if (!own) { // the gas after the field: the state of each line hangs on it
        fill(() => ({ rho: 1, p: 1 }));
        const { heating, rho, p, ...corona } = atmosphere(m, u, law, { up: 1, base: top * Mm, chromosphere: Tch, conduction: kappa });
        if (cfg.supply === 'lifted') load(m, u, rho, p, { column: cfg.lifted.column, top, highest: dipped(cfg.field, cfg.width), temperature: Tch });
        m.refill(rho, p);
        m.radiation.heating = { map: heating };
        return { m, u, eos, field, maps: { base: heating }, corona: { ...corona, raised: raised(m, rho) } };
    }

    // the temperature (K) at a height (Mm): the corona of constant conductive flux over the isothermal chromosphere, joined smoothly
    const { flux, density, at } = cfg.corona, coronal = yMm => (3.5 * flux * Math.max(yMm - top, 0) * Mm / kappa + Tch ** 3.5) ** (2 / 7);
    const temperature = yMm => Tch + (coronal(yMm) - Tch) * 0.5 * (1 + Math.tanh((yMm - top) / smoothing));

    // the pressure of each row in the discrete hydrostatic balance of the core, p_{j+1} − p_j = (ρ_j + ρ_{j+1}) g h/2, from the
    // density asked for at the height `at`
    const theta = Array.from({ length: ny }, (_, j) => temperature((j + 0.5) * hy * u.length / Mm) / u.temperature);
    const p = new Float64Array(ny), anchor = Math.min(ny - 1, Math.max(0, Math.floor(at * Mm / u.length / hy)));
    p[anchor] = density / u.n0 * theta[anchor];
    for (let j = anchor; j + 1 < ny; j++) p[j + 1] = p[j] * (1 + g * hy / (2 * theta[j])) / (1 - g * hy / (2 * theta[j + 1]));
    for (let j = anchor; j > 0; j--) p[j - 1] = p[j] * (1 - g * hy / (2 * theta[j])) / (1 + g * hy / (2 * theta[j - 1]));
    fill(y => { const j = Math.min(ny - 1, Math.floor(y / hy)); return { rho: p[j] / theta[j], p: p[j] }; });

    // the heating maps (erg cm⁻³ s⁻¹) and the share of the losses left, from the starting field at the cell centers
    const { background, compensation, foot } = own, base = new Float64Array(m.size), feet = new Float64Array(m.size), losses = new Float64Array(m.size).fill(1);
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
        const cell = m.at(m.g[0] + i, m.g[1] + j, 0), xm = X((i + 0.5) * hx), ym = Y((j + 0.5) * hy), [bx, by, bz] = field(xm, ym), share = (by / B0) ** 2;
        base[cell] = background * (bx * bx + by * by + bz * bz);
        losses[cell] = 1 - 0.5 * Math.cos(Math.PI * by / (2 * B0)) * (1 - Math.tanh((ym - compensation.below) / compensation.width));
        feet[cell] = foot.rate * share * (ym <= foot.top ? 1 : Math.exp(-((ym - foot.top) ** 2) / foot.scale));
    }
    m.radiation.heating = { map: base, added: { map: feet, from: 0 } };
    m.radiation.losses = losses;
    return { m, u, eos, field, maps: { base, feet, losses } };
};

// what the run follows, from the state of the core (hydrogen densities n, cm⁻³; heights from the photosphere, Mm; x from the
// neutral line): at the probe (the neutral line, 20 Mm up, where Xia et al. give the relaxed corona) T, n and β; the fastest flow
// anywhere and the hottest plasma; the prominence — the plasma denser than prominence.density above prominence.above (Xia et al.
// count 4.2·10¹⁰ cm⁻³) — its mass per cm along z, its area and its mean temperature (mass-weighted); its body, the dense cells
// joined to its densest one (eight neighbours, followed down to prominence.floor, so that a body reaching it touches the
// chromosphere): its bottom and top, where its middle stands, its tilt from the vertical (of the line from its mass-weighted
// middle near the bottom to that near the top), its width at mid-height, and the density, temperature, field and β of its densest
// cell half a megameter inside its bottom and its top; the dip: how far the field line through the middle of the body (else
// through the probe) lies higher 3 Mm to either side than there (negative while it arches); the top of the transition region over
// the neutral line (the lowest 0.1 MK); the coolest and the densest plasma above prominence.above, and where the densest is; the
// energies per cm along z
export const measure = (m, u, cfg, time = m.time * u.time) => { // (within prominence.within Mm of the neutral line, if it is given)
    const [nx, ny] = m.n, [hx, hy] = m.h, [gx, gy] = m.g, L = u.length, cell = (i, j) => m.at(gx + i, gy + j, 0), hxMm = hx * L / Mm, hyMm = hy * L / Mm;
    const T = c => m.eos.temperature(m.rho[c], m.pr[c]), n = c => m.rho[c] * u.n0, B2 = c => m.cb[0][c] ** 2 + m.cb[1][c] ** 2 + m.cb[2][c] ** 2;
    const beta = c => 2 * m.pr[c] / B2(c), gauss = c => Math.sqrt(B2(c)) * u.field, mid = nx / 2, row = yMm => Math.min(ny - 1, Math.max(0, Math.floor(yMm / hyMm)));
    const X = i => (i + 0.5 - nx / 2) * hxMm, Y = j => (j + 0.5) * hyMm;
    // over the neutral line: the mean of the two middle columns
    const axis = (j, f) => 0.5 * (f(cell(mid - 1, j)) + f(cell(mid, j)));
    const probe = row(20), { density: dense, above, floor = 4, within = Infinity } = cfg.prominence, dA = hx * hy * L * L;

    let vmax = 0, Tmax = 0, Tcool = Infinity, nmax = 0, densest = -1, mass = 0, area = 0, warmth = 0;
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
        const c = cell(i, j), t = T(c);
        vmax = Math.max(vmax, Math.hypot(m.vel[0][c], m.vel[1][c], m.vel[2][c]));
        Tmax = Math.max(Tmax, t);
        if (Y(j) < above || Math.abs(X(i)) > within) continue;
        Tcool = Math.min(Tcool, t);
        if (n(c) > nmax) { nmax = n(c); densest = j * nx + i; }
        if (n(c) > dense) { mass += m.rho[c] * u.density * dA; area += dA; warmth += m.rho[c] * t; }
    }

    // the body: a flood from the densest cell above prominence.above through the cells denser than prominence.density
    const body = new Uint8Array(nx * ny), lowest = row(floor);
    let bottom = null, top = null, jb = -1, jt = -1;
    if (nmax > dense) {
        const queue = new Int32Array(nx * ny);
        let head = 0, tail = 0;
        body[densest] = 1; queue[tail++] = densest; jb = jt = Math.floor(densest / nx);
        while (head < tail) {
            const q = queue[head++], i = q % nx, j = Math.floor(q / nx);
            jb = Math.min(jb, j); jt = Math.max(jt, j);
            for (let b = -1; b <= 1; b++) for (let a = -1; a <= 1; a++) {
                const ii = i + a, jj = j + b, p = jj * nx + ii;
                if (ii < 0 || ii >= nx || jj < lowest || jj >= ny || body[p] || !(n(cell(ii, jj)) > dense)) continue;
                body[p] = 1; queue[tail++] = p;
            }
        }
        bottom = jb * hyMm; top = (jt + 1) * hyMm;
    }
    // in a row of the body: its mass-weighted x, its width, its densest cell
    const inRow = j => {
        let w = 0, sx = 0, count = 0, best = -1;
        for (let i = 0; i < nx; i++) if (body[j * nx + i]) { const c = cell(i, j); w += m.rho[c]; sx += m.rho[c] * X(i); count++; if (best < 0 || m.rho[c] > m.rho[cell(best, j)]) best = i; }
        return count ? { x: sx / w, width: count * hxMm, best } : null;
    };
    const inward = Math.max(1, Math.round(0.5 / hyMm)), found = bottom !== null;
    const [jl, jh] = found ? (jt - jb >= 2 * inward ? [jb + inward, jt - inward] : [Math.floor((jb + jt) / 2), Math.floor((jb + jt) / 2)]) : [-1, -1];
    const jm = found ? Math.floor((jb + jt) / 2) : row(20), lowRow = found && inRow(jl), highRow = found && inRow(jh), midRow = found && inRow(jm);
    const at = (j, r) => r ? { n: n(cell(r.best, j)), T: T(cell(r.best, j)), B: gauss(cell(r.best, j)), beta: beta(cell(r.best, j)) } : null;
    const xm = midRow ? midRow.x : 0, middle = found ? Y(jm) : 20;
    const tilt = found && jh > jl && lowRow && highRow ? Math.atan2(highRow.x - lowRow.x, Y(jh) - Y(jl)) * 180 / Math.PI : null;

    // A_z (code units) up the face nearest the middle of the body (the neutral line without one) and up the faces 3 Mm to either
    // side, from the bottom (A_z there from B_y)
    const azColumn = i => { let a = 0; for (let q = 0; q < i; q++) a -= m.B[1][m.at(gx + q, gy, 0)] * hx; const col = new Float64Array(ny + 1); col[0] = a; for (let j = 0; j < ny; j++) col[j + 1] = col[j] + m.B[0][m.at(gx + i, gy + j, 0)] * hy; return col; };
    const heightOf = (col, A) => { for (let j = 0; j < ny; j++) if ((col[j] - A) * (col[j + 1] - A) <= 0 && col[j + 1] !== col[j]) return (j + (A - col[j]) / (col[j + 1] - col[j])) * hyMm; return null; };
    const face = Math.min(nx, Math.max(0, Math.round(nx / 2 + xm / hxMm))), centre = azColumn(face), side = Math.round(3 / hxMm);
    const jy = middle / hyMm, A = centre[Math.floor(jy)] + (centre[Math.floor(jy) + 1] - centre[Math.floor(jy)]) * (jy - Math.floor(jy));
    const sides = [face - side, face + side].filter(i => i >= 0 && i <= nx).map(i => heightOf(azColumn(i), A)).filter(v => v !== null);
    const dip = sides.length ? sides.reduce((s, v) => s + v, 0) / sides.length - middle : null;

    // the top of the transition region over the neutral line
    let tr = null;
    for (let j = 0; j < ny; j++) if (axis(j, T) > 1e5) { tr = Y(j); break; }

    const energy = f => m.total(f) * u.pressure * L * L;
    return {
        time, probe: { T: axis(probe, T), n: axis(probe, n), beta: axis(probe, beta), B: axis(probe, gauss) },
        vmax: vmax * u.velocity / 1e5, Tmax, Tcool: Number.isFinite(Tcool) ? Tcool : null, nmax, densest: densest >= 0 ? [X(densest % nx), Y(Math.floor(densest / nx))] : null,
        mass, area: area / (Mm * Mm), Tprom: mass > 0 ? warmth / (mass / (u.density * dA)) : null,
        bottom, top, touches: found && jb <= lowest, x: found ? xm : null, tilt, width: midRow ? midRow.width : 0,
        base: at(jl, lowRow), summit: at(jh, highRow), dip, middle, tr,
        magnetic: energy(c => 0.5 * B2(c)), kinetic: energy(c => 0.5 * m.rho[c] * (m.vel[0][c] ** 2 + m.vel[1][c] ** 2 + m.vel[2][c] ** 2)), thermal: energy(c => m.eos.energy(m.rho[c], m.pr[c])),
    };
};
