import { hydrostatic, thread } from './thread.js';

// The check of TRAC for the prominence of stage 5f as Xia, Chen & Keppens (2012) set it up (config.json `published`), along one of its
// field lines in 1D (thread.js): the field line of the arcade of prominence2d.js that crosses the neutral line at the height `apex`. In
// the plane it is an arc of the circle of radius r = apex + c/k about the point c/k under the photosphere; the shear stretches it in 3D
// by √(1 + (a/kr)²), and |B| is the same all along it, so the tube keeps one cross-section. Gravity along it, the same three heating
// maps read along it (the background c₀B², the share of the losses left, the heating at the feet from t = 0), the same chromosphere,
// corona and helium, both ends closed at the photosphere. Run with and without TRAC on cells from those of the 2.5D run down, the runs
// without TRAC show what a resolved transition region gives and whether TRAC at coarse cells gives it too.

const Mm = 1e8;

// cfg: config.json's `prominence2d` as Xia et al. have it (`published`); apex (Mm), cell (km), trac → { t (the thread), n, ds, x, y
// (Mm, per cell), heating (what the thread uses), base, feet (erg cm⁻³ s⁻¹), share (of the losses kept), length (Mm, in 3D), helium }
export const traced = (cfg, { apex, cell, trac }) => {
    const { strength: B0, shear: mu, concentration: kk } = cfg.field, a = 2 * mu / (1 + mu * mu), c = (1 - mu * mu) / (1 + mu * mu);
    const r = apex + c / kk, stretch = Math.sqrt(1 + (a / (kk * r)) ** 2), half = Math.acos(c / kk / r); // the feet at ±half from the top
    const length = 2 * half * r * stretch, n = Math.round(length * 1e3 / cell), ds = length * Mm / n;
    const theta = i => ((i + 0.5) / n * 2 - 1) * half, x = Float64Array.from({ length: n }, (_, i) => r * Math.sin(theta(i))), y = Float64Array.from({ length: n }, (_, i) => -c / kk + r * Math.cos(theta(i)));
    const field = (X, Y) => { const f = a * a + (kk * X) ** 2 + (kk * Y + c) ** 2; return [2 * B0 * (kk * Y + c) / f, -2 * B0 * kk * X / f, 2 * B0 * a / f]; };

    // gravity along +s (from the left foot): −g dy/ds, dy/ds = −sin θ / stretch
    const gravity = Float64Array.from({ length: n }, (_, i) => cfg.gravity * Math.sin(theta(i)) / stretch);
    const area = new Float64Array(n + 1).fill(1);
    const { background, compensation, foot } = cfg.heating, base = new Float64Array(n), feet = new Float64Array(n), share = new Float64Array(n);
    for (let i = 0; i < n; i++) {
        const [bx, by, bz] = field(x[i], y[i]);
        base[i] = background * (bx * bx + by * by + bz * bz);
        share[i] = 1 - 0.5 * Math.cos(Math.PI * by / (2 * B0)) * (1 - Math.tanh((y[i] - compensation.below) / compensation.width));
        feet[i] = foot.rate * (by / B0) ** 2 * (y[i] <= foot.top ? 1 : Math.exp(-((y[i] - foot.top) ** 2) / foot.scale));
    }
    const heating = Float64Array.from(base);

    // the starting atmosphere of prominence2d.js along the line: the temperature by height, hydrostatic from the density at the
    // bottom (here the first cell)
    const { temperature: Tch, top, smoothing } = cfg.chromosphere, { flux } = cfg.corona, kappa = cfg.conduction.coefficient;
    const coronal = h => (3.5 * flux * Math.max(h - top, 0) * Mm / kappa + Tch ** 3.5) ** (2 / 7);
    const temperature = Float64Array.from(y, h => Tch + (coronal(h) - Tch) * 0.5 * (1 + Math.tanh((h - top) / smoothing)));
    const helium = cfg.helium ?? 0, k = 1.380649e-16;
    const density = hydrostatic({ ds, gravity }, temperature, (2 + 3 * helium) * cfg.corona.density * k * temperature[0], 0, helium);
    const t = thread({ ds, area, gravity, heating, share }, { chromosphere: Tch, courant: cfg.courant ?? 0.4, trac, conduction: kappa, helium });
    t.set(density, temperature);
    t.time = -(cfg.relax ?? 0);
    return { t, n, ds, x, y, heating, base, feet, share, length, helium };
};

// what a run follows: T and n at the apex (the middle of the line); the coolest plasma above prominence.above and the column of
// condensed plasma there (denser than prominence.density, g cm⁻² of the tube's section); the top of the transition region at each
// foot (the first 0.1 MK from that end); the mean density of the corona above prominence.above; the fastest flow; the cutoff TRAC
// uses, and the one its criterion gives whether it is on or not (how far the grid is from resolving the transition region)
export const measure = (line, cfg) => {
    const { t, n, ds, y, helium } = line, nH = i => t.rho[i] / ((1 + 4 * helium) * 1.67262192e-24), mid = Math.floor(n / 2);
    const { density: dense, above } = cfg.prominence;
    let coolest = Infinity, column = 0, corona = 0, count = 0, fastest = 0, peak = 0, cut = cfg.chromosphere.temperature;
    for (let i = 0; i < n; i++) {
        fastest = Math.max(fastest, Math.abs(t.velocity[i]));
        peak = Math.max(peak, t.T[i]);
        if (i < n - 1 && Math.abs(t.T[i + 1] - t.T[i]) > 0.25 * (t.T[i] + t.T[i + 1])) cut = Math.max(cut, t.T[i], t.T[i + 1]);
        if (y[i] < above) continue;
        coolest = Math.min(coolest, t.T[i]);
        if (nH(i) > dense) column += t.rho[i] * ds; else { corona += nH(i); count++; }
    }
    const foot = from => { for (let q = 0; q < n; q++) { const i = from ? n - 1 - q : q; if (t.T[i] > 1e5) return y[i]; } return null; };
    const middle = [mid - 1, mid].filter(i => i >= 0);
    return {
        time: t.time, apex: { T: middle.reduce((s, i) => s + t.T[i], 0) / middle.length, n: middle.reduce((s, i) => s + nH(i), 0) / middle.length },
        coolest, column, corona: count ? corona / count : 0, feet: [foot(false), foot(true)], fastest: fastest / 1e5,
        cutoff: t.cutoff, criterion: Math.min(cut, Math.max(0.2 * peak, cfg.chromosphere.temperature)),
    };
};
