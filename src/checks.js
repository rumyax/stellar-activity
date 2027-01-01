import { readFileSync } from 'node:fs';
import { axis } from './axis.js';
import { births } from './births.js';
import { G, Msun, Rsun, day, k, mp, year } from './constants.js';
import { corona } from './corona.js';
import { walker } from './feet.js';
import { dips } from './filaments.js';
import { friction } from './friction.js';
import { heating, upright } from './heating.js';
import { random } from './random.js';
import { ropeFinder } from './ropes.js';
import { setup } from './setup.js';
import { add, condensing, shearing } from './shear.js';
import { spread, steadyLine } from './steady.js';
import { exchange, lift, lowest, pour, streams } from './supply.js';
import { surface } from './surface.js';
import { hydrostatic, losses, thread } from './thread.js';
import { T1, climb, foot, footing, halfway, passing, sinks, surge } from './transition.js';
import { ideal } from './eos.js';
import { gem, measure } from './gem.js';
import { demBin, demBins, goes, goesTemperature, xrays } from './goes.js';
import { mhd } from './mhd.js';
import { elliptic, titovDemoulin } from './rope.js';
import { units } from './units.js';

// every line is for the eye, with what it should be beside it; but a line with a number that is none fails the suite
const say = console.log;
console.log = line => { say(line); if (/NaN|Infinity|undefined/.test(line)) process.exitCode = 1; };

// Checks of the solvers: `npm run checks`. The surface transport (stage 1): diffusion alone must damp a spherical harmonic Y_l^m as
// exp(−l(l+1) η t / R²), whatever m, the poles included; a uniform rotation must turn a pattern exactly; the flow and the
// regions must keep the net flux at zero; and the answer must converge as the grid and the step shrink
const still = { R: Rsun, omega: () => 2.8e-6, frame: 2.8e-6 };
const quiet = { step: 1, diffusion: 250, flow: { speed: 0, cutoff: 75 } };

// the amplitude of a pattern in the field, by projection weighted with the cell areas
const amplitude = (model, pattern) => {
    const { sphere: { nTheta, nPhi, theta, phi, area }, field } = model;
    let dot = 0, norm = 0;
    for (let j = 0; j < nTheta; j++) for (let i = 0; i < nPhi; i++) {
        const p = pattern(theta[j], phi[i]);
        dot += field[j * nPhi + i] * p * area[j];
        norm += p * p * area[j];
    }
    return dot / norm;
};

const fill = (model, pattern) => {
    const { sphere: { nTheta, nPhi, theta, phi }, field } = model;
    for (let j = 0; j < nTheta; j++) for (let i = 0; i < nPhi; i++) field[j * nPhi + i] = pattern(theta[j], phi[i]);
};

const harmonics = [
    ['Y₁⁰ cos θ', 1, (th, ph) => Math.cos(th)],
    ['Y₁¹ sin θ cos φ', 1, (th, ph) => Math.sin(th) * Math.cos(ph)],
    ['Y₃² sin²θ cos θ cos 2φ', 3, (th, ph) => Math.sin(th) ** 2 * Math.cos(th) * Math.cos(2 * ph)],
    ['Y₈⁵ sin⁵θ (15 cos³θ − 3 cos θ) cos 5φ', 8, (th, ph) => Math.sin(th) ** 5 * (15 * Math.cos(th) ** 3 - 3 * Math.cos(th)) * Math.cos(5 * ph)]
];

console.log('Diffusion of spherical harmonics over 2 years, 256 × 512 cells, a step of 1 day, η = 250 km²/s:');
for (const [name, l, pattern] of harmonics) {
    const model = surface(still, { ...quiet, grid: [256, 512] });
    fill(model, pattern);
    const start = amplitude(model, pattern);
    for (let n = 0; n < 2 * 365; n++) model.advance();
    const ratio = amplitude(model, pattern) / start, exact = Math.exp(-l * (l + 1) * 250e10 * 2 * 365 * day / Rsun ** 2);
    console.log(`  ${name.padEnd(38)} ${ratio.toFixed(6)} against ${exact.toFixed(6)} (error ${((ratio / exact - 1) * 100).toFixed(3)}%)`);
}

console.log('A uniform rotation of 1 µrad/s against the frame, no diffusion, 10 days:');
{
    const model = surface({ R: Rsun, omega: () => 3.8e-6, frame: 2.8e-6 }, { ...quiet, diffusion: 1e-9, grid: [64, 256] });
    fill(model, (th, ph) => Math.sin(th) * Math.cos(ph));
    for (let n = 0; n < 10; n++) model.advance();
    const turned = 1e-6 * 10 * day, c = amplitude(model, (th, ph) => Math.sin(th) * Math.cos(ph)), s = amplitude(model, (th, ph) => Math.sin(th) * Math.sin(ph));
    console.log(`  turned by ${(Math.atan2(s, c) * 180 / Math.PI).toFixed(6)}° against ${(turned * 180 / Math.PI).toFixed(6)}°, amplitude ${Math.hypot(c, s).toFixed(9)}`);
}

// a tilted region at 20° in the flow of Jiang et al. (2014): its axial dipole after 2 years on three grids and two steps
const region = { latitude: 20 * Math.PI / 180, longitude: 1, flux: 1e22, separation: 5 * Math.PI / 180, width: 1.5 * Math.PI / 180, tilt: 6 * Math.PI / 180, leading: 1 };
const sun = { R: Rsun, omega: latitude => 1e-6 * (2.902 - 0.464 * Math.sin(latitude) ** 2 - 0.328 * Math.sin(latitude) ** 4), frame: 2 * Math.PI / (25.38 * day) };
const transport = { diffusion: 250, flow: { speed: 11, cutoff: 75 } };
console.log('A region of 10²² Mx at 20°, tilted 6°, with the differential rotation and the flow, after 2 years:');
for (const [grid, step] of [[[128, 256], 1], [[256, 512], 1], [[512, 1024], 1], [[256, 512], 0.25]]) {
    const model = surface(sun, { ...transport, grid, step });
    model.addRegion(region);
    const steps = Math.round(2 * year / day / step);
    for (let n = 0; n < steps; n++) model.advance();
    const { unsigned, net } = model.flux();
    console.log(`  ${grid.join(' × ')}, step ${step} d: dipole ${model.dipole().toExponential(5)} G, north cap ${model.cap(Math.PI / 3).toExponential(4)} G, ` +
        `unsigned ${unsigned.toExponential(3)} Mx, net/unsigned ${(net / unsigned).toExponential(1)}`);
}

// The potential corona (stage 2): a dipole and some higher harmonics on the photosphere against the exact PFSS solution, whose
// B_r at the source surface ρ is (2l + 1) ρ^−(l+2) / ((l + 1) + l ρ^−(2l+1)) of that at the photosphere; the photospheric B_r must
// come back exactly, and the divergence of every cell vanish
const pfss = (l, rho) => (2 * l + 1) * rho ** -(l + 2) / ((l + 1) + l * rho ** -(2 * l + 1));
console.log('The potential field of a dipole, source surface at 2.5 R, B_r there over B_r below (exact 0.093023):');
for (const grid of [[24, 64, 128], [48, 64, 128], [96, 64, 128]]) {
    const c = corona({ grid, source: 2.5 }), br = new Float64Array(c.layer);
    for (let j = 0; j < c.ns; j++) br.fill(c.sCell[j], j * c.np, (j + 1) * c.np); // the cell mean of cos θ is the middle s
    c.solve(br);
    const { Br, Bt, Bp } = c.volume(), top = c.sourceSurface(new Float64Array(c.layer));
    let back = 0, ratio = 0, worst = 0, scale = 0;
    for (let n = 0; n < c.layer; n++) back = Math.max(back, Math.abs(Br[n] - br[n]));
    for (let j = 0; j < c.ns; j++) ratio += top[j * c.np] / c.sCell[j] / c.ns;
    for (let i = 0; i < c.nr; i++) {
        const H = (c.rFace[i + 1] ** 2 - c.rFace[i] ** 2) / 2;
        for (let j = 0; j < c.ns; j++) for (let k = 0; k < c.np; k++) {
            const n = j * c.np + k, out = Br[(i + 1) * c.layer + n] * c.rFace[i + 1] ** 2 * c.ds * c.dp - Br[i * c.layer + n] * c.rFace[i] ** 2 * c.ds * c.dp
                + (Bt[(i * (c.ns + 1) + j + 1) * c.np + k] * Math.sqrt(c.sin2Face[j + 1]) - Bt[(i * (c.ns + 1) + j) * c.np + k] * Math.sqrt(c.sin2Face[j])) * c.dp * H
                + (Bp[i * c.layer + j * c.np + (k + 1) % c.np] - Bp[i * c.layer + n]) * c.dTheta[j] * H;
            worst = Math.max(worst, Math.abs(out));
            scale = Math.max(scale, Math.abs(Br[i * c.layer + n]) * c.rFace[i] ** 2 * c.ds * c.dp);
        }
    }
    console.log(`  ${grid.join(' × ')}: ${ratio.toFixed(6)} (error ${((ratio / pfss(1, 2.5) - 1) * 100).toFixed(4)}%), photospheric B_r back to ${back.toExponential(1)}, divergence ${(worst / scale).toExponential(1)} of a face's flux (single precision)`);
}
console.log('Higher harmonics on the full grid 48 × 160 × 512, B_r at the source surface over the exact:');
{
    const c = corona({ grid: [48, 160, 512], source: 2.5 });
    for (const [l, m, f] of [[2, 1, (s, p) => s * Math.sqrt(1 - s * s) * Math.cos(p)], [3, 2, (s, p) => (1 - s * s) * s * Math.cos(2 * p)], [6, 4, (s, p) => (1 - s * s) ** 2 * (11 * s * s - 1) * Math.cos(4 * p)]]) {
        const br = new Float64Array(c.layer);
        for (let j = 0; j < c.ns; j++) for (let k = 0; k < c.np; k++) br[j * c.np + k] = f(c.sCell[j], (k + 0.5) * c.dp);
        c.solve(br);
        const top = c.sourceSurface(new Float64Array(c.layer));
        let dot = 0, norm = 0;
        for (let n = 0; n < c.layer; n++) { dot += top[n] * br[n]; norm += br[n] * br[n]; }
        console.log(`  l = ${l}, m = ${m}: ${(dot / norm / pfss(l, 2.5)).toFixed(5)}`);
    }
}

// The corona with currents (stage 3), on a small grid: a dipole and a bipole of ±100 G at 20° N. Built from its potential field,
// the vector potential must give back B to the single precision of that field and no divergence; held still without outflow it must
// stay put. The relaxation must leave the helicity alone: what the footpoints put in, by a turn of the bipole, must be there days
// later, whether the wind blows or not, and the energy must fall all the while. A turn counterclockwise seen from above must make
// dextral dips over the bipole (negative helicity), and clockwise sinistral ones (positive helicity)
{
    const c = corona({ grid: [16, 48, 128], source: 2.5 }), lat = 0.35, w = 0.08, br = new Float64Array(c.layer);
    const centers = [[Math.PI / 2 - lat, 1.0, 100], [Math.PI / 2 - lat, 1.3, -100]];
    const dist = (t1, p1, t2, p2) => Math.acos(Math.min(1, Math.cos(t1) * Math.cos(t2) + Math.sin(t1) * Math.sin(t2) * Math.cos(p1 - p2)));
    for (let j = 0; j < c.ns; j++) for (let k = 0; k < c.np; k++) {
        const th = Math.acos(c.sCell[j]), p = (k + 0.5) * c.dp;
        br[j * c.np + k] = 5 * c.sCell[j] + centers.reduce((s, [t0, p0, b]) => s + b * Math.exp(-0.5 * (dist(th, p, t0, p0) / w) ** 2), 0);
    }
    c.solve(br);
    const pot = c.volume(), chi = c.stream(new Float64Array(c.layer)), settings = { relaxation: { surface: 4e14, power: 2 }, polar: 45, outflow: { speed: 0, width: 0.1 } }, windy = { ...settings, outflow: { speed: 25, width: 0.1 } };
    const mf = friction(c, settings, Rsun);
    mf.fromField(pot, chi);
    let back = 0, divergence = 0, scale = 0;
    for (let n = 0; n < mf.Br.length; n++) back = Math.max(back, Math.abs(mf.Br[n] - pot.Br[n]));
    for (let i = 0; i < c.nr; i++) for (let j = 0; j < c.ns; j++) for (let k = 0; k < c.np; k++) {
        const { Br, Bt, Bp, H, L, F } = mf, n = i * L + j * c.np + k;
        const out = (Br[n + L] * c.rFace[i + 1] ** 2 - Br[n] * c.rFace[i] ** 2) * c.ds * c.dp + (Bt[i * F + (j + 1) * c.np + k] * mf.sinFace[j + 1] - Bt[i * F + j * c.np + k] * mf.sinFace[j]) * c.dp * H[i]
            + (Bp[i * L + j * c.np + (k + 1) % c.np] - Bp[n]) * c.dTheta[j] * H[i];
        divergence = Math.max(divergence, Math.abs(out));
        scale = Math.max(scale, Math.abs(Br[n]) * c.rFace[i] ** 2 * c.ds * c.dp);
    }
    const E0 = mf.energy(), dt = 0.8 * mf.dtMax;
    for (let n = 0; n < Math.round(1 / dt); n++) mf.advance(dt);
    mf.curlA();
    let moved = 0;
    for (let n = 0; n < mf.Br.length; n++) moved = Math.max(moved, Math.abs(mf.Br[n] - pot.Br[n]));
    console.log('Magnetofriction, 16 × 48 × 128 cells, a dipole and a bipole of ±100 G:');
    console.log(`  B from the vector potential of the potential field: within ${back.toExponential(1)} G; divergence ${(divergence / scale).toExponential(1)} of a face's flux`);
    console.log(`  held for a day without outflow: energy ${(mf.energy() / E0 - 1).toExponential(1)} relative, B moved by ${moved.toExponential(1)} G`);

    // the relative helicity against the potential field of the same B_r on both boundaries, and what the edges have put in
    const reference = friction(c, settings, Rsun), helicity = m => { reference.fromField(c.between(br, m.Br.slice(c.nr * c.layer)), chi); return m.helicity(reference).reduce((a, b) => a + b, 0); };
    const psi = new Float64Array((c.ns + 1) * c.np);
    for (let j = 0; j <= c.ns; j++) for (let k = 0; k < c.np; k++) {
        const th = Math.acos(c.sFace[j]), p = k * c.dp;
        psi[j * c.np + k] = centers.reduce((s, [t0, p0, b]) => s + b * w * w * (1 - Math.exp(-0.5 * (dist(th, p, t0, p0) / w) ** 2)), 0);
    }
    const turning = angle => { // the edges of a turn by `angle`
        const T = new Float64Array(c.layer), P = new Float64Array((c.ns + 1) * c.np);
        for (let j = 0; j < c.ns; j++) for (let k = 0; k < c.np; k++) T[j * c.np + k] = angle * (psi[(j + 1) * c.np + k] - psi[j * c.np + k]) / c.dTheta[j];
        for (let j = 1; j < c.ns; j++) for (let k = 0; k < c.np; k++) P[j * c.np + k] = angle * (psi[j * c.np + (k + 1) % c.np] - psi[j * c.np + k]) / (mf.sinFace[j] * c.dp);
        return { T, P };
    };
    // the edges brought to `last` over `driven` days, then `held` days at rest
    const drivenBy = (m, last, driven, held, visit) => {
        const steps = Math.round(driven / dt), rest = Math.round(held / dt), T = new Float64Array(c.layer), P = new Float64Array((c.ns + 1) * c.np);
        for (let n = 1; n <= steps + rest; n++) {
            if (n <= steps) { for (let q = 0; q < T.length; q++) T[q] = last.T[q] * n / steps; for (let q = 0; q < P.length; q++) P[q] = last.P[q] * n / steps; }
            m.setBoundary(chi, T, P);
            m.advance(dt);
            visit?.(n - steps);
        }
        m.curlA();
        return m;
    };
    const over = m => dips(m, c, { height: 1.3, flat: 0.2 }).filter(d => Math.abs(d.latitude - lat) < 0.2 && Math.abs((d.k + 0.5) * c.dp - 1.15) < 0.35);
    {
        const m = friction(c, settings, Rsun), last = turning(Math.PI / 2), given = m.injected(chi, last.T, last.P).reduce((a, b) => a + b, 0);
        m.fromField(pot, chi);
        const start = helicity(m), at = [];
        let energy = Infinity, up = 0;
        drivenBy(m, last, 1, 2, n => {
            const whole = [0, 1, 2].some(days => n === Math.round(days / dt));
            if (n < 0 || !whole && n % Math.round(1 / dt / 3)) return;
            m.curlA();
            const e = m.energy();
            up = Math.max(up, e / energy - 1); energy = e;
            if (whole) at.push(helicity(m));
        });
        console.log(`  helicity of the bipole turned by a quarter, over what the footpoints put in (1; nothing before it: ${(start / given).toExponential(0)}): ${at.map(h => (h / given).toFixed(5)).join(', ')} at the end of the turn, a day and two days later, no wind; energy ${(100 * (energy / E0 - 1)).toFixed(1)}% above the potential field's, never rising (${up.toExponential(0)})`);
        // what it loses over the next hour against what the friction destroys by the books of the energy
        const before = m.energy(), lost = m.losses(1, 1).friction[0], hour = Math.max(1, Math.round(1 / 24 / dt));
        for (let n = 0; n < hour; n++) m.advance(dt);
        m.curlA();
        console.log(`  the energy it loses in the next hour over what the friction destroys: ${((before - m.energy()) / ((lost + m.losses(1, 1).friction[0]) / 2 * hour * dt * 86400)).toFixed(3)}`);
    }
    // the hyperdiffusion must take η_h ∫ B² (∇α)² dV / 4π of energy a unit of time: on a radial field of ±10 G / r², + in the north, with a
    // wave of twist at 37° N, where α = J_r / B_r
    {
        const eta = 1e33, step = 1e-5, { nr, ns, np, dr, ds, dp } = c, wave = hyperdiffusion => {
            const f = friction(c, { ...settings, hyperdiffusion }, Rsun);
            for (let i = 0; i <= nr; i++) for (let j = 0; j <= ns; j++) for (let k = 0; k < np; k++) {
                const s = c.sFace[j], n = i * f.F + j * np + k;
                f.Ap[n] = j === 0 || j === ns ? 0 : 10 * (1 - Math.abs(s)) / (c.rFace[i] * f.sinFace[j]);
                if (i < nr) f.Ar[n] = 0.01 * Math.exp(-(((s - 0.6) / 0.2) ** 2)) * Math.cos(6 * k * dp);
            }
            f.curlA();
            return f;
        };
        const at = wave(0), alpha = new Float64Array(nr * c.layer), b2 = i => (10 / c.rCell[i] ** 2) ** 2;
        at.curlB();
        for (let i = 0; i < nr; i++) for (let j = 0; j < ns; j++) for (let k = 0; k < np; k++) { const f = i * at.F + j * np, n = i * c.layer + j * np + k, e = (k + 1) % np; alpha[n] = (at.Jr[f + k] + at.Jr[f + e] + at.Jr[f + np + k] + at.Jr[f + np + e]) / 2 / (at.Br[n] + at.Br[n + c.layer]); }
        let sum = 0;
        for (let i = 0; i < nr; i++) for (let j = 0; j < ns; j++) for (let k = 0; k < np; k++) {
            const n = i * c.layer + j * np + k, r = c.rCell[i];
            sum += b2(i) * (alpha[n - k + (k + 1) % np] - alpha[n]) ** 2 * at.H[i] * c.dTheta[j] / (r * c.sinCell[j] * dp);
            if (j + 1 < ns) sum += b2(i) * (alpha[n + np] - alpha[n]) ** 2 * at.H[i] * at.sinFace[j + 1] ** 2 * dp / (r * ds);
            if (i + 1 < nr) sum += (b2(i) + b2(i + 1)) / 2 * (alpha[n + c.layer] - alpha[n]) ** 2 * c.rFace[i + 1] * ds * dp / dr;
        }
        const [without, left] = [0, eta].map(hyperdiffusion => { const f = wave(hyperdiffusion); f.advance(step); f.curlA(); return f.energy(); });
        console.log(`  the hyperdiffusion takes ${((without - left) / (eta * day / Rsun * step * sum / (4 * Math.PI))).toFixed(3)} of the energy it should from a wave of twist (1 but for the grid)`);
    }
    for (const turn of [1, -1]) {
        const m = friction(c, windy, Rsun);
        m.fromField(pot, chi);
        drivenBy(m, turning(turn * 2 * Math.PI), 3, 1);
        const list = over(m);
        console.log(`  a full turn ${turn > 0 ? 'counterclockwise' : 'clockwise'}: ${list.filter(d => d.chirality > 0).length} dextral and ${list.filter(d => d.chirality < 0).length} sinistral dips over the bipole, free energy ${((m.energy() / E0 - 1) * 100).toFixed(0)}%`);
    }

    // a region coming up while the flows carry it along: the edges must bring its flux and nothing else, the feet outside it must stand
    // still, and it must bring the helicity it is given; the stream function alone would move the feet all over the star
    {
        const born = births(c, Rsun), R2 = Rsun * Rsun, state = (f, way = 0) => { const d = 0.12 * (0.4 + 0.6 * f), at = [[0.3 + 0.1 * d + 0.1 * way, 3 + d / 2 + way, 1], [0.3 - 0.1 * d + 0.1 * way, 3 - d / 2 + way, -1]]; return { latitude: 0.3 + 0.1 * way, longitude: 3 + way, flux: 2e22 * f, width: Math.max(d / 4, 0.03), poles: at.map(([latitude, longitude, sign]) => ({ latitude, longitude, sign })) }; };
        const patches = ({ flux, width, poles }) => { // the two patches on the cells, each with its flux, cut off at four widths
            const out = new Float64Array(c.layer);
            for (const { latitude, longitude, sign } of poles) {
                const cells = [];
                let sum = 0;
                for (let n = 0; n < c.layer; n++) { const d = dist(Math.acos(c.sCell[Math.floor(n / c.np)]), (n % c.np + 0.5) * c.dp, Math.PI / 2 - latitude, longitude); if (d < 4 * width) { const g = Math.exp(-0.5 * (d / width) ** 2); cells.push([n, g]); sum += g; } }
                for (const [n, g] of cells) out[n] += sign * flux * g / (sum * c.ds * c.dp * R2);
            }
            return out;
        };
        const was = state(0.5), from = state(0.5, 0.02), to = state(1, 0.02), b0 = patches(was), b1 = patches(to), change = b1.map((v, n) => v - b0[n]), T = new Float64Array(c.layer), P = new Float64Array((c.ns + 1) * c.np), { rows, columns } = born.add({ was, from, to }, b0, b1, T, P);
        const flux = (T, P, j, k) => ((T[j * c.np + k] - T[j * c.np + (k + 1) % c.np]) * c.dTheta[j] + (P[(j + 1) * c.np + k] * mf.sinFace[j + 1] - P[j * c.np + k] * mf.sinFace[j]) * c.dp) / (c.ds * c.dp);
        let off = 0, most = 0, outside = 0;
        for (let j = 0; j < c.ns; j++) for (let k = 0; k < c.np; k++) {
            off = Math.max(off, Math.abs(flux(T, P, j, k) - change[j * c.np + k])); most = Math.max(most, Math.abs(change[j * c.np + k]));
            const column = columns[0] + (((k - columns[0]) % c.np) + c.np) % c.np;
            if (j < rows[0] || j > rows[1] || column > columns[1]) outside = Math.max(outside, Math.abs(T[j * c.np + k]));
        }
        c.solve(change);
        const T1 = new Float64Array(c.layer), P1 = new Float64Array((c.ns + 1) * c.np);
        mf.setBoundary(c.stream(new Float64Array(c.layer)), null, null, T1, P1);
        const size = a => Math.max(...a.map(Math.abs)), far = Math.max(...T1.filter((_, n) => Math.abs(n % c.np - 3 / c.dp) > c.np / 4).map(Math.abs));
        const tT = new Float64Array(c.layer), tP = new Float64Array((c.ns + 1) * c.np), wanted = 0.05 * (to.flux ** 2 - from.flux ** 2);
        born.turn(to, wanted, b0.map((v, n) => (v + b1[n]) / 2), tT, tP);
        c.solve(b0.map((v, n) => (v + b1[n]) / 2));
        const put = mf.injected(c.stream(new Float64Array(c.layer)), tT, tP).reduce((a, b) => a + b, 0);
        let turned = 0;
        for (let j = 0; j < c.ns; j++) for (let k = 0; k < c.np; k++) turned = Math.max(turned, Math.abs(flux(tT, tP, j, k)));
        console.log(`  a region of 2·10²² Mx coming up: its B_r within ${(off / most).toExponential(1)}, the electric field outside it ${(outside / size(T)).toExponential(0)} of that inside (the stream function's a quarter of the star away and farther: ${(far / size(T1)).toExponential(0)}); its turn puts in ${(put / wanted).toFixed(6)} of the helicity asked for and changes B_r by ${(turned / most).toExponential(0)}`);

        // the star turned as one body by a quarter of a cell, with a region on it that is only carried along, must put in no helicity: what the
        // region is carried by, what the flow does to the rest of the field and what the stream function does cancel
        const way = Math.PI / 2 / c.np, wide = shift => ({ latitude: 0.3, longitude: 3 + shift, flux: 5e22, width: 0.1, poles: [1, -1].map(sign => ({ latitude: 0.3 + 0.02 * sign, longitude: 3 + shift + 0.2 * sign, sign })) });
        const rest = shift => Float64Array.from(br, (_, n) => { const s = c.sCell[Math.floor(n / c.np)]; return 5 * s + centers.reduce((sum, [t0, p0, b]) => sum + b * Math.exp(-0.5 * (dist(Math.acos(s), (n % c.np + 0.5) * c.dp, t0, p0 + shift) / 0.1) ** 2), 0); });
        const [own, carried] = [0, way].map(shift => patches(wide(shift))), others = [0, way].map(rest), sum = (a, b, f = 1) => a.map((v, n) => v + f * b[n]), stream = b => { c.solve(b); return c.stream(new Float64Array(c.layer)); };
        const edges = () => ({ T: new Float64Array(c.layer), P: new Float64Array((c.ns + 1) * c.np) }), curl = x => { const e = edges(); mf.setBoundary(x, null, null, e.T, e.P); return e; }, drift = edges();
        born.add({ was: wide(0), from: wide(way), to: wide(way) }, own, carried, drift.T, drift.P);
        add(curl(stream(sum(carried, own, -1))), -1, drift.T, drift.P);
        const whole = [sum(others[0], own), sum(others[1], carried)], middle = stream(sum(...whole).map(v => v / 2)), brings = e => mf.injected(middle, e.T, e.P).reduce((a, b) => a + b, 0);
        const parts = [brings(drift), brings(shearing(c, { omega: () => way / day, frame: 0 }, { speed: 0, cutoff: 75 }, Rsun).rate(sum(...others).map(v => v / 2))), brings(curl(stream(sum(whole[1], whole[0], -1))))];
        console.log(`  the star turned as one body with a region on it: the helicity put in is ${((parts[0] + parts[1] + parts[2]) / parts[0]).toExponential(0)} of what carrying the region alone puts in`);
        c.solve(br);
    }

    // the shear of the flows: its gradient part must change no B_r (the circulation around each photospheric cell, against that of
    // the whole electric field of the flows), and for an axisymmetric field it must be all of v_φ B_r (no B_r changes at all)
    const sun = { omega: lat => 1e-6 * (2.902 - 0.464 * Math.sin(lat) ** 2 - 0.328 * Math.sin(lat) ** 4), frame: 2 * Math.PI / (25.38 * day) };
    const shear = shearing(c, sun, { speed: 11, cutoff: 75 }, Rsun), { ns, np, ds, dp, dTheta, sCell, sinCell } = c, sinFace = mf.sinFace;
    const circulation = (T, P) => {
        let most = 0;
        for (let j = 0; j < ns; j++) for (let k = 0; k < np; k++)
            most = Math.max(most, Math.abs((T[j * np + k] - T[j * np + (k + 1) % np]) * dTheta[j] + (P[(j + 1) * np + k] * sinFace[j + 1] - P[j * np + k] * sinFace[j]) * dp) / (ds * dp));
        return most;
    };
    const whole = field => { // v × B_r r̂ on the photospheric edges, as shear.js takes it
        const T = new Float64Array(ns * np), P = new Float64Array((ns + 1) * np);
        for (let j = 0; j < ns; j++) for (let k = 0; k < np; k++) T[j * np + k] = (sun.omega(Math.asin(sCell[j])) - sun.frame) * day * sinCell[j] * (field[j * np + (k + np - 1) % np] + field[j * np + k]) / 2;
        for (let j = 1; j < ns; j++) for (let k = 0; k < np; k++) {
            const th = Math.acos(c.sFace[j]), lat = Math.PI / 2 - th, v = Math.abs(lat) < 75 * Math.PI / 180 ? -1100 * Math.sin(Math.PI * lat / (75 * Math.PI / 180)) : 0;
            P[j * np + k] = -v * day / Rsun * (field[(j - 1) * np + k] + field[j * np + k]) / 2;
        }
        return { T, P };
    };
    const part = shear.rate(br), all = whole(br), axial = Float64Array.from({ length: c.layer }, (_, q) => 5 * sCell[Math.floor(q / np)]), alone = shear.rate(axial);
    let off = 0, size = 0;
    const { T: aT } = whole(axial);
    for (let n = 0; n < aT.length; n++) { off = Math.max(off, Math.abs(alone.T[n] - aT[n])); size = Math.max(size, Math.abs(aT[n])); }
    console.log(`  the shear of the flows: its part along the inversion lines changes B_r by ${(circulation(part.T, part.P) / circulation(all.T, all.P)).toExponential(1)} of what the flows do; for the axisymmetric field it is v_φ B_r to ${(off / size).toExponential(1)}`);

    // helicity condensation: no change of B_r; counterclockwise vortices in the north (strong here, to twist the bipole within
    // days) must make dextral dips over it, as a counterclockwise turn of its footpoints does
    const twirl = condensing(c, { strength: 6e4 }, sun, Rsun).rate(br), m = friction(c, windy, Rsun);
    m.fromField(pot, chi);
    drivenBy(m, { T: twirl.T.map(v => 3 * v), P: twirl.P.map(v => 3 * v) }, 3, 1);
    const list = over(m);
    console.log(`  helicity condensation: changes B_r by ${(circulation(twirl.T, twirl.P) / circulation(all.T, all.P)).toExponential(1)} of what the flows do; counterclockwise for 3 days: ${list.filter(d => d.chirality > 0).length} dextral and ${list.filter(d => d.chirality < 0).length} sinistral dips over the bipole`);

    // the polar filter: a ripple of mode m = 20 put into A_φ on the rings next to the poles at every height must relax away (a
    // filter that froze the modes it slows would keep it)
    const polar = friction(c, windy, Rsun), m20 = k => Math.cos(20 * (k + 0.5) * c.dp);
    polar.fromField(pot, chi);
    for (let i = 1; i <= c.nr; i++) for (const j of [1, ns - 1]) for (let k = 0; k < np; k++) polar.Ap[i * (ns + 1) * np + j * np + k] += 0.01 * m20(k);
    const ripple = () => { // the m = 20 part of B_r in the two cell rows next to each pole, all heights, G
        polar.curlA();
        let sum = 0;
        for (let i = 0; i <= c.nr; i++) for (const j of [0, ns - 1]) { let a = 0; for (let k = 0; k < np; k++) a += polar.Br[i * c.layer + j * np + k] * m20(k); sum += Math.abs(2 * a / np); }
        return sum / (2 * (c.nr + 1));
    };
    const before = ripple(), hold = 0.8 * polar.dtMax;
    for (let n = 0; n < Math.round(2 / hold); n++) { polar.setBoundary(chi); polar.advance(hold); }
    console.log(`  the polar filter: a ripple of m = 20 on the rings next to the poles, ${before.toExponential(1)} G of B_r, is ${ripple().toExponential(1)} G after 2 days`);
}

// The rope finder of stage 3, on its default grid: half a torus of 160 Mm with two turns from foot to foot (a B_axial of
// 40 (1 − ρ²/a²)² G, a = 80 Mm) set into the arcade of two patches of ±60 G must be found, once, near its height, with the sign of
// its twist and most of it: T_w weighs only the current along the line, and the arcade takes a part of it off
{
    const settings = { relaxation: { surface: 3.2e15, power: 2 }, polar: 45, outflow: { speed: 100, width: 0.1 } }, c = corona({ grid: [32, 96, 256], source: 2.5 }), { nr, ns, np, dp } = c, L = ns * np, F = (ns + 1) * np;
    const br = Float64Array.from({ length: L }, (_, n) => { const lat = Math.asin(c.sCell[Math.floor(n / np)]), x = ((n % np + 0.5) * dp - Math.PI) * Math.cos(lat), patch = q => Math.exp(-((lat - q) ** 2 + (x / 2) ** 2) / (2 * 0.06 ** 2)); return 60 * (patch(0.16) - patch(-0.16)); });
    c.solve(br);
    const calm = c.volume(), chi = c.stream(new Float64Array(L)), mf = friction(c, settings, Rsun, { single: true }), axis = 160e8 / Rsun, a = axis / 2, turns = 2, steps = 400;
    // A of the torus from the fluxes along it and around it within the distance ρ from its axis, over 2π (inner) and per radian (outer)
    const inner = [0], outer = [0], at = (list, u) => { const x = Math.min(u, 1) * steps, n = Math.min(Math.floor(x), steps - 1); return list[n] + (list[n + 1] - list[n]) * (x - n); };
    for (let n = 1; n <= steps; n++) { const u = (n - 0.5) / steps, b = 40 * (1 - u * u) ** 2 * a / steps * u * a; inner.push(inner[n - 1] + b); outer.push(outer[n - 1] + 2 * turns / axis * b); }
    const torus = (r, th, phi, way) => { // A in the parts along x (up at the middle of the torus), y (east), z (north)
        const x = r * Math.sin(th) * Math.cos(phi - Math.PI) - 1, y = r * Math.sin(th) * Math.sin(phi - Math.PI), z = r * Math.cos(th), t = Math.hypot(x, y) || 1e-9, rho = Math.hypot(t - axis, z) || 1e-9, p = way * at(inner, rho / a) / rho ** 2, l = outer[steps] - at(outer, rho / a);
        return [-p * z * x / t - l * y / t, -p * z * y / t + l * x / t, p * (t - axis)];
    };
    for (const way of [1, -1]) {
        mf.fromField(calm, chi);
        for (let j = 0; j <= ns; j++) for (let k = 0; k < np; k++) for (let i = 0; i <= nr; i++) {
            const th = Math.acos(c.sFace[j]), put = (list, n, r, th, phi, part) => { const v = torus(r, th, phi, way), f = phi - Math.PI, s = Math.sin(th), q = Math.cos(th); list[n] += part === 'r' ? s * (v[0] * Math.cos(f) + v[1] * Math.sin(f)) + v[2] * q : part === 't' ? q * (v[0] * Math.cos(f) + v[1] * Math.sin(f)) - v[2] * s : v[1] * Math.cos(f) - v[0] * Math.sin(f); };
            if (i < nr) put(mf.Ar, i * F + j * np + k, c.rCell[i], th, k * dp, 'r');
            if (j < ns) put(mf.At, i * L + j * np + k, c.rFace[i], Math.acos(c.sCell[j]), k * dp, 't');
            put(mf.Ap, i * F + j * np + k, c.rFace[i], th, (k + 0.5) * dp, 'p');
        }
        mf.curlA();
        const ropes = ropeFinder(c, settings, Rsun).find(mf, calm).filter(rope => rope.flux); // far up, where hardly any field is left, its rounding makes more
        console.log(`${way > 0 ? 'The rope finder, a torus of 160 Mm with 2 turns in an arcade:' : '  its mirror image:'} ${ropes.length} found${ropes.map(r => `, at ${r.latitude.toFixed(1)}° and ${r.longitude.toFixed(1)}° (0 and 180), ${r.height.toFixed(0)} Mm high, ${r.most.toFixed(2)} turns on the most twisted line`).join('')}`);
    }
}

// The plasma along a field line (stage 4), on tubes standing on 10 Mm of chromosphere at 2·10⁴ K, of constant cross-section but where the
// one law heats them, where it goes as 1/B: a
// corona of 1 MK over its chromospheres in hydrostatic balance must stay at rest; a loop under uniform heating must settle near
// where the scaling laws of Rosner, Tucker & Vaiana (1978) put it, alike with TRAC on cells of 250 and 125 km and too thin
// without it; heated at its feet as by Luna, Karpen & DeVore (2012), a dipped line must condense and keep its thread in the dip; heated
// by the one law, cool gas put into a dip must gain from the corona, where the field is stronger at the feet, or lose to it, where it is
// weaker, as much as the solver of steady states has it for the two sides of the thread; the streams of gas thrown up a foot must bring what
// was measured of them, with its momentum;
// and two streams of cold gas meeting in one cell must build a slab between two isothermal shocks (with a slope in the velocity of
// that cell it swallowed them both)
{
    console.log('The plasma along a field line (stage 4):');
    const g0 = G * Msun / Rsun ** 2, depth = 1e9;
    const tube = (L, ds, height, heat) => { // height(x) of the corona above the feet, x along it from 0 to L
        const n = Math.round((L + 2 * depth) / ds), s = Float64Array.from({ length: n }, (_, i) => -depth + (i + 0.5) * ds);
        const h = x => x < 0 ? x : x > L ? L - x : height(x);
        return { ds, s, L, n, area: new Float64Array(n + 1).fill(1), gravity: Float64Array.from(s, x => -g0 / (1 + h(x) / Rsun) ** 2 * (h(x + ds / 2) - h(x - ds / 2)) / ds), heating: Float64Array.from(s, heat) };
    };
    const arch = L => x => L / Math.PI * Math.sin(Math.PI * x / L);
    const start = (geo, top, p0) => { // a hydrostatic state with the corona up to `top` K and the pressure p0 in the middle
        const T = Float64Array.from(geo.s, x => x < 0 || x > geo.L ? 2e4 : 2e4 + (top - 2e4) * Math.sin(Math.PI * x / geo.L) ** 0.3);
        return [hydrostatic(geo, T, p0, Math.floor(geo.n / 2)), T];
    };
    const run = (t, hours, each = () => {}) => { let time = 0; while (time < hours * 3600) { each(time); time += t.step(hours * 3600 - time); } t.primitives(); };

    const rest = tube(1e10, 2.5e7, arch(1e10), () => 0), [density, T] = start(rest, 1e6, 0.3), still = thread(rest, { conduction: 0, radiation: false });
    still.set(density, T);
    run(still, 1);
    const fastest = Math.max(...Array.from(still.velocity, Math.abs)), moved = Math.max(...Array.from(still.rho, (r, i) => Math.abs(r / (density[i] * mp) - 1)));
    console.log(`  a chromosphere under a 1 MK corona, 100 Mm, held for an hour: |v| ≤ ${fastest.toExponential(1)} cm/s, the density moved by ${moved.toExponential(1)}`);

    const loops = [[2.5e7, true], [1.25e7, true], [2.5e7, false]].map(([ds, trac]) => {
        const geo = tube(1e10, ds, arch(1e10), () => 1e-3), [n0, T0] = start(geo, 2.5e6, 1.2), t = thread(geo, { trac });
        t.set(n0, T0);
        run(t, 2);
        const top = Math.floor(geo.n / 2);
        return { ds, trac, T: Math.max(...t.T), n: t.rho[top] / mp, p: t.pressure[top] };
    });
    const rtv = { p: (1e-3 * 5e9 ** (5 / 6) / 9.8e4) ** (6 / 7) };
    console.log(`  a loop of 100 Mm under 10⁻³ erg cm⁻³ s⁻¹ after 2 hours: ${loops.map(l => `${l.trac ? 'TRAC' : 'no TRAC'} on ${l.ds / 1e5} km: ${(l.T / 1e6).toFixed(2)} MK, n ${(l.n / 1e9).toFixed(3)}·10⁹ cm⁻³`).join('; ')}; ` +
        `the scaling laws: p ${rtv.p.toFixed(2)} against ${loops[0].p.toFixed(2)} dyn/cm², ${(1400 * (loops[0].p * 5e9) ** (1 / 3) / 1e6).toFixed(2)} MK at that pressure`);

    const L = 2.5e10, legs = 4e9, top = 3e9, sag = 5e8;
    const dipped = x => x < legs ? top * Math.sin(Math.PI / 2 * x / legs) : x > L - legs ? top * Math.sin(Math.PI / 2 * (L - x) / legs) : top - sag * (1 + Math.cos(Math.PI * (x - L / 2) / (L / 2 - legs))) / 2;
    const target = x => { const y = Math.min(Math.max(x, 0), L); return 1.5e-5 + 1e-2 * Math.exp(-y / 1e9) + 7.5e-3 * Math.exp(-(L - y) / 1e9); };
    const geo = tube(L, 2.5e7, dipped, () => 1.5e-5), [n0, T0] = start(geo, 1e6, 0.05), t = thread(geo);
    t.set(n0, T0);
    let first = null;
    run(t, 5, time => {
        for (let i = 0; i < geo.n; i++) geo.heating[i] = 1.5e-5 + Math.min(time / 1000, 1) * (target(geo.s[i]) - 1.5e-5);
        if (first === null && t.T.some((v, i) => v < 3.5e4 && geo.s[i] > 1e9 && geo.s[i] < L - 1e9)) first = time / 3600;
    });
    const cool = Array.from(t.T, (v, i) => v < 3.5e4 && geo.s[i] > 1e9 && geo.s[i] < L - 1e9 ? i : -1).filter(i => i >= 0);
    const middle = cool.length ? (geo.s[cool[0]] + geo.s[cool.at(-1)]) / 2 : NaN, mass = cool.reduce((m, i) => m + t.rho[i] * geo.ds, 0);
    console.log(`  a line of 250 Mm with a dip of 5 Mm, heated at its feet: the first condensation after ${first?.toFixed(2)} h; after 5 h a thread of ` +
        `${(cool.length * geo.ds / 1e8).toFixed(1)} Mm and ${(mass * 1e4).toFixed(2)}·10⁻⁴ g/cm², its middle ${((middle - L / 2) / 1e8).toFixed(1)} Mm from the bottom of the dip`);

    const { law } = setup('config.json', 'prominence'), far = 3e10, sagging = x => { const y = Math.sin(Math.PI * Math.min(Math.max(x / far, 0), 1)); return 2.2e9 * (1 - (1 - y) ** 3) - 8e8 * Math.exp(-(((x - far / 2) / 5e9) ** 2)) * y; };
    const kept = [[25, 25, 6, 5e-5], [3, 3, 6, 5e-5], [100, 5, 4, 3e-5]].map(([first, last, dip, column]) => {
        const B = x => dip + (first - dip) * Math.exp(-Math.max(x, 0) / 2e9) + (last - dip) * Math.exp(-Math.max(far - x, 0) / 2e9), inside = x => Math.min(Math.max(x, 0), far);
        const made = tube(far, 5e7, sagging, () => 0), { s, n, ds } = made, points = [...Array(601).keys()].map(i => i / 600 * far), line = spread(points, [points.map(B), points.map(sagging)]);
        const state = steadyLine({ s: line.s, B: line.arrays[0], z: line.arrays[1], H: law.along(line.s, line.arrays[0]) }), read = (a, x) => { let q = 0; while (q < line.s.length - 2 && line.s[q + 1] < x) q++; return a[q] + (a[q + 1] - a[q]) * (x - line.s[q]) / (line.s[q + 1] - line.s[q]); };
        const own = { ...made, height: Float64Array.from(s, x => x < 0 ? x : x > far ? far - x : sagging(x)), field: Float64Array.from(s, x => B(inside(x))), area: Float64Array.from({ length: n + 1 }, (_, i) => B(0) / B(inside(i * ds - depth))), heating: Float64Array.from(s, x => law.rate(B(inside(x)), inside(x), B(0), far - inside(x), B(far))), start: { pressure: read(state.p, far / 2) } };
        const T0 = Float64Array.from(s, x => x < 0 || x > far ? 2e4 : read(state.T, x)), t = thread(own), { at } = lowest(own), told = exchange(own, at, column, 2e4), seen = [];
        t.set(hydrostatic(own, T0, own.start.pressure, n >> 1), T0);
        lift(t, ds, at, column, 2e4);
        for (let hour = 3; hour <= 6; hour += 0.5) { // the gas under 0.3 MK away from the feet, on a unit of area at the dip, and its middle
            while (t.time < hour * 3600) t.step(hour * 3600 - t.time);
            t.primitives();
            let sum = 0, middle = 0;
            for (let i = 0; i < n; i++) if (s[i] > 3e9 && s[i] < far - 3e9 && t.T[i] < 3e5) { const m = t.rho[i] * own.field[at] / own.field[i] * ds; sum += m; middle += m * s[i]; }
            seen.push([hour, sum, middle / sum]);
        }
        const half = seen.length / 2 - 0.5, rate = seen.reduce((sum, [, m], q) => sum + (q - half) * m, 0) / seen.reduce((sum, _, q) => sum + (q - half) ** 2, 0) * 48;
        return `between feet of ${first} and ${last} G, ${dip} in the dip, ${(rate * 1e5).toFixed(2)} by the hydrodynamics and ${(told.gain * 86400 * 1e5).toFixed(2)} by the solver, at ${((seen.reduce((sum, v) => sum + v[2], 0) / seen.length - far / 2) / 1e8).toFixed(1)} and ${((s[told.rests] - far / 2) / 1e8).toFixed(1)} Mm from the middle`;
    });
    const fed = tube(1e10, 2.5e7, arch(1e10), () => 0), up = thread(fed), into = [...fed.s.keys()].filter(i => fed.s[i] >= 0 && fed.s[i] < 1e8), found = streams('data/filaments/sun2023.json', 6900, random(1)), [one] = found.events, measured = JSON.parse(readFileSync('data/filaments/sun2023.json'));
    up.set(new Float64Array(fed.n).fill(1e9), new Float64Array(fed.n).fill(1e6));
    const had = [up.rho, up.mom].map(a => a.reduce((sum, v) => sum + v * fed.ds, 0)), brought = pour(up, { density: found.density, events: [one] }, one.time - 5, one.time + 1e4, { into, way: 1, area: 1, T: 2e4 }), [more, push] = [up.rho, up.mom].map((a, q) => a.reduce((sum, v) => sum + v * fed.ds, 0) - had[q]), mean = found.events.reduce((sum, e) => sum + e.speed * e.lasts, 0) / found.events.length / (measured.injections.reduce((sum, [, v, lasts]) => sum + 1e5 * v * lasts, 0) / measured.injections.length);
    console.log(`  a thread of (3–5)·10⁻⁵ g/cm² in the dip of a line of 300 Mm under the one law gains in a day, 10⁻⁵ g/cm²: ${kept.join('; ')}; a stream up a foot brings ${(more / (one.lasts * one.speed * found.density)).toFixed(6)} of its mass and ${(push / brought / one.speed).toFixed(6)} of its momentum; 100 times as long as was looked, ${(found.events.length / measured.injections.length / 100).toFixed(3)} times as many come, each with ${mean.toFixed(3)} of the mean way`);

    const cells = 801, none = new Float64Array(cells), meet = 1e7, c2 = 2 * k * 1e4 / mp, front = (Math.sqrt(meet * meet + 4 * c2) - meet) / 2, times = 1 + meet / front; // the isothermal shocks' speed and compression
    const box = thread({ ds: 5e5, area: new Float64Array(cells + 1).fill(1), gravity: none, heating: none }, { chromosphere: 1e4, trac: false, conduction: 0 });
    box.set(new Float64Array(cells).fill(1e11), new Float64Array(cells).fill(1e4), Float64Array.from({ length: cells }, (_, i) => -meet * Math.sign(i - 400)));
    while (box.time < 16) box.step(16 - box.time);
    const slab = Array.from(box.rho, r => r / mp).filter(n => n > 1e11 * times / 2);
    console.log(`  two streams of 10⁴ K and 10¹¹ cm⁻³ meeting at 100 km/s in one cell of 5 km: after 16 s ${slab.length} cells between the shocks, ${(slab.reduce((a, n) => a + n, 0) / slab.length / 1e12).toFixed(2)}·10¹² cm⁻³ on average, ` +
        `${(Math.max(...slab) / 1e12).toFixed(2)} at most; isothermal shocks give ${(2 * front * 16 / 5e5).toFixed(1)} cells of ${(times / 10).toFixed(2)}·10¹²`);
}

// The one law of heating (heating.js) and what hangs on it. All that comes up the feet of a closed line must stay in it, whatever its
// field does on the way, and along an open one what is left of it at a height; so it must on lines that come down at a slant and are made
// `upright`; the steady state of a line (steady.js) must be the one that the hydrodynamics of stage 4 settles to within hours: an even
// loop, an arch that widens twice to its top, heated by the law, one between feet of 50 and 20 G, along which the plasma flows, and one
// whose feet lean; and where it finds none, in a longer arch that widens three times and leaves its heat within 20 Mm of its feet, the
// plasma must not come to rest but go round by evaporation and condensation; on the loops of active regions measured by Xie
// et al. (2017) it is to be compared with what they are; the ways to the feet through a box (feet.js) must have the lengths of the
// lines of a potential arcade, in a plane and across a 3D box of unequal cells; what the law (atmosphere.js) leaves in all the cells
// of an arcade must be what comes up through its base; the corona that it gives a sheared arcade must be alike on both sides of it and
// stay where it is put, and that of the eruption, on coarse cells, whole and alike turned by half a turn about the vertical
{
    console.log('The one law of heating:');
    const { heating: numbers } = JSON.parse(readFileSync('config.json')), law = heating(numbers), low = heating({ perFlux: 8e4, network: 3, within: 20, open: 490 }), Mm = 1e8, g0 = G * Msun / Rsun ** 2;
    const arch = (L, B, top = L / Math.PI) => spread(Array.from({ length: 2001 }, (_, i) => i / 2000 * L * Mm), [B, x => top * Mm * Math.sin(Math.PI * x)].map(f => Array.from({ length: 2001 }, (_, i) => f(i / 2000))), 400);
    const kept = ({ s, arrays: [B] }) => { const H = law.along(s, B), L = s.at(-1); let sum = 0; for (let i = 1; i < s.length; i++) sum += (s[i] - s[i - 1]) / 2 * (H[i] / B[i] + H[i - 1] / B[i - 1]); return sum / (law.power(B[0]) + law.power(B.at(-1))) - 1; };
    const widening = by => x => 50 / (1 + (by - 1) * Math.sin(Math.PI * x)), leaning = x => 50 - 30 * x;
    // lines that come down at a slant, |B_r| at their feet these shares of |B|, made upright: their feet, and what is left in them
    const leant = (L, B, shares) => { const { s, arrays: [, z] } = arch(L, () => B), stands = upright(L * Mm, [B, B], shares.map(v => v * B)); return { s, arrays: [s.map(x => stands(x, B)), z] }; };
    const lifted = [[20, 4, [0.3, 0.02]], [60, 4, [0.25, 0.25]], [300, 10, [0.005, 1]]].map(([L, B, shares]) => { const line = leant(L, B, shares), [first, last] = [line.arrays[0][0], line.arrays[0].at(-1)]; return [Math.max(Math.abs(first / B / shares[0] - 1), Math.abs(last / B / shares[1] - 1)), Math.abs(kept(line))]; });
    let open = 0;
    for (let q = 0; q < 1000; q++) open += law.rate(5, (q + 0.5) * Mm, 5, Infinity, 0) * Mm / (5 * law.power(5));
    console.log(`  the heat left along a line over what came up its feet, less 1: ${[kept(arch(60, () => 100)), kept(arch(150, widening(5))), kept(arch(700, leaning))].map(v => v.toExponential(1)).join(', ')}; an open line keeps ${open.toFixed(4)} of it in 1000 Mm, by its scale ${(1 - Math.exp(-1000 / 490)).toFixed(4)}; lines that come down at a slant have |B_r| at their feet within ${Math.max(...lifted.map(v => v[0])).toExponential(1)} and keep all but ${Math.max(...lifted.map(v => v[1])).toExponential(1)} of what comes up there`);

    const settled = (line, H, hours) => { // the same line by thread.js, on cells of 250 km, from its steady state with a fifth of the gas taken out
        const { s, arrays: [B, z] } = line, L = s.at(-1), depth = 5e8, state = steadyLine({ s, B, z, H }), read = (a, x) => { let lo = 0, hi = s.length - 1; while (hi - lo > 1) { const mid = (lo + hi) >> 1; if (s[mid] > x) hi = mid; else lo = mid; } return a[lo] + (a[hi] - a[lo]) * (x - s[lo]) / (s[hi] - s[lo]); };
        const n = Math.round((L + 2 * depth) / 2.5e7), ds = (L + 2 * depth) / n, at = Float64Array.from({ length: n }, (_, i) => (i + 0.5) * ds - depth), inside = x => Math.min(Math.max(x, 0), L), height = x => x < 0 ? x : x > L ? L - x : read(z, x);
        const geo = { ds, area: Float64Array.from({ length: n + 1 }, (_, i) => B[0] / read(B, inside(i * ds - depth))), gravity: at.map(x => -g0 / (1 + height(x) / Rsun) ** 2 * (height(x + ds / 2) - height(x - ds / 2)) / ds), heating: at.map(x => read(H, inside(x))) };
        const T = at.map(x => x < 0 || x > L ? 2e4 : read(state.T, x)), middle = n >> 1, t = thread(geo);
        t.set(hydrostatic(geo, T, 0.8 * read(state.p, L / 2), middle), T);
        let coldest = Infinity, hottest = 0; // in the middle, in the second half of the time
        while (t.time < hours * 3600) { t.step(hours * 3600 - t.time); if (t.time > hours * 1800) { coldest = Math.min(coldest, t.T[middle]); hottest = Math.max(hottest, t.T[middle]); } }
        t.primitives();
        if (!state.steady) return `none, and the middle goes between ${(coldest / 1e6).toFixed(2)} and ${(hottest / 1e6).toFixed(2)} MK`;
        const top = t.T.reduce((b, v, i) => v > t.T[b] ? i : b, 0), mid = s.length >> 1;
        return `${(Math.max(...state.T) / 1e6).toFixed(2)} MK and ${(state.n[mid] / 1e8).toFixed(2)}·10⁸ cm⁻³ in the middle against ${(t.T[top] / 1e6).toFixed(2)} and ${(t.rho[middle] / mp / 1e8).toFixed(2)}` + (state.mach > 1e-3 ? `, the flow there ${(state.flow * B[mid] / (state.n[mid] * mp) / 1e5).toFixed(1)} km/s against ${(t.velocity[middle] / 1e5).toFixed(1)}` : '');
    };
    const even = arch(100, () => 100), wide = arch(60, widening(2)), wider = arch(100, widening(3)), slanted = arch(150, leaning), lawful = line => law.along(line.s, line.arrays[0]);
    console.log(`  the steady state of a line against its hydrodynamics: 100 Mm under 10⁻³ erg cm⁻³ s⁻¹ ${settled(even, even.s.map(() => 1e-3), 2)}; by the law 60 Mm widening twice ${settled(wide, lawful(wide), 4)}; 150 Mm between 50 and 20 G ${settled(slanted, lawful(slanted), 4)}; 60 Mm of 4 G with |B_r| a quarter of it at both feet ${settled(...(line => [line, lawful(line)])(leant(60, 4, [0.25, 0.25])), 4)}; 100 Mm widening three times, 8·10⁴ erg/s a maxwell left within 20 Mm, ${settled(wider, low.along(wider.s, wider.arrays[0]), 8)}`);

    // the field falls from their feet e-fold in 7% of their length, as the figures there have it (4–9%)
    const middle = values => { const v = [...values].sort((a, b) => a - b); return [0.16, 0.5, 0.84].map(q => v[Math.round(q * (v.length - 1))].toFixed(2)).join('/'); }, observed = JSON.parse(readFileSync('data/loops/xie2017.json')).loops;
    const against = [0.5, 1, 2].map(times => {
        const other = heating({ ...numbers, perFlux: numbers.perFlux * times }), states = observed.map(([, L, h, east, top, west]) => {
            const { s } = spread([0, L * Mm], []), fall = 0.07 * L * Mm, B = s.map(x => top + (east - top) * Math.exp(-x / fall) + (west - top) * Math.exp(-(L * Mm - x) / fall)), line = { s, B, z: s.map(x => h * Mm * Math.sin(Math.PI * x / L / Mm)), H: other.along(s, B) }, state = steadyLine(line, { swell: Infinity, sag: 1 });
            return [state.T[s.length >> 1] / 1e6, state.n[s.length >> 1], state.steady, steadyLine(line).steady];
        });
        return `${times}c: T ${middle(states.map(([T], q) => T / observed[q][6]))}, n ${middle(states.map(([, n], q) => n / 10 ** observed[q][7]))} of the measured (16/50/84%), ${states.filter(v => v[2]).length} in balance, ${states.filter(v => v[3]).length} of them to last`;
    });
    console.log(`  the law on ${observed.length} warm loops of active regions against their measured tops; with a constant of ${against.join('; ')}`);

    // a potential arcade B = B₀ (cos kx, 0, −sin kx) e^{−kz}: a line keeps cos(kx) e^{−kz} = C, so that from its foot at z₀ on one side of the
    // middle to that on the other it is ∫ dx / cos kx = (2/k) artanh(sin kX) long, cos kX = C e^{kz₀}
    const wave = Math.PI, base = 0.05, longest = (x, z) => { const X = Math.acos(Math.min(1, Math.cos(wave * x) * Math.exp(-wave * (z - base)))); return 2 / wave * Math.atanh(Math.sin(X)); };
    const plane = mhd({ cells: [64, 48], extent: [1, 0.75], eos: ideal(), boundary: ['outflow', 'outflow', 'periodic'] }), rows = axis({ high: 0.75, zones: [{ to: 0.1, cell: 0.015 }] }), box = mhd({ cells: [32, 12, rows.length], widths: [undefined, undefined, rows], extent: [1, 0.4, 0.75], eos: ideal(), boundary: ['outflow', 'outflow', 'outflow'] });
    plane.set(() => ({ rho: 1, p: 1 }), (x, y) => [0, 0, Math.cos(wave * (x - 0.5)) * Math.exp(-wave * y) / wave]);
    box.set(() => ({ rho: 1, p: 1 }), (x, y, z) => [0, -Math.cos(wave * (x - 0.5)) * Math.exp(-wave * z) / wave, 0]);
    const lengths = [[plane, 1], [box, 2]].map(([m, up]) => {
        const [along, against] = walker(m, { up, base }).feet();
        let worst = 0, count = 0, lost = 0;
        for (let q = 0; q < m.n[2]; q++) for (let j = 0; j < m.n[1]; j++) for (let i = 0; i < m.n[0]; i++) {
            const at = [m.g[0] + i, m.g[1] + j, m.g[2] + q], c = m.at(...at), x = m.middle[0][at[0]] - 0.5, z = m.middle[up][at[up]], exact = longest(x, z), X = Math.acos(Math.min(1, Math.cos(wave * x) * Math.exp(-wave * (z - base)))) / wave;
            if (z <= base || X > 0.45) continue;
            count++;
            if (along.way[c] + against.way[c] < Infinity) worst = Math.max(worst, Math.abs((along.way[c] + against.way[c]) / exact - 1)); else lost++;
        }
        return `${m.n.filter(v => v > 1).join('×')}: within ${(100 * worst).toFixed(2)}% on ${count} cells, ${lost} lost`;
    });
    console.log(`  the lengths of the lines of an arcade by the ways to their feet from every cell, ${lengths.join('; ')}`);

    const { atmosphere } = await import('./atmosphere.js'), eu = units({ length: 1e9, density: 1e9 * mp, temperature: 1e6 }), kx = Math.PI / 10, foot = 0.25, whole = mhd({ cells: [48, 72], extent: [10, 15], eos: ideal({ T0: eu.temperature }), boundary: ['linetied', 'linetied', 'periodic'] });
    whole.set(() => ({ rho: 1, p: 1 }), (x, y) => [0, 0, 50 / eu.field / kx * Math.sin(kx * x) * Math.exp(-kx * y)]);
    const { heating: map } = atmosphere(whole, eu, law, { up: 1, base: foot * eu.length, chromosphere: 1e4, conduction: 1e-6 });
    let left = 0, came = 0;
    for (let j = 0; j < 72; j++) for (let i = 0; i < 48; i++) left += Math.min(1, Math.max(0, ((j + 1) * 15 / 72 - foot) * 72 / 15)) * map[whole.at(whole.g[0] + i, whole.g[1] + j, 0)] * (10 / 48) * (15 / 72) * eu.length ** 2;
    for (let i = 0; i < 1000; i++) came += law.power(50 * Math.exp(-kx * foot)) * 50 * Math.exp(-kx * foot) * Math.abs(Math.cos(kx * (i + 0.5) / 100)) / 100 * eu.length;
    console.log(`  the heat left in the cells of an arcade of 50 G, 100 Mm wide, over what comes up through its base: ${(left / came).toFixed(4)}`);

    const { prominence2d } = await import('./prominence2d.js'), { cfg } = setup('config.json', 'prominence2d', true), { m, u, corona: made } = prominence2d({ ...cfg, heating: null, relax: 0, cells: [72, 48] }, { law });
    let uneven = 0;
    for (let j = 0; j < 48; j++) for (let i = 0; i < 36; i++) { const [a, b] = [i, 71 - i].map(q => m.rho[m.at(m.g[0] + q, m.g[1] + j, 0)]); uneven = Math.max(uneven, Math.abs(a / b - 1)); }
    const over = () => { const c = m.at(m.g[0] + 36, m.g[1] + 24, 0); return [m.eos.temperature(m.rho[c], m.pr[c]) / 1e6, m.rho[c] * u.n0]; }, before = over();
    while (m.time < 600 / u.time - 1e-12) m.step(600 / u.time - m.time);
    let fastest = 0;
    for (let j = 6; j < 48; j++) for (let i = 0; i < 72; i++) { const c = m.at(m.g[0] + i, m.g[1] + j, 0); fastest = Math.max(fastest, Math.hypot(...m.vel.map(v => v[c])) * u.velocity / 1e5); }
    const after = over();
    console.log(`  the arcade of Xia et al. (2012) in the corona of the law, on 72×48 cells, ${made.lines} lines, its two sides alike within ${uneven.toExponential(1)}: 20 Mm over the neutral line ${before[0].toFixed(3)} MK and ${(before[1] / 1e8).toFixed(2)}·10⁸ cm⁻³, after 10 minutes ${after[0].toFixed(3)} and ${(after[1] / 1e8).toFixed(2)}; the corona moves by ${fastest.toFixed(1)} km/s at most`);

    const { eruption } = await import('./eruption.js'), { cfg: ecfg } = setup('config.json', 'eruption'), e = eruption({ ...ecfg, cells: { ...ecfg.cells, rope: 12, low: 2, growth: 0.3 } }, { law }), [nx, ny, nz] = e.m.n, unlike = [];
    let broken = 0;
    for (let k = 0; k < nz; k++) for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
        const [c, o] = [[i, j], [nx - 1 - i, ny - 1 - j]].map(([a, b]) => e.m.at(e.m.g[0] + a, e.m.g[1] + b, e.m.g[2] + k)), heated = e.m.radiation.heating.map[c];
        if (!(e.m.pr[c] > 0 && e.m.rho[c] > 0 && heated > 0)) broken++;
        unlike.push(Math.abs(e.m.pr[c] / e.m.pr[o] - 1));
    }
    unlike.sort((a, b) => a - b);
    console.log(`  the eruption's corona by the law on ${nx}×${ny}×${nz} cells, ${e.corona.lines} lines: ${broken} cells without heat or gas; turned by half a turn its pressure is alike within ${unlike[Math.floor(0.9 * unlike.length)].toExponential(1)} in nine tenths of them, ${unlike[Math.floor(0.99 * unlike.length)].toExponential(1)} in all but a hundredth`);
}

// The MHD core (stage 5) on the standard tests: the shock tube of Brio & Wu (1988); circularly polarized Alfvén waves across the
// grid at 30° and along (1, 1, 1) in 3D, which must come back after a period with an error falling as h²; the field loop of
// Gardiner & Stone (2005) carried twice across the box; the Orszag–Tang vortex, conserving mass, momentum and energy and keeping
// its point symmetry; ∇·B at round-off throughout; and an equation of state whose internal energy carries a constant per unit
// mass, which must change nothing, so that the core reaches the gas only through its equation of state
{
    console.log('The MHD core (stage 5):');
    const until = (m, t) => { while (m.time < t - 1e-12) m.step(t - m.time); return m; };
    const tube = eos => { const m = mhd({ cells: [400], extent: [1], eos, boundary: ['outflow'] }); m.set(x => x < 0.5 ? { rho: 1, p: 1, bx: 0.75, by: 1 } : { rho: 0.125, p: 0.1, bx: 0.75, by: -1 }); return until(m, 0.1); };
    const bw = tube(ideal({ gamma: 2 })), plateau = x => bw.value(bw.rho, Math.floor(400 * x));
    const shifted = ideal({ gamma: 2 }), offset = { ...shifted, pressure: (r, e) => shifted.pressure(r, e - 7.3 * r), energy: (r, p) => shifted.energy(r, p) + 7.3 * r };
    const bo = tube(offset);
    let moved = 0;
    for (let i = 0; i < 400; i++) moved = Math.max(moved, Math.abs(bw.value(bw.rho, i) - bo.value(bo.rho, i)), Math.abs(bw.value(bw.pr, i) - bo.value(bo.pr, i)));
    console.log(`  Brio–Wu, 400 cells, t = 0.1: ρ ${[0.45, 0.55, 0.6, 0.7].map(x => plateau(x).toFixed(3)).join(', ')} at x = 0.45, 0.55, 0.6, 0.7 (on 1600 cells 0.676, 0.690, 0.235, 0.117); ` +
        `with the energy shifted by 7.3 per unit mass ρ and p move by ${moved.toExponential(1)}`);
    const alpha = Math.PI / 6, ca = Math.cos(alpha), sa = Math.sin(alpha), k = 2 * Math.PI, amp = 0.1, waves = [];
    for (const ny of [8, 16, 32]) {
        const m = mhd({ cells: [2 * ny, ny], extent: [1 / ca, 1 / sa] }), par = (x, y) => x * ca + y * sa;
        m.set((x, y) => { const bp = amp * Math.sin(k * par(x, y)), b3 = amp * Math.cos(k * par(x, y)); return { rho: 1, p: 0.1, vx: -bp * sa, vy: bp * ca, vz: b3, bx: ca - bp * sa, by: sa + bp * ca, bz: b3 }; },
            (x, y) => [0, 0, y * ca - x * sa + amp / k * Math.cos(k * par(x, y))]);
        const before = Float64Array.from(m.cb[2]);
        until(m, 1);
        let err = 0;
        for (let j = 0; j < ny; j++) for (let i = 0; i < 2 * ny; i++) { const c = m.at(i + m.g[0], j + m.g[1], 0); err += Math.abs(m.cb[2][c] - before[c]) / (2 * ny * ny); }
        waves.push([err, m.divergence()]);
    }
    const kh = [1, 1, 1].map(v => v / Math.sqrt(3)), e1 = [1, -1, 0].map(v => v / Math.sqrt(2)), e2 = [1, 1, -2].map(v => v / Math.sqrt(6)), K = Math.PI * Math.sqrt(3), cubes = [];
    for (const N of [12, 24]) {
        const m = mhd({ cells: [N, N, N], extent: [2, 2, 2] }), phase = (x, y, z) => Math.PI * (x + y + z);
        m.set((x, y, z) => { const f = phase(x, y, z), w = [0, 1, 2].map(q => amp * (Math.sin(f) * e1[q] + Math.cos(f) * e2[q])); return { rho: 1, p: 0.1, vx: w[0], vy: w[1], vz: w[2], bx: kh[0] + w[0], by: kh[1] + w[1], bz: kh[2] + w[2] }; },
            (x, y, z) => { const f = phase(x, y, z), r = [x, y, z], cross = [kh[1] * r[2] - kh[2] * r[1], kh[2] * r[0] - kh[0] * r[2], kh[0] * r[1] - kh[1] * r[0]]; return [0, 1, 2].map(q => 0.5 * cross[q] + amp / K * (Math.sin(f) * e1[q] + Math.cos(f) * e2[q])); });
        const before = [0, 1, 2].map(q => Float64Array.from(m.cb[q]));
        until(m, 2 / Math.sqrt(3));
        let err = 0;
        for (let z = 0; z < N; z++) for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) { const c = m.at(i + m.g[0], j + m.g[1], z + m.g[2]); for (let q = 0; q < 3; q++) err += Math.abs(m.cb[q][c] - before[q][c]) / N ** 3; }
        cubes.push([err, m.divergence()]);
    }
    console.log(`  Alfvén waves after a period: at 30° on 16×8, 32×16, 64×32 the L1 error of B_z ${waves.map(w => w[0].toExponential(2)).join(', ')} (orders ${waves.slice(1).map((w, q) => Math.log2(waves[q][0] / w[0]).toFixed(2)).join(', ')}); ` +
        `along (1, 1, 1) on 12³ and 24³ ${cubes.map(w => w[0].toExponential(2)).join(', ')} (order ${Math.log2(cubes[0][0] / cubes[1][0]).toFixed(2)}); ∇·B ≤ ${Math.max(...waves.map(w => w[1]), ...cubes.map(w => w[1])).toExponential(1)}`);
    const loop = mhd({ cells: [64, 32], extent: [2, 1] });
    loop.set(() => ({ rho: 1, p: 1, vx: 2, vy: 1 }), (x, y) => { const r = Math.hypot(x - 1, y - 0.5); return [0, 0, r < 0.3 ? 1e-3 * (0.3 - r) : 0]; });
    const magnetic = () => loop.total(c => 0.5 * (loop.cb[0][c] ** 2 + loop.cb[1][c] ** 2)), m0 = magnetic();
    until(loop, 2);
    const N = 64, ot = mhd({ cells: [N, N], extent: [1, 1] }), B0 = 1 / Math.sqrt(4 * Math.PI), tp = 2 * Math.PI;
    ot.set((x, y) => ({ rho: 25 / (36 * Math.PI), p: 5 / (12 * Math.PI), vx: -Math.sin(tp * y), vy: Math.sin(tp * x) }), (x, y) => [0, 0, B0 * (Math.cos(tp * y) / tp + Math.cos(2 * tp * x) / (2 * tp))]);
    const sums = () => [ot.total(c => ot.rho[c]), ot.total(c => ot.mom[0][c]), ot.total(c => ot.mom[1][c]), ot.total(c => ot.en[c])], s0 = sums();
    until(ot, 0.5);
    const s1 = sums();
    let asym = 0;
    for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) asym = Math.max(asym, Math.abs(ot.value(ot.rho, i, j) - ot.value(ot.rho, N - 1 - i, N - 1 - j)));
    console.log(`  the field loop on 64×32 after t = 2: ${(100 * magnetic() / m0).toFixed(1)}% of its magnetic energy, ∇·B ${loop.divergence().toExponential(1)}; Orszag–Tang on 64² at t = 0.5: ` +
        `mass ${(s1[0] / s0[0] - 1).toExponential(1)}, momentum ${Math.max(Math.abs(s1[1] - s0[1]), Math.abs(s1[2] - s0[2])).toExponential(1)}, energy ${(s1[3] / s0[3] - 1).toExponential(1)}, point symmetry of ρ to ${asym.toExponential(1)}, ∇·B ${ot.divergence().toExponential(1)}`);
}

// gravity (stage 5): an isothermal atmosphere of 8 scale heights under a horizontal field, β 0.003 at its top, set in the discrete
// hydrostatic balance between closed walls, must stay at rest
{
    const nx = 16, ny = 64, gy = -1, hy = 8 / ny, k = gy * hy / 2, rows = [1];
    for (let j = 1; j < ny; j++) rows.push(rows[j - 1] * (1 + k) / (1 - k));
    const m = mhd({ cells: [nx, ny], extent: [2, 8], boundary: ['periodic', 'hydrostatic', 'periodic'], gravity: [0, gy, 0] }), row = y => rows[Math.min(ny - 1, Math.floor(y / hy))];
    m.set((x, y) => ({ rho: row(y), p: row(y), bx: 0.5 }));
    while (m.time < 5 - 1e-12) m.step(5 - m.time);
    let fastest = 0, moved = 0;
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) { fastest = Math.max(fastest, Math.hypot(m.value(m.vel[0], i, j), m.value(m.vel[1], i, j))); moved = Math.max(moved, Math.abs(m.value(m.rho, i, j) / rows[j] - 1)); }
    console.log(`  an atmosphere of 8 scale heights under a horizontal field in hydrostatic balance after 5 sound times: |v| ≤ ${fastest.toExponential(1)}, the density moved by ${moved.toExponential(1)}`);
}

// radiation (stage 5): a uniform gas of 10⁹ cm⁻³ cooling from 3 MK must follow the exact law of its piece of Λ = χT^(−3/2),
// T^(5/2) = T₀^(5/2) − (5/2) n χ t / 3k; one heated by exactly its losses at 2 MK must stay there
{
    const u = units(), eos = ideal({ T0: u.temperature }), n = 1e9, chi = 3.53e-13, exact = t => (3e6 ** 2.5 - 2.5 * n * chi * t / (3 * k)) ** (1 / 2.5), result = [];
    for (const [start, rate] of [[3e6, 0], [2e6, n * n * chi * 2e6 ** -1.5]]) {
        const m = mhd({ cells: [8, 8], extent: [1, 1], eos, radiation: { units: u, heating: { rate } } }), until = (rate ? 3000 : 600) / u.time;
        m.set(() => ({ rho: 1, p: start / u.temperature }));
        while (m.time < until - 1e-12) m.step(until - m.time);
        result.push(eos.temperature(m.value(m.rho, 3, 3), m.value(m.pr, 3, 3)));
    }
    console.log(`  radiation: from 3 MK after 600 s ${(result[0] / 1e6).toFixed(5)} MK, exactly ${(exact(600) / 1e6).toFixed(5)}; heated by its losses at 2 MK, after 3000 s ${(result[1] / 1e6).toFixed(5)} MK`);
}

// conduction (stage 5): a small sine of T along a field at 45° must decay as e^(−D k² t), D = κ₀T^(5/2)/c_v, and one across the
// field must not decay; the full steps, hydrodynamics too (the sound has no time to matter)
{
    const u = units(), eos = ideal({ T0: u.temperature }), out = [];
    for (const N of [32, 64]) for (const across of [false, true]) {
        const m = mhd({ cells: [N, N], extent: [1, 1], eos, conduction: { units: u, stages: 9, saturation: false } });
        const mode = (x, y) => Math.sin(2 * Math.PI * (across ? x - y : x + y));
        m.set((x, y) => ({ rho: 1, p: 1 + 1e-3 * mode(x, y) }), (x, y) => [0, 0, (y - x) / Math.SQRT2]);
        const rate = m.heat.kappa / 1.5 * 8 * Math.PI ** 2, until = 0.7 / rate;
        while (m.time < until - 1e-15) m.step(until - m.time);
        let a = 0;
        for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) a += 2 * (m.value(m.pr, i, j) - 1) * mode((i + 0.5) / N, (j + 0.5) / N) / (N * N * 1e-3);
        out.push(across ? a : a / Math.exp(-0.7));
    }
    console.log(`  conduction along a field at 45°: a mode along it decays as it should to ${((out[0] - 1) * 100).toFixed(2)}% on 32², ${((out[2] - 1) * 100).toFixed(2)}% on 64²; one across it keeps ${out[1].toFixed(4)} and ${out[3].toFixed(4)} of itself`);
}

// and what conduction evens out many times over within one step must be all but gone after it, for the heat of a flare runs along its
// field lines in far less than a step: of a sine of T along the field that should fall by e^−7 to e^−700 in a step a sixth may be
// left at most (RKL2, which the core had until 26 December 2026, left half of it, however fast it should have gone)
{
    const u = units(), eos = ideal({ T0: u.temperature }), N = 64, wave = x => Math.sin(2 * Math.PI * x);
    const make = coefficient => { const m = mhd({ cells: [N], extent: [1], eos, conduction: { units: u, coefficient, stages: 800, saturation: false } }); m.set(x => ({ rho: 1, p: 1 + 1e-3 * wave(x), bx: 1 })); return m; };
    const strong = 1.2e5 / (make(1).heat.kappa / 1.5 * 4 * Math.PI ** 2), left = [7, 20, 100, 700].map(times => {
        const m = make(strong);
        m.step(times / 1.2e5);
        let a = 0;
        for (let i = 0; i < N; i++) a += 2 / N * (m.value(m.pr, i) / m.value(m.rho, i) - 1) * wave((i + 0.5) / N) / 1e-3;
        return `${a.toFixed(3)} (${m.stages} stages)`;
    });
    console.log(`  conduction far faster than the step: of a sine of T that should fall by e^−7, e^−20, e^−100 and e^−700 in one step ${left.join(', ')} is left`);
}

// and κ follows T^(5/2) within the step: a hot spot a cell wide along the field, in balance with what is around it, must cool no
// further than that and keep its heat; the front of plasma of 30 MK running into plasma of 3 MK as dense must not wait for the next
// step to get on, nor must hot plasma ten times denser than the cool it meets raise teeth from cell to cell; two flows pressing plasma
// together must not take the stages past what they were chosen to carry; and a saturated flux must run along the field too
{
    const u = units({ length: 1e9, density: 1e9 * mp, temperature: 1e6 }), eos = ideal({ T0: u.temperature });
    const line = (N, cell, B, T, v = () => 0, rho = at => 2 / T(at), trac = false) => { // N cells of `cell` km along a field of B G; unless told otherwise 10⁹ cm⁻³ where it has 2 MK, at one pressure
        const m = mhd({ cells: [N], extent: [N * cell * 1e5 / u.length], eos, boundary: ['outflow'], conduction: { units: u, coefficient: 8e-7, stages: 128, saturation: false, trac } });
        m.set(x => { const at = x * u.length / (cell * 1e5) - N / 2; return { rho: rho(at), p: rho(at) * T(at), vx: v(at) * 1e5 / u.velocity, bx: B / u.field }; });
        return m;
    };
    const temperatures = m => Array.from({ length: m.n[0] }, (_, i) => m.eos.temperature(m.value(m.rho, i), m.value(m.pr, i)) / 1e6);
    const spot = line(65, 195, 35, at => 2 + 18 * Math.exp(-at * at)), heat = spot.total(c => spot.en[c]);
    spot.step();
    const lone = line(65, 195, 35, at => Math.abs(at) < 0.5 ? 60 : 2, undefined, undefined, true); // (TRAC's conductivity must fill a cell again that has sent all it had)
    lone.step();
    const T = temperatures(spot), front = () => line(200, 195, 35, at => at < -50 ? 30 : 3, undefined, () => 1), long = front(), short = front();
    for (let q = 0; q < 3; q++) long.step();
    while (short.time < long.time * (1 - 1e-12)) short.step(Math.min(long.time / 300, long.time - short.time));
    const ran = temperatures(long), exact = temperatures(short), off = ran.reduce((sum, v, i) => sum + Math.abs(v - exact[i]), 0) / exact.reduce((sum, v) => sum + v - 3, 0), at = Ts => Ts.findIndex(v => v < 6) - 50;
    // a blob of 15 MK in plasma of 1 MK in a field at an angle to the grid, its flux saturated: the angle at which it stretches
    const stretches = angle => {
        const a = angle * Math.PI / 180, N = 48, d = 0.039, m = mhd({ cells: [N, N], extent: [N * d, N * d], eos, boundary: ['outflow', 'outflow', 'periodic'], conduction: { units: u, coefficient: 1e-6, stages: 32 } });
        m.set((x, y) => ({ rho: 1, p: 1 + 14 * Math.exp(-((x / d - N / 2) ** 2 + (y / d - N / 2) ** 2) / 20), bx: Math.cos(a), by: Math.sin(a) }));
        const spread = () => { let w = 0, xx = 0, yy = 0, xy = 0; for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) { const X = i + 0.5 - N / 2, Y = j + 0.5 - N / 2, h = m.value(m.pr, i, j) - 1; w += h; xx += h * X * X; yy += h * Y * Y; xy += h * X * Y; } return [xx / w, yy / w, xy / w]; };
        for (const [start] = spread(); spread()[0] < start + 25;) m.diffuse(m.limit());
        const [xx, yy, xy] = spread();
        return 0.5 * Math.atan2(2 * xy, xx - yy) * 180 / Math.PI;
    };
    // TRAC cell by cell where the hot plasma lies across a periodic end: both copies of a face there must send the same
    const ring = mhd({ cells: [10, 8, 6], extent: [0.2, 0.16, 0.12], eos, radiation: { units: u, floor: 1e4, heating: { rate: 1e-4 } }, conduction: { units: u, coefficient: 8e-7, stages: 32, saturation: false, trac: { local: true } } });
    ring.set(x => ({ rho: 2 / (0.05 + 5 / (1 + Math.exp((Math.abs((x / 0.2 + 0.3) % 1 - 0.5) - 0.2) / 0.03))), p: 2, bx: 30, by: 10, bz: 5 }));
    const held = ring.total(c => ring.en[c]) - 0.5 * 1025 * 0.2 * 0.16 * 0.12;
    ring.tracCutoff(0); ring.diffuse(ring.limit());
    const lost = (ring.total(c => ring.en[c]) - 0.5 * 1025 * 0.2 * 0.16 * 0.12) / held - 1;
    const dense = () => line(160, 195, 35, at => at < -40 ? 20 : 2, undefined, at => at < -40 ? 10 : 1), thick = dense(), slow = dense(), whole = thick.step();
    for (let q = 0; q < 100; q++) slow.step(whole / 100);
    const quick = temperatures(thick), right = temperatures(slow), tooth = Ts => Ts.reduce((most, v, i) => i && i < Ts.length - 1 ? Math.max(most, Math.min(Math.abs(v - Ts[i - 1]), Math.abs(v - Ts[i + 1])) * ((v - Ts[i - 1]) * (v - Ts[i + 1]) > 0)) : most, 0);
    const pressed = line(64, 50, 5, () => 2, at => -600 * Math.tanh(at / 8));
    let hottest = 0;
    for (let q = 0; q < 60; q++) { pressed.step(); hottest = Math.max(hottest, ...temperatures(pressed)); }
    console.log(`  conduction where T changes much within the step: a spot of 20 MK a cell wide in plasma of 2 MK, after one step ${T[32].toFixed(2)} MK, beside it ${T[33].toFixed(2)}, the coldest cell ${Math.min(...T).toFixed(2)}, the energy kept to ${(spot.total(c => spot.en[c]) / heat - 1).toExponential(0)}; a single cell of 60 MK with TRAC ${temperatures(lone)[32].toFixed(2)} MK; ` +
        `the front of 30 MK running into 3 MK, after three steps (${(long.time * u.time * 1e3).toFixed(0)} ms, ${long.stages} stages) ${at(ran)} cells on, in 300 short ones ${at(exact)}, its heat misplaced by ${(100 * off).toFixed(1)}%; ` +
        `20 MK, ten times denser, beside 2 MK, after one step: at most ${Math.max(...quick).toFixed(1)} MK (${Math.max(...right).toFixed(1)} in a hundred short ones), teeth of ${tooth(quick).toFixed(1)} MK (${tooth(right).toFixed(1)}); a hot blob with a saturated flux in a field at 10° and 20° stretches at ${stretches(10).toFixed(1)}° and ${stretches(20).toFixed(1)}°; plasma of 2 MK pressed together at 600 km/s: never over ${hottest.toFixed(1)} MK in 60 steps; hot plasma across a periodic end, with TRAC cell by cell: the heat kept to ${lost.toExponential(0)}`);
}

// resistivity (stage 5): the force-free field B = (0, −sin 2πx, cos 2πx) must decay as e^(−ηk²t) with no flow, its energy turning to
// heat with the total kept, ∇·B zero
{
    const out = [];
    for (const N of [16, 64]) {
        const m = mhd({ cells: [N, 4], extent: [1, 4 / N], resistivity: 0.01 }), k2 = 4 * Math.PI ** 2;
        m.set(x => ({ rho: 1, p: 1, bz: Math.cos(2 * Math.PI * x) }), x => [0, 0, -Math.cos(2 * Math.PI * x) / (2 * Math.PI)]);
        const e0 = m.total(c => m.en[c]), until = 1 / (0.01 * k2);
        while (m.time < until - 1e-12) m.step(until - m.time);
        let a = 0;
        for (let i = 0; i < N; i++) a -= 2 * m.value(m.cb[1], i, 1) * Math.sin(2 * Math.PI * (i + 0.5) / N) / N;
        out.push([a / Math.exp(-1) - 1, m.total(c => m.en[c]) / e0 - 1, m.divergence()]);
    }
    console.log(`  resistivity: a force-free field after one e-folding time off by ${out.map(o => `${(100 * o[0]).toFixed(3)}%`).join(' and ')} on 16 and 64 cells, the total energy kept to ${Math.max(...out.map(o => Math.abs(o[1]))).toExponential(1)}, ∇·B ${Math.max(...out.map(o => o[2])).toExponential(1)}`);
}

// the GEM challenge (stage 5d) on 64 × 32 to t = 10: the box closed by conducting walls must keep its mass and energy to round-off
// and let no field through the walls; the mirror symmetries of the problem about the X line and the midplane must hold to near
// round-off (the EMFs are upwinded without a choice made by the sign of round-off); the reconnected flux, after a dip (the current
// at the O line diffuses faster at first), must rise. The resistive runs of two other codes give about 0.22 at t = 10
{
    const m = gem({ cells: [64, 32] }), first = measure(m);
    while (m.time < 10 - 1e-12) m.step(10 - m.time);
    const last = measure(m);
    let mirror = 0;
    for (let j = 0; j < 32; j++) for (let i = 0; i < 64; i++) mirror = Math.max(mirror, Math.abs(m.value(m.rho, i, j) - m.value(m.rho, 63 - i, j)), Math.abs(m.value(m.rho, i, j) - m.value(m.rho, i, 31 - j)));
    console.log(`  GEM on 64 × 32 to t = 10: mass kept to ${(last.mass / first.mass - 1).toExponential(1)}, energy to ${(last.energy / first.energy - 1).toExponential(1)}, the field across the walls ` +
        `${last.wall.toExponential(1)}, the mirror symmetries of ρ to ${mirror.toExponential(1)}, ∇·B ${m.divergence().toExponential(1)}; the reconnected flux ${first.flux.toFixed(3)} → ${last.flux.toFixed(3)}`);
}

// resistivity that varies (stage 5e): B = (0, −sin 2πx, cos 2πx) in a heavy, hot plasma that barely moves, η = 0.002 plus a trigger
// of 0.01 within 0.1 of x = 0.5, must follow ∂B/∂t = ∂_x(η ∂_x B) (solved on 800 points) as h², with the energy kept to round-off;
// and an isothermal atmosphere of 8 scale heights under a potential arcade, tied to a photosphere below (no velocity, no tangential
// E) and open above, must stay at rest, and when kicked keep the field through the photosphere. A flux rope in balance, carried up
// at its Alfvén speed, must leave through the open end, the field copied beyond it or leaving it straight
{
    const cubic = r => r < 1 ? 2 * r ** 3 - 3 * r * r + 1 : 0, etaOf = x => 0.002 + 0.01 * cubic(Math.abs(x - 0.5) / 0.1), until = 2, M = 800, hM = 1 / M;
    const ref = [Float64Array.from({ length: M }, (_, i) => -Math.sin(2 * Math.PI * (i + 0.5) * hM)), Float64Array.from({ length: M }, (_, i) => Math.cos(2 * Math.PI * (i + 0.5) * hM))];
    const etaFace = Float64Array.from({ length: M }, (_, i) => etaOf(i * hM)), flux = new Float64Array(M);
    for (let t = 0; t < until - 1e-12;) {
        const dt = Math.min(0.2 * hM * hM / 0.012, until - t);
        for (const b of ref) { for (let i = 0; i < M; i++) flux[i] = etaFace[i] * (b[i] - b[(i - 1 + M) % M]) / hM; for (let i = 0; i < M; i++) b[i] += dt * (flux[(i + 1) % M] - flux[i]) / hM; }
        t += dt;
    }
    const sample = (b, x) => { const f = x / hM - 0.5, i = Math.floor(f), w = f - i; return b[(i + M) % M] * (1 - w) + b[(i + 1) % M] * w; };
    const errors = [];
    let kept = 0;
    for (const N of [32, 64, 128]) {
        const m = mhd({ cells: [N], extent: [1], resistivity: { uniform: 0.002, trigger: { eta: 0.01, center: [0.5], radius: 0.1, until: Infinity } } });
        m.set(x => ({ rho: 1e6, p: 1e3, by: -Math.sin(2 * Math.PI * x), bz: Math.cos(2 * Math.PI * x) }));
        const e0 = m.total(c => m.en[c]);
        while (m.time < until - 1e-12) m.step(until - m.time);
        let err = 0;
        for (let i = 0; i < N; i++) err = Math.max(err, Math.abs(m.value(m.cb[1], i) - sample(ref[0], (i + 0.5) / N)), Math.abs(m.value(m.cb[2], i) - sample(ref[1], (i + 0.5) / N)));
        errors.push(err);
        kept = Math.max(kept, Math.abs(m.total(c => m.en[c]) / e0 - 1));
    }
    // under a uniform vertical field the atmosphere must stay at rest; a potential arcade, A_z = B₀ cos(kx) e^(−ky)/k, kicked near the
    // photosphere, moves, but the field through the photosphere must not
    const nx = 32, ny = 64, gy = -1, hy = 8 / ny, rows = [1], k = 2 * Math.PI;
    for (let j = 1; j < ny; j++) rows.push(rows[j - 1] * (1 + gy * hy / 2) / (1 - gy * hy / 2));
    const arcade = (kick, vertical = false) => {
        const m = mhd({ cells: [nx, ny], extent: [1, 8], boundary: ['periodic', ['linetied', 'open'], 'periodic'], gravity: [0, gy, 0], resistivity: { trigger: { eta: 0.002, center: [0.5, 0.3], radius: 0.4, until: Infinity } } });
        m.set((x, y) => { const r = rows[Math.min(ny - 1, Math.floor(y / hy))]; return { rho: r, p: r, vx: kick * Math.sin(k * x) * Math.exp(-4 * y) }; }, (x, y) => [0, 0, vertical ? -0.5 * x : 0.5 * Math.cos(k * x) * Math.exp(-k * y) / k]);
        const before = Float64Array.from({ length: nx }, (_, i) => m.B[1][m.at(i + m.g[0], m.g[1], 0)]);
        while (m.time < 5 - 1e-12) m.step(5 - m.time);
        let fastest = 0, moved = 0;
        for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) fastest = Math.max(fastest, Math.hypot(m.value(m.vel[0], i, j), m.value(m.vel[1], i, j)));
        for (let i = 0; i < nx; i++) moved = Math.max(moved, Math.abs(m.B[1][m.at(i + m.g[0], m.g[1], 0)] - before[i]));
        return { fastest, moved };
    };
    const still = arcade(0, true), kicked = arcade(0.1);
    const left = open => { // A_z = A₀ (1 − r²/a²)³, the B_z that balances it, β 0.1 and no field in the plane outside: the share of the energy of the field in the plane after twice the time that the rope needs
        const a = 0.2, A0 = 0.12, q = (x, y) => Math.max(0, 1 - ((x - 0.5) ** 2 + (y - 1.5) ** 2) / a ** 2), m = mhd({ cells: [32, 64], extent: [1, 2], boundary: ['periodic', ['outflow', 'open'], 'periodic'], open });
        m.set((x, y) => ({ rho: 1, p: 0.05, vy: 1, bz: Math.sqrt(1 + (A0 / a) ** 2 * (7.2 * q(x, y) ** 5 - 36 * (1 - q(x, y)) * q(x, y) ** 4)) }), (x, y) => [0, 0, A0 * q(x, y) ** 3]);
        const plane = () => m.total(c => m.cb[0][c] ** 2 + m.cb[1][c] ** 2), before = plane();
        while (m.time < 1.4 - 1e-12) m.step(1.4 - m.time);
        return `${(100 * plane() / before).toFixed(2)}%`;
    };
    console.log(`  resistivity varying in space: errors ${errors.map(e => e.toExponential(2)).join(', ')} on 32, 64, 128 cells (orders ${errors.slice(1).map((e, q) => Math.log2(errors[q] / e).toFixed(2)).join(', ')}), ` +
        `energy kept to ${kept.toExponential(1)}; an atmosphere under a vertical field, tied to a photosphere and open above, after 5 sound times: |v| ≤ ${still.fastest.toExponential(1)}; ` +
        `a potential arcade over it kicked at its foot (0.1 of the sound speed): the field through the photosphere moved by ${kicked.moved.toExponential(1)}; of a flux rope that leaves through an open end at its Alfvén speed ${left(null)} of the field's energy stays behind, ${left({ straight: true })} with the field straight there`);
}

// a resistivity that the current switches on (stage 5e): a sheet three times thinner than its threshold J_c allows, in a plasma too
// heavy to move, must widen until its current is back at J_c, the field turning over B/J_c, and never swing about it, by the steps
// that the core takes from the first on as by steps an eighth as long (kept within the diffusion by η alone, next to nothing near
// the threshold, it did)
{
    const N = 64, d = 4 / N, widened = shorter => {
        const m = mhd({ cells: [N], extent: [1], resistivity: { anomalous: { coefficient: 0.5, threshold: 1 / d, max: 10, drift: false } } });
        m.set(x => ({ rho: 1e6, p: 1e3, by: Math.tanh(3 * (x - 0.25) / d) - Math.tanh(3 * (x - 0.75) / d) - 1 }));
        const current = () => { let top = 0; for (let i = 1; i < N / 2; i++) top = Math.max(top, (m.value(m.cb[1], i + 1) - m.value(m.cb[1], i - 1)) * N * d / 2); return top; }; // over J_c, at the cell centers as the core takes it
        const first = current();
        let now = first, steps = 0, rises = 0;
        for (; m.time < 0.1 - 1e-12; steps++) { const before = now; m.step(Math.min(0.1 - m.time, shorter > 1 ? 0.45 / (m.resistivityAt(m.time).stiff * N * N) / shorter : Infinity)); now = current(); if (now > before + 1e-6) rises++; }
        return { first, now, steps, rises };
    };
    const [whole, eighth] = [1, 8].map(widened);
    console.log(`  a resistivity that sets in at a current J_c: a sheet widens until its current falls from ${whole.first.toFixed(2)} to ${whole.now.toFixed(3)} J_c in ${whole.steps} steps, rising in ${whole.rises} of them (to ${eighth.now.toFixed(3)} by steps an eighth as long)`);
}

// GOES's channels (goes.js): plasma of one temperature by the polynomial that Thomas, Starr & Crannell (1985) fitted to another satellite
// and other atomic data, b₈ = −3.86 + 1.17 T − 1.31·10⁻² T² + 1.78·10⁻⁴ T³ (T in MK, 10⁻⁵⁵ W m⁻² cm³), an independent witness of the
// table's scale; the temperature found again from the ratio of the channels; and what the bins of the kept distribution lose
{
    const earth = 1e-3 / (4 * Math.PI * 1.496e13 ** 2), over = [8, 10, 15, 20, 30].map(T => goes(T * 1e6)[0] * earth / ((-3.86 + 1.17 * T - 1.31e-2 * T * T + 1.78e-4 * T ** 3) * 1e-55));
    const back = Math.max(...[3, 10, 30].map(T => Math.abs(goesTemperature(...goes(T * 1e6).reverse()) / (T * 1e6) - 1))), dem = new Float64Array(demBins.count), sum = [0, 0];
    for (let q = 0; q < 4000; q++) { const T = 10 ** (6 + 1.6 * (q + 0.5) / 4000), em = T ** -1.5, [l, h] = goes(T); dem[demBin(T)] += em; sum[0] += em * l; sum[1] += em * h; }
    const kept = xrays({ dem });
    console.log(`GOES's channels: 1–8 Å at 8, 10, 15, 20 and 30 MK ${over.map(v => v.toFixed(2)).join(', ')} of the formula of 1985; the temperature found again within ${back.toExponential(0)}; by the bins of the distribution over temperature ${(kept.long / sum[0]).toFixed(3)} and ${(kept.short / sum[1]).toFixed(3)} of the sum over the plasma`);
}

// the flare's corona (stage 5e+): saturated conduction from 20 MK into a dense cold layer, the step aware of saturation against
// steps four times shorter; and the flare's starting atmosphere as a column of 512 cells, that of Ruan et al. and that of the law,
// which must hold with TRAC and the heating of the corona alone (a heating that balanced the transition region's rows too boiled it off
// within ~100 s). And as the flare has it, going on above its equal cells in widening ones, the atmosphere of Ruan et al. must stand
// still under gravity alone
{
    const cu = units({ length: 1e9, density: 1e9 * mp, temperature: 1e6 }), ceos = ideal({ T0: cu.temperature });
    const layer = () => {
        const m = mhd({ cells: [400], extent: [1], eos: ceos, boundary: ['outflow'], conduction: { units: cu, coefficient: 8e-7, stages: 128, saturation: true } });
        m.set(x => { const w = 0.5 * (1 + Math.tanh((x - 0.5) / 0.005)), T = 20 * (1 - w) + 0.01 * w; return { rho: 20 / T, p: 20, bx: 30 / cu.field }; });
        return m;
    };
    const end = 0.5 / cu.time, aware = layer(), short = layer();
    let steps = 0;
    while (aware.time < end - 1e-12) { aware.step(end - aware.time); steps++; }
    while (short.time < end - 1e-12) short.step(Math.min(end - short.time, end / steps / 4));
    let apart = 0;
    for (let i = 0; i < 400; i++) apart = Math.max(apart, Math.abs(Math.log10(aware.value(aware.pr, i) / aware.value(aware.rho, i) / (short.value(short.pr, i) / short.value(short.rho, i)))));

    const { flare } = await import('./flare.js');
    const stands = paper => {
        const { cfg: fcfg, law } = setup('config.json', 'flare', paper), atmosphere = flare({ ...fcfg, reach: 0, cells: [4, 512] }, { relax: false, law }), fy = fcfg.height, ny = 512, B = fcfg.field / atmosphere.u.field;
        const column = mhd({ cells: [ny], extent: [fy * 1e8 / atmosphere.u.length], eos: atmosphere.eos, boundary: [['linetied', 'open']], gravity: [-fcfg.gravity * atmosphere.u.length / atmosphere.u.velocity ** 2, 0, 0],
            radiation: { units: atmosphere.u, floor: fcfg.chromosphere.temperature, heating: { profile: atmosphere.heating, axis: 0 } },
            conduction: { units: atmosphere.u, coefficient: fcfg.conduction.coefficient, stages: 128, saturation: true, trac: true } });
        column.set(x => { const j = Math.min(ny - 1, Math.floor(x / (fy * 1e8 / atmosphere.u.length / ny))); return { rho: atmosphere.density[j] / atmosphere.u.n0, p: atmosphere.density[j] / atmosphere.u.n0 * atmosphere.temperature[j] / atmosphere.u.temperature, bx: B }; });
        const Tat = (m, y) => m.eos.temperature(m.value(m.rho, Math.floor(y / fy * ny)), m.value(m.pr, Math.floor(y / fy * ny)));
        const before = [3, 5, 10].map(y => Tat(column, y));
        while (column.time < 100 / atmosphere.u.time - 1e-12) column.step(100 / atmosphere.u.time - column.time);
        const drift = Math.max(...[3, 5, 10].map((y, q) => Math.abs(Tat(column, y) / before[q] - 1)));
        let tc = 0;
        for (let j = 0; j < ny; j++) tc = Math.max(tc, column.value(column.cutoff, j));
        return `${(drift * 100).toFixed(1)}% at most, T_c ${(tc * atmosphere.u.temperature / 1e6).toFixed(2)} MK`;
    };
    const { cfg: fcfg } = setup('config.json', 'flare', true), high = flare({ ...fcfg, cells: [4, 256], reach: 200, growth: 0.03 }, { relax: false }), hm = high.m, up = Array.from(hm.wide[1].subarray(hm.g[1], hm.g[1] + hm.n[1]));
    const tall = mhd({ cells: [up.length], widths: [up], eos: high.eos, boundary: [['linetied', 'open']], gravity: [-fcfg.gravity * high.u.length / high.u.velocity ** 2, 0, 0] });
    tall.set(x => { let row = 0; while (row + 1 < up.length && x > tall.middle[0][tall.g[0] + row] + 0.4 * up[row]) row++; return { rho: high.density[row] / high.u.n0, p: high.density[row] / high.u.n0 * high.temperature[row] / high.u.temperature }; });
    while (tall.time < 100 / high.u.time - 1e-12) tall.step(100 / high.u.time - tall.time);
    let moving = 0;
    for (let j = 0; j < up.length; j++) moving = Math.max(moving, Math.abs(tall.value(tall.vel[0], j)) * high.u.velocity / 1e5);
    console.log(`  saturated conduction into a cold layer: steps aware of saturation within ${apart.toExponential(1)} dex of steps four times shorter (${steps} steps); ` +
        `the flare's atmosphere as a column of 512 cells with TRAC, after 100 s: the temperature at 3, 5 and 10 Mm moved by ${stands(true)} in the corona of Ruan et al., by ${stands(false)} in that of the law; on 256 equal rows and ${up.length - 256} widening ones above, up to 200 Mm, under gravity alone: |v| ≤ ${moving.toExponential(1)} km/s`);
}

// the radiation of the prominence in 2.5D (stage 5f): 10:1 hydrogen and helium, a share of the losses and heating maps. A uniform
// gas of 10⁹ hydrogen nuclei per cm³ keeping half its losses must cool from 3 MK as T^(5/2) = T₀^(5/2) − (5/2) ½ n_e χ t / 3.45k
// (n_e = 1.2 n); one heated by a map of exactly that at 2 MK must stay there until a map as much again is added at 300 s, then warm
// as 3.45 n k dT/dt = 2H − ½ n_e n χ T^(−3/2) has it (by RK4 in steps of 0.01 s)
{
    const u = units({ density: 1.4e9 * mp, helium: 0.1 }), eos = ideal({ T0: u.temperature }), n = 1e9, chi = 3.53e-13, cv = 3.45 * n * k;
    const loss = T => 0.5 * 1.2 * n * n * chi * T ** -1.5, exact = t => (3e6 ** 2.5 - 2.5 * 0.5 * 1.2 * n * chi * t / (3.45 * k)) ** (1 / 2.5);
    const box = (T0, H) => {
        const m = mhd({ cells: [8, 8], extent: [1, 1], eos, radiation: { units: u } }), map = new Float64Array(m.size).fill(H);
        m.radiation.heating = { map, added: { map, from: 300 / u.time } };
        m.radiation.losses = new Float64Array(m.size).fill(0.5);
        m.set(() => ({ rho: 1, p: T0 / u.temperature }));
        return m;
    };
    const to = (m, t) => { while (m.time < t / u.time - 1e-12) m.step(t / u.time - m.time); return eos.temperature(m.value(m.rho, 3, 3), m.value(m.pr, 3, 3)); };
    const cooled = to(box(3e6, 0), 600), H = loss(2e6), heated = box(2e6, H), held = to(heated, 300), warmed = to(heated, 600);
    const rate = T => (2 * H - loss(T)) / cv;
    let T = 2e6;
    for (let q = 0; q < 30000; q++) { const a = rate(T), b = rate(T + 0.005 * a), c = rate(T + 0.005 * b), d = rate(T + 0.01 * c); T += 0.01 / 6 * (a + 2 * b + 2 * c + d); }
    console.log(`  radiation with helium (10:1) and half the losses: from 3 MK after 600 s ${(cooled / 1e6).toFixed(5)} MK, exactly ${(exact(600) / 1e6).toFixed(5)}; ` +
        `heated by a map of them at 2 MK, ${(held / 1e6).toFixed(6)} MK at 300 s, then with a map as much again ${(warmed / 1e6).toFixed(5)} MK at 600 s, by the equation ${(T / 1e6).toFixed(5)}`);
}

// flows that meet in one cell of cold gas, which radiates the heat of their collision away (the MHD core, after stage 5f): two
// streams of 10⁴ K and 10¹⁰ cm⁻³ at 100 km/s along 20 G on cells of 39 km must build the slab between two isothermal shocks, and a
// sheet of one cold cell in balance with a corona of 1 MK that flows at it at 10 km/s along 20 G on cells of 156 km must stay near
// the balance and widen. While the velocity had a slope in such a cell, its pressure could not move its faces out: both streams
// ended in one cell, and the sheet, one cell wide still after 20 minutes, was 2.9 times too dense
{
    const u = units({ length: 1e9, density: 1.4e9 * mp, temperature: 1e6, helium: 0.1 }), n0 = 10, cold = 0.01, v = 1e7 / u.velocity;
    const flows = (cells, km, time, state) => { // state of the cell so many cells from the middle → { rho, p, vx }
        const h = km * 1e5 / u.length, m = mhd({ cells: [cells], extent: [cells * h], eos: ideal({ T0: u.temperature }), boundary: ['outflow'], radiation: { units: u, floor: 1e4 } });
        m.set(x => ({ ...state(Math.floor(x / h) - (cells - 1) / 2), bx: 20 / u.field }));
        while (m.time < time * (1 - 1e-12)) m.step(time - m.time);
        return { m, h };
    };
    const front = (Math.sqrt(v * v + 4 * cold) - v) / 2, times = 1 + v / front, time = 6 * 39e5 / u.length / front; // the isothermal shocks: their speed, the compression, the time for 12 cells
    const slab = Array.from(flows(81, 39, time, i => ({ rho: n0, p: n0 * cold, vx: -v * Math.sign(i) })).m.rho).filter(r => r > n0 * times / 2);
    const { m } = flows(41, 156, 1200 / u.time, i => ({ rho: i ? 1 : 1 / cold, p: 1, vx: -v / 10 * Math.sign(i) }));
    const sheet = Array.from({ length: 41 }, (_, i) => i).filter(i => m.value(m.rho, i) > 20), outside = i => m.value(m.pr, i) + m.value(m.rho, i) * m.value(m.vel[0], i) ** 2;
    const balance = Math.max(outside(sheet[0] - 3), outside(sheet.at(-1) + 3)) / cold;
    console.log(`  flows meeting in one cold cell along 20 G: streams of 10⁴ K and 10¹⁰ cm⁻³ at 100 km/s, cells of 39 km, after ${(time * u.time).toFixed(0)} s: ${slab.length} cells between the shocks, ${(slab.reduce((a, r) => a + r, 0) / slab.length / 100).toFixed(2)}·10¹¹ cm⁻³ on average, ` +
        `${(Math.max(...slab) / 100).toFixed(2)} at most, isothermal shocks give 12.0 cells of ${(n0 * times / 100).toFixed(2)}·10¹¹; a sheet of one cell under a corona of 1 MK coming at 10 km/s, cells of 156 km, after 20 min: ` +
        `${sheet.length} cells, at most ${(Math.max(...sheet.map(i => m.value(m.rho, i))) / balance).toFixed(2)} of the density in balance with the pressure outside`);
}

// the pressure at strong field (the MHD core, before stage 5g): plasma of 1 MK and 10⁹ cm⁻³ in fields that hold up to fifteen
// hundred times its pressure. A force-free field that turns once in 25 Mm, carried 100 Mm at 200 km/s over cells of 0.78 Mm, must
// leave the temperature as it is, though the total energy would give the gas all that the grid smears off the field (1.03 and 1.23 MK
// at 36 and 100 G; by lines, which smear off 5% of its energy on the way, 7.4 and 50 MK); shocks across and along the field must heat it as their jump conditions say; and the resistive
// decay of the field, by just what the field loses
{
    const u = units({ length: 1e9, density: 1e9 * mp, temperature: 1e6 }), eos = ideal({ T0: u.temperature }), wave = 25e8 / u.length, k = 2 * Math.PI / wave, G = u.field;
    const T = (m, lo, hi) => { let sum = 0; for (let i = lo; i < hi; i++) sum += m.value(m.pr, i) / m.value(m.rho, i); return sum / (hi - lo); };
    const until = (m, time) => { while (m.time < time * (1 - 1e-12)) m.step(time - m.time); return m; };
    const turning = (gauss, more, v, time) => { // B = (0, B sin kx, B cos kx)
        const m = mhd({ cells: [32], extent: [wave], eos, ...more });
        m.set(x => ({ rho: 1, p: 1, vx: v, by: gauss / G * Math.sin(k * x), bz: gauss / G * Math.cos(k * x) }));
        return until(m, time);
    };
    const v = 2e7 / u.velocity, carried = [36, 100].map(gauss => T(turning(gauss, {}, v, 4 * wave / v), 0, 32));
    // two streams of `speed` meeting head-on, the gas at rest behind a shock across (B along z) or along the field: r the compression
    const shock = (speed, gauss, across) => {
        const w = speed * 1e5 / u.velocity, B = gauss / G, b = across ? B : 0, g = 5 / 3;
        const state = r => { const s = w / (r - 1), P = 1 + b * b / 2 + (w + s) ** 2 * (1 - 1 / r) - r * r * b * b / 2; return { s, P, off: (w + s) ** 2 / 2 + g / (g - 1) + b * b - s * s / 2 - g / (g - 1) * P / r - b * b * r }; };
        let lo = 1 + 1e-9, hi = 4 - 1e-9;
        for (let q = 0; q < 100; q++) { const mid = (lo + hi) / 2; if (state(mid).off * state(lo).off > 0) lo = mid; else hi = mid; }
        const { s, P } = state(lo), m = mhd({ cells: [200], extent: [1], eos, boundary: ['outflow'] });
        m.set(x => ({ rho: 1, p: 1, vx: x < 0.5 ? w : -w, bx: across ? 0 : B, bz: b }));
        return `${T(until(m, 0.25 / s), 110, 130).toFixed(2)} (${(P / lo).toFixed(2)})`;
    };
    const eta = 0.02, decay = 0.02, heated = T(turning(100, { resistivity: eta }, 0, decay / (eta * k * k)), 0, 32), exact = 1 + (100 / G) ** 2 / 3 * (1 - Math.exp(-2 * decay));
    console.log(`  strong field: a force-free field carried 100 Mm leaves 1 MK at ${carried[0].toFixed(4)} and ${carried[1].toFixed(4)} MK at 36 and 100 G; behind shocks, MK (exactly): across 36 G at 200, 1000 and 3000 km/s ${[200, 1000, 3000].map(q => shock(q, 36, true)).join(', ')}, ` +
        `across 100 G at 1000 km/s ${shock(1000, 100, true)}, along 100 G at 50 and 300 km/s ${[50, 300].map(q => shock(q, 100, false)).join(', ')}; 4% of the energy of 100 G lost to resistivity heats it to ${heated.toFixed(2)} (${exact.toFixed(2)})`);
}

// the order of the scheme (before stage 6), by quartics against by lines. What the grid smears off: flux ropes in balance, A_z ∝ cos kx
// + cos ky with B_z = k A_z, on 32² cells, at rest for five of the times in which an Alfvén wave crosses the box and carried
// obliquely for two, must keep their energy. And cold clumps a thousand times denser than what they fly through: on the face
// between a thin cell and a dense one the quartics see much of the dense one's density, and without the first order in the cells
// that would lose more than three quarters of their mass or of their pressure at once every such run broke down within a few steps,
// or cells fell to the floor of the pressure. And a ball a hundred times denser than the gas that moves with it, along a diagonal at
// 5.5 times the speed of sound, all at one pressure: the gas must keep its density, and lost a quarter of it beside the ball while
// the flow could cross 0.7 of a cell along each axis at once. And ragged gas, each cell between a thousandth and one, drifting slowly
// at one pressure: no cell may get thinner than the thinnest was; but when the quartics took every minimum for a smooth one,
// cells drained through faces denser than themselves, down to a thousandth of what they held. And gas that parts from its
// thinnest cells along a field, with next to none across, between closed ends: it must keep its energy; when a face might hold a
// thousandth of its cell's density, waves went over it thirty times as fast as the step allowed for, and the energy grew 228-fold
{
    const tau = 2 * Math.PI, az = (x, y) => (Math.cos(tau * x) + Math.cos(tau * y)) / (2 * tau), until = (m, t) => { let n = 0; while (m.time < t - 1e-12) { m.step(t - m.time); n++; } return n; };
    const lost = (limiter, v, time) => {
        const m = mhd({ cells: [32, 32], extent: [1, 1], limiter }), field = () => m.total(c => 0.5 * (m.cb[0][c] ** 2 + m.cb[1][c] ** 2 + m.cb[2][c] ** 2));
        m.set((x, y) => ({ rho: 1, p: 0.01, vx: v, vy: v / 2, bz: tau * az(x, y) }), (x, y) => [0, 0, az(x, y)]);
        const before = field();
        until(m, time);
        return `${(100 * (1 - field() / before)).toPrecision(2)}%`;
    };
    const clumps = [[0.2, 0.3, 0.09, 2, 1], [0.7, 0.25, 0.06, -3, 2], [0.45, 0.7, 0.08, 1, -3], [0.8, 0.8, 0.05, -2, -1]], N = 48, m = mhd({ cells: [N, N], extent: [1, 1] });
    const wrap = d => d - Math.round(d), within = (x, y) => clumps.find(([a, b, r]) => Math.hypot(wrap(x - a - 39 / 48), wrap(y - b - 33 / 48)) < r); // (one of them across the edges of the box)
    m.set((x, y) => { const c = within(x, y); return { rho: c ? 1000 : 1, p: 0.05, vx: c?.[3], vy: c?.[4], bz: 0.03 }; }, (x, y) => [0, 0, 0.1 * (0.8 * y - 0.6 * x)]);
    const mass = m.total(c => m.rho[c]);
    let least = Infinity, most = 0, coldest = Infinity, steps = 0;
    while (m.time < 0.4 - 1e-12) { m.step(0.4 - m.time); steps++; for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) coldest = Math.min(coldest, m.value(m.pr, i, j) / m.value(m.rho, i, j) / 5e-5); }
    for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) { const r = m.value(m.rho, i, j); least = Math.min(least, r); most = Math.max(most, r); }
    const ball = mhd({ cells: [32, 32], extent: [1, 1] }), v = 5.5 * Math.sqrt(5 / 6);
    ball.set((x, y) => ({ rho: Math.hypot(x - 0.5, y - 0.5) < 0.2 ? 100 : 1, p: 1, vx: v, vy: v }));
    let thinnest = 1;
    while (ball.time < 0.5 / v - 1e-12) { ball.step(0.5 / v - ball.time); for (let j = 0; j < 32; j++) for (let i = 0; i < 32; i++) thinnest = Math.min(thinnest, ball.value(ball.rho, i, j)); }
    let drained = 1;
    for (let seed = 1; seed <= 6; seed++) {
        let next = seed;
        const rho = Array.from({ length: 128 }, () => { next = (next * 1664525 + 1013904223) % 4294967296; return 10 ** (-3 * next / 4294967296); }), start = Math.min(...rho), ragged = mhd({ cells: [128], extent: [128] });
        ragged.set(x => ({ rho: rho[Math.floor(x)], p: 1, vx: 0.05 }));
        while (ragged.time < 4 - 1e-12) { ragged.step(4 - ragged.time); for (let i = 0; i < 128; i++) drained = Math.min(drained, ragged.value(ragged.rho, i) / start); }
    }
    const parting = [[1.51, 4.857e-2, 7.281e-3, 0.1466], [1.66, 2.236e-2, 9.771e-4, 0.1603], [1.83, 3.524e-3, 4.59e-4, 0.1576]], row = [...parting, ...[...parting].reverse()], apart = mhd({ cells: [6], widths: [row.map(q => q[0])], boundary: [['linetied', 'linetied']] }), power = () => apart.total(c => 1.5 * apart.pr[c] + 0.5 * (apart.mom[0][c] ** 2 + apart.mom[1][c] ** 2) / apart.rho[c] + 0.5 * apart.B[1][c] ** 2);
    apart.set(x => { let i = 0, way = 0; while (i < 5 && x >= (way += row[i][0])) i++; return { rho: row[i][1], p: row[i][2], vx: (i < 3 ? -1 : 1) * row[i][3], bx: 1.6105, by: (i < 3 ? 1e-10 : -1e-10) * (1 + i % 2) }; });
    const had = power();
    for (let q = 0; q < 24; q++) apart.step(1);
    console.log(`  the order of the scheme: flux ropes in balance on 32² lose ${lost('mp5', 0, 5)} of their energy at rest and ${lost('mp5', 1, 2)} in flight (by lines ${lost('mc', 0, 5)} and ${lost('mc', 1, 2)}); clumps a thousand times denser than what they fly through: ` +
        `ρ ${least.toFixed(1)} to ${most.toFixed(0)}, the mass kept to ${(m.total(c => m.rho[c]) / mass - 1).toExponential(1)}, ∇·B ${m.divergence().toExponential(1)}, the coldest cell ever at ${coldest.toFixed(2)} of the clumps' temperature, the first order needed ${m.mended} times in ${steps} steps of ${N * N} cells; beside a dense ball carried along a diagonal the gas keeps ${thinnest.toFixed(3)} of its density; the thinnest cell of ragged gas ${drained.toFixed(3)}; gas parting from its thinnest cells keeps ${(power() / had).toFixed(3)} of its energy`);
}

// the energy of the field (before stage 6): the EMFs on the edges move the field and must carry its energy too. The cross-section of
// a rope of Titov & Démoulin, B along it √(B₁² + 2 (1 − r²/a²)) within r < a, whose edge no grid resolves, lies at rest between tied
// walls in a plasma of β 4·10⁻⁴: what the field loses to the grid at that edge must come out as heat, and no cell may lose the heat
// it has. With the energy carried by the EMFs of the faces themselves, and jumps of the field across a face that ran against the
// difference between its cells, twice as much heat came out as the field had lost, and cells beside the edge froze
{
    const N = 48, a = 7 / 64, m = mhd({ cells: [N, N], extent: [1, 1], boundary: ['linetied', 'linetied', 'periodic'] }), A = r => r < a ? -0.5 * r * r / a : -0.5 * a - a * Math.log(r / a), from = (x, y) => Math.hypot(x - 0.5, y - 0.5);
    m.set((x, y) => ({ rho: 1, p: 5e-4, bz: Math.sqrt(0.25 + 2 * Math.max(0, 1 - (from(x, y) / a) ** 2)) }), (x, y) => [0, 0, A(from(x, y))]);
    const sums = () => [m.total(c => 0.5 * (m.cb[0][c] ** 2 + m.cb[1][c] ** 2 + m.cb[2][c] ** 2)), m.total(c => m.eos.energy(m.rho[c], m.pr[c])), m.total(c => 0.5 * (m.mom[0][c] ** 2 + m.mom[1][c] ** 2 + m.mom[2][c] ** 2) / m.rho[c])], before = sums();
    while (m.time < 0.3 - 1e-12) m.step(0.3 - m.time);
    const now = sums();
    let coldest = Infinity;
    for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) coldest = Math.min(coldest, m.value(m.pr, i, j) / m.value(m.rho, i, j) / 5e-4);
    console.log(`  the edge of a flux rope at rest, β 4·10⁻⁴, on 48²: the field loses ${(100 * (1 - now[0] / before[0])).toFixed(3)}% of its energy, and ${(100 * (now[1] + now[2] - before[1] - before[2]) / (before[0] - now[0])).toFixed(0)}% of that is found as heat and motion (100% it should be); the coldest cell keeps ${coldest.toFixed(2)} of its temperature`);
}

// the tied wall. An arcade sheared by 45° at the photosphere it is tied to, without forces (∇ × B = αB, B_z = αA, A = cos(kx) e^(−κy) / k,
// κ = α = k/√2), next to no pressure, and one held by the pressure of its plasma (p = p₀ + (k² − κ²)A²/2, κ = 0.6 k) must stay as they
// are, for beyond the wall the field and the pressure go on by their slopes; with copies of the last cell the first was off 7 and 4 times
// farther after four Alfvén times and the second moved at 0.07 and 0.04. And the wall must be closed: in a box between two of them a
// standing Alfvén wave keeps the mass and all of the energy and dies away; while the states on the two sides of the wall were not mirror
// images, both leaked and the wave grew
{
    const k = 2 * Math.PI, tied = (n, side, up, eos, floor, w) => { const A = (x, y) => Math.cos(k * x) * Math.exp(-side * y) / k, m = mhd({ cells: [n, up * n], extent: [1, up], eos, boundary: ['periodic', 'linetied', 'periodic'], floor }); m.set((x, y) => w(A(x, y)), (x, y) => [0, 0, A(x, y)]); return m; };
    const run = (m, until) => { while (m.time < until - 1e-12) m.step(until - m.time); return m; };
    const sheared = [24, 48].map(n => {
        const side = k / Math.SQRT2, m = tied(n, side, 1.5, ideal({ gamma: 1.01 }), { rho: 1e-8, p: 1e-10 }, A => ({ rho: 1, p: 1e-4, bz: side * A })), start = m.cb.map(b => b.slice()), square = b => m.total(c => b(0, c) ** 2 + b(1, c) ** 2 + b(2, c) ** 2);
        run(m, 4);
        return Math.sqrt(square((q, c) => m.cb[q][c] - start[q][c]) / square((q, c) => start[q][c]));
    });
    const pressed = [16, 32].map(n => { const side = 0.6 * k, m = run(tied(n, side, 1, ideal(), undefined, A => ({ rho: 1, p: 0.2 + 0.5 * (k * k - side * side) * A * A })), 1); let v = 0; for (let j = 0; j < n - 4; j++) for (let i = 0; i < n; i++) v = Math.max(v, Math.hypot(m.value(m.vel[0], i, j), m.value(m.vel[1], i, j))); return v; });
    const box = mhd({ cells: [16], extent: [1], boundary: ['linetied'] }), wave = () => box.total(c => 0.5 * box.rho[c] * box.vel[2][c] ** 2 + 0.5 * box.B[2][c] ** 2), all = () => [box.total(c => box.rho[c]), box.total(c => box.en[c])];
    box.set(x => ({ rho: 1, p: 1, bx: 1, vz: 0.01 * Math.sin(Math.PI * x) }));
    const [mass, energy] = all(), first = wave();
    run(box, 100);
    console.log(`  the tied wall: the field of a sheared arcade at rest for four Alfvén times is off by ${sheared.map(v => (100 * v).toFixed(3)).join('% and ')}% on 24 and 48 cells (order ${Math.log2(sheared[0] / sheared[1]).toFixed(1)}), one held by pressure moves at ${pressed.map(v => v.toExponential(1)).join(' and ')} on 16² and 32²; between two walls, 16 cells, an Alfvén wave keeps ${(100 * wave() / first).toFixed(0)}% of its energy after 50 periods, the box its mass to ${Math.abs(all()[0] / mass - 1).toExponential(0)} and its energy to ${(Math.abs(all()[1] - energy) / first).toExponential(0)} of the wave's`);
}

// what the eruption in 3D asks of the core (before stage 5g). Axes of unequal cells: an Alfvén wave at 30° over cells that differ
// threefold in width must come back with an error falling as h², and an atmosphere of 8 scale heights on cells that grow fifteenfold
// stay at rest; ghosts under a cell too cold for its weight must still be matter. A steady potential field split off: plasma at rest in an arcade that falls by e over 4.4 cells, β down to 10⁻⁴, must
// stay so (with the whole field in the state, the errors of its steep slopes set it in motion and heat it 2500 times), and a pulse in
// a smooth arcade on 16² and 32² come up to the run on 64² as h². TRAC cell by cell (Johnston et al. 2021): half a loop of 50 Mm
// heated for a minute must evaporate as much as with TRAC along the line, and so must its corona alone on a foot (below), in a weak field
// and in a strong one. And the flux rope of Titov & Démoulin (1999): the complete
// elliptic integrals, the field of the charges as the curl of their potential, the magnetic axis, 1.18 of the apex for the thick rope
// of Chen, Kliem & Liu (2026, their Fig. 4)
{
    const tau = 2 * Math.PI, until = (m, t) => { while (m.time < t - 1e-12) m.step(t - m.time); return m; };
    const uneven = (n, L, by, phase = 0) => { const w = Array.from({ length: n }, (_, i) => 1 + by * Math.sin(tau * (i + 0.5) / n + phase)), sum = w.reduce((a, b) => a + b); return w.map(v => v * L / sum); };
    const alpha = Math.PI / 6, ca = Math.cos(alpha), sa = Math.sin(alpha), amp = 0.1, waves = [];
    for (const ny of [8, 16, 32]) {
        const m = mhd({ cells: [2 * ny, ny], widths: [uneven(2 * ny, 1 / ca, 0.5), uneven(ny, 1 / sa, 0.5, 1)] }), par = (x, y) => x * ca + y * sa;
        m.set((x, y) => { const bp = amp * Math.sin(tau * par(x, y)), b3 = amp * Math.cos(tau * par(x, y)); return { rho: 1, p: 0.1, vx: -bp * sa, vy: bp * ca, vz: b3, bx: ca - bp * sa, by: sa + bp * ca, bz: b3 }; },
            (x, y) => [0, 0, y * ca - x * sa + amp / tau * Math.cos(tau * par(x, y))]);
        const before = Float64Array.from(m.cb[2]);
        until(m, 1);
        let err = 0;
        for (let j = 0; j < ny; j++) for (let i = 0; i < 2 * ny; i++) { const c = m.at(i + m.g[0], j + m.g[1], 0); err += Math.abs(m.cb[2][c] - before[c]) / (2 * ny * ny); }
        waves.push([err, m.divergence()]);
    }
    const rows = axis({ high: 8, zones: [{ to: 0.1, cell: 0.025 }], growth: 0.045 }), n = rows.length, rho = [1];
    for (let j = 1; j < n; j++) rho.push(rho[j - 1] * (1 - rows[j - 1] / 2) / (1 + rows[j] / 2));
    const air = mhd({ cells: [8, n], extent: [1], widths: [null, rows], boundary: ['periodic', 'hydrostatic'], gravity: [0, -1, 0] });
    air.set((x, y) => { let j = 0; while (j < n - 1 && y > air.middle[1][j + air.g[1]] + 0.499 * rows[j]) j++; return { rho: rho[j], p: rho[j], bx: 0.05 }; });
    until(air, 5);
    let drift = 0;
    for (let j = 0; j < n; j++) for (let i = 0; i < 8; i++) drift = Math.max(drift, Math.abs(air.value(air.vel[1], i, j)));
    console.log(`  unequal cells: the Alfvén wave at 30° over cells 1 to 3 wide, 16×8, 32×16, 64×32: ${waves.map(w => w[0].toExponential(2)).join(', ')} (orders ${waves.slice(1).map((w, q) => Math.log2(waves[q][0] / w[0]).toFixed(2)).join(', ')}), ∇·B ≤ ${Math.max(...waves.map(w => w[1])).toExponential(1)}; ` +
        `the atmosphere on ${n} cells of ${rows[0].toFixed(3)} to ${rows.at(-1).toFixed(2)} scale heights: |v| ≤ ${drift.toExponential(1)}`);
    // on cells of 0.8 of a scale height the lowest gone cold, to 0.3 of the temperature: it outweighs its pressure (k = 1.33)
    const chilled = mhd({ cells: [24], extent: [9.6], boundary: [['linetied', 'open']], gravity: [-1, 0, 0] }), deep = chilled.g[0], under = () => Array.from({ length: deep }, (_, q) => chilled.rho[deep - 1 - q] / chilled.rho[deep]);
    chilled.set(x => { const p = Math.exp(-2 * x); return { rho: 2 * p, p: x < 0.4 ? 0.3 * p : p, bx: 0.05 }; });
    const before = under();
    until(chilled, 5);
    console.log(`  a cell over the photosphere too cold to bear its own weight: the ghosts under it, from the nearest down, ${before.map(v => v.toFixed(0)).join(', ')} times as dense; after 5 sound times ${under().map(v => v.toFixed(1)).join(', ')}, its temperature ${(chilled.value(chilled.pr, 0) / chilled.value(chilled.rho, 0)).toFixed(3)} of 0.5`);
    const arcade = (k, B) => ({ field: (x, y) => [B * Math.cos(k * x) * Math.exp(-k * y), -B * Math.sin(k * x) * Math.exp(-k * y), 0] });
    const steep = mhd({ cells: [32, 32], extent: [tau / 6, 0.6], boundary: ['periodic', ['linetied', 'open']], background: arcade(12, 30) });
    steep.set(() => ({ rho: 1, p: 0.05 }));
    until(steep, 0.02);
    let slow = 0, warm = 0;
    for (let j = 0; j < 32; j++) for (let i = 0; i < 32; i++) { slow = Math.max(slow, Math.hypot(steep.value(steep.vel[0], i, j), steep.value(steep.vel[1], i, j))); warm = Math.max(warm, steep.value(steep.pr, i, j) / 0.05); }
    const pulse = N => { const m = mhd({ cells: [N, N], extent: [1, 1], boundary: ['periodic', ['linetied', 'open']], background: arcade(tau, 2) }); m.set((x, y) => ({ rho: 1, p: 0.3, bz: 0.5, vz: 0.3 * Math.exp(-(((x - 0.5) ** 2 + (y - 0.45) ** 2) / 0.02)), vx: 0.2 * Math.exp(-(((x - 0.4) ** 2 + (y - 0.5) ** 2) / 0.02)) })); return until(m, 0.15); };
    const fine = pulse(64), off = [16, 32].map(N => { const m = pulse(N), f = 64 / N; let sum = 0; for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) { let mean = 0; for (let b = 0; b < f; b++) for (let a = 0; a < f; a++) mean += fine.value(fine.vel[0], i * f + a, j * f + b) / (f * f); sum += (m.value(m.vel[0], i, j) - mean) ** 2; } return Math.sqrt(sum) / N; });
    console.log(`  a potential field split off: plasma at rest in a steep arcade moves at ${slow.toExponential(1)} (v_A 30) and keeps its pressure to ${(warm - 1).toExponential(1)}; a pulse in a smooth one on 16² and 32² off the run on 64² by ${off.map(v => v.toExponential(1)).join(' and ')}`);
    const u = units({ length: 1e8, density: 1e9 * mp, temperature: 1e6 }), eos = ideal({ T0: u.temperature }), g = -27400 * u.length / u.velocity ** 2;
    const evaporated = (km, trac, bx = 5) => { // the mean density above 10 Mm at 300 s, in 10⁹ cm⁻³; without TRAC the corona alone, from 2.9 Mm on, on a foot
        const top = 2.7, low = trac ? 0 : 2.9, w = trac ? axis({ high: 50, zones: [{ from: 0.6, to: 5, cell: km / 1000 }], growth: 0.04 }) : axis({ high: 50 - low, zones: [{ to: km / 1000, cell: km / 1000 }], growth: 0.1 }), N = w.length, heating = new Float64Array(N), p = new Float64Array(N);
        const m = mhd({ cells: [N], widths: [w], eos, boundary: [[trac ? 'linetied' : 'foot', 'linetied']], gravity: [g, 0, 0], radiation: { units: u, floor: 1e4, heating: { profile: heating, axis: 0 } }, conduction: { units: u, coefficient: 1e-6, stages: 64, saturation: false, trac } });
        const y = Array.from({ length: N }, (_, i) => low + m.middle[0][i + m.g[0]]), T = y.map(v => (1e4 + ((3.5 * 2e5 * Math.max(v - top, 0) * 1e8 / 1e-6 + 1e5 ** 3.5) ** (2 / 7) - 1e4) * 0.5 * (1 + Math.tanh((v - top) / 0.1))) / 1e6), at = y.findIndex(v => v > 10), k = w.map(v => g * v / 2);
        p[at] = 0.6 * T[at];
        for (let i = at; i + 1 < N; i++) p[i + 1] = p[i] * (1 + k[i] / T[i]) / (1 - k[i + 1] / T[i + 1]);
        for (let i = at; i > 0; i--) p[i - 1] = p[i] * (1 - k[i] / T[i]) / (1 + k[i - 1] / T[i - 1]);
        m.set(x => { let i = 0; while (i < N - 1 && low + x > y[i] + 0.499 * w[i]) i++; return { rho: p[i] / T[i], p: p[i], bx }; });
        for (const [end, rate] of [[60, 0.02], [300, 0]]) { heating.forEach((_, i) => { heating[i] = y[i] > top + 0.5 ? 1.2e-4 + rate : 0; }); until(m, end / u.time); }
        let mass = 0, way = 0;
        for (let i = 0; i < N; i++) if (y[i] > 10) { mass += m.value(m.rho, i) * w[i]; way += w[i]; }
        return mass / way;
    };
    console.log(`  half a loop heated to 7 MK for a minute, its density after 5 minutes, 10⁹ cm⁻³: with TRAC along the line on cells of 200 km ${evaporated(200, { local: false }).toFixed(3)}, cell by cell on 200 and 400 km ${[200, 400].map(km => evaporated(km, { local: true }).toFixed(3)).join(' and ')}, the corona alone on a \`foot\` with cells of 1 and 4 Mm ${[1000, 4000].map(km => evaporated(km, null).toFixed(3)).join(' and ')}, with 4 Mm in 190 G ${evaporated(4000, null, 100).toFixed(3)}`);
    const [K, E] = elliptic(0.5), rope = titovDemoulin({ R: 1.1, a: 0.75, d: 0.1, L: 1.26, guide: 0.5 }), h = 1e-4;
    const curl = (A, x, y, z) => { const d = (q, i) => { const p = [x, y, z], m = [x, y, z]; p[i] += h; m[i] -= h; return (A(...p)[q] - A(...m)[q]) / (2 * h); }; return [d(2, 1) - d(1, 2), d(0, 2) - d(2, 0), d(1, 0) - d(0, 1)]; };
    const rest = (...at) => rope.potential(...at).map((v, q) => v - rope.own(...at)[q]), apart = Math.max(...[[0.3, 0.2, 0.7], [-1.2, 0.5, 0.2], [2, -1, 3]].map(at => { const c = curl(rest, ...at), b = rope.external(...at); return Math.hypot(...c.map((v, q) => v - b[q])) / Math.hypot(...b); }));
    let lo = 1, hi = 1.6;
    for (let q = 0; q < 40; q++) { const mid = (lo + hi) / 2; if (curl(rope.potential, 0, 0, mid)[0] > 0) lo = mid; else hi = mid; }
    console.log(`  the rope of Titov & Démoulin: K and E of 1/2 off by ${Math.max(Math.abs(K - 1.8540746773013719), Math.abs(E - 1.3506438810476755)).toExponential(1)}; the charges' and the line's field off the curl of their potential by ${apart.toExponential(1)}; its magnetic axis at ${lo.toFixed(3)} of the apex`);
    // a thin rope, a/R = 0.05, its edge a step of the current and smooth, J ∝ (1 − r²/a²)²: the current within half its radius, by the
    // way of its field around it, is 1 − (3/4)^(p + 1) of the whole; the push along R on a slice of the ring, ∫ (J × B)_ρ ρ dA, is none
    // of I B_ep R, for the current is the one that balances the ring; and on its axis the field is that beside it, though that of a line
    // without width is infinite there
    const thin = [0, 2].map(smooth => {
        const a = 0.05, rope = titovDemoulin({ R: 1, a, d: 0, L: 1, smooth }), B = (x, z) => curl(rope.potential, x, 0, z), n = 48, turn = (r, f) => { let sum = 0; for (let q = 0; q < n; q++) { const t = 2 * Math.PI * (q + 0.5) / n; sum += f(r * Math.cos(t), 1 + r * Math.sin(t), Math.cos(t), Math.sin(t)); } return sum * 2 * Math.PI * r / n; };
        const within = turn(a / 2, (x, z, cos, sin) => { const b = B(x, z); return b[0] * sin - b[2] * cos; }) / rope.current;
        // by the stress on the edge of the slice, ρ T_ρr, less that on its two sides, across which the field along the ring passes: ∫ (B² / 2 − B_y²) dA
        let side = 0; const rings = 24; for (let q = 0; q < rings; q++) { const r = 1.2 * a * (q + 0.5) / rings; side += turn(r, (x, z) => { const b = B(x, z); return b[1] * b[1] - 0.5 * (b[0] ** 2 + b[1] ** 2 + b[2] ** 2); }) * 1.2 * a / rings; }
        const push = turn(1.2 * a, (x, z, cos, sin) => { const b = B(x, z), out = b[0] * cos + b[2] * sin; return z * (b[2] * out - 0.5 * (b[0] ** 2 + b[1] ** 2 + b[2] ** 2) * sin); }) - side;
        const [low, on, high] = [-1e-3, 0, 1e-3].map(up => Math.hypot(...B(0, 1 + up)));
        return { within: Math.abs(within), push: push / rope.current, beside: Math.abs(2 * on / (low + high) - 1) };
    });
    console.log(`  a thin one, its edge a step and smooth: within half its radius ${thin.map(v => v.within.toFixed(4)).join(' and ')} of the current (${thin.map((_, q) => (1 - 0.75 ** (2 * q + 1)).toFixed(4)).join(' and ')}); a push on a slice of the ring of ${thin.map(v => v.push.toExponential(1)).join(' and ')} of I B_ep R (none in balance); the field on the axis that beside it to ${thin.map(v => v.beside.toExponential(0)).join(' and ')}`);
}

// the foot of the corona (before stage 6): the transition region under cells far wider than itself, taken by its integral (transition.js).
// First its pieces by themselves: the fraction against the integral that it stands for, what the cell on the foot loses against a plain sum
// over the cell, and `footing` against its own two relations by bisection, for coronae of 10⁶–10¹¹ cm⁻³ and 0.03–40 MK that go up or
// down at up to four times their sound. Then coronae in 1D:
// - loops of 300 Mm in 3 G on cells of some 8 Mm at the feet and 15 above, begun with a third and with three times the density of their steady
//   state (steady.js), must have forgotten that after 16 hours; so must, begun with a third, one with the field at 30° to the wall and one
//   with the heat of 100 G; and with 1.5 times the heat at one foot the plasma must flow across as the state has it
// - a loop begun with a tenth of its density must fill at 30° as fast as at 90°, for a slant changes neither the heat of a line nor its mass
// - set moving up from both feet at 0.5, 1 and 2 of its sound a loop must come back to its state (a linear wave has no pressure above zero
//   under gas that draws away faster than 0.6 of its sound, so it takes the exact rarefaction)
// - a column of 48 Mm in 60 G that cools without heat must lose as much by the equation of its internal energy as by the total one
// - gas over a field that lies in the wall, heated by just what it radiates, must stay as it is, for no heat comes down there
// - 1 erg cm⁻³ s⁻¹ for five seconds drives more than the bound on the flow lets through: a minute later the column must hold what it was given
//   (by the total energy alone), for what the region cannot take stays above it; and with a saturated flux nearly the density that it
//   has on cells of 2 Mm, on these coarse ones a tenth less
// - a loop left without heat for two hours and heated again must empty and fill as by the hydrodynamics of stage 4 (thread.js, cells
//   of 500 km over a chromosphere), and one with a dip, heated within 20 Mm of its feet, have gas under 35 kK as soon as there
{
    const u = units({ length: 1e9, density: 1e9 * mp, temperature: 1e6 }), region = foot(u), Mm = 1e8, B0 = 3, read = (a, s, x) => { let lo = 0, hi = s.length - 1; while (hi - lo > 1) { const q = (lo + hi) >> 1; if (s[q] > x) hi = q; else lo = q; } return a[lo] + (a[hi] - a[lo]) * (x - s[lo]) / (s[hi] - s[lo]); };
    const spans = Array.from({ length: 800 }, (_, i) => 1.02 ** (i - 400)).filter(r => r > 0.3 && r < 1000), part = Math.max(...[...spans, ...spans.map(r => -r)].map(r => Math.abs(passing(1 / climb(r)[0])[0] * climb(r)[0] / r - 1)));
    const sums = Math.max(...[0.5, 1, 1.5, 2.5, 8].flatMap(T => { const N = 2e5, U = (T * 1e6) ** 3.5 - T1 ** 3.5; let way = 0, all = 0; for (let i = 0; i < N; i++) { const s = 2 * (i + 0.5) / N, t = (T1 ** 3.5 + U * s) ** (2 / 7), l = losses(t) * (T * 1e6 / t) ** 2 / losses(T * 1e6) / N; all += l; if (s < 1) way += 2 * (1 - s) * l; } const [a, b] = halfway(T * 1e6); return [Math.abs(a / way - 1), Math.abs(b / all - 1)]; }));
    let seed = 1, root = 0;
    const random = () => (seed = seed * 16807 % 2147483647) / 2147483647;
    for (let n = 0; n < 4000; n++) {
        const r = 10 ** (5 * random() - 3), T = 10 ** (3.1 * random() - 1.5), pf = r * T, c = Math.sqrt(5 / 3 * T), v = c * [0.2, 1, 4][n % 3] * (2 * random() - 1), rest = pf * region.down * (n % 4 ? 10 ** (6 * random() - 2) : -(10 ** (4 * random() - 2))), warm = 5 / 7 * Math.max(0, T * 1e6 / T1 - 1), sink = region.settle * sinks(T * 1e6) * 10 ** (2 * random() - 1), bound = surge * r * c, star = 0.75 * c - 0.25 * v, out = -v >= c ? -r * v : r * star * (star / c) ** 3; // (out: what streams out into nothing)
        const wave = w => w > 0 ? pf + r * w * (2 / 3 * w + Math.sqrt(4 / 9 * w * w + c * c)) : pf * Math.max(0, 1 + w / (3 * c)) ** 5, least = 1e-4 * pf * region.down;
        // what the region lets through at the pressure p, J hot = K(p down/q) q with q = rest − warm J hot, the more the lower p is
        const lets = p => { let lo = -1e6 * r * c, hi = 1e6 * r * c; for (let i = 0; i < 100; i++) { const J = 0.5 * (lo + hi), q = J > 0 ? Math.max(rest, least) - warm * J * region.hot : Math.max(least, rest - warm * J * region.hot); if (q > 0 && Math.max(q * passing(p * region.down / q)[0] / region.hot, -sink * p * p) > J) lo = J; else hi = J; } return Math.min(bound, Math.max(-out, lo)); };
        let lo = 1e-9 * pf, hi = 1e4 * pf;
        for (let i = 0; i < 80; i++) { const p = Math.sqrt(lo * hi); if (p > wave(lets(p) / r - v)) hi = p; else lo = p; }
        const J = lets(lo), p = J >= bound ? wave(J / r - v) : J > -out ? lo : -v >= c ? pf : pf * (star / c) ** 5, got = footing(region, r, v, pf, c, rest, warm, sink);
        root = Math.max(root, Math.abs(got[0] - Math.max(p, J * region.slow)) / Math.max(p, 0.01 * pf), Math.abs(got[1] - J) / Math.max(Math.abs(J), 0.01 * r * c));
    }
    // a loop: its cells, wider by a tenth of the way from the feet on, its steady state and the core on them
    const loop = ({ L, z, law, B = B0, more = 1, slant = 90, base = 8.5, most = 17, share = 1, speed = 0, any = {} }) => {
        const half = [], one = x => law.rate(B, x * Mm, B, 1e6 * Mm, B), H = x => x < 0 || x > L ? 0 : more * one(x) + one(L - x), across = Math.sin(slant * Math.PI / 180);
        let way = 0;
        while (way < L / 2) { half.push(Math.min(most, base + way / 10)); way += half.at(-1); }
        const widths = [...half, ...[...half].reverse()].map(w => w * L / 2 / way), n = widths.length, x = widths.map((w, i) => widths.slice(0, i).reduce((a, b) => a + b, 0) + w / 2);
        const { s } = spread([0, L * Mm], []), state = steadyLine({ s, B: s.map(() => B), z: s.map(v => Math.max(0, z(v / Mm)) * Mm), H: s.map(v => H(v / Mm)) }, any), at = (a, q) => read(a, s, q * Mm);
        const pull = widths.map((w, i) => -G * Msun / Rsun ** 2 / (1 + z(x[i]) * Mm / Rsun) ** 2 * (z(x[i] + w / 2) - z(x[i] - w / 2)) / w), T = x.map(q => Math.max(2e4, at(state.T, q))), p = new Float64Array(n), fall = i => mp * pull[i] * widths[i] * Mm / (4 * k * T[i]), mid = n >> 1, profile = x.map(H);
        const m = mhd({ cells: [n], widths: [widths.map(w => w * Mm * across / u.length)], gravity: [-1e-9, 0, 0], boundary: ['foot'], eos: ideal({ T0: u.temperature }), radiation: { units: u, floor: 2e4, heating: { profile, axis: 0 } }, conduction: { units: u, coefficient: 1e-6, stages: 64, saturation: false } });
        for (let i = 0; i < m.weight[0].length; i++) m.weight[0][i] = pull[Math.min(Math.max(i - m.g[0], 0), n - 1)] * u.length / u.velocity ** 2 / across; // (the weight along the loop, cell by cell)
        p[mid] = share * at(state.p, x[mid]);
        for (let i = mid; i < n - 1; i++) p[i + 1] = p[i] * (1 + fall(i)) / (1 - fall(i + 1));
        for (let i = mid; i > 0; i--) p[i - 1] = p[i] * (1 - fall(i)) / (1 + fall(i - 1));
        m.set(X => { let q = 0; while (q < n - 1 && X * u.length / Mm / across > x[q] + widths[q] / 2) q++; return { rho: p[q] / (2 * k * T[q]) / 1e9, p: p[q] / u.pressure, vx: speed * across * Math.sqrt(5 / 3 * T[q] / 1e6) * Math.cos(Math.PI * x[q] / L), bx: B0 * across / u.field, by: B0 * Math.cos(slant * Math.PI / 180) / u.field }; });
        const over = () => { const n = m.value(m.rho, mid) * 1e9; return [n / at(state.n, x[mid]), m.eos.temperature(m.value(m.rho, mid), m.value(m.pr, mid)) / at(state.T, x[mid])]; }; // of the steady state's, at the top
        return { m, x, widths, state, at, mid, H, profile, over };
    };
    const until = (m, hours) => { while (m.time * u.time < hours * 3600 - 1e-3) m.step((hours * 3600 - m.time * u.time) / u.time); };
    const arch = L => x => L / Math.PI * Math.sin(Math.PI * Math.min(Math.max(x / L, 0), 1)), gentle = heating({ perFlux: 5e4, network: 3, within: 139, open: 490 }), all = { swell: Infinity, sag: 1 }, three = v => v.map(q => q.toFixed(3)).join(', ');
    const settled = [{ share: 1 / 3 }, { share: 3 }, { share: 1 / 3, slant: 30 }, { share: 1 / 3, B: 100 }, { more: 1.5, any: all }].map(options => { const l = loop({ L: 300, z: arch(300), law: gentle, ...options }); until(l.m, 16); return [...l.over(), l.m.value(l.m.vel[0], l.mid) * u.velocity / 1e5, l.state.flow * B0 / (l.at(l.state.n, l.x[l.mid]) * mp) / 1e5]; });
    console.log(`The foot of the corona: the enthalpy that goes up within ${(100 * part).toFixed(1)}% of the integral, the losses of the cell on it within ${(100 * sums).toFixed(1)}% of a sum, its pressure and its flux of mass within ${root.toExponential(1)} of bisection; loops of 300 Mm on cells of 8–15 Mm after 16 h, the density and the temperature at the top over those of the steady state: begun with 3 times the density ${three(settled[1].slice(0, 2))}, with 1/3 ${three(settled[0].slice(0, 2))}, so at 30° to the wall ${three(settled[2].slice(0, 2))}, heated as in 100 G ${three(settled[3].slice(0, 2))}, with 1.5 times the heat at one foot ${three(settled[4].slice(0, 2))}, the flow ${settled[4][2].toFixed(2)} km/s (${settled[4][3].toFixed(2)})`);
    const filled = [90, 30].map(slant => { const l = loop({ L: 300, z: arch(300), law: gentle, share: 0.1, slant }); until(l.m, 0.5); return l.over()[0]; }), thrown = [0.5, 1, 2].map(speed => { const l = loop({ L: 100, z: arch(100), law: gentle, B: 30, speed }); until(l.m, 8); return l.over()[0]; });
    const cooled = [0.125, 0].map(share => { const m = mhd({ cells: [12], extent: [4.8], gravity: [-27400 * u.length / u.velocity ** 2, 0, 0], boundary: [['foot', 'linetied']], eos: ideal({ T0: 1e6 }), share, radiation: { units: u, floor: 2e4 }, conduction: { units: u, coefficient: 1e-6, stages: 16, saturation: false } }), mass = () => m.total(c => m.rho[c]); m.set(x => { const p = 15 * Math.exp(-x / 18); return { rho: p / 3, p, bx: 60 / u.field }; }); const first = mass(); until(m, 0.38); return mass() / first; });
    console.log(`  a loop begun with a tenth of its density, after half an hour ${three(filled)} of it with the field at 90° and 30° to the wall; loops of 100 Mm set moving up at 0.5, 1 and 2 of their sound come back to ${three(thrown)}; a column cooling in 60 G for 0.38 h keeps ${cooled.map(v => v.toFixed(4)).join(' and ')} of its mass by the internal and by the total energy`);
    const column = (cells, H, saturation, more = {}) => mhd({ cells: [cells.length], widths: [cells.map(w => w / 10)], boundary: [['foot', 'linetied']], eos: ideal({ T0: 1e6 }), radiation: { units: u, floor: 2e4, heating: H }, conduction: { units: u, coefficient: 1e-6, stages: 64, saturation }, ...more }), flat = column(Array(8).fill(8.5), { rate: 9e16 * losses(1e6) }, false);
    flat.set(() => ({ rho: 0.3, p: 0.3, by: B0 / u.field }));
    until(flat, 2);
    const struck = (cells, saturation) => { // [the energy that it has gained over what it was given, its mean density], a minute after the start
        const heat = { rate: 1 }, m = column(cells, heat, saturation, { share: 0 }), wide = cells.reduce((a, b) => a + b, 0) / 10, energy = () => m.total(c => 1.5 * m.pr[c] + 0.5 * m.rho[c] * m.vel[0][c] ** 2);
        m.set(() => ({ rho: 0.3, p: 0.45, bx: 5 }));
        const first = energy();
        let given = 0;
        for (const end of [5, 60]) { heat.rate = end === 5 ? 1 : 0; while (m.time * u.time < end - 1e-6) given += heat.rate / u.rate * wide * m.step((end - m.time * u.time) / u.time); }
        return [(energy() - first) / given, m.total(c => m.rho[c]) / wide];
    }, blows = [struck([8.5, 9.35, 10.3, 11.3, 12.55], false), struck([8.5, 9.35, 10.3, 11.3, 12.55], true), struck(Array(26).fill(2), true)];
    console.log(`  a field in the wall under gas in balance: after 2 h ${(flat.eos.temperature(flat.value(flat.rho, 0), flat.value(flat.pr, 0)) / 1e6).toFixed(4)} MK (1); 1 erg cm⁻³ s⁻¹ for 5 s on cells of 8.5–12.5 Mm: a minute later ${blows[0][0].toFixed(3)} of the energy given, with a saturated flux ${blows[1][0].toFixed(3)} and ${blows[1][1].toFixed(2)}·10⁹ cm⁻³, on cells of 2 Mm ${blows[2][1].toFixed(2)}`);
    // the same lines by the hydrodynamics of stage 4, on 10 Mm of chromosphere: the temperature and the density cell by cell
    const strand = ({ L, z, wide }) => {
        const n = Math.round((L + 20) * 2), d = (L + 20) / n, x = Array.from({ length: n }, (_, i) => (i + 0.5) * d - 10), height = v => v < 0 ? v : v > L ? L - v : z(v), gravity = x.map(v => -G * Msun / Rsun ** 2 / (1 + Math.max(0, height(v)) * Mm / Rsun) ** 2 * (height(v + d / 2) - height(v - d / 2)) / d), T = x.map(v => v < 0 || v > L ? 2e4 : Math.max(2e4, wide.at(wide.state.T, v))), heat = Float64Array.from(x, wide.H);
        const line = thread({ ds: d * Mm, area: new Float64Array(n + 1).fill(1), gravity, heating: heat });
        line.set(hydrostatic({ ds: d * Mm, gravity }, T, wide.at(wide.state.p, L / 2), n >> 1), T);
        return { line, x, heat, until: hours => { while (line.time < hours * 3600 - 1e-6) line.step(hours * 3600 - line.time); line.primitives(); } };
    };
    const L = 350, dipped = x => { const a = Math.sin(Math.PI * Math.min(Math.max(x / L, 0), 1)); return 45 * (1 - (1 - a) ** 3) - 4 * Math.exp(-(((x - L / 2) / 40) ** 2)) * a; }, wide = loop({ L, z: dipped, law: heating({ perFlux: 8e4, network: 3, within: 20, open: 490 }) }), fine = strand({ L, z: dipped, wide }), cold = (T, x) => Math.min(...T.filter((_, i) => x[i] > 20 && x[i] < L - 20)) < 35000;
    let own = 0, other = 0;
    while (own < 8) { own += 1 / 6; until(wide.m, own); if (cold(wide.x.map((_, i) => wide.m.eos.temperature(wide.m.value(wide.m.rho, i), wide.m.value(wide.m.pr, i))), wide.x)) break; }
    while (other < 8) { other += 1 / 6; fine.until(other); if (cold([...fine.line.T], fine.x)) break; }
    const dark = loop({ L: 100, z: arch(100), law: gentle }), lit = strand({ L: 100, z: arch(100), wide: dark }), heats = [dark.profile.slice(), lit.heat.slice()], left = [[], []];
    const mean = [() => dark.x.reduce((sum, _, i) => sum + dark.m.value(dark.m.rho, i) * dark.widths[i], 0) / 100, () => lit.x.reduce((sum, v, i) => sum + (v > 5 && v < 95 ? lit.line.rho[i] / mp / 1e9 : 0), 0) / lit.x.filter(v => v > 5 && v < 95).length];
    until(dark.m, 1); lit.until(1);
    const first = mean.map(f => f());
    for (const [hour, on] of [[2, 0], [2.5, 0], [3, 0], [3.5, 1], [5, 1]]) { dark.profile.forEach((_, i) => { dark.profile[i] = on * heats[0][i]; }); lit.heat.forEach((_, i) => { lit.heat[i] = on * heats[1][i]; }); until(dark.m, hour); lit.until(hour); mean.forEach((f, q) => left[q].push(f() / first[q])); }
    console.log(`  a loop of 350 Mm with a dip, heated within 20 Mm of its feet: gas under 35 kK after ${own.toFixed(1)} h on cells of 8–16 Mm, after ${other.toFixed(1)} h by the hydrodynamics on 500 km; one of 100 Mm without heat from the first hour to the third, its density after 1, 1.5 and 2 h of that and 0.5 and 2 h after it: ${left[0].map(v => v.toFixed(2)).join(', ')}, by the hydrodynamics ${left[1].map(v => v.toFixed(2)).join(', ')}`);
}
