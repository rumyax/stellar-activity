import { readFileSync } from 'node:fs';
import { G, Lsun, Msun, Rsun, day } from './constants.js';

// A star for the activity models, built from the profile of a 1D stellar model (in data/): its size, gravity
// and light, its convective envelope with the convection in it, and its rotation. How active a star is goes with the Rossby
// number, the rotation period over the convective turnover time

// the value of key at r (in R) between the faces, linear; faces run outward
const at = (faces, key, r) => {
    let k = 1;
    while (k < faces.length - 1 && faces[k].r < r) k++;
    const a = faces[k - 1], b = faces[k], w = (r - a.r) / (b.r - a.r);
    return a[key] + (b[key] - a[key]) * Math.min(Math.max(w, 0), 1);
};

// Mixing length convection on the faces of the envelope. Radiation carries F ∇/∇rad of the total flux F, convection the rest,
// and the MLT velocity and flux (Kippenhahn et al. 2012, eqs. 7.6 and 7.7) give v³ = α ∇ad F_conv / 4ρ, with c_P T = P δ / ρ ∇ad.
// The photosphere, the last face, has only the state of the cell under it and is left out
const convection = ({ cell, face }, R, L, alpha, base) => {
    const faces = [];
    for (let k = 0; k < face.length - 1; k++) {
        const f = face[k];
        if (f.r < base || f.gradRad <= f.gradAd) continue;
        const r = f.r * R, rho = Math.sqrt(cell[k].rho * cell[k + 1].rho), T = Math.sqrt(cell[k].T * cell[k + 1].T);
        const flux = f.L * L / (4 * Math.PI * r * r), share = 1 - f.grad / f.gradRad; // of the flux carried by convection
        faces.push({ r: f.r, rho, T, hp: f.hp * R, share, v: Math.cbrt(alpha * f.gradAd * flux * share / (4 * rho)) });
    }
    return faces;
};

// the time to rise through the envelope, ∫ dr / v. Near the base v grows as (r − r_base)^⅓, so the gap from the base to the
// first face takes 3/2 of its width over the velocity there
const crossing = (faces, R, base) => {
    let t = 1.5 * (faces[0].r - base) * R / faces[0].v;
    for (let k = 1; k < faces.length; k++) t += 0.5 * (faces[k].r - faces[k - 1].r) * R * (1 / faces[k].v + 1 / faces[k - 1].v);
    return t;
};

// rotation: { A, B, C } of Ω = A + B sin²λ + C sin⁴λ in µrad/s (sidereal), frame: the sidereal period in days of the frame
// the maps turn with (the Sun: Carrington's 25.38 days)
export const loadStar = (file, { alpha, rotation: { A, B, C, frame } }) => {
    const profile = JSON.parse(readFileSync(file, 'utf8')), s = profile.summary;
    const M = s.M * Msun, R = s.R * Rsun, L = s.L * Lsun, g = G * M / (R * R);
    const zone = s.zones.find(z => z.r[1] > 0.999);
    if (!zone) throw new Error(`${file}: no convective envelope reaches the photosphere`);
    const base = zone.r[0], faces = convection(profile, R, L, alpha, base);

    // the local turnover time, α H_P / v half a mixing length above the base (Gilliland 1985, Kim & Demarque 1996), and the global one
    const hpBase = at(profile.face, 'hp', base) * R, local = base + 0.5 * alpha * hpBase / R;
    const tauLocal = alpha * at(faces, 'hp', local) / at(faces, 'v', local), tauGlobal = crossing(faces, R, base);

    const omega = latitude => 1e-6 * (A + B * Math.sin(latitude) ** 2 + C * Math.sin(latitude) ** 4); // rad/s
    const period = 2 * Math.PI / omega(0) / day; // days, of the equator

    return {
        age: profile.age, M, R, L, Teff: s.Teff, g,
        envelope: { base, depth: (1 - base) * R, mass: 1 - zone.q[0], hpBase, rhoBase: at(faces, 'rho', base), TBase: at(faces, 'T', base) },
        faces, local, tauLocal, tauGlobal,
        omega, period, frame: 2 * Math.PI / (frame * day), // rad/s of the frame
        rossby: { local: period * day / tauLocal, global: period * day / tauGlobal }
    };
};
