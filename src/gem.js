import { mhd } from './mhd.js';

// The GEM reconnection challenge (Birn et al. 2001) in resistive MHD (stage 5d). A Harris sheet B_x = B₀ tanh(y/λ), λ = 0.5, of
// density n₀ sech²(y/λ) + 0.2 n₀ at a uniform temperature, its pressure B₀²/2 n/n₀ so that the total pressure is uniform, perturbed
// by the flux function ψ₀ cos(2πx/Lx) cos(πy/Ly), ψ₀ = 0.1, in a box Lx × Ly = 25.6 × 12.8 periodic in x between conducting walls
// at y = ±Ly/2; γ = 5/3. Units: B₀ = n₀ = 1, so the Alfvén speed is 1, lengths are in ion inertial lengths and times in inverse ion
// gyrofrequencies. The X line is at the center of the box, the O line of the island at its sides (x = ±Lx/2)
export const Lx = 25.6, Ly = 12.8, lambda = 0.5, psi0 = 0.1;

export const gem = ({ cells = [256, 128], resistivity = 0.005, ...options } = {}) => {
    const m = mhd({ cells, extent: [Lx, Ly], boundary: ['periodic', 'wall', 'periodic'], resistivity, ...options });
    const sheet = y => 1 / Math.cosh((y - Ly / 2) / lambda) ** 2;
    m.set((x, y) => ({ rho: sheet(y) + 0.2, p: 0.5 * (sheet(y) + 0.2) }),
        (x, y) => [0, 0, lambda * Math.log(Math.cosh((y - Ly / 2) / lambda)) + psi0 * Math.cos(2 * Math.PI * (x - Lx / 2) / Lx) * Math.cos(Math.PI * (y - Ly / 2) / Ly)]);
    return m;
};

// what the challenge compares and what checks the run: the reconnected flux Ψ, half the integral of |B_y| along the midplane;
// the flux function A_z at the X and O lines (Ψ = A_X − A_O), from the low wall where it stays zero (the wall has no tangential
// E), so that E_z = −∂A_z/∂t there; J_z at the X and O lines (edges of the grid, where the flow vanishes by symmetry and E_z is
// ηJ_z but for what the scheme adds); the mass, the energies and the largest field across the walls
export const measure = m => {
    const [nx, ny] = m.n, [hx, hy] = m.h, [gx, gy] = m.g, mid = gy + ny / 2, B = m.B;
    let flux = 0, wall = 0, aX = 0, aO = 0;
    for (let i = gx; i < gx + nx; i++) {
        flux += 0.5 * Math.abs(B[1][m.at(i, mid, 0)]) * hx;
        wall = Math.max(wall, Math.abs(B[1][m.at(i, gy, 0)]), Math.abs(B[1][m.at(i, gy + ny, 0)]));
    }
    for (let j = gy; j < mid; j++) { aX += B[0][m.at(gx + nx / 2, j, 0)] * hy; aO += B[0][m.at(gx, j, 0)] * hy; }
    // J_z on the edge at the low corner of cell (i, mid)
    const current = i => (B[1][m.at(i, mid, 0)] - B[1][m.at(i - 1, mid, 0)]) / hx - (B[0][m.at(i, mid, 0)] - B[0][m.at(i, mid - 1, 0)]) / hy;
    const kinetic = m.total(c => 0.5 * (m.mom[0][c] ** 2 + m.mom[1][c] ** 2 + m.mom[2][c] ** 2) / m.rho[c]);
    const magnetic = m.total(c => 0.5 * (m.cb[0][c] ** 2 + m.cb[1][c] ** 2 + m.cb[2][c] ** 2));
    return { time: m.time, flux, aX, aO, jX: current(gx + nx / 2), jO: current(gx), mass: m.total(c => m.rho[c]), energy: m.total(c => m.en[c]), kinetic, magnetic, wall };
};
