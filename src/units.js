import { k, mp } from './constants.js';

// The units of the MHD core (stage 5): a length, a density and a temperature for fully ionized hydrogen with `helium` helium
// nuclei per hydrogen nucleus — 0, pure hydrogen (p = 2nkT); 0.1, as the corona is usually taken (ρ = 1.4 m_p n_H, p = 2.3 n_H kT,
// n_e = 1.2 n_H) — from which n₀, the hydrogen nuclei per cm³ in the unit of density, the pressure p₀ = (2 + 3y) n₀ k T₀, the
// velocity √(p₀/ρ₀), the time, the field √(4πp₀) (so that p_B = B²/2 in them), the rate of heating per volume p₀/t₀ and `ne`, the
// electrons per hydrogen nucleus, follow. With the ideal gas of eos.js at T0 = temperature, T = T0 p/ρ
export const units = ({ length = 1e8, density = 1e9 * mp, temperature = 1e6, helium = 0 } = {}) => {
    const n0 = density / ((1 + 4 * helium) * mp), pressure = (2 + 3 * helium) * n0 * k * temperature, velocity = Math.sqrt(pressure / density), time = length / velocity;
    return { length, density, temperature, helium, n0, ne: 1 + 2 * helium, pressure, velocity, time, field: Math.sqrt(4 * Math.PI * pressure), rate: pressure / time };
};
