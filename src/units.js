import { k, mp } from './constants.js';

// The units of the MHD core (stage 5): a length, a density and a temperature for fully ionized hydrogen (p = 2nkT), from which the
// pressure p₀ = 2(ρ₀/m_p)kT₀, the velocity √(p₀/ρ₀), the time, the field √(4πp₀) (so that p_B = B²/2 in them) and the rate of
// heating per volume p₀/t₀ follow. With the ideal gas of eos.js at T0 = temperature, T = T0 p/ρ
export const units = ({ length = 1e8, density = 1e9 * mp, temperature = 1e6 } = {}) => {
    const n0 = density / mp, pressure = 2 * n0 * k * temperature, velocity = Math.sqrt(pressure / density), time = length / velocity;
    return { length, density, temperature, n0, pressure, velocity, time, field: Math.sqrt(4 * Math.PI * pressure), rate: pressure / time };
};
