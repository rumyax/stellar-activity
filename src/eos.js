// Equations of state (stage 5, and later the threads of stage 4). The MHD core asks an equation of state for nothing but the
// pressure from the internal energy per volume, the internal energy from the pressure, the square of the sound speed, the
// temperature and (for radiation) the internal energy at a temperature, so that an ideal gas and partly ionized hydrogen with
// optically thick losses (to come) plug in alike. Each comes
// as JS functions and as WGSL source for the GPU. Units are the caller's; `T0` is the temperature of p = ρ = 1 in them.

const literal = x => (Number.isInteger(x) ? x.toFixed(1) : String(x)); // a WGSL f32 literal

// the ideal gas of adiabatic index γ
export const ideal = ({ gamma = 5 / 3, T0 = 1 } = {}) => ({
    name: `ideal gas, γ = ${+gamma.toFixed(4)}`,
    gamma,
    pressure: (rho, e) => (gamma - 1) * e,
    energy: (rho, p) => p / (gamma - 1),
    sound2: (rho, p) => gamma * p / rho,
    temperature: (rho, p) => T0 * p / rho,
    energyT: (rho, T) => rho * T / (T0 * (gamma - 1)),
    wgsl: `
fn eosPressure(rho: f32, e: f32) -> f32 { return ${literal(gamma - 1)} * e; }
fn eosEnergy(rho: f32, p: f32) -> f32 { return p / ${literal(gamma - 1)}; }
fn eosSound2(rho: f32, p: f32) -> f32 { return ${literal(gamma)} * p / rho; }
fn eosTemperature(rho: f32, p: f32) -> f32 { return ${literal(T0)} * p / rho; }
fn eosEnergyT(rho: f32, T: f32) -> f32 { return rho * T / ${literal(T0 * (gamma - 1))}; }
`,
});
