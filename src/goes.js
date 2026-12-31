// GOES's two X-ray channels, 1–8 Å and 0.5–4 Å, and what they read of an emission measure: lines, recombination and free–free emission
// together, of a thin plasma in ionization equilibrium with photospheric abundances, near which 21 large flares were found (Warren
// 2014; by coronal abundances it would be 1.8–2.6 times as much at 5–20 MK). The numbers are SolarSoft's for GOES 15
// (goes_get_chianti_em.pro and goes_get_chianti_temp.pro, by CHIANTI 10.0.1, after White, Thomas & Schwartz 2005), every other one of
// them: the flux at Earth in the long channel (W m⁻²) of 10⁵⁵ cm⁻³, and the short one over it, at log₁₀ T(MK) = 0, 0.04 … 2. They are
// true fluxes: the classes that NOAA gave by GOES 8–15 took 0.7 of them. Between the points the logarithms run straight, within 1.4% of
// the values left out over 2 MK; under 1 MK there is next to nothing, over 100 MK the last value is kept
const long = [
    0.0000385, 0.000118, 0.000333, 0.000859, 0.00204, 0.0045, 0.00944, 0.0189, 0.036, 0.0651, 0.111, 0.18, 0.277, 0.412, 0.593,
    0.832, 1.14, 1.52, 1.99, 2.55, 3.21, 3.97, 4.82, 5.75, 6.78, 7.89, 9.08, 10.3, 11.6, 13, 14.3, 15.8, 17.3, 19, 20.8, 22.7,
    24.8, 27.1, 29.4, 31.9, 34.4, 37, 39.6, 42.2, 44.7, 47.1, 49.4, 51.6, 53.6, 55.5, 57.2
], ratio = [
    0.00000358, 0.00000843, 0.0000185, 0.000039, 0.0000795, 0.000157, 0.000294, 0.000518, 0.000861, 0.00138, 0.00215, 0.00327,
    0.00482, 0.00681, 0.00929, 0.0124, 0.0162, 0.0207, 0.0262, 0.0328, 0.0407, 0.0499, 0.0609, 0.0738, 0.0888, 0.106, 0.127,
    0.151, 0.18, 0.214, 0.252, 0.292, 0.334, 0.377, 0.419, 0.46, 0.5, 0.538, 0.575, 0.611, 0.644, 0.677, 0.707, 0.736, 0.763,
    0.789, 0.813, 0.836, 0.857, 0.878, 0.897
], short = long.map((v, i) => v * ratio[i]);
const around = 4 * Math.PI * 1.496e13 ** 2 * 1e3 * 1e-55; // a flux at Earth (W m⁻²) of 10⁵⁵ cm⁻³ into the light given off all around by 1 (erg s⁻¹)
const read = (table, T) => {
    if (!(T >= 1e6)) return 0;
    const x = Math.min((Math.log10(T) - 6) / 0.04, table.length - 1), k = Math.min(Math.floor(x), table.length - 2);
    return Math.exp(Math.log(table[k]) + (x - k) * Math.log(table[k + 1] / table[k])) * around;
};
// the two channels per unit of emission measure (erg s⁻¹ cm³, as if the light went out evenly all around) at a temperature (K)
export const goes = T => [read(long, T), read(short, T)];
// the same by the free–free emission of hydrogen alone, as in the syntheses of Ruan et al. (2020) and Druett et al. (2024), to compare
// with them: the spectrum 6.8·10⁻³⁸ n_e n_i T^{−1/2} e^{−hν/kT} ḡ per Hz (Rybicki & Lightman 1979, 5.14b) integrated over the band,
// 1.42·10⁻²⁷ ḡ √T n² (e^{−ε₁/kT} − e^{−ε₂/kT}), with a Gaunt factor ḡ = 1.2
const keV = 8.617333e-8, bands = [[1.55, 12.4], [3.1, 24.8]]; // kT in keV per K; the channels in keV
export const continuum = T => bands.map(([e1, e2]) => 1.42e-27 * 1.2 * Math.sqrt(T) * (Math.exp(-e1 / (keV * T)) - Math.exp(-e2 / (keV * T))));
// the temperature an isothermal plasma needs to give the ratio short/long of the two channels
export const goesTemperature = (short, long, response = goes) => {
    if (!(short > 0 && long > 0)) return 0;
    let lo = 1e6, hi = 1e8;
    for (let it = 0; it < 60; it++) { const mid = Math.sqrt(lo * hi), [l, s] = response(mid); if (s / l < short / long) lo = mid; else hi = mid; }
    return Math.sqrt(lo * hi);
};
export const goesClass = flux => { const letters = [['X', 1e-4], ['M', 1e-5], ['C', 1e-6], ['B', 1e-7], ['A', 1e-8]], [letter, base] = letters.find(([, v]) => flux >= v) ?? ['A', 1e-8]; return `${letter}${(flux / base).toFixed(1)}`; };

// the distribution of the emission measure over temperature that the runs keep: log₁₀ T from 4 to 8, the ends gathering what lies
// beyond; from it the response of any instrument gives its flux later
export const demBins = { lo: 4, width: 0.05, count: 80 };
export const demBin = T => Math.min(demBins.count - 1, Math.max(0, Math.floor((Math.log10(T) - demBins.lo) / demBins.width)));
const fold = (dem, response) => dem.reduce((sum, em, b) => { if (!em) return sum; const [l, s] = response(10 ** (demBins.lo + (b + 0.5) * demBins.width)); return [sum[0] + em * l, sum[1] + em * s]; }, [0, 0]);
// what the channels read of a sample of a run → { long, short (erg s⁻¹, or per cm of depth), goesT (K, by their ratio) }: by its `goes`, or,
// for runs before 31 December 2026, which summed the free–free emission alone, by its distribution over temperature; and the same by the
// continuum alone. A sample without a distribution, as the first runs of 22 December 2026 left them, keeps for both what it has, the latter
const reading = ([long, short], response) => ({ long, short, goesT: goesTemperature(short, long, response) }), own = ({ long, short, goesT }) => ({ long, short, goesT });
export const xrays = s => s.goes ? reading(s.goes, goes) : s.dem ? reading(fold(s.dem, goes), goes) : own(s);
export const xraysContinuum = s => s.dem ? reading(fold(s.dem, continuum), continuum) : own(s);
