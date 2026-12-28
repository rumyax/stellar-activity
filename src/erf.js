// The error function, by Abramowitz & Stegun 7.1.26, to 1.5·10⁻⁷
export const erf = x => {
    const t = 1 / (1 + 0.3275911 * Math.abs(x)), y = 1 - ((((1.061405429 * t - 1.453152027) * t + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x);
    return x < 0 ? -y : y;
};
