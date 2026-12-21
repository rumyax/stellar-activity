// The twist of emerging regions (stage 3): their footpoints are turned about the vertical for some days after they emerge, which
// injects magnetic helicity into the corona above them; counterclockwise seen from above gives negative helicity (a left-handed
// twist), the sign that most regions of the northern hemisphere carry and those of the southern the opposite (Pevtsov et al. 1995).
// A turn moves the horizontal vector potential of the photosphere by Θ ∇ψ, ψ = ∫ b ρ dρ for a patch of radial field b(ρ): a
// gradient, so the photospheric B_r stays as it is. For the Gaussian patches of the surface transport, ψ = Φ / 2πR² · (1 − e^(−ρ²/2w²)).
//
// turn: degrees over the whole twist; days: how long it takes; rule: the share of the regions with the sign of their hemisphere
export const twister = ({ ns, np, ds, dp, sFace, sinCell, dTheta }, { turn, days, rule }, R, rng) => {
    const thetaFace = Float64Array.from(sFace, Math.acos), sinFace = Float64Array.from(sFace, s => Math.sqrt(Math.max(1 - s * s, 0)));
    const jobs = [];

    // a region of the surface transport (with its poles and width) starts turning
    const add = region => {
        const sign = (region.latitude >= 0 ? 1 : -1) * (rng.uniform() < rule ? 1 : -1), rate = sign * turn * Math.PI / 180 / days;
        for (const pole of region.poles) {
            const th0 = Math.PI / 2 - pole.latitude, ph0 = pole.longitude, reach = 4 * region.width, scale = pole.sign * region.flux / (2 * Math.PI * R * R);
            const j0 = Math.max(0, thetaFace.findIndex(th => th > th0 - reach) - 1), j1 = Math.min(ns, thetaFace.findLastIndex(th => th < th0 + reach) + 1);
            const wide = Math.min(Math.PI, reach / Math.max(Math.sin(th0), 0.05)), k0 = Math.floor((ph0 - wide) / dp) - 1, k1 = Math.ceil((ph0 + wide) / dp) + 1;
            const columns = Math.min(k1 - k0 + 1, np), psi = new Float64Array((j1 - j0 + 1) * (columns + 1));
            for (let j = j0; j <= j1; j++) for (let c = 0; c <= columns; c++) { // ψ at the corners of the box
                const ph = (k0 + c) * dp, cos = Math.cos(thetaFace[j]) * Math.cos(th0) + Math.sin(thetaFace[j]) * Math.sin(th0) * Math.cos(ph - ph0);
                const rho = Math.acos(Math.min(Math.max(cos, -1), 1));
                psi[(j - j0) * (columns + 1) + c] = scale * (1 - Math.exp(-0.5 * (rho / region.width) ** 2));
            }
            jobs.push({ j0, j1, k0, columns, psi, rate, left: days });
        }
    };

    // the turns of dt days into the twist of the photospheric edges (θ edges ns × np, φ edges (ns + 1) × np)
    const step = (dt, twistT, twistP) => {
        for (let n = jobs.length - 1; n >= 0; n--) {
            const job = jobs[n], { j0, j1, k0, columns, psi } = job, angle = job.rate * Math.min(dt, job.left), w = columns + 1;
            for (let j = j0; j <= j1; j++) for (let c = 0; c < columns; c++) {
                const k = (((k0 + c) % np) + np) % np;
                if (j < j1 && j < ns) twistT[j * np + k] += angle * (psi[(j + 1 - j0) * w + c] - psi[(j - j0) * w + c]) / dTheta[j];
                if (j > 0 && j < ns) twistP[j * np + k] += angle * (psi[(j - j0) * w + c + 1] - psi[(j - j0) * w + c]) / (sinFace[j] * dp);
            }
            job.left -= dt;
            if (job.left <= 1e-9) jobs.splice(n, 1);
        }
    };

    return { add, step, active: () => jobs.length };
};
