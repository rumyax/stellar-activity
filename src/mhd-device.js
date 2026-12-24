import { browser } from './browser.js';

// The MHD core on the GPU from Node (stage 5): mhd-gpu.js in a page of headless Chrome (browser.js). It starts from the state of
// an mhd.js core already set up — its grid, boundaries, limiter, equation of state and arrays — at its time (or `start`), runs on
// to a time, and hands the state back into that core's arrays, so that the JS core serves to set up, measure and check what the
// GPU computes
export const mhdDevice = async (m, { start = m.time } = {}) => {
    const page = await browser('src/mhd-gpu.html');
    const r = m.radiation, u = r?.units, heating = r?.heating ?? {}, maps = r && (heating.map || heating.added || r.losses);
    const config = { start, n: m.n, g: m.g, N: m.N, s: m.s, h: m.h, active: m.active, size: m.size, boundary: m.boundary, courant: m.courant, limiter: m.limiter, floor: m.floor, gravity: m.gravity, open: m.open, share: m.share,
        // radiation in code units: the losses' coefficient n_e n_H/ρ² over the rate unit (dt aside) and the heating rate over the rate
        // unit; heating maps, the added one's time and the share of the losses go as three arrays after the state (`maps`)
        radiation: r && { cooling: (u.ne ?? 1) * u.n0 ** 2 / u.rate, floor: r.floor ?? 2e4,
            heating: { rate: (heating.rate ?? 0) / u.rate, scale: heating.scale, axis: heating.axis, profile: heating.profile && Array.from(heating.profile, v => v / u.rate) },
            maps: maps ? { from: heating.added ? heating.added.from : null } : null },
        // conduction; TRAC with the bins of A_z the JS core fixed (from this state, if it has not yet), or one bin for a column
        conduction: m.conduction && { kappa: m.heat.kappa, T0: m.heat.T0, saturation: m.heat.saturation, csat: m.heat.csat, stages: m.conduction.stages,
            trac: m.trac && { fraction: m.trac.fraction, floor: m.trac.floor, ...(m.active[0] && m.active[1] ? (m.tracBins ?? (m.tracCutoff(), m.tracBins)) : { lo: 0, width: 1, count: 1 }) } },
        resistivity: m.ohm };
    // the GPU keeps the internal energy in place of the total: in single precision the difference of the total and the magnetic loses
    // the heat of a low-β plasma
    const center = (q, c) => m.active[q] ? 0.5 * (m.B[q][c] + m.B[q][Math.min(c + m.s[q], m.size - 1)]) : m.B[q][c];
    const rest = c => 0.5 * (m.mom[0][c] ** 2 + m.mom[1][c] ** 2 + m.mom[2][c] ** 2) / m.rho[c] + 0.5 * (center(0, c) ** 2 + center(1, c) ** 2 + center(2, c) ** 2);
    const state = [m.rho, ...m.mom, m.en.map((e, c) => m.rho[c] > 0 ? e - rest(c) : 0), ...m.B].map(a => Float32Array.from(a));
    const extra = maps ? [Float32Array.from(heating.map ?? new Float64Array(m.size), v => v / u.rate), Float32Array.from(heating.added?.map ?? new Float64Array(m.size), v => v / u.rate),
        Float32Array.from(r.losses ?? new Float64Array(m.size).fill(1))] : [];
    const { header } = await page.call({ task: 'init', config, eos: m.eos.wgsl }, [...state, ...extra]);
    let time = start;
    return {
        adapter: header.adapter,
        // on to the time `until`: { time, steps, seconds, stages (the mean RKL2 stages a step) }; a run whose state went non-finite or
        // whose time stopped throws, the page still there for `pull`
        run: async until => {
            const { header: r } = await page.call({ task: 'run', until });
            time = r.time;
            if (r.failed) throw new Error(`the GPU run failed: ${r.failed}`);
            return r;
        },
        // the state of the GPU into the arrays of the core, its primitives and cell field brought up to date
        pull: async () => {
            const { arrays } = await page.call({ task: 'state' });
            [m.rho, ...m.mom, m.en, ...m.B].forEach((a, q) => a.set(arrays[q]));
            for (let c = 0; c < m.size; c++) m.en[c] = m.rho[c] > 0 ? m.en[c] + rest(c) : 0;
            m.fill();
            m.primitives();
        },
        get time() { return time; },
        close: () => page.close(),
    };
};
