import { browser } from './browser.js';

// The MHD core on the GPU from Node (stage 5): mhd-gpu.js in a page of headless Chrome (browser.js). It starts from the state of
// an mhd.js core already set up — its grid, boundaries, limiter, equation of state and arrays — runs on to a time, and hands the
// state back into that core's arrays, so that the JS core serves to set up, measure and check what the GPU computes
export const mhdDevice = async (m, { start = 0 } = {}) => {
    const page = await browser('src/mhd-gpu.html');
    const config = { start, n: m.n, g: m.g, N: m.N, s: m.s, h: m.h, active: m.active, size: m.size, boundary: m.boundary, courant: m.courant, limiter: m.limiter, floor: m.floor, gravity: m.gravity, open: m.open,
        // radiation in code units: the losses' coefficient n₀²/rate (dt aside) and the heating rate over the rate unit
        radiation: m.radiation && { cooling: m.radiation.units.n0 ** 2 / m.radiation.units.rate, floor: m.radiation.floor ?? 2e4,
            heating: { ...m.radiation.heating, rate: (m.radiation.heating?.rate ?? 0) / m.radiation.units.rate,
                profile: m.radiation.heating?.profile && Array.from(m.radiation.heating.profile, v => v / m.radiation.units.rate) } },
        // conduction; TRAC with the bins of A_z the JS core fixed (from this state, if it has not yet), or one bin for a column
        conduction: m.conduction && { kappa: m.heat.kappa, T0: m.heat.T0, saturation: m.heat.saturation, csat: m.heat.csat, stages: m.conduction.stages,
            trac: m.trac && { fraction: m.trac.fraction, floor: m.trac.floor, ...(m.active[0] && m.active[1] ? (m.tracBins ?? (m.tracCutoff(), m.tracBins)) : { lo: 0, width: 1, count: 1 }) } },
        resistivity: m.ohm };
    const { header } = await page.call({ task: 'init', config, eos: m.eos.wgsl }, [m.rho, ...m.mom, m.en, ...m.B].map(a => Float32Array.from(a)));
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
            m.fill();
            m.primitives();
        },
        get time() { return time; },
        close: () => page.close(),
    };
};
