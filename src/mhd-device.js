import { browser } from './browser.js';
import { shellLines } from './shell-lines.js';

// what the kernels that heat a shell along its lines are written for (shell-lines.js), in the units of the core; the tables of the
// fractional indices go to the page as an array
const linesOf = (m, { law, every, ...options }) => {
    const u = m.radiation.units, { perFlux, network, within, open, outward, follows } = law.numbers, tables = shellLines(m, options).tables, { base, far, step, most } = tables;
    const power = u.field / u.length / u.rate; // erg s⁻¹ Mx⁻¹ times G over cm, in the units of the rates
    return { base, far, step, most, every, fine: tables.fine, low: tables.low, per: tables.per, tables: tables.data.length,
        law: { perFlux: perFlux * power, network: network / u.field, within: within / u.length, open: open / u.length, outward: outward === null ? null : outward * power, follows } };
};

// What the shader is written for, and its numbers, from a core that is set up
export const configOf = (m, start = m.time) => {
    if (m.radiation?.heating?.lines && m.radiation.heating.added) throw new Error('a heating that follows the lines of a shell leaves no room on the GPU for one that is added');
    const r = m.radiation, u = r?.units, heating = r?.heating ?? {}, maps = r && (heating.map || heating.added || heating.lines || r.losses);
    // the measures of the stretched axes for every cell with its ghosts, one axis after another: [width, way from the middle of the cell
    // below, middle, one over the way between the middles of its neighbors]
    const stretched = [0, 1, 2].map(d => !!m.widths[d]), offset = [0, 0, 0], values = [];
    for (let d = 0; d < 3; d++) if (stretched[d]) {
        offset[d] = values.length / 4;
        m.wide[d].forEach((w, i) => { const below = m.wide[d][Math.max(i - 1, 0)], above = m.wide[d][i + 1] ?? w; values.push(w, 0.5 * (below + w), m.middle[d][i], 1 / (0.5 * below + w + 0.5 * above)); });
    }
    // and those of a shell, block after block for each axis (mhd-gpu.js, `block`)
    const ball = m.sphere, count = d => m.wide[d].length;
    if (ball) {
        values.length = 0;
        const along = (d, f) => { for (let i = 0; i < count(d); i++) values.push(...f(i)); }, first = d => i => { const w = m.wide[d][i], below = m.wide[d][Math.max(i - 1, 0)], above = m.wide[d][i + 1] ?? w; return [w, 0.5 * (below + w), m.middle[d][i], 1 / (0.5 * below + w + 0.5 * above)]; };
        const faces = (d, i, j) => [ball.net(d, 1, 0, i, j, 0, 0.5), ball.net(d, 1, 1, i, j, 0)]; // the mean and the difference of what the two faces weigh
        offset[0] = 0; along(0, first(0)); along(0, i => [...faces(0, i, 0), ball.turned(0, 0.5, -0.5, i, 0, 0), 1 / ball.arm[i]]); along(0, i => [ball.low[i], ball.high[i], ball.arm[i], m.weight[0][i]]); along(0, i => [1 / m.wide[0][i], 1 / ball.mean[i], m.pull[0][i], 0]);
        offset[1] = values.length / 4; along(1, first(1)); along(1, j => [...faces(1, 0, j).map(v => v * ball.arm[0]), ball.turned(1, 0.5, -0.5, 0, j, 0) * ball.arm[0], ball.turned(1, 1, 1, 0, j, 0) * ball.arm[0]]); along(1, j => [ball.from[j], ball.to[j], ball.sine[j], m.group[j]]); along(1, j => [ball.sin[j], ball.cos[j], ball.polar[j] ? 1 : 0, 1 / ball.sine[j]]);
        offset[2] = values.length / 4; along(2, first(2)); along(2, k => [Math.cos(m.middle[2][k]), Math.sin(m.middle[2][k]), 1 / m.wide[2][k], 0]);
    }
    const reservoir = e => { const r = m.reservoir, i0 = e ? m.g[0] + m.n[0] : m.g[0], out = Array.from({ length: m.g[0] }, (_, q) => m.middle[0][e ? i0 + q : i0 - q - 1]), at = x => [r.rho(x), r.p(x)]; return { wall: at(m.lows[0][i0]), beyond: out.map(at) }; };
    const sphere = ball && { poles: m.poles, rows: m.rings, rotation: m.rotation, edge: [m.weight[0][m.g[0]], m.weight[0][m.g[0] + m.n[0] - 1]], reservoir: m.reservoir ? [reservoir(0), reservoir(1)] : null };
    const metrics = values.length ? { stretched: ball ? [true, true, true] : stretched, offset, values, count: values.length / 4, edge: [0, 1, 2].map(d => [m.wide[d][m.g[d]], m.wide[d][m.g[d] + m.n[d] - 1]]) } : null;
    return { start, metrics, sphere, background: m.background && (m.background.faces ? 'faces' : m.background.wgsl), n: m.n, g: m.g, N: m.N, s: m.s, h: m.h, active: m.active, size: m.size, boundary: m.boundary, courant: m.courant, limiter: m.limiter, floor: m.floor, friction: m.friction, gravity: m.gravity, fall: m.fall, edges: [0, 1, 2].map(d => [m.middle[d][m.g[d]], m.middle[d][m.g[d] + m.n[d] - 1]]), open: m.open, share: m.share,
        // radiation in code units: the losses' coefficient n_e n_H/ρ² over the rate unit (dt aside) and the heating rate over the rate
        // unit; heating maps, the added one's time and the share of the losses go as three arrays after the state (`maps`)
        radiation: r && { cooling: (u.ne ?? 1) * u.n0 ** 2 / u.rate, floor: r.floor ?? 2e4,
            heating: { rate: (heating.rate ?? 0) / u.rate, scale: heating.scale, axis: heating.axis, profile: heating.profile && Array.from(heating.profile, v => v / u.rate) },
            maps: maps ? { from: heating.added ? heating.added.from : null } : null, lines: heating.lines ? linesOf(m, heating.lines) : null },
        // conduction; TRAC with the bins of A_z the JS core fixed (from this state, if it has not yet), or one bin for a column
        conduction: m.conduction && { kappa: m.heat.kappa, T0: m.heat.T0, saturation: m.heat.saturation, csat: m.heat.csat, reach: m.heat.reach, stages: m.conduction.stages,
            foot: m.foot && { ...m.foot, T1: m.foot.T / m.heat.T0, floor: (r?.floor ?? 2e4) / m.heat.T0 },
            trac: m.trac && { fraction: m.trac.fraction, floor: m.trac.floor, local: m.trac.local, ...(m.trac.local ? {} : m.active[0] && m.active[1] ? (m.tracBins ?? (m.tracCutoff(), m.tracBins)) : { lo: 0, width: 1, count: 1 }) } },
        resistivity: m.ohm, stiff: m.ohm.anomalous ? Math.max(m.etaMax, m.resistivityAt(start).stiff) : m.etaMax };
};

// The MHD core on the GPU from Node (stage 5): mhd-gpu.js in a page of headless Chrome (browser.js). It starts from the state of
// an mhd.js core already set up — its grid, boundaries, limiter, equation of state and arrays — at its time (or `start`), runs on
// to a time, and hands the state back into that core's arrays, so that the JS core serves to set up, measure and check what the
// GPU computes
export const mhdDevice = async (m, { start = m.time } = {}) => {
    const page = await browser('src/mhd-gpu.html'), config = configOf(m, start);
    const r = m.radiation, u = r?.units, heating = r?.heating ?? {}, maps = r && (heating.map || heating.added || heating.lines || r.losses);
    // the GPU keeps the internal energy in place of the total: in single precision the difference of the total and the magnetic loses
    // the heat of a low-β plasma
    const center = (q, c) => m.active[q] ? m.sphere && q === 0 ? m.sphere.inner[c % m.s[1]] * m.B[0][c] + m.sphere.outer[c % m.s[1]] * m.B[0][Math.min(c + 1, m.size - 1)] : 0.5 * (m.B[q][c] + m.B[q][Math.min(c + m.s[q], m.size - 1)]) : m.B[q][c];
    const rest = c => 0.5 * (m.mom[0][c] ** 2 + m.mom[1][c] ** 2 + m.mom[2][c] ** 2) / m.rho[c] + 0.5 * (center(0, c) ** 2 + center(1, c) ** 2 + center(2, c) ** 2);
    const state = () => [m.rho, ...m.mom, m.en.map((e, c) => m.rho[c] > 0 ? e - rest(c) : 0), ...m.B].map(a => Float32Array.from(a));
    // (with maps the heating goes as one, whatever it is given by: a rate, one with a scale, a profile)
    const along = c => { const d = heating.axis ?? 1, i = d === 0 ? c % m.s[1] : d === 1 ? Math.floor(c / m.s[1]) % (m.N[1] + 1) : Math.floor(c / m.s[2]); return heating.profile ? heating.profile[i - m.g[d]] ?? 0 : (heating.rate ?? 0) * (heating.scale > 0 ? Math.exp(-m.middle[d][i] / heating.scale) : 1); };
    const extra = maps ? [Float32Array.from(heating.map ?? Float64Array.from({ length: m.size }, (_, c) => along(c)), v => v / u.rate), Float32Array.from(heating.added?.map ?? new Float64Array(m.size), v => v / u.rate),
        Float32Array.from(r.losses ?? new Float64Array(m.size).fill(1))] : [];
    if (m.background?.faces) extra.push(...m.steady.normal, ...m.steady.center.map(a => Float32Array.from(a)));
    if (heating.lines) extra.push(shellLines(m, heating.lines).tables.data);
    const { header } = await page.call({ task: 'init', config, eos: m.eos.wgsl }, [...state(), ...extra]).catch(async error => { await page.close(); throw error; });
    let time = start;
    return {
        adapter: header.adapter,
        // on to the time `until`: { time, steps, seconds, stages (the mean stages of conduction a step), mended (the cells, stage by stage,
        // that needed the first order, since the start) }; a run whose state went non-finite or whose time stopped throws, the page
        // still there for `pull`. `more`: other than usual { batch, patience } (mhd-gpu.js)
        run: async (until, more = {}) => {
            const { header: r } = await page.call({ task: 'run', until, ...more });
            time = r.time;
            if (r.failed) throw new Error(`the GPU run failed: ${r.failed}`);
            return r;
        },
        // the state of the GPU into the arrays of the core, its primitives and cell field brought up to date. A state in which cells
        // hold no matter or no numbers throws and leaves the core as it was, unless the `wreck` itself is asked for: then it comes,
        // and with it what is broken: { count, box ([first, last] along each axis; null if nothing is), first (up to twenty cells) }
        pull: async ({ wreck = false } = {}) => {
            const { arrays } = await page.call({ task: 'state' }), broken = { count: 0, box: null, first: [] }, [gx, gy, gz] = m.g;
            for (let k = 0; k < m.n[2]; k++) for (let j = 0; j < m.n[1]; j++) for (let i = 0; i < m.n[0]; i++) { const c = m.at(gx + i, gy + j, gz + k); if (arrays[0][c] > 0 && arrays.every(a => Number.isFinite(a[c]))) continue; broken.count++; broken.box = [i, j, k].map((p, q) => broken.box ? [Math.min(broken.box[q][0], p), Math.max(broken.box[q][1], p)] : [p, p]); if (broken.first.length < 20) broken.first.push([i, j, k]); }
            if (broken.count && !wreck) throw new Error(`the GPU run failed: ${broken.count} cells without matter or numbers, the first at ${broken.first[0]}`);
            [m.rho, ...m.mom, m.en, ...m.B].forEach((a, q) => a.set(arrays[q]));
            for (let c = 0; c < m.size; c++) m.en[c] = m.rho[c] > 0 ? m.en[c] + rest(c) : 0;
            m.fill();
            m.primitives();
            return broken;
        },
        // the arrays of the core, changed since the last `pull`, to the GPU, which goes on from them at the time it has come to
        push: async () => { m.fill(); await page.call({ task: 'load' }, state()); },
        // the state of the GPU in the cells of a list alone: for each [ρ, ρv, e (internal), B on its low faces or at its center] and,
        // with resistivity, [E = ηJ on the edges along x, y and z at its low corner, η], as the last step had them, and in a plane
        // [∫E_z dt on the edge along z since the start]
        sample: async cells => {
            const { header, arrays: [values] = [] } = await page.call({ task: 'sample' }, [Float32Array.from(cells)]);
            if (header.failed) throw new Error(`the GPU run failed: ${header.failed}`);
            const per = values.length / cells.length;
            return Array.from({ length: cells.length }, (_, q) => values.subarray(per * q, per * (q + 1)));
        },
        // the heating of the cells as the GPU last made it for the lines of the field (erg cm⁻³ s⁻¹), into the map of the core too, and whether
        // these are closed (0), open (1) or have no foot (2): { map, open }
        heating: async () => { const { arrays: [map, open] } = await page.call({ task: 'heating' }), out = Float64Array.from(map, v => v * u.rate); if (heating.lines) heating.map = out; return { map: out, open }; },
        get time() { return time; },
        close: () => page.close(),
    };
};
