import { readFileSync } from 'node:fs';

// A saved state of the MHD core (state.bin: ρ, ρv, E and B of every cell with its ghosts, float32; state.json beside it: the time,
// the cells and the ghosts) back into a core of the same cells, to carry a run on. It may have been written with other ghosts on
// each side than the core has, by lines (two) or by quartics (three): the cells and the faces of the grid are taken one by one and
// the ghosts filled anew. The first states did not say how many they had; their length tells
export const restore = (m, file) => {
    const { cells, ghosts } = JSON.parse(readFileSync(file.replace(/bin$/, 'json'), 'utf8')), bytes = readFileSync(file), all = new Float32Array(bytes.buffer, bytes.byteOffset, bytes.byteLength / 4), arrays = [m.rho, ...m.mom, m.en, ...m.B];
    const layout = g => { const N = m.n.map((n, d) => n + 2 * g[d]), s = [1, N[0] + 1, (N[0] + 1) * (N[1] + 1)]; return { g, s, size: s[2] * (N[2] + 1) }; };
    const saved = (ghosts ? [ghosts] : [2, 3].map(q => m.active.map(a => a ? q : 0))).map(layout).find(({ size }) => all.length === arrays.length * size);
    if (!saved || cells && cells.some((n, d) => n !== m.n[d])) throw new Error(`${file} holds no state of ${m.n.join(' × ')} cells`);
    const { g, s, size } = saved, [nx, ny, nz] = m.n.map((n, d) => n + (m.active[d] ? 1 : 0)); // with the high faces of the last cells
    for (let k = 0; k < nz; k++) for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
        const c = m.at(i + m.g[0], j + m.g[1], k + m.g[2]), from = i + g[0] + s[1] * (j + g[1]) + s[2] * (k + g[2]);
        arrays.forEach((a, q) => { a[c] = all[q * size + from]; });
        if (i < m.n[0] && j < m.n[1] && k < m.n[2] && !(m.rho[c] > 0 && arrays.every(a => Number.isFinite(a[c])))) throw new Error(`${file} holds a broken state (cell ${i}, ${j}, ${k}); the snapshot before it is in ${file.replace(/state\.bin$/, 'state-previous.bin')}`);
    }
    m.fill();
    m.primitives();
};

// where to look when a run has broken down and every cell still holds matter and numbers: the cells that hold the step down the most,
// by the fastest wave across them, the worst first: [{ cell: [i, j, k], n (cm⁻³), T (K), v (km/s), B (G) }], u the units
export const quickest = (m, u, count = 8) => {
    const worst = [], arrays = [m.rho, ...m.mom, m.en, ...m.B];
    for (let k = 0; k < m.n[2]; k++) for (let j = 0; j < m.n[1]; j++) for (let i = 0; i < m.n[0]; i++) {
        const cell = [i, j, k], c = m.at(...cell.map((q, d) => m.g[d] + q));
        if (arrays.some(a => !Number.isFinite(a[c]))) continue;
        const b2 = m.cb[0][c] ** 2 + m.cb[1][c] ** 2 + m.cb[2][c] ** 2, wave = Math.sqrt(m.eos.sound2(m.rho[c], m.pr[c]) + b2 / m.rho[c]), rate = Math.max(...[0, 1, 2].filter(d => m.active[d]).map(d => (Math.abs(m.vel[d][c]) + wave) / m.wide[d][m.g[d] + cell[d]]));
        if (worst.length === count && rate <= worst.at(-1).rate) continue;
        worst.push({ rate, cell, n: m.rho[c] * u.n0, T: m.eos.temperature(m.rho[c], m.pr[c]), v: [0, 1, 2].map(d => m.vel[d][c] * u.velocity / 1e5), B: Math.sqrt(b2) * u.field });
        worst.sort((a, b) => b.rate - a.rate); worst.length = Math.min(worst.length, count);
    }
    return worst.map(({ rate, ...rest }) => rest);
};
