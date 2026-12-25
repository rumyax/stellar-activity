// The MHD core on the GPU (stage 5): mhd.js kernel for kernel in WGSL, single precision, run through WebGPU in a page of headless
// Chrome driven by mhd-device.js. The shader is written for the grid it gets: its active directions, boundaries, limiter and
// equation of state (WGSL from eos.js) are spliced in. All variables of a kind share a buffer (U: ρ, ρv, e, B; U0 its copy at the
// start of a step; W: v, p and the cell field, then the internal energy per mass that crosses each face, e by its own equation
// and the marks of `watch`; F: the fluxes of each direction and the velocity at each face; E: the edge EMFs), so that no kernel
// binds more than eight; the measures of stretched axes come in a uniform buffer, a background field is worked out in place. The
// state holds the internal energy e and not the total, which a stage makes up from it: in single precision the difference of the
// total and the magnetic energy would lose the heat of a low-β plasma. The step is found on the GPU (the fastest signal by an
// atomic maximum) and nothing comes back until a run ends. Tasks from Node: init (the grid and the state), run (on to a time),
// state (U back), sample (U in some cells), close

const decode = buffer => {
    const view = new DataView(buffer), length = view.getUint32(0, true), header = JSON.parse(new TextDecoder().decode(new Uint8Array(buffer, 4, length)));
    let offset = 4 + length;
    const arrays = header.arrays.map(n => { const a = new Float32Array(buffer.slice(offset, offset + 4 * n)); offset += 4 * n; return a; });
    return { header, arrays };
};
const encode = (header, arrays = []) => {
    const json = new TextEncoder().encode(JSON.stringify({ ...header, arrays: arrays.map(a => a.length) })), head = new Uint8Array(4);
    new DataView(head.buffer).setUint32(0, json.length, true);
    return new Blob([head, json, ...arrays]);
};
const send = (header, arrays) => fetch('/result', { method: 'POST', body: encode(header, arrays) });

const f = x => (Number.isInteger(x) ? x.toFixed(1) : String(x)); // a WGSL f32 literal
const stratified = kind => kind === 'hydrostatic' || kind === 'linetied' || kind === 'open'; // the atmosphere continued in balance
const conducting = kind => kind === 'wall' || kind === 'linetied'; // no tangential E on it
// WGSL that zeroes `name` on an edge lying in a conducting end of axis d (index i along d: g at the low end, g + n at the high end)
const onConductor = (kinds, d, i, g, n, name) => {
    const [low, high] = Array.isArray(kinds) ? kinds : [kinds, kinds], at = [...(conducting(low) ? [`i == ${g}`] : []), ...(conducting(high) ? [`i == ${g} + ${n}`] : [])];
    return at.length ? `    { let i = ${i}; if (${at.join(' || ')}) { ${name} = 0.0; } } // no tangential E on a conductor\n` : '';
};

// the WGSL of a grid: active [bool × 3], boundary ['periodic' | 'outflow' | 'wall' | 'hydrostatic' × 3], limiter 'mc' | 'vanLeer',
// eos (WGSL source)
export const source = ({ active, boundary, limiter, eos, gravity = [0, 0, 0], fall = 0, edges = null, radiation = null, conduction = null, resistivity = 0, open = null, share = 0.125, metrics = null, background = null, alfven = 0, friction = null }) => {
    const dirs = [0, 1, 2].filter(d => active[d]), S = ['1', 'P.sy', 'P.sz'], n = ['P.nx', 'P.ny', 'P.nz'], g = ['P.gx', 'P.gy', 'P.gz'], N = ['P.Nx', 'P.Ny', 'P.Nz'], h = ['P.hx', 'P.hy', 'P.hz'];
    const lim = limiter === 'mc'
        ? 'fn limit(a: f32, b: f32) -> f32 { if (a * b <= 0.0) { return 0.0; } return sign(a) * min(min(2.0 * abs(a), 2.0 * abs(b)), 0.5 * abs(a + b)); }'
        : 'fn limit(a: f32, b: f32) -> f32 { if (a * b <= 0.0) { return 0.0; } return 2.0 * a * b / (a + b); }';
    // the measures of the grid at the cell c: of an axis of equal cells constants, of a stretched one read from G by the index
    // along it, (the width of the cell, the way to its middle from that of the cell below, its middle, one over the way between
    // the middles of its two neighbors); `grid` reads them in a kernel, once it has c, into g0, g1 and g2, their indices into i0,
    // i1 and i2
    const stretched = metrics?.stretched ?? [false, false, false], index = ['c % P.sy', '(c / P.sy) % (P.Ny + 1)', 'c / P.sz'];
    const measure = (d, i) => `G.v[${metrics.offset[d]} + ${i}]`;
    const grid = dirs.filter(d => stretched[d]).map(d => `    let i${d} = ${index[d]}; let g${d} = ${measure(d, `i${d}`)};\n`).join('');
    const wide = d => stretched[d] ? `g${d}.x` : h[d], gap = d => stretched[d] ? `g${d}.y` : h[d], central = d => stretched[d] ? `g${d}.w` : `(0.5 / ${h[d]})`;
    const middle = d => stretched[d] ? `g${d}.z` : `((f32(${index[d]} - ${g[d]}) + 0.5) * ${h[d]})`;
    // a background field split off the state (as mhd.js): at the middle of a cell and of the face below it, worked out where it
    // is needed
    const width = (d, i) => stretched[d] ? `${measure(d, i)}.x` : h[d], center = (d, i) => stretched[d] ? `${measure(d, i)}.z` : `((f32(${i} - ${g[d]}) + 0.5) * ${h[d]})`;
    const places = background ? `${background}
fn place(c: i32) -> vec3<i32> { return vec3<i32>(c % P.sy, (c / P.sy) % (P.Ny + 1), c / P.sz); }
fn behind(c: i32) -> vec3<f32> { let i = place(c); return background(vec3<f32>(${[0, 1, 2].map(d => center(d, `i[${d}]`)).join(', ')})); }
${dirs.map(d => `fn behindFace${d}(c: i32) -> vec3<f32> { let i = place(c); return background(vec3<f32>(${[0, 1, 2].map(q => q === d ? `${center(q, `i[${q}]`)} - 0.5 * ${width(q, `i[${q}]`)}` : center(q, `i[${q}]`)).join(', ')})); }`).join('\n')}` : '';
    // gravity in the i-th cell along d: uniform, or falling with the height, the ghosts' that of the last cell
    const weight = (d, i) => fall && gravity[d] ? `(${f(gravity[d])} / sq(1.0 + clamp(${center(d, i)}, ${f(edges[d][0])}, ${f(edges[d][1])}) / ${f(fall)}))` : f(gravity[d]);
    const axes = { S, g, n, h, stretched, index, measure, grid, wide, gap, central, middle, background };
    // the linear index of an invocation over a range [lo, lo + ext) per axis, or −1 past its end
    const range = (name, lo, ext) => `
fn ${name}(id: vec3<u32>) -> i32 {
    let q = i32(id.x) + i32(id.y) * 4194240;
    let ex = ${ext[0]}; let ey = ${ext[1]}; let ez = ${ext[2]};
    if (q >= ex * ey * ez) { return -1; }
    return (${lo[0]} + q % ex) + P.sy * (${lo[1]} + (q / ex) % ey) + P.sz * (${lo[2]} + q / (ex * ey));
}`;
    const inner = [0, 1, 2].map(d => [g[d], n[d]]);
    const ranges = [range('innerIndex', inner.map(r => r[0]), inner.map(r => r[1])), range('ringIndex', [0, 1, 2].map(q => active[q] ? `${g[q]} - 1` : '0'), [0, 1, 2].map(q => active[q] ? `${n[q]} + 2` : '1'))]; // (the cells; with a ring of ghosts)
    for (const d of dirs) {
        const lo = [0, 1, 2].map(q => q === d ? g[q] : active[q] ? `${g[q]} - 1` : '0'), ext = [0, 1, 2].map(q => q === d ? `${n[q]} + 1` : active[q] ? `${n[q]} + 2` : '1');
        ranges.push(range(`fluxIndex${d}`, lo, ext));
        ranges.push(range(`faceIndex${d}`, inner.map((r, q) => r[0]), inner.map((r, q) => q === d ? `${r[1]} + 1` : r[1])));
    }
    for (let e = 0; e < 3; e++) {
        const a = (e + 1) % 3, b = (e + 2) % 3;
        if (!active[a] || !active[b]) continue;
        ranges.push(range(`edgeIndex${e}`, inner.map(r => r[0]), inner.map((r, q) => q === a || q === b ? `${r[1]} + 1` : r[1])));
    }

    const flux = d => {
        const t1 = (d + 1) % 3, t2 = (d + 2) % 3, more = background ? ', b0' : '', normal = background ? ` + b0[${d}]` : '';
        return `
fn state${d}(c: i32${background ? ', b0: vec3<f32>' : ''}) -> array<f32, 7> {
    let s = P.size;
    return array<f32, 7>(U[c], W[${d} * s + c], W[${t1} * s + c], W[${t2} * s + c], W[3 * s + c], W[${4 + t1} * s + c]${background ? ` + b0[${t1}]` : ''}, W[${4 + t2} * s + c]${background ? ` + b0[${t2}]` : ''});
}
fn side${d}(c: i32, high: bool${background ? ', b0: vec3<f32>' : ''}) -> array<f32, 7> {
    let sd = ${S[d]};
    var wm = state${d}(c - sd${more}); var w0 = state${d}(c${more}); var wp = state${d}(c + sd${more}); var w: array<f32, 7>;
    let half = select(-0.5, 0.5, high);
    for (var q = 0; q < 7; q++) { w[q] = w0[q] + half * limit(w0[q] - wm[q], wp[q] - w0[q]); }
    let v = -0.5 * limit(w0[1] - wm[1], wp[1] - w0[1]); let pressed = push(w0);
    if (v > 0.0 && pressed > 1.001 * max(push(wm), push(wp))) { // no slope in v_n that would hold the cell in (as mhd.js, held)
        let s = P.size; let bn = ${4 + d} * s + c;
        let cf = max(max(fastSpeed(wm[0], wm[4], W[bn - sd]${normal}, wm[5], wm[6]), fastSpeed(w0[0], w0[4], W[bn]${normal}, w0[5], w0[6])), fastSpeed(wp[0], wp[4], W[bn + sd]${normal}, wp[5], wp[6]));
        if (2.0 * w0[0] * v * (v + cf) > pressed) { w[1] = w0[1]; }
    }
${gravity[d] ? `${stretched[d] || fall ? `    let at = ${index[d]}; let gh = ${weight(d, 'at')} * ${width(d, 'at')};
    let up = wp[4] - w0[4] - (w0[0] * gh + wp[0] * ${weight(d, '(at + 1)')} * ${width(d, 'at + 1')}) / 2.0; let down = wm[4] - w0[4] + (wm[0] * ${weight(d, '(at - 1)')} * ${width(d, 'at - 1')} + w0[0] * gh) / 2.0;`
        : `    let gh = ${f(gravity[d])} * ${h[d]};
    let up = wp[4] - w0[4] - (w0[0] + wp[0]) * gh / 2.0; let down = wm[4] - w0[4] + (wm[0] + w0[0]) * gh / 2.0;`}
    w[4] = w0[4] + half * (w0[0] * gh + limit(-down, up));` : ''}
    if (!(w[0] > 0.0 && w[4] > 0.0)) { w = w0; }
    return w;
}
@compute @workgroup_size(64)
fn flux${d}(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = fluxIndex${d}(id);
    if (c < 0) { return; }
    let sd = ${S[d]}; let s = P.size; let base = ${d * 8} * s;
    ${background ? `let b0 = behindFace${d}(c);
    ` : ''}let l = side${d}(c - sd, true${more}); let r = side${d}(c, false${more}); ${background ? 'var' : 'let'} out = hlld(l, r, U[${5 + d} * s + c]${normal});${background ? `
    // less the stress of the background alone, whose divergence is zero, and the work on it, E × B₀ (as mhd.js)
    out[1] -= 0.5 * (b0[${t1}] * b0[${t1}] + b0[${t2}] * b0[${t2}] - b0[${d}] * b0[${d}]); out[2] += b0[${d}] * b0[${t1}]; out[3] += b0[${d}] * b0[${t2}];
    out[4] -= out[5] * b0[${t1}] + out[6] * b0[${t2}];` : ''}
    F[base + c] = out[0]; F[base + ${1 + d} * s + c] = out[1]; F[base + ${1 + t1} * s + c] = out[2]; F[base + ${1 + t2} * s + c] = out[3];
    F[base + 4 * s + c] = out[4]; F[base + ${5 + t1} * s + c] = out[5]; F[base + ${5 + t2} * s + c] = out[6]; F[base + ${5 + d} * s + c] = out[7];
    if (out[0] > 0.0) { W[${7 + d} * s + c] = eosEnergy(l[0], l[4]) / l[0]; } else { W[${7 + d} * s + c] = eosEnergy(r[0], r[4]) / r[0]; }
}`;
    };

    const emf = e => {
        const a = (e + 1) % 3, b = (e + 2) % 3;
        if (!active[a] || !active[b]) return '';
        return `
fn center${e}(c: i32) -> f32 { let s = P.size;${background ? ' let b0 = behind(c);' : ''} return -(W[${a} * s + c] * ${background ? `(W[${4 + b} * s + c] + b0[${b}])` : `W[${4 + b} * s + c]`} - W[${b} * s + c] * ${background ? `(W[${4 + a} * s + c] + b0[${a}])` : `W[${4 + a} * s + c]`}); }
@compute @workgroup_size(64)
fn emf${e}(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = edgeIndex${e}(id);
    if (c < 0) { return; }
${grid}    let s = P.size; let sa = ${S[a]}; let sb = ${S[b]}; let ha = ${wide(a)}; let hb = ${wide(b)};
    let fa = ${a * 8} * s; let fb = ${b * 8} * s;
    let ea1 = -F[fa + ${5 + b} * s + c]; let ea0 = -F[fa + ${5 + b} * s + c - sb];
    let eb1 = F[fb + ${5 + a} * s + c]; let eb0 = F[fb + ${5 + a} * s + c - sa];
    let e00 = center${e}(c - sa - sb); let e01 = center${e}(c - sb); let e10 = center${e}(c - sa); let e11 = center${e}(c); // of the cells around the edge
    let dbHigh = upwind(F[fa + c], U[c - sa] + U[c], ha, 2.0 * (e10 - eb0) / hb, 2.0 * (e11 - eb1) / hb);
    let dbLow = upwind(F[fa + c - sb], U[c - sb - sa] + U[c - sb], ha, 2.0 * (eb0 - e00) / hb, 2.0 * (eb1 - e01) / hb);
    let daHigh = upwind(F[fb + c], U[c - sb] + U[c], hb, 2.0 * (e01 - ea0) / ha, 2.0 * (e11 - ea1) / ha);
    let daLow = upwind(F[fb + c - sa], U[c - sa - sb] + U[c - sa], hb, 2.0 * (ea0 - e00) / ha, 2.0 * (ea1 - e10) / ha);
    var emf = 0.25 * (ea1 + ea0 + eb1 + eb0) + hb / 8.0 * (dbLow - dbHigh) + ha / 8.0 * (daLow - daHigh);
${[a, b].map(d => onConductor(boundary[d], d, index[d], g[d], n[d], 'emf')).join('')}
    E[${e} * s + c] = emf;
}`;
    };

    // the ghosts of one end of axis d: periodic copies, a mirror for a wall, the nearest cell and face otherwise; then, for the
    // stratified kinds, the atmosphere continued in balance at the temperature (p/ρ) of the last active cell, the velocity of the
    // mirror cell with its normal part reversed (hydrostatic) or all of it (linetied), or that of the last cell (open)
    const ghosts = d => {
        const [a, b] = [0, 1, 2].filter(q => q !== d), [low, high] = Array.isArray(boundary[d]) ? boundary[d] : [boundary[d], boundary[d]], periodic = low === 'periodic';
        const cellArrays = [0, 1, 2, 3, 4, ...[0, 1, 2].filter(q => q !== d).map(q => 5 + q)];
        const end = (side, kind) => {
            const lo = side < 0, cell = lo ? 'lo' : 'hi', face = lo ? 'lo' : 'top', wall = kind === 'wall';
            const from = periodic ? (lo ? 'lo + nd * sd' : 'hi - nd * sd') : wall ? (lo ? 'base + (2 * gd - 1 - q) * sd' : 'base + (gd + nd - 1 - q) * sd') : (lo ? 'base + gd * sd' : 'base + (gd + nd - 1) * sd');
            const fromFace = periodic ? (lo ? 'lo + nd * sd' : 'top - nd * sd') : wall ? (lo ? 'base + (2 * gd - q) * sd' : 'base + (gd + nd - 1 - q) * sd') : (lo ? 'base + gd * sd' : 'base + (gd + nd) * sd');
            return `    {
        let origin = ${from}; // ('from' is reserved in WGSL)
${cellArrays.map(v => `        U[${v} * s + ${cell}] = ${wall && v === 1 + d ? '-' : ''}U[${v} * s + origin];`).join('\n')}
        U[${5 + d} * s + ${face}] = ${wall ? '-' : ''}U[${5 + d} * s + ${fromFace}];
    }`;
        };
        const balance = (side, kind) => { const own = stretched[d] ? f(metrics.edge[d][side < 0 ? 0 : 1]) : h[d], pull = f(fall && gravity[d] ? gravity[d] / (1 + edges[d][side < 0 ? 0 : 1] / fall) ** 2 : gravity[d]); return `    {
        let edge = base + ${side < 0 ? 'gd' : '(gd + nd - 1)'} * sd; let ghost = edge + ${side} * (q + 1) * sd; let mirror = ${kind === 'open' ? 'edge' : `edge - ${side} * q * sd`};
        let p0 = eosPressure(U[edge], U[4 * s + edge]);
        let theta = p0 / U[edge];${kind === 'open' && open ? `
        // (as mhd.js: an open end hotter than ${f(open.above)} lets its ghosts' temperature fall off as θ (1 − s/${f(open.scale)}))
        let falls = theta > ${f(open.above)}; let half = ${side}.0 * ${pull} * ${own} / 2.0;
        var p = p0; var before = theta; var tq = theta;
        for (var j = 1; j <= q + 1; j++) {
            tq = select(theta, theta * max(0.5, 1.0 - f32(j) * ${own} / ${f(open.scale)}), falls);
            p = p * (1.0 + clamp(half / before, -0.75, 0.75)) / (1.0 - clamp(half / tq, -0.75, 0.75));
            before = tq;
        }
        let r = p / tq;` : `
        let k = clamp(${side}.0 * ${pull} * ${own} / (2.0 * theta), -0.75, 0.75); // (as mhd.js: no balance at 1)
        let p = p0 * pow((1.0 + k) / (1.0 - k), f32(q + 1)); let r = p / theta;`}
${[0, 1, 2].map(e => `        let v${e} = ${kind === 'linetied' || (kind === 'hydrostatic' && e === d) ? '-' : ''}U[${1 + e} * s + mirror] / U[mirror]; U[${1 + e} * s + ghost] = r * v${e};`).join('\n')}
        U[ghost] = r; U[4 * s + ghost] = eosEnergy(r, p);
    }`; };
        return `
@compute @workgroup_size(64)
fn ghosts${d}(@builtin(global_invocation_id) id: vec3<u32>) {
    let q0 = i32(id.x) + i32(id.y) * 4194240; let gd = ${g[d]}; let nd = ${n[d]}; let sd = ${S[d]}; let s = P.size;
    if (q0 >= (${N[a]} + 1) * (${N[b]} + 1) * gd) { return; }
    let q = q0 % gd; let rest = q0 / gd; let base = (rest % (${N[a]} + 1)) * ${S[a]} + (rest / (${N[a]} + 1)) * ${S[b]};
    let lo = base + q * sd; let hi = base + (gd + nd + q) * sd; let top = base + (gd + nd + 1 + q) * sd;
${end(-1, low)}
${end(1, high)}
${stratified(low) ? balance(-1, low) : ''}
${stratified(high) ? balance(1, high) : ''}
}`;
    };

    return `
struct Params {
    nx: i32, ny: i32, nz: i32, gx: i32, gy: i32, gz: i32, Nx: i32, Ny: i32, Nz: i32, sy: i32, sz: i32, size: i32,
    hx: f32, hy: f32, hz: f32, courant: f32, rhoFloor: f32, pFloor: f32, stopAt: f32, stages: f32,
}
// the step and the time; the fastest signal and the explicit limit of conduction found over the cells (atomic maxima of float
// bits); the largest η of the last resistive pass; the hydrodynamic step over the diffusive limit, by which Node picks the RKL2
// stages; the step as it would be with no time to stop at, by which it tells how many are left
struct State { dt: f32, time: f32, speed: atomic<u32>, diffusive: atomic<u32>, eta: atomic<u32>, ratio: f32, bad: atomic<u32>, free: f32 }
struct Stage { keep: f32, a: f32, b: f32, c: f32 }
@group(0) @binding(0) var<uniform> P: Params;
@group(0) @binding(1) var<storage, read_write> U: array<f32>;
@group(0) @binding(2) var<storage, read> U0: array<f32>;
@group(0) @binding(3) var<storage, read_write> W: array<f32>;
@group(0) @binding(4) var<storage, read_write> F: array<f32>;
@group(0) @binding(5) var<storage, read_write> E: array<f32>;
@group(0) @binding(6) var<storage, read_write> T: State;
@group(0) @binding(7) var<uniform> K: Stage;
${resistive(resistivity) ? '@group(0) @binding(10) var<storage, read_write> J: array<f32>;' : ''}
${radiation?.heating?.profile ? `struct Heating { v: array<vec4<f32>, ${Math.ceil(radiation.heating.profile.length / 4)}> }
@group(0) @binding(12) var<uniform> HP: Heating;` : ''}
${radiation?.maps ? '@group(0) @binding(13) var<storage, read> HM: array<f32>; // heating maps: the first, the one added from a time; the share of the losses' : ''}
${conduction ? `struct Rkl { mu: f32, nu: f32, muPrime: f32, oneMinusB: f32, first: f32, a: f32, b: f32, c: f32 }
@group(0) @binding(8) var<storage, read_write> X: array<f32>;
@group(0) @binding(9) var<uniform> R: Rkl;` : ''}
${stretched.some(Boolean) ? `struct Grid { v: array<vec4<f32>, ${metrics.count}> }
@group(0) @binding(14) var<uniform> G: Grid; // the measures of the stretched axes, one axis after another` : ''}
${conduction?.trac && !conduction.trac.local ? '@group(0) @binding(11) var<storage, read_write> TB: array<atomic<u32>>; // TRAC: the cutoffs and the peaks of the bins, A_z along the bottom' : ''}
${eos}
${lim}
fn push(w: array<f32, 7>) -> f32 { return w[4] + 0.5 * (w[5] * w[5] + w[6] * w[6]); } // the total pressure across a face
// the side of an EMF gradient by the mass flux across a face, weighted as in mhd.js (and Athena++): 1/2 + 1024 × its Courant number
fn sq(x: f32) -> f32 { return x * x; } // (pow of a negative base is undefined in WGSL)
fn upwind(flux: f32, density: f32, hd: f32, left: f32, right: f32) -> f32 {
    let w = 0.5 + clamp(1024.0 * T.dt * flux / (hd * density), -0.5, 0.5);
    return w * left + (1.0 - w) * right;
}
${ranges.join('\n')}
${places}
// the cell field (the mean of its faces), the velocity and the pressure in every cell, with the floors of ρ and p
@compute @workgroup_size(256)
fn prims(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = i32(id.x) + i32(id.y) * 16776960; let s = P.size;
    if (c >= s) { return; }
${[0, 1, 2].map(d => active[d]
        ? `    let b${d} = 0.5 * (U[${5 + d} * s + c] + U[${5 + d} * s + min(c + ${S[d]}, s - 1)]);`
        : `    let b${d} = U[${5 + d} * s + c];`).join('\n')}
    W[4 * s + c] = b0; W[5 * s + c] = b1; W[6 * s + c] = b2;
    let r = ${alfven ? `max(max(U[c], P.rhoFloor), dot(vec3<f32>(b0, b1, b2)${background ? ' + behind(c)' : ''}, vec3<f32>(b0, b1, b2)${background ? ' + behind(c)' : ''}) / ${f(alfven ** 2)})` : 'max(U[c], P.rhoFloor)'};
    U[c] = r;
    let vx = U[s + c] / r; let vy = U[2 * s + c] / r; let vz = U[3 * s + c] / r;
    W[c] = vx; W[s + c] = vy; W[2 * s + c] = vz;
    var p = eosPressure(r, U[4 * s + c]);
    if (!(p > P.pFloor)) { p = P.pFloor; U[4 * s + c] = eosEnergy(r, p); }
    W[3 * s + c] = p;
}

// the discriminant (a² + b²)² − 4a²b_n²/ρ as (a² − b²)² + 4a²b_t²/ρ, free of cancellation where the sound and Alfvén speeds meet
fn fastSpeed(r: f32, p: f32, bn: f32, bt1: f32, bt2: f32) -> f32 {
    let a2 = eosSound2(r, p); let t2 = (bt1 * bt1 + bt2 * bt2) / r; let b2 = bn * bn / r + t2;
    return sqrt(0.5 * (a2 + b2 + sqrt((a2 - b2) * (a2 - b2) + 4.0 * a2 * t2)));
}

// the fastest signal over the active cells, by an atomic maximum of the bits of positive floats
@compute @workgroup_size(64)
fn speeds(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = innerIndex(id);
    if (c < 0) { return; }
${grid}    let s = P.size; let r = U[c]; let p = W[3 * s + c];
    var fastest = 0.0;${background ? ' let b = cellB(c) + behind(c);' : ''}
${dirs.map(d => `    fastest = max(fastest, (abs(W[${d} * s + c]) + fastSpeed(r, p, ${[0, 1, 2].map(q => background ? `b[${(d + q) % 3}]` : `W[${4 + (d + q) % 3} * s + c]`).join(', ')})) / ${wide(d)});`).join('\n')}
    atomicMax(&T.speed, bitcast<u32>(fastest));
    if (!(fastest < 3.0e38)) { atomicStore(&T.bad, 1u); } // a non-finite cell (NaN fails every comparison) stops the run
${conduction ? `    let tp = eosTemperature(r, p) / ${f(conduction.T0)}; let cv = (eosEnergyT(r, ${f(conduction.T0)} * tp * 1.001) - eosEnergyT(r, ${f(conduction.T0)} * tp)) / (tp * 0.001);
    let tk = ${conduction.trac ? 'max(tp, X[6 * s + c])' : 'tp'}; // (TRAC: κ at the cutoff below it)
    var rate = 2.0 * ${f(conduction.kappa)} * pow(tk, 2.5) / cv * (${dirs.map(d => `1.0 / (${wide(d)} * ${wide(d)})`).join(' + ')});
${conduction.saturation ? `    { // where the flux saturates, the effective D/(1 + |q|/q_sat) of the limited flux (as mhd.js)
        let bb = ${background ? 'length(b)' : 'sqrt(W[4 * s + c] * W[4 * s + c] + W[5 * s + c] * W[5 * s + c] + W[6 * s + c] * W[6 * s + c])'};
        var along = 0.0;
${dirs.map(d => `        along += ${background ? `b[${d}]` : `W[${4 + d} * s + c]`} * (eosTemperature(U[c + ${S[d]}], W[3 * s + c + ${S[d]}]) - eosTemperature(U[c - ${S[d]}], W[3 * s + c - ${S[d]}])) ${stretched[d] ? `* g${d}.w / ${f(conduction.T0)}` : `/ (${f(2 * conduction.T0)} * ${h[d]})`};`).join('\n')}
        if (bb > 0.0) { rate = rate / (1.0 + ${f(conduction.kappa)} * pow(tk, 2.5) * ${conduction.reach ? `(abs(along) / bb + tp / ${f(conduction.reach)})` : 'abs(along) / bb'} / (${f(conduction.csat)} * r * pow(tp, 1.5))); }
    }` : ''}
    atomicMax(&T.diffusive, bitcast<u32>(rate));` : ''}
}

@compute @workgroup_size(1)
fn timestep() {
    let fastest = bitcast<f32>(atomicLoad(&T.speed)); let hydro = P.courant / fastest;
    var dt = hydro;
${conduction ? `    let diffusive = bitcast<f32>(atomicLoad(&T.diffusive)); let S = P.stages;
    dt = min(dt, (S * S + S - 2.0) / 4.0 / diffusive); T.ratio = hydro * diffusive; // the stages this step gets carry it
    atomicStore(&T.diffusive, 0u);` : ''}
${resistive(resistivity) ? `    let etaLast = bitcast<f32>(atomicLoad(&T.eta)); // η of the last step bounds this one
    if (etaLast > 0.0) { dt = min(dt, 0.45 / (etaLast * (${dirs.map(d => `1.0 / (${h[d]} * ${h[d]})`).join(' + ')}))); }
    atomicStore(&T.eta, 0u);` : ''}
    T.free = dt; dt = min(dt, max(P.stopAt - T.time, 0.0));
    T.dt = dt; T.time = T.time + dt;
    atomicStore(&T.speed, 0u);
}

// HLLD (Miyoshi & Kusano 2005): l, r = [ρ, vn, vt1, vt2, p, bt1, bt2], bn the normal field; the fluxes of [ρ, mn, mt1, mt2, E, bt1, bt2]
// and the velocity at the face
fn physical(w: array<f32, 7>, bn: f32) -> array<f32, 7> {
    let pt = w[4] + 0.5 * (bn * bn + w[5] * w[5] + w[6] * w[6]); let vb = w[1] * bn + w[2] * w[5] + w[3] * w[6];
    let e = eosEnergy(w[0], w[4]) + 0.5 * w[0] * (w[1] * w[1] + w[2] * w[2] + w[3] * w[3]) + 0.5 * (bn * bn + w[5] * w[5] + w[6] * w[6]);
    return array<f32, 7>(w[0] * w[1], w[0] * w[1] * w[1] + pt - bn * bn, w[0] * w[2] * w[1] - bn * w[5], w[0] * w[3] * w[1] - bn * w[6],
        (e + pt) * w[1] - bn * vb, w[1] * w[5] - w[2] * bn, w[1] * w[6] - w[3] * bn);
}
fn conserved(w: array<f32, 7>, bn: f32) -> array<f32, 7> {
    let e = eosEnergy(w[0], w[4]) + 0.5 * w[0] * (w[1] * w[1] + w[2] * w[2] + w[3] * w[3]) + 0.5 * (bn * bn + w[5] * w[5] + w[6] * w[6]);
    return array<f32, 7>(w[0], w[0] * w[1], w[0] * w[2], w[0] * w[3], e, w[5], w[6]);
}
struct Star { u: array<f32, 7>, vt1: f32, vt2: f32, bt1: f32, bt2: f32, vb: f32 }
fn star(w: array<f32, 7>, u: array<f32, 7>, sx: f32, sm: f32, pt: f32, bn: f32) -> Star {
    let rs = w[0] * (sx - w[1]) / (sx - sm); let den = w[0] * (sx - w[1]) * (sx - sm) - bn * bn;
    var vt1 = w[2]; var vt2 = w[3]; var bt1 = w[5]; var bt2 = w[6];
    if (abs(den) > 1e-6 * (w[0] * (sx - w[1]) * (sx - w[1]) + bn * bn)) {
        let fv = bn * (sm - w[1]) / den; let fb = (w[0] * (sx - w[1]) * (sx - w[1]) - bn * bn) / den;
        vt1 = w[2] - w[5] * fv; vt2 = w[3] - w[6] * fv; bt1 = w[5] * fb; bt2 = w[6] * fb;
    }
    let vb = w[1] * bn + w[2] * w[5] + w[3] * w[6]; let vbs = sm * bn + vt1 * bt1 + vt2 * bt2;
    let e = ((sx - w[1]) * u[4] - (w[4] + 0.5 * (bn * bn + w[5] * w[5] + w[6] * w[6])) * w[1] + pt * sm + bn * (vb - vbs)) / (sx - sm);
    return Star(array<f32, 7>(rs, rs * sm, rs * vt1, rs * vt2, e, bt1, bt2), vt1, vt2, bt1, bt2, vbs);
}
fn hlld(l: array<f32, 7>, r: array<f32, 7>, bn: f32) -> array<f32, 8> {
    var ul = conserved(l, bn); var ur = conserved(r, bn); var fl = physical(l, bn); var fr = physical(r, bn);
    let cf = max(fastSpeed(l[0], l[4], bn, l[5], l[6]), fastSpeed(r[0], r[4], bn, r[5], r[6]));
    let sl = min(l[1], r[1]) - cf; let sr = max(l[1], r[1]) + cf;
    var out: array<f32, 8>;
    if (sl >= 0.0) { for (var q = 0; q < 7; q++) { out[q] = fl[q]; } out[7] = l[1]; return out; }
    if (sr <= 0.0) { for (var q = 0; q < 7; q++) { out[q] = fr[q]; } out[7] = r[1]; return out; }
    let ptl = l[4] + 0.5 * (bn * bn + l[5] * l[5] + l[6] * l[6]); let ptr = r[4] + 0.5 * (bn * bn + r[5] * r[5] + r[6] * r[6]);
    let dl = (sl - l[1]) * l[0]; let dr = (sr - r[1]) * r[0];
    let sm = (dr * r[1] - dl * l[1] - ptr + ptl) / (dr - dl); let pt = (dr * ptl - dl * ptr + dl * dr * (r[1] - l[1])) / (dr - dl);
    if (!(sm > sl && sm < sr && pt > 0.0)) { // star states of negative density: the HLL flux instead, as in mhd.js
        for (var q = 0; q < 7; q++) { out[q] = (sr * fl[q] - sl * fr[q] + sl * sr * (ur[q] - ul[q])) / (sr - sl); }
        out[7] = out[0] / select(r[0], l[0], out[0] > 0.0);
        return out;
    }
    let L = star(l, ul, sl, sm, pt, bn); let R = star(r, ur, sr, sm, pt, bn);
    var SL = L.u; var SR = R.u;
    let ql = sqrt(SL[0]); let qr = sqrt(SR[0]); let sg = sign(bn); let ssl = sm - abs(bn) / ql; let ssr = sm + abs(bn) / qr;
    out[7] = sm;
    if (sl <= 0.0 && ssl >= 0.0) { for (var q = 0; q < 7; q++) { out[q] = fl[q] + sl * (SL[q] - ul[q]); } return out; }
    if (ssr <= 0.0 && sr >= 0.0) { for (var q = 0; q < 7; q++) { out[q] = fr[q] + sr * (SR[q] - ur[q]); } return out; }
    let v1 = (ql * L.vt1 + qr * R.vt1 + (R.bt1 - L.bt1) * sg) / (ql + qr); let v2 = (ql * L.vt2 + qr * R.vt2 + (R.bt2 - L.bt2) * sg) / (ql + qr);
    let b1 = (ql * R.bt1 + qr * L.bt1 + ql * qr * (R.vt1 - L.vt1) * sg) / (ql + qr); let b2 = (ql * R.bt2 + qr * L.bt2 + ql * qr * (R.vt2 - L.vt2) * sg) / (ql + qr);
    let vbb = sm * bn + v1 * b1 + v2 * b2;
    if (ssl <= 0.0 && sm >= 0.0) {
        var u2 = array<f32, 7>(SL[0], SL[0] * sm, SL[0] * v1, SL[0] * v2, SL[4] - ql * (L.vb - vbb) * sg, b1, b2);
        for (var q = 0; q < 7; q++) { out[q] = fl[q] + ssl * u2[q] - (ssl - sl) * SL[q] - sl * ul[q]; }
        return out;
    }
    var u2 = array<f32, 7>(SR[0], SR[0] * sm, SR[0] * v1, SR[0] * v2, SR[4] + qr * (R.vb - vbb) * sg, b1, b2);
    for (var q = 0; q < 7; q++) { out[q] = fr[q] + ssr * u2[q] - (ssr - sr) * SR[q] - sr * ur[q]; }
    return out;
}
${dirs.map(flux).join('\n')}
${[0, 1, 2].map(emf).join('\n')}

// where energy is truly lost to heat (as mhd.js: a shock across the field, a shock along it, a current sheet as thin as the grid),
// into W[11] with the largest magnetic and kinetic energy of the cell and its neighbors, negative in such a cell
fn cellV(c: i32) -> vec3<f32> { let s = P.size; return vec3<f32>(W[c], W[s + c], W[2 * s + c]); }
fn cellB(c: i32) -> vec3<f32> { let s = P.size; return vec3<f32>(W[4 * s + c], W[5 * s + c], W[6 * s + c]); } // the field of the state
fn wholeB(c: i32) -> vec3<f32> { return cellB(c)${background ? ' + behind(c)' : ''}; }
// first ∇ × B of the cell field in the cells and one ring of ghosts, into F, which is free until the fluxes
@compute @workgroup_size(64)
fn curls(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = ringIndex(id);
    if (c < 0) { return; }
${grid}    let s = P.size; var J = vec3<f32>(0.0, 0.0, 0.0);
${dirs.map(d => `    { let db = (cellB(c + ${S[d]}) - cellB(c - ${S[d]})) * ${central(d)}; J[${(d + 2) % 3}] += db[${(d + 1) % 3}]; J[${(d + 1) % 3}] -= db[${(d + 2) % 3}]; }`).join('\n')}
    F[c] = J.x; F[s + c] = J.y; F[2 * s + c] = J.z;
}
fn curlAt(c: i32) -> vec3<f32> { let s = P.size; return vec3<f32>(F[c], F[s + c], F[2 * s + c]); }
fn isInner(c: i32) -> bool { let i = c % P.sy; let j = (c / P.sy) % (P.Ny + 1); let k = c / P.sz; return i >= P.gx && i < P.gx + P.nx && j >= P.gy && j < P.gy + P.ny && k >= P.gz && k < P.gz + P.nz; }
@compute @workgroup_size(64)
fn watch(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = ringIndex(id);
    if (c < 0) { return; }
${grid}    let s = P.size; let r = U[c]; let p = W[3 * s + c]; let b = wholeB(c); let v = cellV(c); let b2 = dot(b, b); let a2 = eosSound2(r, p);
    var most = 0.5 * (r * dot(v, v) + b2); var around = 0.0; var div = 0.0; var change = 0.0; var smear = 0.0;
    var steep = 0.0; var inverse = 0.0; var push = 0.0; var meet = 0.0; // the last two along the field, times |B| and B²
${dirs.map(d => `    {
        let m = c - ${S[d]}; let q = c + ${S[d]}; let k = ${stretched[d] ? `g${d}.w` : `0.5 / ${h[d]}`}; let vm = cellV(m); let vq = cellV(q); let bm = cellB(m); let bq = cellB(q);
        let dv = vq - vm; let db = bq - bm; let turn = dot(db, db); ${background ? 'let hm = wholeB(m); let hq = wholeB(q); let before = dot(hm, hm); let after = dot(hq, hq);' : 'let before = dot(bm, bm); let after = dot(bq, bq);'}
        div += dv[${d}] * k; change += dot(dv, dv); steep += turn * k * k; smear += max(abs(vm[${d}]), abs(vq[${d}])) * turn * turn;
        inverse += sq(b[${d}] / ${wide(d)}); push += b[${d}] * ((W[3 * s + q] - W[3 * s + m]) * k - r * ${weight(d, `(${index[d]})`)}); meet += b[${d}] * dot(b, dv) * k;
        around = max(around, ${background ? 'max(dot(bm, bm), dot(bq, bq))' : 'max(before, after)'}); most = max(most, max(0.5 * (U[m] * dot(vm, vm) + before), 0.5 * (U[q] * dot(vq, vq) + after)));
    }`).join('\n')}
    let narrow = ${dirs.map(wide).reduce((a, b) => `min(${a}, ${b})`)}; let loss = -2.0 * narrow * div; let reach = select(0.0, 2.0 / sqrt(max(inverse, 1e-30)), inverse > 0.0);
    let across = loss > 0.0 && change * loss > 0.01 * a2 * sqrt(a2 + b2 / r) + select(0.0, 0.1 * smear / (max(around, 1e-30) * r), around > 0.0);
    let along = b2 > 0.0 && -meet * reach > 0.1 * sqrt(a2 * b2) && abs(push) * reach > 0.2 * p;
    var sheet = false;
    if (isInner(c)) {
        let J = curlAt(c); var bend = vec3<f32>(0.0, 0.0, 0.0);
${dirs.map(d => `        bend += (curlAt(c + ${S[d]}) - 2.0 * J + curlAt(c - ${S[d]})) * sq(narrow / ${wide(d)});`).join('\n')}
        sheet = length(bend) > 0.2 * sqrt(steep) && narrow * narrow * steep > 0.01 * p;
    }
    W[11 * s + c] = select(most, -most, ${friction ? `T.time > ${f(friction.until)} && (across || along || sheet)` : 'across || along || sheet'});
}

// one stage of SSP-RK2 on the cells: X = keep X₀ + (1 − keep)(X + dt L(X)). U[4], the internal energy, holds the total energy from
// here to settle: made up from the state, with the field as it was, and carried on by its fluxes; the internal energy by its own
// equation, ∂e/∂t = −∇·(e v) − p ∇·v, goes to W[10]
@compute @workgroup_size(64)
fn cells(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = innerIndex(id);
    if (c < 0) { return; }
${grid}    let s = P.size; let dt = T.dt; let keep = K.keep;
    let r = U[c]; let m = vec3<f32>(U[s + c], U[2 * s + c], U[3 * s + c]); let e = U[4 * s + c];
    let b = vec3<f32>(${[0, 1, 2].map(q => active[q] ? `0.5 * (U[${5 + q} * s + c] + U[${5 + q} * s + c + ${S[q]}])` : `U[${5 + q} * s + c]`).join(', ')});
    var before = 0.0; // the total energy at the start of the step
    if (keep > 0.0) {
        let m0 = vec3<f32>(U0[s + c], U0[2 * s + c], U0[3 * s + c]);
        let b0 = vec3<f32>(${[0, 1, 2].map(q => active[q] ? `0.5 * (U0[${5 + q} * s + c] + U0[${5 + q} * s + c + ${S[q]}])` : `U0[${5 + q} * s + c]`).join(', ')});
        before = U0[4 * s + c] + 0.5 * (dot(m0, m0) / U0[c] + dot(b0, b0));
    }
    let gravity = array<f32, 5>(0.0, ${[0, 1, 2].map(d => `r * ${weight(d, `(${index[d]})`)}`).join(', ')}, ${[0, 1, 2].map(d => `m[${d}] * ${weight(d, `(${index[d]})`)}`).join(' + ')});
    for (var v = 0; v < 8; v++) {
        if (v >= 5 && (${[0, 1, 2].map(q => active[q] ? `v == ${5 + q}` : 'false').join(' || ')})) { continue; }
        var rate = 0.0;
${dirs.map(d => `        rate -= (F[(${d * 8} + v) * s + c + ${S[d]}] - F[(${d * 8} + v) * s + c]) / ${wide(d)};`).join('\n')}
        if (v < 5) { rate += gravity[v]; }
        if (v == 4) { U[4 * s + c] = keep * before + (1.0 - keep) * (e + 0.5 * (dot(m, m) / r + dot(b, b)) + dt * rate); continue; }
        U[v * s + c] = keep * U0[v * s + c] + (1.0 - keep) * (U[v * s + c] + dt * rate);
    }
    var inflow = 0.0; var div = 0.0;
${dirs.map(d => `    inflow -= (F[${d * 8} * s + c + ${S[d]}] * W[${7 + d} * s + c + ${S[d]}] - F[${d * 8} * s + c] * W[${7 + d} * s + c]) / ${wide(d)}; div += (F[${d * 8 + 5 + d} * s + c + ${S[d]}] - F[${d * 8 + 5 + d} * s + c]) / ${wide(d)};`).join('\n')}
    W[10 * s + c] = keep * U0[4 * s + c] + (1.0 - keep) * (e + dt * (inflow - W[3 * s + c] * div));
${friction ? `    if (keep > 0.0 && T.time <= ${f(friction.until)}) { // friction, once a step
        let calm = exp(-${f(friction.rate)} * dt); let flow = vec3<f32>(U[s + c], U[2 * s + c], U[3 * s + c]);
        U[4 * s + c] -= 0.5 * dot(flow, flow) / U[c] * (1.0 - calm * calm); for (var v = 1; v < 4; v++) { U[v * s + c] *= calm; }
    }
` : ''}}

// the internal energy after a stage (as mhd.js): what the total leaves, but its own equation's where the pressure is small beside the
// field and the flow around and nothing is lost to heat in the cell or beside it
@compute @workgroup_size(64)
fn settle(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = innerIndex(id);
    if (c < 0) { return; }
    let s = P.size; let r = U[c]; let m = vec3<f32>(U[s + c], U[2 * s + c], U[3 * s + c]);
    let b = vec3<f32>(${[0, 1, 2].map(q => active[q] ? `0.5 * (U[${5 + q} * s + c] + U[${5 + q} * s + c + ${S[q]}])` : `U[${5 + q} * s + c]`).join(', ')});
    let rest = 0.5 * (dot(m, m) / r + dot(b, b)); let left = U[4 * s + c] - rest; let p = eosPressure(r, left);
    if (${f(share)} <= 0.0 || p >= ${f(share)} * max(rest, abs(W[11 * s + c]))) { U[4 * s + c] = left; return; }
    let own = W[10 * s + c]; var lossy = W[11 * s + c] < 0.0; var cold = 3e38;
${dirs.map(d => `    { let m = c - ${S[d]}; let q = c + ${S[d]}; lossy = lossy || W[11 * s + m] < 0.0 || W[11 * s + q] < 0.0; cold = min(cold, min(W[3 * s + m] / U[m], W[3 * s + q] / U[q])); }`).join('\n')}
    U[4 * s + c] = select(own, left, lossy && p > min(eosPressure(r, own), 0.5 * r * cold));
}
${dirs.map(d => {
        const d1 = (d + 1) % 3, d2 = (d + 2) % 3;
        return `
@compute @workgroup_size(64)
fn faces${d}(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = faceIndex${d}(id);
    if (c < 0) { return; }
${grid}    let s = P.size; let dt = T.dt; let keep = K.keep;
    var rate = 0.0;
${active[d1] ? `    rate -= (E[${d2} * s + c + ${S[d1]}] - E[${d2} * s + c]) / ${wide(d1)};` : ''}
${active[d2] ? `    rate += (E[${d1} * s + c + ${S[d2]}] - E[${d1} * s + c]) / ${wide(d2)};` : ''}
    U[${5 + d} * s + c] = keep * U0[${5 + d} * s + c] + (1.0 - keep) * (U[${5 + d} * s + c] + dt * rate);
}`;
    }).join('\n')}
${dirs.map(ghosts).join('\n')}
${radiation ? radiate(radiation, axes, conduction?.trac ? conduction.T0 : 0) : ''}
${conduction ? conductive(conduction, active, dirs, axes) : ''}
${resistive(resistivity) ? ohmic(resistivity, active, dirs, boundary, axes) : ''}
`;
};

// resistivity after the step, η per cell as in mhd.js (uniform, a trigger, an anomalous part): η of every cell and one ring of ghosts
// into J[3] (and its maximum into the state, for the next step's limit), from |J| at the cell centers; E = η J on the edges along
// each direction into J (η the mean of the cells around the edge; none tangential on a conductor); the resistive Poynting flux
// E × B across the faces into the energy slot of F; then the internal energy and the field at cell centers, and the faces by Stokes
const resistive = r => !!(typeof r === 'number' ? r : r && (r.uniform || r.anomalous || r.trigger));
const ohmic = (resistivity, active, dirs, boundary, { S, g, n, stretched, index, grid, wide, gap, central, middle: x, h }) => {
    const ohm = typeof resistivity === 'number' ? { uniform: resistivity } : resistivity, { trigger, anomalous } = ohm;
    const at = (q, c) => `U[${5 + q} * s + ${c}]`, center = (q, c) => active[q] ? `0.5 * (${at(q, c)} + ${at(q, `${c} + ${S[q]}`)})` : at(q, c);
    const curl = (q, c) => { const q1 = (q + 1) % 3, q2 = (q + 2) % 3; return [active[q1] ? `(J[${q2} * s + ${c} + ${S[q1]}] - J[${q2} * s + ${c}]) / ${wide(q1)}` : '', active[q2] ? `- (J[${q1} * s + ${c} + ${S[q2]}] - J[${q1} * s + ${c}]) / ${wide(q2)}` : ''].filter(Boolean).join(' ') || '0.0'; };
    const slope = (q, a) => active[a] ? `(${center(q, `c + ${S[a]}`)} - ${center(q, `c - ${S[a]}`)}) ${stretched[a] ? `* ${central(a)}` : `/ (2.0 * ${h[a]})`}` : '0.0';
    const wideLo = [0, 1, 2].map(q => active[q] ? `${g[q]} - 1` : '0'), wideExt = [0, 1, 2].map(q => active[q] ? `${n[q]} + 2` : '1');
    return `
fn wideIndex(id: vec3<u32>) -> i32 {
    let q = i32(id.x) + i32(id.y) * 4194240; let ex = ${wideExt[0]}; let ey = ${wideExt[1]}; let ez = ${wideExt[2]};
    if (q >= ex * ey * ez) { return -1; }
    return (${wideLo[0]} + q % ex) + P.sy * (${wideLo[1]} + (q / ex) % ey) + P.sz * (${wideLo[2]} + q / (ex * ey));
}
@compute @workgroup_size(64)
fn eta(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = wideIndex(id); if (c < 0) { return; }
${grid}    let s = P.size; let when = T.time;
    var value = ${f(ohm.uniform ?? 0)};
${anomalous ? `    if (when >= ${f(anomalous.from ?? 0)}) {
        let drift = length(vec3<f32>(${slope(2, 1)} - ${slope(1, 2)}, ${slope(0, 2)} - ${slope(2, 0)}, ${slope(1, 0)} - ${slope(0, 1)})) / U[c];
        if (drift > ${f(anomalous.threshold)}) {
            let height = ${anomalous.height ? `exp(-sq((${x(anomalous.height.axis)} - ${f(anomalous.height.center)}) / ${f(anomalous.height.scale)}))` : '1.0'};
            value += min(${f(anomalous.max)}, ${f(anomalous.coefficient)} * (drift / ${f(anomalous.threshold)} - 1.0) * height);
        }
    }` : ''}
${trigger ? `    if (when < ${f(Number.isFinite(trigger.until) ? trigger.until : 3e38)}) { // (an endless trigger comes through JSON as null)
        // (a distance from squares and a root, never pow of a negative number, and in 1D the absolute value: a compiler has been seen
        // to fold sqrt(pow(x, 2)) into x)
        let r = ${active.filter(Boolean).length === 1 ? `abs(${x(active.indexOf(true))} - ${f(trigger.center[active.indexOf(true)] ?? 0)})` : `sqrt(${[0, 1, 2].filter(d => active[d]).map(d => `sq(${x(d)} - ${f(trigger.center[d] ?? 0)})`).join(' + ')})`} / ${f(trigger.radius)};
        if (r < 1.0) { value += ${f(trigger.eta)} * (2.0 * r * r * r - 3.0 * r * r + 1.0); }
    }` : ''}
    J[3 * s + c] = value;
    atomicMax(&T.eta, bitcast<u32>(value));
}` + [0, 1, 2].map(e => {
        const a = (e + 1) % 3, b = (e + 2) % 3, lo = [0, 1, 2].map(q => active[q] ? g[q] : '0'), ext = [0, 1, 2].map(q => q === a || q === b ? (active[q] ? `${n[q]} + 1` : '1') : n[q]);
        const around = ['c', ...(active[a] ? [`c - ${S[a]}`] : []), ...(active[b] ? [`c - ${S[b]}`] : []), ...(active[a] && active[b] ? [`c - ${S[a]} - ${S[b]}`] : [])];
        return `
fn currentIndex${e}(id: vec3<u32>) -> i32 {
    let q = i32(id.x) + i32(id.y) * 4194240; let ex = ${ext[0]}; let ey = ${ext[1]}; let ez = ${ext[2]};
    if (q >= ex * ey * ez) { return -1; }
    return (${lo[0]} + q % ex) + P.sy * (${lo[1]} + (q / ex) % ey) + P.sz * (${lo[2]} + q / (ex * ey));
}
@compute @workgroup_size(64)
fn current${e}(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = currentIndex${e}(id); if (c < 0) { return; }
${grid}    let s = P.size;
    let current = ${active[a] ? `(${at(b, 'c')} - ${at(b, `c - ${S[a]}`)}) / ${gap(a)}` : '0.0'} - ${active[b] ? `(${at(a, 'c')} - ${at(a, `c - ${S[b]}`)}) / ${gap(b)}` : '0.0'};
    var e = (${around.map(q => `J[3 * s + ${q}]`).join(' + ')}) / ${f(around.length)} * current;
${[a, b].filter(d => active[d]).map(d => onConductor(boundary[d], d, index[d], g[d], n[d], 'e')).join('')}
    J[${e} * s + c] = e;
}`;
    }).join('\n') + dirs.map(d => {
        const t1 = (d + 1) % 3, t2 = (d + 2) % 3;
        return `
@compute @workgroup_size(64)
fn resistflux${d}(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = faceIndex${d}(id); if (c < 0) { return; }
    let s = P.size; let m = c - ${S[d]};
    let e1 = ${active[t2] ? `0.5 * (J[${t1} * s + c] + J[${t1} * s + c + ${S[t2]}])` : `J[${t1} * s + c]`};
    let e2 = ${active[t1] ? `0.5 * (J[${t2} * s + c] + J[${t2} * s + c + ${S[t1]}])` : `J[${t2} * s + c]`};
    let b1 = 0.5 * (${center(t1, 'm')} + ${center(t1, 'c')}); let b2 = 0.5 * (${center(t2, 'm')} + ${center(t2, 'c')});
    F[${d * 8 + 4} * s + c] = e1 * b2 - e2 * b1;
}
@compute @workgroup_size(64)
fn resistfaces${d}(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = faceIndex${d}(id); if (c < 0) { return; }
${grid}    let s = P.size;
    U[${5 + d} * s + c] = U[${5 + d} * s + c] - T.dt * (${curl(d, 'c')});
}`;
    }).join('\n') + `
@compute @workgroup_size(64)
fn resistcells(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = innerIndex(id); if (c < 0) { return; }
${grid}    let s = P.size; let dt = T.dt; var gain = 0.0; // of internal energy: what the Poynting flux ηJ × B brings less what the field keeps, B ΔB + ΔB²/2
${dirs.map(d => `    gain -= dt * (F[${d * 8 + 4} * s + c + ${S[d]}] - F[${d * 8 + 4} * s + c]) / ${wide(d)};`).join('\n')}
${[0, 1, 2].map(q => `    { let b = ${center(q, 'c')}; let db = -dt * ${active[q] ? `0.5 * ((${curl(q, 'c')}) + (${curl(q, `c + ${S[q]}`)}))` : `(${curl(q, 'c')})`}; gain -= db * (b + 0.5 * db);${active[q] ? '' : ` U[${5 + q} * s + c] = b + db;`} }`).join('\n')}
    U[4 * s + c] = U[4 * s + c] + gain;
}`;
};

// Spitzer conduction along the field by RKL2 stages: the temperature (in T₀) of every cell into X[0]; the heat flux across the faces
// of each direction into the energy slot of F, the transverse gradients limited twice as Sharma & Hammett (2007) do, saturated; its
// −∇· into X[1] (or X[2], the rate at the start of the super step); the stage itself from Y₀ in X[3] and the changes D_{j−1},
// D_{j−2} from it in X[4], X[5] (as mhd.js, for the recursion amplifies each rounding). conduction: { kappa (code), T0 (K), saturation, csat (q_sat = csat ρ T'^(3/2)), reach, stages }
const conductive = ({ kappa, T0, saturation, csat, reach, trac }, active, dirs, axes) => {
    const { S, h, stretched, measure, grid, wide, gap, background } = axes;
    const cell = (e, q) => active[e] ? `0.5 * (U[${5 + e} * s + ${q}] + U[${5 + e} * s + ${q} + ${S[e]}])` : `U[${5 + e} * s + ${q}]`;
    return `
@compute @workgroup_size(256)
fn heatT(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = i32(id.x) + i32(id.y) * 16776960; let s = P.size;
    if (c >= s - P.sz) { return; }
    // an RKL2 stage may overshoot below zero internal energy where the temperature jumps: the pressure floor, as mhd.js's primitives
    // give it (T^{5/2} of a negative T would be NaN)
    X[c] = eosTemperature(U[c], max(eosPressure(U[c], U[4 * s + c]), P.pFloor)) / ${f(T0)};
}
${dirs.map(d => {
        const others = [0, 1, 2].filter(e => e !== d && active[e]);
        return `
@compute @workgroup_size(64)
fn heatflux${d}(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = faceIndex${d}(id);
    if (c < 0) { return; }
${grid}    let s = P.size; let m = c - ${S[d]};
    var b = array<f32, 3>(0.0, 0.0, 0.0);
${[0, 1, 2].map(e => e === d ? `    b[${e}] = U[${5 + e} * s + c];` : `    b[${e}] = 0.5 * (${cell(e, 'm')} + ${cell(e, 'c')});`).join('\n')}${background ? `\n    { let b0 = behindFace${d}(c); b[0] += b0.x; b[1] += b0.y; b[2] += b0.z; }` : ''}
    let size = sqrt(b[0] * b[0] + b[1] * b[1] + b[2] * b[2]);
    if (!(size > 0.0)) { F[${d * 8 + 4} * s + c] = 0.0; return; }
    var along = b[${d}] / size * (X[c] - X[m]) / ${gap(d)};
${others.map(e => `    {
        let se = ${S[e]}; ${stretched[e] ? `let hb = g${e}.y; let ha = ${measure(e, `i${e} + 1`)}.y;` : `let he = ${h[e]};`}
        let atm = limit((X[m] - X[m - se]) / ${stretched[e] ? 'hb' : 'he'}, (X[m + se] - X[m]) / ${stretched[e] ? 'ha' : 'he'}); let atc = limit((X[c] - X[c - se]) / ${stretched[e] ? 'hb' : 'he'}, (X[c + se] - X[c]) / ${stretched[e] ? 'ha' : 'he'});
        along += b[${e}] / size * limit(atm, atc);
    }`).join('\n')}
    let tf = 0.5 * (X[m] + X[c]);
    ${saturation && reach ? 'let k' : 'var q'} = ${saturation && reach ? '' : '-'}${f(kappa)} * pow(${trac ? 'max(tf, max(X[6 * s + m], X[6 * s + c]))' : 'tf'}, 2.5)${saturation && reach ? `; var q = -k` : ''} * b[${d}] / size * along;
${saturation ? `    q = q / (1.0 + ${reach ? `(abs(q) + k * tf / ${f(reach)})` : 'abs(q)'} / (${f(csat)} * 0.5 * (U[m] + U[c]) * pow(tf, 1.5)));` : ''}
    F[${d * 8 + 4} * s + c] = q;
}`;
    }).join('\n')}
fn heatRate(c: i32) -> f32 {
${grid}    let s = P.size; var rate = 0.0;
${dirs.map(d => `    rate += (F[${d * 8 + 4} * s + c] - F[${d * 8 + 4} * s + c + ${S[d]}]) / ${wide(d)};`).join('\n')}
    return rate;
}
@compute @workgroup_size(64)
fn heatrate0(@builtin(global_invocation_id) id: vec3<u32>) { let c = innerIndex(id); if (c < 0) { return; } X[2 * P.size + c] = heatRate(c); }
@compute @workgroup_size(64)
fn heatrate(@builtin(global_invocation_id) id: vec3<u32>) { let c = innerIndex(id); if (c < 0) { return; } X[P.size + c] = heatRate(c); }
@compute @workgroup_size(64)
fn heatsave(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = innerIndex(id); if (c < 0) { return; }
    let s = P.size; X[3 * s + c] = U[4 * s + c]; X[4 * s + c] = 0.0; X[5 * s + c] = 0.0;
}
@compute @workgroup_size(64)
fn rkl(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = innerIndex(id); if (c < 0) { return; }
    let s = P.size; let dt = T.dt; let rate = select(X[s + c], X[2 * s + c], R.first > 0.5);
    let w = 4.0 / (P.stages * P.stages + P.stages - 2.0); let muT = R.muPrime * w; let gammaT = -R.oneMinusB * muT;
    let d = R.mu * X[4 * s + c] + R.nu * X[5 * s + c] + muT * dt * rate + gammaT * dt * X[2 * s + c];
    X[5 * s + c] = X[4 * s + c]; X[4 * s + c] = d; U[4 * s + c] = X[3 * s + c] + d;
}${trac ? (trac.local ? localTrac(trac, kappa, T0, active, dirs, axes) : tracKernels(trac, active, dirs, axes)) : ''}`;
};

// the local TRAC as mhd.js has it (Johnston et al. 2021): each cell's cutoff in X[6] (T₀) from the temperatures X[0], its flow
// along the field, its losses and its heating
const localTrac = ({ floor }, kappa, T0, active, dirs, { S, grid, wide, central, background }) => `
@compute @workgroup_size(64)
fn traclocal(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = innerIndex(id); if (c < 0) { return; }
${grid}    let s = P.size; let t = X[c]; X[6 * s + c] = t;
    var b = vec3<f32>(${[0, 1, 2].map(e => active[e] ? `0.5 * (U[${5 + e} * s + c] + U[${5 + e} * s + c + ${S[e]}])` : `U[${5 + e} * s + c]`).join(', ')})${background ? ' + behind(c)' : ''};
    let size = length(b);
    if (!(size > 0.0) || t <= ${f(1.001 * floor)}) { return; }
    b = b / size;
    let along = ${dirs.map(d => `b[${d}] * (X[c + ${S[d]}] - X[c - ${S[d]}]) * ${central(d)}`).join(' + ')};
    let way = 1.0 / sqrt(${dirs.map(d => `sq(b[${d}] / ${wide(d)})`).join(' + ')});
    let r = U[c]; let flow = dot(b, vec3<f32>(U[s + c], U[2 * s + c], U[3 * s + c])) / r; let p = max(eosPressure(r, U[4 * s + c]), P.pFloor);
    let both = sources(c); let lost = max(0.0, both.y * lambda(t * ${f(T0)}).x - both.x);
    let a = select(2.5 * p / t * abs(flow), 0.0, way * abs(along) < 0.25 * t);
    X[6 * s + c] = max(t, pow(way * (a + sqrt(a * a + ${f(4 * kappa)} * pow(t, 1.5) * lost)) / ${f(kappa)}, 0.4));
}`;

// TRAC as mhd.js has it, from the temperatures X[0] of the first stage: the bins in TB (the cutoffs, then the peaks, as bits of
// positive floats, by atomic maxima; then A_z along the bottom corners), each cell's bin in X[7] and its cutoff in X[6] (T₀). In
// a plane one invocation per column of cells walks up it, summing A_z from the faces, and hands each run of cells in one bin to
// the bins with one atomic maximum; in a column every cell does. trac: { fraction, floor (T₀), lo, width, count (A_z, code units) }
const tracKernels = ({ fraction, floor, lo, width, count }, active, dirs, { S, h, stretched, measure, grid }) => {
    const plane = active[0] && active[1] && !active[2], bottom = 2 * count, [sx, sy] = stretched;
    return `
@compute @workgroup_size(64)
fn tracclear(@builtin(global_invocation_id) id: vec3<u32>) {
    let q = i32(id.x); if (q >= ${2 * count}) { return; }
    atomicStore(&TB[q], 0u);
}
${plane ? `@compute @workgroup_size(1)
fn tracbottom() { // A_z at the bottom corners from the faces' B_y, 0 at the left
    let s = P.size; var a = 0.0;
    atomicStore(&TB[${bottom}], bitcast<u32>(a));
    for (var i = 0; i < P.nx; i++) {
        a = a - U[6 * s + P.gx + i + P.sy * P.gy] * ${sx ? `${measure(0, 'P.gx + i')}.x` : 'P.hx'};
        atomicStore(&TB[${bottom} + i + 1], bitcast<u32>(a));
    }
}
@compute @workgroup_size(64)
fn traccolumns(@builtin(global_invocation_id) id: vec3<u32>) {
    let i = i32(id.x); if (i >= P.nx) { return; }
    let s = P.size;${sx ? ` let gx = ${measure(0, 'P.gx + i')};` : ''}
    var a0 = bitcast<f32>(atomicLoad(&TB[${bottom} + i])); var a1 = bitcast<f32>(atomicLoad(&TB[${bottom} + i + 1]));
    var run = -1; var cut = 0.0; var peak = 0.0;
    for (var j = 0; j < P.ny; j++) {
        let c = P.gx + i + P.sy * (P.gy + j);${sy ? ` let gy = ${measure(1, 'P.gy + j')};` : ''}
        let n0 = a0 + U[5 * s + c] * ${sy ? 'gy.x' : 'P.hy'}; let n1 = a1 + U[5 * s + c + 1] * ${sy ? 'gy.x' : 'P.hy'}; // A_z up the two corner columns
        let k = clamp(i32(floor((0.25 * (a0 + a1 + n0 + n1) - ${f(lo)}) / ${f(width)})), 0, ${count - 1});
        a0 = n0; a1 = n1;
        let t = X[c];
        let bx = 0.5 * (U[5 * s + c] + U[5 * s + c + 1]); let by = 0.5 * (U[6 * s + c] + U[6 * s + c + P.sy]); let bz = U[7 * s + c];
        let bb = sqrt(bx * bx + by * by + bz * bz);
        var jump = 0.0; // the change of T across the cell along the field
        if (bb > 0.0) {
            let along = bx / bb * (X[c + 1] - X[c - 1]) ${sx ? '* gx.w' : '/ (2.0 * P.hx)'} + by / bb * (X[c + P.sy] - X[c - P.sy]) ${sy ? '* gy.w' : '/ (2.0 * P.hy)'};
            let inverse = sq(bx / bb / ${sx ? 'gx.x' : 'P.hx'}) + sq(by / bb / ${sy ? 'gy.x' : 'P.hy'});
            if (inverse > 0.0) { jump = abs(along) / sqrt(inverse); }
        }
        X[7 * s + c] = f32(k);
        if (k != run) {
            if (run >= 0) { atomicMax(&TB[run], bitcast<u32>(cut)); atomicMax(&TB[${count} + run], bitcast<u32>(peak)); }
            run = k; cut = 0.0; peak = 0.0;
        }
        if (jump > 0.5 * t) { cut = max(cut, t + 0.5 * jump); }
        peak = max(peak, t);
    }
    if (run >= 0) { atomicMax(&TB[run], bitcast<u32>(cut)); atomicMax(&TB[${count} + run], bitcast<u32>(peak)); }
}` : `@compute @workgroup_size(64)
fn tracline(@builtin(global_invocation_id) id: vec3<u32>) { // a column: one line
    let c = innerIndex(id); if (c < 0) { return; }
${grid}    let s = P.size; let t = X[c]; let jump = ${stretched[dirs[0]] ? `g${dirs[0]}.x * g${dirs[0]}.w` : '0.5'} * abs(X[c + ${S[dirs[0]]}] - X[c - ${S[dirs[0]]}]);
    X[7 * s + c] = 0.0;
    if (jump > 0.5 * t) { atomicMax(&TB[0], bitcast<u32>(t + 0.5 * jump)); }
    atomicMax(&TB[${count}], bitcast<u32>(t));
}`}
@compute @workgroup_size(64)
fn traccutoff(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = innerIndex(id); if (c < 0) { return; }
    let s = P.size; let k = i32(X[7 * s + c]);
    let cut = bitcast<f32>(atomicLoad(&TB[k])); let peak = bitcast<f32>(atomicLoad(&TB[${count} + k]));
    X[6 * s + c] = min(max(cut, ${f(floor)}), max(${f(fraction)} * peak, ${f(floor)}));
}`;
};

// optically thin losses (Klimchuk, Patsourakos & Cargill 2008) and heating over the step in each active cell, implicitly by Newton's
// method within [floor, the heating alone]: radiation { cooling: n_e n_H/ρ² dt-free coefficient over the rate unit, heating: { rate
// (code units), scale, axis } or { profile, axis } (the profile in the uniform HP), floor (K), maps: { from } or none } — with maps
// the heating is HM[c], plus HM[size + c] once the time (at the end of the step) reaches `from`, and the losses are HM[2 size + c]
// of themselves
const radiate = ({ cooling, heating: { rate = 0, scale = 0, axis = 1, profile = null } = {}, floor, maps = null }, { g, index, grid, middle }, tracT0 = 0) => `
fn sources(c: i32) -> vec2<f32> { // the heating and n_e n_H f, a unit of time
${grid}    let s = P.size; let r = U[c]; let i = ${index[axis]} - ${g[axis]}; let x = ${middle(axis)};
    return vec2<f32>(${maps ? `(HM[c]${maps.from !== null ? ` + select(0.0, HM[s + c], T.time >= ${f(maps.from)})` : ''})` : profile ? 'HP.v[i / 4][i % 4]' : scale > 0 ? `${f(rate)} * exp(-x / ${f(scale)})` : f(rate)}, ${f(cooling)} * r * r${maps ? ' * HM[2 * s + c]' : ''});
}
fn lambda(T: f32) -> vec2<f32> { // Λ (erg cm³ s⁻¹) and its logarithmic slope
    if (T <= 93325.43) { return vec2<f32>(1.09e-31 * T * T, 2.0); }
    if (T <= 467735.1) { return vec2<f32>(8.87e-17 / T, -1.0); }
    if (T <= 1513561.2) { return vec2<f32>(1.90e-22, 0.0); }
    if (T <= 3548133.9) { return vec2<f32>(3.53e-13 * pow(T, -1.5), -1.5); }
    if (T <= 7943282.3) { return vec2<f32>(3.46e-25 * pow(T, 1.0 / 3.0), 1.0 / 3.0); }
    if (T <= 42657951.9) { return vec2<f32>(5.49e-16 / T, -1.0); }
    return vec2<f32>(1.96e-27 * sqrt(T), 0.5);
}
// e(T) − e₀ − s (H − n²Λ(T)) and its slope in T, s = (T/T_c)^{5/2} below a TRAC cutoff T_c (none if 0)
fn radNet(r: f32, e0: f32, heat: f32, cool: f32, Tc: f32, t: f32) -> vec2<f32> {
    let L = lambda(t); let below = t < Tc; let sc = select(1.0, pow(t / max(Tc, 1e-30), 2.5), below); let net = heat - cool * L.x;
    return vec2<f32>(eosEnergyT(r, t) - e0 - sc * net, (eosEnergyT(r, t * 1.001) - eosEnergyT(r, t)) / (t * 0.001) - select(0.0, 2.5 * sc / t, below) * net + sc * cool * L.x * L.y / t);
}
@compute @workgroup_size(64)
fn radiate(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = innerIndex(id);
    if (c < 0) { return; }
    let s = P.size; let dt = T.dt; let r = U[c];
    let e0 = U[4 * s + c]; let both = sources(c); let heat = both.x * dt; let cool = both.y * dt;
    let Tc = ${tracT0 ? `X[6 * s + c] * ${f(tracT0)}` : '0.0'};
    var lo = ${f(floor)}; var hi = max(eosTemperature(r, eosPressure(r, e0)), lo) * (1.0 + heat / max(e0, 1e-30)) + lo;
    var t = clamp(eosTemperature(r, eosPressure(r, e0)), lo, hi);
    if (radNet(r, e0, heat, cool, Tc, lo).x >= 0.0) { t = lo; } else {
        for (var grow = 0; grow < 40; grow++) { if (radNet(r, e0, heat, cool, Tc, hi).x >= 0.0) { break; } hi = 2.0 * hi; }
        for (var it = 0; it < 40; it++) {
            let vs = radNet(r, e0, heat, cool, Tc, t); let value = vs.x; let slope = vs.y;
            if (value > 0.0) { hi = t; } else { lo = t; }
            var next = t - value / slope;
            if (!(next > lo && next < hi)) { next = 0.5 * (lo + hi); }
            if (abs(next - t) < 1e-6 * t) { t = next; break; }
            t = next;
        }
    }
    U[4 * s + c] = eosEnergyT(r, t);
}`;

// the page's side: the device, the buffers, the pipelines, and the tasks
let device, buffers, pipelines = {}, groups = {}, counts = {}, config, params;

const init = async ({ header: { config: c, eos }, arrays }) => {
    config = c;
    const adapter = await navigator.gpu?.requestAdapter({ powerPreference: 'high-performance' });
    if (!adapter) throw new Error('no WebGPU adapter');
    device = await adapter.requestDevice({ requiredLimits: { maxStorageBufferBindingSize: adapter.limits.maxStorageBufferBindingSize, maxBufferSize: adapter.limits.maxBufferSize, maxStorageBuffersPerShaderStage: Math.min(8, adapter.limits.maxStorageBuffersPerShaderStage) } });
    const { n, g, N, s, h, active, size, courant, floor } = config, usage = GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST | GPUBufferUsage.COPY_SRC;
    const make = count => device.createBuffer({ size: 4 * count, usage });
    buffers = { 1: make(8 * size), 2: make(8 * size), 3: make(12 * size), 4: make(24 * size), 5: make(3 * size), 6: make(8) };
    buffers[0] = device.createBuffer({ size: 80, usage: GPUBufferUsage.UNIFORM | GPUBufferUsage.COPY_DST });
    buffers.keep0 = device.createBuffer({ size: 16, usage: GPUBufferUsage.UNIFORM | GPUBufferUsage.COPY_DST });
    buffers.keep1 = device.createBuffer({ size: 16, usage: GPUBufferUsage.UNIFORM | GPUBufferUsage.COPY_DST });
    device.queue.writeBuffer(buffers.keep0, 0, new Float32Array([0, 0, 0, 0]));
    device.queue.writeBuffer(buffers.keep1, 0, new Float32Array([0.5, 0, 0, 0]));
    params = new ArrayBuffer(80);
    const ints = new Int32Array(params, 0, 12), floats = new Float32Array(params, 48, 8);
    ints.set([...n, ...g, ...N, s[1], s[2], size]);
    floats.set([...h, courant, floor.rho, floor.p, 0, config.conduction?.stages ?? 0]);
    device.queue.writeBuffer(buffers[0], 0, params);
    arrays.slice(0, 8).forEach((a, q) => device.queue.writeBuffer(buffers[1], 4 * q * size, a));
    if (config.radiation?.maps) { buffers[13] = make(3 * size); arrays.slice(8, 11).forEach((a, q) => device.queue.writeBuffer(buffers[13], 4 * q * size, a)); }
    // the state: no step yet; η of the start (its uniform part and the trigger) bounds the first step
    const ohm = typeof config.resistivity === 'number' ? { uniform: config.resistivity } : config.resistivity ?? {};
    device.queue.writeBuffer(buffers[6], 0, new Float32Array([0, config.start ?? 0, 0, 0, (ohm.uniform ?? 0) + (ohm.trigger?.eta ?? 0), 0, 0, 0]));
    if (config.radiation?.heating?.profile) {
        const profile = config.radiation.heating.profile, packed = new Float32Array(4 * Math.ceil(profile.length / 4));
        packed.set(profile);
        buffers[12] = device.createBuffer({ size: packed.byteLength, usage: GPUBufferUsage.UNIFORM | GPUBufferUsage.COPY_DST });
        device.queue.writeBuffer(buffers[12], 0, packed);
    }
    const metrics = config.metrics;
    if (metrics) {
        buffers[14] = device.createBuffer({ size: 16 * metrics.count, usage: GPUBufferUsage.UNIFORM | GPUBufferUsage.COPY_DST });
        device.queue.writeBuffer(buffers[14], 0, new Float32Array(metrics.values));
    }
    device.pushErrorScope('validation'); // a kernel bound wrongly must fail here, not leave the steps silently undone
    const module = device.createShaderModule({ code: source({ active, boundary: config.boundary, limiter: config.limiter, eos, gravity: config.gravity, fall: config.fall, edges: config.edges, radiation: config.radiation, conduction: config.conduction, resistivity: config.resistivity, open: config.open, share: config.share, metrics, background: config.background, alfven: config.floor.alfven ?? 0, friction: config.friction }) });
    const info = await module.getCompilationInfo();
    const errors = info.messages.filter(m => m.type === 'error');
    if (errors.length) throw new Error(errors.map(m => `${m.lineNum}:${m.linePos} ${m.message}`).join('\n'));
    // the kernels, their bindings and their invocation counts
    const dirs = [0, 1, 2].filter(d => active[d]), wide = d => active[d] ? n[d] + 2 : 1;
    const trac = config.conduction?.trac, plane = active[0] && active[1] && !active[2];
    const kernels = { prims: [[0, 1, 3], size, 256], speeds: [[0, 1, 3, 6, ...(trac ? [8] : [])], n[0] * n[1] * n[2], 64], timestep: [[0, 6], 1, 1] };
    for (const d of dirs) {
        kernels[`ghosts${d}`] = [[0, 1], [0, 1, 2].filter(q => q !== d).reduce((m, q) => m * (N[q] + 1), 1) * g[d], 64];
        kernels[`flux${d}`] = [[0, 1, 3, 4], [0, 1, 2].reduce((m, q) => m * (q === d ? n[q] + 1 : wide(q)), 1), 64];
        kernels[`faces${d}`] = [active[(d + 1) % 3] || active[(d + 2) % 3] ? [0, 1, 2, 5, 6, 7] : [0, 1, 2, 6, 7], [0, 1, 2].reduce((m, q) => m * (q === d ? n[q] + 1 : n[q]), 1), 64];
    }
    for (let e = 0; e < 3; e++) {
        const a = (e + 1) % 3, b = (e + 2) % 3;
        if (active[a] && active[b]) kernels[`emf${e}`] = [[0, 1, 3, 4, 5, 6], [0, 1, 2].reduce((m, q) => m * (q === a || q === b ? n[q] + 1 : n[q]), 1), 64];
    }
    kernels.curls = [[0, 3, 4], [0, 1, 2].reduce((m, q) => m * wide(q), 1), 64];
    kernels.watch = [[0, 1, 3, 4, ...(config.friction ? [6] : [])], [0, 1, 2].reduce((m, q) => m * wide(q), 1), 64];
    kernels.cells = [[0, 1, 2, 3, 4, 6, 7], n[0] * n[1] * n[2], 64];
    kernels.settle = [[0, 1, 3], n[0] * n[1] * n[2], 64];
    if (config.radiation) kernels.radiate = [[0, 1, 6, ...(trac ? [8] : []), ...(config.radiation.maps ? [13] : config.radiation.heating?.profile ? [12] : [])], n[0] * n[1] * n[2], 64];
    if (resistive(config.resistivity)) {
        buffers[10] = make(4 * size);
        kernels.eta = [[0, ...(ohm.anomalous ? [1] : []), 6, 10], [0, 1, 2].reduce((m, q) => m * (active[q] ? n[q] + 2 : 1), 1), 64]; // the state only for the current
        for (let e = 0; e < 3; e++) { // (an edge with no active direction across it has no current and reads no state)
            const reads = active[(e + 1) % 3] || active[(e + 2) % 3];
            kernels[`current${e}`] = [[0, ...(reads ? [1] : []), 10], [0, 1, 2].reduce((m, q) => m * (q === (e + 1) % 3 || q === (e + 2) % 3 ? (active[q] ? n[q] + 1 : 1) : n[q]), 1), 64];
        }
        for (const d of dirs) {
            kernels[`resistflux${d}`] = [[0, 1, 4, 10], [0, 1, 2].reduce((m, q) => m * (q === d ? n[q] + 1 : n[q]), 1), 64];
            kernels[`resistfaces${d}`] = [[0, 1, 6, ...(active[(d + 1) % 3] || active[(d + 2) % 3] ? [10] : [])], [0, 1, 2].reduce((m, q) => m * (q === d ? n[q] + 1 : n[q]), 1), 64]; // (in 1D no E moves the normal face)
        }
        kernels.resistcells = [[0, 1, 4, 6, 10], n[0] * n[1] * n[2], 64];
    }
    if (config.conduction) {
        buffers[8] = make((trac ? 8 : 6) * size);
        // the coefficients of each RKL2 stage j = 1 … S (Meyer, Balsara & Aslam 2014) that do not depend on how many stages a step
        // takes: μ_j, ν_j, μ'_j (μ̃_j = μ'_j w, w = 4/(s² + s − 2) for the s stages in use) and 1 − b_{j−1} (γ̃_j = −(1 − b_{j−1}) μ̃_j)
        const S = config.conduction.stages, bj = j => j < 2 ? 1 / 3 : (j * j + j - 2) / (2 * j * (j + 1));
        buffers.rkl = Array.from({ length: S }, (_, q) => {
            const j = q + 1, mu = j === 1 ? 1 : (2 * j - 1) / j * bj(j) / bj(j - 1), nu = j === 1 ? 0 : -(j - 1) / j * bj(j) / bj(j - 2);
            const buffer = device.createBuffer({ size: 32, usage: GPUBufferUsage.UNIFORM | GPUBufferUsage.COPY_DST });
            device.queue.writeBuffer(buffer, 0, new Float32Array([mu, nu, j === 1 ? 1 / 3 : mu, j === 1 ? 0 : 1 - bj(j - 1), j === 1 ? 1 : 0, 0, 0, 0]));
            return buffer;
        });
        kernels.heatT = [[0, 1, 8], size, 256];
        for (const d of dirs) kernels[`heatflux${d}`] = [[0, 1, 4, 8], [0, 1, 2].reduce((m, q) => m * (q === d ? n[q] + 1 : n[q]), 1), 64];
        kernels.heatrate0 = [[0, 4, 8], n[0] * n[1] * n[2], 64];
        kernels.heatrate = [[0, 4, 8], n[0] * n[1] * n[2], 64];
        kernels.heatsave = [[0, 1, 8], n[0] * n[1] * n[2], 64];
        kernels.rkl = [[0, 1, 6, 8, 9], n[0] * n[1] * n[2], 64];
        if (trac?.local) kernels.traclocal = [[0, 1, 6, 8, ...(config.radiation.maps ? [13] : config.radiation.heating?.profile ? [12] : [])], n[0] * n[1] * n[2], 64];
        else if (trac) {
            buffers[11] = make(2 * trac.count + n[0] + 1);
            kernels.tracclear = [[11], 2 * trac.count, 64];
            if (plane) { kernels.tracbottom = [[0, 1, 11], 1, 1]; kernels.traccolumns = [[0, 1, 8, 11], n[0], 64]; }
            else kernels.tracline = [[0, 8, 11], n[0] * n[1] * n[2], 64];
            kernels.traccutoff = [[0, 8, 11], n[0] * n[1] * n[2], 64];
        }
    }
    for (const [name, [bindings, count, size2]] of Object.entries(kernels)) {
        // the layout written out, so that every kernel may be handed the measures of the grid whether it reads them or not
        if (metrics) bindings.push(14);
        const layout = device.createBindGroupLayout({ entries: bindings.map(b => ({ binding: b, visibility: GPUShaderStage.COMPUTE, buffer: { type: [0, 7, 9, 12, 14].includes(b) ? 'uniform' : [2, 13].includes(b) ? 'read-only-storage' : 'storage' } })) });
        pipelines[name] = device.createComputePipeline({ layout: device.createPipelineLayout({ bindGroupLayouts: [layout] }), compute: { module, entryPoint: name } });
        const group = (keep, stage = 0) => device.createBindGroup({ layout, entries: bindings.map(b => ({ binding: b, resource: { buffer: b === 7 ? buffers[keep] : b === 9 ? buffers.rkl[stage] : buffers[b] } })) });
        groups[name] = bindings.includes(7) ? [group('keep0'), group('keep1')] : bindings.includes(9) ? buffers.rkl.map((_, q) => group(null, q)) : [group()];
        const total = Math.ceil(count / size2);
        counts[name] = total > 65535 ? [65535, Math.ceil(total / 65535)] : [total, 1];
    }
    config.dirs = dirs;
    const invalid = await device.popErrorScope();
    if (invalid) throw new Error(`WebGPU validation: ${invalid.message}`);
    return { header: { ok: true, adapter: [adapter.info?.vendor, adapter.info?.architecture].filter(Boolean).join(' / ') } };
};

// the dispatches of one step: save U, ghosts, primitives, the step, then two stages; resistivity, conduction in `stages` RKL2 stages,
// radiation
const step = (encoder, stages) => {
    encoder.copyBufferToBuffer(buffers[1], 0, buffers[2], 0, buffers[1].size);
    const pass = encoder.beginComputePass(), { dirs, active } = config;
    const go = (name, stage = 0) => { pass.setPipeline(pipelines[name]); pass.setBindGroup(0, groups[name][stage]); pass.dispatchWorkgroups(...counts[name]); };
    const refresh = () => { for (const d of dirs) go(`ghosts${d}`); go('prims'); };
    refresh(); go('speeds'); go('timestep');
    for (const stage of [0, 1]) {
        if (stage) refresh(); else { go('curls'); go('watch'); }
        for (const d of dirs) go(`flux${d}`);
        for (let e = 0; e < 3; e++) if (active[(e + 1) % 3] && active[(e + 2) % 3]) go(`emf${e}`);
        go('cells', stage);
        for (const d of dirs) go(`faces${d}`, stage);
        go('settle');
    }
    if (resistive(config.resistivity)) {
        for (const d of dirs) go(`ghosts${d}`);
        go('eta');
        for (let e = 0; e < 3; e++) go(`current${e}`);
        for (const d of dirs) go(`resistflux${d}`);
        go('resistcells');
        for (const d of dirs) go(`resistfaces${d}`);
    }
    if (config.conduction) { // RKL2: the rate at the start, then the stages, each from fresh ghosts and temperatures
        const trac = config.conduction.trac, plane = active[0] && active[1] && !active[2];
        const rate = (name, first = false) => {
            for (const d of dirs) go(`ghosts${d}`);
            go('heatT');
            if (first && trac?.local) go('traclocal');
            else if (first && trac) { go('tracclear'); if (plane) { go('tracbottom'); go('traccolumns'); } else go('tracline'); go('traccutoff'); } // TRAC's cutoffs
            for (const d of dirs) go(`heatflux${d}`);
            go(name);
        };
        rate('heatrate0', true);
        go('heatsave');
        go('rkl', 0);
        for (let j = 2; j <= stages; j++) { rate('heatrate'); go('rkl', j - 1); }
    }
    if (config.radiation) go('radiate');
    for (const d of dirs) go(`ghosts${d}`);
    pass.end();
};

// a buffer back to the page. A read that waits too long for the work before it (over 10 s, Linux with an integrated GPU) comes
// back all zeros, which no state is: it is asked for again
const read = async (buffer, count) => {
    let out;
    for (let attempt = 0; attempt < 5; attempt++) { out = await readOnce(buffer, count); if (out.some(v => v !== 0)) break; }
    return out;
};
const readOnce = async (buffer, count) => {
    const staging = device.createBuffer({ size: 4 * count, usage: GPUBufferUsage.MAP_READ | GPUBufferUsage.COPY_DST }), encoder = device.createCommandEncoder();
    encoder.copyBufferToBuffer(buffer, 0, staging, 0, 4 * count);
    device.queue.submit([encoder.finish()]);
    await staging.mapAsync(GPUMapMode.READ);
    const out = new Float32Array(staging.getMappedRange().slice(0));
    staging.destroy();
    return out;
};

// on to the time `until`, up to `batch` steps a submission and no more than take about `patience` seconds by the pace of the last
// one (a longer one would keep the GPU from the screen and, past 10 s, outlast the patience of the system), the time read back
// after each; near the end a submission holds only the steps still needed and one more (steps past `until` do nothing), so that
// `steps` counts at most one idle step. With conduction each submission gets the fewest RKL2 stages that carry the hydrodynamic
// step of the last one (a tenth to spare; the step itself is kept within what they carry), at most `conduction.stages`
let pace = 0; // seconds for a unit of work: a step is 20 of them and one for each RKL2 stage
const run = async ({ header: { until, batch = 25, patience = 0.25 } }) => {
    const floats = new Float32Array(params, 48, 8), most = config.conduction?.stages ?? 0;
    const stagesFor = ratio => Number.isFinite(ratio) ? Math.min(most, Math.max(2, Math.ceil((-1 + Math.sqrt(9 + 17.6 * ratio)) / 2))) : most;
    floats[6] = until;
    const [, start, , , , ratio0, , last] = await read(buffers[6], 8);
    let steps = 0, time = start, count = last > 0 ? Math.max(1, Math.min(batch, Math.ceil((until - time) / last) + 1)) : batch;
    const allowed = stages => pace > 0 ? Math.max(1, Math.floor(patience / (pace * (20 + stages)))) : 1;
    const near = until - 1e-6 * Math.max(Math.abs(until), 1); // reached, to the rounding of a float32 time (which may be negative)
    let stages = ratio0 > 0 ? stagesFor(ratio0) : most, stageSteps = 0;
    const started = performance.now();
    for (;;) {
        floats[7] = stages;
        count = Math.min(count, allowed(stages));
        const submitted = performance.now();
        device.queue.writeBuffer(buffers[0], 0, params);
        const encoder = device.createCommandEncoder();
        for (let q = 0; q < count; q++) step(encoder, stages);
        device.queue.submit([encoder.finish()]);
        steps += count;
        stageSteps += count * stages;
        const state = await read(buffers[6], 8), [dt, now, , , , ratio, , free] = state, bad = new Uint32Array(state.buffer)[6];
        pace = (performance.now() - submitted) / 1e3 / count / (20 + stages);
        // a run that stops moving, or whose state went non-finite (NaN compares false with everything), must not hang its caller; it
        // fails with the page still serving, so that the state can be pulled and looked into
        if (bad || !Number.isFinite(now) || !Number.isFinite(dt)) return { header: { ok: false, failed: `the state went non-finite within ${count} steps after the time ${time}`, time } };
        if (!(now > time) && now < near) return { header: { ok: false, failed: `the time stopped at ${now} (dt ${dt}) after ${steps} steps`, time } };
        time = now;
        if (time >= near) break;
        count = Math.max(1, Math.min(batch, Math.ceil((until - time) / free) + 1));
        if (most) stages = stagesFor(ratio);
    }
    return { header: { ok: true, time, steps, seconds: (performance.now() - started) / 1e3, stages: most ? stageSteps / steps : 0 } };
};

// one step and everything back, for looking into the kernels: the state of the step, W, U (and J with η)
const probe = async () => {
    const encoder = device.createCommandEncoder();
    step(encoder, config.conduction?.stages ?? 0);
    device.queue.submit([encoder.finish()]);
    const t = await read(buffers[6], 8), w = await read(buffers[3], 12 * config.size), u = await read(buffers[1], 8 * config.size);
    return { header: { ok: true }, arrays: [t, w, u, ...(buffers[10] ? [await read(buffers[10], 4 * config.size)] : [])] }; // (and J, η with resistivity)
};

// the state in the cells of a list alone, eight numbers for each: to follow a run closely without the cost of the whole
let sampler = null;
const sample = async ({ arrays: [cells] }) => {
    if (!sampler) {
        const code = `@group(0) @binding(0) var<storage, read> U: array<f32>; @group(0) @binding(1) var<storage, read> L: array<f32>; @group(0) @binding(2) var<storage, read_write> O: array<f32>;
@compute @workgroup_size(64) fn main(@builtin(global_invocation_id) id: vec3<u32>) { let q = id.x; if (q >= arrayLength(&L)) { return; } for (var v = 0u; v < 8u; v++) { O[8u * q + v] = U[v * ${config.size}u + u32(L[q])]; } }`;
        sampler = device.createComputePipeline({ layout: 'auto', compute: { module: device.createShaderModule({ code }), entryPoint: 'main' } });
    }
    const make = count => device.createBuffer({ size: 4 * count, usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST | GPUBufferUsage.COPY_SRC }), list = make(cells.length), out = make(8 * cells.length);
    device.queue.writeBuffer(list, 0, cells); // (cell numbers as floats: exact up to 2²⁴ cells)
    const encoder = device.createCommandEncoder(), pass = encoder.beginComputePass();
    pass.setPipeline(sampler);
    pass.setBindGroup(0, device.createBindGroup({ layout: sampler.getBindGroupLayout(0), entries: [buffers[1], list, out].map((buffer, binding) => ({ binding, resource: { buffer } })) }));
    pass.dispatchWorkgroups(Math.ceil(cells.length / 64));
    pass.end();
    device.queue.submit([encoder.finish()]);
    const values = await read(out, 8 * cells.length);
    list.destroy(); out.destroy();
    return { header: { ok: true }, arrays: [values] };
};

const state = async () => {
    const all = await read(buffers[1], 8 * config.size), size = config.size;
    return { header: { ok: true }, arrays: Array.from({ length: 8 }, (_, q) => all.slice(q * size, (q + 1) * size)) };
};

if (typeof window !== 'undefined') {
    const handlers = { init, run, state, sample, probe };
    for (;;) {
        const message = decode(await (await fetch('/work')).arrayBuffer()), task = message.header.task;
        if (task === 'close') { await send({ ok: true }); break; }
        try {
            const { header, arrays } = await handlers[task](message);
            await send(header, arrays);
        } catch (error) {
            await send({ error: String(error?.stack ?? error) });
            break;
        }
    }
}
