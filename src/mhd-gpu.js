// The MHD core on the GPU (stage 5): mhd.js kernel for kernel in WGSL, single precision, run through WebGPU in a page of headless
// Chrome driven by mhd-device.js. The shader is written for the grid it gets: its active directions, boundaries, limiter and
// equation of state (WGSL from eos.js) are spliced in. All variables of a kind share a buffer (U: ρ, ρv, e, B; U0 its copy at the
// start of a step; W: v, p and the cell field, then the internal energy per mass that crosses each face, e by its own equation
// and the marks of `watch`; F: the fluxes of each direction and the velocity at each face; E: the edge EMFs), so that no kernel
// binds more than eight; the measures of stretched axes come in a uniform buffer, a background field is worked out in place. The
// state holds the internal energy e and not the total, which a stage makes up from it: in single precision the difference of the
// total and the magnetic energy would lose the heat of a low-β plasma. The step is found on the GPU (the fastest signal by an
// atomic maximum), and until a run ends only the time and what tells a broken state come back. Tasks from Node: init (the grid and
// the state), run (on to a time), state (U back), load (a U changed outside in its place), sample (U in some
// cells, and what the resistivity does there), close

import { places } from './shell-lines.js';
import { alphas, chis, tops } from './thread.js';
import { T1, bend, fraction, sinking, start, surge } from './transition.js';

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
const spare = 1.02; // the stages of conduction carry a little more than the rate asks for (mhd.js)
const tied = kind => kind === 'linetied' || kind === 'foot' || kind === 'reservoir'; // the field is tied to it
const stratified = kind => kind === 'hydrostatic' || (tied(kind) && kind !== 'reservoir') || kind === 'open'; // the atmosphere continued in balance
const conducting = kind => kind === 'wall' || tied(kind); // no tangential E on it
// WGSL that zeroes `name` on an edge lying in a conducting end of axis d (index i along d: g at the low end, g + n at the high end)
const onConductor = (kinds, d, i, g, n, name) => {
    const [low, high] = Array.isArray(kinds) ? kinds : [kinds, kinds], at = [...(conducting(low) ? [`i == ${g}`] : []), ...(conducting(high) ? [`i == ${g} + ${n}`] : [])];
    return at.length ? `    { let i = ${i}; if (${at.join(' || ')}) { ${name} = 0.0; } } // no tangential E on a conductor\n` : '';
};

// the WGSL of a grid: active [bool × 3], boundary ['periodic' | 'outflow' | 'wall' | 'hydrostatic' × 3], limiter 'mp5' | 'mc' |
// 'vanLeer', eos (WGSL source)
export const source = ({ active, boundary, limiter, eos, gravity = [0, 0, 0], fall = 0, edges = null, radiation = null, conduction = null, resistivity = 0, open = null, share = 0.125, metrics = null, background = null, alfven = 0, friction = null, courant = 0.7, sphere = null }) => {
    const careful = Math.min(4, 2 / courant - 1); // the bound of the quartics for ρ and p (as mhd.js)
    const dirs = [0, 1, 2].filter(d => active[d]), S = ['1', 'P.sy', 'P.sz'], n = ['P.nx', 'P.ny', 'P.nz'], g = ['P.gx', 'P.gy', 'P.gz'], N = ['P.Nx', 'P.Ny', 'P.Nz'], h = ['P.hx', 'P.hy', 'P.hz'];
    const fifth = limiter === 'mp5', reach = fifth ? 3 : 2; // the cells on either side of a face that its states are made from
    const lim = `fn limit(a: f32, b: f32) -> f32 { if (a * b <= 0.0) { return 0.0; } return ${limiter === 'vanLeer' ? '2.0 * a * b / (a + b)' : 'sign(a) * min(min(2.0 * abs(a), 2.0 * abs(b)), 0.5 * abs(a + b))'}; }
${fifth || sphere?.rows.length ? `// the value on a face of a cell less its mean, by a quartic under the limiter of Suresh & Huynh (1997), as mhd.js has it: from the
// differences to the cell of those two and one behind it, one and two ahead, and the bound on what lies behind
fn least(a: f32, b: f32, c: f32, d: f32) -> f32 { return max(0.0, min(min(a, b), min(c, d))) + min(0.0, max(max(a, b), max(c, d))); }
fn quartic(A: f32, B: f32, D: f32, E: f32, bound: f32) -> f32 {
    let here = B + D; let after = E - 2.0 * D; let flat = 0.5 * (D - least(2.0 * here - after, 2.0 * after - here, here, after));
    let before = A - 2.0 * B; let steep = 4.0 / 3.0 * least(2.0 * here - before, 2.0 * before - here, here, before) - 0.5 * B; let back = -bound * B;
    let low = max(min(0.0, min(D, flat)), min(0.0, min(back, steep))); let high = min(max(0.0, max(D, flat)), max(0.0, max(back, steep)));
    return min(max((2.0 * A - 13.0 * B + 27.0 * D - 3.0 * E) / 60.0, low), high);
}
` : ''}${fifth ? `fn sides(a: f32, b: f32, c: f32, d: f32, e: f32, f: f32, bound: f32) -> vec2<f32> { // from the six cells about the face, from the lowest up
    return vec2<f32>(c + quartic(a - c, b - c, d - c, e - c, bound), d + quartic(f - d, e - d, c - d, b - d, bound));
}` : `fn sides(b: f32, c: f32, d: f32, e: f32, bound: f32) -> vec2<f32> { return vec2<f32>(c + 0.5 * limit(c - b, d - c), d + 0.5 * limit(d - e, c - d)); } // by lines, from the four cells about the face`}`;
    // the measures of the grid at the cell c: of an axis of equal cells constants, of a stretched one read from G by the index
    // along it, (the width of the cell, the way to its middle from that of the cell below, its middle, one over the way between
    // the middles of its two neighbors); `grid` reads them in a kernel, once it has c, into g0, g1 and g2, their indices into i0,
    // i1 and i2
    const stretched = metrics?.stretched ?? [false, false, false], index = ['c % P.sy', '(c / P.sy) % (P.Ny + 1)', 'c / P.sz'];
    const measure = (d, i) => `G.v[${metrics.offset[d]} + ${i}]`;
    // of a shell (shell.js) every axis has more of them, block after block: along r (Δr, the gap, r, one over the straddle), (the mean and
    // the difference of what the two faces weigh, the mean for what goes by its lever, 1/R), (r₋, r₊, R, gravity), (1/Δr, 1/r̄, gravity as it
    // acts on the cell, –); along θ (as along r), (the same mean and difference over 1/R, both for the lever), (the sines of the two faces, S,
    // the cells of a group), (the sine and the cosine of the middle, whether it is near a pole, 1/S); along φ (as along r), (the cosine and the
    // sine of the middle, 1/Δφ, –)
    const block = (d, q, i) => `G.v[${metrics.offset[d]} + ${q} * ${N[d]} + ${q} + ${i}]`;
    const grid = sphere ? `    let i0 = ${index[0]}; let i1 = ${index[1]}; let i2 = ${index[2]}; let g0 = ${measure(0, 'i0')}; let g1 = ${measure(1, 'i1')}; let g2 = ${measure(2, 'i2')}; let r1 = ${block(0, 1, 'i0')}; let r2 = ${block(0, 2, 'i0')}; let r3 = ${block(0, 3, 'i0')}; let t1 = ${block(1, 1, 'i1')}; let t2 = ${block(1, 2, 'i1')}; let t3 = ${block(1, 3, 'i1')}; let p1 = ${block(2, 1, 'i2')};\n`
        : dirs.filter(d => stretched[d]).map(d => `    let i${d} = ${index[d]}; let g${d} = ${measure(d, `i${d}`)};\n`).join('');
    const scale = ['1.0', 'r2.z', '(r2.z * t2.z)'], grouped = !!sphere?.rows.length; // lengths along θ and φ
    const wide = d => sphere ? d ? `(g${d}.x * ${scale[d]})` : 'g0.x' : stretched[d] ? `g${d}.x` : h[d], gap = d => sphere ? d ? `(g${d}.y * ${scale[d]})` : 'g0.y' : stretched[d] ? `g${d}.y` : h[d], central = d => sphere ? d ? `(g${d}.w / ${d === 2 ? `(${scale[2]} * select(1.0, -1.0, t3.x < 0.0))` : scale[d]})` : 'g0.w' : stretched[d] ? `g${d}.w` : `(0.5 / ${h[d]})`;
    const broad = d => d === 2 && grouped ? `(${wide(2)} * many)` : wide(d); // in `watch`, beyond the poles too
    const apart = d => d === 2 && grouped ? `(${wide(2)} * t2.w)` : wide(d); // the width that the step has to do with: that of a group
    // what leaves a cell through its two faces along d, where \`up\` and \`down\` cross them, over its volume; \`less\`: taken off both; by its
    // lever for a momentum along another axis; and Stokes for the part q of the field (shell.js: net, turned, around)
    const weights = ['r1.x, r1.y', 't1.x * r1.w, t1.y * r1.w', 'p1.z * r1.w * t3.w, 0.0'], levers = ['r1.z, 3.0 * r1.w', 't1.z * r1.w, t1.w * r1.w', weights[2]];
    const net = (d, up, down, less = '0.0') => sphere ? `shed(${up}, ${down}, ${less}, ${weights[d]})` : `(${up} - ${down}) / ${wide(d)}`;
    const turned = (d, up, down) => `shed(${up}, ${down}, 0.0, ${levers[d]})`, onFace = (d, way) => `(${weights[d].split(', ')[0]} ${way > 0 ? '+' : '-'} 0.5 * ${weights[d].split(', ')[1]})`; // (the share of one face alone)
    const around = (q, d, up, down) => sphere ? `shed(${up}, ${down}, 0.0, ${d === 0 ? 'r3.x, r3.y' : d === 1 ? q === 0 ? 't1.x / r2.x, t1.y / r2.x' : 'r1.w / g1.x, 0.0' : q === 0 ? 'p1.z * t3.w / r2.x, 0.0' : `p1.z * r1.w / ${active[1] ? 't2.x' : 't2.z'}, 0.0`})` : `(${up} - ${down}) / ${wide(d)}`;
    const halves = (q, a, c) => sphere && q === 0 ? `(0.5 * r1.w * (r2.x * ${a}[${5 + q} * s + ${c}] + r2.y * ${a}[${5 + q} * s + ${c} + ${S[q]}]))` : `0.5 * (${a}[${5 + q} * s + ${c}] + ${a}[${5 + q} * s + ${c} + ${S[q]}])`; // the field at the middle of the cell c, whose measures are at hand, from its faces
    const middle = d => stretched[d] ? `g${d}.z` : `((f32(${index[d]} - ${g[d]}) + 0.5) * ${h[d]})`;
    // a background field split off the state (as mhd.js): at the middle of a cell and of the face below it, worked out where it
    // is needed
    const width = (d, i) => stretched[d] ? `${measure(d, i)}.x` : h[d], center = (d, i) => stretched[d] ? `${measure(d, i)}.z` : `((f32(${i} - ${g[d]}) + 0.5) * ${h[d]})`;
    const places = background === 'faces' ? `
@group(0) @binding(15) var<storage, read> BG: array<f32>; // the background on the low faces of the cells, then in their middles (as mhd.js, \`steady\`)
fn behind(c: i32) -> vec3<f32> { let s = P.size; return vec3<f32>(BG[3 * s + c], BG[4 * s + c], BG[5 * s + c]); }
${dirs.map(d => `fn behindFace${d}(c: i32) -> vec3<f32> { let s = P.size; return vec3<f32>(${[0, 1, 2].map(q => q === d ? `BG[${q} * s + c]` : `0.5 * (BG[${3 + q} * s + c - ${S[d]}] + BG[${3 + q} * s + c])`).join(', ')}); }`).join('\n')}` : background ? `${background}
fn place(c: i32) -> vec3<i32> { return vec3<i32>(c % P.sy, (c / P.sy) % (P.Ny + 1), c / P.sz); }
fn behind(c: i32) -> vec3<f32> { let i = place(c); return background(vec3<f32>(${[0, 1, 2].map(d => center(d, `i[${d}]`)).join(', ')})); }
${dirs.map(d => `fn behindFace${d}(c: i32) -> vec3<f32> { let i = place(c); return background(vec3<f32>(${[0, 1, 2].map(q => q === d ? `${center(q, `i[${q}]`)} - 0.5 * ${width(q, `i[${q}]`)}` : center(q, `i[${q}]`)).join(', ')})); }`).join('\n')}` : '';
    // gravity in the i-th cell along d: uniform, or falling with the height, the ghosts' that of the last cell
    const weight = (d, i) => sphere ? d === 0 && gravity[0] ? `${block(0, 2, i)}.w` : '0.0' : fall && gravity[d] ? `(${f(gravity[d])} / sq(1.0 + clamp(${center(d, i)}, ${f(edges[d][0])}, ${f(edges[d][1])}) / ${f(fall)}))` : f(gravity[d]);
    const periodic = boundary.map(b => (Array.isArray(b) ? b[0] : b) === 'periodic');
    const feet = [0, 1, 2].map(d => [].concat(boundary[d], boundary[d]).slice(0, 2).map(kind => active[d] && kind === 'foot')), rooted = dirs.some(d => feet[d][0] || feet[d][1]), foot = conduction?.foot;
    const fed = [0, 1].map(e => active[0] && [].concat(boundary[0], boundary[0])[Array.isArray(boundary[0]) ? e : 0] === 'reservoir'); // (a shell that stands on one, or hangs under it)
    const onFoot = (d, c = 'c') => { const i = index[d].replace(/\bc\b/, c); return [...(feet[d][0] ? [`${i} == ${g[d]}`] : []), ...(feet[d][1] ? [`${i} == ${g[d]} + ${n[d]} - 1`] : [])].join(' || '); }; // whether a cell stands on one along d
    const halved = d => [onFoot(d), d === 0 && fed[0] && `${index[0]} == ${g[0]}`, d === 0 && fed[1] && `${index[0]} == ${g[0]} + ${n[0]} - 1`].filter(Boolean).join(' || ');
    const inverseSquares = dirs.map(d => `${halved(d) ? `select(1.0, 1.5, ${halved(d)})` : '1.0'} / (${apart(d)} * ${apart(d)})`).join(' + '); // Σ 1/h² of a cell, half the way to a foot
    // the transition region under a foot (transition.js), function by function
    const exponential = v => (v === 0 ? '0.0' : v.toExponential()), listed = a => a.map(exponential).join(', '), pieces = tops.length, G = foot?.gamma, of = (d, c) => width(d, `(${index[d].replace(/\bc\b/, c)})`);
    const aims = dirs.filter(d => feet[d][0] || feet[d][1] || (d === 0 && (fed[0] || fed[1]))).map(d => `// the direction of the field up from a foot normal to ${'xyz'[d]} (way 1: at the low end), in x, y, z, and the share of the normal in it
fn aim${d}(c: i32, way: f32) -> vec4<f32> {
    let s = P.size; let m = c - ${S[d]}; var b = vec3<f32>(${[0, 1, 2].map(e => (e === d || !active[e] ? (e === d ? `U[${5 + e} * s + c]` : `0.5 * (U[${5 + e} * s + m] + U[${5 + e} * s + c])`) : `0.25 * (U[${5 + e} * s + m] + U[${5 + e} * s + m + ${S[e]}] + U[${5 + e} * s + c] + U[${5 + e} * s + c + ${S[e]}])`)).join(', ')})${background ? ` + behindFace${d}(c)` : ''};
    let size = length(b) * select(1.0, -1.0, b[${d}] * way < 0.0); if (size == 0.0) { return vec4<f32>(); }
    b = b / size; return vec4<f32>(b, b[${d}] * way);
}`).join('\n');
    const region = !rooted ? aims : `
const ENDS = array<f32, ${pieces}>(${listed(tops.map(v => (Number.isFinite(v) ? v / T1 : 1e9)))}); // of the pieces of the losses, over T₁
const CHIS = array<f32, ${pieces}>(${listed(chis.map((v, q) => v * T1 ** alphas[q] / (chis[1] * T1 ** alphas[1])))}); // Λ/Λ(T₁) = CHIS x^POWERS, x = T/T₁
const POWERS = array<f32, ${pieces}>(${listed(alphas)});
fn passing(z: f32) -> vec2<f32> {
    let A = ${f(fraction[2])} + z * (${f(fraction[1])} + z * ${f(fraction[0])}); let B = 1.0 + z * (${f(fraction[4])} + z * ${f(fraction[3])}); let y = (1.0 - z) * (1.0 + z); let value = y * A / B;
    return vec2<f32>(value, (y * (${f(fraction[1])} + ${f(2 * fraction[0])} * z) - 2.0 * z * A - value * (${f(fraction[4])} + ${f(2 * fraction[3])} * z)) / B);
}
fn lifting(r: f32) -> f32 { var z = 1.0 / (1.0 + 0.93 * r); for (var n = 0; n < 4; n++) { let v = passing(z); z -= (v.x - r * z) / (v.y - r); } return 1.0 / z; }
fn between(a: f32, b: f32, p: f32) -> f32 { if (abs(p) < 1e-6) { return log(b / a); } return (pow(b, p) - pow(a, p)) / p; }
fn halfway(T: f32) -> vec2<f32> {
    let t = T * ${exponential(1 / T1)}; if (t <= 1.02) { return vec2<f32>(0.5, 1.0); }
    var ends = ENDS; var chi = CHIS; var powers = POWERS; let U = pow(t, 3.5) - 1.0; let top = pow(1.0 + 2.0 * U, 2.0 / 7.0);
    var low = 0.0; var weighed = 0.0; var all = 0.0; var own = 1.0; var from_ = 1.0;
    for (var q = 0; q < ${pieces}; q++) {
        if (from_ >= top) { break; } if (ends[q] <= from_) { continue; }
        if (from_ < t) { let to = min(ends[q], t); low += chi[q] * between(from_, to, powers[q] + 1.5); weighed += chi[q] * between(from_, to, powers[q] + 5.0); }
        all += chi[q] * between(from_, min(ends[q], top), powers[q] + 1.5);
        if (t > from_ && t <= ends[q]) { own = chi[q] * pow(t, powers[q] - 2.0); }
        from_ = ends[q];
    }
    return vec2<f32>(3.5 / (U * U) * ((1.0 + U) * low - weighed) / own, 1.75 / U * all / own);
}
fn sinks(T: f32) -> f32 { // as in transition.js: how much faster gas of T sinks than gas of T₁
    let t = min(T * ${exponential(1 / T1)}, 1.0); var ends = ENDS; var chi = CHIS; var powers = POWERS; var sum = 0.0; var from_ = ${exponential(start / T1)};
    for (var q = 0; q < ${pieces}; q++) { if (from_ >= t) { break; } let to = min(ends[q], t); if (to <= from_) { continue; } sum += between(from_, to, 3.0 - powers[q]) / chi[q]; from_ = to; }
    let whole = ${exponential(sinking(T1) * chis[1] * T1 ** (alphas[1] - 3))}; return whole / max(sum, 1e-4 * whole);
}
fn reaching(rest: f32, warm: f32, through: f32) -> vec2<f32> {
    if (through >= 0.0) { let all = max(0.0, rest); let D = 1.0 + warm * through; return vec2<f32>(all / D, -all * warm / (D * D)); }
    let q = rest - warm * through; return select(vec2<f32>(), vec2<f32>(q, -warm), q > 0.0);
}
fn pushed(r: f32, pf: f32, c: f32, p: f32) -> vec2<f32> {
    if (p >= pf) { let heavy = p + ${f((G - 1) / (G + 1))} * pf; let v = sqrt(${f(2 / (G + 1))} / (r * heavy)); return vec2<f32>((p - pf) * v, v * (1.0 - 0.5 * (p - pf) / heavy)); }
    let x = pow(p / pf, ${f((G - 1) / (2 * G))}); return vec2<f32>(${f(2 / (G - 1))} * c * (x - 1.0), ${f(1 / G)} * c * x / p);
}
fn pressed(r: f32, pf: f32, c: f32, w: f32) -> f32 {
    if (w > 0.0) { let a = ${f((G + 1) / 4)} * w; return pf + r * w * (a + sqrt(a * a + c * c)); }
    return pf * pow(max(1e-7, 1.0 + ${f((G - 1) / 2)} * w / c), ${f(2 * G / (G - 1))});
}
${foot.upright ? `fn drain(r: f32, v: f32, pf: f32, c: f32, sink: f32) -> vec3<f32> { // the flux of mass through a hole under the gas, what the momentum has over pf, the speed that goes with the heat above
    let star = max(0.0, ${f(2 / (G + 1))} * (c - ${f((G - 1) / 2)} * v)); let streams = -v >= c; let x = star / c; let J = select(-r * star * pow(x, ${f(2 / (G - 1))}), r * v, streams); let most = -sink * pf * pf;
    if (J < most) { return vec3<f32>(most, most * most / r, most / r); }
    return select(vec3<f32>(J, pf * (pow(x, ${f(2 * G / (G - 1))}) - 1.0) - J * star, J / r), vec3<f32>(J, J * v, v), streams);
}
` : ''}struct Pour { rest: f32, warm: f32, plain: f32, part: f32, sink: f32 }
fn pour(own: i32, h: f32, T: f32) -> Pour { // the cell on the foot, half of the way along the field through it, its temperature (K)
    let t = T * ${exponential(1 / (conduction.T0))}; var plain = ${f(conduction.kappa * 2 / 7)} * max(0.0, pow(t, 3.5) - ${f(foot.T1 ** 3.5)}) / h;
${conduction.saturation ? `    { let tf = 0.5 * (t + ${f(foot.T1)}); plain = plain / (1.0 + (plain${conduction.reach ? ` + ${f(conduction.kappa / conduction.reach)} * pow(tf, 3.5)` : ''}) / (${f(conduction.csat)} * U[own] * t / tf * pow(tf, 1.5))); }\n` : ''}    let both = sources(own); let light = both.y * lambda(T).x; let lost = h * light * halfway(T).x; var part = 0.0; if (plain > 0.0) { part = min(0.5, lost / plain); }
    var net = h * 0.5 * both.x - lost * (1.0 + ${f(bend[0])} * part); if (net < 0.0 && lost > plain) { net *= 1.0 - min(1.0, both.x / light) * (1.0 - sqrt(plain / lost)); }
    let rest = plain + net;
    return Pour(rest, ${f(5 / 7)} * max(0.0, T * ${exponential(1 / T1)} - 1.0), plain, part, ${exponential(foot.settle)} * sinks(T) * h);
}
fn footing(r: f32, u: f32, pf: f32, c: f32, w: Pour${foot.upright ? ', wide: f32' : ''}) -> vec4<f32> { // p, J, what goes through (over the heat if it rises), and the most heat that is taken
    let down = ${f(foot.down)}${foot.upright ? ' * wide' : ''}; let hot = ${f(foot.hot)}; let least = 1e-4 * pf * down; let R = max(w.rest, least); let bound = ${f(surge)} * r * c;
    if (u + pushed(r, pf, c, R / down).x <= 0.0) { // gas falls (as in transition.js)
        let star = ${f(2 / (G + 1))} * (c - ${f((G - 1) / 2)} * u); let sonic = max(star, 0.0) / c; let streams = -u >= c; let out = select(r * star * pow(sonic, ${f(2 / (G - 1))}), -r * u, streams);
        var lo = 0.0; var hi = pressed(r, pf, c, -u); var p = 0.7 * hi; var J = 0.0;
        for (var n = 0; n <= 24; n++) {
            let wave = pushed(r, pf, c, p); let free = r * (u + wave.x); let given = max(-out, min(0.0, free)); let dgiven = select(r * wave.y, 0.0, free < -out);
            let heat = reaching(w.rest, w.warm, given * hot); let q = max(least, heat.x); let dq = select(0.0, heat.y * hot * dgiven, heat.x > least); let z = p * down / q; let K = passing(z);
            var taken = q * K.x / hot; var dtaken = (dq * K.x + K.y * (down - z * dq)) / hot;
            if (taken < -w.sink * p * p) { taken = -w.sink * p * p; dtaken = -2.0 * w.sink * p; }
            J = given; if (given > taken) { hi = p; } else { lo = p; }
            var next = p - (given - taken) / (dgiven - dtaken);
            if (abs(next - p) < 3e-7 * p) { break; }
            if (!(next > lo && next < hi)) { next = 0.5 * (lo + hi); }
            p = next;
        }
        if (J <= -out) { p = select(pf * pow(sonic, ${f(2 * G / (G - 1))}), pf, streams); }
        return vec4<f32>(p, J, J * hot, 1e30);
    }
    let first = min(bound, 0.8 * R / ((1.0 + 0.8 * w.warm) * hot)); var z = min(0.9, max(pressed(r, pf, c, first / r - u), 1e-3 * pf) * down * (1.0 + 0.8 * w.warm) / R);
    var lo = 0.0; var hi = 1.0; var p = pf; var J = 0.0; var through = 0.0;
    for (var n = 0; n <= 24; n++) {
        let v = passing(z); let q = reaching(R, w.warm, v.x); let slope = (q.x + z * q.y * v.y) / down;
        p = q.x * z / down; J = q.x * v.x / hot; let dJ = (q.x + v.x * q.y) * v.y / hot; through = v.x;
        if (n == 24) { break; }
        let wave = pushed(r, pf, c, p); let held = J > bound; let off = r * (u + wave.x) - min(J, bound);
        if (off > 0.0) { hi = z; } else { lo = z; }
        var next = z - off / (r * wave.y * slope - select(dJ, 0.0, held));
        if (abs(next - z) < 3e-7 * z) { break; }
        if (!(next > lo && next < hi)) { next = 0.5 * (lo + hi); }
        z = next;
    }
    var spends = 1e30;
    if (J > bound) { J = bound; p = pressed(r, pf, c, bound / r - u); let P = max(p, J * ${f(foot.slow)}) * down; spends = P * lifting(J * hot / P); through = J * hot / spends; }
    return vec4<f32>(max(p, J * ${f(foot.slow)}), J, through, spends);
}
${aims}
// what a cell that stands on a foot radiates over what its mean temperature T gives, \`cooling\` its n_e n_H f
fn steeper(c: i32, T: f32, cooling: f32) -> f32 {
    if (T <= ${f(1.02 * T1)} || !(cooling > 0.0)) { return 1.0; }
${sphere ? grid : ''}    var down = 0.0; var part = 0.0;
${dirs.flatMap(d => [1, -1].filter(way => feet[d][way > 0 ? 0 : 1]).map(way => `    if (${index[d]} == ${way > 0 ? g[d] : `${g[d]} + ${n[d]} - 1`}) { let a = aim${d}(${way > 0 ? 'c' : `c + ${S[d]}`}, ${way > 0 ? '1.0' : '-1.0'}); if (a.w > 0.0) { let w = pour(c, 0.5 * ${of(d, 'c')} / a.w, T); down += w.plain * a.w ${sphere ? `* ${onFace(d, -way)}` : `/ ${of(d, 'c')}`}; part = max(part, w.part); } }`)).join('\n')}
    return 1.0 + (halfway(T).y * (1.0 + ${f(bend[1])} * part * part) - 1.0) * min(1.0, down / (cooling * lambda(T).x));
}`;
    const axes = { S, g, n, N, h, stretched, index, measure, block, grid, wide, gap, central, middle, background, feet, onFoot, inverseSquares, of, foot, sphere, grouped, net, onFace, halves, scale, fed };
    // what a curved cell adds (as mhd.js): the pressure of the cell, taken off the fluxes of the momentum along its axis, the stresses along the
    // sphere, in a turning frame with the whole velocity about the axis, gravity, and their work
    const omega = sphere?.rotation ?? 0, bending = `let speed = m / r; let bb = ${background ? 'behind(c)' : 'vec3<f32>()'}; let press = W[3 * s + c] + 0.5 * dot(b, b) + dot(b, bb); let away = r2.z * t2.z; let swift = speed.z${omega ? ` + ${f(omega)} * away` : ''};
    let across = r * speed.y * speed.y - b.y * (b.y + 2.0 * bb.y); let turning = r * swift * swift - b.z * (b.z + 2.0 * bb.z); let skew = select(0.0, r * speed.y * speed.z - b.y * b.z - bb.y * b.z - b.y * bb.z, t3.z > 0.5);
    let gravity = array<f32, 5>(0.0, (across + turning) * r1.w + r * r3.z, turning * t1.y * r1.w, -skew * t1.y * r1.w, ${gravity[0] ? `r2.w * r1.w * (${onFace(0, 1)} * F[c + 1] * r2.x * (r2.y - r2.z) - ${onFace(0, -1)} * F[c] * r2.y * (r2.x - r2.z))` : '0.0'});`;
    // the v-th variable of a cell by what crosses its two faces along d
    const crossing = d => `var by = vec2<f32>(${weights[d]}); var less = 0.0; ${d === 0 ? `if (v == 1) { less = press; } else if (v == 2 || v == 3) { by = vec2<f32>(${levers[0]}); } else if (v >= 5) { by = r3.xy; }`
        : d === 1 ? `if (v == 2) { less = press; } else if (v == 3 && t3.z < 0.5) { by = vec2<f32>(${levers[1]}); } else if (v >= 5) { by = vec2<f32>(r1.w / g1.x, 0.0); }` : 'if (v >= 5) { by = vec2<f32>(p1.z * r1.w / t2.z, 0.0); }'} rate -= shed(up, down, less, by.x, by.y);${omega && d < 2 ? `
          if (v == 3 && t3.z > 0.5) { rate -= ${f(omega)} * t2.z * ${d ? 't1.y * ' : ''}(F[${d * 8} * s + c + ${S[d]}] + F[${d * 8} * s + c]); } // (beside the axis: the Coriolis force by what passes the faces)
          if ((v == 3 && t3.z < 0.5) || v == 4) { let more = F[${d * 8} * s + c + ${S[d]}]; let gone = F[${d * 8} * s + c]; rate += select(${f(-omega)}, ${f(omega ** 2 / 2)} * away, v == 4) * ${d === 0 ? `t2.z * r1.w * (${onFace(0, 1)} * more * (r2.y - r2.z) * (r2.y + r2.z) - ${onFace(0, -1)} * gone * (r2.x - r2.z) * (r2.x + r2.z))` : `r2.z * t3.w * (${onFace(1, 1)} * more * (t2.y - t2.z) * (t2.y + t2.z) - ${onFace(1, -1)} * gone * (t2.x - t2.z) * (t2.x + t2.z))`}; }` : ''}`;
    // a vector of the cell beside by the directions of the cell at hand
    const nearby = (d, v, way) => sphere && d ? `${d === 1 ? 'downTheMeridian' : 'alongTheParallel'}(${v}, ${way > 0 ? `${measure(d, `i${d} + 1`)}.y` : `-g${d}.y`}${d === 2 ? ', t3.xy' : ''})` : v;
    const curved = sphere ? `
fn teeth(before: f32, here: f32, after: f32) -> f32 { if (before * here < 0.0 && here * after < 0.0) { return sign(here) * min(abs(before), min(abs(here), abs(after))); } return 0.0; } // (mhd.js)
fn shed(up: f32, down: f32, less: f32, mean: f32, more: f32) -> f32 { return (up - down) * mean + (0.5 * (up + down) - less) * more; } // (shell.js)
fn downTheMeridian(v: vec3<f32>, a: f32) -> vec3<f32> { let c = cos(a); let s = sin(a); return vec3<f32>(c * v.x - s * v.y, s * v.x + c * v.y, v.z); }
fn alongTheParallel(v: vec3<f32>, a: f32, at: vec2<f32>) -> vec3<f32> { // at: the sine and the cosine of the colatitude
    let c = cos(a); let s = sin(a); let level = v.x * at.x + v.y * at.y; let up = v.x * at.y - v.y * at.x; let x = c * level - s * v.z;
    return vec3<f32>(x * at.x + up * at.y, x * at.y - up * at.x, s * level + c * v.z);
}` : '';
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

    // the states on the two sides of the faces normal to d and the fluxes across them. The variables are taken one by one, so that a
    // thread never holds all the cells about its face at once: kernels that did ran out of registers on an integrated GPU, kept the
    // rest in memory and took a quarter longer
    const flux = d => {
        const t1 = (d + 1) % 3, t2 = (d + 2) % 3, sd = S[d], pulled = !!gravity[d], uneven = stretched[d] || (fall && pulled), all = Array.from({ length: 2 * reach }, (_, i) => i);
        const more = background ? ', b0: vec3<f32>' : '', b0 = background ? ', b0' : '', plus = q => background ? ` + b0[${q}]` : '', cell = i => i === reach ? 'c' : `c ${i < reach ? '-' : '+'} ${Math.abs(i - reach)} * sd`;
        const value = { rho: i => `U[${i}]`, vn: i => `W[${d} * size + ${i}]`, vt1: i => `W[${t1} * size + ${i}]`, vt2: i => `W[${t2} * size + ${i}]`, p: i => `W[3 * size + ${i}]`, bt1: i => `W[${4 + t1} * size + ${i}]`, bt2: i => `W[${4 + t2} * size + ${i}]`, bn: i => `W[${4 + d} * size + ${i}]` };
        // the weight of a cell (per area): its density times gravity and its width
        const heavy = (i, o) => `${value.rho(i)} * ${uneven ? `${weight(d, `(at${o})`)} * ${width(d, `at${o}`)}` : `${f(gravity[d])} * ${h[d]}`}`, offset = i => i === reach ? '' : ` ${i < reach ? '-' : '+'} ${Math.abs(i - reach)}`;
        const inner = [reach - 2, reach - 1, reach, reach + 1]; // the four cells whose total pressures decide whether the middle two are held in
        const most = (q, name, i) => fifth && (name === 'rho' || name === 'p') ? `min(${q}, ${f(1 + careful)} * q${i})` : q; // (as mhd.js: no more of either on a face than 1 + the bound times what the cell holds)
        const block = (name, slot, extra = '') => `    { ${all.map(i => `let q${i} = ${value[name](cell(i))};`).join(' ')} let q = sides(${all.map(i => `q${i}`).join(', ')}, ${name === 'rho' || name === 'p' ? f(careful) : '4.0'}); l.${slot} = ${most('q.x', name, reach - 1)}; r.${slot} = ${most('q.y', name, reach)};${extra} }`;
        // the pressure about the balance carried out from the cell, each neighbor half its weight and half that of the next further
        // on (as mhd.js); up the axis for the side below the face, down it for the one above
        const balanced = `    { ${all.map(i => `let q${i} = ${value.p(cell(i))};`).join(' ')} press = vec4<f32>(${inner.map(i => `q${i}`).join(', ')});
        let own = vec2<f32>(q${reach - 1}, q${reach}); let half = vec2<f32>(0.5 * g${reach - 1}, -0.5 * g${reach});
        let B = vec2<f32>(q${reach - 2}, q${reach + 1}) - own + half + vec2<f32>(0.5 * g${reach - 2}, -0.5 * g${reach + 1}); let D = vec2<f32>(q${reach}, q${reach - 1}) - own - half - vec2<f32>(0.5 * g${reach}, -0.5 * g${reach - 1});
${fifth ? `        let A = vec2<f32>(q0, q5) - own + half + vec2<f32>(g1 + 0.5 * g0, -(g4 + 0.5 * g5)); let E = vec2<f32>(q4, q1) - own - half - vec2<f32>(g3 + 0.5 * g4, -(g2 + 0.5 * g1));
        let q = own + half + vec2<f32>(quartic(A.x, B.x, D.x, E.x, ${f(careful)}), quartic(A.y, B.y, D.y, E.y, ${f(careful)}));` : '        let q = own + half + 0.5 * vec2<f32>(limit(-B.x, D.x), limit(-B.y, D.y));'} l.w.x = ${most('q.x', 'p', reach - 1)}; r.w.x = ${most('q.y', 'p', reach)}; }`;
        const field = (name, slot, q) => block(name, slot, ` let whole = vec4<f32>(${inner.map(i => `q${i}`).join(', ')})${plus(q)}; press += 0.5 * whole * whole;${fifth ? ` step.${name === 'bt1' ? 'x' : 'y'} = q${reach} - q${reach - 1};` : ''}`);
        const finish = `${background ? `    l.w.y += b0[${t1}]; l.w.z += b0[${t2}]; r.w.y += b0[${t1}]; r.w.z += b0[${t2}];
` : ''}    let heat = vec2<f32>(eosEnergy(l.u.x, l.w.x) / l.u.x, eosEnergy(r.u.x, r.w.x) / r.u.x); // what crosses with the mass
    ${background || feet[d][0] || feet[d][1] ? 'var' : 'let'} out = hlld(l, r, U[${5 + d} * size + c]${plus(d)});${background ? `
    // less the stress of the background alone, whose divergence is zero, and the work on it, E × B₀ (as mhd.js)
    out.u.y -= 0.5 * (b0[${t1}] * b0[${t1}] + b0[${t2}] * b0[${t2}] - b0[${d}] * b0[${d}]); out.u.z += b0[${d}] * b0[${t1}]; out.u.w += b0[${d}] * b0[${t2}];
    out.w.x -= out.w.y * b0[${t1}] + out.w.z * b0[${t2}];` : ''}
${(feet[d][0] || feet[d][1]) && foot.upright ? `    if (hollow > 0.0) { // (the closed wall has answered the motion of the gas already: where the hole is the gas' share of that goes, c² of c_f², as mhd.js; the state beyond is the mirror image)
        let bn = U[${5 + d} * size + c]${plus(d)}; let wall = out.u.y - (l.w.x + 0.5 * (l.w.y * l.w.y + l.w.z * l.w.z - bn * bn)${background ? ` - 0.5 * (b0[${t1}] * b0[${t1}] + b0[${t2}] * b0[${t2}] - b0[${d}] * b0[${d}])` : ''}); let cf = fastSpeed(l.u.x, l.w.x, bn, l.w.y, l.w.z);
        aside.x -= hollow * wall * eosSound2(l.u.x, l.w.x) / (cf * cf); }
` : ''}${feet[d][0] || feet[d][1] ? '    if (stood) { out.u = vec4<f32>(out.u.x + rise.x, out.u.yzw + rise.y * rim' + (foot.upright ? ' + aside' : '') + '); out.w = vec4<f32>(out.w.x + rise.z, 0.0, 0.0, rise.w); }\n' : ''}    let base = ${d * 8} * size;
    F[base + c] = out.u.x; F[base + ${1 + d} * size + c] = out.u.y; F[base + ${1 + t1} * size + c] = out.u.z; F[base + ${1 + t2} * size + c] = out.u.w;
    F[base + 4 * size + c] = out.w.x; F[base + ${5 + t1} * size + c] = out.w.y; F[base + ${5 + t2} * size + c] = out.w.z; F[base + ${5 + d} * size + c] = out.w.w;
    W[${7 + d} * size + c] = ${feet[d][0] || feet[d][1] ? 'select(select(heat.y, heat.x, out.u.x > 0.0), carried, stood)' : 'select(heat.y, heat.x, out.u.x > 0.0)'};${d === 0 && (fed[0] || fed[1]) ? `
    { let face = ${index[0]}; if (${[fed[0] && `face == ${g[0]}`, fed[1] && `face == ${g[0]} + ${n[0]}`].filter(Boolean).join(' || ')}) { F[4 * size + c] -= out.w.y * (0.5 * (l.w.y + r.w.y)${background ? ` - b0[${t1}]` : ''}) + out.w.z * (0.5 * (l.w.z + r.w.z)${background ? ` - b0[${t2}]` : ''}); F[${5 + t1} * size + c] = 0.0; F[${5 + t2} * size + c] = 0.0; } }` : ''}`;
        // on a tied wall the state beyond is the mirror image of the one within (as mhd.js); at a foot without the flow along the field, which
        // passes it by the balance of the region under it (as mhd.js, `rise`): the mass, the momentum along the field, the energy and the
        // volume into `rise`, the direction of the field into `rim`, the internal energy of a unit of mass into `carried`; and what goes
        // through over the heat, and the most heat that is taken, into the ghost beside the face in two parts of X that hold nothing there
        const stands = feet[d][0] || feet[d][1], stand = (q, way) => ` stood = true; let way = ${f(way)}; let own = ${way > 0 ? 'c' : 'c - sd'}; let a = aim${d}(c, way); let b = vec3<f32>(a[${d}], a[${t1}], a[${t2}]); let u = dot(${q}.u.yzw, b);${foot.upright ? ` let came = ${q}.u.yzw;` : ''} ${q}.u = vec4<f32>(${q}.u.x, ${q}.u.yzw - u * b); rim = b;
        if (a.w > 0.0) { let pf = ${q}.w.x; let r = ${q}.u.x; ${foot.upright ? `let warmth = eosTemperature(U[own], W[3 * size + own]); let below = pour(own, 0.5 * ${of(d, 'own')} / a.w, warmth); ` : ''}let got = footing(r, u, pf, sqrt(eosSound2(r, pf)), ${foot.upright ? 'below, 1.0 / max(a.w, 0.05)' : `pour(own, 0.5 * ${of(d, 'own')} / a.w, eosTemperature(U[own], W[3 * size + own]))`}); let p = got.x; let J = got.y; let falls = J < 0.0;
        let theta = select(${f(foot.theta)}, pf / r, ${foot.upright ? 'J <= 0.0' : 'falls'} && pf < ${f(foot.theta)} * r); let v = J / select(p / ${f(foot.theta)}, r, falls); let share = way * a.w; let ghost = ${way > 0 ? 'c - sd' : 'c'};
        rise = share * vec4<f32>(J, p + J * v - pf, J * (${f(foot.hot / foot.theta)} * theta + 0.5 * v * v), J * theta / select(p, pf, falls)); carried = ${f(foot.hot / foot.theta - 1)} * theta; X[size + ghost] = got.z; X[2 * size + ghost] = got.w;${foot.upright ? `
        if (J <= 0.0 && warmth < ${f(T1)}) { let wide = a.w * (1.0 / max(a.w, 0.05) - 1.0) * min(1.0, 2.0 - 2.0 * warmth / ${f(T1)}); let hole = drain(r, way * came.x, pf, sqrt(eosSound2(r, pf)), below.sink * a.w); let flux = way * wide * hole.x; // (cold gas over all the width of the region)
            rise += vec4<f32>(flux, 0.0, flux * (${f(foot.hot / foot.theta)} * theta + 0.5 * (hole.z * hole.z + dot(came.yz, came.yz))), flux * theta / pf); aside = vec3<f32>(wide * hole.y, flux * came.y, flux * came.z); hollow = wide; }` : ''} }`;
        // below a reservoir (as mhd.js, `feed`): the density and the pressure given at the wall, the flow along the field going on through it
        const feed = (q, way, e) => ` { let a = aim${d}(c, ${f(way)}); let b = vec3<f32>(a[${d}], a[${t1}], a[${t2}]); let along = dot(${q}.u.yzw, b); let led = dot(b, b) > 0.0; let back = select(1.0, min(1.0, ${q}.u.x / ${f(sphere.reservoir[e].wall[0])}), ${f(way)} * select(${q}.u.y, along * b.x, led) > 0.0); if (led) { ${q}.u += vec4<f32>(0.0, -(1.0 + back) * along * b); } else { ${q}.u.y = -back * ${q}.u.y; } ${q}.u.x = ${f(sphere.reservoir[e].wall[0])}; ${q}.w.x = ${f(sphere.reservoir[e].wall[1])}; }`;
        const [low, high] = Array.isArray(boundary[d]) ? boundary[d] : [boundary[d], boundary[d]], closed = tied(low) || tied(high) ? `    { let face = ${index[d]};${tied(low) ? ` if (face == ${g[d]}) {${low === 'foot' ? stand('r', 1) : ''} l = Side(vec4<f32>(r.u.x, -r.u.yzw), r.w);${low === 'reservoir' ? feed('l', 1, 0) : ''} }` : ''}${tied(high) ? ` if (face == ${g[d]} + ${n[d]}) {${high === 'foot' ? stand('l', -1) : ''} r = Side(vec4<f32>(l.u.x, -l.u.yzw), l.w);${high === 'reservoir' ? feed('r', -1, 1) : ''} }` : ''} }\n` : '';
        const start = `${stands ? '    var stood = false; var rise = vec4<f32>(); var rim = vec3<f32>(); var carried = 0.0;' + (foot.upright ? ' var aside = vec3<f32>(); var hollow = 0.0;' : '') + '\n' : ''}    let sd = ${sd}; let size = P.size;${background ? ` let b0 = behindFace${d}(c);` : ''}${pulled && uneven ? ` let at = ${index[d]};` : ''}`;
        return `
fn mean${d}(c: i32) -> Side { let size = P.size; return Side(vec4<f32>(${['rho', 'vn', 'vt1', 'vt2'].map(q => value[q]('c')).join(', ')}), vec4<f32>(${['p', 'bt1', 'bt2'].map(q => value[q]('c')).join(', ')}, 0.0)); }
fn signal${d}(c: i32${more}) -> f32 { let size = P.size; return fastSpeed(${value.rho('c')}, ${value.p('c')}, ${value.bn('c')}${plus(d)}, ${value.bt1('c')}${plus(t1)}, ${value.bt2('c')}${plus(t2)}); }
// whether a slope in v_n would hold the cell in, its faces closing in at v on a middle pressed harder than both its neighbors (as
// mhd.js, held)
fn holds${d}(c: i32, v: f32, pressed: f32${more}) -> bool { return 2.0 * U[c] * v * (v + max(max(signal${d}(c - ${sd}${b0}), signal${d}(c${b0})), signal${d}(c + ${sd}${b0}))) > pressed; }
@compute @workgroup_size(64)
fn flux${d}(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = fluxIndex${d}(id);
    if (c < 0) { return; }
${start}
    var l: Side; var r: Side; var press: vec4<f32>; var closing: vec2<f32>;${fifth ? ' var step: vec2<f32>;' : ''}
${pulled ? `    ${all.map(i => `let g${i} = ${heavy(cell(i), offset(i))};`).join(' ')}\n` : ''}${block('rho', 'u.x')}
${pulled ? balanced : block('p', 'w.x', ` press = vec4<f32>(${inner.map(i => `q${i}`).join(', ')});`)}
${field('bt1', 'w.y', t1)}
${field('bt2', 'w.z', t2)}
${block('vn', 'u.y', ` closing = 0.5 * vec2<f32>(-limit(q${reach - 1} - q${reach - 2}, q${reach} - q${reach - 1}), limit(q${reach} - q${reach + 1}, q${reach - 1} - q${reach}));`)}
${block('vt1', 'u.z')}
${block('vt2', 'u.w')}
    if (closing.x > 0.0 && press.y > 1.001 * max(press.x, press.z)) { if (holds${d}(c - sd, closing.x, press.y${b0})) { l.u.y = ${value.vn('c - sd')}; } }
    if (closing.y > 0.0 && press.z > 1.001 * max(press.y, press.w)) { if (holds${d}(c, closing.y, press.z${b0})) { r.u.y = ${value.vn('c')}; } }
    if (!(l.u.x > 0.25 * U[c - sd] && l.w.x > 0.0)) { l = mean${d}(c - sd); }
    if (!(r.u.x > 0.25 * U[c] && r.w.x > 0.0)) { r = mean${d}(c); }
${closed}${fifth ? `    { let jump = r.w.yz - l.w.yz; let kept = clamp(jump, min(step, vec2<f32>()), max(step, vec2<f32>())); let middle = 0.5 * (l.w.yz + r.w.yz); // the field's, kept within the difference between the cells (as mhd.js)
    let left = select(middle - 0.5 * kept, l.w.yz, kept == jump); let right = select(middle + 0.5 * kept, r.w.yz, kept == jump); l.w.y = left.x; l.w.z = left.y; r.w.y = right.x; r.w.z = right.y; }
` : ''}${finish}
}
// the fluxes again at the first order, from the means of the cells, the pressure with half their weight, through the faces of the
// cells that drained() has found
@compute @workgroup_size(64)
fn mend${d}(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = fluxIndex${d}(id);
    if (c < 0) { return; }
    if (!(isDrained(c) || isDrained(c - ${sd}))) { return; }
${start}
    var l = mean${d}(c - sd); var r = mean${d}(c);
${pulled ? `    { let p = l.w.x + 0.5 * ${heavy('c - sd', ' - 1')}; if (p > 0.0) { l.w.x = p; } }
    { let p = r.w.x - 0.5 * ${heavy('c', '')}; if (p > 0.0) { r.w.x = p; } }
` : ''}${closed}${finish}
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
${grid}    let s = P.size; let sa = ${S[a]}; let sb = ${S[b]}; let ha = ${gap(a)}; let hb = ${gap(b)};
    let fa = ${a * 8} * s; let fb = ${b * 8} * s;
    let ea1 = -F[fa + ${5 + b} * s + c]; let ea0 = -F[fa + ${5 + b} * s + c - sb];
    let eb1 = F[fb + ${5 + a} * s + c]; let eb0 = F[fb + ${5 + a} * s + c - sa];
    let e00 = center${e}(c - sa - sb); let e01 = center${e}(c - sb); let e10 = center${e}(c - sa); let e11 = center${e}(c); // of the cells around the edge
    let dbHigh = upwind(F[fa + c], U[c - sa] + U[c], ha, 2.0 * (e10 - eb0) / hb, 2.0 * (e11 - eb1) / hb);
    let dbLow = upwind(F[fa + c - sb], U[c - sb - sa] + U[c - sb], ${sphere && e === 1 ? `(g2.y * ${block(0, 2, 'i0 - 1')}.z * t2.z)` : 'ha'}, 2.0 * (eb0 - e00) / hb, 2.0 * (eb1 - e01) / hb);
    let daHigh = upwind(F[fb + c], U[c - sb] + U[c], hb, 2.0 * (e01 - ea0) / ha, 2.0 * (e11 - ea1) / ha);
    let daLow = upwind(F[fb + c - sa], U[c - sa - sb] + U[c - sa], ${sphere && e === 2 ? `(g1.y * ${block(0, 2, 'i0 - 1')}.z)` : sphere && e === 0 ? `(g2.y * r2.z * ${block(1, 2, 'i1 - 1')}.z)` : 'hb'}, 2.0 * (ea0 - e00) / ha, 2.0 * (ea1 - e10) / ha);
    var emf = 0.25 * (ea1 + ea0 + eb1 + eb0) + hb / 8.0 * (dbLow - dbHigh) + ha / 8.0 * (daLow - daHigh);
${sphere ? `    { // what alternates from face to face is worn down (as mhd.js)
        let across = teeth(U[${5 + b} * s + c - sa] - U[${5 + b} * s + c - 2 * sa], U[${5 + b} * s + c] - U[${5 + b} * s + c - sa], U[${5 + b} * s + c + sa] - U[${5 + b} * s + c]) - teeth(U[${5 + a} * s + c - sb] - U[${5 + a} * s + c - 2 * sb], U[${5 + a} * s + c] - U[${5 + a} * s + c - sb], U[${5 + a} * s + c + sb] - U[${5 + a} * s + c]);
        if (across != 0.0) { let q = c - sa - sb; let r = 0.25 * (U[c] + U[c - sa] + U[c - sb] + U[q]); let p = 0.25 * (W[3 * s + c] + W[3 * s + c - sa] + W[3 * s + c - sb] + W[3 * s + q]); let b0 = 0.25 * (wholeB(c) + wholeB(c - sa) + wholeB(c - sb) + wholeB(q)); emf += 0.0625 * sqrt(eosSound2(r, p) + dot(b0, b0) / r) * across; }
    }
` : ''}${[a, b].map(d => onConductor(boundary[d], d, index[d], g[d], n[d], 'emf')).join('')}
    E[${e} * s + c] = emf;
}`;
    };

    // the energy of the field carried across the faces normal to d by the EMFs on their edges, which move the field, instead of
    // those of the faces themselves (as mhd.js)
    const poynting = d => {
        const t1 = (d + 1) % 3, t2 = (d + 2) % 3, sd = S[d];
        if (!active[t1] && !active[t2]) return '';
        // in a shell the field along the face by its lever (as mhd.js)
        const beside = t => !sphere || d === 2 || (d === 1 && t === 0) ? `0.5 * (W[${4 + t} * s + c - ${sd}] + W[${4 + t} * s + c])` : d === 0 ? `0.5 * (${block(0, 2, 'i0 - 1')}.z * W[${4 + t} * s + c - 1] + r2.z * W[${4 + t} * s + c]) / r2.x` : `select(0.0, 0.5 * (${block(1, 2, 'i1 - 1')}.z * W[${4 + t} * s + c - ${sd}] + t2.z * W[${4 + t} * s + c]) / max(t2.x, 1e-30), t2.x > 0.0)`;
        const other = (t, e, sign) => active[t] ? `    more ${sign}= (0.5 * (E[${e} * s + c] + E[${e} * s + c + ${S[t]}]) ${sign === '-' ? '+' : '-'} F[${d * 8 + 5 + t} * s + c]) * ${beside(t)};\n` : '';
        return `
@compute @workgroup_size(64)
fn poynting${d}(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = faceIndex${d}(id);
    if (c < 0) { return; }
${sphere ? grid : ''}    let s = P.size; var more = 0.0;
${other(t1, t2, '-')}${other(t2, t1, '+')}    F[${d * 8 + 4} * s + c] += more;
}`;
    };

    // the gas beyond one end of axis d, the atmosphere continued in balance (the cells and the faces of the column at hand: base, q, gd, nd, sd, s)
    const balancing = d => {
        const heavy = (side, o) => { const i = side < 0 ? `(${g[d]} + ${o})` : `(${g[d]} + ${n[d]} - 1 - ${o})`; return `${weight(d, i)} * ${width(d, i)}`; }; // gravity times the width of the o-th cell from an end
        return (side, kind) => { const own = stretched[d] ? f(metrics.edge[d][side < 0 ? 0 : 1]) : h[d], pull = f(sphere ? d ? 0 : sphere.edge[side < 0 ? 0 : 1] : fall && gravity[d] ? gravity[d] / (1 + edges[d][side < 0 ? 0 : 1] / fall) ** 2 : gravity[d]); return `    {
        let edge = base + ${side < 0 ? 'gd' : '(gd + nd - 1)'} * sd; let ghost = edge + ${side} * (q + 1) * sd; let mirror = ${kind === 'open' ? 'edge' : `edge - ${side} * q * sd`};
        let p0 = max(eosPressure(U[edge], U[4 * s + edge]), P.pFloor); let theta = p0 / max(U[edge], P.rhoFloor); // (the stage may have left the cell under the floors, and 0/0 would be no number)${kind === 'open' && open?.above ? `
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
        ${tied(kind) ? 'var' : 'let'} p = p0 * pow((1.0 + k) / (1.0 - k), f32(q + 1));${tied(kind) ? `
        { let c1 = edge - (${side} * sd); let c2 = edge - (${2 * side} * sd); let p1 = eosPressure(U[c1], U[4 * s + c1]); let p2 = eosPressure(U[c2], U[4 * s + c2]);
        ${gravity[d] ? `let w0 = U[edge] * ${heavy(side, 0)}; let w1 = U[c1] * ${heavy(side, 1)}; let w2 = U[c2] * ${heavy(side, 2)};
        let more = lean(p0 - p1 - ${side}.0 * 0.5 * (w0 + w1), p1 - p2 - ${side}.0 * 0.5 * (w1 + w2));` : 'let more = lean(p0 - p1, p1 - p2);'}
        if (more != 0.0) { p = max(p + f32(q + 1) * more, 0.1 * p0); } }` : ''}
        let r = p / theta;`}
${kind === 'foot' ? `        // (the flow along the field goes on through a foot)
        let v = vec3<f32>(${[0, 1, 2].map(e => `U[${1 + e} * s + mirror]`).join(', ')}) / U[mirror]; let b = ${sphere ? middleField('mirror') : `vec3<f32>(${[0, 1, 2].map(e => active[e] ? `0.5 * (U[${5 + e} * s + mirror] + U[${5 + e} * s + mirror + ${S[e]}])` : `U[${5 + e} * s + mirror]`).join(', ')})${background ? ' + behind(mirror)' : ''}`};
        let image = r * (select(0.0, 2.0 * dot(v, b) / dot(b, b), dot(b, b) > 0.0) * b - v); ${[0, 1, 2].map(e => `U[${1 + e} * s + ghost] = image[${e}];`).join(' ')}`
    : [0, 1, 2].map(e => `        let v${e} = ${tied(kind) || (kind === 'hydrostatic' && e === d) ? '-' : ''}U[${1 + e} * s + mirror] / U[mirror]; U[${1 + e} * s + ghost] = r * v${e};`).join('\n')}
        U[ghost] = r; U[4 * s + ghost] = eosEnergy(r, p);
    }`; };
    };
    // the ghosts of one end of axis d: periodic copies, a mirror for a wall, the nearest cell and face otherwise; then, for the
    // stratified kinds, the atmosphere continued in balance at the temperature (p/ρ) of the last active cell, the velocity of the
    // mirror cell with its normal part reversed (hydrostatic) or all of it (linetied), or that of the last cell (open). Beyond a tied
    // wall the field along it and the pressure's departure from the balance go on by their slopes, as in mhd.js (`lean`). Each ghost
    // is written once: at the low end the two parts of this kernel number the ghosts from opposite ends, and what one thread
    // wrote for another's ghost would stand or not by which came last
    const ghosts = d => {
        if (sphere && d === 0) return shellGhosts();
        if (d === 1 && (sphere?.poles[0] || sphere?.poles[1])) return polarGhosts();
        const [a, b] = [0, 1, 2].filter(q => q !== d), [low, high] = Array.isArray(boundary[d]) ? boundary[d] : [boundary[d], boundary[d]], periodic = low === 'periodic';
        const cellArrays = [0, 1, 2, 3, 4, ...[0, 1, 2].filter(q => q !== d).map(q => 5 + q)];
        const end = (side, kind) => {
            const lo = side < 0, cell = lo ? 'lo' : 'hi', face = lo ? 'lo' : 'top', wall = kind === 'wall';
            const from = periodic ? (lo ? 'lo + nd * sd' : 'hi - nd * sd') : wall ? (lo ? 'base + (2 * gd - 1 - q) * sd' : 'base + (gd + nd - 1 - q) * sd') : (lo ? 'base + gd * sd' : 'base + (gd + nd - 1) * sd');
            const fromFace = periodic ? (lo ? 'lo + nd * sd' : 'top - nd * sd') : wall ? (lo ? 'base + (2 * gd - q) * sd' : 'base + (gd + nd - 1 - q) * sd') : (lo ? 'base + gd * sd' : 'base + (gd + nd) * sd');
            return `    {
        let origin = ${from}; // ('from' is reserved in WGSL)
${cellArrays.filter(v => v > 4 || !stratified(kind)).map(v => kind === 'open' && open?.straight && v > 4 && active[v - 5] ? `        U[${v} * s + ${cell}] = -U[${v} * s + ${lo ? 'base + (2 * gd - 1 - q) * sd' : 'base + (gd + nd - 1 - q) * sd'}]; // (straight out, as mhd.js)`
    : tied(kind) && v > 4 ? `        U[${v} * s + ${cell}] = beyond(${v} * s + origin, ${lo ? '-' : ''}sd, ${lo ? 'gd - q' : 'q + 1'});`
    : `        U[${v} * s + ${cell}] = ${wall && v === 1 + d ? '-' : ''}U[${v} * s + origin];`).join('\n')}
        U[${5 + d} * s + ${face}] = ${wall ? '-' : ''}U[${5 + d} * s + ${fromFace}];
    }`;
        };
        const balance = balancing(d); return `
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

    // the ghosts of a shell (as mhd.js, `radial` and `polar`): along r the field, its normal part with the same flux through wider faces, then the
    // gas; along θ the cells on the other side of a pole, with the field on the pole itself, or the mirror image at a wall
    const shellGhosts = () => {
        const kinds = [].concat(boundary[0], boundary[0]), pair = Array.isArray(boundary[0]) ? boundary[0] : [boundary[0], boundary[0]], r = i => `${block(0, 2, i)}`;
        const end = (side, kind) => kind === 'held' ? '' : `    { // ${kind}
        let last = base + ${side < 0 ? 'gd' : 'gd + nd - 1'}; let wall = base + ${side < 0 ? 'gd' : 'gd + nd'}; let o = ${side} * (q + 1); let inside = ${r('last - base')}; let outside = ${r('last - base + o')};
        U[5 * s + wall + o] = U[5 * s + wall] * sq(${r('wall - base')}.x / ${r('wall - base + o')}.x);
${[1, 2].map(e => `        U[${5 + e} * s + last + o] = ${tied(kind) ? `beyond(${5 + e} * s + last, ${side}, q + 1)` : `U[${5 + e} * s + last] * inside.z / outside.z`};`).join('\n')}
${stratified(kind) ? balancing(0)(side, kind) : kind === 'outflow' ? `        let fall = sq(inside.z / outside.z); let r = max(U[last] * fall, P.rhoFloor); let before = last - ${side}; let p0 = max(eosPressure(U[last], U[4 * s + last]), P.pFloor);
        let steep = clamp(log(eosTemperature(U[before], max(eosPressure(U[before], U[4 * s + before]), P.pFloor)) / eosTemperature(U[last], p0)) / log(inside.z / ${r(`last - base - ${side}`)}.z), 0.0, 1.3333333); let p = p0 * pow(fall, 1.0 + 0.5 * steep);
        U[last + o] = r; U[s + last + o] = ${side}.0 * r * max(0.0, ${side}.0 * U[s + last] / U[last]); U[2 * s + last + o] = r * U[2 * s + last] / U[last]; U[4 * s + last + o] = eosEnergy(r, p);
        ${sphere.rotation ? `let about = ${f(sphere.rotation)} * ${block(1, 2, 'rest % (P.Ny + 1)')}.z; U[3 * s + last + o] = r * ((U[3 * s + last] / U[last] + about * inside.z) * inside.z / outside.z - about * outside.z);` : 'U[3 * s + last + o] = r * U[3 * s + last] / U[last] * inside.z / outside.z;'}`
        : `        var given = array<vec2<f32>, ${sphere.reservoir[side < 0 ? 0 : 1].beyond.length}>(${sphere.reservoir[side < 0 ? 0 : 1].beyond.map(([rho, p]) => `vec2<f32>(${f(rho)}, ${f(p)})`).join(', ')}); let r = given[q].x; let mirror = last - ${side} * q;
        let v = vec3<f32>(U[s + mirror], U[2 * s + mirror], U[3 * s + mirror]) / U[mirror]; let b = ${middleField('mirror')}; var image = -v; let b2 = dot(b, b); let along = select(0.0, dot(v, b) / b2, b2 > 0.0);
        let back = select(1.0, min(1.0, U[mirror] / r), ${side}.0 * select(v.x, along * b.x, b2 > 0.0) > 0.0); if (b2 > 0.0) { image += (1.0 + back) * along * b; } else { image.x = back * v.x; }
        U[last + o] = r; U[s + last + o] = r * image.x; U[2 * s + last + o] = r * image.y; U[3 * s + last + o] = r * image.z; U[4 * s + last + o] = eosEnergy(r, given[q].y);`}
    }`;
        return `
@compute @workgroup_size(64)
fn ghosts0(@builtin(global_invocation_id) id: vec3<u32>) {
    let q0 = i32(id.x) + i32(id.y) * 4194240; let gd = P.gx; let nd = P.nx; let sd = 1; let s = P.size;
    if (q0 >= (P.Ny + 1) * (P.Nz + 1) * gd) { return; }
    let q = q0 % gd; let rest = q0 / gd; let base = (rest % (P.Ny + 1)) * P.sy + (rest / (P.Ny + 1)) * P.sz;
${end(-1, pair[0])}
${end(1, pair[1])}
}`;
    };
    // the whole field at the middle of any cell of a shell, from its faces
    const middleField = c => `vec3<f32>(0.5 * (${block(0, 2, `(${c} % P.sy)`)}.x * U[5 * s + ${c}] + ${block(0, 2, `(${c} % P.sy)`)}.y * U[5 * s + ${c} + 1]) / ${block(0, 2, `(${c} % P.sy)`)}.z, ${[1, 2].map(e => active[e] ? `0.5 * (U[${5 + e} * s + ${c}] + U[${5 + e} * s + ${c} + ${S[e]}])` : `U[${5 + e} * s + ${c}]`).join(', ')})${background ? ` + behind(${c})` : ''}`;
    const opposite = k => active[2] ? `(P.gz + (${k} - P.gz + P.nz + P.nz / 2) % P.nz)` : k;
    const axis = (i, k, south) => { const pole = south ? '(P.gy + P.ny)' : 'P.gy', next = south ? '- 1' : '+ 1'; return `U[6 * s + ${i} + P.sy * ${pole} + P.sz * (${k})] = 0.5 * (U[6 * s + ${i} + P.sy * (${pole} ${next}) + P.sz * (${k})] - U[6 * s + ${i} + P.sy * (${pole} ${next}) + P.sz * ${opposite(k)}]);`; };
    const polarGhosts = () => `
@compute @workgroup_size(64)
fn ghosts1(@builtin(global_invocation_id) id: vec3<u32>) {
    let q0 = i32(id.x) + i32(id.y) * 4194240; let s = P.size;
    if (q0 >= (P.Nx + 1) * (P.Nz + 1) * P.gy) { return; }
    let q = q0 % P.gy; let rest = q0 / P.gy; let i = rest % (P.Nx + 1); let k = rest / (P.Nx + 1); let over = ${opposite('k')};
${[0, 1].map(e => { const pole = sphere.poles[e], first = e ? '(P.gy + P.ny)' : 'P.gy', from = pole ? 'over' : 'k'; return `    { // ${pole ? 'a pole' : 'a wall'}
        let ghost = i + P.sy * (${first} ${e ? '+ q' : '- 1 - q'}) + P.sz * k; let image = i + P.sy * (${first} ${e ? '- 1 - q' : '+ q'}) + P.sz * ${from};
        for (var v = 0; v < 6; v++) { U[v * s + ghost] = select(1.0, -1.0, v == 2${pole ? ' || v == 3' : ''}) * U[v * s + image]; }
        U[7 * s + ghost] = ${pole ? '-' : ''}U[7 * s + image];
        U[6 * s + i + P.sy * (${first} ${e ? '+ 1 + q' : '- 1 - q'}) + P.sz * k] = -U[6 * s + i + P.sy * (${first} ${e ? '- 1 - q' : '+ 1 + q'}) + P.sz * ${from}];
${pole ? `        if (q == 0) { ${axis('i', 'k', e)} }\n` : ''}    }`; }).join('\n')}
}`;
    // after the faces have moved: the field on the axis, and the EMF along it, one for all longitudes (as mhd.js, `axial` and `emf`)
    const poles = sphere && (sphere.poles[0] || sphere.poles[1]) ? `
@compute @workgroup_size(64)
fn axial(@builtin(global_invocation_id) id: vec3<u32>) {
    let q = i32(id.x) + i32(id.y) * 4194240; let s = P.size; if (q >= P.nx * P.nz) { return; }
    let i = P.gx + q % P.nx; let k = P.gz + q / P.nx;
${[0, 1].filter(e => sphere.poles[e]).map(e => `    ${axis('i', 'k', e)}`).join('\n')}
}${active[2] ? `
@compute @workgroup_size(1)
fn axisemf(@builtin(global_invocation_id) id: vec3<u32>) {
    let i = P.gx + i32(id.x); if (i >= P.gx + P.nx) { return; }
${[0, 1].filter(e => sphere.poles[e]).map(e => `    { let row = i + P.sy * ${e ? '(P.gy + P.ny)' : 'P.gy'}; var sum = 0.0; for (var k = P.gz; k < P.gz + P.nz; k++) { sum += E[row + P.sz * k]; } sum /= f32(P.nz); for (var k = P.gz; k <= P.gz + P.nz; k++) { E[row + P.sz * k] = sum; } }`).join('\n')}
}` : ''}` : '';

    return `
struct Params {
    nx: i32, ny: i32, nz: i32, gx: i32, gy: i32, gz: i32, Nx: i32, Ny: i32, Nz: i32, sy: i32, sz: i32, size: i32,
    hx: f32, hy: f32, hz: f32, courant: f32, rhoFloor: f32, pFloor: f32, stopAt: f32, stages: f32,
}
// the step and the time; the fastest signal and the explicit limit of conduction found over the cells (atomic maxima of float
// bits); the largest η and a quarter of J ∂η/∂J of the last resistive pass; the hydrodynamic step over the diffusive limit, by which
// Node picks the stages of conduction; the step as it would be with no time to stop at, by which it tells how many are left; the
// cells, stage by stage, that needed the first order; the time since the start of the run and that start: steps summed up into the
// time itself would lose a part of each to its rounding, up to 0.7% over some hundred thousand
struct State { dt: f32, time: f32, speed: atomic<u32>, diffusive: atomic<u32>, eta: atomic<u32>, ratio: f32, bad: atomic<u32>, free: f32, mended: atomic<u32>, since: f32, base: f32 }
struct Stage { keep: f32, part: f32, last: f32, c: f32 } // X = keep X₀ + (1 − keep)(X + part dt L(X)); last: 1 in the last stage of a step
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
${conduction ? `struct Heat { stage: f32, a: f32, b: f32, c: f32 }
@group(0) @binding(8) var<storage, read_write> X: array<f32>;
@group(0) @binding(9) var<uniform> R: Heat;` : ''}
${stretched.some(Boolean) ? `struct Grid { v: array<vec4<f32>, ${metrics.count}> }
@group(0) @binding(14) var<uniform> G: Grid; // the measures of the stretched axes, one axis after another` : ''}
${conduction?.trac && !conduction.trac.local ? '@group(0) @binding(11) var<storage, read_write> TB: array<atomic<u32>>; // TRAC: the cutoffs and the peaks of the bins, A_z along the bottom' : ''}
${eos}
${lim}
struct Side { u: vec4<f32>, w: vec4<f32> } // the state on one side of a face: (ρ, vn, vt1, vt2), (p, bt1, bt2, –)
// the side of an EMF gradient by the mass flux across a face, weighted as in mhd.js (and Athena++): 1/2 + 1024 × its Courant number
fn sq(x: f32) -> f32 { return x * x; } // (pow of a negative base is undefined in WGSL)
fn upwind(flux: f32, density: f32, hd: f32, left: f32, right: f32) -> f32 {
    let w = 0.5 + clamp(1024.0 * T.dt * flux / (hd * density), -0.5, 0.5);
    return w * left + (1.0 - w) * right;
}
${ranges.join('\n')}
${curved}${places}${region}
// the cell field (the mean of its faces), the velocity and the pressure in every cell, with the floors of ρ and p
@compute @workgroup_size(256)
fn prims(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = i32(id.x) + i32(id.y) * 16776960; let s = P.size;
    if (c >= s) { return; }
${sphere ? grid : ''}${[0, 1, 2].map(d => active[d]
        ? sphere && d === 0 ? `    let b0 = 0.5 * r1.w * (r2.x * U[5 * s + c] + r2.y * U[5 * s + min(c + 1, s - 1)]);` : `    let b${d} = 0.5 * (U[${5 + d} * s + c] + U[${5 + d} * s + min(c + ${S[d]}, s - 1)]);`
        : `    let b${d} = U[${5 + d} * s + c];`).join('\n')}
    W[4 * s + c] = b0; W[5 * s + c] = b1; W[6 * s + c] = b2;
    let r = ${alfven ? `max(max(U[c], P.rhoFloor), dot(vec3<f32>(b0, b1, b2)${background ? ' + behind(c)' : ''}, vec3<f32>(b0, b1, b2)${background ? ' + behind(c)' : ''}) / ${f(alfven ** 2)})` : 'max(U[c], P.rhoFloor)'};
    U[c] = r;
    let vx = U[s + c] / r; let vy = U[2 * s + c] / r; let vz = U[3 * s + c] / r;
    W[c] = vx; W[s + c] = vy; W[2 * s + c] = vz;
    var p = eosPressure(r, U[4 * s + c]);
    if (p <= P.pFloor) { p = P.pFloor; U[4 * s + c] = eosEnergy(r, p); } // (what is no number stays, for speeds() to notice)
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
    var fastest = 0.0; var flow = 0.0; var waves = 0.0;${background ? ' let b = cellB(c) + behind(c);' : ''} // (as mhd.js: along each axis, half of it over all of them, and the flow alone over all of them)
${dirs.map(d => `    { let v = abs(W[${d} * s + c]) / ${apart(d)}; let q = fastSpeed(r, p, ${[0, 1, 2].map(q => background ? `b[${(d + q) % 3}]` : `W[${4 + (d + q) % 3} * s + c]`).join(', ')}) / ${apart(d)}; fastest = max(fastest, v + q); flow += v; waves += q * q; }`).join('\n')}
    fastest = max(fastest, max(flow, 0.5 * (flow + sqrt(waves))));
    atomicMax(&T.speed, bitcast<u32>(fastest));
    // a cell that holds no numbers stops the run (NaN fails every comparison, but max() passes over it: so the sums are tested)
    if (!(r > 0.0 && p > 0.0 && flow + waves < 3.0e38)) { atomicStore(&T.bad, 1u); }
${conduction ? `    let tp = eosTemperature(r, p) / ${f(conduction.T0)}; let cv = (eosEnergyT(r, ${f(conduction.T0)} * tp * 1.001) - eosEnergyT(r, ${f(conduction.T0)} * tp)) / (tp * 0.001);
    var top = tp; // the hottest of the cell and its neighbors, whose heat may reach it within the step
${dirs.map(d => `    let lower${d} = eosTemperature(U[c - ${S[d]}], W[3 * s + c - ${S[d]}]) / ${f(conduction.T0)}; let upper${d} = eosTemperature(U[c + ${S[d]}], W[3 * s + c + ${S[d]}]) / ${f(conduction.T0)}; top = max(top, max(lower${d}, upper${d}));`).join('\n')}
    let k0 = ${f(conduction.kappa)} * pow(${conduction.trac ? 'max(top, X[3 * s + c])' : 'top'}, 2.5); // (TRAC: κ at the cutoff below it)
    var rate = 2.0 * k0 / cv * (${inverseSquares});
${conduction.saturation ? `    { // where the flux saturates, the effective D/(1 + |q|/q_sat) of the limited flux (as mhd.js)
        let bb = ${background ? 'length(b)' : 'sqrt(W[4 * s + c] * W[4 * s + c] + W[5 * s + c] * W[5 * s + c] + W[6 * s + c] * W[6 * s + c])'};
        let along = ${dirs.map(d => `${background ? `b[${d}]` : `W[${4 + d} * s + c]`} * (upper${d} - lower${d}) * ${central(d)}`).join(' + ')};
        if (bb > 0.0) { rate = rate / (1.0 + k0 * (abs(along) / bb${conduction.reach ? ` + top / ${f(conduction.reach)}` : ''}) / (${f(conduction.csat)} * r * pow(top, 1.5))); }
    }` : ''}
    atomicMax(&T.diffusive, bitcast<u32>(rate));` : ''}
}

@compute @workgroup_size(1)
fn timestep() {
    let fastest = bitcast<f32>(atomicLoad(&T.speed)); let hydro = P.courant / fastest;
    var dt = hydro;
${conduction ? `    let diffusive = ${f(spare)} * bitcast<f32>(atomicLoad(&T.diffusive)); let S = P.stages;
    dt = min(dt, (S * S + S) / diffusive); T.ratio = hydro * diffusive; // the stages this step gets carry it
    atomicStore(&T.diffusive, 0u);` : ''}
${resistive(resistivity) ? `    let etaLast = bitcast<f32>(atomicLoad(&T.eta)); // what the last step found bounds this one
    if (etaLast > 0.0) { dt = min(dt, 0.45 / (etaLast * (${dirs.map(d => `1.0 / (${h[d]} * ${h[d]})`).join(' + ')}))); }
    atomicStore(&T.eta, 0u);` : ''}
    T.free = dt; dt = min(dt, max(P.stopAt - T.since, 0.0)); // (stopAt from the start of the run as well)
    T.dt = dt; T.since = T.since + dt; T.time = T.base + T.since;
    atomicStore(&T.speed, 0u);
}

// HLLD (Miyoshi & Kusano 2005) as mhd.js has it, but only for the side of the contact on which the face lies: bn the normal field;
// the fluxes u of (ρ, mn, mt1, mt2) and w of (E, bt1, bt2), and in w.w the velocity at the face
fn total(q: Side, bn: f32) -> f32 { return q.w.x + 0.5 * (bn * bn + dot(q.w.yz, q.w.yz)); } // the total pressure
fn energy(q: Side, bn: f32) -> f32 { return eosEnergy(q.u.x, q.w.x) + 0.5 * q.u.x * dot(q.u.yzw, q.u.yzw) + 0.5 * (bn * bn + dot(q.w.yz, q.w.yz)); }
fn physical(q: Side, bn: f32) -> Side { // the fluxes of a state, its own velocity at the end
    let pt = total(q, bn); let m = q.u.x * q.u.y;
    return Side(vec4<f32>(m, m * q.u.y + pt - bn * bn, m * q.u.zw - bn * q.w.yz), vec4<f32>((energy(q, bn) + pt) * q.u.y - bn * (q.u.y * bn + dot(q.u.zw, q.w.yz)), q.u.y * q.w.yz - q.u.zw * bn, q.u.y));
}
fn starred(q: Side, sx: f32, sm: f32, bn: f32) -> vec4<f32> { // the velocity and the field along the face beyond the fast wave
    let den = q.u.x * (sx - q.u.y) * (sx - sm) - bn * bn; let own = q.u.x * (sx - q.u.y) * (sx - q.u.y);
    if (!(abs(den) > 1e-6 * (own + bn * bn))) { return vec4<f32>(q.u.zw, q.w.yz); }
    return vec4<f32>(q.u.zw - q.w.yz * (bn * (sm - q.u.y) / den), q.w.yz * ((own - bn * bn) / den));
}
fn hlld(l: Side, r: Side, bn: f32) -> Side {
    let cf = max(fastSpeed(l.u.x, l.w.x, bn, l.w.y, l.w.z), fastSpeed(r.u.x, r.w.x, bn, r.w.y, r.w.z));
    let sl = min(l.u.y, r.u.y) - cf; let sr = max(l.u.y, r.u.y) + cf;
    if (sl >= 0.0) { return physical(l, bn); }
    if (sr <= 0.0) { return physical(r, bn); }
    let ptl = total(l, bn); let ptr = total(r, bn); let dl = (sl - l.u.y) * l.u.x; let dr = (sr - r.u.y) * r.u.x;
    let sm = (dr * r.u.y - dl * l.u.y - ptr + ptl) / (dr - dl); let pt = (dr * ptl - dl * ptr + dl * dr * (r.u.y - l.u.y)) / (dr - dl);
    if (!(sm > sl && sm < sr && pt > 0.0)) { // star states of negative density: the HLL flux instead, as in mhd.js
        let fl = physical(l, bn); let fr = physical(r, bn); let jump = sl * sr;
        var out = Side((sr * fl.u - sl * fr.u + jump * (r.u.x * vec4<f32>(1.0, r.u.yzw) - l.u.x * vec4<f32>(1.0, l.u.yzw))) / (sr - sl),
            (sr * fl.w - sl * fr.w + jump * vec4<f32>(energy(r, bn) - energy(l, bn), r.w.yz - l.w.yz, 0.0)) / (sr - sl));
        out.w.w = out.u.x / select(r.u.x, l.u.x, out.u.x > 0.0);
        return out;
    }
    // the side of the face, its fast wave; way: 1 on the left, −1 on the right
    let left = sm >= 0.0; let way = select(-1.0, 1.0, left); let sx = select(sr, sl, left);
    let own = Side(select(r.u, l.u, left), select(r.w, l.w, left)); let ptx = select(ptr, ptl, left); let d1 = select(dr, dl, left);
    let rs = d1 / (sx - sm); let ts = starred(own, sx, sm, bn);
    let vbs = sm * bn + dot(ts.xy, ts.zw); let e = energy(own, bn);
    let es = ((sx - own.u.y) * e - ptx * own.u.y + pt * sm + bn * (own.u.y * bn + dot(own.u.zw, own.w.yz) - vbs)) / (sx - sm);
    var out = physical(own, bn);
    out.u += sx * (rs * vec4<f32>(1.0, sm, ts.xy) - own.u.x * vec4<f32>(1.0, own.u.yzw));
    out.w = vec4<f32>(out.w.xyz + sx * (vec3<f32>(es, ts.zw) - vec3<f32>(e, own.w.yz)), sm);
    let q = sqrt(rs); let sa = sm - way * abs(bn) / q; // the Alfvén wave of that side
    if (way * sa < 0.0) { // the face lies beyond it, where the field and the velocity along it are one on both sides of the contact
        let so = select(sl, sr, left); let other = Side(select(l.u, r.u, left), select(l.w, r.w, left)); let to = starred(other, so, sm, bn);
        let qo = sqrt(select(dl, dr, left) / (so - sm)); let sg = way * sign(bn);
        let v = (q * ts.xy + qo * to.xy + (to.zw - ts.zw) * sg) / (q + qo); let b = (q * to.zw + qo * ts.zw + q * qo * (to.xy - ts.xy) * sg) / (q + qo);
        out.u += sa * rs * vec4<f32>(0.0, 0.0, v - ts.xy);
        out.w += sa * vec4<f32>(-q * (vbs - sm * bn - dot(v, b)) * sg, b - ts.zw, 0.0);
    }
    return out;
}
${dirs.map(flux).join('\n')}
// the cells out of which these fluxes would take more than three quarters of their mass or of their pressure within the stage,
// marked in W[10] (as mhd.js, mend), which the stage fills only later; and whether a cell, or the one it repeats beyond a periodic
// end, is one of them
@compute @workgroup_size(64)
fn drained(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = innerIndex(id);
    if (c < 0) { return; }
${grid}    let s = P.size; let p = W[3 * s + c]; var left = U[c]; var heat = U[4 * s + c];
${dirs.map(d => `    { let u = c + ${S[d]}; let m = F[${d * 8} * s + u]; let m0 = F[${d * 8} * s + c]; ${sphere ? `let dt = K.part * T.dt;
      left -= dt * ${net(d, 'm', 'm0')}; heat -= dt * (${net(d, `m * W[${7 + d} * s + u]`, `m0 * W[${7 + d} * s + c]`)} + p * ${net(d, `F[${d * 8 + 5 + d} * s + u]`, `F[${d * 8 + 5 + d} * s + c]`)}); }` : `let per = K.part * T.dt / ${wide(d)};
      left -= (m - m0) * per; heat -= (m * W[${7 + d} * s + u] - m0 * W[${7 + d} * s + c] + p * (F[${d * 8 + 5 + d} * s + u] - F[${d * 8 + 5 + d} * s + c])) * per; }`}`).join('\n')}
    let much = !(left > 0.25 * U[c] && eosPressure(left, heat) > 0.25 * p);
    W[10 * s + c] = select(0.0, 1.0, much);
    if (much) { atomicAdd(&T.mended, 1u); }
}
fn image(c: i32) -> i32 { // the cell inside whose image a ghost beyond a periodic end is; any other cell itself
${dirs.some(d => periodic[d]) ? `    var i = vec3<i32>(c % P.sy, (c / P.sy) % (P.Ny + 1), c / P.sz);
${dirs.filter(d => periodic[d]).map(d => `    i[${d}] = ${g[d]} + (i[${d}] - ${g[d]} + ${n[d]}) % ${n[d]};`).join('\n')}
    return i.x + P.sy * i.y + P.sz * i.z;` : '    return c;'}
}
fn isDrained(c: i32) -> bool { return W[10 * P.size + image(c)] > 0.5; }
${[0, 1, 2].map(emf).join('\n')}
${dirs.map(poynting).join('\n')}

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
${dirs.map(d => `    { let db = (${nearby(d, `cellB(c + ${S[d]})`, 1)} - ${nearby(d, `cellB(c - ${S[d]})`, -1)}) * ${central(d)}; J[${(d + 2) % 3}] += db[${(d + 1) % 3}]; J[${(d + 1) % 3}] -= db[${(d + 2) % 3}]; }`).join('\n')}
    F[c] = J.x; F[s + c] = J.y; F[2 * s + c] = J.z;
}
fn curlAt(c: i32) -> vec3<f32> { let s = P.size; return vec3<f32>(F[c], F[s + c], F[2 * s + c]); }
fn isInner(c: i32) -> bool { let i = c % P.sy; let j = (c / P.sy) % (P.Ny + 1); let k = c / P.sz; return i >= P.gx && i < P.gx + P.nx && j >= P.gy && j < P.gy + P.ny && k >= P.gz && k < P.gz + P.nz; }
@compute @workgroup_size(64)
fn watch(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = ringIndex(id);
    if (c < 0) { return; }
${grid}${grouped ? '    let many = f32(min(groupOf(select(select(i1, 2 * P.gy - 1 - i1, i1 < P.gy), 2 * (P.gy + P.ny) - 1 - i1, i1 >= P.gy + P.ny)), 2)); // (two cells of a group as one, as mhd.js)\n' : ''}    let s = P.size; let r = U[c]; let p = W[3 * s + c]; let b = wholeB(c); let v = cellV(c); let b2 = dot(b, b); let a2 = eosSound2(r, p);
    var most = 0.5 * (r * dot(v, v) + b2); var around = 0.0; var div = 0.0; var change = 0.0; var smear = 0.0;
    var steep = 0.0; var inverse = 0.0; var push = 0.0; var meet = 0.0; // the last two along the field, times |B| and B²
${dirs.map(d => `    {
        let m = c - ${S[d]}; let q = c + ${S[d]}; let k = ${sphere ? central(d) : stretched[d] ? `g${d}.w` : `0.5 / ${h[d]}`}; let vm = ${nearby(d, 'cellV(m)', -1)}; let vq = ${nearby(d, 'cellV(q)', 1)}; let bm = ${nearby(d, 'cellB(m)', -1)}; let bq = ${nearby(d, 'cellB(q)', 1)};
        let dv = vq - vm; let db = bq - bm; let turn = dot(db, db); ${background ? 'let hm = wholeB(m); let hq = wholeB(q); let before = dot(hm, hm); let after = dot(hq, hq);' : 'let before = dot(bm, bm); let after = dot(bq, bq);'}
        div += dv[${d}] * k; change += dot(dv, dv); steep += turn * k * k; smear += max(abs(${sphere && d ? `cellV(m)[${d}]` : `vm[${d}]`}), abs(${sphere && d ? `cellV(q)[${d}]` : `vq[${d}]`})) * turn * turn;
        inverse += sq(b[${d}] / ${broad(d)}); push += b[${d}] * ((W[3 * s + q] - W[3 * s + m]) * k - r * ${weight(d, `(${index[d]})`)}); meet += b[${d}] * dot(b, dv) * k;
        around = max(around, ${background ? 'max(dot(bm, bm), dot(bq, bq))' : 'max(before, after)'}); most = max(most, max(0.5 * (U[m] * dot(vm, vm) + before), 0.5 * (U[q] * dot(vq, vq) + after)));
    }`).join('\n')}
    let narrow = ${dirs.map(broad).reduce((a, b) => `min(${a}, ${b})`)}; let loss = -2.0 * narrow * div; let reach = select(0.0, 2.0 / sqrt(max(inverse, 1e-30)), inverse > 0.0);
    let across = loss > 0.0 && change * loss > 0.01 * a2 * sqrt(a2 + b2 / r) + select(0.0, 0.1 * smear / (max(around, 1e-30) * r), around > 0.0);
    let along = b2 > 0.0 && -meet * reach > 0.1 * sqrt(a2 * b2) && abs(push) * reach > 0.2 * p;
    var sheet = false;
    if (isInner(c)) {
        let J = curlAt(c); var bend = vec3<f32>(0.0, 0.0, 0.0);
${dirs.map(d => `        bend += (curlAt(c + ${S[d]}) - 2.0 * J + curlAt(c - ${S[d]})) * sq(narrow / ${broad(d)});`).join('\n')}
        sheet = length(bend) > 0.2 * sqrt(steep) && narrow * narrow * steep > 0.01 * p;
    }
    W[11 * s + c] = select(most, -most, ${friction ? `T.time > ${f(friction.until)} && (across || along || sheet)` : 'across || along || sheet'});
}

// one stage of SSP-RK3 (or 2) on the cells: X = keep X₀ + (1 − keep)(X + part dt L(X)), as Y + keep (X₀ − Y) with Y = X + part dt L(X):
// the products of the first form, rounded each by itself, lost 6·10⁻⁹ of the mass a step. U[4], the internal energy, holds the
// total energy from here to settle: made up from the state, with the field as it was, and carried on by its fluxes; the internal
// energy by its own equation, ∂e/∂t = −∇·(e v) − p ∇·v, goes to W[10]. A step of no length, past the time asked for, leaves all as it is
fn blend(now: f32, start: f32) -> f32 { return now + K.keep * (start - now); }
@compute @workgroup_size(64)
fn cells(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = innerIndex(id);
    if (c < 0 || T.dt <= 0.0) { return; }
${grid}    let s = P.size; let dt = K.part * T.dt;
    let r = U[c]; let m = vec3<f32>(U[s + c], U[2 * s + c], U[3 * s + c]); let e = U[4 * s + c];
    let b = vec3<f32>(${[0, 1, 2].map(q => active[q] ? halves(q, 'U', 'c') : `U[${5 + q} * s + c]`).join(', ')});
    var before = 0.0; // the total energy at the start of the step
    if (K.keep > 0.0) {
        let m0 = vec3<f32>(U0[s + c], U0[2 * s + c], U0[3 * s + c]);
        let b0 = vec3<f32>(${[0, 1, 2].map(q => active[q] ? halves(q, 'U0', 'c') : `U0[${5 + q} * s + c]`).join(', ')});
        before = U0[4 * s + c] + 0.5 * (dot(m0, m0) / U0[c] + dot(b0, b0));
    }
    ${sphere ? bending : `let gravity = array<f32, 5>(0.0, ${[0, 1, 2].map(d => `r * ${weight(d, `(${index[d]})`)}`).join(', ')}, ${[0, 1, 2].map(d => `m[${d}] * ${weight(d, `(${index[d]})`)}`).join(' + ')});`}
    for (var v = 0; v < 8; v++) {
        if (v >= 5 && (${[0, 1, 2].map(q => active[q] ? `v == ${5 + q}` : 'false').join(' || ')})) { continue; }
        var rate = 0.0;
${dirs.map(d => sphere ? d === 1 && !active[2] ? `        { var up = F[(8 + v) * s + c + ${S[1]}]; var down = F[(8 + v) * s + c]; if (v == 7) { up = select(0.0, up, t2.y > 0.0); down = select(0.0, down, t2.x > 0.0); } ${crossing(d)} } // (no EMF on the axis of what is the same all around it)` : `        { let up = F[(${d * 8} + v) * s + c + ${S[d]}]; let down = F[(${d * 8} + v) * s + c]; ${crossing(d)} }` : `        rate -= (F[(${d * 8} + v) * s + c + ${S[d]}] - F[(${d * 8} + v) * s + c]) / ${wide(d)};`).join('\n')}
        if (v < 5) { rate += gravity[v]; }
        if (v == 4) { U[4 * s + c] = blend(e + 0.5 * (dot(m, m) / r + dot(b, b)) + dt * rate, before); continue; }
        U[v * s + c] = blend(U[v * s + c] + dt * rate, U0[v * s + c]);
    }
    var inflow = 0.0; var div = 0.0;
${dirs.map(d => sphere ? `    inflow -= ${net(d, `F[${d * 8} * s + c + ${S[d]}] * W[${7 + d} * s + c + ${S[d]}]`, `F[${d * 8} * s + c] * W[${7 + d} * s + c]`)}; div += ${net(d, `F[${d * 8 + 5 + d} * s + c + ${S[d]}]`, `F[${d * 8 + 5 + d} * s + c]`)};` : `    inflow -= (F[${d * 8} * s + c + ${S[d]}] * W[${7 + d} * s + c + ${S[d]}] - F[${d * 8} * s + c] * W[${7 + d} * s + c]) / ${wide(d)}; div += (F[${d * 8 + 5 + d} * s + c + ${S[d]}] - F[${d * 8 + 5 + d} * s + c]) / ${wide(d)};`).join('\n')}
    W[10 * s + c] = blend(e + dt * (inflow - W[3 * s + c] * div), U0[4 * s + c]);
${friction ? `    if (K.last > 0.5 && T.time <= ${f(friction.until)}) { // friction, once a step
        let calm = exp(-${f(friction.rate)} * T.dt); let flow = vec3<f32>(U[s + c], U[2 * s + c], U[3 * s + c]);
        U[4 * s + c] -= 0.5 * dot(flow, flow) / U[c] * (1.0 - calm * calm); for (var v = 1; v < 4; v++) { U[v * s + c] *= calm; }
    }
` : ''}}

// the internal energy after a stage (as mhd.js): what the total leaves, but its own equation's where the pressure is small beside the
// field and the flow around and nothing is lost to heat in the cell or beside it
${sphere ? `fn twin(c: i32) -> i32 { // the cell inside that one beyond a pole or beyond longitude 0 stands for; any other itself
    let i = c % P.sy; var j = (c / P.sy) % (P.Ny + 1); var k = c / P.sz;
${active[1] && sphere.poles[0] ? `    if (j < P.gy) { j = 2 * P.gy - 1 - j;${active[2] ? ' k += P.nz / 2;' : ''} }\n` : ''}${active[1] && sphere.poles[1] ? `    if (j >= P.gy + P.ny) { j = 2 * (P.gy + P.ny) - 1 - j;${active[2] ? ' k += P.nz / 2;' : ''} }\n` : ''}${periodic[2] && active[2] ? '    k = P.gz + (k - P.gz + P.nz) % P.nz;\n' : ''}    return i + P.sy * j + P.sz * k;
}
` : ''}@compute @workgroup_size(64)
fn settle(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = innerIndex(id);
    if (c < 0 || T.dt <= 0.0) { return; }
${sphere ? grid : ''}    let s = P.size; let r = U[c]; let m = vec3<f32>(U[s + c], U[2 * s + c], U[3 * s + c]);
    let b = vec3<f32>(${[0, 1, 2].map(q => active[q] ? halves(q, 'U', 'c') : `U[${5 + q} * s + c]`).join(', ')});
    let rest = 0.5 * (dot(m, m) / r + dot(b, b)); let left = U[4 * s + c] - rest; let p = eosPressure(r, left);
    if (${f(share)} <= 0.0 || p >= ${f(share)} * max(rest, abs(W[11 * s + c]))) { U[4 * s + c] = left; return; }
    let own = W[10 * s + c]; var lossy = W[11 * s + c] < 0.0; var cold = 3e38;
${dirs.map(d => `    { let m = c - ${S[d]}; let q = c + ${S[d]}; lossy = lossy || W[11 * s + ${sphere ? 'twin(m)' : 'm'}] < 0.0 || W[11 * s + ${sphere ? 'twin(q)' : 'q'}] < 0.0; cold = min(cold, min(W[3 * s + m] / U[m], W[3 * s + q] / U[q])); }`).join('\n')}
    U[4 * s + c] = select(own, left, lossy && p > min(eosPressure(r, own), 0.5 * r * cold));
}
${dirs.map(d => {
        const d1 = (d + 1) % 3, d2 = (d + 2) % 3;
        return `
@compute @workgroup_size(64)
fn faces${d}(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = faceIndex${d}(id);
    if (c < 0 || T.dt <= 0.0) { return; }
${grid}    let s = P.size; let dt = K.part * T.dt;
    var rate = 0.0;${sphere && d === 1 && active[1] ? ' if (t2.x == 0.0) { return; } // (on the axis: axial)' : ''}
${active[d1] ? `    rate -= ${around(d, d1, `E[${d2} * s + c + ${S[d1]}]`, `E[${d2} * s + c]`)};` : ''}
${active[d2] ? `    rate += ${around(d, d2, `E[${d1} * s + c + ${S[d2]}]`, `E[${d1} * s + c]`)};` : ''}
    U[${5 + d} * s + c] = blend(U[${5 + d} * s + c] + dt * rate, U0[${5 + d} * s + c]);
}`;
    }).join('\n')}
${poles}${sphere && radiation?.lines ? heatLines(radiation.lines, { S, active, index, measure, block, grid, halves, background, scale }) : ''}${grouped ? rings(sphere, { S, block, grid, net, onFace, halves, careful, share }) : ''}
${boundary.flat().some(tied) ? `fn lean(one: f32, two: f32) -> f32 { return select(0.0, sign(one) * min(abs(one), 2.0 * abs(two)), one * two > 0.0); }
fn beyond(last: i32, out: i32, q: i32) -> f32 { return U[last] + f32(q) * lean(U[last] - U[last - out], U[last - out] - U[last - 2 * out]); } // of the q-th cell beyond a tied wall, \`last\` the one at it, \`out\` the way out
` : ''}${dirs.map(ghosts).join('\n')}
${radiation ? radiate(radiation, axes, conduction?.trac ? conduction.T0 : 0) : ''}
${conduction ? conductive(conduction, active, dirs, axes) : ''}
${resistive(resistivity) ? ohmic(resistivity, active, dirs, boundary, axes) : ''}
`;
};

// What the law of heating leaves in every cell of a shell, by the ways along its line to the feet, anew for the field as it is (shell-lines.js,
// function by function): first the whole field in the middles of all cells into the last slots of F, which are free between the steps, then a
// portion of the cells after the other, each by a thread of its own, into the first heating map. lines: { base, far, step, most, law (in the
// units of the core, the heating in those of the rates), fine, low, per (of the two tables of fractional indices, after one another) }
const heatLines = ({ base, far, step, most, law, fine, low, per }, { S, active, index, measure, block, grid, halves, background }) => {
    const round = active[2], colatitude = active[1], follows = law.follows ?? 0, sum = (at, h) => law.follows === null ? '' : ` sum += ${h} * pow(${at}.w, ${f(follows)});`;
    return `
struct Portion { from_: i32, count: i32, a: i32, b: i32 }
@group(0) @binding(16) var<uniform> Q: Portion;
@group(0) @binding(17) var<storage, read> TR: array<f32>;
@group(0) @binding(13) var<storage, read_write> HW: array<f32>;
@compute @workgroup_size(256)
fn heatfield(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = i32(id.x) + i32(id.y) * 16776960; let s = P.size; if (c >= s - P.sz) { return; }
${grid}    let b = vec3<f32>(${[0, 1, 2].map(q => active[q] ? halves(q, 'U', 'c') : `U[${5 + q} * s + c]`).join(', ')})${background ? ' + behind(c)' : ''}; F[20 * s + c] = b.x; F[21 * s + c] = b.y; F[22 * s + c] = b.z;
}
fn placed(table: i32, x: f32, low: f32, per: f32) -> f32 { let q = clamp((x - low) * per, 0.0, ${f(fine)}); let i = min(i32(q), ${fine}); let a = TR[table + i]; return a + (TR[table + i + 1] - a) * (q - f32(i)); }
struct Sight { b: vec4<f32>, out: f32, pace: f32 } // the field along x, y and z and its strength; its part along the radius; how many cells a unit of length along it crosses
fn level(slot: i32, c: i32, w: vec4<f32>) -> f32 { let s = slot * P.size + c; return F[s] * w.x + F[s + 1] * w.y${colatitude ? ' + F[s + P.sy] * w.z + F[s + P.sy + 1] * w.w' : ''}; }
fn sight(x: vec3<f32>) -> Sight {
    let flat_ = length(x.xy); let r = length(x); let ct = x.z / r; let st = flat_ / r; var cp = 1.0; var sp = 0.0; if (flat_ > 0.0) { cp = x.x / flat_; sp = x.y / flat_; }
    let fr = placed(0, r, ${f(low[0])}, ${f(per[0])}); let i = min(i32(fr), P.Nx - 2); let wr = fr - f32(i);
    ${colatitude ? `let ft = placed(${fine + 2}, atan2(st, ct), ${f(low[1])}, ${f(per[1])}); let j = i32(ft); let wt = ft - f32(j);` : 'let ft = f32(P.gy); let j = P.gy; let wt = 0.0;'}
    var c = i + P.sy * j; let w = vec4<f32>((1.0 - wr) * (1.0 - wt), wr * (1.0 - wt), (1.0 - wr) * wt, wr * wt);
${round ? `    var fp = (atan2(x.y, x.x) - ${measure(2, 'P.gz')}.z) / ${measure(2, 'P.gz')}.x; fp -= f32(P.nz) * floor(fp / f32(P.nz)); let k = min(i32(fp), P.nz - 1); let wp = fp - f32(k); c += (k + P.gz) * P.sz;
    let near = vec3<f32>(level(20, c, w), level(21, c, w), level(22, c, w)); let next = vec3<f32>(level(20, c + P.sz, w), level(21, c + P.sz, w), level(22, c + P.sz, w)); let b = near + wp * (next - near);`
        : '    c += P.gz * P.sz; let b = vec3<f32>(level(20, c, w), level(21, c, w), level(22, c, w));'}
    let out = b.x * st + b.y * ct; let size = length(b); let j0 = i32(round(ft));
    return Sight(vec4<f32>(out * cp - b.z * sp, out * sp + b.z * cp, b.x * ct - b.y * st, size), b.x, max(abs(b.x) / ${measure(0, 'i32(round(fr))')}.x, ${colatitude ? `length(b.yz) / (r * ${measure(1, 'j0')}.x)` : '0.0'}) / size);
}
struct Way { way: f32, through: f32, sum: f32, foot: bool, gone: bool }
fn followed(start: vec3<f32>, way: f32) -> Way {
    var x = start; var here = sight(x); var r = length(x); var len = 0.0; var sum = 0.0;
    for (var n = 0; n < ${most}; n++) {
        if (!(here.b.w > 0.0)) { break; }
        let h = ${f(step)} / max(here.pace, 1e-9); let m = sight(x + way * 0.5 * h / here.b.w * here.b.xyz);
        if (!(m.b.w > 0.0)) { break; }
        let y = x + way * h / m.b.w * m.b.xyz; let rn = length(y);
        if (rn <= ${f(base)}) { // down: to the radius of the feet itself
            let t = clamp((r - ${f(base)}) / max(r - rn, 1e-30), 0.0, 1.0); x += t * (y - x); let e = sight(x); len += t * h;${sum('m.b', 't * h')}
            return Way(len, max(abs(e.out), 0.05 * e.b.w), sum, true, false);
        }
        x = y; r = rn; len += h;${sum('m.b', 'h')} here = sight(x);
        if (r >= ${f(far)}) { return Way(len, 0.0, sum, false, true); }
    }
    return Way(len, 0.0, sum, false, false);
}
fn leftBehind(x: f32, l: f32) -> f32 { return exp(-x / ${f(law.within)}) / (${f(law.within)} * (1.0 - exp(-l / ${f(law.within)}))); }
fn left(x: vec3<f32>, B: f32) -> vec2<f32> { // at a place where the field is B: what is left there, and whether its line is closed (0), open (1) or without a foot (2)
    let a = followed(x, 1.0); let b = followed(x, -1.0);
    if (a.foot && b.foot) { let l = a.way + b.way; return vec2<f32>(${law.follows === null ? `B * ${f(law.perFlux)} * ((1.0 + ${f(law.network)} / a.through) * leftBehind(a.way, l) + (1.0 + ${f(law.network)} / b.through) * leftBehind(b.way, l))`
        : `B * ${f(law.perFlux)} * (2.0 * pow(B, ${f(follows)}) / (a.sum + b.sum) + ${f(law.network)} * (leftBehind(a.way, l) / a.through + leftBehind(b.way, l) / b.through))`}, 0.0); }
    if (a.foot || b.foot) { let way = select(b.way, a.way, a.foot); return vec2<f32>(B * ${law.outward === null ? `${f(law.perFlux)} * (1.0 + ${f(law.network)} / select(b.through, a.through, a.foot))` : f(law.outward)} * exp(-way / ${f(law.open)}) / ${f(law.open)}, 1.0); }
    return vec2<f32>(0.0, 2.0);
}
@compute @workgroup_size(64)
fn heatlines(@builtin(global_invocation_id) id: vec3<u32>) {
    let q = i32(id.x); if (q >= Q.count) { return; }
    let at = Q.from_ + q; if (at >= P.nx * P.ny * P.nz) { return; }
    let i = P.gx + at % P.nx; let j = P.gy + (at / P.nx) % P.ny; let k = P.gz + at / (P.nx * P.ny); let c = i + P.sy * j + P.sz * k; let s = P.size;
    let r = ${measure(0, 'i')}.z; let angles = ${block(1, 3, 'j')}.xy; let turn = ${round ? `${block(2, 1, 'k')}.xy` : 'vec2<f32>(1.0, 0.0)'};
    let x = r * vec3<f32>(angles.x * turn.x, angles.x * turn.y, angles.y); let B = length(vec3<f32>(F[20 * s + c], F[21 * s + c], F[22 * s + c]));
    var got = left(x, B);
    HW[s + c] = got.y; // (nothing is added to the heating of a shell: in place of the added map whether the line is closed, open or without a foot)
    if (i < P.gx + 2) { // the two lowest rows by the mean over some places in the cell
        let row = ${block(0, 2, 'i')}; let across = ${measure(1, 'j')}; var sum = 0.0; var all = 0.0;
        for (var n = 0; n < ${places[0]}; n++) { for (var o = 0; o < ${colatitude ? places[1] : 1}; o++) { for (var q = 0; q < ${round ? places[2] : 1}; q++) {
            let t = across.z${colatitude ? ` + ((f32(o) + 0.5) / ${f(places[1])} - 0.5) * across.x` : ''}; ${round ? `let p = ${measure(2, 'k')}.z + ((f32(q) + 0.5) / ${f(places[2])} - 0.5) * ${measure(2, 'k')}.x;` : 'let p = 0.0;'}
            let y = (row.x + (f32(n) + 0.5) / ${f(places[0])} * (row.y - row.x)) * vec3<f32>(sin(t) * cos(p), sin(t) * sin(p), cos(t)); all += sin(t); sum += sin(t) * left(y, sight(y).b.w).x;
        } } }
        got.x = sum / all;
    }
    HW[c] = got.x;
}`;
};

// The rows around the poles whose cells go in groups (as mhd.js, `gather`), after each stage, in the fluxes' buffer, which is free then: the means
// of every group, kept at its first cell, [ρ, v along x, y and z, e, the energy of the flow and the field]; those of the field on the faces
// along r and θ; the faces drawn anew and what that changes of them; the faces along φ within the groups by the divergence; the cells drawn
// anew; and what energy the means took from the flow and the field given to the gas
const rings = ({ rows, poles }, { S, block, grid, net, onFace, halves, careful, share }) => `
const ROWS = array<i32, ${rows.length}>(${rows.join(', ')});
fn groupOf(j: i32) -> i32 { return i32(${block(1, 2, 'j')}.w); }
struct Ring { c: i32, m: i32, j: i32, inside: bool } // the first cell of a group, how many it has, its row; whether it has cells, and not only the last faces along r
fn ringOf(id: vec3<u32>, faces: bool) -> Ring {
    let q = i32(id.x) + i32(id.y) * 4194240; let wide = P.nx + 1; let half = P.nz / 2; if (T.dt <= 0.0 || q >= wide * half * ${rows.length}) { return Ring(-1, 0, 0, false); }
    var rows = ROWS; let i = q % wide; let k = (q / wide) % half; let j = rows[q / (wide * half)]; var m = groupOf(j); if (faces) { m = min(m, groupOf(j - 1)); }
    if (m < 2 || k * m >= P.nz) { return Ring(-1, 0, 0, false); }
    return Ring(P.gx + i + P.sy * j + P.sz * (P.gz + k * m), m, j, i < P.nx);
}
fn beyondGroup(c: i32, m: i32, o: i32) -> i32 { let k = c / P.sz; return c + P.sz * (P.gz + (k - P.gz + o * m + P.nz) % P.nz - k); } // the first cell of the o-th group on
fn endsOf(slot: i32, c: i32, m: i32, bound: f32) -> vec3<f32> { // the mean of a group and, over it, its values at its two ends
    let s = slot * P.size; let Q = F[s + c]; let A = F[s + beyondGroup(c, m, -2)] - Q; let L = F[s + beyondGroup(c, m, -1)] - Q; let R = F[s + beyondGroup(c, m, 1)] - Q; let D = F[s + beyondGroup(c, m, 2)] - Q;
    var to = quartic(A, L, R, D, bound); var from_ = quartic(D, R, L, A, bound);
    if (L * R < -1e-5 * (L * L + R * R)) { if (to * from_ >= 0.0) { to = 0.0; from_ = 0.0; } else if (abs(to) > 2.0 * abs(from_)) { to = -2.0 * from_; } else if (abs(from_) > 2.0 * abs(to)) { from_ = -2.0 * to; } }
    return vec3<f32>(Q, from_, to);
}
fn partOf(e: vec3<f32>, o: i32, m: i32) -> f32 { let a = f32(o) / f32(m); let b = f32(o + 1) / f32(m); let middle = 0.5 * (a + b); return e.x + e.y + (e.z - e.y) * middle - 3.0 * (e.y + e.z) * (middle - (a * a + a * b + b * b) / 3.0); }
fn held(slot: i32, c: i32, m: i32, e: vec3<f32>) -> vec3<f32> { // drawn flatter, so that no part is above or below all three of the group and the two beside it (as mhd.js)
    let s = slot * P.size; let one = F[s + beyondGroup(c, m, -1)]; let other = F[s + beyondGroup(c, m, 1)]; let most = max(e.x, max(one, other)); let least = min(e.x, min(one, other)); var high = e.x; var low = e.x;
    for (var o = 0; o < m; o++) { let x = partOf(e, o, m); high = max(high, x); low = min(low, x); }
    return vec3<f32>(e.x, min(select(1.0, (most - e.x) / (high - e.x), high > most), select(1.0, (e.x - least) / (e.x - low), low < least)) * e.yz);
}
fn moving(c: i32) -> f32 { // the energy of the flow and the field in a cell
${grid}    let s = P.size; let m = vec3<f32>(U[s + c], U[2 * s + c], U[3 * s + c]); let b = vec3<f32>(${[0, 1, 2].map(q => halves(q, 'U', 'c')).join(', ')});
    return 0.5 * (dot(m, m) / U[c] + dot(b, b));
}
@compute @workgroup_size(64)
fn ringmeans(@builtin(global_invocation_id) id: vec3<u32>) {
    let g = ringOf(id, false); if (g.c < 0 || !g.inside) { return; }
    let s = P.size; let at = ${block(1, 3, 'g.j')}.xy; var rho = 0.0; var mom = vec3<f32>(); var e = 0.0; var more = 0.0;
    for (var o = 0; o < g.m; o++) {
        let c = g.c + o * P.sz; let t = ${block(2, 1, '(c / P.sz)')}.xy; let level = U[s + c] * at.x + U[2 * s + c] * at.y;
        rho += U[c]; mom += vec3<f32>(level * t.x - U[3 * s + c] * t.y, level * t.y + U[3 * s + c] * t.x, U[s + c] * at.y - U[2 * s + c] * at.x); e += U[4 * s + c]; more += moving(c);
    }
    let per = 1.0 / f32(g.m); F[g.c] = rho * per; F[s + g.c] = mom.x / rho; F[2 * s + g.c] = mom.y / rho; F[3 * s + g.c] = mom.z / rho; F[4 * s + g.c] = e * per; F[5 * s + g.c] = more * per;
}
@compute @workgroup_size(64)
fn ringfacemeans(@builtin(global_invocation_id) id: vec3<u32>) {
    let s = P.size;
    { let g = ringOf(id, false); if (g.c >= 0) { var sum = 0.0; for (var o = 0; o < g.m; o++) { sum += U[5 * s + g.c + o * P.sz]; } F[6 * s + g.c] = sum / f32(g.m); } }
    { let g = ringOf(id, true); if (g.c >= 0 && g.inside) { var sum = 0.0; for (var o = 0; o < g.m; o++) { sum += U[6 * s + g.c + o * P.sz]; } F[7 * s + g.c] = sum / f32(g.m); } }
}
@compute @workgroup_size(64)
fn ringfaces(@builtin(global_invocation_id) id: vec3<u32>) {
    let s = P.size;
    { let g = ringOf(id, false); if (g.c >= 0) { let e = endsOf(6, g.c, g.m, 4.0); for (var o = 0; o < g.m; o++) { let c = g.c + o * P.sz; let b = partOf(e, o, g.m); F[8 * s + c] = b - U[5 * s + c]; U[5 * s + c] = b; } } }
    { let g = ringOf(id, true); if (g.c >= 0 && g.inside) { let e = endsOf(7, g.c, g.m, 4.0); for (var o = 0; o < g.m; o++) { let c = g.c + o * P.sz; let b = partOf(e, o, g.m); F[9 * s + c] = b - U[6 * s + c]; U[6 * s + c] = b; } } }
}
@compute @workgroup_size(64)
fn ringphi(@builtin(global_invocation_id) id: vec3<u32>) {
    let g = ringOf(id, false); if (g.c < 0 || !g.inside) { return; }
    let c = g.c; let low = min(g.m, groupOf(g.j - 1)) > 1; let high = min(g.m, groupOf(g.j + 1)) > 1; var more = 0.0;
${grid}    let s = P.size; let per = 1.0 / ${onFace(2, 1)};
    for (var o = 0; o < g.m - 1; o++) {
        let a = c + o * P.sz; more -= per * (${net(0, 'F[8 * s + a + 1]', 'F[8 * s + a]')} + ${net(1, 'select(0.0, F[9 * s + a + P.sy], high)', 'select(0.0, F[9 * s + a], low)')});
        U[7 * s + a + P.sz] += more;
    }
}
@compute @workgroup_size(64)
fn ringcells(@builtin(global_invocation_id) id: vec3<u32>) {
    let g = ringOf(id, false); if (g.c < 0 || !g.inside) { return; }
    let s = P.size; let at = ${block(1, 3, 'g.j')}.xy; let bound = ${f(careful)};
    var r = endsOf(0, g.c, g.m, bound); var e = endsOf(4, g.c, g.m, bound); let x = endsOf(1, g.c, g.m, 4.0); let y = endsOf(2, g.c, g.m, 4.0); let z = endsOf(3, g.c, g.m, 4.0);
    r = held(0, g.c, g.m, r); e = held(4, g.c, g.m, e);
    var shift = vec3<f32>(); for (var o = 0; o < g.m; o++) { shift += partOf(r, o, g.m) * vec3<f32>(partOf(x, o, g.m), partOf(y, o, g.m), partOf(z, o, g.m)); }
    shift = vec3<f32>(x.x, y.x, z.x) - shift / (f32(g.m) * r.x);
    for (var o = 0; o < g.m; o++) {
        let c = g.c + o * P.sz; let t = ${block(2, 1, '(c / P.sz)')}.xy; let rho = partOf(r, o, g.m); let v = vec3<f32>(partOf(x, o, g.m), partOf(y, o, g.m), partOf(z, o, g.m)) + shift; let level = v.x * t.x + v.y * t.y;
        U[c] = rho; U[s + c] = rho * (level * at.x + v.z * at.y); U[2 * s + c] = rho * (level * at.y - v.z * at.x); U[3 * s + c] = rho * (v.y * t.x - v.x * t.y); U[4 * s + c] = partOf(e, o, g.m);
    }
}
@compute @workgroup_size(64)
fn ringheat(@builtin(global_invocation_id) id: vec3<u32>) {
    let g = ringOf(id, false); if (g.c < 0 || !g.inside) { return; }
    let s = P.size; let before = F[5 * s + g.c]; var after = 0.0; var heat = 0.0;
    for (var o = 0; o < g.m; o++) { let c = g.c + o * P.sz; after += moving(c); heat += U[4 * s + c]; }
    let more = before - after / f32(g.m); heat /= f32(g.m);
    if (heat + more > 0.5 * heat && eosPressure(U[g.c], heat) >= ${f(share)} * before) { for (var o = 0; o < g.m; o++) { U[4 * s + g.c + o * P.sz] += more; } }
}`;

// resistivity after the step, η per cell as in mhd.js (uniform, a trigger, an anomalous part): η of every cell and one ring of ghosts
// into J[3] (and its largest, with a quarter of J ∂η/∂J, into the state for the next step's limit), from |J| at the cell centers; E = η J on the edges along
// each direction into J (η the mean of the cells around the edge; none tangential on a conductor), in a plane also its sum over the
// time on the edges along z into J[4], as mhd.js keeps it (`tally`); the resistive Poynting flux
// E × B across the faces into the energy slot of F; then the internal energy and the field at cell centers, and the faces by Stokes
const resistive = r => !!(typeof r === 'number' ? r : r && (r.uniform || r.anomalous || r.trigger)), planar = active => active[0] && active[1] && !active[2];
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
    var value = ${f(ohm.uniform ?? 0)}; var coming = 0.0;
${anomalous ? `    let drift = length(vec3<f32>(${slope(2, 1)} - ${slope(1, 2)}, ${slope(0, 2)} - ${slope(2, 0)}, ${slope(1, 0)} - ${slope(0, 1)}))${anomalous.drift === false ? '' : ' / U[c]'};
    if (drift > ${f(anomalous.threshold)}) {
        let height = ${anomalous.height ? `exp(-sq((${x(anomalous.height.axis)} - ${f(anomalous.height.center)}) / ${f(anomalous.height.scale)}))` : '1.0'};
        let grown = min(${f(anomalous.max)}, ${f(anomalous.coefficient)} * (drift / ${f(anomalous.threshold)} - 1.0) * height);
        let steep = select(0.0, ${f(anomalous.coefficient)} * drift / ${f(anomalous.threshold)} * height, grown < ${f(anomalous.max)}); // J ∂η/∂J
        if (when >= ${f(anomalous.from ?? 0)}) { value += grown; coming = 0.25 * steep; } else { coming = grown + 0.25 * steep; } // (before its time it bounds the step already)
    }` : ''}
${trigger ? `    if (when < ${f(Number.isFinite(trigger.until) ? trigger.until : 3e38)}) { // (an endless trigger comes through JSON as null)
        // (a distance from squares and a root, never pow of a negative number, and in 1D the absolute value: a compiler has been seen
        // to fold sqrt(pow(x, 2)) into x)
        let r = ${active.filter(Boolean).length === 1 ? `abs(${x(active.indexOf(true))} - ${f(trigger.center[active.indexOf(true)] ?? 0)})` : `sqrt(${[0, 1, 2].filter(d => active[d]).map(d => `sq(${x(d)} - ${f(trigger.center[d] ?? 0)})`).join(' + ')})`} / ${f(trigger.radius)};
        if (r < 1.0) { value += ${f(trigger.eta)} * (1.0 - r) * (1.0 - r) * (1.0 + 2.0 * r); } // 2r³ − 3r² + 1, never below zero by rounding (the maximum is taken of the bits)
    }` : ''}
    J[3 * s + c] = value;
    atomicMax(&T.eta, bitcast<u32>(value + coming));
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
    J[${e} * s + c] = e;${e === 2 && planar(active) ? ' J[4 * s + c] += T.dt * e;' : ''}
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

// Spitzer conduction along the field by RKL1 stages, as mhd.js has them: the temperature (in T₀) of every cell into X[0]; what each
// face has sent since the half of the step began, Q_j, into the first slot of its direction in F, which conduction leaves free (the
// transverse gradients limited twice as Sharma & Hammett (2007) do, the flux saturated); and the energy of the cells from that at the
// start of the half, X[1], and the change since, X[2]. conduction: { kappa (code), T0 (K), saturation, csat (q_sat = csat ρ T'^(3/2)),
// reach, stages }
const conductive = ({ kappa, T0, saturation, csat, reach, trac }, active, dirs, axes) => {
    const { S, g, n, h, stretched, index, measure, block, grid, wide, gap, background, feet, inverseSquares, of, foot, sphere, grouped, net, onFace, halves, scale, fed } = axes;
    const cell = (e, q) => sphere && active[e] ? halves(e, 'U', q) : active[e] ? `0.5 * (U[${5 + e} * s + ${q}] + U[${5 + e} * s + ${q} + ${S[e]}])` : `U[${5 + e} * s + ${q}]`;
    return `
@compute @workgroup_size(256)
fn heatT(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = i32(id.x) + i32(id.y) * 16776960; let s = P.size;
    if (c >= s - P.sz) { return; }
    // a stage may overshoot below zero internal energy where the temperature jumps: the pressure floor, as mhd.js's primitives
    // give it (T^{5/2} of a negative T would be NaN)
    X[c] = eosTemperature(U[c], max(eosPressure(U[c], U[4 * s + c]), P.pFloor)) / ${f(T0)};
}
// 2 Σ 1/h² / c_v of a cell and a little to spare: the inverse of the conductivity that it bears over a time of one (mhd.js)
fn heatLoad(c: i32) -> f32 {
${grid}    let t = X[c];
    return ${f(0.002 * spare)} * t * (${inverseSquares}) / (eosEnergyT(U[c], ${f(T0)} * t * 1.001) - eosEnergyT(U[c], ${f(T0)} * t));
}
${dirs.map(d => {
        const others = [0, 1, 2].filter(e => e !== d && active[e]), stored = d === 0 && (fed[0] || fed[1]), apiece = grouped || stored, wall = e => `eosTemperature(${sphere.reservoir[e].wall.map(f).join(', ')}) * ${(1 / T0).toExponential()}`;
        return `
@compute @workgroup_size(64)
fn heatflux${d}(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = faceIndex${d}(id);
    if (c < 0) { return; }
${grid}    let s = P.size; let m = c - ${S[d]};
    var b = array<f32, 3>(0.0, 0.0, 0.0);
${[0, 1, 2].map(e => e === d ? `    b[${e}] = U[${5 + e} * s + c];` : `    b[${e}] = 0.5 * (${cell(e, 'm')} + ${cell(e, 'c')});`).join('\n')}${background ? `\n    { let b0 = behindFace${d}(c); b[0] += b0.x; b[1] += b0.y; b[2] += b0.z; }` : ''}
    let size = sqrt(b[0] * b[0] + b[1] * b[1] + b[2] * b[2]);
    if (!(size > 0.0)) { F[${d * 8} * s + c] = 0.0; return; }
${apiece ? `    var tm = X[m]; var tc = X[c]; var way = ${gap(d)};
${stored ? `    // on a reservoir from its wall, half a cell away
${fed[0] ? `    if (i0 == ${g[0]}) { tm = ${wall(0)}; way = 0.5 * g0.x; }\n` : ''}${fed[1] ? `    if (i0 == ${g[0]} + ${n[0]}) { tc = ${wall(1)}; way = 0.5 * ${measure(0, 'i0 - 1')}.x; }\n` : ''}` : ''}${d === 2 ? `    let many = i32(t2.w); if (many > 1) { // around a pole from group to group, by the temperatures in their middles (as mhd.js)
        let k = i2 - P.gz; if (k % many != 0) { F[16 * s + c] = 0.0; return; }
        let m0 = select(c - many * P.sz, c + (P.nz - many) * P.sz, k == 0); let c0 = select(c, c - P.nz * P.sz, k == P.nz); let half = (many / 2) * P.sz;
        tm = 0.5 * (X[m0 + half - P.sz] + X[m0 + half]); tc = 0.5 * (X[c0 + half - P.sz] + X[c0 + half]); way *= f32(many);
    }
` : ''}` : ''}${feet[d][0] || feet[d][1] ? `    { // into a foot (as mhd.js)
        let i = ${index[d]}; let low = ${feet[d][0] ? `i == ${g[d]}` : 'false'};
        if (low${feet[d][1] ? ` || i == ${g[d]} + ${n[d]}` : ''}) {
            let own = select(m, c, low); let ghost = select(c, m, low); let way = select(-1.0, 1.0, low); let up = abs(b[${d}]) / size; if (up == 0.0) { F[${d * 8} * s + c] = 0.0; return; }
            let t = X[own]; let above = t - ${f(foot.T1)}; let wide = ${of(d, 'own')}; let from_ = pour(own, 0.5 * wide / up, t * ${f(T0)}); let q = min(reaching(from_.rest, from_.warm, X[s + ghost]).x, X[2 * s + ghost]);
            let w = T.dt / (P.stages * P.stages + P.stages); let holds = (eosEnergyT(U[own], ${f(T0)} * t * 1.001) - eosEnergyT(U[own], ${f(T0)} * t)) / (t * 0.001);
            let down = min(q * up, 2.0 * abs(above) / wide * up * up / (w * heatLoad(own))); let room = R.stage * wide * holds * max(0.0, t - ${f(foot.floor)}); // (no more than the stages carry, nor than what the cell has)
            F[${d * 8} * s + c] = way * max(way * select(F[${d * 8} * s + c], 0.0, R.stage < 1.5) - (2.0 * R.stage - 1.0) * w * down, -room);
            return;
        }
    }
` : ''}    var along = b[${d}] / size * ${apiece ? '(tc - tm) / way' : `(X[c] - X[m]) / ${gap(d)}`};
${others.map(e => `    {
        let se = ${S[e]}; ${sphere && e ? `let hb = g${e}.y; let ha = ${measure(e, `i${e} + 1`)}.y; let own = vec2<f32>(${d ? 'r2.z' : `${block(0, 2, 'i0 - 1')}.z`}${e === 1 ? '' : d === 1 ? ` * ${block(1, 2, 'i1 - 1')}.z` : ' * t2.z'}, ${scale[e]}); // (the lengths of either cell)` : stretched[e] ? `let hb = g${e}.y; let ha = ${measure(e, `i${e} + 1`)}.y;` : `let he = ${h[e]};`}
        let atm = limit((X[m] - X[m - se]) / ${sphere && e ? '(hb * own.x)' : stretched[e] ? 'hb' : 'he'}, (X[m + se] - X[m]) / ${sphere && e ? '(ha * own.x)' : stretched[e] ? 'ha' : 'he'}); let atc = limit((X[c] - X[c - se]) / ${sphere && e ? '(hb * own.y)' : stretched[e] ? 'hb' : 'he'}, (X[c + se] - X[c]) / ${sphere && e ? '(ha * own.y)' : stretched[e] ? 'ha' : 'he'});
        along += b[${e}] / size * limit(atm, atc);
    }`).join('\n')}
    let tf = 0.5 * (${apiece ? 'tm + tc' : 'X[m] + X[c]'}); let across = b[${d}] / size * along;
    var k = ${f(kappa)} * pow(${trac ? 'max(tf, max(X[3 * s + image(m)], X[3 * s + image(c)]))' : 'tf'}, 2.5);
${saturation ? `    k = k / (1.0 + k * (abs(along)${reach ? ` + tf / ${f(reach)}` : ''}) / (${f(csat)} * 0.5 * (U[m] + U[c]) * pow(tf, 1.5)));\n` : ''}    // no better than the stages carry; and a sum that has come to run from the cold to the hot side starts anew (both told in mhd.js)
    let w = T.dt / (P.stages * P.stages + P.stages); let over = k * w * max(heatLoad(m), heatLoad(c));
    var sent = select(F[${d * 8} * s + c], 0.0, R.stage < 1.5) - (2.0 * R.stage - 1.0) * w * k / max(1.0, over) * across;
    if (sent * across > 0.0 && abs(along) * ${apiece ? 'way' : gap(d)} > 0.2 * tf && over < 1.0) { sent = 0.0; }
    F[${d * 8} * s + c] = sent;
}`;
    }).join('\n')}
@compute @workgroup_size(64)
fn heatcells(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = innerIndex(id);
    if (c < 0) { return; }
${grid}    let s = P.size;
    if (R.stage < 1.5) { // a half begins, with the floor that the primitives of mhd.js put on the energy (what is no number stays)
        let e = U[4 * s + c]; X[s + c] = select(e, eosEnergy(U[c], P.pFloor), eosPressure(U[c], e) <= P.pFloor); X[2 * s + c] = 0.0;
    }
    let change = X[2 * s + c] + (${dirs.map(d => sphere ? `-${net(d, `F[${d * 8} * s + c + ${S[d]}]`, `F[${d * 8} * s + c]`)}` : `(F[${d * 8} * s + c] - F[${d * 8} * s + c + ${S[d]}]) / ${wide(d)}`).join(' + ')}) / R.stage;
    X[2 * s + c] = change; U[4 * s + c] = X[s + c] + change;
}${grouped ? `
@compute @workgroup_size(64)
fn heatring(@builtin(global_invocation_id) id: vec3<u32>) { // the cells of a group gain or lose each by the heat that it began with (as mhd.js)
    let g = ringOf(id, false); if (g.c < 0 || !g.inside) { return; }
    let s = P.size; var sum = 0.0; var all = 0.0; for (var o = 0; o < g.m; o++) { sum += X[2 * s + g.c + o * P.sz]; all += X[s + g.c + o * P.sz]; }
    sum /= all; for (var o = 0; o < g.m; o++) { let c = g.c + o * P.sz; let own = sum * X[s + c]; X[2 * s + c] = own; U[4 * s + c] = X[s + c] + own; }
}` : ''}${trac ? (trac.local ? localTrac(trac, kappa, T0, active, dirs, axes) : tracKernels(trac, active, dirs, axes)) : ''}`;
};

// the local TRAC as mhd.js has it (Johnston et al. 2021): each cell's cutoff in X[3] (T₀) from the temperatures X[0], its flow
// along the field, its losses and its heating
const localTrac = ({ floor }, kappa, T0, active, dirs, { S, grid, wide, central, background, sphere, halves }) => `
@compute @workgroup_size(64)
fn traclocal(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = innerIndex(id); if (c < 0) { return; }
${grid}    let s = P.size; let t = X[c]; X[3 * s + c] = t;
    var b = vec3<f32>(${[0, 1, 2].map(e => active[e] ? sphere ? halves(e, 'U', 'c') : `0.5 * (U[${5 + e} * s + c] + U[${5 + e} * s + c + ${S[e]}])` : `U[${5 + e} * s + c]`).join(', ')})${background ? ' + behind(c)' : ''};
    let size = length(b);
    if (!(size > 0.0) || t <= ${f(1.001 * floor)}) { return; }
    b = b / size;
    let along = ${dirs.map(d => `b[${d}] * (X[c + ${S[d]}] - X[c - ${S[d]}]) * ${central(d)}`).join(' + ')};
    let inverse = ${dirs.map(d => `sq(b[${d}] / ${wide(d)})`).join(' + ')};
    if (!(inverse > 0.0)) { return; } // the field runs across the grid
    let way = 1.0 / sqrt(inverse);
    let r = U[c]; let flow = dot(b, vec3<f32>(U[s + c], U[2 * s + c], U[3 * s + c])) / r; let p = max(eosPressure(r, U[4 * s + c]), P.pFloor);
    let both = sources(c); let lost = max(0.0, both.y * lambda(t * ${f(T0)}).x - both.x);
    let a = select(2.5 * p / t * abs(flow), 0.0, way * abs(along) < 0.25 * t);
    X[3 * s + c] = max(t, pow(way * (a + sqrt(a * a + ${f(4 * kappa)} * pow(t, 1.5) * lost)) / ${f(kappa)}, 0.4));
}`;

// TRAC as mhd.js has it, from the temperatures X[0] of the first stage: the bins in TB (the cutoffs, then the peaks, as bits of
// positive floats, by atomic maxima; then A_z along the bottom corners), each cell's bin in X[4] and its cutoff in X[3] (T₀). In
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
        X[4 * s + c] = f32(k);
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
    X[4 * s + c] = 0.0;
    if (jump > 0.5 * t) { atomicMax(&TB[0], bitcast<u32>(t + 0.5 * jump)); }
    atomicMax(&TB[${count}], bitcast<u32>(t));
}`}
@compute @workgroup_size(64)
fn traccutoff(@builtin(global_invocation_id) id: vec3<u32>) {
    let c = innerIndex(id); if (c < 0) { return; }
    let s = P.size; let k = i32(X[4 * s + c]);
    let cut = bitcast<f32>(atomicLoad(&TB[k])); let peak = bitcast<f32>(atomicLoad(&TB[${count} + k]));
    X[3 * s + c] = min(max(cut, ${f(floor)}), max(${f(fraction)} * peak, ${f(floor)}));
}`;
};

// optically thin losses (Klimchuk, Patsourakos & Cargill 2008) and heating over the step in each active cell, implicitly by Newton's
// method within [floor, the heating alone]: radiation { cooling: n_e n_H/ρ² dt-free coefficient over the rate unit, heating: { rate
// (code units), scale, axis } or { profile, axis } (the profile in the uniform HP), floor (K), maps: { from } or none } — with maps
// the heating is HM[c], plus HM[size + c] once the time (at the end of the step) reaches `from`, and the losses are HM[2 size + c]
// of themselves
const radiate = ({ cooling, heating: { rate = 0, scale = 0, axis = 1, profile = null } = {}, floor, maps = null }, { g, index, grid, middle, feet, onFoot }, tracT0 = 0) => `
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
    if (c < 0 || T.dt <= 0.0) { return; }
    let s = P.size; let dt = T.dt; let r = U[c];
    let e0 = U[4 * s + c]; if (!(abs(e0) < 3.0e38)) { return; } // (what is no number stays)
    let both = sources(c); let heat = both.x * dt; ${feet.flat().some(Boolean) ? `var cool = both.y * dt; if (${feet.map((at, d) => at[0] || at[1] ? onFoot(d) : '').filter(Boolean).join(' || ')}) { cool *= steeper(c, eosTemperature(r, eosPressure(r, e0)), both.y); }` : 'let cool = both.y * dt;'}
    let Tc = ${tracT0 ? `X[3 * s + c] * ${f(tracT0)}` : '0.0'};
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
let device, buffers, pipelines = {}, groups = {}, counts = {}, config, params, trouble = ''; // (trouble: what the device itself complained of, a lost device or an error nobody asked for)

const init = async ({ header: { config: c, eos }, arrays }) => {
    config = c;
    const adapter = await navigator.gpu?.requestAdapter({ powerPreference: 'high-performance' });
    if (!adapter) throw new Error('no WebGPU adapter');
    device = await adapter.requestDevice({ requiredLimits: { maxStorageBufferBindingSize: adapter.limits.maxStorageBufferBindingSize, maxBufferSize: adapter.limits.maxBufferSize, maxStorageBuffersPerShaderStage: Math.min(8, adapter.limits.maxStorageBuffersPerShaderStage) } });
    device.lost.then(({ message }) => { trouble = `the device was lost: ${message}`; });
    device.addEventListener('uncapturederror', event => { trouble ||= event.error.message; });
    const { n, g, N, s, h, active, size, courant, floor } = config, usage = GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST | GPUBufferUsage.COPY_SRC;
    const make = count => device.createBuffer({ size: 4 * count, usage });
    buffers = { 1: make(8 * size), 2: make(8 * size), 3: make(12 * size), 4: make(24 * size), 5: make(3 * size), 6: make(12) };
    buffers[0] = device.createBuffer({ size: 80, usage: GPUBufferUsage.UNIFORM | GPUBufferUsage.COPY_DST });
    config.turns = config.limiter === 'mp5' ? [[0, 1 / 2], [0, 1 / 2], [2 / 3, 1 / 2], [0, 1 / 2]] : [[0, 1], [1 / 2, 1]]; // the stages of a step, as mhd.js: SSP-RK3 for the quartics, SSP-RK2 for the lines
    buffers.turns = config.turns.map(([keep, part], q) => {
        const buffer = device.createBuffer({ size: 16, usage: GPUBufferUsage.UNIFORM | GPUBufferUsage.COPY_DST });
        device.queue.writeBuffer(buffer, 0, new Float32Array([keep, part, q === config.turns.length - 1 ? 1 : 0, 0]));
        return buffer;
    });
    params = new ArrayBuffer(80);
    const ints = new Int32Array(params, 0, 12), floats = new Float32Array(params, 48, 8);
    ints.set([...n, ...g, ...N, s[1], s[2], size]);
    floats.set([...h, courant, floor.rho, floor.p, 0, Math.floor((config.conduction?.stages ?? 0) / 2)]);
    device.queue.writeBuffer(buffers[0], 0, params);
    arrays.slice(0, 8).forEach((a, q) => device.queue.writeBuffer(buffers[1], 4 * q * size, a));
    if (config.radiation?.maps) { buffers[13] = make(3 * size); arrays.slice(8, 11).forEach((a, q) => device.queue.writeBuffer(buffers[13], 4 * q * size, a)); }
    if (config.background === 'faces') { buffers[15] = make(6 * size); arrays.slice(config.radiation?.maps ? 11 : 8).slice(0, 6).forEach((a, q) => device.queue.writeBuffer(buffers[15], 4 * q * size, a)); }
    clock = config.start ?? 0;
    // the state: no step yet; what the resistivity of the start gives (`stiff`) bounds the first one
    const ohm = typeof config.resistivity === 'number' ? { uniform: config.resistivity } : config.resistivity ?? {};
    device.queue.writeBuffer(buffers[6], 0, new Float32Array([0, config.start ?? 0, 0, 0, config.stiff ?? 0, 0, 0, 0]));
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
    const module = device.createShaderModule({ code: source({ active, boundary: config.boundary, limiter: config.limiter, eos, gravity: config.gravity, fall: config.fall, edges: config.edges, radiation: config.radiation, conduction: config.conduction, resistivity: config.resistivity, open: config.open, share: config.share, metrics, background: config.background, alfven: config.floor.alfven ?? 0, friction: config.friction, courant: config.courant, sphere: config.sphere }) });
    const info = await module.getCompilationInfo();
    const errors = info.messages.filter(m => m.type === 'error');
    if (errors.length) throw new Error(errors.map(m => `${m.lineNum}:${m.linePos} ${m.message}`).join('\n'));
    // the kernels, their bindings and their invocation counts
    const dirs = [0, 1, 2].filter(d => active[d]), wide = d => active[d] ? n[d] + 2 : 1;
    const trac = config.conduction?.trac, plane = active[0] && active[1] && !active[2];
    if (config.radiation?.lines) {
        buffers[17] = make(config.radiation.lines.tables); device.queue.writeBuffer(buffers[17], 0, arrays.at(-1));
        buffers[16] = device.createBuffer({ size: 16, usage: GPUBufferUsage.UNIFORM | GPUBufferUsage.COPY_DST });
        warmth = { next: config.start ?? 0, portion: 8192 };
    }
    const warmed = config.radiation?.maps ? [13, ...(config.radiation.maps.from !== null ? [6] : [])] : config.radiation?.heating?.profile ? [12] : []; // what `sources` reads
    const standing = d => [].concat(config.boundary[d]).includes('foot') ? [8, ...warmed] : []; // (at a foot the fluxes take the heat of the cell that stands there)
    const kernels = { prims: [[0, 1, 3], size, 256], speeds: [[0, 1, 3, 6, ...(trac ? [8] : [])], n[0] * n[1] * n[2], 64], timestep: [[0, 6], 1, 1] };
    for (const d of dirs) {
        kernels[`ghosts${d}`] = [[0, 1], [0, 1, 2].filter(q => q !== d).reduce((m, q) => m * (N[q] + 1), 1) * g[d], 64];
        kernels[`flux${d}`] = kernels[`mend${d}`] = [[0, 1, 3, 4, ...standing(d)], [0, 1, 2].reduce((m, q) => m * (q === d ? n[q] + 1 : wide(q)), 1), 64];
        kernels[`faces${d}`] = [active[(d + 1) % 3] || active[(d + 2) % 3] ? [0, 1, 2, 5, 6, 7] : [0, 1, 2, 6, 7], [0, 1, 2].reduce((m, q) => m * (q === d ? n[q] + 1 : n[q]), 1), 64];
    }
    if (dirs.length > 1) for (const d of dirs) kernels[`poynting${d}`] = [[0, 3, 4, 5], [0, 1, 2].reduce((m, q) => m * (q === d ? n[q] + 1 : n[q]), 1), 64];
    for (let e = 0; e < 3; e++) {
        const a = (e + 1) % 3, b = (e + 2) % 3;
        if (active[a] && active[b]) kernels[`emf${e}`] = [[0, 1, 3, 4, 5, 6], [0, 1, 2].reduce((m, q) => m * (q === a || q === b ? n[q] + 1 : n[q]), 1), 64];
    }
    const { sphere } = config, ringed = sphere?.rows.length ? (n[0] + 1) * (n[2] / 2) * sphere.rows.length : 0;
    if (sphere && (sphere.poles[0] || sphere.poles[1])) { kernels.axial = [[0, 1], n[0] * n[2], 64]; if (active[2]) kernels.axisemf = [[0, 5], n[0], 1]; }
    if (ringed) Object.assign(kernels, { ringmeans: [[0, 1, 4, 6], ringed, 64], ringfacemeans: [[0, 1, 4, 6], ringed, 64], ringfaces: [[0, 1, 4, 6], ringed, 64], ringphi: [[0, 1, 4, 6], ringed, 64], ringcells: [[0, 1, 4, 6], ringed, 64], ringheat: [[0, 1, 4, 6], ringed, 64] });
    if (config.radiation?.lines) { kernels.heatfield = [[0, 1, 4], size, 256]; kernels.heatlines = [[0, 4, 13, 16, 17], n[0] * n[1] * n[2], 64]; }
    kernels.curls = [[0, 3, 4], [0, 1, 2].reduce((m, q) => m * wide(q), 1), 64];
    kernels.watch = [[0, 1, 3, 4, ...(config.friction ? [6] : [])], [0, 1, 2].reduce((m, q) => m * wide(q), 1), 64];
    kernels.cells = [[0, 1, 2, 3, 4, 6, 7], n[0] * n[1] * n[2], 64];
    kernels.drained = [[0, 1, 3, 4, 6, 7], n[0] * n[1] * n[2], 64];
    kernels.settle = [[0, 1, 3, 6], n[0] * n[1] * n[2], 64];
    if (config.radiation) kernels.radiate = [[0, 1, 6, ...(trac ? [8] : []), ...(config.radiation.maps ? [13] : config.radiation.heating?.profile ? [12] : [])], n[0] * n[1] * n[2], 64];
    if (resistive(config.resistivity)) {
        buffers[10] = make((planar(active) ? 5 : 4) * size);
        kernels.eta = [[0, ...(ohm.anomalous ? [1] : []), 6, 10], [0, 1, 2].reduce((m, q) => m * (active[q] ? n[q] + 2 : 1), 1), 64]; // the state only for the current
        for (let e = 0; e < 3; e++) { // (an edge with no active direction across it has no current and reads no state)
            const reads = active[(e + 1) % 3] || active[(e + 2) % 3];
            kernels[`current${e}`] = [[0, ...(reads ? [1] : []), ...(e === 2 && planar(active) ? [6] : []), 10], [0, 1, 2].reduce((m, q) => m * (q === (e + 1) % 3 || q === (e + 2) % 3 ? (active[q] ? n[q] + 1 : 1) : n[q]), 1), 64];
        }
        for (const d of dirs) {
            kernels[`resistflux${d}`] = [[0, 1, 4, 10], [0, 1, 2].reduce((m, q) => m * (q === d ? n[q] + 1 : n[q]), 1), 64];
            kernels[`resistfaces${d}`] = [[0, 1, 6, ...(active[(d + 1) % 3] || active[(d + 2) % 3] ? [10] : [])], [0, 1, 2].reduce((m, q) => m * (q === d ? n[q] + 1 : n[q]), 1), 64]; // (in 1D no E moves the normal face)
        }
        kernels.resistcells = [[0, 1, 4, 6, 10], n[0] * n[1] * n[2], 64];
    }
    if (config.conduction) {
        buffers[8] = make((trac ? trac.local ? 4 : 5 : 3) * size);
        // which stage of a half of the step it is, from 1
        buffers.stages = Array.from({ length: Math.floor(config.conduction.stages / 2) }, (_, q) => {
            const buffer = device.createBuffer({ size: 16, usage: GPUBufferUsage.UNIFORM | GPUBufferUsage.COPY_DST });
            device.queue.writeBuffer(buffer, 0, new Float32Array([q + 1, 0, 0, 0]));
            return buffer;
        });
        kernels.heatT = [[0, 1, 8], size, 256];
        for (const d of dirs) kernels[`heatflux${d}`] = [[0, 1, 4, 6, 8, 9, ...standing(d).filter(b => b !== 8 && b !== 6)], [0, 1, 2].reduce((m, q) => m * (q === d ? n[q] + 1 : n[q]), 1), 64];
        kernels.heatcells = [[0, 1, 4, 8, 9], n[0] * n[1] * n[2], 64];
        if (ringed) kernels.heatring = [[0, 1, 6, 8], ringed, 64];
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
        const bound = [...bindings, ...(metrics ? [14] : []), ...(config.background === 'faces' ? [15] : [])], layout = device.createBindGroupLayout({ entries: bound.map(b => ({ binding: b, visibility: GPUShaderStage.COMPUTE, buffer: { type: [0, 7, 9, 12, 14, 16].includes(b) ? 'uniform' : [2, 15, 17].includes(b) || (b === 13 && name !== 'heatlines') ? 'read-only-storage' : 'storage' } })) });
        pipelines[name] = device.createComputePipeline({ layout: device.createPipelineLayout({ bindGroupLayouts: [layout] }), compute: { module, entryPoint: name } });
        const group = (stage = 0) => device.createBindGroup({ layout, entries: bound.map(b => ({ binding: b, resource: { buffer: b === 7 ? buffers.turns[stage] : b === 9 ? buffers.stages[stage] : buffers[b] } })) });
        groups[name] = (bindings.includes(7) ? buffers.turns : bindings.includes(9) ? buffers.stages : [null]).map((_, q) => group(q));
        const total = Math.ceil(count / size2);
        counts[name] = total > 65535 ? [65535, Math.ceil(total / 65535)] : [total, 1];
    }
    config.dirs = dirs;
    const invalid = await device.popErrorScope();
    if (invalid) throw new Error(`WebGPU validation: ${invalid.message}`);
    return { header: { ok: true, adapter: [adapter.info?.vendor, adapter.info?.architecture].filter(Boolean).join(' / ') } };
};

// the dispatches of one step: save U, ghosts, primitives, the step, then its stages; resistivity, conduction in `stages` RKL1 stages,
// radiation. As in mhd.js the floors are applied after the stages, before anything else works on the state, and at the end: the start
// of the next step is saved with them
const step = (encoder, stages) => {
    encoder.copyBufferToBuffer(buffers[1], 0, buffers[2], 0, buffers[1].size);
    const pass = encoder.beginComputePass(), { dirs, active } = config;
    const go = (name, stage = 0) => { pass.setPipeline(pipelines[name]); pass.setBindGroup(0, groups[name][stage]); pass.dispatchWorkgroups(...counts[name]); };
    const refresh = () => { for (const d of dirs) go(`ghosts${d}`); go('prims'); };
    refresh(); go('speeds'); go('timestep');
    for (let turn = 0; turn < config.turns.length; turn++) {
        if (turn) refresh(); else { go('curls'); go('watch'); }
        for (const d of dirs) go(`flux${d}`);
        go('drained', turn);
        for (const d of dirs) go(`mend${d}`);
        for (let e = 0; e < 3; e++) if (active[(e + 1) % 3] && active[(e + 2) % 3]) go(`emf${e}`);
        if (pipelines.axisemf) go('axisemf');
        if (dirs.length > 1) for (const d of dirs) go(`poynting${d}`);
        go('cells', turn);
        for (const d of dirs) go(`faces${d}`, turn);
        if (pipelines.axial) go('axial');
        go('settle');
        if (pipelines.ringmeans) for (const name of ['ringmeans', 'ringfacemeans', 'ringfaces', 'ringphi', 'ringcells', 'axial', 'ringheat']) go(name);
    }
    if (resistive(config.resistivity) || config.conduction || config.radiation) refresh();
    if (resistive(config.resistivity)) {
        go('eta');
        for (let e = 0; e < 3; e++) go(`current${e}`);
        for (const d of dirs) go(`resistflux${d}`);
        go('resistcells');
        for (const d of dirs) go(`resistfaces${d}`);
    }
    if (config.conduction) { // RKL1 in two halves (as mhd.js), each stage from fresh ghosts and temperatures; TRAC's cutoffs with the first
        const trac = config.conduction.trac, plane = active[0] && active[1] && !active[2];
        for (let half = 0; half < 2; half++) for (let j = 0; j < stages / 2; j++) {
            for (const d of dirs) go(`ghosts${d}`);
            go('heatT');
            if (!half && !j && trac?.local) go('traclocal');
            else if (!half && !j && trac) { go('tracclear'); if (plane) { go('tracbottom'); go('traccolumns'); } else go('tracline'); go('traccutoff'); }
            for (const d of dirs) go(`heatflux${d}`, j);
            go('heatcells', j);
            if (pipelines.heatring) go('heatring');
        }
    }
    if (config.radiation) go('radiate');
    refresh();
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

// on to the time `until`, in groups of up to `batch` steps, a group in as many submissions as it takes to keep each to about
// `patience` seconds by the pace of the last one (a longer one would keep the GPU from the screen and, past 10 s, outlast the
// patience of the system), the time read back after each; the last group holds only the steps still needed. With conduction each
// group gets the fewest stages that carry the hydrodynamic step of the last one (a tenth to spare; the step itself is kept
// within what they carry), at most `conduction.stages`. The groups do not depend on the pace and each is run to its end, though the
// time may be reached before it: a step past `until` leaves the state alone, but takes anew the ratio, η and the cutoffs from which
// the next call starts. So a run gives the same answer to the last bit however fast it goes
// the heating of a shell anew, for the lines of the field as it is: in portions of some `patience` seconds, each waited for
let warmth = null;
const warm = async patience => {
    const total = config.n[0] * config.n[1] * config.n[2], go = async (name, groupsOf) => {
        const encoder = device.createCommandEncoder(), pass = encoder.beginComputePass();
        pass.setPipeline(pipelines[name]); pass.setBindGroup(0, groups[name][0]); pass.dispatchWorkgroups(...groupsOf); pass.end();
        device.queue.submit([encoder.finish()]); await device.queue.onSubmittedWorkDone();
    };
    await go('heatfield', counts.heatfield);
    for (let from = 0; from < total;) {
        const count = Math.min(warmth.portion, total - from), started = performance.now();
        device.queue.writeBuffer(buffers[16], 0, new Int32Array([from, count, 0, 0]));
        await go('heatlines', [Math.ceil(count / 64), 1]);
        from += count;
        const took = (performance.now() - started) / 1e3; if (count === warmth.portion) warmth.portion = 64 * Math.max(8, Math.min(65535, Math.round(count / 64 * Math.min(2, Math.max(0.25, patience / took)))));
    }
};
let pace = 0, clock = 0; // seconds for a unit of work: each stage of a step is 10 of them and each stage of conduction one; the time the state stands at
const run = async ({ header: { until, batch = config.conduction ? 10 : 25, patience = 0.25 } }) => {
    const floats = new Float32Array(params, 48, 8), most = 2 * Math.floor((config.conduction?.stages ?? 0) / 2);
    const stagesFor = ratio => Number.isFinite(ratio) ? Math.min(most, 2 * Math.max(1, Math.ceil((-1 + Math.sqrt(1 + 4.4 * ratio)) / 2))) : most; // (an even number: half of them for each half)
    const start = clock; // (in double precision, and the state does not go back)
    until = Math.max(until, start);
    const span = until - start;
    floats[6] = span;
    const [, , , , , ratio0, , last] = await read(buffers[6], 8);
    device.queue.writeBuffer(buffers[6], 4 * 9, new Float32Array([0, start]));
    let steps = 0, mended = 0, time = start, group = last > 0 ? Math.max(1, Math.min(batch, Math.ceil((until - time) / last))) : 1; // (the first step of all alone tells how long they are)
    const work = stages => 10 * config.turns.length + stages, allowed = stages => pace > 0 ? Math.max(1, Math.floor(patience / (pace * work(stages)))) : 1;
    const near = until - 1e-6 * span; // reached, to the rounding of a float32 time
    let stages = ratio0 > 0 ? stagesFor(ratio0) : most, stageSteps = 0, fresh = false; // (fresh: a group of steps is done)
    const started = performance.now();
    for (let begun = true; ; begun = false) {
        // (between two groups of steps alone, so that it does not hang on the pace)
        if (warmth && (begun || fresh) && clock >= warmth.next - 1e-9 * Math.abs(config.radiation.lines.every)) { await warm(patience); while (warmth.next <= clock + 1e-9 * config.radiation.lines.every) warmth.next += config.radiation.lines.every; }
        fresh = false;
        floats[7] = stages / 2;
        const count = Math.min(group, allowed(stages)), submitted = performance.now();
        device.queue.writeBuffer(buffers[0], 0, params);
        const encoder = device.createCommandEncoder();
        for (let q = 0; q < count; q++) step(encoder, stages);
        device.queue.submit([encoder.finish()]);
        steps += count;
        stageSteps += count * stages;
        const state = await read(buffers[6], 10), [dt, , , , , ratio, , free, , since] = state, bits = new Uint32Array(state.buffer), bad = bits[6], now = start + since;
        mended = bits[8];
        pace = (performance.now() - submitted) / 1e3 / count / work(stages);
        // a run that stops moving, or whose state went non-finite (NaN compares false with everything), must not hang its caller; it
        // fails with the page still serving, so that the state can be pulled and looked into
        if (trouble) return { header: { ok: false, failed: trouble, time } };
        if (bad || !Number.isFinite(now) || !Number.isFinite(dt)) return { header: { ok: false, failed: `the state went non-finite within ${count} steps after the time ${time}`, time } };
        if (!(now > time) && now < near) return { header: { ok: false, failed: `the time stopped at ${now} (dt ${dt}) after ${steps} steps`, time } };
        if (now < near && !((until - now) / free < 1e7) && !(most && stages < stagesFor(ratio))) return { header: { ok: false, failed: `the step has shrunk to ${free} at the time ${now}`, time } };
        clock = time = now >= near ? until : now;
        group -= count;
        if (group > 0) continue;
        if (time >= until) break;
        fresh = true;
        group = Math.max(1, Math.min(batch, Math.ceil((until - time) / free)));
        if (most) stages = stagesFor(ratio);
    }
    return { header: { ok: true, time, steps, seconds: (performance.now() - started) / 1e3, stages: most ? stageSteps / steps : 0, mended } }; // (`mended` since the start)
};

// one step and everything back, for looking into the kernels: the state of the step, W, U (and J with η)
const probe = async () => {
    const encoder = device.createCommandEncoder();
    step(encoder, 2 * Math.floor((config.conduction?.stages ?? 0) / 2));
    device.queue.submit([encoder.finish()]);
    const t = await read(buffers[6], 8), w = await read(buffers[3], 12 * config.size), u = await read(buffers[1], 8 * config.size);
    return { header: { ok: true }, arrays: [t, w, u, ...(buffers[10] ? [await read(buffers[10], 4 * config.size)] : [])] }; // (and J, η with resistivity)
};

// the state in the cells of a list alone, eight numbers for each, with resistivity four more, its electric field ηJ on the three
// edges at the low corner of the cell and η, as the last step had them, and in a plane ∫ηJ_z dt on the edge along z since the start:
// to follow a run closely without the cost of the whole. No cell is without matter: where one comes back so, or not a number, the
// state is broken, and the run fails with the page still serving
let sampler = null;
const sample = async ({ arrays: [cells] }) => {
    const sources = [[buffers[1], 8], ...(buffers[10] ? [[buffers[10], planar(config.active) ? 5 : 4]] : [])], per = sources.reduce((sum, [, count]) => sum + count, 0);
    if (!sampler) {
        let from = 0;
        const copies = sources.map(([, count], q) => { const line = `for (var v = 0u; v < ${count}u; v++) { O[${per}u * q + ${from}u + v] = S${q}[v * ${config.size}u + u32(L[q])]; }`; from += count; return line; });
        const code = `@group(0) @binding(0) var<storage, read> L: array<f32>; @group(0) @binding(1) var<storage, read_write> O: array<f32>; ${sources.map((_, q) => `@group(0) @binding(${2 + q}) var<storage, read> S${q}: array<f32>;`).join(' ')}
@compute @workgroup_size(64) fn main(@builtin(global_invocation_id) id: vec3<u32>) { let q = id.x; if (q >= arrayLength(&L)) { return; } ${copies.join(' ')} }`;
        sampler = device.createComputePipeline({ layout: 'auto', compute: { module: device.createShaderModule({ code }), entryPoint: 'main' } });
    }
    const make = count => device.createBuffer({ size: 4 * count, usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST | GPUBufferUsage.COPY_SRC }), list = make(cells.length), out = make(per * cells.length);
    device.queue.writeBuffer(list, 0, cells); // (cell numbers as floats: exact up to 2²⁴ cells)
    const encoder = device.createCommandEncoder(), pass = encoder.beginComputePass();
    pass.setPipeline(sampler);
    pass.setBindGroup(0, device.createBindGroup({ layout: sampler.getBindGroupLayout(0), entries: [list, out, ...sources.map(([buffer]) => buffer)].map((buffer, binding) => ({ binding, resource: { buffer } })) }));
    pass.dispatchWorkgroups(Math.ceil(cells.length / 64));
    pass.end();
    device.queue.submit([encoder.finish()]);
    const values = await read(out, per * cells.length);
    list.destroy(); out.destroy();
    const good = cells.every((_, q) => values[per * q] > 0) && values.every(Number.isFinite);
    return good && !trouble ? { header: { ok: true }, arrays: [values] } : { header: { ok: false, failed: trouble || 'cells without matter or numbers among the samples' } };
};

const state = async () => {
    const all = await read(buffers[1], 8 * config.size), size = config.size;
    if (trouble && !all.some(v => v !== 0)) throw new Error(trouble); // (else the state is there to be looked into, and `run` tells of the trouble)
    return { header: { ok: true }, arrays: Array.from({ length: 8 }, (_, q) => all.slice(q * size, (q + 1) * size)) };
};

// what the cells are heated with, in the units of the rates, as it was last made, and of a shell whether the lines through them are closed (0),
// open (1) or without a foot (2)
const heating = async () => { const all = await read(buffers[13], 2 * config.size); return { header: { ok: true }, arrays: [all.slice(0, config.size), all.slice(config.size)] }; };

// a state changed outside in place of the one here, ghosts and all, at the same time
const load = async ({ arrays }) => { arrays.forEach((a, q) => device.queue.writeBuffer(buffers[1], 4 * q * config.size, a)); return { header: { ok: !trouble, failed: trouble || undefined } }; };

if (typeof window !== 'undefined') {
    const handlers = { init, run, state, load, sample, probe, heating };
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
