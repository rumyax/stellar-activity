// The magnetofrictional corona of friction.js on the GPU, through WebGPU in a page of headless Chrome driven by browser.js. The
// same scheme kernel for kernel in single precision: the photospheric edges (made from the stream function and the twist in
// double by friction.js, interpolated across the day), B = ∇×A, J = ∇×B, then each component of A stepped by its electric field.
// Tasks from Node: init (the grid, the parameters, the geometry and A), day (a day's driving and its steps; B back if asked),
// state (A back), close

const shader = `
struct Params {
    nr: i32, ns: i32, np: i32, L: i32,
    F: i32, oRF: i32, oRC: i32, oH: i32,
    oDR: i32, oFlow: i32, oSF: i32, oSinF: i32,
    oSC: i32, oSinC: i32, oDT: i32, pad: i32,
    dr: f32, ds: f32, dp: f32, D0: f32,
    eta: f32, eps2: f32, dt: f32, f: f32,
    rcTop: f32, pad1: f32, pad2: f32, pad3: f32,
    oOC: i32, oOF: i32, oKF: i32, oKC: i32,
}
@group(0) @binding(0) var<uniform> P: Params;
@group(0) @binding(1) var<storage, read> G: array<f32>;
@group(0) @binding(2) var<storage, read_write> Ar: array<f32>;
@group(0) @binding(3) var<storage, read_write> At: array<f32>;
@group(0) @binding(4) var<storage, read_write> Ap: array<f32>;
@group(0) @binding(5) var<storage, read_write> Br: array<f32>;
@group(0) @binding(6) var<storage, read_write> Bt: array<f32>;
@group(0) @binding(7) var<storage, read_write> Bp: array<f32>;
@group(0) @binding(8) var<storage, read_write> Jr: array<f32>;
@group(0) @binding(9) var<storage, read_write> Jt: array<f32>;
@group(0) @binding(10) var<storage, read_write> Jp: array<f32>;
@group(0) @binding(11) var<storage, read> D: array<f32>;
@group(0) @binding(12) var<storage, read_write> S: array<f32>;
@group(0) @binding(13) var<storage, read_write> W: array<f32>;

fn rF(i: i32) -> f32 { return G[P.oRF + i]; }
fn rC(i: i32) -> f32 { return G[P.oRC + i]; }
fn Hh(i: i32) -> f32 { return G[P.oH + i]; }
fn dR(i: i32) -> f32 { return G[P.oDR + i]; }
fn flow(i: i32) -> f32 { return G[P.oFlow + i]; }
fn sC(j: i32) -> f32 { return G[P.oSC + j]; }
fn sinF(j: i32) -> f32 { return G[P.oSinF + j]; }
fn sinC(j: i32) -> f32 { return G[P.oSinC + j]; }
fn dT(j: i32) -> f32 { return G[P.oDT + j]; }
fn outC(i: i32) -> f32 { return G[P.oOC + i]; }
fn outF(i: i32) -> f32 { return G[P.oOF + i]; }
fn shareF(j: i32) -> f32 { return G[P.oKF + j]; }
fn shareC(j: i32) -> f32 { return G[P.oKC + j]; }
fn west(k: i32) -> i32 { return (k + P.np - 1) % P.np; }
fn east(k: i32) -> i32 { return (k + 1) % P.np; }

// the photospheric edges, interpolated across the day between those of its start and end (D: A_θ at the start and the end, then
// A_φ at the start and the end). They come made from χ in double: the polar cells are so narrow in φ that B_r from χ in single
// precision, a second difference over them, would be off by 1% of the polar field and more on finer grids
@compute @workgroup_size(64)
fn boundary(@builtin(global_invocation_id) id: vec3<u32>) {
    let n = i32(id.x); let L = P.L; let F = P.F;
    if (n < L) { At[n] = D[n] + P.f * (D[L + n] - D[n]); }
    if (n < F) { Ap[n] = D[2 * L + n] + P.f * (D[2 * L + F + n] - D[2 * L + n]); }
}

@compute @workgroup_size(64)
fn curlAr(@builtin(global_invocation_id) id: vec3<u32>) {
    let n = i32(id.x); let L = P.L; let F = P.F; let np = P.np;
    if (n >= (P.nr + 1) * L) { return; }
    let i = n / L; let j = (n % L) / np; let k = n % np;
    let t0 = At[i * L + j * np + k]; let t1 = At[i * L + j * np + east(k)];
    let p0 = Ap[i * F + j * np + k]; let p1 = Ap[i * F + (j + 1) * np + k];
    Br[n] = ((t0 - t1) * dT(j) + (p1 * sinF(j + 1) - p0 * sinF(j)) * P.dp) / (rF(i) * P.ds * P.dp);
}

@compute @workgroup_size(64)
fn curlAt(@builtin(global_invocation_id) id: vec3<u32>) {
    let n = i32(id.x); let F = P.F; let np = P.np;
    if (n >= P.nr * F) { return; }
    let i = n / F; let j = (n % F) / np; let k = n % np;
    if (j == 0 || j == P.ns) { Bt[n] = 0.0; return; }
    let flux = (Ar[i * F + j * np + east(k)] - Ar[n]) * dR(i) - sinF(j) * P.dp * (rF(i + 1) * Ap[(i + 1) * F + j * np + k] - rF(i) * Ap[n]);
    Bt[n] = flux / (sinF(j) * P.dp * Hh(i));
}

@compute @workgroup_size(64)
fn curlAp(@builtin(global_invocation_id) id: vec3<u32>) {
    let n = i32(id.x); let L = P.L; let F = P.F; let np = P.np;
    if (n >= P.nr * L) { return; }
    let i = n / L; let j = (n % L) / np; let k = n % np;
    let flux = (rF(i + 1) * At[(i + 1) * L + j * np + k] - rF(i) * At[i * L + j * np + k]) * dT(j) - (Ar[i * F + (j + 1) * np + k] - Ar[i * F + j * np + k]) * dR(i);
    Bp[n] = flux / (dT(j) * Hh(i));
}

@compute @workgroup_size(64)
fn curlBr(@builtin(global_invocation_id) id: vec3<u32>) {
    let n = i32(id.x); let L = P.L; let F = P.F; let np = P.np; let ns = P.ns;
    if (n >= P.nr * F) { return; }
    let i = n / F; let j = (n % F) / np; let k = n % np; let r = rC(i);
    if (j == 0 || j == ns) {
        let row = select((ns - 1) * np, 0, j == 0);
        var sum = 0.0;
        for (var q = 0; q < np; q++) { sum += Bp[i * L + row + q]; }
        if (j == 0) { Jr[n] = sinC(0) * P.dp * sum / (6.2831853 * r * (1.0 - sC(0))); }
        else { Jr[n] = -sinC(ns - 1) * P.dp * sum / (6.2831853 * r * (1.0 + sC(ns - 1))); }
        return;
    }
    let dsinBp = (sinC(j) * Bp[i * L + j * np + k] - sinC(j - 1) * Bp[i * L + (j - 1) * np + k]) / P.ds;
    let dBt = (Bt[i * F + j * np + k] - Bt[i * F + j * np + west(k)]) / (sinF(j) * P.dp);
    Jr[n] = (dsinBp - dBt) / r;
}

@compute @workgroup_size(64)
fn curlBt(@builtin(global_invocation_id) id: vec3<u32>) {
    let n = i32(id.x); let L = P.L; let np = P.np;
    if (n >= (P.nr + 1) * L) { return; }
    let i = n / L; let j = (n % L) / np; let k = n % np; let a = clamp(i, 1, P.nr - 1);
    let dBr = (Br[a * L + j * np + k] - Br[a * L + j * np + west(k)]) / (sinC(j) * P.dp);
    let d = (rC(a) * Bp[a * L + j * np + k] - rC(a - 1) * Bp[(a - 1) * L + j * np + k]) / (rF(a) * P.dr);
    Jt[n] = (dBr - d) / rF(a);
}

@compute @workgroup_size(64)
fn curlBp(@builtin(global_invocation_id) id: vec3<u32>) {
    let n = i32(id.x); let L = P.L; let F = P.F; let np = P.np;
    if (n >= (P.nr + 1) * F) { return; }
    let i = n / F; let j = (n % F) / np; let k = n % np;
    if (j == 0 || j == P.ns) { Jp[n] = 0.0; return; }
    let a = clamp(i, 1, P.nr - 1);
    let dBr = sinF(j) * (Br[a * L + j * np + k] - Br[a * L + (j - 1) * np + k]) / P.ds;
    let d = (rC(a) * Bt[a * F + j * np + k] - rC(a - 1) * Bt[(a - 1) * F + j * np + k]) / (rF(a) * P.dr);
    Jp[n] = (d - dBr) / rF(a);
}

// the magnetic energy (B² dV, code units) of the cells, summed in each workgroup of 256 into S
var<workgroup> part: array<f32, 256>;
@compute @workgroup_size(256)
fn energy(@builtin(global_invocation_id) id: vec3<u32>, @builtin(local_invocation_index) li: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let n = i32(id.x); let L = P.L; let F = P.F; let np = P.np;
    var e = 0.0;
    if (n < P.nr * L) {
        let i = n / L; let j = (n % L) / np; let k = n % np;
        let a = Br[n]; let b = Br[n + L]; let t0 = Bt[i * F + j * np + k]; let t1 = Bt[i * F + (j + 1) * np + k];
        let p0 = Bp[n]; let p1 = Bp[i * L + j * np + east(k)];
        let volume = (rF(i + 1) * rF(i + 1) * rF(i + 1) - rF(i) * rF(i) * rF(i)) / 3.0 * P.ds * P.dp;
        e = 0.5 * (a * a + b * b + t0 * t0 + t1 * t1 + p0 * p0 + p1 * p1) * volume;
    }
    part[li] = e;
    workgroupBarrier();
    for (var stride = 128u; stride > 0u; stride = stride / 2u) {
        if (li < stride) { part[li] += part[li + stride]; }
        workgroupBarrier();
    }
    if (li == 0u) { S[wg.x] = part[0]; }
}

// B_θ² + B_φ² of the top layer of cells (code units), summed in each workgroup of 256 and added to W: the wind's take, sampled
@compute @workgroup_size(256)
fn wind(@builtin(global_invocation_id) id: vec3<u32>, @builtin(local_invocation_index) li: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let n = i32(id.x); let L = P.L; let F = P.F; let np = P.np; let i = P.nr - 1;
    var e = 0.0;
    if (n < L) {
        let j = n / np; let k = n % np;
        let t = 0.5 * (Bt[i * F + j * np + k] + Bt[i * F + (j + 1) * np + k]);
        let p = 0.5 * (Bp[i * L + j * np + k] + Bp[i * L + j * np + east(k)]);
        e = t * t + p * p;
    }
    part[li] = e;
    workgroupBarrier();
    for (var stride = 128u; stride > 0u; stride = stride / 2u) {
        if (li < stride) { part[li] += part[li + stride]; }
        workgroupBarrier();
    }
    if (li == 0u) { W[wg.x] += part[0]; }
}

fn drift(Dc: f32, b: f32, j: f32, br: f32, bt: f32, bp: f32, jr: f32, jt: f32, jp: f32) -> f32 {
    let b2 = br * br + bt * bt + bp * bp;
    return -Dc * (j * b2 - (jr * br + jt * bt + jp * bp) * b) / max(b2, P.eps2) - P.eta * j;
}

// ∂A/∂t on one edge of each kind (the photospheric edges are left to the boundary)
fn rateAr(n: i32) -> f32 {
    let L = P.L; let F = P.F; let np = P.np;
    let i = n / F; let j = (n % F) / np; let k = n % np;
    if (j == 0 || j == P.ns) { return -P.eta * Jr[n]; }
    let kw = west(k); let a = i * L; let b = (i + 1) * L; let up = (j - 1) * np; let dn = j * np;
    let br = (Br[a + up + kw] + Br[a + up + k] + Br[a + dn + kw] + Br[a + dn + k] + Br[b + up + kw] + Br[b + up + k] + Br[b + dn + kw] + Br[b + dn + k]) / 8.0;
    let bt = (Bt[i * F + j * np + kw] + Bt[n]) / 2.0;
    let bp = (Bp[a + up + k] + Bp[a + dn + k]) / 2.0;
    let jt = (Jt[a + up + k] + Jt[a + dn + k] + Jt[b + up + k] + Jt[b + dn + k]) / 4.0;
    let jp = (Jp[i * F + j * np + kw] + Jp[i * F + j * np + k] + Jp[(i + 1) * F + j * np + kw] + Jp[(i + 1) * F + j * np + k]) / 4.0;
    return drift(P.D0 * outC(i), br, Jr[n], br, bt, bp, Jr[n], jt, jp);
}

fn rateAt(n: i32) -> f32 {
    let L = P.L; let F = P.F; let np = P.np;
    let i = n / L; let j = (n % L) / np; let k = n % np;
    let lo = i - 1; let hi = min(i, P.nr - 1);
    var sc = 1.0;
    if (i == P.nr) { sc = rC(P.nr - 1) / P.rcTop; }
    let kw = west(k);
    let br = (Br[n - k + kw] + Br[n]) / 2.0;
    let bt = (Bt[lo * F + j * np + kw] + Bt[lo * F + j * np + k] + Bt[lo * F + (j + 1) * np + kw] + Bt[lo * F + (j + 1) * np + k]
        + sc * (Bt[hi * F + j * np + kw] + Bt[hi * F + j * np + k] + Bt[hi * F + (j + 1) * np + kw] + Bt[hi * F + (j + 1) * np + k])) / 8.0;
    let bp = (Bp[lo * L + j * np + k] + sc * Bp[hi * L + j * np + k]) / 2.0;
    let jr = (Jr[lo * F + j * np + k] + Jr[lo * F + (j + 1) * np + k] + Jr[hi * F + j * np + k] + Jr[hi * F + (j + 1) * np + k]) / 4.0;
    let jp = (Jp[i * F + j * np + kw] + Jp[i * F + j * np + k] + Jp[i * F + (j + 1) * np + kw] + Jp[i * F + (j + 1) * np + k]) / 4.0;
    return drift(P.D0 * outF(i), bt, Jt[n], br, bt, bp, jr, Jt[n], jp) - flow(i) * Bp[lo * L + j * np + k];
}

fn rateAp(n: i32) -> f32 {
    let L = P.L; let F = P.F; let np = P.np;
    let i = n / F; let j = (n % F) / np; let k = n % np;
    if (j == 0 || j == P.ns) { return 0.0; }
    let lo = i - 1; let hi = min(i, P.nr - 1);
    var sc = 1.0;
    if (i == P.nr) { sc = rC(P.nr - 1) / P.rcTop; }
    let ke = east(k); let up = (j - 1) * np; let dn = j * np;
    let br = (Br[i * L + up + k] + Br[i * L + dn + k]) / 2.0;
    let bt = (Bt[lo * F + j * np + k] + sc * Bt[hi * F + j * np + k]) / 2.0;
    let bp = (Bp[lo * L + up + k] + Bp[lo * L + up + ke] + Bp[lo * L + dn + k] + Bp[lo * L + dn + ke]
        + sc * (Bp[hi * L + up + k] + Bp[hi * L + up + ke] + Bp[hi * L + dn + k] + Bp[hi * L + dn + ke])) / 8.0;
    let jr = (Jr[lo * F + j * np + k] + Jr[lo * F + j * np + ke] + Jr[hi * F + j * np + k] + Jr[hi * F + j * np + ke]) / 4.0;
    let jt = (Jt[i * L + up + k] + Jt[i * L + up + ke] + Jt[i * L + dn + k] + Jt[i * L + dn + ke]) / 4.0;
    return drift(P.D0 * outF(i), bp, Jp[n], br, bt, bp, jr, jt, Jp[n]) + flow(i) * Bt[lo * F + j * np + k];
}

// the step of the edges on rings that keep all their modes; the others go through the polar filter below
@compute @workgroup_size(64)
fn stepAr(@builtin(global_invocation_id) id: vec3<u32>) {
    let n = i32(id.x);
    if (n >= P.nr * P.F) { return; }
    if (shareF((n % P.F) / P.np) < 1.0) { return; }
    Ar[n] += P.dt * rateAr(n);
}

@compute @workgroup_size(64)
fn stepAt(@builtin(global_invocation_id) id: vec3<u32>) {
    let n = i32(id.x);
    if (n < P.L || n >= (P.nr + 1) * P.L) { return; }
    if (shareC((n % P.L) / P.np) < 1.0) { return; }
    At[n] += P.dt * rateAt(n);
}

@compute @workgroup_size(64)
fn stepAp(@builtin(global_invocation_id) id: vec3<u32>) {
    let n = i32(id.x);
    if (n < P.F || n >= (P.nr + 1) * P.F) { return; }
    if (shareF((n % P.F) / P.np) < 1.0) { return; }
    Ap[n] += P.dt * rateAp(n);
}

// The polar filter: a workgroup per ring (np ≤ 512 values, 256 threads); its rates in workgroup memory in bit-reversed order, a
// complex FFT, each mode m slowed to min(1, q / sin²(π m / np)), the FFT back, and dt of the result added to A
var<workgroup> fre: array<f32, 512>;
var<workgroup> fim: array<f32, 512>;

fn reversed(k: i32) -> i32 { return i32(reverseBits(u32(k)) >> (32u - firstTrailingBit(u32(P.np)))); }

fn butterflies(li: i32, sign: f32) {
    let np = P.np;
    var size = 2;
    loop {
        if (size > np) { break; }
        let half = size / 2;
        for (var t = li; t < np / 2; t += 256) {
            let a = (t / half) * size + t % half; let b = a + half;
            let angle = sign * 6.283185307179586 * f32(t % half) / f32(size);
            let c = cos(angle); let s = sin(angle);
            let tr = fre[b] * c - fim[b] * s; let ti = fre[b] * s + fim[b] * c;
            fre[b] = fre[a] - tr; fim[b] = fim[a] - ti;
            fre[a] = fre[a] + tr; fim[a] = fim[a] + ti;
        }
        workgroupBarrier();
        size = size * 2;
    }
}

// the ring's rates already in fre (bit-reversed) and fim = 0: slow the modes by q, leave the filtered rates times np in fre
fn filterRing(li: i32, q: f32) {
    let np = P.np;
    workgroupBarrier();
    butterflies(li, -1.0);
    for (var m = li; m < np; m += 256) {
        if (m > 0) {
            let s = sin(3.141592653589793 * f32(min(m, np - m)) / f32(np));
            let f = min(1.0, q / (s * s));
            fre[m] = fre[m] * f; fim[m] = fim[m] * f;
        }
    }
    workgroupBarrier();
    for (var k = li; k < np; k += 256) {
        let r = reversed(k);
        if (k < r) { let a = fre[k]; fre[k] = fre[r]; fre[r] = a; let b = fim[k]; fim[k] = fim[r]; fim[r] = b; }
    }
    workgroupBarrier();
    butterflies(li, 1.0);
}

@compute @workgroup_size(256)
fn polarAr(@builtin(local_invocation_index) local: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let li = i32(local); let ring = i32(wg.x); let np = P.np;
    let i = ring / (P.ns + 1); let j = ring % (P.ns + 1); let q = shareF(j);
    if (q >= 1.0) { return; }
    let base = i * P.F + j * np;
    for (var k = li; k < np; k += 256) { fre[reversed(k)] = rateAr(base + k); fim[reversed(k)] = 0.0; }
    filterRing(li, q);
    for (var k = li; k < np; k += 256) { Ar[base + k] += P.dt * fre[k] / f32(np); }
}

@compute @workgroup_size(256)
fn polarAt(@builtin(local_invocation_index) local: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let li = i32(local); let ring = i32(wg.x); let np = P.np;
    let i = 1 + ring / P.ns; let j = ring % P.ns; let q = shareC(j);
    if (q >= 1.0) { return; }
    let base = i * P.L + j * np;
    for (var k = li; k < np; k += 256) { fre[reversed(k)] = rateAt(base + k); fim[reversed(k)] = 0.0; }
    filterRing(li, q);
    for (var k = li; k < np; k += 256) { At[base + k] += P.dt * fre[k] / f32(np); }
}

@compute @workgroup_size(256)
fn polarAp(@builtin(local_invocation_index) local: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let li = i32(local); let ring = i32(wg.x); let np = P.np;
    let i = 1 + ring / (P.ns + 1); let j = ring % (P.ns + 1); let q = shareF(j);
    if (q >= 1.0 || j == 0 || j == P.ns) { return; }
    let base = i * P.F + j * np;
    for (var k = li; k < np; k += 256) { fre[reversed(k)] = rateAp(base + k); fim[reversed(k)] = 0.0; }
    filterRing(li, q);
    for (var k = li; k < np; k += 256) { Ap[base + k] += P.dt * fre[k] / f32(np); }
}
`;

// which buffers each kernel touches (binding numbers), for its bind group
const kernels = {
    boundary: [3, 4, 11], curlAr: [1, 3, 4, 5], curlAt: [1, 2, 4, 6], curlAp: [1, 2, 3, 7],
    curlBr: [1, 6, 7, 8], curlBt: [1, 5, 7, 9], curlBp: [1, 5, 6, 10],
    stepAr: [1, 2, 5, 6, 7, 8, 9, 10], stepAt: [1, 3, 5, 6, 7, 8, 9, 10], stepAp: [1, 4, 5, 6, 7, 8, 9, 10], energy: [1, 5, 6, 7, 12],
    wind: [6, 7, 13], polarAr: [1, 2, 5, 6, 7, 8, 9, 10], polarAt: [1, 3, 5, 6, 7, 8, 9, 10], polarAp: [1, 4, 5, 6, 7, 8, 9, 10]
};
const sample = 8; // the wind's take is summed every this many steps

const decode = buffer => {
    const view = new DataView(buffer), length = view.getUint32(0, true), header = JSON.parse(new TextDecoder().decode(new Uint8Array(buffer, 4, length)));
    let offset = 4 + length;
    const arrays = header.arrays.map(n => {
        const copy = new Float32Array(n);
        copy.set(new Float32Array(buffer.slice(offset, offset + 4 * n)));
        offset += 4 * n;
        return copy;
    });
    return { header, arrays };
};
const encode = (header, arrays = []) => {
    const json = new TextEncoder().encode(JSON.stringify({ ...header, arrays: arrays.map(a => a.length) })), head = new Uint8Array(4);
    new DataView(head.buffer).setUint32(0, json.length, true);
    return new Blob([head, json, ...arrays]);
};
const send = (header, arrays) => fetch('/result', { method: 'POST', body: encode(header, arrays) });

let device, buffers, pipelines, groups, params, counts, sizes, sizeOf;

const init = async ({ header: { grid, constants, offsets }, arrays: [geometry, Ar, At, Ap] }) => {
    const adapter = await navigator.gpu?.requestAdapter({ powerPreference: 'high-performance' });
    if (!adapter) throw new Error('no WebGPU adapter');
    device = await adapter.requestDevice({ requiredLimits: { maxStorageBufferBindingSize: adapter.limits.maxStorageBufferBindingSize, maxBufferSize: adapter.limits.maxBufferSize, maxStorageBuffersPerShaderStage: Math.min(8, adapter.limits.maxStorageBuffersPerShaderStage) } });
    const { nr, ns, np } = grid, L = ns * np, F = (ns + 1) * np;
    sizeOf = { nr, L };
    sizes = { 1: geometry.length, 2: nr * F, 3: (nr + 1) * L, 4: (nr + 1) * F, 5: (nr + 1) * L, 6: nr * F, 7: nr * L, 8: nr * F, 9: (nr + 1) * L, 10: (nr + 1) * F, 11: 2 * L + 2 * F, 12: Math.ceil(nr * L / 256), 13: Math.ceil(L / 256) };
    const usage = GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST | GPUBufferUsage.COPY_SRC;
    buffers = Object.fromEntries(Object.entries(sizes).map(([binding, n]) => [binding, device.createBuffer({ size: 4 * n, usage })]));
    buffers[0] = device.createBuffer({ size: 128, usage: GPUBufferUsage.UNIFORM | GPUBufferUsage.COPY_DST });
    device.queue.writeBuffer(buffers[1], 0, geometry);
    device.queue.writeBuffer(buffers[2], 0, Ar);
    device.queue.writeBuffer(buffers[3], 0, At);
    device.queue.writeBuffer(buffers[4], 0, Ap);
    params = new DataView(new ArrayBuffer(128));
    [nr, ns, np, L, F, offsets.rFace, offsets.rCell, offsets.H, offsets.dR, offsets.flow, offsets.sFace, offsets.sinFace, offsets.sCell, offsets.sinCell, offsets.dTheta, 0]
        .forEach((v, n) => params.setInt32(4 * n, v, true));
    [constants.dr, constants.ds, constants.dp, constants.D0, constants.eta, constants.eps2, 0, 0, constants.rcTop].forEach((v, n) => params.setFloat32(64 + 4 * n, v, true));
    [offsets.outCell, offsets.outFace, offsets.shareFace, offsets.shareCell].forEach((v, n) => params.setInt32(112 + 4 * n, v, true));
    if (np > 512 || (np & (np - 1))) throw new Error(`the polar filter takes up to 512 columns, a power of two, not ${np}`);
    const module = device.createShaderModule({ code: shader });
    const info = await module.getCompilationInfo();
    const errors = info.messages.filter(m => m.type === 'error');
    if (errors.length) throw new Error(errors.map(m => `${m.lineNum}:${m.linePos} ${m.message}`).join('; '));
    pipelines = {};
    groups = {};
    for (const [name, used] of Object.entries(kernels)) {
        pipelines[name] = device.createComputePipeline({ layout: 'auto', compute: { module, entryPoint: name } });
        groups[name] = device.createBindGroup({ layout: pipelines[name].getBindGroupLayout(0), entries: [0, ...used].map(binding => ({ binding, resource: { buffer: buffers[binding] } })) });
    }
    counts = { boundary: F, curlAr: (nr + 1) * L, curlAt: nr * F, curlAp: nr * L, curlBr: nr * F, curlBt: (nr + 1) * L, curlBp: (nr + 1) * F, stepAr: nr * F, stepAt: (nr + 1) * L, stepAp: (nr + 1) * F, energy: nr * L, wind: L, polarAr: nr * (ns + 1), polarAt: nr * ns, polarAp: nr * (ns + 1) };
    return { header: { ok: true, adapter: [adapter.info?.vendor, adapter.info?.architecture].filter(Boolean).join(' / ') } };
};

const read = async bindings => {
    const encoder = device.createCommandEncoder(), staging = bindings.map(b => device.createBuffer({ size: 4 * sizes[b], usage: GPUBufferUsage.MAP_READ | GPUBufferUsage.COPY_DST }));
    bindings.forEach((b, n) => encoder.copyBufferToBuffer(buffers[b], 0, staging[n], 0, 4 * sizes[b]));
    device.queue.submit([encoder.finish()]);
    const out = [];
    for (const s of staging) {
        await s.mapAsync(GPUMapMode.READ);
        out.push(new Float32Array(s.getMappedRange().slice(0)));
        s.destroy();
    }
    return out;
};

const run = (names, size = 64) => {
    const encoder = device.createCommandEncoder(), pass = encoder.beginComputePass();
    for (const name of names) {
        pass.setPipeline(pipelines[name]);
        pass.setBindGroup(0, groups[name]);
        pass.dispatchWorkgroups(Math.ceil(counts[name] / (name === 'energy' || name === 'wind' ? 256 : size)));
    }
    pass.end();
    device.queue.submit([encoder.finish()]);
};

// a day: the driving (χ at its start and end, the twist edges at its start and end), then `steps` steps of dt days; back: 'B' for
// the whole field, 'measure' for the energy by workgroups, B_r on the source surface and the wind's take of the day (B_θ² + B_φ² of
// the top layer of cells by workgroups, summed over the samples, and their number), or nothing
const day = async ({ header: { steps, dt, read: back }, arrays }) => {
    let offset = 0;
    for (const a of arrays) { device.queue.writeBuffer(buffers[11], offset, a); offset += a.byteLength; }
    params.setFloat32(64 + 4 * 6, dt, true);
    device.queue.writeBuffer(buffers[13], 0, new Float32Array(sizes[13]));
    const order = ['boundary', 'curlAr', 'curlAt', 'curlAp', 'curlBr', 'curlBt', 'curlBp', 'stepAr', 'stepAt', 'stepAp', 'polarAr', 'polarAt', 'polarAp'];
    const sampled = [...order.slice(0, 4), 'wind', ...order.slice(4)];
    for (let s = 1; s <= steps; s++) {
        params.setFloat32(64 + 4 * 7, s / steps, true);
        device.queue.writeBuffer(buffers[0], 0, params.buffer);
        const encoder = device.createCommandEncoder(), pass = encoder.beginComputePass();
        for (const name of s % sample ? order : sampled) {
            pass.setPipeline(pipelines[name]);
            pass.setBindGroup(0, groups[name]);
            pass.dispatchWorkgroups(name.startsWith('polar') ? counts[name] : Math.ceil(counts[name] / (name === 'wind' ? 256 : 64)));
        }
        pass.end();
        device.queue.submit([encoder.finish()]);
    }
    if (!back) {
        await device.queue.onSubmittedWorkDone();
        return { header: { ok: true } };
    }
    run(['boundary', 'curlAr', 'curlAt', 'curlAp']); // B of the field as it is now
    if (back === 'B') return { header: { ok: true }, arrays: await read([5, 6, 7]) };
    run(['energy']);
    const [sums, taken] = await read([12, 13]), { nr, L } = sizeOf, top = await readRange(5, nr * L, L);
    return { header: { ok: true, samples: Math.floor(steps / sample) }, arrays: [sums, top, taken] };
};

// a slice of a buffer: count values from `from`
const readRange = async (binding, from, count) => {
    const staging = device.createBuffer({ size: 4 * count, usage: GPUBufferUsage.MAP_READ | GPUBufferUsage.COPY_DST }), encoder = device.createCommandEncoder();
    encoder.copyBufferToBuffer(buffers[binding], 4 * from, staging, 0, 4 * count);
    device.queue.submit([encoder.finish()]);
    await staging.mapAsync(GPUMapMode.READ);
    const out = new Float32Array(staging.getMappedRange().slice(0));
    staging.destroy();
    return out;
};

const handlers = { init, day, state: async () => ({ header: { ok: true }, arrays: await read([2, 3, 4]) }) };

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
