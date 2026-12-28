// The magnetofrictional corona of friction.js on the GPU, through WebGPU in a page of headless Chrome driven by browser.js. The
// same scheme in single precision: the photospheric edges (made from the stream function and the twist in double by friction.js,
// interpolated across the day), B = ∇×A, the rates of the edges from J = ∇×B, the polar filter, B along the edges, the
// hyperdiffusion from μ of the cells, the wind and the moves of the boundary, μ again with what is left after each pass, and each
// component of A stepped by its rate without the part along B.
// Tasks from Node: init (the grid, the parameters, the geometry and A), day (a day's driving and its steps; B back if asked),
// state (A back), close

const shader = `
struct Params {
    nr: i32, ns: i32, np: i32, L: i32,
    F: i32, oRF: i32, oRC: i32, oH: i32,
    oDR: i32, oFlow: i32, oSinF: i32, oSC: i32,
    oSinC: i32, oDT: i32, oOC: i32, oOF: i32,
    oKF: i32, oKC: i32, oWR: i32, oWH: i32,
    oWT: i32, oWP: i32, oBulk: i32, oPR: i32,
    oPT: i32, oPP: i32, pad0: i32, pad1: i32,
    dr: f32, ds: f32, dp: f32, D0: f32,
    dt: f32, f: f32, pace: f32, spreading: f32,
}
@group(0) @binding(0) var<uniform> P: Params;
@group(0) @binding(1) var<storage, read> G: array<f32>;
@group(0) @binding(2) var<storage, read_write> Ar: array<f32>;
@group(0) @binding(3) var<storage, read_write> At: array<f32>;
@group(0) @binding(4) var<storage, read_write> Ap: array<f32>;
@group(0) @binding(5) var<storage, read_write> Br: array<f32>;
@group(0) @binding(6) var<storage, read_write> Bt: array<f32>;
@group(0) @binding(7) var<storage, read_write> Bp: array<f32>;
@group(0) @binding(8) var<storage, read_write> Er: array<f32>;
@group(0) @binding(9) var<storage, read_write> Et: array<f32>;
@group(0) @binding(10) var<storage, read_write> Ep: array<f32>;
@group(0) @binding(11) var<storage, read> D: array<f32>;
@group(0) @binding(12) var<storage, read_write> S: array<f32>;
@group(0) @binding(13) var<storage, read_write> W: array<f32>;
@group(0) @binding(14) var<storage, read_write> Gr: array<f32>;
@group(0) @binding(15) var<storage, read_write> Gt: array<f32>;
@group(0) @binding(16) var<storage, read_write> Gp: array<f32>;
@group(0) @binding(17) var<storage, read_write> mu: array<f32>; // of every cell: μ, the norm Σ w m B², the leak of the hyperdiffusion, what a pass has left (twice, the passes taking turns)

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
fn weightR(i: i32) -> f32 { return G[P.oWR + i]; }
fn weightH(i: i32) -> f32 { return G[P.oWH + i]; }
fn weightT(j: i32) -> f32 { return G[P.oWT + j]; }
fn weightP(j: i32) -> f32 { return G[P.oWP + j]; }
fn bulk(i: i32, j: i32) -> f32 { return G[P.oBulk + i * P.ns + j]; }
fn passR(i: i32) -> f32 { return G[P.oPR + i]; }
fn passT(j: i32) -> f32 { return G[P.oPT + j]; }
fn passP(j: i32) -> f32 { return G[P.oPP + j]; }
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

// the currents' part of the rates, −D J: J_r, on the axis from the circulation of B_φ around the polar cap, J_θ and J_φ; none on the
// photosphere and on the source surface
@compute @workgroup_size(64)
fn rateAr(@builtin(global_invocation_id) id: vec3<u32>) {
    let n = i32(id.x); let L = P.L; let F = P.F; let np = P.np; let ns = P.ns;
    if (n >= P.nr * F) { return; }
    let i = n / F; let j = (n % F) / np; let k = n % np; let r = rC(i); let D = P.D0 * outC(i);
    if (j == 0 || j == ns) {
        let row = select((ns - 1) * np, 0, j == 0);
        var sum = 0.0;
        for (var q = 0; q < np; q++) { sum += Bp[i * L + row + q]; }
        if (j == 0) { Er[n] = -D * sinC(0) * P.dp * sum / (6.2831853 * r * (1.0 - sC(0))); }
        else { Er[n] = D * sinC(ns - 1) * P.dp * sum / (6.2831853 * r * (1.0 + sC(ns - 1))); }
        return;
    }
    let dsinBp = (sinC(j) * Bp[i * L + j * np + k] - sinC(j - 1) * Bp[i * L + (j - 1) * np + k]) / P.ds;
    let dBt = (Bt[i * F + j * np + k] - Bt[i * F + j * np + west(k)]) / (sinF(j) * P.dp);
    Er[n] = -D * (dsinBp - dBt) / r;
}

@compute @workgroup_size(64)
fn rateAt(@builtin(global_invocation_id) id: vec3<u32>) {
    let n = i32(id.x); let L = P.L; let np = P.np;
    if (n >= (P.nr + 1) * L) { return; }
    let a = n / L; let j = (n % L) / np; let k = n % np;
    if (a == 0 || a == P.nr) { Et[n] = 0.0; return; }
    let dBr = (Br[a * L + j * np + k] - Br[a * L + j * np + west(k)]) / (sinC(j) * P.dp);
    let d = (rC(a) * Bp[a * L + j * np + k] - rC(a - 1) * Bp[(a - 1) * L + j * np + k]) / (rF(a) * P.dr);
    Et[n] = -P.D0 * outF(a) * (dBr - d) / rF(a);
}

@compute @workgroup_size(64)
fn rateAp(@builtin(global_invocation_id) id: vec3<u32>) {
    let n = i32(id.x); let L = P.L; let F = P.F; let np = P.np;
    if (n >= (P.nr + 1) * F) { return; }
    let a = n / F; let j = (n % F) / np; let k = n % np;
    if (a == 0 || a == P.nr || j == 0 || j == P.ns) { Ep[n] = 0.0; return; }
    let dBr = sinF(j) * (Br[a * L + j * np + k] - Br[a * L + (j - 1) * np + k]) / P.ds;
    let d = (rC(a) * Bt[a * F + j * np + k] - rC(a - 1) * Bt[(a - 1) * F + j * np + k]) / (rF(a) * P.dr);
    Ep[n] = -P.D0 * outF(a) * (d - dBr) / rF(a);
}

// what drives them: the wind (upwind), alone on the source surface, and on the photosphere the moves of the boundary, pace being the
// share of the day's change in a unit of time
@compute @workgroup_size(64)
fn driveAt(@builtin(global_invocation_id) id: vec3<u32>) {
    let n = i32(id.x); let L = P.L;
    if (n >= (P.nr + 1) * L) { return; }
    if (n < L) { Et[n] = P.pace * (D[L + n] - D[n]); } else { Et[n] -= flow(n / L) * Bp[n - L]; }
}

@compute @workgroup_size(64)
fn driveAp(@builtin(global_invocation_id) id: vec3<u32>) {
    let n = i32(id.x); let L = P.L; let F = P.F;
    if (n >= (P.nr + 1) * F) { return; }
    if (n < F) { Ep[n] = P.pace * (D[2 * L + F + n] - D[2 * L + n]); } else { Ep[n] += flow(n / F) * Bt[n - F]; }
}

// B along the edges: the mean flux of the faces on either end of the edge in the cells around it, over their mean area. An edge on the
// axis is one for its whole ring of cells, kept np times
@compute @workgroup_size(64)
fn alongAr(@builtin(global_invocation_id) id: vec3<u32>) {
    let n = i32(id.x); let L = P.L; let F = P.F; let np = P.np;
    if (n >= P.nr * F) { return; }
    let i = n / F; let j = (n % F) / np; let k = n % np;
    let kw = west(k); let a = i * L; let b = a + L; let up = (j - 1) * np; let dn = j * np; let q0 = rF(i) * rF(i); let q1 = rF(i + 1) * rF(i + 1);
    if (j == 0 || j == P.ns) {
        let row = select((P.ns - 1) * np, 0, j == 0);
        var sum = 0.0;
        for (var q = 0; q < np; q++) { sum += q0 * Br[a + row + q] + q1 * Br[b + row + q]; }
        Gr[n] = sum / (f32(np) * (q0 + q1));
        return;
    }
    Gr[n] = (q0 * (Br[a + up + kw] + Br[a + up + k] + Br[a + dn + kw] + Br[a + dn + k]) + q1 * (Br[b + up + kw] + Br[b + up + k] + Br[b + dn + kw] + Br[b + dn + k])) / (4.0 * (q0 + q1));
}

@compute @workgroup_size(64)
fn alongAt(@builtin(global_invocation_id) id: vec3<u32>) {
    let n = i32(id.x); let L = P.L; let F = P.F; let np = P.np;
    if (n >= (P.nr + 1) * L) { return; }
    let i = n / L; let j = (n % L) / np; let k = n % np; let kw = west(k); let lo = max(i - 1, 0); let hi = min(i, P.nr - 1); let a = lo * F + j * np; let b = hi * F + j * np;
    let s0 = sinF(j); let s1 = sinF(j + 1);
    Gt[n] = (Hh(lo) * (s0 * (Bt[a + kw] + Bt[a + k]) + s1 * (Bt[a + np + kw] + Bt[a + np + k])) + Hh(hi) * (s0 * (Bt[b + kw] + Bt[b + k]) + s1 * (Bt[b + np + kw] + Bt[b + np + k]))) / (2.0 * (Hh(lo) + Hh(hi)) * (s0 + s1));
}

@compute @workgroup_size(64)
fn alongAp(@builtin(global_invocation_id) id: vec3<u32>) {
    let n = i32(id.x); let L = P.L; let F = P.F; let np = P.np;
    if (n >= (P.nr + 1) * F) { return; }
    let i = n / F; let j = (n % F) / np; let k = n % np;
    if (j == 0 || j == P.ns) { Gp[n] = 0.0; return; }
    let ke = east(k); let lo = max(i - 1, 0); let hi = min(i, P.nr - 1); let a = lo * L + (j - 1) * np; let b = hi * L + (j - 1) * np; let d0 = dT(j - 1); let d1 = dT(j);
    Gp[n] = (Hh(lo) * (d0 * (Bp[a + k] + Bp[a + ke]) + d1 * (Bp[a + np + k] + Bp[a + np + ke])) + Hh(hi) * (d0 * (Bp[b + k] + Bp[b + ke]) + d1 * (Bp[b + np + k] + Bp[b + np + ke]))) / (2.0 * (Hh(lo) + Hh(hi)) * (d0 + d1));
}

// μ of a cell, Σ w X B / Σ w m B² over its edges, and the sum below the line; those on the photosphere and on the source surface count in
// the first alone
@compute @workgroup_size(64)
fn cells(@builtin(global_invocation_id) id: vec3<u32>) {
    let n = i32(id.x); let L = P.L; let F = P.F; let np = P.np;
    if (n >= P.nr * L) { return; }
    let i = n / L; let j = (n % L) / np; let k = n % np; let ke = east(k);
    var up = 0.0; var down = 0.0;
    for (var q = j; q <= j + 1; q++) {
        let a = i * F + q * np + k; let b = a - k + ke; let w = weightR(i);
        up += w * (Er[a] * Gr[a] + Er[b] * Gr[b]);
        down += w * outC(i) * (Gr[a] * Gr[a] + Gr[b] * Gr[b]);
    }
    for (var q = i; q <= i + 1; q++) {
        let a = q * L + j * np + k; let b = a - k + ke; let c = q * F + j * np + k; let d = c + np;
        let w = weightH(q); let wt = w * weightT(j); let w0 = w * weightP(j); let w1 = w * weightP(j + 1);
        up += wt * (Et[a] * Gt[a] + Et[b] * Gt[b]) + w0 * Ep[c] * Gp[c] + w1 * Ep[d] * Gp[d];
        if (q > 0 && q < P.nr) { down += outF(q) * (wt * (Gt[a] * Gt[a] + Gt[b] * Gt[b]) + w0 * Gp[c] * Gp[c] + w1 * Gp[d] * Gp[d]); }
    }
    if (down > 0.0) { mu[n] = up / down; } else { mu[n] = 0.0; }
    mu[P.nr * L + n] = down;
}

// the hyperdiffusion (friction.js, spread): what flows of μ = −D₀ α between neighboring cells, B² ∇α, over the norm; and the leak
// taken off μ before the last pass
fn b2(i: i32, n: i32) -> f32 { return mu[P.nr * P.L + n] / bulk(i, (n % P.L) / P.np); }

@compute @workgroup_size(64)
fn spread(@builtin(global_invocation_id) id: vec3<u32>) {
    let n = i32(id.x); let L = P.L; let np = P.np;
    if (n >= P.nr * L) { return; }
    let i = n / L; let j = (n % L) / np; let k = n % np; let e = n - k + east(k); let w = n - k + west(k);
    let own = b2(i, n); let side = Hh(i) / rC(i); let here = mu[n]; let norm = mu[P.nr * L + n];
    var sum = side * passP(j) * ((own + b2(i, e)) * (mu[e] - here) + (own + b2(i, w)) * (mu[w] - here));
    if (i > 0) { sum += passR(i) * (own + b2(i - 1, n - L)) * (mu[n - L] - here); }
    if (i + 1 < P.nr) { sum += passR(i + 1) * (own + b2(i + 1, n + L)) * (mu[n + L] - here); }
    if (j > 0) { sum += side * passT(j) * (own + b2(i, n - np)) * (mu[n - np] - here); }
    if (j + 1 < P.ns) { sum += side * passT(j + 1) * (own + b2(i, n + np)) * (mu[n + np] - here); }
    if (norm > 0.0) { mu[2 * P.nr * L + n] = -P.spreading / (2.0 * P.D0) * sum / norm; } else { mu[2 * P.nr * L + n] = 0.0; }
}

@compute @workgroup_size(64)
fn join(@builtin(global_invocation_id) id: vec3<u32>) { let n = i32(id.x); if (n < P.nr * P.L) { mu[n] -= mu[2 * P.nr * P.L + n]; } }

// one more pass (friction.js, settle): what the last one left in the cells, from the place at in mu, less Σ w m B² ⟨it⟩ over the norm, to
// the place to and added to μ
fn ringMean(at: i32) -> f32 { var sum = 0.0; for (var q = 0; q < P.np; q++) { sum += mu[at + q]; } return sum / f32(P.np); }
fn settle(n: i32, at: i32, to: i32) {
    let L = P.L; let F = P.F; let np = P.np; let size = P.nr * L;
    if (n >= size) { return; }
    let i = n / L; let j = (n % L) / np; let k = n % np; let ke = east(k); let kw = west(k); let row = j * np; let layer = i * L; let top = min(i + 1, P.nr - 1) * L;
    let c0 = at + layer + row; let c = mu[c0 + k]; let cw = mu[c0 + kw]; let ce = mu[c0 + ke];
    var upK = 0.0; var downK = 0.0; // those of the rows beside at k
    let g0 = Gr[i * F + row + k]; let g1 = Gr[i * F + row + ke]; let g2 = Gr[i * F + row + np + k]; let g3 = Gr[i * F + row + np + ke];
    var radial = 0.0;
    if (j == 0) { let m = ringMean(at + layer); radial += (g0 * g0 + g1 * g1) * m; } else {
        let b = c0 - np; upK = mu[b + k]; radial += 0.25 * (g0 * g0 * (mu[b + kw] + upK + cw + c) + g1 * g1 * (upK + mu[b + ke] + c + ce)); }
    if (j == P.ns - 1) { let m = ringMean(at + layer + row); radial += (g2 * g2 + g3 * g3) * m; } else {
        let b = c0 + np; downK = mu[b + k]; radial += 0.25 * (g2 * g2 * (cw + c + mu[b + kw] + downK) + g3 * g3 * (c + ce + downK + mu[b + ke])); }
    var sum = weightR(i) * outC(i) * radial;
    for (var q = max(i, 1); q <= min(i + 1, P.nr - 1); q++) {
        let other = select(at + top + row, at + layer - L + row, q == i); let o = mu[other + k];
        let t0 = Gt[q * L + row + k]; let t1 = Gt[q * L + row + ke]; let p0 = Gp[q * F + row + k]; let p1 = Gp[q * F + row + np + k];
        var part = weightT(j) * (t0 * t0 * (cw + c + mu[other + kw] + o) + t1 * t1 * (c + ce + o + mu[other + ke]));
        if (j > 0) { part += weightP(j) * p0 * p0 * (upK + c + mu[other - np + k] + o); }
        if (j + 1 < P.ns) { part += weightP(j + 1) * p1 * p1 * (c + downK + o + mu[other + np + k]); }
        sum += 0.25 * weightH(q) * outF(q) * part;
    }
    let norm = mu[size + n]; var left = 0.0;
    if (norm > 0.0) { left = c - sum / norm; }
    mu[to + n] = left;
    mu[n] += left;
}
@compute @workgroup_size(64)
fn first(@builtin(global_invocation_id) id: vec3<u32>) { let n = i32(id.x); if (n < P.nr * P.L) { mu[3 * P.nr * P.L + n] = mu[n]; } }
@compute @workgroup_size(64)
fn there(@builtin(global_invocation_id) id: vec3<u32>) { settle(i32(id.x), 3 * P.nr * P.L, 4 * P.nr * P.L); }
@compute @workgroup_size(64)
fn back(@builtin(global_invocation_id) id: vec3<u32>) { settle(i32(id.x), 4 * P.nr * P.L, 3 * P.nr * P.L); }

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

// the part of the rates along B taken out of the edges, by the μ of the cells around them
@compute @workgroup_size(64)
fn shiftAr(@builtin(global_invocation_id) id: vec3<u32>) {
    let n = i32(id.x); let np = P.np;
    if (n >= P.nr * P.F) { return; }
    let i = n / P.F; let j = (n % P.F) / np; let k = n % np;
    if (j == 0 || j == P.ns) {
        let row = i * P.L + select((P.ns - 1) * np, 0, j == 0);
        var sum = 0.0;
        for (var q = 0; q < np; q++) { sum += mu[row + q]; }
        Er[n] -= outC(i) * Gr[n] * sum / f32(np);
        return;
    }
    let kw = west(k); let a = i * P.L + (j - 1) * np; let b = a + np;
    Er[n] -= 0.25 * outC(i) * Gr[n] * (mu[a + kw] + mu[a + k] + mu[b + kw] + mu[b + k]);
}

@compute @workgroup_size(64)
fn shiftAt(@builtin(global_invocation_id) id: vec3<u32>) {
    let n = i32(id.x); let L = P.L; let np = P.np;
    if (n < L || n >= P.nr * L) { return; }
    let i = n / L; let q = n % L - n % np; let k = n % np; let kw = west(k); let a = (i - 1) * L + q; let b = i * L + q;
    Et[n] -= 0.25 * outF(i) * Gt[n] * (mu[a + kw] + mu[a + k] + mu[b + kw] + mu[b + k]);
}

@compute @workgroup_size(64)
fn shiftAp(@builtin(global_invocation_id) id: vec3<u32>) {
    let n = i32(id.x); let L = P.L; let F = P.F; let np = P.np;
    if (n < F || n >= P.nr * F) { return; }
    let i = n / F; let j = (n % F) / np; let k = n % np;
    if (j == 0 || j == P.ns) { return; }
    let a = (i - 1) * L + (j - 1) * np + k; let b = i * L + (j - 1) * np + k;
    Ep[n] -= 0.25 * outF(i) * Gp[n] * (mu[a] + mu[a + np] + mu[b] + mu[b + np]);
}

@compute @workgroup_size(64)
fn stepAr(@builtin(global_invocation_id) id: vec3<u32>) { let n = i32(id.x); if (n < P.nr * P.F) { Ar[n] += P.dt * Er[n]; } }
@compute @workgroup_size(64)
fn stepAt(@builtin(global_invocation_id) id: vec3<u32>) { let n = i32(id.x); if (n >= P.L && n < (P.nr + 1) * P.L) { At[n] += P.dt * Et[n]; } }
@compute @workgroup_size(64)
fn stepAp(@builtin(global_invocation_id) id: vec3<u32>) { let n = i32(id.x); if (n >= P.F && n < (P.nr + 1) * P.F) { Ap[n] += P.dt * Ep[n]; } }

// The polar filter: a workgroup per ring (np ≤ 512 values, 256 threads); its rates in workgroup memory in bit-reversed order, a
// complex FFT, each mode m slowed to min(1, q / sin²(π m / np)), the FFT back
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
    for (var k = li; k < np; k += 256) { fre[reversed(k)] = Er[base + k]; fim[reversed(k)] = 0.0; }
    filterRing(li, q);
    for (var k = li; k < np; k += 256) { Er[base + k] = fre[k] / f32(np); }
}

@compute @workgroup_size(256)
fn polarAt(@builtin(local_invocation_index) local: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let li = i32(local); let ring = i32(wg.x); let np = P.np;
    let i = 1 + ring / P.ns; let j = ring % P.ns; let q = shareC(j);
    if (q >= 1.0) { return; }
    let base = i * P.L + j * np;
    for (var k = li; k < np; k += 256) { fre[reversed(k)] = Et[base + k]; fim[reversed(k)] = 0.0; }
    filterRing(li, q);
    for (var k = li; k < np; k += 256) { Et[base + k] = fre[k] / f32(np); }
}

@compute @workgroup_size(256)
fn polarAp(@builtin(local_invocation_index) local: u32, @builtin(workgroup_id) wg: vec3<u32>) {
    let li = i32(local); let ring = i32(wg.x); let np = P.np;
    let i = 1 + ring / (P.ns + 1); let j = ring % (P.ns + 1); let q = shareF(j);
    if (q >= 1.0 || j == 0 || j == P.ns) { return; }
    let base = i * P.F + j * np;
    for (var k = li; k < np; k += 256) { fre[reversed(k)] = Ep[base + k]; fim[reversed(k)] = 0.0; }
    filterRing(li, q);
    for (var k = li; k < np; k += 256) { Ep[base + k] = fre[k] / f32(np); }
}
`;

// which buffers each kernel touches (binding numbers), for its bind group
const kernels = {
    boundary: [3, 4, 11], curlAr: [1, 3, 4, 5], curlAt: [1, 2, 4, 6], curlAp: [1, 2, 3, 7],
    rateAr: [1, 6, 7, 8], rateAt: [1, 5, 7, 9], rateAp: [1, 5, 6, 10], polarAr: [1, 8], polarAt: [1, 9], polarAp: [1, 10],
    driveAt: [1, 7, 9, 11], driveAp: [1, 6, 10, 11], spread: [1, 17], join: [17], first: [17], there: [1, 14, 15, 16, 17], back: [1, 14, 15, 16, 17],
    alongAr: [1, 5, 14], alongAt: [1, 6, 15], alongAp: [1, 7, 16], cells: [1, 8, 9, 10, 14, 15, 16, 17],
    shiftAr: [1, 8, 14, 17], shiftAt: [1, 9, 15, 17], shiftAp: [1, 10, 16, 17], stepAr: [2, 8], stepAt: [3, 9], stepAp: [4, 10], energy: [1, 5, 6, 7, 12], wind: [6, 7, 13]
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

let device, buffers, pipelines, groups, params, counts, sizes, sizeOf, passes, spreading, trouble = ''; // (trouble: what the device itself complained of, a lost device or an error nobody asked for)

const init = async ({ header: { grid, constants, offsets }, arrays: [geometry, Ar, At, Ap] }) => {
    const adapter = await navigator.gpu?.requestAdapter({ powerPreference: 'high-performance' });
    if (!adapter) throw new Error('no WebGPU adapter');
    device = await adapter.requestDevice({ requiredLimits: { maxStorageBufferBindingSize: adapter.limits.maxStorageBufferBindingSize, maxBufferSize: adapter.limits.maxBufferSize, maxStorageBuffersPerShaderStage: Math.min(8, adapter.limits.maxStorageBuffersPerShaderStage) } });
    device.lost.then(({ message }) => { trouble = `the device was lost: ${message}`; });
    device.addEventListener('uncapturederror', event => { trouble ||= event.error.message; });
    const { nr, ns, np } = grid, L = ns * np, F = (ns + 1) * np;
    sizeOf = { nr, L, F };
    ({ passes, spreading } = constants);
    sizes = { 1: geometry.length, 2: nr * F, 3: (nr + 1) * L, 4: (nr + 1) * F, 5: (nr + 1) * L, 6: nr * F, 7: nr * L, 8: nr * F, 9: (nr + 1) * L, 10: (nr + 1) * F, 11: 2 * L + 2 * F, 12: Math.ceil(nr * L / 256), 13: Math.ceil(L / 256), 14: nr * F, 15: (nr + 1) * L, 16: (nr + 1) * F, 17: 5 * nr * L };
    const usage = GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST | GPUBufferUsage.COPY_SRC;
    buffers = Object.fromEntries(Object.entries(sizes).map(([binding, n]) => [binding, device.createBuffer({ size: 4 * n, usage })]));
    buffers[0] = device.createBuffer({ size: 144, usage: GPUBufferUsage.UNIFORM | GPUBufferUsage.COPY_DST });
    device.queue.writeBuffer(buffers[1], 0, geometry);
    device.queue.writeBuffer(buffers[2], 0, Ar);
    device.queue.writeBuffer(buffers[3], 0, At);
    device.queue.writeBuffer(buffers[4], 0, Ap);
    params = new DataView(new ArrayBuffer(144));
    const o = offsets;
    [nr, ns, np, L, F, o.rFace, o.rCell, o.H, o.dR, o.flow, o.sinFace, o.sCell, o.sinCell, o.dTheta, o.outCell, o.outFace, o.shareFace, o.shareCell, o.weightR, o.weightH, o.weightT, o.weightP, o.bulk, o.passR, o.passT, o.passP]
        .forEach((v, n) => params.setInt32(4 * n, v, true));
    [constants.dr, constants.ds, constants.dp, constants.D0, 0, 0, 0, constants.spreading].forEach((v, n) => params.setFloat32(112 + 4 * n, v, true));
    if (np > 512 || (np & (np - 1))) throw new Error(`the polar filter takes up to 512 columns, a power of two, not ${np}`);
    device.pushErrorScope('validation'); // a kernel bound wrongly must fail here, not leave the steps silently undone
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
    const edges = { Ar: nr * F, At: (nr + 1) * L, Ap: (nr + 1) * F };
    counts = { boundary: F, curlAr: (nr + 1) * L, curlAt: nr * F, curlAp: nr * L, cells: nr * L, spread: nr * L, join: nr * L, first: nr * L, there: nr * L, back: nr * L, driveAt: (nr + 1) * L, driveAp: (nr + 1) * F, energy: nr * L, wind: L, polarAr: nr * (ns + 1), polarAt: nr * ns, polarAp: nr * (ns + 1) };
    for (const kind of ['rate', 'along', 'shift', 'step']) for (const [name, n] of Object.entries(edges)) counts[kind + name] = n;
    const most = Math.max(...Object.values(counts)), can = 64 * device.limits.maxComputeWorkgroupsPerDimension;
    if (most > can) throw new Error(`a grid of ${nr} × ${ns} × ${np} cells has ${most} edges of one kind; this device takes up to ${can} in one dispatch`);
    const invalid = await device.popErrorScope();
    if (invalid) throw new Error(`WebGPU validation: ${invalid.message}`);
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
    if (trouble) throw new Error(trouble);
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
// the whole field, 'measure' for the energy by workgroups, the wind's take of the day (B_θ² + B_φ² of the top layer of cells by
// workgroups, summed over the samples, and their number) and B_r, A_θ and A_φ on the source surface, or nothing
const day = async ({ header: { steps, dt, read: back }, arrays }) => {
    let offset = 0;
    for (const a of arrays) { device.queue.writeBuffer(buffers[11], offset, a); offset += a.byteLength; }
    params.setFloat32(112 + 4 * 4, dt, true);
    params.setFloat32(112 + 4 * 6, 1 / (steps * dt), true);
    device.queue.writeBuffer(buffers[13], 0, new Float32Array(sizes[13]));
    const each = kind => ['Ar', 'At', 'Ap'].map(name => kind + name), order = ['boundary', ...each('curl'), ...each('rate'), ...each('polar'), ...each('along'), ...(spreading ? ['cells', 'spread'] : []), 'driveAt', 'driveAp',
        'cells', 'first', ...Array.from({ length: passes - 1 }, (_, p) => p % 2 ? 'back' : 'there'), ...(spreading ? ['join'] : []), ...each('shift'), ...each('step')];
    const sampled = [...order.slice(0, 4), 'wind', ...order.slice(4)];
    for (let s = 1; s <= steps; s++) {
        params.setFloat32(112 + 4 * 5, s / steps, true);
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
        if (trouble) throw new Error(trouble);
        return { header: { ok: true } };
    }
    run(['boundary', 'curlAr', 'curlAt', 'curlAp']); // B of the field as it is now
    if (back === 'B') return { header: { ok: true }, arrays: await read([5, 6, 7]) };
    run(['energy']);
    const [sums, taken] = await read([12, 13]), { nr, L, F } = sizeOf, lid = [await readRange(5, nr * L, L), await readRange(3, nr * L, L), await readRange(4, nr * F, F)];
    return { header: { ok: true, samples: Math.floor(steps / sample) }, arrays: [sums, taken, ...lid] };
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
