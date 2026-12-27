// The flux rope of Titov & Démoulin (1999) (stage 5g): a ring of current I with major radius R and minor radius a, whose axis of
// symmetry, along x, lies the depth d under the photosphere z = 0, so that a part of the ring arches through the corona; two
// charges ±q on that axis at x = ±L, whose field holds the ring in; and a line current I₀ along it, whose field runs along the
// ring. The ring's outward force on itself against the pull of the charges sets its current, I = 4πR B_ep / (ln(8R/a) − 5/4) for
// a current spread evenly over the ring, B_ep = 2qL / (R² + L²)^{3/2} being the field of the charges at the ring; so it is an
// equilibrium for a thin ring and nearly one for a thick one. The field inside the ring is theirs: the ring's own continued from
// its surface inward so that the current fills it evenly, and a field along the ring that balances the pinch.
//
// Such a rope ends in a step of its current, and the field along it falls to nothing there as the root of the way to the edge, by a
// current sheet that no grid resolves. With `smooth` = p, a whole number, its current falls off as J ∝ u^p, u = 1 − r²/a², instead: a
// stack of their ropes of all radii a′ ≤ a that share the current as dw = p (p + 1)(1 − v) v^(p−1) dv, v = 1 − a′²/a². The pinch is
// balanced by B_t² = J₀²a²/2(p+1) Σ_q u^(p+q+1) / (p + q + 1), q = 0…p, and in the balance of the ring the −5/4 becomes −3/2 + l/2 with
// the internal inductance l = Σ_q 1/(q + 1) − 1/(p + q + 2)
//
// All as a vector potential, whose curl over the faces of a grid has no divergence: along the ring A_θ of the current and of the
// charges, and A_x, which gives the field along the ring. Lengths in any unit, the field in units of B_ep (`scale` multiplies it)

// the complete elliptic integrals K and E of the parameter m = k², by the arithmetic–geometric mean
export const elliptic = m => {
    let a = 1, b = Math.sqrt(1 - m), sum = 0.5 * m, power = 1;
    while (Math.abs(a - b) > 1e-15 * a) { const c = 0.5 * (a - b), next = 0.5 * (a + b); b = Math.sqrt(a * b); a = next; sum += power * c * c; power *= 2; }
    const K = Math.PI / (2 * a);
    return [K, K * (1 - sum)];
};

// the points and weights of Gauss and Legendre on [0, 1]
const gauss = n => Array.from({ length: n }, (_, i) => {
    let x = Math.cos(Math.PI * (i + 0.75) / (n + 0.5)), slope = 0;
    for (let turn = 0; turn < 50; turn++) { let p = 1, before = 0; for (let q = 1; q <= n; q++) [p, before] = [((2 * q - 1) * x * p - (q - 1) * before) / q, p]; slope = n * (x * p - before) / (x * x - 1); const move = p / slope; x -= move; if (Math.abs(move) < 1e-15) break; }
    return [(1 - x) / 2, 1 / ((1 - x * x) * slope * slope)];
});
const nodes = gauss(16);

// { R, a, d, L, guide: B_et / B_ep at the ring, smooth: p } → { potential (x, y, z) → [Ax, Ay, Az], current I, line I₀, ... }
export const titovDemoulin = ({ R, a, d, L, guide = 0, scale = 1, smooth = 0 }) => {
    if (!(Number.isInteger(smooth) && smooth >= 0)) throw new Error(`the power by which the current of a rope falls off must be a whole number, not ${smooth}`);
    const powers = Array.from({ length: smooth + 1 }, (_, q) => q), inductance = powers.reduce((sum, q) => sum + 1 / (q + 1) - 1 / (smooth + q + 2), 0);
    const strap = scale, q = strap * (R * R + L * L) ** 1.5 / (2 * L);
    const current = 4 * Math.PI * R * strap / (Math.log(8 * R / a) - 1.5 + inductance / 2), line = 2 * Math.PI * R * guide * strap;
    // the ring's A_θ = (I / 2π) √(R/ρ) f(k), f(k) = ((2 − k²) K − 2E) / k, k² = 4ρR / (x² + (ρ + R)²)
    const shape = k => { const m = k * k; if (m < 1e-3) return Math.PI / 16 * k ** 3 * (1 + 0.75 * m); const [K, E] = elliptic(m); return ((2 - m) * K - 2 * E) / k; };
    const slope = k => { const m = k * k, [K, E] = elliptic(m); return ((2 - m) * E - 2 * (1 - m) * K) / (m * (1 - m)); };
    const ring = (rho, x) => {
        const k = 2 * Math.sqrt(rho * R / (x * x + (rho + R) ** 2)), u = 1 - (x * x + (rho - R) ** 2) / (a * a);
        const within = a2 => { const edge = 2 * Math.sqrt(rho * R / (a2 + 4 * rho * R)); return shape(edge) + slope(edge) * (k - edge); }; // of a rope of the radius √a2 around the place
        const thinner = u > 0 && smooth ? 1 - (smooth + 1) * u ** smooth + smooth * u ** (smooth + 1) : 0; // the share of the ropes that do not reach the place, none on the axis, where the field of a line without width is infinite
        const f = u <= 0 ? shape(k) : !smooth ? within(a * a) : (thinner > 1e-14 ? thinner * shape(k) : 0)
            + nodes.reduce((sum, [t, w]) => sum + w * u * smooth * (smooth + 1) * (1 - t * u) * (t * u) ** (smooth - 1) * within(a * a * (1 - t * u)), 0);
        return current / (2 * Math.PI) * Math.sqrt(R / rho) * f;
    };
    const charges = (rho, x) => q / rho * ((x + L) / Math.hypot(x + L, rho) - (x - L) / Math.hypot(x - L, rho));
    // −A_x = ∫ B_θ dρ: the field of the line, I₀ / 2πρ, and what the ring adds to it, √(B₁² + B₂² (1 − r²/a²)) − B₁ within r < a,
    // with B₁ = I₀ / 2πR and B₂ = I / √2 πa; of a rope with a smooth edge the same with its B_t² in place of B₂² (1 − r²/a²)
    const B1 = line / (2 * Math.PI * R), B2 = current / (Math.SQRT2 * Math.PI * a);
    const added = (rho, x) => {
        const w2 = a * a - x * x;
        if (w2 <= 0 || rho - R <= -Math.sqrt(w2)) return 0;
        const w = Math.sqrt(w2), s = Math.min(rho - R, w);
        if (smooth) return nodes.reduce((sum, [t, weight]) => { const y = -w + t * (s + w), u = (w2 - y * y) / (a * a); return sum + weight * (s + w) * (Math.sqrt(B1 * B1 + (smooth + 1) * B2 * B2 * powers.reduce((all, q) => all + u ** (smooth + q + 1) / (smooth + q + 1), 0)) - B1); }, 0);
        const W2 = a * a * (1 + (B1 / B2) ** 2) - x * x, W = Math.sqrt(W2);
        const primitive = t => 0.5 * (t * Math.sqrt(Math.max(W2 - t * t, 0)) + W2 * Math.asin(Math.max(-1, Math.min(1, t / W))));
        return B2 / a * (primitive(s) - primitive(-w)) - B1 * (s + w);
    };
    const from = (y, z) => Math.max(Math.hypot(y, z + d), 1e-12), vector = (Ax, A, rho, y, z) => [Ax, -A * (z + d) / rho, A * y / rho];
    const potential = (x, y, z) => { const rho = from(y, z); return vector(-(line / (2 * Math.PI) * Math.log(rho) + added(rho, x)), ring(rho, x) + charges(rho, x), rho, y, z); };
    // of the rope alone, to stand over the rest as a background
    const own = (x, y, z) => { const rho = from(y, z); return vector(-added(rho, x), ring(rho, x), rho, y, z); };
    // the field of the charges and of the line alone, which holds the rope: [Bx, By, Bz]
    const external = (x, y, z) => {
        const up = z + d, rho = Math.hypot(y, up), p = Math.hypot(x - L, rho) ** 3, m = Math.hypot(x + L, rho) ** 3, along = line / (2 * Math.PI * rho * rho);
        return [q * ((x - L) / p - (x + L) / m), q * y * (1 / p - 1 / m) - along * up, q * up * (1 / p - 1 / m) + along * y];
    };
    // the same in WGSL, the middle of the photosphere at (x0, y0, 0)
    const f = v => (Number.isInteger(v) ? v.toFixed(1) : String(v));
    const wgsl = (x0 = 0, y0 = 0) => `fn background(at: vec3<f32>) -> vec3<f32> {
    let p = at - vec3<f32>(${f(x0)}, ${f(y0)}, ${f(-d)}); let a = p - vec3<f32>(${f(L)}, 0.0, 0.0); let b = p + vec3<f32>(${f(L)}, 0.0, 0.0);
    let ra = inverseSqrt(dot(a, a)); let rb = inverseSqrt(dot(b, b));
    return ${f(q)} * (a * (ra * ra * ra) - b * (rb * rb * rb))${line ? ` + ${f(line / (2 * Math.PI))} / (p.y * p.y + p.z * p.z) * vec3<f32>(0.0, -p.z, p.y)` : ''};
}`;
    // the decay index of the charges' field up the middle, n(z) = −d ln B / d ln z, at the height z
    const decay = z => 3 * (d + z) * z / (L * L + (d + z) ** 2);
    return { R, a, d, L, guide, smooth, q, current, line, strap, potential, own, external, wgsl, decay, apex: R - d };
};
