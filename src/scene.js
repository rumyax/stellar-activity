// Pictures of a 3D box of the MHD core seen by a camera (stage 5g): the photosphere with its magnetogram, lines of the field
// drawn as lit tubes, each hiding what lies behind it, and the light of an optically thin plasma summed along each line of sight
// down to the photosphere. Lengths in the units of the core, z up

// eye and target: points; fov: the angle across the picture, degrees → { width, height, eye, ray(px, py) → a unit vector,
// project(x, y, z) → [px, py, distance along the axis of view] }
export const camera = ({ width, height, eye, target, fov = 40 }) => {
    const unit = v => { const s = Math.hypot(...v); return v.map(q => q / s); }, cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
    const ahead = unit(target.map((v, d) => v - eye[d])), right = unit(cross(ahead, [0, 0, 1])), up = cross(right, ahead), scale = width / 2 / Math.tan(fov * Math.PI / 360);
    return {
        width, height, eye, scale,
        ray: (px, py) => { const x = (px - width / 2) / scale, y = (height / 2 - py) / scale, s = 1 / Math.sqrt(1 + x * x + y * y); return [0, 1, 2].map(d => (ahead[d] + x * right[d] + y * up[d]) * s); },
        project: (x, y, z) => {
            const a = x - eye[0], b = y - eye[1], c = z - eye[2], far = a * ahead[0] + b * ahead[1] + c * ahead[2];
            return [width / 2 + scale * (a * right[0] + b * right[1] + c * right[2]) / far, height / 2 - scale * (a * up[0] + b * up[1] + c * up[2]) / far, far];
        },
        forward: ahead,
    };
};

// an RGB picture (float, 0–255) with the distance of what each pixel shows
export const canvas3d = (cam, color = [0, 0, 0]) => {
    const image = new Float32Array(3 * cam.width * cam.height), depth = new Float32Array(cam.width * cam.height).fill(Infinity);
    for (let p = 0; p < image.length; p++) image[p] = color[p % 3];
    return { cam, image, depth };
};

// the photosphere z = 0 within [x0, x1] × [y0, y1], painted by paint(x, y) → [r, g, b]
export const ground = ({ cam, image, depth }, [x0, x1], [y0, y1], paint) => {
    for (let py = 0; py < cam.height; py++) for (let px = 0; px < cam.width; px++) {
        const d = cam.ray(px + 0.5, py + 0.5);
        if (d[2] >= -1e-6) continue;
        const t = -cam.eye[2] / d[2], x = cam.eye[0] + t * d[0], y = cam.eye[1] + t * d[1], p = py * cam.width + px;
        if (x < x0 || x > x1 || y < y0 || y > y1) continue;
        const far = t * (d[0] * cam.forward[0] + d[1] * cam.forward[1] + d[2] * cam.forward[2]);
        if (far < depth[p]) { depth[p] = far; image.set(paint(x, y), 3 * p); }
    }
};

// lines { points: [x, y, z, …], color: [r, g, b] } as tubes `radius` wide (code units), at least a pixel: lit from above and from
// the eye, dimmer with the distance
export const tubes = ({ cam, image, depth }, lines, { radius = 0.02, light = [0.3, -0.4, 0.85], near = 0, far = Infinity } = {}) => {
    const s = Math.hypot(...light), l = light.map(v => v / s);
    for (const { points, color } of lines) for (let q = 3; q < points.length; q += 3) {
        const a = [points[q - 3], points[q - 2], points[q - 1]], b = [points[q], points[q + 1], points[q + 2]], way = Math.hypot(b[0] - a[0], b[1] - a[1], b[2] - a[2]) || 1, t = b.map((v, d) => (v - a[d]) / way);
        const [ax, ay, az] = cam.project(...a), [bx, by, bz] = cam.project(...b);
        if (!(az > 0 && bz > 0)) continue;
        const along = t[0] * l[0] + t[1] * l[1] + t[2] * l[2], lit = Math.sqrt(Math.max(0, 1 - along * along)), steps = Math.max(1, Math.ceil(Math.hypot(bx - ax, by - ay) / 0.6));
        for (let k = 0; k <= steps; k++) {
            const w = k / steps, x = ax + (bx - ax) * w, y = ay + (by - ay) * w, z = az + (bz - az) * w, r = Math.max(0.7, radius * cam.scale / z), dim = Math.min(1, Math.max(0.35, 1 - 0.65 * (z - near) / (far - near || 1)));
            for (let py = Math.floor(y - r); py <= y + r; py++) for (let px = Math.floor(x - r); px <= x + r; px++) {
                if (px < 0 || py < 0 || px >= cam.width || py >= cam.height) continue;
                const off = Math.hypot(px + 0.5 - x, py + 0.5 - y) / r, p = py * cam.width + px;
                if (off > 1 || z > depth[p]) continue;
                const round = Math.sqrt(1 - off * off), shine = (0.3 + 0.7 * lit * (0.4 + 0.6 * round)) * (Number.isFinite(far) ? dim : 1);
                depth[p] = z;
                for (let c = 0; c < 3; c++) image[3 * p + c] = color[c] * shine;
            }
        }
    }
};

// the light of an optically thin plasma through the box: `sources`, arrays of emission per volume at the middles of the cells,
// summed along the ray of every pixel from the box's near side to its far side or the photosphere, in steps of `step` of the
// local cell. grid: a follower of lines3d.js. Returns a Float64Array of the picture for each source
export const glow = (cam, sources, { tables, wide, s, low, high }, step = 1) => {
    const out = sources.map(() => new Float64Array(cam.width * cam.height)), [X, Y, Z] = tables, count = sources.length, sy = s[1], sz = s[2], size = X.table.length - 1;
    const at = ({ lo, per, table }, x) => { const q = Math.min(Math.max((x - lo) * per, 0), size - 1e-3), i = q | 0; return table[i] + (table[i + 1] - table[i]) * (q - i); };
    for (let py = 0; py < cam.height; py++) for (let px = 0; px < cam.width; px++) {
        const d = cam.ray(px + 0.5, py + 0.5), [dx, dy, dz] = d, [ex, ey, ez] = cam.eye, p = py * cam.width + px;
        let t = 0, end = Infinity;
        for (let q = 0; q < 3; q++) { const a = (low[q] - cam.eye[q]) / d[q], b = (high[q] - cam.eye[q]) / d[q]; t = Math.max(t, Math.min(a, b)); end = Math.min(end, Math.max(a, b)); }
        for (let dt = 0; t < end; t += dt) {
            let fx = at(X, ex + t * dx), fy = at(Y, ey + t * dy), fz = at(Z, ez + t * dz);
            dt = Math.min(step * Math.min(wide[0][Math.round(fx)], wide[1][Math.round(fy)], wide[2][Math.round(fz)]), end - t) || 1e-9;
            const half = t + dt / 2;
            fx = at(X, ex + half * dx); fy = at(Y, ey + half * dy); fz = at(Z, ez + half * dz);
            const i = fx | 0, j = fy | 0, k = fz | 0, wx = fx - i, wy = fy - j, wz = fz - k, c = i + sy * j + sz * k;
            const a00 = (1 - wx) * (1 - wy), a10 = wx * (1 - wy), a01 = (1 - wx) * wy, a11 = wx * wy, lower = (1 - wz) * dt, upper = wz * dt;
            for (let q = 0; q < count; q++) { const a = sources[q]; out[q][p] += lower * (a[c] * a00 + a[c + 1] * a10 + a[c + sy] * a01 + a[c + sy + 1] * a11) + upper * (a[c + sz] * a00 + a[c + sz + 1] * a10 + a[c + sz + sy] * a01 + a[c + sz + sy + 1] * a11); }
        }
    }
    return out;
};

// a picture drawn `by` times too large, averaged down to bytes
export const shrink = ({ cam, image }, by) => {
    const w = cam.width / by, h = cam.height / by, out = Buffer.alloc(3 * w * h);
    for (let y = 0; y < h; y++) for (let x = 0; x < w; x++) for (let c = 0; c < 3; c++) {
        let sum = 0;
        for (let b = 0; b < by; b++) for (let a = 0; a < by; a++) sum += image[3 * ((y * by + b) * cam.width + x * by + a) + c];
        out[3 * (y * w + x) + c] = Math.max(0, Math.min(255, sum / (by * by)));
    }
    return out;
};
