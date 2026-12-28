import { alphaCells } from './friction-views.js';

// Flux ropes in the magnetofrictional corona (stage 3): found every so many days, measured, followed from day to day, and the days on
// which they let go; what stage 6 is to take over.
//
// A rope is found as Yeates (2014) finds it, by the forces on its axis: the tension of the field pulls inward and its pressure pushes
// outward, below the axis up and down, above it down and up. With T = B·∇B_r / B² and P = −½ ∂(B²)/∂r / B² (1/R) a cell under 2 R is
// on an axis if T > 0.4 and P < −0.4 a step of 0.029 r below it, T < −0.4 and P > 0.4 a step above, and |J·B| / B² > 0.7·10⁻⁸ 1/m.
// Neighboring cells make a group; groups on one field line, alike in height and in the sense of their twist, make a rope, if it fills as
// much as the least of Yeates & Mackay (2009), 9.6·10⁴ Mm³. The lines through its cells give its twist, T_w = (1/4π) ∫ J·B / B² dl in
// turns, and its flux, |B| V of each cell over the length of its line within the rope: that of all the lines that touch it, two to four
// times what passes a cut across the cells found. The thresholds are published ones, but for the
// step (0.033 r there) and the joining along lines (there by distance); how many ropes there are hangs on them by a factor of about two,
// whoever counts (the same run gave Yeates 0.49 eruptions a day and Lowder & Yeates 2017 0.24)
const force = 0.4, reach = 0.0286, turning = 0.7e-10, highest = 2, smallest = 9.6e4, level = 0.06; // 1/R, in ln r, 1/cm, R, Mm³, in ln r

export const ropeFinder = (c, { relaxation: { surface } }, R) => {
    const { nr, ns, np, dr, ds, dp, layer: L, rCell, rFace, sCell, sinCell, dTheta, source } = c, F = (ns + 1) * np, Mm = R / 1e8;
    const step = reach / dr, near = Math.floor(step), far = step - near, lowest = near + (far > 0 ? 1 : 0); // a step up or down in cells
    const top = Math.min(nr - 3, Math.floor(Math.log(highest) / dr)), layers = Math.min(nr, top + near + 4), all = layers * L;
    const T = new Float32Array(all), P = new Float32Array(all), label = new Int32Array(all), B = new Float32Array(3 * all), B0 = new Float32Array(3 * all);
    const volume = Float64Array.from({ length: layers }, (_, i) => (rFace[i + 1] ** 3 - rFace[i] ** 3) / 3 * ds * dp); // R³
    const place = n => [Math.floor(n / L), Math.floor(n % L / np), n % np];
    const point = (i, j, k, r = rCell[i]) => { const phi = (k + 0.5) * dp; return [r * sinCell[j] * Math.cos(phi), r * sinCell[j] * Math.sin(phi), r * sCell[j]]; };

    // the field at the centers of the cells of the low layers, B_r, B_θ, B_φ one after another
    const centered = ({ Br, Bt, Bp }, out) => {
        for (let i = 0; i < layers; i++) for (let j = 0; j < ns; j++) for (let k = 0; k < np; k++) {
            const n = i * L + j * np + k, f = i * F + j * np + k;
            out[3 * n] = (Br[n] + Br[n + L]) / 2; out[3 * n + 1] = (Bt[f] + Bt[f + np]) / 2; out[3 * n + 2] = (Bp[n] + Bp[k + 1 < np ? n + 1 : n + 1 - np]) / 2;
        }
    };
    const size = n => B[3 * n] ** 2 + B[3 * n + 1] ** 2 + B[3 * n + 2] ** 2;

    // the lines: midpoint steps of half the smallest cell in the unit field, trilinear between the faces
    const h0 = 0.5 * Math.min(dr, ds, dp), b = new Float64Array(5);
    const tri = (data, n1, n2, a, d, q) => {
        a = a < 0 ? 0 : a > n1 - 1 ? n1 - 1 : a; d = d < 0 ? 0 : d > n2 - 1 ? n2 - 1 : d; if (q < 0) q += np;
        let i = a | 0, j = d | 0, k = q | 0;
        if (i > n1 - 2) i = n1 - 2; if (j > n2 - 2) j = n2 - 2; if (k >= np) k = np - 1;
        const wa = a - i, wd = d - j, w = q - k, u = 1 - w, k1 = k + 1 === np ? 0 : k + 1, plane = n2 * np, p0 = i * plane + j * np, p1 = p0 + np, p2 = p0 + plane, p3 = p2 + np;
        return ((data[p0 + k] * u + data[p0 + k1] * w) * (1 - wd) + (data[p1 + k] * u + data[p1 + k1] * w) * wd) * (1 - wa) + ((data[p2 + k] * u + data[p2 + k1] * w) * (1 - wd) + (data[p3 + k] * u + data[p3 + k1] * w) * wd) * wa;
    };
    let mf = null, alpha = null;
    const at = (x, y, z) => { // the unit field into b[0..2], the cell into b[3], r into b[4]
        const cyl = Math.sqrt(x * x + y * y), r = Math.sqrt(cyl * cyl + z * z), ct = z / r, st = cyl / r, cp = cyl > 0 ? x / cyl : 1, sp = cyl > 0 ? y / cyl : 0;
        let phi = Math.atan2(y, x); if (phi < 0) phi += 2 * Math.PI;
        const a = Math.log(r) / dr, d = (1 - ct) / ds, q = phi / dp, br = tri(mf.Br, nr + 1, ns, a, d - 0.5, q - 0.5), bt = tri(mf.Bt, nr, ns + 1, a - 0.5, d, q - 0.5), bp = tri(mf.Bp, nr, ns, a - 0.5, d - 0.5, q), m = Math.sqrt(br * br + bt * bt + bp * bp) || 1;
        b[0] = (br * st * cp + bt * ct * cp - bp * sp) / m; b[1] = (br * st * sp + bt * ct * sp + bp * cp) / m; b[2] = (br * ct - bt * st) / m;
        b[3] = Math.min(Math.max(a | 0, 0), nr - 1) * L + Math.min(d | 0, ns - 1) * np + Math.min(q | 0, np - 1); b[4] = r;
    };
    // one way along ±B from a point, with visit(cell, length) at every step; ∫ α dl and the length go into `sum`, with the `foot` on the
    // photosphere (a unit vector) if it comes down there, which is what it answers
    const follow = (x, y, z, sign, sum, visit) => {
        for (let n = 0; n < 4000; n++) {
            at(x, y, z);
            const h = h0 * b[4], u = 0.5 * h * sign;
            at(x + u * b[0], y + u * b[1], z + u * b[2]);
            x += h * sign * b[0]; y += h * sign * b[1]; z += h * sign * b[2];
            const cell = b[3], r = Math.sqrt(x * x + y * y + z * z);
            sum.turns += alpha[cell] * h; sum.length += h;
            visit?.(cell, h);
            if (r >= source) return false;
            if (r <= 1) { // back along the step to the photosphere
                const fall = -sign * (b[0] * x + b[1] * y + b[2] * z) / r, u = sign * Math.min((1 - r) / Math.max(fall, 1e-3), h), foot = [x - u * b[0], y - u * b[1], z - u * b[2]], size = Math.hypot(...foot);
                sum.foot = foot.map(v => v / size);
                return true;
            }
        }
        return false;
    };

    // the height (R) of the axis that passes a cell: where the pressure force changes sign in its column, on a line between the cells
    const height = n => {
        const i = Math.floor(n / L), column = n % L;
        for (const lo of [i - 1, i, i - 2, i + 1]) {
            if (lo < 0 || lo > layers - 3) continue;
            const a = P[lo * L + column], b = P[(lo + 1) * L + column];
            if (a < 0 && b >= 0) return Math.exp((lo + 0.5 + a / (a - b)) * dr);
        }
        return rCell[i];
    };

    // the ropes of the field held by `field` (B on the faces), `calm` the potential field of the same photosphere (face arrays): for each
    // { latitude, longitude (degrees), height (Mm, the median of its axis), top (what a quarter of it passes), low, high, cells, sign (of
    // its twist), columns (cells of the angular grid), flux (Mx, of the lines through it that close), out (of those that leave), turns (the mean T_w
    // of the closed ones), most, length (Mm), feet ([the foot of positive polarity, flux] of each closed line), index and strap (below),
    // rise (km/s) }
    const find = (field, calm) => {
        mf = field; alpha = alphaCells(field, c);
        centered(field, B); centered(calm, B0);
        for (let i = 0; i < layers - 1; i++) {
            const r = rCell[i], slope = i ? f => (f(L) - f(-L)) / (2 * dr) : f => (4 * f(L) - 3 * f(0) - f(2 * L)) / (2 * dr); // in the lowest layer from above alone
            for (let j = 1; j < ns - 1; j++) for (let k = 0; k < np; k++) {
                const n = i * L + j * np + k, e = k + 1 < np ? n + 1 : n + 1 - np, w = k ? n - 1 : n - 1 + np, b2 = size(n) + 1e-12;
                T[n] = (B[3 * n] * slope(m => B[3 * (n + m)]) + B[3 * n + 1] * sinCell[j] * (B[3 * (n + np)] - B[3 * (n - np)]) / (2 * ds) + B[3 * n + 2] * (B[3 * e] - B[3 * w]) / (2 * dp * sinCell[j])) / (r * b2);
                P[n] = -slope(m => size(n + m)) / (2 * r * b2);
            }
        }
        // the cells on an axis, and their groups
        const limit = turning * R, aside = (a, n, way) => (1 - far) * a[n + way * near * L] + (far ? far * a[n + way * (near + 1) * L] : 0), groups = [];
        label.fill(0);
        for (let i = lowest; i <= top; i++) for (let n = i * L + np; n < (i + 1) * L - np; n++) if (Math.abs(alpha[n]) > limit && aside(T, n, -1) > force && aside(P, n, -1) < -force && aside(T, n, 1) < -force && aside(P, n, 1) > force) label[n] = -1;
        for (let s = lowest * L; s < (top + 1) * L; s++) {
            if (label[s] !== -1) continue;
            const cells = [], queue = [s];
            label[s] = groups.length + 1;
            while (queue.length) {
                const q = queue.pop(), [i, j, k] = place(q);
                cells.push(q);
                for (let di = -1; di <= 1; di++) for (let dj = -1; dj <= 1; dj++) for (let dk = -1; dk <= 1; dk++) {
                    if (i + di < 0 || j + dj < 0 || j + dj >= ns) continue;
                    const t = (i + di) * L + (j + dj) * np + (k + dk + np) % np;
                    if (label[t] === -1 && alpha[t] * alpha[q] > 0) { label[t] = groups.length + 1; queue.push(t); }
                }
            }
            groups.push(cells);
        }
        // the line through every one of them, and how much of it lies within each group; groups that share a line, twisted the same way and no
        // farther apart in height than a cell or two, are one rope
        const parent = groups.map((_, n) => n), root = n => { while (parent[n] !== n) n = parent[n] = parent[parent[n]]; return n; }, lines = new Map();
        groups.forEach((cells, g) => {
            for (const n of cells) {
                const within = new Map(), from = point(...place(n)), [along, against] = [1, -1].map(sign => {
                    const sum = { turns: 0, length: 0 };
                    sum.down = follow(...from, sign, sum, (m, h) => {
                        const other = m < all ? label[m] - 1 : -1;
                        if (other < 0 || alpha[m] * alpha[n] <= 0) return;
                        within.set(other, (within.get(other) ?? 0) + h);
                        if (other !== g && Math.abs(Math.floor(m / L) - Math.floor(n / L)) * dr < level) parent[root(other)] = root(g);
                    });
                    return sum;
                });
                lines.set(n, { within, closed: along.down && against.down, turns: (along.turns + against.turns) / (4 * Math.PI), length: along.length + against.length, foot: against.foot });
            }
        });
        const joined = new Map();
        groups.forEach((cells, g) => { const r = root(g); if (!joined.has(r)) joined.set(r, { cells: [], groups: [] }); joined.get(r).cells.push(...cells); joined.get(r).groups.push(g); });
        return [...joined.values()].filter(({ cells }) => cells.reduce((s, n) => s + volume[Math.floor(n / L)], 0) * Mm ** 3 >= smallest).sort((p, q) => q.cells.length - p.cells.length).map(({ cells, groups: own }) => {
            let flux = 0, out = 0, turns = 0, most = 0, length = 0, x = 0, y = 0, z = 0, rise = 0;
            const feet = [], columns = new Map();
            for (const n of cells) {
                const line = lines.get(n), r = rCell[Math.floor(n / L)], b2 = size(n), inside = Math.max(own.reduce((s, g) => s + (line.within.get(g) ?? 0), 0), h0 * r), tube = Math.sqrt(b2) * volume[Math.floor(n / L)] / inside * R * R;
                if (line.closed) {
                    flux += tube; turns += line.turns * tube; length += line.length * tube;
                    if (Math.abs(line.turns) > Math.abs(most)) most = line.turns;
                    feet.push([line.foot, tube]);
                } else out += tube;
                const p = point(...place(n), 1);
                x += p[0]; y += p[1]; z += p[2];
                rise += (T[n] + P[n] - (B[3 * n + 1] ** 2 + B[3 * n + 2] ** 2) / (r * (b2 + 1e-12))) * r * r; // the radial force of the field over B², the curvature of the coordinates with it
                if (!columns.has(n % L) || Math.abs(alpha[n]) > Math.abs(alpha[columns.get(n % L)])) columns.set(n % L, n); // of every column the cell with the strongest current: the axis
            }
            const axis = [...columns.values()], heights = axis.map(height).sort((p, q) => p - q), middle = heights[heights.length >> 1], at0 = Math.min(Math.max(Math.round(Math.log(middle) / dr - 0.5), 1), layers - 2), sign = Math.sign(alpha[cells[0]]);
            // how fast the field that holds the rope down falls off with height, n = −d ln B / d ln h (Kliem & Török 2006): the component of the
            // potential field across the axis, averaged along it at each height; `strap` is that mean over the mean horizontal field, positive
            // where it does hold it down, and where it is small the potential field changes sides along the rope and n means little
            const strap = i => { let across = 0, whole = 0; for (const n of axis) { const m = 3 * (i * L + n % L), u = Math.hypot(B[3 * n + 1], B[3 * n + 2]) || 1; across += (B0[m + 1] * B[3 * n + 2] - B0[m + 2] * B[3 * n + 1]) / u; whole += Math.hypot(B0[m + 1], B0[m + 2]); } return [across / axis.length, whole / axis.length]; };
            const [across, whole] = strap(at0), ratio = strap(at0 + 1)[0] / strap(at0 - 1)[0];
            return {
                latitude: Math.atan2(z, Math.hypot(x, y)) * 180 / Math.PI, longitude: (Math.atan2(y, x) * 180 / Math.PI + 360) % 360, height: (middle - 1) * Mm, top: (heights[Math.floor(0.75 * heights.length)] - 1) * Mm, low: (heights[0] - 1) * Mm, high: (heights.at(-1) - 1) * Mm,
                cells: cells.length, sign, flux, out, turns: flux ? turns / flux : 0, most, length: flux ? length / flux * Mm : 0,
                index: ratio > 0 ? -Math.log(ratio) / Math.log((rCell[at0 + 1] - 1) / (rCell[at0 - 1] - 1)) : NaN, strap: sign * across / (whole || 1), rise: rise / cells.length * surface / R / 1e5, columns: [...columns.keys()], feet
            };
        });
    };

    // the share of the flux of these feet whose lines leave through the top of the field last searched
    const opened = feet => {
        let whole = 0, open = 0;
        for (const [[x, y, z], flux] of feet) {
            at(1.0005 * x, 1.0005 * y, 1.0005 * z);
            whole += flux;
            if (!follow(1.0005 * x, 1.0005 * y, 1.0005 * z, b[0] * x + b[1] * y + b[2] * z > 0 ? 1 : -1, { turns: 0, length: 0 })) open += flux;
        }
        return whole ? open / whole : 0;
    };
    return { find, opened };
};

// The ropes from one search to the next, by where their axes lie, for the ropes of one region share their feet: the same rope if a
// third of the columns of the smaller lie within a cell of the other's, moved by the rotation, and if its axis is no more than 100 Mm a
// day over the highest point of the other's and has sunk by no more than 50; of several the nearest in height is, and of those alike in
// height the largest. The rest are parts of it and share its past. A rope that is not found is waited for, and given up when it has not
// been seen for three days. follow(day, ropes, opened) names the ropes (`id`, `part`, the one it is a part of, and `age` in days) and
// returns { gone, opened }: those that have let go, each with the number of its `call`, and by name the share of the flux of the ropes
// known that is open now.
//
// A rope has let go if it went up and did not stay: its axis was under 1.25 R within the last ten days and it was ever twisted by half
// a turn or more, it stood 25 Mm or more over its least height of these days when it was last seen, and either it is over 1.4 R, or it
// was over 1.3 R and is not to be found any more (it `rises`), or half of the flux that passed it came to leave through the top and it
// is not to be found any more (it `opens`); unless it has only just gone up and a rope of its sign and half its flux still lies under
// 1.25 R where it began, for then two ropes may have been taken for one. That its lines open is not enough: in a trial of 411 days they
// did so in 54 ropes, and 40 of these lay where they were, joined to an open neighbor. The rules were judged by the records of a trial
// of 548 days on 24 × 64 × 128 cells, rope by rope: of the 32 calls they make there 24 had been found right before and 8 are ropes that
// an earlier form of the rules had missed. Ropes go from under 1.25 R out of sight within 2–4 days, so they are counted well with a
// search a day only. Calls within ten days for ropes with a common past, or within five over the same columns, are one. What is
// returned are the measures of its `onset`, the last day on which it was within a fifth of its least height, with `day`, that of the
// call, `how`, its `tops` from the onset on, their `speed` (km/s) and the share of its flux `open` at the call. (Yeates & Mackay 2009
// call ropes by a speed of 0.5 km/s, but the speed of a magnetofrictional field is that of its friction, five times slower here at the
// equator; and the decay index is recorded, not used: ropes let go on either side of its critical values)
const low = 250, high = 300, far = 400, twisted = 0.5, back = 10, patience = 3, once = 5, rise = 100, sink = 50, lifted = 25, part = 0.34; // 10⁻³ R (three), turns, days (three), Mm a day (two), Mm, of the columns

export const ropeTracker = ({ ns, np, dp, sCell }, { omega, frame }, R) => {
    const drift = latitude => (omega(latitude) - frame) * 86400, rows = Float64Array.from(sCell, s => drift(Math.asin(s))), [under, over, away] = [low, high, far].map(h => h * R / 1e11);
    let names = 0, count = 0, before = null, known = [], calls = [];
    // tracks: { id, born, seen, path: [[day, rope] of the last days], turns (the most), open (the last day on which half of its
    // flux was open), share (of its flux open last), let (the day of its call) }; calls: { day, sign, columns, past }

    // the cells of the angular grid where some have got to in so many days, and those around them; the feet likewise
    const moved = (cell, days) => { const j = Math.floor(cell / np); return j * np + ((cell % np + Math.round(rows[j] * days / dp)) % np + np) % np; };
    const near = (cells, days) => {
        const out = new Set();
        for (const cell of cells) { const m = moved(cell, days), j = Math.floor(m / np), k = m % np; for (let dj = -1; dj <= 1; dj++) for (let dk = -1; dk <= 1; dk++) if (j + dj >= 0 && j + dj < ns) out.add((j + dj) * np + (k + dk + np) % np); }
        return out;
    };
    const turned = (feet, days) => feet.map(([[x, y, z], flux]) => { const a = drift(Math.asin(z)) * days; return [[x * Math.cos(a) - y * Math.sin(a), x * Math.sin(a) + y * Math.cos(a), z], flux]; });
    const shared = (cells, set) => cells.filter(n => set.has(n)).length / cells.length;

    const call = (track, day, how, ropes, gone) => {
        const least = Math.min(...track.path.map(([, r]) => r.top)), begun = track.path.findLastIndex(([, r]) => r.top <= 1.2 * least), [onset, start] = track.path[begun], [seen, now] = track.path.at(-1), past = track.path.map(([, r]) => r);
        if (track.let || track.turns < twisted || least > under || now.top < least + lifted) return;
        const from = start.columns.map(n => moved(n, day - onset));
        if (track.path.length - 1 - begun < 3 && ropes.some(other => other !== now && other.sign === start.sign && other.top <= under && other.flux >= start.flux / 2 && shared(from, near(other.columns, 0)) >= 0.5)) return;
        track.let = day;
        const same = calls.find(e => past.some(r => e.past.has(r)) || day - e.day <= once && e.sign === now.sign && shared(now.columns, near(e.columns, day - e.day)) >= 0.5);
        if (same) { Object.assign(same, { day, columns: now.columns }); past.forEach(r => same.past.add(r)); return; }
        calls.push({ day, sign: now.sign, columns: now.columns, past: new Set(past) });
        gone.push({ ...start, call: ++count, id: track.id, day, onset, how, tops: track.path.slice(begun).map(([, r]) => r.top), speed: seen > onset ? (now.top - start.top) / (seen - onset) * 1e3 / 86400 : 0, open: track.share ?? 0 });
    };
    return (day, ropes, opened) => {
        const gap = before === null ? 1 : day - before, wait = Math.max(patience, gap), pairs = [], tracks = [], gone = [], shares = {};
        before = day;
        for (const track of known) {
            const last = track.path.at(-1)[1], days = day - track.seen, place = near(last.columns, days);
            if (last.feet.length) {
                track.share = shares[track.id] = opened(turned(last.feet, days)); // what has become of the flux that passed it
                if (track.share >= 0.5) track.open = day;
            }
            for (const rope of ropes) {
                const up = rope.top - last.top;
                if (rope.sign !== last.sign || rope.top - last.high > rise * gap || up < -sink * days) continue;
                const share = rope.columns.length <= last.columns.length ? shared(rope.columns, place) : shared([...new Set(last.columns.map(n => moved(n, days)))], near(rope.columns, 0));
                if (share >= part) pairs.push({ rope, track, apart: Math.round(Math.abs(up) / 30), least: Math.min(rope.cells, last.cells) });
            }
        }
        pairs.sort((p, q) => p.apart - q.apart || q.least - p.least);
        const same = new Map(), taken = new Set();
        for (const { rope, track } of pairs) if (!same.has(rope) && !taken.has(track)) { same.set(rope, track); taken.add(track); }
        for (const rope of ropes) {
            const past = same.get(rope) ?? pairs.find(p => p.rope === rope)?.track;
            rope.id = same.get(rope)?.id ?? ++names;
            if (past && !same.has(rope)) rope.part = past.id;
            const track = { ...past, id: rope.id, born: past?.born ?? day, seen: day, path: [...(past?.path ?? []), [day, rope]].filter(([when]) => day - when <= back), turns: Math.max(past?.turns ?? 0, Math.abs(rope.turns)), let: past?.let && day - past.let <= back ? past.let : undefined };
            rope.age = day - track.born;
            if (rope.top >= away) call(track, day, 'rises', ropes, gone);
            tracks.push(track);
        }
        const missed = known.filter(track => !taken.has(track));
        for (const track of missed) if (day - track.seen >= wait) { // given up: did it go?
            const [seen, last] = track.path.at(-1);
            if (last.top >= over) call(track, day, 'rises', ropes, gone);
            else if (track.open >= seen) call(track, day, 'opens', ropes, gone);
        }
        known = [...tracks, ...missed.filter(track => day - track.seen < wait)];
        calls = calls.filter(e => day - e.day <= back);
        return { gone, opened: shares };
    };
};
