// Filaments and prominences in the magnetofrictional corona (stage 3). Prominence plasma, ~100 times denser than the corona, rests
// in the dips of field lines: where the field is horizontal and curved upward, B_r = 0 with B·∇B_r > 0 (Mackay & van Ballegooijen
// 2009). Seen on the disk the dipped columns are filaments, beyond the limb prominences. Their chirality follows the axial field:
// seen from the side of positive photospheric polarity, the field along the filament points right (dextral) or left (sinistral)
// (Martin et al. 1994); dextral goes with negative helicity, which dominates in the north, sinistral in the south.

// whether the photospheric B_r (the first layer of faces) takes both signs within `reach` cells of column (j, k)
const straddles = (br, j, k, reach, ns, np) => {
    let positive = false, negative = false;
    for (let dj = -reach; dj <= reach; dj++) for (let dk = -reach; dk <= reach; dk++) {
        const jj = j + dj;
        if (jj < 0 || jj >= ns) continue;
        const v = br[jj * np + (k + dk + np) % np];
        if (v > 0) positive = true; else if (v < 0) negative = true;
    }
    return positive && negative;
};

// B at the cell centers (means of opposite faces) as three arrays nr × ns × np
export const cellField = ({ Br, Bt, Bp, L, F }, { nr, ns, np }) => {
    const r = new Float64Array(nr * L), t = new Float64Array(nr * L), p = new Float64Array(nr * L);
    for (let i = 0; i < nr; i++) for (let j = 0; j < ns; j++) for (let k = 0; k < np; k++) {
        const n = i * L + j * np + k;
        r[n] = (Br[n] + Br[n + L]) / 2;
        t[n] = (Bt[i * F + j * np + k] + Bt[i * F + (j + 1) * np + k]) / 2;
        p[n] = (Bp[n] + Bp[i * L + j * np + (k + 1) % np]) / 2;
    }
    return { r, t, p };
};

// The dips under `height` (R): cells whose field lies within `flat` of horizontal (|B_r| / |B|), turns upward along itself, and
// runs along the polarity inversion line below rather than across it — at least `shear` degrees from its normal, as the field of
// prominences does (Leroy et al. 1984) — over an inversion line: the photospheric B_r takes both signs within `near` cells of
// the column (filaments always lie over one). The chirality of each (+1 dextral, −1 sinistral) from the gradient of the
// photospheric B_r below, the cell's volume (R³) and the strength of its field (G)
export const dips = (mf, c, { height, flat, shear = 0, near = Infinity }) => {
    const { nr, ns, np, dr, ds, dp, sCell, sinCell, rCell, rFace } = c, L = ns * np, B = cellField(mf, c), out = [], slope = Math.tan(shear * Math.PI / 180);
    const top = Math.min(nr - 1, Math.ceil(Math.log(height) / dr));
    for (let i = 0; i < top; i++) {
        const r = rCell[i], volume = (rFace[i + 1] ** 3 - rFace[i] ** 3) / 3 * ds * dp;
        for (let j = 1; j < ns - 1; j++) for (let k = 0; k < np; k++) {
            const n = i * L + j * np + k, br = B.r[n], bt = B.t[n], bp = B.p[n], b = Math.hypot(br, bt, bp);
            if (b === 0 || Math.abs(br) > flat * b) continue;
            const e = j * np + (k + 1) % np, w = j * np + (k + np - 1) % np;
            const dRadial = i > 0 ? (B.r[n + L] - B.r[n - L]) / (2 * r * dr) : (B.r[n + L] - B.r[n]) / (r * dr);
            const dTheta = -sinCell[j] * (B.r[n + np] - B.r[n - np]) / (-2 * ds) / r; // ∂θ = −sin θ ∂s; s falls with j
            const dPhi = (B.r[i * L + e] - B.r[i * L + w]) / (2 * dp * r * sinCell[j]);
            if (br * dRadial + bt * dTheta + bp * dPhi <= 0) continue; // curved down: an arch, not a dip
            if (near < Infinity && !straddles(mf.Br, j, k, near, ns, np)) continue;
            // the photospheric polarity gradient under the column: from negative toward positive B_r
            const g = mf.Br, gt = -sinCell[j] * (g[(j + 1) * np + k] - g[(j - 1) * np + k]) / (-2 * ds), gp = (g[e] - g[w]) / (2 * dp * sinCell[j]);
            const axial = gt * bp - gp * bt, normal = gt * bt + gp * bp; // r̂ · (n × B_h) and n · B_h, n along the gradient (θ, φ)
            if (Math.abs(axial) < slope * Math.abs(normal)) continue;
            const chirality = Math.sign(axial);
            out.push({ i, j, k, volume, chirality, height: r - 1, latitude: Math.asin(sCell[j]), field: b });
        }
    }
    return out;
};

// The dips gathered into filaments: columns of the angular grid holding dips, joined with their eight neighbors (periodic in φ).
// Each filament: its columns, volume, mean latitude and longitude, its chirality by the volume-weighted vote of its dips, and the mean
// strength of the field in them (G)
export const filaments = (list, { ns, np, dp }, smallest) => {
    const column = new Map();
    for (const d of list) {
        const key = d.j * np + d.k, entry = column.get(key) ?? { j: d.j, k: d.k, volume: 0, vote: 0, height: 0, field: 0 };
        entry.volume += d.volume;
        entry.vote += d.chirality * d.volume;
        entry.field += d.field * d.volume;
        entry.height = Math.max(entry.height, d.height);
        column.set(key, entry);
    }
    const seen = new Set(), groups = [];
    for (const [key] of column) {
        if (seen.has(key)) continue;
        const members = [], queue = [key];
        seen.add(key);
        while (queue.length) {
            const q = queue.pop(), { j, k } = column.get(q);
            members.push(column.get(q));
            for (let dj = -1; dj <= 1; dj++) for (let dk = -1; dk <= 1; dk++) {
                const jj = j + dj, kk = (k + dk + np) % np, next = jj * np + kk;
                if (jj < 0 || jj >= ns || seen.has(next) || !column.has(next)) continue;
                seen.add(next);
                queue.push(next);
            }
        }
        if (members.length < smallest) continue;
        const volume = members.reduce((s, m) => s + m.volume, 0), vote = members.reduce((s, m) => s + m.vote, 0);
        const latitude = members.reduce((s, m) => s + m.volume * (Math.PI / 2 - Math.acos(1 - (m.j + 0.5) * 2 / ns)), 0) / volume;
        const x = members.reduce((s, m) => s + m.volume * Math.cos((m.k + 0.5) * dp), 0), y = members.reduce((s, m) => s + m.volume * Math.sin((m.k + 0.5) * dp), 0);
        groups.push({ columns: members, volume, latitude, longitude: (Math.atan2(y, x) + 2 * Math.PI) % (2 * Math.PI), chirality: Math.sign(vote), height: Math.max(...members.map(m => m.height)), field: members.reduce((s, m) => s + m.field, 0) / volume });
    }
    return groups;
};

// bands of latitude 5° wide, from the south pole; and how an inversion line runs, in degrees from the parallel, 90 along the meridian, over
// nothing where its western end is the nearer to the pole
const latitudes = 36, bandOf = latitude => Math.min(latitudes - 1, Math.floor((latitude / Math.PI + 0.5) * latitudes));
export const courses = [-90, -60, -30, -10, 10, 30, 60, 90];

// The filament channels, after the measure of Mackay et al. (2018): at each boundary between two cells of the photosphere across
// which B_r changes sign, the horizontal field of the low corona there (the mean of the layers under `height`, R) against the
// normal n of the line, toward its positive side. Where that field runs along the line rather than across it (at least `shear`
// degrees from n) the line holds a channel, dextral when r̂·(n × B_h) > 0. A boundary counts by its length (R) times the jump of B_r
// across it (G), so that lines between strong fields, which feed filaments, weigh more; `strong` (G) splits the lines by that jump,
// `high` (degrees) the latitudes of the polar crowns. Sums of the weights by hemisphere and chirality, for all channels, for those
// on strong lines and for those poleward of `high`; by latitude (`bands`, [dextral, sinistral] each 5° from the south pole); by how the
// line runs (`course`, [by the rule, against it] in each of `courses`, on the lines below 45° of latitude, `low`, and above, `high`: the
// differential rotation twists a line along the meridian by the rule and one along the parallel against it, Zirker et al. 1997); and the
// share of the lines that hold channels
export const skew = (mf, { nr, ns, np, dr, ds, dp, sCell, sinCell }, { height, strong, shear, high = 50 }) => {
    const L = ns * np, B = cellField(mf, { nr, ns, np }), br = mf.Br, layers = Math.max(1, Math.min(nr, Math.ceil(Math.log(height) / dr)));
    const slope = Math.tan(shear * Math.PI / 180);
    let lines = 0, channels = 0;
    const sums = { north: { dextral: 0, sinistral: 0 }, south: { dextral: 0, sinistral: 0 }, strongNorth: { dextral: 0, sinistral: 0 }, strongSouth: { dextral: 0, sinistral: 0 },
        highNorth: { dextral: 0, sinistral: 0 }, highSouth: { dextral: 0, sinistral: 0 } };
    const polarCrown = Math.sin(high * Math.PI / 180), bands = Array.from({ length: latitudes }, () => [0, 0]);
    const course = { low: courses.slice(1).map(() => [0, 0]), high: courses.slice(1).map(() => [0, 0]) };
    const horizontal = (q0, q1) => { // the mean of B_θ, B_φ over the two cells and the low layers
        let t = 0, p = 0;
        for (let i = 0; i < layers; i++) { t += B.t[i * L + q0] + B.t[i * L + q1]; p += B.p[i * L + q0] + B.p[i * L + q1]; }
        return [t / (2 * layers), p / (2 * layers)];
    };
    const count = (latitude, gt, gp, bt, bp, weight, jump) => {
        const axial = gt * bp - gp * bt, dextral = axial > 0, side = latitude >= 0 ? 'north' : 'south';
        lines += weight;
        if (Math.abs(axial) < slope * Math.abs(gt * bt + gp * bp)) return;
        channels += weight;
        sums[side][dextral ? 'dextral' : 'sinistral'] += weight;
        if (jump >= strong) sums[side === 'north' ? 'strongNorth' : 'strongSouth'][dextral ? 'dextral' : 'sinistral'] += weight;
        bands[bandOf(latitude)][dextral ? 0 : 1] += weight;
        if (Math.abs(latitude) >= Math.asin(polarCrown)) sums[side === 'north' ? 'highNorth' : 'highSouth'][dextral ? 'dextral' : 'sinistral'] += weight;
        // the line runs along ±(−gp, gt) in (θ, φ), φ growing westward: its western end is the northern one where gt gp > 0
        const run = Math.atan2(Math.abs(gp), Math.abs(gt)) * 180 / Math.PI * (gt * gp > 0 === (side === 'north') ? 1 : -1), k = courses.findIndex((from, n) => run >= from && run < courses[n + 1]);
        course[Math.abs(latitude) < Math.PI / 4 ? 'low' : 'high'][k < 0 ? courses.length - 2 : k][dextral === (side === 'north') ? 0 : 1] += weight;
    };
    for (let j = 1; j < ns - 1; j++) {
        const sin = sinCell[j];
        for (let k = 0; k < np; k++) {
            const e = (k + 1) % np, w = (k + np - 1) % np, a = br[j * np + k];
            const b = br[j * np + e]; // across φ, between cells k and k + 1: n along φ from the jump, along θ from the rows around
            if (a * b < 0) {
                const gp = (b - a) / (sin * dp), gt = sin * (br[(j + 1) * np + k] + br[(j + 1) * np + e] - br[(j - 1) * np + k] - br[(j - 1) * np + e]) / (4 * ds);
                const [bt, bp] = horizontal(j * np + k, j * np + e), jump = Math.abs(b - a);
                count(Math.asin(sCell[j]), gt, gp, bt, bp, jump * ds / sin, jump);
            }
            const d = br[(j + 1) * np + k]; // across θ, between rows j and j + 1
            if (j + 1 < ns - 1 && a * d < 0) {
                const sinMid = (sin + sinCell[j + 1]) / 2, gt = sinMid * (d - a) / ds;
                const gp = (br[j * np + e] + br[(j + 1) * np + e] - br[j * np + w] - br[(j + 1) * np + w]) / (4 * dp * sinMid);
                const [bt, bp] = horizontal(j * np + k, (j + 1) * np + k), jump = Math.abs(d - a);
                count(Math.asin((sCell[j] + sCell[j + 1]) / 2), gt, gp, bt, bp, jump * sinMid * dp, jump);
            }
        }
    }
    const share = (n, s) => (n.dextral + s.sinistral) / (n.dextral + n.sinistral + s.dextral + s.sinistral || NaN);
    return { ...sums, rule: share(sums.north, sums.south), strongRule: share(sums.strongNorth, sums.strongSouth), highRule: share(sums.highNorth, sums.highSouth), course, bands: bands.map(band => band.map(v => +v.toPrecision(4))), sheared: channels / lines };
};

// how many filaments of each chirality in each hemisphere, and the share that keeps the hemispheric rule
export const chiralityCount = groups => {
    const count = { north: { dextral: 0, sinistral: 0 }, south: { dextral: 0, sinistral: 0 } };
    for (const g of groups) {
        if (!g.chirality) continue;
        count[g.latitude >= 0 ? 'north' : 'south'][g.chirality > 0 ? 'dextral' : 'sinistral']++;
    }
    const kept = count.north.dextral + count.south.sinistral, all = kept + count.north.sinistral + count.south.dextral;
    return { ...count, rule: all ? kept / all : NaN, all };
};
