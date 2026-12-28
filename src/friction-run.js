import { appendFileSync, mkdirSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { births, twisting } from './births.js';
import { browser } from './browser.js';
import { Rsun } from './constants.js';
import { corona, remap } from './corona.js';
import { lineView } from './corona-views.js';
import { encoder } from './encoder.js';
import { chiralityCount, dips, filaments, skew } from './filaments.js';
import { tracer } from './fieldlines.js';
import { write } from './font.js';
import { friction } from './friction.js';
import { frictionReport } from './friction-report.js';
import { alphaCells, byTwist, filamentMap, halpha, twistOf } from './friction-views.js';
import { blit } from './maps.js';
import { photosphere } from './photosphere.js';
import { png } from './png.js';
import { disk, magnetogram } from './render.js';
import { ropeFinder, ropeTracker } from './ropes.js';
import { add, condensing, shearing } from './shear.js';

// Stage 3, the corona with currents: `npm run friction [-- other.json]`. Runs the photosphere of stage 1 (the same config and seed
// give the same Sun) up to `start` years, puts the potential field of that day into the corona, and from then on lets the
// photosphere drive the magnetofrictional corona day by day: its boundary follows the transported B_r, the differential rotation
// and the meridional flow shear it along the polarity inversion lines, the vortical flows of the supergranules twist it there
// (helicity condensation), the regions come up where they are and turn their footpoints as they grow, the field relaxes. On the GPU
// (friction-gpu.js in headless Chrome) or on the CPU (friction.js). Every day the energy, the open flux and the books of the helicity,
// what each of these puts in and what leaves through the top; every `ropes.every` days the flux ropes, followed from one search to the
// next (ropes.js), and what the friction destroys; every `frames` days the field lines, the filaments and prominences into the video;
// at the end the report. Writes runs/<start>-friction/: config.json, history.json, ropes.jsonl (a line a search), losses.bin (what the
// friction destroys by latitude and longitude, float32, a map for each day of the history with `friction`), report.html, friction.mp4,
// state.bin (the final A) and state-<call>.bin, A on the day each of the `ropes.keep` largest ropes that let go began to rise
const file = process.argv[2] ?? 'config.json', config = JSON.parse(readFileSync(file, 'utf8')), cfg = config.friction;
const sun = photosphere(config), { sphere, field, model } = sun, step = config.surface.step;
const c = corona({ grid: cfg.grid, source: cfg.source }), gpu = cfg.device === 'gpu';
const mf = friction(c, cfg, Rsun, { single: gpu }), reference = friction(c, cfg, Rsun, { single: true }), born = births(c, Rsun), twist = cfg.twist ? twisting(cfg.twist, cfg.seed) : null;
const shear = cfg.shear ? shearing(c, sun.star, config.surface.flow, Rsun) : null;
const condensation = cfg.condensation ? condensing(c, cfg.condensation, sun.star, Rsun) : null;
const start = cfg.start * 365.25, end = start + cfg.years * 365.25, steps = Math.ceil(step / (cfg.courant * mf.dtMax)), dt = step / steps;

const stamp = new Date(Date.now() - new Date().getTimezoneOffset() * 60000).toISOString().slice(0, 19).replace('T', '_').replaceAll(':', '-');
const dir = join('runs', `${stamp}-friction`);
mkdirSync(dir, { recursive: true });
writeFileSync(join(dir, 'config.json'), JSON.stringify(config, null, 4));

// the photospheric B_r on the corona's grid (kept in `br`), solved for its potential field, and the stream function that drives
// the boundary
let br = null;
const potential = () => {
    br = remap(field, sphere, c);
    c.solve(br);
    return c.stream(new Float64Array(c.layer));
};
const openFlux = top => {
    let sum = 0;
    for (const v of top) sum += Math.abs(v);
    return sum * cfg.source ** 2 * c.ds * c.dp * Rsun * Rsun;
};
const energyUnit = Rsun ** 3 / (8 * Math.PI);
// the power the wind carries out through the source surface (erg/s): v_out B_h² / 4π over it, from the sum of B_θ² + B_φ² over the
// top layer of cells, each carried out to the surface as r B_h
const windPower = sum => cfg.outflow.speed * 1e5 * sum * (c.rCell[c.nr - 1] / cfg.source) ** 2 / (4 * Math.PI) * (cfg.source * Rsun) ** 2 * c.ds * c.dp;
const topLayer = () => {
    const { nr, ns, np } = c, F = (ns + 1) * np, L = ns * np;
    let sum = 0;
    for (let j = 0; j < ns; j++) for (let k = 0; k < np; k++) {
        const t = (mf.Bt[(nr - 1) * F + j * np + k] + mf.Bt[(nr - 1) * F + (j + 1) * np + k]) / 2, p = (mf.Bp[(nr - 1) * L + j * np + k] + mf.Bp[(nr - 1) * L + j * np + (k + 1) % np]) / 2;
        sum += t * t + p * p;
    }
    return sum;
};

let t = 0;
const started = performance.now();
for (; t < start; t += step) sun.step(t);
let before = potential();
mf.fromField(c.volume(), before);
let device = null;
if (gpu) {
    device = await browser('src/friction-gpu.html');
    const { geometry, offsets, constants } = mf.device(), answer = await device.call({ task: 'init', grid: { nr: c.nr, ns: c.ns, np: c.np }, constants, offsets }, [geometry, mf.Ar, mf.At, mf.Ap]);
    console.log(`GPU: ${answer.header.adapter}`);
}
console.log(`the corona starts at year ${(t / 365.25).toFixed(2)} from its potential field: ${c.nr} × ${c.ns} × ${c.np} cells, ${steps} steps a day (${(dt * 86400).toFixed(0)} s)`);

// the pictures: field lines by twist over the magnetogram, the Sun in Hα, the synoptic map of the filaments
const { size, inclination, saturation } = cfg.views, wide = size / (2 * 1.05 * cfg.source), near = size / (2 * 1.35);
const background = magnetogram(disk({ size, radius: wide / size, inclination }), { saturation }), drawLines = lineView({ size, scale: wide, inclination });
const drawHalpha = halpha({ size, scale: near, inclination, opacity: cfg.views.opacity });
const lattice = Array.from({ length: cfg.lines }, (_, n) => ({ theta: Math.acos(1 - (2 * n + 1) / cfg.lines), phi: (n * Math.PI * (3 - Math.sqrt(5))) % (2 * Math.PI) }));
const label = (image, width, text, x, y) => {
    for (let row = y - 4; row < y + 18; row++) image.fill(0, 3 * (row * width + x - 4), 3 * (row * width + x + 12 * text.length + 2));
    write(image, width, text, x, y, 2);
};
const frame = Buffer.alloc(3 * 4 * size * size), snapshots = [], counts = [];

// the field as it is now, from the GPU if it is there
const fetch = async () => {
    if (gpu) (await device.call({ task: 'state' })).arrays.forEach((a, n) => [mf.Ar, mf.At, mf.Ap][n].set(a));
    mf.curlA();
};

// the books of the energy at a look at the whole field, into the record of the day (erg/s): what the friction destroys now, by latitude and
// longitude into losses.bin, and what the wind takes inside the corona. What the photosphere feeds follows from them and from the energy
// (friction-report.js)
const account = day => {
    const { friction: map, pull } = mf.losses(...cfg.losses);
    Object.assign(day, { friction: map.reduce((sum, v) => sum + v, 0), pull });
    appendFileSync(join(dir, 'losses.bin'), Buffer.from(Float32Array.from(map).buffer));
};

// the corona now: its field lines with their twist, its dips and filaments, and the pictures of them
const look = () => {
    const alpha = alphaCells(mf, c), trace = tracer({ ...c, Br: mf.Br, Bt: mf.Bt, Bp: mf.Bp }).trace;
    const lines = lattice.map(({ theta, phi }) => { const line = trace(theta, phi); line.twist = twistOf(line, alpha, c); return line; });
    const list = dips(mf, c, cfg.dips), groups = filaments(list, c, cfg.dips.smallest), count = chiralityCount(groups), tilt = skew(mf, c, cfg.skew);
    const images = {
        lines: drawLines(lines, background(field, sphere.sample, 0), 0, byTwist),
        halpha: drawHalpha(list, c, 0),
        map: filamentMap(groups, field, sphere, c, 2 * size, size, saturation)
    };
    return { lines, list, groups, count, tilt, images, twisted: lines.filter(l => !l.open && Math.abs(l.twist) >= 1).length };
};

// the driving of a day for the GPU: the photospheric edges at its start and end, from χ and the twist edges then
let twistT = new Float64Array(c.ns * c.np), twistP = new Float64Array((c.ns + 1) * c.np);
const edgesT = [0, 1].map(() => new Float64Array(c.ns * c.np)), edgesP = [0, 1].map(() => new Float64Array((c.ns + 1) * c.np));
const drive = (chi0, chi1, t0, t1, p0, p1) => {
    mf.setBoundary(chi0, t0, p0, edgesT[0], edgesP[0]);
    mf.setBoundary(chi1, t1, p1, edgesT[1], edgesP[1]);
    return [...edgesT, ...edgesP].map(a => Float32Array.from(a));
};

// what the regions that come up in a step add to the photospheric edges beyond the stream function: the electric field that brings
// each up where it is and carries it along, less what χ, which is not confined to the regions, will do for them; their twist; and their
// own B_r in the mean of the step, which the flows leave alone (what moves within a region while it comes up counts as its twist); the
// electric field by itself (`local`) and what χ does (`known`), for the books of the helicity; and the `parts` of either for every region
const blank = new Float64Array(sphere.cells);
const edges = () => ({ T: new Float64Array(c.layer), P: new Float64Array((c.ns + 1) * c.np) });
const emerge = changes => {
    const up = edges(), turned = edges(), own = new Float64Array(c.layer), parts = [];
    const all = new Float64Array(c.layer), known = edges(), local = edges();
    if (!changes.length) return { up, local, known, turned, own, parts };
    for (const change of changes) {
        const [before, after] = [change.was, change.to].map(state => { blank.fill(0); if (state) model.addRegion(state, 1, blank); return remap(blank, sphere, c); }), mean = after.map((v, q) => (v + before[q]) / 2);
        const part = { number: change.region.number, own: mean, up: edges(), turned: edges(), angle: 0 };
        born.add(change, before, after, part.up.T, part.up.P);
        if (twist) part.angle = born.turn(change.to, twist.helicity(change), mean, part.turned.T, part.turned.P) * 180 / Math.PI;
        add(part.up, 1, local.T, local.P);
        add(part.turned, 1, turned.T, turned.P);
        parts.push(part);
        for (let q = 0; q < c.layer; q++) { all[q] += after[q] - before[q]; own[q] += mean[q]; }
    }
    c.solve(all);
    mf.setBoundary(c.stream(new Float64Array(c.layer)), null, null, known.T, known.P);
    add(local, 1, up.T, up.P);
    add(known, -1, up.T, up.P);
    return { up, local, known, turned, own, parts };
};

// the vector potential as it is in `mf`, for a file that holds the corona again without running it: a line of JSON (the grid, the day,
// the lengths) and then A_r, A_θ, A_φ in single precision
const packed = (day, arrays, more = {}) => {
    let head = JSON.stringify({ grid: cfg.grid, source: cfg.source, t: day, lengths: arrays.map(a => a.length), ...more });
    head = head.padEnd(4 * Math.ceil((head.length + 1) / 4) - 1) + '\n';
    return Buffer.concat([Buffer.from(head), ...arrays.map(a => Buffer.from(a.buffer, a.byteOffset, a.byteLength))]);
};

// the ropes: the states of the last two weeks, to go back to the one on which a rope that has let go began to rise, and the largest that
// did. `sum` counts those under 1.44 R, as others count them
const hunt = cfg.ropes ? { ...ropeFinder(c, cfg, Rsun), follow: ropeTracker(c, sun.star, Rsun), recent: [], gone: [], kept: [], count: 0, sum: 0 } : null;
const round = v => typeof v === 'number' && !Number.isInteger(v) ? +v.toPrecision(5) : Array.isArray(v) ? v.map(round) : v, brief = (rope, ...without) => Object.fromEntries(Object.entries(rope).filter(([k]) => !without.includes(k)).map(([k, v]) => [k, k === 'day' || k === 'onset' ? v : round(v)]));
const search = day => {
    const ropes = hunt.find(mf, c), { gone, opened } = hunt.follow(day, ropes, hunt.opened);
    appendFileSync(join(dir, 'ropes.jsonl'), JSON.stringify({ t: day, opened: brief(opened), ropes: ropes.map(rope => brief(rope, 'feet')) }) + '\n');
    hunt.count++; hunt.sum += ropes.filter(rope => rope.height < 0.44 * Rsun / 1e8).length;
    for (const rope of gone) {
        hunt.gone.push(brief(rope, 'columns', 'feet'));
        hunt.kept.push(rope);
        hunt.kept.sort((p, q) => q.flux - p.flux);
        const over = hunt.kept.length > cfg.ropes.keep ? hunt.kept.pop() : null;
        if (over?.file) rmSync(over.file);
        if (over === rope) continue;
        const state = hunt.recent.find(s => s.day === rope.onset);
        writeFileSync(rope.file = join(dir, `state-${rope.call}.bin`), packed(state.day, state.arrays, { rope: brief(rope, 'columns', 'feet') }));
    }
    hunt.recent = [...hunt.recent.filter(s => day - s.day < 13), { day, arrays: [mf.Ar, mf.At, mf.Ap].map(a => Float32Array.from(a)) }];
};

const video = cfg.frames ? encoder(join(dir, 'friction.mp4'), 2 * size, 2 * size, 15) : null;
const days = [], regions = [], chi = new Float64Array(c.layer), top = new Float64Array(c.layer);
let nextSnapshot = start + (end - start) / cfg.snapshots;
// the source surface at the end of a step: the stream function of its B_r and its edges
const seal = ([radial, T, P]) => { c.solve(Float64Array.from(radial)); return { radial: Float64Array.from(radial), chi: c.stream(new Float64Array(c.layer)), T: Float64Array.from(T), P: Float64Array.from(P) }; };
// what the turn of the equator in the frame does to the edges along θ in a step, for B_r on the cells of a unit sphere (G R)
const turning = (sun.star.omega(0) - sun.star.frame) * 86400 * step, along = (radial, q) => { const j = Math.floor(q / c.np), k = q % c.np; return turning * c.sinCell[j] * (radial[j * c.np + (k + c.np - 1) % c.np] + radial[q]) / 2; };
let sealed = seal([mf.Br.subarray(c.nr * mf.L), mf.At.subarray(c.nr * mf.L), mf.Ap.subarray(c.nr * mf.F)]);
for (let n = 0; t < end; t += step, n++) {
    const fresh = sun.step(t);
    for (const region of fresh) regions.push({ number: region.number, day: region.day, latitude: region.latitude, longitude: region.longitude, flux: region.flux, separation: region.separation, tilt: region.tilt, leading: region.leading, grows: region.grows, twist: twist?.share(region) ?? 0, turned: 0, brought: 0, shared: 0 });
    const { up, local, known, turned, own, parts } = emerge(sun.changes); // (before the potential field of the day, whose solution `c` keeps)
    const was = br, after = potential(), middle = was.map((v, q) => (v + br[q]) / 2), chiMiddle = before.map((v, q) => (v + after[q]) / 2);
    // what moves the photospheric edges in the step besides χ, a rate each (G R / day)
    const flowing = middle.map((v, q) => v - own[q]), drives = { shear: shear?.rate(flowing), condensation: condensation?.rate(flowing), births: { T: up.T.map(v => v / step), P: up.P.map(v => v / step) }, twist: { T: turned.T.map(v => v / step), P: turned.P.map(v => v / step) } };
    for (const [name, d] of Object.entries(drives)) if (!d) delete drives[name];
    // the helicity each puts in, north and south. What χ does puts in none over the whole star, but some into either hemisphere, so it goes
    // to what does it: to the regions as they come up by the electric field that they have, the rest to the flows; and either is counted
    // from the equator as it turns (Berger & Ruzmaikin 2000), for a turn of the whole star is no twist
    const put = {}, flows = edges(), curl = (x, share) => { const e = edges(); mf.setBoundary(x, null, null, e.T, e.P); add(e, share, flows.T, flows.P); };
    curl(after, 1);
    curl(before, -1);
    add(known, -1, flows.T, flows.P);
    if (shear) add(drives.shear, step, flows.T, flows.P);
    put.shear = mf.injected(chiMiddle, flows.T.map((v, q) => v - along(flowing, q)), flows.P);
    if (condensation) put.condensation = mf.injected(chiMiddle, drives.condensation.T, drives.condensation.P).map(v => v * step);
    put.births = mf.injected(chiMiddle, local.T.map((v, q) => v - along(own, q)), local.P);
    if (twist) put.twist = mf.injected(chiMiddle, turned.T, turned.P);
    // what each region has got: how far its poles have turned (degrees), and the helicity of that and of its coming up into the old field
    for (const part of parts) {
        const record = regions.find(r => r.number === part.number), sum = e => { const [north, south] = mf.injected(chiMiddle, e.T, e.P); return north + south; };
        if (record) { record.turned += part.angle; record.brought += sum(part.turned); record.shared += sum({ T: part.up.T.map((v, q) => v - along(part.own, q)), P: part.up.P }); }
    }
    let energy, layer, wind, lid;
    if (gpu) {
        const t0 = Float64Array.from(twistT), p0 = Float64Array.from(twistP);
        for (const d of Object.values(drives)) add(d, step, twistT, twistP);
        const { header: { samples }, arrays: [sums, taken, ...outer] } = await device.call({ task: 'day', steps, dt, read: 'measure' }, drive(before, after, t0, twistT, p0, twistP));
        energy = sums.reduce((s, v) => s + v, 0) * energyUnit;
        lid = outer;
        wind = windPower(taken.reduce((s, v) => s + v, 0) / samples); // the mean of the day's samples
    } else {
        let taken = 0, samples = 0; // the wind's take, every eighth step as on the GPU
        for (let s = 1; s <= steps; s++) {
            const f = s / steps;
            for (let q = 0; q < c.layer; q++) chi[q] = before[q] + (after[q] - before[q]) * f;
            for (const d of Object.values(drives)) add(d, dt, twistT, twistP);
            mf.setBoundary(chi, twistT, twistP);
            if (s % 8 === 0) { mf.curlA(); taken += topLayer(); samples++; }
            mf.advance(dt);
        }
        mf.curlA();
        energy = mf.energy();
        lid = [mf.Br.subarray(c.nr * mf.L), mf.At.subarray(c.nr * mf.L), mf.Ap.subarray(c.nr * mf.F)];
        wind = windPower(taken / samples);
    }
    layer = lid[0];
    before = after;
    const calm = c.volume(); // the potential field of the day
    const day = { t: t + step, energy, potential: mf.energy(calm.Br, calm.Bt, calm.Bp), open: openFlux(layer), openPotential: openFlux(c.sourceSurface(top)), wind, regions: fresh.length, coming: sun.changes.length, put };
    const over = seal(lid); // the helicity that has left through the source surface, as `put` for the photosphere, the lengths there `source` times as long
    const lidded = sealed.radial.map((v, q) => (v + over.radial[q]) / 2);
    day.left = mf.injected(sealed.chi.map((v, q) => (v + over.chi[q]) / 2), over.T.map((v, q) => v - sealed.T[q] - cfg.source * along(lidded, q)), over.P.map((v, q) => v - sealed.P[q])).map(v => v * cfg.source ** 3);
    sealed = over;
    days.push(day);

    const last = t + step >= end, show = video && (n % cfg.frames === cfg.frames - 1 || last), seek = hunt && (n % cfg.ropes.every === cfg.ropes.every - 1 || last);
    if (show || seek) await fetch();
    if (cfg.losses && (show || seek)) account(day);
    if (seek) search(t + step);
    if (show) {
        const view = look(), year = `year ${((t + step) / 365.25).toFixed(2)}`;
        reference.fromField(c.between(br, mf.Br.slice(c.nr * c.layer)), before);
        const helicity = mf.helicity(reference);
        blit(frame, 2 * size, view.images.lines, size, size, 0, 0);
        blit(frame, 2 * size, view.images.halpha, size, size, size, 0);
        blit(frame, 2 * size, view.images.map, 2 * size, size, 0, size);
        label(frame, 2 * size, year, 12, 12);
        label(frame, 2 * size, 'field lines by twist', 12, size - 26);
        label(frame, 2 * size, 'halpha', size + 12, size - 26);
        label(frame, 2 * size, 'filaments', 12, size + 12);
        await video.frame(frame);
        // every filament as [latitude (°), chirality (1 dextral, −1 sinistral), volume (Mm³), mean field in its dips (G), greatest height (Mm)]
        const each = view.groups.map(g => [g.latitude * 180 / Math.PI, g.chirality, g.volume * (Rsun / 1e8) ** 3, g.field, g.height * Rsun / 1e8].map(v => +v.toPrecision(3)));
        counts.push({ t: t + step, ...view.count, dips: view.list.length, twisted: view.twisted, skew: view.tilt, helicity, each });
        if (t + step >= nextSnapshot - step / 2 || last) {
            nextSnapshot += (end - start) / cfg.snapshots;
            snapshots.push({ t: t + step, count: view.count, skew: view.tilt, groups: view.groups.length, twisted: view.twisted, dips: view.list.length,
                lines: png(size, size, view.images.lines).toString('base64'), halpha: png(size, size, view.images.halpha).toString('base64'),
                map: png(2 * size, size, view.images.map).toString('base64') });
        }
    }
    const d = days.at(-1);
    process.stdout.write(`\rday ${n + 1} of ${Math.round((end - start) / step)}: free energy ${(100 * (d.energy / d.potential - 1)).toFixed(1)}%, open flux ${(d.open / 1e22).toFixed(2)}×10²² Mx, ${((performance.now() - started) / 1e3).toFixed(0)} s   `);
}
if (video) await video.close();
await fetch();
writeFileSync(join(dir, 'state.bin'), packed(t, [mf.Ar, mf.At, mf.Ap].map(a => Float32Array.from(a))));
if (device) await device.close();
const seconds = (performance.now() - started) / 1e3;
const history = { days, regions, counts, start, end, dt, steps, maxima: [1, 2].map(n => sun.cycles.maximum(n)), ropes: hunt && { mean: hunt.sum / hunt.count, gone: hunt.gone } };
writeFileSync(join(dir, 'history.json'), JSON.stringify(history));
writeFileSync(join(dir, 'report.html'), frictionReport({ config, history, snapshots, seconds }));
console.log(`\n${days.length} days in ${seconds.toFixed(0)} s → ${dir}`);
