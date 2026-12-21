import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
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
import { random } from './random.js';
import { disk, magnetogram } from './render.js';
import { add, condensing, shearing } from './shear.js';
import { twister } from './twist.js';

// Stage 3, the corona with currents: `npm run friction [-- other.json]`. Runs the photosphere of stage 1 (the same config and seed
// give the same Sun) up to `start` years, puts the potential field of that day into the corona, and from then on lets the
// photosphere drive the magnetofrictional corona day by day: its boundary follows the transported B_r, the differential rotation
// and the meridional flow shear it along the polarity inversion lines, the vortical flows of the supergranules twist it there
// (helicity condensation), each new region turns its footpoints, the field relaxes. On the GPU (friction-gpu.js in headless Chrome) or on the CPU (friction.js). Every day the energy
// and the open flux; every `frames` days the field lines, the filaments and prominences into the video; at the end the report.
// Writes runs/<start>-friction/: config.json, history.json, report.html, friction.mp4, state.bin (the final A)
const file = process.argv[2] ?? 'config.json', config = JSON.parse(readFileSync(file, 'utf8')), cfg = config.friction;
const sun = photosphere(config), { sphere, field } = sun, step = config.surface.step;
const c = corona({ grid: cfg.grid, source: cfg.source }), gpu = cfg.device === 'gpu';
const mf = friction(c, cfg, Rsun, { single: gpu }), turns = twister(c, cfg.twist, Rsun, random(cfg.seed));
const shear = cfg.shear ? shearing(c, sun.star, config.surface.flow, Rsun) : null;
const condensation = cfg.condensation ? condensing(c, cfg.condensation, Rsun) : null;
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

// the corona now: its field lines with their twist, its dips and filaments, and the pictures of them
const look = async now => {
    if (gpu) {
        const { arrays: [br, bt, bp] } = await device.call({ task: 'day', steps: 0, dt, read: 'B' }, drive(before, before));
        mf.Br.set(br); mf.Bt.set(bt); mf.Bp.set(bp);
    } else mf.curlA();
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
const drive = (chi0, chi1, t0 = twistT, t1 = twistT, p0 = twistP, p1 = twistP) => {
    mf.setBoundary(chi0, t0, p0, edgesT[0], edgesP[0]);
    mf.setBoundary(chi1, t1, p1, edgesT[1], edgesP[1]);
    return [...edgesT, ...edgesP].map(a => Float32Array.from(a));
};

const video = cfg.frames ? encoder(join(dir, 'friction.mp4'), 2 * size, 2 * size, 15) : null;
const days = [], regions = [], chi = new Float64Array(c.layer), top = new Float64Array(c.layer);
let reference = null, openReference = null, referenceDay = -Infinity, nextSnapshot = start + (end - start) / cfg.snapshots;
for (let n = 0; t < end; t += step, n++) {
    const born = sun.step(t);
    for (const region of born) {
        turns.add(region);
        regions.push({ day: region.day, latitude: region.latitude, flux: region.flux });
    }
    const was = br, after = potential(), middle = was.map((v, q) => (v + br[q]) / 2);
    const drives = [shear, condensation].filter(Boolean).map(d => d.rate(middle)); // the shear and the condensation of the day
    let energy, layer, wind;
    if (gpu) {
        const t0 = Float64Array.from(twistT), p0 = Float64Array.from(twistP);
        turns.step(step, twistT, twistP);
        for (const d of drives) add(d, step, twistT, twistP);
        const { header: { samples }, arrays: [sums, outer, taken] } = await device.call({ task: 'day', steps, dt, read: 'measure' }, drive(before, after, t0, twistT, p0, twistP));
        energy = sums.reduce((s, v) => s + v, 0) * energyUnit;
        layer = outer;
        wind = windPower(taken.reduce((s, v) => s + v, 0) / samples); // the mean of the day's samples
    } else {
        for (let s = 1; s <= steps; s++) {
            const f = s / steps;
            for (let q = 0; q < c.layer; q++) chi[q] = before[q] + (after[q] - before[q]) * f;
            turns.step(dt, twistT, twistP);
            for (const d of drives) add(d, dt, twistT, twistP);
            mf.setBoundary(chi, twistT, twistP);
            mf.advance(dt);
        }
        mf.curlA();
        energy = mf.energy();
        layer = mf.Br.subarray(c.nr * c.layer);
        wind = windPower(topLayer()); // at the end of the day
    }
    before = after;
    if (t + step - referenceDay >= cfg.reference) { // the energy and the open flux of the potential field, every few days
        const pot = c.volume();
        reference = mf.energy(pot.Br, pot.Bt, pot.Bp);
        openReference = openFlux(c.sourceSurface(top));
        referenceDay = t + step;
    }
    days.push({ t: t + step, energy, potential: reference, open: openFlux(layer), openPotential: openReference, wind, regions: born.length, twisting: turns.active() });

    const last = n === Math.round((end - start) / step) - 1;
    if (video && (n % cfg.frames === cfg.frames - 1 || last)) {
        const view = await look(t + step), year = `year ${((t + step) / 365.25).toFixed(2)}`;
        blit(frame, 2 * size, view.images.lines, size, size, 0, 0);
        blit(frame, 2 * size, view.images.halpha, size, size, size, 0);
        blit(frame, 2 * size, view.images.map, 2 * size, size, 0, size);
        label(frame, 2 * size, year, 12, 12);
        label(frame, 2 * size, 'field lines by twist', 12, size - 26);
        label(frame, 2 * size, 'halpha', size + 12, size - 26);
        label(frame, 2 * size, 'filaments', 12, size + 12);
        await video.frame(frame);
        counts.push({ t: t + step, ...view.count, dips: view.list.length, twisted: view.twisted, skew: view.tilt });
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
// the final vector potential, to look at the corona again without running it: state.bin holds a line of JSON (the grid, the day,
// the lengths) and then A_r, A_θ, A_φ in single precision
const state = gpu ? (await device.call({ task: 'state' })).arrays : [mf.Ar, mf.At, mf.Ap].map(a => Float32Array.from(a));
let head = JSON.stringify({ grid: cfg.grid, source: cfg.source, t, lengths: state.map(a => a.length) });
head = head.padEnd(4 * Math.ceil((head.length + 1) / 4) - 1) + '\n';
writeFileSync(join(dir, 'state.bin'), Buffer.concat([Buffer.from(head), ...state.map(a => Buffer.from(a.buffer, a.byteOffset, a.byteLength))]));
if (device) await device.close();
const seconds = (performance.now() - started) / 1e3;
const history = { days, regions, counts, start, end, dt, steps, maxima: [1, 2].map(n => sun.cycles.maximum(n)) };
writeFileSync(join(dir, 'history.json'), JSON.stringify(history));
writeFileSync(join(dir, 'report.html'), frictionReport({ config, history, snapshots, seconds }));
console.log(`\n${days.length} days in ${seconds.toFixed(0)} s → ${dir}`);
