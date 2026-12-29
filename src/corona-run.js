import { mkdirSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { Rsun } from './constants.js';
import { corona, remap } from './corona.js';
import { hotCorona, lineView, openField, openMap, palettes, percentile, shade, sheetTilt, sourceMap } from './corona-views.js';
import { coronaReport } from './corona-report.js';
import { encoder } from './encoder.js';
import { seeds, tracer } from './fieldlines.js';
import { write } from './font.js';
import { setup } from './setup.js';
import { blit, synoptic } from './maps.js';
import { photosphere } from './photosphere.js';
import { png } from './png.js';
import { random } from './random.js';
import { disk, magnetogram } from './render.js';

// Stage 2, the potential corona over the solar cycles: `npm run corona [-- other.json]`. Runs the photosphere of stage 1 again (the
// same config and seed give the same Sun) and computes the potential field above it: every `every` days the field on the source
// surface (the open flux, the tilt of the current sheet), and at the minima and maxima the whole volume, its field lines, the open
// field and synthetic EUV and X-ray images. Writes runs/<start>-corona/: config.json, history.json, report.html, corona.mp4 (field
// lines and the source surface over the cycles) and spin.mp4 (a turn of the star at the first maximum, field lines and EUV)
const { config, cfg, law } = setup(process.argv[2] ?? 'config.json', 'corona');
const sun = photosphere(config), { sphere, field, cycles, first, end } = sun, step = config.surface.step;
const c = corona(cfg), br = new Float64Array(c.layer), top = new Float64Array(c.layer), rng = random(cfg.seed);

const stamp = new Date(Date.now() - new Date().getTimezoneOffset() * 60000).toISOString().slice(0, 19).replace('T', '_').replaceAll(':', '-');
const dir = join('runs', `${stamp}-corona`);
mkdirSync(dir, { recursive: true });
writeFileSync(join(dir, 'config.json'), JSON.stringify(config, null, 4));

// the views: field lines out to the source surface over the magnetogram of the disk, and the hot corona out to 1.6 R
const { size, inclination, saturation } = cfg.views, wide = size / (2 * 1.05 * cfg.source), near = size / (2 * 1.6);
const background = magnetogram(disk({ size, radius: wide / size, inclination }), { saturation }), drawLines = lineView({ size, scale: wide, inclination });
const label = (image, width, text, x, y) => {
    for (let row = y - 4; row < y + 18; row++) image.fill(0, 3 * (row * width + x - 4), 3 * (row * width + x + 12 * text.length + 2));
    write(image, width, text, x, y, 2);
};
const year = t => `year ${(t / 365.25).toFixed(1)}`;

// lines from footpoints spread evenly over the photosphere (a Fibonacci lattice), for the pictures of field lines
const lattice = Array.from({ length: cfg.lines }, (_, n) => ({ theta: Math.acos(1 - (2 * n + 1) / cfg.lines), phi: (n * Math.PI * (3 - Math.sqrt(5))) % (2 * Math.PI) }));
const fieldLines = trace => lattice.map(({ theta, phi }) => trace(theta, phi));

// the potential field of the photosphere now; volume: also the whole field and a tracer through it
const solve = volume => {
    br.set(remap(field, sphere, c));
    c.solve(br);
    c.sourceSurface(top);
    if (volume) c.volume();
    return volume ? tracer(c) : null;
};

// the record every `every` days: the open flux, the tilt of the current sheet, and from the photosphere the axial dipole, the
// polar fields and the unsigned flux
const records = [], record = t => {
    const { unsigned } = sun.model.flux();
    records.push({ t, open: c.openFlux(top) * Rsun * Rsun, tilt: sheetTilt(top, c), dipole: sun.model.dipole(), north: sun.model.cap(Math.PI / 3), south: sun.model.cap(-Math.PI / 3), unsigned });
};

// the snapshots: the start and the maximum of each reported cycle, and the end
const wanted = [];
for (let n = 1; n <= config.surface.cycles.count; n++) wanted.push({ t: n * cycles.length, name: `start of cycle ${n}` }, { t: cycles.maximum(n), name: `maximum of cycle ${n}` });
wanted.push({ t: end - step, name: `start of cycle ${config.surface.cycles.count + 1}` });
const snapshots = [];

const snapshot = async (name, t, trace) => {
    const lines = fieldLines(trace), open = openField(trace, cfg.holes);
    const hot = seeds(br, c, cfg.hot.lines, cfg.hot.floor, rng).map(seed => ({ ...trace(seed.theta, seed.phi), flux: seed.flux }));
    const glow = hotCorona(hot, { size, scale: near, inclination, law, ...cfg.hot }), [euv, xray] = glow.draw(0);
    const temperatures = glow.temperatures.filter((T, n) => glow.closed[n] && T).sort((a, b) => a - b), median = temperatures[temperatures.length >> 1] ?? 0;
    const snap = {
        name, t, open: c.openFlux(top) * Rsun * Rsun, tilt: sheetTilt(top, c), share: open.share, north: open.north, south: open.south,
        temperature: { median, hot: temperatures[Math.floor(0.95 * temperatures.length)] ?? 0, loops: temperatures.length },
        heat: glow.heat, light: glow.light, restless: glow.restless,
        lines: png(size, size, drawLines(lines, background(field, sphere.sample, 0), 0)).toString('base64'),
        euv, xray, // shaded at the end, on scales common to all snapshots
        source: png(2 * size, size, sourceMap(top, c, 2 * size, size)).toString('base64'),
        holes: png(2 * size, size, openMap(open, field, sphere, 2 * size, size, saturation)).toString('base64')
    };
    snapshots.push(snap);
    return { lines, glow, euvTop: percentile(euv, 0.995) };
};

// a turn of the star with the corona of the first maximum held fixed: field lines and the EUV image side by side
const spin = async ({ lines, glow, euvTop }, t) => {
    const video = encoder(join(dir, 'spin.mp4'), 2 * size, size, 30), frame = Buffer.alloc(3 * 2 * size * size), frames = cfg.video.spin;
    const magnetic = magnetogram(disk({ size, radius: wide / size, inclination }), { saturation });
    for (let f = 0; f < frames; f++) {
        const turn = 2 * Math.PI * f / frames, [euv] = glow.draw(turn);
        blit(frame, 2 * size, drawLines(lines, magnetic(field, sphere.sample, turn), turn), size, size, 0, 0);
        blit(frame, 2 * size, shade(euv, euvTop, 3, palettes.euv), size, size, size, 0);
        label(frame, 2 * size, year(t), 12, 12);
        label(frame, 2 * size, 'field lines', 12, size - 26);
        label(frame, 2 * size, 'euv 193 like', size + 12, size - 26);
        await video.frame(frame);
    }
    await video.close();
};

// a frame of the cycle video: field lines over the disk on the left; the source surface with its neutral line and the photospheric
// synoptic map on the right
const cycleFrame = Buffer.alloc(3 * 2 * size * size);
const drawCycle = (t, trace) => {
    blit(cycleFrame, 2 * size, drawLines(fieldLines(trace), background(field, sphere.sample, 0), 0), size, size, 0, 0);
    blit(cycleFrame, 2 * size, sourceMap(top, c, size, size / 2), size, size / 2, size, 0);
    blit(cycleFrame, 2 * size, synoptic(field, sphere, size, size / 2, saturation), size, size / 2, size, size / 2);
    label(cycleFrame, 2 * size, year(t), 12, 12);
    label(cycleFrame, 2 * size, `source surface ${cfg.source} R`, size + 12, 12);
    label(cycleFrame, 2 * size, 'photosphere', size + 12, size / 2 + 12);
    return cycleFrame;
};

const cycleVideo = cfg.video && encoder(join(dir, 'corona.mp4'), 2 * size, size, 15);
const started = performance.now();
for (let t = 0; t < end; t += step) {
    sun.step(t);
    const now = t + step, n = Math.round(now / step);
    if (now < first) continue;
    const snap = wanted.length && now >= wanted[0].t, frame = cycleVideo && n % Math.round(cfg.video.every / step) === 0;
    if (!snap && !frame && n % Math.round(cfg.every / step)) continue;
    const trace = solve(snap || frame);
    if (n % Math.round(cfg.every / step) === 0) record(now);
    if (snap) {
        const { name } = wanted.shift(), kept = await snapshot(name, now, trace.trace);
        if (cfg.video && name === 'maximum of cycle 1') await spin(kept, now);
    }
    if (frame) await cycleVideo.frame(drawCycle(now, trace.trace));
    process.stdout.write(`\ryear ${(now / 365.25).toFixed(1)} of ${(end / 365.25).toFixed(0)}, ${((performance.now() - started) / 1e3).toFixed(0)} s`);
}
if (cycleVideo) await cycleVideo.close();
const seconds = (performance.now() - started) / 1e3;

// the images of the hot corona on one scale for each channel, set by the brightest snapshot, so that the minima look as faint as they are
const tops = ['euv', 'xray'].map(key => Math.max(...snapshots.map(s => percentile(s[key], 0.995))));
for (const s of snapshots) {
    s.euv = png(size, size, shade(s.euv, tops[0], 3, palettes.euv)).toString('base64');
    s.xray = png(size, size, shade(s.xray, tops[1], 3, palettes.xray)).toString('base64');
}

const history = { records, first, end, cycleLength: cycles.length, maxima: Array.from({ length: config.surface.cycles.count + 1 }, (_, n) => cycles.maximum(n)) };
writeFileSync(join(dir, 'history.json'), JSON.stringify({ ...history, snapshots: snapshots.map(({ lines, euv, xray, source, holes, ...numbers }) => numbers) }));
writeFileSync(join(dir, 'report.html'), coronaReport({ config, history, snapshots, seconds }));
console.log(`\r${records.length} coronae over ${((end - first) / 365.25).toFixed(0)} years, ${snapshots.length} in full, in ${seconds.toFixed(0)} s → ${dir}`);
