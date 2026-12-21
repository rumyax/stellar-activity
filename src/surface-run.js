import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { day } from './constants.js';
import { encoder } from './encoder.js';
import { write } from './font.js';
import { blit, synoptic } from './maps.js';
import { photosphere } from './photosphere.js';
import { png } from './png.js';
import { disk, magnetogram, whiteLight } from './render.js';
import { sphereGrid } from './sphere.js';
import { surfaceReport } from './surface-report.js';

// Stage 1, the magnetic field of the surface over solar cycles: `npm run surface [-- other.json]`. The field starts as a dipole
// and the first cycle only spins it up; the cycles after it are reported. Writes runs/<start>-surface/: config.json, history.json
// (monthly means), report.html, and the videos cycle.mp4 (the whole run, a frame every few days) and rotation.mp4 (two rotations
// around the first maximum in the report)
const file = process.argv[2] ?? 'config.json', config = JSON.parse(readFileSync(file, 'utf8')), s = config.surface;
const sun = photosphere(config), { star, model, sphere, field, cycles, spots, first, end } = sun, step = s.step;

const stamp = new Date(Date.now() - new Date().getTimezoneOffset() * 60000).toISOString().slice(0, 19).replace('T', '_').replaceAll(':', '-');
const dir = join('runs', `${stamp}-surface`);
mkdirSync(dir, { recursive: true });
writeFileSync(join(dir, 'config.json'), JSON.stringify(config, null, 4));

// the views: white light and the magnetogram side by side over a synoptic map; spots are painted on a finer map than the field's
const { size, inclination, saturation, faculae, plage } = s.views, view = disk({ size, inclination });
const light = whiteLight(view, star.Teff, { faculae, plage }), magnetic = magnetogram(view, { saturation });
const fine = sphereGrid(4 * sphere.nTheta, 4 * sphere.nPhi), brightness = new Float32Array(fine.cells);
const label = (image, width, text, x, y) => {
    for (let row = y - 4; row < y + 18; row++) image.fill(0, 3 * (row * width + x - 4), 3 * (row * width + x + 6 * 2 * text.length + 2));
    write(image, width, text, x, y, 2);
};
const disks = (t, turn) => {
    spots.paint(brightness, fine, t);
    return [light(brightness, fine.sample, field, sphere.sample, turn), magnetic(field, sphere.sample, turn)];
};
const caption = t => `year ${(t / 365.25).toFixed(1)}`;

// a frame of the cycle video: the two disks over the synoptic map, 2 size × 2 size
const cycleFrame = Buffer.alloc(3 * 4 * size * size);
const drawCycle = t => {
    const [white, signed] = disks(t, 0);
    blit(cycleFrame, 2 * size, white, size, size, 0, 0);
    blit(cycleFrame, 2 * size, signed, size, size, size, 0);
    blit(cycleFrame, 2 * size, synoptic(field, sphere, 2 * size, size, saturation), 2 * size, size, 0, size);
    label(cycleFrame, 2 * size, caption(t), 12, 12);
    label(cycleFrame, 2 * size, 'white light', 12, size - 26);
    label(cycleFrame, 2 * size, 'magnetogram', size + 12, size - 26);
    label(cycleFrame, 2 * size, 'synoptic map', 12, size + 12);
    return cycleFrame;
};
const rotationFrame = Buffer.alloc(3 * 2 * size * size);
const drawRotation = t => {
    const [white, signed] = disks(t, star.frame * t * day);
    blit(rotationFrame, 2 * size, white, size, size, 0, 0);
    blit(rotationFrame, 2 * size, signed, size, size, size, 0);
    label(rotationFrame, 2 * size, caption(t), 12, 12);
    return rotationFrame;
};

// snapshots for the report: the start (minimum) and the maximum of each reported cycle, and the end
const wanted = [];
for (let n = 1; n <= s.cycles.count; n++) wanted.push({ t: n * cycles.length, name: `start of cycle ${n}` }, { t: cycles.maximum(n), name: `maximum of cycle ${n}` });
wanted.push({ t: end - step, name: `start of cycle ${s.cycles.count + 1}` });
const snapshots = [];

// the record: daily values binned into months, the mean field of each ring every few days for the butterfly diagram, and where
// and when the regions emerged
const month = 30.4375, months = [], butterfly = [], emerged = [];
let bin = null;
const flush = () => bin && months.push(Object.fromEntries(Object.entries(bin).map(([key, value]) => [key, key === 'm' || key === 'regions' || key === 'days' ? value : value / bin.days])));
const record = (t, regions) => {
    const { unsigned, net } = model.flux();
    const values = { north: model.cap(Math.PI / 3), south: model.cap(-Math.PI / 3), dipole: model.dipole(), unsigned, net, spots: spots.total(t) };
    const m = Math.floor(t / month);
    if (!bin || bin.m !== m) {
        flush();
        bin = { m, days: 0, regions: 0, north: 0, south: 0, dipole: 0, unsigned: 0, net: 0, spots: 0 };
    }
    bin.days++;
    bin.regions += regions;
    for (const key of Object.keys(values)) bin[key] += values[key];
};

const video = s.video, cycleVideo = video && encoder(join(dir, 'cycle.mp4'), 2 * size, 2 * size, 30);
const around = video ? [cycles.maximum(1) - video.rotation / 2, cycles.maximum(1) + video.rotation / 2] : [Infinity, Infinity];
let rotationVideo = null, rotationDone = false, regionsTotal = 0;
const started = performance.now();

for (let t = 0; t < end; t += step) {
    const born = sun.step(t), now = t + step;
    for (const region of born) emerged.push([region.day, region.latitude, region.flux, region.cycle]);
    regionsTotal += born.length;
    record(now, born.length);
    if (Math.round(now / step) % Math.round(s.butterfly / step) === 0) butterfly.push({ t: now, column: Float32Array.from(model.zonal(new Float64Array(sphere.nTheta))) });

    while (wanted.length && now >= wanted[0].t) {
        const { name } = wanted.shift(), [white, signed] = disks(now, 0);
        snapshots.push({ name, t: now, white: png(size, size, white).toString('base64'), field: png(size, size, signed).toString('base64'),
            map: png(2 * size, size, synoptic(field, sphere, 2 * size, size, saturation)).toString('base64') });
    }
    if (cycleVideo && now >= first && Math.round(now / step) % Math.round(video.every / step) === 0) await cycleVideo.frame(drawCycle(now));
    if (video && now >= around[0] && now < around[1]) {
        rotationVideo ??= encoder(join(dir, 'rotation.mp4'), 2 * size, size, 30);
        for (let k = 0; k < video.perDay * step; k++) await rotationVideo.frame(drawRotation(now + k / video.perDay));
    } else if (rotationVideo && !rotationDone && now >= around[1]) {
        await rotationVideo.close();
        rotationDone = true;
    }
    if (Math.round(now) % 365 === 0) process.stdout.write(`\ryear ${(now / 365.25).toFixed(0)} of ${(end / 365.25).toFixed(0)}, ${regionsTotal} regions, ${((performance.now() - started) / 1e3).toFixed(0)} s`);
}
flush();
if (cycleVideo) await cycleVideo.close();
const seconds = (performance.now() - started) / 1e3;

const history = { month, months, cycleLength: cycles.length, first, maxima: Array.from({ length: s.cycles.count + 1 }, (_, n) => cycles.maximum(n)) };
writeFileSync(join(dir, 'history.json'), JSON.stringify(history));
writeFileSync(join(dir, 'report.html'), surfaceReport({ config, star, history, butterfly, emerged, snapshots, sphere, seconds, regionsTotal }));
console.log(`\r${regionsTotal} regions over ${(end / 365.25).toFixed(0)} years in ${seconds.toFixed(0)} s → ${dir}`);
