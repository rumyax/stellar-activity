import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { day } from './constants.js';
import { png } from './png.js';
import { random } from './random.js';
import { disk, whiteLight } from './render.js';
import { write } from './font.js';
import { sphereGrid } from './sphere.js';
import { spotting } from './spots.js';
import { loadStar } from './star.js';

// The check of the views (stage 0): the star turning with spots that do not change, each carried at the rotation rate of its
// latitude. The frames go to runs/<start>-spin/frames; `npm run video -- runs/<start>-spin` makes the video
const config = JSON.parse(readFileSync(process.argv[2] ?? 'config.json', 'utf8'));
const { size, radius, inclination, days, framesPerDay, grid, map: [nTheta, nPhi], spots: plan } = config.spin;
const star = loadStar(config.star.profile, config.star), sphere = sphereGrid(nTheta, nPhi), rad = Math.PI / 180;

// spots in both hemispheres within the latitudes and radii asked, their longitudes anywhere, kept as they are (no decay)
const rng = random(plan.seed), between = ([a, b]) => a + (b - a) * rng.uniform(), spots = spotting({ decay: 0 }, star);
for (let n = 0; n < plan.count; n++) {
    const latitude = (n % 2 ? -1 : 1) * between(plan.latitude) * rad, longitude = 2 * Math.PI * rng.uniform(), r = between(plan.radius) * rad;
    spots.place(latitude, longitude, r * r / 2e-6, 0); // π ρ² = 2π · 10⁻⁶ A
}

const stamp = new Date(Date.now() - new Date().getTimezoneOffset() * 60000).toISOString().slice(0, 19).replace('T', '_').replaceAll(':', '-');
const dir = join('runs', `${stamp}-spin`);
mkdirSync(join(dir, 'frames'), { recursive: true });
writeFileSync(join(dir, 'config.json'), JSON.stringify(config, null, 4));

const draw = whiteLight(disk({ size, radius, inclination }), star.Teff, { grid }), brightness = new Float32Array(sphere.cells);
const frames = Math.round(days * framesPerDay), started = performance.now();
for (let f = 0; f <= frames; f++) {
    const t = f / framesPerDay;
    spots.paint(brightness, sphere, t);
    const image = draw(brightness, sphere.sample, null, null, star.frame * t * day);
    write(image, size, `day ${t.toFixed(1)}`, 12, 12, 2);
    writeFileSync(join(dir, 'frames', `${String(f).padStart(5, '0')}.png`), png(size, size, image));
}
console.log(`${frames + 1} frames in ${((performance.now() - started) / 1e3).toFixed(1)} s → ${dir}`);
