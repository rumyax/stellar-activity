import { readFileSync } from 'node:fs';
import { k, mp } from './constants.js';
import { spread, steadyLine } from './steady.js';

// Where a prominence has its gas from (stages 4 and 5f). Under the one law of heating nearly all the lines through the dips of filament
// channels stand in a steady state, hot and thin, and nothing condenses along them. But under the same heat such a line can hold cool gas:
// what has once come to lie in its dip stays cool, gains or loses by the day less than it weighs, and stays there where the slopes of the
// dip hold it against the side on which the corona presses harder. On the Sun it may be brought there (a few prominences were seen to
// condense instead): lifted with the field when a dip forms low down over an inversion line where flux cancels, cold already or as dense
// gas of the low corona that cools on the way, or thrown up cold at a foot beside which new flux comes up or old flux cancels.
//
// `lifted`: a column of cool gas (g cm⁻² along the line) in the dip from the start. `thrown`: streams of it up one foot, as they were
// measured at a filament while it grew (data/filaments), at random times.

// the places of a tube of threads.js: its deepest dip (its cell and its depth, cm) or, without one, its top; and the foot
// from which the way to it is the lower one: { at, depth, side: 0 or 1, over: the highest point on that way (cm) }
export const lowest = ({ height, s, L }) => {
    const n = s.length, left = new Float64Array(n), right = new Float64Array(n);
    for (let i = 0, top = -Infinity; i < n; i++) left[i] = top = Math.max(top, height[i]);
    for (let i = n - 1, top = -Infinity; i >= 0; i--) right[i] = top = Math.max(top, height[i]);
    let at = 0, depth = 0;
    for (let i = 1; i < n - 1; i++) { const d = Math.min(left[i - 1], right[i + 1]) - height[i]; if (d > depth) { depth = d; at = i; } }
    if (!(depth > 1.5e6)) { // (the cells lie on chords between the points of a line, which sag under its arc by some 6 km, on coarser grids of stage 3 by up to 15)
        at = depth = 0;
        for (let i = 1; i < n; i++) if (height[i] > height[at] || (height[i] === height[at] && Math.abs(s[i] - L / 2) < Math.abs(s[at] - L / 2))) at = i;
    }
    const side = left[at] <= right[at] ? 0 : 1;
    return { at, depth, side, over: side ? right[at] : left[at] };
};

// the runs of cells under `cool` along a line that touch neither of its ends, the chromospheres: [{ from, to, first, last }], the cells
// from..to−1 and, with the edges of the run, first..last−1: the gas under `warm` on either side, over which TRAC (thread.js) spreads some
// 3·10⁻⁶ g cm⁻² of a thread, 8·10⁻⁶ at most, that on the Sun lie in a transition region of next to no weight. Where the gas between two runs, or between one and a
// foot, is nowhere so warm, the hottest cell parts them
export const pieces = (T, cool, warm) => {
    const runs = [], n = T.length;
    for (let i = 0; i < n; i++) if (T[i] < cool) { let to = i; while (to < n && T[to] < cool) to++; runs.push({ from: i, to, first: i, last: to }); i = to; }
    for (let q = 1; q < runs.length; q++) {
        const left = runs[q - 1], right = runs[q];
        let top = left.to;
        for (let i = top; i < right.from; i++) if (T[i] > T[top]) top = i;
        while (left.last < top && T[left.last] < warm) left.last++;
        while (right.first > top && T[right.first - 1] < warm) right.first--;
    }
    return runs.filter(({ from, to }) => from > 0 && to < n);
};

// puts the column (g cm⁻²) of gas at the temperature T into a thread (thread.js) about its cell `at`, at the pressure that is there
export const lift = (thread, ds, at, column, T) => {
    thread.primitives();
    const { n, rho, velocity, pressure, cold } = thread, dense = pressure[at] * mp / (2 * k * T), cells = Math.max(1, Math.round(column / dense / ds)), first = Math.max(0, at - (cells >> 1));
    const density = Float64Array.from(rho, r => r / mp), warm = Float64Array.from(thread.T), speed = Float64Array.from(velocity), marks = Float64Array.from(cold), more = column / (dense * ds) / pressure.subarray(first, first + cells).reduce((sum, p) => sum + p / pressure[at], 0); // (more: what rounding to whole cells, and a pressure that is not the same all along them, take or add)
    for (let i = first; i < Math.min(n, first + cells); i++) { density[i] = more * pressure[i] / (2 * k * T); warm[i] = T; speed[i] = 0; marks[i] = 1; }
    thread.set(density, warm, speed);
    cold.set(marks);
};

// What becomes of a thread of that column in the dip of a tube (its cell `at`), by the corona on either side. Each side is a line between a
// foot and the thread, whose edge is a transition region as that of a foot is, and the flow of its steady state (steady.js) ends in the
// thread or comes out of it. What one side presses more than the other pushes the thread up the slope, until its weight along the line
// holds it or it goes over the rim. → { rests: the cell where it comes to lie, null if nowhere; gain (g cm⁻² s⁻¹) and pressure (dyn cm⁻²)
// there, or in the dip; steady: whether both sides have such a state }
export const exchange = ({ ds, s, L, height, field, gravity, heating, start }, at, column, T) => {
    const corona = [...s.keys()].filter(i => s[i] >= 0 && s[i] <= L);
    let pressure = start.pressure;
    const about = c => {
        let sides = [], half = 0;
        for (let round = 0; round < 3; round++) { // (the pressure there sets how long the thread is)
            half = column / (pressure * mp / (2 * k * T)) / 2;
            sides = [corona.filter(i => s[i] <= s[c] - half), corona.filter(i => s[i] >= s[c] + half)].map(own => {
                if (own.length < 8) return null;
                const { s: way, arrays: [B, z, H] } = spread(own.map(i => s[i] - s[own[0]]), [own.map(i => field[i]), own.map(i => Math.max(height[i], 0)), own.map(i => heating[i])], 200);
                return steadyLine({ s: way, B, z, H });
            });
            if (sides.includes(null)) return null;
            pressure = (sides[0].p.at(-1) + sides[1].p[0]) / 2;
        }
        const wide = Math.max(1, Math.round(half / ds)), under = gravity.subarray(Math.max(0, c - wide), c + wide + 1);
        return { gain: (sides[0].flow - sides[1].flow) * field[c], steady: sides.every(side => side.steady), pressure, push: sides[0].p.at(-1) - sides[1].p[0] + column * under.reduce((sum, g) => sum + g, 0) / under.length };
    }, here = about(at);
    if (!here) return { rests: null, gain: null, steady: false, pressure };
    const way = here.push > 0 ? 1 : -1;
    let rim = at; // the highest point that way before the line goes down for good (0.2 Mm: a wiggle is no rim)
    for (let i = at; i > 0 && i < s.length - 1 && height[i] > height[rim] - 2e7; i += way) if (height[i] > height[rim]) rim = i;
    for (let c = at, last = here, step = Math.max(1, Math.round(Math.abs(rim - at) / 12)); (rim - c - way * step) * way >= 0;) {
        const there = about(c += way * step);
        if (!there) break;
        if (there.push * way <= 0) { const back = there.push / (there.push - last.push); return { rests: Math.round(c - back * way * step), gain: there.gain + back * (last.gain - there.gain), steady: there.steady && last.steady, pressure: there.pressure }; } // (between the two places)
        last = there;
    }
    return { ...here, rests: null };
};

// the streams that come up a foot within `hours`: drawn from those measured, as often as they were, at random times ({ uniform }) →
// { density (g cm⁻³), events: [{ time, lasts (s), speed (cm/s), wide (cm) }] }
export const streams = (file, hours, rng) => {
    const { injections, hours: seen, density } = JSON.parse(readFileSync(file)), pause = seen * 3600 / injections.length, events = [];
    for (let time = 0; ;) {
        time -= Math.log(1 - rng.uniform()) * pause;
        if (time > hours * 3600) return { density: density * mp, events };
        const [wide, speed, lasts] = injections[Math.min(injections.length - 1, Math.floor(rng.uniform() * injections.length))];
        events.push({ time, lasts, speed: speed * 1e5, wide: wide * 1e8 });
    }
};

// what they bring between two times into the cells `into` over the foot: gas of the temperature T, `way` 1 up from the first foot, −1 from
// the last, on `area` of it. Returns the column brought (g cm⁻² of the foot)
export const pour = (thread, { density, events }, from, to, { into, way, area, T }) => {
    let brought = 0;
    for (const { time, lasts, speed } of events) {
        const on = Math.min(to, time + lasts) - Math.max(from, time);
        if (!(on > 0)) continue;
        const column = density * speed * on;
        brought += column;
        for (const i of into) {
            const more = column * area / into.length / thread.volume[i], before = thread.rho[i];
            thread.rho[i] += more;
            thread.mom[i] += way * more * speed;
            thread.energy[i] += more * (0.5 * speed ** 2 + 3 * k * T / mp);
            thread.cold[i] = (thread.cold[i] * before + more) / thread.rho[i];
        }
    }
    return brought;
};
