import { mkdirSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { parseArgs } from 'node:util';
import { Worker, isMainThread, parentPort, workerData } from 'node:worker_threads';
import { setup } from './setup.js';
import { measure, traced } from './trac-line.js';
import { writeReport } from './trac-line-report.js';

// The check of TRAC for the prominence of stage 5f (trac-line.js), `npm run trac-line [-- config.json] [--cells 39,20] [--trac
// on,off] [--workers N]`: the field line crossing the neutral line at `apex`, on each cell size, with and without TRAC, each run
// in a worker thread (the finest first), measured every `every` seconds from −relax to `until`. Writes runs/<start>-trac-line/:
// config.json, history.json (as the runs go), then the page (trac-line-report.js)

if (isMainThread) {
    const { values: options, positionals } = parseArgs({ allowPositionals: true, options: { cells: { type: 'string' }, trac: { type: 'string' }, workers: { type: 'string' } } });
    const { config, cfg } = setup(positionals[0] ?? 'config.json', 'prominence2d', true), check = config.tracLine; // (the arcade of Xia et al.)
    const cells = options.cells ? options.cells.split(',').map(Number) : check.cells, tracs = options.trac ? options.trac.split(',').map(v => v === 'on') : check.trac;
    const workers = +(options.workers ?? check.workers ?? 1);
    const stamp = new Date(Date.now() - new Date().getTimezoneOffset() * 60000).toISOString().slice(0, 19).replace('T', '_').replaceAll(':', '-');
    const dir = join('runs', `${stamp}-trac-line`);
    mkdirSync(dir, { recursive: true });
    writeFileSync(join(dir, 'config.json'), JSON.stringify(config, null, 4));
    const runs = cells.flatMap(cell => tracs.map(trac => ({ cell, trac, history: [], steps: 0, seconds: 0, done: false }))).sort((a, b) => a.cell - b.cell);
    const write = () => writeFileSync(join(dir, 'history.json'), JSON.stringify({ apex: check.apex, runs }));
    const name = run => `${run.cell} km, TRAC ${run.trac ? 'on' : 'off'}`;
    write();
    await new Promise(resolve => {
        let next = 0, active = 0;
        const launch = () => {
            while (active < workers && next < runs.length) {
                const run = runs[next++];
                active++;
                const worker = new Worker(new URL(import.meta.url), { workerData: { cfg, apex: check.apex, cell: run.cell, trac: run.trac, every: check.every ?? 60 } });
                worker.on('message', m => {
                    if (m.output) {
                        run.history.push(m.output);
                        if (Math.round(m.output.time) % 900 === 0) console.log(`${name(run)}: t ${(m.output.time / 60).toFixed(0)} min, apex ${(m.output.apex.T / 1e6).toFixed(2)} MK ${m.output.apex.n.toExponential(2)} cm⁻³, coolest above ${cfg.prominence.above} Mm ${(m.output.coolest / 1e3).toFixed(0)} kK, condensed ${m.output.column.toExponential(2)} g cm⁻²`);
                    }
                    if (m.failed) { run.failed = m.failed; console.error(`${name(run)}: ${m.failed}`); }
                    if (m.done) { run.steps = m.steps; run.seconds = m.seconds; run.done = true; console.log(`${name(run)}: done, ${m.steps} steps in ${m.seconds.toFixed(0)} s`); }
                    write();
                });
                worker.on('error', error => { run.failed = error.message; console.error(`${name(run)}: ${error.message}`); });
                worker.on('exit', () => { active--; if (next < runs.length) launch(); else if (active === 0) resolve(); });
                console.log(`started ${name(run)}`);
            }
        };
        launch();
    });
    write();
    await writeReport(dir);
    console.log(dir);
} else {
    const { cfg, apex, cell, trac, every } = workerData, line = traced(cfg, { apex, cell, trac }), t = line.t, started = performance.now();
    let steps = 0, heated = false;
    parentPort.postMessage({ output: measure(line, cfg) });
    for (let k = 1; -cfg.relax + k * every <= cfg.until + 1e-9; k++) {
        const target = -cfg.relax + k * every;
        while (t.time < target - 1e-9) {
            t.step(heated ? target - t.time : Math.min(target - t.time, -t.time)); // (a step ends at t = 0, where the feet are heated from)
            steps++;
            if (!heated && t.time >= -1e-9) { for (let i = 0; i < line.n; i++) line.heating[i] = line.base[i] + line.feet[i]; heated = true; }
        }
        const output = measure(line, cfg);
        parentPort.postMessage({ output });
        if (!Number.isFinite(output.apex.T) || !Number.isFinite(output.column)) { parentPort.postMessage({ failed: `non-finite at ${t.time.toFixed(1)} s` }); break; }
    }
    parentPort.postMessage({ done: true, steps, seconds: (performance.now() - started) / 1e3 });
}
