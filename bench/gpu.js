import { mkdtempSync, readFileSync, rmSync } from 'node:fs';
import { createServer } from 'node:http';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { parseArgs } from 'node:util';
import { launchChrome } from '../src/browser.js';

// The MHD yardstick on the GPU: `npm run bench:gpu [-- --size 64 --steps 30 --json]` serves bench/gpu.html on a free local port, opens it
// in headless Chrome with WebGPU on and a throwaway profile (under browser.js's watchdog, so it never outlives this process), and
// prints what the page reports. The browser is $CHROME or google-chrome
const { values } = parseArgs({ options: { size: { type: 'string', default: '64' }, steps: { type: 'string', default: '30' }, json: { type: 'boolean', default: false } } });
const page = readFileSync(new URL('./gpu.html', import.meta.url));
const profile = mkdtempSync(join(tmpdir(), 'webgpu-bench-'));
let chrome;

const finish = code => {
    chrome?.kill();
    server.close();
    process.exitCode = code;
};

const server = createServer((request, response) => {
    if (request.method === 'POST' && request.url === '/result') {
        let body = '';
        request.on('data', chunk => body += chunk);
        request.on('end', () => {
            response.end('ok');
            const result = JSON.parse(body);
            if (values.json) console.log(JSON.stringify(result));
            else console.log(result.error ? `failed: ${result.error}` : `${result.adapter}: ${result.size}³ float32, ${result.nsPerCellStep} ns per cell-step, ` +
                `${result.millionCellStepsPerSecond} million cell-steps/s; mass drift ${result.massDrift.toExponential(1)}, finite ${result.finite}` +
                (result.errors.length ? `; errors: ${result.errors.join('; ')}` : ''));
            finish(result.error ? 1 : 0);
        });
        return;
    }
    response.writeHead(200, { 'content-type': 'text/html; charset=utf-8' });
    response.end(page);
});

server.listen(0, '127.0.0.1', () => {
    const url = `http://127.0.0.1:${server.address().port}/?size=${values.size}&steps=${values.steps}`;
    chrome = launchChrome(url, profile);
    chrome.on('exit', code => {
        try { rmSync(profile, { recursive: true, force: true, maxRetries: 10, retryDelay: 100 }); } catch { /* left for the system's cleaning */ }
        if (code === 127) { console.error('Chrome is not installed (set $CHROME)'); finish(1); }
    });
    setTimeout(() => {
        console.error('no answer from the page in 3 minutes');
        finish(1);
    }, 180000).unref();
});
