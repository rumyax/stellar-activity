import { spawn } from 'node:child_process';
import { mkdtempSync, readFileSync, rmSync } from 'node:fs';
import { createServer } from 'node:http';
import { tmpdir } from 'node:os';
import { extname, join, normalize } from 'node:path';

// A page in headless Chrome as a worker with WebGPU (a laptop's integrated GPU, an NVIDIA card through Vulkan on a rented machine):
// a local server gives the page the files of the repository and passes messages both ways. The page asks for work at /work and
// answers at /result; call(header, arrays) hands it a task and resolves with its answer. A message is a 4-byte length, a JSON
// header, then the Float32Arrays of header.arrays (their lengths) back to back. The browser is $CHROME or google-chrome, with a
// throwaway profile (for an NVIDIA card, a wrapper that runs Chrome on a virtual X display: docs/running.md)
const encode = (header, arrays = []) => {
    const json = Buffer.from(JSON.stringify({ ...header, arrays: arrays.map(a => a.length) })), head = Buffer.alloc(4);
    head.writeUInt32LE(json.length);
    return Buffer.concat([head, json, ...arrays.map(a => Buffer.from(a.buffer, a.byteOffset, a.byteLength))]);
};
export const decode = buffer => {
    const length = buffer.readUInt32LE(0), header = JSON.parse(buffer.subarray(4, 4 + length).toString());
    let offset = 4 + length;
    const arrays = header.arrays.map(n => {
        const copy = new Float32Array(n);
        Buffer.from(copy.buffer).set(buffer.subarray(offset, offset + 4 * n));
        offset += 4 * n;
        return copy;
    });
    return { header, arrays };
};

const types = { '.html': 'text/html; charset=utf-8', '.js': 'text/javascript; charset=utf-8' };

// Chrome headless with WebGPU on `url` and the throwaway `profile`, under a watchdog shell that ends it, and removes the profile,
// as soon as this Node process is gone however it ended — a crash, a signal, even SIGKILL — or when the shell itself is told to
// stop: a browser left running without its server holds memory and the GPU for nothing. What Chrome puts among the temporary files
// goes into the profile too, or every start would leave a few folders there; and the profile is removed twice, for a process of
// Chrome's may write into it on its way out and bring it back. It exits with 127 if there is no Chrome
const watchdog = `command -v "$1" > /dev/null || exit 127
"$@" & c=$!
stop() { kill $c 2> /dev/null; wait $c 2> /dev/null; rm -rf "$PROFILE"; sleep 1; rm -rf "$PROFILE"; exit 0; }
trap stop TERM INT HUP
while kill -0 "$WATCHED" 2> /dev/null && kill -0 $c 2> /dev/null; do sleep 1; done
stop`;
export const launchChrome = (url, profile) => spawn('bash', ['-c', watchdog, 'chrome', process.env.CHROME ?? 'google-chrome', '--headless=new', '--enable-unsafe-webgpu',
    '--enable-features=Vulkan', '--use-angle=vulkan', '--no-first-run', '--disable-extensions', `--user-data-dir=${profile}`, url],
{ stdio: 'ignore', env: { ...process.env, TMPDIR: profile, WATCHED: String(process.pid), PROFILE: profile } });

export const browser = async page => {
    const root = process.cwd(), profile = mkdtempSync(join(tmpdir(), 'webgpu-'));
    let pendingWork = null, pending = null, queued = null, chrome = null, failure = null, closing = false;

    const server = createServer((request, response) => {
        if (request.url === '/work') { // the page waits here for its next task
            if (queued) { response.end(queued); queued = null; } else pendingWork = response;
            return;
        }
        if (request.url === '/result' && request.method === 'POST') {
            const chunks = [];
            request.on('data', chunk => chunks.push(chunk));
            request.on('end', () => {
                response.end('ok');
                const message = decode(Buffer.concat(chunks)), waiting = pending;
                pending = null;
                if (message.header.error) failure = new Error(`the GPU page failed: ${message.header.error}`);
                if (failure) waiting?.reject(failure); else waiting?.resolve(message);
            });
            return;
        }
        const path = normalize(join(root, decodeURIComponent(request.url.split('?')[0])));
        if (!path.startsWith(root)) { response.writeHead(403).end(); return; }
        try {
            const body = readFileSync(path);
            response.writeHead(200, { 'content-type': types[extname(path)] ?? 'application/octet-stream' }).end(body);
        } catch { response.writeHead(404).end(); }
    });
    await new Promise(resolve => server.listen(0, '127.0.0.1', resolve));
    const url = `http://127.0.0.1:${server.address().port}/${page}`;
    chrome = launchChrome(url, profile);
    // the throwaway profile goes with Chrome (the watchdog removes it too); Chrome may still be writing into it as it ends, so
    // retry and never fail over it. A Chrome that ends before it is closed fails the task it was given instead of hanging it
    chrome.on('exit', code => {
        try { rmSync(profile, { recursive: true, force: true, maxRetries: 10, retryDelay: 100 }); } catch { /* left for the system's cleaning */ }
        if (closing) return;
        failure ??= new Error(code === 127 ? 'Chrome is not installed (set $CHROME)' : `Chrome ended before it was closed (code ${code})`);
        pending?.reject(failure);
        pending = null;
        server.close();
    });

    // hands a task to the page and waits for its answer
    const call = (header, arrays) => new Promise((resolve, reject) => {
        if (failure) return reject(failure);
        pending = { resolve, reject };
        const message = encode(header, arrays);
        if (pendingWork) { pendingWork.end(message); pendingWork = null; } else queued = message;
    });

    const close = async () => {
        try { await call({ task: 'close' }); } catch { /* already gone */ }
        closing = true;
        chrome.kill();
        server.close();
    };
    return { call, close };
};
