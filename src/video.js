import { existsSync } from 'node:fs';
import { spawn } from 'node:child_process';
import { once } from 'node:events';
import { join } from 'node:path';
import { parseArgs } from 'node:util';

// the frames of a run into a video with ffmpeg, on two threads so that it takes little from other work
const usage = 'npm run video -- <runs/...> [--fps 30] [--output video.mp4]';

const { values, positionals: [run] } = parseArgs({
    allowPositionals: true,
    options: {
        fps: { type: 'string', default: '30' },
        output: { type: 'string' }
    }
});

const fps = Number(values.fps);

if (!run || !(fps > 0) || !existsSync(join(run, 'frames', '00000.png'))) {
    console.error(usage);
    process.exit(1);
}

const output = values.output ?? join(run, 'video.mp4');

const ffmpeg = spawn('ffmpeg', [
    '-y', '-loglevel', 'error', '-framerate', String(fps), '-i', join(run, 'frames', '%05d.png'),
    '-c:v', 'libx264', '-preset', 'veryfast', '-crf', '18', '-pix_fmt', 'yuv420p', '-threads', '2', output
], { stdio: 'inherit' });

ffmpeg.on('error', error => {
    console.error(error.code === 'ENOENT' ? 'ffmpeg is not installed' : error);
    process.exit(1);
});

const [code] = await once(ffmpeg, 'close');
if (code) process.exit(code);
console.log(`→ ${output}`);
