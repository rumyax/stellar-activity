import { spawn } from 'node:child_process';
import { once } from 'node:events';

// Raw RGB frames into an H.264 video through the standard input of ffmpeg, on one thread so that it takes little from the simulation.
// frame(buffer) resolves once the buffer is handed over, so it may be reused; close() waits for ffmpeg to finish
export const encoder = (output, width, height, fps) => {
    const ffmpeg = spawn('ffmpeg', [
        '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-s', `${width}x${height}`, '-r', String(fps), '-i', '-',
        '-c:v', 'libx264', '-preset', 'veryfast', '-crf', '20', '-pix_fmt', 'yuv420p', '-threads', '1', output
    ], { stdio: ['pipe', 'inherit', 'inherit'] });
    let failure = null;
    ffmpeg.on('error', error => failure = error.code === 'ENOENT' ? new Error('ffmpeg is not installed') : error);

    return {
        frame: buffer => new Promise((resolve, reject) => failure ? reject(failure) : ffmpeg.stdin.write(buffer, error => error ? reject(error) : resolve())),
        close: async () => {
            ffmpeg.stdin.end();
            const [code] = await once(ffmpeg, 'close');
            if (failure) throw failure;
            if (code) throw new Error(`ffmpeg ended with ${code}`);
        }
    };
};
