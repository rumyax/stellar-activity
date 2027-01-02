# Running

## Commands and how long they take

Measured on the development machine, an Intel i3-N300 laptop (8 efficiency cores, integrated Intel UHD graphics) with 7.5 GB of
memory, while other simulations held seven of the cores.

| Command | What | Time |
|---|---|---|
| `npm run star` | the page of the star: `runs/<start>-star/report.html` | under a second |
| `npm run spin` | 217 frames of the turning Sun with fixed spots, 54 days (2 rotations) | 11 s |
| `npm run video -- runs/<start>-spin` | the frames into `video.mp4` with ffmpeg (two threads) | a few seconds |
| `npm run checks` | the checks of the surface transport (harmonics, rotation, flux, convergence), of the potential field, of magnetofriction (A, divergence, a held potential field, the helicity kept, the hyperdiffusion, twist and chirality, a region that comes up, the shear of the flows, the rope finder), of the threads (rest, scaling laws, a condensing dip, what cool gas put into a dip gains or loses, streams up a foot, two cold streams meeting in one cell), of the law of heating (lines that stand in their steady states, 38 measured loops, what it leaves in an arcade, the coronae that it gives an arcade, a flare and an eruption), of GOES's channels and of the MHD core (the standard tests, gravity, radiation, conduction, resistivity varying in space, GEM in a closed box, an atmosphere tied to a photosphere and open above, flows meeting in one cold cell, the heat of plasma in a strong field, what the grid takes from flux ropes, the edge of a rope, arcades and waves at a wall that the field is tied to, the balance of ropes with a sharp and a smooth edge, clumps far denser than what they fly through, coronae on a transition region taken by its integral) | 9 min with the machine free, without the checks of the cool gas added on 31 December 2026; 17–25 beside other runs; then those of the shell, next row |
| `npm run checks:shell [-- rest,flow,…]` | the checks of the core in a spherical shell, which `npm run checks` runs after the others, or some of their parts: an atmosphere at rest, flows and blasts over the poles, a turning frame, the winds of Parker and of Weber & Davis, the potential field on the shell, the lines of the field and the heat left along them, conduction beside a pole, the checkerboard, an open tube and a slanted loop on the foot of the corona, a wind with conduction, light scattered by electrons (parts: rest, flow, poles, wind, field, heat, teeth, tube, conduction, light) | 3 min beside other runs |
| `npm run checks:gpu` | the corona of stage 3 and the MHD core on the GPU against the JS ones: Brio–Wu, Orszag–Tang on 128², the field loop, the Alfvén wave on up to 64³, the atmosphere, radiation, conduction, a static low-β corona under 128 stages of conduction, resistivity, GEM on 128 × 64, reconnection at a fixed spot of resistivity, a small flare, one by the anomalous resistivity alone, one with that of thin sheets on columns that widen, TRAC along a column, an open top, a small prominence, a channel with a stream poured into it, flows meeting in one cold cell, the heat of plasma in a strong field, dense clumps, the floors at work, a 3D box with all of the physics, one heated cell by cell, two runs repeated to the last bit, a corona on a transition region taken by its integral, in 3D, under a burst and for half a day in a plane, a wind in a shell over both poles, the corona of a whole star with the heat of its lines, a wind through a dipole | 7 min with the machine free, ~12 beside other runs (Orszag–Tang: 1–2 s on the GPU, 40–120 s in JS) |
| `npm run surface` | 33 years of the surface (one cycle of spin-up and two reported) with both videos | 3 min |
| the same without videos (`"video": null`) on a 128 × 256 grid | for trying parameters | 25 s |
| `npm run corona` | the photosphere again and its potential corona over the two reported cycles, both videos | 10 min beside other runs, about a tenth of them for the states of 31,000 loops; ~450 MB at the peak |
| the same with a coarse corona (`[24, 80, 256]`), the surface at 128 × 256, one cycle, no videos | for trying parameters | 100 s, most of them for the states of the loops |
| `npm run friction` | the photosphere again, then five years of the corona with currents on the GPU (32 × 96 × 256 cells, 934 steps a day) from the minimum through the maximum of cycle 1, a search for ropes every day, a frame every 6 days | 10 h (20 s a day, measured over 44 days) |
| the same for a year (`"years": 1`) | | 2 h |
| the same on 24 × 64 × 128 cells for a year and a half | for trying parameters | 22 min |
| `npm run prominence [-- --thrown \| --none \| --published]` | the plasma along 60 field lines through the dips of the filaments of the newest magnetofriction run, a day each, on 4 threads, heated by the one law of all links, with cool gas in the dips from the start, thrown up one foot in streams, or none; or heated as Luna et al. (2012) have it | by estimate 2.5 h beside other runs; with `--published` by estimate some 4.5 |
| `node src/prominence-report.js runs/<start>-prominence` | the page and the video of a prominence run again from its files | ~1 min |
| `npm run gem` | the GEM reconnection challenge on the GPU: η = 0.005 on 256 × 128, 512 × 256 and 1024 × 512, then η = 0, 0.0025, 0.01, 0.02 on 512 × 256 and three runs with the resistivity of thin sheets on 256 × 128 and 512 × 256, each to t = 40 Ω_i⁻¹, and the page | 19 min on the integrated GPU with nothing else on it (1024 × 512: 9 min; 140–165 ns a cell-step) |
| `node src/gem-report.js runs/<start>-gem` | the page of a GEM run again from its files | under a second |
| `npm run flare` | the standard flare in 2.5D on the GPU, in the corona that the law of heating gives it: 512 × 754 cells over 100 × 300 Mm for 150 s, a measure and a picture every 5 s, the state every 20 s, then the page and the video | 2 h 20 min to 100 s on the integrated GPU, beside other runs on the CPU (21 000 steps of 123 stages of conduction on average); on to 150 s by estimate four to five hours more at the least, for by 100 s the step is down to 1.5 ms and still falling |
| `npm run flare -- --published` | the same in the corona of Ruan et al. (2020) | 37 min (8300 steps of 109 stages on average; the relaxation of the column first, seconds) |
| `npm run flare -- --resume runs/<start>-flare [--until s] [--every s]` | a flare run carried on from its last snapshot (or a stretch of it looked into closely) | |
| `node src/flare-report.js runs/<start>-flare` | the page and the video of a flare run again from its files | under a minute |
| `npm run prominence2d [-- --thrown \| --none]` | a filament channel in 2.5D on the GPU under the law of heating, with cool gas in its dips from the start, thrown up one side in streams, or none: 256 × 160 cells over 100 × 50 Mm for 12 hours, a measure and a picture every 5 minutes, the state every hour, then the page and the video | 43 min on the integrated GPU, nothing else on it but other runs on the CPU (317 000 steps of 8 stages of conduction on average), 65 with the streams (381 000 of 9), 36 with none (268 000 of 10) |
| `npm run prominence2d -- --published` | the arcade of Xia et al. (2012): 384 × 256 cells over 60 × 40 Mm, an hour of relaxing, then 150 minutes of heating at the feet, a measure and a picture every minute, the state every 10 minutes | 22 min on the integrated GPU with little else on it (55 200 steps of 19 stages on average) |
| `npm run prominence2d -- --resume runs/<start>-prominence2d [--until s] [--every s]` | a prominence run carried on from its last snapshot | |
| `node src/prominence2d-report.js runs/<start>-prominence2d` | the page and the video of a prominence run again from its files | under a minute |
| `npm run trac-line -- --cells 39 --workers 1` | the check of TRAC: the field line of the prominence's arcade through 20 Mm in 1D on cells of 39 km, with and without TRAC, one after the other | 9 min (4.5 min a run) |
| `npm run trac-line` | the same on 39, 20, 10 and 5 km (`tracLine` in config.json) | a run on n km takes ~(39/n)² × 4.5 min on a core: ~5.5 h on 5 km |
| `npm run rope` | when a flux rope lets go: the threshold of one rope of `rope` in config.json by halves, five ropes on 0.5 million cells one after another on the GPU, then the page | 29 min on the integrated GPU (2–12 min a rope, 117 ms a step) |
| `node src/rope-report.js runs/<start>-rope` | the page of these ropes again from its files | under a second |
| `npm run eruption` | the eruption of a flux rope in 3D on the GPU (`eruption` in config.json, 74 × 82 × 84 cells of 3 Mm), in the corona that the law of heating gives it: 30 s of settling under friction and 10 minutes of the eruption; the measures, the lines of the field and the density and temperature of the box every 10 s, the state every 100 s, then the page and the video | 1.6 h on the integrated GPU, nothing else on it but other runs on the CPU, the page and the video included: a few minutes for the states of the lines that it starts from, 92 for 22 700 steps of 12 stages of conduction on average |
| `npm run eruption -- --resume runs/<start>-eruption [--until s] [--every s]` | an eruption carried on from its last snapshot | |
| `node src/eruption-report.js runs/<start>-eruption` | the page and the video of an eruption again from its files | a few minutes |
| `npm run globe` | the corona of the whole star at a minimum and its wind on the GPU (`globe` in config.json): the photosphere up to the day, a minute; then the star that is the same around its axis, 80 × 64 cells, for 160 hours of its time under the law of heating and as long under another law; then the one under the law in 3D, 80 × 64 × 128 cells, for 48 hours more; the measures and the state every 4 hours, then the page | some 6½ h on the integrated GPU, 20 min of them for the two stars that are the same around their axis |
| `npm run globe -- --resume runs/<start>-globe` | a run of the star carried on from its last saved state | |
| `npm run globe -- --rings` | the two stars that are the same around their axis with rings of small-scale field on the map (`rings`) | some 30 min |
| `npm run globe -- other.json`, a copy of `config.json` with `"longitude": 1` in `globe.cells` | only the two stars that are the same around their axis | some 20 min |
| `node src/globe-report.js runs/<start>-globe` | the page of such a run again from its files | under a second |
| `npm run compare -- runs/<a> runs/<b>` | magnetofriction runs side by side: the hemispheric rule of the channels (all, strong, polar crowns) and the filaments, the free energy, the open flux, the wind and its bursts, the ropes that let go, by half-years; the polar crowns by phase of the cycle; the channels by latitude and by how their inversion lines run; of several runs the mean and the scatter | under a second |
| `npm run bench` | one 64³ MHD box on one thread, 6 timed steps | ~10 s |
| `npm run bench:gpu` | the same box on the GPU in headless Chrome, 30 timed steps | ~5 s |

Any file of the shape of `config.json` can be passed: `npm run spin -- other.json`.

## On a small machine

The defaults are sized for the development machine, a laptop with 8 slow cores and 7.5 GB that often runs other simulations at the
same time: runs keep to few threads, and memory is tight (~0.6–2 GB free next to the other work). The integrated GPU is idle while
the CPU works, which makes it the natural place for the heavy kernels; it takes its memory from the same 7.5 GB.

## The benchmarks

```
npm run bench -- --size 64 --steps 6 [--float32] [--threads N]
npm run bench:gpu -- --size 64 --steps 30 [--json]
```

With `--threads N` every thread runs a box of its own, as a domain split without its exchanges would; the total shows what the
clock and the memory of the chip allow. Not measured yet with all cores, because the machine has not been free. Results so far
(64³, December 2026):

| | per cell-step | million cell-steps/s |
|---|---|---|
| JS, one thread, float64 (float32 the same) | 2.9 µs | 0.35 |
| C, gcc -O3 -march=native, one thread (a quick port for this comparison, not in the repository) | 2.1 µs; 1.4 µs with -ffast-math | 0.48; 0.71 |
| integrated GPU, WebGPU, float32 | 57 ns | 17.5 |
| rented RTX 4090, WebGPU, float32 (128³) | 0.5 ns | 2000 |

The GPU run needs Chrome (`$CHROME`, else `google-chrome`) with Vulkan: on the development machine Mesa's driver for the Intel
GPU, Vulkan 1.4. It uses a temporary profile, never your own. The same goes for `npm run friction` with `"device": "gpu"`; with
`"device": "cpu"` it runs the reference code on one thread, ~30 times slower.

## On a rented NVIDIA GPU

The same code runs on a rented card through NVIDIA's Vulkan. Tried on RunPod in December 2026: an RTX 4090 ($0.89 an hour in the
Secure Cloud), the image `runpod/pytorch:3.1.0-cu1320-torch2150-ubuntu2404` (Ubuntu 24.04, driver 595; its CUDA is not used) with
`NVIDIA_DRIVER_CAPABILITIES=all` in the environment, so that the container gets the driver's Vulkan, and port 22 for ssh and scp.

Headless Chrome finds no GPU there: its headless mode needs the Vulkan extension `VK_EXT_headless_surface`, which NVIDIA's driver
lacks (Mesa's has it), and WebGPU then falls back without a word to SwiftShader on the CPU. The first line of a run (`GPU: …`) and
`npm run bench:gpu` name the adapter: `nvidia / lovelace` is right, `google / swiftshader` is not. Chrome in a window on a virtual
X display does work, so `$CHROME` points to a wrapper (`--no-sandbox` because the container runs as root):

```sh
apt-get install -y ./google-chrome-stable_current_amd64.deb ffmpeg xvfb    # Chrome from dl.google.com; Node 22+ from nodejs.org
cat > /usr/local/bin/chrome-pod <<'EOF'
#!/bin/sh
# Chrome for WebGPU on an NVIDIA card: in a window on the virtual X display :99, as NVIDIA's Vulkan has no headless surface
export DISPLAY=:99
pgrep -x Xvfb >/dev/null || { (Xvfb :99 -screen 0 1280x1024x24 -nolisten tcp >/dev/null 2>&1 &); sleep 1; }
for a; do shift; [ "$a" = "--headless=new" ] || set -- "$@" "$a"; done
exec google-chrome --no-sandbox --disable-dev-shm-usage --ignore-gpu-blocklist --no-default-browser-check --ozone-platform=x11 "$@"
EOF
chmod +x /usr/local/bin/chrome-pod
CHROME=/usr/local/bin/chrome-pod npm run bench:gpu
CHROME=/usr/local/bin/chrome-pod npm run friction -- config-full.json    # config.json with "grid": [48, 160, 512] in friction
```

Measured there: the MHD box above at 0.5 ns per cell-step, 115 times the integrated GPU. Magnetofriction keeps the card waiting: with a
search for ropes and the books of the energy every day Node works about as long as the card. Five years took 1.6 hours on 32 × 96 × 256
cells, six runs side by side, and up to 2.1 with nine; 33 years on 24 × 64 × 128 cells (`"losses": null`, `"lines": 60`, `"every": 6`
and `"keep": 1` in `ropes`, the surface on 128 × 256) 2 hours, eight runs at a time. On the grid of stage 2, 48 × 160 × 512 (2777 steps
a day), five years took 8.9 hours, more than half of them beside up to eight other runs. With the card to itself a day took 15 s, 4 of
them for the books of the energy, which makes 7.7 hours (from day 573 of that run on the books were thinned by hand to every fourth day;
there is no setting for it). All the runs of 27 and 28 December 2026, 21 of magnetofriction and the 120 lines of stage 4, took one card
9.4 hours, $8.44. (By the lighter scheme used until then, without the search and the books, five years took 11 minutes on 32 × 96 × 256
cells and 76 on 48 × 160 × 512.) `npm run checks:gpu` holds the card to the CPU code there as well.

The flares, the ropes and the eruptions below are by quartics, on one RTX 4090 that they mostly shared: 7 eruptions, 44 ropes and
some 40 flares, most of these on 256² and 512² and eight by lines for comparison, took 7.3 hours of it in all, $6.53. Side by side
a unit of time costs a fifth to a quarter more than it did by lines ([architecture.md](architecture.md)).

The flare on 2048² cells, reconnected by the grid as it was up to commit 86e85a2 (its `config.json` with `"cells": [2048,
2048]`, `"every": 2.5`, `"save": 8` in `flare`; 2048 × 2422 with the rows above 100 Mm, a state of 320 MB) took 5 hours, the
first 1.6 of them beside other runs: 134 000 steps of 126 RKL2 stages on average (TRAC on), 109 ms a step with the card to
itself, so some 4 hours by itself, $3.6. Once the loops pass 25 MK conduction in the thin hot gas beside the sheet holds the
step at 0.5–1 ms with 128 stages. The same on 1024² took 30–40 minutes beside others, on 512² 6 minutes. With saturated
conduction the hot plasma takes three times the steps. Copy back `config.json`, `history.json`, `frames.bin` (190 MB),
`report.html`, `flare.mp4` and, to carry the run on later, `state.bin` and `state.json`. More stages a step (256) did not pay:
the run broke under the evaporation.

The arcade of Xia et al. on 1536 × 1024 cells, by lines (`--published`, `config.json` with `"cells": [1536, 1024]` in
`published.prominence2d`; the state is 100 MB): two runs side by side, with and without TRAC (`"trac": false`), took ~2 hours each with
the card shared — 390 000 and 432 000 steps of ~32 RKL2 stages, ~30 s of the card a simulated minute each — and 768 × 512 beside them 18
minutes; the pod ran 2.3 hours with two restarts from snapshots (a measure mended), $2.05. Copy back `config.json`, `history.json`,
`frames.bin` (250 MB), `report.html`, `prominence2d.mp4` and the two states.

The ropes and the eruption of stage 5g, beside up to six other runs: 31 ropes with `"cell": 0.03125` in `rope` (2.3 million cells;
the cases of the readme with `"within": 0.0125`), 3000–11 900 steps in 1.5–10 minutes each; the eruption on 186 × 212 × 187 cells
(`"cells": { "rope": 1, "low": 0.3, "wide": 50, "long": 65, "high": 110, "deep": 5, "growth": 0.05 }` in `eruption`), 33 000 steps
of 30 RKL2 stages on average in 2.9 hours (by lines 55 000 steps of 16, 57 minutes); the same on 98 × 112 × 107 (`"rope": 2,
"low": 0.4`) 19 minutes, on the default 74 × 82 × 84 7 minutes, 11 with its page and video. By the conduction mended on 26
December 2026 and with little else on the card the first took 52 minutes (33 700 steps of 31 stages), the second 7.4 and variants
of the default 3; with their pages and videos all four took an hour of the card, $0.91. With the tied wall mended on 27 December
2026 42 ropes, 38 on 2.3 million cells and the others on 1.2 million, each followed for up to 160 Alfvén times, and beside them
the eruption, the flare and the prominence of config.json took an hour and a half, up to ten runs at a time, $1.35. Copy back the
run's directory: `state.bin` (260 MB) and `state.json`, `frames/` (190 MB), `ends/`, the small files; the page and the video can
be drawn afterwards on the laptop, `node src/eruption-report.js runs/<start>-eruption` (under 20 minutes for this grid). Two runs
started in the same second share a directory, so start them a few seconds apart.

## On a rented CPU machine

Stage 4 is work for cores, a line a thread, with nothing for a GPU. Tried on RunPod in December 2026: a CPU pod `cpu5c` with 32
vCPUs and 64 GB ($0.035 per vCPU and hour, $1.12 an hour, EUR-IS-1), the image `runpod/base:3.1.0-ubuntu2404` (ffmpeg already
there), port 22 for ssh and scp, Node 24 from nodejs.org. The run needs the stage-3 run it reads (`config.json` and `state.bin`)
under `runs/`, and `"workers": 32`. 120 lines of ~430 Mm for 24 hours took 55 minutes ($1.10): about 14 minutes a line on a vCPU,
twice a laptop core, since two vCPUs share a core.

The check of TRAC for stage 5f (`npm run trac-line`) is the same kind of work, a run a thread. Six runs (20, 10 and 5 km with and
without TRAC) side by side on a `cpu3c` pod of 16 vCPUs ($0.48 an hour, US-CA-2, its host busy with others) took 15–21 minutes on
20 km, 61–69 on 10 km and 4.8–5.0 hours on 5 km; the run on 2.5 km had a `cpu5c` pod of 2 vCPUs to itself ($0.07 an hour) and was
stopped after 6.8 hours at 86 minutes, past its condensation at 72; about $3 in all. Only `src`, `package.json` and `config.json`
go up, and Node from nodejs.org on the image `runpod/base:3.1.0-ubuntu2404`.

