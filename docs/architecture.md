# Architecture

Node 22+, ES modules, no dependencies. Physics in cgs inside; solar units, Mm and days at the edges (reports, labels).

## Modules

```
scripts        star-report.js        spin.js ──► runs/<start>-spin/frames ──► video.js (ffmpeg)
                 │      │              │   │
                 │      └── render.js ◄┘   └── sphere.js, random.js, spots.js
                 │           └ colors.js, maps.js, font.js, png.js
               star.js ◄── data/sun/profile-4.57.json (a 1D solar model)
                 └ constants.js

               surface-run.js ──┬─ photosphere.js ── surface.js (fft.js, sphere.js), erf.js     checks.js ── surface.js, corona.js,
               corona-run.js ───┤                 ── emergence.js (random.js), spots.js, star.js    friction.js, births.js, shear.js,
               friction-run.js ─┘                                                               ropes.js, thread.js, mhd.js, gem.js, rope.js
                 │   (surface-run)  render.js, maps.js ──► encoder.js (ffmpeg) ──► cycle.mp4, rotation.mp4
                 │   (corona-run)   corona.js (eigen.js, fft.js), fieldlines.js, corona-views.js (blur.js) ──► corona.mp4, spin.mp4
                 │   (friction-run) friction.js on the CPU, or browser.js ── friction-gpu.html, friction-gpu.js (WGSL, headless
                 │                  Chrome); births.js (erf.js, random.js), shear.js, ropes.js, filaments.js, friction-views.js
                 │                  ──► friction.mp4, state.bin, ropes.jsonl, state-<call>.bin, losses.bin
                 └── surface-report.js, corona-report.js, friction-report.js ──► report.html; history.json
               the heating of all of them: setup.js (config.json) ── heating.js
                 corona-views.js, threads.js, flare.js ── steady.js ── transition.js ── thread.js (Λ)
                 prominence2d.js, eruption.js ── atmosphere.js ── feet.js, steady.js
                 checks.js ── steady.js ◄── data/loops/xie2017.json (38 measured loops)
               prominence-run.js ── threads.js (a friction run's state.bin: corona.js, friction.js, filaments.js, fieldlines.js)
                 │   ── worker threads: prominence-worker.js ── thread.js ──► history.json, pictures.bin, final.bin
                 │   ── supply.js (steady.js) ◄── data/filaments/sun2023.json (53 measured streams of cool gas)
                 └── prominence-report.js, prominence-views.js ──► report.html, prominence.mp4
               gem-run.js ── gem.js ── mhd.js (eos.js, transition.js), resistivity.js; mhd-device.js ── browser.js ── mhd-gpu.html, mhd-gpu.js (WGSL)
                 │   ──► history.json, frames.bin                       checks-gpu.js ── mhd.js, mhd-device.js, gem.js, flare.js,
                 │                                                                     prominence2d.js, globe.js, wind.js
                 └── gem-report.js ──► report.html
               flare-run.js ── flare.js ── mhd.js, resistivity.js, units.js, thread.js (Λ), goes.js; mhd-device.js ── browser.js ── mhd-gpu.js
                 │   ──► history.json, frames.bin, state.bin (resumable)
                 └── flare-report.js (goes.js, encoder.js, font.js, png.js) ──► report.html, flare.mp4
               prominence2d-run.js ── prominence2d.js ── mhd.js, units.js; supply.js; mhd-device.js ── browser.js ── mhd-gpu.js
                 │   ──► history.json, frames.bin, state.bin (resumable)
                 └── prominence2d-report.js (encoder.js, font.js, png.js) ──► report.html, prominence2d.mp4
               trac-line-run.js ── trac-line.js ── thread.js; worker threads ──► history.json
                 └── trac-line-report.js ──► report.html
               rope-run.js ── rope.js, axis.js, mhd.js; mhd-device.js ──► runs.jsonl
                 └── rope-report.js ──► report.html
               eruption-run.js ── eruption.js ── rope.js, axis.js, mhd.js, units.js, goes.js; mhd-device.js; lines3d.js
                 │   ──► history.json, track.csv, frames/, ends/, state.bin (resumable)
                 └── eruption-report.js (goes.js, lines3d.js, scene.js, encoder.js, png.js) ──► report.html, eruption.mp4
               globe-run.js ── photosphere.js, heating.js; globe.js ── potential.js, mhd.js (shell.js), shell-lines.js, units.js; mhd-device.js
                 │   ──► history.json, state-<n>.f32 (resumable)            checks-shell.js ── mhd.js, wind.js (exact winds), potential.js,
                 │                                                                          shell-lines.js, globe-views.js
                 └── globe-report.js ── globe-views.js (the sky and the planes of a shell) ──► report.html
reports        page.js (shell) ← charts.js

bench          cpu.js ── mhd.js (the JS kernel)       gpu.js ── gpu.html (the WGSL kernels, in headless Chrome)
```

| File | Role | Exports |
|---|---|---|
| `constants.js` | G, c, σ, k, amu, Msun, Rsun, Lsun, TeffSun (IAU), Mm, day, year | |
| `star.js` | the star from the profile of a 1D stellar model | `loadStar` |
| `sphere.js` | maps on a latitude–longitude grid | `sphereGrid`, `separation` |
| `colors.js` | the color of a black body; sRGB encoding | `blackbody`, `encode` |
| `render.js` | views of the disk | `disk`, `whiteLight`, `magnetogram` |
| `erf.js` | the error function | `erf` |
| `font.js`, `png.js` | labels in the images; PNG writing | `write`, `png` |
| `charts.js`, `page.js` | SVG charts with hover; the report page shell (light and dark) | `chart`, `format`, `logTicks`, `escape`; `page`, `figure`, `legend` |
| `random.js` | seeded random numbers (xoshiro128**) | `random` |
| `fft.js` | complex FFT of a power-of-two length | `fft` |
| `surface.js` | flux transport on the sphere, the regions put in, the measures of the field | `surface`, `meridionalFlow` |
| `emergence.js` | the cycles and the regions drawn from their statistics: fluxes, places and nests, separations, tilts, how long they come up | `emergence` |
| `spots.js` | sunspots of the regions, their decay, their brightness map | `spotting` |
| `maps.js` | gray and diverging scales, synoptic maps, butterfly diagrams, scatter densities, copying images | `grayLevel`, `diverging`, `synoptic`, `butterfly`, `scatter`, `blit` |
| `encoder.js` | raw frames into ffmpeg | `encoder` |
| `photosphere.js` | the photosphere over the cycles: transport, emergence and spots from a dipole, as stage 1 runs it; the regions while they come up | `photosphere` |
| `eigen.js` | eigenvalues and eigenvectors of a symmetric tridiagonal matrix (QL with implicit shifts) | `tridiagonalEigen` |
| `corona.js` | the potential field between the photosphere and the source surface; a map onto its grid | `corona`, `remap` |
| `fieldlines.js` | B at any point of the corona, field lines traced through it, footpoints by flux | `tracer`, `seeds` |
| `corona-views.js` | field lines over the disk, the source-surface map and the tilt of its neutral line, the open field, the hot corona in EUV and X-rays | `projector`, `lineView`, `sourceMap`, `sheetTilt`, `openField`, `openMap`, `hotCorona`, `shade`, `palettes`, `percentile` |
| `blur.js` | a fast Gaussian blur of a square image (three box blurs) | `blurrer` |
| `star-report.js`, `spin.js`, `video.js` | the runs of stage 0 (`npm run star`, `spin`, `video`) | |
| `surface-run.js`, `surface-report.js`, `checks.js` | stage 1: the run (`npm run surface`), its page, the checks of the solvers (`npm run checks`) | `surfaceReport` |
| `corona-run.js`, `corona-report.js` | stage 2: the run (`npm run corona`) and its page | `coronaReport` |
| `friction.js` | the magnetofrictional corona on the CPU: A on the edges, B and J, a step that keeps the helicity, the photospheric boundary, A of a potential field, the energy, the helicity and what the boundary puts in, the geometry for the GPU | `friction` |
| `friction-gpu.html`, `friction-gpu.js` | the same scheme in WGSL, run through WebGPU in headless Chrome | |
| `browser.js` | a local server and headless Chrome (a throwaway profile, under a watchdog that ends it with Node) passing tasks and answers to a page: JSON headers and Float32 arrays | `browser`, `decode`, `launchChrome` |
| `births.js` | the electric field on the photosphere that brings a region up and none beyond it; its twist, and how much of it each region gets | `births`, `twisting` |
| `ropes.js` | the flux ropes of the corona: found, measured, followed from day to day, and those that let go | `ropeFinder`, `ropeTracker` |
| `shear.js` | the shear of the photospheric flows along the inversion lines (the gradient part of v × B_r r̂), helicity condensation (−∇(ζ B_r)), adding rates to the photospheric gradients | `shearing`, `condensing`, `add` |
| `filaments.js` | the dips of field lines, filaments from them, their chirality; the filament channels over the inversion lines | `cellField`, `dips`, `filaments`, `chiralityCount`, `skew`, `courses` |
| `friction-views.js` | α = J·B / B², the twist of a line, lines colored by it, the Sun in Hα, the map of the filaments, the chirality of the channels by time and latitude | `alphaCells`, `twistOf`, `byTwist`, `halpha`, `filamentMap`, `chiralityMap` |
| `friction-run.js`, `friction-report.js` | stage 3: the run (`npm run friction`) and its page | `frictionReport`, `bursts`, `powers` |
| `friction-compare.js` | runs side by side by half-years, by phase of the cycle and by latitude (`npm run compare`) | |
| `heating.js` | the one law of heating: what comes up a foot, and how it is left along the line; the feet of the global field's lines stood upright | `heating`, `upright`, `described` |
| `steady.js` | the steady state of a heated line, with the flow along it, by Newton's method; the points of a line spread anew, closest at the feet | `steadyLine`, `spread` |
| `transition.js` | the transition region by its integral: what it radiates, what goes up through it by the heat that comes down, the pressure and the flux of mass at the foot of a corona, and how cold gas sinks through it | `T1`, `radiated`, `climb`, `passing`, `halfway`, `sinks`, `foot`, `reaching`, `drain`, `footing` |
| `feet.js` | the lines of the field in a box of the core of one to three dimensions, and the ways from every cell to their feet | `walker` |
| `atmosphere.js` | the corona that the law gives a box: the heating of each cell, its density and pressure, over a chromosphere | `atmosphere` |
| `setup.js` | the settings of a link from `config.json`, with the setup of a paper laid over them if asked, and the law | `setup` |
| `thread.js` | the plasma along one field line in 1D: HLLC with a hydrostatic reconstruction, implicit conduction, implicit losses and heating (a share of the losses per cell if asked), TRAC, closed ends, hydrogen with or without helium, a mark on the gas that has never been hot; the hydrostatic start | `thread`, `hydrostatic`, `losses` |
| `threads.js` | a magnetofriction run's corona from its state.bin, field lines through the dips of its filaments, each made a tube (cells, A ∝ 1/B, gravity, chromospheres, the heating by the law or that of Luna et al. 2012, the state to start from) | `readFriction`, `through`, `dipDepth`, `pickLines`, `tube` |
| `supply.js` | the cool gas that is brought to a filament's lines: a column of it lifted into the dip, or streams up one foot, drawn from measured ones; what a thread takes from the corona or loses to it, by the steady states of its two sides | `lowest`, `pieces`, `lift`, `streams`, `pour`, `exchange` |
| `eos.js` | equations of state for the MHD core: p(ρ, e), e(ρ, p), c_s², T, in JS and as WGSL source; the ideal gas | `ideal` |
| `mhd.js` | the MHD core in JS, the reference: 1–3D, in boxes or spherical shells (shell.js), the states on the faces by quartics to the fifth order (MP5) or by lines, HLLD, constrained transport with upwinded EMFs, SSP-RK3 in four stages, the first order where a cell would be emptied, periodic, outflow, wall or hydrostatic boundaries, tied to a photosphere, open, on a transition region (`foot`) or a `reservoir`, over the poles of a shell, unequal cells, a steady potential field split off, gravity, optically thin radiation and heating, anisotropic conduction with TRAC, resistivity | `mhd` |
| `units.js` | code units from a length, a density, a temperature and the helium per hydrogen nucleus | `units` |
| `mhd-gpu.html`, `mhd-gpu.js` | the same core in WGSL, the shader written for each grid (its directions, boundaries, limiter and equation of state spliced in) | `source` |
| `mhd-device.js` | the GPU core from Node: starts from a set-up JS core, runs on to a time, pulls the state back into it and pushes a changed one to the GPU | `mhdDevice` |
| `state.js` | a saved state of the core back into a core of the same cells, whichever number of ghosts it was written with; the cells that hold the step of a broken run down | `restore`, `quickest` |
| `checks-gpu.js` | the corona of stage 3 and the MHD core on the GPU against the JS ones (`npm run checks:gpu`) | |
| `resistivity.js` | the resistivity of thin sheets, a setting of the MHD core: nothing until a sheet has thinned to a given thickness, then growing with the current | `thinSheets` |
| `gem.js` | the GEM reconnection challenge set up on the MHD core, and what it measures (the reconnected flux, A_z and J_z at the X and O lines, the energies, the field across the walls) | `gem`, `measure`, `Lx`, `Ly`, `lambda`, `psi0`, `beside` |
| `gem-run.js`, `gem-report.js` | stage 5d: the GEM runs on the GPU (`npm run gem`) on several grids, resistivities and with that of thin sheets, and their page | `gemReport`, `writeReport`, `references`, `collisionless` |
| `flare.js` | the standard flare in 2.5D set up on the MHD core after Ruan, Xia & Keppens (2020): the atmosphere, by the law or as theirs, the force-free sheet, the trigger and the resistivity, on equal cells or columns narrow at the sheet, and widening rows above them; what a run measures (X and O points, the reconnected flux, the inflow beside the sheet, the hottest plasma, outflows, evaporation, loop density, GOES's channels) | `flare`, `sheet`, `measure` |
| `goes.js` | what GOES's two X-ray channels read of an emission measure at a temperature, by SolarSoft's table for photospheric abundances, and by the continuum alone; the distribution of the emission measure over temperature that the runs keep, and the channels from it | `goes`, `continuum`, `goesTemperature`, `goesClass`, `demBins`, `demBin`, `xrays`, `xraysContinuum` |
| `flare-run.js`, `flare-report.js` | stage 5e: the flare on the GPU (`npm run flare`, resumable from its last snapshot) and its page and video | `flareReport`, `writeReport`, `writeVideo` |
| `prominence2d.js` | the prominence in 2.5D set up on the MHD core, with helium: a filament channel whose lines sag over the neutral line, in the corona of the law, with cool gas lifted into its dips or thrown up one of its feet; or the sheared arcade of Low (1977) as Xia, Chen & Keppens (2012) have it, with their heating maps and the share of the losses; what a run measures (the corona over the neutral line, the prominence's mass, extent, temperature, density, field and β, the dip of its field lines, the transition region) | `prominence2d`, `measure`, `pour`, `foot`, `sags` |
| `prominence2d-run.js`, `prominence2d-report.js` | stage 5f: the prominence on the GPU (`npm run prominence2d`, resumable) and its page and video | `prominenceReport`, `writeReport`, `writeVideo` |
| `trac-line.js` | the check of TRAC for 5f: the field line of the arcade through the neutral line at a height, in 1D with thread.js (its length in 3D, gravity along it, the same heating maps, chromosphere, corona and helium), and what a run measures | `traced`, `measure` |
| `trac-line-run.js`, `trac-line-report.js` | the check's runs (`npm run trac-line`), cell sizes with and without TRAC in worker threads, and their page | `tracLineReport`, `writeReport` |
| `axis.js` | the widths of the cells of a stretched axis: about a given size within each zone, growing smoothly away from them | `axis` |
| `rope.js` | the flux rope of Titov & Démoulin (1999) as a vector potential, its current spread evenly or falling off smoothly, the field of the spots that holds it, its decay index | `titovDemoulin`, `elliptic` |
| `rope-run.js`, `rope-report.js` | stage 5g: at which distance of the spots the rope lets go (`npm run rope`), and the page, against Chen, Kliem & Liu (2026) | `ropeCore`; `ropeReport`, `published`, `verdict`, `threshold` |
| `eruption.js` | the eruption in 3D set up on the MHD core: the rope over a chromosphere in the corona that the law gives its lines (or one stratified alike everywhere); what a run measures (energies, the ejecta, GOES's channels, the plasma at the top of the rope) | `eruption`, `measure`, `middleLine`, `axisHeight` |
| `eruption-run.js`, `eruption-report.js` | stage 5g: the eruption on the GPU (`npm run eruption`, resumable) and its page and video | `eruptionReport`, `reconnected`, `views`, `load`, `writeReport`, `writeVideo` |
| `shell.js` | the measures of the cells of a spherical shell (volumes, faces, edges, levers, the turning frame) and the groups that cells go in around a pole | `shell`, `grouped`, `parts` |
| `shell-lines.js` | the lines of the field in a shell, over the poles too, their feet, and what the law of heating leaves in every cell by them | `shellLines`, `shellHeating`, `places` |
| `potential.js` | the potential field of a map on the grid of a shell, going on for ever or drawn out straight from a source surface | `potential` |
| `wind.js` | winds with exact answers (Parker; Weber & Davis) and the wind through a dipole on the core, to try the shell on | `parker`, `weberDavis`, `dipoleWind`, `through` |
| `globe.js` | the corona of the whole star set up on a map of stage 1, the rings of small-scale field for it, and what of it is measured beside the Sun | `globe`, `onShell`, `ringed`, `measure`, `bins`, `spheres`, `heights`, `lights` |
| `globe-run.js`, `globe-report.js`, `globe-views.js` | stage 6: the star on the GPU under one law of heating and others (`npm run globe`, resumable), its page, and its pictures: as at an eclipse, in the ultraviolet, on a plane through the axis | `globeReport`, `pictures`, `writeReport`, `average`; `meridian`, `sampler`, `brightness`, `scattered`, `glowing`, `seen` |
| `checks-shell.js` | the checks of the core in a shell (`npm run checks:shell`, or after the others by `npm run checks`) | |
| `lines3d.js` | lines of the field in a 3D box of the core, stretched or not | `follower` |
| `scene.js` | pictures of a 3D box: a camera, the photosphere, lines as lit tubes that hide each other, the light of a thin plasma summed along the line of sight | `camera`, `canvas3d`, `ground`, `tubes`, `glow`, `shrink` |
| `prominence-run.js`, `prominence-worker.js` | stage 4: the run (`npm run prominence`), the lines in a pool of worker threads, each sampled in time | |
| `prominence-report.js`, `prominence-views.js` | its page and video: the cool gas followed in time (threads, blobs, cycles), the lines over the Sun by temperature, T along a line in time | `prominenceReport`, `summarize`, `writeReport`, `writeVideo`, `linesView`, `timeDistance`, `thermal` |
| `bench/mhd.js` | one 3D MHD box in JS: the yardstick and later the reference of the GPU kernels | `box` |
| `bench/cpu.js`, `bench/gpu.js`, `bench/gpu.html` | the benchmarks (`npm run bench`, `bench:gpu`) | |

## The star (`star.js`)

`loadStar(profile, { alpha, rotation })` reads the profile of a 1D stellar model (`profile-*.json`: `age`, `summary`, `cell[]`
from the center out, `face[]` the outer face of each cell) and returns:

```
{ age (yr), M, R, L (cgs), Teff, g,
  envelope: { base (r/R), depth (cm), mass (share of M), hpBase (cm), rhoBase, TBase },
  faces[]: { r (r/R), rho, T, hp (cm), share (of the flux in convection), v (cm/s) }   the convective faces, outward
  local (r/R of the local turnover time), tauLocal, tauGlobal (s),
  omega(latitude) → rad/s, period (days, of the equator), frame (rad/s of the maps),
  rossby: { local, global } }
```

- The convective velocity comes from the convective flux: radiation carries F ∇/∇rad and convection the rest, and the MLT
  velocity and flux (Kippenhahn, Weigert & Weiss 2012, eqs. 7.6–7.7) give v³ = α ∇ad F_conv / 4ρ. The density on a face is the
  geometric mean of its two cells; the photosphere, whose face holds only the state of the last cell, is left out.
- The local turnover time is α H_P / v half a mixing length above the base (Gilliland 1985; Kim & Demarque 1996), the global one
  ∫ dr / v over the envelope, the gap from the base to the first convective face taken as 3/2 of its width over the velocity there
  (v grows as the cube root of the height above the base).
- The mixing length α is that of the profile's model: its solar calibration gave 1.936.
- The rotation is Ω(λ) = A + B sin²λ + C sin⁴λ in µrad/s, sidereal; the Sun's are those of the magnetic features (Snodgrass
  1983: 2.902, −0.464, −0.328). The maps turn with the frame of `rotation.frame` days (the Sun: Carrington's 25.38, sidereal).

## Maps (`sphere.js`)

A map is a typed array of nTheta × nPhi values at the centers of a uniform grid in colatitude θ (rows from the north pole) and
longitude φ (columns from 0 to 2π, westward, the way the star turns). `sample(map, θ, φ)` interpolates bilinearly, periodic in φ. The
transport of stage 1 works on the same grid, by a scheme that its narrow polar cells do not hold down (they would limit an
explicit step of diffusion 10⁴-fold).

## Views (`render.js`)

Orthographic projection from far away. The rotation axis leans by `inclination` from the line of sight (90°: the equator edge on,
the north pole up; the Sun seen from the Earth: 83–97°). A pixel at (x, y) on the unit disk has z = √(1 − x² − y²) = μ, and

```
cos θ = y sin i + z cos i,       longitude from the central meridian = atan2(x, z sin i − y cos i)
```

and the star's longitude is that minus the angle the frame has turned. Features cross the disk from the left to the right. The
geometry of the pixels is computed once for a view. The light of a pixel is the map value × the limb darkening of a grey
Eddington atmosphere, (2 + 3μ)/5, × the share of the pixel on the disk (the edge is
antialiased), in the color of a black body of T_eff: the Planck spectrum through the CIE 1931 color matching functions (the
fits of Wyman, Sloan & Shirley 2013) into linear sRGB, then the sRGB encoding. At 5772 K this gives (255, 241, 234), a faintly
warm white; 6500 K comes out white, as it should.

## The surface (`surface.js`)

`surface(star, settings)` returns `{ sphere, field, advance, poles, addRegion, cap, dipole, flux, zonal, dt }`; `field` is the radial
field in G on the grid of `sphere`, row by row from the north.

- The θ part as a tridiagonal operator L of finite volumes: the diffusion through a face is η sin θ_face / R² Δθ, the advection
  v sin θ_face / R with the field at the face the mean of its two cells, both over the row's ∫ sin θ dθ. The faces at the poles
  have sin θ = 0, so nothing crosses them. Crank–Nicolson over half a step, (1 − τL) B' = (1 + τL) B with τ = Δt/4, solved for all
  columns at once row by row (Thomas, its factors computed once).
- The φ part per ring: the factor of mode m over a step is exp(−η m² Δt / R² sin²θ_ring − Δt/τ) · exp(−i m (Ω − Ω_frame) Δt); the
  Nyquist mode is dropped. Two real rings share one complex FFT (one as the real part, the other as the imaginary part) and are
  pulled apart and put back by the symmetry of real spectra.
- `addRegion(region, share, map)` puts two Gaussian patches of ±flux at the two polarities, each scaled to its flux on the grid, into
  the field or another map of the same grid, and returns their middles (`poles`). The leading polarity is the western one (longitude
  grows the way the star turns) and the nearer to the equator.
- The measures: `cap(edge)` the mean field poleward of a latitude, the boundary row counted by its share inside; `dipole()` the
  axial dipole (3/4π) ∫ B cos θ dΩ with the exact ∫ cos θ sin θ dθ of each row; `flux()` the unsigned and the net flux; `zonal(out)`
  the mean of each ring.

The photosphere (`photosphere.js`) takes the regions of the day from `emergence.js` and brings each up over its `grows` days. While it
grows a region is not part of the transported field: its pair of patches is taken out of the map before the step of the transport and
put back after it as it stands then, with the flux and the separation of its age, moved by the rotation and the meridional flow of its
latitude. The inner edges of the two patches of a region lie over each other and cancel, 4.5% of either; so each is put in with that
much more flux and their middles that much closer, and the flux and the separation that are seen are those drawn (but two patches a row
of the grid wide are never seen less than some 22 Mm apart, which holds for the smallest regions and for all in their first hours). The
net flux stays zero, the diffusion does not wear down what is still growing, and `changes` holds what the step brought:
`{ region, was, from, to }`, the region before the step, the same moved to the place where it is after it (both null in its first step),
and after it. `emergence.js` draws the regions in order of time from one stream of random numbers and numbers them; a region of a nest
takes the place of another of the last `days`, as the rotation has carried it by then, and an offset.

## The corona (`corona.js`, `fieldlines.js`, `corona-views.js`)

`corona({ grid: [nr, ns, np], source })` sets up the potential field between r = 1 and r = source (R) on cells uniform in
ρ = ln r, s = cos θ (equal areas; rows from the north) and φ (a power of two). Φ sits at the cell centers with a ghost shell on
each side; B = −∇Φ on the faces: B_r on the faces across r, `(nr + 1) × ns × np`; B_θ across θ, `nr × (ns + 1) × np`, zero on the
two poles; B_φ across φ, `nr × ns × np`, face k at the west edge of cell k. With the exact face areas (r² Δs Δφ across r,
sin θ Δφ (r₂² − r₁²)/2 across θ, Δθ (r₂² − r₁²)/2 across φ) the flux balance of a cell is the discrete Laplace equation

```
[e^(Δρ/2) (Φ_i+1 − Φ_i) − e^(−Δρ/2) (Φ_i − Φ_i−1)] / (Δρ sinh Δρ)
  + [sin²θ_j+½ (Φ_j+1 − Φ_j) − sin²θ_j−½ (Φ_j − Φ_j−1)] / Δs² + Δθ_j / (sin θ_j Δs Δφ²) (Φ_k+1 − 2Φ_k + Φ_k−1) = 0
```

- Separation: an FFT in φ turns the last term into −μ_m Δθ_j / (sin θ_j Δs) Φ, μ_m = (2/Δφ)² sin²(mΔφ/2); for each m the s part
  is a symmetric tridiagonal matrix whose eigenvectors, the discrete spherical harmonics, come from `eigen.js` once, in two halves
  (even and odd about the equator); each eigenvalue −λ leaves the radial recurrence with constant coefficients above, solved by
  powers A± (the roots of e^(Δρ/2) A² − (2 cosh(Δρ/2) + λ Δρ sinh Δρ) A + e^(−Δρ/2) = 0, the discrete r^l and r^−(l+1)).
- Boundaries: B_r at the photospheric face is the given map (Φ₋₁ − Φ₀ = Δρ B_r), Φ = 0 at the source surface (Φ_nr = −Φ_nr−1).
  The monopole is dropped. s cos θ is an exact discrete eigenvector with λ = 2, so a dipole tests the radial part alone.
- `solve(br)` projects a photospheric map on the modes (20–80 ms on the full grid), `sourceSurface(out)` gives B_r on the
  source surface from them (~0.1 s), `volume()` builds Φ and all of B (~1.1 s); `openFlux` sums |B_r| over the source surface.
- `between(lower, upper)` gives the potential field with B_r given on both boundaries, the reference of the relative helicity.
- `remap` takes the transported field (uniform in θ) onto the s rows, each row of the corona the area-weighted mean of the rows
  of the map it overlaps, so no flux is lost.
- `tracer(c)`: B at a point by trilinear interpolation of each component on its own staggered grid (clamped in r and s, periodic
  in φ), turned into Cartesian components; `trace(θ, φ)` follows the line from just above the photosphere upward (along B where
  B_r > 0) by RK4 in Cartesian coordinates, steps of 0.4 of the smallest cell side times r, until it ends on the photosphere
  (closed) or the source surface (open). `seeds` draws footpoints with a probability ∝ |B_r| + floor, each carrying the flux it
  stands for.
- `corona-views.js`: the same orthographic projection as `render.js`, a point hidden when it projects onto the disk from behind;
  line pictures by additive splatting; the hot corona as described in the readme (each loop in its steady state under the law of
  heating, next section but one), its images blurred by the width of the tubes and shaded in a log scale common to all the snapshots of
  a run.

## The corona with currents (`friction.js`, `friction-gpu.js`, `browser.js`, `births.js`, `shear.js`, `ropes.js`, `filaments.js`)

`friction(c, settings, R, { single })` runs on the grid of the corona `c`, in lengths of R, days and G (A in G R).

- A on the edges: A_r on the edges along r, `nr × (ns + 1) × np` (at the corners of the angular grid); A_θ on the edges along θ,
  `(nr + 1) × ns × np` (on each r face, at the west side of each cell); A_φ on the edges along φ, `(nr + 1) × (ns + 1) × np`, zero
  on the poles. The first layer of A_θ and A_φ is the photospheric boundary.
- `curlA()`: B on the faces (the face arrays of `corona`) by Stokes' theorem around each face, so ∇·B = 0 to round-off.
- `curlB()`: J on the edges by differences in ln r and s, as the Laplacian of `corona` takes them, so that its potential field
  carries no current to round-off; J_r on the polar edges from the circulation around the polar ring.
- `advance(dt)`, forward Euler, keeps the helicity of the grid, H = Σ over cells and directions of (the mean of ∫A·dl over the four edges
  of the cell along it) × (the mean flux of its two faces across it). A change X of A on the edges changes H by 2 Σ w X B dt but for
  what goes through the boundaries, with w = a quarter of the length of the edge × the mean area of the cell's faces across it and B on
  the edge = the mean flux of the faces at both its ends, in the cells around it, over their mean area (`along`). So:
  1. X = −D J on every edge, of its own component (`electric`), D = D₀ m, m = r^power; the polar filter on X.
  2. X gets the wind, v_out r̂ × B with B from the cell below (upwind), alone on the source surface, and on the photosphere the rate at
     which the boundary moves (`drive`).
  3. In every cell μ = Σ w X B / Σ w m B² over its twelve edges (`gather`); those on the photosphere and on the source surface count above
     the line, for they move as they are told, and not below it, for they cannot give way.
  4. Every edge gives up m B times the mean μ of the cells around it (`release`): Σ w X B is nil then, in each cell but for what its
     neighbors differ, in all of them together exactly. An edge on the axis is one for its whole ring of cells and takes the ring's mean.
  5. What a pass leaves in a cell, μ' = μ − Σ w m B² ⟨μ⟩ / Σ w m B², goes the same way, four times in all (`settle`), in the cells alone
     before the edges are touched. One pass wears α down as a hyperdiffusion of D h² would, 10³³ cm⁴/s on cells of 14 Mm; after four a
     wave of eight cells lives for weeks, one of two or three dies within the hour.
  6. The hyperdiffusion η_h ∇·(B² ∇α) B / B² acts on μ of the currents alone (`spread`), as fluxes between the cells, so that it moves
     helicity about and takes none.
- The polar filter: on each ring of edges poleward of `polar` the rates of step 1 are put through an FFT along φ and mode m multiplied
  by min(1, q / sin²(π m / n_φ)), q = (sin θ / sin θ_polar)² (for the edges along θ with Δs / Δθ in place of one sin θ), so that no mode
  diffuses along φ faster than on a ring at `polar` and none is frozen; the rates, not A, so that round-off does not pile up.
- `dtMax`: the stable step, 1 / [2 D Σ 1/Δx² + v_out / Δr] at the worst cell (Δx along φ no less than that at `polar`, thanks to the
  filter).
- `setBoundary(χ, twistT, twistP)`: the photospheric A from the stream function, A = ∇χ × r̂ in differences (so B_r = −∇²χ on the
  photospheric faces), plus what the births, the twist and the shear have added to the edges. `fromField({ Bt, Bp }, χ)` builds A of a
  potential field in the gauge A_r = 0, shell by shell upward. `energy()`; `helicity(reference)`, the relative helicity ∫(A + A₀)·(B − B₀)
  against a `friction` that holds the potential field of the same B_r on both boundaries (`corona`'s `between`), in the sum above;
  `injected(χ, T, P)`, what a change of the photospheric edges puts in, 2∮(A₀ × ∂A)·r̂; both by hemisphere. `losses(rows, columns)`, what
  the friction destroys now, −J·∂A/∂t / 4π by the rates of step 1 with their own release, by latitude and longitude, and what the wind
  takes inside the corona, v_out r̂·(J × B) / 4π. `device()` gives the
  geometry, its offsets and the constants for the GPU.

`friction-gpu.js` holds the same scheme in WGSL, a thread per edge, face or cell: `boundary`, `curlAr/At/Ap`, `rateAr/At/Ap` (−D J, the
curl and the factor fused), `polarAr/At/Ap` (a workgroup of 256 threads per filtered ring: the rates in workgroup memory, a radix-2 FFT
there and back with the fast modes slowed), `alongAr/At/Ap`, `cells` (μ and the norm), `spread`, `driveAt/Ap`, `first`, `there`, `back`
(the passes, between two halves of one buffer), `join`, `shiftAr/At/Ap`, `stepAr/At/Ap`, `energy` (a sum per workgroup of 256 cells) and
`wind` (B_θ² + B_φ² of the top layer of cells, summed every 8 steps). Node hands it a day at a time — the photospheric edges of A at the
start and the end of the day, made from χ and what is added to it in double by `friction.js` (from χ in single precision, B_r on the
narrow cells around the poles came out 1% wrong), interpolated across the day's steps on the GPU — and gets back the energy by
workgroups, the wind's sums of the day and B_r, A_θ and A_φ on the source surface (`measure`), all of B (`B`) or A (`state`).
`browser.js` serves the repository on a free local port, starts Chrome (`$CHROME`: on an NVIDIA card a wrapper in a window on a virtual
display, running.md) headless with WebGPU on Vulkan and a throwaway profile, and passes messages both ways by long polling: a 4-byte
length, a JSON header, the Float32Arrays back to back. Chrome runs under a watchdog shell (`launchChrome`, also used by bench/gpu.js)
that ends it and removes the profile once the Node process is gone, however it ended, even by SIGKILL: before it, every interrupted run
left a browser holding memory and the GPU. A Chrome that ends before it is closed fails the task in hand instead of leaving the caller
waiting.

- `births.js`: two patches that move apart along the line between them bring their flux by A = ŷ ∫ B_r dx, x along the line and y across
  it, nil beyond them; `add` puts its circulations on the edges of a box around the region, with three Gauss points an edge, adds
  v × B_r r̂ for the way the flows have carried the whole region in the step, and makes good in the box what the two miss of the flux of
  the cells, which comes from the finer grid of stage 1, by the least field that can (a Neumann problem, conjugate gradients), so that
  the flux of every cell is exact and no edge outside the box moves. χ follows every change of B_r too, and not only in the box, so the
  run takes the curl of the χ of the day's births off again, and leaves the B_r of the growing regions out of the shear and the
  condensation: the rest of the star does not notice a birth to round-off. `turn`: Θ ∇ψ of both poles, ψ = −Φ / 2πR² e^(−ρ²/2w²) brought
  to nil at four widths; Θ is the angle that puts in the helicity asked for on the grid, with the B_r that the region has of its own on
  the cells. `twisting` draws the helicity of a region over the square of its flux from the number of the region, so that it does not
  hang on the day a run begins, and shares it out over the growth as the cube of the flux.
- `shear.js`: v × B_r r̂ of the differential rotation (in the frame) and the meridional flow on the photospheric edges, B_r the
  mean of the two cells beside an edge; its gradient part from ∇ᵀW∇ Φ = ∇ᵀW E on the corners (an FFT along φ, a tridiagonal
  system along θ for each m; each pole a single corner, Φ fixed at the north pole for m = 0). The weights make ∇Φ orthogonal to
  the rotated gradients of χ, so the two parts never count the same thing twice. `condensing`: −∇(ζ B_r) with ζ B_r on the corners
  (B_r the mean of the four cells around, each pole the mean of its ring), ζ = strength · Ω(λ) sin λ / Ω(0) over 1 + (B_r / strong)²;
  `add` puts a day's rate of either into the edges.
- `ropes.js`: `ropeFinder(c, settings, R)` → `find(field, calm)`, the field and its potential field as face arrays. The tension and the
  pressure force in r over B² at the centers of the cells under 2 R; the cells on an axis by the thresholds in its header, the forces
  read a step of 0.029 r above and below by interpolation between the cells; groups of neighbors, joined where a field line through one
  passes another at about the same height; the height of the axis from where the pressure force changes sign, between the cells. The lines
  through its own cells (midpoint steps of half the smallest cell, both ways) give the flux of a rope, |B| V of a cell over the length of
  its line within the rope, T_w and the length, and the feet of positive polarity; `opened(feet)` follows such feet in a later field and
  tells what share of their flux leaves through the top. (Lines from the photospheric cells missed a third of the ropes: a rope one cell
  thick maps onto a fraction of such a cell.) `ropeTracker(c, star, R)` → `follow(day, ropes, opened)`: names the ropes by the overlap
  of their columns, moved by the rotation, and returns those that have let go, by the rules in its header; the run holds A of the last
  two weeks for them.
- `filaments.js`: the dips under `height`, cells where |B_r| ≤ `flat` |B| and B·∇B_r > 0 (B at the cell centers), with the
  horizontal field at least `shear` degrees from the normal of the inversion line below (n along the gradient of the
  photospheric B_r) and both photospheric polarities within `near` cells of the column; the chirality of each, sign r̂·(n × B);
  the columns holding dips joined with their eight neighbors into filaments, each with the volume-weighted vote of its dips.
  `skew`: at every boundary of two photospheric cells across which B_r changes sign, n from the jump across it and the rows or
  columns around, B_h the mean of the two cells over the layers under `height`; where |r̂·(n × B_h)| ≥ tan(shear) |n·B_h| the
  piece holds a channel of that chirality, weighted by its length times the jump of B_r; sums by hemisphere, for all pieces, for
  those with a jump over `strong` G and for those poleward of `high`; by bands of latitude 5° wide; by how the line runs, from along
  the parallel to along the meridian, below 45° of latitude and above; and the share of the line length holding channels.
- The run (`friction-run.js`): the photosphere up to `start`, its potential field and χ, A from them; then each day the regions that
  come up (their field and their twist), the new χ, the shear and the condensation of the day from its mean B_r, the helicity that each
  of these puts in by hemisphere (what χ does counts with what does it, and all is counted from the equator as it turns, for in another
  frame a share of it would cross from one hemisphere to the other), the day's steps on the GPU (or the CPU); the energy and the open
  flux every day, with those of the potential field, the power the wind carries out through the top (v_out B_h² / 4π, the mean of the
  day's samples); every `ropes.every` days A back from the GPU, the ropes, and what the friction destroys and the wind takes now (what
  feeds the free energy follows for the page: what it gains, and these; to follow the work of the photospheric edges by themselves falls
  short, for the edges above give way to their moves and that feeds the field too); every `frames` days α on the cells, 1200 lines from
  a Fibonacci lattice traced with their twist, the dips and filaments, the helicity, a frame of the video; snapshots evenly spread; at
  the end `history.json`, `report.html` and `state.bin` (a line of JSON, then A_r, A_θ, A_φ in float32), beside a line a search in
  `ropes.jsonl` and the same kind of file for the day on which each of the largest ropes that let go began to rise.

## The heating (`heating.js`, `steady.js`, `feet.js`, `atmosphere.js`)

`heating(config.heating)` is the one law for every link of the chain that has a corona. Through a unit of area at a foot of a line goes

F = c (B + B₀), B the flux density at that foot,

and it is left behind along the line with an e-folding length λ, evenly for each maxwell but for that, so that a volume gets it in
proportion to the field there:

H(s) = B(s) Σ over the feet of F/B_foot · e^{−x/λ} / λ(1 − e^{−L/λ}), x the way from that foot, L the length of the line.

Whatever a line does on its way, wide or narrow, high or low, what is left in it adds up to what came up its feet. Where the field falls
steeply, as over active regions, that is low down; along the long low lines of filament channels it is spread far. `power(B)` is
F/B_foot, `share(x, L)` the rest, `rate(B, x1, B1, x2, B2)` the heating at a place by the field there and the ways to its two feet, and
`along(s, B)` that of a whole line.

| `config.json`, `heating` | Taken | From | What else is found |
|---|---|---|---|
| `perFlux`, c | 5·10⁴ erg s⁻¹ Mx⁻¹ | what the fast wind takes for each maxwell of the flux measured in space, its lift out of gravity included: 5·10⁴ by round numbers (Schwadron, McComas & DeForest 2006), (5.9 ± 0.4)·10⁴ as Ulysses had it, (3.6 ± 0.2)·10⁴ of which is the energy of its motion (Schwadron & McComas 2008). With the share of the network it is also what the light of the quiet Sun asks for over its flux on pixels of 2″, (4.5–6.7)·10⁴ (Mondal et al. 2023 over Toriumi & Airapetian 2022) | good to a factor of two. In 10⁴ erg s⁻¹ Mx⁻¹ the waves of AWSoM have 5 for an active region (Shi et al. 2024), 10–11 for the quiet loops of two minima, without a share of the network (Lloveras et al. 2020), 1.75–11 by the wind through cycle 24 (Huang et al. 2023), those of MAS 8–9 (Evans et al. 2026); 18 loops of active regions 3.2 in the median of their bright strands (Ishigami et al. 2024); boxes that heat themselves 2–4 for mean fields of 50–140 G (Rempel 2017; Chen, Rempel & Fan 2022). For each maxwell of a map the wind takes twice as much, for maps hold half of the open flux found in space, or less (Linker et al. 2017); since stage 6 the open lines of the star have a constant of their own, below. Until 31 December 2026 c was 8·10⁴, a term of Schrijver et al. (2004) for long lines |
| `network`, B₀ | 3 G | the mean unsigned field of the Sun at a minimum on pixels of 1–2″, 3.0–3.9 G (Stenflo 2012; Toriumi & Airapetian 2022), less the 0.8 G that our maps hold then: 2.2–3.1 G | a smooth map without it heats the corona 1.4–7 times too little (Lionello et al. 2009; Evans et al. 2026) |
| `within`, λ | 126 Mm | the length over which the energy of the waves in a flux tube falls e-fold along a loop followed to 270 Mm of height, 126 ± 19 Mm by the widths of its spectral lines and its density (Gupta, Del Zanna & Mason 2019); the same measure gives 100–200 Mm in the median of 900 loops of the quiet Sun, but only from some 240 Mm on, where the loss begins (Hahn & Savin 2014) | the lengths in print do not agree. For a maxwell 10–12 Mm by the temperatures of warm loops of active regions, for loops of an even section (Aschwanden et al. 2001; Ishigami et al. 2024); 40 Mm in the closed regions of the models whose form this law has (Downs et al. 2010; Sokolov et al. 2013); 93 and 240 Mm in the median for active and quiet lines over 120 Mm long, where a scale is printed, as converted here from the waves of Downs et al. (2016); 490 Mm in COCONUT (Baratashvili et al. 2024); and no fall at all, for a maxwell, for waves followed through loops of active regions (van Ballegooijen et al. 2011; Shi et al. 2024, where the heat of a volume falls e-fold in 154–179 Mm, slower than the field). And the 126 Mm may tell the temperature rather than a loss: along that loop the widths hardly change with height, so that the measure falls as the root of the density, e-fold in twice its scale height, and twice the hydrostatic one at 1.37 MK is 126 Mm as well. Del Zanna, Gupta & Mason (2019) could confirm no loss on quiet lines up to 1.5 R. On the warm loops and by the waves of Downs et al. (2016) the length grows with the line, to a fifth of its half length on the ones and a third or two fifths by the others; in the quiet loops of Hahn & Savin only the place where the loss begins does. One for all lines is a simplification. Until 31 December 2026 it was 20 Mm, by the loops of active regions alone |
| `open`, λ of open lines | 490 Mm, 0.7 R | as these pages took it from global models (Lionello et al. 2009); but theirs is the height over which the heat of a cubic centimeter falls off | no run uses it: a line that leaves a box is heated as a closed one twice as long, and the star has its own, below |
| `globe.heating.open`, λ of the open lines of the star | 1200 Mm, 1.7 R | in a hole that widens as [Kopp & Holzer (1976)](https://doi.org/10.1007/BF00221484) have it, 3.5–7.3 times, heat that falls off e-fold in 0.7 R for each cubic centimeter, as global models without a push by waves leave it ([Lionello, Linker & Mikić 2001](https://doi.org/10.1086/318254); Downs et al. 2010), lies 1.7 R high on average, as with 1.7 R for each maxwell | chosen after the star had been run with 490 Mm and its wind had come out too slow, so that the speed and the density of its holes are no test. And it is one reading of several: the printed form leaves less of its heat near the surface than a fall for each maxwell of the same mean height does. By its share beyond a radius of height it is 1800–2100 Mm, in the holes of our stars 1600–2600, and by itself it makes a wind of 560–600 km/s at 20 R in the holes of the star of day 8036 (in 1D), but of 2.1–2.3 MK at 2–4 R, where 1200 Mm give 450–470 km/s and 2100 515–535. In truth the length stands in for the waves that push the Sun's wind ([limits.md](limits.md)). Withbroe (1988) has 0.77 and 0.63 R for each maxwell in polar and equatorial holes at a minimum, but beside a third of the energy in waves, which push the wind farther out; the waves seen over polar holes lose their energy within 0.18 R from 1.12 R on ([Hahn & Savin 2013](https://arxiv.org/abs/1302.5403)) or 0.13 R from 1.17 R on ([Hara 2019](https://doi.org/10.3847/1538-4357/ab50bf)) |
| `globe.heating.outward`, what goes up an open line | 6·10⁴ erg s⁻¹ Mx⁻¹, and no share of the network | the power of the wind, its lift included, over the open flux found in space, both of the same minimum: 5.7–5.9·10⁴ over the poles in 1994–95 and 2007 (worked out from Ebert et al. 2013), (6.1–7.2)·10⁴ near the Earth at five minima (by the means of Jian et al. 2021, whose products run some 6% high), 6.1·10⁴ in 2018–20 (Liu et al. 2021 over Badman et al. 2021) | good to a factor of 1.5: global models spend (6.7–11)·10⁴ at minima. It puts the power of the star's wind in, for each maxwell, and so most of its mass loss. (Until 1 January 2027 7·10⁴, with a tenth or two for what goes down through the feet; but in the star that is 3–7%, what is conducted down less what the rising gas brings up, and 6–10% come over from the closed corona) |

How the heat is spread along the line was tried on everything that the model has to compare with. (The closed corona of the star on six
quiet days, two minima and four of a rise, with half a thousand lines each: T in MK and n in cm⁻³, weighed by n² as measurements are, in
the mean of the days, among which T scatters by 0.1 and n by a seventh; how much of its volume rests, in all and at 1.03–1.2 R; and on
three days near maxima the share by volume of the loops with over 30 G at both feet and tops under 100 Mm that find no state of rest
that lasts, ± 15%. In all but the first line c is 5·10⁴ and B₀ 3 G. B^1.56 is the heat of a volume by the waves of Downs et al. (2016),
B^0.4 by those of van Ballegooijen et al. (2011) and nearly that of AWSoM; 21 Mm is the length of the low term that MAS adds to such
waves, Mikić et al. 2018.)

| Heat left | T at 1.03–1.2 R | T at 1.35, 1.55 and 2 R | n at 1.055 R, 10⁸ | n at 1.55 and 2 R, 10⁷ | Volume at rest, all; at 1.03–1.2 R | Strong loops without rest | 38 loops of active regions: T, n over measured | Filament lines at rest; T, n 30–60 Mm up |
|---|---|---|---|---|---|---|---|---|
| within 20 Mm, 8·10⁴ | 1.2 | 1.45, 1.6, 1.6 | 2.1 | 1.0, 0.36 | 1%; 2% | 94% | 1.00, 1.23 | 2 of 120; 1.45, 2.3·10⁸ |
| within 40 Mm | 1.2 | 1.1, 1.2, 1.2 | 1.45 | 0.7, 0.18 | 35%; 28% | 78% | 0.90, 1.07 | 34; 1.34, 1.7·10⁸ |
| within 60 Mm | 1.33 | 1.2, 1.25, 1.2 | 1.4 | 0.9, 0.25 | 68%; 47% | 61% | 0.92, 1.09 | 86; 1.53, 1.6·10⁸ |
| within 80 Mm | 1.43 | 1.3, 1.35, 1.3 | 1.35 | 1.0, 0.33 | 86%; 64% | 45% | 0.93, 1.10 | 112; 1.76, 1.6·10⁸ |
| within 100 Mm | 1.51 | 1.4, 1.45, 1.4 | 1.3 | 1.2, 0.40 | 90%; 72% | 38% | 0.94, 1.11 | 119; 1.87, 1.6·10⁸ |
| **within 126 Mm** | 1.58 | 1.55, 1.55, 1.55 | 1.3 | 1.3, 0.48 | 95%; 86% | 34% | 0.94, 1.11 | 119; 1.96, 1.5·10⁸ |
| within 139 Mm | 1.61 | 1.6, 1.6, 1.6 | 1.3 | 1.3, 0.51 | 97%; 91% | 32% | 0.94, 1.11 | 120; 1.98, 1.5·10⁸ |
| within 126 Mm, the share of the network within 50 | 1.36 | 1.3, 1.35, 1.35 | 1.4 | 1.0, 0.35 | 83%; 52% | 35% | 0.94, 1.11 | 117; 1.73, 1.6·10⁸ |
| as B^1.56 | 1.77 | 1.95, 2.0, 2.0 | 1.25 | 1.6, 0.71 | 95%; 94% | 54% | 0.92, 1.04 | 120; 2.14, 1.5·10⁸ |
| as B^1.56, the share of the network within 21 Mm | 1.21 | 1.4, 1.5, 1.55 | 1.45 | 1.0, 0.40 | 84%; 45% | 58% | 0.92, 1.03 | 118; 1.62, 1.6·10⁸ |
| as B^0.4 | 1.92 | 2.2, 2.3, 2.3 | 1.25 | 1.7, 0.83 | 100%; 100% | 0% | 1.08, 1.24 | 120; 2.13, 1.5·10⁸ |
| The Sun | 1.25–1.36 in 2009, 1.55–1.58 in 2018 (Lloveras et al. 2020) | 1.4, 1.4–1.65, 1.4–1.65 | 1.0–1.15, 0.8–1.0 | 0.7–1.3, 0.13–0.26 | not known (tomography gives the mean of two weeks and takes the corona for steady) | rain in 7–50% of the volume of two active regions, pulses in half of the regions of a year | 1, 1 | —; cavities 1.4–1.7, 0.6–1.2·10⁸ |

(Streamers at minima: 1.4 MK from 1.4 to 3.1 R by Si XII and Mg X, [Del Zanna et al. 2018](https://arxiv.org/abs/1808.07951); 1.4–1.65
from 1.4 R out in the eclipse of 2019 by lines of iron, [Boe et al. 2023](https://arxiv.org/abs/2306.04826); in one of 1996 1.9 MK at
1.15 R by X-rays, 1.6 MK and 1.3·10⁷ cm⁻³ at 1.5 R, [Li et al. 1998](https://doi.org/10.1086/306244). Of the 0.2–0.3 MK by which
tomography has the minimum of 2018 hotter than that of 2009 0.1 is the instrument's. The densities at 1.055 R are tomography's, which
takes iron to be four times as abundant as in the photosphere (Vásquez et al. 2010); with as much as there they would be twice as high.
Those at 1.55 and 2 R are of single streamers, by Li et al. 1998 and Del Zanna et al. 2018. Rain by Antolin & Rouppe van der Voort 2012
and Şahin & Antolin 2022, pulses by Auchère et al. 2014.)

The length taken is the printed one. By it the quiet corona has 1.5–1.6 MK from 1.03 to 2 R, low down as the Sun's had in 2018 and
0.2–0.3 MK more than in 2009, higher up as its streamers have, and is 1.1–1.6 times as dense low down in the mean of the six days,
0.9–1.4 times on the two at minima, and two to four times as dense at 2 R. The lines through filaments come out 0.3–0.6 MK hotter and
1.3–2.5 times as dense as the cavities about prominences by this solver (0.2–0.5 MK and 1.4–2.8 times by the hydrodynamics on cells of
1000 km, the readme, stage 4). But the length was taken after all of these had been tried, so the quiet corona is no blind test of it,
nor the light of the star one of the constant, which came down from 8·10⁴ after the star had turned out 1.7–2.5 times too bright. And
the yardsticks cannot tell it from others. Lengths from 80 to 139 Mm do as well within the scatter of the days; so does, by temperature
and density, a law of another kind, waves that follow the field and the share of the network left low. At a minimum that share is 81–90%
of all the heat of the closed lines, so that only the product c·B₀ is tried there. What would tell them apart are a map of the real Sun
beside the tomography of the same rotation, rain counted by the length of its loops, and the light over 2 MK, of which all of them make
too little.

What the table does exclude is one power of the field for all lines, network and all, by which their tops have 2 MK and more, and, if
the Sun's low corona is at rest as tomography takes it to be, heat left within 40–60 Mm, by which a half to three quarters of the star's
low corona find no rest. The law with the share of the network within 21 Mm fails by that as well (55%). That second limit hangs on the
smooth maps: half of the star's closed lines through the points of tomography's grid, at 1.025–1.225 R, are over 1.8 R long, where it
has 0.5 R on the Sun. With made-up patches of 1–2 G strewn over the map they are 0.7–0.85 R long, and nearly all of them rest with any
length from 60 to 139 Mm.

At a minimum, moreover, the plasma of the closed lines presses more than their field: between 1.03 and 1.5 R β is 1.5–5 in the mean, in
0.2–0.8 G, and over 1.5 R it is above 1 nearly everywhere, by whichever of these laws. The streamer of 1996 had it above 1 as well, by
the potential field (Li et al. 1998). Such lines swell and in part open, of which the potential field knows nothing; so what the closed
corona high up is like only a star with its wind can tell.

Both have been tried since on a whole star at a minimum with its wind, this law and the one that follows the field with the network's
share within 21 Mm (the readme, stage 6). Open lines get the same heat by both, so that only the closed corona can tell them apart, and
what it tells hangs on the small-scale field of the map. Averaged around the axis the map has 0.3 G at the feet of the closed lines, so
that some nine tenths of their heat are that of the 3 G which the map does not hold, and the question is only whether these are left
within 126 or 21 Mm of the feet, on lines two radii long. On such a map this law makes the closed corona 0.3–0.5 MK hotter low down and
heavier high up, and where there is next to no field it blows open the belt of closed lines around the equator, which the other does
not. With patches of both signs strewn over the map, and their flux taken off the 3 G, the lines are half as long, and which law makes
the hotter corona hangs on the height, this one on low lines, the other from 1.5 R up (steady states of the closed ones, 250–290, among
600 lines, 60 through each of ten heights from 1.025 to 2 R, of which 14–20 are left at 1.5 R and 6–12 at 2 R; in the mean of two or
three draws; T in MK, this law and the other):

| The map of day 8036 | Unsigned flux, 10²³ Mx | Length of the lines through 1.025–1.225 R, in R | Heat up the feet of these lines, 10⁵ erg cm⁻² s⁻¹ (over the whole closed surface 1.7, 1.8, 1.9 and 1.8; the Sun's is that of its quiet surface) | T at 1.02–1.25 R on low lines | on high ones | T at 1.5 R | at 2 R | Rise of T along the legs of high lines, MK for a radius |
|---|---|---|---|---|---|---|---|---|
| averaged around the axis | 0.58 | 2.0 | 1.9 | 1.59, 1.13 | 1.56, 1.08 | 1.52, 1.45 | 1.51, 1.56 | 0.7, 0.8 |
| as it is | 0.77 | 1.8 | 2.4 | 1.53, 1.18 | 1.47, 1.28 | 1.55, 1.56 | 1.56, 1.64 | 1.1, 1.4 |
| with 600 patches of 4° and 3 G, B₀ 2.2 G | 1.3 | 1.0 | 2.7 | 1.24, 1.07 | 1.34, 1.26 | 1.50, 1.56 | 1.46, 1.64 | 1.4, 1.6 |
| with 2500 patches of 2.5° and 5 G, B₀ 0.5 G | 2.1 | 0.8 | 3.2 | 1.11, 1.07 | 1.22, 1.29 | 1.33, 1.57 | 1.36, 1.64 | 1.2, 1.7 |
| The Sun at its minima | 1.8–2.4 on pixels of 1–2″ | 0.5 | 3, within a factor of two | 1.09–1.55 | 1.36–1.59 (Lloveras et al. 2020, 2022) | 1.4–1.65 in streamers from 1.4 to 3 R | the same | 2.4 in 2009 and 2018, in the median of those that rise (Lloveras et al. 2020) |

On all 22 maps with patches that were tried (1.25–5° and 2.5–12 G, alone or in pairs, evenly strewn or in clumps, five quiet days) the
other law is hotter than this one by −0.17 to +0.01 MK on low lines, −0.08 to +0.15 on high ones, +0.06 to +0.37 at 1.5 R and +0.18 to
+0.45 at 2 R, and its temperature rises faster along the legs of high lines, by 1.4–2.3 MK for a radius in place of 0.7–1.4. So on a
smooth map this law looks like the nearer one to the Sun, and on one with the Sun's small-scale field the other, by the temperature at
1.5–2 R and by how it rises.

Whole stars say the same. (Rings of small-scale field around the axis stand in for the patches, as told in "The corona of the whole star
and its wind"; 3 G are what the Sun has. Means over the last 24 hours of 160, on 64 colatitudes; T in MK, on high and on low lines at
1.02–1.25 R, and of all closed gas by n² higher up; the rise of T in the median of those lines on which it rises, as for the Sun, and —
where that is less than a third of them or was not measured; β: the pressure of the gas over that of the field, in the median of the
closed cells at 1.05–1.5 R.)

| Star | Rings; network left in the law, G | Heat left | Open, % of the surface | Open flux, 10²² Mx | Belt up to, R | Electrons at 1.5–3.7 R, 10⁴⁰ | n at 1.055 R on high and on low lines, 10⁷ | T there at 1.02–1.25 R | T at 1.35, 1.5 and 2 R | Rise of T on high and on low lines, MK for a radius | β |
|---|---|---|---|---|---|---|---|---|---|---|---|
| day 8036 | 0; 3 | 126 Mm | 14.3 | 4.3 | 3.4 | 2.8 | 12.9, 12.4 | 1.40, 1.41 | 1.39, 1.36, 1.31 | 0.7, 3.6 | 4.4 |
|  | 0; 3 | 200 Mm | 38 | 5.3 | 2.3 | 2.6 | 10.0, 11.5 | 1.51, 1.37 | 1.55, 1.47, 1.39 | —, 3.7 | 26.5 |
|  | 0; 3 | as B^0.56 | 10.7 | 3.7 | 3.4 | 2.3 | 15.1, 12.4 | 1.07, 0.97 | 1.21, 1.29, 1.29 | 1.1, — | 1.0 |
|  | 1.5; 1.5 | 126 Mm | 9.7 | 3.7 | 3.5 | 2.4 | 9.3, 12.6 | 1.28, 1.08 | 1.30, 1.34, 1.30 | 0.8, 1.9 | 1.1 |
|  | 1.5; 1.5 | 200 Mm | 10.9 | 3.8 | 3.7 | 2.2 | 9.9, 13.1 | 1.31, 1.09 | 1.36, 1.41, 1.40 | 1.2, 2.1 | 1.4 |
|  | 1.5; 1.5 | as B^0.56 | 10.1 | 3.7 | 3.6 | 2.0 | 9.8, 13.0 | 1.19, 0.99 | 1.34, 1.40, 1.39 | 1.3, 1.4 | 1.0 |
|  | 3; 0 | 126 Mm | 6.7 | 3.3 | 3.7 | 2.1 | 10.3, 13.1 | 1.16, 1.06 | 1.17, 1.22, 1.23 | 1.2, 1.8 | 0.6 |
|  | 3; 0 | 200 Mm | 6.7 | 3.4 | 3.6 | 2.0 | 10.4, 13.0 | 1.19, 1.07 | 1.25, 1.31, 1.31 | 1.7, 1.9 | 0.7 |
|  | 3; 0 | 300 Mm | 7.0 | 3.5 | 3.7 | 2.0 | 9.7, 12.9 | 1.19, 1.08 | 1.30, 1.38, 1.39 | 2.0, 2.0 | 0.7 |
|  | 3; 0 | as B^0.56 | 7.6 | 3.6 | 3.5 | 1.8 | 9.3, 13.2 | 1.17, 1.05 | 1.30, 1.41, 1.45 | 2.1, 1.7 | 0.7 |
|  | 3; 0 | 8·10⁴ erg/s, 300 Mm | 9.0 | 4.0 | 4.4 | 2.9 | 12.8, 17.4 | 1.24, 1.19 | 1.34, 1.39, 1.40 | 1.9, 2.2 | 1.6 |
|  | 3; 0 | 8·10⁴ erg/s, as B^0.56 | 9.0 | 4.1 | 3.6 | 2.6 | 14.5, 17.9 | 1.18, 1.16 | 1.30, 1.39, 1.43 | 2.0, 1.7 | 1.6 |
|  | 3; 0 | 10·10⁴ erg/s, 126 Mm | 9.0 | 3.7 | 3.6 | 3.4 | 15.8, 20.4 | 1.25, 1.23 | 1.21, 1.22, 1.22 | 1.1, 2.0 | 1.6 |
| day 4018 | 0; 3 | 126 Mm | 52 | 4.4 | 2.5 | 2.4 | 10.8, 11.8 | 1.51, 1.51 | 1.30, 1.28, 1.23 | —, — | 1000 |
|  | 0; 3 | as B^0.56 | 11.9 | 3.2 | 3.4 | 1.9 | 16.3, 16.3 | 1.04, 1.13 | 1.17, 1.22, 1.26 | 1.0, — | 1.9 |
|  | 0; 1.5 | 126 Mm | 39 | 4.3 | 2.8 | 1.8 | 6.4, 7.6 | 1.50, 1.48 | 1.44, 1.42, 1.39 | —, — | 300 |
|  | 1.5; 3 | 126 Mm | 10.7 | 3.1 | 3.4 | 2.2 | 13.2, 15.9 | 1.21, 1.14 | 1.17, 1.20, 1.20 | 1.0, 2.2 | 2.3 |
|  | 1.5; 1.5 | 126 Mm | 10.7 | 2.9 | 3.3 | 1.7 | 9.7, 12.2 | 1.18, 1.05 | 1.17, 1.22, 1.23 | 1.1, 2.0 | 1.3 |
|  | 1.5; 1.5 | as B^0.56 | 10.7 | 3.0 | 3.1 | 1.5 | 9.6, 12.7 | 1.13, 0.97 | 1.23, 1.32, 1.33 | 1.3, 1.4 | 1.3 |
|  | 3; 0 | 126 Mm | 10.7 | 2.8 | 3.5 | 1.9 | 12.0, 13.1 | 1.10, 1.05 | 1.13, 1.15, 1.17 | 1.1, 1.7 | 0.8 |
|  | 3; 0 | 200 Mm | 10.7 | 2.9 | 3.4 | 1.9 | 12.0, 12.9 | 1.13, 1.06 | 1.19, 1.23, 1.24 | 1.3, 1.9 | 0.9 |
|  | 3; 0 | 300 Mm | 11.8 | 3.0 | 3.4 | 1.8 | 12.1, 12.8 | 1.13, 1.06 | 1.23, 1.28, 1.28 | 1.4, 1.9 | 1.0 |
|  | 3; 0 | as B^0.56 | 11.8 | 3.0 | 3.4 | 1.8 | 12.1, 13.1 | 1.10, 1.04 | 1.21, 1.29, 1.31 | 1.4, 1.6 | 1.0 |
|  | 3; 0 | 8·10⁴ erg/s, 300 Mm | 11.8 | 3.4 | 3.4 | 2.7 | 16.4, 17.1 | 1.19, 1.17 | 1.26, 1.29, 1.27 | 1.3, 2.3 | 2.0 |
| day 8036 on 115 × 128 cells, 200 h | 0; 3 | 126 Mm | 39 | 5.4 | 2.4 | 2.5 | 11.1, 12.3 | 1.52, 1.41 | 1.42, 1.38, 1.32 | —, — | 37.7 |
|  | 0; 3 | as B^0.56 | 11.5 | 3.9 | 3.0 | 2.0 | 15.6, 14.3 | 1.01, 0.90 | 1.20, 1.26, 1.27 | —, — | 1.0 |
| the same, 120 h | 1.5; 1.5 | 126 Mm | 12.0 | 3.8 | 3.6 | 2.4 | 10.8, 12.5 | 1.26, 1.06 | 1.29, 1.30, 1.26 | 0.8, 2.0 | 1.2 |
|  | 1.5; 1.5 | as B^0.56 | 13.3 | 4.0 | 3.0 | 1.8 | 11.1, 12.9 | 1.18, 0.97 | 1.32, 1.37, 1.37 | 1.2, 1.4 | 1.1 |
|  | 3; 0 | 126 Mm | 6.3 | 3.2 | 4.2 | 2.3 | 10.1, 13.6 | 1.20, 1.05 | 1.19, 1.25, 1.25 | 1.4, 1.8 | 0.6 |
|  | 3; 0 | as B^0.56 | 8.7 | 3.8 | 3.4 | 1.8 | 9.4, 13.8 | 1.19, 1.03 | 1.31, 1.42, 1.46 | 2.3, 1.6 | 0.8 |
| The Sun at its minima | | | 5–15 | 3–10 | 3–4 | 2.0–2.8 | 7–10, 9–12 | 1.36–1.59, 1.09–1.55 | 1.4–1.65 | 2.4, 2.3 | |

Both laws hang on the small-scale field, in opposite ways. By this one the heat of the network gets the less high, the shorter the lines
are that it goes up; by the other what goes with the flux of the map is left all along the lines, and more of it gets high: of what the
closed lines of day 8036 get this law leaves 1.0% above 1.35 R on the bare map and 0.4% with 3 G of rings, the other 1.6 and 3.1%. So at
1.5 R this law goes from 1.36 MK down to 1.22 and the other from 1.29 up to 1.41, where streamers have 1.4–1.65. They cross with
somewhat less than 1 G of rings; with half of the Sun's field, 1.5 G, the two stars are alike within 0.1 MK from 1.35 R up, that of the
other law a little hotter.

Three things follow.

*How far up the heat is left* the temperature at 1.35–2 R tells, and how it rises along the legs of high lines. Within 126 Mm it is left
too low: 1.1–1.25 MK on the stars with 3 G of rings, where streamers have 1.4–1.65, and on high lines a rise by 1.1–1.4 MK for a radius
in place of 2.4. The same heat left within 300 Mm makes 1.30–1.39 MK on day 8036 and 1.23–1.28 on day 4018, and a rise by 2.0 and 1.4.
More heat does not. With twice as much, 10⁵ erg/s a maxwell within 126 Mm, the star of day 8036 has 1.21–1.22 MK up there as before, and
with 8·10⁴ within 300 Mm in place of 5 it is no hotter either, 1.34–1.40 MK and on day 4018 1.26–1.29. (By the steady states of single
lines it should be, by 0.06–0.15 MK; why the gas of a star only grows denser is open.) So the stars ask for 300 Mm at the least. Single
lines in their steady states, on eight maps with rings or patches and held against all that is measured at once, ask for 200–350 Mm if
one abundance of iron stands in the losses and in the densities (for more by the losses in use and the densities as printed), but
anything from some 150 Mm to no fall at all does within the spread of the measurements. So 126 Mm are too short, and how much longer the
way is a quiet day hardly tells.

*How much heat comes up* the density and the light tell: the one goes as c^0.6, the emission measure as c^1.2–1.4, and neither knows the
length. But what density the Sun has hangs on its iron. By tomography the stars are as dense as the Sun or a little denser, 9–12·10⁷
cm⁻³ at 1.055 R on high lines and 13·10⁷ on low ones for its 7–10 and 9–12. Tomography, though, sees the light of iron and, by the
papers on its method, takes it to be four times as abundant as in the photosphere ([Vásquez et al.
2010](https://doi.org/10.1088/0004-637X/715/2/1352); Lloveras et al. do not say what they took), and its densities go as one over the
root of that. What does not hang on iron has more gas. Quiet streamers have 2.0·10⁸ cm⁻³ at 1.055 R and 0.5·10⁸ at 1.2 R by the ratios
of spectral lines and by polarized light (Del Zanna et al. 2018, read off their figures), the belt of the stars 1.4 and 0.34·10⁸; and
the stars scatter 0.4–0.65 of the light that the eclipse of 2 July 2019 had at 1.15 R over the equator, 0.3–0.55 at 1.5 R (Boe et al.
2021). On that day the iron of the quiet corona was that of the photosphere ([Del Zanna et al. 2023](https://arxiv.org/abs/2212.11889)).
On the iron of the photosphere stands the emission measure of the Sun as well, 2.2–2.4·10⁴⁹ cm⁻³ at 0.5–2 MK, of which the star has two
fifths; a corona as tomography has it would have 0.4–0.7·10⁴⁹, the same factor of four below it. With one and the same abundance of iron
in the losses, the densities and the light, single lines of the field ask for 5.5·10⁴ erg/s a maxwell where there is four times the
photosphere's iron, for 6.3·10⁴ where there is twice as much, which is about what the losses in use stand for, and for (8–9)·10⁴ where
there is as much. So 5·10⁴ is right within a factor of two, and rather too little than too much.

The stars say the same. With 5, 8 and 10·10⁴ erg/s a maxwell (within 126, 300 and 126 Mm, day 8036, 3 G of rings) the belt has 1.4, 1.8
and 2.2·10⁸ cm⁻³ at 1.055 R and 0.34, 0.52 and 0.63·10⁸ at 1.2 R, for the 2.0 and 0.5 of quiet streamers; at 1.15 R over the equator it
scatters 3.9, 6.1 and 7.2·10⁻⁷ of the brightness of the middle of the disk, for the eclipse's 6–9; its emission measure is 0.9, 1.5 and
2.1·10⁴⁹, for the 2.2–2.4 that the Sun has with the iron of the photosphere; and between 1.5 and 3.7 R there are 2.1, 2.9 and 3.4·10⁴⁰
electrons, for 2.0–2.8.

*Which kind of law it is* a quiet day does not tell: with 300 Mm this one does on the stars what the other does, within 0.06 MK from
1.35 to 2 R, and with 8·10⁴ erg/s a maxwell in both they are as near to each other, in the temperature, the density and the light.

Both numbers of the law were chosen on smooth maps, where the heat of the network goes up long lines. On a map with the Sun's
small-scale field the length comes out too short. The constant, on either map, is too small by up to two times, unless the corona holds
four times the iron of the photosphere. Some 8·10⁴ within 300 Mm would bring the star near to most of what was measured, if the iron is
that of the photosphere: but for the gas at 1.35–2 R, which stays at the cool edge of the streamers, and the emission measure, two
thirds of the Sun's. (These numbers were picked after the comparison, so that this is no test of them.) On the smooth maps of the other
links, where the heat of the network goes up long lines, they would make the closed corona 2.1–2.3 MK hot. So the old ones stay until a
star in 3D has that field in patches, which on single lines ask for up to a quarter less heat than rings do (17–25% on the map of day
8036, 0–9% on that of day 4018), and until one abundance of iron stands in the losses and in all that the star is held against.

On loops whose plasma was measured the law can be tried without the rest of the model. Xie et al. (2017) have 38 warm ones in active
regions, 59–393 Mm long, by Hinode/EIS, their lengths and fields by force-free extrapolations (`data/loops/xie2017.json`; `npm run
checks`). With the field falling from the feet e-fold in 7% of the length, as in their figures, the balances by the law, lasting or not,
have at their tops 0.94 of the measured temperature in the median, 0.77–1.12 of it in the middle two thirds of the loops, and 1.11 of
the density, 0.62–1.69; with half the constant 0.75 and 0.77, with twice 1.24 and 1.72. Which of them are the hotter ones the law does
not say: they are all measured at 1.4–1.95 MK, it gives them 1.1–2.85. They are the bright loops of a region, though, denser than any
static state as hot; the corona between them is some two times thinner (Brooks 2019). Of the 38 loops 28 have a balance that lasts.

A quiet square centimeter of the star gets 1.9·10⁵ erg/s, where the quiet Sun loses 3·10⁵ within a factor of two (Withbroe & Noyes
1977), or (1.7–2.6)·10⁵ on two days of September 2019 without active regions, by their rule that a loop loses two to three times what
its corona radiates (Mondal et al. 2023). By the balances of tomography alone that is rather too much on quiet loops: above 17 Mm they
ask for (0.5–1.5)·10⁵ (Lloveras et al. 2020), a fifth more with the iron of the photosphere, and most of what the law sends up is left
there, 1.2·10⁵ on the star with the Sun's small-scale field. By the density and the light, told above, it is rather too little.

Against the law speaks a fit to the microwaves of eight active regions, by which the heat falls steeply with the length of a line and
hardly follows the field (Kuznetsov et al. 2025; for one region the same group found nearly F ∝ B, Fleishman et al. 2021). And it cannot
give the quiet loops that cool with height, 20 and 10% of the legs at two minima (it makes some of the long ones, none of the short),
for those want nearly all of their heat left low, in the models tried within 3–28 Mm of their feet (Schiff & Cranmer 2016).

On the lines of the global field (stages 2 and 4) B at the foot is |B_r|, the flux that comes out of a unit of the star, and the foot is
as wide as the surface that it comes out of (`upright`). The cells there are 9–13 Mm wide in stage 2 and 14–20 in stage 4; the field on
them at the photosphere is what is left on average of a network that stands upright, and leans: at a minimum its radial part is a
quarter to a third of it in the median. By |B| instead the light of the star, drawn against its flux and followed down to none on the
map, came out at nothing by the law of 28–31 December 2026 (8·10⁴ within 20 Mm), −0.1·10²⁷ erg/s from the side toward us, where |B_r|
gave 1.6 and the Sun has 1.3. Over its lowest 1.5 Mm the line keeps the width of the foot, for there TRAC spreads the transition region
in the tubes of stage 4: in a tube that narrows at once the region so spread radiates from less of a surface than the thin one would,
and on cells of 250 km the corona came out 5% too dense where |B_r| is a quarter of |B| at the feet, 15% where it is a tenth; so it is
within 3%. Above that the line takes the width of its own field, the logarithm of the one over the other falling off e-fold in 5 Mm. In
the boxes of stage 5 the lines go down to the chromosphere as they are, and B at the foot is |B|. (The chromosphere under them is heated
as well, each cell like the lowest one of the corona above, and radiates that away.)

That the flux falls with the length of the line, as B/L in the law that stage 2 had until 28 December 2026, was looked for and not
found. Images of the whole Sun on two days say so (Schrijver et al. 2004: L^{−1.0±0.5}), but on long quiet lines the flux grows with the
length or does not change (Mac Cormack et al. 2017, 2022), as it does by waves (Downs et al. 2016); and the L^{−0.99} of 18 loops of
active regions holds for the bright strands in them alone, which fill a sixth of them in the median and the more the longer the loop, so
that nothing is left of the fall over the whole loop (Ishigami et al. 2024). The network's part spread by height, as the model MAS has
its floor (Mikić et al. 2018), was tried and dropped: it heats a line all along where it runs low, from a small-scale field with which
it is not connected.

`steadyLine({ s, B, z, H })` is the state that a line stands in under such a heating, in some milliseconds: the temperature, the
pressure and the flow along it from

d/ds [A q + J (h T + Φ)] = A (H − n_e n Λ), q = −κ₀T^{5/2} dT/ds, J = ρvA the same all along, h T the enthalpy of a gram and Φ that of
its height, dp/ds = ρg_∥,

A ∝ 1/B. The flow belongs to it: between feet of unequal field the plasma runs from one to the other, and what it carries decides
whether there is such a state at all. Its inertia is left out. On the loops of the quiet star it goes at some hundredths of the speed of
sound, on one in twenty at 0.4, where the inertia would count, on those of active regions at a tenth of it in the median and a quarter
at most (with the heat left within 20 Mm, until 31 December 2026, on many at 0.2–0.7 beside the stronger foot; `mach` is returned). The
transition regions are taken by their integral from 0.3 MK down. At rest they radiate the F₀ that is conducted into them, by the
pressure at the foot; with a flow that takes the enthalpy rF₀ up through their top it is F₀ f(r), for what comes up has to be heated on
the way, and what comes down brings heat along: f = 1 + 0.57 r for little r, worked out once for all (`climb`). The unknowns of Newton's
method are u = T^{7/2} at the points, in which conduction is linear, the logarithm of the pressure there, for how it falls with the
height hangs on the temperatures all the way from the foot, the pressure at the first foot and J: a system in which each point feels its
neighbors alone, with two borders, solved in some ten rounds or fewer. (With the stratification of the round before in it, as at first,
each round left 0.7–0.8 of the error, and the solver missed the balance of two in three of 1029 plain arches.) It starts from as much
heat spread evenly over the volume of the tube, after a dozen rough rounds without the flow, and brings the heat to its places at once
or, where that fails or would change the temperature somewhere by more than a quarter or the flow by more than a tenth of the speed of
sound, by halves.

The way may end short of the heating of the line, and then `steady` is false. On long lines between like feet no state near the last one
follows about halfway, and what there is beyond are balances with a strong flow one way or the other, between which rounding would
choose; between unlike feet one of the two wins, and the flow swells. Whether such a balance lasts only the hydrodynamics can tell, and
229 lines were followed by it, for hours to two days, under the law of 28–31 December 2026 (8·10⁴ within 20 Mm), whose heat is left low.
Two things decide. One is the flow: of 48 loops of the star of 100–900 Mm, drawn by chance at a minimum and at a maximum, 32 have a
balance under all of their heating; where its flow is less than some ten times as fast as with the heat spread evenly, 18 of 19 stand;
where it is more, 12 of 13 never come to rest. A flow so swollen feeds on itself: the leg that it cools grows heavier and draws the
more. The other is the temperature: ten of the 120 lines of stage 4 have a balance with a calm flow in which it sags by more than a
fifth between two maxima; eight of them condense within 2–5 hours and the other two never come to rest, for the cooler gas there
radiates the more. So the way ends at such states too, and `steady` tells of balances that last. (It ends as well where the flow would
pass the speed of sound, 11 of 3472 lines of the star and of the boxes under that law: such a balance may last, but the inertia left out
decides what it is.) It is right for 47 of those 48 loops, for 118 of the 120 lines (a line lasts that never condenses and whose hottest
temperature stays within 20%), for 8 of 11 measured loops and for 46 of 50 lines of stage 4 under other heatings, whose hottest
temperatures it has right to 0.7% in the median, from 8% under to 1% over. Between two states on the way the temperature may change by a
quarter at the most, and the less the shorter the step, for otherwise the solver leaps over the end of the way to states far off. Where
the way ends short, the state at 0.98 of it stands in: near its end the state changes ever faster along it, and lines that are nearly
alike would come out unlike. The work done against gravity by what climbs (Φ) counts: without it the lines with a flow came out 3–5% too
hot. Against others: a loop of even section, heated from both feet with an e-folding length s, is hottest at its top as long as s is no
less than 10–26 Mm at 1 MK and 10–37 Mm at 3 for loops of 60–300 Mm, which is 0.75–0.96 and 0.65–0.70 of the lengths of Winebarger,
Warren & Mariska (2003). Why the two part toward the hotter loops is open, for their losses were not compared. They hold every loop with
a cooler top for unstable; by thread.js those whose top is only a little cooler last.

`walker(m, { up, base })` follows the lines of the field in a box of the core from the middle of each cell to where they come down to
the height `base` (`feet`: how long the way is, how strong the field there, and where), or gives a whole line (`line`), by the midpoint
rule in steps of a cell, whichever of its sides the line crosses first. One that leaves the box by a side on its way down is taken to go
straight on to a foot outside. In the arcade of Low (1977), whose lines are arcs of circles, the heating of the cells on lines with
their feet in the box comes out as the law has it on those arcs within 0.1%, that of the others, some of whose ways are guessed, 12% too
high in all (0.98–1.46 of it in 98 cells of 100; with 20 Mm, until 31 December 2026, 10% too low and 0.38–1.3). `atmosphere(m, u, law, {
up, base, chromosphere, conduction })` makes the corona of a box with it: the heating of each cell, by its field and the ways to its
feet, and its temperature and pressure, those of the state of its line at the share of the way at which it lies, one state for all the
lines whose first feet come down in the same half of a cell and their last in the same cell. A line that goes up and out of the box is
taken to go on beyond it for as long again and to come down in a field like that of the foot it has. The chromosphere has one pressure
at a height, and the corona begins where that of the line is the higher one: under hot loops the transition region lies lower. The
plasma starts from rest. The map of the heating stays as the starting field made it. In a flare or an eruption, over minutes, the
heating hardly matters any more; a run over hours in which the field changes much would need it anew.

## The plasma along field lines (`thread.js`, `threads.js`, `supply.js`, `prominence-run.js`, `prominence-worker.js`)

`thread(geometry, settings)` holds one tube: `geometry` = { ds (cm), area (the n + 1 faces), gravity (n cells, cm s⁻², along +s),
heating (n cells, erg cm⁻³ s⁻¹, may change between steps) }, `settings` = { chromosphere (the floor T, K), courant, trac,
conduction (κ₀, 0 for none), radiation (false: no losses and no heating) }. It keeps ρ, ρv and E per unit volume in cells;
`set(n, T, v)` fills them, `step(dtMax)` advances by the sound speed's step: two stages of HLLC fluxes from limited linear states
(ρ and v by minmod, p about the trapezoidal hydrostatic balance p_{i+1} − p_i = (ρ_i g_i + ρ_{i+1} g_{i+1}) ds / 2, which keeps a
discrete equilibrium at rest to round-off), the area term p ∂A/∂s and gravity; then conduction (backward Euler, κ at the old
temperatures, a tridiagonal solve) and radiation with heating (backward Euler in each cell by safeguarded Newton) over the same dt.
A cell across which the flow loses more than the cell's own speed of sound gets no slope in v: it is a shock, not a gradient. With
the slope, the faces of a single dense cell between two converging flows moved inward at half the flows' speed; where the flows
were faster than sound HLLC took them alone, the cell's pressure never entered a flux, and the cell swallowed both flows for as
long as they lasted. Without it, two streams of cold gas meeting in one cell form the slab of two isothermal shocks (`checks.js`).
TRAC's cutoff is found before each step, from all the cells of the line: at the edges of a thread it is needed as much as at the feet
(below). The ends are closed walls under the chromospheres. `hydrostatic(geometry, T, p0, at)` gives the densities of that discrete
balance.

`threads.js` reads a magnetofriction run (`readFriction`: the grid, A from state.bin, B), finds its dips and filaments
(filaments.js), and picks the lines: for the largest filaments first, dip cells at random, the line through each followed both
ways by RK4 down to the photosphere (`through`), kept when closed and of a length in range, with the depth of its deepest dip
(`dipDepth`). `tube(line, …)` resamples it on cells, stands its feet upright, adds the chromospheres, the heating by the law and the
line's steady state under it. `prominence-run.js` hands the tubes one at a time to a pool of workers (`prominence-worker.js`), which run
each from that state in hydrostatic balance (with the heating of Luna et al. from 1 MK), sample it every `every` minutes and return the
samples, the pictures and the final state.

By the law next to nothing condenses on these lines, so their cool gas has to be brought (`supply.js`). `lowest(tube)` finds the deepest
dip of a line, or its top where it has none, and the foot from which the way there is the lower one. `lift` puts a column of gas at the
temperature of the chromosphere into it, at the pressure that is there. `streams` draws jets from a file of measured ones, as often as
they were seen and at random times, and `pour` brings their mass, their momentum and their heat into the lowest megameter over the foot.
`thread` marks the gas that has not been over 0.5 MK since the start (`cold`, carried along with the mass; gas thrown up at 100–200 km/s
passes 0.1–0.5 MK in its shocks and is cold again within seconds), by which the reports tell what of a thread came up cold and what
condensed.

What becomes of a thread follows from the steady states of the two sides of its line (`exchange`). Each is a line between a foot and the
thread, whose edge is a transition region as that of a foot is, and the flow that `steadyLine` finds between them ends in the thread or
comes out of it. What one side presses more than the other pushes the thread up the slope, until its own weight along the line holds it
or it goes over the rim of its dip. Of the 50 lines of stage 4 that dip by 1 Mm or more 43 hold a thread of 3·10⁻⁵ g cm⁻² so, half of
them within 4 Mm of the bottom. What holds it there is its weight, so that only 34 hold one of 10⁻⁵ and 48 one of 10⁻⁴, and a thread
that wastes is pushed out in the end. Where it rests, one of 3·10⁻⁵ gains or loses by the day less than it weighs, −0.2·10⁻⁵ g cm⁻² in
the median, from −2 to +2 on nine lines of ten: the flow goes from the end beside which more heat is left to the other, and the thread
loses where a volume 5 Mm over the feet gets less than some 2.2 times the heat of one beside it. The hydrodynamics on cells of 500 km
has it so within 11% (`npm run checks`): 2.27·10⁻⁵ a day for 2.54 between feet of 25 G, −2.39 for −2.60 between feet of 3 G, 1.01 for
1.08 between feet of 100 and 5 G, where the thread comes to rest 4.3 Mm off the bottom in both.

That edge is hard to resolve: at 0.1 dyn cm⁻² it is some 50 km thick at 10⁵ K and 10 km at 4·10⁴. Under a heating that wastes them,
B^1.56 in a volume, a thread of 3·10⁻⁵ g cm⁻² loses 3.1 and 1.8·10⁻⁵ a day by the solver on two lines of 410 Mm, and by the
hydrodynamics on cells of 40 km at its edges 2.9 and 1.4 (from the sixth hour to the eighth). With TRAC on all of the line it loses
2.7–3.0 and 1.5–1.6 on cells of 1000 and of 500 km. With TRAC kept to within 20 Mm of the feet, so that the gas that condenses can cool
freely, it loses 0.4–0.6 on the one and gains 0.9 or keeps what it has on the other: the losses of an edge that is spread over whole
cells are too large, and so the thread gathers gas that it should not. Where much heat is left at the feet and threads grow, by 14 and
25·10⁻⁵ a day for the solver, both ways have it within a tenth. So TRAC acts everywhere, at the price that the inside of a falling blob
shorter than some 5 Mm mostly stays at 22–31 kK where the floor is 20 (three in four of the longer ones reach it), and that some 3·10⁻⁶
g cm⁻² of a thread, 8·10⁻⁶ at most, lie in its two spread edges, which weigh next to nothing on the Sun: the worker counts them with the
thread, and one of less than some 0.5·10⁻⁵ g cm⁻² cannot be followed on cells of 500 km. On cells of 1000 km even a heavier one is lost
from sight in a dip of over 14 G, for its spread edges leave no cell of it under 35 000 K while 2·10⁻⁵ g cm⁻² still lie there; on cells
of 500 km they do.

## The MHD core (`mhd.js`, `eos.js`)

`mhd({ cells, extent, eos, boundary, courant, limiter })` holds ideal MHD on a grid of 1–3 dimensions, Cartesian here and a piece of a
spherical shell or the whole with `sphere` (below; a direction of one cell has no fluxes and its field component sits at cell centers),
in units with p_B = B²/2. Cell arrays ρ, ρv, E and, in active directions, the field on the faces; three ghost cells per side, filled
axis by axis (periodic, outflow, or a `wall`: the mirror image of the cells inside with the normal velocity and the normal field
reversed, and no tangential E on the wall's edges — a closed, perfectly conducting wall along which the field lies). A step: the CFL
limit from the fast speeds, then the four stages of SSP-RK3, each: ghosts, primitives (the cell field the mean of its faces, p from the
equation of state), HLLD fluxes across the faces of every active direction between the states that quartics give there (below; the
normal field from the face), the first order in their place around a cell that they would empty, the EMF on the edges from those fluxes
upwinded by the mass flux (Gardiner & Stone 2005), the flux of the energy brought in line with these EMFs (below), then the cells by
their fluxes and the faces by Stokes over the edges. The side of each EMF gradient is weighted as Athena++ weighs it, 1/2 + 1024 × the
Courant number of the mass flux within [0, 1]: fully upwind for any real flow, an even mean where there is none. A hard choice by the
sign of the flux would be made by round-off wherever the flux vanishes by symmetry, and broke the mirror symmetries of the GEM problem
at 10⁻⁵ within ten steps; weighted, they hold to 10⁻¹¹ up to t = 10. For the same reason the fast speed takes its discriminant as (a² −
b²)² + 4a²b_t²/ρ, which has no cancellation where the sound and Alfvén speeds meet along the field. `set(state, potential)` starts it
from functions of position, the face field as the curl of a vector potential so that ∇·B = 0 to round-off. The equation of state is all
the core knows of the gas: `eos.js` gives p(ρ, e), e(ρ, p), c_s²(ρ, p) and T(ρ, p), in JS and as WGSL, so other gases plug in without
touching the core.

### The order of the scheme

Until 25 December 2026 the states on the faces came from lines under the MC limiter, with SSP-RK2 and two ghost cells; `limiter:
'mc'` (or `'vanLeer'`) still gives that, but for the flux of the energy (below), the first order around cells that a stage would
empty and, in 3D, a step bounded over all axes together as well. What a scheme smears off a field comes from the jumps it leaves
between the two sides of each face, and lines leave h³/4 times the third derivative of a smooth field: a force-free field that
turns by θ a cell lost a quarter of θ⁴ of its energy with each cell it crossed, and one at rest as much with each cell that an
Alfvén wave crosses. Now each variable on each side of a face comes from a polynomial of the fourth degree over five cells, (2a −
13b + 47c + 27d − 3e)/60, under the monotonicity-preserving bounds of Suresh & Huynh (1997, MP5); the jump is h⁵/30 times the
fifth derivative. In gravity the pressure is taken as its departure from the discrete balance carried out from the cell over those
five, so an atmosphere stays at rest to round-off as before. On unequal cells the polynomial goes from cell to cell as if they
were equal.

| | by lines | by quartics |
|---|---|---|
| A force-free field that turns once in 32 cells, carried four turns: energy lost | 5.2% | 0.058% |
| Flux ropes in balance on 32² cells, at rest for five Alfvén times / carried obliquely for two | 2.3% / 2.0% | 0.012% / 0.019% |
| A force-free field in 3D on 24³, at rest for three / carried for one | 4.8% / 2.4% | 0.035% / 0.023% |
| Circularly polarized Alfvén wave at 30° on 32 × 16 after a period, L1 error | 3.7·10⁻³ | 5.6·10⁻⁵ |
| The same along (1, 1, 1) on 24³ | 8.8·10⁻³ | 3.0·10⁻³ |
| The heat behind 15 shocks across 36–200 G at 200–3000 km/s, off by, on average / at most | 2.7% / 11% | 1.2% / 5.1% |
| The flux the GEM problem has reconnected by t = 40 on 64 × 32, 0.511 on fine grids | 0.439 | 0.493 |

The scheme as a whole stays of the second order, for it takes the velocity and the pressure of a cell from the means of what is
conserved, the fluxes from the middles of the faces and the field of a cell as the mean of its two faces. The wave along (1, 1, 1)
shows it in 3D, in 1D a sound wave that is not small (orders 2.5 to 2.1 at an amplitude of 0.2 on 16 to 128 cells). But these
errors shift a wave and hardly wear a field down.

What the grid takes from the field turns to heat in the two cells beside each face, as the jump between the two sides of the face
times the difference between the cells. By quartics the two need not have one sign. Where the field drops within a cell, as at the
edge of a rope, some jumps ran against the difference and took the heat of the gas instead, in a plasma of low β nearly all of it
within a few steps, while the cells beside got as much more. So the jump of the field is kept between none and the difference of
the cells. ENO reconstructions have this property by themselves, WENO and the lines of MC have not (Fjordholm, Mishra & Tadmor
2013). It takes next to nothing from the smooth fields of the table (a rope at rest loses 0.012% of its energy instead of 0.010%)
and 3% more from a loop of field with a sharp edge. To spread the heat among the neighbors instead did not do: well inside the
rope cells still lost theirs, for the scheme fed the field with it. With the rule, round-off breaks the mirror symmetries of the
GEM problem on 64 × 32 at 10⁻⁵ by t = 40, instead of 10⁻¹⁰; applied to the velocity as well, the rule made nothing better and
raised that to 2·10⁻⁴.

A step has four stages instead of two, each dearer, but it may span up to 1.75 times as much time (less where conduction or the
flow sets it). Side by side a unit of time takes the integrated GPU a fifth to a quarter more than by lines, the JS core half as
much again in 3D and 70% more in 2D. Cells half as wide would take 8 to 16 times as long.

What was tried on the way, all on the same problems:

- *Other polynomials.* The piecewise parabolic method with its first limiter cuts smooth extrema off and saved only a factor of 5
  to 14; with the later one, which keeps them, it smeared least of all, but decides by comparisons that round-off can tip, and
  lost the mirror symmetries of the GEM problem at once. WENO-Z smears as little as MP5, but overshot a hundredfold jump of the
  density by a quarter, where MP5 overshoots by 1%, and got the heat of the shocks above wrong by 6%.
- *The bounds of MP5.* They weigh the second differences of neighboring cells against each other, by a factor of 4 in the
  original, and hand the noise of the neighbors on more than five times as strong. The sheet of the GEM problem, two cells thick,
  began to flutter by itself, up to 10⁻³. With a factor of 2 it does not, and nothing else is lost. Another factor of 4 bounds how
  far a face may lie beyond the cell by the difference behind it; a profile carried over ν of a cell in a stage stays monotonic
  only if ν times one more than that factor is at most 1, and a stage here crosses up to 0.35 of a cell. With 4 the thin gas
  beside a dense slab came out up to 40% too thin. The density and the pressure have 1.86 now, which keeps the slab exactly; the
  velocity and the field keep 4, for with less the shocks across a strong field heat the gas worse (1.9% off on average instead of
  1.2%). The ν that counts is the sum over the axes: a dense ball carried along a diagonal, faster than the waves of the gas
  around it, still left that gas up to 41% too thin, until the step was held so that the flow by itself crosses no more than 0.7
  of a cell over all the axes together. With that the gas keeps its density within 0.2%, by balls of 30 to 1000 times its own at
  Mach 1.1 to 22. And at a minimum the bounds take a smooth extremum for granted: beside a cell a tenth as dense as its neighbors
  they allowed a face fifteen times denser than the cell. At the foot of a flare, in gas drifting at 10 km/s, such a cell lost its
  mass through that face at a steady rate, however little was left; it was empty within a second, and the run on 1024² broke down
  at 138 s. So the density and the pressure on a face are at most 2.86 times those of the cell, as much as the bound of 1.86
  allows where the profile is monotonic. In ragged gas, each cell between a thousandth and one, drifting slowly at one pressure,
  the thinnest cell had fallen to between 0.14 and 0.0008 of its density; then it kept 0.95 of it. The other way round a thin cell
  between dense ones could get a face with a thousandth of its own density, over which Alfvén waves go thirty times as fast as the step
  allows for. Where gas parted from such a cell along a strong field, a trace of field across it grew twentyfold a step, and heat came
  out of nothing: 228 times the energy in a box of six cells (`checks`). It is rare, and was found with loops left without heat. Since
  31 December 2026 a face with less than a quarter of its cell's density takes the mean of the cell, and the ragged gas keeps its
  thinnest cell whole; the runs told of here are older. A small flare (192 × 288 cells) repeated with it has the same reconnected flux
  within 2% for 80 s, 5% more at 100 s and 18% more at 120, when plasmoids make any two runs part.
- *Time.* SSP-RK2 feeds the waves that the quartics no longer damp: a field carried across the grid gained energy. The SSP-RK3 of
  four halves of a step (Kraaijevanger 1991; Spiteri & Ruuth 2002) keeps a monotonic profile monotonic at twice the step of the
  common one of three whole ones (in the linear theory it bears 1.74 cells in 1D against 1.43). A signal may cross 0.7 of a cell a
  step along any axis and twice that over all of them (the flow alone 0.7, see above): the linear theory allows 0.99 along each
  axis on the diagonal of a 3D grid, but from 0.8 on the shocks overshoot, and where the field holds thousands of times the
  pressure that is too much heat behind them.
- *The EMFs on the edges.* The upwind constrained transport of Mignone & Del Zanna (2021), with a reconstruction of its own to the
  edges, changed none of the numbers above by more than a tenth, so Gardiner & Stone's EMFs stayed.
- *Thin cells beside dense ones.* On the face between them a high order sees much of the dense one's density, and a flow through
  it can carry more out of the thin one than there is: clumps a hundred times denser than what they fly through broke every run
  within a few steps. And in flows faster than the waves a cell could lose all its heat, which the floor of the pressure hid. So a
  stage whose fluxes would take more than three quarters of its mass or of its pressure out of a cell works the fluxes on all
  faces of that cell out again from the means of the cells (Lemaster & Stone 2009; AthenaK has it too, for cells that would come
  out negative). In the standard tests this never happens; the test with clumps a thousand times denser than what they fly through
  needs it 79 times in 226 steps of 2304 cells and goes through.

Where flows converge on a cell, the slope of the normal velocity moves its faces inward, at v against its middle, while HLLD lets
the cell's total pressure P = p + b_t²/2 move them outward at (P − P*)/(ρ(v + c_f)) at most (P* the pressure around it, c_f the
faster of the fast speeds of the two sides). A cell pressed harder than both its neighbors that could not expand so even at P =
2P*, that is with 2ρv(v + c_f) > P, gets no slope in its normal velocity. With the slope, a single cold cell at rest on the grid
between two flows, radiating the heat of their collision away, swallowed them both: two streams of 10⁴ K ended in one cell, 12
times too dense, where they now build the slab of two isothermal shocks. Both halves of the condition count. A threshold in the
cell's own speed of sound, which is enough in thread.js, left the trap open in a strong field: at half that speed a sheet of one
cell under a slow flow of hot gas still grew 2.4–2.8 times too dense in 20 minutes (`checks.js` holds both cases). And without the
maximum of the pressure ordinary shocks, inside which it is monotonic, lost their slopes too: the error of one along a strong
field grew 2.5 times.

What the total energy leaves after the magnetic and the kinetic is the heat of the gas only while they are not many times larger:
whatever the grid smears off the field and the flow as it carries them ends there. A force-free field that turns by θ a cell lost
0.27 θ⁴ of its energy by lines with each cell it crossed (measured at 32, 64 and 128 cells a turn), 5% over four turns at 32 cells
a turn, and that alone took plasma of 1 MK and 10⁹ cm⁻³ to 7 MK at 36 G and to 50 MK at 100 G, and broke flux ropes of 100 G at
rest down within a minute, in double precision as in single. So each stage also carries the internal energy by its own equation,
∂e/∂t = −∇·(e v) − p ∇·v, with HLLD's mass flux and the velocity of its contact at the faces, and where the pressure is less than
`share` = 1/8 of the magnetic and kinetic energy of the cell or a neighbor, that equation gives the internal energy and the total
follows it. What the grid smears off there is then lost from the budget instead of heating the gas. Elsewhere the total energy
gives it as before. The remedy is an old one: Enzo keeps such a dual energy for hypersonic flows (Bryan et al. 2014), and MURaM
does without the total energy for the sake of the low-β corona (Rempel 2017). It is the internal energy and not the entropy that
is carried because a cell where two gases of one pressure mix keeps e but not p/ρ^γ: at the edge of a prominence a hundred times
denser than the corona it would get seven times the pressure.

Where energy is truly lost to heat the total energy must still give it. `watch` finds such cells at the start of a step from the
differences across each, and they and the cells beside them keep what the total leaves (unless that is colder both than the other
equation gives and than half the coldest neighbor):

- A shock across the field. A weak one of velocity jump Δv turns about Δv³/4c_f per mass into heat; the flow is taken for one
  where that is more than about a hundredth of what the gas has, (Δv/c_s)² Δv/c_f > 0.01, and more than lines smear while it
  passes, ρΔv³ > 1.6 B² θ⁴ |v| (quartics smear 40 to 90 times less; the bound was kept, on the safe side). Without the second half
  the noise of a coarse grid passed for shocks at 100 G and more.
- A shock along the field: over the cell the flow runs into itself along the field line by more than a tenth of the sound speed,
  and the pressure changes along it, beyond the weight of the gas, by more than a fifth. Along it, for across it a pressure held
  by the field may jump with no shock.
- A current sheet as thin as the grid keeps one: the current changes within a few cells, h²|∇²J| > 0.2 |∇B|, and its field weighs
  against the gas, (|∇B| h)² > 0.01 p. The ratio is 2/w² in a sheet of half-width w cells, whatever field runs along it, θ² in a
  field that turns smoothly by θ a cell, and next to nothing at a null, where the field is steep and any current noise. The angle
  alone, tried first, lost up to half of the heat of sheets with a strong field along them, for that field dilutes it, and took
  ropes of 25 cells a turn for sheets; with |J| in place of |∇B| the nulls were marked too. At 0.2 the flow and the heat get 102%
  of what the field of a sheet loses that only the grid reconnects, with no field along it, and 107% with one twice as strong (by
  lines 103 and 104%); at 0.4 they miss up to a tenth.

Shocks across, along and at an angle to fields of 10–100 G then heat the gas within 1% of their jump conditions (2% across 100 G,
by lines 4%), and a sheet reconnected by explicit resistivity heats it as the total energy alone did to a few parts in 10⁴. Two
costs remain. A field that turns within fewer than about 16 cells is still taken for a sheet and heated by what the grid smears
off it (by lines within 20, and in spots 24). And just above the threshold, at β = 0.13–0.3, the total energy still warms the gas
by what the grid smears: over 100 Mm at 32 cells a turn by up to a quarter with the lines, by 0.1% with the quartics. All the
tests compare pressures and not energies, for the zero of the internal energy, once it includes the ionization, is a choice.

The energy has to travel with the field that holds it. The EMFs on the edges move the field, but the flux of the total energy
across a face carried the EMF of that face's own Riemann problem. The two differ by no more than the errors of the scheme and its
smearing where the field jumps; the energy they carry, though, is that difference times B itself, and where the field holds
hundreds of times the heat of the gas that is enough to boil one cell and leave the next with less than none. No cell is left with
less than none, so those were lifted and the excess stayed: heat out of nothing. The cross-section of a rope of Titov & Démoulin,
at rest in a plasma of β 4·10⁻⁴, whose field along it ends at an edge that no grid resolves, came out with 2.1, 2.5, 4.3 and 6.8
times as much heat as its field had lost there, on 48², 64², 128² and 256² cells. The inconsistency is known: Martí (2015) holds
it against such schemes wherever the magnetic pressure passes a hundred times that of the gas. The usual cure adds to the energy of
each cell, after the step, the difference between the magnetic energy that the fluxes of the faces would have given it and what it
has (Balsara & Spicer 1999; Tóth 2000; Mignone & Bodo 2006), at the price of the total, conserved no longer. Here the flux itself is
mended (`poynting`): it gets [(Ē − E) × B̄]ₙ more, E the EMF of the face, Ē the mean of those on its edges, B̄ the field of the two
cells beside it on average, less any background. The total stays conserved to round-off, and the difference heats the gas only by
itself times the jump of B. With the jumps of the field kept from running the wrong way (above), the edge of that rope now gives
93–101% on the four grids, and the gas beside it, which had lost up to 99% of its heat, keeps at least 30% in every cell while the
rope rests; beside a rope pushed at a quarter of the Alfvén speed a few cells still fall to 7%. The mended flux costs the GPU 5%
more time in 2D and 8% in 3D.

Gravity is uniform (`gravity`, code units); along it the pressure is rebuilt about the trapezoidal hydrostatic balance, as in
thread.js, and the source uses the same ρ of the cell, so that a stratified atmosphere stays at rest to round-off (HLLD keeps
the stationary contact between two such states exactly). A `hydrostatic` boundary is a closed wall with the atmosphere continued
through the ghosts in that balance at the temperature (p/ρ) of the last active cell. `radiation` = { units, floor, heating }
adds optically thin losses n_e n_H Λ(T) (thread.js's table) and a heating uniform or falling off exponentially along an axis, after
the step, implicitly in each cell (backward Euler in T by bracketed Newton); the equation of state then also gives e(ρ, T).
`units.js` turns a length, a density and a temperature of fully ionized hydrogen into the units of pressure, velocity, time,
field (√(4πp₀), so that p_B = B²/2) and heating rate. The GPU core bakes gravity and the radiation's constants into its shader.
`conduction` = { units, coefficient, stages, saturation } adds Spitzer conduction along the field: the heat flux across each face
from the temperature difference along the face's normal and the transverse gradients at the face, each the limited (MC) mean of
the limited gradients of the two cells beside it (Sharma & Hammett 2007), so heat never runs from cold to hot; the flux along the
field is saturated as q/(1 + |q|/q_sat) with q_sat = 0.4 n_e kT (2kT/πm_e)^½ (Cowie & McKee 1977), and each face passes its part
of it. It is advanced after the step in two halves, each a super step of the first-order Runge–Kutta–Legendre scheme, RKL1 (Meyer,
Balsara & Aslam 2014), of s stages, and the step is kept within s² + s explicit limits 1/(2D Σ 1/h²), D = κ/c_v, 2s the most
stages allowed. The limit of a cell takes κ at the hottest of the cell and its neighbors, whose heat may reach it within the step;
where the flux saturates it is that of the limited flux, D/(1 + |q|/q_sat) with |q| from the gradient along the field by central
differences, which is conservative (the flux's slope is D/(1 + |q|/q_sat)²); and the stages carry 2% more than it asks, for at the
very edge they would leave a wave two cells long as it is.

The stages are written by what passes the faces. With q the heat flux at stage j and w = dt/(s² + s), a face has sent Q_j =
Q_{j−1} + (2j − 1) w q since the half began, and the cells have the energy Y_j = Y_{j−1} − ∇·Q_j/j: the recursion of RKL1 in other
terms. What is summed up is the change since the start of the half and not the energy itself: at low β the total energy is mostly
magnetic, so in single precision the stages on it rounded away the thermal energy (with 128 stages a static corona at β = 0.02
cooled by a fifth in a thousand steps; `checks:gpu` now holds it).

Two rules go with the stages, for the conductivity follows T^(5/2). No face conducts better than they carry: they are chosen for
the state at the start of the step, and a flow that presses plasma together may heat it past that within the step. And a sum that
has come to run from the cold to the hot side starts anew, where T changes along the field by more than a fifth within the width
of a cell. RKL1 is fast because it overshoots: a face goes on sending for some stages after T has evened out across it, and where
T differs much from cell to cell that took thin hot spots under their surroundings, and under zero. (Holding the conductivity of
each face over a half cures the spots as well, but then a front of hot plasma has to wait for the next half to get on: plasma of
30 MK running into plasma of 3 MK for three steps came 20 cells far instead of 42. With the rule it comes 41 far.) The second rule
rests at faces held by the first, where κ does not follow T: there the stages make no new extremes by themselves, and sums begun
anew raised teeth from cell to cell. And the rule judges by T as a stage begins: a spot with sharp edges at the pressure of the
plasma around it, some five times hotter if it is one cell wide, ten to fifteen if two or three, may still fall under that in a
step of an unlucky length, and at two to three times these ratios, without TRAC, to next to nothing, to come back in the next
ones. The saved states of the flares hold nothing of the kind: no plasma over 1 MK in them is more than 1.4 times hotter than what
lies a cell away on both sides along its field line.

Until 26 December 2026 it was one RKL2 super step of as many stages, without these rules. RKL2 is of the second order, but of
whatever conduction evens out many times over within a step it leaves half, however fast it should have gone, and in a flare that
is all the heat along the field lines of the exhaust and the loops: the next step starts from it. The two halves of the first
order leave a twentieth on average and about a sixth at most (more of a wave two cells long where the stages are few), at the same
cost. A spot of 20 MK a cell wide in plasma of 2 MK, which a step should cool to 3.3 MK, was left at 16 MK and is now at 3.0; and
plasma of 2 MK pressed together at 600 km/s within some sixteen cells ran away to thousands of MK, and now heats as by steps eight
times shorter, to 6.9 MK in 60 steps (`checks` holds the spot, the front and this). Five seconds of the flare from 60 s on, on
cells of 195 km, against steps eight times shorter: the temperature of the plasma over 5 MK was off by 16% on average and the
X-rays at 1–8 Å by 1.0%, now by 7% and 0.1%, with steps half as long by 1% and 0.1% (the X-rays at 0.5–4 Å by 0.4, 0.7 and 0.1%);
the reconnected flux grew 2.4 and 2.3% too fast, 0.3% with steps half as long. What a step only begins to even out fared better by
RKL2: a sine that falls by half in two steps now ends 3% too low, where it was 1% too high. And the flux saturated face by face,
each by the part of it that the face sees, which turned a strongly saturated flux off a field oblique to the grid: a hot blob in a
field at 10° stretched at 16°, now at 9.7° (`checks` again).

The stages before, run again with it: the prominence on 156 km cells is the same, with cold gas from 72 min on and its mass at 143
min within 0.3%. The eruptions, whose flux saturates, keep their course: on 1, 2 and 3 Mm the mass of the ejecta comes out within
4% and the mean speed of the plasma from the top of the rope within 9%, their energy of motion 8–18% lower. But the flares under
them are 1.3, 2.7 and 2.1 times brighter in soft X-rays, for their plasma stays hotter. That is all due to the flux that no longer
strays from the field: with the two halves of RKL1 but the old flux the X-rays on 3 Mm are those of before within 3%. And a small part
of the thin gas inside the rope, which cools as it expands at the entropy of the corona that it comes from, stays cold for longer: on 1
Mm 10¹² g of it are still under 0.2 MK at 300 s, where none was left before.

`resistivity` η (code units) acts after the step too: J = ∇×B on the edges from the faces, the faces moved by Stokes with E = ηJ, a
field component at cell centers by −∇×(ηJ), the energy by −∇·(ηJ × B), the step kept within 0.45/(η Σ 1/h²). On the GPU these are
kernels of their own (temperatures, what the faces send, the cells, for each stage of conduction with its number in a uniform of
its own; currents, resistive fluxes, cells, faces) with scratch buffers bound at 8 and 10, and the diffusive limit found by a
second atomic maximum.

`mhd-gpu.js` is the same scheme in WGSL, single precision, written for the grid it is given: only its active directions get
kernels, and the boundaries, the limiter and the equation of state's WGSL are spliced in. The variables share five storage buffers
(U: ρ, ρv, the internal energy, B; U0: U at the start of the step; W: v, p and the cell field, then the internal energy per mass
crossing each face, the internal energy by its own equation and the marks of `watch`; F: the fluxes of each direction and the
velocity at each face; E: the edge EMFs) besides the parameters, the state of the step and the stage, so no kernel binds more than
eight. The state holds the internal energy and not the total, which each stage makes up from it and settles again at its end: in
single precision the difference of the total and the magnetic energy would lose the heat of a low-β plasma, while so a static
corona keeps its temperature to round-off in any field (`mhd-device.js` turns one into the other both ways, so the JS core and the
saved states hold the total). A step is a copy U → U0 and one compute pass: ghosts and primitives, the fastest signal over the
cells by an atomic maximum of the bits of positive floats, the step itself (also on the GPU, clamped to the time asked for), the
marks of `watch`, then the stages of fluxes, the search for cells they would empty and the first order around those, edge EMFs and
the energy they carry, cells, faces and the settling of the internal energy. A run goes in groups of up to 25 steps, ten with
conduction, each in submissions of about a quarter of a second, and reads the time back after each; a run whose time stops moving
fails instead of hanging, and any kernel bound wrongly fails at the start (a validation error scope), since WebGPU would otherwise
drop the work without a word. The kernels of the fluxes take one variable at a time, and HLLD works out only the side of the
contact on which the face lies: written as in JS, with all six cells of a face and both sides of the fan at once, they ran out of
registers on an integrated GPU, whose driver then keeps the rest in memory, and were a quarter slower. `mhd-device.js` drives it
from Node through browser.js, starting from the state of a JS core set up with `set` and pulling the result back into that core's
arrays, so the JS core measures what the GPU computed.

A run on the GPU repeats to the last bit, and `checks:gpu` holds it to that: a box with tied, outflow, hydrostatic and open ends
and a GEM sheet between its walls run twice in four calls, first with every step sent to the GPU alone, as a slow one gets them,
then in whole groups. With the third ghost cell it did not at first. The ghosts at the low end of an axis were written twice, once
as copies of the last cell and once in balance, and the two parts of the kernel numbered them from opposite ends, so that the copy
of one thread could land on what another had already put right. With two ghosts both writes fall within one group of threads,
whose writes come out in order on the GPU tried: the code of stage 5 repeats there. Each ghost is written once now. The number of
stages of conduction is chosen for groups of ten steps, no longer for as many as the pace of the machine puts into one submission, and
every group is run to its end: a step past the time asked for leaves the state alone, but it takes anew the resistivity, the
cutoffs of TRAC and the ratio of the two steps, from which the next call starts.

Once runs could be repeated, ropes tied to their walls at β 10⁻⁴, which had seemed to break at random, broke at the same step each
time. The ghosts under a photosphere continue the atmosphere at the temperature of the last cell, and a cell whose heat had fallen
below the rounding of its magnetic energy held exactly none: its density in the ghosts was 0/0. They take the pressure with its
floor now. The run had not noticed either, for the maximum of WGSL passes over what is no number; the search for the fastest
signal now tests the sums themselves, and every state that comes back is looked through before it is measured or saved. A heat
that is no number, as the super steps of conduction may make of a cell next to empty, used to be taken in both cores for one under
the floor of the pressure and set to the floor; now it stays, and stops the run. And as in JS the floors are applied at the end of
each step and before the resistivity, the conduction and the losses, not only at the start of a stage; where a floor acts the two
cores had parted by up to some percent.

By quartics the flare on 512² broke down at 128 s, at its open top. The ghosts copied the field there. The arched field lines of a
plasmoid pull their plasma back, and inside the plasmoid the magnetic pressure, falling off outward, holds against that; beyond
the last cell nothing fell off, so the plasma there was pulled down. The ghosts copied its velocity too, and so plasma came in
from outside, faster and faster, up to 2900 km/s, until the last cells were empty. With a field that leaves the end at right
angles (`open.straight`) the plasmoid goes out. With the field copied but nothing let in the run goes on, but the plasmoid hangs
on at the top, its field pressed to 117 G. Neither end lets out what rises slowly: of a flux rope in balance carried up at 0.3 of
its Alfvén speed 64% of the energy of its field in the plane is still there after three times as long as it needs, with a straight
field 86%; at its Alfvén speed it leaves whole through both, as does one twenty times denser than the gas around it. The rope of
the eruption comes to its top, which copies the field, at 860–1050 km/s, where the Alfvén speed in it is 3000–5000. So it slows
down there: some 50 s after its arrival, on 1 Mm, the plasma over the middle rises at 830 km/s at 340 Mm and at 420 in the last
cell. It goes on moving out, over 85–100% of the top at the end of the runs, but what they give for later than the arrival is not
the eruption's alone.

And a top at 100 Mm is too near for the flare, whatever its kind. The jet from the X point reaches it at 60 s, the plasma it
leaves behind draws more in from the sides, and the news comes down at the Alfvén speed: from 75 s on, when the X point stands
22–36 Mm below the top, the flux reconnected 20–30% faster on 256² to 1024² than under a top at 200 or 300 Mm. So above its equal
cells the box goes on in cells that widen upward (`reach`, `growth`): 300 Mm in all take 18–47% more rows on 2048² to 512², and
keep the top out of the first 150 s (in the thinner corona of the law of heating, by estimate, out of the first 120). What a run
measures it measures below 100 Mm, as before, but for the X points and the flux.

Added for the flares (stage 5e): a boundary may differ at the two ends of an axis (`[low, high]`); besides `hydrostatic` two more
kinds continue the atmosphere in balance through the ghosts: `linetied`, a photosphere the plasma sticks to (all of the velocity
mirrored and reversed) and the field is tied to (no tangential E on it, from the EMFs or the resistivity, so the field through it
never changes), and `open`, the velocity carried out as outflow does (and with `open.straight` the field leaves it at right
angles, as at the top of Ruan, Xia & Keppens 2020: its part along the end, in the plane of the grid, is turned over in the
ghosts). The resistivity is η per cell — a uniform part, a trigger η₀ (2(r/R)³ − 3(r/R)² + 1) within R of a point until a time,
and from a time an anomalous part α (v_d/v_c − 1) up to a cap where the drift speed v_d = |J|/ρ (code units), or with `drift`
false |J| itself, passes v_c, weighted if asked by a Gaussian in height (Yokoyama & Shibata 2001; Ruan, Xia & Keppens 2020) — from
|J| at cell centers; E = ηJ on each edge with the mean η of the cells around it. The step is kept within 0.45/(η′ Σ 1/h²), η′ the
largest value found in the step before (on the GPU by an atomic maximum) of η plus, where the current sets it, a quarter of J
∂η/∂J: near the threshold η is next to nothing, but ηJ rises there as steeply as elsewhere, and a step bounded by η alone
overshoots the threshold and comes back, over and over (`checks` holds a sheet to widening down to its threshold without a swing;
a quarter is enough, for a current taken at cell centers does not see what alternates from cell to cell). Conduction takes the
fewest stages that carry the step, up to `conduction.stages`: in JS each step, on the GPU every ten steps, from the ratio of the
hydrodynamic step to the diffusive limit read back with the time (each stage has its number in a uniform of its own; the weight
dt/(s² + s) comes from the step and the parameters). A heating may come as a profile along an axis (a uniform buffer on the GPU).
`conduction.trac` turns on TRAC (Johnston & Bradshaw 2019; Johnston et al. 2020) along every field line, as thread.js has it along
its one: the cutoff T_c of a line is the hottest temperature at which the grid fails to put two cells across T/|b·∇T|, at most a
fifth of the line's hottest and never below the losses' floor; below it κ stays κ(T_c) — at the faces, against the cutoffs of the
two cells — and the losses and the heating are scaled by (T/T_c)^{5/2}. The lines: a column (1D) is one; in a plane (x, y) with z
invariant they are the contours of A_z, which is summed up from the faces (along the bottom from B_y, then up each column from
B_x) and binned in 4 max(n_x, n_y) bins fixed from the first state (two lines mirror to each other share a bin). The cutoffs come
from the state after the hydrodynamic and resistive parts of a step and serve its conduction and radiation and the next step's
limit. On the GPU one invocation per column of cells walks up it, sums A_z, and hands each run of cells in one bin to the bins by
atomic maxima of float bits (`tracbottom`, `traccolumns`, `traccutoff`; `tracline` for a column); X gets two more slots, the
cutoff and the bin of each cell. HLLD falls back to HLL where the wave speeds would put the contact outside the fan or the total
pressure below zero (star states of negative density). A GPU run whose state goes non-finite, whose time stops or whose step
shrinks so far that ten million more would not do returns a failure with the page still serving, so that Node can pull the state
and see where it broke.

Beyond a tied wall the field along it goes on by its slope between the last two cells, none where it turns there and at most twice
the slope before, and so does what the pressure departs from the hydrostatic balance; and on the wall itself the state beyond is
the mirror image of the one within, so that nothing passes it. (Sieyra et al. 2026 carry the field on by a straight line as well.)
Until 27 December 2026 the cells beyond held copies of the last one. The limiter, that of the quartics like that of the lines,
then saw no slope on one side and made the last cell flat, and three quarters of the tension of the field was missing in it. With
no E on the wall such a cell comes to rest only when plasma runs along the wall through the field, at about (h/2) ∂B_t/∂z / √ρ.
That flow carries the lines with it just above the wall, though the flux through the wall never changes: at the feet of a flux
rope, on cells of 1/16 of its height, they slipped at about a hundredth of the Alfvén speed, the flux under the axis, which holds
the rope up, ran down, and ropes that should have stood sank (the readme, "When a flux rope lets go"). The slip goes as 1/√ρ, so a
dense chromosphere hides it: the flare, the prominence and the eruption of config.json as it was then, run again with the wall mended,
give the same reconnected flux within 1.3%, the same mass of the prominence within 1% once it has formed, the same ejecta within 0.5%
and the same soft X-rays at their peak within 5%.

`checks` holds the wall to this. The field of a sheared arcade without forces, which ideal MHD leaves at rest, is off by 0.27%
after four Alfvén times on 24 cells across and by 0.06% on 48, where with the copies it was off by 1.9% and 0.26%; an arcade held
by the pressure of its plasma moves at the wall, on 16² and 32² cells, at 0.009 and 0.0026 of the Alfvén speed there instead of
0.07 and 0.04. While the field alone went on beyond the wall, a sheet in balance with the pressure was kicked harder than before,
and while the states on the two sides of the wall were not mirror images, mass and heat passed it and a wave between two such
walls grew. By lines the first gains nothing, for the smearing inside the box is larger (2.7% and 0.48%, with the copies 2.4% and
0.42%); the second moves at 0.020 and 0.0067 instead of 0.080 and 0.044. What the wall still does worse than the copies: a sheet
whose half-width is only a few cells, lying as few above the wall and held by the pressure alone; at two cells its plasma is
driven to 0.11 of the Alfvén speed instead of 0.007, at four the two are nearly alike.

Added for the prominence (stage 5f): the core's clock may start at any time (`start`, so a run can relax before its t = 0); a
heating may come as a map over the cells, with `added`, a second map from a time on (`from`), and `losses`, the share of the
losses left in each cell — on the GPU the three arrays travel after the state and share one storage buffer, the time of the added
map baked into the shader and compared with the step's end, as JS does; `units({ helium })` counts the helium in the density, the
pressure and the electrons, so the losses are n_e n_H Λ and the saturated flux uses n_e; `linetied` serves on any axis (with no
gravity along it the ghosts keep the edge's pressure). A GPU run's target counts as reached to a millionth of the way from the
time the call started at: relative to the target itself, a negative time could never arrive.

Added for the eruption in 3D (stage 5g), in both cores:

- Unequal cells. An axis may be given by the `widths` of its cells; `axis.js` makes them, about a given size within each of its
  zones and wider by a constant share of the way out of them. The reconstruction goes from cell to cell as if the cells were
  equal, which keeps the second order where the widths change smoothly (over cells that differ threefold an Alfvén wave converges
  by lines in 3D with the orders 2.3 and 2.0 on 16³, 32³ and 48³, by quartics in 2D with 2.9 and 2.7); divergences take the width
  of the cell, gradients the way between the middles of the cells (so do the weights of the edge EMFs: with the width of one of
  the two cells, as at first, ropes lost their symmetry on symmetric grids), the balance under gravity the weight of each half
  cell, so an atmosphere stays at rest on them to round-off too. An axis of equal cells gives what it gave, to the last bit. On
  the GPU the measures of the stretched axes come in a uniform buffer at 14, by the index along each axis, and cost nothing that
  can be measured.
- A background field. `background` = { field, wgsl } is a potential field that does not change, the sunspots' under a corona; B
  then holds what is added to it and the energy B²/2 of that alone (Tanaka 1994). At each face both sides get the same
  background, so the slopes are those of the added field; HLLD gets the whole field, and its fluxes are then rid of the
  background's own stress, (B₀²/2) n − B₀ B₀ₙ, whose divergence is zero, and of the work on it, E × B₀. The errors of the steep
  slopes of a strong field therefore push and heat nothing. In an arcade that falls by e over 4.4 cells, at β = 10⁻⁴ at its
  foot, plasma at rest used to be set in motion and heated 2500 times within a time in which sound crosses a third of a cell; it
  now stays at rest to 10⁻¹⁴, and a pulse in a smooth arcade comes, by lines, 4 to 200 times nearer to the converged answer, at
  the second order instead of the first. The GPU works the background out from its formula wherever it is needed, so it takes no
  memory. A uniform background split off changes nothing in the fluxes, to round-off; only the search for the cells where energy
  is lost to heat (`share`) weighs what the grid smears against the added field alone.
- TRAC cell by cell (`trac: { local: true }`; Johnston et al. 2021), for in 3D the lines of the field have no shortcut like the
  contours of A_z. Each cell takes the conductivity κ′ at which the gradient that carries the enthalpy of the flow along the
  field and what the losses take beyond the heating, dT/ds = (a + √(a² + 4 (κ/T)(n²Λ − H))) / (2κ/T) with a = (5/2)(p/T)|v∥|,
  would spread the temperature over two cells, or, where it is spread over more than four already, the same without the flow;
  losses and heating are scaled by κ/κ′. It is kept as the cutoff temperature whose κ is κ′, so that the rest of TRAC is the
  same. Half a loop of 50 Mm, heated to 7 MK for a minute, then evaporates to within 10% of what TRAC along the line gives on
  cells of up to 800 km (by lines it overshot there, up to nearly twofold). Without TRAC the density climbs towards the same value as
  the cells shrink, 0.75, 0.84 and 0.88 · 10⁹ cm⁻³ on 100, 25 and 10 km against 0.93–0.96.
- `conduction.reach`, a length over which the temperature is taken to fall off at the longest where the heat flux saturates. In
  the cavity of an eruption, at 30 MK and 10⁷ cm⁻³, the electrons fly thousands of megameters between collisions; Spitzer's
  conductivity means nothing there, and where the gradient is next to zero the saturation does not hold it back either, so that
  a few cells without weight in anything asked for a hundred stages a step. With 1000 Mm, longer than anything in the box, they
  ask for 15, and the flux in the loops of the flare (20 MK, 3·10⁹ cm⁻³) falls by 3–5%.
- `floor.alfven`, a largest Alfvén speed: where the field would exceed it the density is raised to B²/v², the momentum and the
  internal energy left as they are. The plasma just over a photosphere tied to the field gets no supply from below, thins out as
  the field lifts it, and would shorten the step without end. `fall`: gravity falls as 1/(1 + x/fall)² with the height, in the
  same exact balance. `friction` = { rate, until } slows the flow up to a time and takes its energy away, and while it acts the
  gas gets none of what the grid smears off the field: to let a state settle into balance without heating it.
- `passive` makes a core without the arrays of a step, about a third of the memory, for the GPU to start from and hand back to.
  `sample` reads the state in single cells back from the GPU, to follow a run closely at no cost.
- The GPU gets its steps in portions of about a quarter of a second by the pace of the last one, not 25 at a time: it shares the
  machine's screen, and a portion of over 10 s made Linux give up waiting for it and hand back zeros, which looked like a broken
  state. A readback of nothing but zeros is asked for again. (Three faults came to light on 31 December 2026 that no run had met: with a
  rate or a profile of heating and an added map at once the GPU dropped the former; it gave up on a step that had shrunk before it might
  take more stages of conduction; and the JS core let the ghosts cool where the largest Alfvén speed had raised their density.) The time
  is summed up on the GPU only from the start of each call, and from call to call in double precision: over some hundred thousand steps
  single precision would lose up to 0.7% of it.

Three mistakes of the core came to light on the way. The ghosts of an `outflow` boundary copied the total energy of the last
cell while their normal field is that of the outer face, so that half a cell's change of a strong field became pressure; they
copy the pressure now (the GPU, which holds the internal energy, already did). And the condition against a single cold cell,
that it be pressed harder than both its neighbors, was decided by round-off for a cell beside a wall, whose image is as pressed
as itself, or for two equal cells at the middle of a symmetric flow: a noise of 10⁻⁷ grew to 3·10⁻³ within twenty steps. It asks
for a margin of 0.1% now, and the noise stays what it was. And the ghosts under a photosphere, which continue the atmosphere in
the discrete balance p₋₁ = p (1 + k)/(1 − k), k = |g| h/2T, have none to continue where the last cell is so cold that k passes
1, below 4200 K on cells of 0.5 Mm; an expanding flow can cool a cell of the chromosphere that far within a step. The ghosts
then came out with a negative density, on the GPU as NaN, and the run broke there. k stays below 3/4 now. The flare and the
prominence, with k of a few percent at 10⁴ K, never came near.

### The foot of the corona (`transition.js`)

On the cells of a globe, 2 to 17 Mm high at its base, the transition region and the chromosphere are thinner than a cell. TRAC along
whole lines copes with that on cells of 2 Mm, but in 3D there is only TRAC cell by cell. By it a corona on cells of 2 Mm that was begun
with a third of its density still has a third after a day, on cells of 8.5 Mm it ends with 0.05 to 0.5 of the right one, by how it was
begun, and gas that should condense cannot cool. The boundary `foot` leaves both out of the grid. The corona stands on the top of the
transition region, at T₁ = 0.3 MK, and that region is taken by its integral, as steady.js takes it: it has next to no inertia and one
pressure p from end to end, so at every moment the heat q that reaches its top sets what goes up through it,

    q = P f(r),  J H₁ = r P,  P = p (2κ₀ ∫Λ√T dT)^{1/2} / 2k

with P what the region radiates at rest, J the flux of mass, H₁ the enthalpy of a gram at T₁, and f(r) the heat, over P, that the region
takes when it lifts r P: the balance of energy integrated up through it, f(0) = 1. If more heat comes than P, gas goes up; if less, gas
falls back. The core uses the inverse of f, a rational fit within 1% of it (`passing`). The corona answers p with a wave, a shock or a
rarefaction, behind which its gas is taken to go at J/ρ, and the two together give p and J (`footing`). The idea is that of Johnston et
al. (2017), who treat the lower transition region as a jump and find the velocity over it from the energy integrated across it.

The lowest cell is far from thin, and what happens in it counts (`pour`, `halfway`, `reaching`):

- Conduction alone would bring the heat q₀ = (2/7) κ₀ (T^{7/2} − T₁^{7/2})/ℓ down the way ℓ along the field from the middle of the cell
  to the wall, saturated if the run asks for that. On this way half of what the lower half of the cell is heated with is added, and what
  it radiates is taken off, the more of either the nearer to the wall it happens: at 0.5–1.5 MK 1.1–1.5 times n²Λ of the mean
  temperature, and a term of the second order. In loops heated as in 100 G half of q₀ is lost so. Where the way is long and the heating
  holds the gas in balance, only the gas near the wall takes part.
- Gas that comes up is warmed from T₁ to T on its way. The heat that arrives is less by five sevenths of what that takes, (5/7)(T/T₁ −
  1) of the enthalpy at T₁ that goes up, for some of it is spent above; gas that falls brings as much along.
- The whole cell radiates 1.3–1.6 times what its mean temperature gives at 0.5–1.5 MK, two to three times at 2–3 MK, as far as heat
  comes down through it: where the field lies along the wall none does.
- The cell counts as one and a half in the limits of conduction, for its middle is half as far from the wall as from its neighbor.

Bounds keep it sound where the balance alone would not. Gas goes up at no more than 2.35 ρc, a bound found by trial that keeps thin hot
cells from being overfilled within a step; what heat the region then cannot take stays in the corona. Gas leaves the region no faster
than the speed of sound there, however fast the corona draws away. And gas falls no faster than it would stream out into nothing, nor
faster than it can cool on the way ℓ, |J| ∝ ℓ p²/∫T²/Λ dT: without that a line left without heat emptied as into a void.

Across the field the wall is closed and tied, as `linetied` is. Along the field the mass passes with the enthalpy of T₁ (falling gas
that is colder brings its own), its motion and its pressure, all of it times μ, the share of the normal in the direction of the field. A
foot needs conduction, losses and an ideal gas, takes the place of TRAC, and costs 1–2% of a step.

In a box the region under a slanted field is as wide as the tube that stands on it, μ of the surface. The lines of a whole star get
their heat by the flux through the surface, for there the field stands upright on the Sun ("The heating"), so the region that gives it
back has to be as wide as the surface too, 1/μ times the tube (at most 20 times): `conduction.upright`, as the shell of stage 6 has it.
While its foot was narrow, half of all the feet of a star at a minimum standing at less than 30° to the surface, its closed corona came
out 1.1–1.4 times too dense, and a loop of 300 Mm at 17° 1.4 times. That loop now has 1.02 times the density and 1.01 times the
temperature of its steady state. Gas that falls back colder than T₁ goes down over the same width, wholly so from T₁/2 on, for it is
chromosphere already. Through the tube alone it stayed where the lines graze the surface: rain had gathered in rings one cell wide
around the star, a tenth of all its gas, held up by the closed wall and not by the field. Of 3·10⁻⁵ g cm⁻² of cold gas laid under lines
that rise by 1° a tenth is left after two hours. What the star still has of it lies in single rows of cells, and on cells half as wide
there is much less ([limits.md](limits.md)). What the width is for gas that falls while it still cools hangs on how high the tube stays
wide: a loop at 17° whose heat ceases drains as one at 30° does, up to twice as fast after the second hour as in a tube that is wide
over 1.5 Mm only.

Arches that have a steady state (steady.js), heated as in fields of 3 to 300 G with 8·10⁴ erg/s a maxwell within 20 Mm, the law until 31
December 2026, or with 5·10⁴ within 139, begun with a third of their density: how far the density and the temperature at the top are off
after 8–24 hours.

| Cells at the feet | 30–1000 Mm, well inside the range of steady states | 220 Mm at 3 G, near its edge | 240 Mm at 3 G |
|---|---|---|---|
| 2 Mm | density −1 to +1%, temperature up to 1% | +1%, −1% | +2%, −3% (on 4 Mm +6%, −8%) |
| 8.5 Mm | −3 to +2% (by the 5·10⁴ +4% on 30 Mm in 3 G), up to 3% | +4%, −5% | condenses after 32 h, though it should not |
| 17 Mm (from 60 Mm on) | −1 to +4% (by the 5·10⁴ +5 to +6% on 60–100 Mm in 3 G), up to 2% | +8%, −10% | the same, after 17 h |

What else was tried, in 1D if nothing else is said:

- Other starts. Loops of 200–500 Mm in 3 G come to the same state from three times the density, and at 30° to the wall. Short loops in
  strong fields, begun so dense and heated near their feet, may hold cold gas for up to a day on cells of 8.5–17 Mm; thread.js is rid of
  it within an hour or two.
- Feet heated unlike, one with 1.5 times the heat: density and temperature are off as above, the flux of mass across the loop is 2% too
  large on 300 Mm in 3 G, 8% on 100 Mm in 30 G and a tenth on 60 Mm in 100 G with cells of 8.5 Mm at the feet, 3, 17 and 35% with cells
  of 17.
- Lines that have no steady state. Three of stage 4, under the law as it was until 31 December 2026 (8·10⁴ erg/s a maxwell within 20
  Mm), condense after 2.3, 2.7 and 3.3 hours, on fine cells with a chromosphere after 2.3, 2.8 and 3.5. In the dip of one lie 2.5·10⁻⁵ g
  cm⁻² of cool gas after five hours on cells of 2 Mm, 2.8 with 8.5 Mm at the feet and 3.3 with 17, and 2.4 with a chromosphere on cells
  of 50 km at the feet. Later such loops go round as they should on cells of up to 8.5 Mm, their mean density within 5% of that by
  thread.js; of two of 220 Mm on 17 Mm one held 1.45 times the gas, and cool gas for half of the time in place of a fifth.
- Cooling. A loop of 100 Mm without any heat keeps 0.38, 0.18 and 0.06 of its density after 1, 1.5 and 2 hours, by thread.js 0.37, 0.15
  and 0.06; heated again it is back at 0.99 two hours later, as there. Loops of 2.2, 3.9, 4.3 and 6.5 MK whose heating falls to a
  twentieth are after half an hour within 8% of thread.js on cells of 4 Mm, on 8.5 Mm 3% too thin and 9, 11 and 23% too dense, the
  hotter ones by a quarter to two fifths some minutes later, when they fall together. Heated in a tenth of every hour a loop has 1.04,
  1.09 and 1.14 of the mean density on cells of 2, 8.5 and 17 Mm.
- Fast evaporation. Half a loop heated for a minute to 7, 23 or 60 MK, against a chromosphere on cells of 200 km: the gas goes up at
  0.95–1.05 of the speed on cells of 1–4 Mm, 0.83–0.93 on 8; after five minutes the loop is 1–6, 12–13 and 11–15% too dense, after a
  quarter of an hour 8–16%; after a burst of five seconds, or without saturation, 11–20%, up to 29% after the strongest; after two
  minutes of strong heating up to two fifths. The chromosphere does that: hot gas presses it down by megameters, and it radiates the
  work; the wall stays where it is. Bursts want a saturated flux: without it the strongest gain energy from nothing, a tenth of what
  they are given on cells of 8.5 Mm and up to two fifths on 17.
- Pulses of up to 1200 km/s that run down a field of 20 G and bounce off the foot, loops set moving up at three times their sound, and
  arcades thrown up at 2000 km/s pass.
- An arcade in a plane, 200 Mm from foot to foot, its field split off, on cells of 10 × 8.3 Mm, heated with 5·10⁴ erg/s a maxwell within
  139 Mm, for by the law until 31 December 2026, 8·10⁴ within 20, most of its lines had no steady state. In 10 G, begun with a third of
  the density, the lines with tops over 12 Mm come within twelve hours to 0.96–1.12 of the density and 0.99–1.03 of the temperature of
  their steady states; in 100 G, begun in them, they keep 0.96–1.15 and 0.97–1.04; in 10 G on cells half as wide 0.97–1.02 and
  0.99–1.01.
- The two cores, in 1D, 2D and 3D along every axis, with the field in the state and split off, agree to 10⁻⁷–10⁻⁴ in short runs and to
  2·10⁻³ after a minute's burst with a saturated flux, if both take as many stages of conduction. In a field that holds thousands of
  times the heat of the gas, a cell on the foot that has gone colder than T₁ can differ by tens of percent, for its temperature jumps
  from step to step.

What it cannot do: lines whose tops lie in the two lowest rows of cells are not resolved, and come out a fifth to a quarter too hot in
the first and a tenth to a sixth too dense in the second; gas at rest over a field at 1–3° to the wall drains too fast at first; and the
chromosphere does not move. The light of the lowest cell has to be reckoned with the same factor as its losses.

## The spherical shell (`shell.js`, `wind.js`, `checks-shell.js`)

With `sphere: [r₀, θ₀, φ₀]` the three axes of the core are the radius, the colatitude and the longitude, a vector has its parts along
r̂, θ̂ and φ̂ of the place where it sits, and the box is a piece of a shell or, from pole to pole and all around, the whole. With one
cell in longitude it holds a star that is the same all around its axis, with one in colatitude too a narrow wedge. A resistivity it does
not have yet. The reconstruction, the fluxes, the constrained transport and the conduction are those of the boxes. What the shape of the
cells asks for is in `shell.js`, a few numbers for each index along an axis, for every volume, face and edge is a product of one factor
for each axis.

*The balance of a cell.* What goes out through the two faces along an axis, over the volume, is written as (F₊ − F₋) m + (F₊ + F₋) d/2
with the mean m and the difference d of the two faces. What a uniform pressure does through the two unequal faces of a cell is just what
the geometric source takes back. So the cell's own total pressure is taken off the fluxes of the momentum along the normal before they
are multiplied, the source is left out, and what remains is the rounding of a small number: an atmosphere of 14 scale heights around the
star stays at rest to 2·10⁻¹⁵ of the sound, and a dipole laid on its side, whose field holds up to 10⁸ times the pressure, does no more
than rounding to it either. The momenta along θ and φ go by their levers, r ρv_θ and r sin θ ρv_φ, so that the angular momentum about
the axis is kept whole. Within 30° of the axis, where the lever goes to nothing, ρv_φ passes along θ as it is, with its bending put in
from the middle of the cell. (With the lever up to the axis a uniform flow over the pole in an oblique field is off by 5.4·10⁻² in place
of 1.6·10⁻² in the worst cell; what is given up is the little angular momentum there, and a stream along the axis seen from a turning
frame comes out 1.6 times farther off.) In a frame that turns with the star the centrifugal and the Coriolis force lie in the same
terms, as what each face carries of the angular momentum that matter has by its place. Only the Coriolis force on ρv_φ within those 30°
is taken otherwise, from the mean of the mass that passes the two faces: by the angular momentum that the faces carry it came out half
too strong in the row at the axis, on any grid.

*The field* sits on the faces and moves by the EMFs on the edges, each edge with its true length (those along r all r̄/R times as long
as they are, R the radius that stands for the cell, by which the energy that the field gains is the energy that crosses the faces), so
that ∇·B stays none to round-off. On the GPU the rounding of single precision adds up over the steps: after days of the star's time
|∇·B| is (1–3)·10⁻⁵ of |B| over the height of a cell in the median and 2·10⁻² at most. Its force stays under a hundredth of the
pressure's on the stars of 64 colatitudes that are the same around their axis and under 2.5% on those of 128; on the star in 3D it goes
over a hundredth in one in a hundred of the grouped cells beside the axis, up to 8%. At the middle of a cell the field is the mean of
its two faces, along r weighted by their radii.

*The checkerboard.* A field on the faces that alternates from cell to cell has next to no part in the middle of any cell. It feels
hardly any force there, and where nothing flows nothing smears it, for the smearing goes by the jumps between the cells. In the closed
belt of a wind beside a split-off dipole such a field grew by itself, in waves of two cells on 32, 64 and 128 longitudes alike, e-fold
within some three times that a sound takes through a radius, and after enough of the star's time the wind carried the pattern out. So a
shell adds to each EMF a sixteenth of the fast speed times what alternates in the field across the edge: where three jumps from face to
face in a row turn their sign, the least of them, and else nothing (`teeth`). Nothing smooth does that: such a pattern is gone within 40
steps, a wave of eight cells keeps all it has. The boxes have the same scheme without this cure. No run of theirs showed the pattern; on
coarse cells over days it has not been looked for.

*The poles.* Beyond a pole lie the cells of the other side, half a turn away in longitude, where θ̂ and φ̂ point the other way. The axis
is one edge for all longitudes and has one EMF, the mean of theirs; B_θ on the faces that shrink to nothing there is the mean of its
values on both sides. The cells around a pole are needles, on 64 × 128 cells down to 1/40 as wide as they are tall along the meridian,
and would hold the step of the whole shell down. So on the rows nearest to it they go in groups of 2, 4, 8 … along the longitude, at
least eight groups to a row and each at least 0.35 as wide as the cells are tall (the ring average of Zhang et al. 2019, whose way Dang
et al. 2021 follow as well): after every stage a group gets its mean density, velocity (by its parts along x, y and z, for a flow across
the pole turns its v_θ into v_φ from cell to cell), internal energy and B_r and B_θ, and is drawn anew by parabolas between the edges
that the quartics give the means, with no part of the density or of the heat above or below all three of the group and the two beside
it. Without that bound the two, drawn each by itself, made gas up to seven times hotter than any there was. With it the temperature,
which is their ratio, can still leave the range where density and temperature change at once (in the star by 1% at most), and a smooth
maximum no wider than a group or two is cut flat. B_φ on the faces within a group follows from the divergence, and what energy of flow
and field was evened out goes to the gas, unless it is thin beside them. Conduction runs between the middles of the groups, and a group
shares its gain or its loss among its cells by the heat that each began with. A uniform flow as fast as sound in an oblique field over
the poles is off by 2.8·10⁻³ on 12 × 24 × 48 cells, of the second order in the cells, with groups as without, and takes a quarter of the
steps. But the shell takes the mean of a cell for its value in the middle, from which it lies a sixth of the cell's width away in the
row at the axis, and so the force of a field that leans over the pole is off there by the first power of the cells. On the star in 3D
the wind has a wave around the axis there that is none of the star's: in the row at the axis 15–17% of the speed and 12–14% of the
density at 1.2–1.5 R, 11 and 8% at 2 R, 2–4 and 1–2% at 5 R, some three fifths of that in the second row, and no more than the star's
own from the third on. The two rows cover half a percent of the surface.

*Gravity* falls as 1/r². Its work, and that of the centrifugal force in a turning frame, is taken from the mass that passes the faces of
a cell, each by the height between the face and the cell, so that the energy of the gas and that of its place together stay to
round-off. The wind of a star that turns fast came 28 and 13 times nearer to its exact answer by that on two grids, that of a star at
rest 2.5 and 3 times farther from it, at 1.0 and 0.23% for 0.39 and 0.08. The boxes take it from the momentum in the cell, and that is
not the same where cold gas lies on a `foot`, many of its own scale heights in one cell: it cannot rest there, keeps a momentum that
carries nothing through the faces, and was given 2.5·10²⁷ erg/s out of nothing in a run of the star before this was mended, as much as
its wind carried away.

*The ends.* Below, a corona stands on its `foot` (the section before this one), on the star as wide as the surface under all lines that
rise by 3° and more (`conduction.upright`), for the heat that comes down and for cold gas that falls back. Out where the wind is fast an
`outflow` lets ρ fall on as 1/r² and nothing come in; the gas beyond keeps its angular momentum, and its temperature falls on as between
the last two cells. With the temperature of the last cell beyond the end no heat got out, and a wind had 0.70 MK at 20 R with the end at
25 R where it has 0.58 with the end at 60. Such an end has to lie where the wind is faster than every wave: at 8 R, inside the fast
point of a wind that turns (11 R), it strangled it. A `reservoir` feeds the winds of the tests: it holds ρ and p, and the flow along the
field goes on into it; gas that falls back goes on with its flux of mass, as slowly as the reservoir is dense. At its own speed thin gas
that once fell faster than sound went on falling through the dense gas for ever, and a wind begun from the wrong side never rose.

*The winds* (`wind.js`) have exact answers: without a field (Parker 1958), and in the plane of the equator of a star that turns in a
radial field (Weber & Davis 1967), for which the flux of mass and the Alfvén radius are sought so that the wind passes its slow and its
fast point; for the case that Keppens & Goedbloed (1999) print the algebra gives back their numbers within 0.4%.

| Check (`npm run checks:shell`; the GPU beside JS and the dipole on 48 colatitudes: `npm run checks:gpu`; the dipole on 128 and in 3D by `dipoleWind` of wind.js in runs of their own, those in 3D for 60 times that a sound takes through a radius) | Got | Should be |
|---|---|---|
| A layered shell of 14 scale heights, for 13 times that a sound takes through one of them: the fastest plasma, in sounds; under a dipole on its side, β down to 10⁻⁸, after 60 steps, a hundredth of such a time | 2·10⁻¹⁵; 6·10⁻¹¹ | 0; 0 |
| Heavy gas let fall through light in a closed shell: by how much its energy, that of its place with it, moves, over the most that is in motion | 8·10⁻¹⁴ | 0 |
| A blast beside a pole of a closed shell: mass and energy kept to | 7·10⁻¹⁶, 9·10⁻¹⁶ | 0 |
| A uniform sonic flow in an oblique field over both poles, 8 × 16 × 32 and 12 × 24 × 48 cells: mean error | 6.3·10⁻³, 2.8·10⁻³ | order 2 |
| A stream along the axis seen from a frame that turns, 8 × 16 and 16 × 32 cells | 3.3·10⁻⁴, 0.8·10⁻⁴ | order 2 |
| A stream across the axis seen from such a frame: how fast it turns in the row at the axis, over the truth, on 16 and 32 colatitudes | 1.018, 1.005 | 1 |
| A flow that is its own image in the equator, over both poles: how far it strays from that; a thin sheet over the axis and the same turned about it by a quarter: by how much the pressure differs | 6·10⁻¹⁴; 3·10⁻¹³ | 0; 0 |
| The flux of mass of Parker's wind (γ = 1.05, the sound at the base a quarter of the escape speed), cells of 0.04 and 0.02 R at the base: off by | 1.0%, 0.23% | order 2 |
| The flux of mass of a star in a radial field whose surface turns at half the speed of sound, 0.15 of that of an orbit (γ = 1.05, the sound at the base 0.22 of the escape speed): off by; its Alfvén radius | 0.5%, 0.14%; 4.49, 4.50 | 4.50 |
| The wind through a dipole like the Sun's, on the GPU, 48 and 128 colatitudes: its loss of mass over 4πρR²v_esc; the share of the flux that gets out; the radius up to which it turns with the star, R | 1.00 and 1.02·10⁻³; 0.286, 0.270; 11.2, 10.5 | 1.01·10⁻³, 0.258, 9.8 (Pantolmos & Matt 2017); 1.20·10⁻³, 0.275, 9.7 (between two cases of Finley & Matt 2018) |
| The same in 3D on 32 × 64 cells over what 2D gives, the dipole along the axis of the grid: loss of mass, flux that gets out | 0.999, 1.000 | 1, 1 |
| The same with the dipole on its side | 1.019, 1.013 | 1, 1 |
| The GPU core beside that in JS: a wind over both poles on a `reservoir`, 2 steps; the corona of a star on its `foot`, with losses, conduction, the heat of its lines and cold gas laid on its foot, its first ten minutes, 46 steps: ρ, p | within 4·10⁻⁷, 2·10⁻⁷; 2·10⁻⁶, 1.4·10⁻⁵ | 0 |
| A potential field of l = 1–3 on 32 and 64 colatitudes: off by; with a source surface | 0.21%, 0.05%; 0.23%, 0.06% | order 2 |
| The ways along the lines of a tilted dipole to their feet, 32 × 64 cells: off by; the heat left in the cells of its closed and its open lines over what comes up | 2·10⁻³ R; 98%, 101% | 0; 100% |
| Heat along a field out of a spot beside a pole, 16 × 24 × 48 cells: off by, of all that it should change; with the axis of the grid elsewhere; on cells half as wide | 17%; 18%; 11% | alike; less |
| A spot of thirty times the heat beside a pole after one step of conduction: the coldest cell over what it had; heat made out of nothing | 0.93; 5·10⁻⁹ | 1, but for what the gas moves; 0 |
| A loop of 300 Mm at 17° to the surface on a foot as wide as the surface: density and temperature at its top, over those of its steady state | 1.02, 1.01 | 1, 1 |
| Gas of 20 000 K, 3·10⁻⁵ g cm⁻², laid on a foot under lines that rise by 1°: what of it lies there two hours later; where only the tube lets it down | 10%; 78% | next to none |
| A radial wind by heat and classical conduction alone, 5·10⁵ erg cm⁻² s⁻¹ left within 0.7 R: particles at 1 AU, 10⁸ cm⁻² s⁻¹; the highest temperature, MK; the sonic point, R | 18.7; 1.98; 2.9 | 18.2; 1.96; 2.8 (Sandbæk, Leer & Hansteen 1994) |
| The same wind with the end at 14 R and at 30 R: MK at 12 R | 0.876, 0.879 | alike |
| An open tube on a `foot` with losses, cells of 4, 8.5 and 17 Mm: mass loss, 10¹² g/s, the highest temperature, MK, electrons at 1.05 R, 10⁸ cm⁻³ | 8.95, 9.00, 9.07; 1.92–1.94; 0.88–0.93 | 9.00; 1.90; 0.95 (a resolved chromosphere, TRAC on 0.25 Mm, good to 1%) |

## The corona of the whole star and its wind (`globe.js`, `potential.js`, `shell-lines.js`, `globe-run.js`, `globe-views.js`, `globe-report.js`)

*The star.* A shell over both poles from the top of the transition region to 25 R, where the wind has long passed every wave, in the
frame that turns with the star; mass, radius and rotation come from the star of stage 0. Below stands the `foot`, on which the heat that
comes down sets the density of the corona, as wide as the surface. Inside: conduction along the field, saturated at 5ρc³ with c the
sound of one temperature, the losses of optically thin plasma, and the law of heating. The cells are 8.9 Mm high at the surface (`base`
8.5, fitted to the shell), grow by 6% of the way out and are 2.8° wide. The field of the photosphere is that of stage 1 on one of its
days, 8036 at the minimum after its second cycle or 4018 at the one before, laid over the cells without its net flux.

*The start.* `potential.js` solves for the potential field on the cells of the shell themselves, with their own areas and lengths, so
that it has no divergence to round-off: once going on for ever, which the core then splits off as its background, and once drawn
straight out beyond a source surface at 2.5 R, with which the run begins beside an isothermal wind of 1.4 MK. Within hours the heat of
the law fills the closed lines, within two days the wind of the open ones settles; the belt between them takes longer, for its gas cools
in tens of hours. So the star is first run the same all around its axis, which takes ten minutes of the integrated GPU of a laptop where
four hours of the star in 3D take half an hour, and the one in 3D starts from there: its gas and its field at every longitude, and
beside them what hangs on the longitude in the field of its own map, drawn out straight beyond the source surface.

*The heat.* `shell-lines.js` follows the line through a place both ways by the midpoint rule, half a cell at a time, in x, y and z, so
that it goes over a pole like over any other place, until it comes down to the surface or gets out to 22.5 R; on the GPU a kernel of its
own does so for every cell every 20 minutes of the star. A closed line gets the heat of both its feet, one that gets out that of its
foot, one that hangs loose in the wind none. What goes up a foot goes by the flux through the surface there, |B_r|, as in stage 2, but
for no less of it than a twentieth of |B|. The two lowest rows of cells get the mean over eight places each: through their middles alone
the cells of the stars on the smooth map were given 11–17% less than what goes up the closed lines, for the lines that turn back under
the middle of the lowest cell were not seen. On the stars reported here 3–6% are still missing so on the smooth map as long as its belt
stands, and 3–5% too much is given with rings (8% on the one star with 1.5 G whose heat is left within 200 Mm, 1–3% on cells half as
wide); the least |B_r| that is counted takes another 3–7% off what the bare law would send up on the one, and next to nothing on the
other.

*The heat of open lines* has numbers of its own, 6·10⁴ erg/s for each maxwell left within 1200 Mm, and the 3 G of the network do not
come on top; their sources stand in the table of "The heating". So the power of the wind for each maxwell of open flux is put in, and
with the two numbers nearly all that the wind is over the poles: on every star run with them each maxwell lifts (1.4–1.7)·10⁻¹¹ g/s
there, 1.8–1.9 in the mean of a star whose belt stands still, 1.9–2.3 once one has opened and up to 3.8 while it opens, and the gas over
the poles has 430–500 km/s and 1.0–1.1 MK at 20 R, whatever the law of the closed lines, and by a sixth at most other from map to map.
What the model answers for is how much of the flux is open and what the closed corona is like. With 490 Mm, as these pages had it, nine
tenths of the heat are left below the critical point of the wind, which lay at 2.6 R then, where it lifts more gas instead of making it
fast (to lift it took four fifths of all; with 1200 Mm less than half of the heat is left below it): over the poles the wind had 316
km/s at 20 R (with 7·10⁴), and its gas was 1.5–2 times as dense from 1.5 to 4 R as in the holes of 1996–97.

*The rival.* How the closed corona is heated high up is the open question of the law ("The heating"). A second law stands beside it, of
waves that follow the field. It differs on closed lines alone: as much comes up each foot, but what goes with the flux is left all along
the line in proportion to B^0.56 for each maxwell, and only the share of the network falls off, within 21 Mm. Open lines get the same
heat by both, so that the two stars have the same wind for the same open flux by construction; what is held against each other is where
the heat of the closed corona lies, and how much of the flux that lets open.

*Rings of small-scale field* (`npm run globe -- --rings`). Averaged around the axis the map has next to no field at low latitudes, 0.15
G below 45° at the one minimum tried and 0.07 at the other, where the Sun has some gauss in patches of both signs. Patches want a star
in 3D on finer cells; a star that is the same all around its axis can have rings. `ringed` lays them over the map: sin(180 λ/w) of the
latitude λ from pole to pole, each ring w = 11.25° wide, 3 G on average. What such rings are made of begins at l = 15, so that they
bring neither net flux nor a dipole (ending at some latitude they would: up to 56° rings of 1.5 G made the dipole of the star 9%
stronger or 11% weaker, by the sign of its poles). As much is taken off the network of the law, which then has none left to make up for;
nearly as much heat goes up as before, 1.4 in place of 1.5·10⁵ erg cm⁻² s⁻¹ over the closed surface. Two yardsticks say that this is
what the Sun has: 2.0·10²³ Mx go through the surface, for its 1.8–2.4 at minima on pixels of 1–2″, and the closed lines through the
heights of tomography, 1.025–1.225 R, are 0.6 R long in the median on both days, for its 0.5; without rings they are 2.1 and 1.8 R long.
With rings of 1.5 G, and the other half left to the law, they are 1.0 and 0.7 R long.

*Do the rings hold the belt by their field*, or because less of the network's heat goes up the long lines? Two stars more tell, at the
minimum of day 4018, where the law blows the belt open within two days on the bare map. With rings of 1.5 G and all 3 G of network still
in the law it rests at 3.4 R from the second day on. With half of the network and no rings it swells more slowly but opens all the same,
after 120 hours: 48% of the surface lay open at 140 hours and a third when the run ended at 160, with the belt growing again. So it is
the field that holds it and not the smaller heat, though the field of the rings themselves is gone above some 1.25 R (0.13 G of 1.5 at
1.18 R, 0.03 at 1.29). It closes the lines under the belt low down, so that the heat left there does not get up into the long ones;
leaving out half of the network takes as much heat off the long lines, but the gas of those that reach 2 R, where the belt opens, still
presses 16 times as hard as their field there, for 24 on the bare map and 11 with the rings (single lines in the field at the start).

*What is measured* (`measure`) is what observers have of the Sun at its minima, as they have it: the loss of mass, the power and the
torque of the wind, and the heat conducted out with it; the open flux and the open share of the surface, around either pole as far as no
closed place breaks it off and within 65° of the equator, as Lowder et al. (2014) count; density and mean temperature at 1.055 R and at
1.02–1.25 R on lines sorted as tomography sorts them (open ones beyond 45°, closed ones that rise over 1.25 R and lower ones), and how
fast the temperature rises along the legs of closed ones there, a straight line through one value for each 0.01 R and the median of
those that rise, as tomography has it; the temperature of all closed gas by n² from 1.05 to 2.5 R, and how hard it presses over its
field; density, speed and temperature by height over the poles and along the axis of the belt (the densest place of every longitude),
the density in the mean of every sphere and the speed within 20° of the equator; the electrons between 1.5 and 3.7 R; the emission
measure by temperature of all that is seen from one side; the flux of mass and the speed by latitude at 20 R, and the speed that the gas
there can still reach; the top of the closed belt, where it is still 10° wide; and how bright the electrons around the star are at an
eclipse, by the formulas of van de Hulst (1950) as Billings (1966) has them (`scattered`; a sum over the disk gives the same within
3·10⁻⁵).

*Is it right inside?* The closed lines of the stars that are the same around their axis, some fifty through 1.03–3 R, were held against
the steady states that the same heat gives each of them by itself (steady.js, with a foot as wide as the surface). Under the law, at day
8036, 31 of 47 have one on the bare map and all 55 with rings of 3 G. In the median they have at their tops 0.97 and 0.98 of its
temperature and 0.88 and 1.02 of its density, low down 0.92 and 1.10 of the density. But the lines part by their height: those with tops
over 1.9 R have 0.5 and 0.6 of its density and 0.86 and 0.89 of its temperature; under the other law, on either map, 0.3 of the density
and 0.8 of the temperature. These lines leak: across the field, over cells 70–100 Mm wide, they hand heat and gas on to the open ones
beside them, those with tops over 2.6 R as much as the law gives them. So the closed gas at 1.35–2 R is 0.1–0.3 MK cooler, by n², than
the steady states of its own lines. On cells half as wide less is lost, but not much less: with rings of 3 G 0.68 of the density is left
over 1.9 R in place of 0.56, and the gas at 1.35–2 R is 0.01–0.03 MK hotter. The same mass passes every sphere beyond 1.6 R within 0.7%
on the stars with 3 G of rings (within 2% on that with 300 Mm at day 8036), within 4% on those with 1.5 G or on cells half as wide, and
within 6% on the bare map; the same angular momentum within 1.6, 4 and 1.1%. Under the other law on the bare map, whose belt still lets
a little gas go now and then, the mass is even within 10% and the angular momentum within 3%.

## The GEM challenge (`gem.js`, `gem-run.js`, `gem-report.js`)

`gem({ cells, resistivity })` sets up the problem of Birn et al. (2001) on the MHD core: a Harris sheet B_x = tanh(y/λ), λ = 0.5,
of density sech²(y/λ) + 0.2 at a uniform temperature, in a box of 25.6 × 12.8 periodic along x between walls, perturbed by
the flux function 0.1 cos(2πx/Lx) cos(πy/Ly) about the center; the face field from A_z, so ∇·B = 0 to round-off. Units B₀ =
n₀ = 1: lengths in d_i, times in Ω_i⁻¹. `measure` gives the reconnected flux (half the integral of |B_y| along the midplane), A_z
at the X line (the center) and the O line (the sides) from the low wall, where A_z stays zero since the wall has no tangential
E, so that −E_z = ∂A_z/∂t there; J_z on the edges of the X and O lines, where the flow vanishes by symmetry and E_z is ηJ_z but
for the scheme's own reconnection; the mass, the energies and the largest B_y on the walls. Where the sheet tears into several
islands, half the integral of |B_y| counts them all, so `between` gives the flux between the X line that has reconnected the most
and the O line, the largest less the smallest A_z along the midplane. `gem-run.js` runs the grids of `gem.cells`, the
resistivities of `gem.scan` and those of thin sheets of `gem.thin` (δ in d_i, the strength by the field and the density beside the
sheet) on the GPU, measuring every `every` and keeping J_z and A_z of the finest grid at the `frames`; `gem-report.js` draws Ψ(t)
against the resistive runs of other codes (the points of their figures), the electric field at the X line against η|J_X|, the
energies, the scan, the runs with thin sheets against the collisionless codes of the challenge, and |J_z| with the field lines.

## The flare (`flare.js`, `resistivity.js`, `flare-run.js`, `flare-report.js`)

The setting of the flare is told in the [readme](../readme.md) and at the head of `flare.js`; this is about what reconnects it.
(All the runs here stand in the corona of Ruan et al., now `npm run flare -- --published`.)

**Who reconnects** can be read off a run. The flux that has passed the X point grows by the electric field there, and the
resistivity's part of that field is ηJ_z on the edge of the grid where the X point lies. Both cores sum ηJ_z up over the time on
every such edge (`tally`); every half second (`follow`) `flare-run.js` reads the sums up the middle of the sheet along with the
field across it, finds the principal X point as the outputs do and adds what its edge has gained (`resistive` in `history.json`,
Mx cm⁻¹). What the flux has gained more than that is the work of the grid. (The field itself, read every half second, gave too
little, 82–95% where the sum has 99–100%: the sheet is thinnest at the end of a whole step, and the step that lands on the time of
a reading is a short one.)

**Until 26 December 2026 nearly all of it was the grid's.** The anomalous resistivity had the constants of Ruan, Xia & Keppens
(2020), α = 10⁻⁴ and v_c = 1000 in code units, and gave 3% of the field at the X point at 40 s and 0.3% at 60 s on cells of 49 km,
next to nothing on coarser ones: in a sheet four cells across that α needs a drift speed of about a hundred v_c to carry the
field, and such a sheet has 1.4. The sheet collapsed to two or three cells and tore, and the rate came out at 0.05–0.06 B₀v_A
whatever the cells. But a rate that the grid gives hangs on more than the field: in the same sheet in a uniform plasma, without
gravity, conduction and radiation, it was 0.02.

**The resistivity of thin sheets** (`resistivity.js`) sets in where |J| passes B₀/δ, the current of a sheet of the half-thickness
δ (`thickness`), and grows from there as s v_A δ (|J| δ/B₀ − 1), s its `strength`, up to s v_A δ at twice that current. It keeps
the form that Yokoyama & Shibata (1998, 2001) gave it, with three changes. The threshold is on the current and not on the drift
speed |J|/ρ, for the density falls by 40% between 50 and 100 Mm: a drift speed that holds the sheet at 0.8 Mm at the X point would
set in for the whole sheet, of the half-thickness w = 1.5 Mm, from 117 Mm up, before the flare has begun. The coefficient is given
in v_A δ, so that sheets of any δ are alike. And it stops growing at twice the threshold, where theirs went on to 4 (1998) and to
101 times (2001). On the Sun they thin to some meters, about the inertial length of the ions (6 m at the X point), before the
collisionless motions of electrons and ions reconnect them, at up to about 0.1 B₀v_A in the codes that follow the particles; a δ
of 0.8 Mm is 10⁵ times that. What makes such a stand-in worth having is that the rate should not feel δ.

How far it does not, the flare's sheet tells in a uniform plasma (1.4·10⁹ cm⁻³ at 2.5 MK, the density at the X point), without
gravity, conduction and radiation, set off by the same trigger, on columns of 98 km at the sheet (49 km for the thinnest δ) and
rows of 390 km. The mean rates in B₀v_A, and how much of the flux the resistivity reconnected:

| | 35–50 s | 50–75 s | 75–100 s |
|---|---|---|---|
| δ = 0.2 Mm, s = 0.3 | 0.036 (92%) | 0.039 (96%) | 0.045 (91%) |
| δ = 0.4 Mm, s = 0.3 | 0.030 (100%) | 0.042 (98%) | 0.043 (99%) |
| δ = 0.8 Mm, s = 0.3 | 0.041 (100%) | 0.039 (100%) | 0.043 (100%) |
| δ = 0.4 Mm, s = 0.1 | 0.026 (100%) | 0.034 (98%) | 0.034 (96%) |
| δ = 0.4 Mm, s = 1 | 0.037 (100%) | 0.047 (100%) | 0.047 (98%) |
| a uniform resistivity, 10¹⁴ cm² s⁻¹ | 0.016 (100%) | 0.012 (100%) | 0.009 (100%) |
| none: the grid alone | 0.020 | 0.024 | 0.018 |

From 50 s on the rate does not feel δ over a factor of four, and the strength little: ten times the strength makes it 1.4 times as
fast. A steady layer under such a law tells why. With x = |J| δ/B₀ at the X point its resistivity carries M = s x (x − 1) of
B₀v_A, and what flows in and leaves along its length L at v_A makes M = δ/(x L). By their rates the runs have x at 1.27, 1.13 and
1.045 for s = 0.1, 0.3 and 1, a current just over the threshold, so the layer is held at about δ. Were L the length of the whole
sheet, the rate would fall with δ, and to next to nothing on the scale of the Sun. But a layer some twenty times longer than thick
tears: L/δ = 1/(x M) comes out at 23, 21 and 20 for these three, and at 21 and 22 for δ = 0.2 and 0.8 Mm. So δ drops out, and
little is left of the strength: at L/δ = 21 the two relations give 0.037, 0.042 and 0.046, a power of 0.1, where a layer far above
the threshold would have ⅓ (Kulsrud 2001; Malyshkin, Linde & Kulsrud 2005). Kliem, Karlický & Benz (2000) had found the like of a
long flare sheet under such a resistivity: it tears anew once a layer is long enough, about as fast over a range of thresholds.
That the same holds down to the 6 m of the Sun, four and a half decades further, is what the argument says; the runs try it over a
factor of four. A uniform resistivity knows no thickness: it wears the sheet wide and reconnects it ever more slowly, and in the
flare it heats all of the sheet, to 29 MK at 95 Mm within 25 s, before the reconnection has got going.

**In the flare** the resistivity reconnects all of the flux, 99.4–100.4% by the sums. The mean rates in B₀v_A, by the Alfvén speed
at 50 Mm (2030 km/s), beside those of the grid alone:

| | 35–60 s | 60–100 s | 100–125 s | hottest plasma below the X point |
|---|---|---|---|---|
| δ = 0.8 Mm on columns of 195 km, the default | 0.062 | 0.056 | 0.054 | 31 MK |
| δ = 0.8 Mm on columns of 98 km at the sheet | 0.060 | 0.061 | 0.062 | 30 MK |
| δ = 0.4 Mm on the same | 0.053 | 0.054 | 0.062 | 45 MK |
| the default without conduction, to 100 s | 0.040 | 0.053 | | 1180 MK |
| the grid alone on 195 km, four runs | 0.048 | 0.055 | 0.054 | 36–39 MK |
| the grid alone without conduction, to 100 s | 0.027 | 0.032 | | 680 MK |

By the Alfvén speed at the height to which the X point has climbed, 61–81 Mm in the default run, where the corona is thinner, its
rate falls from 0.05 to 0.04, that of the bare sheet; on columns of 98 km it stays between 0.044 and 0.065. Without conduction the
default flare is slower for half a minute and then nearly as fast; the grid alone is 1.7 times slower without it, all the way. So
the 0.05–0.06 that the grid gave hung on the heat's leaving along the field, and would have been another in other plasma.

## The flux rope (`rope.js`, `rope-run.js`, `rope-report.js`)

`titovDemoulin({ R, a, d, L, guide, smooth })` gives the field of a ring current with major radius R and minor radius a whose axis
of symmetry, along x, lies the depth d under the photosphere; of two charges at x = ±L on that axis, the spots, which hold the
ring in; and of a line current along it, for a field along the rope from outside. All as vector potentials: A_θ of the ring from
complete elliptic integrals, continued from its surface inward as Titov & Démoulin (1999) do so that the current fills it evenly;
A_θ of the charges from their flux functions; A_x whose ρ-derivative is the field along the ring that balances its pinch. The
charges and the line, whose sources lie below the photosphere, go to the core as a background, the ring as the state. The magnetic
axis of the thick rope of Chen, Kliem & Liu (2026, their Fig. 4) comes out where theirs starts, within 10⁻³: at 1.186 of the
ring's height for L = 1.22 and 1.182 for 1.30.

With the current spread evenly the rope ends in a step of it, and the field along the ring falls to nothing there as √(1 − r²/a²):
a current sheet that no grid resolves. `smooth` = p, a whole number, lets the current fall off as J ∝ (1 − r²/a²)^p instead
(Valori et al. 2010 took a parabolic one for the same reason): a stack of their ropes of all radii up to a, with the shares of the
current that add up to this profile; the field along the ring that balances its pinch and the internal inductance, on which the
current of the balance hangs, follow in closed form. `checks` measures the current within half the radius and the push on a slice
of a thin ring, 1–3·10⁻⁴ of the pull of the spots.

`rope-run.js` looks for the distance L at which the rope lets go, in the setting of that paper: next to no pressure (γ = 1.01), ρ
= |B|^{3/2}, a closed box tied to its walls. The formulas are an equilibrium only for a thin ring; a thick one starts with a jolt,
and that can throw a rope over the barrier that would hold it at rest. So a rope is either let go at once, as theirs, or first
settles under a friction of 0.5 per Alfvén time for 12 of them. The plasma at the top of the magnetic axis is followed up the
middle of the box from samples of the four columns around it, until it has passed `stop` (the rope leaves), has sunk by `fall`
below its start, or the time is over. The threshold comes by halving the range between a distance at which the rope leaves and one
at which it does not. By lines the cells mattered more than anything else here: on 1/16 of the height a rope with a = 0.55 and L =
1.2, far inside the unstable range, fell back. By quartics it leaves there too, as by lines on 1/32, and with the wall mended the
thick rope let go at once leaves up to the same L on 1/16 and on 1/32.

## The eruption (`eruption.js`, `eruption-run.js`, `eruption-report.js`, `lines3d.js`, `scene.js`)

`eruption(cfg, { law })` puts the rope into the corona that the law of heating gives its lines and those of the arcade over it
(`atmosphere.js`, above), on a grid whose cells are fine about the rope and finer still in the low atmosphere. With `heating` { from },
`corona`, `relax` and `chromosphere.smoothing` in its settings, as until 28 December 2026, all the box has one atmosphere, that of the
flare of Ruan et al. with other numbers, its rows heated by what they radiate, relaxed as a column of the same cells. `eruption-run.js`
runs it on the GPU, the friction acting before t = 0, and writes at each output the measures, the density and the temperature of the
whole box in a byte each (log scales, deflated) and the lines of the field from fixed places of the photosphere, so that the pictures
can be drawn anew from any side without the run. Every few outputs it follows the lines from a grid of the positive photosphere to their
other ends. The feet of the lines are tied, so only reconnection can set the far end of one down elsewhere on the photosphere: that
gives the reconnected flux, and where on the photosphere it stands, without a guess about ribbons. (The sides and the top hold nothing:
a line may leave through them, and its end slide along them, by itself. Until December 2026 such lines were counted too, and made the
flux by the end of a run half as large again.) `lines3d.js` traces by RK4 with steps of half the local cell, the background from its
formula and the rest by trilinear interpolation (a circle of a line current closes to 10⁻⁴ of its radius). `scene.js` draws: lines as
tubes lit from above with a depth buffer, at twice the size and averaged down; the light of the plasma by stepping along the ray of each
pixel through emissivities interpolated between the cells.

## Runs

Each run writes into `runs/<local start time>-<kind>/` (not in git): `report.html` for `star`, `config.json` and `frames/00000.png…` for
`spin`, then `video.mp4` from `npm run video -- <run>`; for `surface`, `config.json`, `history.json`, `report.html`, `cycle.mp4`,
`rotation.mp4`; for `corona`, `config.json`, `history.json`, `report.html`, `corona.mp4`, `spin.mp4`; for `friction`, `config.json`,
`history.json`, `report.html`, `friction.mp4`, `ropes.jsonl`, `losses.bin`, `state.bin` and `state-<call>.bin`; for `prominence`,
`config.json`, `history.json`, `pictures.bin`, `final.bin`, `report.html`, `prominence.mp4`; for `gem`, `config.json`, `history.json`,
`frames.bin`, `report.html`; for `flare`, `config.json`, `history.json`, `frames.bin`, `state.bin` with `state.json`, `report.html`,
`flare.mp4`; for `prominence2d` the same with `prominence2d.mp4`; for `rope`, `config.json`, `runs.jsonl` (a line a rope),
`report.html`; for `eruption`, `config.json`, `grid.json`, `history.json`, `track.csv`, `frames/`, `ends/`, `state.bin` with
`state.json`, `report.html`, `eruption.mp4`; for `globe`, `config.json`, `history.json`, `state-<n>.f32` (a run each), `report.html`. A
`flare`, `prominence2d` or `eruption` that breaks down leaves `failure.json`, with the cells that held its step down, and `failure.bin`,
the state then. A surface run steps a day at a time: it advances the field, draws the regions that begin to come up in that day, brings
up those that are coming, with their spots, records the measures (binned into months), every 9 days the mean field of each ring for the
butterfly diagram, snapshots at the minima and maxima, and the frames of the videos, which go straight into ffmpeg without files.

## The benchmarks (`bench/`)

`mhd.js` is a 3D ideal MHD box on the CPU: an Orszag–Tang vortex with a third dimension, primitive variables reconstructed
linearly under the MC limiter, HLL fluxes, SSP-RK2, two ghost cells, variables by component. `gpu.html` holds the same scheme in
WGSL: a pass converting to primitive variables and a pass updating the cells, where a thread per cell computes the fluxes of both
its faces in every direction and stores none, with periodic indices instead of ghosts. `gpu.js` serves the page on a free local
port, starts headless Chrome with WebGPU on (a throwaway profile), and prints the page's answer; `--json` gives the whole of it,
with the density at four probe cells, which matched the CPU kernel run with the same fixed step to six digits.
