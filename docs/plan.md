# Plan

The goal, set on 2026-12-19: a 3D model of a rotating star for its magnetic field, prominences (filaments when seen on the
disk) and flares; not axisymmetric, so that disturbances form and grow by themselves. A 1D stellar evolution model supplies
the star. The order: the Sun first, then other stars; the stages one after another; variant A below (a laptop), built so that
variant B (rented GPUs) needs no rewrite.

## Why a chain of models and not one 3D star

The scales of the Sun:

- sizes: the star 700 Mm, an active region ~100 Mm, a prominence ~100 Mm long and ~5 Mm thick, its threads ~0.3 Mm, the
  transition region from the chromosphere to the corona ≤ 0.1 Mm, the current sheet of a flare meters;
- times: the cycle 11 years, a rotation 27 days, a quiescent prominence weeks, a flare minutes;
- the Lundquist number of the corona ~10¹²–10¹⁴; a simulation reaches 10⁴–10⁶.

The whole star with its granulation resolved (~50 km) would need ~10¹² cells and ~10¹⁸ cell-steps a day of the star's life,
millions of GPU-hours. So each phenomenon is computed on its own scale, and what is smaller still — the heating of the corona,
the microphysics of reconnection — is parameterized, as in every model of the field, the best included.

## The chain

```
a 1D stellar model: a profile (R, L, Teff, g, the convective envelope, ρ, T, P, H_P) in data/
  │   the convective turnover time by MLT, the Rossby number → how active the star is
  ▼
[D] interior (optional): a 2D mean-field dynamo, thin flux tubes rising → where, when and with which tilt flux emerges
  ▼
[1] surface, 2D: flux transport → B_r(θ, φ, t), spots, differential rotation
  ▼   the lower boundary
[2] potential field (PFSS) → [3] magnetofriction, 3D: a corona with currents, flux ropes, filament channels, eruptions
  ▼   field lines with dips
[4] 1D hydrodynamics along hundreds of field lines → the threads of prominences, coronal rain
  ▼   initial states (not yet: the boxes start from formulas, docs/limits.md)
[5] local MHD (a box): flares, eruptions, a prominence (2.5D)       [6] global coronal MHD (GPU)
  ▼
views: the turning star, its field lines, synthetic EUV and Hα → videos; HTML reports
```

| Link | What it gives | Method |
|---|---|---|
| 1 surface | the magnetic map, spots, the butterfly diagram, the polar reversals | advection–diffusion of B_r on the sphere; bipoles emerging at random by Joy's and Hale's laws |
| 2 PFSS | open and closed field, coronal holes, streamers | the current-free field: spherical harmonics and a Laplace solver on the grid |
| 3 magnetofriction | free energy, flux ropes, the chirality of filaments, loss of equilibrium | ∂A/∂t = v × B with v = J × B / νB², in a scheme that keeps the helicity (van Ballegooijen et al. 2000; Yeates, Mackay & van Ballegooijen 2008) |
| 4 thread thermodynamics | the cool gas of prominences in the dips of their lines, coronal rain | field-aligned 1D hydrodynamics, implicit Spitzer conduction, optically thin losses Λ(T), TRAC (Luna, Karpen & DeVore 2012; Johnston & Bradshaw 2019) |
| 5 local MHD | reconnection, plasmoids, flare loops, evaporation, eruptions by the torus and kink instabilities | finite volumes: states on the faces to the fifth order (MP5), HLLD + constrained transport, SSP-RK3, anisotropic conduction by super time stepping (RKL1), radiative losses, B0 splitting |
| 6 global MHD | the wind, the streamers, eruptions that leave the star from one region with a finer grid | the same in a spherical shell, an Alfvén speed limiter |

Where the disturbances come from: bipoles emerge at random times, places, sizes and tilts and the differential rotation shears
them; in the MHD links real instabilities take over — thermal (the condensation of prominences), torus and kink (the eruption
of a flux rope), tearing and plasmoids (flares), Rayleigh–Taylor (plumes in prominences). The interior stays the 1D profile
plus a parameterized or 2D dynamo: what is 3D and asymmetric is what one sees, the surface and the corona. A real 3D rotating
convection with its dynamo is the optional link D, for GPUs only.

## Hardware and what it buys

Measured on the development machine, an Intel i3-N300 laptop (stage 0, `bench/`): one step of 3D ideal MHD in a 64³ box (PLM +
HLL + SSP-RK2, no constrained transport), while other simulations held seven of the eight cores, which run at ~2.1 GHz then —
about as they would under a full load of our own:

| | per cell-step | cell-steps/s |
|---|---|---|
| JS (Node 24), one thread, Float64Array or Float32Array alike | 2.9 µs | 0.35 million |
| C, gcc -O3 -march=native / with -ffast-math, one thread | 2.1 / 1.4 µs | 0.5 / 0.7 million |
| the integrated GPU (Intel UHD of Alder Lake-N) through WebGPU in headless Chrome, float32 | 57 ns | 17.5 million |

- C buys only ×1.4–2 over JS: no reason to leave JavaScript for the CPU.
- The integrated GPU does 50 times one core and some 6 times all eight cores in JS (by the estimate below), with a plain port
  that computes every face twice; it agrees with the CPU kernel to six digits after 22 steps. It is idle while the CPU runs other
  simulations. So the MHD core of stage 5 is written for the GPU first, with the JS kernel as its reference.
- A production scheme (HLLD + CT + sources) costs 1.5–2 times this kernel; thermal conduction and radiation 2–4 times more.
- On eight threads JS would make ~1.5 million cell-steps/s of production MHD (not measured yet: the development machine has had no
  free cores).
- Memory binds before time: 1–2 GB stays free on the development machine next to its other work, enough for ~128³ boxes (the GPU
  shares the main memory).

| Platform | Price | cell-steps/s, production MHD | 3D grid in memory | 10¹² cell-steps |
|---|---|---|---|---|
| the laptop, 8 cores, JS | — | ~1.5·10⁶ | ~128³ | ~8 days |
| the laptop, integrated GPU, WebGPU | — | ~10⁷ | ~128³ | ~1 day |
| Hetzner AX162-R (48 Zen 4 cores, 256 GB), the same JS | €199/month | ~2·10⁷ (estimate) | any | ~14 h |
| RTX 4090, 24 GB, float32 | $0.35–0.9/h | ~1–3·10⁸ (estimate) | ~500³ | 1–3 h, $0.5–2 |
| H100, 80 GB | $2.2–4.5/h | ~3·10⁸ (AthenaK, by its authors) | ~750³ | ~1 h, $2–4.5 |
| 8 × H100 | ~$18–37/h | ~2·10⁹ | ~1500³ | ~8 min, $3–5 |

Prices of December 2026. What each link costs (the 3D eruption by pure MHD, with conduction ×2–4; the global corona with it):

| Run | The laptop | Rented |
|---|---|---|
| surface, an 11-year cycle | minutes | — |
| magnetofriction, with a search for ropes every day | 32 × 96 × 256: ~2 h a simulated year on the integrated GPU (measured over 44 days) | 4090: 32 × 96 × 256, 20 min a year beside five other runs; 48 × 160 × 512, 1.5 h and $1.4 a year alone on the card (from the pace measured) |
| 1D threads, field lines of ~430 Mm on cells of 250 km | 60 lines, a simulated day: ~2 h on 4 threads (measured, heated as by Luna et al., with the cores free) | 32 cores: 120 lines, a day in 55 min, $1.1 (measured) |
| 2.5D flare or prominence | on the integrated GPU a prominence on 384 × 256 cells in 22 min, a flare on 512 × 754 in 37 in the corona of Ruan et al. (measured) | 4090: a flare on 2048 × 2422, ~4 h, $3.6; a prominence on 1536 × 1024, ~2 h (measured) |
| 3D eruption with a flare, a 100 Mm box | 128³ (0.8 Mm cells): ~1 h on the GPU, ~8 h on the CPU | 4090: 384³, $1–7; H100: 512³, $25–45; 8 × H100: 1024³, $400–750 |
| global coronal MHD, no wave faster than 5000 km/s, by the pace of the core in stage 5g | a day of the star: ~10 h on 64 × 128 × 256 cells of 17 Mm every way, to 2.5 R; to 20 R ~14 h on 72 × 64 × 128, 34 Mm across and 2 Mm high at the base, ~3 h with 8.5 Mm there | 4090: a day at 17 Mm across and 2 Mm at the base ~4 h, $3 (by estimate) |

## Simplicity against realism

- **A. The laptop only.** Stages 0–5: the whole star at the level of the global magnetofrictional models of Yeates and
  Mackay — work in progress; results are not peer-reviewed — with the plasma of prominences along their field lines; flares in 2.5D and
  in coarse 3D.
- **B. A plus rented GPUs now and then, ~$50–300 in all.** 3D flares and eruptions at 384³–768³, eruptions across the whole
  star; the WebGPU core runs on rented NVIDIA cards through Vulkan (checked on an RTX 4090, with Chrome in a window on a virtual
  display: docs/running.md).
- **C. The most, $1000+ and months.** Global thermodynamic coronal MHD at 3–5 Mm cells over rotations, 1024³ local boxes. Still
  not MURaM: no emergence from the convection zone with radiative transfer.

## Stages

Each stage ends with a report checked against observations or the literature.

0. **The foundation** (done 2026-12-20). The star from the profile of a 1D stellar model: size, gravity, the convective envelope, MLT
   velocities, the turnover times, the Rossby number; the views of the turning star with limb darkening, rendered into videos;
   the hardware measured on the CPU and the integrated GPU.
1. **The surface** (done 2026-12-20). Flux transport on the sphere (differential rotation, meridional flow, supergranular
   diffusion, decay into the interior) with bipoles emerging in the butterfly wings by Joy's and Hale's laws; spots and faculae in
   the views, magnetograms, synoptic maps, butterfly diagrams, videos. Since 27 December 2026 the regions are drawn from the statistics
   of cycle 24 and nothing in them is fitted to what comes out: over six draws the polar fields reverse within −1.9…+2.5 years of the
   maxima, the polar caps hold 1.2–7.3 G at the minima, the axial dipole 0.7–3.1 G (1.75 ± 0.63 over 200 draws; the Sun 1.5–1.9),
   sunspots cover 2600–4000 MSH of the whole star in the highest year, the unsigned flux is 3.7–5.4·10²³ Mx, in the reported run 1.0–1.2
   times that of cycle 24 on maps as smooth.
2. **The potential corona** (done 2026-12-20). PFSS with the source surface at 2.5 R on the grid of the magnetofrictional models
   (uniform in ln r, cos θ, φ), solved exactly by discrete harmonics; field-line tracing, coronal holes, the current sheet;
   synthetic EUV and X-ray images from loops, since 28 December 2026 in the steady states that the one law of heating gives them (by the
   scaling laws of Rosner, Tucker & Vaiana 1978 before). The current sheet tilts by 7–27° at the minima and 73–84° at the maxima (WSO:
   5–15° and 70–80°), the polar holes reach down to 58–65°, the open flux is 1.6–6.1 × 10²² Mx. The corona radiates 3.6–3.9·10²⁷ erg/s
   over 0.3 MK at the minima and 1.2–1.5·10²⁸ at the maxima, 0.8–1.4 times as much as the Sun's at the same flux by its iron lines,
   0.6–1.1 by its irradiance in whole bands; the tops of its loops have 1.7–2.0 MK in the median, the quiet corona 1.5–1.6 MK up to 2 R:
   low down as hot as the Sun's in 2018, 0.2–0.3 MK hotter than in 2009, higher up as its streamers.
3. **Magnetofriction** (done 2026-12-21, mended 2026-12-27). The corona with currents, driven by the surface from below — its B_r
   through a stream function, the shear of the differential rotation and the meridional flow, regions that come up where they are and
   bring the twist observed, helicity condensation by the vortical supergranules (Mackay, DeVore & Antiochos 2014) — on a 32 × 96 × 256
   grid of the kind of stage 2 with a polar filter, by a scheme that keeps the helicity, on the integrated GPU through WebGPU (five
   years in 10 hours); filament channels and filaments, the Sun in Hα, flux ropes followed from day to day until they let go, the books
   of the helicity and of the energy. Over the rise and the maximum of a cycle, for four random draws of the regions: the channels keep
   the hemispheric rule at 79 ± 3% (observed 80–90%), the free energy is 26 ± 2% of the potential (Yeates 2024: ~14–25%), the open flux
   1.7 times the potential field's, 19 ropes at a time, one let go every six days. On the grid of stage 2, tried for one of the four
   draws, the chirality of the channels and the open flux stay, the free energy is a fifth higher and one and a half times as many ropes
   let go.
   *Open:* the polar crowns run against the rule (22 ± 12%), and do so in each of three cycles of one Sun on coarse cells, as in Mackay
   et al. (2018) with a condensation as weak: on their east–west lines the differential rotation twists the wrong way faster than the
   condensation that was measured mends it. With half its slope, with a condensation 5.6 times stronger and in part with a faster
   relaxation they come round in the rise, but not for long after the maximum. The free energy and the ropes hang on the friction, which
   nothing measured sets, and on the cells. The filaments as dips keep the rule at 61%, the weak ones at half.
4. **The thermodynamics of prominences** (done 2026-12-21, by the one law of heating since 2026-12-28, with the cool gas brought to the
   lines since 2026-12-31). 1D hydrodynamics along field lines through the dips of the filaments of stage 3 (HLLC with a hydrostatic
   reconstruction, implicit Spitzer conduction, implicit optically thin losses, TRAC, 10 Mm of chromosphere under each foot), the lines
   in worker threads. On 120 lines of the corona of stage 3: under the law 119 have a state of rest and none of these condenses. Under
   the same heat such a line can hold cool gas in its dip for the day and a half that it was followed, but in the model that gas has to
   be brought: thrown up cold from below, or lifted with the field. (On the Sun some prominences were seen to condense, and so would
   many of these lines with their heat left within 60 Mm or under feet as narrow as the network's.) Of 3·10⁻⁵ g cm⁻² laid into the dips
   at the start 39 of the 50 that are 1 Mm deep or more keep a thread for 36 hours, as the steady states of the two sides of a line
   foretell; streams as they were measured at a filament, up one foot, leave one on 14 lines after a day, by another draw of them on 18,
   almost half of these heavier than observed ones. One line of the 120 has no state of rest and gathers gas by itself from the 22nd
   hour on. Heated at the feet as by Luna, Karpen & DeVore (2012) all condense and 76 hold threads after a day, 37 Mm long at 1.7·10¹¹
   cm⁻³, five times too heavy for their field. *Open:* the condensed plasma sits at the floor of 2·10⁴ K (no optically thick radiation,
   no partial ionization); the field static; how much gas is brought, which nothing yet ties to the flux that cancels under a filament;
   masses only as ranges.
5. **The MHD core and local flares.** WGSL kernels with a JS reference; the standard tests (Brio–Wu, Orszag–Tang, field-loop
   advection, the GEM reconnection challenge, the Titov–Démoulin flux rope); then a 2.5D standard flare (plasmoids,
   evaporation, a GOES-like light curve), a 2.5D prominence by evaporation and condensation, a 3D flux-rope eruption at 128³.
   The equation of state is pluggable from the start: the core asks it only for p(ρ, e),
   e(ρ, p), c_s²(ρ, p) and T(ρ, p), in JS and as WGSL source (or a table on the GPU), so that partly ionized hydrogen with
   optically thick losses can come in later once for both the threads of stage 4 and the MHD. Steps: (a) the core in JS — PLM,
   HLLD (Miyoshi & Kusano 2005), constrained transport (Gardiner & Stone 2005), SSP-RK2, 1–3D, with the ideal gas and the
   standard tests (done 2026-12-21); (b) the same in WGSL, checked against it (done 2026-12-22: 105 ns a cell-step on the
   integrated GPU, ~100 times JS); (c) the sources — gravity with walls in hydrostatic balance and optically thin losses with
   heating, anisotropic conduction by RKL2 (since 2026-12-26 by RKL1 in two halves) with saturation, resistivity (all done
   2026-12-22, in both cores);
   (d) the GEM challenge (done 2026-12-22): a conducting wall, and the EMFs upwinded with
   Athena++'s weights (a hard choice by the sign of a mass flux that vanishes by symmetry broke the problem's mirror
   symmetries at 10⁻⁵ within ten steps; now 10⁻¹¹). At η = 0.005 the reconnected flux converges on 256 × 128 to 1024 × 512
   (0.426 at t = 30 and 0.511 at t = 40 on the finest, within 0.6% on the coarsest) and the electric field at the X line is
   99–100% resistive. The challenge's own MHD run goes alike (0.43 at t = 30, off its figure). Two later ones reconnect
   faster (0.49–0.54 at t = 30); ours at η = 0.01 follows that of
   Landinez & Lora-Clavijo (2024) through t = 30 and that of Nazarov et al. (2026) to t ≈ 20, so their schemes most likely
   add about as much resistivity again as η. The peak rate grows as η^0.43 from 0.0025 to 0.005, near
   Sweet–Parker's η^½. All seven runs took 8.5 min on the integrated GPU then, by lines (21 by quartics); (e) the standard flare in
   2.5D after Ruan, Xia & Keppens (2020), without their electron beams (done 2026-12-22): a line-tied photosphere and an
   open top, resistivity per cell (a trigger, then an anomalous part), GOES's channels. On 2048² cells (49 km, 2.2 h on a rented RTX
   4090) the hottest plasma reaches 33 MK (Yokoyama & Shibata: 35), the loops 1.3·10¹⁰ cm⁻³ at a GOES ratio of 15–18 MK by the continuum
   (Ruan et al.: ~10¹⁰, 17 MK), up to 15 plasmoids, a C3.5 flare by the continuum for 100 Mm of depth (some C7 as GOES reads it, by
   estimate); 512² agrees within 10–20%. The finer grid found two flaws, fixed in both cores: RKL2 stages on the total energy rounded
   away the thermal energy of a β = 0.02 corona in single precision (now on the change of energy), and a heating fixed per row ran the
   transition region away; then (5e+, the same day, before 5f, with the limits analysed in [limits.md](limits.md)) TRAC along every
   field line in both cores (the contours of A_z in a plane), a heating of the corona only (none in the transition region and the
   chromosphere) on an atmosphere relaxed as a column, which holds 150 s on 2048 cells, saturated conduction as a variant with a step
   aware of it, the hot open top of Ruan et al., and the emission measure over temperature kept at every output. Rerun on 2048² (2.3 h,
   $2.2): the loops now 1.9·10¹⁰ cm⁻³ (1.3·10¹⁰ without TRAC and with the earlier heating), C6.6 by the continuum at 150 s (C3.5), the
   hottest plasma below the X point 30.6 MK (Ruan et al.: 30), 512² within 7–16%; (f) the prominence in 2.5D after Xia, Chen & Keppens
   (2012) (done 2026-12-23): a sheared arcade of Low (1977) relaxed under a heating ∝ B², then heated at the feet; the core got heating
   maps with a second map from a time on, a share of the losses per cell, helium in its units, and boundaries tied on all four sides. On
   1536 × 1024 cells (39 km; two runs side by side on a rented RTX 4090, ~2 h each, $2.05 with a 768 × 512 run) the loops condense at 72
   min (Xia et al.: 84) into a vertical sheet whose weight bends the field into dips (1.6 Mm), 5–27 Mm tall at 143 min with 1.15·10⁵ g
   cm⁻¹; without TRAC they condense at 113 min and take up mass half as fast, Xia et al. (without TRAC) between the two; with TRAC the
   grids of 156 to 39 km agree within ~10%; and along its first field line to condense, in 1D, the onset without TRAC converges as the
   cells shrink to what TRAC gives on the coarsest (104 → 72 min on 39 → 2.5 km cells), so runs without TRAC on such cells condense
   late; that those of 2012 did not resolve the transition region and underestimated the evaporation, two of their authors have written
   themselves (Zhou et al. 2021). The mass of the prominence rests on less, that line and the agreement of the grids with TRAC. That
   check brought a defect to light, a single cold cell at rest between two flows swallowing them both, which both cores had too; it is
   gone from them (done 2026-12-24, [architecture.md](architecture.md)), and the prominence on 156 km cells, repeated, keeps its answer.
   Before the eruption, whose field holds up to a thousand times the pressure of the corona, the internal energy got an equation of its
   own where that is so, for the total energy gave the gas all that the grid smears off the field (done 2026-12-24,
   [architecture.md](architecture.md)); (g) the eruption in 3D (done 2026-12-24): unequal cells, the spots' field split off as a
   potential background, TRAC cell by cell (Johnston et al. 2021), gravity falling with the height, in both cores. The ropes of Titov &
   Démoulin in the setting of Chen, Kliem & Liu (2026), on cells of 1/32 of their height, let go within 2–3% of where theirs do, the
   thick one once it has settled; with a strong field along the rope ours leaves where theirs stays, for the grid reconnects the lines
   that hold it down. Then such a rope, 81 G at its top at 40 Mm, between two spots of 350 G in a corona over a chromosphere: on 186 ×
   212 × 187 cells (1 Mm; 57 minutes on a rented RTX 4090) it rises from 150 to 300 Mm at 1220 km/s, throws out 3.9·10¹⁵ g with 6.7·10³⁰
   erg and leaves a C7 flare; 2 and 3 Mm give the same mass and energy within 3%, the X-rays a fifth to a quarter weaker; 10 to 40 G of
   the spots' field there give 450 to 1740 km/s and flares from B2 to X1.6. All of it with the trials $2.09. Three more mistakes of the
   core went on the way ([architecture.md](architecture.md)). Then, for the ropes that the grid had worn down, the order of the scheme
   was raised in both cores (done 2026-12-25): the states on the faces from quartics over five cells instead of lines, the time by
   SSP-RK3 in four stages. What turns smoothly within 32 cells now loses a hundred times less of its energy to the grid. And the energy
   of the field was tied to the EMFs that move it, for at the edge of a rope more heat had come out than the field had lost
   ([architecture.md](architecture.md)). On a rented RTX 4090 (7.3 hours, $6.53; done 2026-12-26) the ropes, the eruption and the flare
   then ran again. The ropes let go within 3% of where those of Chen et al. do. The eruption changes little from 2 to 1 Mm: the plasma
   from the top of the rope rises at 1580–1600 km/s, the mass thrown out (3.1·10¹⁵ g), its energy (9.0·10³⁰ erg) and the reconnected
   flux change by up to 8%, the soft X-rays by a third (C3.8). The flare reconnects at 0.05–0.06 B₀v_A on 512², 1024² and 2048² alike,
   once its open top stands at 300 Mm and not at 100, where it had made the flux reconnect 20–30% faster; but it was the grid that
   reconnected. On 1024² the flare also brought one more flaw of the core to light, mended in both cores: a thin cell that drained
   through its faces until it was empty ([architecture.md](architecture.md)). Then (done 2026-12-26) the reconnection was handed to a
   resistivity that sets in where the sheet has thinned to a few cells (`resistivity.js`), after Yokoyama & Shibata (2001). It
   reconnects all of the flux, at 0.055–0.062 B₀v_A whether the sheet is held at 0.8 or at 0.4 Mm, on columns of 195 or 98 km; without
   conduction it is a third slower for the first half minute and then nearly as fast (0.053). On the way conduction turned out to lag in
   the hot plasma along the field lines: its one super step of the second order left half of what it should have evened out within a
   step, and two of the first order now leave a twentieth, at the same cost. And where the flux saturates it had strayed from the field:
   run again without that (a rented RTX 4090, an hour, $0.91) the eruption keeps its course, but the flare under it is 1.3 to 2.7 times
   brighter, C4.8 on 1 Mm ([architecture.md](architecture.md)). Last (done 2026-12-27) the ropes that are held, for stage 6 is to get
   such ropes from magnetofriction and to let them wait. They sank, because the lines of the field slipped at their feet along the wall
   they are tied to, and because the formulas end their current in a step that the grid wears down. The wall is mended in both cores.
   With the spots at 1.8 of its height a rope with a smooth edge now stands for as long as it was followed, 160 Alfvén times on cells of
   1/24 and 1/32 of that height; nearer to where it lets go it still leaves in the end, the later the finer the cells, which stays open
   for stage 6. The thin ropes of the formulas let go within 2% of where those of Chen et al. do (a rented RTX 4090, an hour and a half,
   $1.35).

   *One law of heating for all of them* (done 2026-12-28), before stage 6, whose wind needs a heating to start from. Until then every
   link heated its corona by a formula of its own, and one and the same loop got thirty times as much in one as in another. From then on
   up a foot went 8·10⁴ erg/s for each maxwell, and as much for 3 G of network that the smooth maps lack, and they were left behind
   along the line with an e-folding length of 20 Mm: numbers from the literature, none of them moved to make the model come out right
   ([architecture.md](architecture.md), "The heating"). By it 38 loops of active regions whose plasma was measured came out as hot in
   the median and 1.2 times as dense; but the star's corona radiated 1.7–2.5 times what the Sun's does at the same flux by its iron
   lines, and most of it never rested. *Its numbers were chosen anew on 2026-12-31:* 5·10⁴ erg/s a maxwell, left within 126 Mm of the
   feet in place of 20, from print again, but picked after these faults had been seen and other lengths and forms tried, so that what
   follows is no blind test of them. Now the star is as bright as the Sun for its magnetic flux within the errors, its quiet corona has,
   by the steady states of its potential lines over smooth maps, 1.5–1.6 MK up to 2 R as the Sun's in 2018 and as its streamers (less on
   a star with its wind, see 6), nineteen twentieths of the closed corona rest, and a third of the volume of the loops with tops under
   100 Mm over strong fields does not, where rain was seen in 7–50% of the volume of two active regions ([limits.md](limits.md)). The
   setups of the papers that stages 4, 5e and 5f are checked against stay, as `--published`. What the links give under the law is told
   with each of them. The flare runs 1.6 times as fast in the corona that its line has by it, 0.4 times as dense as that of Ruan et al.;
   the filament channel, which has dips now, condenses next to nothing by itself and holds cool gas laid into its dips at the start, as
   if it had come up with the field, while what streams bring up one foot falls back or passes through; the rope of the eruption has two
   and a half times the gas at its top and less high above, starts more softly and then runs 1.2 times as fast.
6. **The global dynamic corona.** In parts, each after the one before is judged. *A star at a minimum with its wind* (done 2027-01-02).
   What the core lacked, each with an exact or a published answer: the spherical shell over both poles, with cells unequal along the
   radius; the winds of Parker and of Weber & Davis; the potential field of any map split off, and the wind through a dipole (Pantolmos
   & Matt 2017). Then conduction, losses, the foot of the corona on the sphere and the heating by the lines of the field as it moves,
   against a published wind, an open tube and the steady states of single lines. Then the star, its map taken from stage 1: the same
   around its axis under two laws of heating side by side, on the map averaged around the axis and on that map with the Sun's
   small-scale field laid over it in rings, and, under ours, in 3D on the map itself. What came out (the readme, stage 6): on the smooth
   map, which has next to no field at low latitudes, the belt of closed lines hangs by a thread or blows open under our law and rests
   under the other. With the rings it rests under either: the star has a belt as high as the Sun's and nearly as many electrons high up,
   but little open flux and no fast wind, and its closed corona is 0.2–0.4 MK too cool, under our law up to 2 R and under the other low
   down. So a quiet day does not tell which kind of law heats the corona. It does tell, once the map has small-scale field, that within
   126 Mm the heat is left too low, 1.2 MK at 1.5–2 R for the 1.4–1.65 of streamers; with 300 Mm our law does there what the other does,
   but how long the way should be a quiet day hardly tells. And it tells how much heat comes up, by the density low down, but only
   together with the iron of the corona: 5·10⁴ erg/s a maxwell are enough if that is four times as abundant as in the photosphere, as
   tomography takes it, and up to two times too little by what does not hang on iron, the light of an eclipse and the ratios of spectral
   lines. Some 8·10⁴ within 300 Mm would bring the star near to both, but on maps without small-scale field they would make its corona
   far too hot. *Next, in this order as far as it is known now:* waves that push the wind, in place of heat left higher, in 1D and on
   the star that is the same around its axis; small-scale field in patches, by a law of the sizes of small bipoles, in 3D on cells of
   1–1.5° (a rented GPU), and with it both numbers of the law chosen anew, with one abundance of iron in the losses and in all that it
   is held against; then the field of the magnetofriction handed over, with its currents; and last a grid drawn together around one
   region, where a rope can wait and erupt, over a photosphere that moves, so that flux cancels and lifts the gas of a filament with it.
   What is known to stand in the way: [limits.md](limits.md), "What waits in the rest of stage 6".
7. **Other stars.** Their parameters from 1D stellar models: the Rossby number sets the activity; thin flux tubes rising
   through the profile's envelope set the emergence latitudes (polar spots of fast rotators, Schüssler & Solanki 1992). The
   young Sun, K and M dwarfs, slingshot prominences beyond the corotation radius (Jardine & Collier Cameron 2019).

- **D (optional): the interior.** A 2D Babcock–Leighton dynamo, so that the cycle and the butterfly diagram come out instead of
  being prescribed; a 3D dynamo of rotating convection, on GPUs.

## Technology

- Node 22+, ES modules, no dependencies, worker threads, typed arrays, cgs inside. The views and the videos are made with Node and
  ffmpeg; the report pages are self-contained HTML with their charts and pictures inside.
- The GPU through WebGPU (WGSL): the same kernels on the laptop's integrated GPU and on rented NVIDIA cards through Vulkan; for now
  in headless Chrome, served by a small Node script. Single precision only: enough at any β, since the state holds the internal
  energy and not the total, of which the heat of a low-β corona is a rounding. Shaderous (2026) runs WebGPU hydrodynamics and MHD
  in single precision through hundreds of tests. Fallback: CUDA, or AthenaK.
- Data: the radiative loss function and the EUV responses by analytic fits, nothing to download. Optional: synoptic
  magnetograms (HMI, GONG) for a data-driven Sun.

## Out of reach at any budget

Granulation over the whole star with radiative transfer; real Lundquist numbers; the kinetics of reconnection and particle
acceleration (only test particles at most); a solution of coronal heating, parameterized everywhere.

## Sources of the hardware numbers

AthenaK (Stone et al. 2024, arXiv:2409.16053): ~3·10⁸ MHD cell-steps/s on one A100 or H100. Idefix (Lesur et al. 2023,
arXiv:2304.13746): > 10⁸ on a V100. Shaderous (arXiv:2611.31162). GPU prices: getdeploying.com GPU price index, neurohive.io,
intuitionlabs.ai (December 2026). Hetzner AX162-R: hetzner.com.
