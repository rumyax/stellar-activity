# Limits

Every limit of the model that we know of, with four answers to each: how much it keeps the model from being realistic, how hard
it would be to lift, whether lifting it would hurt the scaling of the code (to finer grids, 3D, more GPUs), and whether it can
wait — and if it can, what to keep doing now so that it still can be lifted later. Kept up to date at the end of every stage;
the readme's paragraphs on limits are the short form of this page.

Realism and effort are rated low, medium or high; the effort counts days of work, tests included. Status: *open*, *in work*,
*done* (with the stage), *by design* (a choice of the chain of models, lifted by a later stage), *accepted* (out of reach or not
worth it).

## Stage 0: the star and the tools

| Limit | Realism | Effort | Scaling | Can wait? | Status |
|---|---|---|---|---|---|
| One static profile of the Sun at 4.57 Gyr from a 1D stellar model without settling of helium: the base of the convective envelope at 0.734 R against 0.713 R | low for the Sun; matters for other stars through the turnover time | medium, in the stellar model (settling of helium) | none | yes: profiles are files, a new one drops in | open |
| Convective velocities by mixing length; the global turnover time 32.8 d against Kim & Demarque's 37.5 d | low now; sets the Rossby number of other stars (stage 7) | low (a choice of definition) | none | yes | open |
| Rotation prescribed (Snodgrass 1983), no meridional flow of a model | low for the Sun (observed); other stars need scalings | medium | none | yes, before stage 7 | by design |

## Stage 1: the surface field

| Limit | Realism | Effort | Scaling | Can wait? | Status |
|---|---|---|---|---|---|
| Unsigned flux 1.5–2 times the Sun's: diffusion keeps the flux of active regions too long | medium: a stronger coronal field and more free energy | medium (nonlinear diffusion or extra decay of small scales, recalibration) | none | yes | open |
| No small-scale field: no network, no ephemeral regions, no inflows into active regions | medium for the low corona and its heating; low for the global field | medium (ephemeral regions as a source term); inflows medium-high | none | yes | open |
| The cycle is prescribed, not made by a dynamo; cycles differ only by chance | medium for cycle-to-cycle variation; none within a cycle | high (stage D) | a 2D dynamo is cheap | yes | by design (stage D) |
| Regions emerge as Gaussian bipoles: no complex (δ) regions, no observed maps | medium: the regions that flare most are complex | medium; observed magnetograms need downloading | none | yes | open |

## Stage 2: the potential corona

| Limit | Realism | Effort | Scaling | Can wait? | Status |
|---|---|---|---|---|---|
| No currents: no sheared channels, no flux ropes | high for filaments and eruptions | — | — | — | done (stage 3) |
| The source surface a fixed sphere, while the real one bends with the streamers | low-medium: open flux, the current sheet's shape | medium (a non-spherical surface) or high (a wind, stage 6) | none | yes | by design (stage 6) |
| Hot loops scaled with two parameters; images of 8000 tubes look combed | low-medium, synthetic EUV only | low (more tubes, or a DEM-based synthesis) | more tubes cost CPU | yes | open |

## Stage 3: the corona with currents

| Limit | Realism | Effort | Scaling | Can wait? | Status |
|---|---|---|---|---|---|
| Magnetofriction has no plasma: no pressure, gravity, inertia; an eruption is a slow rise pushed out by the wind | high for eruptions; low for the slow build-up of free energy | high (global MHD, stage 6) | the cost of 3D MHD on the global grid | yes | by design (stage 6) |
| Model parameters: the friction coefficient, the outflow, the condensation of helicity | medium: the polar crowns and the free energy depend on them | — (calibration) | none | yes | accepted |
| Regions appear as patches of B_r through the boundary, twisted by a rule, not as twisted tubes from below | medium: helicity injection, the chirality of filaments | medium (inserting twisted flux ropes, as Yeates & Mackay) | none | yes | open |
| Cells of 14–20 Mm low down: channels a few cells wide; about half the free energy lost against cells half as large; convergence not shown | medium | low (compute: the full grid ran in 76 min, $1.1, on a rented RTX 4090) | cost grows as the cube of the refinement | yes | open |
| Polar crowns break the hemispheric rule in the late rise (34–40% obey, Yeates & Mackay 2012 keep it) | medium for the chirality statistics | medium: a latitude–time diagram of skew first, then twisted emergence | none | yes | open |
| Eruptions rare: 1–2 a month against ~1.5 a day in Yeates (2014) | medium | medium (twist, resolution) | none | yes | open |

## Stage 4: the thermodynamics of prominences

| Limit | Realism | Effort | Scaling | Can wait? | Status |
|---|---|---|---|---|---|
| Each field line on its own, the field fixed: threads neither bend the field nor push one another; nothing erupts | medium-high for the dynamics of prominences | high (multi-D MHD) | — | yes | by design; lifted in 2.5D by 5f (the condensed mass bends the field into dips and tilts the sheet), in 3D by 5g |
| One heating for every line (Luna et al. 2012), not tied to its field | medium | low-medium (heating scaled by the field or the footpoint flux) | none | yes | open |
| Cool plasma optically thin, fully ionized, at a floor of 2·10⁴ K (real prominences ~8000 K, partly ionized, thick in H and Ca) | medium | medium-high: the same pluggable equation of state and optically thick losses as for the flare's chromosphere | a table lookup per cell | yes: shared with stage 5 | open |
| The lines are a sample of the filaments, so masses are ranges | low | low (more lines on a CPU pod) | linear in lines | yes | open |
| A single dense, cold cell where two flows met faster than their sound swallowed them both, its pressure kept out of the fluxes by the slope of its velocity (all that condensed in the check of TRAC on 5 km cells without TRAC sat in one cell of 10¹⁴ cm⁻³) | none seen in the threads of this stage: after 24 h none of their condensations is such a cell | low: a line in the reconstruction | none | — | done: no slope in v where the flow loses more than the cell's own speed of sound; two cold streams meeting in one cell now give the isothermal shocks' density within 7%, and the failed run, restarted before its collapse, within 1% |

## Stage 5: the MHD core

| Limit | Realism | Effort | Scaling | Can wait? | Status |
|---|---|---|---|---|---|
| No refinement of the grid where the flow needs it: cells may differ in width along each axis (since 5g), but what is fine is fine all along its rows and columns, and stays where it was put | indirect: the sheet under an eruption and its front move out of the fine cells | AMR on the GPU: weeks, a rewrite | against the structured layout GPUs like | yes | stretched axes done (5g): on 0.5–7 million cells they hold what equal cells as fine would need 14–34 times more for; refinement open |
| No spherical geometry | none for local boxes; required for the global MHD of stage 6 | high (curvilinear finite volumes and CT) | fine on GPUs | yes, before stage 6 | open |
| The ideal gas only (the equation of state is pluggable) | medium-high for chromospheres and prominences | medium (Saha for hydrogen, a table in WGSL) | a table lookup per cell, +10–30% in a few kernels | yes: built for it | open |
| Single precision on the GPU | none now, at any β: the state holds the internal energy itself and not the total, of which the heat of a low-β corona is a rounding (a static corona beside a 30 MK band keeps its temperature to 10⁻¹⁶, 10⁻⁵ before) | done | float64 is 1/64 speed on consumer cards and absent from WebGPU: care in the algorithms is the only scalable way | — | done; watch what runs for more than 10⁶ steps |
| The pressure was what the total energy left after the magnetic and the kinetic, so the magnetic energy that the grid smears away became heat, the more so the lower β | low-medium in the runs made before the fix: the flare of 5e on 512², repeated, lies nearer to the run on 2048² in nine measures of eleven (the magnetic energy lost off by 3% instead of 10%, the soft X-rays by 4% instead of 10–12%); the prominence of 5f, whose pressure hardly falls so low, keeps its answer. It would have been high for 3D eruptions on coarse cells: on 0.78 Mm (128³ over 100 Mm) a force-free field that turns once in 25 Mm, carried 100 Mm, took plasma of 1 MK and 10⁹ cm⁻³ to 3 MK at 20 G, 7 at 36 G and 50 at 100 G, and flux ropes of 100 G at rest in balance broke down within a minute | medium: the internal energy by its own equation, the total energy kept where energy is truly lost to heat | five more arrays of about sixty on the GPU; a step without conduction a third longer, with conduction by a few percent | — | done: where p is less than 1/8 of the magnetic and kinetic energy the internal energy has its own equation, but not in shocks and in sheets as thin as the grid ([architecture.md](architecture.md)); the same field now leaves 1.000 MK up to 400 G, the ropes hold. What remains: the energy so smeared off a smooth strong field is lost from the budget; a field that turns within fewer than about 20 cells is still heated as before; just above the threshold (β 0.13) the old way stays, up to a quarter too warm for 100 Mm on 32 cells a turn |
| No Hall term, no kinetics of reconnection | the true reconnection physics; MHD flare models parameterize it | out of reach at any budget | — | — | accepted |
| One GPU per run: one Chrome page holds one adapter; no domain decomposition | none at 2D; caps 3D at ~10⁸ cells on a 24 GB card, ~3·10⁸ on 80 GB | high: halo exchange between pages through Node (slow), or another stack (CUDA, AthenaK) | this is the ceiling of the WebGPU approach | yes, until 3D at fine grids | open |
| A single cell of cold, radiating gas at rest on the grid between two flows swallowed them both: a slope in its velocity turned its faces inward, and its own pressure stayed out of the fluxes (two streams of 10⁴ K meeting at 100 km/s along the field ended in one cell, 12 times too dense, on cells of 39 and 156 km at 0–20 G) | low in the runs made before the fix: the prominence of 5f on 156 km cells, repeated, keeps its mass, extent, width and temperature at 143 min within 0.2% and loses the rows one cell wide of its first minutes, in which the gas pressure was up to 40 times that beside; a 512² flare carried on for 20 s keeps its flux, evaporation, loops and GOES flux within 1%. It would have been high for cool plasma that falls and collides (rain, an erupting prominence) | low: a condition on one slope in each core | none: a step takes as long as before | — | done: no slope in the normal velocity of a cell pressed harder than both its neighbors that could not expand under it ([architecture.md](architecture.md)); streams at 40 and 100 km/s now give the density of isothermal shocks within 6% |

| The field of sunspots falls off within a few cells, and the errors of its steep slopes pushed the plasma as if a potential field had force: in an arcade falling by e over 4.4 cells, at β 10⁻⁴ at its foot, plasma at rest was heated 2500 times at once | none in the runs before 5g, whose fields are smooth over tens of cells; it would have spoiled any model of an active region | low-medium: the steady potential part split off, the fluxes rid of its stress | a formula of the field worked out in place; no memory | — | done (5g): plasma at rest there stays so to 10⁻¹⁴, a pulse in a smooth arcade converges at the second order and not the first ([architecture.md](architecture.md)) |
| A largest Alfvén speed kept by adding mass (`floor.alfven`) | low while it acts in few cells: in the last state of the eruption of 5g (1 Mm, 600 s) no cell stands at it; what it added on the way was not summed | medium: the inertia of the field in the momentum equation instead (Boris correction), wave speeds of HLLD changed | none | yes: until the strong fields of large spots (stage 6) | open |

## Stage 5e: the standard flare in 2.5D

| Limit | Realism | Effort | Scaling | Can wait? | Status |
|---|---|---|---|---|---|
| No TRAC: the transition region under the loops is 1–3 cells of 49 km | high: an unresolved transition region underestimates the evaporated density by factors (Bradshaw & Cargill 2013; Johnston & Bradshaw 2019), hence GOES (∝ n²) and cooling times; critical for prominences | medium: one cutoff temperature per field line, in 2.5D the field lines are contours of A_z | one more reduction a step; in 3D cutoffs local to each cell, which trace nothing (Johnston et al. 2021) | yes (it changes κ and Λ only), but needed before 5f | done (5e+): 1D columns and 2D planes, both cores (in 3D cell by cell, 5g: within 10% of the lines on cells of up to 400 km, twice too much evaporation on 800 km); on 2048² the loops 1.9·10¹⁰ cm⁻³ instead of 1.3·10¹⁰, GOES C6.6 instead of C3.5 at 150 s (against a run that also had the earlier heating) |
| The background heating scaled by (n/n₀)², a stopgap against the drift of the transition region | low within 150 s (+7% to the loops' thermal energy); in loops of 10¹⁰ cm⁻³ it exceeds their losses (~0.025 against ~0.01 erg cm⁻³ s⁻¹): no radiative cooling, no gradual phase, no rain; it would smother the thermal instability of 5f | low-medium: a heating fixed in time with none in the transition region, and the column relaxed before the flare | none | no: before 5f | done (5e+): heating fixed per row in the corona only, none below its base; with TRAC the column of 2048 cells holds 150 s |
| Conduction unsaturated (as Ruan et al.) | medium: at 30 MK and 10⁹ cm⁻³ the electrons' mean free path (~90 Mm) exceeds the sheet and the loops, so Spitzer's flux is too large | none (`conduction.saturation` exists); half a day for a time step aware of it | positive where the flux saturates; the hottest smooth plasma still sets the step | yes | done (5e+) as a variant, off by default as Ruan et al.: on 512² it keeps 60 MK below the X point, 23 MK in the GOES ratio, lifts the X point to 90 Mm, takes three times the steps; the truth lies between |
| GOES from free-free emission only | diagnostics only: lines add tens of percent in 1–8 Å, more in cooler plasma; the classes are lower bounds | low: CHIANTI responses of the channels (a table from CHIANTI, or a published fit) | none | yes, even for old runs if the emission measure per temperature (DEM) is kept at each output | open; the DEM is kept from 5e+ on |
| No electron beams | medium for the thermal evolution (conduction alone evaporates too); high for hard X-ray footpoints, ribbons and the chromosphere's response | high, 3–7 days (field lines by A_z, deposition by column density) | fine in 2.5D; tracing thousands of lines in 3D costs and scatters memory access | yes: an extra source of energy; the Ohmic heating per cell is there | open |
| Chromosphere isothermal, fully ionized, optically thin | high for the chromosphere (heat capacity with ionization, the depth of evaporation and condensation, lines); medium-low for the corona | medium-high, 3–6 days: Saha's equation of state, losses of Carlsson & Leenaarts (2012) | a table lookup per cell | yes: the equation of state is pluggable for this | open |
| One temperature for electrons and ions | medium in the outflows and at the termination shock (equilibration 1–10 s at 10⁹–10¹⁰ cm⁻³); most flare MHD models share it | medium-high, 4–7 days | +1 array, ~+10% memory | yes, but it changes the layout of the state: better as general advected scalars, which also give dual energy, tracers, non-equilibrium ionization | open |
| 2.5D | high for 3D effects (the flux rope, ribbons, turbulence in the sheet and the cusp, fragmented plasmoids); low for the numbers of the standard model | the core is 3D already; cost: 256³ (390 km) takes minutes to tens of minutes on a 4090, 512³ (195 km, ~32 GB) needs an 80 GB card, ~6 h, $10–15 | one GPU per run (above) | yes | by design (5g) |
| Long runs cost: conduction holds the step at ~1.1 ms (2048², 124 stages), so 150 s only, the light curve still rising | medium: no peak and decay of GOES, no cooling of the loops, no rain | medium: saturation-aware steps (above), sub-cycling of conduction in hot cells, implicit conduction (hard on GPUs) | this is the main cost of finer grids | yes; needs the heating fixed first | open |
| Gravity uniform (Ruan et al.: ∝ 1/r²) | low: g is 24% less at 100 Mm | none: the core has it since 5g (`fall`) | none | yes: from the next run on | open here |
| Losses of Klimchuk, Patsourakos & Cargill (2008), not Colgan et al. (2008) | low: factors of 1.5–2 at some temperatures | low with a table | none | yes | open |
| A box of 100 Mm with an open top | low for the standard flare; eruptions need more room | low (cells) | cost only | yes | open |
| The open top: the jets' hot plasma piles up against it (to 70 MK with saturated conduction) | low for the loops and GOES; it set the step and the hottest plasma | done as Ruan et al.: above 5 MK the ghosts' temperature falls off over 20 Mm, and the hottest plasma is measured below 95 Mm | none | — | done (5e+); peaks of ~40 MK at the top still pass by |
| The threshold of the anomalous resistivity depends on the grid (it switches on at 49 km only) | the parameterization any MHD flare model has; the bulk flare agrees within 10–20% between 195 and 49 km | nothing to build | — | — | accepted |
| The sheet put in by hand and set off by a blob of resistivity | by design of the chain | the coupling to the global corona is stage 6 | — | — | by design |

## Stage 5f: the prominence in 2.5D

| Limit | Realism | Effort | Scaling | Can wait? | Status |
|---|---|---|---|---|---|
| 2.5D: the prominence is a sheet along the neutral line, its field lines all in the plane | high for its fine structure and dynamics: Rayleigh–Taylor plumes and bubbles, threads side by side, counter-streaming and the flux rope of inverse-polarity prominences are 3D | the core is 3D already; a 3D arcade of 384 × 256 × 128 on a 4090 costs hours | cost only | yes: 5g and a 3D prominence later | by design |
| The cool plasma at the floor of the losses (10⁴ K), optically thin, fully ionized | medium-high: prominences are 6000–9000 K, partly ionized and thick in Hα, Lyα and Ca II, so their losses, heat capacity and the slip of neutrals across the field (ambipolar diffusion) differ; the floor holds the condensations at 10⁴ K | medium-high, as for stage 4 and the flare's chromosphere: Saha's equation of state, losses in thick lines, ambipolar diffusion as a stiff term | a table lookup per cell; ambipolar diffusion needs its own time steps | yes: shared with stages 4 and 5e | open |
| A heating put in as Xia et al. put theirs: c₀B² everywhere, the losses compensated over the neutral line below 6 Mm, the feet heated steadily from t = 0, all fixed by the starting field | medium: coronal heating is unknown and likely intermittent; prominences in randomly heated arcades condense more often and in pieces | low-medium: maps from the evolving field, random or impulsive heating | none | yes | open |
| The heating at the feet never stops: no drainage, no prominence left on its own dips | medium: Xia et al. switched it off to see the prominence drain and keep its dipped part | low: a run with `foot` switched off at a time (one more added map) | cost only | yes | open |
| The onset and the growth hang on TRAC (the loops condense at 72 min with it, 113 without) | medium for the timing and the mass, not for the process | low-medium: one field line of the arcade in 1D with thread.js on ever finer cells, with and without TRAC | none | — | done for the onset and the evaporated density (5f): along the line through 20 Mm, without TRAC the onset converges 104 → 84 → 77 → 73 → 72 min on 39 → 2.5 km cells to TRAC's 72, which no cell size moves, and the density with it, as the resolution tests of Johnston et al. (2019) would have it. The mass follows more slowly: on the line 4.7 → 6.8 → 7.8 → 8.8·10⁻⁵ g cm⁻² by 143 min on 39, 20, 10 and 5 km against 9.0–9.2 with TRAC; that of the whole prominence rests on this line and on the runs with TRAC on 156, 78 and 39 km agreeing |
| The losses over the neutral line compensated as they are at every moment (the transition region there stays at 2–3 Mm; Xia et al.'s rose to 7 Mm) | low-medium: the low loops over the line and where the sheet ends below | low: a variant compensating the starting losses | none | yes | open |
| Uniform gravity (Xia et al.: ∝ 1/r²) | low: the prominence 7% heavier at 25 Mm | none: the core has it since 5g (`fall`) | none | yes: from the next run on | open here |
| Losses of Klimchuk, Patsourakos & Cargill (2008), not Colgan et al. (2008) | low-medium: the onset of thermal instability depends on Λ(T) | low (a table) | none | yes | open |
| A closed box, line-tied on all four sides | low for the prominence over the neutral line; the outer field lines end on the sides and the top | low (cells) | cost only | yes | accepted |

## Stage 5g: the flux rope and its eruption in 3D

| Limit | Realism | Effort | Scaling | Can wait? | Status |
|---|---|---|---|---|---|
| The rope is put into the corona by a formula, already past its threshold, and only settles under friction for 30 s before it goes; on the Sun flows, cancelling or emerging flux build it and carry it there | medium-high for the onset and the slow rise before it, and the start is harder than on the Sun (7.0 km/s² over 150 s, 6.8 at most in Bein et al. 2011); low for what follows | medium: the photosphere driven at the lower boundary (an electric field on its edges, as cancellation or converging flows give it), days | none | yes: stage 6 hands over ropes that magnetofriction has built | open |
| Two equal spots, everything the same after half a turn about the vertical | medium: no eruption leaning or turning to one side, none held on one side by a neighbor | low: more charges in the background, a rope off the middle | none | yes: the next variant | open |
| Nothing around but the rope and two smooth spots of at most 350 G | medium: it reconnects at 46 G on average where flares do at 410–680, so its X-rays are some forty times too weak for the flux, and three fifths of the region's flux reconnects against 1–5% | low: stronger, narrower spots and small ones around | a step shorter with the field, finer cells at the spots | yes: the next variant | 10–40 G at the rope tried on 3 Mm: A4 to M6; spots of a kilogauss open |
| The sheet under the rope reconnects by the grid alone, no resistivity put in | medium: no plasmoids, the outflows and the temperature of the sheet hang on the cells; the flux that reconnects is set by the rise of the rope and less by the cells | cost: cells half as wide take 16 times the work | one GPU per run | yes | open |
| The low atmosphere on cells of 0.3–0.5 Mm, one or two to a scale height of the chromosphere; TRAC cell by cell | medium: evaporation, so the soft X-rays, 5–10% too strong by TRAC alone, the chromosphere's response coarse | cost: the finest cells set the step | cost only | yes | open |
| The grid smears the current of the rope while it hardly moves, by the square of the cells: 3.1, 1.4 and 0.34·10³⁰ erg in the first minute on 3, 2 and 1 Mm; the hot rope and the glow before the flare that this makes on the coarse cells are not the Sun's | high on 3 Mm before the flare (A9.6 against under A0.1 on 1 Mm two minutes after the release), low on 1 Mm; and ropes that a strong field along them holds let go here where in ideal MHD they stay | a scheme of higher order (PPM or WENO5 slopes): days | more work a cell; by the cells alone a quarter of the smearing takes 16 times the work | yes: with the next change of the core, before ropes of that kind | open |
| The energy is not followed to the last erg: what the grid smears off where the field holds many times the pressure is kept from the gas (docs/architecture.md), and what is radiated is not added up | low: on 1 Mm the books balance within 5% from 240 to 330 s; by 450 s a fifth of what the field has spent is radiated, lost by the grid or gone through the top and the sides, and which is not known | low: sums on the GPU | none | yes: the next run | open |
| Spitzer's conductivity with a saturated flux in a cavity where the electrons fly farther between collisions than it is wide; the flux there saturates as if over 1000 Mm (`reach`) | low: next to no mass and no energy there | high: a kinetic or a non-local flux | — | yes | by design |
| No prominence in the rope | medium: most eruptions carry one; its weight holds the rope down and its draining can let it go (Fan 2018) | low-medium: cool, dense plasma in the dips of the rope's lines | none | yes: the next variant | open |
| A box of 400 Mm, no wind, no curvature of the Sun | medium beyond ~200 Mm: the ejecta leave before they have reached their speed | high (stage 6) | — | yes | by design (stage 6) |
| No electron beams, one temperature, optically thin losses, a chromosphere of fully ionized hydrogen at 10⁴ K | as for the flare of 5e | as there | as there | yes | open |
| The pictures in EUV by responses that are Gaussians in log T | diagnostics only | low: tables of the instruments' responses | none | yes: density and temperature are kept | open |

## Across stages

| Limit | Realism | Effort | Scaling | Can wait? | Status |
|---|---|---|---|---|---|
| The solar radius hard-coded in stages 2–3 | none for the Sun; blocks other stars | low-medium | none | until stage 7 | open |
| Solar calibrations spread through `config.json` | none for the Sun; other stars need them derived from the star | medium (a scheme of scalings) | none | until stage 7 | open |
