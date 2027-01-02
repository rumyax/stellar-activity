# :sun_with_face: Stellar Activity

A model of the magnetic activity of a rotating star — its spots, its magnetic field in 3D, prominences (filaments on the disk)
and flares — for the Sun first and then for other stars. No single simulation spans the scales from the star to a flare's current
sheet, so the model is a chain: the surface field in 2D drives a 3D corona, the plasma of prominences is followed along its field lines
in 1D, and flares and eruptions run as MHD in boxes. The star itself, its size, gravity and convective envelope, comes from a 1D stellar
evolution model of the Sun (`data/sun`). Why so, what each link does, what the hardware allows and the stages ahead:
[docs/plan.md](docs/plan.md). The engineering notes are in [docs](docs/readme.md); every known limit, what it costs the model and what
lifting it would take: [docs/limits.md](docs/limits.md).

![The corona of the model Sun at the maximum of a cycle: a synthetic EUV image of the potential corona (left) and the corona with currents, its field lines colored by their twist (right)](docs/images/corona.png)

*Left: the potential corona of stage 2 at the maximum of the first cycle, a synthetic EUV image of 8000 field lines, the closed ones
heated by the one law of the whole chain. Right: the corona with currents of stage 3 a year after that maximum, after five years of
driving: closed field lines from white (untwisted) to green (a turn or more), open ones in blue and orange by polarity.*

**Status:** work in progress; results are not peer-reviewed. Stages 0–5 are done, and the first part of stage 6: a star at a minimum
with its corona and its wind. Since 28 December 2026 one law heats the corona of every link, since 31 December with new numbers from the
literature: 5·10⁴ erg/s for each maxwell at the foot of a line, 3 G of network that the maps lack included, left behind with an
e-folding length of 126 Mm. By it the star's closed corona, as its potential field shapes it (stage 2), radiates 0.8–1.4 times what the
Sun's does at the same magnetic flux as its iron lines give it, 0.6–1.1 times by its irradiance in whole bands, and nineteen twentieths
of it by volume stand in a steady state. So do 119 of 120 lines through its filaments: next to no gas condenses along them by itself any
more, but cool gas laid into their dips mostly stays there for the day and a half that it was followed. Both numbers were taken after
others had been held against the Sun, on smooth maps, where lengths from 80 to 139 Mm do as well; the whole star asks for longer ones
(below). The corona with currents, over the rise and the maximum of a cycle and for four random draws of its active regions, keeps the
hemispheric rule in 79 ± 3% of its filament channels, but not at the polar crowns; its free energy is 26 ± 2% of the potential one, and
it lets a flux rope go every six days (on a finer grid, tried for one of the four, it holds a fifth more energy and lets one go every
four). The MHD core of stage 5 (JS and WGSL, with gravity, radiation, conduction and resistivity, a pluggable equation of state) passes
the standard tests and the GEM reconnection challenge. Since 31 December 2026 a corona can stand in it on a transition region taken by
its integral, for cells far wider than that region, as the globe of stage 6 has them. It runs the 2.5D standard flare with TRAC,
reconnected by a resistivity that sets in where the sheet has thinned to a few cells (in the corona of Ruan et al. 2020 an M1.5 flare at
0.055–0.062 of B₀v_A, its soft X-rays as hot as theirs; in the thinner one of the law at the same rate, in units of a v_A 1.6 times as
high), and by the grid alone on up to 2048² cells; the 2.5D prominence of Xia et al. (2012), condensed in a sheared arcade by
evaporation and thermal instability, on 1536 × 1024, and a filament channel under the one law, in whose dips cool gas laid there at the
start, as if it had come up with the field, stands for the 12 hours that it was followed, while what streams throw up falls back or
passes through; and the eruption of a flux rope in 3D on 186 × 212 × 187, an ejection of 3.0·10¹⁵ g whose top rises at 1560 km/s, with a
weak C flare under it; in the corona of the law, with more gas in the rope and less high above it, it starts more softly and then, like
for like on cells of 3 Mm, runs faster. In a spherical shell the core holds the whole star over both poles and drives its wind. A star
at a minimum that is the same all around its axis, with as much small-scale field laid over its map as the Sun has, comes to rest with
polar holes of 7–8% of the surface and a belt of closed lines up to 3.5–3.7 R, as the Sun has them. But its open flux is that of the Sun
at the weakest of its last three minima (at the other minimum tried still less), its closed corona is 0.2–0.4 MK too cool, and, as
nothing but heat pushes the wind yet, there is no fast one. (In 3D it was run on a map without such field, and there its belt has not
come to rest.) Under a rival law, which leaves the same heat higher up its closed lines, the star is up to 0.2 MK hotter at 1.35–2 R. So
it is under ours with a longer e-folding length: a quiet day does not tell which kind of law heats the corona, but it tells that the 126
Mm are too short and, by the light of an eclipse, 5·10⁴ erg/s for a maxwell rather too little.

**Running it:** Node 22.2 or newer and nothing to install (no dependencies); Chrome with WebGPU on Vulkan for the GPU stages and
the MHD; ffmpeg for the videos. Each stage below ends with its commands; `npm run checks` and `npm run checks:gpu` test the
solvers. The timings quoted are those of the development machine, a laptop with an Intel i3-N300 and its integrated GPU, and of
rented RTX 4090s: [docs/running.md](docs/running.md).

## :hammer_and_wrench: Stage 0: the star and the tools

***The star:*** `npm run star` reads the profile of a 1D model of the Sun at 4.57 Gyr (`data/sun/profile-4.57.json`, calibrated to
the Sun with the mixing length α = 1.936) and writes a page of what the activity models need from it:

| | This model | Reference |
|---|---|---|
| Radius, luminosity, T_eff, gravity | 1.000 R☉, 1.000 L☉, 5772 K, 274 m/s² | IAU nominal |
| Base of the convective envelope | 0.734 R, 185 Mm deep; H_P 54 Mm, 2.0 MK, 0.14 g/cm³ there | 0.713 R, 200 Mm (helioseismology) |
| Convective velocity by MLT | 18 m/s at the base, 55 at 0.8 R, 120 at 0.95 R, 2.8 km/s 0.1 Mm under the photosphere | |
| Turnover time, local · global | 16.7 d (half a mixing length above the base) · 32.8 d (∫ dr/v) | global 37.5 d (Kim & Demarque 1996) |
| Rotation | Ω = 2.902 − 0.464 sin²λ − 0.328 sin⁴λ µrad/s, the equator 25.06 d (sidereal) | magnetic features (Snodgrass 1983) |
| Rossby number, local · global | 1.50 · 0.76 | |

The velocity follows from the convective flux: radiation carries F ∇/∇rad of the flux and convection the rest, and the mixing
length theory then gives v³ = α ∇ad F_conv / 4ρ. The envelope is shallower than the Sun's by 0.02 R, as in the stellar model,
which has no settling of helium; the global turnover time comes out shorter than Kim & Demarque's partly for the same reason. The turnover
time and the Rossby number will set how active other stars are (stage 7).

***The views:*** `npm run spin` renders the Sun turning for two rotations with a few fixed spots, each carried at the rotation
rate of its latitude, and `npm run video -- runs/<start>-spin` makes a video of it. A view is an orthographic projection with the
axis leaning toward the viewer (83°, as the Sun in September); the disk darkens toward the limb as a grey atmosphere, (2 + 3μ)/5,
in the color of a black body of T_eff seen through the color matching functions of the eye (a faintly warm white at 5772 K).
Over the 54 days the spots at 30° fall behind the grid, which turns with Carrington's period, by 27°, and those at the equator
run ahead of it by 10°.

***The hardware:*** `npm run bench` and `npm run bench:gpu` time one step of 3D ideal MHD in a 64³ box, the kind of work the MHD
stages will do. JS makes 0.35 million cell-steps per second on one core, compiled C only 1.4–2 times more; the integrated GPU
through WebGPU makes 17.5 million, 50 times a core, with the same results to six digits. So the heavy kernels will run on the GPU,
with the JS code as their reference. The numbers and what they buy, on the laptop and on rented GPUs, are in
[docs/plan.md](docs/plan.md).

***`config.json`:***
- `star.profile` — the profile of a 1D stellar model (`profile-*.json`, its format in [docs/architecture.md](docs/architecture.md))
- `star.alpha` — the mixing length of that model, in pressure scale heights
- `star.rotation` — `A`, `B`, `C` of Ω = A + B sin²λ + C sin⁴λ in µrad/s (sidereal), and `frame`, the sidereal period in days
  of the frame the maps turn with
- `spin` — the check of the views: `size` (pixels), `radius` (of the star over the image), `inclination` (of the axis from the
  line of sight, degrees), `days`, `framesPerDay`, `grid` (degrees between the lines, 0 for none), `map` (rows and columns of the
  brightness map), `spots` (`count`, `latitude` and `radius` ranges in degrees, `seed`)

***How to use:***
```bash
npm run star
npm run spin
npm run video -- runs/<start>-spin
npm run bench
npm run bench:gpu
```

Needs Node 22.2+, no dependencies; ffmpeg for the videos, Chrome with Vulkan for the GPU benchmark.

## :magnet: Stage 1: the magnetic field of the surface

***Model:*** the radial field of the photosphere B(θ, φ, t) on a 256 × 512 grid of latitude and longitude, carried by the
differential rotation and the meridional flow, spread by the random walk of the supergranules, fed by emerging bipolar regions,
and slowly lost to the interior (surface flux transport; Leighton 1964, Wang, Nash & Sheeley 1989, Jiang et al. 2014):

```
∂B/∂t = −(Ω − Ω_frame) ∂B/∂φ − (1/R sin θ) ∂(v sin θ B)/∂θ + η ∇²B − B/τ + sources
```

- Ω of the magnetic features (Snodgrass 1983, the frame of Carrington), v = 11 sin(π λ / 75°) m/s poleward and 0 beyond 75° (Jiang
  et al. 2014), η = 500 km²/s (the models use 250–600), τ = 10 years (Schrijver et al. 2002; Baumann et al. 2006).
- Numerics: no coefficient depends on longitude, so each Fourier mode of a ring goes alone. A step of a day is split in three
  (Strang): half a step across latitudes (finite volumes, Crank–Nicolson, a tridiagonal system per column), a whole step along the
  rings, exact for every mode (the rotation turns it, the diffusion damps it by exp(−η m² Δt / R² sin²θ), so the small cells at the
  poles set no limit), and the other half across. The net flux stays zero to round-off.
- Emergence: a cycle every 11 years, the rate rising and falling as t³ / (exp(t² / b²) − 0.71), b = 48 months, the maximum 4.3 years
  after the start (Hathaway, Wilson & Reichmann 1994); two belts whose middle drifts as 28° exp(−t / 90 months) (Hathaway 2011).
- The regions are those of a cycle like the 24th, on the scale of HMI's magnetograms. 750 a cycle carry more than 10²¹ Mx a polarity,
  log-normal about 10^22.5 Mx with 0.875 dex and cut off as exp(−Φ / 10²² Mx), a fit to the 1072 regions of [Yeates
  2024](https://arxiv.org/abs/2405.14322): some 37 pass 2·10²² Mx and 10 pass 3·10²². The polarities stand 3.3° log₁₀(Φ / 8.4·10¹⁹ Mx)
  apart, 6.9° at 10²² Mx, give or take a factor of 1.5: the medians in Fig. 4 of [Nogueira et al.
  2026](https://arxiv.org/abs/2602.13677), their fluxes brought to the scale of HMI (their printed law, a little lower than those
  medians, gives 6.4°). They are tilted toward the equator by 28.6° sin λ (Joy's law, by the same) with a scatter of 20° for the small
  and 11° for the big ones ([Lemerle et al. 2015](https://arxiv.org/abs/1511.08548)) and long tails (Student's t). The leading polarity
  is opposite in the two hemispheres and from cycle to cycle (Hale's law), but for 3.5% of the regions, whose tilts scatter twice as
  widely about the same direction ([Muñoz-Jaramillo et al. 2021](https://arxiv.org/abs/2203.11898)). Half of the regions come up beside
  one born within the last four rotations, 2° off in latitude and 3° in longitude, which puts 30–45% of them into nests of three and
  more within four rotations; the Sun has 36% there in cycle 24, 42 and 40% in the two before ([Norton
  2026](https://arxiv.org/abs/2608.12263)).
- A region comes up over 4.5 (Φ / 10²² Mx)^0.51 days ([Kutsenko et al. 2019](https://arxiv.org/abs/1811.12089)): its flux rises as
  1 − (1 − x)^1.5 of that time ([Švanda et al. 2025](https://arxiv.org/abs/2506.11713)) while the poles move apart from 20 Mm, most of
  the way in the first half ([Schunker et al. 2019](https://arxiv.org/abs/1903.11839)). Each polarity is a Gaussian patch a quarter of the
  separation wide, scaled on the grid so that the flux and the distance of the polarities are those drawn once their inner edges have
  cancelled. Until it is up the flows carry it whole; then the transport takes it.
- Spots, for the views: a region at its height has a millionth of the hemisphere (MSH) in spots for every 3.4·10¹⁹ Mx of its two
  polarities ([Muñoz-Jaramillo et al. 2015](https://arxiv.org/abs/1410.6281), on the scale of HMI), the following spot 0.6 of the
  leading one; they stand in its two polarities, grow with them and then shrink by 15 MSH a day each, as groups lose some 30–50 a day
  ([Muraközy 2021](https://arxiv.org/abs/2012.00446)), and ride with the rotation of their latitude.
- Views: the disk in white light with spots and faculae (brightening by up to 20% toward the limb where |B| reaches 100 G), the
  magnetogram (linear, saturated at ±50 G), the synoptic map of the whole surface, and the butterfly diagrams.

***What is chosen:*** the regions are taken as they are seen, and nothing in them is fitted to the polar fields, the flux or the spots
that come out. The transport is that of the literature; its decay over 10 years removes a memory without which the polar fields of
equal cycles drift like a random walk, until one does not reverse. Over six seeds and three cycles each, every cycle reverses the
polar fields. (Until 27 December 2026 the regions followed a power law with a scale chosen for the polar fields: twice the flux, 57–69
regions a cycle over 3·10²² Mx with a third of it, 1.5–1.9 times too compact, and each born whole within a day.)

***How good:*** the reported run (seed 1; the ranges over seeds 1–6 in brackets) against the Sun:

| | This model | Observed |
|---|---|---|
| Polar fields reverse | 1.2 and 0.3 yr after the maximum of cycle 1 (N, S), 1.4 and 2.4 yr in cycle 2 [−1.9…+2.5 yr]; the dipole 4.3 and 5.3 yr after the minimum [2.7–5.3, 4.0 in the mean] | near the maximum, within a year or two; the dipole 3.4 ± 0.2 yr after the minimum in the mean of all series of the last four cycles ([Petrovay & Talafha 2019](https://arxiv.org/abs/1909.06125)), 5.4 in cycle 24 on HMI's maps ([Upton & Hathaway 2023](https://arxiv.org/abs/2305.06516), Fig. 5) |
| Mean field poleward of ±60° at a minimum | 5.0–6.0 G [1.2–7.3] | several G (Jiang et al. 2014) |
| Axial dipole at a minimum | 2.5 and 2.3 G [0.7–3.1, 1.9 in the mean] | 1.4–1.6 G in 2008, 1.9 in 2018, 3–4 at the three before (WSO); 1.5 and 1.6 at the last two on MDI's and HMI's maps (Upton & Hathaway 2023) |
| Sunspot area, the highest year | 2700–3700 MSH over the whole star [2600–4000], about half of it on the side seen | 1250 MSH on the side seen in cycle 24, 2600 in cycle 21 (Greenwich and USAF/NOAA) |
| Total unsigned flux, maxima | 4.0–4.4·10²³ Mx [3.7–5.4] | in cycle 24 3.6–4.0·10²³ Mx on maps as smooth as these ([Yeates 2020](https://arxiv.org/abs/2007.10649)), 7.9·10²³ on pixels of 0.6° ([Yoshida et al. 2026](https://arxiv.org/abs/2602.24118)) |
| Butterfly diagrams | belts from 28° to the equator; streams of trailing flux surging to the poles | the same |

- The dipole is as strong as the Sun's: 1.75 G in the mean of 200 draws, with 0.63 G from one cycle to another, so the 2.5 and 2.3 G of
  these two are chance. (Regions taken for clean bipoles should make the net dipole of a cycle about a quarter too strong, [Yeates
  2020](https://arxiv.org/abs/2008.03203); so much could hide in that scatter.) It turns some half a year before the maximum of the
  activity, whether that comes 3.3 or 5.4 years after the minimum. So its years after the minimum tell mostly how fast a cycle rises:
  3.85 in the mean with the rise taken here, of 4.3 years, and 5.4 on the Sun in the slow cycle 24. (With a decay over five years in
  place of ten it turns 0.8 years sooner, with none 1.2 later.)
- The polar caps are wider than the Sun's: the field falls to half of the pole's at 62.7° of latitude, on the Sun at 66–68°. That is the
  diffusion of 500 km²/s against a flow of 11 m/s; with 350 and 15 it would be 66°. The transport is that of the literature and was not
  tuned to mend this.
- In the quietest month of a cycle the model holds 0.4–0.6·10²³ Mx [0.3–0.6], where the Sun has some 2.3·10²³ on pixels of 2″, nearly
  all of it on small scales.
- The magnetograms are smooth: no network, no ephemeral regions, no flows into active regions.
- Every region is a clean bipole; those of a nest lie side by side or over each other, but none grows out of another or tears it apart.
- The cycle is prescribed, not made by a dynamo (that is the optional stage D); the cycles are alike, as strong as the 24th, and differ
  only by chance. For a cycle like the 21st the regions of [Lemerle et al. 2015](https://arxiv.org/abs/1511.08548) give 2200,
  log-normal about 10^21.95 Mx with 0.85 dex, cut off at 7.9·10²¹ Mx.
- Sunspots cover ~0.1–0.3% of the disk at a maximum, so on a disk 400 pixels wide they are dots, as on real full-disk photographs.

***Checks of the solver:*** `npm run checks` — diffusion alone damps spherical harmonics as exp(−l(l+1) η t / R²) for any m, the
poles included (errors over two years 0.000% for l = 1, 0.001% for l = 3, 0.05% for l = 8); a uniform rotation turns a pattern
exactly; with the flow and a region the net flux stays under 10⁻¹³ of the unsigned; the axial dipole of a region after two years changes
by 0.1% between grids of 128 × 256, 256 × 512 and 512 × 1024 and between steps of 1 and 0.25 days.

***`config.json`, `surface`:***
- `grid` — rows of latitude and columns of longitude (the columns a power of two); `step` — days
- `diffusion` — η in km²/s; `flow` — `speed` (m/s) and `cutoff` (degrees) of the poleward flow; `decay` — τ in years, 0 for none
- `initial` — the starting dipole in G (its sign is the north polar field, and the leading polarity in the north in cycle 0)
- `cycles` — `count` (reported, after one of spin-up), `period` (years), `scale` (b in months), `regions` (a cycle)
- `regions` — `latitude` (`start` and `efold` of the belts' middle, their width `spread` × middle + `least` degrees); `flux` of a polarity
  (log₁₀ normal about `middle` with `spread`, over `least` Mx, kept with the probability exp(−Φ / `taper`)); `separation` (`at` degrees ×
  log₁₀(Φ / `from`), with a log-normal `scatter`); `patch` (the width of a polarity over the separation); `tilt` (`joy` sin λ degrees, the
  `scatter` [a, b]: a + b (Φ / 10²¹ Mx)^−0.54 degrees times Student's t with `freedom` degrees of freedom); `against` Hale's law (their
  `share`, the `middle` of their tilts in degrees and κ of the von Mises law, `narrow`), null for none; `nests` (the `share` born beside
  another of the last `days`, `apart` by so many degrees in latitude and longitude), null for none; `growth` (`at` days for 10²² Mx and the
  `power`, the poles `from` so many Mm), null for regions born whole
- `spots` — `flux` (Mx of both polarities in a MSH), `following` (the area of the following spot over the leading one's), `decay` (MSH a
  day of each spot)
- `views` — `size` (pixels), `inclination`, `saturation` (G, of the magnetograms), `faculae` and `plage` (G), `butterfly` (G)
- `butterfly` — days between the columns of the diagram; `video` — `every` (days between frames of the cycle video), `rotation`
  (days around the first maximum in the rotation video), `perDay` (its frames a day), or null for no videos; `seed`

***A run*** goes into `runs/<start>-surface/`: `config.json`; `history.json` with monthly means (the fields poleward of ±60°, the
axial dipole, the unsigned and the net flux, the spot area, the regions); `report.html` with the charts, the butterfly diagrams,
synoptic maps and views at the minima and maxima, and the table against the Sun; `cycle.mp4` (the disks facing longitude 0 over
the synoptic map, a frame every 3 days through the reported cycles) and `rotation.mp4` (the turning disks over two rotations around
the first maximum).

***How to use:***
```bash
npm run checks
npm run surface
```

The run of 33 years with both videos takes about 3 minutes on one thread (ffmpeg on another); without videos on a 128 × 256 grid, 25 s.

## :crown: Stage 2: the potential corona

***Model:*** above the photosphere of stage 1 (the same config and seed give the same Sun), the field with no currents out to a
source surface at 2.5 R, where it turns radial and opens into the solar wind (PFSS; Altschuler & Newkirk 1969, Schatten, Wilcox &
Ness 1969): B = −∇Φ, ∇²Φ = 0, B_r of the photosphere below, Φ = 0 on the source surface.

- The grid is that of the global magnetofrictional models (Yeates, Mackay & van Ballegooijen 2008; also pfsspy): 48 × 160 × 512
  cells uniform in ln r, cos θ and φ (13 Mm in r at the base, 0.7° in θ at the equator and in φ), Φ at the centers and each
  component of B on the faces across it. With the exact face areas, the flux balance of a cell is a discrete Laplace equation,
  so the discrete field is divergence-free and curl-free to round-off, and stage 3 starts from it on a grid of the same kind.
- The discrete equation separates: Fourier modes in φ; for each, the eigenvectors of the angular operator in cos θ (discrete
  spherical harmonics, computed once, as even and odd halves about the equator); for each of those a radial recurrence with
  constant coefficients, solved by powers, the discrete r^l and r^−(l+1). Setting up takes 1.4 s; the field on the source
  surface 0.1 s; the whole volume 1.1 s.
- Field lines are traced through the face fields (trilinear interpolation of each component on its own grid, RK4 in Cartesian
  coordinates) until they return to the photosphere or reach the source surface. Lines traced from 90 × 180 points on the
  photosphere map the open field (the coronal holes); the neutral line of B_r on the source surface is the base of the
  heliospheric current sheet, its highest latitude the sheet's tilt.
- The hot corona: 8000 lines from footpoints drawn in proportion to |B_r| + 2 G, each a flux tube of the flux it stands for. A closed
  one is a loop in the steady state that `steady.js` finds for it under the law of heating below, along its own field and height and
  with the flow between its unequal feet (some milliseconds a loop); where it finds none that lasts, in the nearest to it. Open tubes
  get 1 MK and 4·10⁷ cm⁻³. Each point shines n² G(T) times the tube's cross-section, G like the 193 Å band of AIA (a Gaussian in log T
  around 1.6 MK) or soft X-rays (rising past 2.5 MK), and the light is laid along the projected lines, hidden behind the disk, blurred
  by the width of the tubes, and shown in a log scale common to all the snapshots.

***The heating of the corona*** is one law for every link of the chain that has a corona (`heating` in `config.json`). Through a unit of
area at a foot of a field line goes

F = c (B + B₀), c = 5·10⁴ erg s⁻¹ a maxwell, B₀ = 3 G,

B the flux density there and B₀ that of the network, the small-scale field that the smooth maps of stage 1 lack; and along the line it
is left behind with an e-folding length of 126 Mm, evenly for each maxwell but for that. The constant is what the fast wind takes, its
lift out of gravity included, for each maxwell of the flux measured in space (Schwadron et al. 2006), and with the network also what the
light of the quiet Sun asks for over its flux; other measurements and models have 2 to 11·10⁴, so it is good to a factor of two. B₀ is
what the quietest Sun holds on pixels of 1–2″, 3.0–3.9 G (Stenflo 2012; Toriumi & Airapetian 2022), less the 0.8 G of our maps then:
2.2–3.1 G, of which 3 is taken. The length is that over which the waves that widen the spectral lines of one long loop, at an active
region, lose their energy, 126 ± 19 Mm ([Gupta, Del Zanna & Mason 2019](https://arxiv.org/abs/1905.08194)). The lengths in print, each
taken for a maxwell, do not agree, from 10 Mm on warm loops of active regions to no fall at all, and by all that the model can be
compared with, 80 to 139 Mm do about as well. All of that was on maps without small-scale field; with it, as the whole star of stage 6
shows, 126 Mm are too short, and the constant may be too small. (Until 31 December 2026 c was 8·10⁴, a term that Schrijver et al. (2004)
propose for long lines, and the length 20 Mm, by loops of active regions alone: the star was 1.7–2.5 times too bright, 98–100% of its
closed corona by volume had no state of rest, and filaments condensed because their heat had been put at their feet.) Eleven ways to
leave the heat behind, side by side with the Sun: [docs/architecture.md](docs/architecture.md), "The heating"; whose numbers they were
compared with: [docs/references.md](docs/references.md).

***How good:***
| | This model | Observed, or modeled elsewhere |
|---|---|---|
| Tilt of the current sheet at the minima | 7°, 27°, 9° (the means over ±1 year 5°, 27°, 12°) | about 5–15° (WSO) |
| Tilt at the maxima | 84° and 73° (the means over ±1 year 75° and 71°) | 70–80° (WSO) |
| Open flux, both signs | 3.2, 4.2 and 3.6 × 10²² Mx at the minima, down to 1.6 at the reversals | from the interplanetary field 4.8–6.2 × 10²² Mx in July 2010 (Linker et al. 2017), 4–10 in 2014 ([Heinemann et al. 2024](https://arxiv.org/abs/2402.12805)) |
| Polar coronal holes at the minima reach down to | 58–63°, 58–65°, 64° | ~60° |
| Open share of the photosphere | 10–16% at the minima, 4% and 13% at the maxima | coronal holes seen in EUV cover 2–12% through cycles 23 and 24 ([Lowder et al. 2017](https://arxiv.org/abs/1612.07595)) |
| Temperatures at the tops of the loops | median 1.8–2.0 MK at the minima, 1.7 at the maxima; there 1.6–2.4 MK between feet of over 30 G | 1.4–1.65 MK in quiet streamers from 1.4 to 3 R ([Del Zanna et al. 2018](https://arxiv.org/abs/1808.07951); [Boe et al. 2023](https://arxiv.org/abs/2306.04826)); the cores of active regions 3–4 MK |
| The closed corona on six quiet days, weighed by n² as measurements are | 1.5–1.6 MK, ± 0.1 from day to day, from 1.03 to 2 R; (1.3 ± 0.2) × 10⁸ cm⁻³ at 1.055 R, 1.0–1.1 at the two minima; 1.3 × 10⁷ at 1.55 R, 5 × 10⁶ at 2 R | at 1.03–1.2 R 1.25–1.36 MK and (1.0–1.15) × 10⁸ in 2009, 1.55–1.58, of which 0.1 may be the instrument's, and (0.8–1.0) × 10⁸ in 2018 ([Lloveras et al. 2020](https://arxiv.org/abs/2004.06815)); 1.4–1.65 MK and (0.7–1.3) × 10⁷ at 1.5–1.55 R; as hot and (1.3–2.6) × 10⁶ at 2 R (whose: docs/references.md) |
| Heat that comes up all the feet | 1.2–1.3 × 10²⁸ erg/s at the minima, 2.6 and 2.4 at the maxima; up those of the closed lines 0.9, 2.5 and 2.1 | at a minimum 1.8 by the losses of the quiet Sun (Withbroe & Noyes 1977), 1.4–2.0 and 2.9 in global models (Evans et al. 2026; Lionello et al. 2009); at a maximum some 3, by the light of cycle 24, to 10 in cycle 22 (Peres et al. 2001) |
| Light of the closed corona over 0.3 MK | 3.6–3.9 × 10²⁷ erg/s at the minima, 15 and 12 at the maxima | 5.8 × 10²⁷ in the second half of 2010, 10.6 in early 2014 (3.4 and 6.4 from the side toward us, [Schonfeld et al. 2017](https://arxiv.org/abs/1706.09525), Fig. 13; from afar one sees 0.58–0.61 of the light of such a corona) |

- At the minima the corona is a dipole: the streamer belt along the equator, open field from the poles, a flat current sheet;
  at the maxima the neutral line swings over all latitudes, the polar holes shrink to 3–22° around a pole or vanish and small
  holes open beside the active regions.
- One of the three minima bends the sheet more than WSO's: they are the starts of the cycles here, when flux of the last cycle may
  still linger at low latitudes.
- The open flux follows the axial dipole, with spikes from big active regions at the maxima. At the minima it is about two
  thirds of the interplanetary values, at the reversals it falls to a third of them and less, and over the rise and the maximum of cycle
  1 it is 2.8 × 10²² Mx on average, about half. The potential fields of observed magnetograms fall shorter still, with about a third in
  those years (Yeates 2020; the open flux problem, Linker et al. 2017). The corona with currents of stage 3 opens 1.7 times as much.
- The corona is as bright as the Sun's for its magnetic flux, within the errors of the yardsticks. (That is no blind test of the
  constant, which came down from 8·10⁴ after the star had come out too bright.) From 2010 to 2014 the light of the side of the Sun
  toward us followed its flux along one line, 1.3 × 10²⁷ erg/s and 1.6 × 10⁴ more for each maxwell (Schonfeld et al. 2017 against the
  flux of [Yeates 2020](https://arxiv.org/abs/2007.10649) on maps as smooth as these, both read off figures). The model's lies at
  0.8–1.0 times it at the minima, 1.1 at 1.1–1.5 × 10²³ Mx and 1.3–1.4 near the maxima; the light alone does not say whether the
  constant makes that excess. Another yardstick, the irradiance in whole bands (Toriumi & Airapetian 2022; [Namekata et al.
  2023](https://arxiv.org/abs/2302.10376)), has the Sun 1.25–1.45 times brighter: by it the maxima are right and the minima a third too
  dark. (That a minimum here has six tenths of the light of 2010 is because the Sun had two to three times the flux then.)
- Too much of the light is that of plasma under 1.3 MK. On the Sun such plasma shone alike from 2010 to 2014, with 0.8–0.9 × 10²⁷ erg/s
  on the side toward us; here its light grows threefold from the minimum to the maximum, where it is five times the Sun's, and plasma
  over 2 MK gives a quarter of the Sun's.
- The quiet corona has 1.5–1.6 MK from 1.03 to 2 R: low down as the Sun's had in 2018, 0.2–0.3 MK more than in 2009, and higher up as
  its streamers have. At 2 R it is two to four times too dense. The agreement in temperature proves less than it seems. The length
  within which lines leave their heat was taken from print, but after eleven ways of leaving it had been set beside the Sun, and several
  do as well (docs/architecture.md, "The heating"). And at a minimum the potential field of the closed lines is not to be trusted: the
  gas that the law puts on the closed lines presses harder than their field, 1.5–5 times in the mean from 1.03 to 1.5 R and harder than
  it nearly everywhere above, as in a streamer of the Sun ([Li et al. 1998](https://doi.org/10.1086/306244)). Such lines swell and
  in part open, as the whole star of stage 6 shows.
- The cores of active regions are too cool. Where the field hardly falls from the feet of a loop to its top, 400–800 G give 2.8–4 MK by
  the law; where it falls to 0.4, as over real regions, 800 G give 2.8–3.3. Heat that comes in bursts to few lines at a time would make
  them hotter; steady heat to all lines does not.
- How much heat and light there is hangs on a choice as well: a foot takes the flux density through the surface, |B_r|, and not the
  field there, |B|, by which the whole star would get half as much heat at a minimum. The network that feeds the lines stands upright in
  the surface, which is the reason for it.
- Nearly all of the closed corona rests: the solver finds no steady state that lasts for 4–10% of the closed loops at the minima and
  3–5% at the maxima, a twentieth of the volume, and on quiet days a seventh of the volume at 1.03–1.2 R. At a maximum most of those are
  loops of active regions: of those with more than 30 G at both feet and tops under 100 Mm a third have none by volume, 34 ± 16% on
  three days, for their field falls steeply and their heat is left low. They evaporate, condense and rain for ever. On the Sun half of
  the volume of one region rained ([Şahin & Antolin 2022](https://arxiv.org/abs/2205.10794)), 7–30% of that of another ([Antolin &
  Rouppe van der Voort 2012](https://arxiv.org/abs/1112.0656)), and half of the regions of the year 2000 pulsed with the periods of such
  loops, which those who found it lay rather to a heating that wavers ([Auchère et al. 2014](https://arxiv.org/abs/1312.3792)). The
  model's third hangs on the length of the law: 61% with 60 Mm, 32 with 139. The loops without rest are drawn in the nearest state to
  one.

***Checks of the solver*** (`npm run checks`): a dipole on the photosphere against the exact PFSS solution, B_r on the source
surface over that below 3/(2ρ³ + 1) = 0.093023: errors 0.014%, 0.003%, 0.001% with 24, 48, 96 cells in r (second order; cos θ is an
exact discrete eigenvector, so this tests the radial part); the photospheric B_r comes back exactly; the divergence of every cell
is ~10⁻⁷ of the flux through a face (single precision storage). Higher harmonics on the full grid: l = 2, m = 1 within 0.03%,
l = 3, m = 2 within 0.03%, l = 6, m = 4 within 0.5%.

***Limits:*** the potential field has no currents, so no sheared filament channels, no flux ropes, nothing to erupt: that is stage 3.
The source surface is a fixed sphere, while the real one bends with the streamers. The constant of the law of heating is known within a
factor of two, the length within which it leaves its heat less well still; the heating is steady, where the Sun's heating comes in
bursts, and loops without a steady state that lasts are drawn in one. The images, made of 8000 tubes, look combed where the real corona
is smooth.

***`config.json`, `corona`:***
- `grid` — cells in ln r, in cos θ (even), in φ (a power of two dividing the columns of the surface); `source` — R
- `every` — days between the source-surface records; `lines` — field lines in the pictures; `holes` — rows of the open-field map
- `hot` — `lines`, `floor` (G) of the footpoints' weights, `open` (cm⁻³ at the base of open tubes), `blur` (pixels)
- `views` — `size` (pixels), `inclination`, `saturation` (G, of the magnetograms); `video` — `every` (days between frames of the
  cycle video) and `spin` (frames of a turn at the first maximum), or null; `seed`

***`config.json`, `heating`,*** the law for all links: `perFlux` c (erg s⁻¹ Mx⁻¹), `network` B₀ (G), `within` — the length λ from a foot
over which the heat left along a closed line falls e-fold (Mm); `open` — that on lines that never come down (Mm; no run uses it: a line
that leaves a box is heated as a closed one twice as long, and the open lines of the whole star have their own, `globe.heating`).

***A run*** goes into `runs/<start>-corona/`: `config.json`; `history.json` with a record every 27 days (open flux, tilt of the
current sheet, axial dipole, polar fields, unsigned flux) and the numbers of the snapshots; `report.html`; `corona.mp4` (field lines
over the disk with the source surface and the photosphere, every two rotations through the reported cycles); `spin.mp4` (a turn of the
star at the first maximum, field lines and the 193 Å-like image).

***How to use:***
```bash
npm run corona
```

A run of 33 years with both videos takes 10 minutes on one thread (ffmpeg on another; measured beside other runs, about a tenth of it
for the states of the loops), its memory peaking at ~450 MB while the turn of the star is drawn.

## :ribbon: Stage 3: the corona with currents

***Model:*** magnetofriction (van Ballegooijen, Priest & Mackay 2000; Yeates, Mackay & van Ballegooijen 2008). The photosphere of
stage 1 drags the footpoints of the coronal field, and the field relaxes toward a force-free state as if the plasma slid along it
against a friction, v = (1/ν) J × B / B², while the solar wind combs its top out radially:

```
∂A/∂t = v × B = −(1/ν) J⊥ + v_out r̂ × B
```

- The grid is of the kind of stage 2, 32 × 96 × 256 cells uniform in ln r, cos θ and φ (20 Mm in r at the base, 1.2° in θ at the
  equator, 1.4° in φ): A on the edges of the cells, B = ∇×A on the faces by Stokes' theorem (so ∇·B = 0 to round-off), J = ∇×B on the
  edges by differences built as the potential field of stage 2 is, so that its current is zero to round-off; the outflow upwind. The
  grid of stage 2 itself, 48 × 160 × 512, makes about 15 times the work (5 times the cells, 3 times the steps); a rented RTX 4090, which
  the smaller one does not fill, takes some 7 times as long over it.
- The field keeps its twist. An electric field v × B has no part along B, and so the helicity of the field changes only by what goes
  through its boundaries; but on a grid the averages of B and J onto the edges leave such a part, and by it the scheme used here until
  27 December 2026 gave away half of the twist of a region within a week. Now the edges first move by −(1/ν) J alone, and then every
  cell takes out of the rates of its twelve edges just what they would change in its share of the helicity of the grid, four times over,
  the edges of the photosphere moving as they are told. What the footpoints put in is there to within 1% days later on every grid tried,
  the excess going with the step in time (over five driven years the books close to 0.4% and better; with 5.4 times the relaxation, over
  a year and a half, to 1.3%), and the energy only falls. What reconnects does so at the grid: a twist that changes along or across B
  within two or three cells dies within the hour, one over eight cells lives for weeks. An explicit hyperdiffusion of 10³¹ cm⁴/s smooths
  what is left, as in [Yeates 2024](https://arxiv.org/abs/2405.14322), moving helicity about without taking any.
- The relaxation 1/ν is 3.2·10¹⁵ cm²/s at the photosphere and grows as r², to 2·10¹⁶ cm²/s at the source surface: the cells grow as r,
  so every cell relaxes in the same number of steps. (In Yeates 2024 it is 1.7·10¹⁶ r² cos²λ, 5.4 times more at the equator, the same at
  65°.) Structures of 100 Mm low down relax in about 9 hours, the whole corona in about two weeks, faster than the photosphere changes
  them. Near the poles, where the cells narrow in φ and would shorten the step, a polar filter (as in global atmospheric models) slows,
  ring by ring poleward of 45°, only the modes in φ that would diffuse faster than on a ring at 45°: the rate of mode m is multiplied by
  min(1, (sin θ / sin 45°)² / sin²(π m / n_φ)). The large scales relax at full speed up to the poles and no mode is frozen. (A sharp
  cutoff did freeze the modes above it while the staggered components beside them, cut at other rings, drove them: over years a ripple
  grew to ±170 G on the polar rings of the source surface and swelled the open flux ninefold; a check now puts such a ripple in and sees
  it relax.) The outflow is 100 km/s at the source surface and fades inward over 0.1 R (Mackay & van Ballegooijen 2006); what shapes the
  top is v_out ν, here two thirds of that of Rice & Yeates (2021), who take 150 km/s with the same ν and let the wind act through the
  whole corona. On the source surface itself the wind acts alone, so the field at rest is radial there.
- The photosphere drives the boundary four ways. (1) Its B_r through a stream function χ, B_r = −∇²χ, solved on the discrete harmonics
  of stage 2 and interpolated across each day: the inductive part of the photospheric electric field. (2) The differential rotation and
  the meridional flow also carry footpoints along the polarity inversion lines, which moves no B_r and so is missing from χ: their
  electric field v × B_r r̂ is split on the grid into a gradient and the rest, and the gradient is added to the photospheric A (van
  Ballegooijen, Cartledge & Priest 1998). (3) The regions come up where they are. The electric field of χ does not end where B_r stops
  changing: by it a birth moved the feet of the field all over the star, by tens of Mm on the days of the big ones ([Yeates
  2017](https://arxiv.org/abs/1701.06780) warns of it). Now the two patches of a region move apart along the line between them, A = ŷ ∫
  B_r dx on it, while the flows carry it along whole, and no edge outside the region moves. As it grows a region turns its poles, both
  alike, in step with the flux that comes up, and so brings a helicity of h Φ², h = 0.05 (N(0, 1) − 0.01 λ), λ its latitude in degrees.
  |h| is 0.034 in the median, as in the larger of 136 emerging regions ([Sun et al. 2024](https://arxiv.org/abs/2403.18354): 0.035 over
  5·10²¹ Mx, 0.045 for all), and by this law 56% of the regions keep the hemispheric rule at birth, which leaves a fifth of the helicity
  of a hemisphere unbalanced, as in cycle 23 without what the rotation puts in ([Georgoulis et al.
  2009](https://doi.org/10.1088/0004-637X/705/1/L48)). In regions of any age 63–65% keep it ([Park, Leka & Kusano
  2020](https://arxiv.org/abs/2010.06134)); the rest the flows of the model have to add. (4) Helicity condensation (Antiochos 2013): the
  vortical flows of the supergranules, turned by the Coriolis force, twist every small flux element, and reconnection between neighbors
  leaves the twist where B_r varies, on the inversion lines; averaged over the cells, ∂A/∂t = −∇(ζ B_r) (Mackay, DeVore & Antiochos
  2014). ζ follows from the vortices measured in the average supergranule, 12 m/s at most at 40° and growing as Ω sin λ ([Langfellner et
  al. 2015](https://arxiv.org/abs/1504.00223)): 180 sin λ Ω(λ)/Ω(0) km²/s, and less in strong field, over 1 + (B_r / 110 G)², where
  supergranules fade. The models have taken 200–2000 km²/s, and this one 2000 sin λ until 27 December 2026. (2)–(4) leave B_r exact
  while the shear and the twist climb into the corona.
- The start: the potential field of the chosen day, its A built up shell by shell in the gauge A_r = 0.
- On the GPU: the same kernels in WGSL (`friction-gpu.js`) run through WebGPU in a page of headless Chrome, driven from Node a day at a
  time (`browser.js`); the integrated GPU makes a step of the 786 000 cells in 21 ms, a core in about a second. The photospheric edges
  of A are made from χ in double and handed over: made on the GPU in single precision, B_r on the cells around the poles, a second
  difference of χ over cells narrow in φ, came out wrong by 0.05 G (0.3 G on the finer grid), a noise poleward of 80° that grows as the
  grid gets finer. The GPU agrees with the CPU code (`friction.js`, the reference) to 2·10⁻⁵ G of 100 G after 60 steps on 16 × 48 × 128
  cells.
- Filament channels, the measure of the hemispheric rule: at each boundary of two photospheric cells across which B_r changes
  sign, the field of the low corona above (under 1.1 R) against the normal of the inversion line; where it runs along the line
  more than across it (over 45° from the normal) the line holds a channel, dextral or sinistral by its axial field seen from the
  positive side (Martin et al. 1994). Each piece of line weighs its length times the jump of B_r across it, so that lines between
  strong fields, which have flux to feed filaments, count more (after the PIL measure of Mackay et al. 2018).
- Filaments: the dips of field lines (horizontal within 0.2, curved upward, over 45° from the normal of the inversion line below,
  as the field of prominences runs) under 1.3 R and over an inversion line (both polarities within a cell of the column),
  gathered over the photosphere into groups, each with the chirality of its dips.
- Flux ropes, looked for every day under 2 R as [Yeates (2014)](https://arxiv.org/abs/1304.0609) finds them: on the axis of a rope the
  tension and the pressure of the field pull and push in opposite senses above and below. Groups of such cells that share a field line
  are one rope; the lines through its cells give its flux, its twist and its feet, the potential field how fast what holds it down falls
  off with height. Ropes are followed from day to day by where their axes lie, carried by the rotation. One has let go if it went up and
  did not stay: twisted by half a turn or more and under 1.25 R within ten days, it has risen by 25 Mm or more and then is over 1.4 R,
  or was over 1.3 R or had half of its flux open into the wind when it was last seen and is not found for three days more. The corona of
  the day on which each of the ten largest began to rise is kept, for stage 6 to start from. Besides, the bursts of the power the wind
  carries out through the top, v B_h² / 4π, each rising by at least the mean power of the run above the lowest power since the previous
  one (as Yeates 2024 counts them).

***How good*** (years 12.5 to 16.5 of four Suns, the seeds 1–4: the rise and the maximum of cycle 1 at 15.33; the first year after the
potential start is left out; ± the scatter of one Sun about their mean):
| | This model (`config.json`) | Observed or modeled elsewhere |
|---|---|---|
| Filament channels keeping the hemispheric rule (weighted by the jump of B_r) | 79 ± 3% (81% dextral in the north, 78% sinistral in the south); 86 ± 3% on the lines between fields over 2 G apart | 80–90% of filaments (Martin et al. 1994; Pevtsov et al. 2003), quiescent ones 85–97% through cycle 24 (Ouyang et al. 2017); in the model of [Mackay et al. (2018)](https://doi.org/10.3847/1538-4357/aaec7c), in the rise, 56–58% without condensation, 68–70% with 200 km²/s, 76–78% with 500, 83–86% with 1000 |
| The same by latitude, every 10° from the equator to 70° | 73, 82, 87, 87, 65, 28, 17% | |
| Channels of the polar crowns (poleward of 50°) | 22 ± 12% | the rule in polarimetry of polar crown prominences at the minimum and in the rise (Leroy 1978; Leroy et al. 1983); in the model of [Yeates & Mackay (2012)](https://arxiv.org/abs/1206.2327) the rule through the rise up to the reversal, against it for ~5 years after; in that of Mackay et al. (2018) against it in the rise and in the decline without condensation and with up to 500 km²/s |
| Filaments (dips over inversion lines) keeping the rule | 61 ± 3%: half of those under 3 G, 71% at 3–10 G, 84% over 10 G; 34 at a time | 80–90% |
| Free energy | 26 ± 2% of the potential energy on average (8–51% on nine days of ten), at most 62–77% | 14–25% over cycle 24 ([Yeates 2024](https://arxiv.org/abs/2405.14322)) |
| Power that feeds it, destroyed by the friction all but 1% | 3.6 ± 0.5 × 10²⁶ erg/s | the quiet corona loses 2 × 10²⁸ (Withbroe & Noyes 1977): the slow drag of the footpoints cannot heat it |
| Open flux | 4.8 ± 0.5 × 10²² Mx, 1.70 ± 0.07 times that of the potential field; at the minima 1.23–1.31 times (on 24 × 64 × 128 cells) | the potential field gives half or less of what the wind carries, 4–10 × 10²² Mx unsigned at 1 AU (stage 2) |
| Open share of the photosphere | 15% on average, 8–38% on 24 days | coronal holes 2–12% (Lowder et al. 2017), 12% in July 2010 ([Linker et al. 2017](https://arxiv.org/abs/1708.02342)) |
| Power carried out by the wind | 3.5 ± 0.5 × 10²⁴ erg/s; 0.048 ± 0.005 bursts of it a day, counted on daily means | ~2 × 10²⁴ erg/s, 0.13 bursts a day (Yeates 2024, the latter for untwisted regions and read off his Fig. 7) |
| Flux ropes under 1.44 R | 19 ± 1 at a time, their axes at 41–46 Mm and with 0.76 of a turn in the median, a quarter over a turn; 68 ± 4% by the rule | 19–48 through a cycle by the same recipe ([Yeates & Mackay 2009](https://arxiv.org/abs/0904.4419), [Yeates, Constable & Martens 2010](https://arxiv.org/abs/1003.4653)), ~11 by lines of much helicity (from the numbers and mean lives in [Lowder & Yeates 2017](https://arxiv.org/abs/1708.04522)) |
| Ropes that let go | 0.166 ± 0.007 a day: 0.13 in the rise, 0.18 before the maximum, 0.19 after it; 82% by the rule | in such models 0.24 a day over 1996–2014 (Lowder & Yeates 2017), and 0.49 with the ropes found as here but called gone by their speed, 0.4 at the minimum to 1.5 near the maximum ([Yeates 2014](https://arxiv.org/abs/1304.0609)); 0.11–0.94 (Yeates et al. 2010); the Sun throws out several a day at a maximum |
| Helicity missing at the end, of all that was moved in five years | 0.04–0.33% | |

![The chirality of the filament channels over 33 years by latitude: as the model stands (top) and with half the slope of the differential rotation (bottom)](docs/images/chirality.png)

*The chirality of the filament channels by latitude over three cycles, on 24 × 64 × 128 cells: dextral in orange, sinistral in blue, the
paler the weaker or the more mixed. Top: as `config.json` has it, by the hemispheric rule up to some 50° in the rise of a cycle and 35°
in its decline, against it beyond. Bottom: with half the slope of the differential rotation the rule holds up to the polar crowns in the
rise and is lost there in the decline.*

- The chirality of a channel goes with how its inversion line runs. The equatorward feet of the field run ahead with the differential
  rotation, and that turns the axial field over a line along the meridian by the rule, over one along the parallel against it ([Zirker
  et al. 1997](https://doi.org/10.1023/A:1004946303735)). In 44 states of the four Suns the channels on lines steeper than 30° to the
  parallel keep the rule at 90% (79% within 10° of the equator, 94–96% from 20 to 50°), and they are three quarters of all below 45°. So
  the flows and the tilts of the regions make most of the rule by themselves: 69%, without condensation and with regions twisted either
  way alike (table below); with the condensation taken from the measured vortices of supergranules it is 78%. The twist that the regions
  bring adds a tenth to the free energy and changes nothing else beyond chance on the one Sun tried without it; in Yeates (2024) it adds
  half as much again and more. His regions of (1–3)·10²² Mx carry 2–5 times as much for their flux on average, 0.06–0.16 of its square
  by our estimate from what leaves the runs of [Yeates & Bhowmik (2022)](https://doi.org/10.3847/1538-4357/ac7de4) through the top; ours
  have 0.034 in the median, as was measured in regions of up to 1.6·10²² Mx as they emerged.
- The polar crowns come out against the rule, as they do in the model of Mackay et al. (2018) with a condensation as weak as this: here
  it is some 120 km²/s at 50–60°, there it takes 950 in the rise and up to 2000 in the decline to turn them. Poleward of 45° three
  quarters of the channels lie within 10° of the parallel, and 16% of these keep the rule. This is no trace of the potential start: over
  33 years of the first Sun (picture) it comes back in every cycle, with 17–27% by the rule in the last two years before a maximum,
  12–23% in the year and a half after it and under 10% in the years that follow; only two to three years before the second and the third
  maximum there were 52 and 59% (10% before the first, still near the start).
- With half the slope of the differential rotation the crowns (on 24 × 64 × 128 cells, as in the picture) keep the rule at 69–91% in the
  last two years before a maximum, with a condensation of `strength` 1000 km²/s at 60–78%, with 5.4 times the relaxation at 46% in place
  of 20. In the decline none of these helps for long: from two and a half years after the maximum on under a fifth of the crowns keep
  the rule in every run. Yeates & Mackay (2012), with the same rotation and hyperdiffusion and no condensation, find the rule there in
  the rise, up to the reversal, and again from the middle of the decline, when the highest lines lie nearer to the equator. With 5.4
  times our relaxation everywhere, that of Yeates (2024) at the equator (at 50–65° his is 2.2–1 times ours), and like them without
  condensation the one Sun tried has 60% two to three years before the maximum and 36% in the last two, against 32 and 12% with ours (60
  and 19% before its next maximum): in the rise the friction may make part of the difference. In the decline it makes none: from 1.5 to
  6.7 years after the maximum the channels at 40–50°, from 4.5 years on the highest there are, have 1–30% by the rule with the one and
  9–36% with the other. The rest is open, as is what sets the two models of that group, of 2012 and of 2018, apart.
- What else the numbers hang on, tried on the first of the four Suns:

| | Channels by the rule; polar crowns | Free energy | Ropes at a time; let go a day | Open flux over potential | Wind, erg/s |
|---|---|---|---|---|---|
| As `config.json`, years 12.5–16.5 | 78%; 35% | 23% | 17.5; 0.16 | 1.65 | 3.1 × 10²⁴ |
| On the grid of stage 2, 48 × 160 × 512 | 76%; 30% | 28% | 22.8; 0.24 | 1.67 | 3.6 × 10²⁴ |
| Regions without twist | 79%; 31% | 21% | 17.5; 0.15 | 1.64 | 3.0 × 10²⁴ |
| No condensation, regions twisted either way alike | 69%; 22% | 21% | 17.1; 0.15 | 1.64 | 2.8 × 10²⁴ |
| Condensation of `strength` 1000 km²/s in any field: 480 at 30°, 710 at 60° (other models take 200–2000 at all latitudes) | 92%; 66% | 38% | 19.8; 0.24 | 1.83 | 7.3 × 10²⁴ |
| As `config.json`, the year 14–15 of a run from 13.5 | 76%; 21% | 21% | 20.7; 0.19 | 1.85 | 3.0 × 10²⁴ |
| The same with 5.4 times the relaxation, as at the equator in Yeates (2024) | 80%; 34% | 14% | 10.9; 0.06 | 1.49 | 6.6 × 10²⁴ |

- On the finer grid, with five times as many cells, the patterns stay: the channels keep the rule nearly as often, and the open flux and
  the helicity that the corona holds stay within 2%. The rest grows: the free energy and the power that the wind carries out by a fifth,
  both in every half-year, the ropes at a time by a third, those that let go by a half (352 for 229); and the filaments come in smaller
  pieces, 49 at a time for 32. The default grid lacks energy mostly in what is under some ten of its cells across: on five days of which
  the coronas of both runs were kept, the waves around the star longer than 400 Mm hold 5% more of it on the finer grid, those of
  220–400 Mm 17%, those of 110–210 Mm half as much again. On 24 × 64 × 128, 32 × 96 × 256 and 48 × 160 × 512 cells this Sun has a free
  energy of 16, 23 and 28% of the potential one. If the error falls as a power of the cell's size, this goes toward 30–35%, depending on
  which side of a cell is taken for its size, and the default grid holds two thirds to three quarters of it. How many ropes let go has
  not settled. Yeates (2024), whose grid has as many cells as this finer one, finds the eruptivity 20–40% lower on half his resolution,
  much as here, but the free energy within 5% (his Appendix B.1). Why it changes more here is open: between the two coarser grids it
  grows 1.4–1.65 times in every variant tried, with 5.4 times the relaxation too.
- The coefficient of the friction, which nothing measured gives, matters at least as much as the grid. With 5.4 times the relaxation the
  corona holds as much helicity over that year (a fifth less over the years 10.5–17.5 on 24 × 64 × 128 cells) but spreads it more
  evenly: a third of the free energy is gone, half of the ropes and two thirds of those that let go. The outflow and the hyperdiffusion
  matter little: with 50 or 200 km/s in place of 100, or with none of the latter (on 24 × 64 × 128 cells), the energy, the open flux and
  the channels stay within 3% and the ropes at a time within 5%, while the power that the wind carries out goes up by a half or down by
  a quarter; how many ropes let go these runs, with a search every sixth day, cannot tell.
- Half of the ropes that let go carry (2–11) × 10²⁰ Mx, the largest of 971 had 54 × 10²⁰; three in four rise, one in four opens into the
  wind. They begin to rise low, their axes at 54 Mm in the median, where the potential field falls off with an index of 0.58 (855 of the
  971, those that it lies mostly across). On the day before their largest step up within a day, 46 Mm in the median, it is 1.1, and over
  1.3, where the torus instability sets in, for a third of the 562 that can be followed so far under one name. Within 20° of a rope,
  from its first rise until two days after it is gone, the friction destroys more than at the pace of the five days before: by 3–6 ×
  10³⁰ erg in the median from Sun to Sun, by 1.4–2.2 × 10³¹ in the upper quartile, 3–6 × 10³² at most; together 8% of all that it
  destroys.
- What the start leaves behind is forgotten within half a year: a run started at 13.5 agrees over the year 14–15 with the first of the
  four Suns, started at 11.5, within 4% in the energy, the fluxes, the channels and the number of ropes. The polar crowns agree over the
  first half of it, 30% by the rule in both, and part in the second, 14 against 30%: how a crown comes out hangs on small differences.

***Checks*** (`npm run checks`, on 16 × 48 × 128 cells with a dipole and a bipole of ±100 G): A built from the potential field gives
back its B within 4·10⁻⁶ G, with a divergence of 5·10⁻¹⁶ of a face's flux; held for a day without outflow the potential field keeps its
energy to 3·10⁻¹² (it carries no current); of the helicity that a quarter turn of the bipole puts in 1.002 is there at the end of the
turn and 1.004 two days later, without a wind, while the energy never rises; the energy it loses in the next hour is 0.998 of what the
friction destroys by the books; the hyperdiffusion takes 0.93 of the energy it should from a wave of twist; a region that comes up
brings its B_r to 5·10⁻¹⁴ and moves no edge outside itself, and its turn puts in the helicity asked for; the star turned as one body
with a region on it gets 2% of the helicity that carrying the region alone would put in; a full turn of the bipole's footpoints
counterclockwise makes only dextral dips over it, clockwise only sinistral; the shear of the flows changes the photospheric B_r by
3·10⁻¹⁶ of what the flows themselves do, and for an axisymmetric field it is the whole of v_φ B_r (to 3·10⁻¹⁴); helicity condensation
changes it by 6·10⁻¹⁵, and counterclockwise vorticity over the bipole makes only dextral dips (11 and none); a ripple of mode m = 20 put
on the rings next to the poles relaxes from 4·10⁻² to 9·10⁻⁵ G in 2 days, so the polar filter freezes nothing; and the rope finder finds
half a torus of 160 Mm with two turns, set into an arcade on the default grid, once, at 144 Mm, with the sign of its twist and 1.88
turns.

***Limits:*** magnetofriction has no plasma: no pressure, gravity or inertia, so the field relaxes but does not oscillate, and an
eruption is a slow rise and a push out by the wind, not a fast ejection; flares are not here, only the free energy they could release
(stage 5). The friction coefficient is a model parameter, not a physical one, and so is the outflow; the free energy and the ropes hang
on the first. Regions come up as two patches that move apart on the boundary rather than as twisted tubes from below. Cells of 14–20 Mm
low down hold channels a few cells wide and ropes of three or four, so the filaments are coarse, and on the grid of stage 2, tried for
one of the four Suns, the free energy is a fifth higher and one and a half times as many ropes let go. The polar crowns come out with
the wrong chirality. And the numbers are of half a cycle of a made-up star, though for four random draws of its regions
([docs/limits.md](docs/limits.md)).

***`config.json`, `friction`:***
- `grid`, `source` — as in `corona`; `start` — the year the corona starts from its potential field; `years` — how long it runs
- `relaxation` — `surface` (1/ν at the photosphere, cm²/s), `power` (its growth with r); `polar` — the latitude (°) poleward of
  which the rates of A are filtered in φ; `hyperdiffusion` (cm⁴/s, 0 for none); `outflow` — `speed` (km/s at the source surface), `width`
  (R); `courant` — the share of the stable step
- `shear` — the shear of the flows on or off; `condensation` — `strength` (ζ in km²/s over Ω(λ) sin λ / Ω(0), counterclockwise in the
  north), `strong` (G, where it has halved; none: the same in any field), or null; `twist` — `scatter` (of the helicity of the regions over
  the square of their flux) and `slope` (of its mean, in scatters a degree of latitude), or null for none
- `device` — `gpu` or `cpu`; `ropes` — `every` so many days (1, or most of those that let go are missed), `keep` the states of so many
  of them, or null; `losses` — rows of latitude and columns of longitude of the map of what the friction destroys, made at every search,
  or null; `lines` — field lines in the pictures; `dips` — `height` (R), `flat`, `shear` (°), `near` (cells from an inversion line),
  `smallest` (columns of the smallest filament); `skew` — `height` (R), `strong` (G of the jump of B_r across a strong line), `shear`
  (°), `high` (the latitude, °, of the polar crowns); `frames` — days between frames of the video, or 0; `snapshots`; `views` — `size`,
  `inclination`, `saturation`, `opacity` (of the prominence plasma in Hα, per R of column); `seed` (of the twist of the regions)

***A run*** goes into `runs/<start>-friction/`: `config.json`; `history.json` (each day the energy, its potential reference, the open
flux and its potential reference, the wind power, the regions born and coming up, the helicity that each driving puts in and what leaves
through the top, the power that the friction destroys and that the wind takes inside; every region with its twist; every `frames` days
the channels by chirality (all, on strong lines, at the polar crowns, by latitude, by how their lines run), each filament with its
latitude, chirality, volume, field and height, the dips, the twisted lines and the helicity; the ropes that let go); `ropes.jsonl`
(every search a line with all ropes); `losses.bin` (what the friction destroys by latitude and longitude, erg/s, float32, a map for each
day of the history with `friction`); `report.html`; `friction.mp4` (every `frames` days: field lines by twist over the magnetogram, the
Sun in Hα, the synoptic map of the filaments); `state.bin` (the final A, to look at the corona again without running it) and
`state-<call>.bin` (A on the day each of the largest ropes that let go began to rise).

***How to use:***
```bash
npm run friction
```

The five years of `config.json` take 10 hours on the integrated GPU (934 steps a day, a search for ropes every day, a frame of the video
every 6 days; Node, feeding it, keeps one core), plus a minute to spin the photosphere up to the start; a year takes 2 hours. On a
rented RTX 4090 they took 1.6 hours with five other runs beside them; on the grid of stage 2 (`"grid": [48, 160, 512]`, docs/running.md)
they take some 8 with the card to themselves. Runs side by side, by half-years, by phase of the cycle and by latitude:
`npm run compare -- runs/<a> runs/<b>`.

## :fire: Stage 4: the thermodynamics of prominences

***Model:*** the plasma along single field lines of the corona of stage 3, each a tube in 1D (Antiochos & Klimchuk 1991; Karpen
et al. 2001; Luna, Karpen & DeVore 2012). Under the one law of heating nearly every such line has a steady state, hot and thin, and
stays in it: nothing condenses. But under the same heat it can hold cool gas in its dip, a thread, for the day and a half that it was
followed, and longer by the pace at which such threads gain from the corona or lose to it. In the model that gas has to be brought:
lifted with the field, when a dip forms low over an inversion line where flux cancels (cold already, or as dense gas of the low corona
that cools on the way), or thrown up cold at one of the feet. (Heated within 10–20 Mm of its feet a long line has no steady state: its
chromosphere evaporates into the corona, which grows too dense to stay hot, cools and condenses, over and over: thermal non-equilibrium.
So Luna et al. heat theirs, and so did this model until 31 December 2026.)

```
∂(ρA)/∂t + ∂(ρvA)/∂s = 0
∂(ρvA)/∂t + ∂((ρv² + p)A)/∂s = p ∂A/∂s + ρ g_∥ A
∂(EA)/∂t + ∂((E + p)vA)/∂s = ρ v g_∥ A + ∂(A κ₀ T^{5/2} ∂T/∂s)/∂s + A (H − n²Λ(T)),   p = 2nkT, E = p/(γ − 1) + ρv²/2
```

- The tubes: field lines through the cells that stage 3 takes for the dips of its filaments (from its `state.bin`; the field is level
  there within 0.2, so that a line through one need not go down and up again: of the 120 below 50 dip by 1 Mm or more, 57 not at all),
  the largest filaments first, at most a dozen lines from each (two dozen in the runs below), followed both ways down to the
  photosphere; closed lines of 50–600 Mm. Along each: the cross-section A ∝ 1/B (at its feet, where the lines of the global field come
  down at a slant, a tube is as wide as the surface that its flux comes out of, over the lowest 1.5 Mm, and from there on comes over to
  the width of its own field, e-fold in 5 Mm), gravity along the line, 10 Mm of chromosphere at 2·10⁴ K standing vertically under each
  foot as the reservoir of mass. Fully ionized hydrogen; optically thin losses Λ(T) of Klimchuk, Patsourakos & Cargill (2008); Spitzer
  conduction.
- The heating is the one law of all links (stage 2), by the flux density through the surface at each foot of the line, and the line
  begins in its steady state under it.
- The cool gas (`supply` in `config.json`): by default a column of 3·10⁻⁵ g cm⁻² lies in the dip of each line, or at its top where it
  has none, from the start, at 2·10⁴ K and the pressure that is there, as if it had come up with the field; a model that throws it up
  puts, by our estimate from its thread of 15 Mm, (2–5)·10⁻⁵ there ([Huang et al. 2021](https://arxiv.org/abs/2104.13546)). With
  `--thrown` it streams up one foot of each line, the one from which the way to the dip is the lower one: 0.77 times an hour, at random
  times, drawn from the 53 streams that [Sun et al. (2023)](https://doi.org/10.3847/1538-4357/acaa3e) measured in 69 hours at one foot
  of a filament as it grew (17–183 km/s across the sky, and so at least that, 57 on average, 2–21 minutes, at an assumed 3.3·10¹⁰ cm⁻³).
  With `--none` there is none. The gas is marked, so that at the end what came up cold and what condensed can be told apart.
- `--published` heats the lines as Luna, Karpen & DeVore (2012) do: 1.5·10⁻⁵ erg cm⁻³ s⁻¹ everywhere and 10⁻² at one foot (three
  quarters of that at the other, which foot at random), falling off over 10 Mm, switched on over 1000 s on a 1 MK corona in hydrostatic
  balance.
- Finite volumes on cells of 250 km: HLLC fluxes between limited linear states, the pressure rebuilt about the local hydrostatic
  balance so that a stratified atmosphere stays exactly at rest, SSP-RK2; conduction implicitly (a tridiagonal system a step) and
  radiation with heating implicitly in each cell, so that only the sound speed sets the step. TRAC (Johnston & Bradshaw 2019):
  below the hottest temperature the grid fails to resolve, κ stays constant and losses and heating are scaled by (T/T_c)^{5/2},
  which spreads the unresolved transition region over the cells without changing the energy it passes to the chromosphere.
  Without it a coarse grid starves the corona: a loop on 250 km cells holds half the density it should.
  The edges of a thread need it as much: without it there a thread loses too little of what the corona should take from it, a third at
  most on cells of 1000 km, three fifths on 500 and some four fifths on 250, or even gains.
- The lines run in parallel in worker threads (`thread.js`, `threads.js`, `prominence-worker.js`), each sampled every 10
  minutes: the cool gas (runs of plasma under 35 000 K off the chromospheres; its mass with its edges, over which TRAC spreads some
  3·10⁻⁶ g cm⁻² of a thread, 8·10⁻⁶ at most), the hot mass, T and n along the line. Each piece of it is followed from sample to sample
  (by where it was or was heading); one living two hours or more to the end is a thread, one that falls, passes through or merges a
  blob.

***How good*** (the same 120 lines through 12 filaments of the corona of stage 3 at year 16.5, the first of its four Suns, 476 Mm long
on average; under the law on cells of 1000 km without cool gas and of 500 km with it, heated as Luna et al. on cells of 250):
| | Under the law, nothing brought, one day | 3·10⁻⁵ g cm⁻² in the dip from the start, after 36 h | Streams up one foot, one day | Heated as Luna et al. (2012), one day | Observed or modeled elsewhere |
|---|---|---|---|---|---|
| Heat up the feet, erg cm⁻² s⁻¹ | 3.3·10⁵ through the surface in the median, 1.6·10⁵–4.4·10⁶; 7.5·10⁵ across the tube, which comes down at a slant and is narrower than the surface that it covers | the same | the same | 10⁷ and 7.5·10⁶ across the tube | the quiet Sun loses 3·10⁵, active regions 10⁷ (Withbroe & Noyes 1977) |
| The corona along the lines, 30–60 Mm up | 1.9 MK, 1.7·10⁸ cm⁻³ | 1.9 MK, 1.6·10⁸ cm⁻³ | 1.8 MK, 1.6·10⁸ cm⁻³ | 1.9 MK, 9·10⁸ cm⁻³ | 1.4–1.7 MK, (0.6–1.2)·10⁸ cm⁻³ in the cavities about prominences ([Reeves et al. 2012](https://doi.org/10.1088/0004-637X/746/2/146) and others) |
| Lines that condense by themselves | none (in one, which was followed on beyond the day, gas gathers from the 22nd hour on and counts as cool after some 30) | | that one, after 19 h | all 120, for the first time after 3.4 h (1.8–15) | all 125 tubes of Luna et al. (2012); on lines of 525 Mm after some 4–10 h, the later the weaker the heat ([Schmit et al. 2013](https://arxiv.org/abs/1311.2382)) |
| Lines holding a thread at the end, cool gas two hours old or older | none | 39, all of them among the 50 that dip by 1 Mm or more | 15, 14 of them among those 50 (one of these condensed by itself) | 76; 44 of those 50, 32 of the 70 that dip less or not at all | 47 of 125, in deep dips; on lines of 466–635 Mm only with a dip, and feet heated nearly alike ([Pelouze et al. 2022](https://arxiv.org/abs/2110.09975)) |
| The threads: length, density | | 10 Mm (4–25), 1.2·10¹⁰ cm⁻³ | 35 Mm (4–137), 1.7·10¹⁰ | 37 Mm (5–72), 1.7·10¹¹ | 26–57 Mm after 28 h (Luna et al. 2012); 5–40 Mm, 10¹⁰–10¹¹ (Lin et al. 2005; Labrosse et al. 2010) |
| Their mass along the line | | 2.9·10⁻⁵ g cm⁻² (1.1–6.5) | 17·10⁻⁵ (0.7–213) | 1.4·10⁻³ | (1–11)·10⁻⁵ in threads fitted to the Lyman lines of prominences, in 4–7 G ([Gunár et al. 2011](https://doi.org/10.1051/0004-6361/201117429) and others) |
| What they gain from the corona in a day | | 0.1·10⁻⁵ g cm⁻² (−1.1 to 2.5) | | all they have | under waves a thread loses 1.1·10⁻⁵ ([Yoshihisa et al. 2025](https://arxiv.org/abs/2411.18193)), under heat left within 130 Mm it gains 4.8 ([Xia et al. 2011](https://arxiv.org/abs/1106.0094)) |
| Their weight over the strongest pull of their own line, B²/2π on a unit of area | | 0.10 in the median; over 0.25 for 6, over 1 for 3, in 1.4–2.6 G | 0.6; over 0.25 for 11, over 1 for 5 | 5; over 1 for 60 of 76 | at 0.25 a line bends under them ([Zhou et al. 2018](https://arxiv.org/abs/1803.03385)); where it gives way is not known |
| Threads moving | | at their fastest 2.4 km/s in the median (0.4–5.8) | 40 km/s (8–118) | 47 km/s (5–163), swinging into the dips and coming to rest | 8–84 km/s (Luna et al. 2012); 5–20 km/s observed (Zirker et al. 1998) |
| Cool gas that falls or passes through | | 88 pieces, 78 within five hours and the last after some 30, at 25 km/s (up to 142) | 2167 pieces at 29 km/s (up to 174) | 427, living 0.7 h, at 20 km/s (up to 132) | 17–92 km/s (Luna et al. 2012); coronal rain at 10–70 km/s (Antolin et al. 2015) |
| Mass | | 4·10¹¹ g for the threads of the 39 lines, 200 km across; 6.5·10¹³–6.5·10¹⁵ g for the 12 filaments together if their dips were filled 0.1–10% at that density, a twelfth of that for one in the mean | 1.5·10¹² g; 9·10¹³–9·10¹⁵ g | 2.7·10¹³ g; 9·10¹⁴–9·10¹⁶ g | 10¹⁴–2·10¹⁵ g for a prominence (Labrosse et al. 2010) |

- Left to themselves the lines rest. `steady.js` finds a state that lasts for 119 of the 120, and along these the hydrodynamics stands
  still: over the last four hours of the day their hottest temperatures move by 0.02% at most. The one without such a state cools, and
  from the 22nd hour on gas gathers in its dip, 1.1·10⁻⁵ g cm⁻² a day, under 35 000 K after some 30 hours (with the streams, which
  disturb it, after 19).
- Cool gas that lies in a dip mostly stays there for the day and a half that it was followed. Of the 50 dips of 1 Mm or more 39 still
  have their thread after 36 hours. It is what the steady states of the two sides of a line say (`exchange`, worked out before the run):
  out of 7 dips the uneven pressure of the two sides pushes a thread of 3·10⁻⁵ g cm⁻² over the rim, and so it does within 1–10 hours
  (all seven are shallow, 1.5–3.5 Mm, and 5 of them would sag enough under it to keep it if the lines of the model could bend, by
  estimate); in 43 it can lie, and in 39 of these it lies, within 2 Mm of the place foretold on three of four. Two more waste, by 2·10⁻⁵
  g cm⁻² a day as foretold, and are gone after 29 hours. Two slip out after 7–9 hours from places 18 and 36 Mm off the bottom. On the
  lines that dip less or not at all the gas is gone after 1.7 hours in the median.
- In those 36 hours the corona has changed the mass of 19 of the 39 threads by more than a third, at the most to 1.1 and 6.5·10⁻⁵. It
  gives or takes up to 2.5·10⁻⁵ g cm⁻² a day, as the steady states say but for 0.1·10⁻⁵ more in the median (on cells of 250 km, tried on
  six of the lines, half of that; four of these six threads come out within 4% of the same mass after 36 hours, one that wastes 0.2·10⁻⁵
  lighter, and one gone after 31 hours for 29); 21 of the threads gain and 18 lose, and three quarters of what lies in them at the end
  has come up cold and never was hot. So for a day or two a thread weighs about what was brought to it. Over the weeks that a quiescent
  prominence lasts the corona's part would add up to several times that; what is brought and what drains does not follow from this
  stage.
- Streams fill the dips of some lines. They bring 2·10⁻³ g cm⁻² a day up the foot of each, in 18 of them, and most fall back: a stream
  climbs as far as its speed carries it, 6 Mm at the mean 57 km/s, and the lower rim of a dip stands 22 Mm high in the median (12–36 on
  the middle two thirds), for which it takes 110 km/s, as 4 of the 53 measured ones have. But with 18 streams a day 39 of the 50 lines
  get one or more that is fast enough for their own rim, and on average a third of the 50 dips have more than 10⁻⁵ g cm⁻² in them, 24 at
  the end of the day. Deep dips keep it better, though their rims are high: 15 of the 24 over 10 Mm deep are filled at the end, 9 of the
  26 lesser ones. Another draw of the streams on the same lines gives the same, a third on average and 25 at the end, 16 and 9 of them,
  but not on the same lines: 11 dips have been filled for the last two hours in both draws and 24 in one of the two. It leaves 18
  threads, of 10·10⁻⁵ g cm⁻² in the median. Of the 33 threads of both draws 15 are heavier than those measured on the Sun, for each line
  gets all the streams that were counted at the foot of a whole filament, and nothing drains.
- How a prominence on the Sun gets its gas is known for a few only. Streams and jets from below were counted at one intermediate
  filament and at one of an active region, one prominence over an active region was seen to condense out of the corona, and for quiet
  ones it is not settled ([docs/limits.md](docs/limits.md)).
- That the lines do not condense hangs on the length within which their heat is left, 126 Mm, of which we know no measurement on lines
  through filaments: with 90 Mm and more one of the 120 has no state of rest or none, with 80 eight, with 60 thirty-four, and with 20,
  as the law had it until 31 December 2026, nearly all. It hangs on smooth feet too: with funnels at them in which the field is ten
  times stronger over 5 Mm 100 of the 120 rest, with thirty times 84, with a hundred times over 3 Mm 30 (the Sun's network is ten to a
  thousand times stronger than these maps).
- Their corona is 0.2–0.5 MK hotter and 1.4–2.8 times as dense as the cavities that are seen about prominences.
- The cool plasma sits at the floor of the model, 2·10⁴ K: below it the radiation of real prominences is optically thick and their
  hydrogen partly neutral, which this model leaves out.
- How many threads a real prominence holds the 1D model cannot say, so its mass is given per thread (200 km across, as Luna et
  al. take them) and per filling factor of the dips of stage 3, whose coarse cells bound the volume from above.

***Checks*** (`npm run checks`, on tubes over 10 Mm of chromosphere, of constant cross-section but where the one law heats them, where
it goes as 1/B): a chromosphere under a 1 MK corona in hydrostatic balance held for an hour moves by |v| ≤ 1.4·10⁻⁸ cm/s; a loop of 100
Mm under 10⁻³ erg cm⁻³ s⁻¹ settles at 2.70 MK and 1.34·10⁹ cm⁻³ with TRAC on 250 and on 125 km alike (0.3%), at half the density without
it, and 15% from the scaling laws of Rosner, Tucker & Vaiana (1978), which use an older Λ(T); a line of 250 Mm with a dip of 5 Mm heated
at its feet condenses after 2.9 h and keeps its thread in the dip. (Beside the suite, on 21 December 2026, cells of 250 km gave the same
mass of the thread on that line as cells of 125 km within 1.4% after 10 h.) Cool gas put into the dip of a line of 300 Mm under the one
law gains or loses what the steady states of its two sides say, within 11% on cells of 500 km: 2.27·10⁻⁵ g cm⁻² a day for 2.54 between
feet of 25 G, −2.39 for −2.60 between feet of 3 G, and between feet of 100 and 5 G it comes to rest where they say, 4.3 Mm off the
bottom. A stream poured in at a foot brings its mass and its momentum to six digits.

***Limits:*** each line on its own, the field fixed: the threads neither bend the field nor push one another, and nothing erupts;
the field is that of one moment of stage 3; the heating steady, and how low the lines leave it not known; how much cool gas is brought,
and how, put in by hand; the cool plasma optically thin and at 2·10⁴ K; no gas leaves a thread across the field, and the masses of whole
filaments rest on an assumed filling of their dips.

***`config.json`, `prominence`:***
- `supply` — where the cool gas comes from: "lifted" (`lifted` — `column`, g cm⁻² along the line in its dip at the start), "thrown"
  (`thrown` — `from`, the file of measured streams) or null
- `from` — the magnetofriction run whose corona to use, or null for the newest; `lines`, `perFilament` — how many lines, at most
  from each filament; `shortest`, `longest` — their lengths (Mm)
- `cell` (km); `chromosphere` — `temperature` (K), `depth` (Mm); `hours`; `every` (minutes between samples); `points` (along each line
  in the pictures); `courant`; `cool` (K, under which plasma counts as cool gas); `workers` (threads); `seed` (the lines, the stronger
  feet and, with `--thrown`, the streams)
- the heating is that of all links (`heating`, stage 2). `--published` lays `published.prominence` over this block, the heating of Luna
  et al. (2012): `heating` — `background`, `foot` (erg cm⁻³ s⁻¹), `share` (of the heating at the other foot), `scale` (Mm); `pressure`
  (dyn cm⁻², of the starting corona in the middle of the line); `ramp` (s, over which the heating of the feet comes on)

***A run*** goes into `runs/<start>-prominence/`: `config.json`; `history.json` (each line: its filament, length, dip, top, the
field at its feet, and every `every` minutes the hottest temperature, the hot mass and its condensations); `pictures.bin` (T and n
along each line in time, float32 log10); `final.bin` (each line's points in space and T, n, v along it at the end); `report.html`;
`prominence.mp4` (the largest filament four times closer at the limb and on the disk through the run).

***How to use:***
```bash
npm run prominence
```
```bash
npm run prominence -- --thrown
```

The default, 60 lines for a day on cells of 250 km, takes by estimate two and a half hours on four threads of the laptop. The 120 lines
of the table took 19 minutes without cool gas (cells of 1000 km), 1.9 hours with it in their dips for 36 hours and 1.3 hours with the
streams for a day (cells of 500 km), beside other runs; heated as Luna et al. for a day (cells of 250 km) 2.2 hours on eight threads of
a rented machine beside runs of stage 3; 120 other lines, 434 Mm long on average, took 55 minutes on 32 rented vCPUs, $1.1
(docs/running.md). The page and the video of a run again from its files: `node src/prominence-report.js runs/<start>-prominence`.

## :zap: Stage 5: the MHD core and local flares

***Model:*** compressible MHD in boxes of one to three dimensions — the core the flares, the prominences and the eruptions of this
stage will run on — in units with p_B = B²/2:

```
∂ρ/∂t + ∇·(ρv) = 0
∂(ρv)/∂t + ∇·(ρvv + (p + B²/2) I − BB) = ρg
∂E/∂t + ∇·((E + p + B²/2) v − (v·B) B + η J × B + q) = ρ v·g + H − n_e n_H Λ(T)
∂B/∂t = ∇ × (v × B − ηJ),   J = ∇ × B,   q = −κ₀ T^{5/2} b̂ (b̂·∇T), saturated
```

- Finite volumes on a Cartesian grid, each axis in equal cells or in cells that widen smoothly away from where detail is needed:
  the primitive variables on the faces to the fifth order, from a quartic over five cells ("by quartics" below) under the limiter
  of Suresh & Huynh (1997) (but no slope of the velocity across a cell pressed harder than its neighbors that would then be unable
  to expand: a single cold cell between two flows swallowed them both, docs/architecture.md), HLLD fluxes (Miyoshi & Kusano 2005),
  of the first order around a cell that would lose most of its matter or its heat by them (Lemaster & Stone 2009), the face field
  kept divergence-free to round-off by constrained transport with the upwinded edge EMFs of Gardiner & Stone (2005), the side of
  each weighted as Athena++ does, SSP-RK3 in time. The same EMFs carry the energy of the field, and its jump across a face never
  runs against the difference between the cells there: else cells at the edge of a flux rope overheat while their neighbors lose
  nearly all their heat. Until 25 December 2026 the core worked by lines under the MC limiter and SSP-RK2 instead (`limiter: 'mc'`
  gives the lines still); so were made the results marked "by lines" below and the whole table of the prominence. A smooth field
  at rest or carried along now loses 90 to 190 times less of its energy to the grid on 32 cells, one with sharp edges two to three
  times less. The scheme as a whole stays of the second order.
- A potential field that does not change, that of the sunspots under a corona, can be split off (Tanaka 1994): the core then
  holds and moves only what is added to it, and the errors of its steep slopes push and heat nothing.
- The internal energy is what the total leaves after the magnetic and the kinetic, except where these hold many times more (the
  pressure under 1/8 of them): there it follows its own equation, ∂e/∂t = −∇·(e v) − p ∇·v, for the total energy gives the gas all
  that the grid smears off a strong field as it moves. In shocks and in current sheets as thin as the grid, where the loss is
  real, the total energy stays (docs/architecture.md).
- The gas reaches the core only through its equation of state (`eos.js`: p(ρ, e), e(ρ, p), c_s², T, e(ρ, T), in JS and in WGSL),
  so that partly ionized hydrogen with optically thick losses can come in later, once, for the threads of stage 4 and the MHD.
- Sources: gravity, uniform or falling off with the height, the pressure rebuilt about the hydrostatic balance; the optically thin
  losses of stage 4 and a heating (uniform, by height or a map over the cells, with a second map from a time on and a share of the
  losses kept per cell), implicitly in each cell; fully ionized hydrogen with or without helium; Spitzer conduction along the
  field with the transverse gradients limited (Sharma & Hammett 2007) and the flux saturated, by two RKL1 super steps a step
  (Meyer, Balsara & Aslam 2014; one RKL2 step until 26 December 2026, by which the finer runs of the prominence, the flares by the
  grid alone and the eruption by lines below were made: what that changes is told in docs/architecture.md), with TRAC along the
  lines of the field in 1D and 2D and cell by cell in 3D (Johnston et al. 2021); resistivity, uniform or per cell (a trigger, and
  one that a strong current switches on).
- Boundaries per axis, either end its own: periodic, outflow, a conducting wall, or the atmosphere continued in hydrostatic
  balance through a wall the plasma slips along, a photosphere it is tied to, or an open top; or, for cells wider than the transition
  region, that region taken by its integral (`foot`, since 31 December 2026): the corona is tied to it, and the heat that comes down
  sets how much gas goes up.
- Two cores: `mhd.js` in JS (double precision), the reference, and `mhd-gpu.js` in WGSL (single precision), written for each grid
  and run through WebGPU in headless Chrome: 190–220 ns a cell-step in 2D and 300–350 in 3D on the laptop's integrated GPU (a step
  has four stages), 30–100 times faster than the JS core.

***How good*** on the standard tests (`npm run checks` for the JS core, `npm run checks:gpu` for the GPU core against it; the open top
is in the second alone, in both cores):

| Test | JS core | GPU core |
|---|---|---|
| Brio–Wu shock tube, 400 cells | ρ of the plateaus 0.678, 0.691, 0.234, 0.118 (1600 cells: 0.676, 0.690, 0.235, 0.117) | ρ within 1.4·10⁻⁶ of JS |
| Circularly polarized Alfvén wave after a period | at 30° in 2D on 32 × 16 off by 5.6·10⁻⁵ (by lines 3.7·10⁻³), orders 3.7 and 2.3 on 16 × 8 to 64 × 32; along (1, 1, 1) in 3D order 2.0 | along (1, 1, 1) on 16³, 32³ and 64³ orders 2.0 and 2.1 |
| Flux ropes in balance on 32² cells, at rest for five of the times in which an Alfvén wave crosses the box / carried obliquely for two: energy lost | 0.012% / 0.019% (by lines 2.3% / 2.0%) | |
| The edge of a flux rope at rest, narrower than a cell, β 4·10⁻⁴: what the field loses there, found as heat and motion | 101% on 48² (207% by quartics without the two rules that keep its energy with it, docs/architecture.md) | |
| Cold clumps a thousand times denser than what they fly through, at up to twelve times its speed of sound | the runs go through; the mass kept to 10⁻¹⁵, the first order needed 79 times in 226 steps of 2304 cells; beside a ball a hundred times denser, carried with the gas along a diagonal, the gas keeps its density | needed as often as in JS; ρ within 1.3·10⁻⁶ of it after 7 steps |
| Ragged gas at one pressure, each cell between a thousandth and one, drifting slowly: the density of the thinnest cell | keeps all of it (between 14% and 0.08% without the bounds on the faces beside a minimum, docs/architecture.md) | |
| Gas that parts from its thinnest cells along a strong field, with next to none across, six cells: its energy after 24 steps | 0.993 of it (228 times as much until 31 December 2026, docs/architecture.md) | |
| Field loop of Gardiner & Stone (2005) after t = 2 | 83% of its magnetic energy on 64 × 32 (by lines 61%) | 128 × 64: the same energy as JS to 5 digits |
| Orszag–Tang vortex at t = 0.5 | mass, momentum, energy kept to 10⁻¹³; point symmetry to 3·10⁻¹⁴ | 128²: ρ within 10⁻⁵ on average, 9·10⁻⁴ in the worst cell; 1–2 s against 80–120 s in JS, with other runs on the machine |
| An atmosphere of 8 scale heights (β 0.003 at its top) after 5 sound times | at rest to 10⁻¹⁴ | to 3·10⁻⁶ |
| Optically thin cooling from 3 MK, 600 s | the exact law to 10⁻⁶ | 2.89924 MK against 2.89906 |
| Conduction along a field at 45° / across it | decays within 3.2% (32²) and 1.0% (64²) / keeps 0.990 and 0.997 of itself | 3.2% / 0.990 |
| Conduction far faster than the step: what one step leaves of a sine of T that should fall by e^−7, e^−20, e^−100, e^−700 | 16%, 5%, 2%, 0.4% (45–63% until 26 December 2026) | |
| Conduction where T changes much within the step, against many short ones: a spot of 20 MK a cell wide in plasma of 2 MK after one step / a front of 30 MK running into plasma of 3 MK as dense, after three / plasma of 2 MK pressed together at 600 km/s, after 60 | 3.0 MK for 3.3 (16 until 26 December 2026) / 41 cells on for 42 / 6.9 MK for 6.9 (ran away) | 2.98 MK after two steps (JS 2.97) / as far as in JS / p within 1% of JS after 49 steps |
| A hot blob whose saturated flux stretches it along a field at 10° / 20° to the grid | at 9.7° / 19.6° (16.2° / 25.9° until 26 December 2026) | |
| A static corona at β = 0.02 beside a 30 MK band (128 stages of conduction a step), ~1470 steps | | the temperature kept to 2·10⁻¹⁶ |
| Saturated conduction from 20 MK into a cold layer: steps aware of saturation against steps four times shorter | within 4·10⁻³ dex | |
| The flare's atmosphere as a column with TRAC, 100 s (512 cells) / 20 s (256) | moves by 1.9% at most in the corona of Ruan et al., by 8.1% in that of the law | T within 9·10⁻⁶ dex of JS |
| The same atmosphere under gravity alone, 256 equal rows and above them 72 that widen up to 200 Mm, 100 s | at rest to 2·10⁻¹³ km/s | |
| An open top at 10 MK that lets heat out above 5 MK, 10 s | 5.01 MK (7.30 without) | 5.02 MK, within 5·10⁻⁴ dex |
| A flux rope in balance carried out through an open top at its Alfvén speed, the field copied there or leaving it straight | after twice the time it needs nothing of its field is left behind (0.00% of the energy) | |
| A wall that the field is tied to: an arcade sheared by 45°, without forces, at rest for four Alfvén times, 24 and 48 cells across / one held by the pressure of its plasma, on 16² and 32² / an Alfvén wave between two such walls after 50 periods, 16 cells | its field off by 0.27% and 0.06% (1.9% and 0.26% until 27 December 2026) / moves at 0.009 and 0.003 of the Alfvén speed (0.07 and 0.04) / keeps 83% of its energy, the box its mass to 10⁻¹⁵ | |
| Resistive decay of a force-free field over an e-folding time | within 0.07% (16 and 64 cells); energy kept to 10⁻¹⁵ | within 0.12% (32); energy to 2·10⁻⁸ |
| A resistivity that sets in where the current passes a threshold: a sheet three times too thin for it, in a plasma at rest | widens until its current is 1.000 of the threshold, without a swing about it | |
| Reconnection at a fixed spot of resistivity: the inflow beside the sheet, over the Alfvén speed there | | 0.036–0.038, by the formula of Baty, Forbes & Priest (2014) 0.040–0.041, which their own runs miss by 5–8% |
| GEM in a closed box (below), to t = 10 on 64 × 32 / to t = 5 on 128 × 64 | mass and energy kept to 3·10⁻¹⁵, no field through the walls, its mirror symmetries to 2·10⁻¹¹ | Ψ and J_z at the X line as JS to 5 digits |
| 10:1 hydrogen and helium keeping half its losses, cooling from 3 MK, 600 s; heated by a map of them at 2 MK, a map as much again added at 300 s | the exact law to 10⁻⁶; 2 MK held to 3·10⁻⁵, then the ODE to 3·10⁻⁵ at 600 s | |
| The flare (below) in a small box, reconnected by the trigger and the resistivity of thin sheets on columns that widen, 3 s | | the reconnected flux within 4·10⁻⁴ of JS, all of it by the resistivity (100.7%) |
| The prominence's arcade (below) in a box of 96 × 128 from 10 s before the heating at the feet to 10 s after | | T within 1.2·10⁻⁵ dex and v within 0.001 km/s of JS |
| The channel (below) on 96 × 48 cells, a stream of 120 km/s thrown up one foot for 30 s, for which the state goes from the GPU to the JS core and back every 5 s; a minute after its start | | ρ and p within 5·10⁻⁷ of JS on average, 2·10⁻⁴ at worst; the box heavier by what was poured in, to four digits |
| Flows meeting in one cell of cold gas that radiates their heat away, along 20 G: two streams of 10⁴ K at 100 km/s (cells of 39 km, 175 s) / a corona of 1 MK coming at 10 km/s at a sheet of one cell in balance with it (156 km, 20 min) | 13 cells of 6.9·10¹¹ cm⁻³ on average where two isothermal shocks give 12 of 7.6·10¹¹ / 3 cells, 1.28 of the density in balance | 13 cells as in JS / 3 cells, 1.28 of it |
| Plasma of 1 MK and 10⁹ cm⁻³ in a strong field: a force-free field that turns once in 25 Mm carried 100 Mm over cells of 0.78 Mm / shocks across 36 G at 200, 1000 and 3000 km/s, across 100 G at 1000, along 100 G at 50 and 300 / 4% of the energy of 100 G lost to resistivity | 1.0000 MK at 36 and at 100 G (from the total energy alone 1.03 and 1.23, by lines 7.4 and 50) / behind them 1.09, 5.27, 95.8, 2.62, 1.22 and 3.25 MK, by the jump conditions 1.09, 5.32, 96.1, 2.57, 1.22 and 3.25 / 38.6 MK, exactly 38.7 | 1.0000 MK at 100 G; flux ropes of 100 G flying obliquely for 100 s 0.999–1.001 MK; the flow and the heat get 102% of what the field of a sheet loses that only the grid reconnects, 107% with a field along it twice as strong |
| Unequal cells: the Alfvén wave at 30° over cells that differ threefold, 16 × 8 to 64 × 32 / the atmosphere of 8 scale heights on cells growing 15-fold | orders 2.9, 2.7 / at rest to 10⁻¹⁵ | |
| A potential field split off: plasma at rest in an arcade that falls by e over 4.4 cells, β 10⁻⁴ at its foot / a pulse in a smooth arcade on 16² and 32² against 64² | at rest to 10⁻¹⁴ (heated 2500 times with the whole field in the state) / off by 7·10⁻⁴ and 1.1·10⁻⁴ | |
| A cell over the photosphere, 0.8 of a scale height tall, gone too cold to bear its own weight | the ghosts under it 7, 49 and 343 times as dense, not negative; it settles | ρ within 3·10⁻⁷ of JS a sound time on |
| Half a loop of 50 Mm heated to 7 MK for a minute, its density after 5 minutes: TRAC along the line on 200 km cells / cell by cell on 200 and 400 km / the corona alone on a `foot`, cells of 1 and 4 Mm | 0.95·10⁹ cm⁻³ / 0.96 and 1.00 / 0.96 and 0.98 | |
| On a `foot`, cells of 8–15 Mm: loops of 300 Mm, heated with 5·10⁴ erg/s a maxwell within 139 Mm (by the law as it was until 31 December 2026 they had no steady state), after 16 h over that state, begun with three times its density, with a third, and with a third of that of a loop heated as in 100 G | density 1.019, 1.019, 1.013; temperature 1.001, 1.001, 1.002 | |
| A loop of 100 Mm on a `foot` without heat for two hours: its density after 1, 1.5 and 2 hours, and two hours after the heat is back | 0.38, 0.18, 0.06 and 0.99; by the hydrodynamics of stage 4 on cells of 500 km 0.37, 0.15, 0.06 and 0.98 | |
| A loop of 350 Mm with a dip on a `foot`, heated near its feet, which has no steady state: its first gas under 35 kK | after 3.2 h, as by the hydrodynamics of stage 4 | |
| 1 erg cm⁻³ s⁻¹ for five seconds over a `foot`, 52 Mm on five cells: the energy a minute later over what was given, by the total energy alone / so with a saturated flux | 0.992 / 0.989 | 2 erg cm⁻³ s⁻¹ over 47 Mm on eight cells, to 29 MK: every quantity within 3·10⁻⁶ of JS |
| An arcade of 10 G on a `foot`, heated in the same way, cells of 10 × 8.3 Mm, begun with a third of its density: its lines with tops over 12 Mm after 12 h over their steady states | | density 0.96–1.12, temperature 0.99–1.03; a 3D box within 7·10⁻⁵ of JS |
| A 3D box of unequal cells over an arcade split off, with gravity, resistivity, losses and heating, 7 steps / one step more with conduction and TRAC cell by cell | | every quantity within 5·10⁻⁶ of JS / 9·10⁻⁶ |
| Floors at work: an arcade in which the largest Alfvén speed raises the density of a tenth of the cells again and again | | ρ within 5·10⁻⁶ of JS |
| A box with tied, outflow, hydrostatic and open ends and all of the physics, and a GEM sheet between its walls, run twice: a step at a time and in groups | | the same to the last bit |

∇·B stays at round-off throughout (10⁻¹⁵ in JS, 10⁻⁶ on the GPU).

***The GEM reconnection challenge*** (Birn et al. 2001; `npm run gem`): a Harris sheet of half-width 0.5 d_i in a box of
25.6 × 12.8 d_i, periodic along the sheet and closed by conducting walls across it, perturbed into one magnetic island; uniform
resistivity η = 0.005 and no Hall term. The point of the challenge: every code with the Hall term reconnects fast and alike,
while resistive MHD reconnects only as fast as its resistivity lets it. The reconnected flux Ψ (B₀ d_i, half the integral of
|B_y| along the midplane; 0.2 at the start):

| | 256 × 128 | 512 × 256 | 1024 × 512 | Birn et al. (2001) | Nazarov et al. (2026) | Landinez & Lora-Clavijo (2024) |
|---|---|---|---|---|---|---|
| Ψ at t = 10 Ω_i⁻¹ | 0.218 | 0.218 | 0.218 | 0.22 | 0.218 | 0.218 |
| t = 20 | 0.310 | 0.311 | 0.311 | 0.31 | 0.344 | 0.332 |
| t = 30 | 0.425 | 0.426 | 0.426 | 0.43 | 0.541 | 0.487 (t = 29.5) |
| t = 40 | 0.510 | 0.511 | 0.511 | 0.50 (t = 39) | 0.790 | |
| E at the X line given by ηJ there | 99–100% | 99–100% | 99–100% | | | |

- The result has converged: the three grids agree within 0.3%, the finer two within 0.03%, and the electric field at the X line is
  ηJ_z to 99–100%, so the scheme adds next to nothing to the reconnection. Mass and energy are kept to 4·10⁻⁷ and 4·10⁻⁶ in single
  precision over 6050 steps, and no field crosses the walls.
- The MHD run of the challenge itself goes as ours, as closely as its figure can be read (±0.03). Two later codes (read off their
  figures as well) reconnect faster at the same nominal η. On 512 × 256 our run at η = 0.01 follows Landinez & Lora-Clavijo through
  t = 30 and Nazarov et al. to t ≈ 20: their schemes most likely add about as much resistivity again (HLLE on cells of 0.4 d_i with
  inflow boundaries; finite elements with artificial resistivity).
- Across η = 0.0025, 0.005, 0.01, 0.02 the peak rate of reconnection grows as η^0.43 at first, near the η^½ of a Sweet–Parker
  sheet, then more slowly as the resistivity diffuses the whole sheet. With η = 0 only the scheme reconnects, and only after the X
  line has collapsed to the size of the cells: nothing until t ≈ 27; then the sheet tears into many small islands, whose fluxes
  add up to 0.45 by t = 33.
- With a resistivity that sets in only where the sheet has thinned to δ (that of the flare below) the same sheet reconnects seven
  times as fast as with the uniform one: at 0.090 B₀v_A at most with δ = 0.4 d_i, on 256 × 128 and 512 × 256 alike. That is by the
  density in the sheet; by that beside it, it is 0.040, as fast as the sheet of the flare without its atmosphere. With δ = 0.2 d_i
  it has come to 0.071 by t = 40 and still grows. The codes that know the ions' motion reach 0.24, 2.7 times as much.
- 99% of the magnetic energy released becomes heat (the resistivity dissipates the whole sheet, not only the X line); the jets
  carry 4% of it at most.

***Limits of the core:*** no Hall term; grids, boxes or spherical shells (stage 6), that can be stretched but do not refine where the
flow asks for it; the ideal gas only; a field that turns within fewer than about 16 cells is taken for a current sheet, and what the
grid smears off it becomes heat.

***`config.json`, `gem`:*** `cells` — the grids at the resistivity `resistivity`; `scan` — `cells`, `resistivity` (a list): one
grid at other resistivities; `thin` — a list of runs with the resistivity of thin sheets, as in the flare below, each `cells`,
`thickness` (d_i) and `strength`; `until`, `every` (Ω_i⁻¹: the end and the time between measures); `frames` — the times of the
pictures of the current on the finest grid.

***A run*** goes into `runs/<start>-gem/`: `config.json`; `history.json` (every run's grid, resistivity, steps and seconds, and
at each measure the reconnected flux, that between the leading X line and the O line (`between`; the same while there is one of
each), A_z and J_z at the X and O lines, the mass, the energies, the field on the walls); `frames.bin` (J_z and A_z of the finest
grid at the frames, float32); `report.html`.

***How to use:***
```bash
npm run checks
npm run checks:gpu
npm run gem
```

`npm run gem` takes 19 minutes on the laptop's integrated GPU with nothing else on it (the 1024 × 512 grid 9 of them); the page of
a run again from its files: `node src/gem-report.js runs/<start>-gem`. Needs Chrome with WebGPU on Vulkan (docs/running.md).

***The standard flare in 2.5D*** (`npm run flare`), set up as Ruan, Xia & Keppens (2020) set theirs, after Yokoyama & Shibata
(2001): a vertical force-free current sheet, B_y = B₀ tanh(x/w) and B_z = B₀/cosh(x/w) with B₀ = 35 G and w = 1.5 Mm, in a box 100
Mm wide, tied to the photosphere at the bottom. Its box and its resistivity differ from theirs: the sides are open, where theirs
let nothing through; the open top is at 300 Mm instead of 100, the cells above 100 Mm widening upward; and the resistivity is
another, as told below. (What else differs, the electron beams left out first of all, is under the limits of the flare.) Below
y_tr = 2.543 Mm an isothermal chromosphere at 10⁴ K; above it a corona that a constant conductive flux F_c = 1.2·10⁶ erg cm⁻² s⁻¹
down to the transition region shapes, T = (3.5 F_c (y − y_tr)/κ₀ + T_tr^{7/2})^{2/7}, 3.3·10⁹ cm⁻³ at 10 Mm (β ≈ 0.02), in the
discrete hydrostatic balance of the core. Gravity; Spitzer conduction along the field (κ₀ = 8·10⁻⁷, unsaturated as theirs;
saturated as a variant) with TRAC along every field line, so that the transition region spreads over several cells; optically thin
losses; a heating that holds the corona row by row, none in the transition region and the chromosphere, which the conductive flux
from above and the losses' floor hold; the atmosphere relaxed for 60 s as a column of the same cells before the flare; and at the
open top, where hotter than 5 MK, the temperature falling off over 20 Mm into the boundary, as Ruan et al. let the jet's heat out.
(This is their corona, and the numbers below are of flares in it: `npm run flare -- --published`. By default the flare now stands in the
corona that the one law of heating gives, told after the rest.) Reconnection starts from a blob of resistivity at 50 Mm (6.4·10¹⁴ cm²
s⁻¹ within 2.4 Mm, for 31 s) and goes on by itself, by a resistivity that sets in where the sheet has thinned to δ = 0.8 Mm on either
side of its middle, about four cells: where the current |J| passes B₀/δ it grows as s v_A δ (|J| δ/B₀ − 1), s = 0.3, to at most 4.9·10¹⁵
cm² s⁻¹ (v_A = 2030 km/s beside the sheet at 50 Mm). On the Sun a sheet thins to some meters before the collisionless motions of
electrons and ions reconnect it; this stands in for them on the scale of the cells, after Yokoyama & Shibata
([docs/architecture.md](docs/architecture.md), "The flare"). The run measures, as it goes, the reconnected flux through the principal X
point and how much of it the resistivity gives, the plasmoids (the O points of the flux function along the sheet), the inflow beside the
sheet and, below 100 Mm, the outflows, the evaporation (upflows faster than 50 km/s in plasma over 2 MK between 3 and 15 Mm, more than 1
Mm from the sheet: the fastest and the mass-weighted mean), the density of the loops over 5 MK, the emission measure over temperature
(DEM) and the two GOES channels, as GOES 15 reads plasma of photospheric abundances, the box taken 100 Mm deep along the sheet.

![The standard flare at 150 s: the temperature (left) and the density (right) around the current sheet, with the field lines](docs/images/flare.png)

*The standard flare at 150 s on columns of 98 km at the sheet, which is held at δ = 0.4 Mm, within 30 Mm of it and up to 80 Mm:
the temperature (left, from 0.6 MK in black to 50 MK in white) and the density (right, from 3·10⁸ cm⁻³ in dark blue to 3·10¹¹ in
yellow), the field lines in white. The X point stands at 95 Mm, above the picture: the hot column is the jet that comes down from
it. A plasmoid has come down on the reconnected loops, which fill with plasma evaporated from the chromosphere.*

| Cells below 100 Mm; the sheet held at | 512² (195 km); δ = 0.8 Mm, the default cells | columns of 98 km at the sheet; 0.8 Mm | columns of 98 km at the sheet; 0.4 Mm | 2048² (49 km); by the grid alone | Ruan et al. (2020), 48 km | Scaling laws, other models, observations |
|---|---|---|---|---|---|---|
| Reconnected flux by 60, 125, 150 s, 10¹⁰ Mx cm⁻¹ | 1.91, 4.44, 5.30 | 1.89, 4.73, – | 1.66, 4.30, 5.26 | 1.39, 3.88, 4.82 | | |
| Mean rate of reconnection over 60–125 s | 0.055 B₀v_A | 0.062 | 0.057 | 0.054 | | by such a resistivity 0.06 (Yokoyama & Shibata 2001) |
| Inflow beside the X point, median from 35 s on | 149 km/s, 0.07 of the Alfvén speed there | 178 km/s, 0.10 | 160 km/s, 0.09 | | | by such a resistivity 0.035–0.06 (Færder et al. 2024); observed 0.001–0.07 (Isobe et al. 2005; Narukage & Shibata 2006), 0.20 falling to 0.055 in one flare ([Takasao et al. 2012](https://arxiv.org/abs/1112.1398)) |
| Hottest plasma below the X point | 31 MK | 30 MK | 45 MK | 39 MK | 30 MK below the termination shock | Yokoyama & Shibata: T_max ≈ 37 MK for B₀ = 35 G, n₀ = 1.4·10⁹ cm⁻³ and L = 69 Mm, the median height of the X point in the run of the first column |
| Temperature of the GOES ratio, at most and at 150 s | 18.0, 14.0 MK | 17.7 MK, 15.1 at 125 s | 17.5, 16.2 MK | 17.8, 14.9 MK | loops ~20 MK, SXR spectrum 17 MK | T_max/3 ≈ 12 MK (Shibata & Yokoyama 2002) |
| Reconnection outflows, up / down | 2370 / 1920 km/s | 2430 / 1840 km/s | 2370 / 2210 km/s | 2570 / 2390 km/s | up to 1600 km/s | |
| Evaporation, fastest / mass-weighted | 900 / 283 km/s | 950 / 290 km/s | 930 / 292 km/s | 855 / 295 km/s | ~500 km/s at ~10¹⁰ cm⁻³ | blueshifts of 100–400 km/s in Fe XXIII–XXIV (Milligan & Dennis 2009) |
| Loops over 5 MK, at most | 2.0·10¹⁰ cm⁻³ | 1.7·10¹⁰ cm⁻³ | 1.7·10¹⁰ cm⁻³ | 2.1·10¹⁰ cm⁻³ | ~10¹⁰ cm⁻³ | 10¹⁰–10¹¹ cm⁻³ in flare loops |
| GOES 1–8 Å at 50, 100, 150 s | B5.5, C5.5, M1.5 | B5.6, C5.3, C9.9 at 125 s | B4.1, C5.1, M1.3 | B2.8, C3.4, M1.3 | | |
| The same by the continuum alone | B3.0, C2.7, C7.2 | B3.0, C2.7, C5.0 at 125 s | B2.1, C2.5, C6.9 | B1.3, C1.7, C6.3 | | Druett et al. (2024), the same way: B1.5–M2.3 for B₀ = 20–65 G |
| Plasmoids along the sheet | up to 6 | up to 5 | up to 8 | up to 24 | | Druett et al. (2024): in the stronger flares |

- It is the resistivity that reconnects: all of the flux that passes the X point is its (100% within 0.3%), with δ at 0.8 and at
  0.4 Mm, on columns of 195 and of 98 km. And the rate hangs little on either: over 60–125 s it is 0.055, 0.062 and 0.057 B₀v_A,
  and by 125 s the three runs have reconnected 4.30–4.73·10¹⁰ Mx cm⁻¹, within 10% of each other; the thinnest sheet starts 13%
  behind the default and has caught up with it by 150 s. That is what such a resistivity is for, since on the Sun δ is some
  meters. The bare sheet, without its atmosphere, reconnects at 0.04 whatever δ from 0.2 to 0.8 Mm, and not much faster by a
  stronger resistivity ([docs/architecture.md](docs/architecture.md), "The flare", tells why).
- Nor does the rate hang on conduction, but for the first half minute: without it the flux goes on at 0.040 B₀v_A over 35–60 s
  instead of 0.062, and at 0.053 instead of 0.056 from 60 to 100 s. Yokoyama & Shibata found next to no difference, by a
  resistivity fixed in place (1997) and by one that the drift speed switches on (1998); Shiota et al. (2005), by one of the second
  kind, a peak a fifth higher. What the grid alone gives does hang on it: 0.032 without conduction from 60 to 100 s, 0.055 with
  it.
- A sheet ruled by a resistivity repeats itself: with triggers a percent wider and narrower the flux by 125 s differs by less than
  1%, where four such runs that the grid reconnected, each with plasmoids of its own, differed by up to 7%. What δ does change is
  the hottest plasma below the X point: with 0.8 Mm it has 31 MK on columns of 195 km and 30 on those of 98, but with 0.4 Mm up to
  45, from 85 s on, once the X point has jumped 20 Mm up, over two of the seven or eight plasmoids that ride the sheet; above the
  X point the sheet is as hot in all three, 43–44 MK at 120 s.
- Until 26 December 2026 the grid did the reconnecting: the anomalous resistivity of Ruan et al. gave 3% of the electric field at
  the X point at 40 s and 0.3% at 60 s on 2048², and less on coarser cells. The sheet thinned to a few cells and tore into up to
  24 plasmoids, and the flux went on at 0.053–0.058 B₀v_A over 60–125 s on 512², 1024² and 2048² alike — but from no physics below
  the size of the cells, for in the bare sheet the grid alone gives 0.02. By the resistivity the flare gets going sooner
  (1.91·10¹⁰ Mx cm⁻¹ by 60 s with δ = 0.8 Mm and 1.66 with 0.4, against 1.39–1.51) and has 3–10% more flux by 150 s.
- The top of the box matters more than the cells, as those runs showed. It used to stand at 100 Mm, as theirs does. The jet from the
  X point comes to that height at 60 s, and from 75 s on the flux reconnected 20–30% faster than under a top at 200 or 300 Mm: an
  open top lets the jet out, but not as the corona above it would. The jet reaches 300 Mm just before 120 s, and the news of that
  top does not come back within the 150 s.
- The sides come in late, again by those runs. By 100–120 s a third of what has reconnected at the height of the X point has come in
  through the open sides, and over the last 50 s the flux goes on at 0.055 B₀v_A with them, at 0.050 between walls, as Ruan et al.
  have them, and at 0.062 in a box twice as wide: the field beside the sheet thins out as the flux of the box is used up. Theirs
  slows down more, by a half between 70 and 110 s (read off their Fig. 4, where it is the flux that the footpoints sweep); why is an
  open question. Where one measures matters, too: at a fixed place, 8 Mm beside the sheet at 70 or 90 Mm, the inflow of flux halves
  by 100–120 s in all of these runs, while the flux through the X point goes on.
- Against Ruan et al., with no electron beams: the temperature of the soft X-rays (14–18 against 17 MK) agrees, the density of the loops
  within a factor of two, and with δ = 0.8 Mm the hottest plasma below the X point as well (30–31 MK; they give 30 below the termination
  shock). Yokoyama & Shibata's law, with the median height of the X point as L, gives 37 MK, between our two. Our outflows run at about
  the Alfvén speed of the inflow (2030 km/s), faster than theirs; our fastest evaporation is faster, its mass-weighted mean slower.
- 35 G makes a flare on the border between C and M for 100 Mm of depth (M1.5 at 150 s, still rising as the reconnection runs on). By the
  continuum alone, as Druett et al. count, it is a C7, between their B1.5 at 20 G and M2.3 at 65 G; GOES sees 2.5 times as much of
  plasma at 10 MK and 1.65 times at 20.
- With TRAC more of the chromosphere comes up into the loops, as unresolved transition regions are known to hold it back (Bradshaw
  & Cargill 2013): by lines on 2048², under a top at 100 Mm, the loops got 1.9·10¹⁰ cm⁻³ instead of 1.3·10¹⁰ and the flare 1.9 times the
  soft X-rays (their continuum) at 150 s. The run without TRAC also had a heating in every row, the transition region's too, scaled by
  (n/n₀)², from an unrelaxed start, so part of the difference may be the heating's.
- Saturated conduction (a variant, `conduction.saturation`), tried by lines on 512² under a top at 100 Mm, keeps the reconnected
  plasma much hotter, up to 60 MK below the X point and 21 MK in the GOES ratio by 100 s, lifts the X point (90 Mm at 100 s against
  66–71) and takes three times the steps: between 20 and 60 MK the electrons' mean free path exceeds the sheet, so the truth lies
  between the two.
- What the finer grids brought to light is mended in both cores and checked. The super steps of conduction carried the total
  energy, and in single precision their rounding, of magnetic energy fifty times the thermal at β = 0.02, cooled arcs of the
  corona to 10⁴ K behind every wave from the plasmoids. A heating that balanced every row, the transition region's and the
  chromosphere's too, stayed behind in them, a thousand times the coronal rate, as soon as the transition region moved, and boiled
  the low corona off within ~100 s even with no flare; now the heating holds the corona only and TRAC spreads the transition
  region. And by quartics a single thin cell at the foot of the sheet drained through its faces until it was empty and the run on
  1024² broke down at 138 s; a face now holds at most 2.86 times what its cell does
  ([docs/architecture.md](docs/architecture.md)).

***The flare in the corona of the one law of heating*** (`npm run flare -- --until 100`, on the default 512²). A line of 35 G that
leaves through the top of the box and comes down as far beyond it, 600 Mm long, gets 1.9·10⁶ erg cm⁻² s⁻¹ at each foot and stands in its
steady state, with 1.35·10⁹ cm⁻³ and 1.46 MK at 10 Mm, 5.6·10⁸ and 2.53 MK at 50. That is as hot as the corona of Ruan et al., within 3%
from 9 to 100 Mm (lower down it is cooler, by 8% at 5 Mm), at 0.4 times its density. (Over an active region at the limb Fe XIII shows
1.3·10⁹ and 7·10⁸ cm⁻³ at 10 and 50 Mm, [Gupta 2017](https://arxiv.org/abs/1612.09551).) What a flare makes of it:

| 512², δ = 0.8 Mm, to 100 s | In the corona of the law | In that of Ruan et al. |
|---|---|---|
| Density and Alfvén speed beside the sheet at 50 Mm | 5.6·10⁸ cm⁻³, 3230 km/s | 1.4·10⁹ cm⁻³, 2030 km/s |
| Reconnected flux by 60, 100 s, 10¹⁰ Mx cm⁻¹ | 3.93, 6.48 | 1.91, 3.49 |
| Mean rate of reconnection over 60–100 s | 0.057 B₀v_A | 0.056 B₀v_A |
| Inflow beside the X point, median over 35–100 s | 289 km/s, 0.10 of the Alfvén speed there | 162 km/s, 0.08 |
| Hottest plasma below the X point | 43 MK; at 100 s 57, between two X points | 31 MK |
| Temperature of the GOES ratio, at most | 19.1 MK | 18.0 MK |
| Reconnection outflows, up / down, at most | 3760 / 2640 km/s | 2370 / 1920 km/s |
| Evaporation, fastest / mass-weighted, at most | 1140 / 460 km/s | 900 / 280 km/s |
| Loops over 5 MK, at most | 1.5·10¹⁰ cm⁻³ | 1.8·10¹⁰ cm⁻³ |
| GOES 1–8 Å at 50, 60, 100 s | C4.5, C6.9, M1.1 | B5.5, C1.6, C5.5 |

- The thinner corona changes the pace, for v_A is 1.6 times higher, and from 60 s on not the rate: in units of B₀v_A the sheet then
  reconnects as in the other. In the first minute it is faster in these units too, 0.069 against 0.062 over 35–60 s and 0.10 against
  0.07 at most. All of it is still the resistivity's (100% within 0.3%).
- So the flare runs ahead of the other: by 13 s in the flux when that is at 40 s and by 47 when it is at 100, by 9 and by 47 s in the
  soft X-rays. Its outflows and its evaporation are 1.3–1.6 times as fast, its inflow 1.8 times. Its soft X-rays are eight to ten times
  as strong at 40–50 s and about twice from 70 s on. The loops fill to about the same density, for the pressure of the field sets that.
- The hottest plasma below the X point stays at 40–43 MK from 50 to 95 s, where the scaling law of [Shibata & Yokoyama
  (2002)](https://arxiv.org/abs/astro-ph/0206016) has 41 for this density and height of the X point. At 100 s the upper of two X points,
  at 101 Mm, reconnects more than the one at 79, and between them the plasma is at 57 MK. The flare in the other corona has 31 MK where
  that law gives 35, which is no difference, for the law speaks of the hottest plasma of all. Below 95 Mm, as far up as it is measured,
  that has 38 MK in that run, and in this one 46–50 from 60 to 95 s and 57 at 100, 1.1–1.4 times what the law gives. Both flares let the
  electrons carry more heat than they can in so thin and hot a plasma (saturated conduction, above).

***Limits of the flare*** (all of them, with what each would take: [docs/limits.md](docs/limits.md)): the resistivity stands in
for what electrons and ions do on some meters, and the hottest plasma below the X point still hangs on the thickness at which it
holds the sheet; no electron beams (Ruan et al. found conduction alone evaporates the chromosphere too); conduction beyond what the
electrons can carry, as theirs; GOES by the response to a plasma of photospheric abundances in ionization equilibrium (coronal ones
would give 1.8–2.6 times as much); uniform gravity, an isothermal chromosphere of fully ionized hydrogen, the losses of Klimchuk,
Patsourakos & Cargill (2008); 150 s only (100 in the corona of the law), the gradual phase out of reach of the cost of conduction (and a
longer run needs a higher top still); 2.5D, so the plasmoids are islands, not flux ropes.

***`config.json`, `flare`:*** `cells` — across the box and up to `height`; `width`, `height` (Mm); `columns` — if given, instead
of equal ones, `cell` (Mm) wide `within` (Mm) of the sheet and wider by `growth` of the way from there; `reach` (Mm) — the top of
the box, above `height` in rows that widen by `growth` of the way up (without `reach` the box ends at `height`); `sides` — open
("outflow", the default) or walls ("wall"); `field` B₀ (G), `sheet` w (Mm); `chromosphere` — `temperature` (K), `top`, `smoothing`
(Mm); `conduction` — `coefficient` κ₀, `saturation`, `stages` (the most stages of conduction a step), `trac`; `gravity` (cm s⁻²);
`relax` (s): how long the column relaxes before the flare; `top` — `above` (K), `scale` (Mm): the hot open top, `straight`: the field
leaves it at right angles; `courant`, if given — the share of a cell that the fastest signal may cross in a step (0.7); `trigger` —
`eta` (code units), `height`, `radius` (Mm), `until` (s); `anomalous` — `thickness` δ (Mm; four cells of the sheet's columns or more),
`strength` s; or, as Ruan et al. have it, α (v_d/v_c − 1) where the drift speed v_d = |J|/ρ passes v_c, once the trigger is over:
`coefficient` α, `threshold` v_c, `max` (code units), `scale` (Mm, the Gaussian in height); or null; `uniform` (cm² s⁻¹), if given — a
resistivity everywhere; `follow` (s) — how often the X point is looked up between the outputs; `depth` along the sheet for GOES (Mm);
`until`, `every` (s); `save` — the state every so many outputs. The corona and its heating are those of the law for all links
(`heating`, stage 2); `--published` lays `published.flare` over this block, the corona of Ruan et al.: `corona` — `flux` F_c (erg cm⁻²
s⁻¹), `base` T_tr (K), `density` (cm⁻³) `at` a height (Mm); `heating` — `from` (K): the starting temperature from which up the rows are
heated.

***A run*** goes into `runs/<start>-flare/`: `config.json`; `history.json` (at each output the measures above, the energies, what
the resistivity has reconnected, its largest value and its area, and the work done so far); `frames.bin` (log T, log n and A_z at
most 512 × 512, float32); `state.bin` with `state.json` (the last snapshot, the one before as `state-previous.bin`);
`report.html`; `flare.mp4`. A run that breaks down writes where in `failure.json`, with the cells that held its step down, and the
state in `failure.bin`.

***How to use:***
```bash
npm run flare
```
```bash
npm run flare -- --published
```
```bash
npm run flare -- --resume runs/<start>-flare --until 200
```
```bash
node src/flare-report.js runs/<start>-flare
```

The default 512² takes two hours and twenty minutes to 100 s on the laptop's integrated GPU beside other runs on the CPU, and to 150 s
by estimate four to five hours more at the least, for conduction in the thin hot plasma holds the step down, to 1.5 ms by 100 s; in the
corona of Ruan et al. it takes 37 minutes to 150 s, and there with columns of 98 km at the sheet (`columns`: { "cell": 0.098, "within":
4, "growth": 0.02 }, 316 of them) and δ = 0.4 Mm an hour and a half. Past 150 s (in the thinner corona of the law, where the front of
the jet is there by 80 s and its dense head by some 95, by estimate past 120) the open top at 300 Mm begins to be felt: raise `reach`
for longer runs. The 2048² run of the table (the code and the `config.json` of commit 86e85a2 with `cells` [2048, 2048], `every` 2.5,
`save` 8) took 5 hours on a rented RTX 4090, the first 1.6 of them beside other runs (docs/running.md); conduction holds its step at
0.5–1 ms once the loops are hot.

***The prominence in 2.5D*** comes in two setups: a filament channel in the corona of the one law of heating, the default, told further
down, and before it (`npm run prominence2d -- --published`) the arcade of Xia, Chen & Keppens (2012): a sheared arcade over a
photospheric neutral line, the nonlinear force-free field of Low (1977) with B₀ = 4 G and the shear μ = 0.95 (at 20 Mm the field makes
45° with the line), its field lines in the plane arcs of circles; a chromosphere of 10⁴ K up to 2.7 Mm under a corona shaped by a
conductive flux of 2·10⁵ erg cm⁻² s⁻¹, 2·10¹³ hydrogen nuclei per cm³ at the bottom, 10:1 hydrogen and helium; heated by c₀B² (c₀ =
7.5·10⁻⁶ erg cm⁻³ s⁻¹ G⁻²) and, over the neutral line below 6 Mm, by a share of its own losses, as theirs is, and relaxed under that for
an hour; then, from t = 0, heated at the feet as well, 10⁻² (B_y/B₀)² erg cm⁻³ s⁻¹ up to 3 Mm and falling off as e^{−(y−3 Mm)²/30 Mm²}
above (their λ = 3 in units of 10 Mm, as the contours of the heating in their Figure 1a show). Spitzer conduction along the field (κ₀ =
10⁻⁶) with TRAC, the losses of Klimchuk, Patsourakos & Cargill (2008) down to 10⁴ K, uniform gravity, in a box of 60 × 40 Mm holding the
whole arcade, tied on all four sides. `prominence2d.js` measures, as the run goes, the corona 20 Mm over the neutral line, the fastest
flow and the hottest plasma; the prominence as Xia et al. count it, the plasma denser than 4.2·10¹⁰ cm⁻³ above 8 Mm (in the channel
denser than 10¹⁰ above 4.5 Mm, within 25 Mm of the neutral line): its mass per cm along the line and its mean temperature; its body, its
dense cells joined together: bottom, top, width, where its middle stands and how far it leans, and its density, field and β near its
ends; how much higher the field line through its middle lies 3 Mm to either side (the dip); the top of the transition region over the
line.

![The prominence at 143 minutes on 1536 × 1024 cells: the temperature (left) and the density (right) of a vertical sheet over the neutral line, the field lines bent into dips around it](docs/images/prominence.png)

*The prominence at 143 minutes on 1536 × 1024 cells (39 km), within 24 Mm of the neutral line and up to 34 Mm: the temperature
(left, from 10 kK in black to 2.5 MK in white) and the density (right, from 10⁸ cm⁻³ in dark blue to 3·10¹¹ in yellow), the field
lines in the plane in white, bent into dips where they cross the sheet.*

| | 1536 × 1024 (39 km) | 768 × 512 (78 km) | 1536 × 1024 without TRAC | Xia et al. (2012), 39 × 59 km, no TRAC |
|---|---|---|---|---|
| Relaxed corona 20 Mm over the neutral line, t = 0 | 1.54 MK, 4.7·10⁸ cm⁻³, β 0.19 | 1.55 MK, 4.6·10⁸, 0.18 | 1.58 MK, 4.0·10⁸, 0.16 | 1.6 MK, 2.6·10⁸, 0.1 |
| Fastest flow at t = 0 | 3 km/s | 2 km/s | 5 km/s | 4.7 km/s |
| Hottest corona once the feet are heated | 2.15 MK at 6 min, 2.39 at 11 | 2.17 at 6 min, 2.40 at 12 | 2.26 at 6 min, 2.48 at 26 | 2.2 MK at 6 min, then falling |
| First condensation | 72 min, at 20 Mm | 73 min, at 21 Mm | 113 min, at 27.5 Mm | 84 min, at 25.4 Mm |
| Fastest flows as it condenses | 148 km/s | 146 km/s | 120 km/s | 60–77 km/s |
| Mass growth, its first 10 min / after | 5200 / 930 g cm⁻¹ min⁻¹ | 4760 / 930 | 1000 / 500 | 764 / 519 |
| Mass at 143 min | 1.15·10⁵ g cm⁻¹ | 1.14·10⁵ | 2.1·10⁴ | ~3·10⁴ (from their rates) |
| The body at 143 min: bottom – top, width | 5.2 – 27.1 Mm, 1.0 Mm, leaning 8° | 5.5 – 26.8 Mm, 1.2 Mm, 18° | 20.5 – 22.0 Mm, 0.3 Mm (just formed) | 15.3 – 27.3 Mm, 2.7 Mm, upright |
| Its temperature | 10.7 kK | 11.4 kK | 10.2 kK | 18.6 kK |
| Near its bottom / top: density | 4.4·10¹¹ / 1.1·10¹¹ cm⁻³ | 4.3·10¹¹ / 7.8·10¹⁰ | 2.3·10¹¹ / 2.0·10¹¹ | 7.3·10¹⁰ / 4.3·10¹⁰ |
| field, β | 8.1 / 2.4 G, 0.53 / 2.1 | 8.1 / 2.5 G, 0.52 / 2.0 | 5.8 / 5.8 G, 0.53 / 0.49 | 6.8 / 3.7 G, 0.22 / 0.47 |
| The field line through it, 3 Mm to either side | dipped by 1.6 Mm | 1.7 Mm | 0.07 Mm | bent into dips |
| Transition region over the neutral line, t = 0 → 143 min | 2.7 → 2.1 Mm | 2.8 → 2.5 Mm | 2.8 → 2.3 Mm | rises to ~7 Mm |

- The process is theirs, step by step: the heating at the feet evaporates the chromosphere into the arcade and heats it to 2.2 MK
  in the first 6 minutes; the tops of the loops, denser and denser, lose their thermal balance and cool, first in an inverted
  triangle at the tops of a bundle of loops (their Figure 1f), then condense along a loop top and down the middle into a vertical
  sheet over the neutral line, fed from both sides along the field, whose weight bends the arched field lines into dips: a
  Kippenhahn–Schlüter prominence that makes its own support.
- TRAC decides when. Without it the transition regions at the feet, unresolved at 39 km, evaporate less (the corona 20 Mm up
  1.3–1.4·10⁹ cm⁻³ at 36–50 min against 2.0–2.5·10⁹ with it), so the loops condense 40 minutes later (113 min against 72) and take
  up mass half as fast (500 against 930 g cm⁻¹ min⁻¹). Xia et al., without TRAC on a grid like ours, lie between the two: their
  onset at 84 min, their growth at 519 like our run without TRAC. For the onset and the density of the evaporated corona the check
  below shows which is right: without TRAC a field line of this arcade, its cells shrinking, converges on what TRAC gives on the
  coarsest. The mass has less behind it (below).
- With TRAC the prominence converges with the grid: 156, 78 and 39 km give the onset at 72–73 min, 1.09–1.15·10⁵ g cm⁻¹ at 143
  min, a growth of 860–930 g cm⁻¹ min⁻¹ and dips of 1.6–1.7 Mm; how far it leans (6–18°) and where its foot ends vary from run to
  run.
- The runs of the table are by lines and predate a fix of the core: a single cold cell at rest on the grid between two flows
  swallowed them both (docs/architecture.md). The run on 156 km cells, repeated with the fix, is the same in every digit until the
  first condensation at 72 min and keeps its answer after it: at 143 min its mass, extent, width and temperature within 0.2%, the
  growth 4700 / 860 g cm⁻¹ min⁻¹ against 4600 / 860, the lean 6° against 4°. What went is the defect: at 74–79 min 7–16 rows of
  the young sheet had been one cell wide, the gas pressure in them up to 40 times that beside; now it is 3 rows at most and twice
  at most. In the last states of the runs on 78 and 39 km with TRAC the fix would act in no cell. The other fix since, the
  internal energy's own equation at strong field, has almost nothing to do here, for the pressure hardly falls below 1/8 of the
  energy of the field: repeated with it as well, the run on 156 km cells differs from the last as rounding would make it, the mass
  at 143 min by 0.2%, the lean 6° in both.
- By quartics, the default now, the run on 156 km cells gives the same prominence: cold gas from 72 min on, 1.17·10⁵ g cm⁻¹ of it
  at 150 min against 1.16·10⁵ by lines (1.22·10⁵ on 39 km), in 55 000 steps instead of 98 000. So the errors of the lines did not
  make it, nor hold it back. The conduction mended on 26 December 2026 leaves it as it is: cold gas from 72 min on, its mass at
  143 min within 0.3%.
- The whole arcade lets the sheet lean: as it grows heavier, β at its top passes 1 and it tilts and drifts a few Mm off the
  neutral line; Xia et al.'s half box, mirrored about the line, kept theirs upright. Without TRAC the condensation came as thin
  threads along the field, some sliding down the loops to the feet as rain.
- Where we differ: our sheet reaches lower (from 5 Mm, theirs from 15 Mm), is narrower (1.0–1.2 Mm against 2.7) and denser; it
  sits at the losses' floor (10.7 kK against 18.6); the relaxed corona is denser (4.0–4.7·10⁸ against 2.6·10⁸ cm⁻³); and the
  transition region over the neutral line stays at 2–3 Mm where theirs rises to 7 Mm — there we compensate the losses of every
  moment, which may not be how they did it.

***The check of TRAC*** (`npm run trac-line`): the field line of the arcade that crosses the neutral line 20 Mm up, where the 2.5D
run condenses first, in 1D with the threads of stage 4 (`thread.js`): its length in 3D (88 Mm), gravity along it, the same heating
maps, chromosphere, corona and helium, with and without TRAC on cells of 39 km down to 2.5 km.

| Cells | First condensation, TRAC on / off | Density at the apex at 30 / 60 min, without TRAC | Condensed on the line by 143 min, TRAC on / off |
|---|---|---|---|
| 39 km | 72 / 104 min | 1.57 / 1.87·10⁹ cm⁻³ | 9.0 / 4.7·10⁻⁵ g cm⁻² |
| 20 km | 73 / 84 min | 1.69 / 2.42·10⁹ | 9.1 / 6.8·10⁻⁵ |
| 10 km | 72 / 77 min | 1.89 / 2.82·10⁹ | 9.2 / 7.8·10⁻⁵ |
| 5 km | 72 / 73 min | 2.01 / 3.07·10⁹ | 9.2 / 8.8·10⁻⁵ |
| 2.5 km | — / 72 min | 2.06 / 3.17·10⁹ | — / stopped at 86 min |
| with TRAC, every cell size above | 72–73 min | 2.04–2.08 / 3.17–3.20·10⁹ | 9.0–9.2·10⁻⁵ |

Without TRAC the line converges on what TRAC gives on the coarsest cells: its onset 104 → 84 → 77 → 73 → 72 min, its lag behind
TRAC's shrinking about 2.5 times with each halving of the cells, and the evaporated density with it; with TRAC nothing moves with
the cells, though even 2.5 km cells leave the transition region unresolved below ~50 kK by TRAC's own criterion. The mass that
condenses follows more slowly: by 143 min 4.7 → 6.8 → 7.8 → 8.8·10⁻⁵ g cm⁻² on 39, 20, 10 and 5 km cells against 9.0–9.2 with
TRAC, and its growth from 120 to 150 min 5.8 → 7.3 → 8.5 → 9.4·10⁻⁷ g cm⁻² min⁻¹ against 9.4–9.7. On 2.5 km cells it is 4.4·10⁻⁵
at 86 min, 14 minutes after the onset, where that run stops, as with TRAC (4.3–4.4).

What this shows, and what it does not: the line behaves as its place in the arcade does (with TRAC it condenses at 72 min as the
2.5D run does, without TRAC at 104 min against 113), so the time at which the 2.5D prominence forms with TRAC on 39 km cells, and
the density of the corona it forms from, are those of a resolved transition region. Its mass, 1.15·10⁵ g cm⁻¹ at 143 min, rests on
less: on the mass of this one line, of which TRAC on 39 km cells gives 3% more than the finest run without it, and on the runs
with TRAC on 156, 78 and 39 km cells agreeing among themselves. No run in 2.5D without TRAC has cells fine enough to test it.

That unresolved transition regions hold the evaporation back is known. In the loop of 180 Mm of Johnston et al. (2019) the cycles
of evaporation and condensation do not start on cells of 62 km and coarser there, take too long on finer ones (still ~20% off on
10 km) and converge on 2 km; and Zhou et al. (2021), two of the three authors of the runs of 2012 among them, count those runs
among the ones that did not resolve it and so underestimated the evaporation. That they also condensed late is our reading:
without TRAC the line gives their 84 min on 20 km cells. In a plane Zhou et al. saw nothing condense without TRAC even on cells of
~10 km and argued that planes need finer cells than lines; this arcade does condense without TRAC on 39 km, 9 minutes after its
line.

On 5 km cells without TRAC (only there) everything that condensed ended in the single cell at the apex, 10¹⁴ cm⁻³ at the floor and
400 times the pressure around it. The scheme was at fault, not the physics. Two cold shells of 1.8·10¹¹ cm⁻³ met in that cell at
41 km/s each, against a sound of 15; the slope of the velocity across it turned its faces inward, its own pressure dropped out of
the fluxes, and from then on it took in all that flowed at it. `thread.js` gives such a cell no slope now: restarted 20 s before
the meeting, the run builds the slab between two isothermal shocks that it should (2.0·10¹² cm⁻³), which rebounds, settles and
grows into an even layer, 1.6 Mm of 2.4–2.6·10¹¹ cm⁻³ at 150 min; `npm run checks` has two cold streams meeting so. The mass on 5
km cells without TRAC in the table is from this restart, the rest of the table from before the fix. Repeated with it, the runs on
39 and 20 km cells, with TRAC and without, and that on 10 km without it come out the same in every digit, and on 5 km it would
have acted in no cell in the two minutes before the shells met.

***A filament channel under the one law of heating*** (`npm run prominence2d`): a potential quadrupole with an even field along the
neutral line,

```
A_z = (B₀/k)(cos kx e^{−ky} − b cos 3kx e^{−3ky}),   B_z = 9 G,   B₀ = 15 G, b = 0.34, k = π/(100 Mm)
```

in a box of 100 × 50 Mm on 256 × 160 cells (391 × 313 km). Its lines sag over the neutral line up to 18 Mm high, by 5.5 Mm the lowest,
from 4 Mm up, by 2.3 at 9 Mm and by 0.3 at 15, and come down 36–40 Mm from it; where they sag the field has 9.4–10.7 G, 3–6 of them in
the plane. Every line is heated by the law of all links (stage 2) and starts in its steady state, at 1.26 MK and 5.8·10⁸ cm⁻³ 5 Mm over
the neutral line, 1.46 MK and 4.7·10⁸ 20 Mm over it. Over 4.5 Mm nothing condenses there by itself: without cool gas (`--none`) the
corona there stays hotter than 0.6 MK for the 12 hours of a run, and 20 Mm over the neutral line within 3% of where it began. Only in
the lowest dips, up to 4.4 Mm, does the gas cool, after nine and a half hours, to 50–70 kK at 10¹⁰ cm⁻³, 170 g cm⁻¹ in all. The cool gas
is brought: by default 3·10⁻⁵ g cm⁻² along each line lie in its dip from the start, as if they had come up with the field; with
`--thrown` it streams up the left feet of the lines that sag, as it was seen to at one foot of a filament (stage 4).

![The filament channel: a sheet of cool gas in the dips over the neutral line 5 minutes after the start and after 12 hours, and a stream that comes over the dips and leaves them on the other side](docs/images/channel.png)

*The channel, the temperature (top, from 10 kK in black to 2.5 MK in white) over the density (from 10⁸ cm⁻³ in dark blue to 3·10¹¹ in
yellow), the field lines in white, the whole box. From left to right: cool gas in the dips 5 minutes after the start and after 12 hours;
a stream of 149 km/s as it comes over the near rims of the dips, and ten minutes later on its way out over the far ones.*

| | Cool gas in the dips from the start | Streams up one foot | The Sun and other models |
|---|---|---|---|
| Brought, for each cm of the neutral line | 1.9·10⁴ g | 3.0·10⁵ g within 12 h, in ten streams | |
| Held | 1.7–2.0·10⁴ g cm⁻¹ all along, 2.0·10⁴ after 12 h | up to 7·10⁴ for half an hour after each of the two fast ones, else 1.1·10³ at most | some (0.5–2)·10⁵ g cm⁻¹ by the columns of six quiescent prominences (Schwartz et al. 2015) |
| The sheet (from 10¹⁰ cm⁻³ up): height, width | from the chromosphere to 17 Mm, 1.6–2.0 Mm wide | none | filaments on average 42 Mm high and 6.6 Mm thick (surveys quoted by Anzer 1969) |
| Its density, temperature, β | (3–8)·10¹⁰ cm⁻³, 11–13 kK, 0.03–0.07 | | 10¹⁰–10¹¹ cm⁻³, 7–9 kK (Labrosse et al. 2010); β at most 0.5–1.1 in one, by the field across a rising plume alone ([Hillier et al. 2012](https://arxiv.org/abs/1211.0742)); by the field across the sheet it is 0.1–0.8 here, over 0.5 only in its lowest 2 Mm |
| How long it stands | upright, within 1°, for the 12 h that it was followed | | days to weeks |

- Gas that lies in the dips from the start, as if it had come up with the field, stays for the 12 hours that it was followed. Its sheet
  stands upright over the neutral line in dips that were there before it and that its weight makes 0.3–0.6 Mm deeper, the lowest by
  0.5–0.7, and from the sixth hour to the twelfth it grows by a tenth. Without such dips none stays. A sheet that condensed by itself at
  the tops of an arcade's arched lines, by the law as it was until 31 December 2026 (8·10⁴ erg/s a maxwell within 20 Mm), slid down one
  side after five to eight hours, as theory has it ([Drake, Mok & Van Hoven 1993](https://doi.org/10.1086/173009)); and of 9000 runs
  along single lines none without a dip kept its cool gas ([Pelouze et al. 2022](https://arxiv.org/abs/2110.09975)).
- What streams bring does not stay here. Of the ten that come within the 12 hours, drawn as in stage 4, the eight of 17–79 km/s climb to
  10 Mm at most and fall back to the foot that they came from. The two fast ones, of 149 and 179 km/s, come over the near rims of the
  dips, 9–17 Mm high, as a curtain of 7·10⁴ g cm⁻¹, and are gone over the far ones half an hour later. The far rims are as high as the
  near ones, and the dips are 5.5 Mm deep at most. On the lines of stage 4 streams do fill dips, those over 10 Mm deep nearly twice as
  often as those as shallow as here, and those with rims alike as often as those with unlike ones.
- The sheet is lighter and lower than real ones, for its dips end at 18 Mm and the column along each line is put in. Its cells see it
  only four or five wide.

***Limits of the prominence*** (all of them, with what each would take: [docs/limits.md](docs/limits.md)): 2.5D, a sheet whose
field lines are all alike along it (no plumes, bubbles or threads side by side, no flux rope); the condensed plasma at the losses' floor
of 10⁴ K, optically thin and fully ionized; the heating steady, that of Xia et al. never switched off, so that nothing drains from their
arcade; uniform gravity; the losses of Klimchuk et al., not Colgan et al.; a closed box, a third of whose corona in the channel lies on
lines that go out through its top.

***`config.json`, `prominence2d`:*** `cells`, `width`, `height` (Mm); `field` — `strength` B₀ (G), `sag` b, `guide` B_z (G); `supply` —
where the cool gas comes from: "lifted" (`lifted` — `column`, g cm⁻² along the lines), "thrown" (`thrown` — `from`, the file of measured
streams) or null; `seed` (the streams and their times); `chromosphere` — `temperature` (K), `top` (Mm); `helium` (nuclei per hydrogen
nucleus); `conduction` — `coefficient` κ₀, `saturation`, `stages`, `trac`; `gravity` (cm s⁻²); `alfven` (km/s, the largest Alfvén speed,
kept by adding mass, or null); `relax` (s before t = 0); `prominence` — `density` (cm⁻³), `above` and `within` (Mm from the neutral
line), what counts as the prominence, and `floor` (Mm), how far down its body is followed; `until`, `every` (s); `save` — the state
every so many outputs. The heating is that of all links (`heating`, stage 2); `--published` lays `published.prominence2d` over this
block, the arcade of Xia et al. in its box and on its cells, with its `field` (`strength`, `shear` μ, `concentration` k, Mm⁻¹), its
times and `smoothing` (Mm) of the chromosphere's top, `corona` — `flux` F_c (erg cm⁻² s⁻¹), `density` (of hydrogen, cm⁻³) `at` a height
(Mm) — and `heating` — `background` c₀ (erg cm⁻³ s⁻¹ G⁻²), `compensation` — `below`, `width` (Mm), and `foot` — `rate` C₁ (erg cm⁻³
s⁻¹), `top` (Mm), `scale` λ (Mm²).

***`config.json`, `tracLine`:*** `apex` (Mm), `cells` (km), `trac` (with, without or both), `workers` (threads, a run each),
`every` (s); the rest from the arcade of Xia et al. (`published.prominence2d`). A check goes into `runs/<start>-trac-line/`:
`config.json`, `history.json`, `report.html`.

***A run*** goes into `runs/<start>-prominence2d/`: `config.json`; `history.json` (at each output the measures above, the
energies and the work done so far); `frames.bin` (log T, log n and A_z on square blocks of cells, at most ~400 across, float32);
`state.bin` with `state.json` (the last snapshot, the one before as `state-previous.bin`); `report.html`; `prominence2d.mp4`.

***How to use:***
```bash
npm run prominence2d
```
```bash
npm run prominence2d -- --thrown
```
```bash
npm run prominence2d -- --published
```
```bash
npm run prominence2d -- --resume runs/<start>-prominence2d --until 86400
```
```bash
node src/prominence2d-report.js runs/<start>-prominence2d
```
```bash
npm run trac-line -- --cells 39,20 --workers 2
```

The channel takes 43 minutes for its 12 hours on the laptop's integrated GPU with the gas in its dips and 65 with the streams, the
arcade of Xia et al. on 384 × 256 cells (156 km) 22 minutes by itself. Its runs on 1536 × 1024 (39 km, `cells` [1536, 1024] in
`published.prominence2d`) took about 2 hours each, two side by side on one rented RTX 4090, $2.05 with the 768 × 512 run
(docs/running.md). The check takes 4.5 minutes a run on 39 km cells on a core and about (39/n)² times that on n km: the runs on 5 km
took 5 hours on rented cores.

***When a flux rope lets go*** (`npm run rope`): a flux rope, a bundle of twisted field lines arched over the photosphere, carries
a current that pushes itself outward, and the field of the sunspots beside it pulls it back. Where that field falls off with
height fast enough, about as h^−1.5, every step up weakens the pull more than the push, and the rope leaves: the torus
instability, thought to drive most large eruptions. Chen, Kliem & Liu (2026) moved the two spots of the rope of Titov & Démoulin
(1999) together, for the closer they are the faster their field falls off, until the rope let go. Here are the same ropes in their
setting: next to no pressure, a density ∝ |B|^{3/2}, a closed box tied to its walls. Lengths are in heights h of the axis of the
current ring over the photosphere (its center the depth d under it, its minor radius a, either spot the distance L from the
middle), times in Alfvén times τ_A over h. The cells are h/32 about the rope (theirs h/50), 2.3 million in all. A rope counts as
leaving if it passes 2.5 h within 80 τ_A; most of those in the first column were followed for up to 160.

| Rope (on cells of h/32) | Leaves at L up to, not at | The wall as it was until 27 December 2026 | the same by lines (the older scheme) | Chen et al. |
|---|---|---|---|---|
| d 0.1, a 0.55 | 1.3875, 1.40 | 1.35, 1.3625 | 1.3625, 1.375 | 1.36, 1.37 |
| d 0.222, a 0.55 | 1.4125, 1.425 | 1.3625, 1.375 | 1.375, 1.3875 | 1.40, 1.411 |
| d 0.375, a 0.55 | 1.425, 1.4375 | 1.3625, 1.375 | 1.375, 1.3875 | 1.40, 1.4125 |
| d 0.1, a 0.75, settled under friction first | 1.325, 1.3375 | 1.275, 1.2875 | 1.2875, 1.30 | 1.26, 1.27 |
| the same, let go at once, as all the others | 1.375, 1.3875 | 1.3625, 1.375 | 1.375, 1.3875 | 1.26, 1.27 |
| d 0.222, a 0.55, a field along it from outside as strong as the spots' | 0.75, the largest tried | 0.75, the largest tried | 0.75, the largest tried | 0.572, 0.576 |

- The thinner ropes let go within 2% of where theirs do, a little beyond it; before the wall that the field is tied to was mended
  (below) it was up to 3% short of it. The formulas of the rope are an equilibrium only for a thin one; the thick one (a = 0.75)
  starts with a jolt and overshoots, and what becomes of it hangs on what damps the jolt. Their scheme has a viscosity and smooths
  the velocity a little at every step, this one does neither, so here the rope flies over the barrier at which theirs turns back.
  With a friction of 0.1 per τ_A throughout it follows theirs for the first 20 τ_A, within 0.15 h at L = 1.22 and 0.13 h at 1.30,
  but at 1.30 it leaves after 53, where theirs stays; let settle for 12 τ_A under a friction five times as strong, it lets go 5%
  beyond their threshold (1% with the wall as it was), and at 1.35 still after 90 τ_A. Theirs was followed for hundreds of τ_A;
  within 80 it leaves only up to 1.22–1.24, so like for like ours goes about 8% farther. Why is open: a thick rope with a smooth
  edge (below) has not been run.
- With a field along the rope from outside as strong as the spots' own we differ in earnest: theirs stays at any L over 0.576,
  ours leaves at 0.75, slowly at first. Such a rope lies on the photosphere, held by the field lines that dip under it, and can
  leave only if these reconnect. Their scheme does not smear the field at all; here the grid lets the lines reconnect, in a sheet
  under the rope two cells thick: on cells of h/16, h/24 and h/32 the rope passes 2.5 h at 29, 37 and 47 τ_A, the later the finer
  the cells, and neither the order of the scheme matters (by lines 25, 36 and 48) nor much the wall (mended, 52 on h/32). So for
  ropes that must reconnect to rise the threshold found here is not that of ideal MHD. The rope of the eruption below has no such
  field; the one along it is its own.
- By lines on h/16 a rope with a = 0.55 (d = 0.1) fell back at L = 1.2, far inside the unstable range, for the grid smeared its
  current; by quartics it leaves on h/16 too, passing 2.5 h at 18 τ_A. The thick rope let go at once leaves on h/16 up to L =
  1.375, as on h/32; with the wall as it was only up to 1.325 there.
- A rope that is held should stand. Here it sank: the thin one (d 0.1, a 0.55) at L = 1.4 was 0.2 h under its start after 22, 40
  and 52 τ_A on cells of h/16, h/24 and h/32 (by lines, on h/32, after 62). (In their Fig. 4 the thick rope stays for hundreds of
  τ_A: at L = 1.30 it comes down by 1.5·10⁻⁴ h per τ_A, at 1.27 it creeps up, by 0.5·10⁻⁴ at first.) The lines of the field,
  followed from foot to foot, showed why, for in ideal MHD neither their far ends nor ∫A·dl along them ever change. There were two
  causes. The cells beyond the wall held copies of the last one, so that the lines slipped at the feet of the rope at about a
  hundredth of the Alfvén speed, and the flux under its axis, which holds it up, ran down (mended on 27 December 2026,
  [docs/architecture.md](docs/architecture.md)). And the formulas end the current of the rope in a step, where the field along it
  falls to nothing as the root of the way to the edge, a current sheet that no grid resolves; there the grid reconnects the rope
  with the field around it, layer by layer from outside in. `smooth`: 2 lets the current fall off as (1 − r²/a²)² instead. The
  table gives, for the spots at L = 1.8 and ropes let go after 12 τ_A under a friction of 0.5 per τ_A, when they were 0.2 h under
  their start, and how much of its energy their own field, without that of the spots, lost per τ_A once let go:

  | The current of the rope | The wall | h/16 | h/24 | h/32 |
  |---|---|---|---|---|
  | ends in a step (a 0.55) | as it was | 33 τ_A, 0.29% | | |
  | falls off smoothly (a 0.8) | as it was | 55 τ_A, 0.16% | | |
  | ends in a step | mended | 77 τ_A, 0.21% | 73 τ_A, 0.18% | 99 τ_A, 0.12% |
  | falls off smoothly | mended | stands for 100, 0.022% | stands for 160, 0.006% | stands for 160, 0.0016% |

  (Where a rope stands, that is as long as it was followed; its plasma creeps up by 2.4, 1.2 and 0.6·10⁻⁴ h per τ_A, the slower
  the finer the cells.) What the smooth rope loses falls nearly as the fourth power of the cells, what the other loses only about
  as the first: against the step finer cells help little. With the wall as it was the order of the scheme did not matter; now it
  does, and by lines the rope with the step is down after 52 τ_A on h/16, not 77. At L = 1.4 that rope is down after 57 and 82 τ_A
  on h/24 and h/32 (40 and 52 with the wall as it was), and on h/16 it leaves instead, after 57. Nearer to its threshold the
  smooth rope still leaves in the end, the later the finer the cells: at L = 1.6 after 82 and 126 τ_A on h/16 and h/24, while on
  h/32 it is at 1.33 h after 160 and rising ever faster; there it leaves after 102 and 149 at 1.5 and 1.55. Where it would let go
  without the grid is not known.
- On coarser cells even the smooth rope does not stand: with the spots at L = 1.8 it is 0.2 h under its start after 49 τ_A on h/8
  and after 20 on h/5, at 1.6 after 44 and 19. For the rope of the eruption below, 40 Mm high, those are cells of 5 and 8 Mm.

***The eruption of a flux rope in 3D*** (`npm run eruption`): the same kind of rope in a real corona. Its axis arches 40 Mm over
the photosphere (d = 0.375, a = 0.55 of that), its feet 106 Mm apart, between two spots 80 Mm apart (L = 1), well inside the range
in which it lets go (above). The spots' field is 20 G at the top of the rope, the whole 81 G there, most of it along the rope; on
the photosphere it is 350 G at most, and 5.4·10²¹ Mx go out and as much in: a small region, little more than a third of the flux
of the lesser ones that flare ((28–64)·10²¹ Mx, both signs together, in the middle three fifths; Kazachenko et al. 2017). Around
it stands the atmosphere of the flare above: a chromosphere of 10⁴ K up to 2.5 Mm, a corona under a constant conductive flux with
10⁹ cm⁻³ at 10 Mm (4·10⁸ at the top of the rope, where the Alfvén speed is 8600 km/s), heated in its rows by what they radiate;
gravity that falls with the height, Spitzer conduction with its flux saturated and TRAC cell by cell, optically thin losses. The
box is 400 Mm on each side, on 186 × 212 × 187 cells, 1 Mm wide about the rope and 0.3 Mm high in the low atmosphere; the
photosphere holds the feet of the lines, the sides and the top are open. The rope settles under friction for 30 s; at t = 0 it is
let go, and nothing pushes it.
(That corona is of the runs in the picture and in the table; since 28 December 2026 the rope stands by default in the one that the law
of heating gives it, with more gas in the rope and less high above it, told after them.)

![The eruption of the flux rope on 1 Mm cells at 0, 210 and 290 s: its field lines over the magnetogram (top) and the light of the plasma (bottom)](docs/images/eruption.png)

*The eruption at 0, 210 and 290 s, the axis of the rope at 44, 96 and 190 Mm, the plasma that began at its top at 45, 112 and 239
(by 290 s the upper part of the rope is out of the picture). Top: field lines from the same places of the photosphere, the core of
the rope in orange, its inside in yellow, its outside in teal, the arcade over it in gray. Bottom: the light of the plasma from
the same side, gold around 1.6 MK, blue around 11 MK, white where both are bright: a sigmoid with hooks about the feet of the
rope, then the arcade that the reconnection leaves and, high above it, the dense core of the ejecta. The sheet between the two, at
80 MK and more, is too hot for either color.*

| | 1 Mm (7.4 million cells) | 2 Mm (1.2 million) | 3 Mm (0.5 million), the default cells | 1 Mm, by lines | The Sun |
|---|---|---|---|---|---|
| The plasma that began at the top of the rope's axis, from 150 to 300 Mm | 1560 km/s | 1550 km/s | 1170 km/s | 1220 km/s | |
| The axis itself (where the field across it turns) from 150 to 250 Mm | 950 km/s | 1020 km/s | 910 km/s | 760 km/s | |
| The acceleration of that plasma, at most over 20 s / over 150 s | 19.6 / 10.9 km/s² | 24.0 / 11.1 | 14.8 / 8.9 | 11.7 / 7.0 | peaks of 0.02–6.8 km/s² (Bein et al. 2011) |
| Ejecta (rising faster than 100 km/s): mass, kinetic energy | 3.0·10¹⁵ g, 7.5·10³⁰ erg | 3.0·10¹⁵ g, 8.7·10³⁰ erg | 3.3·10¹⁵ g, 7.6·10³⁰ erg | 3.9·10¹⁵ g, 6.7·10³⁰ erg | 1.55·10¹⁵ g, 1.96·10³⁰ erg in the geometric mean, within factors of 3 and 4.5 either way (Vourlidas et al. 2010) |
| Soft X-rays at their (first) peak, the temperature by the ratio of the channels | C4.8 at 390 s, 9.4 MK | C7.7 at 410 s, 8.7 MK | C7.0 at 460 s, 8.8 MK | C7.1 at 600 s, still rising, 7.6 MK | |
| Free energy when let go; spent by 300 s; by the time that plasma reaches the top of the box | 8.0·10³¹ erg; 18%; 33% at 422 s | 8.0·10³¹ erg; 21%; 39% at 410 s | 7.9·10³¹ erg; 16%; 43% at 489 s | 8.0·10³¹ erg; 11%; 29% at 476 s | some 30% in large events (Emslie et al. 2012) |
| Reconnected flux by 300 s, by 600 s, both signs together | 3.1, 4.5·10²¹ Mx | 3.5, 4.7·10²¹ | 2.9, 4.8·10²¹ | 2.2, 4.3·10²¹ | (5.4–21)·10²⁰ Mx in the middle three fifths of the flares from C1 up, 1.16·10²² in an X2.2 (Kazachenko et al. 2017) |
| Spent in the first minute, when little moves yet | 0.16·10³⁰ erg | 0.46·10³⁰ | 1.06·10³⁰ | 0.35·10³⁰ | |

- From 2 to 1 Mm the eruption changes little: the mean speed of that plasma and the mass of the ejecta by 1%, the reconnected flux
  by up to 11%, the kinetic energy of the ejecta and what the field has spent by 300 s by 13–15%, the hardest 20 seconds of the
  start by almost a fifth, the X-rays by almost two fifths. Several of these go up from 3 to 2 Mm and down again to 1, so only a finer
  run could show whether they have converged. By lines the same plasma was 22% slower on 1 Mm, and its speed still rose by a tenth with
  each finer grid. What is lost in the first minute, when the rope hardly moves, falls to a third from 2 to 1 Mm: most likely it is the
  edge of the rope, which the formula makes sharper than any grid resolves.
- The run by lines on 1 Mm had another flaw: cells lost their heat to the scheme, and by 300 s 5·10¹⁴ g of cold gas (under 0.2 MK)
  hung above 12 Mm. By quartics it is 3·10¹¹ g on 1 Mm, 8·10¹² on 2 Mm and 3·10¹³ on 3 Mm, where it lies over the outer flanks of
  the spots and is still the scheme's doing (docs/limits.md). Another 10¹² g on 1 Mm, at 10⁷ cm⁻³ inside the rope, is as cold by
  right: it has the entropy of the corona it comes from and has only expanded.
- The course is the one the standard picture gives an eruptive flare, here in three dimensions and from the rope's own
  instability. For two minutes it creeps up, its speed growing e-fold in 50 s (100 km/s at 72 s, 400 at 142), then it runs off,
  1830 km/s at the most at 260 s. The plasma that began at the top runs ahead of the rope, whose axis rises some three fifths as
  fast and slows down beyond 250 Mm. The arcade over it is stretched; its legs come together under the rope in a vertical sheet
  and reconnect there: below, an arcade of hot loops grows, above, the rope gets new turns. By 290 s the sheet is at 80 MK and
  more from 30 to 100 Mm, at its hottest 144 (110 on 2 Mm and 72 on 3 Mm: the finer the cells, the hotter); the law of Yokoyama &
  Shibata (2001) gives 47 for 4·10⁸ cm⁻³, 40 Mm and the 46 G that the lines reconnected by then have on the photosphere, with
  Spitzer's heat flux, where here the flux saturates and lets less heat out. What it throws out has the three parts of the
  ejections seen in coronagraphs, a front of swept-up plasma (at 270 Mm by then, five times as dense as the corona before it), a
  dark cavity (the rope, at 10⁷ cm⁻³ and less) and a dense core over the sheet.
- The books balance. By 300 s the field has spent 1.49·10³¹ erg, and the motion, the heat and the work against gravity together
  have gained 1.44·10³¹, 3% less (5% on 2 Mm, 11% on 3 Mm); the motion takes a little more than half. Later a part leaves through
  the top and the sides and a part is radiated, which is not added up. After that plasma has reached the top of the box, the rope
  slows down there, for it comes at a fifth to a third of the Alfvén speed in it; by the states saved at the end a quarter (on 1
  Mm) to a half (on 3 Mm) of what the field still loses goes out through the walls; and the open sides draw gas in. So what is
  given for later times is not the eruption's alone. Why the X-rays on 1 Mm rise once more, from C4.5 at 450 s to C6.1 at 600, is open:
  the sheet over the arcade heats up again, while on 2 and 3 Mm, in the same box, they only fall after their peak.
- The field of the spots sets nearly everything. On 3 Mm cells, all else the same but the time of the settling and the largest
  Alfvén speed, which go with the field, 10, 20 and 40 G at the rope give 560, 1170 and 2170 km/s between 150 and 300 Mm;
  1.5·10³⁰, 7.6·10³⁰ and 2.95·10³¹ erg of motion in 2.6, 3.3 and 4.4·10¹⁵ g; and flares of B2.7, C7.0 and X1.5 (this one still rising as
  the run ends). The speed goes about as the field, as the Alfvén speed does, the energy of the motion as its square or a little faster,
  the soft X-rays as its 4.4–4.7th power (as the fourth between 20 and 65 G in the 2.5D flares of Druett et al. 2024).
- Against the Sun the ejecta are of the stronger kind, twice as heavy as the mean and, by their energy, at the upper edge of the
  middle two thirds; but the observed values are lower limits, by up to 2 times in the mass and 8 in the energy (Vourlidas et al. 2010),
  and belong to 10–15 R. The start is harder than that of any of the 95 ejections of Bein et al., who found it the harder the lower and
  the more compact the source: 10.9 km/s² even over 150 s, against 6.8 at most; at 10 G it is 3.3. Its Alfvén time over the height of
  the rope is short, 4.6 s at 81 G and 40 Mm. In that unit it starts more softly than the thin ropes above do near their threshold: over
  ten of them it gains 0.010 h/τ_A², they 0.014–0.021 (on 3 Mm cells it gains 0.007, and in the corona of the law, below, on the same
  cells, where the time is 1.6 times as long, 0.012). That it is let go far inside the unstable range matters less: a thin rope on h/16
  passes 2.5 h at 0.34 v_A with the spots at L = 1, at 0.24 with L = 1.35, on h/32 near its threshold at 0.22. A field along the rope
  from outside and a prominence in it, neither of them here, would hold it back too.
- The flare is weak for what reconnects, as those of the Sun's weak fields are. The flares from C1 up, nine in ten of them C flares,
  take (5.4–21)·10²⁰ Mx under their ribbons, both signs together, in the middle three fifths (Kazachenko et al. 2017, whose Table 3
  prints 10²¹, against its own areas, fields and shares); this one, a C4.8 at its first peak and a C6.1 at 600 s, takes 4.5·10²¹, two
  fifths of what their X2.2 took. What differs is the field: 55 G on average where the lines have reconnected here, 410–680 G under
  their ribbons. By the relation of [Tschernitz et al. (2018)](https://arxiv.org/abs/1712.04701) for 51 flares, log Φ = 24.21 + 0.58 log
  F with Φ of one sign, such a flux goes with an M1.2: at 20 G this flare is 1.7–2 times too faint, at 10 G 15 times, at 40 G 4 times
  too bright (on the scale of NOAA's classes then, 0.7 of the true flux, 2.4–2.8, 21 and 2.8 times). Five eruptions of the Sun from
  under 150 G lie 0.9–4.8 times under that relation as well (worked out from the ribbons and fields listed by [Gopalswamy et al.
  2017](https://arxiv.org/abs/1701.01943)). So it is an eruption of a quiet region's kind rather than of a group of spots. And two
  fifths of the region's flux reconnects, against 3 ± 2% in their C flares and 21 ± 10% in their X flares: nothing is there but the rope
  and the field right over it.
- That the X-rays grow so steeply with the flux here, and as its 1.5th power on the Sun (Kazachenko et al. 2017), is no contradiction.
  Here the field was varied and the size was not; on the Sun the flux of a flare goes mostly with its area. The same flare in 2.5D on
  coarse cells, twice as large in the same field, gets X-rays by the 1.5–1.7th power of the flux, and in a stronger field at one size by
  the 3.4–3.7th; Kazachenko et al. expect 1.4 and 3.5.
- Until 26 December 2026 the saturated heat flux strayed from the field where that runs obliquely to the cells
  ([docs/architecture.md](docs/architecture.md)): some of it ran across the field, and too much along it. By that conduction the
  ropes rose alike and threw out the same mass within 4%, with 9–21% more energy of motion; but the plasma of the flares was
  cooler and their soft X-rays 1.3 to 2.7 times weaker: C3.8, C2.9 and C3.3 on 1, 2 and 3 Mm. (The run by lines in the table still has
  it.)
- How long the rope settles matters on coarse cells. With the spots at 96 Mm, on 3 Mm cells by lines, a rope that settled for 60 s
  sank, for the balance it is in is unstable both ways and the grid wears the rope down (Török, Kliem & Titov 2004 saw such a rope
  sink by the errors of the grid, too, and rise after a small push). With the spots at 80 Mm and after 30 s it rises by itself, on
  3 Mm cells even when pushed down at 200 km/s.

***The eruption in the corona of the one law of heating*** (`npm run eruption`, on the default 3 Mm cells). The law gives the rope 2.9
MK and 1.0·10⁹ cm⁻³ at the top of its axis, two and a half times the gas that it had, and the long weak lines over it ever less: 1.3 MK
and 4.8·10⁸ cm⁻³ at 100 Mm (for 1.8·10⁸), 1.0 MK and 1.6·10⁸ at 150 (for 1.2·10⁸), 1.1 MK and 2.4·10⁷ at 300 (for 5·10⁷). So the Alfvén
speed at the top of the rope is 5600 km/s for 8600, and its time over the height of the rope 7.2 s for 4.6; and the box over 62 Mm holds
0.7 times as much gas, though over the middle of the rope it is 1.5 times. (In a loop of 81 G [Brooks, Warren & Landi
(2021)](https://arxiv.org/abs/2106.10884) measure 1.6·10⁹ cm⁻³ and 4500 km/s. Before hundreds of ejections [Aschwanden
(2016)](https://arxiv.org/abs/1605.04952) finds 1.8 ± 0.3 MK and at most (1.3 ± 0.6)·10⁹. At 100 Mm over the limb Fe XIII shows 3.5·10⁸,
Gupta 2017.) The same rope in the two:

| 3 Mm cells | In the corona of the law | In the one heated in its rows, run again on 27 December 2026 with the tied wall mended | The Sun |
|---|---|---|---|
| The plasma that began at the top of the rope's axis, from 150 to 300 Mm; at most | 1380; 1540 km/s | 1170; 1550 km/s | |
| The axis itself from 150 to 250 Mm | 1070 km/s | 910 km/s | |
| The acceleration of that plasma, at most over 20 s / over 150 s | 10.7 / 8.0 km/s² | 14.8 / 8.9 | peaks of 0.02–6.8 km/s² (Bein et al. 2011), 0.24–10 by the dimming ([Aschwanden 2017](https://arxiv.org/abs/1704.01993)) |
| Ejecta (rising faster than 100 km/s): mass, kinetic energy | 2.7·10¹⁵ g, 9.4·10³⁰ erg | 3.3·10¹⁵ g, 7.6·10³⁰ erg | 1.55·10¹⁵ g, 1.96·10³⁰ erg in the geometric mean, within factors of 3 and 4.5 either way (Vourlidas et al. 2010) |
| Soft X-rays at their peak, the temperature by the ratio of the channels | C6.1 at 550 s, 8.1 MK | C6.8 at 460 s, 8.8 MK | |
| Free energy when let go; spent by 300 s; by the time that plasma reaches the top of the box | 7.9·10³¹ erg; 17%; 39% at 437 s | 7.9·10³¹ erg; 16%; 43% at 489 s | some 30% in large events (Emslie et al. 2012) |
| Reconnected flux by 300 s, by 600 s, both signs together | 2.8, 4.4·10²¹ Mx | 2.9, 4.8·10²¹ | |

- The start is softer, for the rope has more gas to lift: the speed grows e-fold in 73 s for 60, the hardest 20 seconds have 0.7 of the
  acceleration and the hardest 150 have 0.9. On these cells it is at the upper end of what the dimming of ejections tells of their
  acceleration (0.24–10 km/s²: the 8.0 over 150 s are within it, as are the 8.9 of the other corona, the 10.7 over 20 s just over it)
  and over what was followed at the limb. (In the other corona the start was a third harder on 1 Mm than on 3.)
- Higher up the rope runs faster than in the other, 1.2 times on average between 150 and 300 Mm (it is the faster from some 190 Mm up),
  for there it meets less gas, above 200 Mm 0.6 of it over the middle and 0.4 in the box. So the ejecta are lighter by a fifth and carry
  1.2 times the energy. They are 1.7 times as heavy as the mean of those observed and have five times its energy, a little more than the
  middle two thirds do.
- The flare under it is as bright within a tenth, a minute and a half later: 0.95 times the flux has reconnected by 300 s, 0.93 times by
  600.

***Limits of the eruption*** (all of them, with what each would take: [docs/limits.md](docs/limits.md)): the rope is put in by a
formula, already past its threshold, so nothing is said of what brought it there; two equal spots, everything the same after half
a turn; nothing over the rope but the field of its own spots, 0.6 G at 200 Mm, where the corona of stage 3 has a horizontal field of
0.5–4 over its strongest regions, so that it gets away proves little; the sheet reconnects by the grid alone; no prominence in the rope;
a chromosphere of 10⁴ K, fully ionized, on cells of 0.3 Mm; no electron beams; no wind, no curvature of the Sun; and the ejecta come to
the sides of the box, which are open, after some five minutes and the rope to its top, at 400 Mm, after some seven, where it slows down.

***`config.json`, `rope`:*** `cases` — each a rope, `depth` d, `radius` a, `guide` B_et/B_ep in heights of the ring's axis,
`smooth` — the power p by which its current falls off to the edge, J ∝ (1 − r²/a²)^p (0, evenly spread, as theirs), with the
distances L of the `spots` to try or two `between` which the threshold is looked for, by halves, to `within`, and its own `calm`
if it should differ (null: let go at once); `cell` — about the rope, `near` — how far from the middle along x and y and up the
cells stay so fine, `box` — half its width and its height, `growth` of the cells beyond (0.08); `gamma`, `pressure`, `alfven` —
the largest Alfvén speed; `calm` — `rate` of the friction and `until` when it acts; `until`, `stop`, `fall` — the end by time, by
height and by sinking; `sample` (τ_A).

***`config.json`, `eruption`:*** `rope` — `apex` (Mm, the height of the ring's axis), `depth`, `radius`, `spots`, `guide` (in
apexes), `smooth` (as in `rope`), `strap` (G, the field of the spots at the ring); `box` — `side`, half its width, and `top` (Mm);
`cells` — `rope` and `low` (Mm: about the rope, in the low atmosphere), `wide`, `long`, `high` and `deep` (Mm: how far these reach
across the rope, along it and up), `growth`; `chromosphere`, `conduction` (and its `reach`, Mm: the longest way over which the
temperature is taken to fall off where the flux saturates), `gravity` as for the flare; `corona`, `heating`, `relax` and
`chromosphere.smoothing` (Mm), if given, a corona heated in its rows, as the flare has them by Ruan et al. (`flare`, `published.flare`;
the runs of the table had { "flux": 2e5, "base": 1e5, "density": 1e9, "at": 10 }, { "from": 5e5 }, 200 and 0.15), else all that heats it
is the law for all links (`heating`, stage 2); `alfven` (km/s, the largest Alfvén speed); `calm` — `seconds` and `rate` (s⁻¹) of the
friction; `net` — the grid of the photosphere whose lines are followed to their ends, `points` on a side, `reach` in distances of a
spot; `until`, `every`, `sample` (s); `trace`, `save` — the net and the state every so many outputs.

***A run*** of the ropes goes into `runs/<start>-rope/`: `config.json`, `runs.jsonl` (a line a rope: its case, the height and the
speed of its top in time, the energy of its field at the start, at the end of the friction and at the end; one whose run failed
says so), `report.html`. One of the eruption into `runs/<start>-eruption/`: `config.json`; `grid.json` (the cells, the rope, the
starting atmosphere, the field of the photosphere); `history.json` (the measures of each output); `track.csv` (the top of the rope
every `sample` seconds); `frames/` (density, temperature and the lines of the field at each output); `ends/` (where the lines from
the net end); `state.bin` with `state.json` (the last snapshot, the one before as `state-previous.bin`); `report.html`;
`eruption.mp4`.

***How to use:***
```bash
npm run rope
```
```bash
npm run eruption
```
```bash
npm run eruption -- --resume runs/<start>-eruption --until 1200
```
```bash
node src/eruption-report.js runs/<start>-eruption
```

The default ropes, five of them on cells of 1/16 of their height, take 29 minutes on the laptop's integrated GPU, the default
eruption, 74 × 82 × 84 cells of 3 Mm, some 90. The ropes of the table, on cells of 1/32 and followed for up to 160 τ_A, took 4–36
minutes each on a rented RTX 4090, with up to nine other runs beside them, the eruption on 1 Mm cells (`cells` with `rope` 1, `low` 0.3,
`growth` 0.05) 52, and 8 more for its page and video (docs/running.md).

## :globe_with_meridians: Stage 6: the corona of the whole star and its wind

The first part of the stage: a star at a minimum of its cycle with its corona and its wind, by the MHD core of stage 5 in a spherical
shell, and the same star under two laws of heating side by side, to see whether a quiet day can tell them apart. No eruptions yet, no
currents from stage 3, a photosphere at rest.

![The star at a minimum under the law of heating, in 3D: its corona as at a total eclipse and in the light of plasma around 1.6 MK (top), and temperature, density and speed of the wind on the plane through the axis (bottom)](docs/images/globe.png)

*The star in 3D. Top left: its corona as at a total eclipse, by the light of the disk that its electrons scatter, brightened with the
distance (× r⁴); the belt of closed lines about the equator, 48 hours after the start in 3D still swollen and opening at some
longitudes, reaches past the edges of the picture at 5 R. Top right: the light of plasma around 1.6 MK, dark over the polar holes.
Bottom: temperature, density (× r²) and outward speed on the plane through the axis out to 4 R, on the first two the lines of the field,
closed ones in gold and open ones in blue; the stripe along the axis in the speed is an error of the grid, not of the star
([docs/limits.md](docs/limits.md)).*

***What is new in the core.*** A shell over both poles and all around, in the frame that turns with the star
([docs/architecture.md](docs/architecture.md), "The spherical shell"). Around the poles, where the cells narrow to needles, they go in
groups, and the time step is some thirteen times as long for it. An atmosphere stays at rest to 2·10⁻¹⁵ of the sound; the winds of
Parker and of a star that turns fast in a radial field lose their mass within 0.25% of their exact solutions on cells of 0.02 R. A wind
through a dipole like the Sun's takes 1.02·10⁻³ of 4πρR²v_esc away, where Pantolmos & Matt (2017) have 1.01 and two cases of Finley &
Matt (2018) 1.20·10⁻³ between them, and laid on its side in 3D it does within 2% what it does along the axis; but it turns with the star
up to 10.5 R for their 9.8, and why is open. And two errors of the scheme that no test of the boxes had shown were found on the way, and
mended in the shell (the boxes of stage 5 still have them): a field that alternates from cell to cell grew by itself beside the
potential field that the core splits off, and cold gas lying on the foot of the corona was given energy out of nothing by its weight
([docs/limits.md](docs/limits.md)).

***The star*** stands on the map of stage 1 at the minimum after its second cycle (day 8036, 0.77·10²³ Mx through the surface), in a
shell of 80 × 64 × 128 cells out to 25 R, 2.8° wide and 8.9 Mm high at the surface. It was run the same all around its axis first (80 ×
64 cells, on the map averaged around the axis, 0.58·10²³ Mx), for 160 hours of its time, then on from there in 3D on the map itself. Its
closed lines are heated by the one law of the chain. Up open ones go 6·10⁴ erg/s for each maxwell, as the Sun's wind carries
(5.7–6.7)·10⁴ for each maxwell of the flux found in space; so the power of the wind is put in. This heat falls off e-fold within 1200
Mm, a length that was chosen after a first star, with 490, had turned out with too slow a wind, and that stands in for the waves that
push the real one. By these two numbers each maxwell lifts (1.8–1.9)·10⁻¹¹ g/s once the star is at rest, and the gas over the poles has
its speed, density and temperature, whatever the map and the law of the closed lines: none of that is a test. What comes out is how much
of the flux is open and what the closed corona is like.

***Small-scale field.*** Averaged around the axis the map has next to no field at low latitudes, 0.15 G below 45°, where the Sun has
three gauss in small patches of both signs. The law makes up for them with the heat that 3 G of network would bring, but on such a map
this heat goes into lines four times as long as the Sun's. So the stars that are the same around their axis were run once more with
those 3 G laid on the map as a field: rings around the axis from pole to pole, 11° wide and of both signs by turns, and no share of the
network in the law any more (`npm run globe -- --rings`). That is what the Sun has, by two yardsticks: 2.0·10²³ Mx go through the
surface, for its 1.8–2.4 on fine pixels, and the closed lines through 1.025–1.225 R, the heights that tomography sees (the corona worked
out in 3D from the images of two weeks), are 0.6 R long in the median, for its 0.5; on the bare map they are 2.1 R long.

***The other law*** is one of waves that follow the field. By the law of the chain all heat falls off e-fold within 126 Mm from the
feet; by the other what goes with the flux is left all along the line, and only the share of the network low, within 21 Mm. As much
comes up every foot by either, and open lines are heated alike, so that stars with the same open flux have the same wind by
construction. The two can differ in the closed corona alone and in how much of the flux is open.

| | Bare map averaged around the axis: the law | the other law | The map itself, in 3D, not at rest: the law | With the Sun's small-scale field in rings: the law | the other law | the law within 300 Mm | The Sun at its minima |
|---|---|---|---|---|---|---|---|
| Mass loss, 10¹² g/s | 0.79–0.81 | 0.68–0.70 | 0.83–1.11 | 0.60–0.61 | 0.67–0.68 | 0.65–0.67 | 1.3 in 1996, 0.9 in 2008–09 |
| Open flux at 20 R, 10²² Mx | 4.26–4.29 | 3.69–3.73 | 4.23–4.58 | 3.25–3.27 | 3.54–3.59 | 3.46–3.53 | 5–10 in 1994–97, 3.2–5.2 in 2008–09, 7.0 in 2018–20 |
| … over that of a potential field with a source surface | 1.07 | 0.93 | 1.05 | 0.82 | 0.89 | 0.88 | 1.4–2, but 1 in 1996 by one analysis |
| Power of the wind, 10²⁷ erg/s (put in for each maxwell) | 2.55–2.59 | 2.21–2.25 | 2.61–3.24 | 1.97–1.98 | 2.19–2.22 | 2.13–2.17 | 3.5–5 |
| Torque of the wind, 10³⁰ erg | 0.71–0.72 | 0.53–0.54 | 0.77–0.97 | 0.39–0.40 | 0.48–0.49 | 0.46–0.47 | 2.3–2.9 by the open flux found in space, 0.35 by maps, both on average over two cycles |
| Polar holes, % of the surface; their edges | 14.3; 56° N, 62° S | 10.7; 62° N, 65° S | 16.5; 52° N, 63° S | 6.7; 68° N, 70° S | 7.6; 68° N, 68° S | 7.0; 68° N, 69° S | 5–15; 60–69° |
| Open within 65° of the equator, % of the surface | 5.0 | 1.3 | 10.3 | 0.0 | 0.0 | 0.0 | 1–2 |
| Holes at 1.055 R, 10⁷ cm⁻³; MK | 3.1; 1.17 | 3.3; 1.14 | 3.9; 1.17 | 3.1; 1.17 | 3.1; 1.16 | 3.3; 1.16 | 4.6–6.6; 0.97–1.13 |
| High closed lines there | 12.9; 1.40 | 15.1; 1.07 | 11.9; 1.55 | 10.3; 1.16 | 9.3; 1.17 | 9.7; 1.19 | 7.0–9.9; 1.36–1.59 |
| Low closed lines there | 12.4; 1.41 | 12.4; 0.97 | 13.2; 1.67 | 13.1; 1.06 | 13.2; 1.05 | 12.9; 1.08 | 9.4–12.4; 1.09–1.55 |
| Rise of the temperature along the legs of high and of low lines, MK for a radius, in the median of those on which it rises | 0.7, 3.6 | 1.1, 1.7 (on 7% of the low ones; on the others it falls) | 1.0, 2.5 | 1.2, 1.8 | 2.1, 1.7 | 2.0, 2.0 | 2.4, 2.3 |
| Closed gas at 1.35, 1.5 and 2 R, MK | 1.39, 1.36, 1.31 | 1.21, 1.29, 1.29 | 1.54, 1.50, 1.34 | 1.17, 1.22, 1.23 | 1.30, 1.41, 1.45 | 1.30, 1.38, 1.39 | 1.4–1.65 in streamers |
| Top of the closed belt, R | 3.4 | 3.4 | 11.7 | 3.7 | 3.5 | 3.7 | 3–4, the cusps of streamers |
| Pressure of the gas over that of the field on closed lines, 1.05–1.5 R | 4.4 | 1.0 | 2.3 | 0.6 | 0.7 | 0.7 | over 1 from 1.5 R on in a streamer |
| Electrons between 1.5 and 3.7 R, 10⁴⁰ | 2.8 | 2.3 | 4.6 | 2.1 | 1.8 | 2.0 | 2.0–2.8 |
| Light they scatter over the equator at 1.15, 1.25 and 1.5 R, 10⁻⁷ of the middle of the disk | 4.9, 2.5, 0.7 | 3.7, 1.8, 0.5 | 6.2, 3.4, 1.0 | 3.9, 1.7, 0.4 | 3.9, 1.6, 0.4 | 4.0, 1.7, 0.4 | 6–9, 2.7–4.5, 0.8–1.3 on 2 July 2019 |
| Emission measure at 0.5–2 MK from one side, 10⁴⁹ cm⁻³; its mean temperature, MK | 0.9; 1.09 | 0.8; 0.94 | 0.9; 1.33 | 0.9; 0.93 | 0.9; 0.92 | 0.9; 0.93 | 2.2–2.4; 1.15–1.21 |
| … at 1.3–1.6 MK alone, 10⁴⁸ cm⁻³ | 2.6 | 0.5 | 3.7 | 0.1 | 0.2 | 0.2 | 5.1–7.4 |
| Speed at 20 R over the poles (put in, by how high the heat of open lines is left) and near the equator, km/s | 462, 328 | 467, 328 | 462, 289 | 498, 316 | 494, 335 | 495, 330 | 470, 280 |

(Means over the last 24 hours of each run; two numbers with a dash between them: the least and the most of those hours, in 3D for a star
that is still changing. High closed lines rise over 1.25 R, low ones do not; beside the densities at 1.055 R stand the mean temperatures
along the lines from 1.02 to 1.25 R, as tomography has them. The densities of the Sun's holes and closed lines are tomography's, with
four times the iron of the photosphere. Who measured the numbers of the Sun is told beside them in
[docs/references.md](docs/references.md), "Where the model stands against them", and on the page of every run.)

- *Without small-scale field the belt of closed lines hangs by a thread under the law of the chain.* Nine tenths of the heat of its
  closed lines are those of a network that the map does not hold, and a sixth of it is left above 1.1 R; low down the gas presses four
  times harder than the field. The belt swells to 5.8 R, hardly farther than with the Sun's field (5.6), before it comes to rest at 3.4.
  On cells half as wide it does not: it opens after some 70 hours, and a third of the surface or more stays open. At the minimum before
  (day 4018), whose map is weaker still at low latitudes, it opens within two days on the wide cells too, with half of the surface and
  nearly all the flux. Under the other law, which on such a map leaves a third as much heat above 1.1 R, it rests each time.
- *With it the belt rests* under either law and at both minima, up to 3.4–3.7 R, where the streamers of the Sun have their cusps at 3–4.
  On cells half as wide, tried for day 8036, it first swells to 10 R, under the other law to 14, and closes again: up to 4.1 and 3.0 R
  after 120 hours, not quite at rest yet, for the open flux still grew by 2 and 6% in the last day, with the same temperatures within
  0.04 MK. It is the field that holds it and not that less heat goes up long lines: at the minimum of day 4018, where the belt opens on
  the bare map, it rests with half of the field and all of the heat, and with half of the heat and none of the field it opens, only
  later.
- *What is not like the Sun then.* The closed corona is too cool, by 0.2–0.4 MK under the law: 1.17–1.23 MK from 1.35 to 2 R, where
  streamers have 1.4–1.65, and 1.16 on high lines lower down for 1.36–1.59 by tomography, or some 1.3 by the spectra of the west limb on
  2 July 2019. It is dim: two fifths of the Sun's emission measure, and 0.4–0.65 of the light that its electrons scatter low over the
  equator, though tomography has the Sun as thin as the star (why: below). The holes are too thin low down, 3.1–3.3·10⁷ cm⁻³ for 4.6–6.6
  by tomography. Less flux gets out than of a potential field, 0.8–0.9 of it, where the Sun has 1.4–2 times as much; and with it the
  wind is weak, 0.6–0.7·10¹² g/s for 0.9–1.3 and 2.0–2.2·10²⁷ erg/s for 3.5–5, and its torque, 0.4–0.5·10³⁰ erg for 2.3–2.9 by the open
  flux found in space (0.35 by maps), on average over two cycles. And there is no fast wind: with all its energy turned into motion it
  would have 620 km/s at most at the Earth's distance, where Ulysses met 750.
- *In 3D*, on the map itself, the belt has not come to rest. Below 45° of latitude that map has 0.6 G where its average around the axis
  has 0.15, but most of it in the remains of a few active regions, and a tenth of a gauss or less in half of the cells there. The belt
  filled with gas, swelled to 13 R in 32 hours and was opening at the longitudes with the least field when the run ended, 48 hours after
  the start. Its closed corona is hotter than that of the star that is the same around its axis, 1.5 MK at 1.35–1.5 R, but too hot low
  down, 1.67 MK on low lines for 1.09–1.55. Small-scale field in 3D takes patches on finer cells, and a rented GPU.

***Can a quiet day tell the two laws apart?*** It does not tell of which kind the law is, but it does tell that the heat is left too
low, and, with a doubt, that there is too little of it.

On the map without small-scale field the two laws lie 0.3–0.4 MK apart low down, ours the nearer one to the Sun. But that is the heat of
a network that the map does not have, in lines four times too long. With the Sun's small-scale field they are alike low down, and both
too cool there, and part higher up: at 1.35–2 R the law of the chain has 1.17–1.23 MK and the other 1.30–1.45, and along the legs of
high lines the temperature rises by 1.2 and 2.1 MK for a radius, where tomography had 2.4. At the other minimum it is the same with two
thirds of the difference, 1.13–1.17 and 1.21–1.31, and a third of it in that rise, 1.1 and 1.4. That speaks for heat left higher up, but
not for the other law alone, for ours does as much with a longer way: left within 300 Mm in place of 126, the same heat gives 1.30–1.39
MK at 1.35–2 R at the first minimum and 1.23–1.28 at the other. Steady states of single lines, worked out on eight maps with rings or
patches, ask for 200–350 Mm, though anything from some 150 Mm to no fall at all does within the spread of what was measured.

How much heat comes up the density low down tells. But what density is measured on the Sun hangs on how much iron its corona is taken to
hold. Tomography, which sees the light of iron, takes four times as much as the photosphere has, and by it the star is as dense as the
Sun. The Sun's emission measure, of which the star has two fifths, is worked out with as much iron as the photosphere has; with four
times as much it would be a quarter of that. What does not hang on iron, the light of the eclipse of 2019 and the ratios of spectral
lines, gives the Sun some 1.5 times as much gas as the star has, or more, and then the law wants up to twice the heat.

Three stars more, with more heat, part the two. With twice as much, 10⁵ erg/s a maxwell within 126 Mm, the star scatters as much light
over the equator as the Sun did at the eclipse, 7.2, 3.3 and 0.8·10⁻⁷ at 1.15, 1.25 and 1.5 R, and has nine tenths of its emission
measure, but from 1.35 to 2 R it is as cool as before, 1.21–1.22 MK. Only the longer way makes it hotter there. With both, 8·10⁴ within
300 Mm, its belt is as dense as the Sun's quiet streamers within a tenth from 1.05 to 1.3 R, it scatters 6.1, 2.8 and 0.7·10⁻⁷, and has
1.34–1.40 MK; and the other law with as much heat makes nearly the same star. (These numbers were picked after the comparison, so this
is no test of them.)

So of the two numbers of the law, both chosen on smooth maps, 126 Mm come out too short on a map with the Sun's small-scale field, and
5·10⁴ erg/s a maxwell, though right within a factor of two, is rather too small, unless the corona holds four times the iron of the
photosphere. They stay as they are until the star has such field in patches, in 3D: rings are a makeshift, and on the smooth maps of the
earlier stages larger numbers would make the corona 2.1–2.3 MK hot ([docs/architecture.md](docs/architecture.md), "The heating").

***Limits of the star*** (all of them, with what each would take: [docs/limits.md](docs/limits.md)): a map without the network and the
small bipoles of the Sun, for which rings around the axis can stand in but not in 3D; no waves that push the wind, in whose place the
heat of open lines is left higher; one temperature for electrons and protons; a sheet in the belt as thick as a cell, reconnected by the
grid; pure hydrogen; one day, from its potential field, without currents, with nothing moving below and nothing erupting.

***`config.json`, `globe`:*** `day` — of the photosphere of stage 1; `cells` — `base` (Mm, about the height of the lowest: fitted to the
shell, 8.5 gives 8.9), higher by `growth` of the way out, `colatitude`, `longitude` (a power of two; 1: only the star that is the same
all around its axis); `top`, `source` (R: the outer end; the source surface of the start); `start` — `temperature` (MK) and `density`
(cm⁻³) of the wind it begins with; `conduction` — `coefficient`, `saturation` and `stages` as for the flare (no `trac`); `heating` —
`outward` (erg s⁻¹ Mx⁻¹) up open lines, left within `open` (Mm), the lines followed anew `every` so many minutes, out to `far` of the
top, `step` of a cell at a time; `rivals` — other laws in place of `heating` of stage 2, each with a `name` and what differs, `follows`
among it: the power of the field by which what goes with the flux is left along a line (the last star in the table had `within` 300 in
place of the 126 of `heating`); `rings` — the small-scale field of `--rings`: `field` (G, on average; as much is taken off the `network`
of every law) and `width` of a ring (degrees of latitude, a whole number of them in 90); `alfven` (km/s, the largest Alfvén speed);
`hours` around the axis, `round` in 3D, `every` (hours between measures), `average` (the last hours that the page takes the means of).

***A run*** goes into `runs/<start>-globe/`: `config.json`; `history.json` (every measure of every run, and the pictures at its end);
`state-<n>.f32` (the last state of the n-th run, from which it goes on); `report.html`.

***How to use:***
```bash
npm run globe
```
```bash
npm run globe -- --rings
```
```bash
npm run globe -- --resume runs/<start>-globe
```
```bash
node src/globe-report.js runs/<start>-globe
```
```bash
npm run checks:shell
```

On the laptop the two stars that are the same around their axis take some 20 minutes, with the rings 30, and every four hours of the
star in 3D half an hour, some 6 hours for 48.

## :books: Citing, license and support

To cite the model, use [citation.cff](citation.cff) (GitHub shows it as "Cite this repository"). The code is under the MIT license
([license](license)). It is shared as is: no support is promised, and issues and pull requests may go unanswered.
