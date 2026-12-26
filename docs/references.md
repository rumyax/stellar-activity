# References

Works on modeling stellar activity to check the model against as it grows, stage by stage: what each one models and what it gives
to compare with. Collected on 2026-12-23, the works on the scheme of the core and on the rate of reconnection on 2026-12-25. Every
entry was found on arXiv or in Crossref, its title, authors and link checked there; the numbers come from the abstracts (from the
whole paper for Zhou et al. 2021, Johnston et al. 2021, Chen, Kliem & Liu 2026, Emslie et al. 2012, Vourlidas et al. 2010, Török
et al. 2004, Martí 2015 and Rembiasz et al. 2017, in part for Kazachenko et al. 2017), so read a paper before leaning on it, and
tune nothing to it: a mismatch is to be explained, on either side. Five have no abstract in those databases and are described from
general knowledge and later papers: Schrijver & Title (2001), Mackay et al. (2004), Aulanier et al. (2010), Mikić et al. (2018),
Cheung et al. (2019). The works the model is built on (Leighton 1964, van Ballegooijen et al. 2000 and the like) are cited where
they are used and not repeated here, but for those on the scheme of the core.

★ marks what to check first. "In the docs" tells whether the readme or these pages use the work already.

## Where the model stands against them

As of 2026-12-26, with the numbers of the [readme](../readme.md):

| Quantity | Model | Literature | What follows |
|---|---|---|---|
| Decay time and diffusivity of the surface field | τ = 10 yr, η = 500 km²/s | allowed: τ of 5–10 yr, preferred η of 500–800 km²/s (Petrovay & Talafha 2019) | both on the edge of the allowed range: a run with τ = 7 yr would show how much hangs on them |
| Axial dipole at the minima | 1.9 and 3.4 G; 1.6 G on the Sun in 2008 | bipoles in place of real regions make the net axial dipole 24% too strong (Yeates 2020) | may explain part of the excess: our regions are bipoles too |
| Free energy of the corona | 15% of the potential energy; 27% on 48 × 160 × 512 | 20–25% over cycle 24, a "relatively conservative" model (Yeates 2024); total over potential ≈ 1.4 in the models of one day with currents throughout the corona (Yeates et al. 2018) | the coarse grid is low, the fine one near the conservative end |
| Filament channels of the polar crowns | 48% by the hemispheric rule | the rule through the rise and the reversal, against it for ~5 years after (Yeates & Mackay 2012); ropes by the rule from resolved supergranular vortices, best where the western end of the inversion line lies nearer the pole (Chen, Xia & Chen 2024) | open; splitting the 48% by the tilt of the lines would test the second |
| Vorticity of the supergranules | 5·10⁻⁶ s⁻¹ at 30° (10⁻⁵ sin λ) | 2.5·10⁻⁶ gives the observed shares, at least 5·10⁻⁶ the rule at every latitude (Mackay et al. 2018) | consistent; weaker than theirs below 30° |
| Eruptions | 15–59 in five years, counted as bursts of power | 1561 erupting flux ropes from June 1996 to February 2014, about 7 a month, and still fewer than the ejections observed (Lowder & Yeates 2017) | several times fewer, but the counts differ in kind: count flux ropes too |
| Condensation in the arcade of Xia et al. (2012) | 72 min with TRAC on 39–156 km cells, 113 min without on 39 km | their 84 min, without TRAC; two of its three authors later wrote that those runs under-evaporated (Zhou et al. 2021) | the onset and the evaporated density settled by the check of TRAC; the mass to ~5% on one line, in the plane by the grids with TRAC agreeing |
| Threshold of the torus instability, the spots' distance in heights of the rope | thin ropes 1.35–1.375, a thick one 1.275–1.29 once settled; over 0.75 with a strong field along the rope | 1.36–1.41, 1.26–1.27; 0.572–0.576 (Chen, Kliem & Liu 2026) | within 3% without a field along the rope; with one the grid lets go what ideal MHD holds, for a sheet two cells thick reconnects by itself: such ropes need finer cells there |
| Ropes that are held | sink by 0.2 of their height within 22–52 Alfvén times, the later the finer the cells | stand for hundreds (Chen, Kliem & Liu 2026) | the grid's doing, most likely in the thin sheets at the edge of the rope and under it: before a rope may wait long for its eruption |
| The ejecta of the eruption | 3.1·10¹⁵ g, 9.0·10³⁰ erg | 1.55·10¹⁵ g, 1.96·10³⁰ erg in the geometric mean, within factors of 3 and 4.5 (Vourlidas et al. 2010) | an ejection of the stronger kind |
| Its peak acceleration | 22.8 km s⁻² over 20 s, 11.3 over 150 s | 0.02–6.8 km s⁻² (Bein et al. 2011) | over the edge: the rope starts far inside the unstable range, low, and between nothing but its own two spots, and the less the grid holds it back the harder (11.7 and 7.0 by the older scheme) |
| Its reconnected flux against its class | 4.6·10²¹ Mx, both signs, for a C1.2 | (5.4–21)·10²⁰ Mx in the flares from C1 up (Kazachenko et al. 2017) | some forty times too weak in X-rays for its flux: it reconnects at 55 G, theirs at 410–680; at twice the field four times |
| Rate of reconnection of the 2.5D flare | 0.05–0.06 B₀v_A, by the grid alone | 0.02 where a resistivity rules a sheet that tears (Loureiro et al. 2012), 0.1 or below in fast reconnection at large (Cassak, Liu & Shay 2017) | between the two, much the same on cells of 390 to 49 km, but from no physics below the cells: a resistivity that rules would settle it |

## Reviews to start from

| Work | Covers | For |
|---|---|---|
| ★ Işık, Valio, Strugarek et al. (2026), *Magnetic activity in cool stars: manifestations and relevance to exoplanets*, [arXiv:2606.31617](https://arxiv.org/abs/2606.31617) | observations and models of activity from the photosphere to the wind, forward models of what is observed, the relations between rotation and activity | stages 1–7 |
| Işık, van Saders, Reiners & Metcalfe (2023), *Scaling and evolution of stellar magnetic activity*, [arXiv:2310.09515](https://arxiv.org/abs/2310.09515) | field measurements against stellar parameters, models of the patterns of activity, the long-term evolution | stage 7 |
| Yeates, Cheung, Jiang, Petrovay & Wang (2023), *Surface flux transport on the Sun*, [arXiv:2303.01209](https://arxiv.org/abs/2303.01209) | the classical model, its parameters and its source term, and what goes beyond it | stage 1 |
| Mackay & Yeates (2012), *The Sun's global photospheric and coronal magnetic fields: observations and models*, [arXiv:1211.6545](https://arxiv.org/abs/1211.6545) | flux transport, potential and non-potential global coronae, their use for other stars | stages 1–3 |
| Keppens, Zhou & Xia (2025), *Modeling multiphase plasma in the corona: prominences and rain*, [arXiv:2510.25336](https://arxiv.org/abs/2510.25336) | models that condense prominences and rain by themselves, thermal instability, the open questions | stages 4–5 |
| Charbonneau (2020), *Dynamo models of the solar cycle*, [doi:10.1007/s41116-020-00025-6](https://doi.org/10.1007/s41116-020-00025-6) | mean-field and Babcock–Leighton dynamos, their fluctuations | stage D |
| Käpylä, Browning, Brun, Guerrero & Warnecke (2023), *Simulations of solar and stellar dynamos and their theoretical interpretation*, [arXiv:2305.16790](https://arxiv.org/abs/2305.16790) | 3D dynamos of the Sun and of stars of other masses and ages | stage D |

## Stage 0: the star

| Work | Models | Check against it | In the docs |
|---|---|---|---|
| Landin, Mendes & Vaz (2010), [arXiv:1001.2754](https://arxiv.org/abs/1001.2754) | local and global convective turnover times and Rossby numbers of rotating pre-main-sequence solar-type stars, from stellar models | our two turnover times (16.7 and 32.8 d) under their definitions, then those of the stars of stage 7 | — |
| Jao et al. (2022), [arXiv:2210.11329](https://arxiv.org/abs/2210.11329) | the masses behind one of the most cited relations of turnover time to mass, checked with Gaia: too high for G dwarfs, too low for late M dwarfs | take the turnover time from the profile of each star, not from a relation to mass or color | — |
| Gossage et al. (2024), [arXiv:2410.20000](https://arxiv.org/abs/2410.20000) | empirical turnover times from X-ray activity against MESA models; a sharp rise at 0.35–0.4 M☉, where stars become fully convective | the turnover times of our M dwarfs | — |

## Stage 1: the surface field

| Work | Models | Check against it | In the docs |
|---|---|---|---|
| ★ Petrovay & Talafha (2019), *Optimization of surface flux transport models for the solar polar magnetic field*, [arXiv:1909.06125](https://arxiv.org/abs/1909.06125) | the space of flow speed, diffusivity and decay time for an average cycle, allowed and excluded; without decay the dipole always reverses too late | our choice of the three, and variants of it | — |
| ★ Yeates (2020), *How good is the bipolar approximation of active regions for surface flux transport?*, [arXiv:2008.03203](https://arxiv.org/abs/2008.03203) | 1090 regions of cycle 24 as bipoles and as observed; the bipoles and the code are free | the dipole of our bipoles; a cycle 24 driven by these regions instead of random ones | — |
| Whitbread et al. (2017), *Parameter optimization for surface flux transport models*, [arXiv:1708.01098](https://arxiv.org/abs/1708.01098) | the best flow, diffusivity, starting field and decay for cycles 21–24, by a genetic algorithm; the flow and the starting field differ from cycle to cycle | our parameters against the best ones of each cycle | — |
| Jiang et al. (2014), *Magnetic flux transport at the solar surface*, [arXiv:1408.3186](https://arxiv.org/abs/1408.3186) | a review of the observations and models of flux transport | the polar fields and their reversals | yes |
| Caplan et al. (2025), *Open-source Flux Transport (OFT). I. HipFT*, [arXiv:2501.06377](https://arxiv.org/abs/2501.06377) | an open flux transport code with ensembles over the parameters | the same regions run through both codes | — |

## Stage 2: the corona without currents and its light

| Work | Models | Check against it | In the docs |
|---|---|---|---|
| Linker et al. (2017), *The open flux problem*, [arXiv:1708.02342](https://arxiv.org/abs/1708.02342) | potential and MHD coronae from 14 maps: those whose coronal holes match the observed ones carry less flux than the interplanetary field | our open flux and our coronal holes together, never one alone | yes |
| Rice & Yeates (2021), *Global coronal equilibria with solar wind outflow*, [arXiv:2110.01319](https://arxiv.org/abs/2110.01319) | equilibria with a wind in place of a source surface, more open flux than a potential field; open code | the open flux of stage 3 right after its start | yes |
| Shoda & Takasao (2021), *Corona and XUV emission modelling of the Sun and Sun-like stars*, [arXiv:2106.08915](https://arxiv.org/abs/2106.08915) | loops heated by turbulence from the surface up; L_X nearly ∝ unsigned flux, log L_EUV = 9.93 + 0.67 log L_X, the relation of L_X to the Rossby number | the loops of our hot corona, once their light is summed into a luminosity | — |
| Pevtsov et al. (2003), *The relationship between X-ray radiance and magnetic flux*, [doi:10.1086/378944](https://doi.org/10.1086/378944) | L_X ∝ Φ^1.15 from the quiet Sun to active dwarfs | the X-ray light of our corona against its flux through a cycle | — |
| Toriumi & Airapetian (2022), *Universal scaling laws for solar and stellar atmospheric heating*, [arXiv:2202.01232](https://arxiv.org/abs/2202.01232), and Toriumi et al. (2026), [arXiv:2608.24999](https://arxiv.org/abs/2608.24999) | the light of the Sun against its flux over a decade and more: steeper than linear in the corona, flatter in the chromosphere; G stars of 50 Myr to 4.5 Gyr on the same laws | the same, and the faculae of the chromosphere | — |

## Stage 3: the corona with currents

| Work | Models | Check against it | In the docs |
|---|---|---|---|
| ★ Yeates (2024), *The Sun's non-potential corona over solar cycle 24*, [arXiv:2405.14322](https://arxiv.org/abs/2405.14322) | magnetofriction driven by observed regions: free energy 20–25%, unsigned helicity ~10 times higher at the maximum than at the minimum, half or more of both from the shear; without helicity of their own the regions make too few eruptions, at the wrong times | each of these over our own cycle, above all the ratio of maximum to minimum | yes |
| ★ Chen, Xia & Chen (2024), *Formation of polar crown filaments magnetic fields by supergranular helicity injection*, [arXiv:2403.12497](https://arxiv.org/abs/2403.12497) | magnetofriction near the pole with the vortices of single supergranules: ropes by the hemispheric rule, best on lines whose western end is nearer the pole; flows bending the lines into S and Z shapes help | the polar crowns, split by the tilt of their lines; our averaged condensation against resolved cells | — |
| Chen, Xia & Chen (2026), *The spontaneous genesis of solar prominence structures driven by supergranulation*, [arXiv:2511.13252](https://arxiv.org/abs/2511.13252) | the spine, feet and voids of a prominence from resolved supergranules | the shapes of our dips and filaments | — |
| Yeates & Mackay (2012), *Chirality of high-latitude filaments over solar cycle 23*, [arXiv:1206.2327](https://arxiv.org/abs/1206.2327) | 15 years driven by observed regions; helicity carried from active latitudes against the shear in place | the polar crowns through the phases of the cycle | yes |
| Mackay, DeVore, Antiochos & Yeates (2018), *Magnetic helicity condensation and the solar cycle*, [doi:10.3847/1538-4357/aaec7c](https://doi.org/10.3847/1538-4357/aaec7c) | the averaged condensation in rising and declining phases, the vorticity it needs | the shares of the two chiralities and their profile over latitude | yes |
| Knizhnik, Antiochos & DeVore (2015), *Filament channel formation via magnetic helicity condensation*, [arXiv:1411.5396](https://arxiv.org/abs/1411.5396) | the same process in 3D MHD: shear gathers at the inversion line and, in the opposite sense, at a coronal hole | the sense of our averaged term at both places | — |
| Yeates et al. (2018), *Global non-potential magnetic models of the solar corona during the March 2015 eclipse*, [arXiv:1808.00785](https://arxiv.org/abs/1808.00785) | seven models of the same day side by side: static extrapolations get the active regions, evolving ones the filament channels | the ratio of total to potential energy (≈ 1.4) and where the currents sit | — |
| Yeates (2014), *Coronal magnetic field evolution from 1996 to 2012*, [arXiv:1304.0609](https://arxiv.org/abs/1304.0609) | flux ropes and their ejections by latitude and time over cycle 23 | the same diagram of ours | yes |
| Lowder & Yeates (2017), *Magnetic flux rope identification and characterization*, [arXiv:1708.04522](https://arxiv.org/abs/1708.04522) | a detector of flux ropes by field-line helicity (open code); erupting ropes carry 2.7·10⁴³ Mx² and 4·10²¹ Mx on average, the others 4·10⁴² Mx² and 7·10²⁰ Mx | our ropes counted the same way | — |
| Bhowmik & Yeates (2021), *Two classes of eruptive events during solar minimum*, [arXiv:2107.01941](https://arxiv.org/abs/2107.01941) | low ropes that erupt and overlying arcades that blow out | which of the two our bursts of the minimum are | — |
| Rice & Yeates (2023), *Eruptivity criteria for solar coronal flux ropes in MHD and magnetofrictional models*, [arXiv:2308.13807](https://arxiv.org/abs/2308.13807) | hundreds of sheared arcades in both; the best predictor of an eruption is the axial current squared over the relative helicity | a sign of eruptions here, and the moment to hand over to MHD in stage 6 | — |
| Yeates & Bhowmik (2022), *Automated driving for global nonpotential simulations of the solar corona*, [doi:10.3847/1538-4357/ac7de4](https://doi.org/10.3847/1538-4357/ac7de4) | regions of any shape emerging with a twist from observations; the sign and strength of the twist set the non-potentiality | our quarter turn, 80% by the rule, against the scatter they observe | — |
| Yeates & Hornig (2016), *The global distribution of magnetic helicity in the solar corona*, [arXiv:1606.06863](https://arxiv.org/abs/1606.06863) | field-line helicity: gathered in ropes, leaving steadily on open lines and in bursts at eruptions | a budget of helicity for our corona | — |

## Stage 4: the thermodynamics along field lines

| Work | Models | Check against it | In the docs |
|---|---|---|---|
| ★ Johnston et al. (2019), *The effects of numerical resolution, heating timescales and background heating on thermal non-equilibrium in coronal loops*, [arXiv:1904.07287](https://arxiv.org/abs/1904.07287) | cycles of evaporation and condensation in a loop of 180 Mm: they need cells under 2 km without a cure like TRAC, and a background heating low enough | the periods of our cycles; how low the background must be on our lines | yes |
| Luna, Karpen & DeVore (2012), *Formation and evolution of a multi-threaded prominence*, [arXiv:1201.3559](https://arxiv.org/abs/1201.3559) | many 1D lines through a sheared double arcade: threads in the dips and falling blobs | the shares, masses and speeds of threads and blobs | yes |
| Huang et al. (2021), *A unified model of solar prominence formation*, [arXiv:2104.13546](https://arxiv.org/abs/2104.13546) | heating in the upper chromosphere evaporates and condenses, in the lower chromosphere it throws cold plasma up | what our threads do when the heating moves down | — |
| Jerčić & Keppens (2023), *Dynamic formation of multi-threaded prominences in arcade configurations*, [arXiv:2212.08537](https://arxiv.org/abs/2212.08537) | random pulses of heating at the feet: stronger ones condense sooner and into heavier prominences | a variant with random heating | — |
| Xia & Keppens (2016), *Formation and plasma circulation of solar prominences*, [arXiv:1603.05397](https://arxiv.org/abs/1603.05397) | a 3D prominence in a flux rope, fed by evaporation and draining all the time | the balance of condensation and drainage | — |
| Zhou et al. (2024), *Frozen-field modeling of coronal condensations with MPI-AMRVAC II*, [arXiv:2411.16415](https://arxiv.org/abs/2411.16415) | hydrodynamics along a fixed 3D field with TRAC, a whole prominence in a rope | our lines through the same kind of field; a way to 3D without the full MHD | — |

## Stage 5: flares, prominences and eruptions in boxes

| Work | Models | Check against it | In the docs |
|---|---|---|---|
| Ruan, Xia & Keppens (2020), *A fully self-consistent model for solar flares*, [arXiv:2005.08578](https://arxiv.org/abs/2005.08578) | the standard flare in 2.5D with electron beams | our 2.5D flare | yes |
| Druett, Ruan & Keppens (2024), *Exploring self-consistent 2.5D flare simulations with MPI-AMRVAC*, [doi:10.1051/0004-6361/202347600](https://doi.org/10.1051/0004-6361/202347600) | fields of 20 to 65 G give flares from B1.5 to M2.3, evaporation driven by conduction and the outflow | our flare at other field strengths: its class against B | yes |
| Druett, Ruan & Keppens (2023), *Chromospheric evaporation by particle beams in multi-dimensional flare models*, [arXiv:2310.11226](https://arxiv.org/abs/2310.11226) | beams more than double the flux of kinetic energy and add half to the upward mass; an anomalous resistivity that no longer falls off with the distance from the trigger's height | what our flare lacks without beams; our resistivity still falls off so | yes |
| Loureiro et al. (2012), *Magnetic reconnection and stochastic plasmoid chains in high-Lundquist-number plasmas*, [arXiv:1108.4040](https://arxiv.org/abs/1108.4040) | a sheet that tears into plasmoids reconnects at about 0.02 whatever its resistivity, for Lundquist numbers from well over 10⁴ to 10⁷ | the rate of our flare, once a resistivity rules it | yes |
| Cassak, Liu & Shay (2017), *A Review of the 0.1 Reconnection Rate Problem*, [arXiv:1708.03449](https://arxiv.org/abs/1708.03449) | fast reconnection, observed and computed, goes at 0.1 or below | the same | yes |
| Ruan, Yan & Keppens (2023), *MHD turbulence formation in solar flares*, [arXiv:2210.09856](https://arxiv.org/abs/2210.09856) | a 3D flare: turbulence over 200 km/s near the termination shock, 10 km/s low down | the flare, once it is 3D | — |
| Cheung et al. (2019), *A comprehensive three-dimensional radiative magnetohydrodynamic simulation of a solar flare*, [doi:10.1038/s41550-018-0629-3](https://doi.org/10.1038/s41550-018-0629-3) | a flare from the convection zone to the corona with radiative transfer | the light curves and spectra of a 3D flare | — |
| Rempel & Chintzoglou (2026), *Data-inspired simulation of AR 11158*, [arXiv:2606.25382](https://arxiv.org/abs/2606.25382) | a region that stores over 4·10³² erg and releases ~2·10³² in an X flare as its rope passes a decay index of 1.5; short flares | the energy budget and the onset of 5g | — |
| Namekata et al. (2017), *Validation of a scaling law for the coronal magnetic field strengths and loop lengths of solar and stellar flares*, [arXiv:1610.09811](https://arxiv.org/abs/1610.09811) | B and L of a flare from its peak emission measure and temperature (the law of Shibata & Yokoyama 2002) | the B and L the law reads from our flare against those we put in | — |
| Zhou, Ruan, Xia & Keppens (2021), *Transition region adaptive conduction (TRAC) in multidimensional magnetohydrodynamic simulations*, [arXiv:2102.07549](https://arxiv.org/abs/2102.07549) | a 2D prominence with TRAC; without it no condensation in 2D even with ~10 km cells, though in 1D 37 km were enough | our arcade condenses without TRAC on 39 km in 2.5D too, 9 min after its line; the same on finer cells would settle their open question | yes |
| ★ Johnston et al. (2021), *A fast multi-dimensional MHD formulation of the TRAC method*, [arXiv:2106.03989](https://arxiv.org/abs/2106.03989) | TRAC with a cutoff local to each cell, no field lines to trace | our TRAC in 3D is theirs; against ours along the lines in half a loop: within 10% on cells of up to 400 km, twice too dense on 800 km | yes |
| ★ Chen, Kliem & Liu (2026), *Parametric study of the torus instability threshold*, [arXiv:2608.10208](https://arxiv.org/abs/2608.10208) | the rope of Titov & Démoulin: the critical decay index 1–1.5 without a field along the rope, up to ~2.5 with one | where our rope lets go, for the same ropes, and how it moves before that | yes |
| Emslie et al. (2012), *Global energetics of thirty-eight large solar eruptive events*, [arXiv:1209.2654](https://arxiv.org/abs/1209.2654) | the energies of 38 events: some 30% of the free energy of the region is released, about four fifths of that with the ejecta, mostly as their motion | where the energy of our eruption goes | yes |
| Kazachenko et al. (2017), *A database of flare ribbon properties from Solar Dynamics Observatory I: reconnection flux*, [arXiv:1704.05097](https://arxiv.org/abs/1704.05097) | 3137 flares from C1 up, nine in ten of them C: the flux under the ribbons, both signs, (5.4–21)·10²⁰ Mx in the middle three fifths (Table 3 prints 10²¹, against its own areas, fields and shares of the region's flux, 1.3–5.1%), 1.16·10²² in an X2.2; the soft X-ray peak ∝ Φ^1.5 | the reconnected flux against the class of our flare | yes |
| Ravishankar, Michałek & Yashiro (2020), *Kinematics of coronal mass ejections in the LASCO field of view*, [arXiv:2010.02682](https://arxiv.org/abs/2010.02682) | 28 894 ejections: their first acceleration 57 m s⁻² in the median, 295 for those over 900 km/s; they quote 2.8–4464, in the median 170, of Zhang & Dere (2006) for 50 followed from 1.1 R up | the acceleration and the speed of our rope | yes |
| Bein et al. (2011), *Impulsive acceleration of coronal mass ejections: I. Statistics and CME source region characteristics*, [arXiv:1108.0561](https://arxiv.org/abs/1108.0561) | 95 ejections followed from the low corona: peak accelerations of 0.02–6.8 km s⁻², the higher the shorter they last and the lower and more compact the source | the peak acceleration of our rope | yes |
| Vourlidas et al. (2010), *Comprehensive analysis of coronal mass ejection mass and energy properties over a full solar cycle*, [arXiv:1008.3737](https://arxiv.org/abs/1008.3737) | the ejections of 1996–2009 in LASCO: a mass of 1.55·10¹⁵ g and a kinetic energy of 1.96·10³⁰ erg in the geometric mean, spread by factors of 3 and 4.5 either way | the mass and the energy of our ejecta | yes |
| Török, Kliem & Titov (2004), *Ideal kink instability of a magnetic loop equilibrium*, [arXiv:astro-ph/0311198](https://arxiv.org/abs/astro-ph/0311198) | the rope of Titov & Démoulin leaves an unstable balance downward by the errors of the grid, upward after a small push | which way our settled ropes go | yes |
| Török & Kliem (2005), *Confined and ejective eruptions of kink-unstable flux ropes*, [arXiv:astro-ph/0507662](https://arxiv.org/abs/astro-ph/0507662) | the same rope kinks and stops, or flies off, as the field above falls slowly or fast | both outcomes from one rope | — |
| Kliem & Török (2006), *Torus instability*, [arXiv:physics/0605217](https://arxiv.org/abs/physics/0605217), and Démoulin & Aulanier (2010), [arXiv:1006.1785](https://arxiv.org/abs/1006.1785) | the theory of the threshold, and why loss of equilibrium is the same thing | the growth of our eruption at its start | — |
| Aulanier, Török, Démoulin & DeLuca (2010), *Formation of torus-unstable flux ropes and electric currents in erupting sigmoids*, [doi:10.1088/0004-637X/708/1/314](https://doi.org/10.1088/0004-637X/708/1/314) | a rope built by flux cancellation until it becomes torus unstable | a start that builds its own rope | — |
| Titov et al. (2018), *Regularized Biot–Savart laws for modeling magnetic flux ropes*, [arXiv:1712.06708](https://arxiv.org/abs/1712.06708) | a rope along an axis of any shape in a given field | putting ropes into the corona of stage 3 | — |
| Jiang et al. (2021), *A fundamental mechanism of solar eruption initiation*, [arXiv:2107.08204](https://arxiv.org/abs/2107.08204) | a sheared bipole erupts by reconnection alone, no rope beforehand | the other way to start 5g | — |
| Liu et al. (2026), *Effects of the background magnetic field on flux rope eruptions*, [arXiv:2606.19546](https://arxiv.org/abs/2606.19546) | one region under three backgrounds: two ejections and a confined flare | the same choice of backgrounds | — |
| Fan (2018), *MHD simulation of prominence eruption*, [arXiv:1806.06305](https://arxiv.org/abs/1806.06305), and Xing et al. (2025), [arXiv:2504.14876](https://arxiv.org/abs/2504.14876) | the weight of a prominence holds a rope down until it drains; the draining starts the slow rise | an eruption with the prominence of 5f in the rope | — |
| Sen et al. (2024), *From eruption to post-flare rain: a 2.5D MHD model*, [arXiv:2405.10688](https://arxiv.org/abs/2405.10688) | erupting ropes, then rain condensing in the loops of the flare, 33 km cells | our 2.5D flare run on until its loops cool | — |

The scheme of the core:

| Work | Gives | Check against it | In the docs |
|---|---|---|---|
| ★ Rembiasz et al. (2017), *On the measurements of numerical viscosity and resistivity in Eulerian MHD codes*, [arXiv:1611.05858](https://arxiv.org/abs/1611.05858) | what a code smears as a viscosity and a resistivity N V L (h/L)^r: N = 42 ± 3, r = 4.95 for Alfvén waves by MP5 with HLLD, 14 and 3.05 for sound waves by lines; below the fifth order they could hardly keep a magnetic field in balance | ours: 37 and 4.90 by quartics on 8–32 cells a wave, 20 and 3.10 by lines on 16–64 | yes |
| Suresh & Huynh (1997), *Accurate monotonicity-preserving schemes with Runge–Kutta time stepping*, [doi:10.1006/jcph.1997.5745](https://doi.org/10.1006/jcph.1997.5745) | MP5, the limiter of the states on the faces | ours, but for two factors: 2 instead of 4 between the second differences, 1.86 instead of 4 for how far the density and the pressure may go beyond the cell (architecture.md) | yes |
| Fjordholm, Mishra & Tadmor (2013), *ENO reconstruction and ENO interpolation are stable*, [arXiv:1112.1131](https://arxiv.org/abs/1112.1131) | the jump between the two sides of a face has the sign of the difference between the cells in ENO at any order, not in WENO nor in lines but those of minmod | ours is made so for the field: without it the edge of a rope takes heat from the gas | yes |
| Mignone & Del Zanna (2021), *Systematic construction of upwind constrained transport schemes for MHD*, [arXiv:2004.10542](https://arxiv.org/abs/2004.10542) | ways to the EMFs on the edges side by side: with HLLD and MP5 theirs smears a little less than that of Gardiner & Stone | tried in our core: hardly a difference | yes |
| Lemaster & Stone (2009), *Dissipation and heating in supersonic hydrodynamic and MHD turbulence*, [doi:10.1088/0004-637X/691/2/1092](https://doi.org/10.1088/0004-637X/691/2/1092), and Stone et al. (2024), *AthenaK*, [arXiv:2409.16053](https://arxiv.org/abs/2409.16053) | first-order fluxes around a cell that would come out negative; the speeds of a code on GPUs | ours, for a cell that would lose three quarters of its mass or of its pressure | yes |
| Martí (2015), *On the correction of conserved variables for numerical RMHD with staggered constrained transport*, [arXiv:1501.02697](https://arxiv.org/abs/1501.02697) | why the energy of the field by the fluxes and by the EMFs on the edges must agree once the magnetic pressure passes a hundred times the gas's, and the corrections cell by cell in use since Balsara & Spicer (1999) | ours mends the flux instead, so that the total energy stays conserved | yes |
| Berta et al. (2024), *A 4th-order accurate finite volume method for ideal classical and special relativistic MHD based on pointwise reconstructions*, [arXiv:2310.11831](https://arxiv.org/abs/2310.11831) | the fourth order in every direction, from point values, with a fallback at discontinuities | the way on, should the errors of the second order across the axes ever matter | — |

## Stage 6: the global dynamic corona

| Work | Models | Check against it | In the docs |
|---|---|---|---|
| ★ Török et al. (2018), *Sun-to-Earth MHD simulation of the 14 July 2000 "Bastille Day" eruption*, [arXiv:1801.05903](https://arxiv.org/abs/1801.05903) | a stable rope put into a global corona and set off by flows: over 10³³ erg in minutes, a CME at ~1500 km/s | the same recipe with our rope and our corona | — |
| Kliem et al. (2025), *Magnetic decay index profile and coronal mass ejection speed*, [arXiv:2510.11889](https://arxiv.org/abs/2510.11889) | the speed of the fastest ejections against how steeply the decay index rises (correlation 0.81) | the speeds of our eruptions from different regions | — |
| Mikić et al. (2018), *Predicting the corona for the 21 August 2017 total solar eclipse*, [doi:10.1038/s41550-018-0562-5](https://doi.org/10.1038/s41550-018-0562-5) | a global corona with its energy balance, predicted before an eclipse | our views of the limb | — |
| van der Holst et al. (2014), *Alfvén Wave Solar Model (AWSoM): coronal heating*, [arXiv:1311.4093](https://arxiv.org/abs/1311.4093), and Sachdeva et al. (2019), [arXiv:1910.08110](https://arxiv.org/abs/1910.08110) | a global corona and wind heated by waves, checked against EUV images, densities and the wind at 1 AU | which observables a global model has to meet | — |

## Stage 7: other stars

Activity from the surface up:

| Work | Models | Check against it | In the docs |
|---|---|---|---|
| ★ Farrish et al. (2021), *Modeling stellar activity-rotation relations in unsaturated cool stars*, [doi:10.3847/1538-4357/ac05c7](https://doi.org/10.3847/1538-4357/ac05c7) | the Sun's flux transport scaled to other stars gives the observed L_X/L_bol against the Rossby number for Ro/Ro☉ of 0.1–1.2, and the cycles its spread | the nearest thing to our chain: the first result to reproduce | — |
| ★ Işık, Solanki, Krivova & Shapiro (2018), *Forward modelling of brightness variations in Sun-like stars I*, [arXiv:1810.06728](https://arxiv.org/abs/1810.06728) | thin flux tubes, then flux transport, at 1–8 times the solar rotation: an empty band up to ±20° around the equator, polar spots at 8 times, spots over 0.4% of the surface on the Sun, 3% at 4 and 20% at 8 times | the latitudes of our regions and the spots they leave | — |
| Nèmec et al. (2023), *Forward modelling of brightness variations in Sun-like stars II*, [arXiv:2303.03040](https://arxiv.org/abs/2303.03040) | light curves of those stars against Kepler: regions must nest more than on the Sun | the light curves of our turning stars | — |
| Nèmec et al. (2022), *Faculae cancel out on the surfaces of active Suns*, [arXiv:2207.06816](https://arxiv.org/abs/2207.06816) | the area of spots grows faster with activity than that of faculae | our spots and faculae when the emergence is scaled up | — |
| Işık, Schmitt & Schüssler (2011), *Magnetic flux generation and transport in cool stars*, [arXiv:1102.0569](https://arxiv.org/abs/1102.0569) | a dynamo, rising tubes and flux transport together; at two days the tubes come out far poleward of the dynamo's waves | the same, should stage D come | — |
| Schrijver & Title (2001), *On the formation of polar spots in Sun-like stars*, [doi:10.1086/320237](https://doi.org/10.1086/320237), Mackay et al. (2004), *Polar caps on active stars*, [doi:10.1111/j.1365-2966.2004.08233.x](https://doi.org/10.1111/j.1365-2966.2004.08233.x), and Holzwarth, Mackay & Jardine (2006), [arXiv:astro-ph/0604102](https://arxiv.org/abs/astro-ph/0604102) | polar caps from more emergence: of one polarity ringed by the other at first; mixed ones, as on AB Dor, need emergence up to 70° and a meridional flow of ~100 m/s, or tubes the flow carries poleward on their way up | the polar caps of our fast rotators | — |
| Sowmya et al. (2021), *Modeling stellar Ca II H & K emission variations I*, [arXiv:2103.13893](https://arxiv.org/abs/2103.13893) | the S-index of a Sun seen at any inclination | the chromosphere of our views, seen from other angles | — |

Coronae and winds:

| Work | Models | Check against it | In the docs |
|---|---|---|---|
| ★ Gibb, Mackay, Jardine & Yeates (2016), *Stellar coronal response to differential rotation and flux emergence*, [arXiv:1603.03419](https://arxiv.org/abs/1603.03419) | magnetofriction over a range of emergence and shear: more emergence raises the open flux, free energy, heating and eruptions the most; stronger shear opens the corona further and takes it further from potential | stage 3 with the emergence and the shear of other stars | — |
| Gibb, Jardine & Mackay (2014), *Stellar differential rotation and coronal time-scales*, [arXiv:1407.3388](https://arxiv.org/abs/1407.3388) | the time to form a rope goes as the geometric mean of the lap time and the diffusion time, its life as the lap time: under two days beyond 8 times the solar shear | the life of our filaments on fast rotators | — |
| Lehmann et al. (2017), [arXiv:1610.08314](https://arxiv.org/abs/1610.08314), (2018), [arXiv:1805.04420](https://arxiv.org/abs/1805.04420), and (2019), *Observing the simulations*, [arXiv:1811.03703](https://arxiv.org/abs/1811.03703) | magnetofrictional stars seen as Zeeman–Doppler imaging sees them: the large-scale field matches solar-like stars (not M dwarfs), the maps recover about a tenth of the energy | our stars through the same filter before any comparison with observed maps | — |
| ★ Chen, Alvarado-Gómez et al. (2025), *High-resolution modelling of coronae and winds in solar-type stars I*, [arXiv:2510.12969](https://arxiv.org/abs/2510.12969), and (2026) *II*, [arXiv:2609.28067](https://arxiv.org/abs/2609.28067) | global MHD at 1–23 times the solar rotation: coronae at ~10 MK, L_X ∝ ⟨\|B\|⟩^1.75, the mass loss ∝ F_X^0.67 | the X-ray light of our stars against their field; a target for stage 6 on other stars | — |
| Johnstone & Güdel (2015), *The coronal temperatures of low-mass main-sequence stars*, [arXiv:1505.00643](https://arxiv.org/abs/1505.00643) | T = 0.11 F_X^0.26 (MK, erg s⁻¹ cm⁻²) for all of them | the temperatures of our coronae | — |
| Evensberget et al. (2023), *The winds of young Solar-type stars*, [arXiv:2305.17427](https://arxiv.org/abs/2305.17427) | 30 stars mapped by Zeeman–Doppler imaging: the mass loss ∝ Φ^0.9±0.1, the torque ∝ P⁻¹ Φ^1.3±0.2 | the wind of stage 6 on other stars | — |
| See et al. (2018), *The open flux evolution of a solar-mass star on the main sequence*, [arXiv:1711.03904](https://arxiv.org/abs/1711.03904) | open flux of potential coronae over observed maps against rotation | our open flux as the Sun spins down | — |

Rotation, field and activity as observed, the targets of all of these:

| Work | Gives | Check against it | In the docs |
|---|---|---|---|
| ★ Wright et al. (2011), *The stellar activity–rotation relationship and the evolution of stellar dynamos*, [arXiv:1109.4634](https://arxiv.org/abs/1109.4634), and Wright et al. (2018), [arXiv:1807.03304](https://arxiv.org/abs/1807.03304) | L_X/L_bol ∝ Ro^−2.70±0.13 below saturation for 824 stars; the same for fully convective M dwarfs | the light of our stars against their Rossby number | — |
| Reiners et al. (2022), *Magnetism, rotation, and nonthermal emission in cool stars*, [arXiv:2204.00342](https://arxiv.org/abs/2204.00342) | the mean field of 292 M dwarfs against the Rossby number; X-rays, Hα and Ca II against flux | the flux our emergence gives other stars | — |
| Vidotto et al. (2014), *Stellar magnetism: empirical trends with age and rotation*, [arXiv:1404.2733](https://arxiv.org/abs/1404.2733) | the large-scale field ∝ t^−0.655±0.045 | our dipoles against age, filtered as Lehmann et al. do | — |
| Kochukhov (2021), *Magnetic fields of M dwarfs*, [arXiv:2011.01781](https://arxiv.org/abs/2011.01781) | a review of the fields and geometries of M dwarfs | M dwarfs, which solar-like models do not match | — |
| Namekata et al. (2023), *Reconstructing the XUV spectra of active Sun-like stars*, [doi:10.3847/1538-4357/acbe38](https://doi.org/10.3847/1538-4357/acbe38) | X-ray and EUV spectra from the unsigned flux, right within a factor of ten for EK Dra, π¹ UMa and κ¹ Cet | the light of our young Sun | — |

Prominences of fast rotators:

| Work | Models | Check against it | In the docs |
|---|---|---|---|
| Jardine & Collier Cameron (2019), *Slingshot prominences: nature's wind gauges*, [arXiv:1810.09319](https://arxiv.org/abs/1810.09319) | the mass loss from the masses and recurrence of slingshots | the mass our stars throw off | yes |
| ★ Daley-Yates & Jardine (2024), *Simulating stellar coronal rain and slingshot prominences*, [arXiv:2409.07297](https://arxiv.org/abs/2409.07297), and Daley-Yates, Jardine & Johnston (2023), *Coronal rain on a young Sun*, [arXiv:2309.04264](https://arxiv.org/abs/2309.04264) | rain alone when the corotation radius lies beyond the Alfvén radius; inside it also slingshots, thrown off every 7.5–17.5 h with ~10¹⁶ g, half the mass of the corona cold | stage 4 on fast rotators | — |
| Villarreal D'Angelo et al. (2019), *Slingshot prominence evolution for a solar-like star*, [arXiv:1902.07545](https://arxiv.org/abs/1902.07545), and Waugh et al. (2021), [arXiv:2106.05772](https://arxiv.org/abs/2106.05772) | solar-mass stars born faster than 4.6 times the solar rotation keep slingshots onto the main sequence, fast ones to ~800 Myr; on M dwarfs most of their mass is never seen in transit | when our young Sun has them | — |

Flares and ejections of other stars:

| Work | Gives | Check against it | In the docs |
|---|---|---|---|
| ★ Alvarado-Gómez et al. (2018), *Suppression of coronal mass ejections in active stars by an overlying large-scale magnetic field*, [arXiv:1806.02828](https://arxiv.org/abs/1806.02828) | a dipole of 75 G holds down eruptions as strong as the Sun's strongest; the threshold ~3·10³² erg of kinetic energy | the eruptions of our active stars: which get out | — |
| Sun, Alvarado-Gómez & Tian (2026), *How magnetic field strength affects stellar CME dynamics*, [arXiv:2607.04853](https://arxiv.org/abs/2607.04853), and Xu et al. (2024), [arXiv:2406.08194](https://arxiv.org/abs/2406.08194) | speed ∝ B and mass ∝ B^1.5 when the rope's energy grows as B²; on a young solar-type star 10¹⁶–10¹⁸ g and 10³¹–10³³ erg | the other side of the same question | — |
| Lynch et al. (2019), *Modeling a Carrington-scale stellar superflare and coronal mass ejection from κ¹ Cet*, [arXiv:1906.03189](https://arxiv.org/abs/1906.03189) | shear along the global inversion line of a young Sun stores and releases the energy of the event of 1859 | the free energy of our young Sun | — |
| ★ Vasilyev et al. (2024), *Sun-like stars produce superflares roughly once per century*, [arXiv:2412.12265](https://arxiv.org/abs/2412.12265), and Shibata et al. (2013), *Can superflares occur on our Sun?*, [arXiv:1212.1361](https://arxiv.org/abs/1212.1361) | flares over 10³⁴ erg about once a century on stars like the Sun, on the extension of the Sun's distribution; estimates of whether the Sun's dynamo could store enough for them | the largest flares our corona could store energy for | — |
| Namekata et al. (2017), *Statistical studies of solar white-light flares and comparisons with superflares on solar-type stars*, [arXiv:1710.11325](https://arxiv.org/abs/1710.11325) | the length of a flare ∝ E^0.38 on the Sun and E^0.39 on stars; ∝ E^⅓ B^−5/3 from reconnection | the length of our flares against their energy | — |
| Getman & Feigelson (2021), *X-ray super-flares from pre-main sequence stars: flare energetics and frequency*, [arXiv:2105.04768](https://arxiv.org/abs/2105.04768), and Getman et al. (2021), *Flare modeling*, [arXiv:2106.08262](https://arxiv.org/abs/2106.08262) | over 1000 flares of 10³⁴–10³⁸ erg, dN/dE ∝ E^−2; most like the long flares of the Sun that come with ejections | the flares of the youngest stars | — |
| Namekata et al. (2021), *Probable detection of an eruptive filament from a superflare on a solar-type star*, [arXiv:2112.04808](https://arxiv.org/abs/2112.04808), and (2024), *EK Draconis II*, [arXiv:2410.05523](https://arxiv.org/abs/2410.05523) | a filament of 1.1·10¹⁸ g at −510 km/s after a flare of 2·10³³ erg; the eruption of another by models | our eruptions with a prominence inside | — |

What a distant observer sees: SOAP 2.0 (Dumusque, Boisse & Santos 2014, [arXiv:1409.3594](https://arxiv.org/abs/1409.3594)) and
StarSim (Herrero et al. 2016, [arXiv:1511.06717](https://arxiv.org/abs/1511.06717)) turn spots and plages into light curves and
radial velocities; our turning disks should give the same ones.

## Stage D: the interior

| Work | Models | Check against it | In the docs |
|---|---|---|---|
| Lemerle & Charbonneau (2017), *A coupled 2×2D Babcock–Leighton solar dynamo model II*, [arXiv:1606.07375](https://arxiv.org/abs/1606.07375) | flux transport on the surface coupled to an axisymmetric dynamo that emerges its regions by itself, calibrated on cycle 21 | the design to follow: stage 1 as it is, the regions from the dynamo | — |

## Open codes to run beside ours

| Code | Compare | License |
|---|---|---|
| [HipFT](https://github.com/predsci/HipFT) (Predictive Science) | flux transport on the sphere, stage 1 | Apache-2.0 |
| [sft-historical](https://github.com/antyeates1983/sft-historical), [sharps-bmrs](https://github.com/antyeates1983/sharps-bmrs) (A. Yeates) | flux transport with observed regions; the bipoles of cycle 24 | see the repositories |
| [sunkit-magex](https://github.com/sunpy/sunkit-magex) (SunPy; pfsspy, its forerunner, is archived) | the potential field of stage 2 | see the repository |
| [outflowpy](https://github.com/oekrice/outflowpy) (O. Rice) | coronal equilibria with a wind, stage 3 | see the repository |
| [FRoDO](https://github.com/lowderchris/FRoDO) (C. Lowder) | flux ropes in our corona, counted as Lowder & Yeates (2017) count theirs | none given |
| [HYDRAD](https://github.com/rice-solar-physics/HYDRAD) (Rice University) | one field line of stage 4 or 5f; the code of Bradshaw & Cargill (2013) | MIT |
| [MPI-AMRVAC](https://github.com/amrvac/amrvac) | flares, prominences and TRAC, stage 5: the code of Xia, Ruan, Zhou, Keppens and colleagues | GPL-3.0 |
| [Athena++](https://github.com/PrincetonUniversity/athena) | the standard tests of the MHD core | BSD-3-Clause |
| [BATS-R-US](https://github.com/SWMFsoftware/BATSRUS) (University of Michigan) | a global corona heated by waves, stage 6 | see the repository |

## Observations

| Data | Check |
|---|---|
| [Polar fields](http://wso.stanford.edu/Polar.html) and the [tilt of the current sheet](http://wso.stanford.edu/Tilts.html) (Wilcox Solar Observatory, since 1976) | stages 1 and 2 |
| [Synoptic magnetograms](http://hmi.stanford.edu/data/synoptic.html) of HMI (since 2010) and MDI | the field of a real Sun for stages 1–3 |
| [Sunspot areas](http://solarcyclescience.com/activeregions.html) (Greenwich and USAF/NOAA, since 1874) and the [sunspot number](https://www.sidc.be/SILSO/datafiles) (SILSO) | the cycle of stage 1 |
| [Coronal mass ejections](https://cdaw.gsfc.nasa.gov/CME_list/) seen by LASCO since 1996 | the rate and speeds of eruptions, stages 3 and 6 |
