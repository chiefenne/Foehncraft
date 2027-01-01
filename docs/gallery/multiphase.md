# Two fluids (volume of fluid)

Part of the [Example gallery](../gallery.md): two immiscible fluids such as water and air, separated by a sharp interface that moves with the flow (L3, volume of fluid). The volume fraction α of the first fluid is advected by THINC (default), CICSAM or upwind. Gravity and surface tension act as balanced face forces, and the pressure rows enforce the continuity of the volume. With the energy equation the liquid can evaporate and the vapour condense at the interface (MP2). Dispersed bubbles smaller than the cells take the two-fluid (Euler–Euler) model instead, with a momentum equation per phase (MP3), and boil off heated walls (MP4).

| # | Example | Stage | Feature |
|---|---|---|---|
| 317 | [A water column collapses in air, against Martin & Moyce](#vof-dam-break) | MP1 | `[vof]`, `[[vof.phase]]`, `[[vof.region]]`, `scheme = "thinc"`, `surface_tension`, `vof.csv` |
| 358 | [Water evaporates and a vapour film boils, against exact solutions and Berenson](#vof-phase-change) | MP2 | `[energy]` with two phases, `[vof.phase_change]`, `phase_change_rate`, `examples/meshes/sphere_sector.py` |
| 368 | [Bubbly up-flow in a pipe with the two-fluid model, against Wang et al. (1987)](#two-fluid-pipe) | MP3 | `[two_fluid]`, `[two_fluid.gas]`, `[two_fluid.inflow.<boundary>]`, `volume_fraction`, `gas_velocity_x/y/z`, line columns `alpha_gas` |
| 373 | [Subcooled boiling in a heated tube, against Bartolomei et al. (1982)](#wall-boiling) | MP4 | `[two_fluid.boiling]`, `heat_flux`, `liquid_temperature`, `vapour_temperature`, `vapour_generation`, `two_fluid.csv` heat columns |
| 375 | [Several dispersed phases in the two-fluid model: gas, oil, two bubble sizes, air and steam](#n-phase-two-fluid) | MP5 | `[[two_fluid.phase]]`, `[two_fluid.phase.inflow.<boundary>]`, `alpha_<name>`, `<name>_velocity_x/y/z`, `alpha_sum_error`, `sum_clipped` |
| 375a | [Numerics base of the two-fluid model: fractions that keep the sum 1, virtual mass, restart](#two-fluid-numerics-base) | MP5a | `transport`, `virtual_mass`, `--restart`, `alpha_sum_error`, `two-fluid seconds` |
| 375b | [Blending of the continuous phase: packed steam carries water drops, oil and water separate](#two-fluid-blending) | MP5e | `[two_fluid.blending]`, `liquid_diameter`, `continuous_start`, `continuous_full`, `liquid_continuous_share`, `liquid_dispersed_volume` |
| 375c | [Turbulence of the phases: the bubbles stir the water, the air has its own k, against Wang et al.](#two-fluid-phase-turbulence) | MP5b | `[two_fluid.turbulence]`, `bubble_induced`, `dispersed`, `added_mass`, `bubble_turbulence_source`, `k_<phase>`, `nu_t_<phase>` |
| 407b | [Heat of every phase: gas that expands as it rises, superheated water that flashes](#two-fluid-energy) | MP5c | `[two_fluid.energy]`, `[two_fluid.energy.phase.<name>]`, `density = "ideal-gas"`, `"if97"`, `phase_change`, `<phase>_temperature`, `<phase>_density`, `heat_imbalance_relative` |
| 407c | [Cavitation: bubbles that grow at the Rayleigh–Plesset speed, a slot orifice that chokes](#two-fluid-cavitation) | CV1 | `[two_fluid.cavitation]`, `vapour_pressure`, `nuclei_density`, `nucleus_diameter`, `maximum_diameter`, `vapour_fraction`, `bubble_number`, `bubble_diameter`, `pressure_above_vapour`, `cavitation.csv` |
| 407m | [Cavitation in a venturi: a vapour sheet behind the throat, against X-ray void fractions](#two-fluid-cavitation-venturi) | CV2 | `[two_fluid.cavitation] vapour_max`, `[two_fluid.blending]`, `density = "if97"` (saturated vapour in the bubbles), `examples/studies/venturi_delft/compare.py`, `tools.plot.two_fluid venturi` |
| 407n | [Cavitation in liquid nitrogen on Hord's ogive, dense vapour clouds that keep running, the bubbly shock of the venturi](#two-fluid-cavitation-cryogen) | CV2b | `vapour_pressure = { liquid = "nitrogen" }`, `"parahydrogen"`, `density = "saturated"`, `[two_fluid.blending] liquid_diameter`, `examples/meshes/hord_ogive.py`, `examples/studies/hord_ogive/compare.py`, `tools.plot.two_fluid ogive` |
| 454 | [Thermal cavitation in liquid hydrogen and nitrogen on Hord's ogive](#two-fluid-cavitation-thermal) | CV3 | `two_fluid_cavitation_hord_ogive_hydrogen.toml`, `[[schedule]] set = { solver.momentum.relaxation = 0.85 }` at the sheet onset, `compare.py --run 349B`, `tools.plot.two_fluid ogive ... RUN`, `two_fluid_cavitation.py --cryogens` |
| 470 | [Plumes across a periodic pair: the Rayleigh-Taylor instability, stopped and continued](#vof-rayleigh-taylor) | LM2 (part) | `[vof]` with `type = "periodic"`, `run.restart`, VOF004 |
| 472 | [A water column collapses in the corner of a tank, in 3D on four ranks](#vof-ranks) | LM2 (part), W7 | `[vof]` and `[gravity]` with `rank_count` |
| 479 | [A piston drives a solitary wave onto a beach](#vof-wave-maker) | L3, D91 | `[vof]` with `[mesh_motion]` |
| 480 | [A hydraulic jump: a fast sheet of water becomes slow and deep](#vof-hydraulic-jump) | LM6 | `[vof]` with `[turbulence]`, `interface_damping` |
| 481 | [A drop on a wall that water wets and on one that repels it](#vof-drop-impact) | L3 | `[vof.contact_angle]`, `wedge` |
| 482 | [Water runs against a cylinder that is cut out of the mesh](#vof-cylinder-impact) | L3, L13 | `[vof]` with `[immersed] method = "cut"` |
| 483 | [Dyed water collapses into clear water](#vof-dye) | L3 | `[scalars.<name>]` with `[vof]`, `[vof.scalar_diffusivity]` |
| 484 | [Oil and water in a vessel with three stirrers](#vof-oil-water) | L3, D182 | `[vof]` with `[[sliding]]` and `[[mrf]]` |
| 492 | [Bubbles in a pipe without a false swirl](#two-fluid-closed-faces) | MP3 | `[two_fluid]` with `type = "wedge"` |
| 502 | [Cavitation in injector nozzles, handed over to the spray](#injector-nozzle-handover) | CV4 | `[[output.nozzle]]`, `nozzle.json`, `nozzle.csv`, `nozzle_file`, `nozzle_name`, `rate_shape`, `examples/meshes/injector_nozzle.py`, `examples/studies/injector_nozzles/compare.py`, `tools.plot.nozzle` |
| 526 | [Layers at rest stay at rest, and a water surface sloshes at the right period](#two-fluid-face-force) | D555 | `[two_fluid] pressure_force = "face"`, `initial = "<expression>"`, `tools.plot.two_fluid layers`, `sloshing` |
| 558 | [The nuclei decide which water cavitates](#cavitation-nuclei) | CV7 | `[nuclei]`, `[nuclei.hybrid]`, `nuclei.csv`, `nuclei/parcels_*.vtkhdf`, `tools.plot.nuclei` |
| 554 | [Where a cavitating flow erodes its walls](#cavitation-erosion) | CV6 | `[two_fluid.cavitation.erosion]`, `erosion.csv`, `erosion_<wall>.csv`, `examples/meshes/radial_nozzle.py`, `examples/studies/radial_nozzle/compare.py`, `tools.plot.erosion` |
| 551 | [Bubbles in a rotating zone: a stirred vessel with air, and one blade in place of all](#two-fluid-rotating-zone) | CV5 (part), MP5f | `[[mrf]]` and `type = "periodic"` with `[two_fluid]`, `rotation_angle` in time and with `k-omega-sst`, `examples/studies/mixer/aerated.toml`, `tools.plot.aerated` |
| 561 | [A propeller that cavitates](#cavitating-propeller) | CV5 | `[[mrf]]` with `[two_fluid.cavitation]`, `--restart` of a steady run, `examples/studies/pptc_propeller/`, `examples/meshes/pptc_propeller.py`, `tools.plot.propeller` |

---

<a id="vof-dam-break"></a>
## 317. A water column collapses in air, against Martin & Moyce

<img src="../figures/gallery/vof_dam_break.png" alt="Left: four snapshots of the volume fraction of water in a tank 0.6 m long and 0.16 m high. At t = 0.05 s the column, 57 mm wide and 114 mm high at the left wall, starts to collapse. At t = 0.125 s it is a wedge reaching 0.17 m. At t = 0.225 s and t = 0.3 s it is a thin layer reaching 0.34 m and 0.48 m. Right: the surge front Z = z/a against T = t√(2g/a) on two meshes, a/16 and a/32, whose curves lie on top of each other, with the measured points of Martin & Moyce 1952 slightly below them." width="800" height="443">

`vof_dam_break.toml` is the classic test of Martin & Moyce (1952). A column of water a = 57.15 mm wide and 2a high stands at the left wall of a closed tank of air. At t = 0 it collapses under gravity. The surge front runs along the floor, and its position Z = z/a against T = t√(2g/a) is compared with the measured points of table 2 of the paper (n² = 2).

The run uses:
- **Fluids:** water and air, a density ratio of 828, with σ = 0.07 N/m.
- **Advection:** THINC with sub-steps at an outflow Courant number of at most 0.25.
- **Mesh and time:** 168 × 45 cells (h = a/16) and 1200 steps of 0.25 ms. It takes about 70 s on four cores.

What the run gives:
- **Agreement with the measurements:** the front follows them to within 5 % to 17 %, always a little ahead. Most of that is early, when the gate of the experiment was still lifting.
- **Mesh dependence:** halving the cells (a/32, 9 minutes) gives the same curve, so the gap is not a mesh effect.
- **Conservation:** the water volume is conserved to 2·10⁻¹⁴, and α stays in [0, 1] without clipping.

The test `dam_break_martin_moyce` repeats the run on h = a/8 and holds the front within 20 % of every measured point. `zalesak_disk_*` turns Zalesak's slotted disk once in a given rotation:

| Scheme | L1 error after one revolution |
|---|---|
| THINC (hex) | 0.048 |
| THINC (polygons) | 0.09 |
| CICSAM | 0.19 |
| Upwind | 1.10 |
| Semi-Lagrangian level set (computer-graphics benchmark) | 0.27 |
| 678 | [Nozzles that stand in the mesh: a falling sheet and a layer laid by a moving slot](#vof-nozzles) | PO5 | `[[vof.nozzle]]`, `path`, `full_stress`, `vof.csv` columns `poured`, `in_nozzles` and `in_walls` |

`vof_static_drop.toml` holds a drop of R = 2 mm at rest. It gives a Laplace jump of 32.2 Pa against the exact 35 Pa, with spurious currents of 0.18 m/s.

```sh
target/release/foehn flow examples/cases/flow/vof_dam_break.toml --out output/vof_dam_break
python3 -m tools.plot.vof_dam_break docs/figures/gallery output/vof_dam_break
```

---

<a id="vof-phase-change"></a>
## 358. Water evaporates and a vapour film boils, against exact solutions and Berenson

<img src="../figures/gallery/vof_phase_change_checks.png" alt="Three panels against time, each with the exact curve as a black line and the computed values as red circles on it, and the deviation below. Left, the Stefan problem: the vapour layer on a wall 10 K above saturation grows from 0.1 to 0.5 mm in 0.69 s, within 1 % of the exact layer after a dip of 3.4 % in the first steps. Middle, the sucking problem: the layer grows from 0.28 to 0.62 mm into water 2 K superheated, 1.4 to 1.8 % ahead. Right, Scriven's bubble: the radius grows from 0.1 to 0.3 mm in 8 ms in water 1.25 K superheated, 3.2 % ahead at 2 ms and 1.9 % at 8 ms." width="1400" height="680">

Three problems with exact solutions check the evaporation of water at 1 atm, where the vapour is 1604 times lighter than the liquid:
- **The Stefan problem** (`vof_stefan.toml`): a vapour layer between a wall 10 K above T_sat and saturated water grows by the heat it conducts, δ = 2λ√(α_v t). The vapour is at rest, the water leaves through the outlet.
- **The sucking problem** (`vof_sucking.toml`): the layer is at T_sat and the water 2 K superheated gives its heat to the interface, δ = 2β√(α_l t). The water carries its thermal layer, only 40 to 90 μm thick, towards the interface: the test of the energy convection across it.
- **Scriven's bubble** (`vof_scriven.toml`): a bubble grows in water 1.25 K superheated, R = 2β√(α_l t). The mesh is a 2° sector of the sphere with 1 μm cells, whose side planes pass through the centre.

How the phase change works: the interface cells are held at T_sat by an implicit sink, and the heat the sink takes, over the latent heat, is the rate. The vapour volume goes into the vapour cells beside the interface and the liquid sink into the liquid ones, so the continuity makes room for the vapour (D351).

What the runs give:
- **Stefan:** within 1.1 % of the exact layer after the start; the liquid volume closes with the outflow and the evaporated mass to 10⁻⁶.
- **Sucking:** 1.4 to 1.8 % ahead.
- **Scriven:** 3.2 % ahead at 2 ms, 1.9 % at 8 ms. The first steps, while the interface cells take their temperature, carry most of the lead.

The tests `phase_change_stefan`, `phase_change_sucking` and `phase_change_scriven` run shorter versions and hold 2 %, 2.5 % and 4 %.

<img src="../figures/gallery/vof_film_boiling.png" alt="Top: the speed around a boiling vapour film at four times, in a domain 79 mm wide and 236 mm high, with the interface as a white line. At 0.30 s the film on the wall is still thin with a wave that is thick at the two side walls. At 0.55 s two half bubbles rise from the film at the side walls with liquid flowing around them at up to 0.5 m/s. At 0.75 s and 1.00 s the first bubbles have pinched off and rise, a second pair follows, and a liquid jet runs up the middle between them. Bottom: the wall Nusselt number over the second of boiling: 3.9 at the start, a dip to 1.1 while the film thickens, then oscillating between 1.7 and 3.0 with each bubble release, mean 2.25 after 0.4 s, against the Berenson value of 2.62." width="1400" height="840">

`vof_film_boiling.toml` is film boiling on a horizontal wall 5 K above T_sat, in the set-up of Welch & Wilson (2000) with the near-critical fluid of the film boiling literature (density ratio 40, σ = 0.1 N/m, h_lv = 10 kJ/kg). The domain is one most dangerous Taylor wavelength wide, λ_d = 78.7 mm, and three high, with symmetry at the sides. The film starts with a cosine wave and the conduction profile across it.

What the run gives (80 × 240 cells, 1 s in 5000 steps of 0.2 ms, about 85 minutes on one core):
- **The instability:** the film thickens for 0.35 s, then the crests at the side walls rise as half bubbles, pinch off and leave; a new pair follows about every 0.22 s.
- **Heat transfer:** the wall Nusselt number Nu = q λ₀/(λ_v ΔT), λ₀ = √(σ/(g Δρ)), oscillates between 1.7 and 3.0 with the releases. Its mean after 0.4 s is 2.25, 14 % below the correlation of Berenson (1961), 2.62. One mesh only: no mesh study yet.

The colours are the speed, as the liquid and the vapour sit at T_sat outside the thin film.

```sh
target/release/foehn flow examples/cases/flow/vof_stefan.toml --out output/vof_stefan
target/release/foehn flow examples/cases/flow/vof_sucking.toml --out output/vof_sucking
target/release/foehn flow examples/cases/flow/vof_scriven.toml --out output/vof_scriven
target/release/foehn flow examples/cases/flow/vof_film_boiling.toml --out output/vof_film_boiling
python3 -m tools.plot.vof_phase_change checks docs/figures/gallery output/vof_stefan output/vof_sucking output/vof_scriven
python3 -m tools.plot.vof_phase_change film docs/figures/gallery output/vof_film_boiling
```

---

<a id="two-fluid-pipe"></a>
## 368. Bubbly up-flow in a pipe with the two-fluid model, against Wang et al. (1987)

<img src="../figures/gallery/two_fluid_pipe.png" alt="Left, two strips of the gas fraction in a vertical pipe 42 diameters long, the radius stretched and mirrored about the axis, flow from left to right. Top, j_G = 0.1 m/s: the gas enters uniform at 0.07, leaves the core within 7 diameters and gathers in a red band at the wall with up to 0.32; the core stays dark blue at about 0.02. Bottom, j_G = 0.4 m/s: the gas enters at 0.24, the core settles at about 0.11 after 25 diameters with a light wave on the way, and the wall band reaches 0.9. Right, the profiles at L/D = 35 from the axis to the wall against the measured points: at j_G = 0.4 the core lies on the measured 0.12 and the wall peak sits at the measured position but reaches 0.93 against 0.42; at j_G = 0.1 the core is 0.02 against 0.04 and the wall peak 0.32 against 0.16." width="1303" height="675">

Air bubbles of 3 mm rise with water in a vertical pipe of 57.15 mm (Wang, Lee, Jones & Lahey 1987): j_L = 1.08 m/s, j_G = 0.1 and 0.4 m/s, gas fraction measured across the radius at L/D = 35 (`bubbly_pipe_wang_jg01.toml`, `bubbly_pipe_wang_jg04.toml`). The two-fluid model solves one momentum equation for the water and one for the gas; Ishii–Zuber drag, Tomiyama lift, Hosokawa wall lubrication, Burns dispersion and Sato viscosity with k-ω SST for the water. The pipe is a 2° wedge, 240 × 24 cells with 1.2 mm across, both phases enter uniform with the turbulence of a developed pipe flow.

The lift drives the small bubbles towards the wall, where the wall force holds them about a bubble radius off: the wall peak of bubbly up-flow.

What the runs give (2000 steps of 2 ms, 4 s, about 11 minutes each on two cores):
- **j_G = 0.4 m/s:** core 0.120 against the measured 0.118 (+2 %); the wall peak at r/R = 0.965 where it was measured (0.953), but 0.93 against 0.42.
- **j_G = 0.1 m/s:** core 0.022 against 0.036 (−40 %); the wall peak at r/R = 0.965 (measured 0.96), 0.32 against 0.16.
- The steps converge in 7 to 9 outer iterations; the gas and water volume close with the boundaries.

The wall peaks are twice as high as measured: too much gas is held in the wall layer. The closures are the common set of one bubble size; the bubble-induced turbulence acts only as Sato's viscosity, with no source in k and ω, and the measured flows carry a spread of sizes. Size groups follow in MP5 to MP8 (D373 to D376). On a mesh graded to 0.3 mm wall cells, ten times smaller than a bubble, the gas piles into the wall cells: the averaged model wants cells of about half a bubble or more.

`two_fluid_column.toml` checks the drag exactly: in a uniform bubble column the slip is U_T √(1 − α) = 0.2247 m/s in every row (Ishii & Zuber, distorted regime), and each step converges in two outer iterations.

```sh
target/release/foehn flow examples/cases/flow/bubbly_pipe_wang_jg01.toml --out output/bubbly_pipe/jg01
target/release/foehn flow examples/cases/flow/bubbly_pipe_wang_jg04.toml --out output/bubbly_pipe/jg04
python3 examples/studies/bubbly_pipe/compare.py output/bubbly_pipe
python3 -m tools.plot.two_fluid pipe docs/figures/gallery output/bubbly_pipe
```

<a id="wall-boiling"></a>
## 373. Subcooled boiling in a heated tube, against Bartolomei et al. (1982)

<img src="../figures/gallery/boiling_pipe.png" alt="Left, two maps of the B-7 tube, 1.5 m long, the radius stretched and mirrored about the axis, water flowing from left to right. Top, the vapour fraction: blue along most of the tube with a few red patches at the wall near x = 0.62 and 0.72 m; from about 1.0 m the void spreads from the wall towards the axis, reaching 0.3 at the axis and up to 0.95 at the wall at the outlet. Bottom, the liquid temperature minus saturation: 90 K subcooled at the inlet in the core, warming first at the wall, the whole cross-section near saturation from about 1.1 m. Right, the cross-section averaged void over the equilibrium quality for five cases against the measured points: the 14.7 MPa cases B-11, B-12 and B-13 follow their points with small wiggles; B-5 follows its points; B-7 starts at the measured onset near x_e = -0.13 but stays below its points up to saturation, then rises above them, reaching 0.65 at x_e = 0.09." width="1297" height="642">

Water flows up a vertical tube of 12 mm, heated over 1.5 m, and starts to boil at the wall while the bulk is still well below saturation (Bartolomei et al. 1982, five of their cases at 6.8 and 14.7 MPa, `boiling_pipe_bartolomei_b5.toml` to `_b13.toml`). The two-fluid model of 368 carries the steam bubbles; `[two_fluid.boiling]` adds the wall boiling and an energy equation for each phase.

At each heated wall face the given flux is split after Kurul & Podowski into convection to the liquid, quenching where departing bubbles let cold liquid touch the wall, and evaporation; the wall temperature is the one at which the three add up to the flux. Above a near-wall void of 0.9 a growing dry part of the wall heats the vapour. In the bulk the bubbles condense in subcooled liquid and grow in superheated liquid, their size following the local subcooling. Saturation and steam come from IAPWS-IF97.

<img src="../figures/gallery/tube_boiling_hero.png" alt="Illustration of the B-7 tube as a glass tube rising to the right, water entering through a grey pipe at the lower left and steam and water leaving at the upper right. The liquid speed on the plane through the axis grows from 1 m/s at the inlet to 4 m/s at the outlet; six sections across show the liquid temperature from 193 °C at the inlet to saturation at 284 °C; white steam bubbles appear as fine dots at the wall after a quarter of the length and fill the upper quarter of the tube at the outlet; blue stream tubes of the water and golden arrows run along the tube, red arrows mark the heat into the wall" width="800" height="450">

The hero image of case B-7, drawn like a technical illustration from the
fields of the run after 2 s: the liquid speed on the plane through the
axis, the liquid temperature on six sections across, stream tubes of the
liquid velocity and the steam as bubbles. The two-fluid model does not
track bubbles: the image draws them where the run has steam, as many as
fill the void fraction of their place, each of the local bubble diameter
of the run. The radius is drawn 20 times and the bubbles 14 times larger
than the length; the wall is steel and only drawn as glass, the grey pipes
at the ends are drawn for the look. B-7 is the case with the most steam
and the largest deviation of the table below (the void after saturation
is above the measured one). The script is
`examples/applications/tube_boiling/hero.py`:

```sh
pip install pyvista h5py matplotlib
target/release/foehn flow examples/cases/flow/boiling_pipe_bartolomei_b7.toml --out output/boiling_pipe/b7
python3 examples/applications/tube_boiling/hero.py output/boiling_pipe/b7 tube_boiling_hero.png
```

The tube is a 2° wedge, 300 × 12 cells (0.5 mm across, about half a departing bubble), k-ω SST, 2 s.

What the runs give, as the cross-section averaged void over the equilibrium quality:

| Case | p (MPa) | q (MW/m²) | Mean deviation | Largest | Onset x_e, run / measured |
|---|---|---|---|---|---|
| B-11 | 14.74 | 0.77 | 0.039 | 0.084 | −0.102 / −0.059 |
| B-12 | 14.75 | 1.13 | 0.021 | 0.089 | −0.101 / −0.101 |
| B-13 | 14.70 | 1.72 | 0.023 | 0.057 | −0.157 / −0.171 |
| B-5 | 6.81 | 0.44 | 0.034 | 0.078 | −0.069 / −0.042 |
| B-7 | 6.84 | 1.13 | 0.069 | 0.180 | −0.129 / −0.124 |

The measured void carries ±0.04. At 14.7 MPa the runs lie in that band, and the onset of boiling is where it was measured except in B-11, the lowest flux, where it comes early. At 6.8 MPa the onset is right, but in B-7 the void stays low between the onset and saturation (0.03 against 0.17 at x_e = −0.055) and then overshoots (0.61 against 0.54 at 0.075). Five times larger bulk bubbles in subcooled liquid (`diameter_cold = 5.0e-4`) raise the void there only to about 0.05: condensation in the bulk is not the main lever. In every run the enthalpy leaving the tube, averaged over the last 0.5 s, matches the wall heat within 1.3 %.

The sixth case, B-9 (6.8 MPa, 2 MW/m², void beyond 0.7), has no case file: it diverges after 0.5 to 1.1 s, depending on the step, as the flow leaves the bubbly regime of these closures (no annular flow, no post-CHF heat transfer). Its measured points stay in the study.

The maps show B-7. The void near the wall forms patches between the onset and saturation, rather than a smooth layer: the condensation of the wall vapour in the subcooled liquid is bistable at the scale of a cell. The sudden rise near x = 0.65 m is the point of net vapour generation (Saha & Zuber), where the bulk is still 38 K subcooled.

```sh
target/release/foehn flow examples/cases/flow/boiling_pipe_bartolomei_b7.toml --out output/boiling_pipe/b7
# likewise b5, b11, b12, b13 (about 10 to 16 min each on two cores)
python3 examples/studies/boiling_pipe/compare.py output/boiling_pipe
python3 -m tools.plot.two_fluid boiling docs/figures/gallery output/boiling_pipe b7
```

<a id="n-phase-two-fluid"></a>
## 375. Several dispersed phases in the two-fluid model: gas, oil, two bubble sizes, air and steam

<img src="../figures/gallery/two_fluid_two_sizes.png" alt="Left, two maps of the Wang et al. pipe with bubbles of two sizes, 42 pipe diameters long, the radius stretched and mirrored about the axis, water flowing from left to right. Top, the small 3 mm bubbles: a thin layer of red and orange, 0.6 to 0.75, hugs both walls from the inlet on, the core is dark blue below 0.1. Bottom, the large 7 mm bubbles: a red blob of 0.45 sits at the axis between 8 and 18 diameters and fades to cyan, about 0.1, further downstream; the wall region is blue. Right, the radial profiles at L/D = 35: the small bubbles (blue) rise from 0.05 at the axis to 0.63 at the wall, the large ones (red) fall from 0.14 at the axis to zero at the wall, the total (black) is 0.19 in the core and 0.63 at the wall, above the measured 0.12 core and 0.4 wall points of Wang et al. for 3 mm bubbles." width="1303" height="675">

<img src="../figures/gallery/two_fluid_air_steam.png" alt="Left, two maps of the same pipe with water at 100 degrees, 3 mm air bubbles on top and 7 mm steam bubbles below. The air bubbles gather in a layer of 0.2 to 0.35 at the walls (red and yellow, mostly orange from 20 diameters on) and are below 0.1 at the axis. The steam bubbles form a red blob of 0.65 at the axis between 8 and 17 diameters and stay at about 0.2 (cyan to green) in the core further down, with blue at the wall. Right, profiles at L/D = 35: air (blue) from 0.05 at the axis to 0.23 at the wall, steam (red) from 0.23 at the axis to 0.04 at the wall, total (black) between 0.20 and 0.28, with the measured points of Wang et al. for 3 mm bubbles, 0.12 in the core and 0.41 at the wall." width="1303" height="675">

The two-fluid model of 368 and 373 carried one dispersed phase. `[[two_fluid.phase]]` now gives it any number of them, up to 8, against the liquid: gas bubbles and oil droplets together, bubbles of several sizes as velocity groups, air and steam. Each phase has its own density, viscosity, diameter, inflow, momentum equation and closures (drag, lift, wall lubrication, turbulent dispersion, bubble-induced viscosity, each optionally per phase, defaulting to the `[two_fluid]` setting); `[two_fluid.gas]` stays as the shorthand for one phase and gives the same run bit for bit.

The liquid is the remainder, α_l = 1 − Σ α_k. One pressure comes from the continuity of the total volume. The drag of each cell couples every dispersed phase to the liquid only, an arrowhead matrix, which is eliminated exactly by a Schur complement of the liquid in O(N) work. The swarm correction of the drag, the dispersion and the cap regime see the total dispersed fraction (Frank et al. 2005; Ishii & Zuber 1979); the lift, the wall force and the drag coefficient of a phase use its own fraction and diameter. Each step also advects the liquid with its own flux and reports the largest |α_l + Σ α_k − 1| as `alpha_sum_error`, a health number of the explicit advection; where the phases together would pass 1 − 10⁻⁵ they are scaled down together and the volume is booked as `sum_clipped`.

The runs:
- **Gas–oil–water column** (`two_fluid_column_three_phase.toml`, 20 s): air bubbles of 4 mm and oil droplets of 2 mm (850 kg/m³, 10 mPa s) in a uniform column. The drag of each phase balances its buoyancy less the pressure gradient of the mixture, K_k u_k = α_k g (Δρ_k − Σ_j α_j Δρ_j), within 0.3 % (slips 0.226 and 0.054 m/s, α_air 0.0302, α_oil 0.0408).
- **Two bubble sizes** (`bubbly_pipe_two_sizes.toml`): the air of Wang et al. at j_G = 0.4 m/s, 70 % of the gas flux as 3 mm and 30 % as 7 mm bubbles. The lift of Tomiyama changes sign at about 5.8 mm in air–water, and so do the two profiles at L/D = 35: the small bubbles peak at the wall (0.63 there) and the large ones in the core (0.137 against 0.050). A single size gives only one of the two. The size split is chosen, Wang measured about 3 mm, and the total void in the core, 0.187, is above the measured 0.118: a demonstration, not a validation.
- **Water, air and steam** (`bubbly_pipe_air_steam.toml`): the same pipe with water at 100 °C, 3 mm air bubbles and 7 mm steam bubbles of their own density and slip, isothermal (no evaporation or condensation; boiling with a second dispersed phase is a later card). At L/D = 35 the steam holds the core (0.232 against air 0.049) and the air the wall (0.229 against steam 0.039). This run is the hardest on the sum check: `alpha_sum_error` is mostly 0.007 to 0.02, with a spike to 0.09 at step 616 and 0.008 at the last step; the α sub-steps rise to 20 and the total fraction reaches 0.96 in the steam blob at the axis (0.84 at the end). It runs without clipping trouble, but it is not a converged result.

What does not work yet: drag between the dispersed phases (the general N × N drag matrix), a second continuous liquid, and phase change between dispersed phases; `[two_fluid.boiling]` takes one dispersed phase (TWF002). Each broadening is its own later card. One bubble size per phase until the size groups of MP6.

One phase written either way is bit for bit the MP4 model: tables, histories, lines and field files of the bubble column, a boiling case and a turbulent pipe are identical to the binary of MP4. The tests (`crates/foehncraft-flow/tests/twofluid.rs`, `crates/foehncraft-kernels/src/twofluid.rs`) cover the elimination of every row of the arrowhead system, two equal phases acting as one, the drag balance of the column, and the refusals TWF001 and TWF002.

```sh
target/release/foehn flow examples/cases/flow/two_fluid_column_three_phase.toml
target/release/foehn flow examples/cases/flow/bubbly_pipe_two_sizes.toml --out output/bubbly_pipe/two_sizes
target/release/foehn flow examples/cases/flow/bubbly_pipe_air_steam.toml --out output/bubbly_pipe/air_steam
python3 -m tools.plot.two_fluid phases docs/figures/gallery output/bubbly_pipe/two_sizes "small=small bubbles, 3 mm" "large=large bubbles, 7 mm"
python3 -m tools.plot.two_fluid phases docs/figures/gallery output/bubbly_pipe/air_steam "air=air bubbles, 3 mm" "steam=steam bubbles, 7 mm"
```

<a id="two-fluid-numerics-base"></a>
## 375a. Numerics base of the two-fluid model: fractions that keep the sum 1, virtual mass, restart

<img src="../figures/gallery/two_fluid_air_steam_bounded.png" alt="Left, two maps of the pipe with water at 100 degrees, 42 pipe diameters long, the radius stretched and mirrored about the axis, flow from left to right, computed with the bounded transport. Top, the 3 mm air bubbles: red and orange layers of 0.25 to 0.38 at both walls from the inlet on, yellow further down, the core dark blue below 0.05 after 10 diameters. Bottom, the 7 mm steam bubbles: a red arrow-head shaped blob of 0.7 at the axis between 9 and 17 diameters with sharp green and yellow edges, then cyan to green, about 0.2, in the core, blue at the walls. Right, the radial profiles at L/D = 35: air (blue) rises from 0.05 at the axis to 0.23 at the wall, steam (red) falls from 0.23 at the axis to 0.04 at the wall, the total (black) lies between 0.20 and 0.28, with the measured points of Wang et al. for 3 mm bubbles for reference." width="800" height="414">

Stage MP5a makes the numerics of the N-phase model of 375 fit for the stages that follow. Four parts, all off by default (a case without the new keys gives the numbers of 375 bit for bit):

- **Bounded transport of the fractions** (`[two_fluid] transport = "bounded"`). Until now every dispersed phase was moved on its own with first-order upwind fluxes and sub-steps, and the liquid was the remainder; where the fractions were large the sum of all phases drifted from 1 (`alpha_sum_error` 0.006 to 0.07 in the air and steam pipe of 375). Now all phases, the liquid included, are moved together. The volume flux of phase k through a face is written as G_k = α_k,f j + Σ_m α_k,f α_m,f (φ_k − φ_m), with j the mixture volume flux of the last pressure solution (free of divergence) and φ_k the volume flux of phase k alone. The face fractions of the first part are second order with the van Leer limiter and one limiter for all phases of a face (the smallest), so they add up to 1; the pair terms are antisymmetric and cancel in the sum. The fractions of a cell then add up to 1 as exactly as j is free of divergence. `"bounded-upwind"` is the same form in first order.
- **Virtual mass** (`[two_fluid] virtual_mass = 0.5`): the force C_VM ρ_l α_l α_k (D u_l/Dt − D u_k/Dt) on each dispersed phase and its opposite on the liquid. The acceleration of the phase of a row is implicit (added inertia in the time term and in the convecting flux), that of the other phase a source that the outer iterations of the step bring up to date.
- **Restart**: the restart file carries the fractions, velocities, fluxes and totals of every phase and the temperatures of the boiling model. A file that does not fit the phases of the case is refused (TWF003).
- **Timing line**: the log ends with the seconds of the transport, the interphase forces, the momentum of each phase, the elimination, the pressure and the turbulence, and the share of one dispersed phase.

The checks:

| Check | Result |
|---|---|
| Three-phase column (air, oil, water), `alpha_sum_error` | 5e-16 with both new forms (the test asks for 1e-6); drag balance of each phase within 0.3 % as before |
| Gas front rising through the column, rows between 10 % and 90 % | 2 rows against 9 with the upwind transport (the test asks for two thirds at most), peak 0.9999 of the value behind the front |
| Kernel: a step profile moved through a row of cells | bounded between 0 and its maximum (within 0.1 %), sum of the phase fluxes equal to the mixture flux to round-off |
| Bubble released at rest, slip after 0.1 ms, C_VM 0.5 and 2 | 1.777e-3 and 4.777e-4 m/s against the exact 1.778e-3 and 4.777e-4 m/s (Δρ g/(ρ_g + ρ_l α_g/α_l + C_VM ρ_l/α_l)/α_l Δt) |
| Steady column with C_VM 0.5 | slip unchanged, within 0.2 % of the drag balance |
| Run of 60 steps in one piece and as 30 + 30 with a restart file | profiles and totals identical (the test asks for 1e-9) |
| Water, air and steam pipe (image), 1250 steps, `transport = "bounded"` | `alpha_sum_error` at most 2e-9 after the first step, 0.011 in the first, whose flux is not yet free of divergence (upwind: mostly 0.007 to 0.02), nothing clipped from the sum |

The pipe of the image is `bubbly_pipe_air_steam.toml` of 375 with the bounded transport. At L/D = 35 the steam holds the core (0.231 against air 0.048) and the air the wall (0.227 against steam 0.037), close to the upwind run (0.232, 0.049, 0.229, 0.039); the edges of the steam blob of the start-up are sharper. The timing line of this run: pressure 23 %, turbulence 20 %, liquid momentum 20 %, each dispersed phase 9 %, elimination 7 %, transport 6 %, interphase forces 4 % of the two-fluid time.

What is open, and said plainly:

- **The virtual mass runs this pipe only up to 0.77 s.** It first diverged after 0.51 s. Two causes were found and fixed. (1) In an empty cell beside the gas front a face flux turned during the iterations of a step, but the face fraction stayed that of the full neighbour; the added mass multiplies that momentum flux by C_VM ρ_l/ρ_k (400 to 800 for gas in water), and the cell's equation lost its diagonal. With the virtual mass the convected momentum now takes the face fraction upwind of the current flux. (2) In nearly empty cells the face flux of a gas with added mass kept its old value step after step and drifted 400-fold from the cell velocities; the added inertia now counts in the coefficient without the time term too. Since then the pipe runs to 0.77 s (1.0 s at half the time step) and stops where the steam packs to 98-99 % (x 1.3-1.8 m), a layer the bubbly closures do not describe and where the run without virtual mass is already rough (continuity defect 0.1). Fading lift and dispersion out where the liquid is nearly gone made it worse. The cure is the blending of stage MP5e, where steam becomes the continuous phase: with it the pipe runs its 2.5 s ([375b](#two-fluid-blending)).
- **Sharper fronts pack more densely.** The head of the steam column that fills the empty pipe reaches a fraction of 0.99 for a short time (0.93 with the upwind transport); the run passes it, with up to 25 sub-steps of the fractions, but the closures describe bubbly flow.
- The transport is explicit (sub-steps), transient BDF1 only, one process; the GPU entries of the new kernel are built but were never run on a GPU.

```sh
python3 tools/check/two_fluid_numerics_base.py        # every check above, one line per step
target/release/foehn flow examples/cases/flow/bubbly_pipe_air_steam_bounded.toml --out output/bubbly_pipe/air_steam_bounded
python3 -m tools.plot.two_fluid phases docs/figures/gallery output/bubbly_pipe/air_steam_bounded "air=air bubbles, 3 mm" "steam=steam bubbles, 7 mm"
```

<a id="two-fluid-blending"></a>
## 375b. Blending of the continuous phase: packed steam carries water drops, oil and water separate

<img src="../figures/gallery/two_fluid_air_steam_blended.png" alt="Left, two maps of the water, air and steam pipe after 2.5 s with virtual mass and the blending, 42 pipe diameters long, the radius stretched and mirrored about the axis, flow from left to right. Top, the steam fraction: blue near the inlet and the walls, a green and yellow arrow-head from the walls at the inlet to the axis at 10 diameters, an orange core of 0.7 between 10 and 17 diameters, then cyan, about 0.2, in the core to the outlet. Bottom, the share of water as the continuous phase: red, 1, almost everywhere; a blue core of 0, where the water is drops in steam, inside the orange steam core between 11 and 16 diameters, ringed by green and yellow, and thin yellow streaks at the walls near the inlet where the air packs. Right, over time: the largest steam fraction rises to 0.75 by 0.4 s and 0.86 at 0.8 s, past the dashed line at 0.77 s where the run without the blending stopped, peaks at 0.90 at 1.27 s, drops to 0.73 at 1.3 s and stays there; below it the volume where the water is drops rises to 1.6 cubic centimetres, falls at 1.3 s and stays at 0.43." width="800" height="418">

<img src="../figures/gallery/two_fluid_settling.png" alt="Oil and water in a closed box 40 mm wide and 100 mm high, 10 s after a mix of half and half. First map, the oil fraction with the blending: red oil above, blue water below, a sharp yellow and green interface of two cells at 50 mm. Second map, the share of water as the continuous phase: blue, 0, in the oil layer, red, 1, in the water, a thin cyan band at the interface. Third map, the oil fraction without the blending: dark red, 0.85 to 0.95, above an interface at 45 mm, the upper layer still holding water. Right, the oil fraction on the centre line: blended (blue) jumps from 0 to 1 across 50 mm, the dashed line of half the height; not blended (red) jumps at 45 mm to 0.85 and reaches 0.96 at the lid." width="800" height="535">

Stage MP5e drops the assumption of every earlier stage that the liquid of `[fluid]` is the continuous phase everywhere. Where a phase packs, the liquid becomes drops in it: in the steam core of the pipe of 375a, which packed to 98-99 % and stopped the run with virtual mass at 0.77 s, and in the oil layer of a box of oil and water. `[two_fluid.blending]` gives every phase a weight as the continuous phase from its own fraction: none below 30 %, all of it from 70 %, a smoothstep between (`continuous_start`, `continuous_full`); the weights of a cell add up to 1, and they are exactly 1 for the liquid and 0 for the others wherever no phase passes 30 %, so bubbly flow is the model of 375 to round-off.

- **Drag of every pair.** The drag between phases i and j is K_ij = s_j K(i in j) + s_i K(j in i), with s the weights: a lighter phase in a heavier one takes the bubble law of the phases (Ishii & Zuber, with the mixture viscosity of the total fraction), a heavier one in a lighter one the drop law of Schiller & Naumann (C_D Re = 24 (1 + 0.15 Re^0.687), 0.44 Re above Re 1000) with `liquid_diameter` for the liquid. So air bubbles drag against the steam where the steam is continuous: a pair of two dispersed phases.
- **N × N solve.** With such pairs the partial elimination of the drag is no longer the arrowhead of 375: each cell solves the full system of all phases (a dense Gauss solve, eight phases at most), the other phases' velocities of the start of the outer iteration in the rows. Without pairs the arrowhead path runs as before.
- **The forces of bubbles in a liquid** (lift, wall force, turbulent dispersion, the bubble-induced viscosity of Sato and the virtual mass) act with the liquid's weight, so they fade where the liquid is drops. Without it the virtual mass gave the steam of the packed core the added mass of 2 % of water, about 16 times its own inertia.
- **Walls across gravity.** The pressure gradient of a cell at a wall takes a zero normal gradient there. At a lid or a floor the gradient of a cell then misses half the weight of the fluid, and the oil under the lid of the box was pushed into it at 0.24 m/s. The cell force of every phase now carries (ρ_mix − ρ_l) g of those rows, and the oil under the lid is at rest (below 10⁻⁵ m/s). Walls parallel to gravity (every pipe and column so far) are not touched.

The checks:

| Check | Result |
|---|---|
| Kernel: weights of 1 to 5 phases | add up to 1, exactly (1, 0, 0) and (0, 1, 0) where one phase passes 70 % and none 30 %, smooth between |
| Kernel: pair drag, N × N solve | symmetric in the two phases, zero where neither is continuous; every row of the full system holds to 1e-12, the drag forces of a cell add up to zero, without pairs the arrowhead result |
| Gas, oil and water column with the blending, with and without virtual mass | the profiles of the run without the blending to 1e-9 (liquid continuous everywhere) |
| Steam column (90 %) carrying 0.1 mm water drops and 3 mm air (5 % each), rising at 4 m/s | the water is dispersed everywhere; drops and air in drag balance with their weight against the mixture, K (u_steam − u_k) = α_k (ρ_k − ρ_mix) g, to 3e-5 (the test asks for 0.3 %); the air, lighter than the mixture, rises 2.2 m/s faster than the steam, held by its drag against the steam alone |
| Oil and water in a closed box (second image), 10 s | interface at 50.0 mm (half the box), oil 1.000 above and 0.000 below, the water dispersed in 0.52 of the box, oil volume kept to 5e-14, oil under the lid at rest; without the blending the upper 30 mm hold 0.91 oil after 10 s (interface at 45 mm) |
| Water, air and steam pipe with virtual mass 0.5 (first image), 1250 steps | runs the 2.5 s (stopped at 0.77 s without the blending); largest steam fraction 0.90 (0.98-0.99 before), `alpha_sum_error` at most 1e-9 after the first step (0.011 in the first); at L/D = 35 steam 0.239 and air 0.045 at the axis, air 0.229 and steam 0.028 at the wall (without virtual mass and blending, 375a: 0.231, 0.048, 0.227, 0.037) |

In the pipe the steam core of the start-up packs to 0.90, the water in it becomes drops, and the run passes the point where it stopped; from 1.3 s a core of 0.73 steam stays at the axis between 11 and 16 diameters, with 0.43 cm³ of water as drops in it (the same core, without drops, is in the run of 375a). The run takes 12 minutes on one core: each dispersed phase 14 % of the two-fluid time, the elimination 9 %.

What is open, and said plainly:

- **The fractions 0.3 and 0.7 and the drop size are choices.** No measured packed layer or inversion is compared; the steam core of the pipe is not validated, and the settling box is a demonstration of a qualitative behaviour (the layers form, the water drains from the oil), not of a measured settling time.
- **Spurious currents at a sharp interface.** At the interface of the box the cell velocities of both phases reach 3 cm/s after 10 s and 9 cm/s at 30 s (vortex pairs along it), while the face fluxes keep the layers in place: the cell-centred pressure force of a cell that holds the kink of the hydrostatic pressure. `pressure_force = "face"` removes them ([526](#two-fluid-face-force)). The stratified channel of the plan is not run, nor is the B-9 boiling case.
- One velocity field per phase still: a second liquid is a dispersed phase lighter than `[fluid]` (TWF001 refuses a heavier one), and the water drops of a packed layer and the water around bubbles share one velocity. Transient BDF1, one process; the GPU entry of the new kernel is built but was never run on a GPU.

```sh
python3 tools/check/two_fluid_blending.py        # every check above, one line per step
target/release/foehn flow examples/cases/flow/bubbly_pipe_air_steam_blended.toml --out output/bubbly_pipe/air_steam_blended
python3 -m tools.plot.two_fluid blended docs/figures/gallery output/bubbly_pipe/air_steam_blended
target/release/foehn flow examples/cases/flow/two_fluid_oil_water_settling.toml --out output/two_fluid_settling/blended
# the same case without its [two_fluid.blending] table, --out output/two_fluid_settling/plain
python3 -m tools.plot.two_fluid settling docs/figures/gallery output/two_fluid_settling/blended output/two_fluid_settling/plain
```

<a id="two-fluid-phase-turbulence"></a>
## 375c. Turbulence of the phases: the bubbles stir the water, the air has its own k, against Wang et al.

<img src="../figures/gallery/two_fluid_turbulence.png" alt="Left, two maps of the gas fraction in the upward bubbly pipe of Wang et al. with the turbulence of the phases, 42 pipe diameters long, the radius stretched and mirrored about the axis, flow from left to right. Top, j_G 0.1 m/s: a yellow-green core of 0.08 at the inlet turns cyan, 0.045, after 10 diameters, with dark red bands of 0.12 to 0.14 at both walls. Bottom, j_G 0.4 m/s: an orange core of 0.22 with dark red bands of 0.3 at the walls. Right, the void at L/D 35 over r/R: the solid MP5b lines are flat in the core (0.047 and 0.22) and rise to wall peaks of 0.14 and 0.32; the dashed lines of the runs before (Sato only) stay low in the core (0.022 and 0.11) and climb to 0.32 and 0.93 at the wall; the circles of Wang et al. lie at 0.04 and 0.12 in the core with peaks of 0.16 and 0.42 near r/R 0.95." width="800" height="414">

<img src="../figures/gallery/two_fluid_turbulence_fields.png" alt="Three maps of the pipe at j_G 0.4 m/s, flow from left to right. Top, the water's turbulent kinetic energy: cyan at the inlet, red, 0.04 square metres per square second, in the whole pipe from 3 diameters on. Middle, the source of the water's turbulence from the bubbles: orange, about 0.3 kilowatt per cubic metre, everywhere, dark red in the wall bands where the gas packs. Bottom, the air's own turbulent kinetic energy: red, 0.17, in the core, lower at the walls. Right, the profiles at L/D 35: the air's k at 0.175 in the core falling to 0.09 at the wall, the water's k with the bubbles at 0.041 falling to 0.027, and the water's k before (dashed) near 0.002 in the core with a peak of 0.03 at the wall." width="800" height="533">

Until stage MP5b the bubbles acted on the water's turbulence only through Sato's viscosity, and every dispersed phase borrowed the water's eddy viscosity scaled by its density. `[two_fluid.turbulence]` adds two things (off by default; a case without the table gives the numbers of 375 bit for bit):

- **The turbulence the bubbles make in the liquid** (`bubble_induced = "ma2017"`, the default of the table). The drag work of every dispersed phase feeds the liquid's k, S_k = C_k K |u_r|² with C_k = min(0.18 Re_b^0.23, 1), and its dissipation with the time scale of the bubble, S_ε = 0.3 C_D S_k/τ with τ = d/|u_r| (Ma et al. 2017, fitted to direct simulations of bubbly channel flow); for k-ω the source of ω follows from both (Rzehak & Krepper 2013). The sources are scaled with the liquid's weight of the blending of 375b. With them Sato's viscosity is off unless it is set: both describe the same turbulence.
- **An own k and ε or ω for every dispersed phase** (`dispersed = "own"`, the default). Each phase solves the equations of the case's model with its own velocity, density, mass flux and fraction-weighted face viscosity, and an exchange term relaxes its k and ε (or ω) at the rate 2/τ_r to the response of one of its particles to the liquid's eddies: k_k → R k_l with Tchen's ratio R = (b² + η)/(1 + η), b = (1 + C_A)/(ρ_k/ρ_l + C_A), τ_r = (ρ_k + C_A ρ_l)/(K/α_k), η the ratio of the eddies' Lagrangian time 1.5 C_μ k/ε to τ_r. For 3 mm air bubbles b = 3 and k_air is 3.4 to 4.9 times the water's k in the pipe. The phase's own eddy viscosity enters its momentum equation. `dispersed = "liquid"` keeps the borrowed viscosity.

The checks:

| Check | Result |
|---|---|
| Unit: C_k, the ε source, Tchen's ratio | C_k = 0.18 Re^0.23 capped at 1; S_ε/S_k = 0.3 C_D |u_r|/d to 1e-12; R → b² for fast eddies, → 1 for slow ones, and R equals the spectral integral of an exponential correlation to 1e-6 |
| Bubble column (gas rising through water at rest, k-ε, 300 steps), every cell against the closed-form balance | the bubbles' source S_k to 8e-7, the water's ε to 5e-5 and k to 5e-5 of their balance (production of the bubbles = dissipation), the air's own k to 4e-6 of the root of its exchange balance, the air's ν_t within 2 %; with `dispersed = "liquid"` the same water to 1e-6 |
| Restart | 20 + 20 steps from `restart.h5` against 40 in one: identical (0 difference in every field of the pipe; the column test asks for 1e-9) |
| Refusals | TWF001 without a turbulence model or with a negative `added_mass`; TWF002 for an own model with the ζ-f family |
| Wang et al. pipe, j_G = 0.1 m/s, 2000 steps (first image) | gas flux at L/D 35: 0.100 of 0.1, water 1.080 of 1.08; core void 0.047 (measured 0.038, before 0.022), wall peak 0.138 at r/R 0.93 (measured 0.16 at 0.96, before 0.32) |
| Wang et al. pipe, j_G = 0.4 m/s, 2000 steps (both images) | gas flux 0.400 of 0.4, water 1.080; core void 0.219 (measured 0.118, before 0.114), wall peak 0.315 at r/R 0.93 (measured 0.42, before 0.93); water's k at the axis 0.041 m²/s² (before 0.002), the air's 0.176 |

The bubbles' source turns the water from nearly laminar in the core (k 0.002 before, with Sato's viscosity only) into the turbulence of a bubbly pipe (0.04, a fluctuation of about 0.16 m/s), and the turbulent dispersion that follows from it pushes the wall peaks back into the core: at j_G = 0.1 m/s the profile now follows the measured points to the wall within 0.01 to 0.02 but for the outermost point; at 0.4 m/s the wall peak, more than twice the measured one before, is now 25 % below it, and the core is twice as high as measured.

What the numbers do not show, said plainly:

- **The core at j_G = 0.4 m/s and the data.** The measured profile at 0.4 m/s holds a void of only 0.17 on the area mean (0.067 at 0.1 m/s; the model 0.246 and 0.073). With a gas flux of 0.4 m/s that would need a mean slip of about 1 m/s, four times the rise velocity of 3 mm bubbles, unless most of the gas sits in a thin wall layer between the last measured point and the wall. A model that keeps the gas flux (to 0.1 % here) and a slip near the rise velocity cannot reach the measured core and the measured wall peak at once; at 0.1 m/s the means agree within 10 %.
- **The own turbulence of the air changes nothing measurable here.** The run with `dispersed = "liquid"` gives the same void and the same water's k as the run with the own k of the air to four digits; it costs 2.2 times the turbulence time (the turbulence 40 % of the two-fluid time against 22 %, the run 25 % longer). For gas bubbles the air's viscous stress is small against its drag; the own model matters for heavier dispersed phases (drops, a second liquid) and for the sources of the size groups that follow (MP6).
- **Little data for the phase-to-phase terms.** The exchange term (Tchen's response with an exponential correlation, at the rate 2/τ_r), the production of a dispersed phase by its own shear and its wall treatment are theory, not fitted to measurements: measured fluctuations of bubbles or drops in a pipe are scarce. The data of Hosokawa & Tomiyama (2009), with the liquid's fluctuations in bubbly pipes, could not be reached from here. Treat `k_<name>` as a model result. The constants of Ma et al. were fitted to direct simulations of channel flow at void fractions up to about 0.03 and bubbles that stay spherical; the pipe at 0.4 m/s is past both.
- Transient BDF1, one process. The own models of the phases solve on the host's device like the liquid's model; no GPU run.

```sh
python3 tools/check/two_fluid_turbulence.py        # every check above, one line per step
target/release/foehn flow examples/cases/flow/bubbly_pipe_wang_jg01_bit.toml --out output/bubbly_pipe/jg01_bit
target/release/foehn flow examples/cases/flow/bubbly_pipe_wang_jg04_bit.toml --out output/bubbly_pipe/jg04_bit
target/release/foehn flow examples/cases/flow/bubbly_pipe_wang_jg01.toml --out output/bubbly_pipe/jg01
target/release/foehn flow examples/cases/flow/bubbly_pipe_wang_jg04.toml --out output/bubbly_pipe/jg04
python3 -m tools.plot.two_fluid turbulence docs/figures/gallery output/bubbly_pipe
```

<a id="two-fluid-energy"></a>
## 407b. Heat of every phase: gas that expands as it rises, superheated water that flashes

<img src="../figures/gallery/two_fluid_energy.png" alt="Left, three maps of a vertical channel 5 m high and 50 mm wide, laid on its side with the height from 0 to 5 m to the right and the width stretched, air bubbles rising through water to an outlet at 0.5 bar. Top, the gas fraction: blue, 0.05, at the inlet, through cyan, green and yellow to dark red, 0.097, at the top. Middle, the air density: red, 1.11 kg/m³, at the bottom, falling through yellow and green to dark blue, 0.58, at the top. Bottom, the gas volume flux: blue, 0.017 m/s, at the bottom, rising to dark red, 0.031, at the top. Right, the ratios to the bottom cell over the height: the gas volume flux climbs from 1 to 1.92 on top of the dashed ideal-gas curve p_bottom/p, while the gas mass flux stays within 1 % of 1 to the top." width="800" height="420">

<img src="../figures/gallery/two_fluid_flashing.png" alt="Three plots. Left, air bubbles of 2 mm at 350 K in water at 300 K: the temperature difference falls from 50 K to 0 in 0.1 s, the dots of the run on the exact exponential curve with lambda 62.0 per second. Middle, superheated water at 10 bar: the water temperature above saturation falls from 0.5 K to 0 within 0.8 s, the steam stays at zero, the dashed line of saturation. Right, the steam made rises along an S-curve to 0.90 kg per cubic metre of box by 0.8 s and stays there, below the dashed line 0.95 of the superheat of all the water; title: heat balance closed to 1.7e-04." width="800" height="242">

Before stage MP5c the two-fluid model had a temperature only with wall boiling (MP4), for one vapour, at one system pressure, with constant densities. `[two_fluid.energy]` gives every phase its own temperature, lets each phase's density follow its pressure and temperature, and lets a vapour evaporate from and condense into the liquid at the saturation temperature of the local pressure. Without the table a case runs as before, bit for bit.

- **A temperature per phase.** The liquid and every dispersed phase solve the temperature form of their enthalpy with their own c_p and conductivity (and the turbulent conductivity c_p μ_t/Pr_t), convected with their own mass flux, heat capacity α ρ c_p. Heated walls (`heat_flux`) feed the liquid.
- **Heat between the phases.** Each dispersed phase exchanges heat with the liquid through two resistances in series: Ranz & Marshall on the liquid side (Nu = 2 + 0.6 Re^½ Pr^⅓) and conduction inside the bubble or drop (Nu = 2, `inside_nusselt`), on the interface area 6α/d. The exchange of all phases is solved per cell implicitly at once: the heat of a cell is kept to round-off and no step overshoots, however small the bubbles.
- **Densities of pressure and temperature.** `density = "ideal-gas"` (with `molar_mass`) or `"if97"` (steam of IAPWS-IF97 for a dispersed phase, liquid water for the liquid's `liquid_density`), at the absolute pressure p_op + p + ρ_l g·(x − x_ref). The momentum keeps the reference density of each phase; the change of ρ along the path of a phase enters its fraction and the volume continuity as −(α/ρ) Dρ/Dt, the pressure part of the time derivative implicit in the pressure equation (α ψ V/(ρ Δt) on its diagonal, ψ = ∂ρ/∂p). The first build applied it a step late and the 5 m column diverged in nine steps: the gas cushion and the incompressible water column form a stiff spring.
- **Phase change at the local saturation temperature** (`phase_change = "<vapour>"`). The interface of the vapour sits at T_sat(p) of IAPWS-IF97 in each cell; the heat that reaches it from the liquid and the vapour makes vapour (or condenses it), divided by the enthalpy jump of the mass that crosses, as in MP4. So a liquid that is superheated by a pressure drop flashes: the starting point of cavitation (step 36).

The checks:

| Check | Result |
|---|---|
| Kernel: densities, ψ, Ranz–Marshall at rest, implicit exchange, phase change | ideal gas exact, IF97 water at 20 °C 998.2 and saturated steam at 1 bar 0.590 kg/m³, ψ against finite differences to 1e-9 (gas) and 1e-3 (water); the exchange keeps Σ C T to 1e-15; a superheated liquid evaporates, a subcooled one condenses with α > 0 at any step |
| Air at 350 K in water at 300 K, at rest (left of second image) | the temperature difference is 50 K/(1 + λΔt)ⁿ, λ = 62.0 1/s, to 1e-13 (the test asks for 1e-9), the exponential to O(Δt); the heat of the box kept to 1e-15 |
| The same box with 1 kW/m² through one wall | heat content grows by the wall heat, balance closed to 1e-10 |
| 5 m air column at 0.5 bar (first image), 30 s | gas mass flux constant to 1.0 % from bottom to top (0.64 % on a mesh twice as fine) while its volume flux grows 1.918 times (the ideal-gas ratio of the cell pressures is 1.898) |
| Water at 10 bar, 0.5 K superheated, steam bubbles of 0.2 mm, 3 s (second image) | water and steam settle at 453.0356 K = T_sat(10 bar) of IF97 to 1e-9 K; heat balance with the latent part of the steam closed to 1.7e-4 of the heat moved, 9.1e-5 with half the step (first order: the rate lags one step, as in MP2 and MP4); 0.90 kg/m³ of steam made (0.95 would take the superheat of all the water; part of it leaves the box before it flashes) |
| Restart | 30 + 30 steps of the flashing box from `restart.h5` against 60 in one: identical |
| Old two-fluid cases without the table | the column, the three-phase column, the oil and water box, the air and steam pipe, Bartolomei B5 and the Wang pipe with the turbulence of the phases: every table identical to the build before |

What is open, and said plainly:

- **The momentum keeps the reference density.** The drag, buoyancy and inertia of a phase use the density of `[two_fluid.gas]` or `[[two_fluid.phase]]`, not ρ(p, T): in the column the air at the top is half as dense as its momentum assumes. For gas bubbles in a liquid the drag balance hardly depends on it; for a gas phase that carries the flow it would.
- **No pressure work.** The temperature equations have no α Dp/Dt term: a gas that expands without heat from the liquid would not cool. In the column the water keeps the gas at its temperature, so it does not show; a fast expansion of a gas-rich flow would.
- **Convection of the density is first order.** The u·∇ρ part of the volume source uses the upwind density; with 100 cells over 5 m the mass flux drifts by 1.0 % up to the outlet cell, with 200 cells by 0.64 %.
- **The phase change is for water** (IF97) and its rate lags one step; `[two_fluid.boiling]` and `[two_fluid.energy]` cannot be used together yet (the wall boiling keeps its own energy equations at one system pressure). Transient BDF1, one process; the GPU entries of the new kernels are built but were never run on a GPU.

```sh
python3 tools/check/two_fluid_energy.py        # every check above, one line per step
target/release/foehn flow examples/cases/flow/two_fluid_expanding_column.toml --out output/two_fluid_energy/column
target/release/foehn flow examples/cases/flow/two_fluid_heat_relaxation.toml --out output/two_fluid_energy/relaxation
target/release/foehn flow examples/cases/flow/two_fluid_flashing_box.toml --out output/two_fluid_energy/flashing
python3 -m tools.plot.two_fluid energy docs/figures/gallery output/two_fluid_energy
```

<a id="two-fluid-cavitation"></a>
## 407c. Cavitation: bubbles that grow at the Rayleigh–Plesset speed, a slot orifice that chokes

<img src="../figures/gallery/two_fluid_cavitation.png" alt="Left, three maps of the flow through a sharp-edged slot, 1 mm wide in a channel 4 mm high, half of it drawn above the symmetry line, the plate in grey from 0 to 2 mm. Top, the vapour fraction: blue, 0, almost everywhere; a thin red layer under the plate that starts at its sharp edge and runs 1.8 mm into the slot, and a red cloud shed from it between 3.5 and 6.5 mm, up to 0.95. Middle, the pressure above the vapour pressure: red, 49 kPa, upstream, falling through yellow and green at the edge to dark blue, near zero, in the slot and behind it, rising to light blue near 10 kPa towards the outlet. Bottom, the liquid speed: blue at rest behind the plate, a red jet of 10 m/s that contracts behind the edge and runs along the symmetry line, with a slow eddy above it. Right, the pressure along the symmetry line for outlets at 12 kPa (3 ms) and 8 kPa (4 ms, CV2b): both start at the same upstream pressure of 52 kPa and fall through the slot to the dashed vapour pressure; at 12 kPa the pressure recovers in two steps behind the collapsing clouds, at 8 kPa it stays at the vapour pressure to near the outlet." width="800" height="456">
<img src="../figures/gallery/two_fluid_cavitation.png" alt="Left, three maps of the flow through a sharp-edged slot, 1 mm wide in a channel 4 mm high, half of it drawn above the symmetry line, the plate in grey from 0 to 2 mm. Top, the vapour fraction: blue, 0, almost everywhere; a thin red layer under the plate that starts at its sharp edge and runs 1.5 mm into the slot, and a red cloud shed from it between 3.5 and 6.5 mm, up to 0.94. Middle, the pressure above the vapour pressure: red, 48 kPa, upstream, falling through yellow and green at the edge to dark blue, near zero, in the slot and behind it, rising to light blue near 10 kPa towards the outlet. Bottom, the liquid speed: blue at rest behind the plate, a red jet of 10 m/s that contracts behind the edge and runs along the symmetry line, with a slow eddy above it. Right, the pressure along the symmetry line for outlets at 12 kPa (3 ms) and 8 kPa (2.5 ms): both start at the same upstream pressure, fall through the slot to the dashed vapour pressure and recover to their outlets." width="800" height="456">

<img src="../figures/gallery/two_fluid_cavitation_box.png" alt="Two plots. Left, the bubble diameter in a box opened at 1000 Pa against time: the dots of the run lie on the straight black line of Rayleigh and Plesset, from 10 micrometres to 1.88 mm in 1 ms. Right, the mean vapour fraction of the box rising to 0.020 in 1 ms (0.029 in the lowest cell), and the number of bubbles in it falling to 0.57 of those at the start as the vapour pushes water and bubbles out of the open top." width="800" height="303">

Stage CV1 of step 36 ([requirements](../requirements/step36-cavitation.md), D470 to D477) puts cavitation into the two-fluid model: the vapour is a dispersed phase of IF97 steam on the full enthalpy of stage MP5c, and its bubbles grow and collapse with the pressure of each cell.

- **Rayleigh–Plesset rate.** A bubble below the vapour pressure grows with Ṙ = √(2/3 |p_v − p|/ρ_l) (inertia, without surface tension and viscosity), above it collapses at the same speed. The rate of a step integrates the bubble's growth over the step exactly (the nuclei fill first), so a step of any length lands on the growth curve. Γ = ρ_v Δα_v/Δt enters the volume continuity, its pressure derivative on the diagonal of the pressure matrix, and is recomputed in every outer iteration; it never takes more volume than the liquid of the cell or condenses below `condensation_floor`.
- **Transported bubble number.** The number of bubbles per volume n moves with the vapour's velocity (explicit, conservative, upwind, sub-stepped like the fractions) and enters with `nuclei_density` at the inlets. The bubble size is d = (6α_v/(πn))^⅓ between `nucleus_diameter` and `maximum_diameter` (larger bubbles break up: n grows). Drag, lift and wall force take that size, cell by cell.
- **Heat.** The liquid gives the latent heat of the vapour made at the interface temperature (T_sat(p_v), or the liquid's temperature with `vapour_pressure = { liquid = "water" }`, p_v = p_sat(T_l) of IF97); the vapour then exchanges heat with the liquid like any MP5c phase, and the heat ledger stays closed.

| Check | Result |
|---|---|
| Kernel: the Rayleigh–Plesset speed, the exact step, bounds, size, heat, vapour pressure | the rate equals ρ_v n π d² Ṙ for a short step and its derivative the finite difference to 1e-5; steps follow a growing and a collapsing bubble exactly; the heat of the mass transfer is kept; p_sat(293.15 K) = 2339 Pa |
| Box of 0.5 mm, water with 10⁷ nuclei of 10 µm per m³, opened at 1000 Pa (second image), 1 ms | the bubble diameter of every step on the growth at the cell's pressure to 4.3e-4 (1.3e-3 of the line at the outlet pressure), 1.88 mm after 1 ms; heat ledger closed |
| The same box at 5000 Pa with 1 % vapour | the bubbles of 1.24 mm collapse at Ṙ = 1.33 m/s (the first step on the Rayleigh–Plesset shrinkage to 2e-3) and are gone after 0.47 ms; what condensed plus what left through the outlet is the vapour that was there to 0.2 % (test band 1 %) |
| Restart | 50 + 50 steps of the box from `restart.h5` against 100 in one: vapour, bubbles and size identical |
| Slot orifice (first image), 1.6 m/s into a slot of a quarter of the channel, 3 ms, outlet at 12 kPa and at 8 kPa | vapour at the sharp edge, as a thin layer 1.5 mm into the slot and as a cloud shed between 3.5 and 6.5 mm (α_v up to 0.94); the upstream pressure p₁ is 50.94 kPa at 12 kPa and 51.07 kPa at 8 kPa (2.0 to 2.5 ms), 0.24 % apart: the slot chokes; K = 1.248, C_d = 0.725, C_d/√K = 0.649 against 0.611 for the contraction of a sharp slot (6 % high on this mesh) |

What is open, and said plainly:

- **The orifice is a plane slot, not Nurick's round orifices.** Its check is the choking that Nurick's correlation describes, C_d = C_c √K with the contraction of a sharp slot, not his measured points; the round orifice (axisymmetric) and the cavity length come with the measured cases of CV2.
- **Hord's cryogenic ogive (V13) moved to CV2**: it needs nitrogen and hydrogen properties, and this version has water (IAPWS-IF97) only (CAV001 for any other liquid).
- **Inertia only.** The growth speed leaves out surface tension, viscosity and the bubble's wall acceleration: right for bubbles above about 10 µm and pressure differences of kPa; the incubation of very small nuclei is not modelled. The nuclei are not consumed: where all vapour condenses, the bubbles stay as nuclei.
- **The velocity of the bubbles carries their number.** Where the vapour slips strongly (vortex cores, pressure minima) bubbles gather, as they do, but no break-up by shear or coalescence changes their number besides `maximum_diameter`; size groups (MP6) may replace the one size.
- **No sheet cavities yet.** The rate stops at 90 % vapour in a cell (a cell without liquid has no row of the liquid momentum); sheet cavities need the blending of the continuous phase (MP5e) with cavitation, CV2. *(CV2: up to 99 % with the blending, [407m](#two-fluid-cavitation-venturi).)*
- **Dense vapour clouds can break the run.** With the outlet at 8 kPa the slot runs to 2.77 ms and then diverges in the vapour inside the slot (α_v about 0.94, the pressure solver at its iteration limit, Courant number 1.09 there; 300 in place of 100 pressure iterations fail at the same step, half the time step is not tried yet), so the check stops it at 2.5 ms; at 20 kPa a run diverged at 2 ms in the outlet corner, where the liquid fraction fell to 1e-32 and k-ω SST lost its strain rate. Both need the sheet-cavity work of CV2 (liquid fraction near zero) before longer runs. *(CV2: 20 kPa runs; 8 kPa still diverges, [407m](#two-fluid-cavitation-venturi).)* *(CV2b: the cause was the weak drag of the 0.1 mm drops in cells where the vapour is continuous; drops of 10 µm run 8 kPa to 4 ms, [407n](#two-fluid-cavitation-cryogen).)*
- **The outer iterations do not converge once vapour forms.** In the orifice every step stops at the cap of 10 outer iterations with a continuity residual of about 2e-4 (3 iterations before inception), so the run's volume account of its last step is 4.9e-4 (12 kPa) and 7.5e-3 (8 kPa), against the 1e-6 the run checks; the check tool judges it to 2e-2 and says so. A rate linear in the last pressure correction did not help and was taken out; the stiff ∂Γ/∂p near p_v (∝ 1/√|p_v − p|) is the suspect, work for CV2. *(CV2: the rate and the volume sources are corrected with the pressure correction; about 6 outer iterations per step, volume account 7e-12, [407m](#two-fluid-cavitation-venturi).)*
- **No sheet cavities yet.** The rate stops at 90 % vapour in a cell (a cell without liquid has no row of the liquid momentum); sheet cavities need the blending of the continuous phase (MP5e) with cavitation, CV2.
- **Dense vapour clouds can break the run.** With the outlet at 8 kPa the slot runs to 2.77 ms and then diverges in the vapour inside the slot (α_v about 0.94, the pressure solver at its iteration limit, Courant number 1.09 there; 300 in place of 100 pressure iterations fail at the same step, half the time step is not tried yet), so the check stops it at 2.5 ms; at 20 kPa a run diverged at 2 ms in the outlet corner, where the liquid fraction fell to 1e-32 and k-ω SST lost its strain rate. Both need the sheet-cavity work of CV2 (liquid fraction near zero) before longer runs.
- **The outer iterations do not converge once vapour forms.** In the orifice every step stops at the cap of 10 outer iterations with a continuity residual of about 2e-4 (3 iterations before inception), so the run's volume account of its last step is 4.9e-4 (12 kPa) and 7.5e-3 (8 kPa), against the 1e-6 the run checks; the check tool judges it to 2e-2 and says so. A rate linear in the last pressure correction did not help and was taken out; the stiff ∂Γ/∂p near p_v (∝ 1/√|p_v − p|) is the suspect, work for CV2.
- The MP5b turbulence of the phases with cavitation is not yet checked; transient BDF1 only, one process; the GPU entries of the new kernels are built but were never run on a GPU.

```sh
python3 tools/check/two_fluid_cavitation.py        # every check above, one line per step
target/release/foehn flow examples/cases/flow/two_fluid_cavitation_box.toml --out output/two_fluid_cavitation/box
target/release/foehn flow examples/cases/flow/two_fluid_cavitation_orifice.toml --out output/two_fluid_cavitation/orifice
target/release/foehn flow examples/cases/flow/two_fluid_cavitation_orifice.toml --out output/two_fluid_cavitation/orifice_8kpa --set boundary.xmax.pressure=8000.0 --set initial.pressure=8000.0 --set time.steps=1250
python3 -m tools.plot.two_fluid cavitation docs/figures/gallery output/two_fluid_cavitation
```

<a id="two-fluid-cavitation-venturi"></a>
## 407m. Cavitation in a venturi: a vapour sheet behind the throat, against X-ray void fractions

<img src="../figures/gallery/two_fluid_venturi.png" alt="Four maps of the Delft venturi from 12 mm before its throat to 65 mm after it, the axisymmetric nozzle drawn mirrored about its axis, the walls in grey, white dotted lines at the six stations of the X-ray profiles. First, the time-mean vapour fraction from 10 to 20 ms: blue, no vapour, in the core; a short cyan layer at the wall just behind the throat edge, and a faint band of up to about 0.2 a little away from the wall from 20 mm to beyond 60 mm, the track of the clouds that the sheet sheds. Second, the vapour fraction at 20 ms: a small sheet at the throat edge and a red cloud of up to 0.8 near the wall at 60 mm. Third, the pressure above the vapour pressure: dark red, 90 kPa, before the throat, dark blue, the vapour pressure, at the throat edges, rising through cyan, green and yellow to orange along the cone and falling to blue again at 60 mm, where the cloud is. Fourth, the liquid speed: the jet of the throat, 13 to 16 m/s in red and orange, fills the cone to about 30 mm, slow dark blue liquid along the walls under the sheet and the clouds, and a second fast region on the axis at 55 to 65 mm." width="641" height="1133">

<img src="../figures/gallery/two_fluid_venturi_profiles.png" alt="Six plots, one per station x/L from 0.068 to 0.445, of the void fraction against r/R(x) from the axis to the wall: grey dots the X-ray measurement, a coloured line the time mean of the run. At 0.068 both rise near the wall, the measurement to 0.45 at r/R 0.93, the run to 0.25 at the wall (cross-section means 0.086 and 0.037). At 0.143 the measurement has a broad layer up to 0.31, the run little vapour (0.090 and 0.007). From 0.219 on the run has a peak of 0.19 falling to 0.07 at r/R 0.83 to 0.70 where the measurement is flatter and wider; their means agree: 0.070 and 0.033, 0.045 and 0.040, 0.027 and 0.028, 0.017 and 0.016." width="800" height="438">

Stage CV2 of step 36 ([requirements](../requirements/step36-cavitation.md)) takes the cavitation of [407c](#two-fluid-cavitation) from bubbles to sheet cavities and to a measured case: the converging-diverging nozzle of Jahangir, Hogendoorn and Poelma (2018), whose time-averaged void fractions Jahangir et al. (2019) measured with X-ray tomography and published under CC0.

- **The volume account closes.** After each pressure solve the cavitation rate and the volume sources of compressible phases are corrected with the pressure correction, linear in it as in the pressure rows, so that the fractions carry the volume of the corrected fluxes. In the slot of 407c the outer iterations now converge in about 6 per step once vapour forms (CV1: at the cap of 10 with a continuity residual of 2e-4) and the volume account of the run is 7e-12 (CV1: 4.9e-4).
- **The chord slope.** Γ ∝ √|p_v − p| has an infinite slope at p_v; the pressure rows take the chord through p_v where it is steeper than the tangent (Patankar's rule for a source that changes sign), so a correction that crosses p_v cannot overshoot.
- **Saturated vapour in the bubbles.** As in the Rayleigh–Plesset model the bubbles hold vapour at its saturation pressure, ρ_v = ρ''(T) of IF97 (0.0173 kg/m³ at 20 °C), whatever the pressure of the liquid around them. Vapour above its saturation pressure, where IF97 has no vapour state, is an ideal gas from the saturation state for any other use of `density = "if97"` (the venturi blew up in its first step before).
- **Sheet cavities.** With the blending of the continuous phase (MP5e) a cell may hold up to 99 % vapour (`vapour_max`, 90 % without blending): in the sheet the vapour becomes the continuous phase and the liquid its droplets.

| Check | Result |
|---|---|
| Kernel: bounds, the chord, the rate after the pressure correction, the saturated vapour | the rate stops at `vapour_max` (0.9, or 0.99 with blending) and at the condensation floor with no slope where a bound acts; a correction to p_v gives no rate, one of 1 % the rate of the new pressure to 0.6 %, a large one stays within the bounds; the bubbles' density equals IF97's ρ'' at 280 to 450 K at every pressure, with no compressibility |
| Slot orifice of 407c at 12 kPa (3 ms) and 8 kPa (2.5 ms), CV2 build | about 6 outer iterations per step once vapour forms (CV1: at the cap of 10); volume account of the run 7e-12 at 12 kPa and 6e-10 at 8 kPa (CV1: 4.9e-4 and 7.5e-3); p₁ 51.0 and 51.1 kPa (0.3 % apart: choked), K 1.248, C_d/√K 0.648 and 0.647 |
| The same slot at 20 kPa, 3 ms | runs through (CV1 diverged at 2 ms in the outlet corner); p₁ 51.0 kPa, K 1.569, C_d 0.812, C_d/√K 0.648: the slot is choked even at 20 kPa; volume account 3.5e-9 |
| Box of 407c opened at 1000 Pa, bubbles of saturated vapour | the growth on the Rayleigh–Plesset line as before (1.88 mm after 1 ms), heat ledger 1.0e-3 |
| Box at 5000 Pa with 1 % vapour, the collapse heat ledger (open in CV1) | the vapour mass closes (condensed plus out); the heat ledger is off by 6 % (9.6 % with the CV1 density), and that is the share of the vapour volume that left through the open top while liquid came in: the boundary faces of the fraction transport (MP5a), not the cavitation; 12 outer iterations at 1e-12 give the same |
| Delft venturi at σ = 1.0 (images), 20 ms, mean of the fields after 10 ms | the sheet grows at the throat edge, its re-entrant jet cuts it off and it sheds clouds that collapse downstream (first image). Time-mean void at the six X-ray stations (second image): cross-section means 0.037, 0.007, 0.033, 0.040, 0.028, 0.016 against 0.086, 0.090, 0.070, 0.045, 0.027, 0.017 measured; the sheet (mean void above 0.02) ends at x/L 0.37, as measured. Near the throat the run has less than half the measured void (a thinner sheet), downstream its clouds lie in a band at r/R ≈ 0.8 where the measured void is wider and flatter. A run that took the start-up to 5 ms with 10 µs steps gives the same means to 0.001. The outer iterations stay at their cap of 10; the volume account is about 1e-11 on most steps, 4.9e-6 on the last one, so the run ends with status 2 (failed-checks, above its own 1e-6). About 1.5 h on one core |

What is open, and said plainly:

- **Dense vapour clouds still break runs.** The slot at 8 kPa diverges in the cloud shed behind the plate after 2.8 ms at 2 µs steps (3.1 ms at 1 µs). Tried without a cure: half the time step, the blending (3.8 ms), a cap of 0.99, five times smaller bubbles (stronger drag, near no slip: 2.4 ms, sooner), three to four times the pressure iterations, 30 outer iterations (they stop at 7 to 11 by their tolerance; the same step fails) and the saturated vapour. Before it fails the continuity residual of the steps grows over about 100 steps from 4e-4 to 2e-2 and the pressure solver needs up to 800 iterations; the cloud is small (vapour about 1 % of the domain). **Without turbulence the same slot runs to the end of the test, 3.6 ms**, with five times more vapour than the turbulent runs had when they failed: the coupling of k-ω SST with the vapour of the cloud is the lead for CV2b. The check tool stops the 8 kPa run at 2.5 ms. *(CV2b: not SST; laminar runs broke too, at 3.8 ms. The 0.1 mm drops of the vapour-continuous cells held the vapour too loosely; with drops of 10 µm the slot runs to 4 ms, [407n](#two-fluid-cavitation-cryogen).)*
- **The volume account of the venturi.** There the outer iterations stay at their cap of 10 (continuity residual 3e-3 to 9e-3, the slot converges in about 6), and the account of single steps reaches 5e-6 although it closes to 1e-11 on most: the 20 ms run ends with status 2 because its last step's 4.9e-6 is above the run's 1e-6. The check tool reports it as open (CV2b).
- **The venturi is a wedge.** The re-entrant jet and the shedding of the sheet are three-dimensional; the mean over 10 to 20 ms holds about one cycle of the sheet. σ = 0.40 (the bubbly shock) is set up (`--set boundary.outlet.pressure=39808.0 ...`, data in the same file) but not run. *(CV2b: run to 20 ms, [407n](#two-fluid-cavitation-cryogen).)*
- **Rouse–McNown (V4), NACA 66 (V7) and Hord's cryogenic ogive (V13) move to CV2b**: the Rouse–McNown pressures are published in figures only (to be digitised), and Hord's cases need the properties of liquid nitrogen and hydrogen (water only, IAPWS-IF97).
- Transient BDF1, one process. On an RTX 2080 the first 40 steps agree with the CPU to 5e-12 of the range and run 4.7 times as fast ([493](benchmarks.md#host-work-threads)); the whole run was done on the CPU only.

```sh
python3 tools/check/two_fluid_cavitation.py --long      # every check above, one line per step
target/release/foehn flow examples/cases/flow/two_fluid_cavitation_venturi.toml --out output/two_fluid_cavitation/venturi
python3 examples/studies/venturi_delft/compare.py output/two_fluid_cavitation/venturi --from 0.01
python3 -m tools.plot.two_fluid venturi docs/figures/gallery output/two_fluid_cavitation/venturi 0.01
```

<a id="two-fluid-cavitation-cryogen"></a>
## 407n. Cavitation in liquid nitrogen on Hord's ogive, dense vapour clouds that keep running, the bubbly shock of the venturi

<img src="../figures/gallery/two_fluid_hord_ogive.png" alt="Four maps of liquid nitrogen flowing from left to right past Hord's quarter-caliber ogive, from 4 mm before its nose to 40 mm behind it, the axisymmetric tunnel mirrored about its axis, the body in grey. First, the time-mean vapour fraction from 5 to 6 ms: a thin red sheet starts just behind the rounded nose on both sides and grows into a cavity of yellow, green and cyan that ends at about 20 mm. Second, the time-mean liquid temperature below the inflow's 83 K: blue and cyan, 0.5 to 0.7 K colder, under the cavity, yellow and orange at its closure, and a faint dark red wake along the body. Third, the pressure above the vapour pressure of the local liquid at 6 ms: red, 300 kPa, at the stagnation point of the nose, dark blue, the vapour pressure, over the whole cavity, then cyan, green and yellow-green as the pressure recovers behind it. Fourth, the liquid speed: a red ring of 28 to 30 m/s around the shoulder of the nose, dark blue slow liquid inside the cavity, and orange-yellow flow of about 22 m/s behind it." width="677" height="1089">

<img src="../figures/gallery/two_fluid_hord_ogive_wall.png" alt="Two charts against the distance from the nose, 0 to 45 mm. Top, the pressure: the run's wall pressure, a blue line, stays flat at 174 to 178 kPa under the cavity, below the dotted vapour pressure of the inflow at 187.5 kPa, and rises steeply from 17 mm to 342 kPa at 20 mm, then levels at 332 to 343 kPa; a dashed blue line, the vapour pressure of the wall liquid, lies just under it in the cavity and rises to 186 kPa behind it. Hord's red dots lie at 163 and 166 kPa at the first two taps, 173 at the third, 228 kPa on the run's steep rise at 18.5 mm and 336 kPa near the run's line at 29 mm; his open squares, the vapour pressure at his wall temperatures, lie between 159 and 181 kPa. Bottom, the temperature: the run's wall liquid, a teal line, is 82.3 K at the nose, warms to 82.5 K at 13 mm and to 83.0 K at the closure, then 82.8 to 82.9 K behind it; Hord's red dots are colder, 81.4 and 81.7 K at the first two thermocouples, 82.35 K at 13 mm and 82.7 K behind the cavity." width="800" height="640">

<img src="../figures/gallery/two_fluid_venturi_s040.png" alt="Four maps of the Delft venturi at the cavitation number 0.40, from 12 mm before its throat to 90 mm after it, the axisymmetric nozzle mirrored about its axis, the walls in grey, white dotted lines at the six stations of the X-ray profiles of this regime. First, the time-mean vapour fraction from 10 to 20 ms: a red layer along the wall from the throat edge, thinning into a yellow and cyan band that reaches beyond 85 mm at r about 11 mm. Second, the vapour fraction at 20 ms: a red sheet of up to 0.95 along both walls from the throat to the end of the picture, wavy at its inner edge. Third, the pressure above the vapour pressure: dark red, 90 kPa, before the throat, and dark blue, the vapour pressure, in the whole cone behind it. Fourth, the liquid speed: a red jet of 13 to 16 m/s from the throat through the whole cone, slow blue liquid between the jet and the walls where the sheet lies." width="600" height="1001">

Stage CV2b of step 36 ([requirements](../requirements/step36-cavitation.md)) takes the cavitation of [407c](#two-fluid-cavitation) and [407m](#two-fluid-cavitation-venturi) to a liquid other than water, to clouds that turn their cells almost fully to vapour, and to the second regime of the Delft venturi.

- **Cryogens in the liquid library.** Nitrogen and parahydrogen join water and the fuels of the library (fits to the saturation tables of the NIST WebBook: vapour pressure within 7e-5 and 1e-3, liquid density within 2e-5, latent heat within 5e-3). `vapour_pressure = { liquid = "nitrogen" }` takes p_v(T_l) and h_fg(T_l) of the library, and `density = "saturated"` gives the bubbles the saturated vapour density ρ''(T), by Clausius–Clapeyron from the fits (7.42 and 12.77 kg/m³ at 82 and 88 K, NIST 7.424 and 12.770).
- **The thermal bound.** A cryogen's vapour is hundreds of times denser than water vapour at room temperature, so the latent heat of the vapour made or condensed moves the temperature of the liquid strongly. One step may now take the liquid of a cell at most to the saturation temperature of the cell's pressure T_s(p): growth stops where p_v(T_l) has fallen to p, condensation where the liquid has warmed to T_s(p); where the bound acts its own slope C_l/(h_fg Δt dp_s/dT) goes onto the pressure diagonal. Without it, vapour condensing in sheet cells with 1 % liquid heated that liquid by about 100 K in a step, past the critical temperature, and the first ogive run diverged. In water at room temperature the bound does not act (the slot runs the same to the last digit through its cloud).
- **The vapour's heat reaches the liquid implicitly.** Where the interface sits at the liquid's own temperature, the heat the vapour gives the interface goes into the liquid's equation with its slope on the diagonal, (h_g + Γ⁻ c_g)(T_g − T_l). Explicit, the exchange of a cell with a few per cent liquid (h_g Δt hundreds of times its heat capacity) swung the liquid to −700 K in the second ogive run. The sum of the heat sources is the same.
- **Dense clouds.** The slot of 407c at 8 kPa broke after 2.8 ms in CV2, and k-ω SST was the suspect. It is not the cause: without turbulence, but with the blending and drops of 0.1 mm, the run breaks at 3.8 ms, with SST at 2.3 ms (1 µs steps). In the vapour-continuous cells of the cloud the liquid is drops, and drops of 0.1 mm drag on the vapour of 0.02 kg/m³ so weakly that it runs away under the pressure gradient (2 km/s in the last valid state). Drops of 10 µm (`[two_fluid.blending] liquid_diameter = 1.0e-5`, a hundred times the coupling) keep the slot running through 4 ms at 1 and 2 µs steps.

| Check | Result |
|---|---|
| Kernel: the cryogens' saturation line, their saturated vapour, the thermal bound | nitrogen at 82 and 88 K and parahydrogen at 20 and 25 K on the NIST tables (p_s within 1.5e-3, ρ' within 3e-4, ρ'' within 8e-3), the inverse T_s(p) and the slope dp_s/dT; p_v(83 K) of nitrogen 187.5 kPa as Hord's table; one step of nitrogen vapour cools or heats the liquid exactly to T_s(p) where the bound acts, with its slope on the diagonal; water at 20 °C untouched |
| Slot orifice of 407c with drops of 10 µm in the vapour-continuous cells, 12 kPa (3 ms), 8 kPa (4 ms), 20 kPa (3 ms) | every run through, every check of the runs passed; p₁ 51.8, 51.6 and 51.8 kPa (0.3 % apart: choked), C_d/√K 0.643, 0.644, 0.643 (CV2 with drops of 0.1 mm: 0.648); volume account of the runs 1e-9 to 7e-9 |
| Refusals | CAV001 for a library liquid without `density = "saturated"` and for an unknown liquid (the message lists the library); CAV003 for a liquid temperature outside the triple to critical point of the liquid; TWF001 for `"saturated"` on the liquid or on a phase that is not the vapour of cavitation |
| Hord's ogive in liquid nitrogen, run 312D of NASA CR-2242 (first two images): 83 K, 23.5 m/s, outlet 353.5 kPa, k-ω SST, drops of 10 µm, steps of 1 µs to 6 ms; the first cell row on the body averaged over the fields of 5 to 6 ms | inlet 289.6 kPa (measured P0 287.5), K 0.474 (0.46); cavity 1.86 cm (1.52). Wall pressure at the five taps 174.1, 174.6, 177.3, 216.7, 331.7 kPa against 162.7, 166.2, 173.1, 228.2, 336.5; liquid temperature at the five thermocouples 82.33, 82.41, 82.54, 82.93, 82.84 K against 81.40, 81.69, 82.35, 82.66, 82.68. The thermal delay is there: the liquid under the cavity is 0.67 K colder than the free stream (Hord 1.60 K) and the cavity pressure at the first tap 13.4 kPa below the free stream's vapour pressure (Hord 24.8 kPa); the fourth tap lies on the pressure rise behind the closure in the run's mean (216.7 kPa) as in Hord's (228.2), and by 6 ms the cavity has grown past it |
| Delft venturi at σ = 0.40 (third image), outlet 39.8 kPa, 13.7 m/s in the throat, 20 ms | the sheet grows from the throat edge along the wall past 90 mm and has not shed (its vapour volume still rises by about 1e-8 m³ per ms, in the 2° wedge, at 20 ms); the whole cone is at the vapour pressure. Time mean of 10 to 20 ms against the X-ray profiles: cross-section means 0.288, 0.282, 0.258, 0.218, 0.147, 0.063 against 0.210, 0.252, 0.214, 0.158, 0.146, 0.099 at x/L 0.086 to 0.898; vapour (mean void above 0.02) to the last station, as measured. The run's void sits in a sheet along the wall (peaks 0.97 to 0.40 where the measurement has 0.85 to 0.24) and the measured void is spread over the cross-section; the volume account of the last step is 4.5e-5 (status 2, as at σ = 1.0) |

What is open, and said plainly:

- **The ogive's thermal delay is about half of Hord's, and its cavity too long.** The liquid under the cavity cools by 0.67 K against 1.60 K, so the vapour pressure in the cavity falls less and the cavity, at about the measured K, grows to 1.86 cm against 1.52 cm. In the experiment the vapour comes from a thin layer of liquid at the cavity surface, which cools far more than the liquid around it; the two-fluid cells mix that layer with the liquid of the whole cell (rows of 20 µm and more at the body). The run is also not steady at 6 ms: the cavity still grows slowly and the wall pressure in it rises by about 0.3 kPa per 0.1 ms. Hord's runs 312B and 312C (`compare.py --run`) are not run yet. *(CV3: 312B and 312C run, about half of Hord's delay in each; turbulent heat diffusion ruled out, the cause is the cell-mean liquid at the cavity surface, [454](#two-fluid-cavitation-thermal).)*
- **The ogive needs steps of 1 µs.** With 2 µs the vapour at the leading edge of the cavity ran away at 5.19 ms (a cell at the vapour cap next to the steep pressure rise of the nose); drops of 5 µm or a cap of 0.95 broke at the same cell and step, 1 µs went through. The run takes about 50 min on one core.
- **The bubbly shock needs a longer run.** At σ = 0.40 the measured regime is a cavity that a condensation shock cuts off and sheds as a cloud; the run's sheet is still growing after 20 ms, so the time mean is that of a growing cavity, not of the shedding cycle. A cycle of a cavity 80 mm long at 13.7 m/s takes some 40 ms; the run would need 100 ms or more (about 8 h on one core).
- **Rouse–McNown (V4) and NACA 66 (V7) are deferred.** The Rouse–McNown pressures are figures of a 1948 bulletin of the University of Iowa that this machine cannot fetch (its repository and the mirror behind a browser check); the Caltech report of Shen and Dimotakis has the NACA 66 data as raw listings and forbids commercial reproduction. The maintainer deferred both to a later stage (2026-12-12).
- The cryogens are in the cavitation only: the liquid's own density, viscosity, heat capacity and conductivity are the constants of the case at the inflow temperature, and parahydrogen has no case yet (Hord's hydrogen runs are a next check). *(CV3: hydrogen run 349B, wall temperatures as measured, [454](#two-fluid-cavitation-thermal).)* The venturi's volume account of single steps (5e-6, CV2) is not worked on.

```sh
python3 tools/check/two_fluid_cavitation.py --long      # every check above, one line per step
python3 examples/meshes/hord_ogive.py examples/meshes/hord_ogive.su2
target/release/foehn flow examples/cases/flow/two_fluid_cavitation_hord_ogive.toml --out output/two_fluid_cavitation/ogive
python3 -m tools.plot.two_fluid ogive docs/figures/gallery output/two_fluid_cavitation/ogive 0.005
target/release/foehn flow examples/cases/flow/two_fluid_cavitation_venturi.toml --out output/two_fluid_cavitation/venturi_s040 --set boundary.outlet.pressure=39808.0 --set initial.pressure=39808.0 --set 'boundary.inlet.velocity=["1.5222 * ramp(t)", 0.0, 0.0]'
python3 -m tools.plot.two_fluid venturi docs/figures/gallery output/two_fluid_cavitation/venturi_s040 0.01 0.4
```

<a id="two-fluid-cavitation-thermal"></a>
## 454. Thermal cavitation in liquid hydrogen and nitrogen on Hord's ogive

<img src="../figures/gallery/two_fluid_hord_ogive_349b.png" alt="Four maps of liquid parahydrogen flowing from left to right at 63.9 m/s past Hord's quarter-caliber ogive, from 4 mm before its nose to 40 mm behind it, the axisymmetric tunnel mirrored about its axis, the body in grey. First, the time-mean vapour fraction from 1.85 to 2.22 ms: a red and yellow sheet starts at the shoulder of the nose a little off the body and runs back to about 22 mm, cyan and green along its inner side. Second, the time-mean liquid temperature below the inflow's 21.33 K: dark blue, 0.5 K colder, along the body under the front of the cavity, green and yellow further back, red, the inflow temperature, outside the cavity and behind it. Third, the pressure above the vapour pressure of the local liquid at 2.22 ms: red, 200 kPa, at the stagnation point of the nose, dark blue over the cavity, green as the pressure recovers behind it. Fourth, the liquid speed: a red ring of about 80 m/s around the shoulder of the nose, dark blue slow liquid inside the cavity, and yellow-orange flow of about 65 m/s behind it." width="686" height="1089">

<img src="../figures/gallery/two_fluid_hord_ogive_349b_wall.png" alt="Two charts against the distance from the nose, 0 to 45 mm, for liquid parahydrogen. Top, the pressure: the run's wall pressure, a blue line, rises slowly from 117 to 127 kPa under the cavity, below the dotted vapour pressure of the inflow at 137 kPa, then steeply from 19 mm to 217 kPa at 27 mm and stays there. Hord's red dots lie at 97 and 102 kPa at the first two taps, below the line, 119 kPa on it at 11 mm, 200 kPa above the line on its rise at 18.5 mm and 217 kPa on the line at 29 mm; his open squares, the vapour pressure at his wall temperatures, lie on the run's line at 4 and 8 mm and above it further back. Bottom, the temperature: the run's wall liquid, a teal line, is 20.84 K at the nose, warms to 21.1 K at 17 mm and to 21.33 K at the closure, then 21.23 to 21.26 K behind it; Hord's red dots are 20.84 K at 4 mm, on the line, 20.74 K at 8 mm, 21.20 K at 13 mm, above the line, 21.35 and 21.29 K behind the cavity, near it." width="800" height="640">

<img src="../figures/gallery/two_fluid_hord_ogive_312c_wall.png" alt="Two charts against the distance from the nose, 0 to 45 mm, for liquid nitrogen in run 312C. Top, the pressure: the run's wall pressure, a blue line, is flat at 172 to 178 kPa under the cavity, below the dotted vapour pressure of the inflow at 188 kPa, then rises steeply from 19 mm to 342 kPa at 27 mm and levels at 335 to 340 kPa; a dashed blue line, the vapour pressure of the wall liquid, lies on it in the cavity and rises to 185 kPa behind it. Hord's red dots lie lower, 155 to 159 kPa at the first three taps, then 200 kPa at 18.5 mm and 196 kPa at 29 mm, where his longer cavity still holds the pressure low; his open squares, the vapour pressure at his wall temperatures, lie at 151 to 178 kPa. Bottom, the temperature: the run's wall liquid, a teal line, is 82.2 K at the nose, warms to 82.5 K at 15 mm and to 83.0 K at the closure, then 82.85 to 82.9 K behind it; Hord's red dots are far colder, 80.92 and 81.05 K at the first two thermocouples, 81.55 K at 13 mm, 82.10 and 82.46 K further back." width="800" height="640">

Stage CV3 of step 36 ([requirements](../requirements/step36-cavitation.md)) runs the thermal delay of cryogenic cavitation on every run of Hord's 0.357-inch ogive that the report gives with wall data: the three nitrogen runs 312B, 312C and 312D and the hydrogen run 349B (NASA CR-2242, tables A-3b and A-4b, public). It adds no new physics to the kernels of [407n](#two-fluid-cavitation-cryogen); it adds the hydrogen case, makes the runs robust where the sheet forms, and finds where the nitrogen gap comes from.

- **Liquid hydrogen.** `two_fluid_cavitation_hord_ogive_hydrogen.toml` runs saturated parahydrogen at 21.33 K and 63.9 m/s (properties of the NIST WebBook), with the start, the time step (0.185 µs) and the run scaled to the speed. The thermal delay in hydrogen is a third of nitrogen's in the report (0.5 K at the first thermocouple against 1.6 K), although the free-stream ratio ρ_v h_fg/(ρ_l c_l) is about the same (1.07 K against 0.97 K). **The run gets the hydrogen temperatures right**: 20.84, 20.84, 21.01, 21.33, 21.24 K at the five thermocouples against 20.84, 20.74, 21.20, 21.35, 21.29 K, the cooling at the first thermocouple 0.49 K as measured.
- **Runs that pass the sheet onset.** The first steps of the sheet were where runs broke: 312B at 5.78 ms, 312C at 2.79 ms, hydrogen at an outlet of 226 kPa at 1.04 ms, and the mesh twice as fine at 2.89 ms even with half the step. From a restart a few steps before the failure, a momentum relaxation of 0.85 passes, while 30 outer iterations or 500 pressure iterations fail at the same step. Both cases switch it on just before the sheet forms (`[[schedule]]`); in the cavity it saves outer iterations (6.5 per step against 7.5), and every run of this entry goes through.
- **The outlet moves the closure, not the inlet.** With the inlet velocity given, the inlet pressure follows the cavity pressure, the vapour pressure of the cooled liquid: 8 kPa less at the outlet of 312C gave 0.4 kPa less at the inlet and a cavity 1 mm longer. The runs' cavitation numbers therefore come out of the model (0.47 in nitrogen, 0.43 in hydrogen), not from the outlet; the gap between the free stream and the cavity is 0.53 dynamic heads in the nitrogen runs against 0.55 to 0.58 in Hord's.
- **Where the nitrogen gap comes from.** Under the cavity the run's liquid sits at the saturation temperature of the cavity pressure, uniform across the cavity's thickness, so the wall temperature and the cavity pressure are one number; what sets it is how much liquid gives the vapour its heat. A turbulent Prandtl number of 10⁶ (no turbulent heat diffusion) changes the wall temperature by 0.02 K: the heat does not leak in from the free stream. About 56 % of the vapour is made at the shoulder of the nose, 1 to 3 mm behind it, and 30 % at the closure, where it also condenses. In the experiment the vapour takes its heat from a liquid layer a few micrometres thick at the cavity surface (√(a L/V) ≈ 7 µm for nitrogen), which the cells of the model (20 µm at the body, around 100 µm at the cavity's outer edge) mix with the liquid around it. **A mesh twice as fine does not close it**: with twice the cells in each direction (61 760 cells) the wall temperature at equal times changes by 0.01 to 0.04 K (3.75 and 4.0 ms, the cavity equally long on both meshes). Within the meshes this case can afford, resolution does not reach the cooled layer; closing the gap needs a model of it.

| Check | Result |
|---|---|
| Hydrogen run 349B (first two images): 21.33 K, 63.9 m/s, outlet 226 kPa, steps of 0.185 µs to 2.22 ms, the first cell row on the body averaged over the fields of 1.85 to 2.22 ms | inlet 198.3 kPa (measured P0 190.5), K 0.433 (0.38); cavity 2.12 cm (1.52). Wall temperature 20.84, 20.84, 21.01, 21.33, 21.24 K against 20.84, 20.74, 21.20, 21.35, 21.29; wall pressure 117.0, 117.4, 121.3, 129.3, 217.1 kPa against 96.7, 102.2, 119.0, 199.5, 217.2. Under the cavity the run's pressure is the vapour pressure of the measured temperatures (Hord's own P,T column: 119.5, 116.2 kPa at the first two stations) |
| Nitrogen run 312C (third image): 83.01 K, 24.7 m/s, outlet 349.6 kPa, 6 ms, mean of 5 to 6 ms | inlet 298.8 kPa (291.1), K 0.467 (0.43); cavity 2.21 cm (3.05). Wall temperature 82.22, 82.31, 82.46, 82.95, 82.85 K against 80.92, 81.05, 81.55, 82.10, 82.46; wall pressure 172.4, 172.5, 175.7, 176.6, 340.0 kPa against 155.3, 156.0, 159.1, 199.7, 196.3. Without the relaxation the run diverged at 2.79 ms |
| Nitrogen run 312B: 83 K, 25.4 m/s, outlet 369.1 kPa, 6 ms, mean of 5 to 6 ms | inlet 305.6 kPa (301.3), K 0.470 (0.45); cavity 2.10 cm (2.29). Wall temperature 82.27, 82.35, 82.48, 82.97, 82.85 K against 81.47, 81.65, 82.14, 82.69, 82.77; wall pressure 172.9, 173.1, 176.1, 177.1, 352.5 kPa against 162.0, 161.7, 166.5, 215.8, 251.3. Without the relaxation the run diverged at 5.78 ms |
| Nitrogen run 312D with the relaxation (the case of 407n), mean of 5 to 6 ms | the same as without it to 0.2 kPa and 0.01 K: inlet 289.6 kPa (287.5), cavity 1.86 cm (1.52), wall temperature 82.33, 82.41, 82.54, 82.93, 82.84 K, wall pressure 174.1, 174.6, 177.3, 216.9, 331.7 kPa |
| The mesh twice as fine (61 760 cells, `hord_ogive.py --scale 2`), 312D with the relaxation, compared with the base mesh at equal times while the cavity grows | 3.75 ms: cavity 0.96 cm on both, first two thermocouples 81.95 and 82.07 K against 81.99 and 82.11 K; 4.0 ms: cavity 1.14 cm on both, 82.01 and 82.19 K against 82.02 and 82.21 K. On the 2x mesh the first step of the sheet diverged at 2.89 ms without the relaxation (also with half the step); with it the run goes through. The full 6 ms would take about 4 h on two cores |
| Turbulent Prandtl number 10⁶, 312D to 4.5 ms | wall temperature at the first thermocouple 82.07 K against 82.05 K with the default: no turbulent heat from the free stream |

What is open, and said plainly:

- **Nitrogen's thermal delay is about half of Hord's in all three runs.** The liquid at the first thermocouple cools by 0.67 to 0.79 K against 1.5 to 2.1 K, the cavity pressure at the first tap lies 11 to 17 kPa above Hord's, and the cavities of 312B and 312C are shorter than his (the outlets were set before it was clear that they move the closure). The cause is the liquid that gives the vapour its heat: a thin layer at the cavity surface in the experiment, the whole cell in the model. A cure is a model of that layer (an interface temperature below the cell's liquid temperature, from the heat flux across a thermal boundary layer of the sheet surface); it is a change of the model and needs its own card.
- **Hord's hydrogen pressures under the cavity lie below the vapour pressure of his own temperatures** (96.7 kPa measured against 119.5 kPa at the first station). A model whose cavity sits at p_v(T_l) follows the temperatures, as this one does, not those pressures.
- The cavities in hydrogen (2.12 cm against 1.52) and in 312D are longer than measured, those of 312B and 312C shorter; the run's K is 0.02 to 0.05 above the report's in every run.
- Runs 312B, 312C and 349B take 45 to 75 min each on one core; they are in `--cryogens` of the check tool, not in `--long`. The venturi's 100 ms run of the bubbly shock and Rouse–McNown and NACA 66 (deferred) are unchanged from [407n](#two-fluid-cavitation-cryogen).

```sh
python3 tools/check/two_fluid_cavitation.py --cryogens  # the three runs above and their comparisons, one line per step
target/release/foehn flow examples/cases/flow/two_fluid_cavitation_hord_ogive_hydrogen.toml --out output/two_fluid_cavitation/ogive_349b
python3 -m tools.plot.two_fluid ogive docs/figures/gallery output/two_fluid_cavitation/ogive_349b 0.00185 349B
target/release/foehn flow examples/cases/flow/two_fluid_cavitation_hord_ogive.toml --out output/two_fluid_cavitation/ogive_312c --set 'boundary.inlet.velocity=["24.7 * ramp(t)", 0.0, 0.0]' --set boundary.outlet.pressure=349600 --set initial.pressure=349600 --set two_fluid.energy.initial_temperature=83.01 --set 'two_fluid.energy.inflow_temperature={ inlet = 83.01 }'
python3 examples/studies/hord_ogive/compare.py output/two_fluid_cavitation/ogive_312c --run 312C --from 0.005 --chart docs/figures/gallery/two_fluid_hord_ogive_312c_wall.png
```

---

<a id="vof-rayleigh-taylor"></a>
## 470. Plumes across a periodic pair: the Rayleigh-Taylor instability, stopped and continued

<img src="../figures/gallery/vof_rayleigh_taylor.png" alt="Four times of a layer 2 m wide and 1 m high, a heavy fluid above a light one, with the volume fraction of the heavy fluid on the left and the vorticity on the right. At 1.5 s the interface is wavy with fingers of different length. At 2.25 s the fingers have mushroom heads with rolled-up edges, and a bubble of light fluid is cut by the right side and continues at the left side. At 3 s two plumes have reached the floor and spread, and jets shoot up into the light bubbles. At 3.5 s the layers are folded into many thin filaments." width="800" height="812">

`vof_rayleigh_taylor.toml` puts a fluid of density 3 above one of density 1 (Atwood number ½). The interface starts with four small waves. The left and the right side are a periodic pair: a plume or a bubble that crosses one side goes on at the other, with its interface, its vorticity and its curvature intact.

What the run gives:
- **Conservation:** the volume of the heavy fluid stays 0.01 m³ to 10⁻¹⁴ relative. The clipped volume adds up to 7.1·10⁻¹⁶ m³ over 1400 steps.
- **Thin layers:** from about 3 s on the filaments are as thin as a cell. THINC keeps their volume, but their shape then depends on the mesh.

The tests check the periodic pair and the restart against exact results:

| Test | Result |
|---|---|
| `rayleigh_taylor_growth_rate`: one wave across the pair against the viscous growth rate of Chandrasekhar (1961) | 0.5 % |
| `periodic_two_layer_poiseuille`: two layers of viscosity ratio 5 driven by a pressure gradient, against the exact profile on 16, 32 and 64 cells | 3.2 %, 1.9 %, 1.1 % |
| `periodic_drop_is_shift_invariant`: a drop with surface tension that moves through the pair, against the same drop in the middle | α to 3·10⁻¹³ |
| `restart_continues_bitwise`: BDF1, BDF2 and an evaporating layer, stopped and continued | the same bits |

The two layers converge a little slower than first order: the face at the interface takes one mean viscosity of the two fluids.

```sh
target/release/foehn flow examples/cases/flow/vof_rayleigh_taylor.toml --out output/vof_rayleigh_taylor
python3 -m tools.plot.vof_rayleigh_taylor docs/figures/gallery output/vof_rayleigh_taylor
```

`python3 tools/check/vof.py` runs the checks of this entry with one PASS or FAIL line each.

---

<a id="vof-ranks"></a>
## 472. A water column collapses in the corner of a tank, in 3D on four ranks

<img src="../figures/gallery/vof_dam_break_3d.png" alt="The water surface in a tank at four times, coloured by the mean speed of the water. At 0.10 s the column in the rear left corner still stands and its foot runs out. At 0.25 s a tongue of 2.5 m/s has reached the front wall and spreads over half of the floor. At 0.40 s the water has climbed the front wall and only the front right corner is dry. At 0.65 s the waves of the two walls meet in the front right corner and splash up, and the water in the rear left corner is at rest." width="800" height="615">

`vof_dam_break_3d.toml` puts a column of water, 0.25 m long, 0.36 m high and 0.22 m wide, in the corner of a closed tank of air of 0.9 × 0.48 × 0.6 m. Nothing is symmetric: the water reaches the front wall before the far end, and the two waves meet in the opposite corner. The mesh has 76,800 cells, and the four ranks each hold a part of the tank.

What the run gives:
- **The same files on any number of ranks:** the fields, `vof.csv`, `history.csv` and `restart.h5` are byte for byte those of one rank. That needs every sum over the cells to be exact, and the neighbours of a cell to come in the order of the whole mesh.
- **Conservation:** the volume of the water, 0.0198 m³, changes by 6·10⁻¹⁴ relative over the 700 steps.

The tests in `run_ranks.rs` compare whole output folders of 1, 2 and 4 ranks: a drop in a dam break, plumes that cross a periodic pair and a cut at once, an evaporating layer, a run stopped on 4 ranks and continued on 2 and 3, and a cavity with Boussinesq buoyancy.

```sh
target/release/foehn flow examples/cases/flow/vof_dam_break_3d.toml --out output/vof_dam_break_3d
python3 -m tools.plot.vof_dam_break_3d docs/figures/gallery output/vof_dam_break_3d
```

`python3 tools/check/vof.py` runs the checks with one PASS or FAIL line each.

---

<a id="vof-wave-maker"></a>
## 479. A piston drives a solitary wave onto a beach

<img src="../figures/gallery/vof_wave_maker.png" alt="A flume 7 m long with 0.2 m of water and a beach rising from x = 4 m, at five times, the water coloured by its speed. At 1.0 s the piston at the left has moved 0.1 m and pushes the water up to 0.26 m. At 2.2 s a single smooth crest of 0.06 m stands at x = 1.9 m with 0.35 m/s below it and still water before and behind. At 3.4 s the same crest reaches the foot of the beach. At 4.2 s it is steep in front and its top moves with 0.7 m/s. At 5.0 s a thin tongue of up to 1.4 m/s runs up the beach to x = 6.5 m." width="800" height="738">

`vof_wave_maker.toml` moves the left wall of a flume as Goring (1978) gives it for a solitary wave of the height H = 0.06 m on h = 0.2 m of water. The mesh between the piston and x = 4 m is squeezed by 0.25 m. The beach of slope 1:8 behind it is made by the same displacement.

What the run gives:
- **The wave of the theory:** between x = 1.6 and 3.5 m the crest is 0.0586 m high on average (0.0594 to 0.0577 m; theory 0.06 m) and travels with 1.581 m/s, 1.0 % slower than √(g(h + H)) = 1.597 m/s.
- **Conservation:** the volume of the water changes by 7·10⁻¹³ relative over 2,500 steps, although every cell before the piston changes its volume in each step.

α moves with the flux relative to the faces of the mesh, and the cell takes its old and its new volume. A moving wall carries the volume it sweeps, so a cell full of water at the piston stays full.

The tests in `vof.rs` compare with exact results: a piston that lifts a column of water (pressure and velocity within 1 % with BDF1, 4 % with BDF2), a tank that speeds up against the tank at rest under tilted gravity, and an evaporating layer on a swinging mesh (1.3 %).

```sh
target/release/foehn flow examples/cases/flow/vof_wave_maker.toml --out output/vof_wave_maker
python3 -m tools.plot.vof_wave_maker docs/figures/gallery output/vof_wave_maker
```

`python3 tools/check/vof.py` runs the checks with one PASS or FAIL line each.

<a id="vof-hydraulic-jump"></a>
## 480. A hydraulic jump: a fast sheet of water becomes slow and deep

<img src="../figures/gallery/vof_hydraulic_jump.png" alt="Three panels of a channel 3 m long at t = 7 s. Top, the speed of the water: a sheet 0.05 m thick leaves the gate at the left with 2.8 m/s; from x = 0.7 m on it is covered by a roller of slow water with pockets of air, the sheet spreads and slows down to about 1 m/s at x = 2 m, where the water is 0.25 to 0.3 m deep, and it falls over a weir at x = 2.5 m. Middle, the turbulent kinetic energy: highest in the shear layer between the sheet and the roller, above 0.3 square metres per square second. Bottom, the mean height of the surface from 4 to 7 s: it rises from 0.05 m to 0.24 m at x = 2 m and stays there up to the weir, below the dashed line of Bélanger at 0.259 m." width="1300" height="950">

`vof_hydraulic_jump.toml` sends a sheet of water 0.05 m thick under a gate with 2.8 m/s, four times the speed of the waves on it (Froude number 4). A weir of 0.08 m at x = 2.5 m holds the water behind it deep, so the sheet must jump. The balance of momentum gives the depth behind the jump (Bélanger 1828): y₂/y₁ = (√(1 + 8 Fr²) − 1)/2 = 5.18. The turbulence is k-ω SST for both fluids, with the damping of Egorov et al. (2004) at the surface.

What the run gives:
- **The depth behind the jump:** 0.234 m on average from 4 to 7 s, 9.7 % below the 0.259 m of Bélanger. His balance takes one velocity over the whole depth. Here the water still flows faster in a layer over the weir than below it.
- **The length:** the surface rises over 1.3 m, from x = 0.7 to 2.0 m, about five times the depth behind the jump.
- **The roller:** slow water that folds over the sheet and traps air. The turbulence is made in the layer between the two.

The weir sets where the jump stands. With 0.06 m the roller thins out and the depth ends 25 % below Bélanger, so the depth is a check of the whole flow and not a match to better than 10 %.

The tests in `vof.rs` are sharper: a turbulent channel with an interface between two equal fluids is that of one fluid to 10⁻¹⁴, and the gas over a thin, nearly rigid liquid layer flows as over a wall within 1.1 % with the damping (8.9 % too slow without it).

```sh
target/release/foehn flow examples/cases/flow/vof_hydraulic_jump.toml --out output/vof_hydraulic_jump
python3 -m tools.plot.vof_hydraulic_jump docs/figures/gallery output/vof_hydraulic_jump
```

The run takes about 35 minutes on one core.
<a id="vof-drop-impact"></a>
## 481. A drop on a wall that water wets and on one that repels it

<img src="../figures/gallery/vof_drop_impact.png" alt="Two rows of five sections through a water drop on a wall, coloured by the speed. Both drops look alike at 1.2 ms: flat at the foot, falling with 0.5 m/s at the top. Upper row, contact angle 40 degrees: at 2.4 ms a thin foot runs out to 2.2 mm, at 4.8 ms the drop is a film of 6 mm, at 8 ms its rim is thicker than the middle. Lower row, contact angle 155 degrees: at 2.4 ms the drop is a disc of 2.6 mm, at 4.8 ms a jet rises from its middle, at 8 ms it stands as a column of 2.8 mm and at 14 ms it flies 2.2 mm above the wall." width="1500" height="540">

A water drop of 2 mm falls with 0.5 m/s on a wall. The two cases differ in one number, the contact angle: 40° in `vof_drop_spread.toml`, 155° in `vof_drop_rebound.toml`. The mesh is a wedge around the axis with cells of 40 µm.

What the runs give:
- **On the wetted wall** the drop spreads to a film of 6.8 mm in 8 ms and then draws back slowly. The film is about as thin as one cell in its middle, so the picture shows no detail there.
- **On the wall that repels** it is widest after 2.5 ms (2.6 mm at the foot), draws back, stands up and leaves the wall after 10.8 ms. Richard, Clanet & Quéré (2002) measured 2.6 √(ρR³/σ) = 9.6 ms for drops that bounce, so the computed drop stays 12 % longer.
- **Conservation:** on the wetted wall the volume of the water changes by 2·10⁻¹² over the 2,000 steps. On the other wall 0.07 % leaves as a mist through the open top, thrown up by the jet; what stays and what has left add up to the start volume.

At the wall, the normal of the interface is turned to the given angle before its curvature is taken. The surface tension then moves the contact line until the angle fits. The angle is static: it does not depend on the speed of the contact line.

The test `sessile_drop_meets_the_wall_under_the_contact_angle` lets drops come to rest on a wall and compares height and width with the circular cap: within 2.3 % for 60°, 90°, 120° and 135°.

```sh
target/release/foehn flow examples/cases/flow/vof_drop_spread.toml --out output/vof_drop_spread
target/release/foehn flow examples/cases/flow/vof_drop_rebound.toml --out output/vof_drop_rebound
python3 -m tools.plot.vof_drop_impact docs/figures/gallery output/vof_drop_spread output/vof_drop_rebound
```

<a id="vof-cylinder-impact"></a>
## 482. Water runs against a cylinder that is cut out of the mesh

<img src="../figures/gallery/vof_cylinder_impact.png" alt="Water in a tank seen from the side at six times from 0.16 to 0.62 s, coloured by its speed, with a gray cylinder above the floor. At 0.16 s the front of the water has come half way. At 0.26 s it hits the cylinder and part of it shoots through the gap below. At 0.32 and 0.38 s a thin sheet rises steeply from the cylinder. At 0.50 s the sheet leans over to the right, and the jet from the gap has climbed the right wall. At 0.62 s the sheet tears into pieces. The chart below shows the force on the cylinder: a short peak of 160 N/m along the floor and 210 N/m upwards at 0.24 s, then a slow decay from 120 N/m." width="1300" height="960">

`vof_cylinder_impact.toml` lets a column of water 0.2 m wide and 0.3 m high collapse in a tank of 1 m. Its front meets a cylinder of 0.08 m diameter that lies 0.02 m above the floor. The mesh is a plain box of 4 mm cells. The cylinder is given by its shape alone (`[immersed] method = "cut"`): the cells it cuts become ordinary cells with a wall face, and its wall has forces of its own.

What the run gives:
- **The hit:** at 0.24 s the force jumps for about a millisecond to 159 N/m along the floor and 210 N/m upwards. The height of such a peak depends on the time step and the mesh.
- **After it:** the force along the floor has a broad maximum of 120 N/m at 0.26 s, two and a half times the buoyancy of the cylinder in water at rest (49 N/m), and falls slowly.
- **The flow:** one part of the water shoots through the gap below the cylinder and climbs the right wall, the other leaves the cylinder as a thin sheet.
- **Conservation:** 4.5 % of the water leaves through the open top. What is in the tank and what has left add up to the start volume within 10⁻¹².

Two tests in `vof.rs` compare with exact results. A cylinder under still water feels the weight of the water it displaces within 0.35 % (0.13 % of the weight of the polygon that the mesh cuts out). A block cut along the cell lines gives the splash and the force of a block that the mesh leaves out.

```sh
target/release/foehn flow examples/cases/flow/vof_cylinder_impact.toml --out output/vof_cylinder_impact
python3 -m tools.plot.vof_cylinder_impact docs/figures/gallery output/vof_cylinder_impact
```

<a id="vof-dye"></a>
## 483. Dyed water collapses into clear water

<img src="../figures/gallery/vof_dye.png" alt="A tank seen from the side at six times from 0.1 to 1.2 s, the dyed water in red, the clear water in blue, mixed cells in the colours between, the air in light gray. At 0.1 s the column of dyed water has begun to push the clear layer up. At 0.2 and 0.4 s it drives a breaking wave of clear water ahead of it. At 0.6 and 0.8 s the clear water runs up the right wall and falls back. At 1.2 s it lies on top of the dyed water in the right half, with a sharp boundary between them." width="1300" height="820">

`vof_dye.toml` lets a column of dyed water, 0.15 m wide and 0.2 m high, collapse into a layer of clear water 0.03 m deep. The dye is a passive scalar (`[scalars.dye]`) with a diffusivity in the water and none in the air (`[vof.scalar_diffusivity]`), so it stays in the water.

What the run gives:
- **The wave is clear water:** the dyed water pushes the layer ahead of it. The wave that breaks and runs up the right wall holds almost no dye.
- **Conservation:** the mass of the dye is the same to 2·10⁻¹⁰ up to 0.4 s. Then the splash reaches the open top; 0.2 % of the dye leaves with it.
- **Limits:** the dye stays between −0.003 and 1.006. A cell has one value for both fluids, so air that has shared a cell with dyed water keeps some of it: up to 0.9 per unit mass, because the air is light. At the end all the air together holds 0.07 % of the dye.

Two tests in `vof.rs` go with it. In still water below air, a cosine of dye decays at the exact rate within 0.11 % and nothing enters the air. In sloshing water, the mass of the dye stays within 10⁻¹¹ over 300 steps, and a scalar that is 1 everywhere stays 1.

```sh
target/release/foehn flow examples/cases/flow/vof_dye.toml --out output/vof_dye
python3 -m tools.plot.vof_dye docs/figures/gallery output/vof_dye
```

<a id="vof-oil-water"></a>
## 484. Oil and water in a vessel with three stirrers

<img src="../figures/gallery/vof_oil_water.png" alt="A vessel with round ends, 0.44 m long and 0.2 m wide, seen from above at six times from 0.1 to 0.6 s, the oil in yellow to red and the water in green to blue by their speed. At the start the oil fills the upper half. The stirrer with three blades at the left and the one with five at the right cut through the interface: at 0.1 s single tongues of oil and water lie between their blades, at 0.6 s many thin layers. The stirrer with seven curved blades in the middle stands in the water; its water moves with up to 1 m/s and holds a few small red patches of oil. Outside the stirrers the two halves stay apart." width="1400" height="820">

`examples/studies/three_mixer/oil_water.toml` puts oil (900 kg/m³, 50 mPa s) and water (1000 kg/m³, 5 mPa s) into the vessel of [gallery 225](flow.md#curved-blades), 26,060 cells. The stirrers turn with +10, −15 and +20 rad/s from rest. The interface between the liquids passes the three sliding interfaces, whose faces are made anew in every one of the 1,200 steps.

What the run gives:
- **Conservation:** the volume of the oil changes by 2·10⁻¹¹ relative over the run.
- **Mixing:** the share of cells that hold both liquids grows from 4.5 % at 0.1 s to 32 % at 0.6 s. The layers between the five blades are then as thin as a few cells, so finer drops are not resolved.
- **Where it mixes:** only inside the circles of the stirrers. The curved blades stand below the interface and take in almost no oil.

`drop_goes_round_with_rotating_zones` in `vof.rs` compares with the exact motion: a drop in water that turns as a solid body is after 2 rad at 1.99 rad on a mesh that slides with the water, at 2.00 rad on one that slides slower, and stays in its cells in a turning frame (`[[mrf]]`). A lighter drop drifts to the axis by the same amount on the sliding and on the still mesh.

```sh
pip install gmsh
python3 examples/meshes/three_mixer.py
target/release/foehn flow examples/studies/three_mixer/oil_water.toml --out output/oil_water
python3 -m tools.plot.vof_oil_water docs/figures/gallery output/oil_water
```

<a id="two-fluid-closed-faces"></a>
## 492. Bubbles in a pipe without a false swirl

<img src="../figures/gallery/two_fluid_false_swirl.png" alt="Four maps of a pipe 42 diameters long, from the axis to the wall, flow from left to right. Left, the steam velocity around the axis: before the fix a noise of red and blue cells between 5 and 20 diameters, up to 8.6 mm/s; after it nothing. Right, the steam fraction, nearly the same before and after: a red blob at the axis between 9 and 15 diameters, with at most 0.77 before and 0.84 after, and 0.2 to 0.25 in the core further down." width="1400" height="620">

Pipes with bubbles are computed on a wedge around the axis. Nothing flows through its side planes, but the computed flux there is round-off of either sign. The two-fluid model took the phase fractions of these faces by that sign: those of the cell, or no gas at all. The volume of fluid had [the same fault](benchmarks.md#vof-gpu).

So the two side planes of a cell could hold different fluids, and the pressure and the viscous forces on them no longer cancelled. In the pipe with air and steam bubbles the gas got a velocity around the axis of up to 8.6 mm/s (first picture). It should be exactly zero. Now a face that nothing flows through takes the fractions of its cell, and the velocity around the axis is 2·10⁻¹⁴ m/s.

What it changes:
- **Results repeat.** Two runs whose time step differs in the last bit now agree to 10⁻¹¹ after 40 steps, in all five two-fluid cases of the GPU sweep. Before, the bubbly pipe differed by 10⁻⁵ after 5 steps, and the sweep could not tell a GPU fault from this noise. It now holds these cases to its normal limit.
- **The developed flow stays.** At L/D = 35 the profiles of the air and steam pipe move by at most 0.003. The core of the pipe of Wang et al. at j_G = 0.4 m/s is 0.120 instead of 0.119 (measured 0.118).
- **The start-up region changes more.** Where the steam packs at the axis, its largest fraction is 0.84 instead of 0.77.

`bubbles_in_a_wedge_get_no_swirl` in `twofluid.rs` asks for less than 10⁻¹² m/s around the axis.

```sh
target/release/foehn flow examples/cases/flow/bubbly_pipe_air_steam.toml --out output/bubbly_pipe/air_steam
# BEFORE: the same case with a build of the commit before this change
python3 -m tools.plot.two_fluid swirl docs/figures/gallery BEFORE output/bubbly_pipe/air_steam
```

---

<a id="injector-nozzle-handover"></a>
## 502. Cavitation in injector nozzles, handed over to the spray

<img src="../figures/gallery/nozzle_throttle_fields.png" alt="Liquid speed, pressure and vapour fraction in the throttle of Winklhofer at 100 to 20 bar: the jet contracts behind the inlet, runs at about 150 m/s, and vapour fills the layer along both walls almost to the exit" width="800" height="961">

<img src="../figures/gallery/nozzle_throttle_curve.png" alt="Two charts over the pressure drop. Left: the mass flow of the throttle, computed and measured, both level from about 70 bar on, the computed one 3 to 7 % higher. Right: the discharge, velocity and area coefficients of the hand-over file; between 70 and 80 bar the area coefficient falls from 0.96 to 0.82 while the velocity coefficient rises to 1.0" width="800" height="320">

<img src="../figures/gallery/nozzle_spray_c_fields.png" alt="Liquid speed, pressure and vapour fraction in a hole of the size of ECN Spray C at 1500 to 60 bar: a thin vapour sheet along the whole wall, the liquid jet at about 640 m/s inside it, and small vapour clouds that drift into the chamber behind the exit" width="800" height="692">

<img src="../figures/gallery/nozzle_spray_handover.png" alt="Top: gas speed and drops of two sprays 0.4 ms after the start, above the axis the one that takes the file of the nozzle run, below it the one with the nominal hole; both reach about 40 mm. Bottom: the spray with the nozzle file gets ahead early and ends 1 mm longer, and its drops are less than half as large" width="800" height="507">

A fuel spray starts with what leaves the hole of its injector: how much liquid, how fast, over which part of the hole. In a cavitating hole a vapour sheet lies along the wall and takes part of the opening. Until now a spray case had to assume these numbers. Stage CV4 of step 36 ([requirements](../requirements/step36-cavitation.md)) computes them: a run through the hole with the cavitation model of [407c](#two-fluid-cavitation) writes them into `nozzle.json`, and the injector of the spray reads the file ([recipe 502](../recipes/multiphase.md#injector-nozzle-handover)). The link goes one way: the spray does not act back on the nozzle.

What the file holds, as means over a time window:
- the mass flow ṁ and the momentum flux M through the exit, summed over liquid and vapour;
- the discharge coefficient C_d = ṁ/(A ρ U_B), the velocity coefficient C_v = U/U_B with U = M/ṁ, and the area contraction C_a = ṁ²/(ρ M A), so C_d = C_a C_v (U_B = √(2Δp/ρ), the speed without losses);
- the vapour fraction at the exit and the turbulence of the liquid there, which KH-ACT needs for the first breakup.

The spray then leaves with exactly the mass flow and the momentum flux of the nozzle run.

**The throttle of Winklhofer.** Diesel flows from 100 bar through a plane channel 1 mm long and 0.3 mm wide. When the pressure behind it falls, the flow first rises; from a drop of about 70 bar on it stays the same, because a vapour sheet along both walls has grown to the end of the channel. The model finds this limit at the same pressure drop:

| Pressure drop | Mass flow | Measured | Difference | C_d | C_v | C_a |
|---|---|---|---|---|---|---|
| 45 bar | 6.55 g/s | 6.10 g/s | +7 % | 0.884 | 0.921 | 0.960 |
| 60 bar | 7.55 g/s | 7.17 g/s | +5 % | 0.882 | 0.917 | 0.962 |
| 65 bar | 7.85 g/s | 7.37 g/s | +6 % | 0.881 | 0.915 | 0.962 |
| 70 bar | 8.10 g/s | 7.74 g/s | +5 % | 0.876 | 0.912 | 0.961 |
| 80 bar | 8.04 g/s | 7.77 g/s | +3 % | 0.813 | 0.997 | 0.815 |

The flow is 3 to 7 % too high at every drop. The model has no side walls, while the real channel is only 0.3 mm deep; from the boundary layers on them the estimate is 2 to 6 %. Between 70 and 80 bar the coefficients change although the flow does not: at 70 bar the sheet is short and the liquid fills the exit again (C_a 0.961), at 80 bar the sheet covers most of the wall and the liquid leaves faster through a smaller part of the exit (C_a 0.815, C_v 0.997). A spray that only knew the mass flow would miss this.

**Two injector holes of the Engine Combustion Network**, n-dodecane from 1500 to 60 bar, axisymmetric:

| Hole | | Run | Measured |
|---|---|---|---|
| size of Spray C (210037): 186 µm at the inlet, 205 µm at the exit, cavitates | mass flow | 10.36 g/s | 10.1 g/s |
| | C_d, C_v, C_a | 0.691, 1.003, 0.688 | – |
| | vapour at the exit | 4.8 % | – |
| size of Spray A (210675): 102 to 89.4 µm, does not cavitate | C_d | 0.904 | 0.90 |
| | C_v, C_a | 0.925, 0.977 | 0.92, 0.98 (estimate of the ECN page) |
| | vapour at the exit | none | none |

In the hole of Spray C the sheet starts at the inlet edge and covers the wall down to the exit, where small clouds of vapour break off. It takes room from the liquid: the jet fills only 69 % of the exit, but leaves at the speed without losses (C_v 1.00), since it hardly touches the wall. The mass flow is 2.5 % above the measured one. The hole of Spray A narrows towards its exit, so the pressure stays above the vapour pressure and the liquid fills the exit.

**The spray.** `spray_c_handover.toml` injects with the file of the Spray C run; its twin uses the nominal 200 µm, the measured mass flow and no contraction. With the file the liquid leaves at 636 m/s instead of 448 m/s. The spray starts faster (17.8 instead of 15.0 mm after 0.1 ms); as the gas brakes both, the lead shrinks to 3 % at 0.4 ms (37.7 and 36.7 mm). The drops become smaller, 0.27 µm instead of 0.72 µm in the Sauter mean, because the faster jet and its turbulence from the nozzle run break the liquid up sooner. The sizes are those of the breakup model with its standard constants and are not compared with a measurement here.

**How sure the nozzle numbers are.** Ten times fewer nuclei change the mass flow of the throttle at 70 bar by less than 0.1 % and the vapour volume by 4 %. Drops of 1 or 5 µm where the vapour is continuous give the same flow within 0.2 %, but with 5 µm the thin vapour races through the sheet and the runs broke once the sheet was long. The same holds for Spray C, where drops of 0.1 to 5 µm change the mass flow by less than 0.5 % ([pitfalls](../pitfalls.md#cavitation-runs)).

What is open:
- **Side walls and azimuth.** The throttle is a slab, the round holes are wedges of 2°. X-ray pictures show that the real Spray C cavitates thickly on one side, where its inlet edge is sharper; an axisymmetric run spreads the vapour around the hole.
- **A short window for Spray C.** The means cover 0.8 µs, about half a passage of the hole. Then the vapour that left the hole collapses in the chamber, which is full of liquid, and a liquid that cannot be compressed answers with pressures of thousands of bar: the run breaks there. A longer window needs a compressible liquid or gas in the chamber.
- **One density for the liquid.** At 1500 bar dodecane is about 12 % denser than at the exit. The coefficients refer to the density at the exit, as the published ones do.
- **Public geometry.** The holes have rounded sizes of the ECN nozzles, not their measured shape, whose files may not be shipped. `injector_nozzle.py --profile` takes the measured wall if you have it.
- **One way.** The file holds means. Swings of the sheet, such as those at 80 bar (±2 %), do not reach the spray.

```sh
python3 tools/check/injector_nozzle.py           # tests, meshes, throttle at 70 bar, the hand-over; --long: every run of this entry
target/release/foehn flow examples/cases/flow/two_fluid_cavitation_winklhofer.toml --out output/nozzle/throttle80 --set constants.back_pressure=20e5
target/release/foehn flow examples/cases/flow/two_fluid_cavitation_spray_c.toml --out output/nozzle/spray_c
target/release/foehn flow examples/cases/flow/spray_c_handover.toml --out output/nozzle/handover
target/release/foehn flow examples/cases/flow/spray_c_handover.toml --out output/nozzle/nominal --set spray.include=spray_c_nominal_injectors.toml
python3 -m tools.plot.nozzle fields docs/figures/gallery/nozzle_throttle_fields.png output/nozzle/throttle80 "Throttle U of Winklhofer et al., 100 bar to 20 bar"
python3 -m tools.plot.nozzle fields docs/figures/gallery/nozzle_spray_c_fields.png output/nozzle/spray_c "Hole of the size of ECN Spray C, 1500 to 60 bar" -100 1300 160
python3 -m tools.plot.nozzle spray docs/figures/gallery/nozzle_spray_handover.png output/nozzle/handover output/nozzle/nominal
```

<a id="two-fluid-face-force"></a>
## 526. Layers at rest stay at rest, and a water surface sloshes at the right period

<img src="../figures/gallery/two_fluid_layers.png" alt="Oil on water in a closed box 40 mm wide and 100 mm high, 30 s after a mix of half and half. Left, the speed on a logarithmic scale with the force of the faces: violet, below 0.00001 m/s, in the oil above 60 mm, green, a few tenths of a millimetre per second, in the cells of the interface at 50 mm, pale blue in the water below, where one slow pair of vortices is left. Middle, with the force of the cells: dark red, 0.03 to 0.1 m/s, along the interface, orange and yellow vortices through most of the box. Right, the largest speed over time: the red line of the cells jumps from 0.03 to 0.09 m/s at 11 s and stays there, the blue line of the faces falls from 0.003 m/s at 11 s to 0.00075 m/s at 30 s." width="800" height="501">

<img src="../figures/gallery/two_fluid_sloshing.png" alt="Air over water sloshing in a closed box 200 mm wide and 100 mm high. Four maps of the speed at 0.08, 0.16, 0.39 and 0.47 s, blue in the four corners, green to yellow in the middle, with arrows: the air flows one way over the white line of the water surface and the water the other way below it, first the air to the left, then to the right; red patches of up to 0.1 m/s sit in the air right above the surface. Below, the tilt of the surface over time: the blue line of the model follows the dashed cosine of linear theory from 4 mm through zero at 0.16 s, to minus 3.7 mm at 0.31 s, zero at 0.47 s and 3.5 mm at 0.62 s." width="800" height="581">

A layer of oil on water, or of air on water, should lie still. In the two-fluid model it did not. A cell beside the interface takes the gradient of the pressure from its neighbours on both sides, so it averages the slope in the water and the slope in the oil, and that average matches the weight of neither. What is left over drives vortices that never die down: 9 cm/s in the settling box of [375b](#two-fluid-blending). `[two_fluid] pressure_force = "face"` builds the pressure force from the faces instead (D555):

- **The weight comes off at the face.** Each face knows the pressure jump that the mixture of its two half cells makes by its weight. Only what is left of the jump accelerates the fluid, each face divided by its own density. At rest nothing is left in any cell, whatever the density ratio. Lids and floors need no extra term.
- **Which weight?** Not simply that of the mixture. Drops that fall through air at their final speed hang on the air by their drag, and the air carries their weight; drops that have just begun to fall do not load it yet. The model takes the pressure slope at which the cell's volume flux stays as it is, from the drag solve of the cell. With the plain mixture weight a thousandth of water in the air above a pool sucked the pool up.
- **A phase that is not there has no say.** A cell without water still carries a velocity for it, that of its last drop. The face takes the velocities weighted by the fractions, and a phase passes no viscous stress into a cell where it ends.

`initial` now also takes an expression of x, y and z, so a run can start from layers.

| Check | Force of the cells | Force of the faces |
|---|---|---|
| Air on water at rest, 0.3 s, largest speed of the mixture | 12 m/s, the layers are destroyed | 1.3·10⁻⁵ m/s |
| Oil on water at rest (850 and 998 kg/m³), 0.3 s | 7.5 cm/s | 1.5·10⁻⁷ m/s |
| Oil and water after they separated, 30 s (first image) | 9.4 cm/s | 0.75 mm/s and falling |
| Air over water sloshing (second image), period 0.6258 s in linear theory | stops in the second step | 0.6235 s (−0.4 %); 0.6266 s on half the cells per direction and twice the step, 0.6238 s with half the step |
| Height of the wave after half a swing and a whole one | – | 0.94 and 0.86 of the start |
| Uniform bubble column | exact slip | exact slip, within the same 0.2 % |
| Water, air and steam pipe of 375b, 2.5 s | steam 0.239, air 0.045 at the axis at L/D = 35 | steam 0.240, air 0.045; runs to its end |

The default stays `"cell"`, and cases without the key give the same numbers as before, bit for bit (nine cases compared).

What is open, and said plainly:

- **The theory is that of two layers which do not slip.** The box takes drops and bubbles of 0.1 mm, whose drag locks the phases together in the cells of the surface. With 1 mm the phases slip past each other there and the wave loses more than half its height in half a swing. That is what two velocities with this drag do, not a wrong force; a drag law for a large, sharp surface is not built.
- **Air whirls above the steps of the surface.** The surface crosses the rows of cells in steps, and the light air shows small eddies above them, at up to about twice the speed of the main flow.
- **The time step.** The drops must not cross more than about one cell per step. With 1 mm drops, which fall at 5 m/s, the sloshing box broke down at 1 ms and ran at 0.5 ms.
- It needs `transport = "bounded"` (or `"bounded-upwind"`; TWF001 otherwise). Transient BDF1, one process; the GPU entries are built but were never run on a GPU. No measurement is compared: the stratified channel is still to come.

```sh
python3 tools/check/two_fluid_face_force.py        # every check above but the pipe, one line per step
target/release/foehn flow examples/cases/flow/two_fluid_oil_water_layers.toml --out output/two_fluid_layers/settling
target/release/foehn flow examples/cases/flow/two_fluid_oil_water_layers.toml --out output/two_fluid_layers/settling_cell --set two_fluid.pressure_force=cell
python3 -m tools.plot.two_fluid layers docs/figures/gallery output/two_fluid_layers/settling output/two_fluid_layers/settling_cell
target/release/foehn flow examples/cases/flow/two_fluid_sloshing_layers.toml --out output/two_fluid_layers/sloshing
python3 -m tools.plot.two_fluid sloshing docs/figures/gallery output/two_fluid_layers/sloshing
```

<a id="cavitation-nuclei"></a>
## 558. The nuclei decide which water cavitates

<img src="../figures/gallery/cavitation_nuclei_inception.png" alt="Top, 200 paths of nuclei through the slot orifice, coloured by the size of the bubble: they come from the left at 2 to 40 micrometres, bend round the sharp edge, and many turn red, above 100 micrometres, inside the first millimetre of the slot. Behind the slot they circle in the chamber. Bottom left, the share that cavitated over the size of the nucleus: zero up to 4 micrometres, 30 % at 10, 41 % at 40. Bottom right, the threshold of Blake from minus 58 kPa at 2 micrometres to plus 1 kPa at 40; the lowest pressure on a path, minus 30 kPa, crosses it at 3.5 micrometres." width="800" height="529">

<img src="../figures/gallery/cavitation_nuclei_hybrid.png" alt="Top, the slot orifice, above the axis the hybrid with small white circles for the bubble parcels, below the axis the vapour model alone. In both a sheet of vapour, dark red, hangs under the wall of the slot from its sharp edge to about 1.7 mm, and a larger cloud sits at the outer wall of the chamber from 3.5 mm on. The circles crowd where the sheet ends. Bottom, the vapour volume over time: the red and the blue curve rise together from 2 ms to 0.124 cubic millimetres at 3 ms." width="800" height="624">

Vapour bubbles grow from nuclei, tiny gas bubbles that float in every water. How low the pressure must fall depends on their size: the surface tension squeezes a small bubble far harder than a large one. `[nuclei]` puts them into the flow as parcels. Each bubble moves on its own path (added mass, pressure gradient, drag) and its radius follows the equation of Keller and Miksis, which knows inertia, gas, surface tension, viscosity and the sound that a collapse sends out.

**Which nuclei cavitate (first image).** Water flows at 1.6 m/s through a sharp-edged slot into a chamber at 12 kPa. The pressure at the edge falls below zero. Water can bear that for a moment, as long as no nucleus gives way. The run carries nuclei of ten sizes:

| Diameter at 1 atm | Threshold of Blake | Released | Cavitated |
|---|---|---|---|
| 2 µm | −57.9 kPa | 390 | 0 |
| 3 µm | −35.6 kPa | 397 | 0 |
| 4 µm | −24.7 kPa | 376 | 1 (0.3 %) |
| 5 µm | −18.4 kPa | 399 | 5 (1.3 %) |
| 6 µm | −14.3 kPa | 373 | 22 (5.9 %) |
| 8 µm | −9.4 kPa | 384 | 82 (21.4 %) |
| 10 µm | −6.6 kPa | 407 | 120 (29.5 %) |
| 15 µm | −3.0 kPa | 361 | 127 (35.2 %) |
| 20 µm | −1.4 kPa | 399 | 148 (37.1 %) |
| 40 µm | +0.8 kPa | 374 | 153 (40.9 %) |

The lowest pressure on any of the recorded paths is about −30 kPa, close to the edge of the slot. It lies between the thresholds of the two sizes where cavitation sets in: none of the 397 nuclei of 3 µm gave way, and one of the 376 of 4 µm did. Even of the largest nuclei only two fifths cavitate, because the others pass through the middle of the slot, where the pressure stays higher.

The step in the table is the threshold of Blake: a nucleus grows without limit only below the pressure at which its gas, its vapour and the surface tension have no balance left. Nothing in the run knows that formula. It comes out of the bubble equation and the path of each nucleus.

**From nuclei to vapour (second image).** With `[nuclei.hybrid]` a bubble that has passed its threshold and is larger than a tenth of its cell turns into vapour of the two-fluid model, where it takes room and pushes the water aside. Vapour that shrinks comes back as a parcel. Of the 3 540 nuclei released, 165 changed over, 113 vapour bubbles came back, and none was lost. The vapour is that of the model without parcels, which holds the same number of nuclei as a smooth field:

| At 3 ms | Hybrid, nuclei of 20 µm | Vapour model alone |
|---|---|---|
| Vapour in the flow | 0.1234 mm³ | 0.1240 mm³ |
| Pressure 3 mm before the plate | 51.71 kPa | 51.75 kPa |

How the pieces were tested: the collapse time of an empty cavity (Rayleigh), the ringing frequency and damping of a bubble, Blake's threshold, order four in time, the drift of bubbles to the axis of a vortex (0.5 %), and the growth in a box, where the bubbles of the hybrid grow as fast as those of the vapour model to 0.1 %.

What is open, and said plainly:

- **No measurement is compared.** That needs the nuclei spectrum of the water of an experiment, and few experiments report it.
- **Small bubbles take no room.** Their volume reaches the water only when they become vapour, and then over ten time steps. Given in one step it made pulses of pressure that ended the run.
- **The two runs agree because the nuclei are the same.** The gain of the parcels is in what a smooth field cannot show: which sizes give way, when the first bubble comes, and how far bubbles drift from the water.
- **Without the hybrid the water does not feel the bubbles.** One that is caught in the low pressure of the slot would grow past the width of the slot. At `cavity_diameter`, 0.5 mm here, it leaves the run and is counted: 632 of 3 860.
- **Bubbles that reach the sheet.** Two fifths of the volume that changed over did not fit: those bubbles came to cells already full of vapour. `result.json` lists it as `clipped_volume`. The number of bubbles is kept.
- One process on the CPU; no rotating zones, moving meshes or periodic sides yet (NUC002). Bubbles do not merge, split or exchange gas with the water.

```sh
python3 tools/check/cavitation_nuclei.py --quick     # the tests, one line per step
target/release/foehn flow examples/cases/flow/cavitation_nuclei_inception.toml --out output/inception
python3 -m tools.plot.nuclei inception inception.png output/inception
target/release/foehn flow examples/cases/flow/two_fluid_cavitation_nuclei.toml --out output/hybrid
python3 -m tools.plot.nuclei hybrid hybrid.png output/hybrid
```

<a id="cavitation-erosion"></a>
## 554. Where a cavitating flow erodes its walls

<img src="../figures/gallery/cavitation_erosion_fields.png" alt="Three maps of the gap of the erosion rig from the axis to a radius of 40 mm. Top, the speed of the water: 30 m/s in the inlet, a red jet of 65 m/s that turns round the edge at 8 mm and runs along the plate, and lifts off in a wave at 24 mm. Middle, the pressure: 21 bar on the axis, close to zero in the gap from 10 to 23 mm, about 8 bar further out. Bottom, the vapour: a sheet that starts at the edge, full to about 12 mm and in shreds under the upper wall to 18 mm, with torn-off clouds at 22 and 27 mm." width="800" height="524">

<img src="../figures/gallery/cavitation_erosion_damage.png" alt="Top, the collapse energy per volume in the gap on a logarithmic scale: dark red along the lower side of the vapour sheet from 9 to 24 mm, then weaker out to 28 mm. Bottom, the round plate from above: a red ring of the largest energy at 14 mm, fading to blue at 26 mm, and two dashed white circles at 19 and 32 mm, between which the plate of the experiment eroded." width="800" height="596">

<img src="../figures/gallery/cavitation_erosion_wall.png" alt="Energy and aggressiveness along the radius of the plate and of the upper wall, each divided by its largest value, for two choices of the driving pressure. The red energy curve peaks at 14.4 mm and falls to 0.44 at 22 mm; the blue one peaks at 15.5 mm and still has 0.62 at 22 mm. Grey bands mark the eroded places of the experiment, 19 to 32 mm on the plate, up to 11 mm and 17 to 27 mm on the upper wall." width="800" height="589">

Vapour bubbles that collapse next to a wall pit the metal. Pumps, valves and injectors wear out that way. `[two_fluid.cavitation.erosion]` shows where a wall is hit:

- **Energy.** Vapour of the volume V, which the pressure p_d around it closes, holds the energy (p_d − p_v) V. Each cell books what it gives up when its vapour condenses.
- **On the wall.** The energy leaves the cell in all directions. A wall face gets the part of the sphere that it covers. In a wedge the face stands for the whole ring.
- **Strong or weak.** The same energy does more harm in a few hard blows than in a trickle. `aggressiveness`, the mean power weighted with the energy, tells the two apart and needs no threshold.
- The indicators only watch. The flow is the same with and without them.

The test is the erosion rig of LEGI Grenoble. Water at 31 m/s hits a plate and turns into a gap 2.5 mm high, at 10.1 bar behind it (cavitation number 0.9). In the experiment the plate eroded between radii of 19 and 32 mm, deepest at about 22 mm, and the upper wall between 17 and 27 mm and close to the edge, up to 11 mm (Franc, Riondet, Karimi & Chahine 2011, as quoted by Arabnejad, Svennberg & Bensow 2021).

| From 4 to 12 ms | Outlet pressure drives the collapse | Local mean pressure drives it | Measured |
|---|---|---|---|
| Plate, largest energy at | 14.4 mm | 15.5 mm | deepest at about 22 mm |
| Plate, middle 80 % of the energy | 12.8 to 26.8 mm | 13.2 to 27.4 mm | eroded 19 to 32 mm |
| Plate, largest aggressiveness at | 15.2 mm | 11.1 mm | – |
| Upper wall, middle 80 % of the energy | 12.8 to 25.4 mm | 13.1 to 26.5 mm | eroded 17 to 27 mm, and up to 11 mm |
| Vapour comes and goes at | 560 Hz | 530 Hz | – |

The first column is the shipped case, from rest. The second is a run of its own that went on from an earlier one at 4.3 ms.

**The model finds the ring, but too close to the inlet.** The strongest attack comes out 7 to 8 mm inside the deepest damage. The reason lies in the flow, not in the indicator: the sheet of the model grows and dies as a whole about every 2 ms, and most of its vapour collapses where the sheet was. In the experiment clouds tear off, travel outwards and collapse beyond the end of the sheet. The two choices of the driving pressure change the picture less than that.

What is open, and said plainly:

- **The flow is a 2° wedge.** Clouds that shed one after another round the ring cannot form, so the whole ring collapses at once. A 3D sector is the next thing to try.
- **The mesh is coarse** (7 952 cells, y⁺ about 8 on the plate, 1.4 µs steps), and only one mesh was run. Inside the sheet the vapour fraction shows a small checkerboard.
- **Few cycles.** The run averages over 8 ms, about four cycles of the sheet; the experiment ran for hours.
- The map says where a wall is hit and which of two designs is hit harder. It says nothing about the depth of the pits: the jet of a single bubble and the metal are not in the model.

One lesson for every cavitating run: the water has to be compressible (`liquid_density = "if97"`). When the last vapour of a cycle collapses, water of constant density stops at once, and the run ended there. With compressible water the same moment is a water hammer of about 100 bar, and the run goes on.

```sh
python3 tools/check/cavitation_erosion.py --quick     # tests, mesh and the first steps, one line per step
target/release/foehn flow examples/cases/flow/two_fluid_cavitation_erosion.toml --out output/erosion     # two to three hours
python3 examples/studies/radial_nozzle/compare.py output/erosion --chart wall.png
python3 -m tools.plot.erosion damage damage.png output/erosion
```

<a id="two-fluid-rotating-zone"></a>
## 551. Bubbles in a rotating zone: a stirred vessel with air, and one blade in place of all

<img src="../figures/gallery/two_fluid_stirred_air.png" alt="Two views of a round stirred vessel from above, with three blades and three baffles. Left: the gas fraction, with pockets of air behind each blade and small ones in the eddies behind the baffles. Right: the speed of the water, highest between the blades, with arrows that show the bubbles slipping towards the hub" width="800" height="382">

A stirrer, a pump and a propeller throw the water outwards, and what is lighter than water goes the other way. Until now the two-fluid model could not run with a rotor. Now `[[mrf]]` works with `[two_fluid]`: the cells around the rotor take the equations of a frame that turns with it.

- **Each phase by itself.** Air and water move at different speeds, so each has its own flux relative to the turning zone and its own Coriolis force. The files show the absolute velocities of both.
- **The added mass turns too.** A bubble that is speeded up drags some water along. In a turning frame part of that acceleration comes from the turning itself, and the model counts it.
- **One blade is enough.** The two cut sides of a sector are a periodic pair with an angle (`rotation_angle`). Vectors of both phases turn when they cross. For one fluid such pairs ran steady and laminar only ([425](boundary-conditions.md#periodic-sector)); now they also run in time, with k-ω SST and with rotating zones. A pump or propeller needs the mesh of one passage.

The picture shows a vessel of 0.2 m with three blades and three baffles, at 20 rad/s, that starts with 1 % of air everywhere in bubbles of 0.5 mm. After 1.2 s (3.8 turns) the inner quarter of the area (r < 50 mm) holds 58 % of the air. It gathers where the pressure is low: behind the three blades (10 to 16 %) and in the eddies behind the baffles. The bubbles slip through the water at 0.03 m/s in the middle of the range and at 0.14 m/s at most.

| Check | Found |
|---|---|
| Water that turns as a solid body with 0.2 mm bubbles, in a rotating zone at 20 rad/s | water within 0.2 % of Ω r; the bubbles drift to the axis within 1 % of the speed at which the drag of Ishii & Zuber (1979) holds (ρ_l − ρ_g) Ω² r |
| The sideways part of that drift with the added mass (Coriolis force) | within 1.5·10⁻⁴ m/s of the exact balance |
| Restart in the middle of a run | same fields as one run |
| Bubbles in a sector of 72° | the same drift on every ray, also next to the cut sides; the rays agree to six digits |
| One fluid, k-ω SST in time in a rotating zone, with five waves that cross the cuts: sector against the whole ring | velocities and k equal to 2·10⁻¹⁰ |

What is open, and said plainly:

- **A frozen rotor.** The blades stand still against the baffles. For the beat of the two a sliding interface is needed, which `[two_fluid]` does not take yet (TWF002).
- **Places that fill with air.** Right at the hub 55 cells hold more than half air, and there the picture is only a hint: a model of bubbles in water does not describe a gas pocket. With 3 % of air in bubbles of 1 mm single cells filled completely after about 0.5 s and the run stopped, at every time step tried. The gas volume grows by 0.23 % over the run, because fractions are cut off at zero and one.
- **The vessel is a slab without gravity**, so the air cannot rise and leave. It shows where a rotor sends the air. It is not compared with a measurement.
- One process; the GPU entries are built but were never run on a GPU.

```sh
python3 tools/check/two_fluid_rotating_zone.py     # every check of the table, one line per step
pip install gmsh
python3 examples/meshes/mixer.py --blades 3 --baffles 3 --size 2.4e-3
target/release/foehn flow examples/studies/mixer/aerated.toml --out output/aerated
python3 -m tools.plot.aerated docs/figures/gallery/two_fluid_stirred_air.png output/aerated
```

<a id="cavitating-propeller"></a>
## 561. A propeller that cavitates

<img src="../figures/gallery/propeller_cavitation.png" alt="The five-bladed propeller seen from upstream and from downstream, coloured by the pressure coefficient. From upstream the blades are green and blue, and a white sheet of vapour runs along the leading edge from the middle of the blade to the tip; white tails leave the tips and a small white pocket sits at each root. From downstream the blades are red and orange, the side that pushes, with no vapour on them." width="800" height="406">

<img src="../figures/gallery/propeller_cavitation_cut.png" alt="Means round the ring over length and radius. Top, the axial speed: the propeller speeds the water up from green, 1.0, to orange, 1.4 times the inflow, in a jet as wide as the blades. Middle, the pressure: green to light blue at the hub between the blades, orange behind them, and a deep blue core behind the hub. Bottom, the share of vapour: a faint arc along the leading edge, a bright spot at the tip and one at the hub." width="800" height="900">

<img src="../figures/gallery/propeller_cavitation_thrust.png" alt="Top, the vapour on one blade over time: it starts at 6.5 ms, when the pressure behind the propeller has fallen, peaks at 2.3 cubic centimetres at 10.5 ms, falls to 1.4 at 18 ms and settles at 1.7. Bottom, the thrust coefficient: it swings between 0.37 and 0.41 while the pressure falls and from 20 ms on lies flat, just below the dashed line of the run without cavitation." width="800" height="533">

A ship's propeller pulls the water so hard over its blades that the pressure falls to the vapour pressure and the water boils cold. The vapour costs thrust, makes noise and wears the blades. The Potsdam propeller VP1304 is the public test case for this: five blades, 250 mm in diameter, measured in the cavitation tunnel of SVA Potsdam.

The run holds one blade passage of 72° in the frame of the blade, 104 000 hexahedra, k-ω SST. It is case 2.3.1 of the workshop of 2011: 25 turns per second, water at 6.37 m/s (J = 1.019), cavitation number σ_n = 2.024. First the propeller runs without cavitation, steady. From that flow the pressure behind it falls from 2 bar to 42 kPa.

| J = 1.019 | Computed | Measured |
|---|---|---|
| Thrust coefficient K_T without cavitation | 0.393 (152 000 cells: 0.387) | 0.387 |
| Change of K_T with cavitation | −0.4 % | −1.8 % |
| Change of the torque coefficient K_Q | −0.8 % | −0.7 % |
| Vapour on one blade | 1.8 cm³ | – |

The computed change is the mean from 22 to 30 ms against the steady run on the same mesh. The measured change is that of the tunnel tests at nearly the same loading (J = 0.995), from σ_n = 5.08 to 2.07 (report 3753 of SVA Potsdam).

**The vapour sits in three places:** as a thin sheet behind the leading edge on the suction side of the outer blade, in the vortex that leaves the tip, and in a small pocket at the root, next to the hub. **Thrust and torque fall a little**, as in the tunnel: the pressure under the sheet cannot fall below that of the vapour, so the blade pulls less. The torque falls as measured, the thrust less than measured. From 22 ms on both are steady to 0.3 %: the sheet stays where it is and sheds no clouds.

Two things in the solver had to change for it:

- **The turning frame in twisted cells.** The flux of the rotation through a warped cell face was taken at its centre. In the twisted layers round a blade the sum over a cell then missed by up to 30 %, and a run in time broke. It is now exact for any face.
- **A start from the steady flow.** A two-fluid run can start from the restart file of a steady run of the liquid.

What is open, and said plainly:

- **The loss of thrust is about a fifth of the measured one.** Both are small: 1.8 % is 0.007 in K_T, about as much as the step from this mesh to the finer one changes K_T without cavitation. A finer mesh with vapour is the next thing to run.
- **Loose tolerances.** The volume account of a step misses by 2·10⁻⁵ to 8·10⁻⁵ of the flow, and `foehn` reports that as a failed check. Full convergence costs two minutes per step.
- **The mesh is coarse for the tip vortex.** A tip vortex keeps its low pressure over a long way behind the blade; here the vapour in it ends close to the tip, where the cells grow.
- **One operating point.** The workshop has two more (J = 1.269 and 1.408), and the pictures of the vapour from the tunnel are not compared yet.
- **Hub and tunnel are simplified.** Shaft, hub and cap are one round body that runs out into a thin rod, and the square tunnel became a round one of the same area.

The CAD file of the propeller belongs to SVA Potsdam, which offers it for download with the measurements ([Potsdam Propeller Test Case](https://www.sva-potsdam.de/en/potsdam-propeller-test-case-pptc/)). It is not part of this repository, and neither is a mesh made from it. The measured values are data courtesy of SVA Potsdam.

```sh
python3 tools/check/propeller.py                                  # the tests, one line per step
python3 examples/meshes/pptc_propeller.py BLADE.stp examples/studies/pptc_propeller/pptc_propeller.su2
target/release/foehn flow examples/studies/pptc_propeller/steady.toml --out pptc/steady
target/release/foehn flow examples/studies/pptc_propeller/cavitation.toml --restart pptc/steady/restart.h5 --out pptc/cavitation
python3 examples/studies/pptc_propeller/compare.py pptc/steady pptc/cavitation --from 0.022 --out thrust.png
python3 -m tools.plot.propeller blades blades.png pptc/cavitation "Potsdam propeller, J = 1.019"
```

<a id="vof-nozzles"></a>
## 678. Nozzles that stand in the mesh: a falling sheet and a layer laid by a moving slot

<img src="../figures/gallery/vof_thick_sheet.png" alt="First and second picture: a sheet of syrup that hangs from a slot and gets thinner as it falls, coloured by its speed (green below the slot to dark red at the outlet, 0.3 to 0.69 m/s) and by its pressure (light blue, 110 pascal below that of the air, to red at the outlet). Third, the speed against the way below the slot: blue circles on the black curve of theory, far below the dotted one of free fall. Fourth, the pressure in the middle of the sheet: red circles on the black curve, from minus 112 to zero pascal" width="800" height="320">

**A sheet of syrup of 5 Pa s falls out of a slot.** The slot, 10 mm wide, is
no boundary of the mesh: it is given by its place, direction and flow
(`[[vof.nozzle]]`) and stands in the air of a plain box. The syrup hangs on
itself, so it falls much slower than a stone would. One slot width below the
opening the sheet is slender, and there is an exact curve for it (the
viscosity against stretching is four times that against shear, Trouton 1906):

| From 10 mm below the slot on | Off the exact curve | Band of the check |
|---|---:|---:|
| Speed, cells of 1 mm | +0.2 % | 3 % |
| Speed, cells of 0.5 mm (the picture) | +0.1 % | 3 % |
| Flow at every height, 1 mm | −3.5 % | 5 % |

The pressure is the point of the second and fourth picture. A sheet that is
stretched draws in from the sides, and only a pressure below that of the air
can make it do so. Before this change the computed pressure was several times
too small and the sheet fell up to 12 % too fast, whatever the time step.

<img src="../figures/gallery/vof_moving_slot.png" alt="Four pictures of a slot that moves to the right over a plate at 0.4, 0.6, 1.0 and 1.2 seconds and leaves a layer of syrup behind it, coloured by speed: red in the slot, green and light blue where the syrup bends onto the plate, blue where it rests. The layer lies on the dashed line at 6 mm" width="800" height="507">

**A slot moves over a plate at 0.1 m/s and lays a layer.** The path of the
nozzle is a few points in time (`path`). Behind it the layer must be as thick
as the flow over the speed, 6.00 mm (dashed). It is 6.03 mm (+0.5 %, band
3 %), and the liquid in the mesh is the integral of the flow.

**How it works.** Behind the opening the cells of a short tube are held: its
wall at the speed of the nozzle, its liquid at the speed of the flow. At the
closed end a source in the volume balance makes the liquid, so the mass is
right on any mesh and for any tilt. The tube moves through the mesh with the
nozzle.

**What to know.**

- At least four cells across the opening, and a pressure outlet somewhere.
- The wall of the tube is one and a half cells thick. A tube that moves
  through the cells leaves liquid in them; its wall gives that back to the
  source, and about 3 % of what the tube holds stays there (`in_walls`).
- A drop of this syrup that its surface tension pulls round does so 11 to
  14 % slower than the limit without inertia, with 20 and 10 cells on its
  radius. The rate no longer hangs on the time step.
- One process, and never run on a GPU yet; not with a moving mesh, particles in the
  same case, sprays or evaporation. The liquid of a nozzle has no temperature
  of its own yet.

```sh
python3 tools/check/vof_nozzles.py                     # all of it, one line per step

target/release/foehn flow examples/cases/flow/vof_thick_sheet.toml --set "mesh.generate.cells=[80,124,1]" --out output/sheet
target/release/foehn flow examples/cases/flow/vof_moving_slot.toml --out output/layer
python3 -m tools.plot.vof_nozzles sheet sheet.png output/sheet
python3 -m tools.plot.vof_nozzles layer layer.png output/layer
```
