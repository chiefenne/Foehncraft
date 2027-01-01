# Two fluids (volume of fluid)

Part of the [Recipes](../recipes.md): two immiscible fluids with a sharp interface (L3, volume of fluid). The keys are on the [key page](../cases/flow-keys.md) (`vof.*`).

| # | Recipe |
|---|---|
| 317 | [Put water and air into one case](#vof-two-fluids) |
| 358 | [Let a liquid evaporate or boil](#vof-phase-change) |
| 368 | [Put dispersed bubbles into a liquid (two-fluid model)](#two-fluid) |
| 375a | [Sharper fractions, virtual mass and restart in the two-fluid model](#two-fluid-numerics-base) |
| 375b | [Let a packed phase become the continuous one (blending)](#two-fluid-blending) |
| 375c | [Give the bubbles their turbulence and every phase its own k](#two-fluid-phase-turbulence) |
| 407b | [Give every phase its temperature, let gas expand and water flash](#two-fluid-energy) |
| 407c | [Let a liquid cavitate (two-fluid model)](#two-fluid-cavitation) |
| 407m | [Cavitate a venturi and compare the void with X-ray data](#two-fluid-cavitation-venturi) |
| 407n | [Cavitate liquid nitrogen, and keep dense vapour clouds running](#two-fluid-cavitation-cryogen) |
| 454 | [Cavitate liquid hydrogen, and set up a cryogenic cavity run](#two-fluid-cavitation-thermal) |
| 470 | [Make a two-fluid layer periodic, stop the run and go on](#vof-restart-periodic) |
| 472 | [Run two fluids and buoyant flows on several ranks](#vof-ranks) |
| 479 | [Move the walls of a two-fluid case: a piston, a wave maker, a shaken tank](#vof-moving-mesh) |
| 480 | [Give a two-fluid case a turbulence model](#vof-turbulence) |
| 481 | [Give a wall a contact angle: a drop that spreads or jumps off](#vof-contact-angle) |
| 482 | [Put a body into a two-fluid case without a body-fitted mesh](#vof-immersed-bodies) |
| 483 | [Carry a dye or another scalar with two fluids](#vof-scalars) |
| 484 | [Stir two fluids: rotating zones and sliding meshes](#vof-rotating-zones) |
| 502 | [From the hole of an injector to its spray](#injector-nozzle-handover) |
| 526 | [Keep the layers of two phases still (face-based pressure force)](#two-fluid-face-force) |
| 558 | [Follow the nuclei of cavitation one by one](#cavitation-nuclei) |
| 554 | [Where a cavitating flow erodes its walls](#cavitation-erosion) |
| 551 | [Bubbles in a rotating zone](#two-fluid-rotating-zone) |
| 561 | [Let a propeller cavitate](#cavitating-propeller) |
| 678 | [Pour a thick liquid out of a nozzle that stands in the mesh](#vof-nozzles) |

---

<a id="vof-two-fluids"></a>
## 317. Put water and air into one case

**1. Give the two phases and where the first one is at the start.** Phase 1 is α = 1.

```toml
[vof]
scheme = "thinc"          # or "cicsam", "upwind"
surface_tension = 0.07    # N/m (default 0)

[[vof.phase]]             # α = 1
name = "water"
density = 998.2
viscosity = 1.0e-3

[[vof.phase]]             # α = 0
name = "air"
density = 1.205
viscosity = 1.82e-5

[[vof.region]]            # in order; later regions overwrite earlier ones
shape = "box"             # box, sphere, cylinder or field
lower = [-1.0, -1.0, -1.0]
upper = [0.05715, 0.1143, 1.0]
```

A region with `alpha = 0.0` cuts fluid out again, for example the slot of Zalesak's disk. A `field` region takes an expression, `fraction = "y < 0.02 + 0.005*sin(100*x)"`.

**2. Set up a transient run with gravity.**

```toml
[gravity]
vector = [0.0, -9.81, 0.0]
[time]
time_step = 2.5e-4
steps = 1200
```

The pressure written is the reduced one, with the reference density `[fluid] density`. α takes sub-steps of its own (`max_courant`, default 0.25), so the time step is set by the momentum, not by α.

**3. Read the results.**
- `vof.csv` has, per step:
  - the volume of phase 1 and what crossed the boundaries;
  - the clipped volume;
  - the sub-steps;
  - the range of α;
  - the extent of the cells with α > 0.5 (the front of a dam break is `x_max`).
- The field files carry `volume_fraction` and `density`.
- VOF003 warns when more than 10⁻⁶ of the volume had to be clipped.

**Inflow of a phase.** `[vof.inflow] inlet = 1.0` lets phase 1 in through the boundary `inlet`. Other inflows bring α = 0.

**Not yet (VOF002):**
- steady runs, a turbulence model with an elliptic equation (ζ-f, elliptic blending), hybrid RANS-LES and LES, a variable density of `[energy]`, scalars;
- regions, sprays, immersed bodies;
- the coupled algorithm, rotating zones, sliding interfaces;
- a periodic pair driven by a mass flow.

Periodic sides and restarts: [recipe 470](#vof-restart-periodic). Several ranks: [recipe 472](#vof-ranks). Moving meshes: [recipe 479](#vof-moving-mesh). Turbulence: [recipe 480](#vof-turbulence). Contact angles: [recipe 481](#vof-contact-angle). Immersed bodies: [recipe 482](#vof-immersed-bodies). Passive scalars: [recipe 483](#vof-scalars). Stirrers: [recipe 484](#vof-rotating-zones).

Energy and phase change: [recipe 358](#vof-phase-change).

---

<a id="vof-phase-change"></a>
## 358. Let a liquid evaporate or boil

**1. Give both phases their heat capacity and conductivity, and switch on the energy equation.** The start temperature is never uniform in a boiling case: give the profile the interface sits in (the cases take the exact one).

```toml
[energy]
initial = "if(x < 1.0e-4, 383.1243 - 10.0 * erf(x / 4.67e-5) / erf(0.0677), 373.1243)"

[[vof.phase]]             # α = 1, the liquid
name = "water"
density = 958.372729
viscosity = 2.81660968e-4
specific_heat = 4216.61269
conductivity = 0.677207143

[[vof.phase]]             # α = 0, the vapour
name = "vapour"
density = 0.597623116
viscosity = 1.22312654e-5
specific_heat = 2077.39017
conductivity = 2.45677073e-2
```

The values are water and steam at 1 atm from `foehn steam --pressure 101325`.

**2. Say which phase is the liquid and where it boils.**

```toml
[vof.phase_change]
liquid = "water"                    # default: the denser phase
saturation_temperature = 373.1243   # K
latent_heat = 2.25654075e6          # J/kg
# or, for water: pressure = 101325.0 (IAPWS-IF97 gives both)
# relaxation = 100.0                # how hard the interface is held at T_sat
```

The surface tension defaults to IF97 at T_sat when `[vof] surface_tension` is not given; set it to 0 for the planar and spherical checks.

**3. Give the vapour a way out.** The vapour needs 1604 times the volume of the water it comes from, so the case needs an outlet (with `[vof.inflow]` for what may flow back in) or a free surface. A closed box would compress nothing: the pressure rows keep the volume.

```toml
[boundary.xmax]
type = "static-pressure-outlet"
pressure = 101325.0
[vof.inflow]
xmax = 1.0
[solver]
algorithm = "piso"
outer_iterations = 10      # the volume source and the density jump need them
```

**4. Read the results.**
- `vof.csv` adds the evaporated mass (net, kg), the rate of the step (kg/s) and the number of interface cells.
- The field files carry `phase_change_rate` (kg/(m³ s), evaporation positive) and `temperature`.
- The check of the run is the volume account: the net boundary volume flow against the volume the phase change made.

**For spherical problems** `examples/meshes/sphere_sector.py` writes a thin sector of the sphere (planar side faces through the centre, `symmetry`), as `vof_scriven.toml` uses it.

**Not yet:** T_sat is fixed (no shift with the pressure or the curvature, no interface resistance), and the heat account of `heat.csv` does not close in a phase-change case (the volume and mass accounts do).

---

<a id="two-fluid"></a>
## 368. Put dispersed bubbles into a liquid (two-fluid model)

The two-fluid (Euler–Euler) model solves a momentum equation for the liquid and one for the gas, with one pressure (L3, MP3, D352 to D356). It is for bubbly flow, where the bubbles are smaller than the cells; for a resolved interface use `[vof]` (recipe 317).

**1. The liquid is the `[fluid]` of the case; add the gas and its bubble size.** Gravity comes from `[gravity]`.

```toml
[fluid]
density = 998.2
viscosity = 1.0e-3

[gravity]
vector = [-9.81, 0.0, 0.0]   # the pipe axis points up

[two_fluid]
surface_tension = 0.072      # N/m: Eötvös number of drag and lift
[two_fluid.gas]
name = "air"
density = 1.2
viscosity = 1.8e-5
diameter = 3.0e-3            # m, one bubble size
```

**2. Say where the gas enters.** The gas velocity defaults to the liquid's plus the terminal speed of the bubbles against gravity; give `velocity` to set it. The liquid inlet velocity is that of the liquid phase, so a superficial velocity j_L becomes j_L/(1 − α).

```toml
[two_fluid.inflow.xmin]
alpha = 0.0717               # gas fraction at the inlet

[boundary.xmin]
type = "velocity-inlet"
velocity = [1.1635, 0.0, 0.0]   # j_L/(1 − α) for j_L = 1.08 m/s
```

**3. Choose the forces (defaults shown).** Drag is always Ishii & Zuber. With a turbulence model the dispersion and the bubble-induced viscosity are on.

```toml
lift = "tomiyama"            # or "constant" with lift_coefficient, or "none"
lift_wall_damping = true     # no lift within a bubble radius of the wall
wall_lubrication = "hosokawa"   # or "none"
turbulent_dispersion = 1.0   # C_TD of Burns et al. (0: off)
bubble_viscosity = 0.6       # C_mu,b of Sato (0: off)
```

**4. Run it transient, with BDF1 and PISO.** Steady runs, BDF2 and an adaptive step are refused (TWF002), as are VOF, energy, scalars, sprays, regions, moving meshes and periodic boundaries in this version.

```toml
[solver]
algorithm = "piso"
outer_iterations = 10

[time]
scheme = "bdf1"
time_step = 2.0e-3
steps = 2000
```

**5. Read the results.** The field files carry `volume_fraction` (the gas fraction α_g) and `gas_velocity_x/y/z` next to the liquid `velocity`. A line in `[[output.lines]]` adds the columns `alpha_gas`, `u_gas`, `v_gas`, `w_gas`.


**Mesh and inlet.** The model averages over the bubbles, so keep the cells at about half a bubble or larger: 1.2 mm cells for 3 mm bubbles in the pipe of [gallery 368](../gallery/multiphase.md#two-fluid-pipe). A mesh graded to cells ten times smaller than the bubbles piles the gas into the wall cells. Give a pipe inlet the turbulence of a developed flow (`viscosity_ratio = 100` at Re ≈ 60 000), or the core stays laminar over tens of diameters and the dispersion is too weak.

<a id="wall-boiling"></a>
## 373. Boil a liquid at a heated wall (two-fluid wall boiling)

`[two_fluid.boiling]` adds heat and phase change to the two-fluid model of recipe 368 (L3, MP4, D357 to D359): the heat of a heated wall splits after Kurul & Podowski into convection, quenching and evaporation, the liquid and the vapour each have a temperature equation, the bubbles condense or grow in the bulk, and above a near-wall void of 0.9 the dry part of the wall heats the vapour. The fluid is water at the pressure you give (IAPWS-IF97 saturation).

**1. Give the liquid as `[fluid]` and the vapour as `[two_fluid.gas]`, at the saturation state.** The gas density must be that of saturated steam at `pressure` (within 2 %; `foehn steam --pressure 6.84e6` prints it). A turbulence model is needed (the wall functions of the split).

```toml
[fluid]
density = 761.73          # liquid at T_sat − 10 K (IAPWS-IF97)
viscosity = 9.616e-5

[turbulence]
model = "k-omega-sst"

[two_fluid]
[two_fluid.gas]
name = "steam"
density = 35.5932         # saturated steam at 6.84 MPa
viscosity = 1.882e-5
diameter = 1.0e-3         # replaced by the bulk size law below

[two_fluid.boiling]
pressure = 6.84e6         # Pa absolute: T_sat 557.42 K, h_fg
liquid_specific_heat = 4773.3   # J/(kg K): the mean between T_in and T_sat
liquid_conductivity = 0.5897
[two_fluid.boiling.inflow_temperature]
xmin = 466.0              # K, the liquid entering
[two_fluid.boiling.heat_flux]
ymax = 1.13e6             # W/m² into the fluid, on a wall boundary
```

A mean specific heat (h′(T_sat) − h(T_in))/(T_sat − T_in) keeps the heat balance and the equilibrium quality those of the real enthalpy.

**2. The closures (defaults shown).** Change one only with a reason from the literature.

```toml
nucleation_m = 185.0           # Lemmert & Chawla site density (m ΔT)^p
nucleation_p = 1.805
departure_reference = 0.6e-3   # Tolubinsky & Kostanchuk d_w, m
departure_subcooling = 45.0    # K
departure_max = 1.4e-3         # m
influence_factor = 4.0         # bubble area K π d_w² n/4
area_max = 1.0
reference_y_plus = 250.0       # y⁺ of the liquid temperature of quenching and subcooling
diameter_cold = 0.1e-3         # bulk bubbles: 0.1 mm at 13.5 K subcooling ...
subcooling_cold = 13.5
diameter_hot = 2.0e-3          # ... to 2 mm at 5 K superheat
subcooling_hot = -5.0
vapour_nusselt = 2.0           # vapour side of the interface
dryout_void = 0.9              # near-wall void where the dry part begins (1: off)
turbulent_prandtl = 0.85
```

**3. Mesh and step.** Keep the wall cells at about half a bubble or larger (0.5 mm in the 12 mm tube of [gallery 373](../gallery/multiphase.md#wall-boiling)): 0.25 mm wall cells fill with vapour and the run diverges. Steps of 1 ms at 14.7 MPa and 0.5 ms at 6.8 MPa (the vapour made has more volume at lower pressure), BDF1 and PISO with 10 outer iterations; run a few flow-throughs. The closures describe bubbly flow: where the void passes about 0.7 (Bartolomei B-9, 2 MW/m² at 6.8 MPa) the run can diverge, and a void above 0.95 is condensed at once.

**4. Read the results.** The field files add `liquid_temperature`, `vapour_temperature`, `bubble_diameter` and `vapour_generation` (kg/(m³ s), negative where the vapour condenses). `two_fluid.csv` gets per step the wall heat, its evaporation part and its vapour part, the vapour made at the walls and in the bulk, the largest wall temperature and the enthalpy flowing out less in. That last one swings with the vapour volume made and condensed (at 6.8 MPa the vapour made at the wall has about four times the volume of the liquid flowing in); average it over the last part of the run before you compare it with the wall heat.

**5. Compare with the measurements.** `examples/studies/boiling_pipe/compare.py OUT` reads the cases in `OUT/<case>` and prints, per Bartolomei case, the deviation of the averaged void and the quality where the void starts; `--chart FILE` draws the curves.

<a id="n-phase-two-fluid"></a>
## 375. Bubbles of several sizes or kinds (N dispersed phases)

`[[two_fluid.phase]]` gives the two-fluid model of recipe 368 any number of dispersed phases against the liquid of `[fluid]` (L3, MP5, D380 to D383, up to 8): air and steam bubbles, bubbles of two sizes, oil droplets. Each phase has its own momentum equation, size, slip and closures; the liquid, the pressure and the swarm correction of the drag are shared. One phase written this way is bit for bit the `[two_fluid.gas]` of recipe 368.

**1. One table per phase.** Name (letters, digits, `_`: it names the output fields and columns), density below the liquid's, viscosity, diameter, and the inflow per boundary. Use either `[two_fluid.gas]` or the list, not both.

```toml
[two_fluid]
surface_tension = 0.072          # N/m, air-water; a phase can have its own

[[two_fluid.phase]]
name = "small"
density = 1.2
viscosity = 1.8e-5
diameter = 3.0e-3
[two_fluid.phase.inflow.xmin]
alpha = 0.1692                   # α of this phase at the inlet

[[two_fluid.phase]]
name = "large"
density = 1.2
viscosity = 1.8e-5
diameter = 7.0e-3
[two_fluid.phase.inflow.xmin]
alpha = 0.0725
```

A boundary named in the inflow of any phase is an inflow for all of them; a phase without an entry there has α = 0. The fractions of all phases, at the start and at an inflow, must add up to less than 1. The inlet gas velocity of a phase is the liquid's plus its own terminal rise speed, unless you give `velocity`.

**2. Closures per phase.** `lift`, `lift_coefficient`, `lift_wall_damping`, `wall_lubrication`, `turbulent_dispersion` and `bubble_viscosity` are those of `[two_fluid]` unless a phase sets its own. The lift of Tomiyama et al. changes sign at a bubble diameter of about 5.8 mm in air–water: bubbles of 3 mm go to the wall, of 7 mm to the core, which is why two velocity groups show what one size cannot. The drag of each phase takes its own fraction, size and slip and the mixture viscosity of the total dispersed fraction.

**3. Mesh and step.** As recipe 368: cells of about half the largest bubble or larger. Each phase costs one more set of field buffers and one more momentum solve per outer iteration, so run time and memory grow with the number of phases (the two-size pipe of the gallery takes 5.7 minutes on one core for 1250 steps).

**4. Read the results.** With several phases the field files carry `volume_fraction` (the total), `alpha_<name>` and `<name>_velocity_x/y/z` per phase; line files the same names and `alpha_gas` for the total; `two_fluid.csv` the total volume, α range and residual and per phase `volume_<name>` and `alpha_max_<name>`. Two checks of the run are there: `alpha_sum_error`, the largest |α_l + Σ α_k − 1| of the step with the liquid advected with its own flux (about 1 % in the gallery pipes, with short spikes to several percent where a dense blob passes; a growing value means the time step is too long or a phase has run away), and `sum_clipped`, the volume removed where the phases together passed 1 − 10⁻⁵.

**5. What it does not do yet.** Without `[two_fluid.blending]` (recipe 375b) the phases do not drag each other (only against the liquid); there is no second liquid of its own, and `[two_fluid.boiling]` works with one dispersed phase only (TWF002). Each is a later card.

<a id="two-fluid-numerics-base"></a>
## 375a. Sharper fractions, virtual mass and restart in the two-fluid model

Three settings of `[two_fluid]` for runs of recipes 368 and 375 that need more than the first-order start (L3, MP5a). All are off by default: a case without them gives the same numbers as before.

**1. Bounded transport of the fractions.**

```toml
[two_fluid]
transport = "bounded"            # default "upwind"
```

All phases, the liquid too, are moved in one step with the mixture form of their fluxes: second order with the van Leer limiter, one limiter for all phases of a face, so the fractions of a cell add up to 1 to the tolerance of the pressure solution. Read the check in `two_fluid.csv`: `alpha_sum_error` is then the volume defect of the mixture flux (1e-9 and below in the gallery pipe, against 0.006 to 0.07 with `upwind`), and `sum_clipped` stays 0. A front is much narrower (2 rows of cells in place of 9 in the bubble column test). `"bounded-upwind"` is the same form in first order, for a comparison or a run that needs the smearing.

Sharper also means less forgiving: the head of a gas column that fills an empty pipe packs more densely than with `upwind` (above 0.95 for a short time in the gallery pipe), and the closures describe bubbly flow. Give the phases a start fraction (`initial`) close to the inflow when the start-up is not what you are after.

**2. Virtual mass.**

```toml
[two_fluid]
virtual_mass = 0.5               # C_VM; 0.5 for spheres, default 0: none
```

The force C_VM ρ_l α_l α_k (D u_l/Dt − D u_k/Dt) on each dispersed phase k, and its opposite on the liquid. It matters where bubbles accelerate: at the start, behind an inlet, in an oscillating or strongly curved flow; a bubble released from rest starts with 2 g in place of about 800 g. In steady developed flow it changes nothing. It is checked for a starting bubble and for columns. In the turbulent pipe of the gallery it runs to 0.77 s (1.0 s at half the time step) and stops where the steam packs to 98-99 %, a layer the bubbly closures do not describe ([gallery 375a](../gallery/multiphase.md#two-fluid-numerics-base)); use it in pipe cases with `lift` and `turbulent_dispersion` only where the gas stays well below packing. The liquid fraction α_l in it lets the force fade where little liquid is left. With the virtual mass the phases start with the velocity of the liquid (without it: with their terminal rise speed alone, which the drag corrects within the first step).

**3. Restart.** `--restart-final` (or `[run] restart_final = true`) and `--restart FILE` work as for single-phase runs. The file holds the fractions, velocities, fluxes and totals of every phase and the temperatures of `[two_fluid.boiling]`; the run continues with the same numbers as a run without a stop (identical profiles in the test of the three-phase column). A file of another set of phases, or of a run without `[two_fluid]`, is refused with TWF003.

**4. Where the time goes.** The log ends with one line, `two-fluid seconds: transport …, interphase …, momentum <phase> …, momentum liquid …, elimination …, pressure …, turbulence …`, and the share of one dispersed phase. Use it to judge what a further phase costs.

**5. Check it on your machine.** `python3 tools/check/two_fluid_numerics_base.py` builds, runs the tests and the gallery pipe and prints one line per step.

<a id="two-fluid-blending"></a>
## 375b. Let a packed phase become the continuous one (blending)

The bubbly closures of recipes 368 and 375 assume that the liquid of `[fluid]` is the continuous phase everywhere. Where a phase packs (steam at 98 % in a pipe, an oil layer on water), that is wrong: the liquid has become drops in the other phase. `[two_fluid.blending]` lets every phase be the continuous one by its own fraction (L3, MP5e). Off by default: a case without it gives the same numbers as before.

**1. Switch it on and give the drop size of the liquid.**

```toml
[two_fluid.blending]
liquid_diameter = 0.5e-3         # m: the liquid's drops where another phase is continuous
continuous_start = 0.3           # (default) below this fraction a phase is only dispersed
continuous_full = 0.7            # (default) from this fraction on it is the continuous phase alone
```

Between the two fractions a phase's weight as the continuous phase rises smoothly (a smoothstep), and the weights of a cell add up to 1. The drag of each pair of phases is the law of the first dispersed in the second, weighted by how continuous the second is, plus the reverse: a lighter phase in a heavier one takes the bubble law of the phases (Ishii & Zuber, with the mixture viscosity), a heavier one in a lighter one the drop law of Schiller & Naumann with `liquid_diameter` for the liquid and `diameter` for a phase. Two dispersed phases drag each other where one of them is continuous (air bubbles in a packed steam layer); the system of all pairs is solved per cell. Lift, wall force, turbulent dispersion, the bubble-induced viscosity and the virtual mass act with the liquid's weight, so they fade where the liquid is not continuous.

**2. Two liquids.** A second liquid is a dispersed phase with a density below that of `[fluid]` (oil on water). With the blending, the upper layer becomes the oil with water drops in it and the lower one the water with oil drops: `two_fluid_oil_water_settling.toml` separates a 50/50 mix in a closed box in about 7 s. Without it the oil layer keeps about 8 % of water, held by a drag that grows without bound as the water runs out.

**3. Read the results.** The field `liquid_continuous_share` is the liquid's weight (1: bubbly flow, 0: the liquid is drops); `two_fluid.csv` gains `liquid_dispersed_volume` (the volume of the cells where it is below 0.5) and `liquid_share_min`.

**4. Choose the fractions.** 0.3 and 0.7 are common choices, not measured values; the drop size of the liquid in a packed layer is not known either. Treat a packed layer as a region where the model keeps the run going with a plausible drag, not as a validated prediction of it.

**5. Check it on your machine.** `python3 tools/check/two_fluid_blending.py` builds, runs the tests, the settling box with and without the blending and the water, air and steam pipe with virtual mass, and prints one line per step.

<a id="two-fluid-phase-turbulence"></a>
<a id="two-fluid-phase-turbulence"></a>
## 375c. Give the bubbles their turbulence and every phase its own k

Before stage MP5b the bubbles acted on the liquid's turbulence only through Sato's viscosity, and a dispersed phase borrowed the liquid's eddy viscosity scaled by its density. `[two_fluid.turbulence]` (L3, MP5b) adds the turbulence the bubbles make in the liquid as sources in its k and ε or ω, and gives every dispersed phase its own k and ε or ω. Off by default: a case without the table gives the same numbers as before.

**1. Switch it on.** The case needs a turbulence model for the liquid (`[turbulence]`; TWF001 without one).

```toml
[two_fluid.turbulence]
bubble_induced = "ma2017"     # (default) the sources of Ma et al. (2017) in the liquid's k and ε or ω; "none": Sato only
dispersed = "own"             # (default) an own k and ε or ω per dispersed phase; "liquid": μ_t ρ_k/ρ_l as before
added_mass = 0.5              # (default) C_A of a particle's response to the eddies (not the virtual mass force)
```

**2. The bubbles' source in the liquid.** The drag work of the bubbles feeds the liquid's k: S_k = C_k K |u_r|², C_k = min(0.18 Re_b^0.23, 1), and its ε (or ω): S_ε = 0.3 C_D S_k/τ with τ = d/|u_r|, the closure of Ma et al. (2017) fitted to direct simulations of bubbly channel flow. It works with every turbulence model of the liquid. With it, Sato's viscosity is off unless you give `bubble_viscosity` yourself: both describe the same turbulence, and adding them counts it twice.

**3. The turbulence of a dispersed phase.** With `dispersed = "own"` each dispersed phase solves the k and ε (or ω) of the case's model on its own velocity, with its own production, wall treatment and inflow values (those of the boundary, at the phase's inflow velocity). An exchange term relaxes it towards the response of one of its particles to the liquid's eddies, at the rate 2/τ_r of its response time τ_r = (ρ_k + C_A ρ_l)/(K/α_k): k_k → R k_l with Tchen's ratio R = (b² + η)/(1 + η), b = (1 + C_A)/(ρ_k/ρ_l + C_A), η the ratio of the eddies' time scale 1.5 C_μ k/ε to τ_r. A 3 mm air bubble in water moves with 3.4 to 4.9 times the water's k in the Wang pipe (b = 3: a bubble is accelerated three times as hard as the water around it); an oil drop of 850 kg/m³ with about 1.1 times. The phase's eddy viscosity ρ_k C_μ k_k²/ε_k then enters its momentum. Works with `k-epsilon`, `realizable-k-epsilon` and `k-omega-sst` (TWF002 with the ζ-f family; `dispersed = "liquid"` works with every model).

**4. Read the results.** New cell fields and line columns: `bubble_turbulence_source` (S_k of all phases, W/m³), and per dispersed phase `k_<name>` and `nu_t_<name>` (with `dispersed = "own"`). The liquid's `k`, `omega` or `epsilon` and `nu_t` are written as before.

**5. What to expect, and what has no data.** In the Wang et al. pipes (gallery 375c) the bubbles' source raises the water's k in the core twentyfold (0.002 to 0.04 m²/s² at j_G = 0.4 m/s), and the turbulent dispersion that follows pulls the wall peaks of the void down: 0.14 at j_G = 0.1 m/s (measured 0.16, 0.32 before) and 0.32 at 0.4 m/s (measured 0.42, 0.93 before). The core at 0.4 m/s comes out at 0.22 against 0.12 measured, partly a question of the data: the measured profile holds too little gas for its gas flux at any slip near the bubbles' rise velocity. For gas bubbles the own k of the air changes nothing measurable in the flow (the run with `dispersed = "liquid"` gives the same void to four digits) and costs about a quarter more run time: take `dispersed = "liquid"` for gas in a liquid when time matters, `"own"` for drops and a second liquid. The exchange term (its form and its rate) and the dispersed phase's own production are taken from the theory of particles in turbulence; measured fluctuations of the dispersed phase that would fix them are scarce, so treat `k_<name>` as a model result, not a validated one.

**6. Check it on your machine.** `python3 tools/check/two_fluid_turbulence.py` builds, runs the tests (the exact equilibrium of a bubble column), the two Wang pipes with the turbulence of the phases and draws the pictures, one line per step.

<a id="two-fluid-energy"></a>
## 407b. Give every phase its temperature, let gas expand and water flash

`[two_fluid.energy]` (L3, MP5c) gives the liquid and every dispersed phase a temperature, the heat exchange between each phase and the liquid, densities that follow pressure and temperature, and the phase change of water at the saturation temperature of the local pressure. Off by default: a case without the table gives the same numbers as before. Not together with `[two_fluid.boiling]` or `[energy]` (TWF002).

**1. Temperatures and heat.** The liquid's properties and start temperature, then one table per dispersed phase, by its name (TWF001 for a phase without one):

```toml
[two_fluid.energy]
liquid_specific_heat = 4180.0         # J/(kg K)
liquid_conductivity = 0.6             # W/(m K)
initial_temperature = 300.0           # K, the liquid's (and of every phase without its own)
inflow_temperature = { ymin = 300.0 } # K, all phases at that inflow
heat_flux = { wall = 5.0e4 }          # W/m², into the liquid, per wall boundary
# turbulent_prandtl = 0.85            # (default) of the turbulent conductivity
[two_fluid.energy.phase.air]
specific_heat = 1005.0
conductivity = 0.026
initial_temperature = 350.0           # (default: the liquid's)
# inside_nusselt = 2.0                # (default) conduction inside a bubble or drop
```

The heat between a phase and the liquid flows through Ranz & Marshall on the liquid side and conduction inside, in series, on the area 6α/d of the phase's diameter. It is solved implicitly per cell, so even 0.1 mm bubbles, whose temperature follows the liquid's within microseconds, take any time step.

**2. A density of pressure and temperature.** Give a phase `density = "ideal-gas"` with `molar_mass` (kg/mol), or `"if97"` for steam; the liquid takes `liquid_density = "if97"` for liquid water. The pressure of the density is absolute: the operating pressure (from the outlets with absolute pressure values) plus the solver's pressure plus the liquid's hydrostatic part measured from the mean height of the pressure boundaries. The momentum of the phase keeps the density of its `[two_fluid.gas]` or `[[two_fluid.phase]]` table (set it to a typical value); the density change enters the fraction and the volume continuity. In `two_fluid_expanding_column.toml` air bubbles rise 5 m to an outlet at 0.5 bar and their volume flux grows 1.92 times, as the ideal gas law asks (1.90).

**3. Let water evaporate and condense.** `phase_change = "<name>"` names the vapour, whose `density` must be `"if97"`. Each cell then has its interface at T_sat of its own pressure: a liquid hotter than that makes vapour, a vapour in colder liquid condenses. The enthalpy of evaporation comes from IF97 too, so set the liquid's and the vapour's c_p near the saturation state. `two_fluid_flashing_box.toml` takes water at 10 bar, 0.5 K above T_sat, to T_sat = 453.036 K in under a second.

**4. Read the results.** Cell fields `liquid_temperature` and `<name>_temperature`, with a varying density `<name>_density` (and `liquid_density`), with the phase change `vapour_generation` (kg/(m³ s)). `two_fluid.csv` has `heat` (J), `wall_heat`, `enthalpy_out` (W), `heat_imbalance_relative` (the balance of the heat content, the wall heat and the enthalpy through the boundaries, with the latent part of the vapour), `volume_source_max`, and the smallest and largest temperature and density of every phase.

**5. What it leaves out.** Drag, buoyancy and inertia use the reference density of each phase; the temperature equations have no pressure work α Dp/Dt (a gas expanding faster than the liquid can heat it would not cool); the phase change is for water only and its rate lags one step. Bubbles keep the one diameter of their phase: their size following the pressure (the bubble number density) comes with cavitation, step 36.

**6. Check it on your machine.** `python3 tools/check/two_fluid_energy.py` builds, runs the tests, the three cases, compares old two-fluid cases with the build before and draws the pictures, one line per step.

<a id="two-fluid-cavitation"></a>
## 407c. Let a liquid cavitate (two-fluid model)

`[two_fluid.cavitation]` (step 36, CV1) lets the pressure make vapour bubbles in a liquid and collapse them again: the Rayleigh–Plesset growth speed on a transported number of bubbles. It needs `[two_fluid.energy]` with the vapour as a dispersed phase of IF97 steam (CAV002 without the energy table, or with `phase_change` or `[two_fluid.boiling]`; CAV001 for a phase that is not IF97 steam). Water only in this version.

**1. The vapour phase and its heat.** A dispersed phase for the vapour (its `density` is the reference density of its momentum, near ρ_v of the vapour pressure; its `diameter` the default largest bubble), and the energy table:

```toml
[two_fluid.gas]
name = "vapour"
density = 0.02            # kg/m³, the momentum's reference density
viscosity = 1.0e-5
diameter = 1.0e-4         # m, the default maximum_diameter

[two_fluid.energy]
liquid_specific_heat = 4182.0
liquid_conductivity = 0.6
initial_temperature = 293.15
inflow_temperature = { xmin = 293.15 }
[two_fluid.energy.phase.vapour]
specific_heat = 1900.0
conductivity = 0.019
density = "if97"
```

**2. Cavitation.**

```toml
[two_fluid.cavitation]
phase = "vapour"
vapour_pressure = 2339.0      # Pa; or { liquid = "water" }: p_sat(T_l) of IF97
nuclei_density = 1.0e12       # bubbles per m³ at the start and at the inlets
nucleus_diameter = 2.0e-6     # m, the size of a nucleus
maximum_diameter = 1.0e-4     # m, larger bubbles break up (default: the phase's diameter)
# condensation_floor = 0.0    # the vapour fraction that condensation leaves
```

Pressures are absolute (case format 0.7): the vapour pressure is compared with the operating pressure plus the solver's pressure plus the liquid head. A vapour pressure at or above the critical pressure (22.064 MPa), or a liquid temperature outside 273.15 to 647.096 K with `{ liquid = "water" }`, is refused (CAV003).

**3. The time step.** The rate of a step integrates the bubble growth exactly, so a long step does not overshoot; the step is limited by the flow (the jet's Courant number) and by the vapour's sub-steps (`number_substeps` in `cavitation.csv` says how many the bubble number needed). Start a nozzle or orifice from rest with a ramped inflow (a `[tables]` ramp of a few ms): an impulsive start puts the whole liquid under tension at once.

**4. Read the results.** Cell fields `vapour_fraction`, `bubble_number` (1/m³), `bubble_diameter` (m), `mass_transfer` (kg/(m³ s), positive where vapour is made) and `pressure_above_vapour` (Pa, p − p_v, negative where the liquid is in tension). `cavitation.csv` per step: `vapour_volume`, `vaporised` and `condensed` (kg/s) and their sums (kg), `pressure_above_vapour_min`, `bubbles`, `bubble_diameter_max`, `number_substeps`. The heat columns of `two_fluid.csv` include the latent heat.

**7. What it leaves out.** Surface tension and viscosity in the growth speed (bubbles of micrometres in kPa of tension are right, the incubation of tiny nuclei is not), coalescence and shear break-up of the bubbles, cryogenic liquids (CV2b), rotating zones, ranks and the GPU. Sheet cavities with up to 99 % vapour per cell need the blending (recipe 407m).

**8. Check it on your machine.** `python3 tools/check/two_fluid_cavitation.py` builds, runs the tests and the cases, compares old two-fluid cases and draws the pictures, one line per step (`--quick`: without the orifice runs, about a minute after the build).

<a id="two-fluid-cavitation-venturi"></a>
## 407m. Cavitate a venturi and compare the void with X-ray data

A sheet cavity fills the cells behind the throat with vapour; in the two-fluid model the vapour there must become the continuous phase of its cells. `two_fluid_cavitation_venturi.toml` (step 36, CV2) sets this up for the converging-diverging nozzle of Jahangir et al. and compares the result with their X-ray void fractions.

**1. The mesh.** `examples/meshes/venturi_delft.py` writes the axisymmetric nozzle as a wedge of 2° (pipe of 50 mm, cone of 18° to the throat of 50/3 mm, cone of 8° back; 270 × 40 cells, columns of 0.4 mm over the first 60 mm behind the throat, rows graded to 0.04 mm at the wall); the `.su2` file is committed. Its boundaries are `inlet`, `outlet` and `wall`; revolved by `[mesh] wedge`, the axis disappears and the sides are `zmin` and `zmax` (type `wedge`).

**2. Cavitation with the blending.** On top of recipe 407c, the blending of the continuous phase (recipe 375b) lets a cell hold up to 99 % vapour; without it the rate stops at 90 % (a cell without liquid has no row of the liquid momentum). `vapour_max` sets another limit in (0, 1):

```toml
[two_fluid.blending]
liquid_diameter = 1.0e-4      # m, the droplets where the vapour is continuous

[two_fluid.cavitation]
phase = "vapour"
vapour_pressure = 2339.0
nuclei_density = 1.0e12
nucleus_diameter = 2.0e-6
maximum_diameter = 1.0e-4
# vapour_max = 0.99           # default with blending (0.9 without)
```

The vapour phase keeps `density = "if97"` in `[two_fluid.energy.phase.vapour]`: with cavitation its bubbles hold saturated vapour at their temperature, ρ'' (T) of IF97 (0.0173 kg/m³ at 20 °C), whatever the pressure of the liquid around them, as in the Rayleigh–Plesset model.

**3. Turbulence and the time step.** k-ω SST with the bubbles' sources (`[two_fluid.turbulence] bubble_induced = "ma2017"`, `dispersed = "liquid"`, recipe 375c). The inflow is ramped up over 5 ms; 5 µs keeps the Courant number of the throat jet near 0.7 (10 µs diverged after about 6 ms).

**4. The cavitation number.** σ = (p_out − p_v)/(½ ρ u₀²) with the throat velocity u₀: the case is σ = 1.0 (the sheet with a re-entrant jet), outlet 93 301 Pa at 1.5 m/s in the pipe (13.5 m/s in the throat). σ = 0.40 (the bubbly shock) is `--set boundary.outlet.pressure=39808.0 --set initial.pressure=39808.0` with 1.5222 m/s at the inlet.

**5. Compare with the measurement.** `python3 examples/studies/venturi_delft/compare.py OUT --from 0.01` averages `vapour_fraction` over the fields written after 10 ms and prints, at the six stations of the measurement, the cross-section mean ∫ α 2r dr/R² and the peak of the run and of the X-ray data, then the length of the sheet (the last station with a mean void above 0.02); `--sigma 0.4` takes the other data set, `--chart FILE` draws the profiles, `--json FILE` writes the numbers. `python3 -m tools.plot.two_fluid venturi OUT_DIR OUT 0.01` draws the maps (time-mean and last void, pressure above the vapour pressure, liquid speed) and the profiles. The data (CC0) and their notes are in `examples/studies/venturi_delft/data`.

**6. What it leaves out.** A wedge cannot hold the three-dimensional break-up of the re-entrant jet; the mean over 10 to 20 ms holds about one cycle of the sheet (`--set time.steps=8000` for 40 ms); the outer iterations stay at their cap of 10 and the volume account of single steps reaches 5e-6, so a run can end with status 2 (failed-checks) on its own check of 1e-6; the strongest clouds (a slot at 8 kPa) still break the run after a few ms with k-ω SST (CV2b). Check: `python3 tools/check/two_fluid_cavitation.py --long`.

<a id="two-fluid-cavitation-cryogen"></a>
## 407n. Cavitate liquid nitrogen, and keep dense vapour clouds running

A cryogen cavitates against its own heat: the vapour takes its latent heat from the liquid around it, the liquid cools, and its vapour pressure falls. `two_fluid_cavitation_hord_ogive.toml` (step 36, CV2b) runs liquid nitrogen past Hord's quarter-caliber ogive and compares the wall pressure and temperature of the cavity with his measurements.

**1. A liquid of the library.** On top of recipe 407c, name the liquid instead of a vapour pressure. Its saturation curve, latent heat and saturated vapour density then follow the local liquid temperature (fits to the NIST WebBook tables in the liquid library: `water`, `n-heptane`, `n-dodecane`, `iso-octane`, `nitrogen`, `parahydrogen`):

```toml
[two_fluid.cavitation]
phase = "vapour"
vapour_pressure = { liquid = "nitrogen" }     # 187.5 kPa and 191 kJ/kg at 83 K
nuclei_density = 1.0e12
nucleus_diameter = 2.0e-6
maximum_diameter = 1.0e-4

[two_fluid.energy]
liquid_specific_heat = 2075.6                 # the liquid at 83 K
liquid_conductivity = 0.1336
initial_temperature = 83.0
inflow_temperature = { inlet = 83.0 }

[two_fluid.energy.phase.vapour]
specific_heat = 1174.0
conductivity = 0.00789
density = "saturated"                         # rho''(T) of the library liquid: 7.4 kg/m3 at 82 K
```

`density = "saturated"` is only for the vapour of `[two_fluid.cavitation]` (TWF001 otherwise); a library liquid needs it and water needs `"if97"` or `"saturated"` (CAV001). The liquid temperature must stay between the triple point and the critical point of the liquid (CAV003: nitrogen 63.2 to 126.2 K, parahydrogen 13.8 to 32.9 K). The liquid's own density, viscosity, heat capacity and conductivity are those of `[fluid]` and `[two_fluid.energy]` at the inflow temperature.

**2. The mesh.** `python3 examples/meshes/hord_ogive.py examples/meshes/hord_ogive.su2` writes the axisymmetric half plane of the 0.357-inch ogive in its tunnel (bore 1.160 in at the nose, 9.5 % blockage, widening to 1.351 in behind it): one block whose lines run along the body and along its normals, 15 440 cells, rows from 20 µm at the body, revolved by `[mesh] wedge = 2.0`. The `.su2` file is committed.

**3. Start smoothly.** The inlet velocity is ramped up over 3 ms by a smoothstep table, 3 s² − 2 s³. A linear ramp over 1 ms ended with a jump of about 2 MPa in the pressure of the incompressible liquid, which drove the liquid behind the nose to −3 MPa and the run apart. The outlet pressure sets the inlet pressure; the report gives the inlet's 287.5 kPa, so the case sets the outlet higher by the recovery of the widening tunnel, 353.5 kPa, and the inlet probe is checked (for another run of the data file, shift the outlet by the difference of its P0). Steps of 1 µs: with 2 µs the vapour at the leading edge of the cavity ran away at 5.19 ms, while drops of 5 µm or a vapour cap of 0.95 broke at the same place.

**4. Compare.** `python3 examples/studies/hord_ogive/compare.py OUT --from 0.005` averages the first cell row on the body over the fields after 5 ms and prints the inlet pressure and cavitation number of the run, the cavity length and the pressure and temperature at the five taps and thermocouples against run 312D; `--run 312B` or `312C` takes the other two runs of the data file, `--chart FILE` draws both along the body, `--json FILE` writes the numbers. `python3 -m tools.plot.two_fluid ogive OUT_DIR OUT 0.005` draws the maps and the chart.

**5. Dense vapour clouds.** Where a cloud turns cells almost fully to vapour, the bubbly model breaks down (the liquid becomes a thin film around the bubbles): use the blending (recipe 375b), so that the vapour becomes the continuous phase above a fraction of 0.7, and give the liquid there a small drop size. In water vapour, whose density is 0.02 kg/m³, drops of 0.1 mm hold the vapour too loosely and it runs away under the pressure gradient; drops of 10 µm, the mist of a shredded sheet, keep the slot of 407c at 8 kPa running:

```toml
[two_fluid.blending]
liquid_diameter = 1.0e-5          # m: the drops where the vapour is continuous
```

The ogive case takes 10 µm too: with 0.1 mm the vapour of its sheet ran away at 3.1 ms, although nitrogen vapour at 83 K is 400 times denser than water vapour at 20 °C.

**6. The bubbly shock of the venturi.** `two_fluid_cavitation_venturi.toml` at σ = 0.40 (recipe 407m step 4): `--set boundary.outlet.pressure=39808.0 --set initial.pressure=39808.0 --set 'boundary.inlet.velocity=["1.5222 * ramp(t)", 0.0, 0.0]'`, then `compare.py OUT --sigma 0.4` and `python3 -m tools.plot.two_fluid venturi OUT_DIR OUT 0.01 0.4` (pictures `two_fluid_venturi_s040*.png`).

**5. What it leaves out.** Surface tension and viscosity in the growth speed (bubbles of micrometres in kPa of tension are right, the incubation of tiny nuclei is not), coalescence and shear break-up of the bubbles, cryogenic liquids (CV2), sheet cavities above about 90 % vapour, rotating zones, ranks and the GPU.

**6. Check it on your machine.** `python3 tools/check/two_fluid_cavitation.py` builds, runs the tests and the cases, compares old two-fluid cases and draws the pictures, one line per step (`--quick`: without the orifice runs, about a minute after the build).

<a id="two-fluid-cavitation-thermal"></a>
## 454. Cavitate liquid hydrogen, and set up a cryogenic cavity run

Recipe 407n runs liquid nitrogen past Hord's ogive. `two_fluid_cavitation_hord_ogive_hydrogen.toml` (step 36, CV3) runs liquid parahydrogen past the same body (Hord's run 349B), and the nitrogen case now runs all three of Hord's nitrogen runs. This recipe is about what changes from one cryogen or one run to the next.

**1. The liquid's own properties.** The library gives the cavitation its saturation line (`vapour_pressure = { liquid = "parahydrogen" }`, `density = "saturated"`); the liquid's density, viscosity, heat capacity and conductivity, and the vapour's heat capacity and conductivity, are constants of the case. Take them from the saturated liquid and vapour at the inflow temperature (NIST WebBook):

```toml
[fluid]
density = 69.578                  # saturated parahydrogen at 21.33 K
viscosity = 1.2385e-5

[two_fluid]
surface_tension = 0.0017592

[two_fluid.energy]
liquid_specific_heat = 10399.0
liquid_conductivity = 0.1012
initial_temperature = 21.33
inflow_temperature = { inlet = 21.33 }

[two_fluid.energy.phase.vapour]
specific_heat = 12513.0
conductivity = 0.017962
density = "saturated"
```

**2. Scale the start and the step with the speed.** Hydrogen flows at 63.9 m/s where nitrogen flows at 23.5 m/s, so the ramp of the inlet (3 ms in nitrogen), the time step (1 µs) and the run are scaled by 23.5/63.9: the start over 1.1 ms, `end_time = 2.22e-3`. Steps of 0.37 µs diverged at the first steps of the sheet (1.08 ms); the case takes 0.185 µs. Give the end as `end_time`, not as a number of steps: a `[[schedule]]` entry or a restart time lands a step on its time and adds a step.

**3. Relax the momentum once the sheet forms.** The first steps of the sheet are the hardest of the run: vapour fills cells within a few steps next to the steep pressure rise of the nose. Without help the outer iterations of such a step stall at their cap and the next one diverges (312B at 5.78 ms, 312C at 2.79 ms, hydrogen at an outlet of 226 kPa at 1.04 ms, the mesh twice as fine at 2.89 ms even with half the step). Both cases switch on a momentum relaxation just before the sheet forms:

```toml
[[schedule]]
at_time = 2.5e-3                  # nitrogen; 0.9e-3 in hydrogen
set = { solver.momentum.relaxation = 0.85 }
```

From the start it would cost 2.5 times the outer iterations while the flow is still gentle (a fixed 0.7 took every step to the cap of 10 outer iterations, three times the cost); in the cavity it costs none (6.5 outer iterations per step against 7.5 without it). 30 outer iterations or 500 pressure iterations did not help.

**4. The outlet sets where the cavity closes, not the inlet pressure.** With the inlet velocity given, the inlet pressure follows the cavity pressure, which is the vapour pressure of the cooled liquid: lowering the outlet of 312C by 8 kPa lowered the inlet by 0.4 kPa and made the cavity 1 mm longer; in hydrogen 234 and 226 kPa at the outlet gave 198.7 and 198.3 kPa at the inlet. So the cavitation number of a run cannot be set to the report's through the outlet; the run's own K comes out of the gap between the free stream and the cavity, about 0.53 dynamic heads in nitrogen (Hord 0.55 to 0.58). Set the outlet to the report's last wall tap behind the cavity and read the inlet from the probe.

**5. Other runs and the comparison.** `compare.py OUT --run 349B --from 0.00185` compares with the hydrogen run, `--run 312B` and `--run 312C` with the other nitrogen runs (the inlet velocity, temperature and outlet of each are in `NITROGEN_RUNS` of `tools/check/two_fluid_cavitation.py`). `python3 -m tools.plot.two_fluid ogive OUT_DIR OUT FROM RUN` draws the maps and the wall chart of any run (`two_fluid_hord_ogive_<run>.png`; 312D keeps the names without the run). A run continued from its `restart.h5` into the same folder keeps the times of its earlier fields in `series.json`, and `compare.py` reads them from there.

**6. What it leaves out.** The thermal delay in nitrogen is about half of Hord's (gallery 454): the cell-mean liquid of the two-fluid model cools less than the thin layer at the cavity surface that gives the vapour its heat, and a mesh twice as fine changes the wall temperature by hundredths of a kelvin. Hord's hydrogen wall pressures under the cavity lie below the vapour pressure of his own wall temperatures; a model whose cavity sits at p_v(T_l) follows the temperatures, not those pressures. Check: `python3 tools/check/two_fluid_cavitation.py --cryogens` (312B, 312C and 349B, about two and a half hours on one core).

---

<a id="vof-restart-periodic"></a>
## 470. Make a two-fluid layer periodic, stop the run and go on

**1. Pair the two sides.** The interface, its normal and its curvature are taken across the pair, so a drop or a wave passes through it unchanged.

```toml
[boundary.xmin]
type = "periodic"
partner = "xmax"
[boundary.xmax]
type = "periodic"
```

Drive a flow along the pair with a pressure gradient, `pressure_gradient` on the boundary with the `partner`. A `mass_flow` is refused (VOF002): the mass that passes a section changes with the phase that is there, so one number does not fix the flow.

**2. Continue a run.** Any restart file of a `[vof]` run works, for BDF1 and BDF2 and with a phase change:

```sh
foehn flow case.toml --set run.restart_at=[700] --out output/first
foehn flow case.toml --set run.restart=output/first/restart_000700.h5 --out output/second
```

The second run gives the same bits as a run without the stop, and `vof.csv` goes on with the same volume account. A file of a run without `[vof]`, of a steady run or of other phases is refused (VOF004).

**3. Choose the time step.** Besides the Courant number, three limits matter:
- **Interface waves.** Gravity acts through the α of the start of the step, so a layered flow needs a step that resolves the gravity waves of the interface, about Δt < √(Δx/(A g)) with A = (ρ₁ − ρ₂)/(ρ₁ + ρ₂).
- **Capillary waves.** With `surface_tension`, Δt < √((ρ₁ + ρ₂) Δx³/(4π σ)).
- **Very viscous fluids.** With ν Δt/Δx² far above 1 and two different viscosities the run can diverge with one outer iteration, because one part of the viscous stress is explicit. `outer_iterations = 3` cures it.

The images and numbers are in [gallery 470](../gallery/multiphase.md#vof-rayleigh-taylor).

---

<a id="vof-ranks"></a>
## 472. Run two fluids and buoyant flows on several ranks

`[gravity]` and `[vof]` run on ranks, so a two-fluid case is split like any other ([recipe 279](meshes.md#run-ranks)):

```sh
target/release/foehn flow examples/cases/flow/vof_dam_break_3d.toml --ranks 4
mpirun -n 4 target/release/foehn flow examples/cases/flow/vof_dam_break_3d.toml   # mpi feature
```

Every output file is byte for byte that of one rank, `vof.csv` and `restart.h5` included, also with a phase change and with periodic pairs across the cuts. A restart written on ranks continues on any number of them. Check it:

```sh
target/release/foehn flow examples/cases/flow/vof_dam_break_3d.toml --ranks 1 --out output/one
for f in vof.csv history.csv fields.vtkhdf restart.h5; do cmp output/one/$f output/vof_dam_break_3d/$f; done
```

**When it pays.** On one machine the threads of one rank (`--threads`) are faster: the ranks of a small case cost 10 to 25 % more. Ranks are for several machines.

**Gravity without `[vof]`** runs on ranks too: Boussinesq buoyancy, a variable density in an open domain, and the hydrostatic pressure at outlets. A closed volume of a variable density, sprays and the two-fluid model (`[two_fluid]`) are still refused with an error that names them.

<a id="vof-moving-mesh"></a>
## 479. Move the walls of a two-fluid case: a piston, a wave maker, a shaken tank

`[mesh_motion]` ([recipe 296](moving-solids.md#deforming-mesh)) works with `[vof]`. Give the displacement of the nodes as an expression of their place in the mesh file and of the time; walls move with their nodes.

**A shaken tank** moves as a whole:

```toml
[mesh_motion]
displacement = ["0.02 * sin(12 * t)", 0.0, 0.0]
```

**A piston wave maker** squeezes the mesh in front of it, and a part of the expression without t shapes the mesh (here a beach of slope 1:8 behind x = 4 m):

```toml
[mesh_motion]
displacement = [
  "max(0, 1 - x / 4) * 0.05 * (1 - cos(3 * t))",
  "(1 - y / 0.5) * max(0, x - 4) / 8",
  0.0,
]
```

```sh
target/release/foehn flow examples/cases/flow/vof_wave_maker.toml --out output/vof_wave_maker
python3 -m tools.plot.vof_wave_maker output/pictures output/vof_wave_maker
```

**What to watch:**
- A piston changes the volume of the domain, so the case needs a pressure boundary, best above the water. A closed tank may move only as a whole.
- The volume of each phase stays to round-off, however the mesh is squeezed. `vof.csv` shows it.
- A wall that speeds up or slows down costs one more pressure solve per step.
- **Water that is pushed as one piece** (a slug in a pipe, a column on a piston) needs `[solver] rhie_chow = "transient"`. With the default the velocity of the cells at the interface lags behind the fluxes by up to 14 %. This is so on a fixed mesh too.

It runs on ranks and continues from a restart file with the same bits. Not with it (VOF002): `[[mrf]]` and `[[sliding]]`.

---

<a id="vof-turbulence"></a>
## 480. Give a two-fluid case a turbulence model

```toml
[turbulence]
model = "k-omega-sst"        # or "k-epsilon", "realizable-k-epsilon"

[initial]
turbulence_intensity = 0.02
viscosity_ratio = 10.0

[vof]
interface_damping = 10.0     # the default; 0 switches it off
```

Both fluids share one k and one ω (or ε), convected with the mass flux that moves α. The viscosity and the density are those of the mixture in each cell, and the wall treatment takes them too.

**The damping at the interface** (Egorov et al. 2004). Where a gas shears a heavy liquid, the surface acts on the turbulence of the gas like a wall. A mixture model does not know that and makes far too much turbulence there. The source of ω in the interface cells sets the value it has at a smooth wall. For the ε models the source is multiplied by C_μ k. In a channel with a thin, nearly rigid liquid layer, the velocity of the gas is 1.1 % from that of the plain channel with the damping and 8.9 % too low without it.

- Keep the default for stratified flows, channels and jumps: `interface_damping = 10`.
- A larger value damps more. The source grows with (B/Δn²)², Δn the height of the interface cell, so a very fine mesh at the surface needs no larger B.
- Set it to 0 for sprays and drops that a mesh hardly resolves.

```sh
target/release/foehn flow examples/cases/flow/vof_hydraulic_jump.toml --out output/vof_hydraulic_jump
python3 -m tools.plot.vof_hydraulic_jump output/pictures output/vof_hydraulic_jump
```

It works with a phase change, on deforming meshes, on ranks and from a restart file, with the same bits.

---

<a id="vof-contact-angle"></a>
## 481. Give a wall a contact angle: a drop that spreads or jumps off

```toml
[vof]
surface_tension = 0.0728

[vof.contact_angle]          # degrees, through phase 1 (here the water)
floor = 40.0                 # wetted; 155 repels
```

The angle is measured in phase 1, between the wall and the surface. Below 90° phase 1 wets the wall, above 90° it draws back. A wall without an entry keeps the interface as it comes, which is close to 90°. The angle needs a surface tension, and each name must be a wall of the case.

At the wall, the normal of the interface is turned to the given angle before its curvature is taken (Brackbill et al. 1992), so the surface tension pulls the contact line until the angle fits. Drops on a wall take the height and the width of the circular cap within 2.3 % for 60°, 90°, 120° and 135°, on 32 cells per width.

- The angle is static. An advancing and a receding angle, or one that follows the speed of the contact line (Kistler), do not exist yet, so a fast contact line spreads a little too far or too little.
- The contact line moves although the wall does not slip, because the interface lies in the cells and not on the wall. How fast it moves depends weakly on the mesh.
- The time step of a case with surface tension is limited by its capillary waves: Δt ≤ √((ρ₁ + ρ₂) Δx³/(4πσ)), about 1·10⁻⁵ s for water on 40 µm cells.
- A drop that falls along an axis needs a wedge only: `wedge = 4.0` in `[mesh.generate]`.

```sh
target/release/foehn flow examples/cases/flow/vof_drop_spread.toml --out output/vof_drop_spread
target/release/foehn flow examples/cases/flow/vof_drop_rebound.toml --out output/vof_drop_rebound
python3 -m tools.plot.vof_drop_impact output/pictures output/vof_drop_spread output/vof_drop_rebound
```

It works on ranks with the same bits, and with a turbulence model, a phase change and moving meshes.

---

<a id="vof-immersed-bodies"></a>
## 482. Put a body into a two-fluid case without a body-fitted mesh

```toml
[immersed]
method = "cut"

[[immersed.body]]
name = "cylinder"
shape = "cylinder"           # or box, sphere, stl
centre = [0.6, 0.06, 0.0]
radius = 0.04

[boundary.cylinder]
type = "wall"
```

The cells that the body cuts become ordinary cells with a wall face, so the two-fluid model needs nothing of its own: water does not leak through the body, gravity and surface tension stay balanced at it, and the body has its own force in `forces.csv`.

- A cylinder under still water feels the weight of the water it displaces, and the water stays at rest.
- A block that is cut along the cell lines gives the flow and the force of a block that the mesh leaves out.
- The mesh around the body stays as coarse as the box. Make the cells about a tenth of the body or smaller.
- `method = "penalisation"` is refused (VOF002): it forces the velocity inside the body, but the water would still fill it.

The pressure at every wall of a two-fluid case now includes the weight of the fluid between the cell centre and the wall. Before, a floor under water missed half a cell of depth.

```sh
target/release/foehn flow examples/cases/flow/vof_cylinder_impact.toml --out output/vof_cylinder_impact
python3 -m tools.plot.vof_cylinder_impact output/pictures output/vof_cylinder_impact
```

<a id="vof-scalars"></a>
## 483. Carry a dye or another scalar with two fluids

```toml
[scalars.dye]
diffusivity = 1.0e-9
initial = "if(x < 0.15, if(y < 0.2, 1, 0), 0)"

[vof.scalar_diffusivity]     # m²/s in phase 1 and in phase 2
dye = [1.0e-9, 0.0]
```

The scalar is a value per unit mass of the mixture and moves with the same mass flux as the momentum, so its total Σ ρ V c stays, and a scalar that is 1 everywhere stays 1.

- Without an entry in `[vof.scalar_diffusivity]` the scalar has one diffusivity in both fluids.
- With 0 in one phase nothing diffuses into it. At a face the two cells count in series, so a cell without diffusivity closes the face.
- In a cell with both fluids there is one value. A little of the scalar can therefore ride along with the air at the surface. Its mass is that of the air, a thousandth of the water.
- Species with their own thermodynamics (`[species]`) stay refused.

```sh
target/release/foehn flow examples/cases/flow/vof_dye.toml --out output/vof_dye
python3 -m tools.plot.vof_dye output/pictures output/vof_dye
```

<a id="vof-rotating-zones"></a>
## 484. Stir two fluids: rotating zones and sliding meshes

```toml
[vof]
surface_tension = 0.03

[[sliding]]                  # the mesh of the rotor turns
zone = "rotor_a"
origin = [-0.12, 0.0, 0.0]
axis = [0.0, 0.0, 1.0]
omega = 10.0
rotor_interface = "a_rotor_interface"
stator_interface = "a_stator_interface"

[solver]
algorithm = "piso"
extrapolation = false
outer_iterations = 2
```

- **Sliding mesh:** the faces of the interface are made anew in every step. α, the densities of the old time levels and the mass fluxes go over to the new faces, and the volume of each fluid stays. Take this for a stirrer that splashes or mixes.
- **Rotating frame:** `[[mrf]]` keeps the mesh still. α moves with the flux relative to the frame, so the interface in the rotor zone is seen as if the rotor stood. Take this for a quick first answer.
- A sliding mesh with two fluids needs `rotor_interface` and `stator_interface`. Conformal stepping and `[flow] frame_rotation` are refused (VOF002).
- A sliding mesh by imprinting continues from its restart files with the same digits, with one fluid or two.

```sh
pip install gmsh
python3 examples/meshes/three_mixer.py
target/release/foehn flow examples/studies/three_mixer/oil_water.toml --out output/oil_water
python3 -m tools.plot.vof_oil_water output/pictures output/oil_water
```

It works on ranks with the same bits, and with a turbulence model and passive scalars.

---

<a id="injector-nozzle-handover"></a>
## 502. From the hole of an injector to its spray

A run through the hole of an injector gives what a spray needs at the exit: how much liquid leaves, how fast, over which part of the hole, and how turbulent it is. The run writes these numbers into `nozzle.json`, and the injector of a spray case reads the file (step 36, stage CV4; one way, D475).

**1. Mesh the hole.** `examples/meshes/injector_nozzle.py` writes the sac, the rounded inlet edge, the hole and a chamber as an SU2 file; the faces at the exit lie in one plane:

```sh
python3 examples/meshes/injector_nozzle.py hole.su2 --diameter-in 186e-6 --diameter-out 205e-6 --length 1e-3 --radius 40e-6
```

The three presets (`--preset winklhofer`, `spray-c`, `spray-a`) are the meshes of the cases. `--profile FILE.csv` takes a measured wall (x and radius in mm), such as the wire frame file of Spray C on the ECN page; `--from -1.70` starts it behind the needle seat. A round hole is one wedge (`[mesh] wedge = 2.0`), a plane channel a slab (`thickness`).

**2. Set up the run.** Give the total pressure upstream and the static pressure of the chamber, both absolute, start at rest at the chamber pressure, and use cavitation with the fuel's vapour pressure from the liquid library (recipe [407n](#two-fluid-cavitation-cryogen)). Choose the time step from the Bernoulli speed U_B = √(2Δp/ρ): 20 ns at 100 bar, 3 ns at 1500 bar on these meshes. The liquid needs about 2 L/U_B to speed up.

Do not put the full pressure drop on at the first step. The start sends a vortex through the chamber, and at the full drop its core is one large vapour cavity: it holds the pressure at the exit down (by 10 bar in the throttle), and runs broke there. Keep the chamber short (four hole diameters, the default of the script) so that the vortex leaves soon, settle the flow at a chamber pressure at which nothing cavitates, then let the chamber pressure fall with a table over time and shorten the step for the vapour:

```toml
[tables.opening]                  # 3 s² − 2 s³ with s = (t − 11 µs)/(3 µs)
x = [0.0e-6, 11.0e-6, 11.375e-6, 11.75e-6, 12.125e-6, 12.5e-6, 12.875e-6, 13.25e-6, 13.625e-6, 14.0e-6]
y = [0.0, 0.000000, 0.042969, 0.156250, 0.316406, 0.500000, 0.683594, 0.843750, 0.957031, 1.000000]
[boundary.outlet]
type = "static-pressure-outlet"
pressure = "1.0e8 - 9.4e7 * opening(t)"   # from 1000 to 60 bar
[[schedule]]
at_time = 11e-6
set = { time.time_step = 3.0e-9 }
```

Two more settings keep a run with a long sheet alive and make it cheaper: `liquid_diameter = 1.0e-6` in `[two_fluid.blending]` (the thin vapour then moves with the liquid instead of racing through the sheet) and `solver.momentum.relaxation = 0.85`, switched on in the same `[[schedule]]`. At the full pressure of a diesel injector (1500 bar) end the run before the shed vapour collapses in the chamber: the liquid cannot be compressed, so the pressure there runs away ([pitfalls](../pitfalls.md#cavitation-runs)).

Start the averaging after the vortex has left and the vapour sheet has stopped growing. Look at a pressure field first: around the jet at the exit the pressure must be that of the outlet. A sheet that still grows pushes liquid out in front of it, so the exit shows more flow than the hole takes in: the vapour volume in `cavitation.csv` over time tells you (density times its growth per second is the surplus; times 180 on a wedge of 2°, times 2 on half a channel).

**3. Name the exit.**

```toml
[[output.nozzle]]
name = "hole"
exit = { point = [1.0e-3, 0.0, 0.0], normal = [1.0, 0.0, 0.0] }   # or the name of a boundary
inlet = "inlet"                   # its total pressure is p1
outlet = "outlet"                 # its static pressure is p2
from = 6.0e-6                     # the averaging starts here (default: half of the run)
```

A wedge gives the values of the whole hole by itself; for the half of a symmetric channel add `flow_share = 0.5`. `nozzle.csv` has the mass flow, the momentum flux, the two pressures, C_d, C_a and the vapour fraction over time; look at it before you trust the means. The means are taken of the mass flow ṁ, the momentum flux M and the pressures, and the coefficients follow from them:

| Value | Meaning |
|---|---|
| `discharge_coefficient` | C_d = ṁ/(A ρ U_B) |
| `velocity_coefficient` | C_v = U/U_B with the exit velocity U = M/ṁ |
| `area_contraction` | C_a = ṁ²/(ρ M A), so C_d = C_a C_v |
| `vapour_fraction` | area mean at the exit |
| `k`, `epsilon` | turbulence of the liquid that leaves |
| `cavitation_number` | K = (p₁ − p_v)/(p₁ − p₂) |
| `averaged`, `samples`, `mass_flow_deviation` | the time and the scatter of the means |

**4. Give the file to the injector.**

```toml
[[injector]]
name = "hole"
position = [0.0005, 1e-5, 1e-5]
direction = [1.0, 0.0, 0.0]
half_angle = 8.0
flow_share = 0.25                 # a quarter of the chamber
nozzle_file = "spray_c_nozzle.json"
rate_shape = [[0.0, 0.0], [5e-5, 1.0], [1.45e-3, 1.0], [1.5e-3, 0.0]]   # 1 = the full flow of the file
parcels_per_second = 1e6
```

The file fills the keys you leave out: `hole_diameter`, `area_contraction`, the mass flow (constant, or `rate_shape` times it), and for `kh-act` the turbulence at the exit (`nozzle_k`, `nozzle_epsilon`; with a `hole_length` the estimate of Huh and Gosman stays and takes the C_d of the file). A key you give wins. The parcels leave with ṁ/(ρ C_a A) = M/ṁ, the exit velocity of the nozzle run, so the spray starts with its mass and its momentum. With several holes in the file, `nozzle_name` picks one; the holes of a device take the record with their own name. `case.resolved.toml` shows the values the injector took.

**5. Compare.** `examples/studies/injector_nozzles/compare.py` sets the runs beside the measurements, `python3 -m tools.plot.nozzle` draws the fields, the throttle curve and the two sprays.

**6. What it leaves out.** The link goes one way: the spray does not act back on the nozzle, and the file holds means, so swings of the vapour sheet do not reach the spray. The liquid has one density, that at the exit. A wedge spreads the vapour evenly around the hole, and a slab has no side walls. How the runs compare with the measurements is in [gallery 502](../gallery/multiphase.md#injector-nozzle-handover).

**7. Check it on your machine.** `python3 tools/check/injector_nozzle.py` builds, runs the tests, writes the meshes again, runs the throttle at 70 bar and the spray with the file, and draws the pictures, one line per step (`--quick`: without the nozzle runs; `--long`: every pressure drop, Spray C and Spray A).

<a id="two-fluid-face-force"></a>
## 526. Keep the layers of two phases still (face-based pressure force)

Use this when a two-fluid run holds a sharp, flat interface: oil settling on water, a steam dome over a pool, a tank that sloshes. With the default force false currents of centimetres per second stay along such an interface, and with air on water they destroy it.

**1. Switch it on.** It needs the bounded transport, and the blending so that each layer is its own continuous phase.

```toml
[two_fluid]
transport = "bounded"
pressure_force = "face"          # default "cell"

[two_fluid.blending]
liquid_diameter = 1.0e-3         # m: drops of the liquid in the other layer
```

**2. Start from layers.** `initial` takes a number or an expression of x, y and z, here air above 50 mm:

```toml
[[two_fluid.phase]]
name = "air"
density = 1.2
viscosity = 1.8e-5
diameter = 1.0e-3
initial = "if(y > 0.05, 1, 0)"
```

Every cell must get a value from 0 to 1 and all phases together at most 1 (TWF001 names the first cell that does not). Phases that start from an expression start with the liquid's velocity, not with the rise speed of their bubbles.

**3. Choose the drop and bubble sizes with the surface in mind.** They set the drag in the cells of the interface. Small ones (0.1 mm) lock the two phases together there, and a wave swings as on a real surface; with 1 mm the phases slip past each other and the wave dies down much faster.

**4. Mind the time step.** Drops in air fall fast, 1 mm drops at about 4 to 5 m/s. Keep their Courant number below about 1.

**5. Read the results.** The speed of the mixture, α u_gas + (1 − α) u, is the one to look at: the fields of a phase show a velocity also where the phase is absent, that of its last drop.

**6. Check it on your machine.** `python3 tools/check/two_fluid_face_force.py` builds, runs the tests, the settling box with both forces and the sloshing box, draws the pictures and prints one line per step. The results are in [gallery 526](../gallery/multiphase.md#two-fluid-face-force).

<a id="cavitation-nuclei"></a>
## 558. Follow the nuclei of cavitation one by one

Water does not cavitate on its own. It needs nuclei, tiny gas bubbles that float in it, and a small nucleus holds out against a much lower pressure than a large one. `[nuclei]` (step 36, stage CV7) carries them as parcels through the flow. Every bubble follows the pressure on its way with the equation of Keller and Miksis, so it grows, collapses and rebounds in time.

**1. Which nuclei cavitate (one way).** The section works in any transient run of one liquid. The flow does not feel the bubbles. Use it to ask at which operating point the first bubbles appear, and how that depends on the water:

```toml
[nuclei]
concentration = 1.0e12              # nuclei per m³ of liquid
diameters = [5.0e-6, 1.0e-5, 2.0e-5]   # m, at reference_pressure
# shares = [0.6, 0.3, 0.1]          # default: equal
surface_tension = 0.0728            # N/m
vapour_pressure = 2339.0            # Pa, absolute
# nuclei_per_parcel = 1.0
cavity_diameter = 5.0e-4            # m: a bubble larger than this leaves the run
# paths = 200                       # the way of some 200 nuclei
```

- The gas in a nucleus is what holds the given diameter at `reference_pressure` (1 atm by default). Nuclei fill the liquid at the start (`fill = false`: not) and enter with the liquid at every inlet.
- `cavity_diameter`: the liquid does not feel the bubbles here, so one that stays in a low pressure keeps growing and ends up larger than the channel. At this size it leaves the run and counts in `cavities`.
- `diameters` and `shares` are the measured spectrum of the water. Tap water holds many nuclei of some 10 µm, degassed water few and small ones.
- `nuclei_per_parcel` keeps the number of parcels in hand. For the share that cavitates, some thousand parcels per size are enough.
- The time step is that of the flow. The bubble equation takes as many steps of its own as it needs.

**2. Read the results.**

| Output | What it holds |
|---|---|
| `result.json`, `solves[0].nuclei.sizes` | per size: nuclei released, those that cavitated (`activated`: grown beyond the critical diameter), the critical pressure and diameter (Blake) |
| `nuclei.csv` | per step: parcels, nuclei, the largest diameter, `events` (grown beyond `event_diameter`, 0.1 mm by default) and the book: released + returned = in the domain + escaped + cavities + handed + lost |
| `nuclei/parcels_<step>.vtkhdf` | the parcels for ParaView: diameter, largest diameter so far, pressure, speed of the bubble wall |
| `nuclei_paths.csv` | position, diameter, pressure and wall speed of about `paths` parcels at every step |

**3. From nuclei to vapour (hybrid).** With the vapour of the two-fluid model ([recipe 407c](#two-fluid-cavitation)) the large bubbles act on the flow:

```toml
[two_fluid.cavitation]              # as in recipe 407c
phase = "vapour"
# ...

[nuclei]
concentration = 1.0e12
diameters = [2.0e-5]
surface_tension = 0.0728            # the vapour pressure comes from the cavitation

[nuclei.hybrid]
# to_vapour = 0.1                   # share of the cell size
# from_vapour = 0.05
# smoothing_steps = 10
```

A bubble that has passed its critical size and is larger than a tenth of its cell becomes vapour of the two-fluid model. Vapour whose bubbles shrink below a twentieth of the cell comes back as a parcel. The vapour phase has no nuclei of its own in this mode: `nuclei_density` has no effect.

- `smoothing_steps`: the liquid makes room for a bubble that changes over during ten time steps. In one step the same volume gives a pulse of pressure, and in small test runs that pulse grew until the run ended.
- Small parcels take no room in the liquid. Keep `to_vapour` at or below 0.1, so that a bubble is still small against its cell when it changes over.

**4. What it leaves out.** Steady runs, rotating or moving meshes, periodic boundaries, `[vof]`, solid regions and `[energy]` (NUC002). Bubbles do not merge, split or touch each other, and gas does not dissolve in the liquid or leave it. A bubble next to a wall stays round; the jet of its collapse is not in the model.

**5. The slot orifice as an example.** [Gallery 558](../gallery/multiphase.md#cavitation-nuclei) shows both cases:

```sh
target/release/foehn flow examples/cases/flow/cavitation_nuclei_inception.toml --out output/inception
python3 -m tools.plot.nuclei inception inception.png output/inception
target/release/foehn flow examples/cases/flow/two_fluid_cavitation_nuclei.toml --out output/hybrid
python3 -m tools.plot.nuclei hybrid hybrid.png output/hybrid
```

**6. Check it on your machine.** `python3 tools/check/cavitation_nuclei.py` builds, runs the tests and both cases and draws the pictures, one line per step (`--quick`: only the tests).
<a id="cavitation-erosion"></a>
## 554. Where a cavitating flow erodes its walls

Cavitation bubbles that collapse near a wall can pit it. The erosion indicators (step 36, stage CV6) show where: they add up the energy that the vapour gives up when it collapses, and the share of it that reaches every wall face. They only observe the run; the flow is the same with and without them.

**1. Set up the cavitating flow first** (recipes [407c](#two-fluid-cavitation), [407m](#two-fluid-cavitation-venturi)). The vapour must come and go in the run as it does in the machine, so the case is transient, and the mesh and the time step must carry the shed clouds. A cloud that never leaves the sheet does no damage. Let the water be compressible (`liquid_density = "if97"` in `[two_fluid.energy]`): when the last vapour of a cycle collapses, a liquid of constant density answers with a pressure without bound and the run ends.

**2. Switch the indicators on.**

```toml
[two_fluid.cavitation.erosion]
driving_pressure = 10.1e5     # Pa, absolute: the pressure that closes the cavity
release = "rate"              # default; or "collapse-end"
from = 4.0e-3                 # s: leave out the start of the flow
# walls = ["plate"]           # default: every wall
```

- `driving_pressure`: vapour of the volume V holds the energy (p_d − p_v) V. For p_d take the pressure of the region where the clouds collapse, often that of the outlet. `"mean"` takes the time mean of the pressure in each cell, for a flow whose pressure differs a lot from place to place. `"local"` takes the pressure of the moment; inside a cloud that is close to the vapour pressure, so it gives a lower bound.
- `release`: `"rate"` sends the energy off where and when the vapour condenses. `"collapse-end"` keeps it with the bubbles and sends it off when they have shrunk to their nuclei, which is where a bubble gives off its pressure wave; vapour that grows again takes the energy back.
- `from`: the first vapour of a start from rest is not that of the running flow.

**3. Read the results.**

| Output | What it holds |
|---|---|
| `erosion.csv` | per step: the power of the collapse, sent off and on the walls (W), and the energies so far (J). `collapse_energy` = `released_energy` + `returned_energy` + `outflow_energy` + `held_energy` |
| `erosion_<wall>.csv` | per wall face, written with the fields: `energy` (J/m²), `power_mean`, `aggressiveness` and `power_max` (W/m²), `wall_pressure_max` (Pa) |
| field `collapse_energy` | where in the flow the vapour collapsed (J/m³) |
| fields `wall_collapse_energy`, `wall_aggressiveness` | the two indicators in the cells at the walls |

`aggressiveness` is the mean power weighted with the energy, ∫ė² dt / ∫ė dt. It is large where the energy comes in a few strong collapses, and small where the same energy trickles in. No threshold has to be chosen.

**4. Compare places and designs, not depths.** The energy leaves a cell in all directions, and a wall face takes the part of the sphere that it covers. In a wedge the face is the whole ring, in a plane case an endless strip. What the model leaves out: walls that lie in the shadow of others, losses on the way, the jet of a collapse at the wall, and the material. So the map says where the wall is hit and which of two designs is hit harder. It does not say how deep the pits are.

**5. Run long enough.** The map must stop changing its shape: compare `erosion_<wall>.csv` from two output times. Some ten shedding cycles are a good start.

**6. The radial rig as an example.** `two_fluid_cavitation_erosion.toml` is the rig of LEGI Grenoble, in which the plate erodes between radii of 19 and 32 mm:

```sh
target/release/foehn flow examples/cases/flow/two_fluid_cavitation_erosion.toml --out output/erosion
python3 examples/studies/radial_nozzle/compare.py output/erosion --chart wall.png
python3 -m tools.plot.erosion damage damage.png output/erosion
```

The case starts with half pressure steps (`solver.pressure.relaxation = 0.5`, eight outer iterations): with full ones the first rebound of the sheet ends the run at 3.3 ms. At 8 ms, when the sheet beats evenly, `[[schedule]]` goes back to full ones with five outer iterations, which is faster. With these loose tolerances the volume account of a step lags by 0.02 to 0.05 % of the flow while there is vapour. The last steps therefore converge fully (40 outer iterations), and the account at the end closes to 10⁻⁸.

How it compares with the experiment is in [gallery 554](../gallery/multiphase.md#cavitation-erosion). `examples/meshes/radial_nozzle.py --scale 1` writes a finer mesh; take the time step shorter by the same factor.

**7. Check it on your machine.** `python3 tools/check/cavitation_erosion.py` builds, runs the tests, writes the mesh again, runs the rig and draws the pictures, one line per step (`--quick`: only the first steps of the rig).
<a id="two-fluid-rotating-zone"></a>
## 551. Bubbles in a rotating zone

A stirrer, a pump or a propeller with bubbles in the water runs with the two-fluid model in a moving reference frame: the cells of a zone take the equations of a frame that turns with the rotor, the mesh stands still (`[[mrf]]`, recipe [rotating machinery](flow.md#mrf)). Each phase gets its own relative flux and its own Coriolis force.

**1. Name the turning zone and its walls.**

```toml
[[mrf]]
zone = "rotor"                   # a cell zone of the mesh; leave it out: all cells
axis = [0.0, 0.0, 1.0]
omega = 20.0                     # rad/s, or rpm = 191.0

[boundary.blades]
type = "wall"
velocity = ["-20.0 * y", "20.0 * x", 0.0]   # the walls turn with the zone
```

The edge of the zone must be a surface of revolution about the axis, as for one fluid. The velocities in all files are the absolute ones, of the gas too.

**2. Set up the phases as in a run without rotation** (recipe [368](#two-fluid)). The run is transient with `scheme = "bdf1"` and a fixed step. With the virtual mass switched on, the added mass of the bubbles takes the accelerations of the turning frame as well (`virtual_mass = 0.5` needs `transport = "bounded"`).

**3. Know what a frozen rotor means.** The blades keep their place against the baffles, so the flow in time is that of one position of the rotor. Use it for the gas between and behind the blades, not for the beat of blades and baffles. Sliding interfaces (`[[sliding]]`) and a turning domain (`flow.frame_rotation`) do not run with `[two_fluid]` yet (TWF002).

**4. One blade is enough.** When the flow repeats from blade to blade, mesh one passage and pair its two cut sides with the angle of the passage. The velocities of all phases turn as they cross.

```toml
[boundary.side_a]
type = "periodic"
partner = "side_b"
rotation_angle = 72.0            # degrees: five blades
rotation_axis = [1.0, 0.0, 0.0]
[boundary.side_b]
type = "periodic"
```

The pair takes no `mass_flow` or `pressure_gradient`, and not `pressure_force = "face"`. The other limits are in [recipe 425](boundary-conditions.md#periodic-sector). The cloud of one blade cannot differ from that of its neighbour; a wake that differs from blade to blade needs the full rotor.

**5. Check the drift.** In water that turns as a solid body the pressure rises outwards by ρ_l Ω² r per metre. A small bubble therefore drifts to the axis with the speed at which it would rise under g = Ω² r. `two_fluid_turning_box.toml` is this case with an exact answer:

```sh
target/release/foehn flow examples/cases/flow/two_fluid_turning_box.toml --out output/turning_box
# output/turning_box/line_ray.csv: u, v of the water and u_gas, v_gas of the air along a radius
```

**6. A stirred vessel.** `examples/studies/mixer/aerated.toml` has a rotor with three blades and three baffles on the wall ([gallery 551](../gallery/multiphase.md#two-fluid-rotating-zone)):

```sh
pip install gmsh
python3 examples/meshes/mixer.py --blades 3 --baffles 3 --size 2.4e-3
target/release/foehn flow examples/studies/mixer/aerated.toml --out output/aerated
```

Watch the air behind the blades. The slab has no gravity, so the pockets of air only grow. With 3 % of air in bubbles of 1 mm single cells filled to more than 99.9 % after 0.5 s and the run broke, with any time step. `[two_fluid.blending]` is needed as soon as a cell holds more air than water.

**7. Check it on your machine.** `python3 tools/check/two_fluid_rotating_zone.py` builds, runs the tests (a sector against the whole ring among them) and the turning box, one line per step.

<a id="cavitating-propeller"></a>
## 561. Let a propeller cavitate

A propeller is the hardest common case of cavitation: thin sharp edges, a tip vortex, and a rotating frame. This recipe takes the Potsdam propeller VP1304 (step 36, stage CV5) through it; the steps are the same for a pump.

**1. Mesh one blade passage.** `examples/meshes/pptc_propeller.py` builds the 72° passage of the five-bladed propeller from hexahedra: thin layers round every section of the blade, a block across the passage, and periodic sides that fit each other. It reads the CAD file of the blade, which SVA Potsdam gives away on its web page and which is not part of this repository:

```sh
pip install gmsh numpy
python3 examples/meshes/pptc_propeller.py BLADE.stp examples/studies/pptc_propeller/pptc_propeller.su2
```

Tetrahedra do not work here. At the sharp trailing edge their layers fold, and the run broke in the first iterations.

**2. Run it without cavitation first.** Steady, in the frame of the blade (`[[mrf]]`), with SIMPLE and the factors 0.6 for velocity and 0.2 for pressure:

```sh
target/release/foehn flow examples/studies/pptc_propeller/steady.toml --out pptc/steady
```

SIMPLEC with its larger steps diverged on this mesh.

**3. Start the vapour from that flow, and lower the pressure slowly.** A two-fluid run that starts from water moving at one speed everywhere answers with a water hammer. `--restart` of a steady run of one liquid fills in the start of the two-fluid run:

```sh
target/release/foehn flow examples/studies/pptc_propeller/cavitation.toml --restart pptc/steady/restart.h5 --out pptc/cavitation
```

The table `opening` keeps the pressure behind the propeller at 2 bar at first and lowers it to its final value over 8 ms, a fifth of a turn. The final value follows from the cavitation number: p = p_v + σ_n ρ n² D² / 2.

**4. Three settings that keep it running.**

| Setting | Why |
|---|---|
| `[solver.pressure] relaxation = 0.4` | the cells beside the thin edge are skewed up to 83°; the full pressure correction grew from one outer iteration to the next |
| `time_step = 2.5e-5` | 1600 steps per turn, 0.2° each |
| `liquid_diameter = 1.0e-6`, `maximum_diameter = 2.0e-5` | small drops and bubbles keep the vapour and the water together where a cell is almost full of vapour |

At 18 ms `[[schedule]]` adds a velocity relaxation of 0.8. Without it the run broke at 18.8 ms in the small cavity between the blade root and the hub; ten times stricter outer iterations did not cure that. The vapour settles after about 22 ms, so average from there. `foehn` ends with a failed check: with these loose tolerances the volume account of the last step misses by 2·10⁻⁵ of the flow.

**5. Read the thrust.** `forces.csv` holds the force and the torque of the one blade of the passage. `compare.py` turns them into K_T and K_Q of the propeller, averages the cavitating run and puts both next to the measurements:

```sh
python3 examples/studies/pptc_propeller/compare.py pptc/steady pptc/cavitation --from 0.022 --out thrust.png
python3 -m tools.plot.propeller blades blades.png pptc/cavitation "Potsdam propeller, J = 1.019"
```

**6. What it leaves out.** Every blade sees the same flow, so no wake of a ship and no shaft that is inclined. The tip vortex needs a much finer mesh to hold its low pressure over a long way behind the blade.

**7. Check it on your machine.** `python3 tools/check/propeller.py` runs the tests of the rotating frame with twisted faces and of the start from a steady run, one line per step. With `--blade BLADE.stp` it also builds the mesh and runs the propeller without cavitation.

<a id="vof-nozzles"></a>
## 678. Pour a thick liquid out of a nozzle that stands in the mesh

Examples: `examples/cases/flow/vof_thick_sheet.toml`, `vof_moving_slot.toml`.
With a [pour file](particles.md#pour-both-solvers) you get all of this
written for you, and the same pour with particles.

**1. Mesh a plain box** around everything the nozzle passes, and eight cells
more behind the opening, where its tube stands. Give one side a
`static-pressure-outlet`, so that air can leave.

**2. Write the liquid as the first phase** and the nozzle below it:

```toml
[vof]
full_stress = true        # the whole viscous stress: a must for a thick liquid

[[vof.phase]]
name = "syrup"
density = 1400.0
[vof.phase.rheology]
model = "power_law"
consistency = 50.0        # Pa s
index = 1.0

[[vof.nozzle]]
name = "slot"
diameter = 0.006                                  # m: in 2D the width of a slot
path = [[0.0, 0.0, 0.01, 0.0], [1.2, 0.12, 0.01, 0.0]]   # s, m, m, m
flow = [[0.0, 0.0], [0.02, 0.84], [1.2, 0.84]]    # s, kg/s (2D: per metre)
```

`position` in place of `path` holds it still; `direction`, `shape = "slot"`
with `length`, `width` and `along`, and `array` are those of a
[particle case](../cases/sph.md#particle-case-file-keys).

**3. Let the plate vent** where the liquid lands (`[vof.venting]` with
`walls`, `open = true` and a `pressure_scale` of the weight of five cells of
liquid). Otherwise a film of air stays under it and the liquid slides.

**4. Solve** with `algorithm = "piso"`, `outer_iterations = 4` and a time step
that follows `max_cfl = 0.5`.

**5. Read the amount** in `vof.csv`: `poured` is what the nozzles gave,
`in_nozzles` what still stands in their tubes (m³), `in_walls` what
stands in the walls of the tubes: a tube that moves through the cells leaves
some there and gets it back (a few per cent of its content).

**6. If it is refused** (`VOF001`): the message names the cause, mostly fewer
than four cells across the opening or a tube that leaves the mesh.
