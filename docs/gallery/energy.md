# Energy equation and heat transfer

Part of the [Example gallery](../gallery.md): the energy equation of the fluid (stage 7, D150) with temperature-dependent c_p, k and μ, viscous heating and the thermal wall conditions, checked by manufactured and exact solutions ([specification](../requirements/stage7-energy-buoyancy-cht.md)).

| # | Example | Stage | Feature |
|---|---|---|---|
| 154 | [A heated cavity, conduction with k(T) and a Couette flow heated by its friction](#energy-fluid) | 7 | `[energy]`, `[boundary.<name>.energy]`, `[fluid] specific_heat`, `conductivity`, `viscous_heating`, `temperature_dependent`, `[solver.energy]` |
| 156 | [A heated wall cooled by a channel flow, and a composite wall](#cht-solids) | 7 | `[regions.<name>] kind = "solid"`, `[materials.<name>] kind = "solid"`, `[mesh.generate] zones`, `interface-<region>` |
| 158 | [A finned heat sink in a turbulent air channel, and a turbulent channel over a conducting wall](#cht-turbulent) | 7 | `[turbulence]` with solid regions, `[energy] wall_function`, `turbulent_prandtl` |
| 159 | [A heated wall switched on, and two bodies brought into contact](#cht-transient) | 7 | `[time]` with solid regions, `heat.csv`, `<probe>_T`, `[energy] exact` with `erf` |
| 160 | [A chip on a circuit board with a thermal pad, and an orthotropic patch test](#cht-contact) | 7 | `[interfaces.<name>] contact_resistance`, `thin_wall`, orthotropic `conductivity`, `[regions.<name>] axes`, `[[energy.sources]]` |
| 511 | [Two printed heat sinks against their measurement: a pin array and topology-optimised fins in an air duct](#printed-heat-sink) | step 30, V1 | `[regions.<name>] kind = "solid"` in 3D on a Gmsh mesh, `[solver.energy] preconditioner = "reduction"`, `[initial] potential_flow`, `flow.json` `scalars[].boundaries`, `examples/studies/printed_heat_sink/compare.py` |
| 180 | [A heated wall brought to its steady and periodic state with thermal acceleration](#cht-acceleration) | 7 | `[energy.acceleration]` `inertia_scale`, `period`, `restore`, `restore_ramp`, `heat.csv` `inertia_scaling` |
| 190 | [A pulsating channel over a heated wall, coupled by the cycle-averaged loop](#cht-cycle) | 7 | `[energy.cycle]` `period`, `solid_model`, `update`, `enabled`, `cycle_coupling.csv`, `cycle_faces.csv` |
| 202 | [A thin-skin wall under a pulsating channel: the skin swing, fully coupled cycles at the end and the CHT restart](#cht-cycle-skin) | 7 | `[energy.cycle]` `skin`, `skin_harmonics`, `resolved_cycles`, `cycle_faces.csv` `t_wall_amplitude`, CHT `restart.h5` |
| 208 | [A heated wall warmed up with the flow held, and a pulsating channel warmed up by the cycle loop](#cht-frozen-flow) | 7 | `[energy.frozen_flow]` `time_step`, `refresh_change`, `start`, `result.json` `frozen_flow`; `[energy.cycle] solid = "transient"`, `march_cycles`, `march_steps`, `cycle_coupling.csv` `march_jump` |
| 206 | [Water and oil in counterflow across a steel plate: two fluids in one conjugate case](#two-fluids) | 7 | `[regions.<name>] kind = "fluid"` with `material`, `temperature`, fluid parts, REG003–REG006 |
| 534 | [Laminar air in a narrow gap beside turbulent water: a turbulence model per fluid region](#region-models) | 7 | `[regions.<name>] turbulence = "laminar"`, `turbulent_prandtl`, REG011 |
| 541 | [A triple-glazed window in winter: argon and krypton sealed between the panes, each with its own pressure](#closed-parts) | 7 | closed fluid parts, `[regions.<name>.buoyancy]`, `thermodynamic_pressure = "closed-volume"`, `density.closed_parts` |
| 543 | [Heat recovery between six air channels: corrugated foils as thin walls, and the numbers of the exchanger](#exchanger) | 7 | `[interfaces.<name>] thin_wall` between two fluids, `[[output.exchangers]]`, `exchanger.<name>.*`, EXC002 |
| 548 | [Tube-and-fin heat exchanger: water, air, copper and aluminium in one cell](#tube-fin-cell) | 7 | two fluids and two solids, a laminar beside a turbulent region, meshed fins, fin efficiency, `[[output.exchangers]]` |
| 396 | [Heat pipe: wall, wick and vapour with evaporation and condensation at the wick surface](#heat-pipe) | step 31 | `[interfaces.<name>] phase_change`, `porous.effective_conductivity`, variable density with several fluids |
| 396b | [Laptop heat pipe: a flattened pipe in 3D with a two-layer wick, two chips and a fin stack](#laptop-heat-pipe) | step 31 | `[interfaces.<name>] phase_change` in 3D on a Gmsh mesh, two porous regions of one liquid |
| 396f | [Heat pipe report: thermal resistance, equivalent conductivity, wall uniformity and the heat transport limits over the operating temperature](#heat-pipe-report) | step 31 | the `heat_pipe` block of `result.json` (HP4) |
| 396g | [A heat pipe against gravity: the tilted laptop pipe, the hydrostatic head in the wick and the capillary limit over the tilt](#heat-pipe-tilt) | step 31 | `[gravity]` with a `phase_change` interface (HP6), `gravity_head`, `phase_<name>.csv` |
| 396h | [A heat pipe that dries out: the tilted pipe with coarse pores, a drained wick and a hot CPU](#heat-pipe-dryout) | step 31 | `phase_change` `dry_out`, `pore_size_index`, `residual_saturation`, `saturation_relaxation`, `permeability_floor` (HP7), `dry_fraction`, `saturation_min`, the `saturation` field |
| 396i | [The boiling limit of a heat pipe: the wall superheat under the chips against the superheat at which bubbles grow](#heat-pipe-boiling) | step 31 | `phase_change` `nucleation_radius` (HP8), `heat_pipe[].limits.boiling`, `boiling`, `nucleation_use` |
| 379 | [Two concentric pipes with an air gap, one periodic module: three fluids and three solids](#periodic-cht) | 7 | periodic pairs through solid regions, `[boundary.<name>.energy] periodic = "heat-flux"`, `bulk_temperature`, a `mass_flow` drive per fluid part |
| 221 | [Start values per region and per fluid part: every domain of an exchanger starts on its own](#start-values) | 7 | `[regions.<name>.initial]`, `temperature = "inlet"`, the start pressure of every fluid part from its own boundaries, REG007–REG010, `flow.json` `start_values` |
| 238 | [The conservation ledger as data: a heated cavity's mass, kinetic and thermal accounts](#ledger) | 7 | `result.json` `balance.last.ledger` and `pairs`, `Rates::book`, thermal account |
| 387c | [The first law of a conjugate case: energy in, out, sources, work and storage, per region and over the run](#first-law) | 7 | `balance.first_law`, `first_law_run`, `balance.csv` `E_in` … `first_law_relative`, BAL004 |
| 387d | [The heat the reactions release, on a row of its own: a piloted jet flame](#reaction-heat) | 7 | `reaction heat release`, `e_reaction`, `e_radiation`, `reaction_energy_rows`, `balance.csv` `E_source_reaction`, `E_source_radiation` |
| 387e | [The energy equation of a mixture in its sensible enthalpy: the jet flame closes its balance and burns hotter](#mixture-enthalpy) | 7 | `[energy] mixture_enthalpy`, `mixture_enthalpy_start`, h-form of D150 for mixtures |
| 406h | [Volume sources: a duct takes hot gas, a draw-off, a fan and a cooler, and a furnace releases its bed volatiles over the splash zone](#volume-sources) | step 35, BFB-4a | `[[sources]]` `zone`, `box`, `profile`, `mass`, `temperature`, `composition`, `velocity`, `scalars`, `power`, `conductance`, `ambient`, `force`, `drag`; `[boundary.<name>.species] convective_only`; `result.json` `sources`; ledger row `volume sources`; SRC001–SRC004; `tools/check/volume_sources.py` |
| 186 | [A warm strip in a closed air enclosure, and a stratified box that stays at rest](#buoyancy) | 7 | `[gravity]`, `[buoyancy] model = "boussinesq"`, `expansion_coefficient`, `static_pressure` |
| 195 | [Air between walls at 960 K and 240 K, a heated duct and two closed boxes](#variable-density) | 7 | `[energy] density = "variable"`, `thermodynamic_pressure`, `pressure_work`, `[buoyancy] model = "variable-density"`, `density` |
| 397c | [Sound waves in a gas: a tone burst from a membrane in a closed box, and a pulse on the exact solution](#all-speed-compressible) | step 33 | `[energy] density = "compressible"`, `[analytic] type = "sound-pulse"`, `flow.json` `density.compressible`, CMP001–CMP003, CMP010 |
| 397d | [A gas creeping through a gap from 2 bar to 1 bar: the all-speed form with the coupled algorithm](#all-speed-coupled) | step 33 | `[energy] density = "compressible"` with `[solver] algorithm = "coupled"`, `[analytic] type = "gas-film"` |
| 397e | [Compression heats a gas: sound at its true speed, a tube pumped up and the work of a lid (the total energy)](#all-speed-total-energy) | step 33 | `[energy] density = "compressible"`, `flow.json` `density.compressible.total_energy` |
| 397g | [A nozzle with a normal shock: total conditions at the inlet, a supersonic outlet, and open ends that let sound out](#all-speed-boundaries) | step 33 | `total_temperature`, `non_reflecting`, `relaxation_length`, `[compressible] limiter`, `time.max_acoustic_cfl`, fields `mach` … `entropy`, CMP004–CMP007 |
| 397h | [Shocks without ringing: the hybrid flux in a nozzle and in four shock tubes](#all-speed-shock-flux) | step 33 | `[compressible] flux = "hybrid"`, `blending_threshold`, `[analytic] type = "shock-tube"`, field `flux_blending`, CMP008 |
| 397i | [A wedge and an expansion corner at Mach 2: the supersonic inflow against the oblique shock and the Prandtl–Meyer fan](#all-speed-supersonic-inflow) | step 33 | `velocity-inlet` with `pressure`, `flow.json` `supersonic_inflow`, `blending_held`, `pressure_solves_at_limit`, CMP011, CMP012 |
| 397j | [Pistons in a gas: a shock, an expansion wave and a closed cylinder on a moving mesh, with the work of the piston in the first law](#all-speed-moving-mesh) | step 33 | `[mesh_motion]` with `density = "compressible"`, first-law rows `work on the moving wall`, `kinetic energy convected`, `pressure, −p V`, `fields_every` |
| 397k | [A vessel empties through a choked nozzle: the pressure on its exact law, a shock that walks to the throat, and runs that continue bit for bit from a restart file](#all-speed-vessel) | step 33 | `[run] restart`, `restart_at` with `density = "compressible"`, time steps from a steady file, `examples/meshes/nozzle.py --vessel`, `fields_times`, `[[output.probes]]` |
| 397l | [A wedge at Mach 2 on three ranks: the all-speed form on several ranks, every output file byte for byte that of one rank](#all-speed-ranks) | step 33 | `[run] rank_count`, `--ranks` and `[run] ranks` with `density = "compressible"`, a restart file read on another number of ranks, `ranks.vtkhdf`, `tools/check/ranks_same.py` |
| 397m | [Carbon dioxide at 100 bar as a real gas: the equations of Peng–Robinson and Soave–Redlich–Kwong in a shock tube and a nozzle](#all-speed-real-gas) | step 33 | `density = { form = "peng-robinson" }` or `"soave-redlich-kwong"` with `density = "compressible"`, field `compressibility_factor`, `flow.json` `real_gas`, first-law rows `real-gas enthalpy departure`, CMP009 |
| 403a | [Hydrogen and air in the all-speed form: a shock rolls up a cylinder of hydrogen, a hydrogen-driven shock tube, and a closed vessel that burns to its exact equilibrium](#all-speed-species) | step 33 | `[species]` and `[chemistry]` with `density = "compressible"`, `[analytic]` `right_gas_constant`, `right_heat_capacity_ratio`, sound-pulse `density`, `tools/plot/two_gas_tube_exact.py`, `tools/plot/closed_vessel_exact.py` |
| 403b | [A transonic diffuser with k-ω SST: a weak and a strong shock, and the layer that separates behind the strong one](#all-speed-turbulence) | step 33 | `[turbulence]` with `density = "compressible"`, `examples/meshes/sajben.py`, `tools/plot/sajben_diffuser.py` |
| 403d | [An under-expanded jet started from still air in a steady run: a pseudo-time step per cell, and limits that keep the pressure and the temperature positive](#all-speed-jet-start) | step 33 | `[solver.pseudo_time]` `courant`, `courant_acoustic`, `courant_start`, `energy`, `[solver.limits]`, expressions in `[initial]` `velocity` and `pressure`, steady `fields_at`, `flow.json` `local_step`, CMP013, `examples/meshes/jet_plume.py`, `tools/plot/jet_start.py` |
| 524 | [The Mach disk of a round under-expanded jet against its measured place](#mach-disk) | step 33, V10 | `[mesh] wedge`, `[compressible] blending_threshold`, `k` and `omega` of open boundaries, `examples/meshes/round_jet.py`, `tools/plot/round_jet.py` |
| 536 | [A far field: an airfoil at Mach 2 in a box of one boundary type, and a sound pulse that leaves without an echo](#far-field) | step 33 | `type = "far-field"`, `examples/meshes/diamond_airfoil.py`, `tools/plot/diamond_airfoil.py`, `tools/plot/pressure_pulse.py` |
| 552 | [An exhaust valve: choked in its gap, supersonic in the port, held open and opening while the cylinder empties](#exhaust-valve) | step 33, V9 | `examples/meshes/poppet_valve.py`, `[mesh_motion] displacement`, `[mesh] wedge`, `tools/plot/poppet_valve.py` |
| 601 | [A sharp-edged orifice: the narrowed jet against an exact solution and against measurements](#sharp-edged-orifice) | step 33, V17 | `[compressible] blending_threshold`, `[solver.energy] relaxation`, `[mesh] wedge` or `thickness`, `tools/plot/orifice.py` |
| 539 | [Water hammer, and a vessel that is not meshed](#water-hammer) | step 33 | `density = { form = "compressible-liquid" }`, `plenum` of an outlet, `tools/plot/water_hammer.py`, `tools/plot/plenum.py` |
| 403g | [Hydrogen pushes hot air along a tube in the low-Mach form: the contact keeps its temperatures and its speed](#low-mach-contact) | step 33 | `[species]` with `properties = "mixture"`, `[solver.scalar] limiter = "barth-jespersen"`, `examples/cases/flow/hydrogen_air_contact.toml`, `tools/plot/hydrogen_air_contact.py` |
| 272 | [Natural convection benchmarks: a heated square cavity at Ra 10³ to 10⁶, a vertical plate and mixed convection with flow reversal](#natural-convection) | 7 | `[buoyancy] model = "boussinesq"`, `[analytic] type = "buoyant-slot"` `mean_velocity`, periodic `mass_flow` with gravity, `wall_probes` heat flux |
| 346 | [Wall heat flux, heat transfer coefficient and Nusselt number on a laminar flat plate](#wall-heat) | 7 | `[output] derived` `wall-heat-flux`, `heat-transfer-coefficient`, `nusselt-number`, `[output.reference] length`, `foehn post derive` |
| 509 | [Finned tubes in a heated gap: what straight and branched fins capture, at which pressure drop, and what radiation adds](#finned-tube-gap) | step 30, F0 | `[boundary.<name>] type = "periodic"` with `mass_flow` across bodies, `[[energy.sources]]`, `[radiation]`, `coolant_heat` in `heat.csv` |

---

<a id="energy-fluid"></a>
## 154. A heated cavity, conduction with k(T) and a Couette flow heated by its friction

<img src="../figures/gallery/energy_cavity.png" alt="The temperature in the lid-driven cavity at Re = 100 with the lid at 310 K and the bottom at 300 K, Pr = 0.71, with the streamlines in white: the lid drags warm fluid down the right-hand wall and the primary vortex wraps it around its core" width="560" height="473">

**The heated cavity.** `cavity_heated.toml` is the Re = 100 cavity of
`cavity_re100.toml` with the lid held at 310 K, the bottom at 300 K and
adiabatic side walls; Pr = μ c_p/k = 0.71. The lid drags warm fluid down
the right-hand wall, the primary vortex wraps it around its core and the
heat leaves through the bottom. The run converges in 439 outer iterations
on 64 × 64 cells. The report gives the heat flow of each wall: 288.5 W/m²
enter at the lid and leave at the bottom, the mean Nusselt number is
Nu = q L/(k ΔT) = 2.05, and the heat balance closes to 7·10⁻¹² of the
largest flow. The temperature does not act on the flow yet (buoyancy is
PR 7b1).

<img src="../figures/gallery/energy_checks.png" alt="Left: the temperature of the manufactured conduction solution with k(T) = 1 + 0.01 (T − 300) on a perturbed 64 x 64 mesh. Middle: the conductivity that follows the temperature, from 1.0 at the walls to 1.5 in the centre. Right: the temperature across a Couette flow heated by its own friction on 8, 16 and 32 cells against the exact parabola" width="800" height="232">

**Conduction with k(T) (check V7.1).** `conduction_mms.toml` solves
∇·(k(T)∇T) + q''' = 0 in the unit square, perturbed by 15 %, with
k(T) = 1 + 0.01 (T − 300) W/(m K), the manufactured solution
T = 300 + 50 sin(πx) sin(πy) K and the source that belongs to it. The
conductivity is refreshed from the temperature in every outer iteration,
here from 1.0 at the walls to 1.5 in the centre. The L2 error is 0.112,
0.0258 and 0.00668 K on 16², 32² and 64² cells, observed orders 2.11 and
1.95 (the case requires 1.8 to 2.2); on the finest mesh 20.000 W of source leave through the four walls, with a
reported imbalance of 2·10⁻⁴ (the reported wall flux takes the orthogonal
part of the gradient, so the perturbed mesh shows a small gap).

**Couette flow heated by its friction (check V7.2).** In
`couette_viscous_heating.toml` the upper wall moves at U = 1 m/s over a
gap of h = 1 m (μ = 0.1 Pa s, k = 0.05 W/(m K)), both walls are held at
300 K and `viscous_heating = true` adds Φ = μ (∂u/∂y)². The temperature is
the parabola T = T₀ + μU²/(2k) η(1 − η), 0.25 K above the walls on the
centre line (Brinkman number 1):

| Cells across | L2 error of T (K) | Wall heat flux (W/m²) | Balance |
|---|---|---|---|
| 8 | 3.906e-3 | −0.0500 | 1e-9 |
| 16 | 9.766e-4 | −0.0500 | 3e-9 |
| 32 | 2.441e-4 | −0.0500 | 1e-8 |

The observed order is 2.000. Each wall takes half of the friction power
μU²/h = 0.1 W/m², and the conduction out of the walls equals the viscous
heating of the report.

**Properties that follow the temperature.** With a `material` the
specific heat, the conductivity and the viscosity come from the database
as functions of T (`temperature_dependent = true`, the default); μ(T)
reaches the momentum equation in every outer iteration. A Couette flow of
air between walls at 300 K and 600 K bends its velocity profile by 4 %
against the linear one, which comes back to below 10⁻⁶ with
`temperature_dependent = false` (`tests/energy.rs`). The convection
condition h (T∞ − T_w) gives the exact series resistance of a slab and a
film, and a `heat_flow` in W is spread over its boundary.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/cavity_heated.toml --out output/cavity_heated
target/release/foehn flow examples/cases/flow/conduction_mms.toml --out output/conduction \
    --set 'verification.levels=[2]' --set output.vtkhdf=true
for l in 0 1 2; do
  target/release/foehn flow examples/cases/flow/couette_viscous_heating.toml \
      --out output/couette_$l --set "verification.levels=[$l]" \
      --set 'output.lines=[{name="across",from=[1.0,0.0,0.05],to=[1.0,1.0,0.05],points=64}]'
done
python3 -m tools.plot.energy_fields docs/figures/gallery output/cavity_heated \
    output/conduction output/couette
```

---

<a id="cht-solids"></a>
## 156. A heated wall cooled by a channel flow, and a composite wall

<img src="../figures/gallery/cht_heated_wall.png" alt="Left: the temperature in a solid wall 0.2 m thick and the channel flow above it at Re = 100, with streamlines in white; the wall conducts ten times better than the fluid and is heated from below with 1000 W/m², the fluid warms from 300 K at the inlet towards the outlet. Right: the temperature along the top of the wall for conductivity ratios 0.1, 10 and 100; the better the wall conducts, the flatter and cooler its profile" width="800" height="243">

**A heated wall under a channel flow.** `cht_heated_wall.toml` is the
first conjugate case: one generated mesh of 80 × 30 cells holds a channel
1 m high and a solid wall 0.2 m thick below it, 4 m long, marked by a
`zones` box of the generator. The fluid enters at 300 K with 1 m/s
(Re = 100, Pr = 0.71); the outer face of the wall takes 1000 W/m². The
flow runs on the fluid cells, where the faces against the wall become the
no-slip boundary `interface-wall`; the temperature runs on all cells, with
the series conductance of the two half cells at every face between the
materials. All of the heater's 160 W (4 m × 0.04 m) cross the interface
and leave with the flow, and the heat balance of the whole domain closes
to 5·10⁻¹². With k_s/k_f = 10 (left) the heat spreads along the wall
towards the inlet, where the fluid is cold. The right-hand plot runs the
same case with three wall conductivities:

| k_s/k_f | Outer iterations | Heated face, mean (K) | Interface, mean (K) | Hottest cell (K) |
|---|---|---|---|---|
| 0.1 | 146 | 459.11 | 317.11 | 451.77 |
| 10 | 146 | 318.53 | 317.11 | 324.05 |
| 100 | 146 | 317.57 | 317.43 | 319.87 |

The interface mean is the same 317.1 K for the two lower ratios because
the fluid sees the same heat flow; a poor conductor (0.1) needs 142 K
across its thickness to pass it, a good one (100) spreads it so evenly
that the wall is almost isothermal.

**A composite wall (check V7.4).** `cht_composite_wall.toml` stacks a
solid with k = 200 W/(m K), a closed fluid layer at rest with k = 2 and a
solid with k = 20 000, 0.4 m each, between 300 K and 400 K: conductivity
ratios 1 : 100 : 10⁴. The temperature is piecewise linear and the series
heat flux is q = ΔT/Σ tᵢ/kᵢ = 495.0005 W/m². The run gives it at both
outer walls and at both interfaces to 10⁻⁹ relative, and the interface
temperatures 300.990 K and 399.990 K to 10⁻⁹ K (`tests/cht.rs`).

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/cht_composite_wall.toml --out output/cht_wall
for r in 0.1 10 100; do
  k=$(python3 -c "print(14.084507042253522 * $r)")
  target/release/foehn flow examples/cases/flow/cht_heated_wall.toml --out output/cht_$r \
      --set "materials.wall-solid.conductivity=$k" --set output.vtkhdf=true
done
python3 -m tools.plot.cht_fields docs/figures/gallery output/cht
```

<a id="cht-turbulent"></a>
## 158. A finned heat sink in a turbulent air channel, and a turbulent channel over a conducting wall

<img src="../figures/gallery/cht_heat_sink.png" alt="Top: the temperature around an aluminium heat sink with three fins in a turbulent air channel, with streamlines in white; the metal is almost isothermal at about 329 K, warm air collects in the slow vortices between the fins and a long recirculation behind the last fin. Bottom: the speed, with the air accelerated to about 15 m/s over the fin tips and nearly at rest between the fins" width="800" height="440">

**A finned heat sink.** `cht_heat_sink_turbulent.toml` puts an aluminium
heat sink (k = 167 W/(m K)) on the floor of a plane channel 50 mm high:
a base 100 mm long and 5 mm thick with three fins 3 mm thick and 20 mm
tall. Air enters at 5 m/s and 300 K (k-ω SST with the automatic wall
treatment), and a chip under the base puts 2000 W/m² into the metal.
One mesh of 300 × 50 cells holds both: the flow runs on the air, the
temperature on everything, and every face between the air and the
aluminium takes the thermal wall function of Kader in series with the
half cell of the metal. The run converges in 1007 outer iterations
(2.5 min on 4 threads). All 2.000 W of the chip (per 10 mm of depth)
cross the interface and leave with the air, 0.68 K warmer on average;
the heat balance closes to 4·10⁻⁷. The aluminium conducts so well that
its top varies by only 0.7 K (328.5 to 329.2 K); the mean heat transfer
coefficient over the wetted surface is
q/(T_i − T_in) = 869.6 W/m² / 28.45 K = 30.6 W/(m² K). The fins block
half of the channel, so the air speeds up to 15 m/s over their tips,
while slow vortices fill the gaps between them, hold the warm air and
cool the inner fin faces poorly. The first-cell y⁺ on the metal runs
from 0.2 in the gaps to 24 at the fin tips, which the automatic wall
treatment and the thermal law bridge.

<img src="../figures/gallery/cht_turbulent_channel.png" alt="Left: the temperature of a turbulent channel flow over a solid wall held at 350 K on its outer face, the lowest 0.45 m of the 1.1 m high channel, stretched in height; the wall is warm and the fluid warms in a thin layer above it. Right: the cell temperatures across the wall and the fluid at x = 15 m for k-epsilon and k-omega SST: linear in the wall, a jump at the interface carried by the wall function, and the turbulent profile in the fluid" width="800" height="254">

**A turbulent channel over a conducting wall (check V7.36).**
`cht_turbulent_channel.toml` is half of a plane channel (H = 1 m, a
symmetry plane on top, Re = 2·10⁵, Pr = 0.71) over a solid wall 0.1 m
thick whose outer face is held at 350 K. The wall's resistance
t/k_s = 0.5 m²K/W is of the order of the fluid side's 1/h_w, so both
matter. The same channel without the solid, whose wall carries the
wall function in series with a convection condition h = k_s/t to 350 K,
is the independent path of the fluid-only code (stage 6f); the two must
agree, since the solid's axial conduction is negligible here
(`tests/cht.rs`):

| Model | Outer iterations | Heat flow, conjugate (W) | Heat flow, fluid only (W) | Interface, conjugate (K) | Wall, fluid only (K) |
|---|---|---|---|---|---|
| k-ε, scalable | 56 | 107.692 | 107.681 | 323.077 | 323.080 |
| k-ω SST, automatic | 64 | 106.023 | 106.006 | 323.494 | 323.498 |

The heat flow through the interface equals that of the outer face to
10⁻⁶, the drop across the wall is q t/k_s to 10⁻³, and the heat balance
closes to 10⁻¹⁰. On the right the temperature is linear in the wall and
jumps at the interface by the wall function's 1/h_w (first-cell y⁺ 70
to 85).

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/cht_heat_sink_turbulent.toml --out output/cht_sink
target/release/foehn flow examples/cases/flow/cht_turbulent_channel.toml --out output/cht_channel_keps
target/release/foehn flow examples/cases/flow/cht_turbulent_channel.toml --out output/cht_channel_sst \
    --set turbulence.model=k-omega-sst --set turbulence.wall_treatment=automatic
python3 -m tools.plot.cht_turbulent docs/figures/gallery output/cht_sink \
    output/cht_channel_keps output/cht_channel_sst
```

<a id="cht-transient"></a>
## 159. A heated wall switched on, and two bodies brought into contact

<img src="../figures/gallery/cht_heated_wall_transient.png" alt="Left: the temperature of the heated wall and the channel flow above it at 300 s, 900 s and 3000 s after the heater under the wall was switched on; the wall warms from 300 K to about 324 K at the outlet end and a warm layer grows in the fluid above it. Right: the heat flows of every step over 3000 s; the heat stored in the wall starts at the heater's 160 W and decays, while the heat through the interface and the heat carried out by the flow rise towards 160 W" width="800" height="395">

**A heated wall switched on (check V7.37).**
`cht_heated_wall_transient.toml` is the heated wall of entry 156 with a
`[time]` table: everything starts at 300 K and the flow at rest, and at
t = 0 the 1000 W/m² under the wall switch on. The wall is made lighter
(ρ = 100 kg/m³, the conductivity unchanged), so that its heat capacity of
16 kJ/(m² K) against the 50 to 60 W/(m² K) to the flow gives a time
constant of about 4 min; the steady temperatures do not depend on ρ c_p.
600 BDF2 steps of 5 s (Courant numbers up to 150, three outer iterations
per step) take 16 s on 4 threads. At first the wall stores almost all of
the heater's 160 W; the stored heat decays with a time constant of 263 s,
and after 3000 s it is 2·10⁻³ W, the interface passes 159.998 W and the
flow carries 157.74 W out (the other 2.25 W leave by conduction through
the inlet, where the fluid is held at 300 K). The heat balance of
`heat.csv` closes in every step to 1.9·10⁻¹¹ of the heat flow, and the end
state is the steady solution of entry 156: every cell within 1.5·10⁻⁵ of
the temperature range (the heated face 318.529 K against 318.529 K, the
interface 317.109 K against 317.109 K).

<img src="../figures/gallery/cht_contact_transient.png" alt="Left: the temperature along a bar at 50 s, 150 s and 500 s after a solid at 400 K and a fluid at rest at 300 K were brought into contact at x = 0.5 m; the cell values lie on the exact erf profiles, the interface stays at 375.97 K and the heat reaches further into the better-conducting solid. Right: the L2 error of the temperature at 500 s over the cell size on three meshes, on a line of slope 2, with the observed orders 2.00 in space and 2.02 in time" width="800" height="274">

**Two bodies brought into contact (check V7.6).**
`cht_contact_transient.toml` is a bar 1 m long: a solid at 400 K
(k = 10 W/(m K)) and a fluid at rest at 300 K (k = 1), both with
ρ c_p = 10⁶ J/(m³ K), touch at t = 0. Until the heat reaches the ends,
both are semi-infinite bodies: the contact temperature is
T_i = (e₁T₁ + e₂T₂)/(e₁ + e₂) = 375.975 K with the effusivities
e = √(kρc_p) from the first moment on, and each side follows an erf
profile (Carslaw & Jaeger 1959, §2.15), which the case gives as
`[energy] exact` (the expression language has `erf` and `erfc` since this
PR). On 400 cells with Δt = 1 s the interface is within 3·10⁻³ K of T_i
after 10 steps and at T_i to 10⁻¹² K at 500 s, and the heat flow through
it is e₁(T₁ − T_i)/√(πt) to 6·10⁻⁴; what the solid loses
the fluid stores, in every step. The L2 error is 0.0784, 0.0193 and
0.0048 K on 100, 200 and 400 cells, second order (2.02, 2.00), and four
time steps from 20 s to 2.5 s give the time order of BDF2 (2.05, 2.02).
Copper against air (the contact stays at 399.985 K, the copper's
temperature) and two equal bodies (350 K to round-off) are the variants
of `tests/cht.rs`.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/cht_heated_wall_transient.toml --out output/cht_wall_t
target/release/foehn flow examples/cases/flow/cht_contact_transient.toml --out output/cht_contact
target/release/foehn flow examples/cases/flow/cht_contact_transient.toml --out output/cht_contact_space \
    --set 'verification.levels=[0, 1, 2]' --set 'mesh.generate.cells=[100, 1, 1]'
target/release/foehn flow examples/cases/flow/cht_contact_transient.toml --out output/cht_contact_time \
    --set 'verification.time_steps=[20.0, 10.0, 5.0, 2.5]'
python3 -m tools.plot.cht_transient docs/figures/gallery output/cht_wall_t output/cht_contact \
    output/cht_contact_space output/cht_contact_time
```

<a id="cht-contact"></a>
## 160. A chip on a circuit board with a thermal pad, and an orthotropic patch test

<img src="../figures/gallery/cht_circuit_board.png" alt="Top: the temperature of a circuit board 1.6 mm thick with a 1 W chip on it in an air channel, with copper planes in the board; the board is warm along its whole length and the chip reaches 363.7 K. Middle: the same with a plain laminate; the heat stays in and around the chip, which reaches 423.7 K, and the board upstream stays at the air temperature. Bottom: the temperature along the top of the board for both boards and for the copper board without the thermal pad, which lies on the curve with the pad; the plain laminate peaks at 423 K under the chip, the copper board at 362 K with a broad hump" width="800" height="480">

**A chip on a circuit board (stage 7d2).** `cht_circuit_board.toml` is a
2D slice 1 cm deep: a board 1.6 mm thick and 12 cm long carries a silicon
chip 20 mm long and 1.6 mm high that dissipates 1 W
(`[[energy.sources]]` with `power`), cooled by air at 300 K and 1 m/s in
a channel 12 mm high (laminar) and, below the board, by the still air of
the enclosure (h = 5 W/(m² K)). The board is a glass-fibre laminate with
copper planes, an **orthotropic** conductivity of 25 W/(m K) along the
board and 0.35 W/(m K) through it; the chip sits on a **thermal pad** of
R″ = 2·10⁻⁴ m²K/W (`[interfaces.pad]`). 250 iterations take 12 s on 4
threads, and the heat balance closes to 7·10⁻¹³ of the chip's power.
With the copper planes 74 % of the heat goes down into the board, which
spreads it over its whole length: 48 % reaches the air through the top of
the board, 26 % leaves through the bottom, and the chip stays at
363.7 K. With a plain laminate (0.35 W/(m K) in every direction, the
same case with `--set`) only 29 % enters the board, the chip has to pass
71 % to the air over its own small surface, and it runs at 423.7 K, 60 K
hotter. The pad costs 0.6 K: without it the chip is at 363.1 K, and the
two faces of the pad differ by the heat flux through it times R″
(363.6 K on the chip side, 362.8 K on the board side, in the report as
`interface-board-chip`).

<img src="../figures/gallery/cht_orthotropic_patch.png" alt="Left: the temperature on a unit square whose mesh nodes are moved at random by up to 25 percent of a cell, with white isotherms; in the left part, an orthotropic laminate with axes turned by 30 degrees, the isotherms tilt, in the fluid layer in the middle they are steep, and at x = 0.6 they jump where a contact resistance separates the fluid from a block. Right: the error against the exact piecewise-linear temperature, at most 2.7e-11 K" width="800" height="343">

**The orthotropic patch test (V7.4 variant of the stage 7
specification).** `cht_orthotropic_patch.toml` puts three layers side by
side on a unit square whose nodes are moved by up to 25 % of a cell (the
two interface planes stay planes): a laminate with k₁ = 20 and
k₂ = 2 W/(m K) along axes turned by 30°, a fluid layer at rest
(k = 2), and a block (k = 50) behind a contact resistance of
0.01 m²K/W. The exact temperature is linear in every region, with the same
tangential gradient everywhere, the same heat flux of 200 W/m² through
every layer (in the laminate part of it comes from the cross term
K_xy ∂T/∂y) and a jump of 2 K across the contact. A scheme with the
two-sided gradient of an ordinary face, the harmonic mean or k of the
face normal alone misses this on a skewed mesh; with the **one-sided
gradients** of the interface cells, the series conductance with R″_c and
the deferred **cross terms** of K the solution is exact: the largest error
is 2.7·10⁻¹¹ K after 49 iterations, and the heat flux is 200 W/m² to
10⁻⁸ at both outer walls and through both interfaces. tests/cht.rs also
gives the laminate its axes in the region in place of the material
(`[regions.laminate] axes`), with the same result.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/cht_circuit_board.toml --out output/cht_board
target/release/foehn flow examples/cases/flow/cht_circuit_board.toml --out output/cht_board_plain \
    --set 'materials.board-laminate.conductivity=0.35'
target/release/foehn flow examples/cases/flow/cht_circuit_board.toml --out output/cht_board_nopad \
    --set 'interfaces.pad.contact_resistance=0.0'
target/release/foehn flow examples/cases/flow/cht_orthotropic_patch.toml --out output/cht_patch
pip install matplotlib h5py numpy
python3 -m tools.plot.cht_contact docs/figures/gallery output/cht_board output/cht_board_plain \
    output/cht_board_nopad output/cht_patch
```

<a id="printed-heat-sink"></a>
## 511. Two printed heat sinks against their measurement: a pin array and topology-optimised fins in an air duct

<img src="../figures/gallery/printed_heat_sink_fields.png" alt="Four plan views half way up the fins, three strips of each sink side by side, air from the left, both at a pressure drop of 12 Pa. Left: the air speed, the metal in grey. The pin array is rows of six rectangular pins with lanes between the rows, where the air reaches 5 m/s, and nearly still air between the pins of a row and behind the last one. The topology-optimised sink has five slender, pointed fins per strip in three staggered groups, the air passes at up to 6.5 m/s and the wakes are thin. Right: the temperature of air and metal. The pins are at about 350 K with warm air held between them; the optimised fins are at about 330 K" width="800" height="289">

**The parts and the measurement.** Park et al. (2025) printed two heat
sinks of AlSi10Mg (130 W/(m K)) for the cold side of a thermoelectric
generator, each 20 × 20 mm with a base of 2 mm and fins 7 mm tall, and
measured both in a duct 7 mm high and 20 mm wide, so that all the air
passes between the fins: an array of rectangular pins (eight rows of six
pins of 2.3 × 1 mm) and a sink whose plan came out of a two-dimensional
topology optimisation, five slender fins in each strip of 2.5 mm. A blower
draws air of 20 °C through the duct. Measured are the pressure drop over
the sink, 6 to 30 Pa, and the thermal resistance
R_th = (T_sink − T_air)/Q with the heat Q of 7 to 10 W that passes the
sink. At 12 Pa, the limit of the optimisation, the optimised sink has a
thermal resistance 33.5 % below that of the pins. This is stage V1 of the
topology plan (step 30, D532): before the searches are built, the
conjugate heat transfer they rely on is set against a measured, optimised
part. The model results of the source are not used (D201).

**What is rebuilt, and from what.** The pin array has all its dimensions
in the source. No paper gives an optimised geometry in numbers, so the
five fins are traced from the layout figure of the source (the 0.5 level
of the design field, 18 pixels per mm), good to about 0.06 mm on each wall
of fins 0.40 to 0.55 mm thick, and kept as polygons in
`examples/meshes/printed_heat_sink_layout.json`. The measured values exist
as charts only; they are read from them at 400 dpi (one pixel is
0.011 K/W) and kept in
`examples/studies/printed_heat_sink/data/park2025_measured.csv`, with a
README on how the source measured. The source states no uncertainty. The
preprint is under CC BY 4.0.

**The model.** `examples/meshes/printed_heat_sink.py` meshes one strip of
each sink between two symmetry planes, with 10 mm of duct before and
behind: half a row of pins (1.25 mm wide, cut through the middle of the
pins) and one strip of the optimised sink (2.5 mm). Gmsh meshes the plan,
and the script sweeps it over the base and the fin height into hexahedra
and a few prisms: 120 280 and 233 632 cells on the medium meshes of this
entry. Air with constant properties at 20 °C flows laminar and steady and
enters with a parabola between floor and lid (the duct before the sink is
500 mm long); the underside of the base takes 20 kW/m², 8 W for the sink,
and all other outer walls are adiabatic. Metal and air share one
temperature equation. `cht_printed_heat_sink_pins.toml` and
`cht_printed_heat_sink_optimised.toml` hold one speed each; four to six
speeds per sink span the measured pressure drops, and `compare.py` reads
the computed curves at the measured pressure drops. The pressure drop is
what both sides share: the air speed of the source is a pitot reading in
the middle of the duct times 0.85, not a flow rate.

The picture shows both sinks at a pressure drop of 12 Pa, half way up
the fins. The pins stand in rows: the air runs through the lanes between
the rows at up to 5 m/s and stands nearly still between the pins of a
row, so the short faces of the pins see air that is already warm. The
optimised fins are slender and pointed and stand in three staggered
groups; each group meets air that has passed between the fins of the
group before, and the wakes are thin. With the same pressure drop the
optimised sink passes 3.0 m/s in the duct against 1.8 m/s, and its base
is 37 K above the inlet air against 57 K (8 W). The metal is nearly isothermal
in both: 2 K from the base to the fin tips.

<img src="../figures/gallery/printed_heat_sink_measured.png" alt="Three charts over the pressure drop from 6 to 30 Pa. Left: the thermal resistance of the pin array falls from 8.7 to 5.3 K/W and that of the optimised sink from 6.1 to 3.3 K/W in the measurement (circles); the computed curves lie 3 to 4 % and 1 to 3 % above. Middle: the gain of the optimised sink, measured 30 to 37 %, computed 32 to 37 %. Right: the mean air speed; the computed speed of the pin array follows the published one within 5 %, that of the optimised sink lies 15 to 25 % above the published one, inside the band that the pitot reading allows" width="800" height="237">

**Against the measurement.** Thermal resistance in K/W at the measured
pressure drops, medium meshes:

| Pressure drop (Pa) | Pins, measured | Pins, computed | Difference | Optimised, measured | Optimised, computed | Difference | Gain, measured | Gain, computed |
|---|---|---|---|---|---|---|---|---|
| 6 | 8.697 | 8.973 | +3.2 % | 6.061 | 6.127 | +1.1 % | 30.3 % | 31.7 % |
| 9 | 7.570 | 7.840 | +3.6 % | 5.138 | 5.201 | +1.2 % | 32.1 % | 33.7 % |
| 12 | 6.880 | 7.131 | +3.7 % | 4.581 | 4.662 | +1.8 % | 33.4 % | 34.6 % |
| 15 | 6.277 | 6.674 | +6.3 % | 4.255 | 4.302 | +1.1 % | 32.2 % | 35.5 % |
| 18 | 6.082 | 6.323 | +4.0 % | 3.981 | 4.045 | +1.6 % | 34.5 % | 36.0 % |
| 21 | 5.827 | 6.040 | +3.7 % | 3.719 | 3.841 | +3.3 % | 36.2 % | 36.4 % |
| 24 | 5.616 | 5.803 | +3.3 % | 3.583 | 3.672 | +2.5 % | 36.2 % | 36.7 % |
| 27 | 5.434 | 5.602 | +3.1 % | 3.455 | 3.530 | +2.2 % | 36.4 % | 37.0 % |
| 30 | 5.268 | 5.428 | +3.0 % | 3.334 | 3.407 | +2.2 % | 36.7 % | 37.2 % |
| 528 | [Quick start: hot water from a branch mixes into cold water in a pipe](#quickstart-t-junction) | docs | `[energy]` with `k-omega-sst` and wall functions on a KoflCraft mesh, `[initial] potential_flow`, `solver.amg_rebuild`, `[[output.lines]]`, `[[monitor]]` |

The computed thermal resistance of the pin array is 3.0 to 4.0 % above
the measured one (6.3 % at 15 Pa, where the measured point lies below its
neighbours), that of the optimised sink 1.1 to 3.3 % above. The gain of
the optimised sink, 1 − R_optimised/R_pins, is 31.7 to 37.2 % against
30.3 to 36.7 % measured, and it rises with the pressure drop in both. At
12 Pa it is 34.6 % against 33.4 % read from the chart (the text of the
source says 33.5 %).

**The air speed.**
At the measured pressure drops the computed mean speed of the pin array is
within 5 % of the published one (0.98 to 1.05 of it). That of the
optimised sink is 15 to 25 % above the published one from 9 Pa on. Two
things can explain it. The published speed is the largest speed in the
duct times 0.85, the factor of a turbulent profile; for the profiles a
duct of this length can have, the true mean lies between 0.63 and 1.18 of
the published value (the bands in the chart). And the passages of the
optimised sink are known only as well as the figure they are traced
from: fins 0.06 mm thicker on every wall take 21 % off the speed at 12 Pa
(next paragraph). The thermal resistance over the pressure drop needs
neither.

**What moves the result.**
The table above is from the medium meshes with the simplest
model that fits the rig. Each row below changes one thing and gives the
change of the computed thermal resistance at 12 Pa:

| Change | Pin array | Optimised sink |
|---|---|---|
| Fine mesh (370 164 and 729 450 cells) in place of the medium one | +1.4 % | +2.2 % |
| Extrapolated to zero cell size from the three meshes | +2.1 to 2.6 % | +4.2 to 4.8 % |
| Viscosity, conductivity and density of the air follow the temperature (8 W) | +3.1 % | +4.8 % |
| A flat inlet profile in place of the parabola | +2.9 % | +7.9 % |
| Every traced fin wall 0.06 mm further out; further in | | +4.3 %; −0.7 to +0.3 % |
| The whole strip with its swinging wake in place of the half row | −0.5 to −0.8 % | |

The first two rows compare runs at one speed on the coarse, medium and
fine meshes (18 549, 120 280 and 370 164 cells for the pins; 39 048,
233 632 and 729 450 for the optimised sink), moved to 12 Pa along the
slope of the medium curve; the range of the extrapolation is that between
the observed order and order 2. The coarse meshes are about 10 % below
the medium ones, so they serve the check command and no statement about
the measurement. The other rows are differences between two sweeps on the
coarse meshes (the third row at 13 Pa for the pins). Warm air is more
viscous and lighter: with 8 W the air leaves 16 to 26 K warmer, the metal
is 37 to 57 K above the inlet, and the pressure drop at a given speed
rises by 14 to 20 %. A flat inlet profile has to develop on the 10 mm
before the sink, which adds to the pressure drop (1 Pa at 1.8 m/s, 2 Pa
at 2.5 m/s) while the thermal resistance at a given speed stays the same
within 1 %. The duct of the rig is long enough for the parabola between
floor and lid up to about 3.5 m/s, and its Reynolds number passes 2 300
at 3.3 m/s, which the optimised sink reaches at 14 Pa: above that the
profile in the rig is flatter than the parabola. Thicker fins close the
passages: at a given pressure drop the speed falls by 21 %.

Every change that has a number here raises the computed thermal
resistance at a given pressure drop. With the mesh extrapolation and the
properties that follow the temperature, the computed values would lie 9 %
(pins) and 11 % (optimised) above the measured ones at 12 Pa, and
the gain would be 32.2 % against 33.4 %. Not in the model are the
roughness of the printed surfaces, wakes that swing in the real duct,
heat that leaves beside the fins (radiation, the duct walls), and the
layer of thermal grease between the sink and the thermocouple that reads
T_sink. The source states no uncertainty. So this entry shows that a
laminar, steady conjugate run gives the thermal resistance of both sinks
4 to 5 % above the measured one on the fine meshes and about 10 % above
it with the corrections that have a number, and that it meets the
measured gain of the optimisation within 2 to 3 percentage points over
the whole range (at 12 Pa on the fine meshes: 34.1 % against 33.4 %). A
closer agreement than that the comparison cannot tell.

**Runs that do not settle.**
On the whole strip of the pin array (`printed_heat_sink.py pins-full`,
2.5 mm between the planes half way between the rows) the wake behind the
last pin swings from side to side on the medium mesh at every speed. A
steady run then never converges: the residuals stay near 10⁻³, the
pressure drop swings by 1.4 % and the run ends with exit status 2. The
thermal resistance of two states of the swing differs by 0.04 %, and it
is within 0.1 % of that of the half row at the same speed (7.191 and
7.194 against 7.185 K/W at 1.8 m/s). The half row cannot swing and
converges, so the case file uses it. At the highest speeds of both sweeps
(3.6 and 6.0 m/s) the residuals also stay above the tolerance, with the
pressure drop steady to 0.02 and 1.2 %; the check command counts such a
run when its pressure drop has settled. A time-accurate run with averaged
heat transfer has not been done. Both cases start from potential flow
(`[initial] potential_flow = true`): started from rest, the coarse pin
mesh diverges within six iterations at 2.6 m/s and above.

```
pip install gmsh
python3 examples/meshes/printed_heat_sink.py pins
python3 examples/meshes/printed_heat_sink.py optimised
cargo build --release -p foehncraft-cli
for v in 1.1 1.8 2.6 3.6; do
  target/release/foehn flow examples/cases/flow/cht_printed_heat_sink_pins.toml \
      --out output/pins_$v --set boundary.inlet.max_velocity=$(python3 -c "print(1.5*$v)")
done
for v in 1.7 1.8 2.5 3.0 3.6 6.0; do
  target/release/foehn flow examples/cases/flow/cht_printed_heat_sink_optimised.toml \
      --out output/optimised_$v --set boundary.inlet.max_velocity=$(python3 -c "print(1.5*$v)")
done
python3 examples/studies/printed_heat_sink/compare.py \
    --pins output/pins_1.1,output/pins_1.8,output/pins_2.6,output/pins_3.6 \
    --optimised output/optimised_1.7,output/optimised_1.8,output/optimised_2.5,output/optimised_3.0,output/optimised_3.6,output/optimised_6.0 \
    --chart docs/figures/gallery/printed_heat_sink_measured.png
python3 -m tools.plot.printed_heat_sink docs/figures/gallery/printed_heat_sink_fields.png \
    output/pins_1.8 output/optimised_3.0
python3 tools/check/printed_heat_sink.py            # all of it on the coarse meshes, judged against the measurement
```

The ten runs on the medium meshes take about two hours on four cores;
`--threads 2` and two runs side by side use them best. The runs of this
entry at the higher speeds were continued from the next lower speed
(`--restart output/<run>/restart.h5` with a larger
`solver.max_iterations`).

Source of the parts and the measurement: J. Park, H. Yu, K. M. Bang,
W. Kim, H. Jin, *Additive-manufactured topology-optimized heat sinks for
enhancing thermoelectric generator conversion efficiency*, engrXiv
preprint 4142 (2025), <https://doi.org/10.31224/4142>, CC BY 4.0;
published in Energy (2025), <https://doi.org/10.1016/j.energy.2025.135127>.
The fin outlines and the measured values in this repository are taken from
its figures.

<a id="cht-acceleration"></a>
## 180. A heated wall brought to its steady and periodic state with thermal acceleration

<img src="../figures/gallery/cht_heated_wall_accelerated.png" alt="Top: the temperature of the heated wall and the channel flow above it at 600 s of the accelerated run; the wall is warm from about 307 K at the inlet end to 323 K at the outlet end and a warm layer grows in the fluid above it. Bottom: the temperature of the heated face over time; the accelerated wall, whose heat capacity was scaled by 0.175 after the first 50 s, reaches 322.6 K at about 300 s and gets its true heat capacity back at 450 s, while the true wall needs about 2500 s to the same temperature" width="990" height="774">

**A heated wall in a steady flow (check V7.41).**
`cht_heated_wall_accelerated.toml` is the heated wall of entry 159 with
`[energy.acceleration] inertia_scale = "auto"`. The steady temperatures of
a solid do not depend on its ρ c_p, so scaling ρ c_p down changes only how
fast the wall gets there, like a good initial field. After the first
window (10 steps of 5 s) the run measures the wall's conductance to the
flow, G = 8.96 W/K (the heat flow out of the wall for 1 K more, two steady
energy solves with the wall held and the flow as it is), and its time
constant C/G = 286 s with C = ρ c_p V = 2560 J/K; ρ c_p is scaled by
f = 0.175, so that the time constant becomes one window. The wall has
settled at 450 s (the change still to come, extrapolated from the last two
windows, below 0.1 % of the rise) and has its true ρ c_p from then on. At
600 s the heated face is at 322.610 K against 322.612 K of the true wall
after 3000 s: the same state with a fifth of the simulated time (120 steps
in 4.2 s against 600 steps in 16.5 s on 4 threads). The balance of the
solved equation closes in every step to 1.9·10⁻¹¹ of the heat flow, and
`heat.csv` has the column `inertia_scaling`: the heat the true wall would
have stored in addition, exactly (1 − f)/f of the wall's solved storage
while accelerated (31.2 kJ over the run).

<img src="../figures/gallery/cht_heated_wall_periodic.png" alt="Top: the temperature of the wall and the channel flow at 1500 s with the inlet temperature swinging between 250 and 350 K over 50 s; bands of warmer and cooler fluid travel down the channel above the warm wall. Bottom: the cycle mean of the heated face minus the true periodic state over time; the accelerated wall is within a few hundredths of a kelvin at 700 s; restored with a ramp over three periods it stays there (+0.0025 K at 1500 s), restored as a jump it drops by 1.5 K and recovers only with the true time constant (-0.24 K at 1500 s); the true wall reaches the state after about 2500 s" width="990" height="774">

**The same wall in a periodic flow.**
`cht_heated_wall_periodic_accelerated.toml` swings the inlet temperature
between 250 and 350 K over 50 s and gives the period: a window is one
period, the target is two periods (f = 0.35) and the wall settles at
700 s. A jump back to the true ρ c_p would catch the accelerated wall in
the middle of its swing, whose depth and amplitude are 1/√f larger than
the true ones (the skin depth of the period √(2k/(f ρ c_p ω)) = 0.28 m is
larger than the 0.2 m wall: ACC003). That part stays in the deep
temperature and decays only with the true time constant: 1.5 K too cold
right after the jump, still 0.24 K at 1500 s. Raising f geometrically back
to 1 over three periods (`restore_ramp`, the default with a period) lets
the swing die out on the way: the cycle mean at 1500 s is within 0.0025 K
of the true wall's periodic state, which the unaccelerated run reaches
after about 2500 s (4000 s run). The same effect in a lumped model: a jump
leaves about (gas swing)/(ω τ_f) in the solid, 8 % of the swing at
τ_f = 2 periods; a ramp over three periods 0.3 %.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/cht_heated_wall_accelerated.toml --out output/acc
target/release/foehn flow examples/cases/flow/cht_heated_wall_transient.toml --out output/ref
target/release/foehn flow examples/cases/flow/cht_heated_wall_periodic_accelerated.toml --out output/per
target/release/foehn flow examples/cases/flow/cht_heated_wall_periodic_accelerated.toml --out output/per_jump \
    --set energy.acceleration.restore_ramp=0
target/release/foehn flow examples/cases/flow/cht_heated_wall_periodic_accelerated.toml --out output/per_ref \
    --set energy.acceleration.inertia_scale=1.0 --set time.end_time=4000.0
pip install matplotlib h5py numpy
python3 -m tools.plot.cht_acceleration docs/figures/gallery output/acc output/ref output/per \
    output/per_jump output/per_ref
```

<a id="cht-cycle"></a>
## 190. A pulsating channel over a heated wall, coupled by the cycle-averaged loop

<img src="../figures/gallery/cht_pulsating_channel_cycle.png" alt="Top: the temperature at the end of the cycle-averaged loop at 500 s, the wall below y = 0.2 m warm from about 312 K at the inlet end to 335 K at the outlet end, the pulsating channel flow above it cooler near the inlet; the vertical scale is stretched 2.5 times. Bottom: the cycle mean of the heated face minus the periodic state over time: the loop with the mean-flow solid phase jumps to within 1 K after its first update at 150 s and to the periodic state at 350 s, the fully coupled run approaches it exponentially and is within 0.1 K at 1350 s, the loop with the first-cell Robin solid phase climbs in steps and gets there only at 1450 s" width="990" height="720">

**The case (checks V7.39 and V7.40).** `cht_pulsating_channel_cycle.toml`
is a laminar channel 4 m long and 0.2 m high (Re = 20) over a wall 0.2 m
thick (k = 140.85 W/(m K), ρ c_p = 8·10⁴ J/(m³ K)) heated from below with
1000 W/m² (160 W over the 4 m × 0.04 m face of the slice). The inlet
velocity swings by ±50 % and the inlet temperature by ±50 K around 300 K
with a period of 50 s (20 steps of 2.5 s). `[energy.cycle]` holds the wall
at its current temperature and runs the flow for a warm-up cycle and an
averaged one; per interface face it accumulates the conductance, the heat
flow and the mass flux over the averaged cycle. The solid phase then
solves the whole energy equation steady with the fluid convected by the
cycle-mean mass flux and adds to each solid cell at the interface the
difference between the cycle-mean heat flow of the transient phase and
that of the mean flow (`solid_model = "mean-flow"`, the default): the
wall answers a change of its own temperature with the response of the mean
flow, and at the converged wall temperature its heat flows are those of the
periodic flow. The new wall temperatures go back to the fluid phase, which
continues from its own last state. After the first update a quasi-Newton
update (IQN-ILS) takes the place of the relaxation.

The loop converges after 4 updates and 10 cycles: 500 s simulated in 5.5 s
on 4 threads. The interface heat flow is 160.0002 W, the heat put in; the
probes in the wall are within 0.14 K (0.4 % of the 33.7 K rise of the
heated face) of the cycle means of the fully coupled run at 4000 s
(`--set energy.cycle.enabled=false`), which reaches its periodic state to
0.1 K at 1350 s (about 12 s of its 36 s). The rest is the correlation of
the heat-transfer coefficient with the swing of the wall temperature,
which the held wall does not have. The heat balance closes to 10⁻¹³ of the
heat flow in every fluid step (the heat into the held wall is booked as
`held`) and in every solid phase (the defect booked as `robin`).

<img src="../figures/gallery/cht_cycle_convergence.png" alt="Left: the largest change of the wall temperature per update on a log scale: the mean-flow solid phase falls from 35 K to 0.8, 0.026 and 0.0002 K in four updates, below the 0.01 K tolerance; the first-cell Robin solid phase grows from 1.6 K to 6.7 K over six updates and falls to 0.14 K at update 12. Right: the relative error of the cycle-mean interface heat flow against the fully coupled run: 1.5, 0.04, 1e-4 and 1.4e-6 for the mean-flow phase, from 1.5 slowly down to 8e-4 at update 12 for the Robin phase" width="990" height="378">

**Why not the Robin pair of the first fluid cell.** The classic loop maps
the cycle-mean heat transfer onto the structure as a Robin condition
(h̄, T̄_ref) with h̄ the conductance of the first fluid cell. That
conductance (205 W/K for this wall) is how the heat flux answers a change
of the wall temperature with the fluid held; the flow does not hold: the
near-wall fluid follows the wall and the bulk warms downstream, so the
cycle-mean heat flow answers like the flow (ṁ c_p ≈ 8 W/K, h A ≈ 30 W/K).
A structure that sees 25 times the true conductance moves too little per
update. `solid_model = "robin"` keeps this classic solid phase for
comparison: with the same quasi-Newton update its wall change grows to
6.7 K before it falls, it is still 0.14 K after 12 updates, and its cycle
mean reaches the periodic state no sooner than the fully coupled run
(CYC004 when `max_updates` stops it first).

**Where it pays.** Here the wall settles in about 25 periods, so the loop
saves a factor of 2 to 3. The gain grows with the ratio of the solid's
time constant to the period: an exhaust manifold needs thousands of
cycles of 40 ms fully coupled and the same few updates in the loop. The
loop leaves out the swing of the wall temperature over a cycle (LIM009);
gallery 202 adds the skin swing from the solid's effusivity and a few
fully coupled cycles at the end.

**The classic loop with a better h.** The offline coupling of industry
practice maps a heat-transfer coefficient and a reference temperature
onto the structure, solves it and maps the wall temperature back, two to
four times. How fast that converges depends on which h goes over. The
conductance of the first fluid cell (above) is the stiffest choice; an h
against the bulk temperature is about h A, much closer to the flow's
answer, and converges in a few passes when ṁ c_p is large against h A
(a turbulent flow with a large mass flow). This channel is the adverse
case on purpose: laminar, ṁ c_p ≈ 8 W/K, and all of the heat put in must
leave through the fluid. The mean-flow solid phase needs no choice of h.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/cht_pulsating_channel_cycle.toml --out output/cyc
target/release/foehn flow examples/cases/flow/cht_pulsating_channel_cycle.toml --out output/cyc_robin \
    --set energy.cycle.solid_model=robin --set energy.cycle.max_updates=12
target/release/foehn flow examples/cases/flow/cht_pulsating_channel_cycle.toml --out output/cyc_ref \
    --set energy.cycle.enabled=false --set time.end_time=4000.0
pip install matplotlib h5py numpy
python3 -m tools.plot.cht_cycle docs/figures/gallery output/cyc output/cyc_robin output/cyc_ref
```

<a id="cht-cycle-skin"></a>
## 202. A thin-skin wall under a pulsating channel: the skin swing, fully coupled cycles at the end and the CHT restart

<img src="../figures/gallery/cht_pulsating_channel_skin.png" alt="Top: the temperature at the end of the run at 1250 s, after the cycle-averaged loop and three fully coupled cycles: the wall below y = 0.2 m warms from about 305 K at the inlet end to 345 K at the heated face downstream, the channel above it cooler near the inlet; the vertical scale is stretched 2.5 times. Bottom left: the cycle mean of a probe 2.5 mm below the wall surface at x = 2 m minus the periodic state over time: the loop with the skin swing is within 0.1 K after 400 s and ends at 1250 s at minus 0.006 K, the fully coupled run approaches it exponentially and is within 0.1 K only at 4400 s. Bottom right: the temperature over the last cycle 2.5 mm below the surface at x = 0.5, 2.0 and 3.5 m: the fully coupled run as lines, the loop's last cycles as circles on top of them; the swing is about 5.7 K upstream, 1.5 K in the middle and 0.5 K downstream" width="990" height="738">

**The case.** `cht_pulsating_channel_skin.toml` is the pulsating channel
of gallery 190 (inlet velocity 1 ± 0.5 m/s and temperature 300 ± 50 K
over 50 s, 1000 W/m² into the wall from below) over a wall with a thin
skin: k = 14.08 W/(m K) (the fluid's), ρ c_p = 2.5·10⁵ J/(m³ K). The swing
of the period then reaches δ = √(2k/(ρ c_p ω)) = 0.030 m into the wall
0.2 m thick, resolved by 6 cells of 5 mm; the wall as a whole settles with
a time constant of about 700 s. In the loop of gallery 190 the held wall
has no swing at all.

**The skin swing (`skin = "effusivity"`).** Over the averaged cycle the
loop also takes the harmonics q̂ₙ of the heat flux into the solid per face
(up to `skin_harmonics`, 10, and half the steps of a cycle). A
semi-infinite solid answers a periodic flux with the surface swing
θₙ = Zₙ q̂ₙ, Zₙ = (1 − i)/(√2 e √ωₙ), e = √(k ρ c_p) its effusivity
(Carslaw and Jaeger, *Conduction of Heat in Solids*, §2.6). In the next
fluid phase the held solid cell at the interface swings by
(Zₙ − r_s) q̂ₙ around its mean, r_s the resistance of its half cell from
the cycle, so that the flow sees the swing of the surface. The swing
changes the flux it is made of, so its amplitudes join the wall
temperatures in the unknowns of the quasi-Newton update. The loop
converges after 10 updates (1100 s, 22 cycles): the mean wall within
0.0005 K and the harmonics of the swing within 0.0075 K per update.
Where δ is more than a third of a wall's thickness V/A the
semi-infinite answer does not hold, and CYC003 says so (the thick wall of
gallery 190 has δ = 0.17 m).

**Fully coupled cycles at the end (`resolved_cycles = 3`).** The loop
then releases the solids and runs three cycles fully coupled. It starts
them from the periodic state of the skin: every solid cell within six
skin depths of an interface takes the swing of its held cell damped and
delayed by its depth d beyond it, e^{−(1+i) d/δₙ}, on its temperature and
on its old time levels. Released from the mean alone the solids would
lack the energy of the swing in the skin, and that error leaves only with
the 700 s time constant of the whole wall (0.3 K after three cycles, as a
first version showed). The three cycles give the exact swing and the heat
flow (159.99 W, the 160 W put in).

| | Loop (end of the loop, 1100 s) | After three fully coupled cycles (1250 s) | Fully coupled, periodic (10 000 s) |
|---|---|---|---|
| Heated face, cycle mean | 346.333 K | 346.335 K | 346.329 K |
| 2.5 mm below the surface at x = 0.5 m | 313.177 ± 5.780 K | 313.162 ± 5.664 K | 313.178 ± 5.665 K |
| same, x = 2.0 m | 326.191 ± 1.571 K | 326.182 ± 1.515 K | 326.188 ± 1.514 K |
| same, x = 3.5 m | 335.316 ± 0.574 K | 335.314 ± 0.547 K | 335.311 ± 0.547 K |
| 97.5 mm below the surface at x = 2.0 m | 332.914 K | 332.908 ± 0.047 K | 332.909 ± 0.047 K |

The loop ends within 0.016 K of the periodic state and within 0.1 % on
the swing. The fully coupled run comes within 0.1 K of it at 4400 s in
the skin and at 5550 s at the heated face: 1250 s against 5550 s
simulated, 96 s against about 6.5 minutes on 4 threads. The heat the
held cells store while they swing is booked with the `held` heat, and the
balance closes to 2·10⁻⁵ of the largest flow in every step, set by the
energy solver's 300 iterations on this mesh (the fully coupled run:
4·10⁻⁴; 10⁻¹¹ on the 40 × 40 mesh of the test).

<img src="../figures/gallery/cht_skin_swing.png" alt="Left: half the range of the wall surface temperature over a cycle along the channel: 25 K at the inlet end, 6 K at x = 0.5 m, 1.7 K at 2 m and 0.6 K at the outlet end; the loop's estimate from the effusivity lies on the curve of the fully coupled cycles at the end, about 3 percent above it. Right: the largest change per update on a log scale: the mean wall temperature falls from 36 K to 0.0005 K over 10 updates, the harmonics of the swing from 38 K to 0.0075 K, both below the 0.01 K tolerance at the last update" width="990" height="378">

**The CHT restart.** A conjugate run now writes the temperature of the
solids and its old time level into `restart.h5`, by cell identity of the
full mesh, and with `[energy.cycle]` the state of the loop: the averages
of the running fluid phase, the history of the quasi-Newton update, the
held means, the swing and the fully coupled cycles. A run continued from
it is bit-identical to one run through, checked for a plain transient
conjugate run, for the loop stopped in a fluid phase, and for the skin
loop stopped in a fluid phase and in the fully coupled cycles
(`tests/cht_cycle.rs`). A steady conjugate run continues from its solids
as well. A restart with `[energy.acceleration]` is still refused.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/cht_pulsating_channel_skin.toml --out output/skin
target/release/foehn flow examples/cases/flow/cht_pulsating_channel_skin.toml --out output/skin_ref \
    --set energy.cycle.enabled=false --set time.end_time=10000.0 --set output.fields_every=4000
pip install matplotlib h5py numpy
python3 -m tools.plot.cht_skin docs/figures/gallery output/skin output/skin_ref
```

<a id="cht-frozen-flow"></a>
## 208. A heated wall warmed up with the flow held, and a pulsating channel warmed up by the cycle loop

<img src="../figures/gallery/cht_heated_wall_frozen.png" alt="Top: the temperature at 3000 s in a channel 4 m long over a wall 0.2 m thick heated from below with 1000 W/m², after the frozen-flow march: the wall warms from about 307 K at the inlet end to 322 K at the outlet end, and a warm layer grows in the fluid above it towards the outlet, the core of the channel at 300 K. Bottom left: the heated face and the fluid 4 cm above the wall at x = 3 m over time: the march as circles on the lines of the fully coupled run, rising from 300 K to 321 and 316 K, with seven narrow shaded bands for the coupled steps of the refreshes in the first 900 s. Bottom right: the march minus the fully coupled run over time for four probes: a saw tooth that rises before each refresh and falls after it, largest 0.058 K at 885 s, and 0.03 K at the end; the channel middle within 0.011 K" width="990" height="756">

**The case.** `cht_heated_wall_frozen.toml` is the switched-on heated
wall of gallery 159 (a channel 1 m high and 4 m long at Re = 100 over a
wall 0.2 m thick, k_s/k_f = 10, 1000 W/m² into the wall from below) with a
made-up fluid whose viscosity falls with the temperature,
μ = 0.01 (T/300 K)⁻¹² Pa s: it halves over 17 K, so the flow over the
warming wall changes. The flow develops within a few flow-through times
(4 s); the wall warms with a time constant of about 300 s and is nearly
steady after 1500 s. Fully coupled, every step of the warm-up is a flow
step of 0.5 s (a Courant number of about 10): 6000 steps to 3000 s.

**The frozen-flow march (`[energy.frozen_flow]`, D118).** The run steps
fully coupled until the flow has settled: every 10 steps it compares the
velocity field with that of the last window, and holds the flow when the
relative rms change and the change still to come (extrapolated from the
last two windows) are below 10⁻³. From then on velocity, pressure and
mass flux are held, and only the temperature of fluid and wall, one
matrix, is marched with steps of 10 s (`time_step`). The viscosity
follows the temperature, so the run refreshes the flow, by coupled steps
until it has settled again, whenever a fluid temperature has moved by
more than 2 K since the hold (`refresh_change`). Here the flow is held at
55 s and refreshed 7 times, the last time at 885 s: 287 frozen steps
over 2865 s and 270 coupled steps over 135 s, 557 steps in 17 s against
6000 steps in 155 s fully coupled on 4 threads.

| Probe at x = 3 m | Rise to 3000 s | Largest difference to the fully coupled run | At 3000 s |
|---|---|---|---|
| Heated face | 21.27 K | 0.046 K | 0.029 K |
| Interface | 18.76 K | 0.051 K | 0.029 K |
| Fluid 4 cm above the wall | 16.07 K | 0.058 K | 0.029 K |
| Channel middle | 0.84 K | 0.011 K | 0.004 K |

The difference is the saw tooth of the held flow: it grows while the
fluid warms under the flow of the last hold and drops at each refresh;
what remains at the end comes from the flow of the last hold at 895 s:
the fluid has moved by another 0.74 K since then, below the 2 K that
would refresh it. With `refresh_change = 0.5` the run
refreshes 20 times (794 steps) and ends within 0.002 K. For a flow that
does not depend on the temperature the flow is held once and never
refreshed, and the march differs from the fully coupled run only by the
time error of the long steps (`tests/cht_frozen.rs`: within 0.01 K at
the end). The heat balance closes in every step, frozen or coupled, to
3·10⁻¹² of the largest heat flow. `result.json` lists the phases
(coupled or frozen, why, from when to when, steps), and the log says why
each hold and refresh happened (FRZ003).

<img src="../figures/gallery/cht_frozen_steps.png" alt="Left: the time step over time on a log scale: the fully coupled run at 0.5 s throughout, the march at 10 s with seven narrow drops to 0.5 s for the refreshes before 900 s. Right: the steps taken over time: the fully coupled run rises linearly to 6000 steps at 3000 s, the march to 557 steps, most of them in the first 900 s" width="990" height="360">

**A restart in the march.** `restart.h5` keeps the state of the march
(phase, windows, the temperatures of the last hold) and, new for every
conjugate run with a viscosity that follows the temperature, μ per face
of the fluid. A run continued from a frozen phase or from the coupled
steps of a refresh is bit-identical to one run through.

<img src="../figures/gallery/cht_pulsating_channel_warmup.png" alt="Top: the temperature at 1500 s in a pulsating channel 4 m long over a wall 0.2 m thick heated from below, the vertical scale stretched 2.5 times: the wall warms from about 315 K at the inlet end to 335 K downstream, and a pocket of cold inflow sits above the wall near the inlet. Bottom left: the heated face, the middle of the wall at mid-depth and a point below the surface at x = 0.5 m over time: the cycle means of the fully coupled run as lines rising from 300 K to 335, 329 and 316 K, the wall of the loop at the end of each of its 15 marches as dots on them. Bottom right: the loop minus the fully coupled cycle mean at five points of the wall: up to 0.21 K at the first march at 100 s, then between minus 0.15 and 0.03 K, and within 0.01 K at 1500 s" width="990" height="738">

**The warm-up of a periodic flow (`[energy.cycle] solid = "transient"`).**
`cht_pulsating_channel_warmup.toml` is the pulsating channel of gallery
190 (inlet velocity 1 ± 0.5 m/s and temperature 300 ± 50 K) with a period
of 5 s instead of 50 s and the skin swing of gallery 202. The flow never
settles, so it cannot be held; the cycle loop holds the wall instead.
With `solid = "transient"` it gives the warm-up history rather than only
the end state: after each fluid phase (here three periods with the wall
held) it marches fluid and wall together under the cycle-mean mass flux
and the measured defect of every interface face (the mean-flow model of
gallery 190) over `march_cycles = 20` periods in `march_steps = 5` steps
of 20 s. The march covers the fluid phase that has run, and the clock
jumps over the rest by whole periods (85 s after the first phase), so
the inlet history goes on at the same phase. The loop runs 15 updates
to 1500 s: 780 steps in 18 s against 6000 steps in 95 s fully coupled.
The wall at the end of every march lies on the cycle means of the fully
coupled run: within 0.21 K over a rise of 35 K (at the first march,
when the wall changes fastest) and within 0.01 K at 1500 s. The march
has no quasi-Newton step: it is the history, so `relaxation` stays 1, and
a run that ends at `end_time` before the tolerance is a history that has
ended, not a loop that failed (no CYC004).

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/cht_heated_wall_frozen.toml --out output/frz
target/release/foehn flow examples/cases/flow/cht_heated_wall_frozen.toml --out output/frz_ref \
    --set energy.frozen_flow.enabled=false
target/release/foehn flow examples/cases/flow/cht_pulsating_channel_warmup.toml --out output/wu
target/release/foehn flow examples/cases/flow/cht_pulsating_channel_warmup.toml --out output/wu_ref \
    --set energy.cycle.enabled=false
pip install matplotlib h5py numpy
python3 -m tools.plot.cht_frozen docs/figures/gallery output/frz output/frz_ref output/wu output/wu_ref
```

---

<a id="two-fluids"></a>
## 206. Water and oil in counterflow across a steel plate: two fluids in one conjugate case

<img src="../figures/gallery/cht_counterflow_two_fluids.png" alt="Top: the temperature in a parallel-plate counterflow exchanger 0.5 m long, the height stretched 25 times: water enters the lower 2 mm channel from the left at 340 K and leaves at the right at 309 K, a light oil enters the upper channel from the right at 300 K and leaves at the left at 331 K, the 0.5 mm steel plate between them in the middle. Middle: the velocity along x: the water flows to the right at up to 3.8 mm/s, the oil to the left at up to 9.2 mm/s, both with parabolic profiles, the plate at rest. Bottom: the bulk temperatures of the water and the oil along the exchanger as dots on the straight lines of the epsilon-NTU solution with effectiveness 0.7751: the two curves are parallel, since the capacity rates are equal" width="990" height="810">

**The case.** `cht_counterflow_two_fluids.toml` puts two fluids in one
conjugate case (D194, stage MF-A): water from the material database below
a 0.5 mm steel plate (k = 15 W/(m K)) and a light oil with made-up
constant properties (ρ = 850 kg/m³, c_p = 2000 J/(kg K), k = 0.13 W/(m K),
μ = 0.005 Pa s) above it, each in a channel 2 mm high and 0.5 m long. The
oil region names its own material:

```toml
[regions.oil]
kind = "fluid"
zones = ["oil"]
material = "light-oil"
```

and a fluid region may also give the `temperature` at which its material
is evaluated (hot air beside cold water). The water enters at the left at
340 K, the oil at the right at 300 K, both with the fully developed
profile; the oil speed makes the capacity rates equal (C_r = 1), so the
heat flux through the plate is uniform and each channel has the fully
developed Nusselt number of a flat duct heated on one side, Nu = 5.385 on
D_h = 2h (Shah and London 1978). With 1/U = 1/h_w + t/k + 1/h_o the
exchanger has NTU = 3.446 and ε = NTU/(1 + NTU) = 0.7751.

**What the solver does with two fluids.** Density, viscosity, c_p and k
are fields per cell and face, the turbulence models take ν and ρ per
cell, and the boundary conditions the density of their face. The water and
the oil touch only through the plate, so they are two **fluid parts** of
the flow: blocks of one matrix that never couple, each with its own
pressure outlet. The log lists them (REG005):

```
[REG005] 2 fluid part(s), 2 fluid(s)
[REG005]   part 1: 1600 cells, regions water, fluid water at 300 K, boundaries xmin, xmax, ymin, zmin, zmax, interface-plate
[REG005]   part 2: 1600 cells, regions oil, fluid light-oil at 300 K, boundaries ymax, zmin, zmax, oil_out, oil_in, interface-plate
```

A part without a pressure boundary is refused (REG003), and so are two
different fluids that share a face (REG004): without a wall between them
that is a two-phase interface, which needs a multiphase model.

**Result.** The water leaves at 308.98 K, ε = 0.7756, within 0.07 % of
ε–NTU; the oil warms by the same 31.06 K. The heat the water gives off,
the heat through the plate (0.653 W per mm of depth) and the heat the oil
takes up agree, and the ledger closes to 3·10⁻⁵ of the largest heat flow.
The run takes 2670 SIMPLEC iterations, 14 s on 3200 fluid cells.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/cht_counterflow_two_fluids.toml --out output/two_fluids
pip install matplotlib h5py numpy
python3 -m tools.plot.cht_two_fluids docs/figures/gallery output/two_fluids
```

<a id="region-models"></a>
## 534. Laminar air in a narrow gap beside turbulent water: a turbulence model per fluid region

<img src="../figures/gallery/cht_laminar_gas_turbulent_water.png" alt="Four panels over a plate 0.5 m long, the height stretched 14 times: air flows to the right through the lower gap of 2 mm, water to the left above a steel plate of 1 mm. Top: the temperature, the air cools from 350 K at the left to about 314 K at the right, the plate and the water stay near 300 K. Second: the ratio of eddy to molecular viscosity with the gap laminar: zero in the gap and the plate, up to 39 in the water, growing along its path. Third: the same ratio with k-omega SST in both fluids: the water unchanged, a faint band of eddy viscosity of a few times the molecular one in the gap. Bottom: the bulk temperature of the air along the gap: the dots of the laminar gap lie on the line of the exact laminar thermal entry problem, the dots of the run with SST everywhere up to 6 K below it" width="990" height="1035">

**The case.** Many exchangers pair a stream in narrow passages, which is
laminar, with a turbulent one. `cht_laminar_gas_turbulent_water.toml` is
one plate of a gas cooler: air at 350 K and 6.75 m/s in a gap of 2 mm
(Re = 1489 on the hydraulic diameter, below the 2300 of transition)
against water at 300 K and 1 m/s in a channel of 10 mm (Re = 2.3·10⁴),
with a steel plate of 1 mm between them. The case has one turbulence
model, and the air region switches it off (D194, stage MF-C):

```toml
[turbulence]
model = "k-omega-sst"

[regions.gas]
kind = "fluid"
zones = ["gas"]
material = "air"
turbulence = "laminar"

[regions.water]
kind = "fluid"
zones = ["water"]
turbulent_prandtl = 0.9          # a region may have its own Pr_t too
```

**What the solver does.** The fluids are separate parts of the flow. In
the cells of a laminar part the rows of k, ω (or ε and ζ) are held, the
eddy viscosity is exactly zero, and its walls take the molecular shear and
heat flux without wall functions; the other part does not notice. The
tests compare each fluid with a run in which every region has that model,
for k-ω SST, k-ε and k-ε-ζ-f: the turbulent one agrees to 10⁻⁵ K, the
laminar one has the same pressure gradient and differs only on the cells
at its inlet and outlet, where a case with a turbulence model has the
transposed part of the viscous stress and a laminar case has not. The log names the model of each part:

```
[REG005]   part 1: 2000 cells, regions gas, fluid air at 325 K, laminar, boundaries xmin, xmax, ...
[REG005]   part 2: 4000 cells, regions water, fluid water at 300 K, k-omega-sst, boundaries ymax, ...
```

**Result.** The bulk temperature of the air follows the exact solution of
the laminar thermal entry problem (Graetz, with the resistance of the
plate) within 0.12 K along the whole gap. The Nusselt number over the last
fifth is 4.854 against 4.861 of the developed flow (one side isothermal,
the other insulated; Shah and London 1978), and the pressure drop of
197.7 Pa is within 1 % of 12 μ U L/h² = 199.5 Pa.

| | gap laminar | k-ω SST in both fluids |
|---|---|---|
| pressure drop of the air | 197.7 Pa | 242.4 Pa (+23 %) |
| heat per mm of depth | 0.530 W | 0.616 W (+16 %) |
| Nu over the last fifth | 4.854 | 7.148 |
| largest error of the bulk temperature | 0.12 K | 6.0 K |
| pressure drop of the water | 370.92 Pa | 370.92 Pa |

One model for the whole case is therefore wrong by a sixth of the heat
here, and nothing in the run says so: a turbulence model stays turbulent
at Reynolds numbers at which the real flow is laminar. The run converges
in 721 SIMPLEC iterations (25 s on 6400 cells).

A region is laminar or takes the model of `[turbulence]`; two different
turbulence models in one run are refused (REG011).

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/cht_laminar_gas_turbulent_water.toml --out output/region_models
target/release/foehn flow examples/cases/flow/cht_laminar_gas_turbulent_water.toml \
    --set 'regions.gas.turbulence="k-omega-sst"' --out output/region_models_sst
pip install matplotlib h5py numpy
python3 -m tools.plot.cht_region_models docs/figures/gallery output/region_models output/region_models_sst
python3 tools/check/heat_exchanger.py          # the checks in one command
```

<a id="closed-parts"></a>
## 541. A triple-glazed window in winter: argon and krypton sealed between the panes, each with its own pressure

<img src="../figures/gallery/cht_triple_glazing.png" alt="Three panels of a window section 76 mm wide and 500 mm high: pane, argon, pane, krypton, pane, outdoor air. Left: the temperature falls from about 18 °C at the room side to -10 °C in the outdoor air, the gaps warmer at the top than at the bottom. Middle: the vertical velocity: the argon and the krypton rise along their warm pane and sink along the cold one at up to 50 and 67 mm/s, the outdoor air rises everywhere at 2 m/s. Right: the temperature across the window at three heights: straight lines through the gaps at mid height, S-shaped near the ends, with the pressures 986 mbar in the argon, 940 mbar in the krypton and 1013 mbar outside" width="1170" height="648">

**The case.** `cht_triple_glazing.toml` is a window 0.5 m high with two
sealed gaps: 14 mm of argon and 10 mm of krypton between three panes of
4 mm. The room is at 20 °C (h = 7.7 W/(m² K)), outdoor air at −10 °C rises
along the outside at 2 m/s. Radiation and the frame are left out. Three
fluids, two of them closed, one of them turbulent, in one conjugate case
(D194, stage MF-B):

```toml
[gravity]
vector = [0.0, -9.81, 0.0]
[buoyancy]
model = "variable-density"
[energy]
density = "variable"
thermodynamic_pressure = "closed-volume"

[regions.argon]
kind = "fluid"
zones = ["argon"]
material = "argon-fill"
temperature = 293.15               # of the fill, with 1.01325 bar
turbulence = "laminar"
```

**What the solver does.** Every fluid part has its own pressure level. The
open part takes that of its outlet; each closed part takes a reference
cell. The body force is (ρ − ρ_ref) g with the reference density of each
fluid, so a heavy gas beside a light one needs no large pressure to carry
its own weight. Each closed gas keeps the mass it was filled with, and its
thermodynamic pressure p₀ follows from that mass and its temperatures,
p₀ = m R/(M ∫ dV/T).

**Result.**

| | argon | krypton |
|---|---|---|
| mean temperature of the two panes | 17.8 and 6.4 °C | 6.4 and −8.8 °C |
| pressure (filled at 1013.25 mbar) | 985.8 mbar | 939.5 mbar |
| difference to the outside | −27 mbar | −74 mbar |
| Rayleigh number on the gap width | 4220 | 7530 |
| Nusselt number | 1.189 | 1.193 |
| conduction regime, 1 + Ra/(720 H/L) | 1.164 | 1.209 |

The pressures agree with the formula above to all printed digits. The
Nusselt numbers are within 2.2 % of the conduction regime of a tall cavity
(Batchelor 1954): between the ends the heat crosses by conduction, and the
circulation carries Ra k ΔT/720 of heat upwards, which enters and leaves at
the ends. The heat into the room side pane is 16.3 W/m² (U = 0.543 W/(m² K)
without radiation), and the outdoor air takes the same heat to 2·10⁻⁴.
The pressure differences are the load that bends the panes of a real
window (a difference of 74 mbar is 7.4 kN/m² on rigid panes; real panes
give way until most of it is gone).

The run converges in 322 SIMPLEC iterations (21 s on 12 000 cells). With
wider gaps (18 mm and 12 mm) the residuals stop at 10⁻⁶: above Ra ≈ 5600
to 8000 the flow in a tall gap turns into a stack of drifting cells, and a
steady run finds no steady state. That is the flow, not the solver; such a
gap needs a run in time.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/cht_triple_glazing.toml --out output/triple_glazing
pip install matplotlib h5py numpy
python3 -m tools.plot.cht_triple_glazing docs/figures/gallery output/triple_glazing
python3 -m tools.plot.cht_triple_glazing --check output/triple_glazing
python3 tools/check/heat_exchanger.py          # the checks in one command
```

<a id="exchanger"></a>
## 543. Heat recovery between six air channels: corrugated foils as thin walls, and the numbers of the exchanger

<img src="../figures/gallery/cht_plate_stack.png" alt="Three panels of a stack of six wavy channels, 84 mm long and 18 mm high. Top: the temperature, warm air at 295 K enters three channels at the left and cools towards the right, cold air at 275 K enters the other three at the right and warms towards the left. Middle: the speed, a fast core of 2 m/s winds from crest to crest and leaves slow air in the hollows. Bottom: the bulk temperatures of the two streams along the stack fall almost in straight lines, with corrugated plates a little faster than with flat ones: effectiveness 0.449 against 0.426" width="800" height="669">

**The case.** `cht_plate_stack.toml` is a small heat recovery unit: warm room
air (295 K) and cold outdoor air (275 K) in counterflow through six channels
of 3 mm, 84 mm long, at 0.8 m/s (Re = 330, laminar). Plastic foils of 0.4 mm
part them, with waves of 12 mm length and 2 mm amplitude. The foils have
**no cells**: the meshes of the two streams touch, and one entry makes every
face between them a wall (D194, stage MF-D). A second entry asks for the
numbers of the exchanger:

```toml
[interfaces.foil]
regions = ["warm", "cold"]
thin_wall = { thickness = 4e-4, conductivity = 0.2 }

[[output.exchangers]]
name = "recovery"
hot = "warm"
cold = "cold"
```

In the flow each foil is a no-slip wall of either stream; in the energy
equation its faces carry t/k in series with the two fluid sides. The warm
stream is three separate channels and so is the cold one; the exchanger adds
them up.

**Result** on 45 696 cells (in brackets on the 11 424 of the case file):

| | corrugated | flat |
|---|---|---|
| effectiveness ε | 0.449 (0.464) | 0.426 (0.424) |
| NTU | 0.814 (0.867) | 0.741 (0.735) |
| UA per metre of depth | 7.30 W/K | 6.64 W/K |
| pressure drop | 8.4 Pa | 1.9 Pa |
| warm air leaves at | 286.0 K | 286.5 K |

A third mesh of 182 784 cells gives ε = 0.444 with corrugated foils: order
1.8, grid uncertainty (GCI) 0.5 %.

The heat the warm air gives and the heat the cold air takes agree to better
than 10⁻⁶. The flat stack follows a model in one dimension (six streams
that exchange heat through 1/U = 1/h + t/k + 1/h, with the developed Nusselt
numbers 8.235 and 5.385 of Shah & London and the entry correction of
Edwards, Denny & Mills): ε = 0.414, 3 % below the solver.

**What the waves are worth.** They add 20 % of foil area and 10 % of UA, for
4.4 times the pressure drop. The picture of the speed shows why: at this
Reynolds number the air runs in a core that cuts from crest to crest, and
the hollows fill with slow air that insulates the foil. Waves in phase pay
once the flow becomes unsteady or when crossed corrugations stir it.

**The thin wall against a wall with cells.** The water / oil exchanger of
[206](#two-fluids) with its steel plate as a thin wall gives the duty of the
meshed plate within 0.07 % and its NTU within 0.3 % (check V7.33, band
0.5 %); two turbulent air streams on a plastic plate, with wall functions on
both sides, agree within 0.01 %.

**The solver.** The cells lean by up to 46° where the foils are steepest. The
coupled algorithm converges on every mesh (116 iterations, 13 s in the case
file); SIMPLEC converges on the coarse mesh and does not settle on the finer
one.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/cht_plate_stack.toml --out output/stack
python3 examples/meshes/plate_stack.py target/plate_stack_fine.msh --level 1
python3 examples/meshes/plate_stack.py target/plate_stack_flat.msh --level 1 --flat
target/release/foehn flow examples/cases/flow/cht_plate_stack.toml --out output/stack_fine --set 'mesh.file="../../../target/plate_stack_fine.msh"'
target/release/foehn flow examples/cases/flow/cht_plate_stack.toml --out output/stack_flat --set 'mesh.file="../../../target/plate_stack_flat.msh"'
pip install matplotlib h5py numpy pillow
python3 -m tools.plot.cht_plate_stack docs/figures/gallery output/stack_fine output/stack_flat
python3 tools/check/heat_exchanger.py --only build plates    # the check in one command
```

<a id="tube-fin-cell"></a>
## 548. Tube-and-fin heat exchanger: water, air, copper and aluminium in one cell

<img src="../figures/gallery/cht_tube_fin_cell.png" alt="Three panels of two rows of three tubes in an air stream from the left. Top: the air in the middle of the gap between two fins, 300 K before the tubes, hot in the wakes that join tube to tube, cool in the free lanes between the rows. Middle: the speed, up to 5.7 m/s in the lanes and nearly still air between the tubes. Bottom: the temperature of the fin, 330 K at the tubes and 324 K at its front edge between the rows" width="800" height="950">

**The case.** `cht_tube_fin_cell.toml` is the coil of an air heater: copper
tubes of 10 mm in rows of three along the air (22 mm apart, 25 mm across),
aluminium fins of 0.2 mm every 2.5 mm. Air arrives at 300 K and 2 m/s, water
at 330 K and 1 m/s. Symmetry leaves a quarter: half the transverse pitch,
from the middle of a fin to the middle of the gap (D194, check V7.35).

Two fluids and two solids are in one run, each fluid with its own flow model
(stage MF-C): the air between the fins is laminar, the water (Re = 18 000)
runs with k-ω SST. Fins and tube walls have cells, so the fin efficiency is a
result, no input.

**Result.**

| | 18 333 cells | 56 920 | 192 105 |
|---|---|---|---|
| heat of the cell | 0.5945 W | 0.5909 W | 0.5890 W |
| air-side pressure drop | 20.2 Pa | 20.2 Pa | 20.1 Pa |
| iterations, time (2 threads) | 400, 2 min | 390, 7 min | 376, 26 min |

- **Grid**: order 1.6, uncertainty (GCI) of the heat 0.4 % on the finest
  mesh (band 2 %).
- **Balance**: the water gives what the air takes to 10⁻¹⁰, although 12 kW
  flow through the cell with it and it gives 0.6 W of them. (0.1 % of the
  heat reaches the water by conduction through its inlet, which is at a fixed
  temperature; the exchanger counts it.)
- **Fin efficiency**: 0.911 against 0.928 by the formula of Schmidt (1949)
  for plate fins, 1.9 % lower (band 2 %), on the coarse and on the middle
  mesh. The formula takes one h for the whole fin; here h is highest at the
  front edge, farthest from the tube. A straight fin with a given h meets the
  exact tanh(mL)/(mL) to 0.005 % (test `fins`).
- 94 % of the heat enters the air through the fins.

**What the pictures show.** The wakes join tube to tube: the air between the
tubes hardly moves and is almost as warm as the water, so the tubes behind
the first and the fin around them give little. The free lanes between the
rows leave at 310 K. Staggered tubes would cut into these lanes.

**Limits.** The flow is steady and laminar, also in the wake behind the fins,
where a real one would swing. The wake reaches the outlet; an outflow four
times as long changes the heat by 0.2 %. Air that comes back in through the outlet is
taken off the outflow in the numbers of the exchanger. The water enters every cell with a
uniform profile, so its thermal resistance (2 % of the total) is that of an
entry.

**The solver.** Fins and tubes conduct so well that the energy equation needs
no under-relaxation and the multigrid preconditioner: `[solver.energy]
relaxation = 1.0`, `preconditioner = "reduction"` ([recipe
548](../recipes/energy.md#tube-fin-cell)).

```
cargo build --release -p foehncraft-cli
mkdir -p target/tube_fin
python3 examples/meshes/tube_fin_cell.py target/tube_fin/cell.msh           # --n 0.667, --n 1.5 for the study
target/release/foehn flow examples/cases/flow/cht_tube_fin_cell.toml --out output/tube_fin
pip install matplotlib h5py numpy pillow
python3 -m tools.plot.cht_tube_fin_cell docs/figures/gallery output/tube_fin
python3 tools/check/heat_exchanger.py --only build fins      # the check in one command, coarse mesh
```

<a id="heat-pipe"></a>
## 396. A flat heat pipe: wall, wick and vapour with evaporation and condensation at the wick surface

*The entry takes its number with the batch pull request.*

<img src="../figures/gallery/heat_pipe_flat_slab.png" alt="Four panels of a flat heat pipe 100 mm long, the lower half 1.8 mm high, the height stretched. Top: the temperature in the copper wall, the wick and the vapour: 322.63 K in the wall of the heated end at the left, 322.23 K in the wall of the cooled end at the right, the vapour and the whole middle section within 0.03 K of 322.39 K. Second: the velocity of the vapour, up to 8.3 m/s at the mid-plane in the middle section, growing over the heated 20 mm and falling over the cooled 30 mm. Third: the velocity of the liquid in the wick, 0.85 mm/s back towards the heated end in the middle section. Bottom: the mass flux at the wick surface, 21 g/(m² s) of evaporation over the heated end and 14 g/(m² s) of condensation over the cooled end, with the vapour pressure, nearly constant, and the liquid pressure, which falls by 3115 Pa towards the heated end and stays just above the capillary limit of 3404 Pa" width="825" height="788">

**The case.** `heat_pipe_flat_slab.toml` is a flat heat pipe as a planar
slab, 100 mm long, of which the lower half is solved (the mid-plane of the
vapour is a symmetry plane): a copper wall 0.3 mm thick, a sintered copper
wick 0.5 mm thick, saturated with water, and 1 mm of vapour. The wall is
heated with 50 kW/m² over its first 20 mm (1 W per mm of depth) and
cooled over its last 30 mm by air (h = 1500 W/(m² K), 300 K); 50 mm in
between are adiabatic. Three regions and one interface make the pipe:

```toml
[regions.wick]
kind = "porous"
zones = ["wick"]
[regions.wick.porous]
viscous = 1.0e11                 # 1/K (1/m²)
porosity = 0.6
solid = "copper-wall"
effective_conductivity = { model = "sintered" }   # one temperature for water and copper

[regions.core]
kind = "fluid"
zones = ["core"]
material = "water-vapour"        # an ideal gas, its own density curve (MF-B)
operating_pressure = 17200.0     # only the start value: the pressure follows the saturation state

[interfaces.wick-surface]
regions = ["wick", "core"]       # the liquid side first, the vapour side second
phase_change = { pore_radius = 40e-6 }
```

**The model.** Three things had to be added to the conjugate solver.

- *The wick has one temperature* (`effective_conductivity`): the water and
  the copper of the wick are in local thermal equilibrium, and the region
  conducts with an effective conductivity: a number, or a model from the
  conductivities of the liquid and of the matrix (`parallel`, `series`,
  `maxwell`, `sintered`, `halpin-tsai`). The liquid moves through it by
  Darcy's law.
- *The vapour is a fluid of its own with a variable density* (D194, stage
  MF-B): every fluid of a case now follows its own density curve at its own
  operating pressure, here an ideal gas beside liquid water.
- *The surface of the wick is a phase-change interface* (D401). Its faces
  are held at the saturation temperature of the local vapour pressure,
  T_i = T_sat(p₀ + p′), in the energy equation of the whole pipe, which
  stays one matrix. The heat that arrives by conduction in the wick and
  does not leave into the vapour evaporates liquid (or, with the other
  sign, vapour condenses): ṁ″ = (q_wick − q_vapour) / h_fg, with the
  latent heat taken consistently with the heat capacities of the two
  phases (Kirchhoff), so that the first law closes. This mass flux is the
  wall velocity of both flows: the vapour is blown out of the wick surface
  and sucked into it, the liquid the other way round.

The operating point is no input. In a steady state as much condenses as
evaporates; this one condition fixes the saturation level T₀ of the
vapour, which the solver finds (a secant step on the net mass flow per
outer iteration) together with p₀ = p_sat(T₀) and the density of the
vapour. The level therefore follows from the heat load and from the
cooling, as in a real pipe: more load or a weaker cooling give a hotter
pipe at a higher pressure. The saturation line and the latent heat are
those of water (IAPWS-IF97) by default; another fluid gives a point of its
saturation line and its latent heat (`saturation_point`, `latent_heat`).

With `accommodation` the interface gets the kinetic resistance of Schrage
(in the linear form of Carey, *Liquid-Vapor Phase-Change Phenomena*) in
series: the liquid surface is then warmer than T_sat where it evaporates
and colder where vapour condenses. With a coefficient of 0.03 the heated
wall is 1.8 K warmer (324.42 K); with 1 the resistance is negligible at
this load.

**Result.** The vapour settles at 322.389 K and 11.89 kPa. 4.195·10⁻⁷ kg/s
evaporate and condense per mm of depth, which carries 0.99992 W of the
1 W as latent heat; the rest is conduction in the wall and the wick along
the pipe. The cooled wall takes 1 W to 10⁻⁸. The heated wall is at
322.63 K and the cooled one at 322.23 K: 0.41 K over a transport length
of 75 mm. A bar of the same cross-section would need a conductivity of
about 10⁵ W/(m K) for that, 250 times that of copper.

The pressures are the second result. The vapour loses 14.5 Pa along the
pipe (a plane Poiseuille flow of the mean mass flow gives 12.4 Pa, the rest
is the inertia of the blowing and suction). The liquid loses 3115 Pa in
the wick (Darcy's law by hand: 3120 Pa). The menisci of the wick have to
hold the difference between the two, 3129 Pa at the heated end; pores of
40 µm radius hold 2σ/r = 3404 Pa at most. The pipe runs at 0.92 of its
capillary limit, and the log says so:

```
Phase-change interfaces:

Interface wick-surface  (liquid wick, vapour core, 100 faces)
  Saturation state                 322.3889 K, 1.19E+04 Pa
  Interface temperature            322.3804 to 322.4048 K
  Evaporation, condensation        4.19E-07, 4.19E-07 kg/s
  Heat carried as latent heat      1.00E+00 W
  Pressure drop                    liquid 3.11E+03 Pa, vapour 1.45E+01 Pa
  Capillary pressure               3.13E+03 Pa of 2σ/r = 3.40E+03 Pa  (0.919)
```

Above 1 the run ends with the warning CHT005: the wick would dry out at
that load, and the result, which assumes a wet wick, is not physical
there. The same numbers are in `flow.json` (`solves[].phase_change`). The
run takes 42 iterations of the coupled solver, under 1 s; the same pipe
on 200 × 36 and 400 × 72 cells (`heat_pipe_flat_slab_medium.toml`,
`_fine.toml`) takes 45 and 66 iterations (3 s and 24 s) and gives the
saturation state within 0.001 K and a vapour pressure drop of 13.4 and
13.1 Pa. With the segregated SIMPLEC iteration the same meshes need about
60, 190 and 660 iterations: the vapour is a creeping flow in a thin gap,
where the momentum relaxation slows down with every refinement. The
temperature is solved with the reduction multigrid as preconditioner
(`[solver.energy] preconditioner = "reduction"`, 4 BiCGStab iterations
per solve); the Jacobi default needs more than 500 on the stretched cells
of the thin layers. The residual table has two columns of the interface beside
the flow residuals: `dTsat`, the change of the saturation level per
iteration (K), and `NetMass`, the net mass flow at the wick surface over
the mass flow that evaporates; a run stops when the flow residuals are
below the tolerance, `dTsat` below 10⁻⁶ K and `NetMass` below the
tolerance.

**What this version does not do.** Steady and laminar only, no restart,
one process. The wick here stays saturated (its capillary use is far below
1); a wick that cannot hold the liquid dries out ([396h](#heat-pipe-dryout)),
and a pipe against gravity takes the hydrostatic head
([396g](#heat-pipe-tilt)). The case runs on the GPU backend too (stage HP9;
the GPU check passed on a Colab GPU). The pressure of the vapour acts on the saturation
temperature through the energy solve of the next outer iteration (no
relaxation needed here; `pressure_relaxation` is there for pipes whose
vapour pressure drop is large against their temperature differences). No non-condensable
gas, no boiling inside the wick, no sonic or entrainment limit. Checked
by its balances and by hand calculations, not yet against a measured
pipe.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/heat_pipe_flat_slab.toml --out output/heat_pipe
pip install matplotlib h5py numpy
python3 -m tools.plot.heat_pipe_flat_slab docs/figures/gallery output/heat_pipe
```

Recipe: [heat pipe](../recipes/energy.md#heat-pipe). Case files:
`heat_pipe_flat_slab.toml`, `porous_equilibrium_wick_wall.toml` (a copper
plate and a wick of one temperature in series, exact).

<a id="laptop-heat-pipe"></a>
## 396b. A flattened laptop heat pipe in 3D: two-layer wick, a CPU, a GPU and a fin stack

*The entry takes its number with the batch pull request.*

<img src="../figures/gallery/laptop_heat_pipe_hero.png" alt="Cutaway of a flattened copper heat pipe above two chips and a fin stack, the upper half taken off between the closed ends. The far half shows the wick surface with the mass flux: dark red over the GPU, lighter red over the CPU (up to 43 g/(m² s) of evaporation), blue over the fin stack (about 12 g/(m² s) of condensation). The near half shows the liquid pressure in the wick, which falls by 359 Pa from the condenser to the chips, with white arrows of the liquid flowing back. Stream lines of the vapour run from the chips to the cold end at up to 26 m/s. The copper wall is at 53 to 73 °C" width="960" height="540">

<img src="../figures/gallery/laptop_heat_pipe_hot_end.png" alt="Close view of the hot end of the heat pipe, cut open across just before the CPU. The cut shows the section with rounded edges: the copper wall, the sintered powder layer, the screen and the hollow vapour core. Behind it the upper half is taken off: the far half of the wick surface is dark red where water evaporates over the two chips, the near half shows the low liquid pressure in the wick with white arrows of the liquid arriving, and stream lines of the vapour leave towards the cold end. The CPU and GPU blocks lie under the pipe" width="960" height="540">

**The case.** `examples/applications/laptop_heat_pipe/` is a closed copper
pipe of generic dimensions (not from a real product): 180 mm long, 10 mm
wide and 2.5 mm thick, with a section of two flats and two half circles.
From the outside in: wall 0.25 mm, a sintered copper powder layer 0.3 mm
(permeability 2·10⁻¹¹ m²), a coarse copper screen 0.15 mm (10⁻⁹ m²) and
the vapour core, 1.1 mm high; the end caps have the same layers. A CPU
(15 W) and a GPU (25 W) heat 15 mm each of the lower flat near one end;
the last 70 mm of the lower flat are cooled by a fin stack
(h = 4000 W/(m² K) to air of 35 °C). Half of the width is solved.
`mesh.py` writes the mesh with Gmsh: structured blocks ring by ring,
extruded along the pipe, all hexahedra (35 k, 164 k or 1.1 M cells).

**The result** (164 k cells, coupled solver, 8 minutes on 4 cores). The
pipe settles at 58.7 °C and 18.8 kPa. 19.994 of the 20 W of the half model
cross the wick surface as latent heat; the rest is conducted along the
wall and the wick. The vapour reaches 26 m/s and loses 229 Pa; the
liquid returns at up to 6 mm/s, mostly in the screen, and loses 359 Pa:
together 22 % of the capillary limit of 2σ/r = 2660 Pa (pores of 50 µm).
The wall is at 72.5 °C over the GPU and at 53.4 °C at the cold end.
Evaporation and condensation balance to 10⁻¹²; the fin stack takes
the 20 W of the chips to 10⁻⁶ and the heat balance of the wall closes to
10⁻¹². On the 35 k mesh: 58.7 °C, 275 Pa and 359 Pa.

The first-law ledger closes to 10⁻⁵ of the load for the whole case
(the sensible heat that crosses the wick surface with the mass is part of
its line "phase change").

**What is open.** The ledgers of the two wick layers show ±0.07 % of the
load, equal and opposite: the heat the liquid carries from one layer into
the other is not listed per region yet. The correction for
non-orthogonal faces is not applied at the faces of the phase-change
interface (slightly skew at the half circles). The limits of the flat
pipe above apply (steady, laminar, one process). The mass
flux in the picture is ρ u_n of the vapour cell at the surface.

```
pip install gmsh pyvista h5py matplotlib
python3 examples/applications/laptop_heat_pipe/mesh.py
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/applications/laptop_heat_pipe/case.toml --out output/laptop_heat_pipe
python3 examples/applications/laptop_heat_pipe/hero.py output/laptop_heat_pipe docs/figures/gallery/laptop_heat_pipe_hero.png
python3 examples/applications/laptop_heat_pipe/hero.py output/laptop_heat_pipe docs/figures/gallery/laptop_heat_pipe_hot_end.png --view hot-end
```

Recipe: [heat pipe](../recipes/energy.md#heat-pipe). Case files:
`examples/applications/laptop_heat_pipe/case.toml`,
`examples/cases/flow/heat_pipe_flat_3d.toml` (the box pipe, 4500 cells,
15 s).

<a id="heat-pipe-report"></a>
## 396f. The heat pipe report: thermal resistance, equivalent conductivity, wall uniformity and the heat transport limits

*The entry takes its number with the batch pull request.*

<img src="../figures/gallery/heat_pipe_report_3d.png" alt="Three panels of the flat 3D heat pipe of 180 mm at 20 W. Top: the lower copper wall seen from below, coloured by temperature from 54 °C over the fin stack (the last 70 mm, dark) to 70 °C over the GPU (12.5 W, bright yellow) and 65 °C over the CPU (7.5 W, orange); the middle section at 58 °C. Middle: the vapour speed in the core next to the symmetry plane, rising over the chips to 26 m/s in the middle section and falling over the fin stack, Mach 0.059. Bottom: the wall temperature along the pipe, lower and upper wall, with two peaks over the chips, a plateau at the saturation temperature of 58.25 °C in the middle and 54 °C over the fin stack; a box gives Q = 20 W, R_th = 0.626 K/W (0.409 at the evaporator side, 0.217 at the condenser side), k_eq = 1.43·10⁴ W/(m K) and a wall spread of 17 K" width="1650" height="1290">

<img src="../figures/gallery/heat_pipe_limits_map.png" alt="Heat transport limits of the same pipe over the saturation temperature it settles at, from six runs with the air of the fin stack at 12 to 87 °C (saturation 36 to 110 °C), on a logarithmic scale. The capillary limit (blue circles) rises from 53 W to 120 W and flattens above 95 °C; the entrainment limit (green triangles) rises from 62 to 227 W; the sonic limit (orange squares) from 96 W to 1.9 kW; the viscous limit (yellow diamonds) from 157 W steeply out of the picture. The load of 20 W is a dashed line well inside the green region where the pipe works; the capillary limit is the lowest at every temperature" width="1350" height="840">

**The case.** The flat 3D pipe of `heat_pipe_flat_3d.toml` (gallery
[396b](#laptop-heat-pipe), the box pipe): a copper pipe 180 mm long,
10 mm wide (half solved) and 2.5 mm thick with a powder and a screen wick
on all sides, a CPU of 15 W and a GPU of 25 W (7.5 and 12.5 W on the half
model) and a fin stack on the last 70 mm. Nothing in the case changes:
every run with a phase-change interface now ends with the heat pipe
report (stage HP4, D403):

```
Heat pipe:

Interface wick-surface  (evaporator gpu, cpu, condenser condenser)
  Heat load, rejected              2.00E+01 W, 2.00E+01 W  (0.9996 as latent heat)
  Evaporator, condenser            339.575 K, 327.048 K  (mean of the faces)
  Thermal resistance               6.26E-01 K/W  (evaporator 4.09E-01, condenser 2.17E-01)
  Equivalent conductivity          1.43E+04 W/(m K)  (L_eff 1.12E-01 m, A 1.25E-05 m²)
  Wall temperature spread          17.054 K  (evaporator 7.930 K, condenser 1.812 K, std 3.384 K)
  Vapour                           Mach 5.94E-02, Weber 6.81E-02 at the wick
  Limits (W)                       capillary 9.13E+01, sonic 2.80E+02, entrainment 9.99E+01,
                                   viscous 1.38E+03
  Limiting                         capillary: load 0.219 of it
```

**What it says.** The 20 W cross the pipe at 12.5 K between the mean of
the two chips and the mean of the fin stack: R_th = 0.626 K/W, and a
copper bar of the same section would need k_eq = 1.4·10⁴ W/(m K), 36
times copper, for that. Two thirds of R_th sit at the chips (0.409 K/W:
the heat spreads through 0.25 mm of wall and 0.45 mm of wick into the
evaporating surface over 30 mm of the length); the condenser side,
0.217 K/W, is wick and wall again; the vapour itself costs almost
nothing: the saturation temperature of its pressure varies by 0.31 K along
the whole wick surface (267 Pa of vapour pressure drop). The wall is 17 K from its
coldest to its hottest point, 7.9 K of it across the two chips. The vapour
reaches Mach 0.06 and a Weber number of 0.07 at the screen: far from
choking and from tearing liquid off the wick.

**The limits.** The capillary limit (91 W) is the load at which the
capillary pressure, now 22 % of 2σ/r, would reach the limit of the
50 µm pores: the pressure drops of the Darcy flow in the wick and of the
laminar vapour scale with the load, so one run gives it. The sonic limit
(Levy: the vapour chokes at the end of the evaporator), the entrainment
limit (Cotter) and the viscous limit (Busse: the vapour pressure falls to
zero over the pipe, here from the resolved vapour pressure drop) follow
from the saturation state and the vapour section. The map above is a
sweep of the air temperature of the fin stack, one 13 s run each: a pipe
that runs cold is limited sooner (the vapour is thin: from 110 to 36 °C
the sonic limit falls 20-fold and the viscous limit 400-fold), while
the capillary limit grows with the temperature as the liquid gets less
viscous. At this load the pipe works everywhere on the map.

**Checks.** On the flat slab (gallery [396](#heat-pipe)) the report is
compared with hand calculations from the same run: the load 1 W to 10⁻⁹,
L_eff = 75 mm and the sections exactly, R_th and k_eq from the means of
the heat balance, the sonic and entrainment limits by their formulas
within 0.2 %, the vapour Mach number between 1 and 1.15 times that of
plane Poiseuille flow at the end of the evaporator (tests
`heat_pipe_report_of_the_flat_slab`,
`heat_pipe_report_in_3d_and_the_limit_warning`; the second also shrinks
the vapour section by the key `vapour_cross_section` until the sonic and
entrainment limits fall below the load and CHT006 appears).

**What is open.** The correlations of the sonic and entrainment limits
are one-dimensional textbook relations (the local Mach and Weber numbers
of the resolved flow stand beside them). The capillary limit assumes that
both pressure drops scale with the load, true for the Darcy flow of the
liquid and the laminar vapour, not for the inertia of the vapour at high
loads. With the air at 270 K or colder this case diverges within a few
iterations on its coarse mesh (the vapour would be about seven times
thinner and faster than at 58 °C); not investigated yet, so the map
starts at 36 °C. No measured pipe yet.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/heat_pipe_flat_3d.toml --out output/hp3d
for T in 285 300 315 330 345 360; do target/release/foehn flow examples/cases/flow/heat_pipe_flat_3d.toml --out output/hp3d_$T --set boundary.condenser.energy.ambient_temperature=$T.0; done
pip install matplotlib h5py numpy
python3 -m tools.plot.heat_pipe_report docs/figures/gallery output/hp3d output/hp3d_285 output/hp3d_300 output/hp3d_315 output/hp3d_330 output/hp3d_345 output/hp3d_360
```

Recipe: [heat pipe report](../recipes/energy.md#heat-pipe-report). Case
file: `heat_pipe_flat_3d.toml`.

<a id="heat-pipe-tilt"></a>
## 396g. A heat pipe against gravity: the tilted laptop pipe, the hydrostatic head in the wick and the capillary limit over the tilt

*The entry takes its number with the batch pull request.*

<img src="../figures/gallery/heat_pipe_tilt_capillary.png" alt="Four strips, one per tilt, each showing the wick surface of the flat 3D heat pipe unrolled: the pipe axis from the evaporator end (left) to the condenser end (right, 180 mm), and the way round the vapour core from the lower face over the side face to the upper face. Colour is the capillary pressure the wick has to hold over its limit 2σ/r, from 0 (blue) to 1 (red). Chips down 30 degrees: blue everywhere (use 0.11, limit 118 W). Flat: light blue at the chips falling to dark blue over the middle (use 0.22, limit 91 W). Chips up 30 degrees: yellow-green at the evaporator end, cyan in the middle, dark blue over the fin stack (use 0.55, limit 62 W). Chips up 90 degrees: dark red at the evaporator end through orange, yellow, green and cyan to blue at the fin stack (use 0.87, limit 32 W). The CPU, GPU and fin stack positions are marked on the lower face" width="1650" height="1125">

<img src="../figures/gallery/heat_pipe_tilt_limits.png" alt="Heat transport limits of the pipe over its tilt from minus 30 to 90 degrees on a logarithmic scale, seven runs. The capillary limit (blue circles) falls from 118 W with the chips down through 91 W flat, 62 W at 30 degrees and 40 W at 60 degrees to 32 W standing upright; a dashed grey line, the one-dimensional estimate Q (2σ/r − ρ_l g L sin φ) / Δp_friction from the flat run, lies on the points. The entrainment limit (green triangles, 100 W), the sonic limit (orange squares, 280 W) and the viscous limit (yellow diamonds, 1.4 kW) do not change with the tilt. With the chips down the entrainment limit becomes the lowest. The load of 20 W is a dotted line below all of them" width="1350" height="810">

**The case.** `heat_pipe_flat_3d_tilted.toml` is the flat 3D pipe of
gallery [396f](#heat-pipe-report) (CPU 15 W and GPU 25 W, a fin stack on
the last 70 mm, a powder and a screen wick with 50 µm pores) with gravity
added: the pipe is tilted by 30° about its width with the chips up, so the
water must climb 90 mm from the condenser back to the evaporator through
the wick:

```toml
[gravity]
vector = [4.905, -8.4957, 0.0]   # 9.81 m/s² (sin 30°, −cos 30°, 0): the evaporator (x = 0) up

[buoyancy]
model = "variable-density"
```

The water in the wick and the vapour in the core are two closed fluid
parts. Each gets its own reference density, the volume mean of its
density at the start (stage HP6): its reduced pressure needs no
hydrostatic gradient, and the body force of a cell is (ρ − ρ_ref) g with
the reference of its own part. At the wick surface the hydrostatic parts
come back: the static pressure of the vapour sets the saturation
temperature of each face, and the capillary pressure p_v − p_l the wick
has to hold includes the head of the water column. A single reference
for both parts would leave a hydrostatic gradient 800 times the vapour
density in one of them.

```
Phase-change interfaces:

Interface wick-surface  (liquid screen, vapour core, 752 faces)
  Saturation state                 331.3959 K, 1.84E+04 Pa
  Pressure drop                    liquid 3.16E+02 Pa, vapour 2.67E+02 Pa
  Hydrostatic head                 8.70E+02 Pa of the capillary pressure (gravity)
  Capillary pressure               1.45E+03 Pa of 2σ/r = 2.66E+03 Pa  (0.545)
...
  Limits (W)                       capillary 6.16E+01, sonic 2.80E+02, entrainment 9.99E+01,
                                   viscous 1.38E+03
  Limiting                         capillary: load 0.325 of it
```

**What it says.** The head of the water along the wick surface is
870 Pa, (ρ_l − ρ_v) times the range of g·x over the faces by hand
(869.4 Pa). It adds to the 580 Pa of friction of the flat pipe (Darcy in
the wick, the laminar vapour): the wick now has to hold 55 % of 2σ/r
instead of 22 %. The maps above show where: with the chips up the
capillary pressure peaks at the evaporator end, where the water arrives
last and highest; with the chips down gravity feeds the evaporator and
the wick holds almost nothing. Temperatures, R_th and the saturation
state do not change with the tilt (the wick stays wet; 331.396 K at every
tilt).

**The limits over the tilt.** The friction scales with the load, the
head does not, so the capillary limit is the load at which friction
times the load factor plus the head reaches 2σ/r (and 0 when the head
alone does: the wick cannot lift the water at all). It falls from 91 W
flat to 62 W at 30° and 32 W upright, on the textbook estimate
Q (2σ/r − ρ_l g L sin φ)/Δp_friction within 0.5 %; with the chips down
it rises to 118 W (2.6 % below the estimate: friction and head now grow
in opposite directions along the wick, and their ranges no longer simply
add) and the entrainment limit (100 W) takes over. One 14 s run
per tilt with `--set gravity.vector=...`.

**Checks.** Test `tilted_heat_pipe_lifts_the_water_against_gravity`: the
head within 1 % of the hand value, the capillary use rises by the head
within 5 %, the capillary limit within 5 % of the 1D estimate, the chips
down raise it, and a coarse wick (200 µm pores, 2σ/r = 660 Pa, below the
head) gives a capillary limit of 0 and warns CHT005. Test
`capillary_scale_of_friction_and_head` checks the load factor on
hand-made face values.

**What is open.** One reference density per part, taken at the start;
the head is checked by hand, not against a measured pipe at several
tilts. The wick stays saturated here (the pipe runs below its capillary
limit at every tilt); a wick that cannot hold the liquid dries out
(stage HP7, gallery [396h](#heat-pipe-dryout)).

```
cargo build --release -p foehncraft-cli
F=target/release/foehn; C=examples/cases/flow/heat_pipe_flat_3d_tilted.toml
for a in -30 0 15 30 45 60 90; do $F flow $C --out output/tilt_$a --set "gravity.vector=$(python3 -c "import math; a = math.radians($a); print([9.81*math.sin(a), -9.81*math.cos(a), 0.0])")"; done
pip install matplotlib numpy
python3 -m tools.plot.heat_pipe_tilt docs/figures/gallery output/tilt_-30 output/tilt_0 output/tilt_15 output/tilt_30 output/tilt_45 output/tilt_60 output/tilt_90
```

Recipe: [heat pipe against gravity](../recipes/energy.md#heat-pipe-tilt).
Case file: `heat_pipe_flat_3d_tilted.toml`.

<a id="heat-pipe-dryout"></a>
## 396h. A heat pipe that dries out: the tilted pipe with coarse pores, a drained wick and a hot CPU

*The entry takes its number with the batch pull request.*

<img src="../figures/gallery/heat_pipe_dryout.png" alt="Three panels of the flat 3D heat pipe tilted 60 degrees with the chips up, 100 µm pores, 20 W. Top: the wick surface unrolled, the pipe axis from the evaporator end (left, x = 0) to the condenser end (right, 180 mm) and the way round the vapour core from the lower face over the side to the upper face, coloured by the share of the surface the wick wets from 0 (pale yellow) to 1 (dark blue): pale yellow from the end to about x = 25 mm over the CPU, a band through green and light blue over the GPU, dark blue from 65 mm to the condenser end; 22.5 percent of the surface dry, the saturation down to 0.03. Middle: the mass flux, red where water evaporates, blue where it condenses: nothing evaporates over the dry CPU end, a strong red band from 25 to 55 mm with the darkest red over the GPU on the lower face, light blue over the fin stack from 110 mm on. Bottom: the temperature of the lower copper wall along the pipe; with the wick kept wet (blue) it stays between 59 and 69 degrees Celsius with two bumps over the chips; with dry-out (orange) it rises to 119 degrees over the CPU, falls through 73 over the GPU and joins the wet curve from 55 mm on; a dashed line marks the saturation temperature 58.2 degrees" width="1650" height="1260">

<img src="../figures/gallery/heat_pipe_dryout_tilt.png" alt="Two charts over the tilt from 0 to 75 degrees with the chips up, six runs each. Left: the dry share of the wick surface, 0 at 0 and 15 degrees, 1.1 percent at 30, 9.5 at 45, 22.5 at 60 and 28.5 percent at 75 degrees. Right: the hottest wall temperature, with dry-out (orange circles) 70.5 degrees Celsius up to 30 degrees, 71.3 at 45, 120.5 at 60 and 214.2 at 75 degrees; with the wick kept wet (blue squares) 70.5 degrees at every tilt. A dashed vertical line at about 26 degrees in both charts marks where the classic capillary limit falls below the 20 W load" width="1500" height="630">

**The case.** `heat_pipe_flat_3d_dryout.toml` is the tilted pipe of
gallery [396g](#heat-pipe-tilt), standing at 60° with the chips up, with
a coarser screen: pores of 100 µm instead of 50 µm. The wick holds
2σ/r = 1.33 kPa before it starts to drain, but the water has to climb
156 mm (1.5 kPa of head) to the CPU end: the classic capillary limit is
0 W. Before HP7 the run kept the wick wet and warned (CHT005); its
temperatures did not know that the wick cannot feed the CPU end. Dry-out
is on by default with a pore radius:

```toml
[interfaces.wick-surface]
regions = ["screen", "core"]
phase_change = { pore_radius = 100e-6 }   # dry_out = true by default; pore_size_index = 2,
                                          # residual_saturation = 0, saturation_relaxation = 0.1,
                                          # permeability_floor = 1e-4
```

**The model (stage HP7).** Every cell of the wick takes the capillary
pressure it has to hold, p_c = p_v − p_l from the static pressures (the
vapour at the nearest face of the wick surface, the liquid in the cell
with its head), counted from the wettest face, where the meniscus is
flat. Up to the entry pressure p_e = 2σ/r the wick stays full; above it
the larger pores empty (Brooks and Corey): the effective saturation
s_e = (p_e/p_c)^λ, and the permeability of the liquid falls with
k_rl = s_e^(3+2/λ) (Burdine), which raises the friction of the liquid
that still flows. A face of the wick surface evaporates on the share the
wick wets (s_e of the cell behind it); the dry share neither evaporates
nor condenses, it only conducts from the wick to the vapour. Where the
liquid is all but immobile (k_rl below the floor) the wetted share falls
with the permeability, so a dry patch stops evaporating instead of
drawing its liquid through the floor. The saturation is under-relaxed
from one outer iteration to the next (0.1).

```
Interface wick-surface  (liquid screen, vapour core, 752 faces)
  Saturation state                 331.3944 K, 1.84E+04 Pa
  Interface temperature            331.2667 to 393.4669 K
  Pressure drop                    liquid 5.75E+03 Pa, vapour 2.56E+02 Pa
  Hydrostatic head                 1.50E+03 Pa of the capillary pressure (gravity)
  Capillary pressure               7.50E+03 Pa of 2σ/r = 1.33E+03 Pa  (5.637: the wick drains)
  Dry-out                          22.5 % of the surface dry, lowest saturation 0.031

Interface wick-surface  (evaporator gpu, cpu, condenser condenser)
  Heat load, rejected              2.00E+01 W, 2.00E+01 W  (0.9989 as latent heat)
  Evaporator, condenser            363.994 K, 327.047 K  (mean of the faces)
  Thermal resistance               1.85E+00 K/W  (evaporator 1.63E+00, condenser 2.17E-01)
...
[W] CHT005: interface wick-surface: the wick has to hold 7.502e3 Pa, 5.64 times its entry
    pressure 2σ/r: it drains, and 22.5 % of its surface is dry (dry-out model)
```

**What it says.** The CPU end of the wick drains: 22.5 % of the wick
surface is dry, the saturation falls to 0.03 at the far end. Nothing
evaporates there; the heat of the CPU has to spread through the 0.25 mm
copper wall and the powder to the wick that is still wet, over the GPU.
The wall over the CPU reaches 119 °C (65 °C with a wet wick), the mean
evaporator temperature rises from 66.4 °C to 90.8 °C, and the thermal
resistance from 0.63 to 1.85 K/W. The pipe still carries all 20 W as
latent heat: the evaporation moves to the band over the GPU, where the
smaller pores still hold their water. The condenser side does not change
(54 °C, the same saturation state within 0.01 K).

The tilt sweep (right picture) shows the course. Up to 15° the wick holds
the liquid everywhere and dry-out changes nothing (the same result bit
for bit). The classic capillary limit falls below the 20 W load at about
26°; from there the wick drains, slowly at first (1 % dry at 30°, 10 % at
45°, the hottest wall 0.8 K warmer), then the dry patch reaches the CPU
and the wall heats up fast: 120 °C at 60°, 214 °C at 75°. The classic
limit marks where the wick starts to drain, not where the pipe fails:
`pore_radius` is the radius of the largest pores (the entry pressure),
and the smaller pores still hold liquid at higher capillary pressures.
With the wet wick (`dry_out = false`) the hottest wall stays at 70.5 °C
at every tilt.

**Convergence.** The wet pipe converges in 464 outer iterations (13 s),
the dried pipe at 60° in 2119 (1.5 min), at 75° in 3715; upright (90°) it
was not converged after 4000 iterations (the evaporator near 194 °C and
still moving). The saturation relaxation 0.1 is the default because 0.5
lets the saturation and the saturation level swing against each other at
30° and the run stalls. The wick starts to drain only once the operating
point has formed (the saturation level moves by less than 0.01 K and the
net mass flow is below 10⁻³ of the evaporating one, at the latest after
200 outer iterations): the first iterations overshoot the capillary
pressure, and the flat slab of gallery [396](#heat-pipe), which runs at
92 % of its capillary limit, diverged when its wick drained in them. A
run with dry-out stops only when the saturation also changes by less than
10⁻⁵ per iteration.

**Checks.** Test `wick_dries_out_where_it_cannot_hold_the_liquid` runs the
case with and without dry-out: 15 to 35 % of the surface dry, the
saturation below 0.1, heat in equal to heat out within 10⁻³, more than
99 % latent, the evaporator more than 10 K hotter and the condenser
within 0.5 K, R_th more than doubled, CHT005 saying "drains". Test
`tilted_heat_pipe_lifts_the_water_against_gravity` checks that below the
capillary limit the wick stays full (dry share 0, saturation 1); test
`dry_out_keys_are_checked` the five keys.

**What is open.** One Brooks–Corey curve with textbook λ = 2, not a
measured p_c(s) of a screen or powder; the conductivity of the wick does
not fall when it drains (the dry pores hold vapour, not water); no
hysteresis between draining and wetting again; steady only, so the time
a pipe takes to dry out is not resolved. The floor of the permeability
is a numerical choice that shows in the result of a strongly dried pipe:
at 60° the mean evaporator temperature is 88.5, 90.8 and 92.2 °C with
floors 10⁻³, 10⁻⁴ and 10⁻⁵ (dry share 22.4 to 22.5 % for all three);
`permeability_floor` lets a study check its own case. No measured pipe
yet.

```
cargo build --release -p foehncraft-cli
F=target/release/foehn; C=examples/cases/flow/heat_pipe_flat_3d_dryout.toml
$F flow $C --out output/dry
$F flow $C --out output/wet --set interfaces.wick-surface.phase_change.dry_out=false
for a in 0 15 30 45 60 75; do g="$(python3 -c "import math; a = math.radians($a); print([9.81*math.sin(a), -9.81*math.cos(a), 0.0])")"; $F flow $C --out output/dry_$a --set "gravity.vector=$g"; $F flow $C --out output/wet_$a --set "gravity.vector=$g" --set interfaces.wick-surface.phase_change.dry_out=false; done
pip install matplotlib h5py numpy
python3 -m tools.plot.heat_pipe_dryout docs/figures/gallery output/wet output/dry output/dry_{0,15,30,45,60,75} output/wet_{0,15,30,45,60,75}
```

Recipe: [let a heat pipe dry out](../recipes/energy.md#heat-pipe-dryout).
Case file: `heat_pipe_flat_3d_dryout.toml`.

<a id="heat-pipe-boiling"></a>
## 396i. The boiling limit of a heat pipe: the wall superheat under the chips against the superheat at which bubbles grow

*The entry takes its number with the batch pull request.*

<img src="../figures/gallery/heat_pipe_boiling.png" alt="Two charts of the flat 3D heat pipe at 20 W. Left, on logarithmic axes: the heat transport limits over the radius of the vapour nuclei in the wall from 0.1 to 30 micrometres. The boiling limit (pink triangles) falls from 222 W at 0.1 µm through 159 W at 0.254 µm, 88 W at 1 µm, 47 W at 3 µm and 19 W at 10 µm to 7 W at 30 µm; it crosses the capillary limit (blue line, 91 W) and the entrainment limit (green, 100 W) near 1 µm and the 20 W load (dotted) near 10 µm. The sonic (orange, 280 W) and viscous (yellow, 1379 W) limits lie above. Right: the superheat of the lower copper wall over the saturation temperature 58.25 degrees Celsius along the pipe, with a bump of 7.5 K over the CPU and a peak of 12.2 K over the GPU, near zero along the adiabatic part and minus 4.7 K over the fin stack; dashed lines mark the superheat at which bubbles grow, 11.8 K for 10 µm nuclei, just under the GPU peak, and 4.3 K for 30 µm; a pink dot at the GPU peak marks the face that decides the limit" width="1800" height="750">

**The case.** `heat_pipe_flat_3d_boiling.toml` is the flat 3D pipe of
gallery [396f](#heat-pipe-report) (CPU 15 W, GPU 25 W, a fin stack; the
half model carries 20 W) with large cavities in its copper wall: vapour
nuclei of 10 µm instead of the default 0.254 µm.

```toml
[interfaces.wick-surface]
regions = ["screen", "core"]
phase_change = { pore_radius = 50e-6, nucleation_radius = 10e-6 }   # default 2.54e-7 m
```

**The model (stage HP8).** A bubble grows in the wick at the wall where
the liquid is superheated enough for the nuclei in the cavities of the
wall: p_sat(T_f) − p_l ≥ 2σ/r_n, that is a wall superheat T_f − T₀ of at
least T_sat(p_l + 2σ/r_n) − T₀. The run takes every face between the wall
(a solid cell) and a wet cell of the wick, the face temperature T_f from
the two cell temperatures and their conductances, and the static pressure
of the liquid in the wick cell (absolute: the vapour level at the wettest
face, where the meniscus is flat, less the capillary pressure, with its
head); T_sat comes from the steam tables. The superheat of the wall grows
with the load, so the boiling limit is the load times the smallest ratio
of the superheat at which bubbles grow to the superheat of the wall. The
textbook limit (Chi 1976) uses the same criterion with conduction through
a cylindrical wick and the Clausius–Clapeyron slope; here the resolved
hot spot of the chip decides.

```
Heat pipe:

Interface wick-surface  (evaporator gpu, cpu, condenser condenser)
  ...
  Limits (W)                       capillary 9.13E+01, sonic 2.80E+02, entrainment 9.99E+01,
                                   viscous 1.38E+03, boiling 1.94E+01
  Boiling                          wall superheat 12.16 K of 11.82 K for bubbles (2σ/r_n =
                                   1.33E+04 Pa) at (41.25, 0.25, 0.36) mm; nucleation use 1.035
  Limiting                         boiling: load 1.029 of it

[W] CHT006: interface wick-surface: the heat load 2.000e1 W is above the boiling 1.944e1 W limit of
    the pipe
```

**What it says.** The wall under the GPU, where the heat flux is highest,
runs 12.2 K above the saturation temperature at 20 W, on the face between
the copper and the powder at the middle of the width. Nuclei of 10 µm grow
at 11.8 K: the pipe would boil in its wick at this load, and the boiling
limit is 19.4 W. With the nuclei of a smooth wall (0.254 µm, 2σ/r_n =
0.52 MPa) a bubble needs 96.6 K: the limit is 159 W, far above the
capillary limit of 91 W. The left chart shows the course over the radius:
the boiling limit takes over from the capillary limit at about 1 µm and
falls below the load at about 10 µm. The radius changes nothing else:
the temperatures, the wall superheat and every other limit are those of
the pipe with a smooth wall. With dry-out (gallery
[396h](#heat-pipe-dryout)) only the wet part of the wick counts: the
dried pipe at 60° has a boiling limit of 117 W.

**Checks.** Test `boiling_limit_from_the_wall_superheat`: the deciding
face under the GPU on the wall of the powder, 2σ/r_n within 1 % of
0.524 MPa, the limit equal to the load times the ratio of the two
superheats, between 100 and 400 W with the default nuclei; with 20 µm
nuclei the limit below the load, the nucleation use above 1, the
limiting `boiling` and CHT006, the same wall superheat to 10⁻⁹;
`nucleation_radius = 0` refused. The check script recomputes 2σ/r_n with
the surface tension of water (IAPWS 1994) and the nucleation superheat
with the saturation line of IAPWS-IF97 by hand (to 10⁻⁹ K).

**What is open.** One nucleation radius for the whole wall (no
distribution of cavity sizes, no wetting angle, no contact with the
powder grains); the superheat is taken to grow in proportion to the load
(conduction), the liquid pressure at the face as it is at the run's load;
no measured boiling limit to compare with.

```
cargo build --release -p foehncraft-cli
F=target/release/foehn; C=examples/cases/flow/heat_pipe_flat_3d.toml
for r in 1e-7 2.54e-7 1e-6 3e-6 1e-5 3e-5; do $F flow $C --out output/r_$r --set interfaces.wick-surface.phase_change.nucleation_radius=$r; done
pip install matplotlib h5py numpy
python3 -m tools.plot.heat_pipe_boiling docs/figures/gallery output/r_1e-7 output/r_2.54e-7 output/r_1e-6 output/r_3e-6 output/r_1e-5 output/r_3e-5
```

Recipe: [check the boiling limit of a heat pipe](../recipes/energy.md#heat-pipe-boiling).
Case file: `heat_pipe_flat_3d_boiling.toml`.

<a id="periodic-cht"></a>
## 379. Two concentric pipes with an air gap, one periodic module: three fluids and three solids

<img src="../figures/gallery/cht_concentric_pipes_periodic.png" alt="Left: a cut-away view of a pipe-in-pipe exchanger, a quarter removed, coloured by the computed temperature: hot water at about 360 K in the 10 mm core, a thin steel tube, an air gap in which the temperature falls steeply from about 357 K to 306 K, a second steel tube, cold oil near 300 K in the annulus and an insulating shell outside. Right: the temperature and the axial velocity along the radius with the six layers shaded: the temperature is nearly flat in the water and in the steel, falls by 50 K across the 4 mm air gap and flattens again in the oil; the velocity is a parabola in the water, zero in the gap and a skewed parabola in the annulus. The title gives the heat flow, 28.73 W per metre, equal to the series of the developed laminar resistances" width="1320" height="572">

**The case.** `cht_concentric_pipes_periodic.toml` is one module, 20 mm
long, of a long pipe-in-pipe exchanger, a made-up geometry: hot water in a
10 mm core, a steel tube, an air gap at rest from 11 to 15 mm, a second
steel tube, cold oil in the annulus from 16 to 24 mm and an insulating
shell, adiabatic outside. The mesh is an axisymmetric wedge of 5° about the
x axis (`[mesh.generate] wedge`, y is the radius), with one cell zone per
layer. Every layer has a periodic pair of its own at the two ends of the
module (`split` names them): three fluids and three solids, with no inlet
and no outlet at all.

The two flowing fluids take a mass-flow drive and the heat-flux mode of
the energy equation:

```toml
[boundary.oil_a]
type = "periodic"
partner = "oil_b"
mass_flow = 5.9342e-4              # kg/s
[boundary.oil_a.energy]
periodic = "heat-flux"
bulk_temperature = 300.0
```

The drive acts only on the fluid part its pair belongs to, so the water
and the oil each carry their own mass flow and their own pressure level;
the air gap is a closed fluid part with a plain pair and stays at rest. In
the heat-flux mode the temperature rises across the pair by Δ = Q/(ṁ c_p),
Q the heat the walls and the conduction interfaces put into that fluid in
the outer iteration, and after each energy solve the fluid is shifted to
the given bulk temperature on the pair (the thermally developed flow of
Patankar, Liu and Sparrow 1977, D109 (1)). The tubes, the gap and the
shell carry their temperature across plain pairs. A pair may cut through a
fluid and its walls at once (`cht_channel_walls_periodic.toml`, one pair
and one jump) or give each region a pair of its own, as here.

**Reference.** Nothing varies along the axis but the small linear trend of
the two fluids (0.015 K and 0.007 K per module against the 60 K between
them), so the heat flows radially through the series of the resistances
per metre: 1/(π k Nu) for the water with Nu = 48/11, ln(r₂/r₁)/(2π k) for
the tubes and the gap, and D_h/(2π r_i k Nu) for the oil with Nu = 5.7776
on the heated inner wall of an annulus with r_i/r_o = 2/3 and an insulated
outer wall (from the exact velocity profile; Shah and London 1978
tabulate the same values). The air gap carries 84 % of R = 2.0887 K m/W,
so q′ = 60 K / R = 28.73 W/m.

**Result.** The heat flow through the layers is 28.733 W/m (the four
interfaces agree to 0.01 %), equal to the reference in all four digits;
the insulation takes less than 10⁻⁶ of it.
The bulk temperatures are the given 360 K and 300 K, and the gap stays at
rest. The run converges in 1683 SIMPLEC iterations, 2 s on 208 cells.
`cht_two_fluids_periodic.toml` is the plane version (water and oil on the
two sides of a steel plate), `cht_channel_walls_periodic.toml` a channel
between two conducting slabs heated from outside (Nu = 8.257 against
140/17 = 8.235). Radiation across the gap is the next step.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/cht_concentric_pipes_periodic.toml --out output/concentric
pip install matplotlib numpy
python3 -m tools.plot.cht_concentric_pipes output/concentric docs/figures/gallery/cht_concentric_pipes_periodic.png
```

<a id="buoyancy"></a>
## 186. A warm strip in a closed air enclosure, and a stratified box that stays at rest

<img src="../figures/gallery/buoyancy_enclosure_plume.png" alt="Left: the temperature in a closed air enclosure 10 cm wide and 6 cm high over a floor strip at x = 3.5 cm that is up to 5 K warmer, with white streamlines: a plume rises from the strip and leans to the left wall, one large roll fills the enclosure, and a small counter-rotating roll sits in the lower left corner; the warmest air is 304.4 K. Right: the speed with velocity arrows: the fastest air, 1.89 cm/s, runs up the plume and along the ceiling, and returns more slowly along the floor" width="800" height="263">

**A warm strip in a closed air enclosure (stage 7b1).**
`buoyancy_enclosure_plume.toml` is air at 300 K in a closed enclosure
10 cm wide and 6 cm high, gravity 9.81 m/s² downwards. A strip of the
floor at x = 3.5 cm is up to 5 K warmer (a smooth Gaussian profile), the
ceiling is held at 300 K, and the other walls are adiabatic. The
Rayleigh number on the height and the 5 K is about 1.1·10⁵, so the flow
is laminar and steady. `[gravity]` and `[buoyancy] model = "boussinesq"`
with β = 1/T = 3.333·10⁻³ 1/K add the force −ρ₀β(T − T_ref)g. The warm air
rises in a plume that leans towards the nearer, left wall, spreads to the
right under the ceiling at up to 1.9 cm/s and returns along the floor. A
small counter-rotating roll fills the corner left of the strip. SIMPLEC
converges in 2009 iterations (30 s on one core) and takes the buoyancy
pseudo-time step of stage 7b1. That step is 1/N, with N the buoyancy
frequency; without it, relaxation alone takes far longer steps on coarse
meshes and keeps overshooting the internal waves of a stratification.

<img src="../figures/gallery/buoyancy_box_at_rest.png" alt="Left: the static pressure in a closed square box on a mesh whose nodes are moved at random by up to 20 percent of a cell, layered across a gravity that points down and to the left at 37 degrees from the y axis, from 0 Pa at the lower left corner to minus 13 Pa at the upper right. Right: the speed on a logarithmic scale after 1000 iterations, between 1e-17 and 1e-15 m/s in every cell, a random pattern of round-off" width="800" height="333">

**A stratified box that stays at rest (check V7.7 (a)).**
`buoyancy_box_at_rest.toml` is a closed box 1 m × 1 m on a mesh
perturbed by 20 %, with gravity 37° from the y axis. The temperature
rises linearly by 14 K against gravity and is held on all four walls,
which is a stable stratification. The fluid must stay at rest. A force
interpolated like an ordinary body force leaves a small part on the
skewed faces that the pressure cannot balance, and that part drives
spurious currents. The **balanced force** of D154 builds the buoyancy of
every face from the same face differences and the same least-squares
operator as the pressure gradient, so the discrete hydrostatic pressure
balances it exactly in every cell and on every face. The largest speed
after 1000 iterations is 1·10⁻¹⁵ m/s, which is round-off. tests/buoyancy.rs
also runs the box on tet and poly meshes, on a mixed 3D mesh (gravity
oblique to all three axes) and with the coupled algorithm, and stays
below 3·10⁻¹⁰ m/s in every run. The buoyant slot between a hot and a
cold wall (`buoyancy_slot.toml`) meets its exact cubic profile at
observed orders 2.14 and 2.13.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/buoyancy_enclosure_plume.toml --out output/plume
target/release/foehn flow examples/cases/flow/buoyancy_box_at_rest.toml --out output/box
target/release/foehn flow examples/cases/flow/buoyancy_channel_reduced.toml --out output/chan_reduced
target/release/foehn flow examples/cases/flow/buoyancy_channel_static.toml --out output/chan_static
pip install matplotlib h5py numpy
python3 -m tools.plot.buoyancy_fields docs/figures/gallery output/plume output/box \
    output/chan_reduced output/chan_static
```

---

<a id="variable-density"></a>
## 195. Air between walls at 960 K and 240 K, a heated duct and two closed boxes

<img src="../figures/gallery/vd_cavity_large_dt.png" alt="Left: the temperature in a closed square cavity of air 3.2 cm wide with the left wall at 960 K and the right wall at 240 K, with white streamlines: one roll fills the cavity with two cores, the hot air rises along the left wall and spreads under the ceiling, the cold air sinks along the right wall and runs along the floor, and the core is stratified. Middle: the density, from 0.34 kg/m³ at the hot wall to 1.37 kg/m³ at the cold wall, with velocity arrows. Right: the vertical velocity and the temperature across the middle of the cavity: the hot layer is broad and rises at up to 16 cm/s, the cold layer is thin and falls at up to 15 cm/s" width="800" height="261">

**Air between walls at 960 K and 240 K (stage 7c).**
`vd_cavity_large_dt.toml` is air from the material library (ideal gas,
c_p(T), k(T), the Sutherland viscosity) in a closed square cavity of
3.2 cm, the left wall at 960 K, the right wall at 240 K, the top and
bottom adiabatic, gravity downwards. The temperature difference is 1.2
times the mean temperature (ε = 0.6), far outside the Boussinesq range,
so `[buoyancy] model = "variable-density"` takes ρ(T, p₀) in every cell
and face: the density falls to 0.34 kg/m³ at the hot wall and rises to
1.37 kg/m³ at the cold one, and the body force is (ρ − ρ_ref) g. The
cavity is closed, so the thermodynamic pressure p₀ follows from the mass
of the start state (600 K at 101 325 Pa); the gas ends cooler on average,
and p₀ falls to 94 975 Pa. The flow is not the point-symmetric roll of
the Boussinesq limit: the hot air is ten times more viscous than the cold
air, so the rising layer is broad and the sinking one thin, and the core
is stratified, warmer above. The coupled algorithm converges in 2667
iterations on 128 × 128 cells clustered to the walls. Three nested meshes
(32², 64², 128²) give our own estimate of the discretisation error: the
heat flow through the hot wall is 0.14858 W per mm of depth, observed
order 2.13, GCI 0.020 %, and p₀ has order 2.2 and GCI 0.003 % (D67; no
results of other codes are used, D201). Uniform meshes up to 96² are not
yet in the asymptotic range, because the thin cold layer has only two or
three cells across.

<img src="../figures/gallery/vd_checks.png" alt="Left: the temperature, velocity and density along a duct with slip walls, divided by their inlet values: in the heated middle part from 0.4 m to 0.6 m the temperature and the velocity rise by four thirds and the density falls by three quarters, on the exact outlet values. Middle: the temperature in a closed box of air 2 cm wide 2 s after its left wall was set to 400 K, with velocity arrows: the gas next to the hot wall grows denser as the pressure rises and the flow runs towards the wall at up to 0.14 mm/s. Right: the thermodynamic pressure over time for a closed box heated uniformly, on the exact straight line, and for the box heated through its left wall, which rises quickly at first and then more slowly" width="800" height="245">

**A heated duct and two closed boxes (checks V7c.1 to V7c.3).**
`vd_heated_duct.toml` heats a gas by 100 K in a duct with slip walls.
With the density following the temperature, the mass flow stays the same
at both ends to 10⁻¹², so the gas leaves 4/3 faster and 3/4 as dense as
it came in; the heat ṁ c_p ΔT equals the source; and the pressure the
inlet needs to accelerate the expanding gas, 0.392245 Pa, is the exact
momentum flux difference G²(1/ρ_out − 1/ρ_in) = 0.3922 Pa.
`vd_closed_box_heating.toml` heats a closed box of gas at rest uniformly.
Its mass stays, so it warms with c_v, and T and p₀ rise linearly in time:
both are exact to 10⁻¹⁰ at any time step. With `pressure_work = "none"`
the same box warms with c_p, which is wrong for a closed volume.
`vd_closed_box_side_heated.toml` heats a closed box of air through one
wall at 400 K. The heated layer expands and pushes the gas towards the
far wall at first (1.3 mm/s at 0.1 s) and compresses it there. As the
heating slows and p₀ keeps rising, the gas next to the wall, held at
400 K, grows denser, and by 2 s the flow runs back towards the hot wall.
p₀ rises to 117 630 Pa in 2 s; the mass in the box stays to round-off (10⁻¹⁵) and the
mass ledger of every step closes with the storage of the density. The
manufactured solution of `vd_mms_steady.toml` (ρ = 1/T in a closed
volume, generated by `tools/verification/vd_mms.py`) converges at second
order for velocity and temperature on hexahedra and polygons.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/vd_cavity_large_dt.toml --out output/cavity \
    --set 'mesh.generate.cells=[128,128,1]' --set 'verification.levels=[0]'
target/release/foehn flow examples/cases/flow/vd_heated_duct.toml --out output/duct
target/release/foehn flow examples/cases/flow/vd_closed_box_heating.toml --out output/box
target/release/foehn flow examples/cases/flow/vd_closed_box_side_heated.toml --out output/side
pip install matplotlib h5py numpy
python3 -m tools.plot.variable_density docs/figures/gallery output/cavity output/duct \
    output/box output/side
```

---

<a id="all-speed-compressible"></a>
## 397c. Sound waves in a gas: a tone burst from a membrane in a closed box, and a pulse on the exact solution

<img src="../figures/gallery/sound_burst_box.png" alt="Left: the pressure in a closed box of air 1 m wide and 0.6 m tall, 2.2 ms after a strip of the left wall at a height of 20 cm began to move in and out at 1.5 kHz, as the difference to the operating pressure of 101 325 Pa from −67 Pa (blue) to +53 Pa (red): curved bands of high and low pressure, about 23 cm from crest to crest, spread from the strip as rings; the front has reached x = 65 cm and the right third of the box is still at rest (yellow); along the floor and the ceiling the rings meet their reflections and the pressure is highest and lowest there. Right: the speed of the gas, up to 0.14 m/s: the same rings as bands of speed, twice as many because the gas moves forwards in a crest and backwards in a trough, strongest at the floor around x = 33 cm and 45 cm" width="800" height="257">

**A tone burst in a closed box (step 33, stages AS1 and AS2).**
`sound_burst_box.toml` is an ideal gas with the molar mass of air at rest
in a closed box 1 m × 0.6 m, at 300 K and 101 325 Pa. A strip of the left
wall (a Gaussian of width 3 cm around y = 20 cm) moves gas in and out
like a loudspeaker membrane: a burst at 1.5 kHz with a Gaussian envelope,
at most ±0.5 m/s, no net mass. The incompressible solver and the low-Mach
form refuse this case, because a flow through the only open boundary of a
box has nowhere to go (BC014). `[energy] density = "compressible"` makes
the density follow the local pressure, ρ = (p_op + p) M/(R T), and gives
the pressure equation the storage and the convection of the density
(Karki & Patankar 1989; Demirdžić, Lilek & Perić 1993). The gas then
stores the flow, and the pressure equation carries it away as sound: rings
of −67 to +53 Pa leave the membrane, are mirrored by the floor and the
ceiling and have run 0.4 m into the box after 2.2 ms. The gas warms where
a wave compresses it (the total energy of stage AS2, [gallery
397e](#all-speed-total-energy)), so the waves travel at the isentropic
speed of sound √(γ R T/M) = 347.2 m/s. The wave length is 0.231 m (37
cells) and the time step an acoustic Courant number of 0.28; the run
takes 40 s on one core, and the mass account of the run closes to
7 × 10⁻¹² kg.

<img src="../figures/gallery/sound_pulse_tube.png" alt="Left: the pressure above the operating pressure along a closed tube of 1 m. A grey dashed Gaussian pulse of 100 Pa stands in the middle at the start; after 0.84 ms two pulses of 50 Pa stand at x = 0.21 m and 0.79 m, the computed values (red dots, 400 cells) on the exact black curve. Right: the velocity of the gas after 0.84 ms: −0.122 m/s in the pulse that runs to the left and +0.122 m/s in the one that runs to the right, zero between them, blue dots on the exact black curve" width="800" height="240">

**A pulse on the exact solution (check V1).**
`sound_pulse_tube.toml` starts a pressure pulse of 100 Pa in the middle
of a closed tube. It splits into two pulses of 50 Pa that run apart at
the speed of sound, the solution of d'Alembert (`[analytic] type =
"sound-pulse"`), and the gas in each moves at u = ±p′/(ρ a). After
0.84 ms the pulses stand at 0.5 ± 0.2916 m: the relative L2 error of the
velocity is 1.0 × 10⁻³ on 400 cells with Δt = 2 µs, the peaks are
49.97 Pa, and with Δt and Δx halved together the error falls at second
order (1.99; BDF2, central differences). A time step ten times larger (an
acoustic Courant number of 2.8, with eight outer iterations per step)
stays stable and damps the waves (the peaks are 47.0 Pa), which the run
lists as a limitation (CMP010). `compressible_tube_filling.toml` fills a
tube closed at the far end at 1 m/s: the pressure rises by the exact
e^(γ u t/L) (1.15025 after 10 ms, gallery 397e).
`cavity_re100_compressible.toml` is the low-Mach limit: at Mach 0.003 the
lid-driven cavity gives the flow of the low-Mach form of [gallery
195](#variable-density) to 4 × 10⁻⁷ of the lid velocity in the same 446
iterations, and the closed cavity keeps its mass.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/sound_burst_box.toml --out output/burst
target/release/foehn flow examples/cases/flow/sound_pulse_tube.toml --out output/pulse
target/release/foehn flow examples/cases/flow/compressible_tube_filling.toml --out output/filling
target/release/foehn flow examples/cases/flow/cavity_re100_compressible.toml --out output/cavity
pip install matplotlib h5py numpy
python3 -m tools.plot.sound_waves docs/figures/gallery output/burst output/pulse
```

---

<a id="all-speed-coupled"></a>
## 397d. A gas creeping through a gap from 2 bar to 1 bar: the all-speed form with the coupled algorithm

<img src="../figures/gallery/gas_film_gap.png" alt="Top: the speed of a gas in a gap 1 mm high and 100 mm long, drawn stretched in height, with 2 bar at the left end and 1 bar at the right end: zero at both walls (blue), fastest in the middle, and the middle grows from 0.75 m/s at the inlet (green) to 1.5 m/s at the outlet (dark red). Bottom left: the pressure along the gap from 2 bar to 1 bar: the computed values of the all-speed form (red dots) lie on the exact curve whose square falls linearly (black), bulging above the straight dashed line of the low-Mach form by up to 0.08 bar. Bottom right: the velocity across the gap 10, 50 and 90 mm from the inlet, three parabolas with their largest values 0.78, 0.95 and 1.31 m/s, the computed dots on the exact black curves" width="800" height="400">

**A gas film (step 33, stage AS1b, check V6b).**
`gas_film_gap.toml` is an ideal gas with the molar mass of air between
two walls at 300 K, 1 mm apart and 100 mm long, with 2 bar at the inlet
and 1 bar at the outlet. It is a model gas with a viscosity of 0.125 Pa s,
so that the flow is creeping (Reynolds number 0.01, Mach number 0.004),
and the Prandtl number of air. The gas keeps the temperature of the walls
(with the total energy of stage AS2 friction heats it at the walls and
expansion cools it in the middle of the gap; it stays within 10⁻³ K,
[gallery 397e](#all-speed-total-energy)), so its density follows the
pressure and falls to half along the gap: the mass flux is the same at
every station,
and the gas leaves twice as fast as it enters. The pressure does not fall
linearly but as the square root of a straight line, the solution of the
Reynolds equation of a gas film (Reynolds 1886; for a gas Harrison 1913;
the limit without slip of Arkilic, Schmidt & Breuer 1997), and the mass
flow per unit depth is h³ (p₁² − p₂²)/(24 μ R T L).

The low-Mach form cannot give this flow although the Mach number is
0.004: its density follows one pressure for the whole domain, its
pressure falls linearly, and it carries two thirds of the mass flow
(0.66668 here). `[energy] density = "compressible"` takes the local
pressure. With `[solver] algorithm = "coupled"` the continuity row of the
coupled system and the pressure block of its preconditioner carry the
convection of the density (D416), so the steady flow converges in 36
outer iterations on 100 × 16 cells (27 with the global pseudo-time step
before the step per cell of stage AS9a); SIMPLEC needs 385 for the same
solution (the mass flows agree to 3 × 10⁻¹⁰ with both converged to
10⁻¹¹). On three meshes up to 400 × 64 cells the mass flow has the
observed order 2.02; on N cells across the gap it is 1 + 2/N² times the
exact value (the parabola on a uniform mesh), and the extrapolated value
is within 3 × 10⁻⁵ of the film solution. Away from the ends the pressure
is within 1 Pa of the square-root law. Within about one gap height of the
outlet the flow adjusts to the outlet condition (one pressure, no
velocity gradient), which the film solution does not satisfy because the
gas still speeds up there; the velocity differs by 1 to 2 % in that layer
on every mesh, so the error norms of the whole field stop falling at
10⁻³.

One limit shows on real gaps: air in a gap of 10 µm over 20 mm needs
cells several hundred times longer than high, and on such a mesh the
pressure solve of the all-speed form (BiCGStab with the multigrid of the
symmetric part) does not converge yet; the run stops with CMP003. The
model gas keeps the cells at 16 to 1.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/gas_film_gap.toml --out output/gap
target/release/foehn flow examples/cases/flow/gas_film_gap.toml --out output/gap_low_mach \
    --set 'energy.density="variable"' --set 'verification.levels=[0]' \
    --set verification.max_error=1.0
pip install matplotlib h5py numpy
python3 -m tools.plot.gas_film docs/figures/gallery output/gap output/gap_low_mach
```

---

<a id="all-speed-total-energy"></a>
## 397e. Compression heats a gas: sound at its true speed, a tube pumped up and the work of a lid (the total energy)

<img src="../figures/gallery/compression_heat.png" alt="Left: the temperature in the closed box of the tone burst of gallery 397c after 2.2 ms, as the difference to the 300 K of the start, from −57 mK (blue) to +45 mK (red): the same rings as the pressure, warm in the crests and cold in the troughs, the right third of the box still at 300 K (yellow). Middle: the temperature along the tube of the sound pulse after 0.84 ms: two bumps of +42 mK at x = 0.21 m and 0.79 m, where the two pulses of 50 Pa stand, and a dip of −85 mK in the middle, where the pulse started; the computed red dots lie on the black curve of the isentrope of each gas particle. Right: the temperature along a tube of 100 mm that was filled through its left end for 10 ms: it rises from 300 K at the inlet to 312.2 K at x = 9.5 mm, a dashed line that separates the gas that entered from the gas of the start, and stays at 312.2 K to the closed end; the computed dots on 40 cells follow the exact black curve and round its corner" width="800" height="200">

**The total energy (step 33, stage AS2, D415).** With `[energy] density =
"compressible"` the energy equation is that of the specific total energy
E = h − p/ρ + ½|u|² in conservative form. What the pressure does to the
gas, the kinetic energy and the work of friction are terms of one
balance, and the sum over the cells changes only by what crosses the
boundaries. Nothing has to be switched on; `pressure_work` and
`viscous_heating` belong to the low-Mach form.

**Sound warms the gas (left and middle).** The tone burst of [gallery
397c](#all-speed-compressible) is 45 mK warmer than the gas at rest in
its crests and 57 mK colder in its troughs, T′ = T (γ − 1)/γ · p′/p.
Because the compressed gas is warmer, its pressure rises more, and the
waves travel at the isentropic speed of sound √(γ R T/M) = 347.2 m/s
(stage AS1 alone, with a gas that kept its temperature, gave the
isothermal 293.5 m/s). In `sound_pulse_tube.toml` the two pulses of 50 Pa
are 42 mK warm. The pulse of the start was 100 Pa at 300 K, not a state
on the isentrope of the gas around it: when the waves have left, this gas
is back at the pressure level and 85 mK colder, a spot that stays where
it is. Every particle follows its own isentrope, T = T₀ (p/p_start)^((γ −
1)/γ) (the black curve). The tube is closed and its walls pass no heat:
over the 420 steps of the run its total energy changes by 2 × 10⁻¹⁴ J of
0.62 J and its mass by 7 × 10⁻¹³, and with a pulse of 20 kPa, waves of
Mach number 0.06 that steepen, by 4 × 10⁻¹⁵ J (eight outer iterations;
`flow.json`, `density.compressible.total_energy` and
`total_energy_start`).

**A tube pumped up (right).** `compressible_tube_filling.toml` lets gas
at 300 K into a tube 0.1 m long at 1 m/s; the far end is closed. The
energy that enters is the enthalpy of the gas, so the pressure rises as
p/p₀ = e^(γ u t/L): by 15.03 % in 10 ms, computed 1.150254 to 1.150257
against the exact 1.150254, and the mass by 1.10735 against the exact
1.10734 (first-order time scheme). A gas that kept its temperature would
reach only e^(u t/L), 10.5 %. The gas that was in the tube at the start
is compressed along one isentrope to 312.24 K. The gas that entered later
has been compressed less: T(x) = T_in (1 − x/L)^(−(γ − 1)) up to the
contact at x = L (1 − e^(−u t/L)) = 9.5 mm; the first-order convection of
this case rounds the corner there. Without conduction
(`--set materials.gas.conductivity=1e-12`) the total energy of the tube
rises by the enthalpy and kinetic energy the flow carries in,
(h_s + ½u²) ΔM, to 7 × 10⁻¹¹.

**The work of a lid.** In `cavity_re100_compressible.toml` the lid does
3.507 mW of work on the gas, and the heat source of the total energy,
summed over the cavity, is the same 3.507 mW (3 × 10⁻⁶ apart at the
tolerance of the case). It holds the heat of friction and also the
3.5 % of the work that the discretisation takes from the kinetic energy;
a separate dissipation function would not return the second part. At the
steady state this heat leaves through the walls (3.506 mW with the run
converged to 10⁻¹²; the temperature settles more slowly than the flow).
The flow is that of the low-Mach form to 4 × 10⁻⁷ of the lid velocity, as
in stage AS1.

**A gas film.** In the gap of [gallery 397d](#all-speed-coupled) friction
heats the gas at the walls and expansion cools it in the middle, 0.07 W
each; over a cross-section the two cancel (an ideal gas leaves a throttle
as warm as it entered). The model gas has the Prandtl number of air and
stays within 10⁻³ K of the walls, and the heat balance of the run closes
to 10⁻¹⁰ W. With the conductivity of air and the high viscosity of the
model gas (a Prandtl number of 4800) the middle of the gap would be 4.5 K
colder and the mass flow 0.5 % larger.

**Outer iterations.** The pressure and the temperature of a time step
are found one after the other. The pressure equation therefore takes the
isentropic compressibility 1/a² (it expects the gas to warm), and the
temperature is moved along the isentrope after every pressure correction
before the energy equation is solved. Three outer iterations per step are
then enough below an acoustic Courant number of one (the sound pulse: the
same error as with ten). Above it more are needed for the mass account of
a step: the filling tube at 1.4 takes twelve (5 × 10⁻⁹ of the inflow;
8 × 10⁻⁸ with eight, 7 × 10⁻⁵ with three). One outer iteration is not
enough: the sound pulse then diverges (CMP003).

Not in this stage: shock tubes (they need the limiters and the shock
flux of stages AS3 and AS3b, [gallery 397h](#all-speed-shock-flux)), and
the rows of the total energy in the first-law table of a time step
(stage AS4).

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/sound_burst_box.toml --out output/burst
target/release/foehn flow examples/cases/flow/sound_pulse_tube.toml --out output/pulse
target/release/foehn flow examples/cases/flow/compressible_tube_filling.toml --out output/filling
target/release/foehn flow examples/cases/flow/cavity_re100_compressible.toml --out output/cavity
target/release/foehn flow examples/cases/flow/sound_pulse_tube.toml --out output/pulse_strong \
    --set analytic.amplitude=20000.0 --set solver.outer_iterations=8
pip install matplotlib h5py numpy
python3 -m tools.plot.compression_heat docs/figures/gallery output/burst output/pulse output/filling
```

---

<a id="all-speed-boundaries"></a>
## 397g. A nozzle with a normal shock: total conditions at the inlet, a supersonic outlet, and open ends that let sound out

<img src="../figures/gallery/nozzle_shock_fields.png" alt="Three pictures of a plane converging-diverging nozzle, 300 mm long, drawn mirrored at its axis and stretched in height, the flow from left to right. Top, the Mach number: dark blue (0.1) at the inlet, light blue towards the throat at x = 150 mm, green at the throat (Mach 1), yellow, orange and red in the diverging part up to Mach 2.04 at x = 210 mm, where the colour jumps along a straight vertical line to blue (Mach 0.5), followed by three thin stripes and dark blue to the outlet. Middle, the pressure over the total pressure of the inlet: red (0.99) at the inlet, falling through orange and yellow to green at the throat (0.52) and to dark blue (0.12) in front of the shock, then a jump to yellow (0.6) with thin stripes and a slow rise to orange (0.68) at the outlet. Bottom, the temperature: red (300 K) at the inlet, yellow to orange at the throat (250 K), blue (165 K) in front of the shock, red again behind it (290 K and more)" width="800" height="517">

<img src="../figures/gallery/nozzle_shock_profiles.png" alt="Left: the Mach number along the nozzle against x over the length unit l from 0 to 3, the exact curves in black and the computed cells as dots for four runs. All share one curve from 0.1 at the inlet through 1 at x = 1.5 l. The purple dots of the run with a supersonic outlet follow it up to 3.34 at the outlet. With a back pressure of 0.5 (red), 0.68 (blue) and 0.85 (green) of the total pressure the curve drops vertically to about 0.55 at x = 2.34, 2.10 and 1.89 l and falls on to 0.2, 0.14 and 0.11; the dots follow, with one or two dots on the drop and a few dots below the curve just behind it. Middle: the pressure over the total pressure, the same four runs: one falling curve from 0.99 to 0.016 at the outlet for the supersonic run, and for the others a vertical jump at the shock up to a branch that rises to the back pressure; the first dot behind each jump lies above the black curve. Right: the position of the shock against the back pressure, a black curve falling from 3.0 l at a back pressure of 0.21 to the throat at 0.99, with the three computed shocks as coloured dots on it" width="800" height="277">

<img src="../figures/gallery/sound_pulse_open_tube.png" alt="The pressure along a tube of 1 m, 2.2 ms after a pulse of 100 Pa was released in its middle (dashed grey bell for scale). Blue, with the pressure fixed at both ends: two bells of minus 50 Pa at x = 0.26 m and 0.74 m, the two halves of the pulse on their way back with the opposite sign. Red, with non-reflecting ends: a nearly flat line at zero with two bumps of about 1 Pa at the same places" width="800" height="349">

**The boundaries of a compressible flow (step 33, stage AS3, D419).**
With `[energy] density = "compressible"` an inlet can hold the total
state of the gas (`total_pressure` with `total_temperature`) or a mass
flow, an outlet stops imposing its pressure where the gas leaves
supersonic, and an open end can let pressure waves out
(`non_reflecting`). Above a Mach number of 0.9 the density of a face is
taken from the upwind side.

**The nozzle (top and middle picture).** `nozzle_shock.toml` is the
converging-diverging nozzle of the textbooks (Anderson 1995), the area
A/A* = 1 + 2.2 (x/l − 1.5)², plane and so slender that the flow is the
quasi-one-dimensional one, on one row of 120 cells. Air enters from rest
at 101 325 Pa and 300 K and leaves against 0.6784 of the total pressure.
The exact flow is sonic at the throat, supersonic up to a normal shock
at x = 2.099 l (Mach 2.07 in front of it), and subsonic to the outlet;
the shock costs 31.2 % of the total pressure. Computed, steady, in 391
outer iterations and 0.3 s:

| | exact | computed |
|---|---|---|
| mass flow (the choked one) | 1.182076 g/s | 3.1 × 10⁻⁵ below |
| shock position | 2.099 l | 2.107 l (a third of a cell behind) |
| total pressure behind the shock | 0.6882 p₀ | 0.6879 p₀ |
| pressure in front of the shock | isentropic | within 1.4 × 10⁻³ |
| pressure behind the shock | | within 3 × 10⁻⁴ |
| total enthalpy | c_p T₀ everywhere | within 2 × 10⁻⁴ |

(The last three rows leave out four cells in front of the shock and
twelve behind it, see below.) A lower back pressure moves the shock down
the diverging part and makes it stronger, a higher one moves it to the
throat (right panel): at 0.5 p₀ it stands at 2.348 l (exact 2.340, Mach
2.46), at 0.85 p₀ at 1.897 l (exact 1.889, Mach 1.70), and nine back
pressures from 0.5 to 0.98 p₀ all give the shock within 0.009 l of the
exact place. The mass flow does not notice the back pressure (the three
runs differ by 4 × 10⁻⁶): the throat is sonic. `nozzle_plane.toml` is the same nozzle with
16 cells across (the pictures on top): the shock is a straight line at
2.104 l and the mass flow 4 × 10⁻⁵ below the choked one.

**A supersonic outlet.** Below a back pressure of 0.21 p₀ no shock fits
into the nozzle and the gas leaves supersonic. A pressure given at such
an outlet cannot act upstream: the faces take their pressure from the
cells, and the run says so in its limitations (CMP006: "the outflow
through 1 of the 1 faces of `outlet` is supersonic"). Back pressures of
0.05 and 0.1 p₀ give the same flow to 10⁻⁸; the last cell is at Mach
3.359 (exact 3.344) and 0.01640 p₀ (exact 0.01640).

**What the shock looks like.** The shock takes three cells. The cells
next to it ring: the pressure of the first cell behind it is 15 % too
high, and the ringing is gone after eight cells (the dots next to the
jumps in the middle picture, the stripes in the fields). The
pressure-based flux of this stage has no sensor for a shock; the hybrid
flux ([gallery 397h](#all-speed-shock-flux)) is for that. The limiters of the velocity gradients
(`[solver.momentum] limiter`) halve the overshoot at most. The density of
the faces above Mach 0.9 comes from the upwind cell with a limited linear
reconstruction (`[compressible] limiter`, default `"venkatakrishnan"`);
`flow.json` counts those faces (27 of 119 here) and the ones the limiter
held back (1, at the shock), and the run lists it (CMP004). With
first-order convection of the momentum the mass flow is 0.88 %, 0.44 %
and 0.22 % too high on 120, 240 and 480 cells; the default second-order
scheme gives the 3 × 10⁻⁵ above on 120.

**A mass-flow inlet.** `compressible_tube_mass_inflow.toml` fills a
closed tube with 7.3537 mg/s. The inlet holds the mass flux and takes the
density of the local pressure, so its velocity falls as the pressure
rises. The mass grows by ṁ t (computed to 10⁻¹⁰) and the pressure
linearly, p = p₀ + γ (R/M) T ṁ t/V: 115 507.5 Pa after 10 ms against the
exact 115 508.6 Pa. (A velocity inlet lets the mass flow grow with the
pressure: the exponential law of [gallery 397e](#all-speed-total-energy).)

**Open ends (bottom picture).** A fixed pressure at an open end sends
every sound wave back with the opposite sign. In
`sound_pulse_open_tube.toml` the two halves of a pulse of 100 Pa reach
the ends of a tube after 1.44 ms. With `non_reflecting = true` the
pressure of the boundary follows the wave that arrives and is pulled
back to the given value over the time a wave needs for
`relaxation_length` (default: the largest extent of the domain, 1 m
here): 2.4 % of the pulse comes back. A shorter length holds the
pressure closer and reflects more (3.9 % with 0.3 m, 10.6 % with 0.1 m).
Without the key the halves come back whole, −49.9 Pa of 50 Pa, and the
run lists both ends (CMP007). The mass account of every step closes to
2 × 10⁻⁹ while the waves pass the boundaries.

**More.** `[time] max_acoustic_cfl` bounds the adaptive time step by the
Courant number of the sound speed (0.5 on the pulse tube: steps up to
3.6 × 10⁻⁶ s). `fields.vtkhdf` holds six more fields with the all-speed
form: `mach`, `sound_speed`, `compressibility`, `total_energy`,
`total_enthalpy` and `entropy`.

Not in this stage: the shock flux and the shock tubes ([gallery
397h](#all-speed-shock-flux)), turbulence with the all-speed form and the
transonic diffuser (stage AS8), plenum and far-field boundaries. What does not run yet is listed
in [recipe 397g](../recipes/energy.md#all-speed-boundaries).

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/nozzle_plane.toml --out output/nozzle_plane
target/release/foehn flow examples/cases/flow/nozzle_shock.toml --out output/nozzle_shock
target/release/foehn flow examples/cases/flow/nozzle_shock.toml --out output/nozzle_50 \
    --set boundary.outlet.pressure=50662.5
target/release/foehn flow examples/cases/flow/nozzle_shock.toml --out output/nozzle_85 \
    --set boundary.outlet.pressure=86126.25
target/release/foehn flow examples/cases/flow/nozzle_shock.toml --out output/nozzle_10 \
    --set boundary.outlet.pressure=10132.5
target/release/foehn flow examples/cases/flow/compressible_tube_mass_inflow.toml --out output/mass_inflow
target/release/foehn flow examples/cases/flow/sound_pulse_open_tube.toml --out output/open_tube
target/release/foehn flow examples/cases/flow/sound_pulse_open_tube.toml --out output/open_tube_fixed \
    --set boundary.xmin.non_reflecting=false --set boundary.xmax.non_reflecting=false
pip install matplotlib h5py numpy
python3 -m tools.plot.nozzle_shock docs/figures/gallery output/nozzle_plane output/nozzle_50 \
    output/nozzle_shock output/nozzle_85 output/nozzle_10
python3 -m tools.plot.open_tube docs/figures/gallery output/open_tube output/open_tube_fixed
```

---

<a id="all-speed-shock-flux"></a>
## 397h. Shocks without ringing: the hybrid flux in a nozzle and in four shock tubes

<img src="../figures/gallery/shock_flux_fields.png" alt="Three pictures of a plane converging-diverging nozzle, 300 mm long, drawn mirrored at its axis and stretched in height, the flow from left to right, computed with the hybrid flux. Top, the Mach number: dark blue at the inlet, light blue and green towards the throat at x = 150 mm, yellow, orange and red in the diverging part up to Mach 2 at x = 208 mm, where the colour changes along a straight vertical line within three columns of cells to light blue and then to dark blue towards the outlet, without stripes. Middle, the share of the shock flux: blue (zero) everywhere but for a red band (one) three cells wide along the shock, from wall to wall. Bottom, the pressure over the total pressure of the inlet: red at the inlet, falling through orange, yellow and green at the throat to dark blue in front of the shock, then a jump to yellow and a slow rise to orange at the outlet" width="800" height="517">

<img src="../figures/gallery/shock_flux_nozzle.png" alt="Three plots of the pressure over the total pressure of the inlet against x over the length unit l around the normal shock of the one-row nozzle, for back pressures of 0.50, 0.68 and 0.95 of the total pressure (Mach 2.46, 2.07 and 1.40 in front of the shock). Black: the exact curve, falling to the shock, a vertical jump, and a rising branch behind it. Red dots, the pressure-based flux: on the curve in front of the shock, two dots on the jump, then two dots well above the curve (0.52 against 0.45 in the first plot) and two slightly below it before they settle on the curve. Blue dots, the hybrid flux: they leave the curve two cells in front of the shock, cross the jump in three cells and join the curve behind it without rising above it" width="800" height="245">

<img src="../figures/gallery/shock_tubes.png" alt="Twelve plots in four columns, one column per shock tube (Sod, Lax, two rarefactions, a pressure ratio of 30), and three rows: density, velocity and pressure along the tube of 1 m at the end of the run. Black lines: the exact solutions, each with a smooth ramp (the rarefaction), flat parts, and vertical jumps at the contact surface and at the shock near x = 0.85 m (0.73 m in the last column); the third column has two ramps and no jump. Blue lines, the hybrid flux, lie on the black ones, with rounded corners at the ends of the ramps and jumps a few cells wide. Red lines, the pressure-based flux, are the same but for a thin spike at each shock that rises a third of the jump above the level behind the shock" width="800" height="391">

**The hybrid flux (step 33, stage AS3b, D414).** The pressure-based
flux of the all-speed form has nothing that knows a shock: the cells
behind one ring ([gallery 397g](#all-speed-boundaries)).
`[compressible] flux = "hybrid"` adds, in the cells of a shock only, the
dissipative part of a central scheme (Kurganov & Tadmor 2000) to the
fluxes of mass, momentum and total energy: one coefficient per face for
all three, so mass, momentum and energy stay conserved. A sensor marks
the cells: the pressure switch of Jameson, Schmidt & Turkel (1981), a
normalised second difference of the pressure, times a gate that opens
where the gas is compressed. Everywhere else, and in every run without a
shock, the flux is the pressure-based one bit for bit (the lid cavity at
Mach 0.003 of [gallery 397c](#all-speed-compressible) gives the same
numbers to the last digit with the key set).

**The nozzle (top and middle picture).** The nozzle of gallery 397g,
`nozzle_shock.toml` on one row of 120 cells, with both fluxes against the
exact quasi-one-dimensional flow:

| Back pressure / p₀ | Mach in front | Overshoot behind the shock, pressure-based | hybrid | Shock from its exact place, pressure-based | hybrid | Iterations |
|---|---|---|---|---|---|---|
| 0.5 | 2.46 | 21.9 % of the jump | 2.5 % | +0.35 cells | +0.20 | 409, 456 |
| 0.6784 | 2.07 | 19.8 % | 1.3 % | +0.29 | +0.05 | 391, 416 |
| 0.85 | 1.70 | 17.2 % | 0.8 % | +0.32 | +0.08 | 472, 427 |
| 0.95 | 1.40 | 15.4 % | 0.9 % | +0.33 | −0.16 | 673, 616 |

The price is two cells: the pressure leaves the exact curve two cells in
front of the shock (blue dots in the middle picture). The mass flow is
the same with both fluxes to 6 × 10⁻⁶. The run says where
the flux acted: the field `flux_blending` (0 to 1; the red band in the
second panel on top, `nozzle_plane.toml` with the key set: 90 of 5564
faces), and a line in its limitations, "CMP008 the shock flux of the
hybrid form acted on 8 of the 119 interior faces at the end of the run
(6.7 %; at most 12 during the run): the fluxes of mass, momentum and
total energy are first order there".

**Four shock tubes (bottom picture, check V2).** A tube of 1 m and 400
cells holds two states of an ideal gas; at t = 0 the wall between them
is gone. `[analytic] type = "shock-tube"` is the exact solution of this
Riemann problem (Toro 2009): the run starts from it and is compared with
it at the end.

| Case | The two states | Mean error of density, velocity, pressure | Shock from its exact place | Overshoot behind the shock |
|---|---|---|---|---|
| `shock_tube_sod.toml` | Sod (1978): pressure ratio 10, at rest | 0.26 %, 0.50 %, 0.20 % | +0.02 cells (pressure-based −0.54) | 1.7 % of the jump (34 %) |
| `shock_tube_lax.toml` | Lax (1954): the hot gas on the left moves at 205 m/s | 1.35 %, 0.27 %, 0.29 % | +0.01 (−0.46) | 6.5 % (27 %) |
| `shock_tube_two_rarefactions.toml` | one gas moving apart at Mach 0.845 to either side | 0.35 %, 0.50 %, 0.35 % | no shock | – |
| `shock_tube_strong.toml` | pressure ratio 30 at one temperature, a shock of Mach 2.2 | 0.25 %, 0.66 %, 0.16 % | +0.06 (−0.24) | 6.2 % (28 %) |

(Errors over the largest density, sound speed and pressure of the two
states.) The mean errors belong to the contact surface, which both
fluxes spread over five to eight cells, and to the corners of the
rarefactions; the pressure-based flux has the same ones. What the hybrid
flux changes is the shock: it stands where the exact one does, and the
spike behind it is gone. Every time step is converged: the closed Sod
tube keeps its mass to 3 × 10⁻¹⁰ and its total energy to 5 × 10⁻¹⁰ J of
1.9 J over 680 steps, and the mass account of every step of the four
tubes closes to 3 × 10⁻⁹. The flux acts on 9 to 11 of the 399 faces.

**What a shock costs.** A time step with a shock needs outer iterations
until it has converged: a tolerance and up to 25 of them. The three
iterations of the smooth cases of stages AS1 and AS2 are not enough
here: the mass account of the steps of the Sod tube then stays open at
3 × 10⁻⁴ and the run fails (BAL001). The tubes carry a momentum
relaxation of 0.7 (0.5 at the pressure ratio of 30) and take 22 to 30
iterations per step with it (7 to 27 s per tube). That relaxation was
the cure for a defect that stage AS4c found and fixed ([gallery
397k](#all-speed-vessel)); since then the tubes converge without it in
13 to 17 iterations per step, with the same errors.

**Where it ends.** The tubes are moderate ones. Two rarefactions that
leave nearly a vacuum between them (Toro's test 2, Mach 2.7 apart; Mach
1.27 fails too), a pressure ratio of 100 000 (his test 3) and a ratio of
100 at one temperature stop in their first steps with a negative
pressure (CMP003). Behind the shocks of the Lax tube and of the ratio 30
some 6 % of the jump are left as an overshoot. The supersonic wedge
(check V5) needs a supersonic inflow: [gallery
397i](#all-speed-supersonic-inflow).
`"pressure-based"` stays the default; more in [recipe
397h](../recipes/energy.md#all-speed-shock-flux).

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/nozzle_plane.toml --out output/plane_hybrid \
    --set compressible.flux=hybrid
for p in 50662.5 68738.88 96258.75; do
  target/release/foehn flow examples/cases/flow/nozzle_shock.toml --out output/nozzle_$p \
      --set boundary.outlet.pressure=$p
  target/release/foehn flow examples/cases/flow/nozzle_shock.toml --out output/nozzle_hybrid_$p \
      --set boundary.outlet.pressure=$p --set compressible.flux=hybrid
done
for t in sod lax two_rarefactions strong; do
  target/release/foehn flow examples/cases/flow/shock_tube_$t.toml --out output/tube_$t
  target/release/foehn flow examples/cases/flow/shock_tube_$t.toml --out output/tube_${t}_pb \
      --set compressible.flux=pressure-based
done
pip install matplotlib h5py numpy
python3 -m tools.plot.shock_tube_exact output/tube_sod output/tube_lax \
    output/tube_two_rarefactions output/tube_strong
python3 -m tools.plot.shock_flux docs/figures/gallery --plane output/plane_hybrid \
    --nozzle output/nozzle_50662.5 output/nozzle_hybrid_50662.5 \
        output/nozzle_68738.88 output/nozzle_hybrid_68738.88 \
        output/nozzle_96258.75 output/nozzle_hybrid_96258.75 \
    --tubes output/tube_sod_pb output/tube_sod output/tube_lax_pb output/tube_lax \
        output/tube_two_rarefactions_pb output/tube_two_rarefactions \
        output/tube_strong_pb output/tube_strong
```

---

<a id="all-speed-supersonic-inflow"></a>
## 397i. A wedge and an expansion corner at Mach 2: the supersonic inflow against the oblique shock and the Prandtl–Meyer fan

<img src="../figures/gallery/wedge_fields.png" alt="Four panels of air at Mach 2 flowing from the left along a wall that turns upwards by 10 degrees at x = 0.5 m, in a channel 1.5 m long and 1 m high. Top left, the Mach number: red (2.0) in front of a straight band that runs from the corner up to the right at 39 degrees, dark blue (1.64) between the band and the wedge, with a thin light blue line of cells along the wedge surface; a dashed black line, the exact shock, lies in the middle of the band. Top right, the pressure over that of the inflow: blue (1.0) in front of the same band, dark red (1.7) behind it. Bottom left, the share of the shock flux: blue (zero) everywhere but for a band three to four cells wide along the shock, coloured from light blue to red (0.2 to 1). Bottom right, a plot of the pressure against the height y at x = 1.4 m: the exact curve is a step from 1.0 to 1.71 at y = 0.74 m; the blue dots of the hybrid flux cross the step in five cells and rise to 1.77 before they settle on 1.71; the red dots of the pressure-based flux rise to 1.94 and swing three times around 1.71" width="800" height="491">

<img src="../figures/gallery/expansion_fields.png" alt="Two panels of air at Mach 2 flowing from the left along a wall that turns downwards by 10 degrees at x = 0.5 m. Left, the Mach number: dark blue (2.0) in the upper left part, then a fan of coloured bands that opens from the corner to the right, through light blue, green and yellow to orange (2.38) along the turned wall, with a small dark red spot (2.5) right behind the corner; two dashed black lines from the corner, at 30 and at 14.8 degrees, mark the first and the last ray of the exact fan, and the colours change between them and a little outside. Right, the pressure over that of the inflow: red (1.0) above the fan, falling through orange, yellow and green inside it to blue (0.55) along the turned wall, with slightly darker and lighter blue stripes parallel to the wall" width="800" height="337">

<img src="../figures/gallery/wedge_profiles.png" alt="Two plots. Left, the pressure over that of the inflow against the height y at x = 1.4 m of the expansion corner: the exact curve is 0.548 up to y = 0.24 m, rises in a straight ramp to 1.0 at y = 0.52 m and stays there; the blue dots follow the ramp, round its upper corner between 0.5 and 0.65 m, undershoot to 0.51 at the lower corner and swing between 0.51 and 0.57 below it. Right, the pressure along the flow of both cases with the exact curves in black: the wedge at y = 0.4 m, a step from 1.0 to 1.71 at x = 0.99 m that the blue dots cross in six cells with one overshoot to 1.76; the expansion corner at y = 0.1 m, a curved fall from 1.0 at x = 0.67 m to 0.548 at 0.88 m, which the red dots begin earlier, at 0.55 m, and finish later, near 1.0 m, before they dip to 0.50 and come back to 0.56 at the outlet" width="800" height="320">

**A supersonic inflow (step 33, stage AS3c).** Gas that enters faster
than sound brings everything with it: no wave runs back to the inlet, so
the boundary must give velocity, temperature and pressure. A
`velocity-inlet` of the all-speed form takes the third one as `pressure`:

```toml
[boundary.inlet]
type = "velocity-inlet"
velocity = [694.4015, 0.0, 0.0]   # Mach 2 at 300 K
pressure = 101325.0               # the static pressure of the stream
[boundary.inlet.energy]
temperature = 300.0
```

The run computes the Mach number of the inflow normal to every face of
such an inlet. Below Mach 1 on any face it stops (CMP011, with the
number of faces and the lowest Mach number): a subsonic inflow takes its
pressure from the domain, and a given one would contradict it. Without
`pressure` a velocity inlet is the subsonic one it always was; if its
inflow is supersonic, the run lists it (CMP012). On the wedge below such
an inlet let the pressure of the inflow drift to twice the intended one.

**The wedge (top picture, check V5).** `wedge_mach2.toml`: air at Mach
2, 300 K and 101 325 Pa meets a wedge of 10° on 90 × 60 cells. The exact
flow is a straight shock at 39.31° from the corner with a uniform state
behind it (Anderson 2003; NACA Report 1135):

| | exact | hybrid flux | pressure-based flux |
|---|---|---|---|
| Pressure behind the shock / inflow | 1.7065 | 1.7062 | 1.7019 |
| Mach number behind the shock | 1.6406 | 1.6403 | 1.6424 |
| Flow angle behind the shock | 10° | 9.999° | 9.944° |
| Shock from its exact place, across and along the flow | – | +0.02 and +0.35 cells | −0.69 and +0.83 cells |
| Largest pressure above the exact one, of the jump | – | 9.3 % | 32.2 % |
| Outer iterations, run time | – | 595, 11 s | 426, 7.5 s |

The force on the wedge is the pressure rise on its surface, the wave
drag: 127.0 N and −722.5 N per 10 mm of depth against the exact 126.2 N
and −715.9 N (+0.6 % and +0.9 %). The mass flow is the given
8.170 kg/s and leaves to 3 × 10⁻⁹.

**A weak oblique shock and the blending.** This shock is weak (Mach 1.27
normal to it) and lies across the mesh, so the shock flux of [gallery
397h](#all-speed-shock-flux) acts with a share between 0.2 and 1 (bottom
left), and the share and the shock drive each other in a cycle: the
residual stays at 10⁻³. The run notices that it has stopped converging
(200 iterations without progress while the marked faces stay largely the
same), holds the share as it stands and converges with it; it says so in
its limitations: "CMP008 the shock flux of the hybrid form acted on 978
of the 10650 interior faces at the end of the run (9.2 %; at most 994
during the run) … its blending factor is held since outer iteration
286". A tenth of the jump stays as an overshoot, against 1 to 2.5 %
behind the normal shocks of the nozzle; the pressure-based flux leaves a
third.

**The expansion corner (middle and bottom picture, check V5).**
`expansion_corner_mach2.toml`: the same stream past a corner that turns
away by 10°. The exact flow is the fan of Prandtl and Meyer: straight
rays from the corner between 30° and 14.79°, each with its own state,
and a uniform flow along the wall behind them. An expansion has no
shock, so the case runs with the default flux.

| | exact | run |
|---|---|---|
| Pressure behind the fan / inflow | 0.5480 | 0.5421 (−1.1 %) |
| Mach number behind the fan | 2.3848 | 2.3910 |
| Flow angle behind the fan | −10° | −10.18° |
| Force on the wall | 80.75 N, 458.0 N | +1.1 %, +1.2 % |
| Outer iterations, run time | – | 317, 5 s |

**What the pictures also show.** At 60 cells across, the fan is wider
than the exact one: its first ray is rounded over about seven cells, and
behind the last ray the pressure waves between 0.509 and 0.569 of the
inflow pressure around the exact 0.548, in stripes that start at the
corner cell (Mach 2.53 there against 2.38). On 120 × 80 cells the
pressure behind the fan is 0.5434. Behind the corner of the wedge one
row of cells at the wall keeps Mach 1.72 instead of 1.64, and faint
streaks run behind the shock. These are limits of the scheme at this
mesh, listed with the feature.

**The pressure solve.** Where the flow is supersonic the multigrid of
the pressure equation does not fit its matrix. Until stage AS4b both
cases set `[solver.pressure] preconditioner = "jacobi"` and `max_iter =
300` by hand; since stage AS5 the solver chooses Jacobi itself and lets
a solve go on past its limit ([gallery 397n](#all-speed-own-pressure-solves)).
A pressure solve that has not converged even then is counted
(`flow.json` `pressure_solves_at_limit`), and a run that fails after
such solves says so in its error. More in [recipe
397i](../recipes/energy.md#all-speed-supersonic-inflow).

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/wedge_mach2.toml --out output/wedge
target/release/foehn flow examples/cases/flow/wedge_mach2.toml --out output/wedge_pb \
    --set compressible.flux=pressure-based
target/release/foehn flow examples/cases/flow/expansion_corner_mach2.toml --out output/expansion
pip install matplotlib h5py numpy
python3 -m tools.plot.wedge_exact output/wedge output/wedge_pb output/expansion
python3 -m tools.plot.wedge_flow docs/figures/gallery output/wedge output/wedge_pb output/expansion
```

---

<a id="all-speed-moving-mesh"></a>
## 397j. Pistons in a gas: a shock, an expansion wave and a closed cylinder on a moving mesh, with the work of the piston in the first law

<img src="../figures/gallery/piston_waves.png" alt="Four maps over the place x along a tube (horizontal) and the time (vertical, upwards). Top row, a piston pushed into the gas at 200 m/s: a grey triangle on the left, bounded by a straight line from x = 0 at the start to 0.28 m after 1.4 ms, is where the piston has been. Top left, the pressure over that of the start: dark red (2.13) in a wedge between the piston line and a second, flatter straight line that reaches 0.68 m after 1.4 ms, blue (1.0) to the right of it; a dashed black line, the exact path of the shock, lies exactly on the sharp border of the two colours. Top right, the temperature: orange-red (377 K) in the same wedge, blue (300 K) outside, and a thin dark red line (390 K) along the piston. Bottom row, a piston pulled away at 150 m/s: the grey area on the left is bounded by a line that leaves x = 0 with a smooth curve and runs straight to −0.27 m after 2 ms. Bottom left, the pressure: red (1.0) on the right, then a fan of colour bands (orange, yellow, green, light blue, dark blue) that opens from the origin, and uniform violet blue (0.53) between the fan and the piston; two dashed black lines mark the first and the last sound wave of the exact fan, and the colours change between them. Bottom right, the velocity of the gas with the same fan: red (zero) on the right, violet blue (−150 m/s) at the piston" width="800" height="537">

<img src="../figures/gallery/piston_profiles.png" alt="Six plots along the tube at the end of the two runs, dots for the 400 cells and a black line for the exact solution. Top row, the pushed piston after 1.4 ms: the pressure is a step from 216 kPa to 101 kPa at x = 0.68 m, which the dots cross in about five cells with one dot at 219 kPa before the step; the velocity is the same step from 200 m/s to zero, with the first dot at the piston at 192 m/s; the temperature is a step from 377 K to 300 K, and the first few dots at the piston rise to 390 K. Bottom row, the pulled piston after 2 ms: pressure, velocity and temperature are flat at 53.8 kPa, −150 m/s and 250.4 K from the piston at −0.27 m to x = 0.24 m, rise in a slightly curved ramp to 101.3 kPa, zero and 300 K at 0.69 m and stay there; the dots lie on the black lines, with rounded corners at both ends of the ramp" width="800" height="434">

<img src="../figures/gallery/piston_cycle.png" alt="Three plots of the closed cylinder. Left, the pressure against the volume over the start volume on logarithmic axes: a straight black line, the isentrope, from 101 kPa at the full volume to 705 kPa at a quarter; red dots for the piston moving in and open blue dots for the piston moving out lie on it. Middle, the distance of p V^gamma from its start value over the time, in units of 0.0001: it rises to 5 at 0.35 s, falls to −1.7 at the top dead centre at 0.5 s, rises to 5.4 at 0.67 s and ends at 0.6. Right, the power over the time: a thick light red curve, the work on the moving wall, rises from zero to 1130 mW at 0.38 s, crosses zero at 0.5 s, falls to −1130 mW at 0.62 s and returns to zero; a dashed black curve, the change of the total energy of the gas, lies exactly on it" width="800" height="256">

**The all-speed form on a deforming mesh (step 33, stage AS4).** The
mesh of stage MS0 moves by a displacement, `[mesh_motion] displacement`;
with `[energy] density = "compressible"` the gas on it now has its local
pressure, stores mass and follows the total energy. Every face sweeps a
volume in every step. What flows through a face is counted relative to
it; the pressure does work on every moving face, and on a wall that
moves with the mesh that work is the work of the wall on the gas. Three
pistons with exact solutions check it.

**A piston pushed in (check V7c).** `compressible_piston_shock.toml`:
the wall at the left end of a tube of 1 m moves into gas at rest
(101 325 Pa, 300 K) at 200 m/s from t = 0. A shock runs ahead of it, and
the gas between piston and shock moves with the piston. The 400 cells
are compressed evenly between the piston and the far wall, so the shock
crosses cells that move. With `flux = "hybrid"`, after 1.4 ms:

| | exact | run |
|---|---|---|
| Shock Mach number, shock speed | 1.4036, 487.34 m/s | shock 0.005 cells from its place (0.6823 m; 0.06 until stage AS4b, with at most 30 outer iterations) |
| Pressure behind the shock | 216.01 kPa | 215.99 kPa |
| Temperature behind the shock | 377.08 K | 376.99 K |
| Velocity of the gas | 200 m/s | 199.98 m/s |
| Largest pressure above the exact one, of the jump | – | 3.0 % |
| Mass of the gas | kept | to 5 × 10⁻⁹ |

**A piston pulled away (check V7d).** `compressible_piston_expansion.toml`:
the same wall moves away from the gas and reaches 150 m/s smoothly in
0.4 ms. The gas expands in a simple wave: every sound wave that leaves
the piston keeps the velocity the piston had then and runs along a
straight line, which gives the exact flow for any path of the piston.
The mesh is stretched by 27 %; the case runs with the default flux (an
expansion has no shock). After 2 ms the mean differences from the exact
wave are 1.3 × 10⁻⁴ of the start pressure, 0.04 m/s and 0.014 K (largest
at the head of the wave: 2.8 × 10⁻³, 0.7 m/s, 0.24 K); the gas at the
piston has 53 830.9 Pa against the exact 53 830.8 Pa, and its entropy
stays within −0.4 and +0.9 J/(kg K) (the shock above adds 26).

**A closed cylinder (bottom picture, check V7b).**
`compressible_piston_adiabatic.toml` is the cylinder of [gallery
296](moving-solids.md#deforming-mesh) with the all-speed form: a piston compresses the gas
to a quarter of its volume in half a second and lets it out again. A
slow compression without heat is isentropic, p V^γ = const:

| | isentrope | 100 steps per period | 200 steps |
|---|---|---|---|
| Pressure at the top dead centre | 705.50 kPa | 705.38 kPa (−1.7 × 10⁻⁴) | −5.0 × 10⁻⁵ |
| Temperature at the top dead centre | 522.21 K | 522.12 K | |
| Pressure after the period | 101.325 kPa | +6 × 10⁻⁵ | |
| Mass | kept | to 10⁻¹² | |

The error falls with the square of the time step (BDF2).

**The first law, with the work of the piston.** The energy equation of
the all-speed form is that of the total energy, so its balance is the
first law of E = Σ V (ρ (h + ½|u|²) − p). Every time step and the run
print it; for the pushed piston, over the run:

```
Energy balance, first law, run of 1.4000E-03 s: domain (total energy, enthalpy + kinetic − p V)

E_in      through the boundaries                            1.654561E-11 J
E_out     through the boundaries                            4.083213E-35 J
E_source  volume sources                                    0.000000E+00 J
E_work    work on the fluid                                 3.785652E-01 J
  xmin work on the moving wall                              3.785652E-01 J
dE/dt     change of the content                             3.785652E-01 J
  enthalpy                                                  3.899573E-01 J
  kinetic energy                                            9.999023E-02 J
  pressure, −p V                                           -1.113823E-01 J
Balance = E_in − E_out + E_source + E_work − dE/dt          3.072342E-09 J
Inside (listed, not summed)
  numerical dissipation, kinetic to heat                    2.143863E-02 J
```

The piston does 0.3786 J on the gas (p u A t = 0.3780 J for the state
behind the shock, plus the start); a quarter of it is kinetic energy of
the gas that now moves. The row at the bottom is what the shock turns
from kinetic energy into heat, 0.0214 J: it stays inside the gas, so it
is listed and not summed. The gas of the pulled piston does 0.0928 J on
its piston, the fall of its total energy to 2 × 10⁻⁹ J, and each step of
the closed cylinder closes to 3 × 10⁻¹⁰ of the work of its piston (right
plot of the bottom picture). The check of every time step (BAL004) is
now on for the all-speed form.

**A uniform stream on a swinging mesh (check V7a).**
`compressible_moving_mesh_free_stream.toml`: gas flows at 100 m/s
through a channel whose inner nodes swing by 3 cm, 2000 times per second,
so that faces move at up to 377 m/s, faster than sound. Velocity,
pressure and temperature stay uniform to 2 × 10⁻¹² m/s, 5 × 10⁻¹⁰ Pa
and 9 × 10⁻¹³ K. This check found a defect of stage MS0 in the low-Mach form
with a variable density (the first outer iteration of a step convected
with the flux relative to a mesh at rest), which is fixed.

**What the pictures also show.** The thin dark line along the pushed
piston in the temperature map, and the first dots of the profiles: the
three cells next to the piston stay 13, 11 and 9 K too warm, and the
first is 8 m/s slower than the piston. The velocity of that piston jumps
at t = 0; the cells next to it move with the gas, nothing is convected
through them, and the pressure there is right, so nothing removes the
error of the first steps (the wall heating of Noh 1987). The pulled
piston starts smoothly and has none. More in [recipe
397j](../recipes/energy.md#all-speed-moving-mesh).

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/compressible_piston_shock.toml --out output/piston_shock
target/release/foehn flow examples/cases/flow/compressible_piston_expansion.toml --out output/piston_expansion
target/release/foehn flow examples/cases/flow/compressible_piston_adiabatic.toml --out output/piston_cycle
target/release/foehn flow examples/cases/flow/compressible_moving_mesh_free_stream.toml --out output/swinging
pip install matplotlib h5py numpy
python3 -m tools.plot.piston_exact output/piston_shock output/piston_expansion output/piston_cycle
python3 -m tools.plot.piston_flow docs/figures/gallery output/piston_shock output/piston_expansion output/piston_cycle
```

---

<a id="all-speed-vessel"></a>
## 397k. A vessel empties through a choked nozzle: the pressure on its exact law, a shock that walks to the throat, and runs that continue bit for bit from a restart file

<img src="../figures/gallery/vessel_emptying_fields.png" alt="Four coloured maps. Top, the pressure after 7 ms in a vessel and the nozzle behind it, drawn with its mirror image below the axis: the vessel on the left, 80 mm high and 100 mm long, is uniformly red (172 kPa); it narrows in a smooth S-shaped contraction to a slender nozzle 300 mm long whose colour runs from red through orange, yellow, green and light blue to dark blue (28 kPa) at x = 220 mm, where it jumps to green and ends yellow-green (101 kPa) at the outlet. Below, three maps of the Mach number in the nozzle alone, stretched across so that its shape shows: narrowest in the middle at x = 150 mm, wider at both ends. After 1 ms: dark blue (below 0.2) at the inlet, light blue, green (Mach 1) at the throat, yellow, orange and red (1.7) up to x = 203 mm, then a sharp jump back to dark blue. After 7 ms, with the vessel at 172.1 kPa: the same colours up to the throat, the red part longer and darker (Mach 2.1) up to x = 221 mm, then the jump to light blue, fading to dark blue at the outlet. After 20 ms, with the vessel at 123.6 kPa: the red part is shorter again and ends at x = 193 mm at Mach 1.7, the jump has moved towards the throat" width="800" height="566">

<img src="../figures/gallery/vessel_emptying_law.png" alt="Three plots. Left, the pressure of the vessel over 20 ms: blue dots of the run start flat at 202.6 kPa for the first millisecond and then fall in a slightly bent curve to 123.6 kPa; a black line, the emptying law, lies on the dots from 4 ms on and is drawn dotted back to the start, where it lies above them; a grey line at 102 kPa is marked 'the nozzle chokes above this'. Middle, the pressure over the law less one, in per mille: an oscillation with a period of 0.75 ms that leaves the frame of ±4 in the first two milliseconds, has an amplitude of 1.3 at 4 ms, marked by a dotted vertical line, and dies away to a nearly flat line at +0.2 by 14 ms. Right, the Mach number along the nozzle at three times, dots for the run and black lines for the quasi-steady exact flow: all three rise from 0.1 at the inlet through 1 at the throat (x/l = 1.5); the green dots (7 ms) follow the black line up to Mach 2.1 and fall at x/l = 2.22 to 0.5, the red dots (20 ms) follow the same line up to Mach 1.7 and fall at 1.93 to 0.65, both then lie on their black lines down to 0.15 at the outlet; the blue dots (1 ms) lie a little below the line, reach 1.65 and fall at 2.05 to values below the others" width="800" height="267">

**A vessel that empties (step 33, stage AS4c, check V8).**
`vessel_emptying_nozzle.toml`: a vessel of air at 2 atm and 300 K, closed
at its left end, with the converging-diverging nozzle of [gallery
397g](#all-speed-boundaries) at its right end (throat 1 mm, plane, 10 mm
deep). At t = 0 the outlet of the nozzle opens to 1 atm. The mesh is one
row of 180 cells, 40 for the vessel, 20 for the contraction and 120 for
the nozzle (`examples/meshes/nozzle.py --vessel`); the run takes 2000
steps of 10 µs with the hybrid flux.

After a start of about 1 ms the nozzle is choked: sonic at the throat,
supersonic behind it up to a normal shock. The mass flow then depends on
the state of the vessel only, and the gas that stays expands along its
isentrope. That gives the pressure of the vessel in closed form, from any
time t₁ at which the nozzle is choked:

p₀(t)/p₀(t₁) = (1 + (γ − 1)/2 · (t − t₁)/τ)^(−2γ/(γ − 1)), τ = V/(A* a₀(t₁)) · ((γ + 1)/2)^((γ + 1)/(2(γ − 1)))

with V the volume in front of the throat (52.7 cm³, the converging part
counted by the mass it holds), A* the throat area and a₀ the speed of
sound in the vessel: τ = 53.1 ms.

| | exact | run |
|---|---|---|
| Pressure of the vessel after 20 ms | 123.58 kPa (law from the state at 4 ms) | 123.61 kPa |
| Pressure against the law, 4 to 20 ms | – | within 1.3 × 10⁻³ (the ringing); 2 × 10⁻⁴ in the last millisecond |
| Temperature against the law | – | within 4 × 10⁻⁴ |
| p₀/T₀^(γ/(γ − 1)) of the vessel (its isentrope) | constant | to 7 × 10⁻⁵ |
| Mach number of the two cells at the throat | 1 between them | 0.978 and 1.019 |
| Shock after 7 ms (vessel at 172.1 kPa) | 2.213 l | 2.225 l (a cell is 0.025 l) |
| Shock after 20 ms (vessel at 123.6 kPa) | 1.928 l | 1.939 l |
| Mach number along the nozzle, away from the shock | quasi-steady flow | within 0.005 |
| Mass account of the run, first law of the run | closed | −2 × 10⁻¹⁰, −9 × 10⁻⁹ |

After the 20 ms the domain holds 69.5 % of its mass. The throat stays
sonic down to 102.0 kPa in the vessel, which the law reaches after
27.8 ms; the run ends before, because the law ends there.

**What the pictures show.** The shock first runs downstream while the
nozzle starts (at 1 ms it is still on its way, blue dots), stands
farthest out when the pressure ratio is largest, and then walks back
towards the throat as the vessel empties: at every moment the flow in
the nozzle is the steady flow for the pressure ratio of that moment
(green and red dots on their black lines). The middle plot shows what a
valve that opens at once does: the vessel rings with its acoustic period
of 0.75 ms. The wave dies away over ten milliseconds; the law is
compared from 4 ms on, with the state of that time as its start. Against
the law from t = 0 the run is 2.1 % high later on: the start costs
0.8 ms.

**Restart.** A run of the all-speed form now continues from a restart
file, and it ends as the run without the interruption in every bit of
its fields. The file holds what the fields alone do not give back: the
pressure and the kinetic energy of the step before (the total energy
with BDF2), the shock flux of the faces, the Mach numbers of the inflow,
and the pressure matrix of the last multigrid setup. Steady runs
continue as well (the wedge of gallery 397i after its blending was held,
the nozzle, the closed cavity with SIMPLEC and with the coupled
algorithm), and time steps start from a steady file:

```
python3 -m tools.check.restart_continues target/release/foehn \
    examples/cases/flow/shock_tube_sod.toml 80 output/sod_restart
```

runs the Sod tube to its end with a restart file written at step 80
(`[run] restart_at = [80]`), runs it again from that file (`[run]
restart`), compares the bytes of `restart.h5` and `fields.vtkhdf` of the
two ends and prints `same: …`.

**Two defects found on the way, both fixed.** A time step with a shock
in supersonic flow diverged in its outer iterations (the wedge at Mach 2
continued in time steps; a nozzle started in time steps). The pressure
correction changed the density of a cell but not its velocity, so for
one outer iteration the cell had a momentum and a kinetic energy that it
does not have; above Mach 1.12 that error grows. The velocity now
follows the density. A consequence for the shock tubes of [gallery
397h](#all-speed-shock-flux): they no longer need a momentum relaxation
and converge in 13 to 17 outer iterations per step instead of 22 to 30
(the cases keep their settings and their results). And a closed steady
flow that went on in time steps failed with a false mass alarm: its
mass error was measured against boundary flows that a closed domain
does not have. More in [recipe 397k](../recipes/energy.md#all-speed-vessel).

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/vessel_emptying_nozzle.toml --out output/vessel
pip install matplotlib h5py numpy
python3 -m tools.plot.vessel_emptying docs/figures/gallery output/vessel
```

---

<a id="all-speed-ranks"></a>
## 397l. A wedge at Mach 2 on three ranks: the all-speed form on several ranks, every output file byte for byte that of one rank

<img src="../figures/gallery/wedge_ranks.png" alt="Three panels. Left, a coloured map of the Mach number in a channel 1.5 m long and 1 m high: a uniform red region (Mach 2) on the left and above, a straight oblique band of yellow, green and cyan that starts at the corner of the wall at x = 0.5 m and rises at about 39 degrees to the right edge at y = 0.83 m, with a black dashed line, the exact shock, running along it, and dark blue (Mach 1.64) below the band over the wedge, whose surface is a white triangle at the bottom right. Thick white lines mark the cuts between the three ranks: a vertical line at x = 0.5 m from the bottom to the top, and a stepped horizontal line at y = 0.55 m from there to the right edge; the shock crosses the horizontal cut at x = 1.15 m without a kink. Middle, the pressure over that of the inflow against the height at x = 1.4 m: a black step line, the exact solution, from 1.0 above y = 0.74 m to 1.71 below it; a wide blue line (one rank) and orange dots (three ranks) lie on each other, rising from 1.0 at y = 0.8 m through the smeared shock, with a small peak of 1.77 at y = 0.67 m, and then lying on 1.71 down to y = 0.16 m. Right, the scaled residuals of continuity, x-momentum and energy over 595 outer iterations on a logarithmic axis, wide light lines in blue, green and red for one rank, each with a thin black line exactly on it for three ranks: all fall from 10^-2, stay between 10^-4 and 10^-3 with small waves up to iteration 286, and then fall straight to between 10^-9 and 10^-8" width="800" height="250">

**The all-speed form on several ranks (step 33, stage AS4d).**
`ranks_run_wedge_mach2.toml` is the wedge of [gallery
397i](#all-speed-supersonic-inflow), air at Mach 2 meeting a wedge of
10° on 90 × 60 cells with the hybrid flux, solved on the three ranks of
`[run] rank_count = 3`. Every rank solves its third of the cells. Where a
face lies between two ranks, the face density, the kinetic energy, the
shock sensor and the shock flux take the values of the other rank from
a halo; the sums of the ledger, of the energy source and of the run
record are exact sums over all ranks; and every decision of the run
(the upwind-biased density on or off, the hold of the blending, the
change of the pressure matrix of the coupled algorithm, the limits) is
taken on the values of all ranks. Rank 0 writes the output, computed on
the fields of all ranks in the order of the whole mesh. So the run on
three ranks is the run on one rank, bit for bit:

| | one rank | three ranks |
|---|---|---|
| Pressure behind the shock (exact 1.7065 p₁) | 1.7062 p₁ | 1.7062 p₁ |
| Mach number behind the shock (exact 1.6406) | 1.6403 | 1.6403 |
| Outer iterations; blending held from | 595; 286 | 595; 286 |
| `residuals.csv`, `balance.csv`, `boundaries.csv`, two lines, `fields.vtkhdf`, `restart.h5` | – | byte for byte the same |
| Run time (threads as ranks, 4 cores) | 12 s | 18 s |

The picture shows the cuts between the ranks as white lines: the shock
crosses one of them without a kink, and the residuals of the two runs
lie on each other in every iteration.

**All of stages AS1 to AS4c runs on ranks:** PISO, SIMPLEC and the
coupled algorithm; the total energy; the boundaries of stage AS3, with
the supersonic inflow and its check CMP011 over the faces of all ranks;
both fluxes; the moving mesh with the first-law table of the total
energy and its row `work on the moving wall`; the restart. A restart file
is the file of one rank whatever the number of ranks that wrote it, so
a run continues on any other number of ranks: the Sod tube written on
four ranks at step 80 continues on two and on one rank to the bytes of
the run that was not interrupted, as do the pushed piston on its moving
mesh and the steady nozzle with its shock.

```
python3 -m tools.check.ranks_same target/release/foehn \
    examples/cases/flow/shock_tube_sod.toml output/sod_ranks 2,4 restart=80 time.end_time=0.00016
```

runs the tube on one, two and four ranks, compares every `.csv`,
`.vtkhdf` and `.h5` file of the runs with those of one rank, continues
the file of step 80 of the four ranks on one and on two, and prints
`same: …`. The check built into the solver, `[run] ranks = [2, 4]`,
compares the solutions and the gathered restart file inside one run;
fourteen cases of gallery 397c to 397k pass it, from the sound pulse to
the vessel.

**On small meshes ranks cost time.** Each outer iteration exchanges
about ten small halos more than the low-Mach form (gradients and
limiters of the density and of the kinetic energy, the sensor) and adds a
few sums over all ranks: the Sod tube of 400 cells takes 4 s on one
rank, 22 s on two and 41 s on four (threads of one process on 4 cores).
Ranks are for meshes that do not fit one core. These exchanges are not
tuned: that is solver-speed work and waits for the maintainer's word.
More in [recipe 397l](../recipes/energy.md#all-speed-ranks).

```
cargo build --release -p foehncraft-cli
F=examples/cases/flow/ranks_run_wedge_mach2.toml
target/release/foehn flow $F --ranks 1 --out output/one
target/release/foehn flow $F --out output/three
pip install matplotlib h5py numpy
python3 -m tools.plot.wedge_ranks docs/figures/gallery output/one output/three
```

---

<a id="all-speed-real-gas"></a>
## 397m. Carbon dioxide at 100 bar as a real gas: the equations of Peng–Robinson and Soave–Redlich–Kwong in a shock tube and a nozzle

<img src="../figures/gallery/real_gas_nozzle_fields.png" alt="Three coloured maps of a slender plane nozzle 300 mm long, drawn with its mirror image below the axis and stretched across, narrowest at x = 150 mm. Top, the Mach number: dark blue (0.1) at the inlet on the left, light blue, cyan, green (1) at the throat, yellow, orange, red and dark red (1.9) up to x = 210 mm, where a straight vertical line jumps back to cyan and blue, then dark blue to the outlet, with faint darker streaks along the axis. Middle, the compressibility factor Z = p/(rho R T) on a scale from 0.926 to 0.951: green-cyan (0.935) at the inlet, light blue, dark blue at the throat (0.926), then cyan, green, yellow and orange in the widening part, a thin red line (0.95) just in front of the shock, and orange (0.945) behind it to the outlet. Bottom, the temperature from 340 to 500 K: red (500 K) at the inlet, dark red, orange and yellow (440 K) at the throat, green, cyan and dark blue (337 K) up to the shock, then a jump to dark red (480 to 490 K) to the outlet" width="800" height="517">

<img src="../figures/gallery/real_gas_profiles.png" alt="Four plots, each with a black line for the exact solution of the real gas, a grey dashed line for the exact solution of an ideal gas with the same heat capacity and red dots for the run. Top left, the density in a shock tube 1 m long after 1 ms: 148.6 kg/m³ on the left (the ideal gas has 126), a straight fall through the rarefaction from x = 0.19 to 0.41 m, a plateau of 80.5 kg/m³ to the contact at 0.67 m, 67.0 kg/m³ to the shock at 0.88 m and 36.4 kg/m³ to the right end; the dashed ideal line lies 15 % lower on the left, reaches its plateau at 67.5, and its shock stands at 0.90 m; the dots lie on the black line, with a small dip of two dots at the tail of the rarefaction. Top right, the temperature in the tube: 420 K on the left, falling to 345 K behind the rarefaction (the ideal gas 356 K), a step up to 388 K at the contact (the ideal gas 385 K) and down to 320 K at the shock; the dots lie on the black line. Bottom left, the density along the nozzle over x/l from 0 to 3: the black line falls from 113 kg/m³ at the inlet to 23 in front of the shock at x/l = 2.1, jumps to 69 and rises to 79 at the outlet; the dashed ideal line lies 7 % below it everywhere; the dots lie on the black line with one dot in the middle of the jump. Bottom right, the pressure over the total pressure along the nozzle: from 1.0 down to 0.14 in front of the shock, a jump to 0.58 and a rise to 0.69 at the outlet; black and dashed lines lie on each other, and so do the dots" width="800" height="554">

**A real gas (step 33, stage AS4b, D417, check V15).** With `[energy]
density = "compressible"` the density of a gas can now follow a cubic
equation of state, the one of Peng and Robinson (1976) or of Soave
(1972), from the critical temperature, the critical pressure and the
acentric factor of the gas:

```toml
[materials.co2]
kind = "gas"
molar_mass = 0.0440095
density = { form = "peng-robinson", critical_temperature = 304.1282, critical_pressure = 7.3773e6, acentric_factor = 0.2239 }
specific_heat = 900.0   # the ideal-gas part c_p^ig(T)
```

The equation gives ρ(p, T) in every cell and on every boundary face, and
with its departure functions the rest of what the all-speed form takes
from the gas: the speed of sound √((c_p/c_v)/(∂ρ/∂p)_T), the heat
capacities, and the enthalpy h = h^ig(T) + (h − h^ig)(p, T) of the
conservative total energy. The inlets with a total pressure find their
static state on the isentrope of the real gas, the outlets their total
pressure. At 100 bar carbon dioxide is denser than an ideal gas by 1/Z − 1,
with the compressibility factor Z = p/(ρ R T): 18 % on the high-pressure
side of the tube below (Z = 0.848), 8 % at the throat of the nozzle
(Z = 0.926). That changes the flow.

| Shock tube, CO₂ 100 bar 420 K \| 20 bar 320 K, 400 cells, 1 ms | exact (Peng–Robinson) | run | ideal gas, same c_p |
|---|---|---|---|
| Pressure between the waves | 4.4158 MPa | 4.4133 to 4.4162 MPa | 4.539 MPa |
| Velocity between the waves | 174.02 m/s | 174.04 to 174.14 m/s | 189.8 m/s |
| Temperature behind the rarefaction, behind the shock | 344.98 K, 388.10 K | 344.93 K, 388.12 K | 356 K, 385 K |
| Density behind the rarefaction, behind the shock | 80.55, 66.96 kg/m³ | 80.51, 66.96 kg/m³ | 67.5, 62.4 kg/m³ |
| Shock | at 0.8814 m (381.35 m/s) | 0.12 cells behind | at 0.90 m |
| Mean differences along the tube: density, velocity, pressure, temperature | – | 0.23 %, 0.37 %, 0.21 %, 0.16 % | – |
| Mass, total energy, first law of the run (closed tube) | kept | 2 × 10⁻¹¹, 3 × 10⁻¹⁰ J, 7 × 10⁻¹¹ | – |

| Nozzle, CO₂ from 100 bar 500 K against 69 bar, 120 cells | exact (Peng–Robinson) | run |
|---|---|---|
| Mass flux of the throat (choked) | 22 433 kg/(m² s), 5.0 % above the ideal gas | mass flow +1.0 × 10⁻⁵ |
| Throat | 55.10 bar, 439.9 K, Z = 0.926 | Z = 0.926 |
| Shock | x = 2.1016 l, Mach 1.992 in front | 0.03 cells behind |
| Total pressure behind the shock | 0.69904 p₀ | 0.69881 p₀ |
| Total enthalpy, away from the shock | h₀ | within 6 × 10⁻⁴ of h₀ − h* |
| Soave–Redlich–Kwong in place of Peng–Robinson | 22 259 kg/(m² s), shock at 2.1012 l | mass flow +4.8 × 10⁻⁶ |

The exact solutions are those of the same equation of state
(`tools/plot/real_gas_exact.py`, Python only): for the tube the Hugoniot
of the shock and the isentrope of the rarefaction (Colella & Glaz 1985),
for the nozzle the isentrope of the total state with its largest mass
flux and the normal shock on the Hugoniot. The run is as close to them
as the ideal-gas runs of gallery [397h](#all-speed-shock-flux) and
[397g](#all-speed-boundaries) are to theirs, and the ideal gas misses by
much more: 2.8 % in the pressure and 9 % in the velocity of the tube,
5 % in the mass flow of the nozzle.

**What the pictures show.** The density of the real gas is higher
everywhere (top left, bottom left), most where the pressure is high:
the dashed ideal-gas line lies 15 % below the run on the left of the
tube and 7 % below it at the inlet of the nozzle. The rarefaction cools the real gas
11 K more than the ideal one (top right). In the plane nozzle (first
picture, 2880 cells, hybrid flux) Z is lowest at the throat, where the
gas is still dense and already cool, and rises towards 1 as the
pressure falls in front of the shock. The pressure along the nozzle is
nearly that of the ideal gas: it follows the area, the density and the
mass flow do not.

**How good the equation is.** A cubic equation is not a reference
equation: against the reference data of the NIST Chemistry WebBook
(check V15 (b), `crates/foehncraft-kernels/src/cubic.rs`) Peng–Robinson
gives the density of nitrogen and carbon dioxide to 3 %, their speed of
sound to 5 %, and n-dodecane near its critical point only to 15 to 20 %.
It describes the gas; a state where the liquid is the stable root of the
equation stops the run with CMP009, which names the place and the state:
a rarefaction of CO₂ from 100 bar and 350 K into 10 bar condenses near
60 bar. Property tables in (p, T) are a later stage.

**A fix found on the way.** The shock flux of the hybrid form splits its
energy part into an implicit part with a mean heat capacity, the secant
(h_N − h_P)/(T_N − T_P). For a real gas h depends on the pressure too,
and where two cells of a shock have nearly the same temperature that
secant takes any size and sign: seven steps of the CO₂ tube crawled to
the limit of 30 outer iterations and left the mass account open at
9 × 10⁻⁶ (BAL001). With the c_p of the real gas in its place every step
converges in 12 to 26 iterations (13 in the mean) and closes the mass
account to 2 × 10⁻¹⁰; the ideal gas keeps its secant, bit for bit. More
in [recipe 397m](../recipes/energy.md#all-speed-real-gas).

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/real_gas_nozzle_plane_co2.toml --out output/rg_plane
target/release/foehn flow examples/cases/flow/real_gas_shock_tube_co2.toml --out output/rg_tube
target/release/foehn flow examples/cases/flow/real_gas_nozzle_co2.toml --out output/rg_nozzle
python3 -m tools.plot.real_gas_exact output/rg_tube output/rg_nozzle
pip install matplotlib h5py numpy
python3 -m tools.plot.real_gas docs/figures/gallery output/rg_plane output/rg_tube output/rg_nozzle
```

---

<a id="all-speed-own-pressure-solves"></a>
## 397n. Pressure solves the solver sets itself: a plane nozzle at Mach 2 that converges from every start, and the all-speed form on the GPU

<img src="../figures/gallery/pressure_solves.png" alt="Two plots of the plane nozzle at Mach 2 with the hybrid flux on 2880 cells. Left, the continuity residual on a logarithmic axis from 10^-8 to 1 against the outer iteration from 0 to 950: three solid lines in blue, orange and purple for the starts 20, 19.999 and 20.1 m/s lie on each other, fall from 0.05 to 0.002 at iteration 40, rise to 0.02 at iteration 120, fall with two small bumps near iterations 230 and 260 to 3 x 10^-4 at iteration 400 and then smoothly to 10^-8 at iteration 934. Three dashed lines of the same colours, the runs before this stage, follow them: the blue one to its end at iteration 932, the orange one ends with a cross at iteration 124 and the purple one rises steeply to a cross near 0.7 at iteration 145, each labelled CMP003. Right, the iterations of each pressure solve against the outer iteration as dots in the three colours, lying on each other: below 20 in the first 60 iterations, a cloud between 50 and 230 from iteration 70 to 160, then mostly between 30 and 150 with single dots up to 480; a dotted horizontal line at 100 is labelled max_iter = 100: until stage AS4b a solve stopped here" width="800" height="295">

**The solver sets the pressure solve itself (step 33, stage AS5).** The
pressure equation of the all-speed form is not symmetric, and where the
flow is supersonic it is ruled by convection; BiCGStab then needs about
as many iterations as there are cells along the flow, and the multigrid
of the symmetric part, the default preconditioner, hardly helps. Until
stage AS4b the supersonic cases chose `[solver.pressure] preconditioner =
"jacobi"` and a larger `max_iter` by hand. Now the solver does both:

- At every rebuild of the multigrid (every 10 outer iterations or steps)
  it tries Jacobi first, with a budget of four times the multigrid
  iterations it measured since the last rebuild. When Jacobi converges
  within it, Jacobi stays to the next rebuild and no hierarchy is set up;
  otherwise the multigrid is set up and goes on from the Jacobi iterate.
- A solve that reaches `max_iter` goes on from where it stopped, in rounds
  of `max_iter`, up to ten times that number; a multigrid that stalls
  gives way to Jacobi, and the solve keeps its best iterate. Only a solve
  that has not converged after ten rounds counts as stopped
  (`pressure_solves_at_limit`), and a run that then fails says so
  (CMP003).

Every decision is taken on iteration counts and residuals, not on
seconds, so a run takes the same path on every machine, every rank
decides alike, and a restart continues bit for bit (the state of the
hierarchy and the measured count are in the restart file).

**The start that failed.** The plane nozzle of [gallery
397g](#all-speed-boundaries) with the hybrid flux converged from a start
velocity of 20 m/s but stopped with CMP003 on the maintainer's Mac: a
third of its pressure solves ended at the limit of 100 iterations, and
the last bits of the start decided the rest. Stage AS4b gave both plane
nozzles `max_iter = 1000`. With the default of 100 and the solves going
on (left, solid lines) the starts 20, 19.999 and 20.1 m/s follow one
residual history and reach the same mass flow, 4.7281282 g/s, to eight
digits in 934 iterations; before (dashed) two of them failed in
iterations 124 and 145. On the right, the iterations of every pressure
solve: a third of them need more than 100, up to 480, and get them.

| Case (CPU, 4 cores) | hand settings until stage AS4b | the solver's choice |
|---|---|---|
| Wedge at Mach 2, hybrid flux ([397i](#all-speed-supersonic-inflow)) | Jacobi, `max_iter = 300`: 595 iterations, 12.7 s | Jacobi at 59 of 61 trials: 596 iterations, 12.5 s |
| Wedge, pressure-based flux | the same: 9.0 s | 426 iterations, 9.6 s |
| Expansion corner | the same: 6.7 s | 317 iterations, 8.4 s |
| Emptying vessel, 2000 steps ([397k](#all-speed-vessel)) | the same: 46.4 s | Jacobi at 200 of 200 trials: the same iterations, 47.2 s |
| Plane nozzle, hybrid flux | `max_iter = 1000`: 932 iterations | 934 iterations, 17 s |
| CO₂ plane nozzle, hybrid flux ([397m](#all-speed-real-gas)) | `max_iter = 1000`: 1176 iterations, 59.9 s | 1185 iterations, 52.9 s |

The results are those of the hand settings (1.7062 times the pressure
behind the shock of the wedge, the vessel on its exact law), and the run
times differ by a few seconds either way: on one row of cells (the
vessel) and in supersonic flow (the wedge) the solver finds Jacobi
itself; in the plane nozzles, where the subsonic part wants the
multigrid and the supersonic part does not, it sets the multigrid up
where Jacobi needs too many iterations. No case file of the all-speed
form sets the pressure solver by hand any more.

**On the GPU.** `run.backend = "cuda"` (or `"hip"`) now runs the
all-speed form on one GPU: the device solves the momentum, the pressure
and the energy, and the compressible terms are assembled on the host
(a download and an upload per pressure matrix). The GPU sums in blocks,
so its results agree with the CPU to rounding, not bit for bit
(maintainer decision of 2026-11-23). `python3 tools/check/all_speed.py
--gpu` runs eleven cases from the sound pulse to the CO₂ nozzle on the
CPU and on the GPU and compares every cell field to 10⁻³ of its range,
continues a run from a restart on the GPU and times the wedge on
86 400 cells; `tools/notebooks/all_speed_colab.ipynb` runs it on
Colab. On an NVIDIA L4 nine of the cases agree with the CPU to 10⁻¹² to
10⁻⁷ of the range of every field. In the wedge and the pushed piston the
switch of the shock flux flips in a few cells and moves the shock by a
fraction of a cell; two CPU runs whose inputs differ in the last bit
differ as much, so these two are judged by their exact solutions alone
(the wedge on the GPU 1.7075 times the pressure behind the shock, on the
CPU 1.7066, exact 1.7065). The GPU pays for each outer iteration a few
hundred kernel launches and the copies of the host assembly: the vessel
of 180 cells takes 720 s against 66 s on the CPU, the wedge on 86 400
cells 35 s against 106 s (47 s against 249 s on a second Colab machine,
where all 16 steps of the GPU check passed). More in [recipe
397n](../recipes/energy.md#all-speed-own-pressure-solves).

```
cargo build --release -p foehncraft-cli
F=examples/cases/flow/nozzle_plane.toml
for v in 20.0 19.999 20.1; do
  target/release/foehn flow $F --out output/plane_$v \
      --set compressible.flux=hybrid --set "initial.velocity=[$v, 0.0, 0.0]"
done
pip install matplotlib numpy
python3 -m tools.plot.pressure_solves docs/figures/gallery output/plane_20.0 output/plane_19.999 output/plane_20.1
```

---

<a id="all-speed-species"></a>
## 403a. Hydrogen and air in the all-speed form: a shock rolls up a cylinder of hydrogen, a hydrogen-driven shock tube, and a closed vessel that burns to its exact equilibrium

<img src="../figures/gallery/hydrogen_bubble_shock.png" alt="Three coloured maps stacked, at 0.1, 0.2 and 0.3 ms, each a channel 200 mm long and 90 mm high with a white line along its middle. Above the line the share of the volume that is hydrogen: blue (none) everywhere except a red half-disc (all hydrogen) with a thin rim of green, cyan and yellow. At 0.1 ms the half-disc stands between x = 58 and 100 mm and is pressed flat on its left side; at 0.2 ms it has moved to 82 to 112 mm and its left side bends in; at 0.3 ms, between 85 and 127 mm, it is a kidney whose lower left part curls in towards the axis. Below the line the pressure on a dark-to-yellow scale from 100 to 200 kPa: black (100 kPa) ahead of the shock on the right, orange-red (160 kPa) behind it on the left; at 0.1 ms a dark purple bulge of lower pressure around the cylinder runs ahead of the shock near the axis, and a bright yellow spot sits where the shock meets the outer wall at x = 75 mm; at 0.2 and 0.3 ms curved bright yellow fronts near x = 120 and x = 175 mm run to the right and a patchwork of orange and purple waves fills the gas behind them" width="800" height="871">

<img src="../figures/gallery/hydrogen_bubble_schlieren.png" alt="One map at 0.3 ms of the same channel. Above the white middle line the density on a rainbow scale from 0.1 to 1.85 kg/m³: dark red (1.6 to 1.7) air in most of the channel, yellow (1.2) undisturbed air at the right end beyond a curved red shock near x = 178 mm and at the left inlet, and a blue kidney (0.1, the hydrogen) between x = 85 and 127 mm with a thin cyan, green and yellow rim. Below the line a grey-scale numerical schlieren picture, white where the density is smooth: a thick black kidney outline (the interface) between x = 85 and 130 mm whose lower end curls up towards the axis, a pair of curved grey lines near x = 175 mm (the shock and its reflection from the wall), and faint grey arcs of the waves behind it" width="800" height="329">

**A shock meets hydrogen (step 33, stage AS7).** In
`hydrogen_bubble_shock.toml` a plane shock of Mach 1.22 runs through air
and hits a cylinder of hydrogen of 50 mm at the same pressure and
temperature, in a channel as wide as the shock tube of Haas & Sturtevant
(1987), whose light gas was helium. Hydrogen is 14 times lighter than
air and carries sound 3.8 times faster: the shock races ahead inside
the cylinder and bends around it, and the pressure jump across the
tilted interface spins the gas up (the baroclinic term ∇p × ∇ρ), so that
the cylinder is pressed into a kidney whose rear curls in towards the
axis. The upper half of each picture is the hydrogen, the lower half
the pressure, mirrored at the axis; the second picture shows the
density and a numerical schlieren picture of the interface and the
waves. The run takes 300 steps of 1 µs on 200 × 45 cells of the half
channel, about eight minutes; the shock flux of the hybrid form acts on
at most 579 of the 17 755 interior faces.

**What changed.** `[species]` with `properties = "mixture"` and
`[chemistry]` now run with `[energy] density = "compressible"`. The gas
constant R/M = R Σ Y_i/M_i, c_p(T) = Σ Y_i c_p,i(T), γ and the sensible
enthalpy of every cell come from its mass fractions (NASA polynomials of
the GRI-Mech data), so the speed of sound, the Mach number, the shock
sensor and the boundaries follow the composition: 1 320 m/s in hydrogen,
348 m/s in air. At the faces of shocks the mass fractions get their own
part of the shock flux, which keeps them between 0 and 1. The heat of
reaction enters the total energy through the chemistry, whose reactor
now runs at the pressure of each cell. Sprays and fog still wait.

**Three checks against exact solutions.**

| Case | Exact solution | Result |
|---|---|---|
| `hydrogen_shock_tube.toml`: hydrogen at 10 bar against air at 1 bar, 400 cells | the Riemann problem of two gases with c_p(T), `tools/plot/two_gas_tube_exact.py`: 5.626 bar and 517.2 m/s between the waves, 559 K behind the shock | mean errors 0.26 % (pressure), 0.27 % (velocity), 0.50 % (temperature); the shock 0.03 cells from its place; the contact 0.6 K above the shocked air; mass fractions within [−6·10⁻¹⁴, 1] |
| `hydrogen_closed_vessel.toml`: lean hydrogen and air (equivalence ratio 0.5) at 1 000 K and 1 bar, the hydrogen step of Jones–Lindstedt | the equilibrium of H₂ + ½ O₂ ⇌ H₂O at the internal energy of the start, `tools/plot/closed_vessel_exact.py`: 2 532.947 K, 231 628.5 Pa | 2 532.947 K (1·10⁻⁴ K off), 231 628.5 Pa (4·10⁻⁸), Y_H2 = 2.1149·10⁻⁴ (5·10⁻⁷); the elements H and O to 10⁻⁶ |
| `sound_pulse_hydrogen_air.toml`: a pulse of 100 Pa in stoichiometric hydrogen and air | d'Alembert's solution at the speed of the mixture, 408.78 m/s (air 347.2 m/s) | velocity error 1.2·10⁻³ (in air 1.0·10⁻³); at the speed of air it is 0.26 |

**Fixed: the hot rim where hydrogen and air mix.** The first version
made the mixing layer too hot: in the cylinder above, at 0.3 ms the
cells where 5 to 20 % of the volume is hydrogen were up to 32 K hotter
than the air and the hydrogen within three cells, and a contact moved
through the tube at 100 m/s left the air next to it 48 K too hot (608 K
for 560 K). The energy convected the enthalpy of the upwind composition
while the species convected their second-order face values, and
hydrogen carries 14 times the enthalpy of air at 560 K. Now the energy
convects the enthalpy of the composition the species carry: the
cylinder's mixing layer is at most 0.7 K above the pure gases, the
moving contact keeps 560.5 K, the tube's contact is 1.4 K above the
shocked air (section 9.14 of the step page). The pictures above are of
the fixed version.

**Fixed: the wiggles at a contact (stage AS8c).** At a contact of two
gases the pressure wiggled by about 1 % and the velocity by up to 15 %
(a known trait of conservative schemes at such contacts): the density of
a face was interpolated between hydrogen and air while the gas crossing
it had the composition the species convect. The face density now takes
the molar mass of that composition; a contact of hydrogen and air at
300 K moved at 100 m/s keeps 99.6 to 100.0 m/s and its pressure within
40 Pa, one of hydrogen at 300 K and air at 560 K 98.2 to 101.9 m/s (the
temperature's part, which one gas shows as well; section 9.16 of the
step page and [entry 403g](#low-mach-contact) for the low-Mach form).

**Limits found.** The closed vessel needs BDF1: with BDF2 the hydrogen
that burns within one step overshoots and the vessel ends 159 K too hot.
More in [recipe 403a](../recipes/energy.md#all-speed-species).

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/hydrogen_bubble_shock.toml --out output/h2_bubble
target/release/foehn flow examples/cases/flow/hydrogen_shock_tube.toml --out output/h2_tube
target/release/foehn flow examples/cases/flow/hydrogen_closed_vessel.toml --out output/h2_vessel
target/release/foehn flow examples/cases/flow/sound_pulse_hydrogen_air.toml --out output/h2_pulse
python3 -m tools.plot.two_gas_tube_exact output/h2_tube
python3 -m tools.plot.closed_vessel_exact output/h2_vessel
pip install matplotlib h5py numpy
python3 -m tools.plot.hydrogen_bubble docs/figures/gallery output/h2_bubble
```

---

<a id="all-speed-turbulence"></a>
## 403b. A transonic diffuser with k-ω SST: a weak and a strong shock, and the layer that separates behind the strong one

<img src="../figures/gallery/sajben_diffuser_mach.png" alt="Two maps of the Mach number in a long plane channel, stacked, x/h* from −4 to 8.7 and y/h* from 0 to 1.5, on a rainbow scale from 0 (blue) to 1.4 (red). The upper wall falls from 1.41 to the throat at x = 0 and rises slowly to 1.5. Upper map, exit pressure 0.82 p0: cyan (0.45) air at the inlet, green, yellow and orange towards the throat, a red supersonic region enclosed by a white sonic line from x = 0 to 1.7, where a straight vertical shock drops it to yellow; behind it the core is green (0.6) and thin blue layers line both walls, thicker at the top. Lower map, exit pressure 0.72 p0: the supersonic region runs on to x = 2.4 and reaches Mach 1.37; the shock bends forward near the upper wall, and behind it a thick dark blue layer of slow and reversed flow fills the upper third of the channel to the exit while the core stays yellow (0.8 to 0.9)" width="800" height="269">

<img src="../figures/gallery/sajben_diffuser_turbulence.png" alt="The same two channels coloured by the logarithm of the ratio of the eddy viscosity to the molecular one, from −1 (blue) to 3.5 (red). Ahead of the shocks the core is green (about 10) and thin yellow lines mark the boundary layers. Behind the weak shock at x = 1.7 the layers on both walls grow into dark red bands (about 1 000) that fill a third of the channel at the exit. Behind the strong shock at x = 2.4 the upper layer swells into a red region (about 3 000) over the upper half of the channel, with a black line from the wall at x = 2.2 to the wall at x = 6.6 that encloses the flow turned back, and a yellow and orange shear layer along its lower edge to the exit" width="800" height="269">

**A diffuser with a shock (step 33, stage AS8, check V4).** The
channel of Bogar, Sajben & Kroutil (1983) has a flat lower wall and an
upper wall that narrows to a throat of h* = 44 mm and opens again; air
from a reservoir at 135 kPa and 277.8 K speeds up to sound at the throat
and beyond it, until a normal shock brings it back below sound. The
pressure at the exit sets where: at 0.82 of the total pressure the shock
stands at x/h* = 1.68 with Mach 1.22 ahead of it (the weak shock), at
0.72 it moves to 2.43 with Mach 1.37 (the strong shock). Behind the
strong shock the boundary layer of the upper wall cannot climb the rise
of pressure and separates: the flow along the wall turns back from
x/h* = 2.17 to 6.59 (black line in the second picture), the separated
layer fills the upper third of the channel and the core speeds up again
beside it. The weak shock only lifts the layers at its foot. Both runs
use k-ω SST with the automatic wall treatment, the hybrid shock flux and
SIMPLEC on 29 120 cells, and converge in about 2 550 iterations (12
minutes each).

**What changed.** The RANS models (`k-omega-sst`, `k-epsilon`,
`k-epsilon-zeta-f`) now run with `[energy] density = "compressible"`.
The all-speed form solves the static pressure, which the equation of
state and the boundaries need; the term ⅔ρk, which the low-Mach forms
carry in their modified pressure, is left out (allowed by the NASA
Turbulence Modeling Resource, at most 1.6 % of the total pressure here).
The friction heats the turbulent layer through the effective viscosity
in the total energy.

**Checks.** The TMR flat plate in air (`tmr_plate_sst_compressible.toml`)
at Mach 0.2 has the skin friction of the incompressible plate to 0.4 %.
At Mach 0.8 (the coupled algorithm) its adiabatic wall warms to 333.6 K
under a stream of 299.8 K: a recovery factor of 0.876 against Pr^⅓ = 0.896,
and the skin friction falls to 0.9419 of the incompressible value, where
the transformation of van Driest gives 0.9418. In the diffuser the total
pressure ahead of the shocks stays at 0.997 and 0.996 of the inlet, and
behind them it is within −0.5 % and +1.6 % of the ratio of a normal shock
at the Mach number ahead (the shock is smeared over about six cells and
the core speeds up behind the strong one).

**Not compared yet.** The measured wall pressures and shock positions of
the experiment (the NASA NPARC archive) stay out of the repository; the
comparison waits for a decision of its own. Only the 81 points of the
upper wall come from the archive, in `examples/meshes/sajben.py`.
Thin wall cells on a curved wall need lines normal to the wall and short
cells where it curves: the first meshes with vertical lines diverged in
their first iteration (docs/pitfalls.md). More in
[recipe 403b](../recipes/energy.md#all-speed-turbulence).

```
cargo build --release -p foehncraft-cli
python3 examples/meshes/sajben.py examples/meshes/sajben.su2
target/release/foehn flow examples/cases/flow/sajben_diffuser.toml --out output/sajben_weak
target/release/foehn flow examples/cases/flow/sajben_diffuser.toml --out output/sajben_strong \
    --set boundary.outlet.pressure=97216.0
target/release/foehn flow examples/cases/flow/tmr_plate_sst_compressible.toml --out output/plate_mach02
pip install matplotlib h5py numpy
python3 -m tools.plot.sajben_diffuser --shock output/sajben_weak output/sajben_strong
python3 -m tools.plot.sajben_diffuser docs/figures/gallery output/sajben_weak output/sajben_strong
```

---

<a id="all-speed-jet-start"></a>
## 403d. An under-expanded jet started from still air in a steady run: a pseudo-time step per cell, and limits that keep the pressure and the temperature positive

<img src="../figures/gallery/jet_start_mach.png" alt="Three maps of the Mach number stacked, on a rainbow scale from 0 (blue) to 3 (red), white lines at Mach 1. On the left in each a plane nozzle with its throat at x = −0.15 m and its exit at x = 0. Top, after 100 outer iterations: the jet has a long red core at Mach 2.5 to 3 and an arrow-shaped head at x = 1.5 m, green and cyan gas round it. Middle, after 300: a straight plume with red cells at x = 0.25 m and 0.9 m and orange waists at 0.6 m and 1.2 m, the air round it blue. Bottom, at the end of the run: the same plume, hardly changed." width="640" height="694">

<img src="../figures/gallery/jet_start_temperature.png" alt="The temperature of the same plume at the end of the run on a rainbow scale from 150 K (blue) to 1750 K (red): the nozzle red at its inlet, orange behind the throat and green at the exit (about 900 K); the plume with cool turquoise cells at x = 0.25 m and 0.9 m and warm yellow-green ones at 0.6 m and 1.2 m, edged by turquoise and dark blue mixing layers that widen to the right; a thin black line marks the edge of the hot gas; the air round it dark blue at 300 K" width="800" height="332">

**A jet from rest (step 33, stage AS9a).** A plane converging–diverging
nozzle (exit Mach 2.0) is fed from a reservoir at 13.9 times the ambient
pressure and 1709.7 K, the state of an afterburner exhaust, and opens
into a box of still air at 1 bar and 300 K. The jet leaves the nozzle
under-expanded (about 1.8 times the ambient pressure at the exit) and
forms shock cells. A steady run has to march it there from rest: the
head of the starting jet pushes a strong wave into the still air (top
picture) while the core over-expands to Mach 3, and the plume then settles
into its shock cells (middle and bottom). Before
this stage the run stopped with a negative pressure in its second outer
iteration. Now it converges on 31 284 cells in 1224 outer iterations
(every residual below 10⁻⁷), with k-ω SST, the hybrid shock flux and the
coupled algorithm. The limits act in 64 outer iterations, all during
the start (the inlet in the first, then the jet head on its way to the
outlet), none at the end; the net mass flow out of the box is 4·10⁻¹¹ of
the largest boundary flow. The plume reaches Mach 2.92 at most and
43.1 kPa at the least, no cell is hotter than the total temperature of
the inlet (1704.9 K at most against 1709.7 K), and the air stays above
296 K. The eddy viscosity of the wide plume reaches 2·10⁵ times that of the
air; at the default cap `max_viscosity_ratio = 1e5` it was held in 14 % of
the cells and the run warned (TURB008), so the case sets a higher one. As first built the case had no turbulence values for the air
that the jet draws in and the default shock sensor: its plume still
widened after 3000 outer iterations, with residuals of 10⁻⁴; both
settings came with the round jet of [gallery 524](#mach-disk). In the older
set-up `courant_acoustic_start = 5` (stage AS9b,
[gallery 403h](#start-from-coarse)) cut the limited outer iterations
from 457 to 215.

**What changed.** A steady run of the all-speed form with the coupled
algorithm takes a pseudo-time step per cell,
Δτ_P = Co V_P/Σ(|ṁ|/ρ + U|S|): every cell marches at its own Courant
number (local time stepping), in momentum, continuity, energy and
turbulence. U is the reference speed of low-Mach preconditioning: the
speed of sound where the flow is fast or a pressure wave crosses a face,
the flow speed (at least 0.3 times the largest of the run) where it is
slow, so the low-Mach cases keep large steps (`courant` 200) and the
faces that carry sound take `courant_acoustic` 20. SIMPLEC and SIMPLE
keep their relaxation, a step per cell of its own. The
energy equation stores the total enthalpy in pseudo time; with the
enthalpy alone the jet reached three times its total temperature. Cells
whose pressure or temperature would fall by more than a fifth in one
outer iteration take that fifth and half their step (`[solver.limits]`,
counted as CMP013); a run that still limits a cell at its end is not
converged. The start velocity and pressure take expressions of x, y and
z, a steady run writes fields at chosen iterations (`fields_at`), and a
run that fails with a negative pressure or temperature (CMP003) now
names the lowest cell, counts the cells and leaves the last valid
fields and the report of a diverged run.

**Checks.** The step per cell is the default of every steady coupled
all-speed run: the gas film still meets the Reynolds equation of a gas
film (36, 98 and 315 outer iterations on its three meshes, 27, 74 and
247 with the global step), the TMR plate at Mach 0.8 the recovery
temperature and the friction of van Driest (848 iterations, 906 before),
the coupled cavity at Mach 0.003 the flow of SIMPLEC, and the gas film
on two and four ranks the bits of one rank. All 56 tests of the
all-speed form pass. The Mach-disk position of under-expanded jets
against measurements is [gallery 524](#mach-disk). More in
[recipe 403d](../recipes/energy.md#all-speed-jet-start).

```
cargo build --release -p foehncraft-cli
python3 examples/meshes/jet_plume.py examples/meshes/jet_start.su2 --small
target/release/foehn flow examples/cases/flow/underexpanded_jet_start.toml --out output/jet_start
pip install matplotlib h5py numpy
python3 -m tools.plot.jet_start docs/figures/gallery output/jet_start
```

---

<a id="low-mach-contact"></a>
## 403g. Hydrogen pushes hot air along a tube in the low-Mach form: the contact keeps its temperatures and its speed

<img src="../figures/gallery/hydrogen_air_contact.png" alt="Two charts. Top: the tube between x = 0.45 and 0.75 m at 20 ms. A red temperature curve rises from 300 K on the left to 560 K on the right through an S-shaped front between x = 0.575 and 0.615 m, close to a grey dashed step at x = 0.6 m (the exact contact); a blue curve, the hydrogen mass fraction, falls from 1 to 0 over a few cells at x = 0.6 m; a green curve, the velocity over 10 m/s, stays at 1 with a step of 2 % at the contact. Bottom: the velocity of the air at x = 0.9 m over the 20 ms of the run against a grey dashed line at 10 m/s: an orange saw-tooth between 9.8 and 10.25 m/s (hydrogen at 300 K, air at 560 K), one tooth for each cell the contact crosses, and a purple line that stays within 0.02 m/s of 10 m/s (both gases at 300 K)" width="1100" height="800">

**A contact in the low-Mach form (stage AS8c).** In
`hydrogen_air_contact.toml` hydrogen at 300 K enters a tube of 1 m at
10 m/s and pushes air at 560 K ahead of it; the right end is open. The
exact solution is the start state carried along: the contact moves at
10 m/s, the two gases keep their temperatures, the velocity stays
10 m/s everywhere. The density of the mixture, p₀ M(Y)/(R T), jumps by
a factor of eight at the contact. The upper chart is the tube at 20 ms:
temperature, hydrogen and velocity across the contact. The lower chart
is the air 0.3 m behind it, every time step; the saw-tooth has one tooth
per cell the contact crosses. 800 steps of 25 µs on 400 cells, about two
minutes.

**What changed.** Three things the all-speed form already had, or got
in section 9.14 of the step page, now hold for the low-Mach forms of a
species mixture too: the energy convects the enthalpy of the
composition the species carry through a face, the density of a face is
that of the same composition, and in a time step the species rows store
ρY conservatively. Without the last one the air behind a contact of
hydrogen and air at 300 K jumped between 3 and 19 m/s from one step to
the next; the air beside the contact of the picture came out 587 K for
560 K without the first.

| Contact carried at 10 m/s, 20 ms | Before | Now |
|---|---|---|
| hydrogen 300 K, air 560 K: temperature at the contact | 299.7 to 586.9 K | 300.00 to 560.00 K |
| the same: air at x = 0.9 m, from step 41 on | 9.65 to 10.83 m/s | 9.80 to 10.25 m/s |
| both at 300 K: air at x = 0.9 m | 3.2 to 19.0 m/s | 9.987 to 10.016 m/s |
| mass account of a step, largest | 3·10⁻⁷ | 7·10⁻¹⁰ |

**Limits found.** With gases of different temperatures the velocity
still moves by about 2 % as the contact crosses a cell: the part of the
temperature, which one gas with the same density ratio shows as well in
the all-speed form. These changes move the results of every low-Mach
species mixture a little (reacting flows, sprays, fog); their tests and
catalogue cases keep their bands. More in
[recipe 403g](../recipes/energy.md#low-mach-contact).

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/hydrogen_air_contact.toml --out output/h2_contact
target/release/foehn flow examples/cases/flow/hydrogen_air_contact.toml --out output/h2_contact_300 \
    --set energy.initial=300.0
pip install matplotlib
python3 -m tools.plot.hydrogen_air_contact docs/figures/gallery output/h2_contact output/h2_contact_300
```

---

<a id="mach-disk"></a>
## 524. The Mach disk of a round under-expanded jet against its measured place

<img src="../figures/gallery/round_jet_fields.png" alt="Two round jets, cut through the axis, Mach number above it and temperature below. Each jet bulges out of the nozzle, speeds up from Mach 1 to about 4 and cools from 300 to about 60 K, and ends in a flat shock across the axis that stands just behind the dashed line of the measured position; behind the shock a slow, warm core runs inside a fast ring." width="800" height="710">

<img src="../figures/gallery/round_jet_disk.png" alt="Left: Mach number along the axis for 10 and 15 times the ambient pressure, rising along one common curve and falling through the disk close to the dashed measured positions. Right: computed distances of the disk against pressure ratio, a little above the two measured laws." width="800" height="331">

**A jet with a measured shock (step 33, stage AS9, check V10).** Air at
300 K from a reservoir at 10 or 15 times the ambient pressure leaves a
round nozzle at Mach 1. Outside it expands to Mach 4 and more and cools
to 61 K; the pressure of the still air turns it back in the barrel
shock, and a shock square to the flow, the Mach disk, closes the barrel.
Its distance from the exit follows a simple measured law,
x/D = 0.67 √(p₀/pₐ) (Ashkenas & Sherman 1966), which makes this jet the
standard check of a solver for strong expansions and shocks. The runs are
axisymmetric on a wedge of 2 degrees, steady, with k-ω SST:

| p₀/pₐ | measured x/D | 30 cells across the exit | 40 cells (the case) |
|---|---|---|---|
| 10 | 2.119 | 2.259 (+6.6 %) | 2.153 (+1.6 %) |
| 15 | 2.595 | 2.706 (+4.3 %) | 2.681 (+3.3 %) |
| 20 | 2.996 | 3.163 (+5.6 %) | does not settle |

The computed disk stands a little downstream of the measured one and
comes closer on the finer mesh: the shock is spread over about six cells.
At a ratio of 20 the jet settles on 30 cells across the exit but not on
40: the gas just ahead of the disk loses entropy near the axis and its
Mach number spikes. That limit is open.

**What it took.** Three findings on the way, all in
[the step page, section 9.18](../requirements/step33-all-speed-compressible.md):
the energy equation booked friction heat on the planes of the wedge,
which have no shear, and the axis broke down; the still air needs its own
turbulence values where the jet draws it in, or its eddy viscosity feeds
itself and moves the disk 10 to 19 % downstream; and ω stuck at its lower
limit in the cells where that air enters. With them the residuals of
the two jets fell to 10⁻⁸ (ratio 15) and 10⁻⁵ (ratio 10). They do not
always stay there: a few cells on the axis ahead of the disk can disturb a
settled run. The case therefore takes smaller steps for the sound
(`courant_acoustic = 5`) and a more sensitive shock sensor (0.0003) than
the runs of the table; the disk stands at the same place (2.681), and three
of five runs with tiny changes of the reservoir still jumped back once, to
some 10⁻⁴. That is open too. More in [recipe 524](../recipes/energy.md#mach-disk).

```
cargo build --release -p foehncraft-cli
python3 examples/meshes/round_jet.py examples/meshes/round_jet.su2 --cells 40
target/release/foehn flow examples/cases/flow/underexpanded_round_jet.toml --out output/jet_15 --threads 4
target/release/foehn flow examples/cases/flow/underexpanded_round_jet.toml --out output/jet_10 --threads 4 \
    --set boundary.nozzle_inlet.total_pressure=1013250.0
python3 -m tools.plot.round_jet --disk output/jet_10 output/jet_15
pip install matplotlib h5py numpy
python3 -m tools.plot.round_jet docs/figures/gallery output/jet_10 output/jet_15
```

---

<a id="exhaust-valve"></a>
## 552. An exhaust valve: choked in its gap, supersonic in the port, and opening while the cylinder empties

<img src="../figures/gallery/poppet_valve_bench.png" alt="Three rows for lifts of 1, 4 and 6 mm, Mach number on the left and pressure on the right, in a cut through the axis. At 1 mm a thin jet with shock cells clings to the back of the valve; at 4 mm a supersonic jet fills the lower two thirds of the pipe with slow gas above it; at 6 mm the whole pipe is supersonic, with a fan and an oblique shock from the seat." width="800" height="679">

<img src="../figures/gallery/poppet_valve_blowdown.png" alt="Four pictures of the Mach number while the valve moves away from its seat, at 2.0, 4.0, 6.0 and 7.1 mm and 4.9 to 4.1 bar in the cylinder: first a jet along the valve's back, then a flow of up to Mach 3 that reaches the pipe's wall and fills the pipe." width="800" height="429">

<img src="../figures/gallery/poppet_valve_curve.png" alt="Left: the discharge coefficient over the lift, computed values on a nearly flat line at 0.96 to 0.97, measured points at 0.90 to 0.94 and one at 0.75 for the smallest lift. Right: cylinder pressure over seat pressure, both rising from 1.5 to 2.5, the computed line up to 0.16 below the points." width="800" height="322">

<img src="../figures/gallery/poppet_valve_mass_flow.png" alt="Left: mass flow over the lift, the computed line just below the line of a flow without losses, the measured points a quarter to a third lower. Right: the pressure in the cylinder falls from 4.97 to 4.06 bar while the valve opens." width="800" height="322">

**The first milliseconds of an exhaust stroke (step 33, stage AS9, check
V9).** When an exhaust valve opens, the gas in the cylinder still has
several bar. The gap between valve and seat is choked, and behind it the
gas shoots into the port at Mach 2 to 3. Both cases repeat a bench of
Winroth, Ford & Alfredsson (2018): a valve of 41 mm between a cylinder of
2 litres and a pipe, without an engine around it.

- **Held open at 1 to 6 mm, 3 bar.** The jet first clings to the valve's
  back and fills the pipe from 5 to 6 mm on. The mass flow over that of a flow without
  losses is 0.96 to 0.97, measured are 0.90 to 0.94 from 2 mm up: 3 to
  7 % too much. At 1 mm the bench gives 0.745, and the run 29 % more.
  Finer and coarser meshes, other shock settings and even no turbulence
  model change the computed number by half a percent. A lift 0.13 to
  0.22 mm smaller than the nominal one would explain all six points; the
  paper does not say so. This is a comparison with a known difference,
  not a validation.
- **Opening while a cylinder of 5 bar empties**, from 1 to 7.1 mm in
  4.7 ms, as at 1350 rpm. The run passes at every lift what the valve
  held at that lift passes, less up to 2 % (0.94 to 0.97 of the flow without losses): the flow
  follows the valve at once. The bench measured 23 to 30 % less than the run,
  and less than its own values at fixed lifts; its authors conclude that
  the discharge is not quasi-steady. This run does not show that, and
  the cause of the difference is open. The gas in the cylinder keeps
  to its exact isentrope within 0.003 %.
- **Paper or solver?** The solver meets the exact choked-flow and
  emptying cases within 0.3 %, and a sharp edge is checked by itself
  ([gallery 601](#sharp-edged-orifice)). The remaining difference to the
  bench is within a plausible error of the lift for the fixed valve. The
  data for the opening valve are not consistent enough to validate
  against: at one lift and choked, the measured coefficient falls from 0.67 to
  0.50 when the filling pressure rises from 300 to 500 kPa, and it moves
  away from the value of the fixed valve the slower the valve opens. The
  authors take both for unsteady physics; this is our reading. The points are in
  [section 9.25](../requirements/step33-all-speed-compressible.md) of step 33.
- **The mesh** is one block of quadrilaterals from a script, for any lift
  from 1 to 8 mm. In the second case it moves with the valve by one
  formula in the case file. The paper has no dimensioned drawing: the
  shape of valve and seat is read off a sketch in it, to about 0.05 mm,
  which is 5 % of the gap at 1 mm of lift and 1 % at 4 mm.

How to set it up: [recipe 552](../recipes/energy.md#exhaust-valve).

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/poppet_valve_bench.toml
for lift in 1 2 3 5 6; do
  python3 examples/meshes/poppet_valve.py examples/meshes/poppet_valve_$lift.su2 --lift $lift
  target/release/foehn flow examples/cases/flow/poppet_valve_bench.toml --out output/valve_$lift \
    --set mesh.file="\"../../meshes/poppet_valve_$lift.su2\""
done
target/release/foehn flow examples/cases/flow/poppet_valve_blowdown.toml
pip install matplotlib h5py numpy
python3 -m tools.plot.poppet_valve --numbers output/poppet_valve_bench --blowdown output/poppet_valve_blowdown
python3 -m tools.plot.poppet_valve docs/figures/gallery output/valve_1 output/valve_2 output/valve_3 \
  output/poppet_valve_bench output/valve_5 output/valve_6 --blowdown output/poppet_valve_blowdown
```

---

<a id="sharp-edged-orifice"></a>
## 601. A sharp-edged orifice: the narrowed jet against an exact solution and against measurements

<img src="../figures/gallery/orifice_fields.png" alt="Three rows for pressure ratios of 1.5, 2 and 3, Mach number in a cut through the axis. The gas leaves the edge of the hole, the jet narrows behind the plate and then runs straight with a growing mixing layer; at 1.5 it stays below Mach 0.8, at 2 it is just above Mach 1, at 3 it is supersonic and pulses in weak shock cells." width="800" height="845">

<img src="../figures/gallery/orifice_coefficient.png" alt="Flow coefficient over the pressure ratio. For the slot the computed points lie on the exact curve, which ends at Mach 1. For the round hole they lie inside the band of 2 % around the measured curve, from 0.67 at a ratio of 1.5 to 0.81 at 3." width="800" height="468">

**How narrow is the jet behind a sharp edge? (step 33, stage AS9, check
V17.)** Gas cannot turn round a sharp edge. It leaves the plate there,
and the jet behind it is narrower than the hole: that, not friction, sets
the flow through orifices, valves and leaks. The other checks of the
all-speed solver have smooth walls, so this one tests the separation by
itself. The number is the flow coefficient, the mass flow over that of a
flow without losses through the whole opening.

- **A slot, against an exact solution.** S. A. Chaplygin calculated the
  plane jet of a gas out of a very large vessel in 1902, up to Mach 1 on
  its edge. Computed and exact on 6 333 cells: 0.680 and 0.679 at a pressure ratio of
  1.43 (+0.2 %), 0.715 and 0.713 at 1.67 (+0.2 %), 0.747 and 0.745 at 1.89 (+0.4 %).
- **A round hole, against measurements** of Callaghan & Bowden (NACA TN
  1947, 1949), 15.9 mm in a plate of 1.6 mm; their flow meter was
  accurate to 2 %. Computed and measured on 20 664 cells: 0.675 and 0.669 at a ratio of
  1.5 (+0.8 %), 0.745 and 0.739 at 2 (+0.9 %), 0.783 and 0.778 at 2.5 (+0.5 %),
  0.801 and 0.805 at 3 (−0.5 %).
- **The shock flux must stay off at the edge.** The pressure falls steeply there without a
  shock. With `blending_threshold = 0.001`, right for the shock cells of
  a strong jet, the hybrid flux takes that fall for a shock, drops to first order
  and widens the jet: 8.5 % too much flow through the hole at a ratio of
  1.5 on 5 490 cells, 3.3 % on 20 664. At 0.05 the same
  meshes give +0.9 and +0.8 %.
- **What it means for the exhaust valve** ([gallery 552](#exhaust-valve)):
  the solver gets the separation at a sharp edge right within 0.9 %, less than the
  measurement can tell. The way the jet leaves an edge is therefore not what
  separates the valve from its bench. Bubbles that close again on the seat are
  not covered by this check. The valve passes the same at every threshold
  from 0.001 to 0.05.

Case files: `examples/cases/flow/sharp_edged_orifice.toml` (ratio 3) and
`sharp_edged_slot.toml` (ratio 1.43); meshes from
`examples/meshes/orifice.py`; 800 outer iterations, 5 minutes and 1 minute on
one core. How to set up such a case: [recipe
601](../recipes/energy.md#sharp-edged-orifice).

---

<a id="water-hammer"></a>
## 539. Water hammer, and a vessel that is not meshed

<img src="../figures/gallery/water_hammer.png" alt="Left: a map of the pressure in a pipe over place and time, red and blue wedges in turn that start at the valve and run to the reservoir and back. Right: the pressure at the valve, a square wave between 5 and 35 bar on the dashed exact line." width="800" height="433">

<img src="../figures/gallery/nozzle_fills_vessel.png" alt="Left: the Mach number along a nozzle over the time: supersonic colours behind the throat end at a shock that walks from the back of the nozzle towards the throat along the dashed exact line. Right: the pressure in the vessel rises on the straight exact line." width="800" height="433">

**Liquids that carry sound, and vessels behind an outlet (step 33, stage
AS10).** Two additions to the all-speed form, each against an exact
solution:

- **Water hammer.** Water flows with 1 m/s through a pipe of 10 m, and a
  valve at its end shuts within a millisecond. The pressure behind the
  front rises by ρ c Δu = 14.79 bar (Joukowsky 1898), the front runs to
  the reservoir with the speed of sound and comes back with its sign
  turned. Computed: the rise to 0.03 %, the fall to 0.1 %, the period
  4 L/c to 0.07 %; the pressure at the valve differs from the exact one by
  1.1 % of the rise (root mean square over two periods), with an overshoot
  of 7 % for a few steps where the front ends.
- **A vessel behind an outlet.** `plenum` gives a pressure outlet a volume
  instead of a fixed pressure: a receiver, a manifold or a crank case
  that needs no mesh. Here a nozzle fills one of 0.6 litres. The pressure
  rises with 0.997 of the exact rate of the choked flow (the nozzle
  itself fills as well, 0.7 % of the vessel), and the shock walks
  back to the throat along its exact place. A tube with a vessel of its
  own volume at the end (`plenum_resonator.toml`) swings with its exact
  tone, tan(k L) = −k V/A, to 0.01 %, and with 99.95 % of its strength after two
  periods.

How to set both up: [recipe 539](../recipes/energy.md#water-hammer).

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/water_hammer.toml
python3 -m tools.plot.water_hammer --check output/water_hammer
target/release/foehn flow examples/cases/flow/nozzle_fills_vessel.toml
python3 -m tools.plot.plenum --filling output/nozzle_fills_vessel
target/release/foehn flow examples/cases/flow/plenum_resonator.toml
python3 -m tools.plot.plenum --resonator output/plenum_resonator
pip install matplotlib h5py
python3 -m tools.plot.water_hammer docs/figures/gallery output/water_hammer
python3 -m tools.plot.plenum docs/figures/gallery output/nozzle_fills_vessel
```

---

<a id="far-field"></a>
## 536. A far field: an airfoil at Mach 2, and a sound pulse that leaves without an echo

<img src="../figures/gallery/diamond_airfoil_fields.png" alt="Mach number around a thin diamond airfoil in a stream of Mach 2 that comes from slightly below: a slower band behind the shock at the nose on each side, stronger below, then a fast band fanning out from the middle of the airfoil, all leaving the box undisturbed along the dashed exact lines." width="800" height="633">

<img src="../figures/gallery/pressure_pulse_far_field.png" alt="Six pressure maps of a square box. Upper row, far field: a red ring with a green ring inside grows, drifts to the upper right and leaves the box, with almost nothing behind it. Lower row, fixed pressure: blue bands come back from the top and the right side when the ring reaches them." width="800" height="522">

**One boundary for the open air (step 33, stage AS10).** A flow in the
open needs a box that ends somewhere, and the end must not be felt.
`type = "far-field"` takes the stream far away and lets every face find
out by itself whether gas enters or leaves, below or above the speed of
sound. Both pictures have an exact solution:

- **A diamond airfoil** (10 % thick) at Mach 2 and 3 degrees of
  incidence. All four sides of the box are the same far field, and the
  incidence is only in its velocity: turning the wing needs no new mesh.
  The pressures on the four faces are 1.163, 0.593, 1.598 and
  0.853 of that of the stream (exact 1.162, 0.595, 1.597, 0.858), the lift
  0.2 % below and the wave drag 0.4 % above the exact shock-expansion
  solution.
- **A round pressure pulse** in a stream of Mach 0.5 along the diagonal of
  the box, the benchmark of Tam & Webb (1993) for open boundaries.
  Over 2 ms the pressure stays within 4 % of the pulse of the exact
  solution at every point of the box (0.8 % root mean square), although the
  ring meets the sides at every angle. The lower row has the usual conditions, a given
  velocity where the stream enters and a given pressure where it leaves:
  the ring comes back, and the difference grows to 22 %.

Settings, and where not to use it (behind a body and around a jet in
still air), in [recipe 536](../recipes/energy.md#far-field).

```
cargo build --release -p foehncraft-cli
python3 examples/meshes/diamond_airfoil.py examples/meshes/diamond_airfoil.su2
target/release/foehn flow examples/cases/flow/diamond_airfoil_mach2.toml
python3 -m tools.plot.diamond_airfoil --forces output/diamond_airfoil_mach2
target/release/foehn flow examples/cases/flow/pressure_pulse_far_field.toml
python3 -m tools.plot.pressure_pulse --errors output/pressure_pulse_far_field
target/release/foehn flow examples/cases/flow/pressure_pulse_fixed_outlets.toml
pip install matplotlib h5py
python3 -m tools.plot.diamond_airfoil docs/figures/gallery output/diamond_airfoil_mach2
python3 -m tools.plot.pressure_pulse docs/figures/gallery output/pressure_pulse_far_field output/pressure_pulse_fixed_outlets
```

---

<a id="start-from-coarse"></a>
## 403h. A fine mesh started from a run on a coarser one: the conservative hand-over of the fields, and a strong jet on 171 400 and 381 500 cells

<img src="../figures/gallery/start_from_mach.png" alt="Three maps of the Mach number of the under-expanded jet stacked, x from −0.28 to 1.6 m and y from −0.35 to 0.35 m, on a rainbow scale from 0 (blue) to 3 (red), white lines at Mach 1. Top, the old run on 31 284 cells: the plane nozzle on the left, a plume about 0.2 m wide with dark red cores between x = 0.15 and 0.45 m and around x = 0.9 m, orange waists at 0.6 m and 1.25 m, green and cyan mixing layers, the air blue; the cells show as small steps at the nozzle lip. Middle, the same fields handed over to 171 400 cells in the first outer iteration: the same picture, smoother. Bottom, the end of the run on 171 400 cells: the same plume with sharper shock cells, an X of crossing shocks at x = 0.1 m and a diamond pattern between 0.15 and 0.45 m in red, the waist at 0.6 m narrower, the cores at 0.9 m and the mixing layers as before" width="705" height="765">

<img src="../figures/gallery/afterburner_plume_hero.jpg" alt="The same plume on 171 400 cells rendered with MurmelCraft, x from 0 to 1.17 m, on a black background, coloured by the gas temperature on an inferno scale from 300 K (black): the jet enters from the left, oblique shocks from the nozzle lip cross in a bright X near the exit and form a chain of diamonds, the core cools behind them and heats again in a bright red shock cell half way along, and the plume widens to the right into dark purple mixing layers" width="900" height="386">

<img src="../figures/gallery/start_from_temperature.png" alt="The temperature of the plume at the end of the run on 171 400 cells on a rainbow scale from 150 K (blue) to 1750 K (red): the nozzle red at its inlet, orange and yellow behind the throat, green at the exit; the plume green and turquoise (600 to 900 K) with lighter diamonds between x = 0.1 and 0.45 m and yellow-green patches at 0.6 m, 1.2 m and 1.5 m; a thin black line, the edge of the hot gas, waves along both sides at |y| = 0.07 to 0.11 m; turquoise and dark blue mixing layers widen to the right into the air at 300 K" width="705" height="293">

**Why.** The jet of [gallery 403d](#all-speed-jet-start) starts from
still air on 31 284 cells. On finer meshes of the same box it did not
(step 33, stage AS9b): the starting vortices of the jet emptied their
cores to near vacuum (16 K) whatever the acoustic Courant number, and ω
grew without a bound at the front of the turbulent gas in still air
(10¹⁷). A fine mesh now starts from the converged run on a coarser one.

**What changed.** `[initial.from]` names the mesh, the `fields.vtkhdf`
and the overlaps of an old run on another mesh of the same domain;
`kofl motion transfer` (KoflCraft) clips every pair of cells of the two
meshes and writes the volume and centroid of their overlap, the
conservative transfer of the engine hand-over. The new cells take the
density with its limited second-order reconstruction, the velocity, k
and ω per unit mass, the temperature from ρT and the absolute pressure
as the volume mean: mass and momentum are kept, and every new cell of an
ideal gas satisfies its equation of state. The turbulence step of a
steady all-speed run is bounded where the gas is at rest, and the
positive cross diffusion of k-ω SST is taken by its tangent (implicit
where it grows ω), the same converged result. An acoustic Courant number
that grows from `courant_acoustic_start` may calm a violent start; it is
off by default, since it slows a run that converges inside the ramp
(the supersonic nozzle of the checks 322 outer iterations instead of
178).

**The plume.** The converged plume on 31 284 cells (top) handed to
171 400 cells (middle) is the same picture on the finer mesh. The run on
171 400 cells (2500 outer iterations, second order) resolves what the
coarse run smeared: the oblique shocks from the nozzle lip cross on the
axis at x = 0.1 m and form diamonds up to x = 0.45 m (bottom). The first
three shock cells on the axis (x = 0.25, 0.42 and 0.90 m) move by less
than 0.6 % of their distance from the exit over the last 1000 outer
iterations; the plume reaches Mach 3.01, 293 to 1705 K (the nozzle's
total temperature is 1709.7 K). The run needs
`[compressible] blending_threshold = 0.001`: with the default 0.005 the
shock sensor of the hybrid flux misses the shock crossings on the axis
of the finer mesh, the second-order flux loses entropy there (148 J/(kg K)
below the core of the jet) and the plume runs away within 250 outer
iterations (Mach 30, 10 K); with 0.001 the loss is 3 to 6 J/(kg K).
The picture of the plume above is this run, rendered with MurmelCraft
(`tools/render/afterburner_plume.json`). On 381 500 cells, started from the end of the
run on 171 400, the plume stays calm for 300 outer iterations and then
loses entropy again in its first shock cells, now off the axis and where
the shock flux acts (Mach 3.5 and 213 K at x = 0.43 m by outer iteration
600): the finest mesh needs more than the threshold, a later item.

**Checks.** The gas film of check V6b on 200 × 32 cells started from its
run on 100 × 16 reaches its mass flow in 57 outer iterations instead of
98 from rest (`a_fine_gas_film_starts_from_the_coarse_one`); the unit
tests hand a coarse run to a fine mesh with its mass and momentum kept to
rounding, and refuse transient cases, restarts, ranks, moving meshes and
the potential-flow start (RUN027). The counts of the all-speed checks of
AS9a stay within 3 %. More in
[recipe 403h](../recipes/energy.md#start-from-coarse).

```
cargo build --release -p foehncraft-cli
python3 examples/meshes/jet_plume.py output/jet_coarse.su2 --coarse --wide
kofl motion transfer examples/meshes/jet_start.su2 output/jet_coarse.su2 output/xfer \
    --thickness 0.01 --closure 0.05
target/release/foehn flow examples/cases/flow/underexpanded_jet_start.toml --out output/jet_start
# a copy of the case with [mesh] file = output/jet_coarse.su2, [compressible]
# blending_threshold = 0.001, [solver] max_iterations = 2500,
# [solver.pseudo_time] courant_acoustic_start = 5, [output] fields_at = [1] and
# [initial.from] mesh = "examples/meshes/jet_start.su2",
# fields = "output/jet_start/fields.vtkhdf", transfer = "output/xfer/transfer.h5"
target/release/foehn flow jet_coarse.toml --out output/jet_coarse
pip install matplotlib h5py numpy
python3 -m tools.plot.start_from docs/figures/gallery output/jet_start/fields.vtkhdf output/jet_coarse
murmel run --script tools/render/afterburner_plume.json   # MurmelCraft
```

---

<a id="natural-convection"></a>
## 272. Natural convection benchmarks: a heated square cavity at Ra 10³ to 10⁶, a vertical plate and mixed convection with flow reversal

<img src="../figures/gallery/natural_convection_cavity.png" alt="Four square cavities of air side by side, Rayleigh number 10^3, 10^4, 10^5 and 10^6, the left wall hot and the right wall cold, coloured by temperature with white streamlines: at 10^3 the temperature bands are nearly vertical and one round roll fills the cavity; with rising Ra the hot and cold layers hug the side walls, the core becomes stratified, warm above and cold below, and the roll splits into two inner cores. Right: the mean Nusselt number of the hot wall against the Rayleigh number on logarithmic axes, 1.117, 2.244, 4.521, 8.826, each with its grid convergence index between 0.004 % and 0.124 %, with the de Vahl Davis values as black crosses on the same points" width="800" height="230">

**A differentially heated square cavity (V7.15).**
`natural_convection_cavity_ra1e5.toml` is air (Pr 0.71) in a closed
square cavity, the left wall 1 K warmer and the right wall 1 K colder
than the mean, top and bottom adiabatic, with the Boussinesq force about
the mean temperature. The file is set up dimensionless so that the
gravity alone sets the Rayleigh number (Ra = g/7.1·10⁻⁴); the same file
runs Ra 10³ to 10⁶. Three nested meshes clustered to the walls (32², 64²,
128²) give the mean Nusselt number of the hot wall extrapolated to zero
cell size with its grid convergence index (our own estimate, D67): 1.1172
(GCI 0.004 %), 2.2444 (0.006 %), 4.5213 (0.019 %, order 2.13) and 8.8255
(0.124 %, order 2.12). The heat that enters through the hot wall leaves
through the cold one to round-off on every mesh. For context only, not
as a pass band (they are results of other codes, D201): de Vahl Davis
(1983) gives 1.118, 2.243, 4.519 and 8.800, and Le Quéré (1991) 8.825
at Ra 10⁶; our values lie within 0.07 %, 0.06 %, 0.05 % and 0.006 % of
the most accurate of them. With rising Ra the flow changes from one slow
round roll and nearly vertical isotherms (conduction) to thin layers
along the side walls and a stratified core in which the roll splits
into two inner cores. The coupled algorithm needs 1300 to 2700
iterations on 128² cells; the weakest flow (Ra 10³) takes the most.

<img src="../figures/gallery/natural_convection_plate.png" alt="Left: the temperature and the speed next to a vertical plate 1 m high, 5 times stretched across: a thin warm layer grows from the leading edge at height 0 and the upward velocity reaches 50 cm/s near the top. Middle: the local Nusselt number along the plate rising like x to the power 3/4, the computed curve on top of the dashed similarity solution, with the extrapolated values at 0.25, 0.5 and 0.75 m 0.37 %, 0.31 % and 0.26 % below it. Right: the velocity and temperature across the layer at mid height in similarity form, the cell values on the curves of the similarity solution" width="800" height="288">

**Free convection along an isothermal vertical plate (V7.12).**
`natural_convection_plate.toml` holds a plate 1 K above the ambient,
Pr 0.71, Grashof number 10⁸ over its height. The ambient at rest enters
through the bottom and the far side (total pressure 0, which with gravity
is the ambient's own hydrostatic pressure, D153) and leaves through the
top. The reference is the similarity solution of Ostrach (1953),
Nu_x = 0.50209 (Gr_x/4)^¼, which `tools/verification/ostrach.py` solves
by shooting (it gives Ostrach's tabulated 0.5046 at Pr 0.72). Three
meshes graded to the wall and to the leading edge give the local heat
flux at 0.25, 0.5 and 0.75 m with GCI 0.03 %, 0.02 % and 0.01 %; the
extrapolated Nu_x is 0.37 %, 0.31 % and 0.26 % below the similarity
solution, inside the band of 1 %. That small gap is the boundary-layer
approximation of the theory, not a mesh error: it shrinks with
Gr_x^(−¼) along the plate. Across the layer the velocity and the
temperature fall on the similarity profiles F′(η) and H(η).

<img src="../figures/gallery/mixed_convection_channel.png" alt="Left: the vertical velocity in a periodic piece of a vertical channel on a perturbed mesh, rising fast next to the hot wall on the left and falling next to the cold wall on the right. Middle and right: the vertical velocity across the channel, every cell on the exact curve, with the net flow up (the flow reverses next to the cold wall) and down (the flow reverses next to the hot wall), observed orders 2.14 and 2.08" width="800" height="256">

**Fully developed mixed convection with flow reversal (V7.9).**
`mixed_convection_channel.toml` is the buoyant slot of [gallery
186](#buoyancy) with a net flow: a periodic pair holds the mass flow, a
hot wall and a cold wall face each other, gravity points along the
channel. The Boussinesq momentum equation is then linear, and the exact
profile (Aung & Worku 1986) is the Poiseuille parabola plus the cubic of
the slot, which the `buoyant-slot` solution now takes with a
`mean_velocity`. At Gr/Re = 200, well above the reversal limit 72, the
fluid rises fast at the hot wall and falls along the cold one while the
net flow goes up; with the mass flow reversed it is the other way round.
On meshes perturbed by 15 % the velocity error falls at second order
both ways (2.14 and 2.08).

```
cargo build --release -p foehncraft-cli
C=examples/cases/flow/natural_convection_cavity_ra1e5.toml
target/release/foehn flow $C --out output/cav1e3 --set 'gravity.vector=[0,-0.71,0]'
target/release/foehn flow $C --out output/cav1e4 --set 'gravity.vector=[0,-7.1,0]'
target/release/foehn flow $C --out output/cav1e5
target/release/foehn flow $C --out output/cav1e6 --set 'gravity.vector=[0,-710,0]'
target/release/foehn flow examples/cases/flow/natural_convection_plate.toml --out output/plate
M=examples/cases/flow/mixed_convection_channel.toml
target/release/foehn flow $M --out output/up
target/release/foehn flow $M --out output/down \
    --set 'boundary.ymin.mass_flow=-2.5e-4' --set 'analytic.mean_velocity=-5e-3'
pip install matplotlib h5py numpy scipy
python3 -m tools.plot.natural_convection docs/figures/gallery output/cav1e3 output/cav1e4 \
    output/cav1e5 output/cav1e6 output/plate output/up output/down
```

---

<a id="start-values"></a>
## 221. Start values per region and per fluid part: every domain of an exchanger starts on its own

<img src="../figures/gallery/start_values_two_parts.png" alt="Top: the start temperature of a parallel-plate counterflow exchanger 0.5 m long, the height stretched 25 times: the water channel below in red at 340 K, the steel plate in light grey at 320 K, the oil channel above in blue at 300 K. Middle: the start pressure of each fluid part relative to its own operating pressure: the water channel dark at 0 Pa, the oil channel rising from dark at x = 0 to yellow at 46 Pa at x = 0.5 m. Bottom left: the oil pressure along the middle of its channel, the start (Laplace) and the converged line on top of each other, straight from 0 to 46 Pa. Bottom right: the energy residual of the run with the start per region and part reaching 1e-9 after 2251 iterations, the run from a uniform start after 2616" width="1210" height="1045">

**What starts where.** In a case of several domains every region gets its
own start values (D238), so that no domain starts far from its operating
state. `[regions.<name>.initial]` takes `velocity`, `pressure`,
`temperature`, `k` with `omega` or `epsilon` (numbers or expressions of
x, y, z), before the case-wide `[initial]` and `[energy] initial`; a
solid region takes `temperature` only (REG007). `temperature = "inlet"`
starts a fluid region at the temperature of the inlets of its fluid part
(weighted by their inflow; exactly the inlet value when there is one).

**The pressure of every part.** Without a start pressure every fluid part
starts from its own pressure boundaries: at their value when they all
have one, else on the solution of a Laplace equation with those values on
them and zero normal gradient elsewhere (a total-pressure boundary counts
with its total pressure: the fluid starts at rest). With absolute
pressure values (D239) the parts' own outlets are their operating
pressures, so the half bar between the water and the oil never reaches
the pressure correction. Not with `[initial] pressure` (it stays the
start of every cell), a reference cell, or gravity (the hydrostatic start
per part comes later, with the variable density of several fluids).

**The case.** `cht_two_fluids_start.toml` is the water / oil exchanger of
gallery 220 with the oil driven by a total pressure 46 Pa above its outlet
at 1.5 bar. The water and the oil start at their inlet temperatures, the
plate at 320 K; the oil starts on the straight pressure line between its
inlet and outlet, which is already its fully developed solution. The log
says what started where, and `flow.json` holds the same as
`start_values`:

```
[REG010] start values, part 2: pressure (absolute) 150000.115 to 150045.885 (Laplace solve between 2 boundaries (oil_out, oil_in; 1318 CG iterations, residual 7.3e-13))
[REG010] start values, region oil: temperature 300 (inlet (oil_in))
[REG010] start values, region plate: temperature 320 (given)
[REG010] start values, region water: temperature 340 (inlet (xmin))
```

From the uniform start (every cell at 320 K and its part's outlet
pressure) the same case needs 2616 iterations to the criterion 1e-9, from
the start per region and part 2251. A restart replaces all start values.

| | |
|---|---|
| Code | `foehncraft_flow::start` (`flow_fields`, `temperature`, `turbulence`, `validate`), D238 |
| Case file | `flow/cht_two_fluids_start.toml` |
| Tests | `crates/foehncraft-flow/tests/start_values.rs` (`every_region_and_part_starts_on_its_own`, `region_tables_are_checked`), `start::tests` (`a_part_between_two_pressures_starts_on_the_laplace_solution`, `one_outlet_at_zero_keeps_the_start`) |
| Recipe | [221](../recipes/energy.md#start-values) |

The start fields come from the case with `max_iterations = 0`, the uniform
start from its gauge twin with `[initial] pressure = 0` and no region
tables:

```
target/release/foehn flow examples/cases/flow/cht_two_fluids_start.toml --out output/start_run
sed 's/max_iterations = 3000/max_iterations = 0/' examples/cases/flow/cht_two_fluids_start.toml > output/start0.toml
target/release/foehn flow output/start0.toml --out output/start0
pip install matplotlib h5py numpy
python3 -m tools.plot.start_values docs/figures/gallery output/start0 output/start_run output/uniform
```

<a id="ledger"></a>
## 238. The conservation ledger as data: a heated cavity's mass, kinetic and thermal accounts

<img src="../figures/gallery/ledger_cavity.png" alt="Three panels for the heated lid-driven cavity. Left: the kinetic-energy account as horizontal bars: the lid work in blue, the viscous dissipation in red, the storage zero. Middle: the thermal-energy account: the heat the lid at 310 K brings in and the heat the bottom at 300 K takes out in blue, nearly equal and opposite, the storage zero. Right: the closure of the mass, kinetic-energy and thermal-energy accounts, the imbalance over the largest term on a logarithmic axis: mass and thermal energy at round-off, the kinetic-energy account at 1.5e-2, the numerical dissipation of the scheme" width="1210" height="360">

**What it is.** Every conserved quantity of a run is an *account* of named
rows (D119): `quantity`, `unit`, `region`, the `content` at the end, the
`storage`, and the `terms`, each with its kind (`boundary`, `source`,
`dissipation`, `exchange`), its name, its boundary and, for an exchange,
the id of its pair. One routine closes every account (imbalance = storage −
contributions), so a new module adds a quantity without a new struct. The
solver books mass, kinetic energy and, with the energy equation, thermal
energy; `result.json` holds them under `solves[].balance.last.ledger`
(additive, D80), with `pairs` for the residual of every exchange pair.

**Why it matters for the sprays.** A module books its rows with
`Rates::book`: the gas side of the spray adds an exchange term to the
`mass`, `momentum x` … and `thermal energy` accounts, the parcels form
accounts of their own, and the two sides of a pair cancel to the bit. The
unit test `a_closed_box_with_a_spray_closes_every_step_and_the_run` is the
closed-box check of the first spray case with a stand-in module: gas mass,
momentum and heat gain what the parcels lose, every account closes to
round-off in every step and over the run.

**The case.** `cavity_heated.toml` (gallery 154), a Re = 100 cavity with
the lid at 310 K and the bottom at 300 K. The ledger rows of the kinetic
energy are the lid work and the dissipation; those of the thermal energy
are the heat flows of the lid and the bottom.

| | |
|---|---|
| Code | `foehncraft_flow::balance` (`Account`, `Term`, `Rates::book`, `AccountReport`, `thermal_account`), D119 |
| Case file | `flow/cavity_heated.toml` |
| Tests | `balance::tests` (`a_closed_box_with_a_spray_closes_every_step_and_the_run`, `module_rows_close_with_the_carrier_accounts`, `a_missing_partner_shows_in_the_pair_residual`, `the_thermal_account_closes_like_the_heat_balance`), `tests/energy.rs` (`the_thermal_account_is_the_heat_balance_as_data`) |
| Recipe | [238](../recipes/energy.md#ledger) |

```
target/release/foehn flow examples/cases/flow/cavity_heated.toml --out output/cavity_heated
pip install matplotlib
python3 -m tools.plot.ledger_chart docs/figures/gallery output/cavity_heated
```

---

<a id="first-law"></a>
## 387c. The first law of a conjugate case: energy in, out, sources, work and storage, per region and over the run

<img src="../figures/gallery/first_law_heated_wall.png" alt="Three waterfall charts of the energy over the 3000 s run of the heated wall switched on. Each starts with a blue bar of the energy that came in, a red bar of what went out, small orange and green bars of the sources and the work, a purple bar of what was stored and a black line at zero for the balance. Domain, total energy: 702 kJ in, 656 kJ out, 45.7 kJ stored, balance 0.018 J, the numerical dissipation of the kinetic energy (2.5e-8). Fluid: 657 kJ in, of it 435 kJ from the wall through the interface, 656 kJ out, 476 J stored, balance 5e-8 J. Wall: 480 kJ from the heater, 435 kJ into the fluid, 45.2 kJ stored, balance −6e-8 J" width="1386" height="440">

**What it is.** On top of the ledger (gallery 238) every run with the
energy equation prints and writes its energy balance in the notation of
the first law:

    Balance = E_in − E_out + E_source + E_work − dE/dt

for the whole domain in total energy (thermal plus kinetic) and, in a
conjugate case, for every fluid and solid region in thermal energy. E_in
and E_out are positive and list each boundary and term (conduction,
enthalpy and kinetic energy carried by the flow, thermal radiation, the
stream of a periodic heat-flux pair); E_source the volume terms (heat
sources, the heat release of reactions as its own row (387d), radiation, latent heat, spray
and circuit exchange, and the viscous dissipation that leaves the kinetic
energy); E_work the pressure and viscous work at the boundaries, turning
walls and shafts included, body forces and the drives of periodic pairs;
dE/dt the change of the thermal and kinetic content. An interface is
inside the domain: it is listed with both sides and not summed, and it is a
boundary of each region it joins, so every region closes on its own. A
steady run gives the final state in W; a transient run the last step in W
and the whole run in J. The domain's balance holds the numerical
dissipation of the kinetic energy (D90), listed under it; BAL004 warns when
the rest is above `[balance] tolerance_energy`.

**The case.** The heated wall switched on (gallery 159): 160 W into a
steel wall from below, a laminar channel above it, 600 steps of 5 s. Over
the run the heater brings 480 kJ into the wall, the wall stores 45.2 kJ
and passes 435 kJ through the interface; the fluid takes them with 222 kJ
of inlet enthalpy and carries 650 kJ out. Each region closes to 1e-13,
the domain to the numerical dissipation of the kinetic energy (0.018 J of
702 kJ).

```
$ foehn flow cht_heated_wall_transient.toml
   Energy balance, first law, run of 3.0000E+03 s: wall (thermal energy)
   E_in      through the boundaries                            4.800000E+05 J
     ymin conduction                                           4.800000E+05 J
   E_out     through the boundaries                            4.347894E+05 J
     interface-wall interface heat                             4.347894E+05 J
   E_source  volume sources                                    0.000000E+00 J
   dE/dt     change of the content                             4.521063E+04 J
     thermal energy                                            4.521063E+04 J
   -------------------------------------------------------------------------
   Balance = E_in − E_out + E_source + E_work − dE/dt         -5.867332E-08 J
   relative imbalance                                            -1.222E-13
```

| Check | Result |
|---|---|
| Heated wall, transient, 600 steps | run: domain 2.5e-8 (the numerical dissipation), fluid 8e-14, wall −1.2e-13; last step: domain 1.8e-7, regions 1e-13 |
| Flue-gas channel without radiation, steady | domain −1.7e-8 (numerical dissipation −5.6e-5 W of 3.4 kW), fluid 9e-11, steel 3e-13 |
| Concentric pipes, three fluids and three solids, periodic | domain 1e-20; the six regions 1e-6 to 1e-4 (the convergence of the steady run) |

| | |
|---|---|
| Code | `foehncraft_flow::first_law` (`of`, `frame`, `markdown`, `findings`), `balance::region_accounts`, `balance::AccountSum` |
| Formats | `result.json` / `flow.json` `balance.first_law`, `first_law_run`; `balance.csv` columns `E_in` … `first_law_relative` ([interfaces.md](../interfaces.md#conservation-ledger-d88-d89-d90-part-4)) |
| Tests | `first_law::tests`, `tests/cht.rs` (`conjugate_ledger_books_interfaces_inside_and_wall_csv_in_watts`, `heated_wall_switched_on_reaches_the_steady_state`), `tests/cht_periodic.rs` (`concentric_pipes_pass_the_series_heat_flow`) |
| Recipe | [387c](../recipes/energy.md#first-law) |

```
target/release/foehn flow examples/cases/flow/cht_heated_wall_transient.toml --out output/wall_transient
pip install matplotlib
python3 -m tools.plot.first_law_chart docs/figures/gallery output/wall_transient first_law_heated_wall.png
```

---

<a id="reaction-heat"></a>
## 387d. The heat the reactions release, on a row of its own: a piloted jet flame

<img src="../figures/gallery/first_law_jet_flame_reaction.png" alt="A waterfall chart of the first-law balance of the piloted methane jet flame with the eddy dissipation model, steady, in W. A blue bar of 4.98 W of enthalpy coming in through the inlets, a long red bar of 91.5 W going out, mostly through the outlet, then a magenta bar of 91.7 W for the heat the reactions release, which brings the level back up; the work (−0.002 W) and the storage (0) are too small to see; the black line of the balance sits at 5.24 W, 5.7 % of the largest term. A legend says that the E_source bar is the reaction heat release and the other sources." width="825" height="484">

**What it is.** In a reacting flow the heat that the chemistry releases is
now a row of E_source of its own, `reaction heat release`, apart from
`heat sources` (the q''' of the case, Φ with `viscous_heating` and dp₀/dt
of a closed volume) and from `thermal radiation`. The first-law block of
the log, the tables of `flow.md`, `balance.first_law` in `result.json` and
`flow.json` (`e_reaction`, `e_radiation`: the parts of `e_source`) and the
new columns `E_source_reaction,E_source_radiation` of `balance.csv` all
carry it, for the domain and for every region. `first_law_chart` splits
the E_source bar.

With `properties = "mixture"` the ledger books the mixture as the chemistry
sees it: the enthalpy that crosses a boundary is the sensible enthalpy
h_s(T, Y) of the mixture with the mass fractions of the face, and the row
is the standard heat of reaction −Σ h°_f,i ω_i V, which those flows
balance. The energy rows take −Σ h_i(T) ω_i V; that number is listed
inside the summary (not summed), as `reaction_energy_rows` in the data.

**The case.** The piloted methane jet flame of gallery 351 with the eddy
dissipation model and the two-step mechanism of Westbrook & Dryer,
steady, 2000 iterations. The reactions release 91.76 W at the standard
state (the energy rows take 92.90 W, the chemistry summary 92.88 W); the
inlets bring 4.98 W of sensible enthalpy, the outlet carries 91.3 W out.
There is no heater: `heat sources` is zero.

```
$ foehn flow jet_flame_edm_wd2.toml
   E_source  volume sources                                    9.174585E+01 W
     reaction heat release                                     9.175716E+01 W
     viscous dissipation, lost (viscous_heating off)          -1.118536E-02 W
     pressure dilatation                                      -1.277562E-04 W
   ...
   Balance = E_in − E_out + E_source + E_work − dE/dt          5.235512E+00 W
   relative imbalance                                             5.707E-02
   Inside (listed, not summed)
     of the reactions: in the energy rows, −Σ h_i(T) ω_i       9.289768E+01 W
```

**What was open.** The numbers above are those of the temperature form
of the energy equation (`mixture_enthalpy = false`, as the commands
below run it): the balance closes to 5.7 % (BAL004 warns). Before the
mixture was booked with its own enthalpy it was 19 % (17.97 W). The rest
was in the solver: the temperature form with a varying c_p does not
conserve h_s exactly. Gallery 387e closes it (0.2 %).

| Check | Result |
|---|---|
| EDM jet flame, steady, 2000 iterations | reaction row 91.76 W, energy rows 92.90 W, chemistry 92.88 W; heat sources 0; balance 5.7 % (19 % before) |
| `first_law::tests::reaction_heat_and_radiation_are_rows_of_their_own` | heat sources less the reactions, the reactions and radiation as rows, `e_reaction`, `e_radiation`, the csv fields |

| | |
|---|---|
| Code | `balance::thermal_account` (`push_sources`), `scalar::Scalars::reaction_formation_cells`, `mixture_sensible`, `first_law::FirstLaw::e_reaction` |
| Formats | `balance.first_law[].e_reaction`, `e_radiation`; `scalars[].energy.reaction`, `reaction_energy_rows`; `balance.csv` `E_source_reaction`, `E_source_radiation` ([interfaces.md](../interfaces.md#conservation-ledger-d88-d89-d90-part-4)) |
| Tests | `first_law::tests`, `tests/reaction_heat.rs` (`jet_flame_lists_the_reaction_heat_on_its_own`) |
| Recipe | [387d](../recipes/energy.md#reaction-heat) |

```
target/release/foehn flow examples/cases/flow/jet_flame_edm_wd2.toml --out output/jet_flame_edm_t --set energy.mixture_enthalpy=false
pip install matplotlib
python3 -m tools.plot.first_law_chart docs/figures/gallery output/jet_flame_edm_t first_law_jet_flame_reaction.png
```

---

<a id="mixture-enthalpy"></a>
## 387e. The energy equation of a mixture in its sensible enthalpy: the jet flame closes its balance and burns hotter

<img src="../figures/gallery/mixture_enthalpy_jet_flame_fields.png" alt="Two panels of the piloted jet flame from x/D 0 to 62, mirrored about the axis. Top, temperature: above the axis the run with the energy equation in the sensible enthalpy of the mixture, below it the temperature form alone; both show two hot layers from the pilot lips that close over the cold fuel core near x/D 40, and above the axis the gas downstream of x/D 50 is redder, near 2450 K against 2300 K. Bottom, the difference of the two in a blue to red map from −210 to +210 K: blue streaks of about −200 K along the inner pilot layer at r/D 0.6 from the nozzle to x/D 15, pale blue and red patches of ±50 K in the outer flame between x/D 20 and 45, and a red band of +100 to +200 K along the axis from x/D 35 to the end." width="1200" height="640">

**What it is.** With `[species] properties = "mixture"` (the default) the
energy equation was solved for T with the local c_p: the convection
ṁ c_p (T_f − T_P), the storage ρ c_p ∂T/∂t and the reaction heat
−Σ h_i(T) ω_i. Exact in the limit of fine cells, but not conservative: on
a cell the enthalpy that the mass flux carries in with one composition
and out with another does not match c_p times a temperature difference.
The h-form correction of D150, which made single fluids with a varying
c_p conservative, now covers mixtures as well. The matrix stays in T. At
the current T and Y the right-hand side takes the difference to the
h_s equation of the mixture,

  ∂(ρ h_s)/∂t + ∇·(ρ u h_s) = ∇·(λ ∇T) − ∇·(Σ_i h_s,i J_i) − Σ_i h°_f,i ω_i,
  h_s = Σ_i Y_i h_s,i(T),

with the convection and the storage in h_s(T, Y), the enthalpy that the
diffusing species carry (with the face diffusivities of the species'
last solve, laminar and turbulent) and the standard heat of reaction. At
convergence the residual is that of the h_s equation. The ledger books
the diffusive enthalpy of the species at the boundaries and, in a
transient run, the storage in h_s(T, Y) with the fractions of each time
level.

**The case.** The piloted jet flame of gallery 351 with the eddy
dissipation model (`jet_flame_edm_wd2.toml`, 2000 steady iterations,
about 3 minutes on 4 cores), run twice: as it is, and with
`--set energy.mixture_enthalpy=false`.

<img src="../figures/gallery/mixture_enthalpy_jet_flame.png" alt="Left: temperature along the axis against x/D from 0 to 69. The h_s form (solid orange, imbalance −0.23 %) and the temperature form alone (dashed grey, 5.71 %) agree up to x/D 30; behind the tip of the fuel core the h_s form runs about 100 K higher and peaks at 2483 K at x/D 63 against 2313 K. Right: radial temperature at x/D 15, 30 and 45, solid for the h_s form and dashed for the temperature form; the curves lie on top of each other except near the axis at x/D 45, where the h_s form is 2130 K against 2010 K." width="1320" height="528">

| | temperature form | h_s(T, Y) form |
|---|---|---|
| first-law balance | 5.24 W, 5.7 % | −0.22 W, −0.23 % |
| E_out | 91.5 W | 96.6 W |
| reaction heat release (standard state) | 91.76 W | 91.40 W |
| peak on the axis | 2313 K at x/D 63 | 2483 K at x/D 63 |
| shear-layer peak at x/D 15 / 30 / 45 | 2265 / 2265 / 2254 K | 2236 / 2264 / 2307 K |

<img src="../figures/gallery/first_law_jet_flame_h_form.png" alt="A waterfall chart of the first-law balance of the jet flame with the h_s form, in W: a blue bar of 4.98 W in through the inlets, a long red bar of 96.6 W out, a magenta bar of 91.4 W of reaction heat release that brings the level back up, the work (−0.002 W) and storage (0) too small to see, and the black balance bar at −0.219 W, relative −2.3·10⁻³." width="825" height="484">

**Which term does it.** Runs with one part of the correction at a time:
the enthalpy of the diffusing species alone leaves the gap at 7.1 % and
the axis peak at 2306 K; the convection, storage and source in h_s alone
close it to 0.05 % and give 2495 K. The non-conservative convection with
a varying c_p and composition is nearly all of the lost energy. The flame
does not get hotter everywhere: in the inner pilot layer near the nozzle
it is up to 200 K cooler, on the axis behind the fuel core up to 200 K
hotter, where the products of the whole flame collect. The peaks are now
further above the measured flame (gallery 351): two global steps that end
in CO₂ and water do not dissociate, and the turbulent Schmidt number 0.7
against the turbulent Prandtl number 0.85 lets the species outrun the
heat. Both were hidden in part by the energy the temperature form lost.

**Steady runs start it late.** From the start fields of the case the
correction holds the residuals of the species equations weighted with
h_s,i: −47 W from the reaction part alone in the first iteration, against
−1.2 W at convergence. In full from the start it cooled the hot pilot layer
from 1720 K to 40 K in four iterations and the run diverged. A steady run
takes it from outer iteration `mixture_enthalpy_start` (default 500) and
lets it grow over 100 iterations; with it in full from iteration 500 the
balance is −0.18 %, with the ramp −0.23 % (the EDM rates swing by a few
tenths of a W between iterations). A transient run corrects every step:
the laminar flame of `flame_methane_air_jl4.toml` closes to 1·10⁻⁵ over
the run (0.85 % with the temperature form) and burns at 0.420 m/s
instead of 0.430 m/s.

| Check | Result |
|---|---|
| EDM jet flame, steady, 2000 iterations | balance −0.23 % (5.7 % with the temperature form) |
| laminar flame, Jones & Lindstedt, 400 steps | balance 1.3·10⁻⁷ of the last step, 1.1·10⁻⁵ of the run (0.85 % before); flame speed 0.420 m/s inside its band [0.38, 0.48] |
| coaxial methane jet, isothermal | balance 5.7·10⁻⁵ |
| `laminar_flame_closes_its_first_law_balance_in_h_s` | the laminar flame closes in the last step (< 10⁻⁵) and over the run (< 10⁻⁴); the temperature form misses more than 10⁻³ |

**What this version does not do.** Sprays and phase change keep the
temperature form: their mass sources carry an enthalpy that the spray's
heat books in that form, and the h_s form needs that enthalpy in the
species sources first. Not on ranks (as the variable density of
mixtures). The start iteration is a fixed number, not a measure of how
far the species are from their balance.

| | |
|---|---|
| Code | `scalar::MixtureEnthalpy`, `Scalars::mixture_enthalpy`, `refresh_energy` (h-form correction), `mixture_weight`, `energy_storage_of_on` |
| Keys | `[energy] mixture_enthalpy` (default true), `mixture_enthalpy_start` (default 500) ([keys](../keys.md)) |
| Tests | `tests/reaction_heat.rs` (`laminar_flame_closes_its_first_law_balance_in_h_s`, `jet_flame_lists_the_reaction_heat_on_its_own`) |
| Recipe | [387e](../recipes/energy.md#mixture-enthalpy) |

```
target/release/foehn flow examples/cases/flow/jet_flame_edm_wd2.toml --out output/jet_flame_edm
target/release/foehn flow examples/cases/flow/jet_flame_edm_wd2.toml --out output/jet_flame_edm_t --set energy.mixture_enthalpy=false
pip install matplotlib h5py numpy
python3 -m tools.plot.mixture_enthalpy_compare docs/figures/gallery output/jet_flame_edm output/jet_flame_edm_t
python3 -m tools.plot.first_law_chart docs/figures/gallery output/jet_flame_edm first_law_jet_flame_h_form.png
```

---

<a id="volume-sources"></a>
## 406h. Volume sources: a duct takes hot gas, a draw-off, a fan and a cooler, and a furnace releases its bed volatiles over the splash zone

<img src="../figures/gallery/duct_volume_sources.png" alt="Four maps of a duct 2 m long and 0.2 m high with the boxes of four sources drawn as dashed lines: a draw-off from 0.1 to 0.25 m, flue gas from 0.3 to 0.5 m, a fan from 0.8 to 1.0 m and a cooler from 1.3 to 1.5 m. Temperature: 300 K upstream of the flue gas, rising through its box to about 600 K at the top wall and 450 K at the bottom wall because the source is weighted towards the top, then cooling through the cooler box. CO2 mass fraction: zero upstream, up to 0.09 at the top downstream of the flue gas box, layered from top to bottom. The tracer of the flue gas: the same layers up to 0.45. Velocity along the duct: about 0.25 metres per second upstream, slower in the draw-off box, and about 0.5 metres per second downstream of the flue gas, which brings mass at 0.5 metres per second." width="1070" height="691">

**What it is.** `[[sources]]` (step 35, [BFB-4a](../requirements/step35-solid-fuels-fluidized-beds.md)) puts mass, species, passive scalars, momentum and heat into a set of cells, a `zone` of the mesh or a `box`, weighted by a `profile` expression and the cell volumes. Every part is conservative, and every part is booked:
* **Mass with its state:** `mass` (kg/s) enters the continuity equation. Mass put in brings its `temperature`, `composition`, `velocity` and `scalars`: its sensible enthalpy h_s(T, Y), its species and its momentum ṁ u_s. Its chemical enthalpy is reported apart and is released only where the gas reacts. Mass taken out (a negative `mass`) leaves at the state of its cells.
* **Heat:** `power` (W), and `conductance` (W/K) to an `ambient` temperature, implicit in T.
* **Momentum:** `force` (N), and a linear `drag` (kg/s), implicit in the velocity.
* **Ledger:** a `volume sources` row in the mass, kinetic energy, thermal, species and element accounts and in the first law.
* **Report:** `result.json` `sources` gives, per source, its mass, sensible and chemical enthalpy, heat and force at the final state. The same lines are in the log.

The equations of the scalars and of the energy are in the non-conservative form (D116, D150), so mass that enters takes S_m (φ_s − φ) in every scalar row and S_m (h_s(T_s, Y_s) − h_s(T, Y)) in the energy row; the dilution goes on the diagonal. Together with the continuity defect this is the conservative form to round-off.

| Mixture duct (`duct_volume_sources.toml`, 309 iterations to 10⁻¹¹, under a second) | Result |
|---|---|
| outlet mass flow | 6 g/s to round-off (5 in, 1 out at the draw-off, 2 in with the flue gas) |
| outlet Y_CO2, Y_H2O and tracer against 0.2·2/6, 0.1·2/6 and 2/6 | within 10⁻⁹ |
| mass ledger | 8·10⁻¹⁵ |
| species, element and scalar ledgers | 2.4·10⁻¹¹ |
| first law | 3.6·10⁻⁹ of the largest term |
| flue gas: sensible, chemical enthalpy | 1404.1 W, −6261 W (reported apart) |
| cooler; fan | −159.9 W; 1.55 mN (2 mN less the drag) |

**Exact heat balance.** A test duct with c_p = 950 + 0.2 T takes 2 g/s of hot gas at 900 K and a heater of 300 W. Its outlet temperature is that of the heat balance Σ ṁ h_s(T): 519.255 K against the exact 519.284 K, 1.3·10⁻⁴ of the rise (band 10⁻³). The first law closes to 5·10⁻⁹.

**Momentum.** A plug flow of constant density (`duct_volume_sources_momentum.toml`) takes a jet of 2 g/s at 2 m/s, a fan of 3 mN and a screen with a drag of 1 g/s. The momentum its boundaries see, ṁ_out u_out − ṁ_in u_in plus the forces on the walls, is 6.7153 mN against the sources' 6.7150 mN (4·10⁻⁵; band 0.5 %).

**Transient.** A source that ramps up over 0.5 s at constant density closes its mass in every step to 10⁻¹⁰. Over the run, the ledger books the source at the end of each implicit step, Σ S_m(t_{n+1}) Δt = 0.00155 kg, to 10⁻¹² (the exact integral of the ramp is 0.0015 kg; the difference is the first-order time step).

### The furnace: bed volatiles released over the splash zone

<img src="../figures/gallery/furnace_bed_sources.png" alt="Six maps of the generic staged furnace 6 m wide and 20 m high and one line chart. On the left, the run with the bed volatiles as a volume source over the lowest 1.5 metres (dashed box) and the fluidising air through the bed surface. Temperature: about 870 degrees Celsius at the bed, rising to 1300 degrees at 2.5 m, the hot plume above 1600 degrees from the secondary air at 3 m to the top, cool air pockets beside the walls below 8 m. CH4: about 0.03 in the splash zone, a core of CH4 in the plume up to 11 m. Heat release on a scale of 0 to 0.5 MW per cubic metre: low in the splash zone, sheets where the air jets meet the gas and the plume edges up to 13 m. On the right, the same three maps for the bed stream entering through the bed surface (gallery 406g): nearly the same above 3 m; below it more CH4 at the bed and an even 0.1 MW per cubic metre of heat release. The chart: the share of the heat released below each height; the volume source releases slightly less below the secondary air, 28 against 33 percent, and both release 6.90 and 6.89 MW in all." width="1637" height="640">

The furnace of [gallery 406g](species.md#furnace-reacting) (a generic 2D slice, no plant modelled) with its bed stream split in two: the fluidising air with the oxygen the bed left over (1.945 kg/s at 850 °C, 13 % O₂) enters through the bed surface, and the fuel gas (0.793 kg/s of CH4, CO, CO₂, H₂ and H₂O at 850 °C) is released by a volume source over the splash zone, the lowest 1.5 m, weighted exp(−y/0.5) (`furnace_staged_bed_sources.toml`). The same mass, elements and heating value enter as in 406g.

| | volatiles over the splash zone (source) | bed stream through the bed surface (406g) |
|---|---|---|
| heat release (3000 iterations, EDM) | 6.898 MW (1.003 of the bed gas heating value) | 6.888 MW |
| heat released below the secondary air (2.9 m) | 28 % | 33 % |
| mean temperature at 2.5 m | 1282 °C | 1371 °C |
| CH4 at 0.6 m and 2.5 m | 0.027, 0.022 | 0.030, 0.020 |
| exit temperature; CO; O₂ | 1511 °C; 1.3·10⁻⁴; 0.068 | 1511 °C; 1.1·10⁻⁴; 0.069 |
| mean age; time above 850 °C | 6.1 s; 4.1 s | 6.0 s; 4.0 s |
| mass ledger; carbon; hydrogen | 5·10⁻⁹; 2·10⁻⁴; 4·10⁻³ | 3·10⁻⁸; 4·10⁻⁴; 7·10⁻³ |
| first law | 0.5 % | 0.2 % |

The exit and the totals do not change; the gas below the secondary air does. Released over the splash zone, the fuel gas meets the oxygen more gradually, so less burns below the air jets and the gas there is 90 K cooler. Under the eddy dissipation model the heat release swings by about ±2 % between iterations (as in 406g), and the carbon and hydrogen balances are as open as that swing.

**Found: back-diffusion through a turbulent inlet, booked wrong.** At first the furnace lost 2.8 % of the carbon and hydrogen of its volatiles, even without reactions. The turbulent diffusion carried them back out through the bed surface, a plain inlet with 10 % turbulence. That flow is real for such an inlet, but the species ledger booked the boundary diffusion with the molecular diffusivity alone: the mixture refresh at the end of every species solve puts the molecular diffusivity back into the field, and the ledger read it from there. A 2 m turbulent duct with the flue gas at its inlet shows the same thing, 1.2 % of the carbon unbooked. Two fixes:
* **Ledger:** it now books the diffusivity the rows used, laminar and turbulent. The turbulent duct closes to 6·10⁻¹¹. This was wrong before BFB-4a in every species case with a turbulent inlet whose neighbouring gas differs from the inlet gas.
* **`convective_only` for species inlets:** `[boundary.<name>.species] convective_only = true`, the Danckwerts inlet that BFB-1 gave the scalars. The species enter by convection only, and none diffuses back out: the right condition for an air distributor under released volatiles. The furnace uses it.

**What this version does not do.**
* **Turbulence:** mass put in takes the local turbulence, with no k or ε of its own.
* **No mass-neutral exchange:** there is no `[[sources]]` way to turn one species into another without mass (a reaction does that); a source puts in or takes out the whole mixture.
* **Not with:** ranks, regions (solids, several fluids, porous), VOF, two-fluid, the all-speed form, the coupled algorithm, a moving mesh (SRC003).
* **Transient with variable density:** in a test with one outer iteration per step the mass of a step closed only to about 10⁻³ of the step's flow, with a heater alone as well as with a mass source: the density of such a step lags, sources or not. The transient test runs at constant density.
* **Exchange pairs:** a source is a boundary of the gas, not yet one side of a pair with a bed model or parcels (BFB-6a, BFB-5).

| | |
|---|---|
| Code | `sources.rs` (`SourceSection`, `Sources`, `CellRows`, `prepare`, `reports`), species and energy rows in `scalar.rs`, momentum in `spray.rs` `add_spray_momentum`, `balance.rs` (rows `volume sources`), `species::summary_on`, `Scalars::gamma_used` |
| Keys | `[[sources]]`, `[boundary.<name>.species] convective_only` ([keys](../keys.md)) |
| Diagnostics | SRC001 (place), SRC002 (parts), SRC003 (unsupported), SRC004 (no cells) |
| Tests | `tests/volume_sources.rs` (six tests) |
| Check | `python3 tools/check/volume_sources.py` |
| Recipe | [406h](../recipes/energy.md#volume-sources) |

```
target/release/foehn flow examples/cases/flow/duct_volume_sources.toml --out output/duct_sources
target/release/foehn flow examples/cases/flow/duct_volume_sources_momentum.toml --out output/duct_momentum
target/release/foehn flow examples/cases/flow/furnace_staged_bed_sources.toml --out output/bed_sources
target/release/foehn flow examples/cases/flow/furnace_staged_reacting.toml --out output/furnace_edm
pip install matplotlib h5py numpy
python3 -m tools.plot.volume_sources duct docs/figures/gallery output/duct_sources
python3 -m tools.plot.volume_sources furnace docs/figures/gallery output/bed_sources output/furnace_edm
python3 tools/check/volume_sources.py
```

---

<a id="wall-heat"></a>
## 346. Wall heat flux, heat transfer coefficient and Nusselt number on a laminar flat plate

<img src="../figures/gallery/wall_heat_plate.png" alt="Left: the temperature above a flat plate 1 m long, 6 times stretched across: a thin warm layer grows from the leading edge at x = 0 and is about 3 cm thick at the trailing edge. Middle: the local Nusselt number along the plate rising like the square root of x, the computed curve on top of the dashed similarity solution and the dotted correlation; an inset shows the difference to the similarity solution, 1 % near the leading edge falling to 0 at the trailing edge. Right: on logarithmic axes the heat transfer coefficient of the wall cell, a flat line near 1400 W/(m² K), and the heat flux over the temperature difference to the free stream, falling from above 100 near the leading edge to 4 at the trailing edge" width="800" height="288">

**Heat on the walls as fields.** With the energy equation, three names
of `[output] derived` write the heat exchange of the walls to the
boundary blocks of `fields.vtkhdf` (and `foehn post derive` writes them
from a restart file, byte for byte the same file):
`wall-heat-flux` gives q_w, the heat conducted from the wall into the
fluid (positive where the wall heats the fluid, the sign of `heat_flux` in
`[boundary.<name>.energy]`), and the wall temperature T_w;
`heat-transfer-coefficient` gives h = q_w/(T_w − T_P) with the
temperature T_P of the wall cell; `nusselt-number` gives Nu = h L/k(T_w)
with `[output.reference] length`. The reference T_P is the owner's choice
(2026-11-27): it needs no free-stream or bulk temperature, and on a
turbulent wall h is the coefficient of the thermal wall function; on a
laminar wall it is k/d_n, which the mesh sets, not the flow (the flat blue
line on the right). For the Nusselt number of a correlation divide q_w by
the temperature difference that correlation uses.

**The laminar flat plate.** `plate_heated_laminar.toml` holds a plate
1 m long 1 K above a free stream of 1 m/s, Re_L = 10⁴, Pr 0.71, with
constant properties; the boundary layer of Blasius carries the
temperature of Pohlhausen (1921). `tools/verification/pohlhausen.py`
solves both similarity equations (Blasius f″(0) = 0.332057 by bisection,
the energy equation by its integral), giving Nu_x = 0.294165 Re_x^½ at
Pr 0.71; Pohlhausen's correlation 0.332 Re_x^½ Pr^⅓ is 0.7 % above it.
Three meshes graded to the wall and to the leading edge (80 × 40 to
320 × 160 cells) give q_w at x = 0.25, 0.5 and 0.75 m with GCI 0.12 %,
0.04 % and 0.02 %; the extrapolated values are 0.81 %, 0.42 % and 0.21 %
above the similarity solution, inside the band of 1 %. As for the
vertical plate of [gallery 272](#natural-convection) the gap is the
boundary-layer approximation of the theory and shrinks like Re_x^(−½)
along the plate. Summed over the plate, q_w is the heat flow of the
plate in the run summary to 10⁻⁹. The run needs a tolerance of 10⁻¹¹: at
10⁻⁸ the temperature downstream had not settled and Nu_x was 6 % high at
the trailing edge on the finest mesh
([pitfalls](../pitfalls.md#steady-runs)). The three meshes run in 3 minutes.

**Exact on Couette flow.** In the Couette flow heated by its friction
([gallery 154](#energy-fluid)) all of the dissipation μU²/h² leaves
through the two walls, so q_w = −μU²/(2h) = −0.05 W/m² on each, which
`tests/wall_heat.rs` finds to 10⁻⁷ with h = k/d_n and Nu = L/d_n.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/plate_heated_laminar.toml --out output/plate_heat
python3 tools/verification/pohlhausen.py
pip install matplotlib h5py numpy
python3 -m tools.plot.wall_heat docs/figures/gallery/wall_heat_plate.png output/plate_heat
```

How to use them: [recipe 346](../recipes/energy.md#wall-heat).

---

<a id="finned-tube-gap"></a>
## 509. Finned tubes in a heated gap: what straight and branched fins capture, at which pressure drop, and what radiation adds

<img src="../figures/gallery/finned_tube_gap_fields.png" alt="Six section views of a gap 80 mm high with a tube in its middle, air flowing from left to right at 1 m/s, for a bare tube, a tube with 11 straight radial fins and one with 7 fins that fork into two. Left the temperature: over the bare tube the glass plate on top is red, near 350 K, and warm air fills the upper half of the gap; over the finned tubes the plate is near 330 K and the air is almost as cold as the coolant. Right the speed: the bare tube leaves a narrow wake; the finned tubes force the air through the narrow passages at the plate and at the wall at 4 to 7 m/s, with slow vortices between the fins and swirls behind them" width="800" height="676">

**The question.** A glass plate over an air gap takes up 800 W/m². It loses
heat upward to the ambient, and a tube with coolant in the gap picks up the
rest through its fins. How much reaches the coolant, how warm does the
plate get, and what does it cost in pressure drop? These runs are the
baselines of the topology optimisation of step 30 (stage F0): no
optimisation yet, only the designs that a later search has to beat.

**The case.** The gap is 80 mm high between an insulated wall and a plate
of 8 mm. A copper tube of 12 mm carries an extruded aluminium profile; the
fins end 8 mm from the plate and from the wall. The finned designs have the
same aluminium, 1.13 kg per metre of tube. One unit of 160 mm is periodic
along the flow, and one cell deep along the tube. Air has constant
properties, the coolant is at 300 K with 3000 W/(m² K) in the tube, the
ambient at 300 K with 10 W/(m² K) on the plate. The flow is laminar at 0.1
m/s (Re = 910 on twice the gap height) and k-ω SST at 1 and 2 m/s, all
resolved in time.

| Design | Speed (m/s) | Heat to the coolant | Plate, side of the gap | Conductance (W/(m² K)) | Pressure drop per unit (Pa) | With radiation, bare aluminium (ε 0.1) | With radiation, dark coating (ε 0.9) |
|---|---|---|---|---|---|---|---|
| bare tube | 0.1 | 10.9 % | 101 °C | 1.2 | 0.0037 | – | 25.9 % |
| bare tube | 1 | 35.8 % | 79 °C | 5.5 | 0.26 | – | 44.7 % |
| bare tube | 2 | 46.9 % | 70 °C | 8.8 | 0.98 | – | – |
| 11 straight fins | 0.1 | 29.8 % | 84 °C | 4.1 | 0.15 | 39.7 % | 48.2 % |
| 11 straight fins | 1 | 60.8 % | 58 °C | 15.8 | 11.9 | 64.9 % | 66.7 % |
| 11 straight fins | 2 | 71.3 % | 48 °C | 26.7 | 45.2 | – | – |
| 7 branched fins | 0.1 | 28.5 % | 85 °C | 3.9 | 0.13 | 38.6 % | 47.7 % |
| 7 branched fins | 1 | 59.6 % | 59 °C | 15.0 | 9.3 | 63.8 % | 66.0 % |
| 7 branched fins | 2 | 70.3 % | 49 °C | 25.6 | 35.6 | – | – |

The conductance is the heat to the coolant per plate area over the
temperature difference between plate and coolant. Without radiation the
problem is linear in the temperature, so it holds for any heat, ambient and
coolant temperature. In the radiation runs the glass and the insulated wall
have an emissivity of 0.9.

<img src="../figures/gallery/finned_tube_gap_baselines.png" alt="Three charts against the speed or the pressure drop. Left: the share of the heat that reaches the coolant rises with the speed, for the bare tube from 11 to 47 percent, for both finned tubes from about 29 to about 71 percent; circles for runs with radiation lie clearly higher at 0.1 m/s. Middle: the plate cools from about 100 to 70 degrees with the bare tube and from about 85 to 48 degrees with fins. Right: the conductance against the pressure drop, all three designs close to one rising curve" width="800" height="261">

**What the fins do.** Fins raise the share of the heat that reaches the
coolant from 35.8 % to 60.8 % at 1 m/s and keep the plate at 58 °C instead
of 79 °C. The two finned designs are almost level at equal aluminium: the
straight fins capture about one point more, the branched ones need a fifth
less pressure drop (9.3 against 11.9 Pa per unit at 1 m/s). Against the
pressure drop all three designs lie close to one curve (the bare tube needs
ten times the speed for it), and that is the curve a search has to beat.
Two tubes in a unit with half of the fins each capture 60.9 % at 10.5 Pa.

**What radiation does.** At 0.1 m/s it matters as much as the flow: a dark
coating takes the branched fins from 28.5 % to 47.7 %, and the bare tube
from 10.9 % to 25.9 %, because the metal then takes heat straight from the
plate and from the wall that the plate warms. At 1 m/s the dark coating
still adds 6 points with fins and 9 with the bare tube, bare aluminium 4.
Here radiation lifts both finned designs alike and does not change their
order; designs that hide their fins from the plate would gain less, so a
search without radiation needs this check at the end.

<img src="../figures/gallery/finned_tube_gap_row.png" alt="The temperature in a row of twelve tubes with branched fins, in two strips of six units, air entering from the left at 300 K. In the first units the air is cold and only a thin warm layer lies under the glass plate, which is hottest near the inlet; from unit 5 on warm air reaches the fins. Below, bars with the share of the heat each tube takes, rising from 0.1 percent at unit 1 to 44 percent at unit 12, along a dotted estimate and below the dashed line of the periodic unit at 60 percent" width="800" height="343">

**A unit deep in a row.** The periodic unit stands for a place where the
air has long warmed up: its bulk temperature there is 11 K above the
coolant. Ambient air that enters a row at the temperature of the coolant
has nothing to give at first, and most of the heat leaves with the air. In
a row of twelve units the tubes take 0.1, 4, 12, 17, 23, 26, 32, 36, 32,
36, 39 and 44 % of the heat above them (a steady run; for four units it
agrees with the run in time within half a point, the ups and downs behind
unit 7 are those of the wake). From the periodic unit one can estimate how
long that lasts, ṁ c_p over the conductance between air and coolant: 13
units to 63 % of the final share, about 30 to 90 %. So the periodic unit
ranks designs; the heat of a short row needs the row itself (or a coolant
colder than the air). The pressure drop settles much sooner, it is about
9.5 Pa per unit in a row of four and 9.4 Pa in the periodic unit on the
same mesh.

**How far the numbers hold.** On a mesh with 1.8 times the cells the
branched fins capture 59.4 % at 1 m/s (59.6 % before), with half the time
step 59.6 %; the pressure drop moves by 2 %. At 0.1 m/s a finer mesh gives
28.0 % instead of 28.5 %. In every average the heat that leaves the plate
downwards equals the heat of the coolant within about 1 % of the plate's
heat. The steady run is not enough for the bare tube: it gives 25 % at 1
m/s instead of 35.8 %, as its wake sheds eddies at 13 Hz; for the finned
tubes it is off by 1 to 3 % of the share.

**Limits.** No buoyancy: the warm plate lies above, so the air tends to
form layers, which at 0.1 m/s (Gr/Re² of order 10) would mix less than
computed here. The wake is two-dimensional, there is no condensation, and
the joint between tube and profile is perfect. No measurement of such a
unit is at hand; the balances and the numerical checks above are the
evidence.

```
pip install gmsh shapely numpy matplotlib h5py
cargo build --release -p foehncraft-cli
python3 examples/studies/finned_tube_gap.py target/finned/study --jobs 4 --foehn target/release/foehn
python3 -m tools.plot.finned_tube_gap docs/figures/gallery target/finned/study
python3 tools/check/finned_tube_gap.py --study target/finned/study
```

The whole study takes about four hours on 4 cores; `--only branched-1`
runs one design. How to set up your own unit:
[recipe 509](../recipes/energy.md#finned-tube-gap).

<a id="quickstart-t-junction"></a>
## 528. Quick start: hot water from a branch mixes into cold water in a pipe

The case of the [quick start](../quickstart.md), which leads from an STL
file to a picture with MurmelCraft, KoflCraft and Foehncraft. Water of 60 °C
enters a pipe (D = 50 mm, 0.5 m/s, 20 °C, Re = 31 000) through a branch
(28 mm, 0.8 m/s). Steady k-ω SST with wall functions, half of the junction
with a symmetry plane, insulated walls, constant properties, no buoyancy
(Ri about 0.03).

<img src="../figures/quickstart/mixing.jpg" alt="Streamlines of the hot water, coloured by temperature: they enter through the branch, bend into the pipe and mix" width="800" height="480">

<img src="../figures/quickstart/coarse-and-finer.jpg" alt="The temperature behind the branch on both meshes with the cells drawn in: on the finer mesh the layer between hot and cold water is thinner and the hot core reaches further" width="800" height="476">

| | Coarse | Finer |
|---|---|---|
| Cells | 21 966 | 70 838 |
| Mean first-cell y⁺ | 31 | 30 |
| Iterations, time on 4 cores | 148, about 30 s | 214, about 1½ min |
| Outlet temperature (heat balance: 306.51 K) | 306.51 K | 306.51 K |
| Pressure drop | 313 Pa | 316 Pa |

<img src="../figures/quickstart/profiles.png" alt="Temperature over the height of the pipe, two and six diameters behind the branch, on both meshes" width="800" height="373">

Between the two meshes the temperature profile two diameters behind the
branch moves by 2.4 K on average and at most 5.8 K, six diameters behind it
by 1.3 K and 2.7 K. **Limits.** Two meshes give no error estimate, and there
is no measurement to compare with: the case teaches the steps and validates
nothing.

```
KOFL=/path/to/kofl MURMEL=/path/to/murmel FOEHN=target/release/foehn \
  examples/quickstart/check.sh output/quickstart
```

runs the whole chain without a window (about 15 minutes on 4 cores) and
prints PASS or FAIL for each of its 14 steps.

**Four ways to mesh it.** The same case on a mesh of 27 blocks that KoflCraft
proposes from the STL, and on two meshes that a script refines where the
coarse run has its largest pressure gradient or turbulence intensity:

<img src="../figures/quickstart/blocks-and-refined.jpg" alt="The temperature behind the branch with the cells drawn in, four times: the coarse mesh, the blocks, the mesh refined by the pressure gradient, and the mesh refined by the turbulence intensity" width="800" height="400">

Against a mesh of 177 668 cells, the mean error of the temperature in the
first three diameters behind the branch is 3.0 K on the coarse mesh, 2.2 K
on the blocks, 1.2 and 1.3 K on the refined meshes (51 271 and 53 146 cells)
and 1.4 K on the mesh that is finer everywhere (70 838 cells). The pressure
drop is 313 to 318 Pa on all of them. Before version 2.4.5 the polyhedral
meshes gave 286 to 298 Pa: a few skewed faces switched the limiter of the
mesh remediation on in every cell (D609)
([quick start, second part](../quickstart-refine.md#2-refine-only-where-it-matters)).
The blocks refined by splitting their cells: [gallery 557](meshes.md#refine-by-result).
 How to set up such a case:
[recipe 528](../recipes/energy.md#quickstart-t-junction).
