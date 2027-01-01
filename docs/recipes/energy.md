# Energy equation and heat transfer

Part of the [Recipes](../recipes.md): the energy equation of the fluid (stage 7, D150), its properties, thermal wall conditions and heat balance. The keys are on the [key page](../keys.md).

| # | Recipe |
|---|---|
| 154 | [Solve the temperature of a flow with temperature-dependent properties](#energy-fluid) |
| 156 | [Couple the temperature of a fluid and a solid (conjugate heat transfer)](#cht-solids) |
| 158 | [Couple a turbulent flow with a solid (turbulent conjugate heat transfer)](#cht-turbulent) |
| 159 | [Follow how a solid and a fluid heat up together (transient conjugate heat transfer)](#cht-transient) |
| 160 | [Put a contact resistance between two parts, orient an orthotropic solid, heat a component](#cht-contact) |
| 511 | [Set a heat sink against a measured thermal resistance](#printed-heat-sink) |
| 180 | [Bring the solids of a transient conjugate run to their state sooner (thermal acceleration)](#cht-acceleration) |
| 190 | [Couple a periodic flow with slow solids by cycle averages (exhaust manifolds, pulsating flows)](#cht-cycle) |
| 202 | [Get the swing of the wall temperature from the cycle loop, and restart a conjugate run](#cht-cycle-skin) |
| 208 | [Warm up a conjugate run with the flow held, or the warm-up history of a periodic flow](#cht-frozen-flow) |
| 206 | [Put several fluids in one conjugate case (water and air in a heat exchanger)](#two-fluids) |
| 534 | [Make one fluid region laminar beside a turbulent one, and give a region its own turbulent Prandtl number](#region-models) |
| 541 | [Seal a gas or a liquid between solids beside other fluids, with its own gravity and pressure](#closed-parts) |
| 543 | [Part two fluids by a thin wall without cells, and get duty, effectiveness, NTU and UA](#exchanger) |
| 548 | [Model one cell of a tube-and-fin exchanger, and get the fin efficiency](#tube-fin-cell) |
| 396 | [Model a heat pipe or a vapour chamber: wall, wick, vapour and the phase change between them](#heat-pipe) |
| 396f | [Read the heat pipe report: thermal resistance, equivalent conductivity, uniformity and the heat transport limits](#heat-pipe-report) |
| 396g | [Tilt a heat pipe: gravity on the wick, the hydrostatic head and the capillary limit against gravity](#heat-pipe-tilt) |
| 396h | [Let a heat pipe dry out: a drained wick, the dry share of the wick surface and the saturation field](#heat-pipe-dryout) |
| 396i | [Check the boiling limit of a heat pipe: the nucleation radius, the wall superheat and the face that decides it](#heat-pipe-boiling) |
| 379 | [Model one periodic module of a long exchanger: periodic pairs through fluids and solids, a developed temperature per fluid](#periodic-cht) |
| 509 | [Compare finned tubes in a heated gap: heat captured, plate temperature and pressure drop of one unit of a row](#finned-tube-gap) |
| 221 | [Start every region and fluid part on its own](#start-values) |
| 238 | [Read the conservation ledger of a run as data, and book a module's rows on it](#ledger) |
| 387c | [Check the energy of a run in first-law form, per region and over the run](#first-law) |
| 387d | [See how much heat the reactions release, apart from heaters and radiation](#reaction-heat) |
| 387e | [Close the energy balance of a reacting mixture, or get the old temperature form back](#mixture-enthalpy) |
| 186 | [Switch on gravity and buoyancy; which pressure do my boundary values mean](#buoyancy) |
| 195 | [Let the density of a gas follow its temperature (low-Mach variable density)](#variable-density) |
| 397c | [Let the density of a gas follow the local pressure: sound waves and a gas that stores an inflow (all-speed compressible form)](#all-speed-compressible) |
| 397d | [Run a steady compressible flow with the coupled algorithm (a gas with a large pressure ratio at low speed)](#all-speed-coupled) |
| 397e | [Let compression heat a gas: what the total energy of the all-speed form does, and how to check it](#all-speed-total-energy) |
| 397g | [Set the boundaries of a compressible flow: a total state at the inlet, a mass flow, a back pressure, open ends that let sound out](#all-speed-boundaries) |
| 397h | [Compute a flow with shocks: the hybrid flux, a shock tube against its exact solution, and time steps that converge](#all-speed-shock-flux) |
| 397i | [Set up a supersonic inflow: a wedge and an expansion corner against their exact solutions, and the pressure solve at supersonic speed](#all-speed-supersonic-inflow) |
| 397j | [Run a compressible gas on a moving mesh: pistons, the work of a moving wall in the first law, and what a piston that starts at once leaves behind](#all-speed-moving-mesh) |
| 397k | [Continue a compressible run from a restart file, start time steps from a steady solution, and check a blow-down against its exact law](#all-speed-vessel) |
| 397l | [Run a compressible flow on several ranks, continue it on another number of ranks, and check that it gives the bits of one rank](#all-speed-ranks) |
| 397m | [Compute a gas at high pressure as a real gas: a cubic equation of state in the all-speed form, and how to check it against its exact solutions](#all-speed-real-gas) |
| 403a | [Compute a compressible flow of several gases, or one that reacts: hydrogen and air in the all-speed form, and how to check it](#all-speed-species) |
| 403b | [Compute a turbulent flow with sound speed and shocks: a RANS model in the all-speed form, and the mesh a curved wall needs](#all-speed-turbulence) |
| 403d | [Start a strong jet or any steady compressible flow from rest: the pseudo-time step per cell, the limits, start fields as expressions, and what to do when a run still fails](#all-speed-jet-start) |
| 403g | [Check that a species mixture of variable density carries a contact cleanly: a moving hydrogen–air contact in the low-Mach form](#low-mach-contact) |
| 403h | [Start a fine mesh from a run on a coarser one: the conservative hand-over of the fields, and the start of a strong jet on a fine mesh](#start-from-coarse) |
| 524 | [Compute an under-expanded jet with its Mach disk: mesh, still air around it, shock sensor](#mach-disk) |
| 536 | [Close a box in the open air with a far field](#far-field) |
| 552 | [Compute the flow through a poppet valve, at a fixed lift and while it opens](#exhaust-valve) |
| 601 | [Compute the flow through a sharp-edged orifice or slot](#sharp-edged-orifice) |
| 539 | [Run a water hammer, and put a vessel behind an outlet](#water-hammer) |
| 272 | [Set up a natural convection case and check it: a closed cavity, an open plate, a channel with a net flow](#natural-convection) |
| 346 | [Write the wall heat flux, the heat transfer coefficient and the Nusselt number on the walls](#wall-heat) |
| 528 | [Take a pipe junction from its STL to a turbulent flow with heat](#quickstart-t-junction) |

---

<a id="energy-fluid"></a>
## 154. Solve the temperature of a flow with temperature-dependent properties

**The equation.** An `[energy]` table adds the temperature T of the fluid,
solved after the pressure correction of every outer iteration:

ρ c_p ∂T/∂t + ∇·(ṁ c_p T) − T ∇·(ṁ c_p) − ∇·(k ∇T) = q''' + Φ.

The matrix is in T, and a correction on the right-hand side makes the
converged result conservative in the sensible enthalpy h_s = ∫c_p dT
(zero at 298.15 K), so a c_p that changes with T does not lose heat. The
equation uses the convection schemes, limiters, turbulent Prandtl number
and thermal wall functions of the passive scalars (recipe 63).

```toml
[fluid]
material = "air"               # c_p(T), k(T) and μ(T) from the database
# or the values themselves (numbers or expressions of T):
# density = 1.0
# viscosity = 0.01
# specific_heat = 1000.0       # J/(kg K)
# conductivity = "0.02 + 7e-5 * (T - 300)"   # W/(m K)

[energy]
initial = 300.0                # K, a number or an expression of x, y, z
source = 0.0                   # q''' (W/m³), expression of x, y, z (and t)
viscous_heating = false        # Φ = μ (∇u + ∇uᵀ):∇u
temperature_dependent = true   # refresh c_p, k, μ from T every outer iteration
exact = "..."                  # optional: L2 error and observed order of a sweep

[solver.energy]
relaxation = 1.0               # default 0.9 steady
tolerance = 1e-8
max_iter = 200
```

`[fluid] specific_heat` and `conductivity` replace those of the material.
With `temperature_dependent = true` (the default) μ(T) of the material
also reaches the momentum equation; the density stays constant until the
variable-density step of stage 7 (7c).

**Thermal boundary conditions.** Walls are adiabatic unless a
`[boundary.<name>.energy]` table gives exactly one condition:

```toml
[boundary.hot.energy]
temperature = 320.0            # K, a number or an expression

[boundary.heated.energy]
heat_flux = 500.0              # W/m² into the fluid

[boundary.heater.energy]
heat_flow = 0.5                # W over the whole boundary

[boundary.outer.energy]
heat_transfer_coefficient = 10.0   # W/(m² K)
ambient_temperature = 293.15       # K: q = h (T∞ − T_w)

[boundary.inlet.energy]
temperature = 300.0            # inlets need one (THM011)
```

The condition follows from the keys, so there is no `type` key. Walls and
slip walls take any of them; walls without a table are adiabatic and the
check lists them once (THM005). Outlets keep a zero gradient where the
flow leaves; where it flows back in (a wake or a recirculation that
reaches the outlet) the face takes the outlet's `temperature` as a fixed
value, or without one the temperature of its cell in the last iteration:

```toml
[boundary.outlet.energy]
temperature = 300.0            # K: the air that flows back in
```

Give it whenever the flow may enter through an outlet: a zero gradient
there would let the inflow take heat out of the matrix diagonal of its
cell, and a conjugate run can then run away. Symmetry planes and wedges
pass no heat and periodic pairs carry T across: an energy table there is
refused (THM003), as a flux at an inlet or an outlet is.

The check before the run (`foehn flow --check`) also refuses:
- two conditions or none in one table, or a table of an unknown boundary
  (THM010), and an inlet without a temperature (THM011);
- a temperature, ambient temperature or start temperature ≤ 0 K, and a
  heat-transfer coefficient ≤ 0 (THM004);
- a steady case with no inflow and no temperature or convection boundary.
  That is THM001 when the temperature level is left open, or THM002 when a
  heat input has no way out;
- a boundary table without `[energy]` (THM009);
- a passive scalar named `temperature` or an orthotropic fluid
  conductivity (ENE006), and a fluid without c_p or k (MAT007). A fluid
  region with a material of its own: recipe 206. Solid regions: recipe 156.

**The heat balance.** The run report (`flow.md`, `flow.json`,
`result.json`) and the log give, for the final state, the conduction
through the boundaries, the enthalpy carried in and out by the flow, the
sources (q''' and Φ) and the imbalance, and per boundary the mean
temperature, the heat flux (W/m²) and the heat flow (W). A Nusselt number
follows as Nu = q L/(k ΔT) from the wall flux; in the heated cavity of
gallery 154 it is 2.05.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/cavity_heated.toml --out output/cavity_heated
target/release/foehn flow examples/cases/flow/couette_viscous_heating.toml --out output/couette
target/release/foehn flow examples/cases/flow/conduction_mms.toml --out output/conduction
```

**Limits of this step.** The property refresh and the enthalpy correction
run on the host: on a GPU every outer iteration copies the temperature
down and the properties up. With a turbulence model the wall functions and
the turbulence sources still use the reference viscosity. The
streamwise-periodic heat-flux mode of the energy equation (recipe 379)
is steady only.

---

<a id="cht-solids"></a>
## 156. Couple the temperature of a fluid and a solid (conjugate heat transfer)

**One mesh, two regions.** The fluid and the solid share one mesh; a cell
zone marks the solid cells. With a mesh file the zones come from the file;
the box generator takes boxes, and a cell whose centroid lies in a box
goes to its zone (the last box that holds it wins, all other cells stay in
`fluid`):

```toml
[mesh.generate]
type = "hex"
dimension = 2
upper = [4.0, 1.2, 0.04]
cells = [80, 30, 1]
zones = [{ name = "wall", lower = [0.0, 0.0, 0.0], upper = [4.0, 0.2, 0.04] }]

[materials.wall-solid]
kind = "solid"
density = 2000.0               # kg/m³
specific_heat = 800.0          # J/(kg K)
conductivity = 140.8           # W/(m K), a number or an expression of T

[regions.wall]
kind = "solid"
zones = ["wall"]
material = "wall-solid"

[energy]
initial = 300.0
```

The flow runs on the fluid cells only. Every face between a fluid and a
solid cell becomes a no-slip wall of the flow named `interface-<region>`
(here `interface-wall`); it needs no `[boundary]` table and takes no
thermal condition, because the temperature is solved on all cells as one
matrix. At a face between two materials the conductance is the series
value of the two half cells, 1/((1 − w)/k_P + w/k_N), so a piecewise
linear temperature is exact and the heat flux is the same on both sides
to round-off. Outer boundaries of the solid are walls and take the
thermal conditions of recipe 154 (`temperature`, `heat_flux`,
`heat_flow`, `heat_transfer_coefficient`).

**The report.** The heat balance covers the whole domain. The boundary
table lists every interface with its mean temperature (the face value of
the series), heat flux and heat flow into the fluid, so the heat a wall
passes to the flow is read off directly; in the heated wall of gallery
156 it is all of the heater's 160 W. `fields.vtkhdf` and the lines are
written on the whole mesh (velocity and pressure zero in the
solids).

**The checks.** Besides those of recipe 154, `foehn flow --check`
refuses:
- a solid region without a material, or a solid material without
  density, specific heat or conductivity (MAT006);
- a zone the mesh does not have (REG002);
- solid regions without `[energy]` (REG001);
- solids together with a sliding mesh, a restart or passive scalars, an
  orthotropic solid conductivity, or a mesh with no fluid cell (ENE006).
  Periodic pairs through solids are allowed since PR 379 (recipe 379). A turbulence model is allowed since PR 158 (recipe 158),
  a time loop since PR 159 (recipe 159).

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/cht_composite_wall.toml --out output/cht_wall
target/release/foehn flow examples/cases/flow/cht_heated_wall.toml --out output/cht_heated
target/release/foehn flow examples/cases/flow/cht_heated_wall.toml --out output/cht_heated_100 \
    --set 'materials.wall-solid.conductivity=1408.45'
```

**Limits of this step.** Steady conjugate cases only (turbulent ones
since PR 158, recipe 158; transient ones since PR 159, recipe 159). The
gradients next to an interface still use the cell across it, so the
interface is exact on orthogonal meshes; the one-sided gradients of D157
follow. No contact resistance and no orthotropic k yet (7d2), no
non-matching interfaces (7d3), and the flux, gradient and viscosity
fields are mapped between the fluid and the whole mesh on the host in
every outer iteration. The material database has no solids yet, so cases
define their own.

<a id="cht-turbulent"></a>
## 158. Couple a turbulent flow with a solid (turbulent conjugate heat transfer)

**The case.** A conjugate case of recipe 156 with a `[turbulence]`
model. Nothing else changes: the solid region, its material and the
thermal conditions of the outer walls stay as they are, and the
interfaces `interface-<region>` still need no `[boundary]` table. The
thermal wall law and Pr_t come from `[energy]`, as for every wall of a
turbulent flow (recipe 154):

```toml
[turbulence]
model = "k-omega-sst"          # or k-epsilon, ..., with their wall treatments
wall_treatment = "automatic"

[energy]
initial = 300.0
turbulent_prandtl = 0.85       # c_p μ_t/Pr_t in the fluid
wall_function = "kader"        # or "jayatilleke", "integrated" (D173, high Pr), or "none" (laminar k/y)
```

**What happens at an interface.** The fluid side of a face between a
fluid and a solid cell is the thermal wall function of the turbulent
flow, h_w = Γ_w/y_P with Γ_w = μ c_p y*/T⁺(ỹ*) (D135; ỹ* = max(y*, 11.06)
with the scalable treatment), in series with the half cell of the solid:
q = (T_P − T_N)/(1/h_w + δ_N/k_s). y* and μ of the first fluid cell come
from the flow in every outer iteration, so the conductance follows the
boundary layer as it develops. With a resolved wall (y⁺ ≈ 1, `low-re`
or the automatic treatment near the wall) the law gives back the laminar
k/y_P. Inside the fluid the conductivity is k + c_p μ_t/Pr_t; inside the
solid it stays k_s.

**The report.** As in recipe 156: the heat flow and mean temperature of
every interface, the heat balance of the whole domain, and the first-cell
y⁺ of `interface-<region>` in the log (the wall-function range applies
there as at any wall of the flow).

**Starting the flow.** A case where the flow meets a solid head on (fins,
ribs, a block in the channel) starts from rest, `[initial] velocity =
[0, 0, 0]`: a uniform inlet velocity pushed into the solid's front face
upsets the first SIMPLEC iterations (the pressure-correction matrix stops
being positive definite). A lower momentum relaxation for the first
iterations (`[[schedule]]`, [recipe 39](runs.md#schedule)) helps further.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/cht_turbulent_channel.toml --out output/cht_channel
target/release/foehn flow examples/cases/flow/cht_heat_sink_turbulent.toml --out output/cht_sink
```

**Limits of this step.** Steady only (transient conjugate heat transfer
since PR 159, recipe 159). The interface takes the wall function of the momentum
treatment of the flow; a wall-resolved mesh on the fluid side needs
y⁺ ≲ 1 like any wall. The turbulence fields are not written on the whole
mesh yet (velocity, pressure and temperature are).

<a id="cht-transient"></a>
## 159. Follow how a solid and a fluid heat up together (transient conjugate heat transfer)

**The case.** A conjugate case of recipe 156 or 158 with a `[time]`
table. The solid regions need nothing new: their density and specific
heat, which a steady run does not use, now set how much heat they store.

```toml
[time]
scheme = "bdf2"                # or "crank-nicolson", "bdf1"
time_step = 5.0
end_time = 3000.0

[solver]
outer_iterations = 3           # the flow at Courant numbers far above 1

[solver.momentum]
relaxation = 0.9
```

The time step follows the heat-up of the solid, not the flow: a wall of
heat capacity ρ c_p t per area that loses heat with h to the flow warms
with the time constant ρ c_p t/h, often minutes, while the flow passes in
seconds. At Courant numbers of 10 to 100 the flow needs two or three outer
iterations per step and a momentum relaxation below 1 (with one outer
iteration the relaxation must be 1, CASE005). A flow that does not
change, as here, settles in the first steps; the energy equation of all
regions is solved in every step to `[solver.energy] tolerance`. The
temperature takes BDF2 whatever the scheme of the flow, as every scalar
([recipe 63](scalars.md#passive-scalars)), so a Crank–Nicolson run gives the same second
order in time.

**What happens.** The fluid and the solid cells share one matrix with the
time terms of both, ρ c_p V/Δt of each cell's own material, so the heat
flow through an interface and the heat stored on its two sides come from
the same solve; there is no coupling iteration between a fluid and a
solid solver and no time lag at the interface. The time levels of the
temperature follow those of the flow: an adaptive step, a rejected step
(D65) and the return to the last valid state (D63) rewind the solid with
the fluid.

**The output.**
- `heat.csv`: the heat balance of every step, what the boundaries bring
  in by conduction and with the flow, the sources, the heat stored in the
  step per region (`fluid_storage`, `<region>_storage`), the heat flow
  through every interface (`interface-<region>_heat`, into the fluid)
  and, with solids, through every heated or cooled wall
  (`<boundary>_heat`, into the solid or the fluid), the imbalance and its ratio to the largest flow. The run record
  (`run.jsonl`) carries the same per step under `heat`.
- `probes.csv`: `<probe>_T`, the temperature of the probe's cell, also in
  a solid (velocity and pressure are zero there, as in the fields).
- `fields_<step>.vtkhdf` (`fields_every`) on the whole mesh.
- the report: the largest relative imbalance of a step
  (`transient.heat_relative_max`) and the heat stored per region in the
  last step.

**An exact solution.** `[energy] exact` takes `erf` and `erfc`, so a
conduction problem with an exact solution reports the L2 error of the
temperature and, with `[verification] levels` or `time_steps`, the
observed orders (`scalar_order`); `cht_contact_transient.toml` (two bodies
brought into contact) does this.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/cht_heated_wall_transient.toml --out output/cht_wall_t
target/release/foehn flow examples/cases/flow/cht_contact_transient.toml --out output/cht_contact
target/release/foehn flow examples/cases/flow/cht_contact_transient.toml --out output/cht_contact_time \
    --set 'verification.time_steps=[20.0, 10.0, 5.0, 2.5]'
```

**Limits of this step.** No sliding meshes with solids, no restart of a
conjugate run yet, and the turbulence fields are not written on the whole
mesh. A periodic flow whose solid only follows the cycle-average (an
exhaust manifold over an engine cycle) is the cycle-averaged coupling of
D204, which comes later; until then such a case runs the full transient,
with the thermal acceleration of recipe 180 to bring the solids to their
cycle-mean state sooner.

<a id="cht-contact"></a>
## 160. Put a contact resistance between two parts, orient an orthotropic solid, heat a component

**Contact resistance and thin walls.** Every face between two regions of
a conjugate case is found from the cell zones; an `[interfaces.<name>]`
table only adds a resistance to the faces between two of them:

```toml
[interfaces.pad]
regions = ["chip", "board"]         # solid regions, a fluid region, or "fluid"
contact_resistance = 2.0e-4         # m²K/W

[interfaces.coating]
regions = ["fluid", "housing"]
thin_wall = { thickness = 5.0e-4, conductivity = 0.2 }   # t/k; or material = "<name>"
```

The face conductance is then the series
|S|/(R_P + R″_c + R_N) of the two half cells and the resistance (D157
§9.1); the heat flow is the same on both sides of the face, and the two
face temperatures differ by q R″_c. A `thin_wall` here is a resistance
without heat capacity; a `material` gives k(T) at the face temperature.
Between two fluid regions an entry is always a `thin_wall`
([recipe 543](#exchanger)), and an entry whose regions do not touch is
refused (CHT004). Typical values: a thermal pad or grease 10⁻⁵ to 10⁻⁴ m²K/W, two
machined metal faces pressed together 10⁻⁴ to 10⁻³, an oxide or paint
layer t/k.

**Orthotropic solids.** A solid material may have three principal
conductivities along two axes (the third is normal to both):

```toml
[materials.board-laminate]
kind = "solid"
density = 1900.0
specific_heat = 1100.0
conductivity = { form = "orthotropic", values = [25.0, 0.35, 25.0], axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]] }

[regions.board_2]                   # the same material, turned
kind = "solid"
zones = ["board_2"]
material = "board-laminate"
axes = [[0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]]
```

`axes` of a region replace those of its material, so one winding or
laminate material can be oriented differently in every part (MAT008
without axes). Each value can be a form of T. The matrix takes the
conductivity of the face normal, n̂·K·n̂; the rest of the flux, the part
that the tangential gradient drives through an inclined K, is a deferred
correction, so that a linear temperature in an orthotropic solid is exact
on any mesh (`cht_orthotropic_patch.toml`). Frames that follow the
geometry (cylindrical frames of e-motor windings, frames from fields) come
later (L48).

**Heat sources of a region.** `[[energy.sources]]` heats a single
region, in addition to `[energy] source`:

```toml
[[energy.sources]]
region = "chip"
power = 1.0                         # W over the region, spread by volume (a number or an expression of t)

[[energy.sources]]
region = "winding"
power_density = "2.0e5 * (1 + 0.004 * (t - 10))"   # W/m³, of x, y, z, t
```

The power enters the heat balance as a source (`sources` in the report
and in `heat.csv`); ENE008 for an unknown region or without exactly one
of the two keys. In a 2D case `power` is the power of the slice, so give
the depth of the mesh the value it has.

**Interface faces and their gradients.** Next to an interface the
gradient of T jumps; a cell there takes the face temperature of its own
side in place of the cell across in its least-squares gradient (one-sided
gradients, §9.2), and the flux through the face uses the face-normal
temperatures of both sides, so that skewed cells at an interface give no
error for a piecewise-linear temperature. This is automatic in every
conjugate case and needs no key. The report gives each pair of regions:
`interface-<solid>` between the fluid and a solid (heat into the fluid,
temperature of the fluid side) and `interface-<a>-<b>` between two solids
(heat into `a`, the first in alphabetical order, temperature of its side).

**Converge the energy solve.** A conjugate matrix with large conductivity
ratios needs more BiCGStab iterations than a fluid alone; if the run
converges with a heat balance that does not close (ENE007), raise
`[solver.energy] max_iter` (300 to 500) and tighten its `tolerance`
(10⁻¹⁰): the circuit board of entry 160 closes to 10⁻¹² with 500.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/cht_circuit_board.toml --out output/cht_board
target/release/foehn flow examples/cases/flow/cht_orthotropic_patch.toml --out output/cht_patch
```

**Limits of this step.** The cross terms of an orthotropic solid at a
convection boundary are taken with the weight of the face value (exact
at a fixed temperature, a flux boundary carries its given flux); thin walls
with heat capacity, layers and in-plane conduction (D189), and the entropy production of a contact resistance in the
second-law check come later. Periodic meshes with solids (the thick-walled
channel of V7.10) are not yet possible (ENE006).

<a id="cht-acceleration"></a>
## 180. Bring the solids of a transient conjugate run to their state sooner (thermal acceleration)

A solid warms up with its time constant, often minutes, while the flow
settles in seconds or follows a cycle of milliseconds; a transient run
that only needs the operating point (a steady state, or the cycle mean
of a periodic flow) spends most of its steps waiting for the solid. The
steady temperatures of a solid do not depend on its ρ c_p, so the run can
scale ρ c_p of the solids down until they have settled, and then give it
back (D213):

```toml
[energy.acceleration]
inertia_scale = "auto"     # or a factor 0 < f <= 1
# regions = ["wall"]       # default: every solid region
# restore = "settled"      # or a time in s at which the restore starts
# period = 0.04            # s, of a periodic flow: a window is one period
# window_steps = 10        # without a period: steps per window
# settle_tolerance = 1e-3  # change still to come, of the solids' rise
# restore_ramp = 3         # windows over which f rises back to 1 (3 with a period, 0 without)
# target_windows = 2       # auto: scaled time constant (2 with a period, 1 without)
# settle_windows = 2       # windows after the restore before the history counts as physical
```

**What happens.** With a factor, the solids run with f ρ c_p from the
first step. With `"auto"`, the first window runs with the true ρ c_p;
at its end the run measures each solid region's conductance G to the rest
(the change of its interface heat flow when it is 1 K warmer, from two
steady solves of the energy equation with every solid held and the flow as
it is, plus its outer boundaries with a temperature or a convection
condition), its true heat capacity C and its time constant τ = C/G, and
sets f = (target windows × window)/τ, at least 10⁻⁴. τ leaves out the
conduction inside the solid (a small Biot number); where it matters, the
acceleration is milder than asked for, never stronger. Every window the
run checks whether the solids' window-mean temperatures have settled; then
the true ρ c_p comes back: at once without a period (exact, the flow is
not periodic), raised geometrically over `restore_ramp` periods with a
period (a jump would leave the part of the accelerated swing that the
solid had at that moment in its deep temperature, where it decays only
with the true time constant; gallery 180).

**What is exact and what is not.** The steady state and the cycle mean of
a periodic flow are those of the true solid (to the settle tolerance;
the cycle mean to second order in the swing through h(T_w), μ(T) and
radiation). The history before the restore is not physical: the solids'
time runs 1/f times faster, and in a periodic flow their skin depth and
surface swing are 1/√f too large while accelerated (ACC003 when the skin
reaches through the region). The result gives `physical_from`, the restore
time plus `settle_windows` windows; use only what comes after it for
cycle averages, swings and histories. A run that ends before the restore
warns (ACC002).

**The output.**
- `heat.csv`: the column `inertia_scaling`, the heat the true ρ c_p would
  have stored in addition (W): storage + inertia_scaling is the storage of
  the true solids; the balance of the solved equation (`imbalance`) closes
  as without acceleration.
- the report, `transient.acceleration`: per region the factor, C, the
  measured G and τ (auto), the skin depth and thickness (with a period) and
  the heat booked as inertia scaling over the run (J); the times of the
  measurement, of the settling, of the start and end of the restore,
  `physical_from` and `history_physical`.
- the log and the run record: one ACC004 line for every step of it.

```
target/release/foehn flow examples/cases/flow/cht_heated_wall_accelerated.toml --out output/acc
target/release/foehn flow examples/cases/flow/cht_heated_wall_periodic_accelerated.toml --out output/per
```

**When not to use it.** A steady conjugate run has no ρ c_p of a solid in
its equations: nothing to accelerate (ACC001). When the heat-up history
itself is wanted (a component warming in a steady cooling flow, a drive
cycle), the solids must keep their true ρ c_p; the frozen-flow march of
D118, which keeps the true history with large steps, comes later. For an
exhaust manifold over many engine cycles the cycle-averaged loop of
recipe 190 solves the solid steady with the cycle-averaged heat transfer:
the limit f → 0 of this acceleration, without the swing.

<a id="cht-cycle"></a>
## 190. Couple a periodic flow with slow solids by cycle averages (exhaust manifolds, pulsating flows)

A periodic flow (an engine cycle, a blade passing, a pulsating jet)
settles in a few cycles, its solids in thousands. When the operating
point of the solids is wanted, not their history, the run can hold the
solids, average the heat transfer over a cycle and solve the solids steady
with it, a few times over, until the wall temperatures stop changing
(D204):

```toml
[energy.cycle]
period = 0.04               # s, a whole number (>= 2) of time steps
# warmup_cycles = 1         # after every update, not averaged
# average_cycles = 1
# max_cycles = 6            # per fluid phase, while the flow is not periodic (CYC002)
# cycle_tolerance = 0.005   # relative change of the mean interface heat flow between cycles
# max_updates = 5
# tolerance = 0.5           # K, largest change of the wall temperature per update
# heat_tolerance = 0.005    # relative change of the interface heat flow per update
# relaxation = 1.0          # of the first update
# update = "quasi-newton"   # later updates: "quasi-newton" | "aitken" | "relaxation"
# solid_model = "mean-flow" # or "robin": the classic first-cell Robin pair (slow)
# enabled = true            # false: the same case fully coupled, as its reference
```

The case needs a fixed time step and solid regions; it excludes
`[energy.acceleration]` (CYC001). `time.end_time` is an upper bound: the
run stops when the loop has converged or reached `max_updates` (CYC004).

**What happens.** A fluid phase runs `warmup_cycles` + `average_cycles`
cycles with the solids held (more, up to `max_cycles`, until the mean
interface heat flow of the last two cycles agrees within
`cycle_tolerance`). Per interface face it accumulates the fluid-side
conductance, the heat flow and the reference temperature, and per face the
mass flux. The solid phase solves the energy equation steady with the
fluid convected by the cycle-mean mass flux, the solids free and the
difference between the transient and the mean-flow heat flow of each face
added to its solid cell; the new wall temperatures go to the next fluid
phase, which continues from its own last state. The loop stops when the
largest change of the wall temperature is below `tolerance` and the heat
flow changes by less than `heat_tolerance`.

**What is exact and what is not.** At convergence the cycle-mean heat
flow of every interface face is that of the periodic flow at the final
wall temperature, and the solids are in the steady state under it. The
swing of the wall temperature over a cycle is not in the result (LIM009),
nor its correlation with the heat-transfer coefficient: in gallery 190 the
wall is within 0.4 % of the rise of the fully coupled periodic state. The
fluid fields at the end are those of the last fluid phase.

**The output.**
- `cycle_coupling.csv`: one row per update with the time, the cycles of the
  fluid phase and whether it was periodic, the cycle-mean heat flow of each
  interface, its change, the largest and mean change of the wall
  temperature, the mean wall temperature, the relaxation of the update and
  the heat balance of the solid phase.
- `cycle_faces.csv`: per interface face of the last update its position,
  area, fluid-side conductance, reference temperature, heat flux into the
  solid and wall temperature, for mapping or post-processing.
- the report, `transient.cycle_coupling`: the same per update, `converged`,
  the cycles and the end time; CYC005 lines in the log and the run
  record.

```
target/release/foehn flow examples/cases/flow/cht_pulsating_channel_cycle.toml --out output/cyc
target/release/foehn flow examples/cases/flow/cht_pulsating_channel_cycle.toml --out output/cyc_ref \
    --set energy.cycle.enabled=false --set time.end_time=4000.0
```

**When not to use it.** When the history of the solids matters (a
warm-up, a drive cycle) use the true transient run or the frozen-flow march
(D118, later); when the swing at the surface matters (thermal fatigue) add
the skin swing and a few fully coupled cycles at the end (recipe 202). A
flow that
is not periodic has no cycle mean: use the thermal acceleration of recipe
180. Keep `solid_model = "mean-flow"`; `"robin"` is the classic
first-cell Robin loop, kept to compare: it needs many more updates
(gallery 190).

<a id="cht-cycle-skin"></a>
## 202. Get the swing of the wall temperature from the cycle loop, and restart a conjugate run

The loop of recipe 190 holds the solids at their cycle mean, so the wall
temperature does not swing over a cycle (LIM009). Two keys bring the
swing back:

```toml
[energy.cycle]
period = 0.04
skin = "effusivity"        # the swing of a thin skin from √(k ρ c_p); default "none"
# skin_harmonics = 10      # harmonics of the period (at most half the steps of a cycle)
resolved_cycles = 3        # fully coupled cycles after the loop; default 0
max_updates = 10           # the swing takes a few more updates
```

**The skin swing.** The loop takes the harmonics of the heat flux into
each interface face over the averaged cycle and gives the held solid cell
the swing that a semi-infinite solid of the region's effusivity
e = √(k ρ c_p) has under that flux, less the drop over its half cell. The
flow of the next fluid phase sees the swinging surface; the swing
amplitudes are updated with the wall temperatures, and the loop converges
when both change by less than `tolerance` (the change of the swing is in
`cycle_coupling.csv` as `swing_change`). `cycle_faces.csv` gives per face
the estimated `t_wall_amplitude`, `t_wall_min` and `t_wall_max`. It holds
where the skin depth δ = √(2k/(ρ c_p ω)) is small against the wall:
CYC003 warns where δ is more than a third of a region's thickness V/A,
and there `resolved_cycles` is the answer.

**Fully coupled cycles at the end.** With `resolved_cycles` the loop
releases the solids when it ends and runs that many cycles fully coupled,
from the decaying swing profile of the skin (so the mean does not drift).
They give the exact swing: `resolved_t_wall_min` and
`resolved_t_wall_max` per face, and `transient.cycle_coupling.resolved`
in the report with the heat flow of the last cycle. Two or three cycles
are enough for the swing; they cost what fully coupled cycles cost.

**Restart a conjugate run.** `restart.h5` now holds the temperature of the
solids with its old time level, and the state of the cycle loop, so
conjugate runs restart like any other:

```toml
[run]
restart_final = true      # the default; or restart_every = N
# later run:
restart = "output/a/restart.h5"
```

The continuation is bit-identical with the same mesh order (a mapped
order is refused for the loop: its state follows the face order). A
restart with `[energy.acceleration]` is refused (ENE006): the
scaled ρ c_p and its schedule are not in the file. A restart file of a
loop read by a case without `[energy.cycle]` continues fully coupled.

```
target/release/foehn flow examples/cases/flow/cht_pulsating_channel_skin.toml --out output/skin
target/release/foehn flow examples/cases/flow/cht_pulsating_channel_skin.toml --out output/skin_ref \
    --set energy.cycle.enabled=false --set time.end_time=10000.0
```

Gallery 202 compares the two: the loop ends at 1250 s within 0.016 K of
the periodic state and within 0.1 % on the swing; the fully coupled run
needs 4400 to 5550 s.

<a id="cht-frozen-flow"></a>
## 208. Warm up a conjugate run with the flow held, or the warm-up history of a periodic flow

**When.** A transient conjugate run whose flow settles within seconds and
whose solids warm over minutes or hours: a cooling flow over electronics,
a heated wall, a part brought to temperature. The flow's step (a Courant
number of a few) then sets every step of the warm-up. Hold the flow once
it has settled and march only the temperatures with long steps:

```toml
[time]
time_step = 0.5            # the flow's step
end_time = 3000.0

[energy.frozen_flow]
time_step = 10.0           # s, the step of the march with the flow held (>= the [time] step)
refresh_change = 2.0       # K: refresh a flow that follows T when a fluid temperature has moved by this
# start = "settled"        # or a time (s) for the first hold
# window_steps = 10        # the settling test: windows of flow steps ...
# settle_tolerance = 1e-3  # ... rms change of the velocity per window, and still to come
# refresh_every = 0        # frozen steps between refreshes at most (0: only by refresh_change)
# iterations = 20          # energy solves per frozen step at most
# enabled = false          # the same case fully coupled: its reference
```

**What it does.** Coupled steps until the flow has settled, then energy
steps of fluid and solids (one matrix) with velocity, pressure, mass flux
and turbulence held. A flow that follows the temperature (a viscosity
form that depends on T, or buoyancy) is refreshed by coupled steps, until
it has settled again, whenever a fluid temperature has moved by
`refresh_change` since it was held; a flow that does not is held once.
The heat balance closes in every step, and restarts continue bit for bit
in any phase.

**Choose the step and the refresh.** The march is implicit, so its step
is set by the accuracy of the temperature history, not by stability: a
tenth to a fiftieth of the solids' time constant is a good start.
`refresh_change` trades steps for accuracy where the flow follows T: on
the heated wall of gallery 208 (a viscosity that halves over 17 K) 2 K
gives 557 steps and 0.06 K at most against the fully coupled run, 0.5 K
gives 794 steps and 0.05 K at most, 0.002 K at the end. A flow whose
boundary values or forces change with time is not held correctly between
refreshes (FRZ004 warns); give it `refresh_every`, or run it fully
coupled. A flow that never settles (FRZ002) is periodic: use the cycle
loop below.

**What to read.** `result.json` → `solves[0].transient.frozen_flow`:
`frozen_at`, `frozen_steps`, `coupled_steps`, `refreshes`,
`solves_mean`, `fluid_change` and the `phases` with their reason
(`start`, `settled`, `start time`, `temperature`, `refresh_every`). The log has one FRZ003 line
per hold and refresh. LIM010 in the limitations says the flow was held.
Not with `[energy.acceleration]`, `[energy.cycle]`, the variable density
or an adaptive step (FRZ001).

**The warm-up history of a periodic flow.** A pulsating or rotating flow
never settles, so the cycle loop of recipe 190 holds the wall instead.
`solid = "transient"` makes its solid phase a march under the cycle-mean
flow, so the loop gives the warm-up history, not only the end state:

```toml
[energy.cycle]
period = 5.0
solid = "transient"
march_cycles = 20          # periods of physical time per update (>= warmup + average cycles)
march_steps = 5            # steps of the march per update (default 4)
max_updates = 40           # the loop stops at the tolerance or at end_time
```

Each update marches fluid and solids over `march_cycles` periods (the
fluid phase that has run included); the clock then jumps over the rest,
by whole periods. The wall at time + `march_jump` of each row of
`cycle_coupling.csv` is the history; `relaxation` must stay 1 (the march
is not a fixed-point step). On the channel of gallery 208 the history is
within 0.21 K of the fully coupled cycle means over a 35 K rise, in 780
steps instead of 6000.

```
target/release/foehn flow examples/cases/flow/cht_heated_wall_frozen.toml --out output/frz
target/release/foehn flow examples/cases/flow/cht_heated_wall_frozen.toml --out output/frz_ref \
    --set energy.frozen_flow.enabled=false
target/release/foehn flow examples/cases/flow/cht_pulsating_channel_warmup.toml --out output/wu
target/release/foehn flow examples/cases/flow/cht_pulsating_channel_warmup.toml --out output/wu_ref \
    --set energy.cycle.enabled=false
```

<a id="two-fluids"></a>
## 206. Put several fluids in one conjugate case (water and air in a heat exchanger)

Give every fluid zone of the mesh a fluid region with its material; the
cells outside the regions keep the `[fluid]`. A region may also give the
temperature at which its material is evaluated, where its properties stay
constant (`[energy] temperature_dependent = false`, or the density, which
stays that of the region until the variable density of stage MF-B):

```toml
[fluid]
material = "water"
temperature = 293.15

[regions.tubes_water]
kind = "fluid"
zones = ["tube_side"]            # the [fluid]: water at 293.15 K

[regions.shell_air]
kind = "fluid"
zones = ["shell_side"]
material = "air"
temperature = 573.15             # air evaluated at 300 °C

[regions.tubes]
kind = "solid"
zones = ["tubes"]
material = "steel"               # any number of solid regions
```

Rules the run checks before it starts:

- Fluids of different materials (or temperatures) may meet only through a
  solid region (REG004). Two regions of the same fluid may touch; they are
  one part of the flow.
- Fluid cells connected through faces form a **fluid part**. In a case of
  several parts every part with an inlet or an outlet needs a pressure
  boundary (an outlet or a pressure inlet) of its own (REG003); a part
  without either is closed ([recipe 541](#closed-parts)). The log lists the parts with their
  regions, fluids and boundaries (REG005): check that each part has the
  boundaries you meant.
- Not yet with several fluids (REG006): static pressure values with
  gravity, a rotating zone or frame, passive scalars and convective
  outlets. Both SIMPLEC and the coupled solver run
  several fluids.
- One fluid laminar, the other turbulent: [recipe 534](#region-models).

The report gives the heat flow through every interface
(`interface-<solid>` for the `[fluid]`, `interface-<fluid region>-<solid>`
for a fluid of its own) and the enthalpy flow of every inlet and outlet,
each with the enthalpy of its own fluid; gallery 206 is a water / oil
counterflow exchanger against ε–NTU.

```
target/release/foehn flow examples/cases/flow/cht_counterflow_two_fluids.toml --out output/two_fluids
```

<a id="region-models"></a>
## 534. Make one fluid region laminar beside a turbulent one, and give a region its own turbulent Prandtl number

`[turbulence]` sets the model of the case. A fluid region may switch it
off, or change the turbulent Prandtl number of its fluid:

```toml
[turbulence]
model = "k-omega-sst"

[regions.oil]
kind = "fluid"
zones = ["tube_side"]
material = "light-oil"
turbulence = "laminar"           # no eddy viscosity and no wall functions here

[regions.air]
kind = "fluid"
zones = ["shell_side"]
turbulent_prandtl = 0.9          # default: [energy] turbulent_prandtl
```

- **Decide by the Reynolds number of each stream**, on its hydraulic
  diameter: below about 2300 in a duct it is laminar. A turbulence model
  does not find that out by itself: in the air gap of gallery 534
  (Re = 1489) SST raises the pressure drop by 23 % and the heat by 16 %.
- A region is laminar or takes the model of `[turbulence]`; two different
  turbulence models in one run are refused (REG011).
- The model is that of a whole fluid part. Regions of the same fluid that
  touch must be laminar together (REG011 names a face where they are not).
- The log names the model of every part (REG005). The field `nu_t` is
  exactly zero in a laminar region, and k, ω or ε are written as zero there.
- Inlets of a laminar region need no turbulence values; given ones are
  ignored with the warning BC009.
- Not with `[les]`, `[[mrf]]` or `[[sliding]]` (REG011).

```
target/release/foehn flow examples/cases/flow/cht_laminar_gas_turbulent_water.toml --out output/region_models
```

<a id="closed-parts"></a>
## 541. Seal a gas or a liquid between solids beside other fluids, with its own gravity and pressure

A fluid part without any inlet or outlet is **closed**. It needs no
pressure boundary: the solver pins its pressure in a cell of its own, and
the log says `closed (pressure level of a reference cell)` for it (REG005).

```toml
[gravity]
vector = [0.0, -9.81, 0.0]

[buoyancy]
model = "variable-density"       # or "boussinesq"

[energy]
density = "variable"             # not with "boussinesq"
thermodynamic_pressure = "closed-volume"

[regions.argon]
kind = "fluid"
zones = ["gap"]
material = "argon-fill"
temperature = 293.15             # with operating_pressure: the state of the fill
operating_pressure = 101325.0

[regions.oil.buoyancy]           # optional, per fluid
model = "none"                   # no body force in this fluid
[regions.water.buoyancy]
reference_temperature = 300.0    # default: the temperature of the region
```

- **The mass** of a closed gas is that of its fill: its material at its start
  temperature (`[energy] initial`) and its operating pressure. Its pressure
  p₀ then follows the temperatures. The log and `flow.json`
  (`density.closed_parts`) give p₀, the fill pressure and the mass of
  every closed part.
- With `density = "variable"` a closed gas needs `thermodynamic_pressure =
  "closed-volume"` (BUO005). Open parts keep their operating pressure. A
  closed *liquid* of variable density is refused (ENE009): it has no gas
  that takes its expansion; use the Boussinesq model for it.
- **Buoyancy.** Every fluid takes ρ_ref and β from its own material at the
  temperature of its region. `[regions.<name>.buoyancy]` changes them for
  one fluid or switches its buoyancy off. It takes the model of
  `[buoyancy]` or `none` (REG011).
- **Pressure values** at the boundaries are reduced pressures (without the
  weight of the column of that fluid); `pressure_kind = "static"` is
  refused with several fluids and gravity (REG006).
- **No steady state?** Tall gaps turn unsteady above Ra ≈ 5600 to 8000 on
  the gap width (gases). When the residuals stop at 10⁻⁶ there, run in
  time (`[time]`); closed parts and their restart work in time as well.
- Closed parts run on one rank and on the CPU, as every conjugate case.

```
target/release/foehn flow examples/cases/flow/cht_triple_glazing.toml --out output/triple_glazing
```

<a id="exchanger"></a>
## 543. Part two fluids by a thin wall without cells, and get duty, effectiveness, NTU and UA

**A thin wall between two fluids.** Plates, foils and tubes that are thin
beside the channels need no cells. Let the cells of the two streams touch
in the mesh (shared nodes) and give the faces between them a wall:

```toml
[regions.warm]
kind = "fluid"
zones = ["warm"]
[regions.cold]
kind = "fluid"
zones = ["cold"]

[interfaces.foil]
regions = ["warm", "cold"]
thin_wall = { thickness = 4e-4, conductivity = 0.2 }   # or material = "<solid>"
```

- For the flow every such face is a no-slip wall of each stream; the walls
  are called `interface-foil-warm` and `interface-foil-cold` in the report
  and the wall files. With a turbulence model each side has its own y⁺ and
  its own thermal wall function.
- For the temperature the face carries t/k in series with the two fluid
  sides. The wall stores no heat and conducts none along itself. That fits
  as long as its conduction along the flow is small: k t/L beside the
  capacity rate of the streams per width. Mesh the wall when it is not (a
  thick copper plate, a slow liquid), or for a fin.
- The two regions count as two fluids, also with the same material and
  without a `temperature` of their own. Each needs its own outlet or is
  closed ([recipe 541](#closed-parts)).
- An entry has one resistance: put fouling into the thickness or the
  conductivity (1/k_eff = 1/k + R″/t).
- Not in this version: `[radiation]` in such a case, and the thermal
  storage of the wall (CHT004, RAD001 say so).

**The numbers of an exchanger.** Name one region of each stream:

```toml
[[output.exchangers]]
name = "recovery"          # default "<hot>-<cold>"
hot = "warm"
cold = "cold"
# arrangement = "parallel" # default "counterflow", also for cross flow
```

It works for every conjugate case, with meshed walls too. A stream is all
the fluid connected with the region; a region of several separate channels
adds them up. The log and `flow.json` (`exchangers`) give, per exchanger:

| Value | Definition |
|---|---|
| inlet and outlet temperature | mean over the inlets and over the outlets, weighted with the mass flow; what flows back in at an outlet is taken off there |
| C | capacity rate ṁ c̄_p from the enthalpies and the temperatures of the stream |
| duty Q | mean of the heat the hot stream gives and the cold one takes; `unbalanced` is the difference |
| effectiveness ε | Q/(C_min (T_hot,in − T_cold,in)) |
| UA | Q/ΔT_lm with the log-mean of the two end differences; for cross flow it contains the factor F |
| NTU | UA/C_min |

`exchanger.<name>.duty`, `.effectiveness`, `.ntu` and `.ua` are columns for
`[log] columns`; duty and effectiveness are there without asking. Their
approach to a constant shows better than any residual that an exchanger has
converged.

**When the two heats differ** by more than 2 % the run warns (EXC002). Either
heat goes elsewhere, or the temperatures are not converged: walls that are
thin or conduct well need the energy equation without under-relaxation
(`[solver.energy] relaxation = 1.0`), and a stream with a large capacity
rate (water beside air) hides an open balance in its residual, so use
`[solver] tolerance = 1e-8`.

```
target/release/foehn flow examples/cases/flow/cht_plate_stack.toml --out output/stack
```

<a id="tube-fin-cell"></a>
## 548. Model one cell of a tube-and-fin exchanger, and get the fin efficiency

**1. The cell.** Use the symmetries: from the axis of a tube to half the
transverse pitch, from the middle of a fin to the middle of the gap, the
whole depth of the fin in the flow direction, about one tube pitch before it
and one and a half behind it. `examples/meshes/tube_fin_cell.py` makes such
a mesh (standard library only); change the lengths at its top.

```
mkdir -p target/tube_fin
python3 examples/meshes/tube_fin_cell.py target/tube_fin/cell.msh
target/release/foehn flow examples/cases/flow/cht_tube_fin_cell.toml --out output/tube_fin
```

**2. The regions.** Air and water are two fluid regions, fin and tube two
solid ones. Between fins the air is laminar as a rule (Re on the gap below
about 2000), the water in the tubes turbulent, so the air region takes
`turbulence = "laminar"` ([recipe 534](#region-models)). Give the fin cells,
two across half its thickness: it conducts along itself, which a `thin_wall`
does not.

**3. The solver.** Fins and tubes conduct so well, and the water carries so
much heat past the cell, that three settings are needed:

```toml
[solver]
algorithm = "coupled"
tolerance = 1e-8              # the enthalpy of the water hides an open balance

[solver.energy]
relaxation = 1.0              # with 0.9 the balance was open by a factor of two after 800 iterations
preconditioner = "reduction"  # 4 to 6 linear iterations; the default stops at 50 and the run diverged
```

With `[[output.exchangers]]` the run warns when the water does not give what
the air takes (EXC002).

**4. The fin efficiency.** Run the case again with fins and tubes that
conduct 100 times better (nearly isothermal):

```
target/release/foehn flow examples/cases/flow/cht_tube_fin_cell.toml --out output/tube_fin_iso \
    --set materials.fin-aluminium.conductivity=22000.0 --set materials.tube-copper.conductivity=39000.0
python3 -c "from tools.plot.cht_tube_fin_cell import fin_efficiency; print(fin_efficiency('output/tube_fin', 'output/tube_fin_iso'))"
```

The ratio of the two UA of the air side, −C ln((T_tube − T_out)/(T_tube −
T_in)), is the surface efficiency η_o, and η_f = 1 − (1 − η_o) A/A_fin. The
three numbers printed are h (W/(m² K)), η_f and the η_f of Schmidt's formula.
The step `fins` of `tools/check/heat_exchanger.py` does all this on the
coarse mesh.

<a id="buoyancy"></a>
## 186. Switch on gravity and buoyancy; which pressure do my boundary values mean

**Switch on gravity and the buoyancy.** Two tables, next to `[energy]`:

```toml
[gravity]
vector = [0.0, -9.81, 0.0]          # m/s²
reference_point = [0.0, 0.0, 0.0]   # x_ref of the reduced pressure (default)

[buoyancy]
model = "boussinesq"
expansion_coefficient = 3.333e-3    # β (1/K); default from the fluid's density
# reference_temperature = 300.0     # T_ref (K); default [fluid] temperature
```

The Boussinesq model keeps the density ρ₀ constant everywhere except in
the body force, which becomes −ρ₀ β (T − T_ref) g. It holds while β ΔT is
small; above 0.1, BUO002 warns, and the variable density of [recipe
195](#variable-density) is the model to use. Without `expansion_coefficient`, β comes from the
fluid's density at T_ref (1/T_ref for an ideal gas); a constant density
without β is refused (BUO003), and so is a buoyancy model without
`[gravity]` or `[energy]` (BUO001, BUO003). `[gravity]` with the energy
equation but no model warns (BUO004): the temperature then drives no
flow. The force enters the faces exactly like the pressure gradient (the
balanced force of D154), so a fluid at rest in a stratification stays at
rest on any mesh ([gallery 186](../gallery/energy.md#buoyancy)).

**Steady runs.** SIMPLEC and the coupled algorithm take a pseudo-time
step of 1/N, with N = √(|g| β ΔT / L) the buoyancy frequency, so that the
internal waves of a stratification settle instead of being overshot.
`[solver.pseudo_time] factor` scales the step; a factor above 1 rarely
helps, because the slow part is the plume or the roll finding its place.
A laminar plume takes about 2000 iterations on 6000 cells.

**Which pressure do my boundary values mean.** With `[gravity]` the
solver works with the **reduced pressure**

p′ = p − ρ_ref g·(x − x_ref),

the static pressure minus the hydrostatic pressure of a fluid at ρ_ref.
p′ is what drives the flow: a fluid at rest at ρ_ref has p′ = 0
everywhere, at every height. The result has both, `pressure` (p′) and
`static_pressure` (p).

The values of the pressure boundaries (`static-pressure-inlet`,
`total-pressure-inlet`, `static-pressure-outlet`,
`total-pressure-outlet`) are **p′ by default**:

| `pressure_kind` | The value means | 0 means | Use it for |
|---|---|---|---|
| `"reduced"` (default) | p′ = p − ρ_ref g·(x − x_ref) | an opening to an ambient at rest at ρ_ref, at every height | openings, windows, tall outlets, anything open to a still surrounding |
| `"static"` | the static pressure p; the solver uses p′_b = p_b − ρ_ref g·(x_f − x_ref) per face | 0 Pa static at every face: a uniform static value | a measured or specified static pressure at one height, a gauge reading |

<img src="../figures/gallery/buoyancy_pressure_kinds.png" alt="A liquid rising at 0.05 m/s in a channel 0.1 m wide and 2 m tall with gravity downwards. Left: the reduced pressure p prime, which falls by only 6.5 Pa from bottom to top, the friction. Middle: the static pressure p, which falls by 19.6 kPa, mostly the weight of the liquid. Right: p prime and p along the channel axis for an outlet given as p prime = 0 and for one given as the static pressure minus 19 620 Pa; the curves of the two runs lie on top of each other" width="800" height="431">

A liquid (ρ = 1000 kg/m³) rising at 0.05 m/s in a channel 2 m tall shows
both. `buoyancy_channel_reduced.toml` gives the outlet as p′ = 0, and
`buoyancy_channel_static.toml` gives it as the static pressure there,
p = −ρ g y = −19 620 Pa (relative to the inlet), with
`pressure_kind = "static"`. Both runs give the same flow to 10⁻¹¹. p′
falls by 6.5 Pa, the friction of the channel; p falls by 19.6 kPa, almost
all of it the weight of the liquid.

**The trap: a uniform static value over a tall opening.**
`buoyancy_open_box.toml` is a box of fluid at rest, open over its full
height of 1 m on one side. With the default kind, `pressure = 0.0` is the
ambient's own hydrostatic profile, and the fluid stays at rest (largest
speed 0). The same 0 Pa as a static pressure,

```
target/release/foehn flow examples/cases/flow/buoyancy_open_box.toml --out output/open_static \
    --set 'boundary.xmax.pressure_kind="static"'
```

is a uniform static pressure from bottom to top, while the fluid inside
carries 9.3 Pa of hydrostatic difference across the opening. Fluid is
pushed out at the bottom and drawn in at the top, at up to 3.5 m/s. The
physics has no such flow, and BUO006 warns when the hydrostatic difference
over a static-kind opening exceeds its dynamic pressure. Use the default
kind, or give the static profile as an expression of the height.

**Interpreting the results.** `static_pressure` is p = p′ + ρ_ref g·(x −
x_ref), the pressure a gauge would read relative to the reference point.
The wall forces of the report are integrated from the reduced pressure
p′. They leave out the uniform hydrostatic part, so a submerged body has
no Archimedes force ρ_ref g V in them; add it by hand where it matters.
The kinetic-energy ledger
(`balance.csv`) counts the work of the buoyancy force, so it still
closes.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/buoyancy_channel_reduced.toml --out output/chan_reduced
target/release/foehn flow examples/cases/flow/buoyancy_channel_static.toml --out output/chan_static
target/release/foehn flow examples/cases/flow/buoyancy_open_box.toml --out output/open_reduced
```

---

<a id="variable-density"></a>
## 195. Let the density of a gas follow its temperature (low-Mach variable density)

**When.** A gas whose temperature changes by more than about a tenth of
its absolute temperature: hot air in an oven or an enclosure with a
heater, an exhaust gas cooled in a duct, air that a heater expands in a
closed volume, a liquid heated by tens of kelvins on its way through a
pipe. The flow stays slow (Mach below
about 0.3), so the pressure waves do not matter and the density depends
on the temperature and on one thermodynamic pressure p₀, not on the local
pressure (the low-Mach model, D151). For a few kelvins the Boussinesq
model of [recipe 186](#buoyancy) is enough and cheaper.

**Switch it on.** One key in `[energy]`:

```toml
[fluid]
material = "air"                    # or a material with a density form
temperature = 600.0                 # the start state and T_ref

[energy]
initial = 600.0
density = "variable"                # ρ(T, p₀) in every cell and face
# thermodynamic_pressure = "constant"   # p₀ = [fluid] operating_pressure (default)
```

The density comes from the fluid's density form: an ideal gas ρ = p₀ M/(R
T) (`density = { form = "ideal-gas" }` and a `molar_mass`, as air of the
material library has), or a table or law of the temperature for a liquid.
The momentum equation takes the full stress with −⅔ μ ∇·u, the pressure
equation the storage V ∂ρ/∂t of a transient run, and the energy
equation ρ per cell. Cases without the key keep the constant density of
`[fluid] temperature` and are bitwise unchanged. With gravity, `[buoyancy]
model = "variable-density"` switches the density on as well and gives the
body force (ρ − ρ_ref) g; the Boussinesq model and a constant density
form are refused (ENE009).

**Open or closed.** In a domain open to an ambient (an inlet and an
outlet, a pressure boundary) p₀ is `[fluid] operating_pressure` and
constant. In a closed domain (walls, symmetry planes and nothing else)
the gas cannot leave, so p₀ follows from its fixed mass:

```toml
[energy]
density = "variable"
thermodynamic_pressure = "closed-volume"   # p₀(t) from the mass of the start state
# pressure_work = "thermodynamic"          # dp₀/dt as a heat source (the default here)
```

A closed domain with a constant p₀ is refused (BUO005): heating would
create or destroy mass. A closed volume needs an ideal gas, and an open
domain cannot be one (ENE009). The pressure work dp₀/dt is on by default
in a closed volume, so that a heated gas warms with c_v; `pressure_work =
"none"` leaves it out and the gas warms with c_p, which is the right
answer only for an open domain. In an open domain that is hundreds of
metres tall, `pressure_work = "hydrostatic"` lets rising gas expand and
cool by g/c_p, 9.8 K per km, as in the atmosphere (ρ g·u as a heat source,
D570; it needs `[gravity]`). Give the air around then its real temperature
over the height, not a uniform one; the cooling towers of
[recipe 569](fog.md#fog-towers) do. `vd_closed_box_heating.toml` is the
check: a box at rest heated with 10⁴ W/m³ for 5 s reaches T and p₀
exactly, at any time step ([gallery 195](../gallery/energy.md#variable-density)).

**Steady runs.** SIMPLEC and the coupled algorithm both work and give
the same discrete solution (checked on the manufactured solution). A
closed cavity starts from rest; give a flow through a duct its inflow
velocity as `[initial] velocity`: from rest a heat source heats the still
gas far beyond its range before the flow arrives, and the run diverges. The large-ΔT cavity of gallery 195 takes
266, 808 and 2719 coupled iterations on 32², 64² and 128² cells clustered
to the walls, which the cold layer needs: on uniform meshes up to 96² the
heat flow is not yet in the asymptotic range.

**Interpreting the results.** The output has a `density` field. The
report has p₀, whether the volume is closed, the mass at the start and
at the end, the density range and the largest Mach number (ENE004 warns
above 0.3, where the low-Mach model no longer holds); `history.csv` of a
transient run has the columns `p0`, `mass`, `rho_min` and `rho_max`. A
mesh sweep gives the observed order and the GCI of p₀ and of the wall
heat flows. The ledgers book the new terms: the mass account the storage
of the density (it closes per step, `vd_closed_box_side_heated.toml`), the
heat account the storage ρ ∂h/∂t + h ∂ρ/∂t, and the kinetic-energy account
the pressure dilatation p ∇·u, the work of the expanding gas, as a
physical term, not numerical dissipation.

**Not yet.** Passive scalars, a restart, periodic meshes, convective
outlets, mass-flow inlets, wall mass fluxes and rotating zones are
refused with ENE006. The outlet value ⅔ρk of a turbulence model uses the
reference density.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/vd_cavity_large_dt.toml --out output/cavity
target/release/foehn flow examples/cases/flow/vd_heated_duct.toml --out output/duct
target/release/foehn flow examples/cases/flow/vd_closed_box_heating.toml --out output/box
target/release/foehn flow examples/cases/flow/vd_closed_box_side_heated.toml --out output/side
target/release/foehn flow examples/cases/flow/vd_mms_steady.toml --out output/vd_mms
```

<a id="all-speed-compressible"></a>
## 397c. Let the density of a gas follow the local pressure: sound waves and a gas that stores an inflow (all-speed compressible form)

**When.** A gas whose pressure changes in space or quickly in time by
more than the low-Mach model of [recipe 195](#variable-density) allows:
sound and pressure waves in a duct or a box, a volume that is filled or
emptied through one opening, later (stages AS3 to AS4b of [step
33](../requirements/step33-all-speed-compressible.md)) flow at a Mach
number above 0.3, shocks and a piston that compresses the gas. Below
Mach 0.3 without waves the low-Mach form gives the same flow and is the
one to use: it has turbulence, gravity, regions and the GPU, which the
all-speed form does not have yet.

**Switch it on.** One key in `[energy]`, the third value beside
`"constant"` and `"variable"`:

```toml
[fluid]
material = "air"                    # an ideal gas (a molar mass, density form "ideal-gas")
temperature = 300.0
operating_pressure = 101325.0       # p_op, absolute (Pa)

[energy]
initial = 300.0
density = "compressible"            # ρ = (p_op + p) M/(R T) in every cell and face
```

The density follows the local absolute pressure p_op + p and the
temperature, and the energy equation becomes the conservative total
energy ([recipe 397e](#all-speed-total-energy)). The pressure equation gains the storage of the density
(ψ V/Δt p′ with ψ = ∂ρ/∂p) and its convection (the mass flux times ψ/ρ of
the upwind cell), after Karki & Patankar (1989) and Demirdžić, Lilek &
Perić (1993); with ψ = 0 it is the pressure equation of every other
case, and cases without the key are bitwise unchanged. The matrix is no
longer symmetric, so the solve is BiCGStab; the preconditioner is chosen
per solve (Jacobi when the storage term dominates, at a small acoustic
Courant number, else the multigrid). SIMPLEC and the coupled algorithm
(steady, [recipe 397d](#all-speed-coupled)) and PISO (transient, `bdf1`
or `bdf2`) work; nothing else has to be set.

**The time step.** The scheme is implicit and stable at any time step,
but a wave is resolved only when the acoustic Courant number (|u| + a)
Δt/Δx stays below about one; 0.2 to 0.5 keeps a wave over tens of wave
lengths, and 30 cells per wave length give an error below 1 %
(`sound_pulse_tube.toml`: relative L2 error 1.0 × 10⁻³ with 0.28 on 400
cells). Above one the waves are damped and the run lists CMP010 with the
number under its limitations, not as a warning: for a slow filling or a
steady flow a large step is the right choice
(`compressible_tube_filling.toml` runs at 1.4). Three outer iterations
per step (`solver.outer_iterations`) are enough below an acoustic Courant
number of one; one is not enough, and above one take eight to twelve
([recipe 397e](#all-speed-total-energy)).

**Closed domains.** A transient closed domain needs no pressure boundary
and no reference cell: the storage term fixes the pressure level from the
mass in the domain (the check says so, BC015). So an inflow without an
outlet is allowed, and the gas stores it; give the inflow as a
`velocity-inlet` with `normal_velocity`, which may be an expression of
position and time:

```toml
[boundary.xmin]                     # a membrane in a wall: in and out, no net mass
type = "velocity-inlet"
normal_velocity = "u0 * exp(-((y - y0) / width)^2) * sin(2 * pi * freq * t)"
[boundary.xmin.energy]
temperature = 300.0
```

A steady closed domain keeps the mass of its start state, and the
pressure level is a result (`cavity_re100_compressible.toml`: 101 619 Pa
after the gas has warmed by the lid); a steady case with an inflow and no
outlet has no solution and is refused (BC014).

**Check a wave against the exact solution.** `[analytic] type =
"sound-pulse"` is a Gaussian pressure pulse that splits into two halves
running apart at the speed of sound (d'Alembert), with `[initial]
from_analytic = true` as the start field; the run reports the velocity
and pressure errors, and a sweep gives the observed order:

```toml
[analytic]
type = "sound-pulse"
amplitude = 100.0                   # Pa
width = 0.05                        # m
centre = 0.5                        # m
sound_speed = 347.20075             # m/s, see below
```

**Which speed of sound.** The isentropic one, a = √(γ R T/M) with
γ = c_p/(c_p − R/M): 347.2 m/s for air at 300 K. A wave warms the gas it
compresses (the total energy of stage AS2), so the pressure rises more
than at one temperature. (Stage AS1 alone carried sound at the isothermal
speed √(R T/M) = 293.5 m/s.) `flow.json` reports the acoustic Courant
number with this speed.

**Interpreting the results.** The pressure field `p` is relative to the
operating pressure, as everywhere; `flow.json` has under
`solves[].density.compressible` the operating pressure, the range of the
absolute pressure, the acoustic Courant number of the last step, the
continuity error (storage with the weights of the time scheme plus the
flow through the boundaries, relative to the larger of the two), the
total energy of the domain at the start and at the end of a transient
run, and the number of pressure solves, their iterations and how many
took the Jacobi preconditioner. `history.csv` has `mass`, `rho_min` and
`rho_max` per step. The log names the flow category "compressible (all-speed)".

**Not yet (refused with CMP001 or CMP002, each with its stage).**
Turbulence models, gravity and buoyancy, solid and several fluid
regions, species, sprays, two fluids, immersed bodies, radiation,
Crank–Nicolson, `thermodynamic_pressure` and `pressure_work` (the local
pressure replaces both). The moving mesh and the restart (AS4, AS4c),
several ranks (AS4d), a real gas (AS4b) and the GPU backends on one rank
(AS5) came with the later stages. Passive scalars, periodic
meshes, convective outlets, wall mass fluxes and rotating zones are
refused as for the low-Mach form (ENE006). A pressure that is not
positive stops the run (CMP003). In a time step the first-law table of
the energy ledger still has the rows of the low-Mach form and its check
(BAL004) is off until the ledger of AS4; the mass account of a step
takes the storage with the weights of the time scheme and closes with
`bdf2` too. Above a Mach number of 0.9 the density of a face comes from
the upwind side ([recipe 397g](#all-speed-boundaries)); the validated
range ends at Mach 3.3, the nozzle of that recipe (LIM002 above it).

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/sound_pulse_tube.toml --out output/pulse
target/release/foehn flow examples/cases/flow/compressible_tube_filling.toml --out output/filling
target/release/foehn flow examples/cases/flow/cavity_re100_compressible.toml --out output/cavity
target/release/foehn flow examples/cases/flow/sound_burst_box.toml --out output/burst
```

<a id="all-speed-coupled"></a>
## 397d. Run a steady compressible flow with the coupled algorithm (a gas with a large pressure ratio at low speed)

**When.** A steady flow of a gas whose pressure changes along the way by
a sizeable part of its absolute value: a leak through a seal or a gap, a
long thin channel, a throttle at low speed. The Mach number may be far
below 0.3 and the low-Mach form of [recipe 195](#variable-density) is
still wrong, because its density follows one pressure for the whole
domain: with 2 bar at the inlet and 1 bar at the outlet it gives two
thirds of the mass flow ([gallery 397d](../gallery/energy.md#all-speed-coupled)).
The rule of thumb: when (p_max − p_min)/p is above a few per cent, take
the all-speed form of [recipe 397c](#all-speed-compressible).

**Switch it on.** The all-speed form and the coupled algorithm, each
with its one key:

```toml
[fluid]
material = "air"
temperature = 300.0
operating_pressure = 100000.0       # absolute (Pa); the pressure values below are absolute too

[energy]
initial = 300.0
density = "compressible"

[boundary.inlet]
type = "static-pressure-inlet"
pressure = 200000.0
[boundary.inlet.energy]
temperature = 300.0
[boundary.outlet]
type = "static-pressure-outlet"
pressure = 100000.0

[solver]
algorithm = "coupled"
```

The continuity row of the coupled system takes the change of the density
with the pressure, D δu + (L + C) δp with C δp = Σ ±ṁ (ψ/ρ)_u δp_u, and
so does the pressure block of its preconditioner (D416); the fluxes and
the pressure correction at the end of each outer iteration are those of
SIMPLEC, and the density follows the new pressure. The residuals are the
same as with SIMPLEC, so both converge to the same discrete solution
(the lid cavity of gallery 397c to 2 × 10⁻¹¹, the gas film to
3 × 10⁻¹⁰); the energy equation stays segregated. Where the gas conducts
heat well on thin cells, solve the temperature without under-relaxation
(`[solver.energy] relaxation = 1.0`, [recipe
397e](#all-speed-total-energy)). The coupled algorithm
is a steady algorithm: a case with `[time]` runs PISO.

**SIMPLEC or coupled.** Both work. Where the pressure field itself is
the unknown of the problem, as in the gas film, the coupled algorithm
needs far fewer outer iterations (36 against 385 on 1600 cells), because
SIMPLEC's pressure correction sees only the local response of the
velocity. A closed cavity at a low Mach number takes about the same
number with both. The pseudo-time step and the relaxation of the coupled
algorithm are those of the incompressible flow ([recipe
78](flow.md#coupled)); nothing is set for the all-speed form.

**The start.** The run starts from the pressure of a Laplace solve
between the pressure boundaries and from rest; no start field is needed.
The absolute pressure must stay positive in every outer iteration
(CMP003).

**Check it.** `[analytic] type = "gas-film"` is the exact solution of a
gas film between two walls (p² linear in x, a parabola across the gap
that grows as the pressure falls); a mesh sweep gives the observed order
of the mass flow in the table of the discretisation uncertainty:

```toml
[analytic]
type = "gas-film"
upper = 1.0e-3                      # m, the gap height (lower = 0)
length = 0.1                        # m
inlet_pressure = 200000.0           # Pa, absolute
outlet_pressure = 100000.0

[verification]
levels = [0, 1, 2]
max_error = 5e-3
```

The film solution does not hold within about one gap height of the
ends, where the flow adjusts to the boundary conditions; judge by the
mass flow and by the pressure away from the ends, not by the largest
error.

**Not yet.** Cells several hundred times longer than high (a real gap
of micrometres over millimetres): the pressure solve of the all-speed
form, BiCGStab with the multigrid of the symmetric part, does not
converge on them, with SIMPLEC or the coupled algorithm, and the run
stopped with CMP003 after a few iterations. Since stage AS5 of
[step 33](../requirements/step33-all-speed-compressible.md) a solve goes
on past `max_iter` and leaves a stalled multigrid for Jacobi
([recipe 397n](#all-speed-own-pressure-solves)), but no such case has
run again: keep the aspect ratio of the cells below about 20. Everything
the all-speed form does not run with yet is listed in recipe 397c.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/gas_film_gap.toml --out output/gap
target/release/foehn flow examples/cases/flow/gas_film_gap.toml --out output/gap_simplec \
    --set 'solver.algorithm="simplec"' --set 'verification.levels=[0]'
target/release/foehn flow examples/cases/flow/cavity_re100_compressible.toml --out output/cavity_coupled \
    --set 'solver.algorithm="coupled"'
```

<a id="all-speed-total-energy"></a>
## 397e. Let compression heat a gas: what the total energy of the all-speed form does, and how to check it

**When.** Whenever `[energy] density = "compressible"` is set ([recipe
397c](#all-speed-compressible)): there is no key for it. Read this
recipe when the temperature of a gas matters that is compressed or
expanded: sound, a volume that is filled or emptied, a gas pushed
through a gap or a throttle, the work of a moving wall.

**What is solved.** The residual of the energy equation is that of the
specific total energy E = h − p/ρ + ½|u|² in conservative form (D415):

V ∂(ρE)/∂t + Σ ṁ (h + ½|u|²) = Σ k ∇T·S + Σ (τ·u)·S.

The matrix is the one of the temperature equation ([recipe
154](#energy-fluid)), with the conduction implicit; the difference to
the total energy is a source of every cell: the change of the pressure
V ∂p/∂t, the storage and convection of the kinetic energy, and the work
of the viscous stress on the faces of the cell, with the work of a moving
wall. So

- a gas that is compressed warms along its isentrope and sound travels at
  √(γ R T/M);
- kinetic energy that friction or the discretisation takes becomes heat
  in the same cell: friction heating is always on;
- the sum over the cells, Σ V (ρ (h_s + ½|u|²) − p), changes only by what
  crosses the boundaries: the enthalpy and kinetic energy the flow
  carries, conduction, and the work of moving walls.

```toml
[energy]
initial = 300.0
density = "compressible"
# pressure_work: refused (CMP001), the work of the pressure is a term of the total energy
# viscous_heating: not read, the total energy holds the dissipation
```

**Outer iterations of a time step.** The pressure and the temperature of
a step are found one after the other; the pressure equation takes the
isentropic compressibility and the temperature is moved along the
isentrope after every pressure correction, so few outer iterations are
needed:

```toml
[time]
scheme = "bdf2"
time_step = 2.0e-6

[solver]
outer_iterations = 3       # acoustic Courant number below one
outer_tolerance = 1e-10
```

| Acoustic Courant number | `outer_iterations` | Measured |
|---|---|---|
| below 1 | 3 | sound pulse at 0.28: the error of ten iterations; the total energy of the closed tube to 2 × 10⁻¹⁴ J of 0.62 J |
| 1 to 3 | 8 to 12 | filling tube at 1.4: the mass account of a step closes to 7 × 10⁻⁵ of the inflow with 3, 8 × 10⁻⁸ with 8 (BAL001), 5 × 10⁻⁹ with 12; sound pulse at 2.8 with 8: no warning |

One outer iteration is not enough (the sound pulse diverges, CMP003).

**The start state.** A start pressure that is not uniform at a uniform
temperature is not on one isentrope: when its waves have left, the gas
stays colder (or warmer) where the pressure was higher (or lower), by
T (γ − 1)/γ · p′/p (85 mK for the 100 Pa of `sound_pulse_tube.toml`).
That is the solution of this start state, not an error. For a start on
one isentrope give the temperature with the pressure; `initial` takes an
expression of x, y, z:

```toml
[energy]
initial = "300 * (1 + 100 * exp(-((x - 0.5) / 0.05)^2) / 101325)^0.28563"   # (γ − 1)/γ = 0.28563
```

**Check the energy.** `flow.json` has the total energy of the domain at
the start and at the end of a transient run:

```
python3 -c "import json; c = json.load(open('output/pulse/flow.json'))['solves'][0]['density']['compressible']; print(c['total_energy_start'], c['total_energy'])"
```

The sensible enthalpy h_s counts from 298.15 K, as in every heat balance
of the solver, so the value can be negative; its change is what counts.
A closed domain with adiabatic walls at rest keeps it to round-off
(10⁻¹⁴ relative). An open one gains (h_s + ½u²) of what flows in, plus
conduction through boundaries with a temperature and the work of moving
walls: the filling tube without conduction to 7 × 10⁻¹¹. In a steady run
the row "source" of the heat balance holds the source of the total
energy; summed over a closed cavity it is the work of its moving walls
(E_work of the first-law table).

**A steady gas that conducts well.** The temperature equation is linear
when the properties are constant, and with thin cells and a large
conductivity its coefficients are large. With the default
under-relaxation of 0.9 the heat balance can then still be open when the
flow has converged, and the run warns (ENE007, BAL004):
`gas_film_gap.toml` stays open by 7 × 10⁻⁴ W, 1 % of the heat that
friction and expansion exchange across the gap. Solve the temperature
without under-relaxation:

```toml
[solver.energy]
relaxation = 1.0
```

The gas film then closes to 10⁻¹⁰ W in the same 27 outer iterations (36
since the step per cell of stage AS9a).

**A thin film is at the wall temperature only if the gas conducts.** In
a gap friction heats the gas at the walls and expansion cools it in the
middle. A real gas film (air, micrometres) evens this out by conduction.
A model gas with a raised viscosity needs the conductivity raised by the
same factor (the same Prandtl number); with the conductivity of air and
a viscosity of 0.125 Pa s the middle of the gap of gallery 397d is 4.5 K
colder and the mass flow 0.5 % larger.

**Not yet.** A flow with shocks takes the limiters of stage AS3 and the
shock flux of [recipe 397h](#all-speed-shock-flux), where the shock
tubes are checked. A restart is refused as for the low-Mach form
(ENE006). The first-law table of a
time step has the rows of the low-Mach form (the viscous dissipation as
"kinetic to heat", the pressure dilatation) and is not checked (BAL004);
the rows of the total energy, the work on moving walls of a deforming
mesh and the check come with the ledger of AS4. A Couette flow heated by
its friction is not yet a check of this form (it needs a periodic mesh,
which the variable density does not run on).

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/sound_pulse_tube.toml --out output/pulse
target/release/foehn flow examples/cases/flow/compressible_tube_filling.toml --out output/filling
target/release/foehn flow examples/cases/flow/compressible_tube_filling.toml --out output/filling_adiabatic \
    --set materials.gas.conductivity=1e-12
target/release/foehn flow examples/cases/flow/cavity_re100_compressible.toml --out output/cavity
target/release/foehn flow examples/cases/flow/gas_film_gap.toml --out output/gap
```

**One command checks all of it.** It builds foehn, runs the tests of the
all-speed form, the cases of gallery 397c to 397k and their pictures,
and prints one line per step with the numbers of these recipes against
the exact solutions, then `ALL 48 STEPS PASSED`:

```
python3 tools/check/all_speed.py
```

<a id="all-speed-boundaries"></a>
## 397g. Set the boundaries of a compressible flow: a total state at the inlet, a mass flow, a back pressure, open ends that let sound out

**When.** A gas flow whose speed is not small against the speed of sound
(a nozzle, a valve, a gap with a large pressure ratio), an inlet fed
from a vessel, a volume filled with a given mass flow, or a transient
run whose open ends should not send sound back. All of it needs
`[energy] density = "compressible"` ([recipe
397c](#all-speed-compressible)); the keys are refused without it. The
cases and their numbers are in [gallery
397g](../gallery/energy.md#all-speed-boundaries).

**An inlet fed from a vessel: the total state.**

```toml
[boundary.inlet]
type = "total-pressure-inlet"
total_pressure = 101325.0      # Pa, the pressure of the gas at rest
total_temperature = 300.0      # K, its temperature at rest
```

The static pressure, the static temperature and the velocity of each
face follow from the mass flux of the face and the isentropic relations,
T = T₀/(1 + ½(γ − 1)M²) and p = p₀ (T/T₀)^(γ/(γ − 1)). The total enthalpy
that enters is c_p T₀ whatever the speed. `total_temperature` is
required (CMP005 without it) and takes the place of
`[boundary.inlet.energy] temperature`, which is refused beside it. The
most the total state can push through a face is the sonic mass flux,
ρ* a*; `flow.json` lists the boundaries with such faces
(`density.compressible.choked_inflow`).

**A given mass flow.** `type = "mass-flow-inlet"` with `mass_flow` (kg/s)
and `[boundary.<name>.energy] temperature` holds the mass flux of its
faces and takes the density of the local pressure, so the velocity
follows the pressure. Use it where the mass flow is what is known (a
filling, a metered feed); a velocity inlet lets the mass flow change with
the density.

**A back pressure.** `type = "static-pressure-outlet"` with `pressure`.
Where the gas leaves subsonic the pressure is imposed. Where it leaves
supersonic nothing can act upstream: those faces take their pressure
from the cells, and the run lists the boundary in its limitations
(CMP006). So a back pressure below the one a shock needs does not have to
be exact. Gas that flows back in through an outlet takes
`total_temperature` as its total temperature when the key is set (with
the default `backflow = "total-pressure"`).

**Open ends in a transient run.**

```toml
[boundary.xmax]
type = "static-pressure-outlet"
pressure = 101325.0
non_reflecting = true
relaxation_length = 1.0        # m, optional: the largest extent of the domain
```

A fixed pressure reflects every sound wave with the opposite sign; a
transient all-speed run with such a boundary says so in its limitations
(CMP007). With `non_reflecting = true` the pressure of the boundary
follows the wave that arrives (Poinsot & Lele 1992) and relaxes to
`pressure` over the time a wave needs for `relaxation_length` (Rudy &
Strikwerda 1980). The length is a trade: a long one lets waves out (2.4 %
of a pulse comes back with 1 m in the open tube of the gallery) and
holds the mean pressure loosely; a short one holds the pressure and
reflects (3.9 % with 0.3 m, 10.6 % with 0.1 m). The key works on
static-pressure inlets and outlets, in time steps only (a steady run
refuses it, CMP001).

**The time step.** With `[time] adaptive = true` the step follows the
Courant number of the flow velocity. `max_acoustic_cfl` bounds it by the
Courant number of the sound speed as well, (|u| + a) Δt/Δx:

```toml
[time]
adaptive = true
max_cfl = 1.0
max_acoustic_cfl = 0.5         # resolves sound; leave it out where sound does not matter
```

**Starting a steady run with a shock.** Two settings differ from an
incompressible case (`nozzle_shock.toml`):

```toml
[initial]
velocity = [20.0, 0.0, 0.0]    # not from rest

[solver.pressure]
relaxation = 0.3               # the density follows the pressure
```

From a gas at rest the first iteration predicts a mass flux far above
the choked one and the second fails with a pressure that is not positive
(CMP003). The nozzle converges in 390 to 1070 outer iterations for back
pressures from 0.5 to 0.98 of the total pressure. A nozzle with a
steeper wall also needs `[solver.momentum] relaxation = 0.5` and a
pressure relaxation of 0.2. The coupled algorithm (`[solver] algorithm =
"coupled"`, [recipe 397d](#all-speed-coupled)) finds the same shock in a
quarter of the iterations at back pressures of 0.68 and 0.85 p₀ (99 and
68); see below for where it stops.

**The face density and its limiter.** Above a face Mach number of 0.9
the density of a face moves from the central value to the upwind one,
reconstructed linearly and limited:

```toml
[compressible]
limiter = "venkatakrishnan"    # default; or "barth-jespersen", "none"
```

Below Mach 0.9 nothing changes against stages AS1 and AS2. `flow.json`
has under `solves[].density.compressible` the faces with the upwind
density (`upwind_faces` of `interior_faces`), those the limiter held back
(`limited_faces`; listed as CMP004), `supersonic_outflow`,
`choked_inflow` and `reflecting`. A shock takes three cells, and the
cells next to it ring (the first cell behind it is up to 15 % too high
in the pressure, eight cells later the ringing is gone). The pressure
far from the shock, the shock position, the mass flow and the total
pressure loss are not touched by it; the hybrid flux removes it
([recipe 397h](#all-speed-shock-flux)).

**Reading the result.** `fields.vtkhdf` holds `mach`, `sound_speed`,
`compressibility` ((∂ρ/∂p) at constant temperature), `total_energy`,
`total_enthalpy` and `entropy` (∫ c_p/T dT from 298.15 K minus (R/M)
ln(p/p_op)) with the all-speed form. Its `pressure` is absolute when the case file has absolute
pressures (the default); the `p` of a line output (`[[output.lines]]`) is
relative to the operating pressure.

**What does not run yet.**

- Steady runs from a gas at rest (CMP003 in the second iteration): give
  a start velocity.
- A back pressure for which the shock stands in the last cells before
  the outlet (0.25 p₀ in the nozzle) does not converge; 0.2 p₀ and below
  (supersonic outlet) and 0.5 p₀ and above do. A shock of Mach 1.04 right
  behind the throat (0.99 p₀) stalls at a residual of 4 × 10⁻⁷.
- An unchoked nozzle (back pressure above 0.9933 p₀) converges slowly
  with SIMPLEC (the residual halves every 500 iterations); the coupled
  algorithm takes 1100 to 1450 iterations.
- The coupled algorithm does not get through the start of the strongest
  shock (0.5 p₀, Mach 2.46) and does not run a supersonic outlet yet
  (CMP003 in both).
- A time-marching start from rest needs under-relaxed outer iterations
  (`[solver] outer_iterations = 20`, `[solver.momentum] relaxation =
  0.7`), and at a large acoustic Courant number the mass account of its
  steps stays open (BAL001).
- One row of cells in a nozzle with a steep wall (a slope of 0.66) holds
  a cross velocity the quasi-one-dimensional flow does not have (43 m/s
  at the outlet), which shows as 0.3 % missing in the static
  temperature. Use a slender nozzle for a one-row check, or more rows.
- Turbulence with the all-speed form and the transonic diffuser (stage
  AS8), plenum and far-field boundaries. (A supersonic inflow: [recipe
  397i](#all-speed-supersonic-inflow).)

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/nozzle_shock.toml --out output/nozzle_shock
target/release/foehn flow examples/cases/flow/nozzle_shock.toml --out output/nozzle_10 \
    --set boundary.outlet.pressure=10132.5
target/release/foehn flow examples/cases/flow/nozzle_plane.toml --out output/nozzle_plane
target/release/foehn flow examples/cases/flow/compressible_tube_mass_inflow.toml --out output/mass_inflow
target/release/foehn flow examples/cases/flow/sound_pulse_open_tube.toml --out output/open_tube
```

**One command checks all of it** (the build, the tests, the cases of
gallery 397c to 397k against their exact solutions, the pictures; one
line per step and `ALL 48 STEPS PASSED`):

```
python3 tools/check/all_speed.py
```

<a id="all-speed-shock-flux"></a>
## 397h. Compute a flow with shocks: the hybrid flux, a shock tube against its exact solution, and time steps that converge

**When.** A compressible flow (`[energy] density = "compressible"`,
[recipe 397c](#all-speed-compressible)) with a shock: a nozzle or a
valve above the critical pressure ratio, a shock tube, a pressure wave
that steepens. The cases and their numbers are in [gallery
397h](../gallery/energy.md#all-speed-shock-flux).

**Switch the shock flux on.**

```toml
[compressible]
flux = "hybrid"               # default "pressure-based"
# blending_threshold = 0.005  # default; the flux is full at twice the value
```

With the default flux the cells behind a shock ring: the pressure of the
first cell is 15 to 34 % of the jump too high. `"hybrid"` adds a central
shock flux in the cells of a shock: the overshoot falls to 1 to 2.5 % in
a steady nozzle and to 2 to 7 % behind a running shock, and the shock
stands where the exact one does. The shock is then three to four cells
wide. Nothing changes in the cells the sensor does not mark, and a run
without a shock gives the same numbers with either value. Leave
`blending_threshold` alone unless you study it: a larger value marks
fewer cells and lets more of the ringing through (0.02: 3 to 10 % of
the jump), a smaller one starts to act at the ends of rarefactions.

**See where it acted.** `fields.vtkhdf` has the cell field
`flux_blending` (0: the pressure-based flux; 1: the full shock flux).
`flow.json` has `flux`, `blending_threshold`, `shock_faces` and
`shock_faces_max` under `solves[].density.compressible`, and the run
lists it in its limitations: "CMP008 the shock flux of the hybrid form
acted on 11 of the 399 interior faces at the end of the run (2.8 %; at
most 11 during the run)". The fluxes are first order on those faces. A
band of marked cells that is not a shock (a large share of the faces, or
cells in a smooth part of the flow) is a reason to look at the mesh
there.

**A steady run with a shock** needs nothing more than the settings of
[recipe 397g](#all-speed-boundaries) (a start velocity, a pressure
relaxation of 0.3). The iteration count stays about the same (416
against 391 in the nozzle, 934 against 641 in the plane nozzle). Until
stage AS5 a plane mesh needed `[solver.pressure] max_iter = 1000`: with
the default of 100 a third of the solves stopped at the limit and the
start of the hybrid run turned on the last bits of the start field. Now
a solve goes on past its limit by itself
([recipe 397n](#all-speed-own-pressure-solves)).

**A time step with a shock must be converged.** Three outer iterations,
enough for sound waves, leave the steps open at a shock (3 × 10⁻⁴ of the
mass in the Sod tube, BAL001, and the run fails with the mass that
left). Give the steps a tolerance and enough iterations to reach it:

```toml
[time]
scheme = "bdf2"
time_step = 1e-6              # an acoustic Courant number of about 0.2

[solver]
outer_iterations = 25         # the most; a step stops at the tolerance
outer_tolerance = 1e-8
```

The tube cases also set `[solver.momentum] relaxation = 0.7` (0.5 at
the pressure ratio of 30). Since stage AS4c ([recipe
397k](#all-speed-vessel)) that is no longer needed below an acoustic
Courant number of about 3: without it the same tolerance is reached in
13 iterations per step instead of 22 in the Sod tube, 16 instead of 23
in the Lax tube and 17 instead of 30 at the pressure ratio of 30, with
the same errors. Keep 0.7 for larger steps.

The mass account of every step then closes to some 10⁻⁹ and a closed
volume keeps its mass and its total energy. A warning BAL001 ("the
relative mass imbalance reached …") says that steps were not converged:
raise `outer_iterations`.

**A shock tube with its exact solution.**

```toml
[analytic]
type = "shock-tube"
position = 0.5                # m, where the two states meet at t = 0
left_pressure = 101325.0      # Pa, absolute
left_temperature = 300.0      # K
right_pressure = 10132.5
right_temperature = 240.0
# left_velocity, right_velocity (m/s, along x), default 0
gas_constant = 287.0550228    # J/(kg K): 8.314462618 / molar mass
heat_capacity_ratio = 1.3998287   # c_p / (c_p - R)

[initial]
from_analytic = true          # start from the two states
```

The tube lies along x. The gas needs constant heat capacities, and
`gas_constant` and `heat_capacity_ratio` must be those of the material
(R/M and c_p/(c_p − R/M)); the case is refused if a state is not
positive or if the two states move apart so fast that a vacuum opens.
Regions with start values (`[regions.*]`) do not run with the all-speed
form yet, so this is the way to start from two states. With a line
output along the tube that holds the temperature
(`examples/cases/flow/shock_tube_sod.toml`), one command compares a run
with the exact solution:

```
python3 -m tools.plot.shock_tube_exact output/tube_sod
```

It prints the mean errors of density, velocity and pressure, where each
shock stands (in cells from its exact place) and the overshoot behind
it. The run itself reports the error norms of velocity and pressure
against the same solution (`errors` in `flow.json`).

**What does not run yet.**

- Expansions towards a vacuum and very strong shocks: two rarefactions
  that move apart at Mach 1.27 or more, a pressure ratio of 100 at one
  temperature, the ratio of 100 000 of Toro's third test. The run stops
  in its first steps with a negative pressure (CMP003).
- Behind a running shock 2 to 7 % of the jump are left as an overshoot
  (1.7 % in the Sod tube, 6.5 % in the Lax tube).
- An oblique shock keeps more of its overshoot (a tenth of the jump at
  a wedge of 10° at Mach 2) and needs the hold of [recipe
  397i](#all-speed-supersonic-inflow) to converge.
- The coupled algorithm with the shock flux, stretched and unstructured
  meshes at a shock, and shear layers that are not aligned with the mesh
  have no check yet.
- Turbulence, several ranks and the GPU, as for the whole all-speed form
  ([recipe 397c](#all-speed-compressible)).

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/shock_tube_sod.toml --out output/tube_sod
python3 -m tools.plot.shock_tube_exact output/tube_sod
target/release/foehn flow examples/cases/flow/nozzle_shock.toml --out output/nozzle_hybrid \
    --set compressible.flux=hybrid
```

**One command checks all of it** (the build, the tests, the cases of
gallery 397c to 397k against their exact solutions, the pictures; one
line per step and `ALL 48 STEPS PASSED`):

```
python3 tools/check/all_speed.py
```

<a id="all-speed-supersonic-inflow"></a>
## 397i. Set up a supersonic inflow: a wedge and an expansion corner against their exact solutions, and the pressure solve at supersonic speed

**When.** A compressible flow (`[energy] density = "compressible"`,
[recipe 397c](#all-speed-compressible)) whose gas enters faster than
sound: a wedge or a ramp in a supersonic stream, an expansion corner,
the supersonic part of a nozzle computed by itself. The cases and their
numbers are in [gallery
397i](../gallery/energy.md#all-speed-supersonic-inflow).

**Give the whole state at the inlet.** No wave runs back to a supersonic
inlet, so the boundary gives velocity, temperature and pressure:

```toml
[boundary.inlet]
type = "velocity-inlet"
velocity = [694.4015, 0.0, 0.0]   # m/s
pressure = 101325.0               # Pa, the static pressure (absolute, as every pressure of the file)
[boundary.inlet.energy]
temperature = 300.0               # K, the static temperature
```

The Mach number is yours to set through the velocity: |u|/√(γ R T) with
the gas constant R of the gas (8.314/molar mass), here 694.4015/347.2007. If you have total conditions instead, convert
them first (T = T₀/(1 + ½(γ − 1) M²), p = p₀ (T/T₀)^(γ/(γ − 1))); a
total-pressure inlet ([recipe 397g](#all-speed-boundaries)) is for a
subsonic or choked inflow.

- The inflow normal to **every** face of the inlet must be supersonic.
  Otherwise the run stops: "CMP011 [boundary.inlet] is a velocity inlet
  with `pressure` …, but the inflow normal to 60 of its 60 faces is
  subsonic (lowest Mach number 0.8641)". Remove `pressure` for a
  subsonic inflow.
- A velocity inlet **without** `pressure` and with a supersonic inflow
  runs, but nothing fixes its pressure; the run lists it (CMP012). Add
  the key.
- The outlet of a supersonic flow is a `static-pressure-outlet` with any
  sensible pressure: where the gas leaves supersonic the value is not
  imposed, and the run lists the faces (CMP006).
- `flow.json` lists both under `solves[].density.compressible`:
  `supersonic_inflow` and `supersonic_outflow`, each with the boundary
  and its number of faces.

**Leave the pressure solver to the solver.**

```toml
[solver.pressure]
relaxation = 0.3
```

Where the flow is supersonic the multigrid of the pressure equation does
not fit its matrix. Until stage AS4b these cases set `preconditioner =
"jacobi"` and `max_iter = 300` by hand; since stage AS5 the solver tries
Jacobi at each rebuild of the multigrid and keeps it where it is cheaper
(59 of 61 trials in the wedge), and a solve that reaches `max_iter` goes
on, up to ten times that number ([recipe
397n](#all-speed-own-pressure-solves)). The run counts the solves that
have not converged even then (`pressure_solves_at_limit` in
`flow.json`), and its error names the count. A count above zero in a run
that finished means: raise `max_iter`.

**Start from the potential flow** (`[initial] potential_flow = true`),
not from a uniform field: at an expansion corner a uniform start can
leave the turned wall.

**With a shock, switch the shock flux on** (`[compressible] flux =
"hybrid"`, [recipe 397h](#all-speed-shock-flux)). An oblique shock
across the mesh is the hard case for it: if the run stops converging
while the marked faces stay the same, it holds the blending and goes on;
the limitations then say "its blending factor is held since outer
iteration 286" (also `blending_held` in `flow.json`). Nothing to set.
Expect about a tenth of the pressure jump as an overshoot behind a weak
oblique shock, a third with the default flux. A flow without a shock (an
expansion) needs the default flux only.

**Compare with the exact flow.** For a channel whose lower wall turns at
a corner (the meshes of `examples/meshes/wedge.py`, any angle, any Mach
number of the inlet) with the line outputs `across` and `along` of the
two cases:

```
python3 examples/meshes/wedge.py my_wedge.su2 --angle 15 --nx 120 --ny 80
python3 -m tools.plot.wedge_exact output/wedge
```

prints the exact state behind the shock or the fan (the θ-β-M relation;
the Prandtl–Meyer function), the state the run has there, the mean
differences of pressure, Mach number and flow angle on the two lines,
and for a wedge where the shock stands and the overshoot behind it.
Without a run it prints the textbook numbers. Run it from the folder the
case was run from, or give the mesh with `--mesh`.

**What does not run yet, and what to expect.**

- An expansion fan is wider than the exact one and has ripples behind it
  on a coarse mesh (at 60 cells across: the pressure 1.1 % low behind
  the fan, waves of −4 to +2 % of the inflow pressure); refine.
- One row of cells behind a sharp compression corner keeps a wrong Mach
  number (1.72 against 1.64 at the wedge).
- A detached shock (a wedge too steep for its Mach number), a viscous
  wall and turbulence (stage AS8) have no case. The supersonic inflow
  has no check with a profile or in a time-dependent run.
- An inlet that is supersonic on some faces and subsonic on others, and
  a far-field boundary that switches by itself, are not built.
- The automatic choice of the pressure preconditioner.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/wedge_mach2.toml --out output/wedge
target/release/foehn flow examples/cases/flow/expansion_corner_mach2.toml --out output/expansion
python3 -m tools.plot.wedge_exact output/wedge output/expansion
```

**One command checks all of it** (the build, the tests, the cases of
gallery 397c to 397k against their exact solutions, the pictures; one
line per step and `ALL 48 STEPS PASSED`):

```
python3 tools/check/all_speed.py
```

<a id="all-speed-moving-mesh"></a>
## 397j. Run a compressible gas on a moving mesh: pistons, the work of a moving wall in the first law, and what a piston that starts at once leaves behind

**When.** A gas whose pressure waves or whose compression matter, in a
volume that changes: a piston that drives or follows a wave, a cylinder
that is compressed, a wall that pushes gas through a gap. The cases and
their numbers are in [gallery
397j](../gallery/energy.md#all-speed-moving-mesh). For a slow compression
of a closed volume without waves the low-Mach form with one
thermodynamic pressure ([recipe
296](moving-solids.md#deforming-mesh)) is enough and takes larger time
steps.

**Two tables, nothing new to learn.** The mesh moves by `[mesh_motion]`
as in recipe 296, the gas is compressible by `[energy] density =
"compressible"` as in [recipe 397c](#all-speed-compressible):

```toml
[constants]
speed = 200.0     # of the piston, m/s
length = 1.0

[mesh_motion]
# the wall at x = 0 moves at `speed`, the wall at x = length stays, the nodes between follow evenly
displacement = ["speed * t * (1 - x / length)", 0.0, 0.0]

[energy]
initial = 300.0
density = "compressible"

[boundary.xmin]
type = "wall"           # the piston: a wall moves with its nodes
[boundary.xmin.energy]
heat_flux = 0.0
```

A wall needs no velocity: it moves with its nodes, and the gas at it
moves with the wall. `x`, `y`, `z` in the displacement are the places of
the nodes in the mesh file, `t` the time.

**Choose the time step by the waves.** A wave you want to keep needs an
acoustic Courant number near or below one (the run prints it; above one
it lists CMP010): the two tube cases take Δt = 2 µs on cells of 2.5 mm.
A slow compression without waves of interest runs far above it: the
closed cylinder takes 100 steps per period at an acoustic Courant number
of 1700 and more and is on the isentrope to 2 × 10⁻⁴.

**With a shock:** `[compressible] flux = "hybrid"` ([recipe
397h](#all-speed-shock-flux)) and outer iterations with a tolerance, so
that the mass account of every step closes: the pushed piston takes 23
per step on average with its momentum relaxation of 0.7 and 15 without
it (the relaxation is not needed at its acoustic Courant number of 0.7,
[recipe 397k](#all-speed-vessel)). An expansion needs the default flux
only.

**Read the work of the wall.** The first-law table of the log, of
`flow.md` and of `flow.json` (`solves[].balance.first_law` for the last
step in W, `first_law_run` for the run in J) has a row per moving
boundary:

```
E_work    work on the fluid                                 3.785652E-01 J
  xmin work on the moving wall                              3.785652E-01 J
dE/dt     change of the content                             3.785652E-01 J
  enthalpy                                                  3.899573E-01 J
  kinetic energy                                            9.999023E-02 J
  pressure, −p V                                           -1.113823E-01 J
```

- `work on the moving wall` is −∫ p dV of that boundary, positive when
  the wall compresses the gas. `balance.csv` has the sum of the work rows
  of every step in the column `E_work` and the change of the content in
  `dE_dt`.
- The content is the total energy of the gas, enthalpy + kinetic energy
  − p V (the internal plus the kinetic energy). With `conservative: true`
  in `flow.json` the table is this one; a case without
  `density = "compressible"` keeps the table of [gallery
  387c](../gallery/energy.md#first-law).
- An inlet or an outlet shows `convected enthalpy` and
  `kinetic energy convected`; the work of the pressure on an open
  boundary is inside the enthalpy.
- `Inside (listed, not summed)`: the kinetic energy that friction and
  the scheme (a shock) turn into heat. It does not leave the gas. The row
  `exchange between the parts, Σ |q| V` is what the cells move between
  enthalpy, kinetic energy and p V, summed without sign: the balance is
  measured against it too, because in a sound wave the other rows cancel
  between the compressed and the expanding cells.
- A step whose table does not close to `[balance] tolerance_energy` is
  warned (BAL004), as for every other case.

**The sum over a run and the state.** The table of the run adds the
rates at the ends of the steps times Δt. With `scheme = "bdf1"` that is
exactly the total energy at the end less that at the start
(`density.compressible.total_energy`, `total_energy_start` in
`flow.json`). With `bdf2` each step closes with the weights of BDF2 and
the sum differs from the difference of the states by about half the
change of one step (0.30056 J against 0.30021 J for the compression of
the cylinder). For an energy over a cycle from a BDF2 run, take the
table; for a comparison with the states, run BDF1.

**Start a piston smoothly if the gas next to it matters.** A piston
whose velocity jumps at t = 0 leaves the cells next to it wrong for the
rest of the run: 9 to 13 K too warm at the pushed piston, 8 K and a
35 m/s behind a piston pulled away at once. The pressure is
right there and the waves are right everywhere; it is the first few
cells only. A ramp over a few hundred time steps removes it:

```toml
[constants]
speed = 150.0
ramp = 0.0004     # s
length = 1.0

[mesh_motion]
# speed ½ U (1 − cos πt/t_r) up to t_r, then U; the place is its integral
displacement = [
  "-speed * (min(t, ramp) / 2 - ramp / (2 * pi) * sin(pi * min(t, ramp) / ramp) + t - min(t, ramp)) * (1 - x / length)",
  0.0,
  0.0,
]
```

**Compare with the exact flow.**

```
python3 -m tools.plot.piston_exact output/piston_shock output/piston_expansion output/piston_cycle
```

prints, for a run of one of the three piston cases (also with another
speed, ramp or compression in `[constants]`), the exact state and what
the run has: the state behind the shock, the place of the shock in cells
and the overshoot; the mean and the largest differences from the simple
wave and the entropy; the top dead centre and the end of the period
against the isentrope; and for each the work on the moving wall against
the change of the content. Without a run it prints the three exact
solutions. The functions `piston_shock`, `simple_wave` (exact for any
path of a piston that only speeds up) and `isentrope` are plain Python.

**A picture over place and time.** `fields_every = 5` in `[output]`
writes `fields_000005.vtkhdf`, `fields_000010.vtkhdf`, …;
`tools/plot/piston_flow.py` stacks them to the maps of the gallery. The
140 snapshots of the pushed piston take 60 MB; remove the key when you
do not need them.

**What does not run yet.**

- Turbulence (AS8), gravity. (The restart, several ranks and a GPU on
  one rank came with stages AS4c, AS4d and AS5.)
- Species, a real gas and the explicit method on a motion bundle with
  more than one epoch (MOV007). One ideal gas runs through its events:
  [recipe 610](moving-solids.md#engine-blowdown).
- No case has an inlet or an outlet on a boundary that moves, or a
  moving wall with heat transfer.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/compressible_piston_shock.toml --out output/piston_shock
target/release/foehn flow examples/cases/flow/compressible_piston_expansion.toml --out output/piston_expansion
target/release/foehn flow examples/cases/flow/compressible_piston_adiabatic.toml --out output/piston_cycle
python3 -m tools.plot.piston_exact output/piston_shock output/piston_expansion output/piston_cycle
```

**One command checks all of it** (the build, the tests, the cases of
gallery 397c to 397k against their exact solutions, the pictures; one
line per step and `ALL 48 STEPS PASSED`):

```
python3 tools/check/all_speed.py
```

<a id="all-speed-vessel"></a>
## 397k. Continue a compressible run from a restart file, start time steps from a steady solution, and check a blow-down against its exact law

**When.** A run with `[energy] density = "compressible"` that is too
long for one session, a time-dependent run that should start from a
converged steady flow, or a vessel that empties or fills through a
choked opening. The case and its numbers are in [gallery
397k](../gallery/energy.md#all-speed-vessel).

**Write restart files and continue.** As for every other case:

```toml
[run]
restart_at = [500, 1000]      # time steps (outer iterations in a steady run)
```

writes `restart_000500.h5` and `restart_001000.h5` beside the
`restart.h5` of the end, and

```toml
[run]
restart = "output/vessel/restart_001000.h5"
```

continues from one. The continued run ends as the run without the
interruption, bit for bit, time-dependent or steady: the file holds the
state of the all-speed form beside the fields (the pressure and the
kinetic energy of the step before, the shock flux, the blending of a
steady run with the hybrid flux, the Mach numbers of total-pressure
inlets, the multigrid of the pressure matrix). A file that a run
without `density = "compressible"` wrote is refused (CMP001). To see it
for a case of your own:

```
python3 -m tools.check.restart_continues target/release/foehn CASE.toml 500 output/check
```

It runs the case to its end with a file written at step 500, runs it
again from that file and compares the bytes of `restart.h5` and
`fields.vtkhdf` of the two ends. Compare ends with ends:
`restart_000500.h5` of one run and the `restart.h5` of a run that stops
at step 500 differ, because the file of the end is written after the
output was updated.

**Start time steps from a steady solution.** Run the steady case, then
add a `[time]` table and the file:

```toml
[time]
scheme = "bdf2"
time_step = 2e-6

[solver]
outer_iterations = 30
outer_tolerance = 1e-8

[solver.pressure]
relaxation = 1.0              # not the 0.3 of the steady run

[run]
restart = "output/nozzle/restart.h5"
```

The steady flow stays what it is (the nozzle with its shock: mass flows
within 4 × 10⁻⁸ after 20 steps). Take the pressure relaxation out: a
steady compressible case under-relaxes its pressure correction, and in a
time step that leaves the continuity open (3 × 10⁻³ with 0.3).

**Time steps with a shock: what to set.**

- `[compressible] flux = "hybrid"`, `outer_tolerance = 1e-8` and up to
  25 or 30 outer iterations.
- No momentum relaxation while the acoustic Courant number of the
  smallest cells stays below about 3 (the run prints the number). Above
  it, `[solver.momentum] relaxation = 0.7`: the vessel case runs at
  12 to 13 across its flat throat cells with it and fails without it
  at half that step.
- The number is set by the flattest cells: the cells at the throat of
  the nozzle are 0.5 mm high and 2.5 mm long, and a step that gives 3
  along the nozzle gives 12 to 13 across them.
- On a mesh of one row of cells the Jacobi preconditioner solves the
  pressure equation ten times faster than the multigrid, with the same
  result. Since stage AS5 the solver finds that by itself (Jacobi at 200
  of 200 trials in the vessel); until then the case set it by hand.

**A blow-down against its law.** A vessel at rest that empties through
a choked throat follows

p₀(t)/p₀(t₁) = (1 + (γ − 1)/2 · (t − t₁)/τ)^(−2γ/(γ − 1)), T₀(t)/T₀(t₁) = (1 + (γ − 1)/2 · (t − t₁)/τ)^(−2)

with τ = V/(A* a₀(t₁)) · ((γ + 1)/2)^((γ + 1)/(2(γ − 1))). Put a probe
into the vessel and compare:

```toml
[[output.probes]]
name = "vessel"
point = [-0.1, 0.01, 0.005]
```

```
python3 -m tools.plot.vessel_emptying docs/figures/gallery output/vessel
```

prints the time scale, the largest difference of pressure and
temperature from the law, the isentrope and the place of the shock, and
draws the two pictures. Three things decide whether the comparison is
fair:

- **The volume.** V is the volume in front of the throat. The gas in
  the converging part is already expanded: count it with ρ/ρ₀ of the
  area–Mach relation (`tools.plot.vessel_exact.volume` does it from the
  wall of the mesh). In the case it makes 0.17 % of the time scale.
- **The start.** A valve that opens at once leaves the vessel ringing
  with its acoustic period (0.75 ms here), and the nozzle needs a
  millisecond to choke. Start the law at a time t₁ when both are over
  (4 ms in the case), with the state of the run at t₁. The law from
  t = 0 is off by the time the start took (0.8 ms, 2.1 % of the
  pressure).
- **The end.** The law holds while the throat is sonic. With a normal
  shock in the diverging part that is down to a vessel pressure only a
  little above the back pressure (102.0 kPa against 101.3 kPa here:
  `tools.plot.vessel_exact.choked_down_to`), far below the 1.89 times
  the back pressure of a plain hole.

The mass flow through the outlet is not the flow through the throat
while the shock moves (1.7 % less in the case: the gas between throat
and shock grows). Check the throat by the Mach number of its two cells.

**Several ranks.** A restart file of the all-speed form is the file of
one rank whatever the number of ranks that wrote it: continue it on any
number of ranks ([recipe 397l](#all-speed-ranks)).

<a id="all-speed-ranks"></a>
## 397l. Run a compressible flow on several ranks, continue it on another number of ranks, and check that it gives the bits of one rank

**When.** A mesh that one core solves too slowly, with `[energy] density
= "compressible"`. Everything of the all-speed form runs on ranks: PISO,
SIMPLEC and the coupled algorithm, both fluxes, the boundaries with the
supersonic inflow, the moving mesh with the first-law table of the
total energy, the restart ([gallery 397l](../gallery/energy.md#all-speed-ranks)).

**How.** As for any case:

```toml
[run]
rank_count = 3
```

or `--ranks 3` on the command line, which overrides the count of the
file (`--ranks 1` runs the case on one rank). The ranks are threads of one
process; with a build that has the `mpi` feature they may be MPI
processes (`mpirun -n 3 target/release/foehn flow CASE.toml`; not run
with the all-speed form yet). The run says `solved on 3 ranks …` in its
log and writes `ranks.vtkhdf`, the rank of every cell. Rank 0 writes the
output, computed on the fields of all ranks in the order of the whole
mesh, so every output file (history or residuals, ledger, boundaries,
forces, lines, fields, restart) is byte for byte that of one rank, and
`flow.json` differs only in its timings.

**Continue on another number of ranks.** The restart file is gathered
from all ranks into the order of the whole mesh: it is the file of one
rank, and any number of ranks reads it.

```
target/release/foehn flow examples/cases/flow/shock_tube_sod.toml --ranks 4 --out output/four \
    --set 'run.restart_at=[80]' --set time.end_time=0.00016
target/release/foehn flow examples/cases/flow/shock_tube_sod.toml --ranks 2 --out output/two \
    --set "run.restart='output/four/restart_000080.h5'" --set time.end_time=0.00016
```

ends as the run on one rank that was not interrupted, in every byte of
`restart.h5` and `fields.vtkhdf`. A moving mesh continues the same way.

**Check it.** Two ways, both byte for byte:

- `[run] ranks = [2, 4]` (or `--set 'run.ranks=[2, 4]'`) is the check
  built into the solver: the run solves the case on one rank and again
  on two and on four, compares the solutions bit for bit and the
  restart file gathered from the ranks byte for byte, and reports
  `solve on 4 ranks: … bitwise equal to one rank`. A case with a sweep of
  mesh levels needs one level for it (`--set 'verification.levels=[0]'`).
- `python3 -m tools.check.ranks_same FOEHN CASE.toml OUT_DIR 2,4
  [restart=STEP] [key=value …]` runs the case from the command line on
  one rank and on each count, compares every `.csv`, `.vtkhdf` and `.h5`
  file with those of one rank and, with `restart=STEP`, continues the
  file of step STEP of the largest count on one rank and on the smallest
  count. It prints `same: …` or `differs: …`.

**What it costs.** Each outer iteration of the all-speed form on ranks
exchanges about ten small halos more than the low-Mach form (the
gradients and limiters of the density and of the kinetic energy at the
faces, the pressure switch and the squeeze of the shock sensor) and a
few sums over all ranks. On small meshes that is more than the work it
shares out: the Sod tube of 400 cells takes 4 s on one rank, 22 s on two
and 41 s on four, the wedge of 5400 cells 12 s on one and 18 s on three
(threads, 4 cores). Use ranks for meshes of many thousand cells per
rank. Only the CPU runs on ranks; a GPU run is one rank ([recipe
397n](#all-speed-own-pressure-solves)).

**One command checks all of it** (the build, the tests, the cases of
gallery 397c to 397l against their exact solutions, four cases on ranks
against one rank, the pictures; one line per step and `ALL 53 STEPS
PASSED`):

<a id="all-speed-real-gas"></a>
## 397m. Compute a gas at high pressure as a real gas: a cubic equation of state in the all-speed form, and how to check it against its exact solutions

**When.** A gas at a pressure where it is no longer ideal: carbon
dioxide, nitrogen or methane at tens of bar and more, a gas near its
critical temperature, a high-pressure nozzle or vessel. A rule of thumb:
when the compressibility factor Z = p/(ρ R T) of the state differs from
1 by more than the accuracy you need. The all-speed form only
([gallery 397m](../gallery/energy.md#all-speed-real-gas)).

**How.** Give the density of the fluid's material a cubic form with the
critical point and the acentric factor of the gas, and keep its
`specific_heat` as the heat capacity of the ideal gas, c_p^ig(T) (a
number, or a table or polynomial in T):

```toml
[materials.co2]
kind = "gas"
molar_mass = 0.0440095
density = { form = "peng-robinson", critical_temperature = 304.1282, critical_pressure = 7.3773e6, acentric_factor = 0.2239, source = "critical point: Span & Wagner 1996" }
specific_heat = 900.0

[energy]
density = "compressible"
```

`form = "soave-redlich-kwong"` takes the equation of Soave (1972) with
the same keys. A `molar_mass` inside the form overrides the material's.
Critical data are in the tables of Poling, Prausnitz and O'Connell
(2001) and with the reference equation of state of the gas (the
critical points the solver carries for its real-fluid properties are
listed in `docs/verification/DATA_SOURCES.md`, section 3e). The
viscosity and the conductivity stay those of the material.

Everything else is set as for an ideal gas: the boundaries of
[recipe 397g](#all-speed-boundaries) (a total-pressure inlet finds its
static state on the isentrope of the real gas), the hybrid flux of
[recipe 397h](#all-speed-shock-flux) for shocks, time steps with outer
iterations to a tolerance. Restart and ranks work as in recipes 397k and
397l.

**What you get.** The field `compressibility_factor` (Z) next to
`mach`, `sound_speed` (the speed of sound of the real gas),
`total_enthalpy` and `entropy` (with the departure functions);
`flow.json` lists the equation, its critical data and the range of Z of
the cells under `density.compressible.real_gas`; the first-law table of
the total energy has two rows more, `real-gas enthalpy departure`
(stored) and `real-gas enthalpy departure convected` (through each
boundary), and closes as for an ideal gas.

**Check it.**

```
python3 -m tools.plot.real_gas_exact output/rg_tube output/rg_nozzle
```

prints the differences of a shock-tube run (a case with `[analytic]
type = "shock-tube"`: its two states) and of a run of the nozzle of
gallery 397g against the exact solutions of the same equation of state:
the mean differences of density, velocity, pressure and temperature
along the tube; the mass flow, the place of the shock, the total
pressure behind it and the total enthalpy along the nozzle. Without a
run it prints the exact numbers of the three cases
`examples/cases/flow/real_gas_*.toml`. The `[analytic]` table of a real
gas holds the two start states only: its `gas_constant` and
`heat_capacity_ratio` are those of an ideal gas, and the solver
computes no error norms against that solution for a real gas.

**CMP009.** The run stops when a cell, a boundary face or a total state
has no gas state: no root of the cubic, or the liquid is the stable root
of the equation there (the gas would condense). The message names the
place, the pressure, the temperature and the critical point. The
all-speed form does not model condensation: keep the states away from
the two-phase region (an expansion cools the gas; CO₂ at 350 K expanded
from 100 bar is a liquid of the equation once it falls below the
critical temperature, near 87 bar and 303 K). Near the critical point
the equation itself is poor.

**How good is the equation?** Against the NIST reference data
Peng–Robinson gives the density of nitrogen and carbon dioxide to about
3 % and the speed of sound to about 5 % (up to 8 % with
Soave–Redlich–Kwong); heavy molecules near their critical point (n-dodecane
at 700 K) only to 15 to 20 %. For more, property tables in (p, T) are a
later stage. Each cell and boundary face evaluates the equation in every
outer iteration: a real-gas run takes several times the time of the
ideal gas (the plane nozzle 57 s against 9 s).

**One command checks all of it** (the build, the tests, the cases of
gallery 397c to 397m against their exact solutions, the cases on ranks
against one rank, the pictures; one line per step and `ALL 64 STEPS
PASSED`, about half an hour with the build):

```
python3 tools/check/all_speed.py
```

<a id="all-speed-own-pressure-solves"></a>
## 397n. Leave the pressure solve of a compressible flow to the solver, read what it chose, and compare a GPU run with the CPU

[Gallery 397n](../gallery/energy.md#all-speed-own-pressure-solves) shows
a plane nozzle at Mach 2 that converges from every start once the
pressure solves go on past their limit.

**Set nothing.** With `[energy] density = "compressible"` the defaults of
`[solver.pressure]` (`preconditioner = "amg"`, `max_iter = 100`) let the
solver choose:

- At each rebuild of the multigrid (`[solver] amg_rebuild`, every 10
  outer iterations or time steps) it tries Jacobi with a budget of four
  times the multigrid iterations per solve it measured since the last
  rebuild (20 before the first measurement). If Jacobi converges within
  it, Jacobi is kept to the next rebuild; otherwise the multigrid is set
  up and goes on from the Jacobi iterate.
- A solve that reaches `max_iter` goes on from where it stopped, up to
  ten times `max_iter`. A Jacobi solve at its limit tries the multigrid
  once; a multigrid that leaves more than half of the residual of a round
  gives way to Jacobi until the next rebuild. A solve that has not
  converged after ten rounds ends with its best iterate.

`preconditioner = "jacobi"` still fixes Jacobi (the solves still go on
past the limit). Remove `preconditioner = "jacobi"` and `max_iter` from
an older case file of the all-speed form: they were hand settings for
supersonic flow and for one row of cells.

**Read what it chose.** `flow.json`, `solves[0].density.compressible`:

| Key | Meaning |
|---|---|
| `pressure_solves`, `pressure_iterations` | solves and their BiCGStab iterations |
| `jacobi_trials`, `jacobi_cheaper` | trials of Jacobi at the rebuilds, and those it passed |
| `multigrid_solves` | solves that used the multigrid |
| `multigrid_stalls` | rounds in which the multigrid stalled and gave way to Jacobi |
| `pressure_solves_continued` | solves that went on past `max_iter` |
| `pressure_solves_at_limit` | solves that had not converged after ten times `max_iter` |
| `jacobi_solves` | solves with Jacobi because the storage term rules the matrix (stage AS1) |

The wedge of gallery 397i: 59 of 61 trials passed, 15 multigrid solves,
2 continued, none at the limit. A count of `pressure_solves_at_limit`
above zero in a steady run means: raise `max_iter` (supersonic parts need
about as many iterations as there are cells along the flow, and ten
rounds of the default are 1000). The choice is made on counts and
residuals only, so it is the same on every machine and every rank; the
time it costs is in `solves[0].timings` (`pressure_solve`, `amg_setup`).

**Check a steady case from several starts.** A steady start that turns
on the last bits of its start field is a case on the edge; run it from
a few perturbed starts and compare a monitored quantity:

```
F=examples/cases/flow/nozzle_plane.toml
for v in 20.0 19.999 20.1; do
  target/release/foehn flow $F --out output/plane_$v \
      --set compressible.flux=hybrid --set "initial.velocity=[$v, 0.0, 0.0]"
done
python3 -m tools.plot.pressure_solves output/pictures output/plane_20.0 output/plane_19.999 output/plane_20.1
```

The three runs reach 4.7281282 g/s in 934 iterations each; the picture
shows their residuals and the iterations of every pressure solve.

**Run it on a GPU.** `--backend cuda` (or `run.backend = "cuda"`; `hip`
for AMD) runs the all-speed form on one GPU; several ranks with a GPU are
refused. The compressible terms are assembled on the host, so a small
case is not faster on the GPU. The GPU sums in blocks: compare with the
CPU to rounding, not bit for bit.

```
python3 gpu/ptx-kernels/build.py sm_75            # your GPU's sm_XY (nvidia-smi: compute_cap)
cargo build --release -p foehncraft-cli --features cuda
python3 -m tools.check.gpu_same target/release/foehn \
    examples/cases/flow/wedge_mach2.toml output/wedge_gpu cuda
```

`gpu_same` runs the case with `--backend cpu --ranks 1` and with the GPU,
compares every cell field of `fields.vtkhdf` relative to its range and
prints `near: largest difference … of the range (field), the
shock-flux switch differs in … cells, pressure iterations … on the CPU,
… on cuda; cpu … s, cuda … s` (`key=value` words after the backend go to
`--set`). The check script holds the band: 10⁻³ of the range where the
switch of the shock flux (`flux_blending`) is the same in every cell.
Where it flips, the shock moves by a fraction of a cell and two CPU runs
whose inputs differ in the last bit differ as much (try it: `--set` a
boundary value one ulp off); such a run is judged by its exact solution.
Use a GPU for large meshes: on Colab the wedge on 86 400 cells runs 3
to 5 times faster than on the CPU, the vessel of 180 cells 10 to 11 times
slower.

**On a Colab T4.** Open `tools/notebooks/all_speed_colab.ipynb` in
Colab, choose a T4 runtime, and run all cells: it clones the branch
given in its first cell and runs `python3 tools/check/all_speed.py
--gpu` (16 steps: the GPU found, the PTX kernels, the build, eleven
cases against the CPU, a restart on the GPU, the timing of the wedge on
86 400 cells; `ALL 16 STEPS PASSED`).

**One command checks all of it on the CPU** (the build, the tests, the
cases of gallery 397c to 397n against their exact solutions, the cases
on ranks against one rank, the plane nozzle from three starts, the
pictures; one line per step and `ALL 67 STEPS PASSED`, about half an
hour with the build):

```
python3 tools/check/all_speed.py
```

---

<a id="all-speed-species"></a>
## 403a. Compute a compressible flow of several gases, or one that reacts: hydrogen and air in the all-speed form, and how to check it

**When.** A flow with sound waves or shocks in which the gas is a
mixture whose composition changes from place to place: hydrogen
released into air, a shock that meets a light gas, a closed vessel or a
tube in which a mixture reacts and its pressure rises, the exhaust of a
burner at high speed. With one gas, or a fixed composition, the gas of
the `[fluid]` is enough (recipe 397c). The all-speed form only
([gallery 403a](../gallery/energy.md#all-speed-species)).

**How.** Add `[species]` (and `[chemistry]` for a reaction) to an
all-speed case, as for the low-Mach form of the furnace stages:

```toml
[energy]
density = "compressible"

[species]
names = ["H2", "O2", "N2"]          # the last one is the closure species
initial = { mass_fractions = { H2 = "if(x < 0.4, 1, 0)", O2 = "if(x < 0.4, 0, 0.2329)" } }

[compressible]
flux = "hybrid"                     # any shock that meets a contact of two gases

[solver.scalar]
limiter = "barth-jespersen"         # keeps 0 <= Y <= 1 at a contact of light and heavy gas
```

The gas constant R/M, c_p(T), γ and the sensible enthalpy of every cell
then follow its mass fractions (NASA polynomials of the species data).
Keep `[species] properties = "mixture"` (the default) and the default
`[energy] mixture_enthalpy`: both are refused otherwise (CMP001, the
message names the key). With `[chemistry]` the reactor of each cell
runs at the pressure of that cell; it runs on the CPU (`[run] backend =
"cpu"`). Take `[time] scheme = "bdf1"` when the chemistry is faster than
the time step: with BDF2 a species that runs out within a step
overshoots, and the vessel of the gallery ended 159 K too hot
([pitfalls](../pitfalls.md#all-speed-species)). Sprays and fog are not
run with the all-speed form yet.

For a shock tube of two gases give the gas on the right in the
`[analytic]` table; the run starts from the exact solution of two gases
with constant heat capacities:

```toml
[analytic]
type = "shock-tube"
position = 0.4
left_pressure = 1.0e6
right_pressure = 1.0e5
left_temperature = 300.0
right_temperature = 300.0
gas_constant = 4124.4829          # hydrogen
heat_capacity_ratio = 1.40487
right_gas_constant = 288.19359    # air (O2 and N2)
right_heat_capacity_ratio = 1.39922
```

**What you get.** The species fields `Y_<name>` next to `mach`,
`sound_speed` (of the composition), `density`, `total_enthalpy` and
`entropy` (with the entropy of mixing); the species and element
accounts of the ledger; with `[chemistry]` the heat release on its row
of the first-law table (recipe 387d) and the reactor statistics in
`flow.json`.

**Check it.**

```
python3 -m tools.plot.two_gas_tube_exact output/h2_tube
python3 -m tools.plot.closed_vessel_exact output/h2_vessel
```

The first prints the mean differences of pressure, velocity and
temperature of a two-gas tube from its exact solution with c_p(T) of the
species, where the shock and the contact stand (the contact in mass and
in mole fraction), how far the hottest cell at the contact lies above
the gases beside it (below 1 K; more points to an energy flux that does
not carry the enthalpy of the species, section 9.14 of the step page),
and the range of the mass fractions. The second
prints the exact end state of a closed vessel of hydrogen and air (the
equilibrium of H₂ + ½ O₂ ⇌ H₂O at the internal energy of the start) and
the end state of the run beside it. `python3 tools/check/all_speed.py`
runs both with the build and the tests.

<a id="all-speed-turbulence"></a>
## 403b. Compute a turbulent flow with sound speed and shocks: a RANS model in the all-speed form, and the mesh a curved wall needs

**When.** A turbulent flow fast enough that the density follows the
pressure: a transonic diffuser or inlet, a nozzle with a boundary layer,
a valve or a jet above Mach 0.3, a wall heated by its own friction at
high speed. Below Mach 0.3 the low-Mach form with a turbulence model is
cheaper and the same ([gallery 403b](../gallery/energy.md#all-speed-turbulence)).

**How.** Add the turbulence model to an all-speed case, as for any
other flow:

```toml
[energy]
density = "compressible"

[turbulence]
model = "k-omega-sst"               # or "k-epsilon", "k-epsilon-zeta-f"
wall_treatment = "automatic"        # "low-re" when the first cell has y+ below 1

[compressible]
flux = "hybrid"                     # where there are shocks

[boundary.inlet]
type = "total-pressure-inlet"
total_pressure = 135000.0
total_temperature = 277.8
turbulence_intensity = 0.01
viscosity_ratio = 10.0
```

The model is that of the low-Mach forms; the solver works with the
static pressure, so the term ⅔ρk is left out of the momentum and the
energy (the field `modified_pressure` equals the pressure). Viscous
heating with μ + μ_t is always on in the total energy. Mind:

- **Mesh along a curved wall.** Thin wall cells (y⁺ ≈ 1) on a curved
  wall need lines that meet the wall at a right angle and cells along
  the wall no longer than √(h₁/κ) (h₁ the first cell height, κ the
  curvature): with vertical lines on a sloping, curving wall every run
  of the diffuser diverged in its first iteration
  ([pitfalls](../pitfalls.md#all-speed-turbulence)).
  `examples/meshes/sajben.py` shows both (the function `along`).
- **Algorithm.** The plate at Mach 0.8 converges only with
  `[solver] algorithm = "coupled"`; the diffuser only with SIMPLEC (the
  coupled algorithm gives NaN in its fifth iteration) and
  `[solver.pressure] relaxation = 0.3`. Try SIMPLEC first and look at
  the residuals after 2 000 to 3 000 iterations.
- **Wall functions.** Keep y⁺ of the first cell below about 5: the log
  law of the wall functions takes the density of the wall cell, without
  the compressible (van Driest) velocity, which matters with large
  temperature differences across the layer.

**What you get.** `k`, `omega`, `nu_t` next to `mach`, `density`,
`total_enthalpy` and the other all-speed fields; `wall_<name>.csv` with
`tau_x`, `y_plus` and the wall temperature; the probes of
`[output] wall_probes` with C_f.

**Check it.**

```
python3 -m tools.plot.sajben_diffuser --shock output/sajben_weak output/sajben_strong
```

prints the normal shock on the middle line of the diffuser: where it
stands, the Mach number ahead of and behind it, the total pressure ahead
of it against the inlet (a loss there is numerical) and the total
pressure behind it against the ratio of a normal shock at the Mach
number ahead. For a flat plate compare the skin friction with that of
the incompressible run on the same mesh (Mach 0.2: within 1 %) and,
faster, with the transformation of van Driest; an adiabatic wall takes
the recovery temperature T_e + r u_e²/(2 c_p) with r ≈ Pr^⅓.
`python3 tools/check/all_speed.py` runs the plates and both diffusers
with the build and the tests.

<a id="all-speed-jet-start"></a>
## 403d. Start a strong jet or any steady compressible flow from rest: the pseudo-time step per cell, the limits, start fields as expressions, and what to do when a run still fails

**When.** A steady run of the all-speed form (`[energy] density =
"compressible"` without `[time]`) whose start is far from its solution:
a jet into still air, a nozzle opened at a high pressure ratio, a valve,
a plume. Take the coupled algorithm (`[solver] algorithm = "coupled"`);
nothing else has to be switched on: every steady all-speed run of the
coupled algorithm takes the step per cell since stage AS9a, and every
steady all-speed run the limits
([gallery 403d](../gallery/energy.md#all-speed-jet-start)). SIMPLEC and
SIMPLE keep their relaxation, which is a step per cell of its own (with
the step above as well their shock cases took two to three times the
outer iterations).

**How.** The defaults, written out:

```toml
[solver]
algorithm = "coupled"

[solver.pseudo_time]
courant = 200.0            # faces where the flow is slow; 0: one global step (D177)
courant_acoustic = 20.0    # faces where the sound sets the step (fast flow, a wave)
courant_start = 2.0        # the first outer iteration; grows as the residuals fall
energy = true              # the energy row takes the step too (total enthalpy)

[solver.limits]
positivity_rate = 0.2      # a fall of p or T by more than this fraction per outer iteration is cut
temperature_min = 10.0     # K
temperature_max = 5000.0   # K
# pressure_min: 1e-3 of the operating pressure

[initial]
# a start that is already near the solution helps: expressions of x, y, z
velocity = ["if(abs(y) < 0.05 and x > 0.0, 600.0, 20.0)", 0.0, 0.0]
pressure = 101325.0
```

Mind:

- **When a run still fails.** CMP003 names the cell with the lowest
  pressure or temperature, counts the cells and writes
  `fields_last_valid.vtkhdf`, `last_valid_restart.h5` and `divergence.md`. Lower
  `courant_acoustic` (10, 5) first; a jet with a laminar (nearly
  inviscid) plume never becomes steady, take a turbulence model.
- **CMP013 in the log.** The limits acted in that outer iteration (the
  counts and the cell of the largest fall). During the start that is
  normal; in the last iteration it means the run is not converged.
  `flow.json` gives `local_step` with the counts of the last iteration.
- **Watch the start.** `[output] fields_at = [100, 300]` (or
  `fields_every`) writes the fields of a steady run at those outer
  iterations.
- **Low-Mach and viscous cases.** They keep large steps; the gas film
  takes 36 outer iterations (27 with the global step), the TMR plate at
  Mach 0.8 848 (906). Where the old behaviour is wanted, `courant = 0.0`
  gives the global step back.
- **Thin wall cells.** The reference speed of a face is at least 0.3
  times the largest flow speed of the run, so the thin cells of a
  boundary layer take small steps across their thin side; the turbulence
  equations take the convective share of the step alone.

**What you get.** The Courant number and the range of Δτ_P of the last
outer iteration and the outer iterations with limits, in the
convergence block of the log and in `flow.json`
(`density.compressible.local_step`).

**Check it.** The converged result does not depend on the steps: a
run with `courant = 0.0`, or with another `courant_acoustic`, ends at
the same fields. `python3 tools/check/all_speed.py` runs the jet with
the build and the tests and checks that no cell is limited at its end
and none is hotter than the total temperature of the inlet.
<a id="low-mach-contact"></a>
## 403g. Check that a species mixture of variable density carries a contact cleanly: a moving hydrogen–air contact in the low-Mach form

**When.** A low-Mach case with `[species]` and `[energy] density =
"variable"` in which gases of very different densities meet and move:
hydrogen or helium released into air, a fuel jet, a purge of a vessel.
Before trusting the temperatures and velocities at the boundary of the
two gases, run the contact of the gallery
([gallery 403g](../gallery/energy.md#low-mach-contact)) with your gases,
temperatures and time step.

**How.** Copy `examples/cases/flow/hydrogen_air_contact.toml` and change
the two gases (`[species] names` and the two compositions of
`initial`), the two temperatures of `[energy] initial` and the inflow
of `[boundary.xmin]`. Nothing has to be switched on: the energy of a
mixture convects the enthalpy of the composition the species carry
through a face, the face density takes the molar mass of that
composition, and the species rows store ρY conservatively in every
form (stage AS8c). A sharp contact needs 20 to 40 outer iterations per
step to close its mass account to 10⁻⁸, up to 60 at a density ratio
of 14 (both gases at 300 K):

```toml
[solver]
outer_iterations = 60
outer_tolerance = 1e-8

[solver.scalar]
limiter = "barth-jespersen"   # keeps 0 <= Y <= 1 at a contact of light and heavy gas
```

**What you get.** `line_axis.csv` along the tube at the end and
`probes.csv` with the velocity of the air 0.3 m behind the contact at
every step.

**Check it.**

```
python3 -m tools.plot.hydrogen_air_contact output output/h2_contact output/h2_contact_300
```

prints the temperatures at the contact (exact: the two start
temperatures, no cell outside them) and the range of the air's velocity
(exact: the inflow speed). Expect about ±2 % of the velocity when the
two gases have different temperatures and ±0.2 % at one temperature; a
larger spread, or a temperature outside the two, points to a species
mixture without these terms (section 9.16 of the step 33 page).

<a id="mach-disk"></a>
## 524. Compute an under-expanded jet with its Mach disk: mesh, still air around it, shock sensor

**When.** Gas leaves a nozzle, a valve, a leak or a rocket at more than
about twice the pressure outside: it is under-expanded and makes shock
cells; above about four times a Mach disk closes the first one
([gallery 524](../gallery/energy.md#mach-disk)).

**How.** A round jet on a wedge mesh, the half plane y ≥ 0 revolved about
the x axis:

```toml
[mesh]
file = "../../meshes/round_jet.su2"   # quadrilaterals, y the radius
wedge = 2.0                            # degrees; planes zmin and zmax, type "wedge"

[energy]
density = "compressible"

[compressible]
flux = "hybrid"
blending_threshold = 0.0003            # the default 0.005 lets the gas ahead of a strong disk ripple

[turbulence]
model = "k-omega-sst"                  # a laminar jet of this size has no steady state

[boundary.ambient_top]                 # and every other boundary of the still air
type = "static-pressure-outlet"
pressure = 101325.0
total_temperature = 300.0
k = 1.0                                # the turbulence of the air the jet draws in
omega = 1e4                            # nu_t = k/omega = 1e-4 m2/s

[solver]
algorithm = "coupled"                  # with the step per cell of recipe 403d

[solver.pseudo_time]
courant_acoustic = 5.0                 # default 20: smaller steps in the supersonic part
```

Mind:

- **Always give the still air its turbulence.** Without `k` and `omega`
  (or an intensity with `viscosity_ratio`) entering air takes the
  turbulence of the cell it enters, which feeds itself. The run looks
  normal and the disk is 10 to 20 % off. Look at `nu_t` in the still air:
  it should stay near the given k/ω.
- **Where the disk will be.** x/D = 0.67 √(p₀/pₐ) for a round nozzle at
  Mach 1. Keep the fine cells to well behind it (`--length`), 40 cells
  across the exit for a few per cent (the shock takes about six cells and
  its position improves with them).
- **Box.** 16 exit diameters long and 8 high here; the pressure in the
  still air should stay within a few tenths of a per cent of the given one.
- **Iterations.** The starting jet crosses the box in about 500 outer
  iterations (CMP013 lists limited cells meanwhile); 2000 to 3000 bring
  the residuals to 10⁻⁷. Do not read the disk before they have fallen
  below about 10⁻⁵: it still moves by several per cent. A settled run can
  jump back to some 10⁻⁴ (cells on the axis ahead of the disk, open); the
  disk stays in its place.

**Check it.** `python3 -m tools.plot.round_jet --disk output/jet_15`
prints the place of the disk and the measured one;
`python3 tools/check/all_speed.py --only disk` builds, runs the case and
judges it (within 5 %).

---

<a id="exhaust-valve"></a>
## 552. Compute the flow through a poppet valve, at a fixed lift and while it opens

**When.** The mass flow through an exhaust or intake valve, a check valve
or a relief valve with a cone, choked or not ([gallery
552](../gallery/energy.md#exhaust-valve)). The valve and its port are
round, so a wedge is enough; two valves or a bent port need a 3D mesh.

**The mesh.**

```
python3 examples/meshes/poppet_valve.py valve.su2 --lift 3
```

The dimensions are constants at the top of the script (seat and valve
cones, rim, back, port). It prints the smallest open area. Keep small
steps and ledges of the seat: the gas separates at them, and the bubble
sets the pressure on the seat.

**At a fixed lift.**

```toml
[mesh]
file = "valve.su2"               # x along the pipe, y the radius
wedge = 2.0

[energy]
initial = 293.0
density = "compressible"

[compressible]
flux = "hybrid"
blending_threshold = 0.01

[boundary.cylinder]
type = "total-pressure-inlet"    # the gas in the cylinder is nearly at rest
total_pressure = 300000.0
total_temperature = 293.0
turbulence_intensity = 0.02
viscosity_ratio = 10.0

[boundary.outlet]
type = "static-pressure-outlet"
pressure = 101325.0
total_temperature = 293.0
k = 1.0                          # of the gas that flows back in
omega = 1e4

[solver]
algorithm = "coupled"
max_iterations = 2000
```

- Take the flow of the `cylinder` boundary as the flow of the valve: the
  shocks in the pipe settle last, and the outlet with them (0.4 % off
  after 1500 iterations, 0.01 % after 2000).
- Start with the high pressure up to the gap and the low one behind it
  (`[initial] pressure` as an expression).

**While it opens.** The whole cylinder is in the mesh, its wall is a
`wall`, and the nodes follow the valve:

```toml
[constants]
rest = 0.0015                    # the lift of the mesh

[mesh_motion]
displacement = ["-(lift(t) - rest) * w(x, y, z)", 0.0, 0.0]

[time]
scheme = "bdf2"
time_step = 1e-5
end_time = 4.7e-3

[solver]
outer_iterations = 10
```

- `lift(t)` and `w` stand for expressions, written out in
  `examples/cases/flow/poppet_valve_blowdown.toml`: w = d_s/(d_s + d_v),
  the distances along the valve's path to the seat and to the valve. It
  is 1 on the valve and 0 on the seat, so the gap opens evenly.
- **Store the mesh near the smallest lift** (1.5 mm for 1 to 7 mm).
  Cells that are stretched stay valid; cells squeezed from a wide gap to
  a narrow one fold at the corners.
- **Start with the valve ajar** and with the gas in the gap already
  falling in pressure and temperature along x. A step from 5 bar to 1 bar
  between two cells of a narrow gap stops the first step (CMP003).
- A valve that closes to a contact needs the sealed gap of the relief
  valve, `[[mesh_motion.seal]]` ([recipe
  419](moving-solids.md#relief-valve-flow)).

**Check it.** `python3 tools/check/all_speed.py --only valve` builds and
runs both cases against the measured values.

---

<a id="sharp-edged-orifice"></a>
## 601. Compute the flow through a sharp-edged orifice or slot

**When.** The mass flow of a gas through a hole, a slot, a leak or a
throttle with a sharp edge, choked or not ([gallery
601](../gallery/energy.md#sharp-edged-orifice)). A round hole in the
middle of a pipe is a wedge, a long slot a plane case.

**The mesh.**

```
python3 examples/meshes/orifice.py hole.su2 --cells 48
python3 examples/meshes/orifice.py slot.su2 --plane --cells 24
```

The dimensions (radius, thickness of the plate, pipe, still air) are the
constants `ROUND` and `PLANE` at the top of the script. Keep the edge
sharp: a rounded one passes more. Put the smallest cells at the edge.

**The case.**

```toml
[mesh]
file = "hole.su2"                # x along the axis, y the radius
wedge = 2.0                      # a slot: thickness = 0.01

[energy]
initial = 294.26
density = "compressible"

[compressible]
flux = "hybrid"                  # below Mach 1 "pressure-based"
blending_threshold = 0.05        # no shock flux at the edge

[boundary.inlet]
type = "total-pressure-inlet"
total_pressure = 303975.0
total_temperature = 294.26

[boundary.ambient]               # the still air round the jet, and `outlet`
type = "static-pressure-outlet"
pressure = 101325.0
total_temperature = 294.26
k = 1.0                          # of the air that the jet draws in
omega = 1e4

[solver]
algorithm = "coupled"
max_iterations = 800

[solver.energy]
relaxation = 1.0                 # else the balance stays open for thousands of iterations
```

- **Look at `shock_faces` in `flow.json`** (and CMP008 at the end of the
  log). If the shock flux acts at the edge, the jet gets too wide. Raise
  `blending_threshold`; with strong shocks further down, compare two values.
- Mesh the still air behind the plate too: a pressure outlet in the hole
  would fix the width of the jet that is to be found.
- Start with the high pressure up to the plate and the low one behind it
  (`[initial] pressure = "if(x < 0.0, 303975.0, 101325.0)"`).
- **Watch the flow over the iterations** with a `[[monitor]]` of the
  `mass_flow` of the inlet. A jet edge with next to no viscosity rolls up
  into vortices and the flow wanders by some percent; the slot case
  therefore sets a small viscosity.

**Check it.** `python3 -m tools.plot.orifice --numbers RUN` prints the
flow coefficient of a run beside its reference, `--exact 1.5` the exact
one of a slot at a pressure ratio. `python3 tools/check/all_speed.py
--only sharp-edged` builds and runs both cases.

---

<a id="water-hammer"></a>
## 539. Run a water hammer, and put a vessel behind an outlet

**When.** Pressure waves in a pipe with a liquid (a valve that shuts, a
pump that stops, an injection line), or a gas flow into or out of a
vessel whose inside does not matter ([gallery
539](../gallery/energy.md#water-hammer)). All-speed form with time steps.

**A liquid with a speed of sound.**

```toml
[materials.water]
kind = "liquid"
density = { form = "compressible-liquid", density = 998.2, sound_speed = 1482.0 }
specific_heat = 4184.0           # a constant
conductivity = 0.6
viscosity = 1.0e-3

[fluid]
material = "water"
temperature = 293.15
operating_pressure = 2.0e6       # Pa: density and speed of sound are those here

[energy]
initial = 293.15
density = "compressible"
```

- **An elastic pipe** slows its waves down: give the speed of Korteweg,
  c/√(1 + K d/(E e)) (bulk modulus K = ρ c², diameter d, wall thickness e,
  Young's modulus E), not that of the free liquid.
- **Shut the valve in a time**, however short: a `velocity-inlet` that
  points outwards with `velocity = ["max(0, 1 - t/0.001)", 0.0, 0.0]`. A
  front one cell wide rings (50 % too high at the first reflection).
- **Time step.** c Δt/Δx of about 0.5. A larger one damps the waves.
- **Below zero** the run goes on with a tension that a real liquid does
  not stand (CMP014 names it): it would boil there.
- **Not for heating**: the liquid of this form expands with 1/T, about
  fifteen times too much for water at 20 °C. Buoyancy and warm walls need the
  ordinary liquid forms.

**A vessel behind an outlet.**

```toml
[boundary.outlet]
type = "static-pressure-outlet"
pressure = 50662.5               # Pa, the vessel at the start
plenum = { volume = 6.0e-4, temperature = 300.0 }
```

- `discharge_area` and `discharge_pressure` add a nozzle out of the
  vessel (isentropic, choked where the pressures ask for it).
- With a wedge or a half model give the share of the volume that belongs
  to it.
- What flows back has the temperature of the vessel. One ideal gas, no
  `[species]` yet.
- `flow.json` lists pressure, temperature and mass of each vessel at the
  end; the restart file keeps them.

**Check it.** `python3 tools/check/all_speed.py --only hammer,vessel`
builds and runs the three cases against their exact solutions.

---

<a id="far-field"></a>
## 536. Close a box in the open air with a far field

**When.** A body in a stream at any speed, or sound that must leave the
box ([gallery 536](../gallery/energy.md#far-field)). All-speed form only.

**How.**

```toml
[energy]
density = "compressible"

[boundary.farfield]
type = "far-field"
pressure = 22600.0               # Pa, the static pressure of the stream
velocity = [236.0, 0.0, 0.0]     # m/s, any direction (default: still gas)
temperature = 217.0              # K, static, not total
k = 1.0                          # with a turbulence model
omega = 1e3
[boundary.farfield.species]      # with [species]
mass_fractions = { O2 = 0.232 }
```

Mind:

- **Give the same stream everywhere.** The incidence belongs into
  `velocity`; the same mesh serves every angle.
- **Not behind the body and not around a jet in still air.** A wake or a
  jet that leaves has another velocity than the stream and the face would
  push against it, and gas drawn in from the side has no given velocity.
  Take `static-pressure-outlet` there.
- **Box.** A supersonic stream carries nothing upstream: two chords are
  enough. A subsonic wing with lift needs 20 chords or more; there is no
  vortex correction.
- **Steady start.** Start with the stream in the whole box.

**Check it.** `python3 tools/check/all_speed.py --only field` builds and
runs both cases against their exact solutions.

---

<a id="start-from-coarse"></a>
## 403h. Start a fine mesh from a run on a coarser one: the conservative hand-over of the fields, and the start of a strong jet on a fine mesh

**When.** A steady case whose fine mesh does not start from rest, or
starts slowly: a strong jet or plume, a nozzle at a high pressure
ratio, any steady run whose start transient takes most of its outer
iterations. Run it first on a coarser mesh of the same domain, then
start the fine mesh from that solution
([gallery 403h](../gallery/energy.md#start-from-coarse)). The two
meshes need not be nested: any two meshes of one domain work.

**How.** Three commands and one table:

```
foehn flow coarse.toml --out output/coarse          # converge the coarse mesh
kofl motion transfer coarse.su2 fine.su2 output/xfer --thickness 0.01 --closure 0.05
foehn flow fine.toml --out output/fine              # with [initial.from] below
```

```toml
[initial.from]
mesh = "coarse.su2"                       # the mesh of the old run, read with this case's [mesh] settings
fields = "output/coarse/fields.vtkhdf"    # its fields
transfer = "output/xfer/transfer.h5"      # the overlaps of the two meshes (old mesh first)
closure = 0.05                            # the largest share of a cell the other mesh may leave uncovered
```

`kofl motion transfer` (KoflCraft) clips every pair of cells exactly and
writes the volume and centroid of their overlap; `--thickness` extrudes
2D SU2 files as the solver does (`[mesh] thickness`). The solver checks
the overlaps against its own volumes and centroids, then hands over the
density with its limited second-order reconstruction, the velocity, k
and ω per unit mass, the temperature from ρT and the absolute pressure
as the volume mean: mass and momentum are kept, and every new cell of an
ideal gas satisfies its equation of state exactly.

Mind:

- **Curved walls.** Two meshes whose curved walls are cut with
  different chords do not fill the same volume: a cell the other mesh
  covers only in part takes the average of its covered part, up to
  `closure`. A cell of the new mesh that the old one does not touch is
  refused.
- **What is refused (RUN027).** Transient cases, restarts, `[run]
  ranks`, moving meshes and the potential-flow start. Species, volume
  fractions, scalars, radiation and particles start from their start
  values.
- **A jet on a fine mesh.** Started from rest, the vortices of a jet
  that opens into still air empty their cores on a fine mesh whatever
  the acoustic Courant number: start it from a coarser run. A violent
  start may take `[solver.pseudo_time] courant_acoustic_start = 5`, which
  grows to `courant_acoustic` (20) over `courant_acoustic_ramp` (500)
  outer iterations and limits fewer cells, at the price of a later
  steady state (off by default). ω no longer runs away in still air
  (stage AS9b): the turbulence step is bounded where the gas is at rest,
  and the positive cross diffusion of k-ω SST is implicit in steady
  all-speed runs.
- **Shock cells on the axis of a fine mesh.** The oblique shocks of a
  plume cross on its axis in a pressure jump that the shock sensor of
  the hybrid flux (`[compressible] blending_threshold`, 0.005) can miss
  on a fine mesh: the second-order flux then loses entropy there and the
  plume breaks down (Mach 30, 10 K) after a few hundred outer
  iterations. `blending_threshold = 0.001` holds it. Watch the shock
  positions on the axis, not only the residuals: a plume whose shock
  cells still move is not steady.

**What you get.** The log names the start (RUN028: the two meshes, the
closure, the cells whose gradient the limiter cut) and `flow.json` lists
it with the start values (source `initial.from`).

**Check it.** The converged result does not depend on the start: the
gas film of the tests reaches the mass flow of its run from rest on
200 × 32 cells in 57 outer iterations instead of 98
(`a_fine_gas_film_starts_from_the_coarse_one`).

<a id="natural-convection"></a>
## 272. Set up a natural convection case and check it: a closed cavity, an open plate, a channel with a net flow

The three benchmarks of [gallery 272](../gallery/energy.md#natural-convection)
are three kinds of buoyant flow; copy the one that fits.

**Set the Rayleigh number with one key.** In a dimensionless set-up
(`natural_convection_cavity_ra1e5.toml`: L = 1 m, ΔT = 1 K, ρ = 1, k = 1,
c_p = 1000, μ = 7.1·10⁻⁴, β = 10⁻³) Ra = g β ΔT L³/(ν α) = g/7.1·10⁻⁴,
so one override runs any Rayleigh number:

```
target/release/foehn flow examples/cases/flow/natural_convection_cavity_ra1e5.toml \
    --out output/cav1e6 --set 'gravity.vector=[0,-710,0]'
```

Keep `[fluid] temperature` (the reference temperature of the Boussinesq
force) at the mean of the wall temperatures; the force then has no net
part and the reduced pressure stays small.

**A closed cavity.** Walls only, `[boundary.<wall>.energy] temperature`
on the heated walls and `heat_flux = 0.0` on the others (a wall without
an energy table is adiabatic too, but THM005 names it). Use
`algorithm = "coupled"`, cluster the mesh to the walls with
`grading.x = { ratio = 4.0, symmetric = true }` (more at Ra ≥ 10⁶: the
layers are thin), and `[verification] levels = [0, 1, 2]`: the report
then lists the heat flow of every heated wall with its observed order,
extrapolated value and GCI. The mean Nusselt number is
Nu = Q/(k ΔT · depth) with Q the heat flow of the hot wall.

**An open boundary layer.** Fluid that enters from an ambient at rest is
a `total-pressure-inlet` with `total_pressure = 0.0` and the ambient
`temperature`; where it leaves, a `static-pressure-outlet` with
`pressure = 0.0`. With gravity both values are reduced pressures, the
ambient's own hydrostatics ([recipe 186](#buoyancy)), so the box stays
at rest where nothing is heated. Put the open sides at least five layer
thicknesses away. To start a wall part way up a side, split the side:
`split = [ { boundary = "xmin", axis = "y", at = 0.0, name = "plate" } ]`
and make the part below a `slip-wall`. `wall_probes` on the plate give
the heat flux (`temperature_flux`, W/m²) at chosen heights with its GCI;
`wall_csv = true` gives it on every face. Nu_x = q x/(k ΔT).

**A channel with a net flow and buoyancy.** A periodic pair along gravity
with `mass_flow` gives fully developed mixed convection: the driving
force the solver adjusts holds the mass flow, and the reduced pressure
is periodic. `[analytic] type = "buoyant-slot"` with `mean_velocity`
compares against the exact profile (Aung & Worku): the flow reverses
next to the wall whose buoyancy opposes the net flow when
g β ΔT D²/(48 ν) > 1.5 U_m (Gr/Re > 72).

**The reference of the plate.** `python3 tools/verification/ostrach.py
--pr 0.71` prints −H′(0) of the similarity solution (needs scipy);
`--profile file.csv` writes F′(η) and H(η).

---

<a id="start-values"></a>
## 221. Start every region and fluid part on its own

**When.** A case of several domains (fluids and solids at different
temperatures and pressures, D238), or a part driven by two pressure values.

```toml
[regions.air.initial]
temperature = 573.15          # K: the hot air starts hot
velocity = [0.0, 0.0, 0.0]    # m/s (also k with omega or epsilon)

[regions.water.initial]
temperature = "inlet"         # the inlet temperature of its fluid part

[regions.housing.initial]
temperature = 298.15          # a solid takes temperature only
```

The region tables come before `[initial]` and `[energy] initial`.

**The pressure.** Leave it out: each fluid part starts from its own
pressure boundaries, at their value, or on a Laplace solve between two
different values (a total-pressure inlet and an outlet). A
`[regions.<name>.initial] pressure` (in the file's convention, absolute
by default) sets it in that region; `[initial] pressure` keeps one start
pressure for every cell.

**What to check.** The `[REG010]` lines of the log and `flow.json` →
`start_values` list every start value with its source (`given`,
`boundary <name>`, `Laplace solve between N boundaries`, `inlet (...)`).
REG007 names a key a region table cannot take, REG008 a value that is not
> 0, REG009 an `"inlet"` temperature for a part without an inlet. A
restart replaces the start values.

**The two-fluid exchanger** (gallery 221):

```
target/release/foehn flow examples/cases/flow/cht_two_fluids_start.toml --out output/start_run
```

<a id="heat-pipe"></a>
## 396. Model a heat pipe or a vapour chamber: wall, wick, vapour and the phase change between them

*The entry takes its number with the batch pull request.* Mesh the wall,
the wick and the vapour space as three zones. The wall is a solid region,
the wick a porous region of one temperature, the vapour a fluid region
with a gas as its material, and the surface of the wick an interface with
`phase_change`:

```toml
[fluid]
material = "water"               # the liquid in the wick

[materials.water-vapour]         # the vapour: an ideal gas
kind = "gas"
molar_mass = 0.01801528
density = { form = "ideal-gas", source = "ideal gas, rho = p M / (R T)" }
specific_heat = 1900.0
conductivity = 0.021
viscosity = 1.05e-5

[regions.wall]
kind = "solid"
zones = ["wall"]
material = "copper-wall"

[regions.wick]
kind = "porous"
zones = ["wick"]
[regions.wick.porous]
viscous = 1.0e11                 # 1/K of the wick (1/m²)
porosity = 0.6
solid = "copper-wall"            # the matrix
effective_conductivity = { model = "sintered" }
# effective_conductivity = 40.0                          # or a number, W/(m K)
# effective_conductivity = { model = "halpin-tsai", shape = 1.0 }   # meshes, fibres

[regions.core]
kind = "fluid"
zones = ["core"]
material = "water-vapour"
operating_pressure = 17200.0     # a start value near p_sat of the expected temperature

[interfaces.wick-surface]
regions = ["wick", "core"]       # liquid first, vapour second
phase_change = { pore_radius = 40e-6 }

[energy]
initial = 330.0                  # near the expected pipe temperature
density = "variable"

[solver]
algorithm = "coupled"            # iterations nearly independent of the mesh

[solver.energy]                  # the level needs a tight energy solve
relaxation = 1.0
tolerance = 1e-8
max_iter = 500
preconditioner = "reduction"     # multigrid: thin layers, stretched cells
```

Heat the wall with a heat flux (or a source in a chip region) and cool it
with a heat transfer coefficient or a temperature; the pipe then finds
its own saturation temperature and pressure. The pipe is closed: it has
no inlet and no outlet, and the wick and the vapour each take their
pressure level from the interface.

Keys of `phase_change`:

- `pore_radius` (m): the capillary limit 2σ/r in the report and the
  warning CHT005 above it. `surface_tension` (N/m), default water.
- `accommodation` (0 to 1): the kinetic resistance of the interface
  (Schrage); left out, the surface is at T_sat.
- `saturation_point = [T, p]` and `latent_heat`: a working fluid that is
  not water (the saturation line is Clausius–Clapeyron through the point).
- `pressure_relaxation` and `mass_relaxation` (default 1, no relaxation):
  lower them only when the saturation level oscillates (the columns
  `dTsat` and `NetMass` of the residual table show it).
- `initial_temperature` (K): the saturation temperature of the start.
- `saturation_temperature` (K): a fixed saturation level instead of the
  one from the balance of evaporation and condensation. Only for a pipe
  whose heat leaves through a given flux (no h, no ambient): there the
  heat balance leaves the temperature level open.

Read the result in the log block "Phase-change interfaces" or in
`flow.json` (`solves[].phase_change`): saturation state, evaporated and
condensed mass flow, the heat carried as latent heat, the pressure drops
of liquid and vapour, and the capillary pressure against its limit. A
capillary use above 1 means the wick dries out at this load.

**In 3D, with several wick layers.** Give every layer a porous region of
its own (permeability, porosity, conductivity); regions of the same
liquid that touch are one liquid part, and the interface names the layer
that faces the vapour: `regions = ["screen", "core"]`. The mesh needs one
cell zone per layer, from boxes of the generated mesh
(`heat_pipe_flat_3d.toml`) or from Gmsh
(`examples/applications/laptop_heat_pipe/mesh.py`).

**On a GPU.** Build foehn with the feature and choose the backend:
`cargo build --release -p foehncraft-cli --features cuda`, then
`foehn flow case.toml --backend cuda` (or `[run] backend = "cuda"`; `hip`
for AMD). The heat pipe report is the same; the porous and interface rows
go through the device once per outer iteration (stage HP9;
`python3 tools/check/heat_pipe_gpu.py --gpu` compares the CPU and the GPU
run on a machine with a GPU, [`tools/notebooks/heat_pipe_gpu_colab.ipynb`](https://colab.research.google.com/github/chiefenne/Foehncraft/blob/main/tools/notebooks/heat_pipe_gpu_colab.ipynb)
on a Colab GPU).

Limits of this version: steady, laminar, one process, no restart. Gravity:
[396g](#heat-pipe-tilt); dry-out: [396h](#heat-pipe-dryout). Example:
[gallery, heat pipe](../gallery/energy.md#heat-pipe). In 3D:
[gallery, laptop heat pipe](../gallery/energy.md#laptop-heat-pipe).

<a id="heat-pipe-report"></a>
## 396f. Read the heat pipe report: thermal resistance, equivalent conductivity, uniformity and the heat transport limits

*The entry takes its number with the batch pull request.* Every run with
a `phase_change` interface writes the block `solves[].heat_pipe` of
`result.json` (and `flow.json`) and the frame "Heat pipe" of the log
(stage HP4, D403). Nothing has to be switched on; four keys of
`phase_change` sharpen it:

```toml
[interfaces.wick-surface]
regions = ["screen", "core"]
phase_change = { pore_radius = 50e-6,
                 evaporator = ["cpu", "gpu"],   # where Q enters (default: every boundary with heat in)
                 condenser = ["condenser"] }    # where Q leaves (default: every boundary with heat out)
# cross_section = 2.5e-5          # m², the pipe (default: volume / length along the axis)
# vapour_cross_section = 1.1e-5   # m², the vapour space (default: its volume / its length)
```

Name `evaporator` and `condenser` when a case has other heated or cooled
boundaries than the pipe's own (a heat sink, a housing), and give the
sections when the pipe is part of a larger model (the defaults divide the
volume of the whole case by its length along the pipe).

```
python3 -c "import json; h = json.load(open('output/heat_pipe/result.json'))['solves'][0]['heat_pipe'][0]; print(h['thermal_resistance'], h['equivalent_conductivity'], h['limiting'], h['limit_use'])"
```

What the block holds:

- `heat_load` (Q, W), `heat_rejected`, `latent_share`;
- `evaporator_temperature`, `condenser_temperature`: the area means of
  the faces; `thermal_resistance` R_th = (T̄_e − T̄_c)/Q and its two ends
  `evaporator_resistance` and `condenser_resistance`, split at the
  saturation temperature (which end to improve: the wick and wall at the
  chips, or the condenser and its cooling);
- `effective_length` L_eff, `length`, `cross_section`,
  `vapour_cross_section`, `equivalent_conductivity`
  k_eq = Q L_eff/(A ΔT) (compare it with copper, 400 W/(m K));
- `uniformity`: spreads of the evaporator, the condenser and the whole
  outer wall, the standard deviation and the range of the wall;
- `vapour_mach` and `weber`: the largest Mach number of the vapour and the
  largest Weber number at the wick surface;
- `limits`: `capillary`, `sonic`, `entrainment`, `viscous` (W), the
  `limiting` one and `limit_use` = Q over it.

Above the capillary limit the run warns with CHT005, above another limit
with CHT006. A performance map (the limits over the operating
temperature) is a sweep of the cooling: one run per air temperature with
`--set boundary.condenser.energy.ambient_temperature=...`, as in the
[gallery](../gallery/energy.md#heat-pipe-report).

<a id="heat-pipe-tilt"></a>
## 396g. Tilt a heat pipe: gravity on the wick, the hydrostatic head and the capillary limit against gravity

*The entry takes its number with the batch pull request.* Add gravity to
a case with a `phase_change` interface (stage HP6). The direction is that
of the pipe in the device: the evaporator up makes the liquid climb.

```toml
[gravity]
vector = [4.905, -8.4957, 0.0]   # 30° about z, the evaporator (x = 0) up

[buoyancy]
model = "variable-density"       # or none: then gravity enters only the interface
```

Each closed fluid part (the liquid in the wick, the vapour) takes its own
reference density, the volume mean of its density at the start; nothing
to set. The Boussinesq model is refused with several fluids (REG006: one
density and one expansion coefficient cannot serve water and its vapour).

What changes in the output:

- `phase_change[].gravity_head`: the range of the hydrostatic part of
  p_v − p_l along the interface (Pa), and the log line "Hydrostatic head";
- `capillary_pressure` and `capillary_use` include it;
  `vapour_pressure_drop` and `liquid_pressure_drop` stay the frictional
  drops (ranges of the reduced pressures);
- `heat_pipe[].limits.capillary`: the load at which friction (scaled) plus
  head (not scaled) reaches 2σ/r; 0 when the head alone reaches it, and
  then `limit_use` is `null` and the log says "the wick cannot lift the
  liquid";
- every run with an interface writes `phase_<name>.csv`, one row per face:
  position, area, interface temperature, mass flux, static vapour and
  liquid pressures, capillary pressure and head, for maps of the wick
  surface.

A tilt sweep is one run per angle:

```
F=target/release/foehn; C=examples/cases/flow/heat_pipe_flat_3d_tilted.toml
for a in -30 0 30 60 90; do $F flow $C --out output/tilt_$a --set "gravity.vector=$(python3 -c "import math; a = math.radians($a); print([9.81*math.sin(a), -9.81*math.cos(a), 0.0])")"; done
python3 -m tools.plot.heat_pipe_tilt output/tilt_pictures output/tilt_-30 output/tilt_0 output/tilt_30 output/tilt_60 output/tilt_90
```

Check the head by hand: (ρ_l − ρ_v) g L sin φ over the length L of the
wick surface along the pipe (plus the thickness of the core times
cos φ). See the [gallery](../gallery/energy.md#heat-pipe-tilt).

<a id="heat-pipe-dryout"></a>
## 396h. Let a heat pipe dry out: a drained wick, the dry share of the wick surface and the saturation field

*The entry takes its number with the batch pull request.* A wick with a
`pore_radius` dries out where it cannot hold the capillary pressure
(stage HP7, on by default): above the entry pressure 2σ/r it drains
(Brooks and Corey), its liquid permeability falls, and the part of the
wick surface it no longer wets stops evaporating.

```toml
[interfaces.wick-surface]
regions = ["screen", "core"]
phase_change = { pore_radius = 100e-6 }   # the largest pores: the entry pressure 2σ/r
# phase_change = { pore_radius = 100e-6, pore_size_index = 2.0, residual_saturation = 0.0,
#                  saturation_relaxation = 0.1, permeability_floor = 1e-4 }
# phase_change = { pore_radius = 100e-6, dry_out = false }   # keep the wick wet (warns CHT005)
```

- `pore_size_index` λ (default 2): the spread of the pore sizes; the
  saturation s_e = (2σ/r / p_c)^λ above the entry pressure, the relative
  permeability s_e^(3+2/λ). A larger λ means pores of nearly one size:
  the wick empties over a smaller rise of the capillary pressure.
- `residual_saturation` s_r (default 0): the liquid that stays in the
  pores, s = s_r + (1 − s_r) s_e (reported, does not change the flow).
- `saturation_relaxation` (default 0.1): under-relaxation of the
  saturation per outer iteration; lower it if `dTsat` and `NetMass`
  swing.
- `permeability_floor` (default 10⁻⁴): the lowest relative permeability
  of a drained cell; below it the wetted share of the face falls with
  the permeability. Run a strongly dried pipe at 10⁻³ and 10⁻⁵ as well to
  see what the floor does to your result.

What comes out:

- `phase_change[].dry_fraction` (the dry share of the interface area) and
  `saturation_min` (the lowest saturation of the wick), the log line
  "Dry-out";
- a `wetness` column in `phase_<name>.csv` (the share of each face the
  wick wets) and a `saturation` cell field in `fields.vtkhdf` (NaN
  outside the wick);
- CHT005 above the entry pressure says how much of the surface is dry.

`pore_radius` is the radius of the largest pores (bubble point), so the
classic capillary limit Q at 2σ/r is where the wick starts to drain. Below
it nothing changes (the wick stays full, the result is the same bit for
bit). Compare a run with `dry_out = false` to see what the dry patch costs
in wall temperature:

```
F=target/release/foehn; C=examples/cases/flow/heat_pipe_flat_3d_dryout.toml
$F flow $C --out output/dry
$F flow $C --out output/wet --set interfaces.wick-surface.phase_change.dry_out=false
python3 -m tools.plot.heat_pipe_dryout output/pictures output/wet output/dry
```

A pipe whose evaporator dries completely is a failed heat pipe: the run
converges slowly (several thousand outer iterations) and the heated wall
runs to temperatures the water properties of the dry wick were not made
for. See the [gallery](../gallery/energy.md#heat-pipe-dryout).

<a id="heat-pipe-boiling"></a>
## 396i. Check the boiling limit of a heat pipe: the nucleation radius, the wall superheat and the face that decides it

*The entry takes its number with the batch pull request.* Every run with
a `phase_change` interface and a porous wick reports a boiling limit
(stage HP8): bubbles grow in the wick at the wall where the wall
superheat reaches T_sat(p_l + 2σ/r_n) − T₀. Give the radius of the vapour
nuclei in the cavities of your wall:

```toml
phase_change = { pore_radius = 50e-6, nucleation_radius = 1e-6 }   # m; default 2.54e-7
```

The textbooks give 10⁻⁷ to 10⁻⁶ m for the walls of conventional heat
pipes (Chi 1976; Faghri 2016); rough or machined walls have larger
cavities and boil earlier. What comes out:

- `heat_pipe[].limits.boiling` (W): the load times the smallest ratio of
  the nucleation superheat to the wall superheat over the faces between
  the wall and the wet wick;
- `heat_pipe[].boiling`: that face (`at`, m), its `wall_temperature`,
  the `liquid_pressure` of the wick cell (absolute), the
  `nucleation_pressure` 2σ/r_n, and the two superheats
  (`wall_superheat`, `nucleation_superheat`, K);
- `heat_pipe[].nucleation_use`: the largest (p_sat(T_wall) − p_l)/(2σ/r_n)
  of the faces; above 1 bubbles grow at this load;
- the log line "Boiling", and CHT006 when the load is above the limit.

Check the nucleation superheat by hand: σ of water at T₀ (IAPWS 1994),
2σ/r_n, then T_sat(p_l + 2σ/r_n) from the steam tables, less T₀. The
radius enters only the limit, so a sweep over r_n runs the same pipe:

```
F=target/release/foehn; C=examples/cases/flow/heat_pipe_flat_3d.toml
for r in 1e-7 1e-6 1e-5; do $F flow $C --out output/r_$r --set interfaces.wick-surface.phase_change.nucleation_radius=$r; done
python3 -m tools.plot.heat_pipe_boiling output/boiling output/r_1e-7 output/r_1e-6 output/r_1e-5
```

A dried part of the wick (s_e below 0.5, gallery 396h) does not count:
there is no liquid to boil. See the
[gallery](../gallery/energy.md#heat-pipe-boiling).

<a id="periodic-cht"></a>
## 379. Model one periodic module of a long exchanger: periodic pairs through fluids and solids, a developed temperature per fluid

**When.** A long exchanger or pipe bundle whose flow and
temperature repeat from module to module, apart from a linear trend of the
bulk temperatures: a module with periodic ends instead of the whole
length, and no inlet or outlet effects.

**The pairs.** Give every region that reaches the ends of the module a
periodic pair, one boundary per region (`[mesh.generate] split`, or the
physical groups of a mesh file). A pair may also cut through a fluid and
its walls at once; a pair whose two sides meet different regions is
refused (ENE006).

```toml
# a flowing fluid: its own drive and the developed temperature
[boundary.water_a]
type = "periodic"
partner = "water_b"
mass_flow = 1.309e-4               # kg/s through the pair, this side in
[boundary.water_a.energy]
periodic = "heat-flux"             # T rises by Q/(m c_p) across the pair
bulk_temperature = 360.0           # K: the mixing-cup T on this side
[boundary.water_b]
type = "periodic"

# a solid, or a fluid at rest: a plain pair carries T across
[boundary.tube_a]
type = "periodic"
partner = "tube_b"
[boundary.tube_b]
type = "periodic"
```

Each fluid part (fluid cells connected by faces) takes the drives of its
own pairs; a closed part without a pressure boundary gets a pressure
reference of its own, and a fluid part that is held at zero net flow takes
`mass_flow = 0.0`. Q in the heat-flux mode is the heat the walls and the
conduction interfaces put into the fluid of the pair; the level follows
from the bulk temperature. Two fluids at two bulk temperatures exchange
heat through the solids with no inlet and no outlet; with one fluid, give
it a heat flux on a wall, or the heat has nowhere to go.

**What to check.** The `periodic … mass flow` lines of the log; the
`mixed_mean` of the pairs in `result.json` (the bulk temperatures, the
given one on the side with the key); the heat flow of the `interface-…`
boundaries; the ledger books ṁ c_p Δ of each pair as convection and closes.

**Limits.** Steady runs only (ENE006 in a time loop). Q counts the heat
fluxes of the walls (numbers or expressions of x, y, z) and the volume
sources of the part. The fluid of a heat-flux pair may have no
fixed-temperature or convection wall (THM010): with those the developed
state is not a linear trend but an exponential decay towards the wall
temperature (the wall-temperature mode of D109, not built yet); give such
a wall its own periodic pair or a heat flux. The solids carry their temperature
across unchanged, which is exact when the trend of the fluids is small
against the temperature differences across the module (as in the cases).

**The cases** (gallery 379):

```
target/release/foehn flow examples/cases/flow/cht_concentric_pipes_periodic.toml --out output/concentric
target/release/foehn flow examples/cases/flow/cht_two_fluids_periodic.toml --out output/plate
target/release/foehn flow examples/cases/flow/cht_channel_walls_periodic.toml --out output/walls
```

<a id="finned-tube-gap"></a>
## 509. Compare finned tubes in a heated gap: heat captured, plate temperature and pressure drop of one unit of a row

**When.** A tube with fins stands across an air flow between a heated plate
and a wall, one of a long row, and you want to know which share of the heat
reaches the coolant, how warm the plate gets and what the pressure drop is.
The same steps serve any body in a periodic unit whose wake sheds eddies.

**1. The mesh.** Gmsh makes it from the shape of the fins; one cell layer
along the tube:

```
pip install gmsh shapely numpy matplotlib h5py
python3 examples/meshes/finned_tube_gap.py --fins branched --out target/finned/branched.msh
```

`--fins bare | straight | branched`, `--stems`, `--levels` (forks), `--area`
(cross-section of the fins, so the aluminium per metre), `--tubes` (per
unit), `--units`, `--inlet` and `--outlet` (a finite row). The first line
of the output lists the cells, the thickness of the fins and the mass.

**2. A start, then the run in time.** The steady run does not converge, its
wake sheds; it gives the start of the time-resolved one:

```
target/release/foehn flow examples/cases/flow/finned_tube_gap.toml --out target/finned/steady
target/release/foehn flow examples/cases/flow/finned_tube_gap_unsteady.toml --out target/finned/unsteady
```

At 0.1 m/s `finned_tube_gap_laminar.toml` starts from rest and needs no
steady run. Another speed is `--set boundary.air_in.mass_flow=…`
(8.825e-4 kg/s per m/s) with a time step that falls with it.

**3. The average.** `heat.csv` has one row per step: `coolant_heat` and
`glass_top_heat`, the heat that enters through the bore of the tube and the
top of the plate (both negative here). With the heat of the plate Q = 1.28 W

- the share captured is −coolant_heat/Q,
- the share the plate gives to the gap is 1 + glass_top_heat/Q.

Average only where both agree. `forces.csv` gives the pressure drop: the
sum of the `_fx` columns over the cross-section of the gap.

**4. Radiation.** Clear air, grey surfaces; the emissivity of a solid is a
key of its material, that of the insulated wall one of `[radiation]`:

```toml
[radiation]
regions = ["fluid"]
interval = 200                 # energy solves between two calls
average = 4
[radiation.emissivity]
floor = 0.9
# and emissivity = 0.9 in [materials.plate-glass], 0.1 or 0.9 in [materials.fin-aluminium]
```

**5. All designs.** The study meshes and runs everything of
[gallery 509](../gallery/energy.md#finned-tube-gap) and writes report.md;
finished runs are kept, `--only NAME …` takes some of them:

```
python3 examples/studies/finned_tube_gap.py target/finned/study --jobs 4
python3 tools/check/finned_tube_gap.py --study target/finned/study
```

**6. A row with an inlet.** The periodic unit is a place deep in a long
row. For a short one mesh the row (`--units 4 --inlet 0.16 --outlet 0.32`)
and run `finned_tube_gap_row.toml`; each tube has its own wall
`coolant_1`, `coolant_2`, … with its heat flow in the boundary table of the
summary. Estimate first how far the row is from the periodic state: the
air warms up over ṁ c_p / (Q_tube / (T_bulk − T_coolant)) units, all taken
from the periodic run. Here that is about 13 units.

**If it does not start.** A unit that is mostly blocked needs the gentle
start of the steady case: `amg_rebuild = 1`, upwind, a momentum relaxation
of 0.3, then a `[[schedule]]` to second order.

**Limits.** No buoyancy, although it matters in a real gap at 0.1 m/s; a 2D
wake (no eddies along the tube); no condensation; no contact resistance
between tube and profile (add it with
`[interfaces.<name>] contact_resistance`, [recipe 160](#cht-contact)).

<a id="ledger"></a>
## 238. Read the conservation ledger of a run as data, and book a module's rows on it

**When.** You want the balance of a run in a form a script or an agent
reads (which term takes the heat, does an exchange pair cancel), or you
write a module that exchanges mass, momentum or energy with the flow.

**Read it.** After a run, `result.json` → `solves[-1].balance.last.ledger`
lists the accounts (`mass`, `kinetic energy`, with the energy equation
`thermal energy`): `content`, `storage`, `boundary`, `contributions`,
`imbalance`, `relative` and the `terms` with `kind`, `name`, `boundary`,
`pair`. `imbalance` is storage minus the sum of the terms; `relative` is
the imbalance over the scale of the account. A transient run has the same
under `balance.run` for mass and kinetic energy (integrals in kg and J).
`balance.last.pairs` lists the residual of every exchange pair; zero to
the bit means both sides book the same sum.

```
target/release/foehn flow examples/cases/flow/cavity_heated.toml --out output/cavity_heated
python3 -c "import json; l=json.load(open('output/cavity_heated/result.json'))['solves'][-1]['balance']['last']['ledger']; [print(a['quantity'], a['imbalance']) for a in l]"
python3 -m tools.plot.ledger_chart docs/figures/gallery output/cavity_heated
```

**Book rows (module authors).** At every state build an `Account` of the
quantity (`balance::names`: `MASS`, `KINETIC`, `THERMAL`, `MOMENTUM[0..3]`)
with `Term::volume(name, TermKind::Exchange, value).paired(id)` and give it
to `Rates::book`; its terms join the account of the same quantity and
region, otherwise it is an account of its own (give it `region` and
`content`; the storage of a step is the change of the content). Book the
same terms in the same order at every state. The partner of a pair books
the same sum with the opposite sign in its own account.

---

<a id="first-law"></a>
## 387c. Check the energy of a run in first-law form, per region and over the run

**When.** You want one line that says whether the energy of a case adds
up (what came in, went out, was added, worked and stored), and the same
for every fluid and solid of a conjugate case.

**Read it.** Every run with the energy equation logs a block
"Energy balance, first law" for the domain (total energy) and one per
region (thermal energy); a transient run logs the last step (W) and the
run (J). `[log] detail = "summary"` keeps only the totals. The same is in
`result.json` → `solves[-1].balance.first_law` (and `first_law_run`):
`e_in`, `e_out`, `e_source`, `e_work`, `storage`, `balance`, `relative`,
`numerical_dissipation` and the `rows` with `group`, `name`, `boundary`,
`value`; `balance.csv` has the domain's totals per row; `flow.md` the
tables.

```
target/release/foehn flow examples/cases/flow/cht_heated_wall_transient.toml --out output/wall_transient
python3 -c "import json; [print(f['region'], f['unit'], f['balance'], f['relative']) for f in json.load(open('output/wall_transient/result.json'))['solves'][-1]['balance']['first_law_run']]"
python3 -m tools.plot.first_law_chart output/wall_transient output/wall_transient
```

**What the balance holds.** A region closes to round-off in a converged
or transient run. The domain's balance also holds the numerical
dissipation of the kinetic energy (D90), listed below it; `BAL004` warns
when the rest is above `[balance] tolerance_energy` (default 1e-2).
A region is measured against the larger of its own and the domain's
largest term, so an insulating solid that takes a round-off of heat does
not warn. The run of a transient case sums the heat balances of the
`[output] history_every` steps times the time since the previous one: set
`history_every = 1` for the exact integral.

---

<a id="reaction-heat"></a>
## 387d. See how much heat the reactions release, apart from heaters and radiation

**When.** A reacting flow (a flame, a furnace) with heaters or radiation
too, and you want to know which part of the heat came from the chemistry.

**Read it.** The first-law block of the log and the table in `flow.md`
list `reaction heat release` as a row of E_source, next to `heat sources`
(q''' of the case, Φ with `viscous_heating`, dp₀/dt of a closed volume)
and `thermal radiation` (absorbed less emitted in the volume). The same
numbers:

- `result.json` → `solves[-1].balance.first_law[0]`: `e_reaction` and
  `e_radiation`, the parts of `e_source`; per region in the following
  entries;
- `balance.csv`: the columns `E_source_reaction` and `E_source_radiation`
  on each row with a first-law summary;
- `solves[-1].scalars[].energy.reaction` (and `regions[].reaction`): the
  heat release the energy equation took, W.

```
target/release/foehn flow examples/cases/flow/jet_flame_edm_wd2.toml --out output/jet_flame_edm
python3 -c "import json; f=json.load(open('output/jet_flame_edm/result.json'))['solves'][-1]['balance']['first_law'][0]; print(f['e_source'], f['e_reaction'], f['e_radiation'])"
python3 -m tools.plot.first_law_chart output/jet_flame_edm output/jet_flame_edm
```

**Why it differs a little from the chemistry summary.** With
`properties = "mixture"` the row is the standard heat of reaction
−Σ h°_f,i ω_i V, which the sensible enthalpy h_s(T, Y) of the mixture at
the boundaries balances; `solves[-1].scalars[].energy.reaction_energy_rows`
(listed inside the summary) is what the energy rows take, −Σ h_i(T) ω_i V.
That one is close to `solves[-1].chemistry.heat_release`: the steady eddy
dissipation concept and model give the energy rows a heat release linear
in the mass fractions, taken with the current fractions at every refresh,
the chemistry summary at the state of the last renewal. Without the
mixture (`properties = "fluid"`) the row is the energy rows' value.

**The balance closes.** With the h-form of the mixture (recipe 387e)
the piloted jet flame closes to 0.2 % (5.7 % with the temperature form
alone).

---

<a id="mixture-enthalpy"></a>
## 387e. Close the energy balance of a reacting mixture, or get the old temperature form back

**When.** A case with `[species]` (properties `mixture`, the default) and
`[energy]`: a flame, a furnace, mixing of gases at different
temperatures. There is nothing to switch on: the energy equation is
conservative in the sensible enthalpy of the mixture h_s(T, Y), with the
enthalpy of the diffusing species and the standard heat of reaction, and
the first-law block of the log closes (BAL004 stays quiet).

**Steady runs.** The correction starts at outer iteration
`mixture_enthalpy_start` (default 500) and grows to full effect over 100
iterations. Start it later if the first iterations after it swing, and
earlier for a case that starts near its solution (a restart). Run at
least 200 iterations past the start; the balance of the log is that of
the last iteration.

```toml
[energy]
initial = 300.0
density = "variable"
mixture_enthalpy_start = 800   # steady runs only; transient runs correct every step
```

**The old temperature form.** To compare with results made before the
correction (for example the temperatures of an older report):

```
target/release/foehn flow examples/cases/flow/jet_flame_edm_wd2.toml --out output/jet_flame_edm_t --set energy.mixture_enthalpy=false
```

Its first-law balance then misses a few per cent (5.7 % on the jet flame).

**Not yet.** Sprays (`[spray]`) and phase change keep the temperature
form: their mass sources carry an enthalpy that the spray's heat books in
that form. Not on ranks (one rank only, as the variable density of
mixtures).

---

<a id="volume-sources"></a>
## 406h. Put mass, species, heat and momentum into a part of the domain, and book every part of it

**When.** Something adds or removes gas, heat or momentum inside the domain rather than at a boundary: volatiles released over a bed's splash zone, flue gas recirculated into a box, a draw-off, a heater or a cooler with a coolant temperature, a fan or a screen. Every part enters conservatively and is booked in the ledger as a `volume sources` row; `result.json` `sources` reports each source at the final state.

```toml
[[sources]]
name = "flue gas"                 # unique; the ledger and the report use it
box = { lower = [0.3, 0.0, 0.0], upper = [0.5, 0.2, 0.1] }   # or zone = "<mesh zone>"
profile = "1 + 4*y"               # optional weight per cell, an expression of x, y, z (≥ 0)
mass = 0.002                      # kg/s, the total; negative takes gas out at the state of its cells
temperature = 900.0               # K: the sensible enthalpy h_s(T, Y) the mass brings
composition = { mass_fractions = { CO2 = 0.2, H2O = 0.1, O2 = 0.05 } }   # with [species]
velocity = [0.5, 0.0, 0.0]        # m/s: the momentum the mass brings (default: at rest)
scalars = { tracer = 1.0 }        # passive scalars the mass brings (default 0)

[[sources]]
name = "cooler"
box = { lower = [1.3, 0.0, 0.0], upper = [1.5, 0.2, 0.1] }
power = 0.0                       # W
conductance = 1.0                 # W/K, implicit in T ...
ambient = 350.0                   # ... towards this temperature

[[sources]]
name = "fan"
box = { lower = [0.8, 0.0, 0.0], upper = [1.0, 0.2, 0.1] }
force = [0.002, 0.0, 0.0]         # N
drag = 0.001                      # kg/s: −drag · u, implicit
```

`mass`, `power`, `conductance`, `force` and `drag` are totals over the source's cells, shared out by the cell volumes times `profile`; `mass` and `power` may be expressions of t in a transient run (a ramp: `mass = "0.002*min(t/0.5, 1)"`). Mass put in needs its `temperature` (with `[energy]`) and its `composition` (with `[species]`); mass taken out must not have them (SRC002). A box that holds no cell centre is refused (SRC004).

**Next to an inlet.** If the source sits by a turbulent inlet whose gas differs from it (volatiles over an air distributor), the turbulent diffusion carries part of it back out through the inlet: 2.8 % of the volatiles in the furnace of gallery 406h. Stop that with the Danckwerts inlet:

```toml
[boundary.ymin.species]
mass_fractions = { O2 = 0.130044150847 }
convective_only = true            # no diffusion of the species across the inlet

[boundary.ymin.scalar.age]
value = 0.0
convective_only = true            # the same for a passive scalar (BFB-1)
```

**Check it.** The log prints one line per source (cells, volume, mass, enthalpy, chemical enthalpy, heat, force). The mass, species and element accounts carry a `volume sources` row, and the first-law block lists `volume sources` under E_source. A steady mixture case with `[energy]` must run at least 200 iterations past `mixture_enthalpy_start` (default 500) for its first law to close; a small case that converges earlier needs a smaller start (the duct examples use 20).

```
target/release/foehn flow examples/cases/flow/duct_volume_sources.toml --out output/duct_sources
python3 tools/check/volume_sources.py
```

**Not yet.** Ranks, regions, VOF, two-fluid, the all-speed form, the coupled algorithm and a moving mesh refuse `[[sources]]` (SRC003). Mass put in takes the local turbulence.

---

<a id="wall-heat"></a>
## 346. Write the wall heat flux, the heat transfer coefficient and the Nusselt number on the walls

**When.** A case with the energy equation and you want the heat that
crosses each wall face as a field (hot spots, the share of each wall), or
the heat transfer coefficient and the Nusselt number to colour the walls
by.

**With the output.** List them in `[output] derived`; the Nusselt number
needs a reference length:

```toml
[output]
derived = ["wall-heat-flux", "heat-transfer-coefficient", "nusselt-number"]

[output.reference]
length = 1.0      # L_ref of Nu (m)
```

They go to the boundary blocks of `fields.vtkhdf` (zero on boundaries that
are not walls): `wall_heat_flux` and `wall_temperature`,
`heat_transfer_coefficient`, `nusselt_number`.

**After the run.** From a restart file, with the same numbers:

```
target/release/foehn flow examples/cases/flow/plate_heated_laminar.toml --set run.restart_final=true
target/release/foehn post derive examples/cases/flow/plate_heated_laminar.toml \
    --fields wall-heat-flux,heat-transfer-coefficient,nusselt-number
```

A restart file of FoehnCraft 1.2 or older holds no boundary coefficients
of the energy equation; continue the run from it (`foehn flow CASE
--restart latest --set run.restart_final=true`) and derive from the new
file.

**What they mean.** q_w is the heat conducted from the wall into the
fluid, positive where the wall heats the fluid (the sign of `heat_flux` in
`[boundary.<name>.energy]` and of the heat flows in the run summary); with
a turbulence model it is the heat of the thermal wall function. The heat
transfer coefficient is h = q_w/(T_w − T_P), with T_P the temperature of
the wall cell: on a turbulent wall that is the coefficient of the thermal
wall function, on a laminar wall it is k/d_n, which follows from the mesh
(d_n the distance of the cell centre from the wall) and not from the flow.
Nu = h L_ref/k(T_w). For the Nusselt number of a correlation, against a
free stream or a bulk temperature T_ref, take Nu = q_w L/(k (T_w − T_ref))
from `wall_heat_flux`, as [gallery 346](../gallery/energy.md#wall-heat)
does for the flat plate:

```
python3 -m tools.plot.wall_heat wall_heat.png output/plate_heated_laminar
```


<a id="printed-heat-sink"></a>
## 511. Set a heat sink against a measured thermal resistance

**When.** You have a heat sink with a measured thermal resistance
R_th = (T_sink − T_air)/Q over the pressure drop or the fan speed, and you
want to know how well a conjugate run meets it, for example before an
optimisation is trusted. [Gallery 511](../gallery/energy.md#printed-heat-sink)
does it for two printed sinks.

**The mesh.** One conformal mesh of air and metal with a cell zone per
material; the faces between the zones need no name, the solver finds them
(`interface-<region>`). Use the symmetry of the sink: a strip between two
symmetry planes is enough for a regular row of fins. Keep some duct before
and behind the sink (here half the sink length on both sides), so that the
inlet profile can settle and the outlet does not sit in the wakes.

```
pip install gmsh
python3 examples/meshes/printed_heat_sink.py pins
python3 examples/meshes/printed_heat_sink.py optimised
```

**The case.** Air as a fluid region, the metal as a solid region, the heat
as a `heat_flux` on the underside of the base, every other wall adiabatic:

```toml
[regions.air]
kind = "fluid"
zones = ["air"]
[regions.sink]
kind = "solid"
material = "alsi10mg-printed"
zones = ["fins", "base"]

[boundary.inlet]
type = "velocity-inlet"
profile = "parabolic"          # developed between floor and lid
profile_axes = ["z"]
max_velocity = 2.7             # 1.5 times the mean speed
[boundary.base_bottom.energy]
heat_flux = 20000.0            # W/m²

[solver.energy]
preconditioner = "reduction"   # multigrid: metal conducts 5 000 times better than air
tolerance = 1e-6
```

With Jacobi the energy solve of such a case hits its iteration limit in
every outer iteration; the multigrid preconditioner needs about 20
iterations.

**Sweep the speed, compare at the pressure drop.** A rig sets the blower
and measures the pressure drop; the speed is often derived (here from a
pitot tube and an assumed profile). So run a few speeds that span the
measured pressure drops and read the computed curve at the measured
pressure drops:

```
for v in 1.1 1.8 2.6 3.6; do
  target/release/foehn flow examples/cases/flow/cht_printed_heat_sink_pins.toml \
      --out output/pins_$v --set boundary.inlet.max_velocity=$(python3 -c "print(1.5*$v)")
done
for v in 1.7 3.0 4.2 6.4; do
  target/release/foehn flow examples/cases/flow/cht_printed_heat_sink_optimised.toml \
      --out output/optimised_$v --set boundary.inlet.max_velocity=$(python3 -c "print(1.5*$v)")
done
python3 examples/studies/printed_heat_sink/compare.py \
    --pins output/pins_1.1,output/pins_1.8,output/pins_2.6,output/pins_3.6 \
    --optimised output/optimised_1.7,output/optimised_3.0,output/optimised_4.2,output/optimised_6.4 \
    --chart printed_heat_sink_measured.png
```

**Where the numbers are.** The pressure drop is a monitor
(`area_average` of `pressure` on inlet and outlet and an `expression` of
the two). A `[[monitor]]` reads boundaries of the flow mesh only, so the
temperature of the heated face is taken from the result of the run:
`flow.json`, `solves[0].scalars[0].boundaries`, the entry of the boundary,
key `mean` (also its `flux` and `heat_flow`). With constant properties the
thermal resistance does not depend on the heat you put in.

**If a steady run does not settle.** Behind blunt fins the wake can swing
from side to side on a mesh that is fine enough; the residuals then stay
near 10⁻³ and the run ends as not converged. Look at the monitor: here the
pressure drop swung by 1.4 % and the thermal resistance by 0.04 %. Where
the fin row is its own mirror image, cut the mesh through the middle of the
fins (`printed_heat_sink.py pins` does); the half row holds the steady flow
and gives the same thermal resistance to 0.1 %.

**If the geometry is traced from a figure.** State how well the walls are
known and run that tolerance: `printed_heat_sink.py optimised --offset 0.06`
moves every traced fin wall out by 0.06 mm (`-0.06`: in). In narrow passages
the pressure drop follows the gap width to the third power, the thermal
resistance at a given pressure drop changes much less.

**One command for all of it:** `python3 tools/check/printed_heat_sink.py`.

<a id="quickstart-t-junction"></a>
## 528. Take a pipe junction from its STL to a turbulent flow with heat

The [quick start](../quickstart.md) and its
[second part](../quickstart-refine.md) explain every step. In short, with the
files of [examples/quickstart](../../examples/quickstart):

```
kofl mesh t_junction.stl mesh_coarse --patches patches_ready.json --settings mesh_coarse.json
foehn flow t_junction.toml --check
foehn flow t_junction.toml --out run_coarse
kofl mesh t_junction.stl mesh_fine --patches patches_ready.json --settings mesh_fine.json
foehn flow t_junction.toml --set 'mesh.file="mesh_fine/foehncraft.vtkhdf"' --out run_fine
python3 compare.py run_coarse run_fine
```

To use it for a junction of your own:

- **Names.** The `[boundary.<name>]` tables take the patch names of the mesh.
- **First layer.** With wall functions keep the mean y⁺ at 30 or more
  (`layers.first_height` of the mesh settings), and keep that height when
  you refine the inside. A height with y⁺ near 13 put this pipe into the
  buffer layer, where the wall friction is about 15 % off.
- **Start.** `[initial] potential_flow = true` and `solver.amg_rebuild = 1`.
  With the default of 10 the finer mesh diverged in iteration 10
  ([pitfalls](../pitfalls.md#periodic-unit-bodies)).
- **Blocks.** On the block mesh of KoflCraft SIMPLEC did not converge in
  1 000 iterations: the residuals fell ever more slowly while the jet behind
  the branch still moved. `--set solver.algorithm=coupled` converged in 198.
- **Refine locally.** `refine.py RUN SETTINGS NEW_SETTINGS --by
  pressure-gradient` (or `turbulence-intensity`) turns a finished run into
  size boxes for KoflCraft; `judge.py` measures the runs against one on a
  fine mesh. Refine where you read the answer: the cells help there and
  nowhere else.
- **Refine the blocks.** `[mesh.refine]` splits the hexahedra where a finished
  run asks for it ([recipe 557](meshes.md#refine-by-result)).
- **Check.** Work out the mixing temperature from the inlets and compare it
  with the monitor `t_outlet`.

Results and pictures: [gallery 528](../gallery/energy.md#quickstart-t-junction).
