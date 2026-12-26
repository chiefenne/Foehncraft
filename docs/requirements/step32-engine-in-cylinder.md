# Step 32: engine in-cylinder flow with piston and valves

Maintainer request 2026-12-04: the in-cylinder flow of a piston engine,
with a piston and valves that move independently and valves that close.
The mesher parts are built in KoflCraft, the solver parts here. Ids taken
by this page: L55, D404 to D413. The decisions were taken on cards of the
engine assessment of 2026-12-04 (kept in the project files, not in this
repository).

## 1. The method: an epoch mesh (D404)

The cycle is cut into **epochs**, ranges of crank angle. Inside an epoch
the mesh is body-fitted and its topology is fixed; every node follows the
bodies by fixed weights,

    x(θ) = x₀ + Σ_b w_b · (s_b(θ) − s_b(θ_rest)) · a_b

with the scalar law s_b of body b (crank-slider, lift table) and its axis
a_b. The swept volumes of stage MS0 (D91) then keep the space conservation
law exact. Where the mesh would get too bad, the mesher ends the epoch; at
the **event** the fields go to the mesh of the next epoch by a
conservative transfer (overlap volumes and centroids from the mesher) and
a repair of the face fluxes. A closed valve is an epoch without gap cells.
The motion is prescribed and periodic, so the whole cycle is computed
before the run.

## 2. Mesher and solver meet in files (D405)

KoflCraft writes a **motion bundle** (format `koflcraft.motion-bundle`,
owned by KoflCraft; this solver reads versions 0.2 to 0.4 and refuses
others; the seals and regions of closing valves belong to 0.4, section 4c):

| File | Content |
|---|---|
| `motion.json` | bodies with motion laws, axes and check values; the four patch lists (body, body sliding, sliding, fixed); epochs with `start`, `end` and the certified range `valid_from`, `valid_to`; events; the quality certificate per epoch and angle; expected domain volumes; BLAKE3 digests |
| `epoch_<k>.vtkhdf` | the mesh of epoch k at its rest angle with `PointData/weight_<body>` |
| `transfer_<k>.h5` | overlap volumes and centroids of event k (format `koflcraft.motion-transfer`, 0.3 in a bundle of 0.3 or 0.4; read from stage EN1 on, section 4b) |

No mesher call happens during a run. Both sides have tools with structured
input and output (D77, D196): `motion.build` and `motion.check` in
KoflCraft, `motion.replay` and `motion.example` here.

## 3. Stages

Solver (this repository):

| Stage | Content | State |
|---|---|---|
| EN0 | Bundle reader; node motion by weights; geometry on the device; `motion.replay`; refresh of the solver's operators in place, measured against the rebuild | reader, motion, replay and example built (section 4); the refresh in place is open |
| EN1 | Event: transfer of all fields and old time levels, limiter, flux repair, ledger rows of the event, restart across events, ranks | built for layer events of one fluid (section 4b); open points in section 6 |
| EN2 | Closure and opening as epochs: regions split and joined, p₀ per closed region | built for prescribed valves on one rank (section 4c); open points in section 6 |
| EN3 | Engine frame: crank angle as time axis in outputs, `engine.estimate`, `engine.report`, cycle statistics | built (section 4d); open points in section 6 |
| Events in the all-speed form | The conserved total energy across an event, a blow-down through an opening valve; needed before EN7 | built for one ideal gas (section 4e) |
| EN4 | Validation on low-speed cases with exact results and published measurements | implemented (section 4f): V4 with an open deviation in the late intake, V5 |
| EN5 | GPU parity (bitwise against the CPU) and timing per step and per event; ranks | not started |
| EN6 | All-speed compressible pressure-based solver (D407, L10) | own plan |
| EN7 | Motored engine with gas exchange on the own pent-roof engine (D409, D410) | not sized |
| EN8 | Sprays, species, reacting flows, wall heat transfer models and wall film on the epoch mesh | not sized |
| EN9 | Optional: valve sleeves by sliding interfaces | not sized |

Mesher (KoflCraft): KE0 bundle format and writer with generated test
geometries; KE1 overlap operator between polyhedral meshes; KE2 node
weights, quality guard and epoch planner; KE3 zone templates (D411); KE5
the own pent-roof engine from scripted CAD (D410, D412); KE4 (flat head)
and KE6 (moving Voronoi core, D406) are off the path.

## 4. What stage EN0 built

- **Reader** (`foehncraft_flow::bundle`): format 0.2 with every rule of the
  contract: version, motion laws (crank-slider, harmonic, tables with
  linear, periodic cubic and monotone cubic interpolation) against their
  check values to 10⁻¹² of the largest displacement, the four patch lists,
  epochs without gaps over one period, events, the certificate against its
  own limits, digests, weights (0 to 1, exactly 1 on a body patch, 0 on a
  fixed one). Refused with MOV005 or MOV006; `knots`, seals and regions
  are refused, not ignored, and so are numbers the replay could not
  compare (a certificate row or an expected volume outside the certified
  range of its epoch, rows for an epoch the bundle does not have, a
  certified range that reaches more than one period beyond its epoch, a
  stored mesh whose angle `rest` lies outside that range): the rules the
  format page lists under "Made exact within 0.2".
  The two laws that decide what is exactly zero are evaluated in the
  mesher's order (format page, section 5, "Rounding"): the crank-slider
  law is exactly 0 at the top dead centre, and a monotone-cubic table is
  evaluated from the nearer knot, so a lift of exactly 0 stays exactly 0
  (needed from stage EN2 on, where it decides whether a valve is closed).
  About 2100 damaged index files of the broken-input corpus end in a code.
- **Motion device** (`foehncraft_flow::motion_device`): node positions,
  face areas and centroids, cell volumes and centroids and swept volumes
  from one set of kernel bodies (`foehncraft_kernels::motion`, D31): CPU
  threads, and entries for CUDA and HIP. On the CPU the device gives the
  bits of the host's reference geometry on hexahedra, tetrahedra,
  polyhedra and mixed cells.
- **Run** (`[mesh_motion] bundle`, `[engine] speed`, `start_angle`): the
  case starts on the mesh of the epoch of the start angle; walls of a body
  move with the analytic velocity of its law, sliding walls keep the
  velocity of the case; restart and ranks as in stage MS0. In stage EN0 a
  run used one epoch and stopped with MOV007 at its end; since stage EN1
  it goes on through the events (section 4b).
- **Replay** (`motion.replay`): 12 checks per bundle in stage EN0, 13
  since stage EN1 (the recipe lists them), `replay.json`, `replay.csv`,
  VTKHDF frames. All five test bundles
  of KoflCraft's stage KE0 pass; the solver finds the mesher's certificate
  numbers to 10⁻¹³.
- **Example** (`motion.example`): a box chamber with a piston on a crank,
  as a fixture that needs no mesher.

Evidence and gaps: `engine.motion-bundle` in
[features.toml](../verification/features.toml); gallery and recipe
`engine-motion-bundle`.

## 4b. What stage EN1 built: the hand-over at an event

At an event the run leaves the mesh of one epoch and enters the mesh of
the next one, at the same crank angle and in the same domain. A run is now
a chain of segments, one per epoch mesh; `[time] end_time` and `steps`
count over the whole chain, and the outputs (`history.csv`, `result.json`,
frames, the restart file) are those of one run.

- **Transfer file** (`bundle::Transfer`, format `koflcraft.motion-transfer`
  0.2): identity cells, and for every other new cell its row of old cells
  with overlap volumes and centroids. Before the run every event that the
  run can reach is held against the two meshes at the angle of the event
  (rows, columns, first moments, identity cells; bound
  `certificate.limits.closure`, 10⁻¹⁰ without one). A file that is
  missing, damaged or does not close ends in **MOV009**; 13 damaged files
  of the broken-input corpus end in that code.
- **Fields** (`foehncraft_flow::handover`): every conserved density (ρ, ρu,
  ρφ of scalars, species and turbulence variables) goes to a new cell as

      w_j = Σ_i V_ij · ( w_i + ψ_i ∇w_i · (c_ij − x_i) ) / Σ_i V_ij

  with the least-squares gradient of the old cell and the limiter ψ of
  Barth & Jespersen (1989). Conservative to round-off whatever the limiter
  does; a linear field arrives exactly; no new extremum. With a variable
  density the quantities go per unit mass and the temperature by its
  product ρT, so that the new temperatures and densities satisfy the
  equation of state and the thermodynamic pressure p₀ of a closed volume
  does not jump. An identity cell copies its values bit for bit.
- **Old time levels**: the level n−1 goes over with the volumes both
  meshes had then (the epochs of a bundle overlap in crank angle for
  this). The transfer file holds the overlaps at the angle of the event
  only; those of the level before are V′_ij = a_i V_ij b_j with the
  factors that give both meshes their volumes of that level (iterative
  proportional fitting). The time scheme of second order goes on without
  a first-order step. Where the level before does not exist on the new
  mesh, the next step is a first step and the record of the event says so
  (`levels = 1`).
- **Flux repair**: face fluxes cannot be transferred. A face between two
  identity cells keeps its flux; every other face starts from the
  interpolated velocity. One pressure correction then gives every new
  cell the net outflow its old cells had (on a deforming mesh that is not
  zero: it balances the change of the cell's mass), and every boundary the
  flow it had. An event between two equal meshes therefore changes no
  flux (measured 3·10⁻²⁰ kg/s). The cell velocities stay as transferred.
- **Record**: a row per event in `events.csv` and under `mesh_motion.events`
  of `result.json`: cells, rows and overlaps, the four closure measures,
  the time levels handed over, cells the limiter cut, faces that kept
  their flux, volume, mass, momentum, kinetic energy, Σ ρφV of every
  scalar and p₀ before and after, the continuity defect before and after
  the repair with its iterations. The log has two lines per event. The
  change of the kinetic energy at an event is booked as numerical
  dissipation in the energy ledger (D90).
- **Restart across events**: a restart file names the epoch its state is
  on (attribute `motion_epoch`), and the final restart file of a run on a
  deforming mesh now holds the node positions (it did not; a restart from
  it started from the rest mesh). The state of a variable density (ρ of
  the two levels, p₀, the start mass) is in the file, so a time-dependent
  run with a variable density can be restarted (stage 7c refused it,
  ENE006; a steady one is still refused). A run restarted in an epoch
  passes the next event like the straight run: with the same sequence of
  time steps the two agree to 9·10⁻¹⁶.
- **Ranks**: every rank reads the bundle and carries out the transfer on
  the whole mesh in the same order of operations; the flux repair runs on
  the parts. Two ranks give the fields of one rank. Found on the way: the
  wall pressure rows of the fix of 2026-12-04 were decided per rank, so a
  run with a piston on one rank only stopped at its start; the decision
  is now the same on every rank.
- **Replay** check 13 `transfer_closure`: the transfer files against the
  meshes at the angle of their events; an event whose file is missing is
  a note of the replay (a bundle of one-epoch use stays valid) and
  MOV009 in a run.
- **Example** (`motion.example --layers 4,7,12 --keep 2 --period 360`):
  the piston box with layer events, that is, bands of the chamber height
  with their own number of cell layers, with exact transfer files; `--ramp`
  moves the piston at constant speed between the dead centres. Committed
  as `examples/bundles/piston_box_layers` (five epochs, events at
  71.7°, 112.0°, 248.0°, 288.3° and at 360° between two equal meshes).
- **Books.** The energy ledger starts the step after an event, and the
  first step after a restart from a file on any deforming mesh, from
  walls that are tight: a loaded state has the flux of its moving walls
  but not the grid flux of the step that ended, and the ledger took the
  piston flux for a flow through the piston in that one step (found in
  this stage; the fields were not affected).
- **Check command**: `python3 tools/check/engine_epoch_handover.py` builds,
  runs the tests of the stage, the replay, the case, its twin on one mesh
  and the picture, and prints one PASS or FAIL line per step.
- **Refused before the run** (MOV007), when the run reaches an event:
  field statistics, a volume-of-fluid interface, a two-fluid model,
  chemistry in the cells, fog and the time-saving loops of the energy
  equation; and, as in stage MS0, sprays, solid regions and periodic
  boundaries on a deforming mesh. End the run at the event, or run
  without them.

Checks (tests `engine_bundle::` and `handover::`, case
`engine_piston_layer_events`):

| Check | Result |
|---|---|
| V1 uniform stream through two layer events (piston at constant speed, open head) | u stays −3.44 m/s to 6·10⁻¹⁴, pressure below 10⁻¹¹ Pa, kinetic energy unchanged, continuity defect before the repair 5·10⁻¹⁷ kg/s at a through-flow of 0.061 kg/s; the same on two ranks |
| V2 there and back between 8, 16, 32 and 12, 24, 48 layers | conservative to round-off; error 1.3·10⁻³, 2.5·10⁻⁴, 4.7·10⁻⁵ (second order); loss of Σu² 4.1·10⁻⁵, 3.2·10⁻⁶, 2.2·10⁻⁷ (a factor of 13 to 14 per halving) |
| V3 closed compression by ten and back, five events | mass and p₀ unchanged to 2·10⁻¹⁶ at every event; p₀ at the top dead centre 0.103 % below the isentrope (one epoch: 0.105 %), at the end 3.4·10⁻⁵ above the start (one epoch: 3.2·10⁻⁵) |
| Kinetic energy at the layer events of V3 | −0.28 % and −0.75 % where the mesh gets coarser, +0.76 % and +0.28 % where it gets finer (the reconstruction resolves what the coarse cells held as a slope), 2·10⁻¹⁶ between equal meshes |
| A warm core (30 K above 300 K) through the five events on a finer bundle (28, 18, 12 layers) | the same range before and after an event (9.5 % above the gas around it); after the revolution 7.0 % against 9.0 % on one mesh of 28 layers: the loss is that of the coarser meshes near the top dead centre |
| KoflCraft's bundle `cylinder-layers` (closed, ten events) | mass and p₀ to 7·10⁻¹⁶ per event, p₀ at the top dead centre 0.101 % below the isentrope, no warning |
| KoflCraft's bundle `valve-layers` (air at 2 m/s through a valve lifting 1 to 8 mm, six events, 3136 identity cells) | mass and momentum unchanged at every event, both time levels handed over, continuity defect from 10⁻⁵ to below 10⁻¹⁵ kg/s, kinetic energy +0.5 % to −1.0 % |

Evidence and gaps: `engine.epoch-handover` in
[features.toml](../verification/features.toml); gallery and recipe
`engine-epoch-handover`.

## 4c. What stage EN2 built: valves that close

A valve rests at the smallest lift of its law, and the mesh of the epoch in
which it is closed is **cut along the seat line**: the faces between the
cells of the last gap on that line become the two wall patches of a
**seal**, with nodes of their own on each side. Nothing can flow through a
face that is not there, so a closed valve does not leak, by construction
and not by a small number.

**Detail against D404.** D404 and the assessment say "a closed valve is an
epoch without gap cells". Here the cells of the last gap stay in the mesh,
each with the side of the seal it is on. The event then moves no gas: every
cell is the same cell before and after, and mass, momentum and kinetic
energy are unchanged to the last digits. The price is the volume of the gap
at the smallest lift, which stays in the domain. A mesher that prefers to
take the gap cells out can still do so: the transfer file of the event then
has the overlaps of the cells that take over their volume, as at a layer
event.

- **Format 0.4** of the bundle: `seals` (name, body, patches), `regions`
  (name, one patch that lies in it alone), `closed_seals` of an epoch, and
  at an event `seals_closed`, `seals_opened`, `regions_split`,
  `regions_joined`. The patches of a seal are on the meshes of the epochs
  that name it closed and on no other. What an event says is held against
  its two epochs (MOV005) and against the connectivity of their meshes
  (MOV015); format 0.3, the transfer of polyhedral meshes with negative
  sub-volumes, is read too.
- **Regions** (`foehncraft_flow::seals`): the connected parts of the mesh of
  an epoch. A region with an inlet or an outlet is open and stands at the
  operating pressure. A region without one is closed: it has a mass of its
  own and the thermodynamic pressure p₀ that this mass has in its volume
  (`p0_<region>` in `history.csv`). The pressure equation of a closed region
  has its own reference level.
- **Closing.** The regions start with the p₀ of the region they were.
- **Opening.** The low-Mach form has one p₀ per region, so regions of
  different p₀ equalise within the event: every cell keeps its mass and its
  density and takes the temperature T·p₀ⁿᵉʷ/p₀. Two closed regions keep
  their internal energy, p₀ⁿᵉʷ = Σ p₀V / ΣV; a region that opens to an
  ambient takes the operating pressure. A blow-down is a compressible flow:
  a difference above `[engine] max_pressure_jump` (0.1) stops the run with
  **MOV016**. The all-speed form has no such limit (section 4e).
- **Time.** At an event with a seal the walls are not those of the level
  before; one time level goes over and the next step is of first order.
- **Constant density.** A closed region cannot change its volume (MOV004,
  asked per region); a valve in a channel or a port can close.
- **Books.** The mass ledger of a constant density has its storage row
  ρ dV/dt on a deforming mesh (open since stage EN1), and the storage of a
  variable density on a deforming mesh takes the weights of the time
  scheme.
- **Fixtures** (`motion.example`, `--valve`): a flat chamber with a port, a
  plate valve and a piston, or the same valve in a channel; committed as
  `examples/bundles/piston_valve` and `examples/bundles/channel_valve`.
  `"seals": false` leaves the gap open, for the comparison.
- **Replay**: check 14, `seal_regions`.
- **Refused** (MOV015): a side of a seal without a wall condition, a region
  that has an inlet and no pressure boundary while the valve is closed, and
  more than one rank.

Checks (tests `engine_bundle::`, `seals::`; cases `engine_valve_cycle`,
`engine_valve_channel`; check command
`python3 tools/check/engine_valve_closure.py`):

| Check | Result |
|---|---|
| V5b a valve closes in a channel with a pressure difference from end to end and opens again (constant density) | while it is closed at most 5·10⁻¹⁹ kg/s pass, against 7.3·10⁻⁵ kg/s with the valve open; what enters leaves to 2·10⁻¹⁸ kg/s; mass, volume and kinetic energy unchanged at both events; the flow comes back |
| The same with the gap left open at 0.5 mm | 1.48·10⁻⁷ kg/s pass, 0.95 of the film flow 2 h³ Δp b/(12 μ L) of lubrication theory |
| A cylinder with one valve over a cycle (1200 rev/min, 1° per step), closed from 200° to 540° | the mass of the cylinder is constant to 2·10⁻¹⁶ while the valve is closed; p₀ at most 0.028 % off the isentrope of its volume, 15.42 bar at the top dead centre; the port stays at the ambient |
| The opening at 540° | the cylinder is 2.7 % below the ambient; equalised in the event, mass unchanged |
| The same with the gap left open | no compression in the low-Mach form: a quarter of the gas is left at the top dead centre |
| KoflCraft's bundle `valve-closing` (a round valve in a pipe, nine meshes, closed from 570° to 330°, constant density, 0.3 Pa across it; run by hand 2026-12-26) | the replay passes its 14 checks; while the valve is closed at most 5·10⁻¹⁸ kg/s pass, against 1.5·10⁻⁴ kg/s with it open, through seven further mesh changes |
| Restart from a file written while the valve is closed | the same p₀ at the opening to 10⁻¹¹ and the same mass at the end |
| Two closed regions that join (unit test) | Σ p₀V and the mass kept |

Evidence and gaps: `engine.valve-closure` in
[features.toml](../verification/features.toml); gallery and recipe
593.

## 4d. What stage EN3 built: the engine frame

An engine run is planned, read and compared in degrees of crank angle, not
in seconds. EN3 puts the angle into the case file, into the outputs and into
two commands.

- **Case keys in degrees.** `[engine] cycles` or `end_angle`, `step_angle`,
  `fields_angles` (in every cycle) and `fields_angle_interval` stand for
  `time.end_time`, `time.time_step` and `output.fields_times`. They are
  turned into these when the case is read, so the solver has one time axis;
  a case that says both and means different things is refused (ENG001).
  `cycle` (720) is the length of the cycle in degrees.
- **Crank angle in the outputs.** Every table of the run whose rows start
  with the step and the time has the column `crank_angle` after them; the
  field files have it as an attribute and `run.jsonl` in its rows of the
  steps.
- **The cylinder.** `[engine.cylinder]` (`origin`, `axis`, `bore`,
  `tumble_axis`, `region`) says which gas is in the cylinder and gives
  `engine.csv`: volume, pressure, mass, temperature, kinetic energy, swirl,
  tumble and cross tumble. While the valves are closed the cylinder is the
  region of the bundle, exactly; while a valve is open it is the cells
  beyond the head plane. The two sets differ by the cells of the valve gap,
  so the volume and the mass step by that much at an event.
- **Swirl and tumble ratio** are the angular velocity of the solid body with
  the same angular momentum over that of the crank (Heywood 1988, section
  8.3); swirl about the cylinder axis, tumble about the centre of mass of
  the gas.
- **`foehn engine estimate`** (`engine.estimate`) says before a run what it
  costs: the steps on every epoch mesh, the memory, and the wall time from
  the measured speed of an earlier run. It also asks whether the low-Mach
  form fits: the gas that fills the swept volume passes the curtain of the
  valve, and the mean Mach number there gives a warning above 0.3 and an
  error at 1 (ENG002).
- **`foehn engine report`** (`engine.report`) turns `engine.csv` into the
  numbers of the cycles: indicated work ∮ p dV and mean effective pressure,
  work per stroke, peak pressure, the masses that enter and leave, swirl
  and tumble at the top dead centre; for every closed period the trapped
  mass and the polytropic exponents of compression and expansion; the
  statistics over the complete cycles (mean, standard deviation, coefficient
  of variation, 95 % confidence interval by Student's t) and the difference
  of the last two cycles, which says whether the run has run in.
  `--from-cycle N` leaves the first cycles out.
- **Phase averages.** The field files of the same crank angle lie on the
  same mesh in every cycle, because the bundle repeats. Mean and root mean
  square deviation are therefore exact per cell, and nothing is moved
  between meshes.
- **Found on the way.** `monitors.csv` lost the rows still in its buffer at
  an event when `monitors` were not written at every step; it is now flushed
  there like the other tables.

Checks (tests `engine_cycle::`, `engine_report::`; case
`engine_crank_cycles`; check command
`python3 tools/check/engine_crank_angle.py`):

| Check | Measured |
|---|---|
| Solid rotation: swirl and tumble ratio against Ω·e/ω | round-off |
| Closed revolution on one mesh: exponents of compression and expansion, trapped mass | within 10⁻³ of γ; 10⁻¹³ |
| Two cycles with a valve (774 cells): exponents of the closed cylinder | 1.3997 and 1.3997, exact 1.3998 |
| The same: trapped mass; pressure of the two cycles against each other | 4·10⁻¹⁶; 0.01 % of its range |
| Work of the cycle against the sum over the rows of `engine.csv` | below 10⁻⁶ |
| Phase averages against means and deviations by hand | equal |
| Estimate at 600 and 6000 rev/min: Mach number in the valve gap | 0.158, accepted; 1.575, refused |
| Closed cylinder after a valve closed against a pressure difference of 4 kPa | on p₀, nothing left on top |

Evidence and gaps: `engine.crank-angle` in
[features.toml](../verification/features.toml); gallery and recipe
606.

## 4e. Events in the all-speed form: layers and blow-down

Until here a bundle of several epochs ran with the low-Mach form only
(`density = "variable"` or a constant density). The gas exchange of an
engine is compressible: the exhaust valve opens at several bar and the gap
is choked. With `density = "compressible"` (step 33) the run now passes the
events too.

- **What is conserved.** Mass, momentum and the **total energy**
  ρ (e + ½|u|²) of every event, with e the internal energy of the gas. The
  mean pressure of the overlaps carries the internal energy of a gas with a
  constant specific heat; what a specific heat that depends on the
  temperature adds, and the kinetic energy that the averaging of the
  momentum takes, go into the temperature. So nothing is lost, and with a
  constant specific heat a uniform pressure stays uniform: the event makes
  no sound of its own. Pressure,
  density and temperature of a new cell satisfy the equation of state.
- **Both time levels** go over this way, so a layer event keeps the second
  order in time.
- **Closed regions need no treatment.** The pressure of a gas follows from
  its own mass and energy in every cell, so there is no p₀ per region, no
  equalising at an opening and no limit of the pressure difference
  (MOV016 is a message of the low-Mach form). At the opening of a valve
  every cell is the same before and after; the flow starts in the next time
  step.
- **Books.** `events.csv` has the columns `total_energy_before` and
  `total_energy_after`.
- **Refused before the run** (MOV007): the explicit method, species and
  real gases (a cubic equation of state) across an event.
- **Settings of a blow-down.** The jets are supersonic: `flux = "hybrid"`
  with a limiter. A step of 0.1° at 1200 rev/min takes about 22 outer
  iterations, and at most 40 were allowed; with a limit of 20 the mass
  balance of the run does not close to 10⁻⁵.

Checks (tests `engine_bundle::`, `handover::`; cases
`engine_valve_blowdown`, `engine_piston_layer_events` with
`density = "compressible"`; check command
`python3 tools/check/engine_blowdown.py`):

| Check | Result |
|---|---|
| V1 for a gas: a uniform stream through two layer events, on one and on two ranks | pressure to 10⁻¹¹ Pa; two ranks give the bits of one |
| V3 for a gas: a closed cylinder compressed by ten and expanded again, five layer events | mass and total energy of every event to 10⁻¹⁵; at most 0.05 % off the isentrope of the volume, 25.43 bar at the top |
| A cylinder at 5 bar and 900 K blows down through the opening valve at 1200 rev/min | mass to 10⁻¹⁶ and total energy unchanged at the opening; from 4.96 to 1.63 bar within 80°, the gas left at most 0.32 % off its isentrope |
| The flow through the valve in the same run | 0.72 to 0.83 of the ideal choked flow through the open gap |
| Restart between two events | the fields of the run without a stop, to round-off |

Evidence and gaps: `engine.all-speed-events` in
[features.toml](../verification/features.toml); gallery and recipe
@@PR2@@.

## 4f. Stage EN4: against measurements

The stages before are held against exact results: a uniform stream, the
isentrope, a solid rotation. Stage EN4 runs two published experiments on
the epoch mesh with layer events and holds the flow itself against what was
measured. Both are slow flows (below 10 m/s), so the low-Mach form serves
the closed one and a constant density the open one.

| Case | Experiment | What is compared |
|---|---|---|
| V4 | Square compression machine of Borée, Maurel & Bazile, Phys. Fluids 14 (2002) 2543 (ERCOFTAC knowledge base, UFR 4-13): a flat jet fills a chamber of 100 mm × 100 mm at 206 rev/min and rolls up into one tumbling vortex, a gate closes, the piston compresses the vortex by four until it breaks down | centre of the vortex in the middle plane at ten positions of the piston |
| V5 | Cylinder with a fixed open valve of Morse, Whitelaw & Yianneskis, J. Fluids Eng. 101 (1979) 208, with the dimensions given by Verzicco et al., Center for Turbulence Research, Proc. Summer Program 1998, p. 171: 75 mm bore, 60 mm stroke, 200 rev/min | mean and fluctuation of the axial velocity over the radius at three depths, 36° and 144° after the top |

- **Meshes.** `foehn motion example` writes both chambers (`--gate`,
  `--fixed-valve`): layers of cells follow the piston, and their number
  changes five times in a revolution. The bundles are too large for the
  repository; the case files name the command.
- **Turbulence.** Large-eddy simulation with the σ model, which gives no
  eddy viscosity in pure rotation: the vortex of V4 must not be damped by
  the model. The k-ε model is reported to miss the breakdown of this vortex
  (UFR 4-13).
- **What the machine does and the run does not (V4).** The gate of the
  machine slides across between about 155° and 205°, in the run it is there
  or not there at 180°; the machine leaks about a tenth of its mass during
  the compression.
- **The vortex centre** is the point about which the gas of the averaged
  field turns (zero velocity), which is how the measured centres were read
  off the published velocity fields, to about 3 mm. The extremum of Γ₁
  (Graftieaux, Michard & Grosjean 2001) gives the same distances within
  3 mm.
- **Averages, not cycles.** The measurements are averages over many cycles.
  Single cycles of V4 scatter by 4 to 20 mm: the first one computed was 1 to
  5 mm off at three positions of the compression, the next one 14 to 21 mm at
  the same ones. The first cycle starts from still gas and is left out; for
  V5 it is wrong in kind (the jet bends to the axis instead of following the
  wall).

**V4, result.** Average of five cycles on 4884 to 9724 cells: the centre lies
2, 8, 15, 5 and 23 mm from the measured one in the intake and 13, 7, 14, 7 and
11 mm in the compression, in a chamber of 100 mm. Jet, vortex and breakdown
are those of the measurement. **Open deviation:** at 60 mm in the intake and at
the bottom the vortex lies too high in every cycle; at 60 mm the distance is
13, 15 and 14 mm with 2, 4 and 8 cells across the jet, so the cells are not the
reason. At the bottom the sliding gate is one; the other is not known.

**V5, result.** Average of three cycles on 35 856 to 57 936 cells, over the mean piston
speed (jet 8.7 to 9.7): the mean velocity is 0.7, 0.8 and 0.3 off at 36° and
0.8, 1.0 and 2.7 at 144°, 10, 20 and 30 mm below the head, the fluctuation
0.3, 0.6 and 0.1 and 0.9, 0.8 and 1.1. The jet follows the wall at
144° as measured.

## 5. Walls and what lives on them

Maintainer requirement 2026-12-04: a wall and its mesh are two things.
The flow sees the velocity of the wall, never the velocity of the nodes
on it.

| Patch list of the bundle | Engine part | Velocity of the wall | Nodes |
|---|---|---|---|
| `patches` of a body | piston crown, valve head | of the body, from its motion law | move with the body |
| `sliding_patches` of a body | valve stem | of the body | slide along the wall |
| `sliding_patches` | liner | at rest (the wall velocity of the case) | slide along the wall |
| `fixed_patches` | head, ports | at rest | at rest |

**Built in stage EN0.** No-slip, wall functions, wall shear and heat
transfer take the velocity of the wall (`motion::Grid::wall_velocities`).
Its normal part is the grid velocity Ḟ_f/|S_f|, so that a wall is
mass-tight with the swept volumes; a face that slides in its wall sweeps
no volume. Test `walls_keep_their_velocity_while_the_mesh_slides`: on the
example bundle the side walls stay at rest while their nodes slide, the
piston has the velocity of its nodes and the head is at rest.

**Required of everything that lives on a wall**: the wall film of D123,
D124 and D190 first, and wall temperatures of thin walls and solids,
deposits (stage EN8; nothing of it is built).

1. A wall quantity belongs to the wall, not to the faces. Along the wall
   the faces move against it with u_nodes − u_wall: zero on a piston crown
   and a valve head, the node velocity on the liner, the node velocity
   less the valve's on a stem.
2. A film on the liner stays where it is while the faces slide under it.
   Gravity, the gas shear and its own pressure move it, the mesh does
   not. A film on a piston or a valve rides with the body.
3. In the frame of a moving wall a film feels gravity less the
   acceleration of the wall, g − a_w, with the a_w of the wall pressure
   (section 6). On the liner that is gravity alone. (Added by the
   implementation, to be confirmed by the maintainer at the film stage.)
4. The film equation on moving faces is written like the space
   conservation law of the cells: the face areas change and the edges of
   a face sweep area. Checks with the film stage: a film at rest on the
   liner keeps its height in space and its mass to round-off while the
   faces slide; a film on the piston keeps its height per face.
5. Where a sliding wall meets a body (the piston rim on the liner), wall
   surface enters and leaves the domain. What happens to the film on the
   covered strip is a maintainer decision at the film stage.
6. At an event the wall quantities go to the faces of the next epoch by a
   conservative hand-over of their own. The bundle format reserves
   `/faces` of the transfer file for it (a later format version). Stage
   EN1 hands over cell quantities only and reads no `/faces`.

## 6. Open after EN0 to EN3

- **Pressure at an accelerating wall (defect of stage MS0): fixed
  2026-12-04** on the maintainer's go. The least-squares pressure gradient
  of a wall cell took a zero normal gradient of the pressure at the wall;
  at a wall with the normal acceleration a_w·n the momentum equation gives
  ∂p/∂n = −ρ a_w·n. The row of the wall face now has this value (through
  the balanced-force arrays of D154), and so has the pressure on the face
  for the forces and the energy book. On the piston box the gas velocity
  in the cell layer at the piston is 0.9995 of the exact one (before
  0.525); p₀, mass and density are as before. Walls at rest, the sliding
  liner among them, get no row. Open: volume-of-fluid and two-fluid cases
  keep the zero row (their pressure force is built another way, D293 and
  D352), and a wall that
  turns in its own surface (centripetal acceleration of the fluid at a
  curved wall) is not covered.
- **Refresh in place.** The solver's operators are built again in every
  step (an algebraic multigrid setup per step). Refreshing coefficients on
  a fixed pattern on the device, and the multigrid on a fixed hierarchy,
  is measured against the rebuild; this is solver-speed work and needs the
  maintainer's go.
- **GPU run** of the motion device (`foehn motion replay DIR --backend
  cuda --check-host`), on the maintainer's GPU.
- **Mass ledger of a constant density on a domain that changes its
  volume**: fixed with stage EN2 (section 4c).
- **Valves on several ranks**: the pressure of each closed region is not
  solved across ranks; refused (MOV015).
- **Blow-down**: built with the all-speed form for one ideal gas (section
  4e). Species, real gases, the explicit method and turbulence with it
  are open, and so is a measured blow-down through a moving mesh with
  events.
- **Closing valve in the mesher**: KoflCraft writes one for its generated
  valve in a pipe (KoflCraft 307, first part of its stage KE3); the valves
  of an engine cylinder follow with its zone templates.
- **Cylinder and port while a valve is open** are one connected mesh; the
  cylinder is then the cells beyond the head plane (section 4d). A head
  that is no plane (a pent roof) needs a surface that the mesher names
  (with KE3's templates and stage EN7).
- **Estimate of the flow through a valve** is quasi-steady and knows no
  pressure waves and no discharge coefficient; it warns, it does not
  predict (section 4d).
- **Kinetic energy at an event** is not conserved by a transfer of the
  momentum: it falls where the mesh gets coarser and the resolved part
  rises where it gets finer (numbers in section 4b). It is booked, not
  repaired. The case `engine_piston_layer_events` ends with BAL003 (the
  kinetic energy book of the closed revolution off by 9 % of its largest
  term, 3 % on one mesh; the net work is almost zero and both fall with
  the time step). In the all-speed form the difference goes into the internal
  energy (section 4e).
- **Level before on the new mesh** rests on fitted overlaps (section 4b),
  exact where the cells of a column stretch evenly (layer events) and an
  approximation of second order elsewhere; to be measured on KoflCraft's
  polyhedral transfers (its stage KE1).
- **Whole mesh on every rank at an event**: the transfer is carried out
  on the whole mesh on every rank, so the memory of an event is that of
  one rank for the whole case. A transfer on the parts needs the overlaps
  per part (with EN5).
- **Not handed over**: field statistics, volume of fluid, two-fluid,
  chemistry in the cells, fog, sprays, solid regions (refused, section
  4b); wall quantities per face (`/faces`, section 5).
