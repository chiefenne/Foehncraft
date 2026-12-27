# Moving meshes and solids

Part of the [Recipes](../recipes.md): move the mesh in time, and later move solids with the fluid (L22, L52, L53). The keys are on the [key page](../keys.md) (`mesh_motion.*`); the keys of a body case are on [its case page](../cases/bodies.md).

| # | Recipe |
|---|---|
| 296 | [Move the mesh with a prescribed displacement (a piston)](#deforming-mesh) |
| 307 | [Run a deforming mesh on ranks and continue it from a restart file](#deforming-mesh-ranks) |
| engine-motion-bundle | [Move the mesh with a motion bundle of the mesher, and replay a bundle without flow](#engine-motion-bundle) |
| engine-epoch-handover | [Run through the events of a motion bundle: the hand-over between epoch meshes](#engine-epoch-handover) |
| 593 | [Close and open a valve during a run](#engine-valve-closure) |
| 606 | [Run, estimate and report an engine in degrees of crank angle](#engine-crank-angle) |
| 610 | [Blow a cylinder down through an opening valve, and run a gas of any speed through mesh changes](#engine-blowdown) |
| 611 | [Hold an engine flow against a measurement: tumble in a square chamber, jet around a fixed valve](#engine-measurements) |
| 606 | [Run, estimate and report an engine in degrees of crank angle](#engine-crank-angle) |
| 417 | [Put a body on a spring law and run it under a load, without flow](#relief-valve-body) |
| 419 | [Let the flow move a body on its spring: morphing, seal and the plate's force](#relief-valve-flow) |
| 421 | [Burn hydrogen in a vented container: the flame-speed deflagration and a plate with its spring's mass](#relief-valve-deflagration) |
| 424 | [Move a relief plate on a block grid: one topology, the smoother during the run, sliding walls](#relief-valve-block-mesh) |
| 430 | [Run a body that moves the mesh on a GPU, and see where the time goes](#relief-valve-gpu) |
| 453 | [Read the work of a piston and the internal energy in the first law of a closed gas](#piston-first-law) |
| 529 | [Let the flow bend an elastic structure: a reed, a flag, a flexible wall](#structure-coupling) |
| 530 | [Run a detonation or a blast wave on the explicit path](#relief-valve-detonation) |
| 531 | [Let a flame turn into a detonation](#relief-valve-flame-to-detonation) |
| 533 | [Take a relief valve to three dimensions](#relief-valve-3d) |
| 588 | [Render a run of the loaded container as a video](#container-hero-video) |

---

<a id="deforming-mesh"></a>
## 296. Move the mesh with a prescribed displacement (a piston)

**Add a `[mesh_motion]` table to a transient case.** The displacement of
every node is an expression of its place in the mesh file (x, y, z) and of
the time t, with the constants of the case:

```toml
[constants]
compression = 4.0     # V₀/V at the top dead centre
period = 1.0

[mesh_motion]
# every node moves down in proportion to its height: an evenly compressed
# cylinder whose top wall (the piston) follows a crank
displacement = [
  0.0,
  "-y * (1 - 1 / compression) * (1 - cos(2 * pi * t / period)) / 2",
  0.0,
]
```

The displacement at the start time may be non-zero; the mesh starts there.
Every step the nodes move to the end of the step, the geometry is computed
again and every face gets its swept volume, so that the volumes and the
fluxes agree exactly (the space conservation law, D91).

**Boundaries.** Walls move with their nodes: the wall velocity of the case
gives the tangential part, the mesh motion the normal part. A wall that
accelerates along its normal gives the pressure its normal gradient,
∂p/∂n = −ρ a_w·n, in the pressure gradient of its cells and in the
pressure on its faces (nothing to set; a wall whose nodes only slide gets
none). Every other
boundary (inlets, outlets, symmetry planes, wedges) must stay in its plane;
its nodes may slide along it. A boundary that sweeps a volume stops the run
with MOV003 and its name.

**A closed volume needs a density that follows the pressure.** Compressing a
domain without a pressure boundary works only with the low-Mach variable
density of a closed volume (stage 7c): p₀ comes from the fixed mass and the
volume of the moved mesh, and the pressure work V dp₀/dt heats the gas.

```toml
[energy]
initial = 300.0
density = "variable"
thermodynamic_pressure = "closed-volume"
```

With a constant density the run stops with MOV004 at the first step that
changes the volume. A domain with a pressure boundary may change its volume
with any density: the flow through the boundary takes up the difference.

**Run and read.**

```sh
target/release/foehn flow examples/cases/flow/motion_piston_adiabatic.toml --out output/piston
```

The log says that the mesh deforms. `history.csv` has a column `volume`
(m³) for every step, and `result.json` has, under `transient.mesh_motion`,
the volume at the end, the smallest and largest ratio of a cell volume to
its volume in the mesh file over the run, and `closure_max`, the worst
closure of the space conservation law of a cell (round-off, about 10⁻¹⁵).
The fields of `fields_<step>.vtkhdf` are written on the moved mesh. Mass
flows in `boundaries.csv` and the balances are taken relative to the
moving faces, so a moving wall carries no mass.

**Choose the step.** The error of a slow compression falls with Δt² with
BDF2 (6.6·10⁻⁴ in p₀ at the top dead centre with 100 steps per crank
period, [gallery 296](../gallery/moving-solids.md#deforming-mesh)). A
displacement that folds a cell stops the run with MOV002, the time and the
place.

**Limits (stage MS0).** The motion is prescribed; a mesh-motion solver,
cell layering and bodies moved by the fluid come with MS1 and MS2. The
solver setup is rebuilt every step. Restarts, several ranks, turning zones,
regions, sprays, immersed bodies, periodic boundaries, an error-controlled
time step and level sweeps are refused (MOV001).

---

<a id="deforming-mesh-ranks"></a>
## 307. Run a deforming mesh on ranks and continue it from a restart file

**On ranks.** A case with `[mesh_motion]` runs on ranks like a fixed one:

```toml
[run]
rank_count = 3        # or: foehn flow case.toml --ranks 3
```

With a build that has the `mpi` feature the ranks may be MPI processes
(`mpirun -n 3 target/release/foehn flow case.toml`). The files are those of
one rank byte for byte. The check mode `[run] ranks = [...]` does not take
a deforming mesh (MOV001); compare a run with `--ranks 1` instead.

**Restart files.** `restart_every`, `restart_at`, `restart_final` and
SIGUSR1 write restart files as for a fixed mesh; they also hold the nodes,
the old cell volumes and the swept volumes of the last step. Continue with

```toml
[run]
restart = "out/case/restart_000075.h5"   # or: --restart latest
```

on any rank count. Keep `[mesh_motion]` as it was: a restart whose nodes the
displacement does not put there stops with MOV001. The mesh file must be the
same (same node, cell and face order). A transient restart file of a fixed
mesh is accepted: the nodes go where the displacement has them at its time
and the next step starts the motion as a first step (a note in the log).

**GPU.** `--backend cuda` runs a deforming mesh on the GPU on one rank.
Check a GPU with `tools/notebooks/motion_colab.ipynb` on Colab
([gallery 307](../gallery/moving-solids.md#deforming-mesh-ranks)).

**Not yet.** A closed volume with the variable density (the piston) neither
restarts nor runs on ranks: the variable density of stage 7c has no restart
yet.

---

<a id="engine-motion-bundle"></a>
## engine-motion-bundle. Move the mesh with a motion bundle of the mesher, and replay a bundle without flow

**What a bundle is.** For a piston engine the mesher computes the motion of
the mesh for the whole cycle before the run and writes it as a directory
(format `koflcraft.motion-bundle` 0.2, owned by KoflCraft; D405):

| File | Content |
|---|---|
| `motion.json` | the bodies (piston, valves) with their motion laws s(θ) and axes, the four lists of patches (body, body sliding, sliding, fixed), the epochs with their ranges of crank angle, the events between epochs, the quality certificate, expected volumes, BLAKE3 digests of the files |
| `epoch_<k>.vtkhdf` | the mesh of epoch k at its rest angle, with a weight per node and body (`PointData/weight_<body>`) |
| `transfer_<k>.h5` | the hand-over between two epochs: which new cell overlaps which old one, with volume and centroid ([recipe engine-epoch-handover](#engine-epoch-handover)) |

**Check a bundle before the run.** The replay moves every epoch through its
certified range on the motion device and checks it (13 checks; exit code 2
and MOV008 when one fails):

```sh
foehn motion replay BUNDLE_DIR                                   # the checks, as text
foehn motion replay BUNDLE_DIR --out output/replay --frames 6    # replay.json, replay.csv, VTKHDF frames
foehn motion replay BUNDLE_DIR --step 1 --check-host             # every degree; device against host, bit for bit
foehn --json motion replay BUNDLE_DIR                            # the report as JSON (D79)
```

| Check | What must hold |
|---|---|
| `positive_volumes` | every cell keeps a positive volume |
| `space_conservation` | Σ_f ±δV_f = ΔV in every cell to 10⁻¹² of its volume |
| `min_volume_ratio`, `max_non_orthogonality_deg`, `max_aspect_ratio` | the limits of the bundle at every replayed angle |
| `expected_domain_volume` | the volume the bundle expects, to 10⁻¹² |
| `certificate_*` (four) | the mesher's numbers at its angles: volume 10⁻¹², volume ratio 10⁻¹⁰, aspect ratio 10⁻⁹, non-orthogonality 10⁻⁴ degrees |
| `event_domain_volume` | both meshes of an epoch change fill the same volume |
| `transfer_closure` | the transfer file of every event closes against its two meshes at the angle of the event (10⁻¹⁰, or `certificate.limits.closure`); an event whose file is missing is a note |
| `device_against_host` | with `--check-host`: no value of the device differs from the host's reference geometry |

Open the frames in MurmelCraft or ParaView: the cells carry `volume_ratio`
(V/V at rest), the nodes the weights. The same tool is `motion.replay` for
agents (the MCP server, the Python package and the command line):

```sh
echo '{"bundle": "examples/bundles/piston_box", "check_host": true}' | target/release/foehn call motion.replay --input -
```

**Run a case on a bundle.** The bundle replaces `[mesh]`: the case starts
on the mesh of the epoch that holds the start angle.

```toml
[mesh_motion]
bundle = "../../bundles/piston_box"   # relative to the case file

[engine]
speed = 1200.0        # rev/min: θ(t) = start_angle + 6 · speed · t (degrees)
start_angle = 180.0   # the crank angle at the start time
```

The boundaries of the case are the patches of the bundle. Every patch must
be in one of the four lists of the bundle:

| List in `motion.json` | Nodes | Wall velocity |
|---|---|---|
| `bodies[].patches` | move with the body (weight 1) | the velocity of the body's law |
| `bodies[].sliding_patches` (a valve stem) | slide along the patch | the velocity of the body's law |
| `sliding_patches` (a liner) | slide along the patch | the one of the case (0 by default) |
| `fixed_patches` (a head, a port) | do not move | the one of the case |

The patches of a body must be walls. A closed chamber needs the density of
a closed volume, as in [recipe 296](#deforming-mesh). The log names the
bundle, the epoch, the crank angle and the motion device; `result.json`
holds `crank_angle` and `device` under `transient.mesh_motion`.

**An example bundle without the mesher.** `foehn motion example DIR` writes
a box-shaped chamber with a piston on a crank (one epoch, hexahedra,
tetrahedra, polyhedra or mixed cells; with `--layers` several epochs with
layer events): the fixture of the tests and of
`examples/cases/flow/engine_piston_bundle.toml`.

```sh
foehn motion example output/piston_box
foehn motion example output/piston_poly --kind poly --cells 8,6,6 --perturb 0.15 --compression-ratio 3
```

**What stops a run or a replay.**

| Code | Meaning |
|---|---|
| MOV005 | `motion.json` is not format 0.2 to 0.4, breaks a rule of the format, or holds something this stage must not ignore (`knots`) |
| MOV006 | a file of the bundle is missing, has another digest, or its mesh or weights do not fit the index (a weight outside 0 to 1, not exactly 1 on a body patch, a patch in no list) |
| MOV007 | the run reaches an event that it cannot pass: the case has something the hand-over does not carry ([recipe engine-epoch-handover](#engine-epoch-handover)), or the crank angle leaves the certified range of its epoch |
| MOV008 | a check of the replay failed |
| MOV009 | the transfer file of an event is missing, damaged, or does not close against the two meshes |
| ENG001 | `[engine]` without a bundle, a bundle without `[engine]`, a speed that is not positive, or keys in degrees that contradict those in seconds ([recipe 606](#engine-crank-angle)) |
| MOV001 | both or none of `displacement` and `bundle`; a `[mesh]` source next to a bundle; a body patch that is not a wall |

**On a GPU.** The node motion, the geometry and the swept volumes are the
same kernel bodies on every device (D31). Build the kernels as for any GPU
run ([GPU recipes](gpu.md)) and compare the device with the host first:

```sh
python3 gpu/ptx-kernels/build.py sm_75      # your GPU's sm_XY
cargo build --release -p foehncraft-cli --features cuda
target/release/foehn motion replay BUNDLE_DIR --backend cuda --check-host   # --ptx FILE for another kernel module
```

A run takes the device from `[run] backend`. This path is written and
compiled but has not run on a GPU yet.

Gallery: [engine-motion-bundle](../gallery/moving-solids.md#engine-motion-bundle).

---

<a id="engine-epoch-handover"></a>
## engine-epoch-handover. Run through the events of a motion bundle: the hand-over between epoch meshes

**What happens at an event.** A bundle with several epochs has an event
where one epoch ends: the run leaves its mesh and enters the mesh of the
next epoch at the same crank angle (L55, D404, stage EN1). Nothing has to
be set in the case file. The solver

1. reads `transfer_<k>.h5` of the event and holds it against both meshes
   (MOV009 when it does not close);
2. hands every field and the time level before to the new cells,
   conservative and of second order with a limiter; cells that both meshes
   share (identity cells) keep their values bit for bit;
3. gives the faces of the new mesh their fluxes: a face between two
   identity cells keeps its flux, and one pressure correction gives every
   other cell the net outflow its old cells had;
4. goes on with the time scheme at second order. A time step is shortened
   so that it ends on the event.

`[time] end_time` and `steps` count over the whole run. The outputs are
those of one run: `history.csv`, `result.json`, the frames (each on the
mesh of its epoch) and the restart file.

**Try it without the mesher.** `foehn motion example` with `--layers`
writes the piston box with cell layers that change in bands of the chamber
height, and the exact transfer files:

```sh
foehn motion example output/handover/bundle --cells 12,6,6 --layers 4,7,12 --keep 2 --period 360
foehn motion replay output/handover/bundle           # 14 checks; transfer_closure holds the transfer files
foehn flow examples/cases/flow/engine_piston_layer_events.toml --out output/handover/events
```

| Option | Meaning |
|---|---|
| `--layers 4,7,12` | cell layers of the compressed part in each band of the chamber height, from the top dead centre to the bottom one |
| `--keep 2` | layers at the head that every epoch keeps: the identity cells of the transfers |
| `--period 360` | the cycle in degrees (720 for four strokes) |
| `--ramp` | the piston at constant speed between the dead centres (a uniform stream stays exactly uniform: the check of the hand-over) |

The case file uses the committed copy of this bundle,
`examples/bundles/piston_box_layers`.

**Read what the events did.** The log has two lines per event, and
`events.csv` (also `transient.mesh_motion.events` of `result.json`) a row:

```text
event 2 at 248.0390 degrees (step 38, t = 9.449861e-3 s): epoch 2 with 504 cells to epoch 3 with 324 cells; 252 cells with 648 overlaps handed over, the others kept; 2 time levels; closure 6.6e-15; mass +0.0e0, kinetic energy -2.76e-3 (relative)
event 2: 156 of 828 interior faces kept their flux; the others start from the interpolated velocity, and one pressure correction gave every cell the net outflow it had on the old mesh: largest difference from 5.7e-7 to 2.4e-17 kg/s (10 CG iterations), largest change of a kept flux 4.8e-9 kg/s, boundary flow 4.9e-2 kg/s
```

| Column of `events.csv` | Meaning |
|---|---|
| `event`, `step`, `time`, `crank_angle`, `from`, `to` | which event, when, between which epochs |
| `cells_from`, `cells_to`, `rows`, `pairs` | the two meshes; new cells that are not identity cells, and their overlaps |
| `closure_rows`, `closure_columns`, `closure_moments`, `closure_identity` | how well the transfer file closes against the two meshes (relative) |
| `levels` | 2: the time scheme goes on at second order; 1: the level before did not exist on the new mesh, the next step is a first step |
| `limited_velocity`, `limited_density` | old cells whose gradient the limiter cut |
| `faces_kept`, `faces` | interior faces that kept their flux, and all |
| `volume_*`, `mass_*`, `momentum_*`, `kinetic_*`, `<scalar>_*`, `p0_*` | the domain before and after: equal to round-off except the kinetic energy |
| `continuity_before`, `continuity_after`, `repair_iterations` | the largest difference of a cell to the net outflow it had, before and after the pressure correction |
| `kept_flux_change`, `boundary_flow` | the largest change of a kept flux, and Σ\|ṁ\| over the boundary as its scale |

The kinetic energy is the one quantity an event changes: the transfer
conserves the momentum, so the average over a coarser cell loses a little
kinetic energy and the linear profile in finer cells shows a little more.
The energy ledger books the change as numerical dissipation (D90).

**Restart.** `restart.h5` names the epoch its state is on. A run continued
from it passes the next event like the run without a stop. A
time-dependent run with a variable density can be restarted since this
stage (the file holds the state of the density).

**Ranks.** `[run] rank_count` works as on every deforming mesh; at an
event every rank carries out the transfer on the whole mesh, and the mesh
of the next epoch is partitioned anew.

**What stops a run.**

| Code | Meaning |
|---|---|
| MOV009 | the transfer file of an event the run reaches is missing, damaged, or does not close against the two meshes within `certificate.limits.closure` |
| MOV007 | the case has something the hand-over does not carry and its end lies behind an event: field statistics, a volume-of-fluid interface, a two-fluid model, chemistry in the cells, fog, a time-saving loop of the energy equation. End the run at the event or run without it |
| MOV015, MOV016 | a valve that closes or opens at the event ([recipe 593](#engine-valve-closure)) |

**Check the whole feature with one command** (builds, runs the tests, the
case and the picture, one PASS or FAIL line per step):

```sh
python3 tools/check/engine_epoch_handover.py
```

Gallery: [engine-epoch-handover](../gallery/moving-solids.md#engine-epoch-handover).

---

<a id="engine-valve-closure"></a>
## 593. Close and open a valve during a run

**What the bundle does.** A valve rests at the smallest lift of its law
while it is closed, and the mesh of that epoch is cut along the seat line:
the two sides of the cut are the patches of a **seal** (L55, D404, stage
EN2; bundle format 0.4). Nothing passes a closed valve, and the gas behind
it has a mass and a pressure of its own.

**What the case needs.** One thing more than without a closing valve: a
wall condition for the patches of every seal, although they are on the mesh
only while the valve is closed. The rest is as in
[recipe engine-epoch-handover](#engine-epoch-handover).

```toml
[mesh_motion]
bundle = "../../bundles/piston_valve"

[engine]
speed = 1200.0
start_angle = 180.0
max_pressure_jump = 0.1   # the default: how far the pressures may differ when a valve opens

[energy]
initial = 300.0
density = "variable"
thermodynamic_pressure = "closed-volume"   # of every region without an inlet or outlet

[boundary.seat_port]       # the side of the port
type = "wall"
[boundary.seat_cylinder]   # the side of the cylinder
type = "wall"
```

**Try it without the mesher.** `foehn motion example` with `--valve` writes
a flat chamber with a port, a plate valve and a piston. The keys of the
JSON object are optional (`foehn commands` lists them):

```sh
foehn motion example output/valve/engine --valve
foehn motion example output/valve/fine --valve '{"cell": 0.001, "gap_cells": 4}'
foehn motion example output/valve/channel --valve '{"channel": true}'    # no piston: the valve stops a through-flow
foehn motion example output/valve/leaking --valve '{"seals": false}'     # the gap stays open at the smallest lift
foehn motion replay output/valve/engine --check-host                      # check seal_regions: the regions of every event
foehn flow examples/cases/flow/engine_valve_cycle.toml
foehn flow examples/cases/flow/engine_valve_channel.toml
```

**Read the result.**

| Where | What |
|---|---|
| log | when every seal is closed, and a line per event with the seals and the regions before and after |
| `history.csv`, columns `p0_<region>` | the thermodynamic pressure of every region the bundle names; the operating pressure for a region that is open |
| `events.csv`, `seals_closed`, `seals_opened` | which event closed or opened what |
| `result.json`, `transient.mesh_motion.events` | also `regions_before`, `regions_after` (volume, mass, p₀) and `pressure_jump` |
| `forces.csv` | the forces on the walls that are on every mesh; the two sides of a seal are left out |

**Choose the angles of the events.** With the low-Mach form (`density =
"variable"`) a region has one pressure, and an opening valve equalises the
pressures of its two sides within the event. Open the valve where they are
close: `pressure_jump` says how close they were. An exhaust valve that
opens at several bar is a compressible flow with a choked gap; the run
stops with MOV016 instead of guessing it. Compute it with the all-speed
form ([recipe 610](#engine-blowdown)).

**With a constant density** a valve can close a channel or a port. A closed
region whose volume changes has no solution and is refused (MOV004).

**What stops a run.**

| Code | Meaning |
|---|---|
| MOV015 | a side of a seal without `type = "wall"`; a region that has an inlet but no pressure boundary while the valve is closed; more than one rank; regions of the index that the meshes do not have |
| MOV016 | the pressures of the regions that an opening valve joins differ by more than `[engine] max_pressure_jump` |
| MOV004 | a closed region of constant density changes its volume |

**Check the whole feature with one command:**

```sh
python3 tools/check/engine_valve_closure.py
```

Gallery: [593](../gallery/moving-solids.md#engine-valve-closure).

---

<a id="engine-crank-angle"></a>
## 606. Run, estimate and report an engine in degrees of crank angle

**Say the run in degrees.** On a motion bundle with `[engine]` the keys in
degrees stand for those in seconds (L55, stage EN3):

```toml
[engine]
speed = 600.0                         # rev/min
start_angle = 180.0
cycles = 2.0                          # or end_angle = 1620.0; stands for time.end_time
step_angle = 1.0                      # stands for time.time_step
fields_angles = [90.0, 270.0, 360.0]  # field files at these angles of every cycle
# fields_angle_interval = 30.0        # or one every so many degrees

[engine.cylinder]                     # which gas is in the cylinder: gives engine.csv
origin = [0.0, 0.0, 0.0]              # a point on the cylinder axis in the head plane
axis = [0.0, 0.0, -1.0]               # from the head to the piston
tumble_axis = [0.0, 1.0, 0.0]         # across the axis; the third axis is the cross tumble
# bore = 0.086                        # leaves out cells beyond it while a valve is open
# region = "cylinder"                 # the region of the bundle while the valves are closed
```

`[time]` keeps what has no angle, such as `scheme`. A case may keep
`time.end_time` and `time.time_step` next to the keys in degrees only when
both say the same; else it is refused (ENG001). A change on the command line works
in degrees too: `--set engine.speed=800 --set engine.cycles=5`.

**Ask what it costs.** The estimate goes through every epoch mesh. The wall
time needs the measured speed of an earlier run in the output folder, so
run a few degrees first (`--set engine.cycles=0.05`).

```sh
foehn engine estimate examples/cases/flow/engine_crank_cycles.toml
foehn engine estimate examples/cases/flow/engine_crank_cycles.toml --set engine.speed=6000    # exit status 2, ENG002
```

The last line of the estimate is the speed of the flow through the valves:
the piston sweeps a volume, and the gas for it must pass the curtain of the
valve. The low-Mach form (`density = "variable"`) knows no choking and no
effect of the speed on the density. Above a Mach number of 0.3 there the
estimate warns, at 1 it refuses the case.

**Run and report.**

```sh
foehn flow examples/cases/flow/engine_crank_cycles.toml
foehn engine report output/engine_crank_cycles
foehn engine report output/engine_crank_cycles --from-cycle 2 --out report    # the first cycle runs in
```

| Where | What |
|---|---|
| every table of the run | the column `crank_angle` after `time`; field files have the attribute `crank_angle` |
| `engine.csv` | volume, pressure, mass, temperature, kinetic energy, swirl and tumble of the cylinder at every step of `output.history_every` |
| `engine_report.json` | cycles, strokes, closed periods, statistics, phase averages |
| `engine_cycles.csv` | the mean cycle with the standard deviation at every angle |
| `fields_mean_<angle>.vtkhdf` | the mean of the fields of that angle over the cycles, `<field>_rms` and `cyclic_energy` |
| `engine_pressure.svg`, `engine_pv.svg`, `engine_mass.svg`, `engine_rotation.svg` | charts per cycle and of the mean cycle |

**Read the numbers.**

- *Is the run periodic?* `statistics.periodicity` is the largest difference
  of the pressure between the last two cycles over its range. Look at
  tumble and kinetic energy too: they settle later than the pressure.
- *Does the closed cylinder leak or lose heat?* `closed_periods[].mass_change`
  is round-off. The polytropic exponents of compression and expansion are
  the ratio of the specific heats with adiabatic walls, and lower in the
  compression with cooled ones.
- *How sure is a mean?* `confidence` is half the 95 % interval of the mean
  over the cycles. With two cycles it is wide; ten or more are needed for
  a deviation that means something.
- *What is the swirl or tumble ratio?* The angular velocity of the solid
  body with the same angular momentum over that of the crank. The sign
  follows the right-hand rule about the axis given.

**What stops it.**

| Code | Meaning |
|---|---|
| ENG001 | keys in degrees and seconds that differ, a `cycle` that is not the period of the bundle, a cylinder without cells |
| ENG002 | `engine estimate`: the flow through a valve is too fast for the low-Mach form (warning above Mach 0.3, error at 1) |
| ENG003 | `engine report`: no `engine.csv`, a damaged one, or field files of one angle on different meshes |

**Check the whole feature with one command:**

```sh
python3 tools/check/engine_crank_angle.py
```

Gallery: [606](../gallery/moving-solids.md#engine-crank-angle).

---

<a id="engine-blowdown"></a>
## 610. Blow a cylinder down through an opening valve, and run a gas of any speed through mesh changes

**When.** The pressure differs by more than a few percent across a valve
that opens, or the gas moves faster than about Mach 0.3. Then the
low-Mach form (`density = "variable"`) does not fit, and the all-speed form
([step 33](../requirements/step33-all-speed-compressible.md)) takes its place. It
passes layer events and valves that close or open.

**What to change in the case** of [recipe 593](#engine-valve-closure):

```toml
[energy]
initial = 300.0
density = "compressible"      # no thermodynamic_pressure, no max_pressure_jump

[compressible]
flux = "hybrid"               # the jets from the gap are supersonic
limiter = "venkatakrishnan"

[boundary.manifold]
type = "static-pressure-outlet"   # gas may also come back in
pressure = 101325.0
non_reflecting = true

[solver]
outer_iterations = 40         # a step at the opening needs more than the usual 20

[solver.momentum]
relaxation = 0.7
```

**Start in the middle of a cycle.** `start_angle` takes the epoch of that
angle. The initial pressure and temperature may be expressions, so the
closed cylinder can start at its own state; the example starts 10° before
the opening with 5 bar and 900 K below the seal and the ambient above it.
Put the boundary of the two states on the seal, else the run starts with a
shock tube inside the cylinder.

```sh
foehn flow examples/cases/flow/engine_valve_blowdown.toml                 # about two minutes
foehn flow examples/cases/flow/engine_valve_blowdown.toml --set engine.fields_angles=[545,560,580,600] --out output/blowdown
```

**Read the result.**

| Where | What |
|---|---|
| `events.csv`, `total_energy_before`, `total_energy_after` | the total energy of the gas at the event, equal to round-off |
| `engine.csv` | pressure, mass and temperature of the cylinder over the crank angle |
| `monitors.csv` | the flow through the manifold; waves run up and down the port, so it is not the flow through the valve at the same moment |
| field files, `mach`, `entropy` | where the jet is supersonic and where it loses total pressure |

**Check a blow-down.** The gas that stays in the cylinder expands without
heat, so p/ρ^γ of the cylinder is constant. The slope of the mass over the
ideal choked flow p √(γ/(R T)) (2/(γ+1))^((γ+1)/(2(γ−1))) A through the open
gap A is a discharge coefficient below one.

**Choose the time step** by the jet: 0.1° of crank angle at 1200 rev/min
here. When BAL001 warns about the mass of a step, allow more outer
iterations or take a smaller step.

**What stops a run.**

| Code | Meaning |
|---|---|
| MOV007 | the end of the run lies behind an event and the case has something the hand-over does not carry: with the all-speed form also species, a real gas (cubic equation of state) or the explicit method |
| MOV015 | seals on more than one rank (layer events run on ranks) |

**Check the whole feature with one command:**

```sh
python3 tools/check/engine_blowdown.py
```

Gallery: [610](../gallery/moving-solids.md#engine-blowdown).

---

<a id="engine-measurements"></a>
## 611. Hold an engine flow against a measurement: tumble in a square chamber, jet around a fixed valve

**When.** You want to know how far the flow in a cylinder can be trusted
before you run your own engine, or you need a chamber with an intake for a
study and have no mesh of it.

**Write the moving mesh.** Two chambers come with the program:

```sh
# a square chamber, filled through a flat channel that a gate closes
foehn motion example target/square_chamber/bundle --bore 0.1 --stroke 0.075 --rod 0.3 \
    --compression-ratio 4 --layers 6,10,16 --gate '{}'
# a round cylinder with a fixed open valve in the middle of its head
foehn motion example target/fixed_valve/bundle --bore 0.075 --stroke 0.06 --rod 1000 \
    --compression-ratio 3 --period 360 --keep 12 --layers 12,20,32 --fixed-valve '{}'
```

| Key | Meaning |
|---|---|
| `--layers 6,10,16` | cell layers between head and piston with the piston near the top, half way and near the bottom; the mesh changes in between |
| `--keep 12` | layers next to the head that never move, over half of the smallest distance |
| `--gate '{"cell": 0.0033, "channel_rows": 4}'` | finer cells; also `closes`, `opens` (degrees) and the dimensions of the channel |
| `--fixed-valve '{"around": 64, "gap_cells": 6}'` | cells around the axis and across the gap; also the dimensions of valve, seat and port |
| `--rod 1000` | a rod this long makes the piston move as a cosine |

**Run.**

```sh
foehn flow examples/cases/flow/engine_square_chamber.toml
foehn flow examples/cases/flow/engine_fixed_valve.toml
```

**Compare.**

```sh
python3 -m tools.plot.engine_square_chamber OUT output/engine_square_chamber
python3 -m tools.plot.engine_fixed_valve OUT output/engine_fixed_valve
```

Both print the distance from the measurement and draw the pictures of the
gallery entry.

**What to take over to your own engine.**

- Leave the first cycle out: it starts from still gas.
- Write the fields at the angles of the measurement
  (`engine.fields_angles`), then average over the cycles
  (`foehn engine report`) and, in a round cylinder, around the axis.
- A layer event keeps the mass but takes kinetic energy where the mesh gets
  coarser: compare two meshes before you trust a fluctuation.

**Check the whole feature with one command:**

```sh
python3 tools/check/engine_measurements.py
```

Gallery: [611](../gallery/moving-solids.md#engine-measurements).

---

<a id="relief-valve-body"></a>
## 417. Put a body on a spring law and run it under a load, without flow

**Write a body case.** A body case has `[run]` (end time and the outer
step), one or more `[[bodies]]` and optional `[constants]` and
`[tables]` for the expressions. Lifts are measured from the seat; the
spring elements of `[[bodies.springs]]` push the body back to the seat:

```toml
[run]
end_time = 0.15
step = 1.0e-4                # outer step (the flow step from RV2 on)

[constants]
p_max = 6.0e5

[[bodies]]
name = "relief_plate"
mass = 4.0
lift = [0.0, 0.06]           # seat, stop
restitution = 0.3            # impacts on seat (and stop, or stop_restitution)
# latch_lift = 0.03          # stays at or above it once passed

[bodies.load]                # the case load; the flow adds its own from RV2 on
pressure = "p_max * (t / 0.03) * exp(1 - t / 0.03)"
area = 0.05

[[bodies.springs]]
name = "main"
type = "linear"
k = 2.0e5
preload = 1.5e4              # or free_length + installed_length (+ solid_length)

[[bodies.springs]]
name = "cone"
type = "conical"
wire = 0.012
diameters = [0.06, 0.12]
coils = 5
shear_modulus = 79.3e9
pitch_gap = 0.01             # or free_length + solid_length
gap = 0.02                   # touches after 2 cm

[[bodies.springs]]
name = "guide"
type = "friction"
force = 80.0
```

Without `[bodies.spring_law]` all elements act in parallel. A law nests
lists: `parallel = [{ series = ["soft", "hard"] }, "cone", "damper"]`.
Dampers, friction and expressions sit in the parallel law, not in a
series stack. A hinged flap takes `motion = "rotation"`, `axis` (the
hinge axis), `inertia`, and for gravity `hinge`, `center_of_mass` and
`mass`; its lifts are angles and its springs torsional.

**Look at the spring law first:**

```sh
foehn body spring-curve examples/cases/body/spring_library.toml --points 21 --csv output/curve.csv
```

It prints lift, force and stiffness from the seat to the stop, the
preload and the lift at which the springs are solid (the stop is the
smaller of the given stop and that block).

**Run it:**

```sh
foehn body run examples/cases/body/relief_plate_pulse.toml --out output/relief_plate_pulse
```

The output folder holds `<body>.csv` (time, lift, velocity, acceleration,
every force, the mode `free`, `seated`, `at-stop` or `stuck`, the impacts,
the kinetic energy, the works and the ledger defect), `result.json`
(first lift-off, first stop impact, maximum lift and speed, the ledger,
every event) and `restart.json`. Continue a run to a later `end_time`
bit for bit:

```sh
foehn body run case.toml --restart output/relief_plate_pulse/restart.json --out output/continued
```

The same through the registry and MCP: `foehn call body.run --input
examples/cases/tools/body_pop_off.json` and `body.springcurve`.

**Sub-steps.** The default sub-step resolves the stiffest part of the
spring law with 100 steps per period and the damping; set `max_step` for
a fast load. Events are located inside the sub-step, so the result does
not depend on the output step.

**Check the whole feature with one command:**

```sh
python3 tools/check/relief_valve_body.py
```

Gallery: [417](../gallery/moving-solids.md#relief-valve-body).

---

<a id="relief-valve-flow"></a>
## 419. Let the flow move a body on its spring: morphing, seal and the plate's force

**Put the body in the flow case.** The `[[bodies]]` section is the one of
a body case ([recipe 417](#relief-valve-body)), with `boundary`, the wall
of the mesh that is the body, and without `[bodies.load]` (the flow is the
load; a case load still adds to it). `[mesh_motion] body` names it; the
mesh file holds the body on its seat:

```toml
[[bodies]]
name = "relief_plate"
boundary = "plate"           # the wall of the mesh that is the body
axis = [0.0, 1.0, 0.0]       # it lifts along y
mass = 20.0                  # kg; per metre of depth in a 2D case
lift = [0.0, 0.04]           # seat, stop (m)
restitution = 0.3

[[bodies.springs]]
name = "main"
type = "linear"
k = 5.0e5
preload = 2.5e4

[mesh_motion]
body = "relief_plate"
morphing = "harmonic"        # or "distance", "idw", "column"
rigid = 0.005                # m: nodes this close to the body move with it

[[mesh_motion.seal]]         # interior faces that are walls while the body is seated
lower = [0.5499, 0.85, -1.0]
upper = [0.5501, 0.851, 1.0]
[[mesh_motion.seal]]
lower = [1.0499, 0.85, -1.0]
upper = [1.0501, 0.851, 1.0]
```

**Mesh the gap.** Give the gap between the body and its seat at least two
cells across, and make the seal a line of faces across the gap: each
`[[mesh_motion.seal]]` box catches the interior faces whose centroid lies
in it (in 2D one box on each side of the vent, in 3D a ring of faces).
The gas inside the seal starts at the pressure of the box. While the body
sits on its seat (not latched) those faces carry no flow and the cells on
their two sides do not see each other in their gradients, as at a wall;
the seal opens with the lift-off. Keep `pressure_gradient` at its default
(least squares): the seal refuses the Gauss gradient.

**Choose the morphing.** The nodes of every boundary but the body and the
symmetry planes hold still; those of the symmetry planes along the axis
(the side planes of a 2D case) slide. `harmonic` (Laplace equation on the
mesh edges) is the default and scales to large meshes; `distance` and
`idw` are explicit. The gallery entry compares them on the blowdown mesh
at the stop: none folds a face there, harmonic folds the first face at a
lift 60 times the gap, the other two at 80. For a longer travel of a
plate that lifts off a flat seat take `morphing = "column"`: every column
of cells above the plate takes the lift evenly and shrinks by the factor
1 − lift/space above the plate, no more. A run stops with GEN001 when a face folds.

**Run it** like any time-dependent flow; the body adds `body_<name>.csv`
(time, lift, velocity, acceleration, the flow force, the spring force,
the mode and whether the seal is closed) and its summary in
`result.json` (`solves[0].transient.mesh_motion.body`: lift, largest lift,
events, impacts, ledger, seal faces); the log names every event:

```sh
foehn flow examples/cases/flow/relief_valve_cold_blowdown.toml --out output/relief_valve_cold_blowdown
```

**Time step and mass.** The coupling is explicit: the body moves with the
force of the step before. That is stable for a body much heavier than the
fluid it pushes; the case is refused (MOV010) when the added mass of the
fluid (ρ π r² per metre for a plate of half-width r in 2D) is larger than
the body and warned about (MOV011) above a third of it. Resolve the
fastest motion of the body with the time step: the plate of the
blowdown moves at most a few millimetres per hundred steps.

**Limits of this version.** One body that translates, one rank, the
CPU; a restart continues bit for bit with the body's state in the file.

**Check the whole feature with one command:**

```sh
python3 tools/check/relief_valve_flow.py
```

Gallery: [419](../gallery/moving-solids.md#relief-valve-flow).

---

<a id="relief-valve-deflagration"></a>
## 421. Burn hydrogen in a vented container: the flame-speed deflagration and a plate with its spring's mass

**Give the spring its mass.** A real spring moves with the plate: its
coils near the plate move almost as fast as the plate, those at the base
not at all. Give an elastic element its `mass`; the body is accelerated
by its own `mass` plus `mass_share` of each spring's mass (default 1/3,
Rayleigh's share for coils that deflect evenly; a `conical` spring
computes its own share from its coils, with the large end on the base).
Half of the springs' weight rests on the body under `gravity`:

```toml
[[bodies]]
name = "relief_plate"
boundary = "plate"
axis = [0.0, 1.0, 0.0]
mass = 30.0                  # kg per metre: the plate
lift = [0.0, 0.15]          # harmonic morphing folds the mesh past about 22 cm
restitution = 0.3
gravity = [0.0, -9.81, 0.0]

[[bodies.springs]]
name = "main"
type = "linear"
k = 6.0e4
preload = 1.2e4
mass = 9.0                   # kg per metre: 3 kg of it moves with the plate
# mass_share = 0.3           # to give the share yourself (0 to 1)

[[bodies.springs]]
name = "damper"
type = "damper"
damping = 1500.0
```

A spring with a `gap` takes no mass (it is not attached until it
touches), nor does a member of a series stack or a spring on a hinged
body: put such a mass into the body's `mass` or `inertia` yourself.
`foehn body run` shows the result without flow: the period of the plate
on its spring is 2π √((m + s m_spring)/k).

**Burn the hydrogen by its speed.** A container meshed in centimetres
cannot resolve a hydrogen flame (0.4 mm thick). Use the species of the
global step, the mechanism `hydrogen-global-1` and `interaction =
"flame-speed"` with the laminar burning speed of the fresh mixture:

```toml
[species]
names = ["H2", "O2", "H2O", "N2"]

[chemistry]
mechanism = "hydrogen-global-1"
interaction = "flame-speed"

[chemistry.deflagration]
laminar_speed = 1.0          # m/s of the fresh mixture at its start state
leading_point = 1.5          # lean hydrogen: faster than its flat flame
wrinkling = { ignition = [1.0, 1.2, 0.01], radius = 0.1 }
```

The fresh gas, compressed by the rising pressure, burns faster
(`temperature_exponent`, `pressure_exponent`, `fresh_gamma`); with a
turbulence model Zimont's turbulent speed takes over where it is larger.
The fields `burning_speed` and `reaction_progress` show the front.
Ignite with a burnt kernel in the start fields: products of complete
combustion at about the flame temperature in a small circle, with a
smooth edge of one or two cells (`tanh` of the distance), at the
pressure of the rest.

Keep the species and the temperature bounded across the front: linear
upwind with the default Venkatakrishnan limiter undershoots the fuel of
the burnt gas below zero, and the flame then burns more fuel than the
mixture holds (+1.3 % on the end pressure of the closed box):

```toml
[solver.scalar]
limiter = "barth-jespersen"
bounded = true

[solver.energy]
limiter = "barth-jespersen"
bounded = true
```

**Check the closed box first.** A closed box keeps its energy: once the
hydrogen has burnt its pressure is the adiabatic isochoric complete
combustion pressure, which `tools/plot/deflagration_vessel_exact.py`
computes from the start fields of the case:

```sh
foehn flow examples/cases/flow/hydrogen_deflagration_closed_box.toml --out output/hydrogen_deflagration_closed_box
python3 -m tools.plot.deflagration_vessel_exact output/hydrogen_deflagration_closed_box
```

**Then vent it.** The container case puts the plate of the cold blowdown
([recipe 419](#relief-valve-flow)) over a roof vent and an open region
of still air above the roof:

```sh
foehn flow examples/cases/flow/hydrogen_container_relief_valve.toml --out output/hydrogen_container_relief_valve
python3 -m tools.plot.relief_valve_deflagration valve docs/figures/gallery output/hydrogen_container_relief_valve
```

`body_relief_plate.csv` holds the lift and the forces, `probes.csv` the
container pressure, the `fields_<step>.vtkhdf` files the animation.

**Limits.** The flame model constants are tuned values; a 2D flame
accelerates differently from a 3D one; for a detonation take the explicit
path of [recipe 530](#relief-valve-detonation); the container walls are rigid. The case
is a demonstration, not a validated vented deflagration.

**Check the whole feature with one command:**

```sh
python3 tools/check/relief_valve_deflagration.py
```

Gallery: [421](../gallery/moving-solids.md#relief-valve-deflagration).

<a id="relief-valve-block-mesh"></a>
## 424. Move a relief plate on a block grid: one topology, the smoother during the run, sliding walls

**Take the block grid as the mesh.** Instead of a mesh file or
`[mesh.generate]`, `[mesh.block]` builds the 2D block grid of KoflCraft's
crate `block-smoother` and extrudes it into one layer. The template
`valve-section` is a container section with a relief plate on a vent in
its roof, refined at the four gap corners (the two where the gas enters
the gap at the vent, the two where it leaves at the plate edge); every
size and cell count has a default (the keys are on the
[mesh case page](../cases/meshes.md#mesh-case-file-keys)):

```toml
[mesh.block]
template = "valve-section"
depth = 0.02                 # one layer in z (m)
corner = 5e-4                # cells at the four gap corners (m)
gap_cell = 2.5e-4            # cells across the gap at roof and plate (m)
cells_height = 60            # cells over the container height
```

The boundaries are `ymin`, `xmin`, `xmax` (container), `roof`, `plate`,
`open_left`, `open_right`, `ymax` (the open air above) and `zmin`,
`zmax`. Check the grid before a run: `foehn flow CASE --check` prints the
cell count.

**Let the grid follow the plate.** The body and its springs are those of
[recipe 421](#relief-valve-deflagration); `grid = "block"` replaces the
morphing keys (`morphing`, `rigid` and `pin` are refused with it):

```toml
[mesh_motion]
body = "relief_plate"
grid = "block"               # one topology for the whole run, no remeshing
smooth_lift = 5e-4           # the smoother runs each 0.5 mm of lift (0: every change)
slide = true                 # roof top, vent sides, plate underside slide

[[mesh_motion.seal]]         # the two seal lines (x = 2.4 m and 3.6 m) across the gap
lower = [2.3999, 2.5, -1.0]
upper = [2.4001, 2.503, 1.0]
[[mesh_motion.seal]]
lower = [3.5999, 2.5, -1.0]
upper = [3.6001, 2.503, 1.0]
```

Every step the nodes go to the grid of the last smoothing moved by the
change of the transfinite interpolation since its lift (cheap, a few
milliseconds). Each time the lift has moved `smooth_lift` the variational
smoother runs, warm-started from that grid (about 1 s on 10 000 cells);
it also runs at once when a cell corner of the moved grid gets poor
(sine below 0.05). The log line of the deforming mesh names the grid,
and `result.json` (`transient.mesh_motion.body.block`) counts the
smoothings, their seconds, the guard's calls and the smallest corner
sine of the run. A grid that folds even after the smoother stops the run
with `MOV002`.

**Mind the time step.** The corner cells keep their 0.5 mm at every lift
(that is the point of the refinement), so a Courant limit of 0.8 makes
the steps after the lift-off short. The cold blowdown runs a fixed 20 µs
step (Courant numbers of about 10 in the corner cells, implicit);
the hydrogen case keeps the adaptive step of the morphing hero.

**Run and check:**

```sh
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/relief_valve_block_blowdown.toml --out output/relief_valve_block_blowdown
python3 -m tools.plot.relief_valve_block_mesh blowdown docs/figures/gallery output/relief_valve_block_blowdown
python3 tools/check/relief_valve_block_mesh.py
```

Gallery: [424](../gallery/moving-solids.md#relief-valve-block-mesh).

---

<a id="relief-valve-gpu"></a>
## 430. Run a body that moves the mesh on a GPU, and see where the time goes

**Build with the GPU backend** and the kernels for your GPU (compute
capability 7.0 or newer; `sm_75` for an RTX 2080):

```sh
python3 gpu/ptx-kernels/build.py sm_75
cargo build --release -p foehncraft-cli --features cuda
```

**Run the case on the GPU.** Any relief valve case of
[419](#relief-valve-flow), [421](#relief-valve-deflagration) and
[424](#relief-valve-block-mesh) runs with `--backend cuda` (or
`[run] backend = "cuda"`); on a machine with several GPUs pick one by its
UUID (`nvidia-smi -L`):

```sh
CUDA_VISIBLE_DEVICES=GPU-... target/release/foehn flow \
  examples/cases/flow/hydrogen_container_relief_valve_block.toml --backend cuda \
  --out output/hydrogen_container_relief_valve_block_gpu
```

The flow runs on the device; the body, the morphing or the block
smoother and the geometry stay on the host. The flame-speed closure of
the hydrogen cases runs on the CPU threads with the pressure of every
cell (`edm` and `table` as well); a stiff reactor (`laminar`, `pasr`,
`edc`) in the all-speed form is refused on a GPU (`CMP001`). One rank
only (`MOV010` for more).

**See where the time goes.** `flow.json` has
`transient.mesh_motion.host_seconds`, the wall time of moving the mesh and
rebuilding the solver on it (the host part); the rest of the run is the
flow. When it is a large share, the step is limited by the host: a
shorter `smooth_lift` costs more smoother calls, a longer one fewer.

**Check CPU = GPU** for the moving-mesh cases and the three valve cases
with one command; it also writes the summary for the chart:

```sh
CUDA_VISIBLE_DEVICES=GPU-... python3 tools/check/motion_gpu.py
python3 -m tools.plot.relief_valve_gpu docs/figures/gallery target/motion-gpu-check/valve_summary.json
```

Gallery: [430](../gallery/moving-solids.md#relief-valve-gpu).

---

<a id="piston-first-law"></a>
## 453. Read the work of a piston and the internal energy in the first law of a closed gas

**Nothing to switch on.** A transient case with the low-Mach closed volume
(`[energy] density = "variable"`, `thermodynamic_pressure =
"closed-volume"`, the pressure work on by default) gets the table of the
internal energy in every time step, with or without `[mesh_motion]`:

```toml
[energy]
initial = 300.0
density = "variable"
thermodynamic_pressure = "closed-volume"

[output]
history_every = 1     # every step a row of balance.csv; the run table sums the steps
```

**What the table says.** The log, `flow.md` and `result.json`
(`solves[].balance.first_law`, a step in W, and `first_law_run`, the run
in J) hold for the domain:

| Group | Rows |
|---|---|
| E_in, E_out | conduction and enthalpy through the boundaries, kinetic energy convected |
| E_source | `heat sources` (q''' of the case, without V dp₀/dt), reactions, radiation |
| E_work | `work on the moving wall` per moving boundary (the work of p₀), `pressure work` (of the kinetic energy) |
| dE/dt | `enthalpy`, `pressure, −p₀ V`, `kinetic energy` |
| inside | `of the heat sources: pressure work V dp₀/dt` (what the energy equation holds) |

The table is marked `internal_energy = true`. The parts are exact for
the time scheme: the work of a boundary is computed from the volumes its
faces sweep and from p₀ of the old levels, so the table closes like the
heat balance. A wall that only slides in its plane does no work.

**Check the work against a closed form.** For a slow adiabatic compression
of an ideal gas the run's E_work is (p₂V₂ − p₁V₁)/(γ − 1). One command
runs the piston of [recipe 296](#deforming-mesh) and judges it:

```sh
python3 tools/check/piston_first_law.py
```

or read the table of a run yourself:

```python
import json
s = json.load(open("output/adiabatic/result.json"))["solves"][0]
run = s["balance"]["first_law_run"][0]
work = sum(r["value"] for r in run["rows"] if r["name"] == "work on the moving wall")
print(run["internal_energy"], work, run["storage"], run["balance"])
```

**Where it does not apply.** The all-speed form (`density =
"compressible"`) has its own table of the total energy, with the same row
name ([recipe 397j](energy.md#all-speed-moving-mesh)). An open domain on a
deforming mesh keeps the enthalpy table: there the work of p₀ is part of
the enthalpy that the open boundaries carry. On ranks the closed volume
keeps the enthalpy table too, with V dp₀/dt inside `heat sources`. In
`balance.csv` the columns `E_source`, `E_work` and `dE_dt` of a closed
volume follow this table.

Gallery: [453](../gallery/moving-solids.md#piston-first-law).

---

<a id="structure-coupling"></a>
## 529. Let the flow bend an elastic structure: a reed, a flag, a flexible wall

**Write the structure as its own case.** It is a normal
[structural case](../cases/structure.md): run it alone first with
`foehn call structure.run` to see its weight, its first frequency and its
contacts. Name the points whose motion you want to follow:

```toml
[points]
tip = [0.03, 0.3e-3, 0.0]
```

**Name it in the flow case.** The walls in `boundaries` are the wet surface
of the structure in the mesh at rest:

```toml
[mesh_motion]
structure = "reed"

[[structures]]
name = "reed"
case = "../structure/fsi_reed_valve.toml"
boundaries = ["reed"]
width = 1.0                  # 2D: the width the structural case models (m)

[solver]
outer_iterations = 2         # 2 or 3: the pressure follows the moving wall
```

**Run it:**

```sh
foehn flow examples/cases/flow/fsi_reed_valve.toml --out output/reed
```

`structure_reed.csv` shows the lift, the forces and the number of passes
per step. Three to six passes are normal.

**Steady answer.** With `mode = "static"` the structure takes its static
deflection in every step, and `release` holds it until the flow has
developed (`fsi_flag.toml`).

**When something goes wrong**

| What you see | What helps |
|---|---|
| `MOV013`, the coupling diverges | a smaller time step; a smaller `relaxation` for the first pass; `reuse = 0` when the flow changes fast |
| `MOV014`, steps stop at `max_iterations` | tighter `[solver.pressure] tolerance`: the passes cannot agree better than the flow is solved |
| the mesh folds at a tip (`MOV002`, or `MOV014` says so) | a larger `[mesh_motion] stiffness`, a coarser mesh around the tip, or a stop that limits the lift |
| the motion is a few per cent slow or late | `outer_iterations = 3`, then a smaller time step |

**Mesh.** `tools/mesh/fsi_su2.py` writes the two meshes of the examples;
start from it for your own reed. Keep three or more cells in the smallest
gap, and leave a gap also where the valve is closed.

**Check everything at once** (about 15 minutes):

```sh
python3 tools/check/structure_coupling.py
```
<a id="relief-valve-detonation"></a>
## 530. Run a detonation or a blast wave on the explicit path

**When to take it.** For waves whose time step is that of the sound
anyway: blast waves, strong shocks, detonations, fast flames. For slow
flow, walls with friction and heat, turbulence, steady states or a GPU
stay with the all-speed form (`density = "compressible"` alone).

**Switch the path on.** One key; the mesh, `[[bodies]]`,
`[mesh_motion]`, probes and field files stay as they are:

```toml
[energy]
density = "compressible"

[compressible]
method = "explicit"
courant = 0.5                # acoustic Courant number of the step (default)
```

The step follows from `courant`; `[time]` gives `end_time`, and `scheme`
is not read. Walls are smooth and adiabatic, a `static-pressure-outlet` is
open air at its pressure and the start's temperature and composition. What
the path does not run with (viscosity models, gravity, radiation, sprays,
ranks, a GPU, ...) it refuses with CMP001 and the name of the key.

**Try it on a shock with an exact solution** (a second of run time):

```sh
foehn flow examples/cases/flow/shock_tube_mach5.toml --out output/shock_tube_mach5
```

**Let hydrogen detonate.** Take the flame-speed closure of
[recipe 421](#relief-valve-deflagration) and add the ignition of
shocked gas:

```toml
[species]
names = ["H2", "O2", "H2O", "N2"]

[chemistry]
mechanism = "hydrogen-global-1"
interaction = "flame-speed"

[chemistry.deflagration]
laminar_speed = 2.1

[chemistry.detonation]       # ignition delays of konnov-h2, ships with foehn
excitation_time = 1.0e-6     # s, the time a cell burns in (default)
```

Start the wave with a hot, compressed pocket in the start fields. It must
be strong and large enough, or its shock runs ahead without igniting
anything: 2 cm at 50 bar and 3000 K start a tube; 5 cm at 30 bar and
2500 K do not; the container needs 30 cm at 100 bar to detonate at once.

```toml
[initial]
pressure = "if(sqrt(x^2 + (y - 0.8)^2) < 0.3, 1.0e7, 101325.0)"

[energy]
initial = "if(sqrt(x^2 + (y - 0.8)^2) < 0.3, 3000.0, 300.0)"
```

**Read the result.** The report gives the first ignition, the highest
pressure with its place and time, the defects of mass and energy, and the
exact Chapman–Jouguet state of the start mixture: in a tube the wave must
run at that speed. The field `ignition_time` holds when each cell
ignited, `peak_pressure` the highest pressure it saw, `induction_progress`
how close the fresh gas is to ignition.

```sh
foehn flow examples/cases/flow/detonation_tube.toml --out output/detonation_tube
python3 -m tools.plot.detonation tube docs/figures/gallery output/detonation_tube
foehn flow examples/cases/flow/hydrogen_container_detonation.toml --out output/hydrogen_container_detonation
python3 -m tools.plot.detonation container docs/figures/gallery output/hydrogen_container_detonation
```

**A valve on this path.** Give the gap under the seated plate a height
that suits the mesh (2 cm in the container): a face of
`[[mesh_motion.seal]]` is open by the share lift/(lift + gap), so the leak
is that of the real lift, and no thin cells set the time step. Keep an
eye on the time step in the log while the plate lifts: when it falls to a
tenth, the morphing is about to fold a cell beside the plate; lower the
stop or give those cells more height.

**Another ignition table.** `cargo run --release -p foehncraft-flow
--example detonation_table` writes the table of the detailed mechanism
again.

**Limits.** Hydrogen in air only; the cellular structure of a detonation
is not resolved; a demonstration, not a validated blast load.

**Check the whole feature with one command:**

```sh
python3 tools/check/relief_valve_detonation.py
```

Gallery: [530](../gallery/moving-solids.md#relief-valve-detonation).

<a id="relief-valve-flame-to-detonation"></a>
## 531. Let a flame turn into a detonation

**The physics in the case file.** Take the case of
[recipe 530](#relief-valve-detonation) with both `[chemistry.deflagration]`
and `[chemistry.detonation]`, and start it with a burnt kernel at the
pressure of the rest instead of a compressed pocket:

```toml
[energy]
initial = "if(sqrt((x - 0.3)^2 + (y - 0.8)^2) < 0.08, 2400.0, 300.0)"

[species]
names = ["H2", "O2", "H2O", "N2"]
# ... burnt gas in the kernel, 30 vol% hydrogen in air around it
```

Four cells of radius are enough for the kernel to grow.

**Obstacles.** A flame in an empty box does not get fast enough. Take
blocks out of the mesh and give them a name:

```toml
[mesh.generate]
remove = [
  { lower = [1.0, -1.0, -1.0], upper = [1.6, 1.5, 1.0], name = "cargo" },
]
```

**The burning speed decides.** The flow between the stacks wrinkles the
flame on scales the mesh does not see. `wrinkling` stands for it; it grows
with the distance from the ignition point:

```toml
[chemistry.deflagration]
laminar_speed = 2.1
wrinkling = { ignition = [0.3, 0.8, 0.01], radius = 0.1, max_wrinkling = 16.0, exponent = 0.8 }
```

It is a set value: run the case with two or three of them and report the
range, not one time of transition. Up to 6 no detonation started in this
container on cells of 4 cm.

```sh
foehn flow examples/cases/flow/hydrogen_container_ddt.toml --out output/hydrogen_container_ddt
python3 -m tools.plot.detonation ddt docs/figures/gallery output/hydrogen_container_ddt
```

**Is it a detonation?** The log says where the first gas ignites by itself
and whether its pressure lies above the Chapman–Jouguet pressure. That is
the state of one cell. A detonation is a front that keeps running: look at
`ignition_time` over the length (its slope must be close to the
Chapman–Jouguet speed in the report) and at the split of the burnt
hydrogen between the flame and self-ignition. The script above fits the
speed in the last metre.

**Limits.** As in recipe 530. The case shows a mechanism; it does not
predict a transition.

**Check it with one command:**

```sh
python3 tools/check/relief_valve_detonation.py --only cargo
```

Gallery: [531](../gallery/moving-solids.md#relief-valve-flame-to-detonation).

<a id="relief-valve-3d"></a>

## 533. Take a relief valve to three dimensions

**From 2D to 3D in the case file.** The explicit path has no switch for the
dimension. Give the box of the mesh a width with more than one layer of cells,
give every block a range in z, and halve what the middle plane halves:

```toml
[mesh.generate]
upper = [6.0, 5.0, 1.2]        # half of 2.4 m
cells = [150, 100, 30]
remove = [
  { lower = [2.32, 2.52, -1.0], upper = [3.68, 2.56, 0.68], name = "plate" },
  { lower = [1.0, -1.0, 0.16], upper = [1.6, 1.52, 2.0], name = "cargo" },   # an aisle to z = 0.16
]

[boundary.zmin]
type = "symmetry"

[[bodies]]
mass = 20.0                    # half of the plate
```

Mass, springs, damper and preload in the case are those of the half; the
force and the lift in `body_<name>.csv` belong to them. Check that every block
ends on a line of the mesh: 4 cm cells need multiples of 4 cm.

**The seal has three sides.** The plate rests on the edge of the vent, so
the interior faces that close are a box on the left, one on the right and one
along the width (`[[mesh_motion.seal]]` three times). The plate must stay on
its seat with no gas leaving the vent before the lift-off; the run says how
many faces it closed (`seal_faces`).

**A long lift.** For a plate that lifts off a flat seat take

```toml
[mesh_motion]
body = "relief_plate"
morphing = "column"
```

Only nodes in the columns above and below the plate move, along the axis of
the body. The lift may use most of the space above the plate; the first wall
beside the plate limits how far the motion reaches sideways. For a body between
walls that are not flat, keep `harmonic`.

**Springs from the wire.** Compute one spring with
[recipe 532](structure.md#coil-spring) and copy its table into
`[[bodies.springs]]`, times the number of springs (here two of four for the
half); `mass` too, `mass_share` as it is.

**Try it short first.** 378 000 cells take 0.3 s per step on 4 cores. The first
60 µs show whether the seal holds and which time step the cells allow:

```sh
foehn flow examples/cases/flow/hydrogen_container_3d.toml --out output/try --set time.end_time=6e-5
```

A snapshot has 126 MB: choose `fields_interval` for the disk. If the end comes
too early, go on from the restart file instead of starting again:

```sh
foehn flow examples/cases/flow/hydrogen_container_3d.toml --out output/hydrogen_container_3d \
  --set run.restart='"output/first/restart.h5"' --set time.end_time=0.033
```

**Pictures.** `tools/plot/container_3d.py` needs `pyvista`; on a machine without
a screen install OSMesa or EGL as well (`libosmesa6 libegl1` on Ubuntu).

```sh
python3 -m tools.plot.container_3d output/hydrogen_container_3d output/relief_valve_coil target/pictures
```

`--at 28.4` draws one picture at that time (ms).

**Check it with one command:**

```sh
python3 tools/check/relief_valve_3d.py          # tests, springs, the first millisecond, a picture
python3 tools/check/relief_valve_3d.py --full   # the whole case as well
```

Gallery: [533](../gallery/moving-solids.md#relief-valve-3d).

<a id="container-hero-video"></a>

## 588. Render a run of the loaded container as a video

`tools/render/container_hero/` turns the run of
[533](#relief-valve-3d) into a video. It needs Python 3 with numpy, h5py,
matplotlib and pillow, `ffmpeg`, and [Blender](https://www.blender.org)
4.5 LTS (the last release with a build for Intel Macs). Nothing of it is
needed to compute.

Run the case with more snapshots than it asks for, so that the slow motion is
smooth, and keep only what the video draws (`--watch --delete` converts and
removes each snapshot while the run goes on):

```sh
cargo build --release -p foehncraft-cli
T=$(python3 -m tools.render.container_hero.fields --times)
target/release/foehn flow examples/cases/flow/hydrogen_container_3d.toml --out output/hero/run --set "output.fields_times=$T" &
sleep 30 && python3 -m tools.render.container_hero.fields output/hero/run output/hero/frames --watch --delete
wait
target/release/foehn call structure.coilcurve --input examples/cases/tools/relief_valve_coil.json
```

Then look at a few stills, render the video and encode it. Both renders go on
where they stopped.

```sh
export BLENDER=/Applications/Blender.app/Contents/MacOS/Blender
python3 -m tools.render.container_hero.movie stills output/hero/frames output/relief_valve_coil output/hero
python3 -m tools.render.container_hero.movie video output/hero/frames output/relief_valve_coil output/hero
python3 -m tools.render.container_hero.movie encode output/hero/frames output/relief_valve_coil output/hero
```

The video has 447 pictures of 1280 x 720; on 8 cores (i9-9900K) rendering
takes about two hours and the run 24 minutes. `--samples`, `--size` and
`--fps` trade time against quality: the denoiser made 4 samples look like 8.
The cameras, the parts and their times are at the top of `movie.py`, the look
of the flame is `LOOK` in `volume.py`.

**In 4K on an NVIDIA GPU of another machine.** `gpu_remote.py` runs where the
frames are (with ffmpeg), reaches the GPU machine by ssh, renders there with
OptiX and fetches only the finished video. All dependencies go into `~/.venv`
there, without root rights; Blender 4.5 LTS is downloaded on the first call.
`--test` stops after five stills and an estimate:

```sh
python3 tools/render/container_hero/gpu_remote.py HOST --gpu "RTX 4000" --test
python3 tools/render/container_hero/gpu_remote.py HOST --gpu "RTX 4000"
```

The video is `target/hero/gpu/hero.mp4` (`--work` names another folder than
`target/hero` for the frames and the coil shapes). On a Quadro RTX 4000 the
447 pictures of 3840 x 2160 took three hours with 16 samples a pixel; 128
samples and the full look (`--samples 128 --look '{}'`) take about five times
as long and differ by about two grey levels of 255 in two stills compared.
The README shows this 4K render scaled down (the animated picture is
`hero.webp` itself):

```sh
ffmpeg -i target/hero/gpu/hero.mp4 -vf scale=1920:1080:flags=lanczos -c:v libx264 -pix_fmt yuv420p -crf 21 -preset slow -movflags +faststart assets/readme/hero_container.mp4
cp target/hero/gpu/hero.webp assets/readme/hero_container.webp
```

The first copy of the 12 GB of frames is compressed. The render goes on when
the connection drops; the same call picks it up again.

**Check it with one command** (a short run, the tools, one picture):

```sh
python3 tools/check/container_hero.py --blender "$BLENDER"
```

Gallery: [588](../gallery/moving-solids.md#container-hero-video).

