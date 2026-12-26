# Moving meshes and solids

Part of the [Example gallery](../gallery.md): meshes whose nodes move in time, and later solids moved by the fluid (L22, L52, L53; [moving solids plan](../assessments/moving-solids-reed-valves-plan.md), D286 to D292), and the moving mesh of engine in-cylinder flow (L55, D404 to D413).

| # | Example | Stage | Feature |
|---|---|---|---|
| 296 | [A piston compresses a closed gas volume on a deforming mesh](#deforming-mesh) | MS0 (D91, L22) | `[mesh_motion]`, swept volumes, moving walls, closed volume |
| 307 | [A breathing channel on three ranks, continued from a restart file](#deforming-mesh-ranks) | MS0 part 2 (D91, D93) | `[run] rank_count`, restart files of a moving mesh, GPU check |
| engine-motion-bundle | [A motion bundle moves the mesh: a piston on a crank, and the mesher's valve replayed](#engine-motion-bundle) | EN0 (L55, D404, D405) | `[mesh_motion] bundle`, `[engine]`, `foehn motion replay`, `foehn motion example` |
| engine-epoch-handover | [A run changes its mesh five times: the hand-over at the events of a motion bundle](#engine-epoch-handover) | EN1 (L55, D404) | transfer files of a bundle, `events.csv`, `foehn motion example --layers`, restart and ranks across events |
| 593 | [A valve closes, the cylinder is compressed on its own, the valve opens again](#engine-valve-closure) | EN2 (L55, D404) | seals and regions of a motion bundle (format 0.4), `p0_<region>`, `[engine] max_pressure_jump`, `foehn motion example --valve`, MOV015, MOV016 |
| 606 | [Five cycles of an engine, planned, run and compared in degrees of crank angle](#engine-crank-angle) | EN3 (L55, D404) | `[engine] cycles`, `end_angle`, `step_angle`, `fields_angles`, `fields_angle_interval`, `[engine.cylinder]`, `engine.csv`, column `crank_angle`, `foehn engine estimate`, `foehn engine report`, tools `engine.estimate`, `engine.report`, ENG001 to ENG003, `tools/check/engine_crank_angle.py` |
| @@PR2@@ | [A cylinder at 5 bar blows down through its opening valve](#engine-blowdown) | engine track (L55, D404, D407) | `density = "compressible"` on a motion bundle with events, `events.csv` `total_energy_before`, `total_energy_after` |
| @@PR3@@ | [Two engine flows against measurements: a tumbling vortex and the jet around a valve](#engine-measurements) | EN4 (L55, D404) | `foehn motion example --gate`, `--fixed-valve`, `tools/plot/engine_square_chamber.py`, `tools/plot/engine_fixed_valve.py`, large-eddy simulation on a mesh that changes its layers |
| 606 | [Five cycles of an engine, planned, run and compared in degrees of crank angle](#engine-crank-angle) | EN3 (L55, D404) | `[engine] cycles`, `end_angle`, `step_angle`, `fields_angles`, `fields_angle_interval`, `[engine.cylinder]`, `engine.csv`, column `crank_angle`, `foehn engine estimate`, `foehn engine report`, tools `engine.estimate`, `engine.report`, ENG001 to ENG003, `tools/check/engine_crank_angle.py` |
| 417 | [A relief plate on a spring law pops off at its preload, strikes the stop and reseats](#relief-valve-body) | RV1 (L52, MS2 core, D288) | `[[bodies]]`, `[[bodies.springs]]` (linear, progressive, conical, table, expression, damper, friction), `[bodies.spring_law]` series/parallel, `foehn body run`, `foehn body spring-curve`, tools `body.run`, `body.springcurve`, `tools/check/relief_valve_body.py` |
| 419 | [The gas of a box lifts a relief plate off its seat, the mesh follows, the seal closes again](#relief-valve-flow) | RV2 (L52, MS1 and MS3 in part, D286 to D288) | `[[bodies]] boundary` in a flow case, `[mesh_motion] body`, `morphing`, `rigid`, `[[mesh_motion.seal]]`, `body_<name>.csv`, MOV010, MOV011, `tools/check/relief_valve_flow.py` |
| 421 | [Lean hydrogen burns in a container and blows a spring plate off its roof vent](#relief-valve-deflagration) | RV4, RV5 (L52, D288) | `[chemistry] interaction = "flame-speed"`, `[chemistry.deflagration]`, mechanism `hydrogen-global-1`, `[[bodies.springs]] mass`, `mass_share`, `tools/check/relief_valve_deflagration.py` |
| 424 | [A relief plate lifts on a block grid of one topology that a variational smoother keeps valid during the run](#relief-valve-block-mesh) | BV2, BV3 (L52, D286) | `[mesh.block]`, `[mesh_motion] grid = "block"`, `smooth_lift`, `slide`, KoflCraft crate `block-smoother`, `tools/check/relief_valve_block_mesh.py` |
| 430 | [The relief valve runs on a GPU: the flow on the device, the body and the mesh motion on the host](#relief-valve-gpu) | RV2g (L52, D286) | `[run] backend = "cuda"` with `[mesh_motion] body`, `tools/check/motion_gpu.py` |
| 453 | [The work of a piston in the first law of a closed gas: internal energy, heat to the walls and the open p–V loop](#piston-first-law) | L22, D88, D119 | first-law rows `work on the moving wall`, `pressure, −p₀ V`, `enthalpy` of the low-Mach closed volume, `tools/check/piston_first_law.py` |
| 529 | [Water bends a steel reed open and lets it close, and an elastic flag behind a cylinder](#structure-coupling) | MS6 (L53, D289 to D292) | `[[structures]]`, `[structures.coupling]`, `[mesh_motion] structure`, `stiffness`, MOV012 to MOV014, `structure_<name>.csv`, `tools/check/structure_coupling.py` |
| 530 | [A detonation crosses the container before the relief plate has opened](#relief-valve-detonation) | RV6 (L52, D560, D561) | `[compressible] method = "explicit"`, `courant`, `[chemistry.detonation]`, `tools/check/relief_valve_detonation.py` |
| 531 | [A flame between stacks of cargo turns into a detonation](#relief-valve-flame-to-detonation) | RV7 (L52, D561) | `[chemistry.deflagration] wrinkling`, `[chemistry.detonation]`, `tools/plot/detonation.py ddt` |
| 533 | [A container in 3D: a detonation under a plate on four coil springs](#relief-valve-3d) | RV8 (L52, D286, D560) | `[mesh_motion] morphing = "column"`, `tools/plot/container_3d.py` |
| 588 | [The loaded container as a rendered video: flame, detonation and relief plate](#container-hero-video) | RV8 (L52) | `tools/render/container_hero/`, Blender 4.5 LTS |

---

<a id="deforming-mesh"></a>
## 296. A piston compresses a closed gas volume on a deforming mesh

<img src="../figures/gallery/motion_piston.png" alt="Three panels of the piston. Left: the pressure p₀ against the volume over one crank period on logarithmic axes; the adiabatic run lies on the grey isentrope p₀V^γ from 101 kPa at full volume to 705 kPa at a quarter of it and back; the run with walls at 300 K stays below it, reaches 572 kPa and ends at 90 kPa, an open loop. Middle: the temperature of the cooled run at the top dead centre on the compressed mesh, a warm core near 500 K and cool layers along the four walls, with white velocity arrows pointing towards the piston at the top. Right: the error of p₀ against the time step on logarithmic axes, at the top dead centre and after the whole period, both parallel to a dashed Δt² line." width="800" height="235">

The mesh deforms with a node displacement given as an expression of the
node's place in the mesh file and of time (`[mesh_motion] displacement`,
D53). Every step the solver moves the nodes, recomputes the geometry and
gives every face its swept volume δV_f, the volume the face sweeps on its
way from the old to the new nodes (D91). The swept volumes of a cell close
exactly: Σ ±δV_f = V^(n+1) − V^n to round-off, on hexahedra, tetrahedra,
polyhedra and mixed meshes (the space conservation law, Demirdžić & Perić
1988). Convection uses the flux relative to the moving face, the time terms
use the volume of each time level (V^n and V^(n−1) for BDF2), and walls move
with their nodes.

`motion_piston_adiabatic.toml` is the evenly compressed cylinder of L22: a
gas column 2 cm wide and 4 cm high, closed by adiabatic walls; the top wall
is a piston that moves with a crank down to a quarter of the height and back
in 1 s, and every node moves in proportion to its height. The gas is the
closed volume of stage 7c (low-Mach variable density, p₀ from its fixed mass
and the volume of the moved mesh, heated by the pressure work V dp₀/dt). A
slow adiabatic compression is isentropic, p₀ V^γ = const with γ = 1.39983:

| | p₀ (kPa) | exact (kPa) | error |
|---|---|---|---|
| top dead centre (t = 0.5 s, V = V₀/4), 100 steps per period | 705.03 | 705.50 | 6.6·10⁻⁴ |
| after the period (t = 1 s) | 101.323 | 101.325 | 1.8·10⁻⁵ |

The error falls with Δt² (BDF2): halving the step from 0.02 s down to
0.0025 s divides it by 4.13, 4.06 and 4.02 at the top dead centre, and
after the period it falls from 1.5·10⁻⁴ to 2.9·10⁻⁷. The mass stays to
10⁻¹⁵ and the heat book of every step closes to 10⁻¹⁴.

`motion_piston_cooled_walls.toml` holds all walls and the piston at 300 K
(40 × 80 cells, 30 s). Thermal boundary layers grow along the walls; at the
top dead centre the core is near 500 K and p₀ is 572 kPa instead of 706 kPa.
The heat the walls take out opens the p–V loop: the expansion ends at
90.4 kPa, 11 % below the start.

<img src="../figures/gallery/motion_free_stream.png" alt="Two panels of the free-stream check. Left: a channel mesh of 20 by 10 cells whose inner nodes swing in a wavy pattern at the largest swing, coloured by the logarithm of the deviation of the velocity from the uniform 1 m/s; the cells show a random mix of values between 10⁻¹⁷ and 10⁻¹⁵ without a pattern. Right: the momentum and continuity residuals of every step over 0.5 s, flat between 10⁻¹⁶ and 3·10⁻¹⁶, with the worst closure of the space conservation law as a dashed line near 10⁻¹⁵." width="800" height="258">

`motion_free_stream.toml` is check MS0.1: a uniform flow of 1 m/s through a
channel on a perturbed mesh whose inner nodes swing by up to 3 cm (cell
volumes between 0.77 and 1.25 of their size in the mesh file). On the
moving mesh the flow stays uniform to round-off: the velocity deviates by at
most 1.3·10⁻¹⁵ m/s, the residuals stay below 3·10⁻¹⁶. The test does the same
on tetrahedral and polyhedral meshes and with BDF1, BDF2 and Crank–Nicolson.

**Limits of stage MS0.** The motion is prescribed; a mesh-motion solver and
bodies moved by the fluid are MS1 and MS2. The geometry and the solver setup
are rebuilt every step (an AMG setup per step). Restart files and ranks came
with part 2 ([gallery 307](#deforming-mesh-ranks)); turning zones, regions, sprays, immersed bodies, periodic boundaries, an
error-controlled time step and level sweeps are refused (MOV001); only walls
move with the mesh, other boundaries may only slide in their plane (MOV003);
a closed volume of constant density cannot be compressed (MOV004). Turbulence
models and passive scalars run on the moving mesh but are not yet checked
against a reference.

Reproduce (the adiabatic piston and the free stream take seconds, the cooled
piston half a minute, the sweep about a minute):

```sh
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/motion_piston_adiabatic.toml --out output/adiabatic
target/release/foehn flow examples/cases/flow/motion_piston_cooled_walls.toml --out output/cooled
for dt in 0.02 0.01 0.005 0.0025; do for end in 0.5 1.0; do
  target/release/foehn flow examples/cases/flow/motion_piston_adiabatic.toml \
    --out output/sweep/dt${dt}_end${end} --set time.time_step=$dt --set time.end_time=$end
done; done
target/release/foehn flow examples/cases/flow/motion_free_stream.toml --out output/free \
  --set 'output.fields_times=[0.125]' --set output.history_every=1
pip install matplotlib h5py numpy
python3 -m tools.plot.mesh_motion docs/figures/gallery output/adiabatic output/cooled output/sweep output/free
```

Recipe: [296](../recipes/moving-solids.md#deforming-mesh). Case files: `examples/cases/flow/motion_piston_adiabatic.toml`, `motion_piston_cooled_walls.toml`, `motion_free_stream.toml`.

---

<a id="deforming-mesh-ranks"></a>
## 307. A breathing channel on three ranks, continued from a restart file

<img src="../figures/gallery/motion_channel_ranks.png" alt="Three panels of the breathing channel. Left: the speed in a channel 2 m long and 0.5 m high on a mesh whose inner nodes are swung into gentle waves, slow blue and green layers along the two walls and a fast red core near 1.4 m/s; two white wavy lines cross the channel at about x = 0.67 m and 1.33 m, the cuts between the three ranks. Middle: a yellow stripe of dye entering at the middle of the inlet and spreading slightly as it reaches the outlet. Right: the axial velocity at a probe in the middle against time, rising from 1.0 to 1.38 m/s; a thick blue line for one rank, a thin orange line for three ranks on top of it, and black dots from a dashed restart line at 0.75 s onwards, all on the same curve." width="800" height="185">

Stage MS0 part 2 makes the deforming mesh of [296](#deforming-mesh) run on
ranks and restart, with the same bitwise rules as a fixed mesh (D42, D93).

`motion_channel_ranks.toml` is a channel 2 m × 0.5 m between two walls at
Re = 100 with a plug inflow of 1 m/s and a stripe of dye. Its inner nodes
swing back and forth by up to 3 cm in both directions (6 periods in 1.5 s,
cell volumes between 0.80 and 1.21 of their size in the mesh file); the
walls, the inlet and the outlet stay in place. The case runs on three
ranks (`[run] rank_count = 3`):

- **Ranks.** Every rank moves the whole mesh, as with the sliding mesh by
  imprinting ([gallery 305](meshes.md#run-ranks-imprint)). The partition of the start stays
  for the whole run (the cells keep their numbers, the white cuts move with
  the nodes); the geometry and the swept volumes of each rank's part are
  taken from those of the whole mesh. Every rank therefore solves bitwise
  the cells of the one-rank run, and rank 0 writes every file (fields,
  history, probes, balances, walls, restart files) byte for byte as one
  rank does.
- **Restart.** The restart file of a deforming mesh holds the nodes of the
  current time level, the cell volumes Vⁿ and Vⁿ⁻¹, the volume each face
  swept in the last step (BDF2 needs it) and the range of the volume
  ratios, as the optional geometry datasets of D91. A run continued from
  `restart_000075.h5` (t = 0.75 s, written on three ranks) starts on the
  mesh of that time and ends bitwise as the run without the interruption,
  on two ranks and on one. A restart whose nodes the displacement does not
  put there (a changed `[mesh_motion]`) is refused (MOV001).
- **GPU.** The grid flux, the relative flux and the volumes of the old
  levels are operations of the flow device, which runs the same kernel
  bodies on the CPU and the GPU (D31). CI has no GPU: the notebook
  `tools/notebooks/motion_colab.ipynb` (`python3 -m tools.bench.motion_cloud`)
  runs the free stream, this channel with its restart and the adiabatic
  piston on the CPU and on a Colab GPU and compares them (to rounding,
  since the CPU sums exactly and the GPU keeps its block sums, MPI step W2).

**Limits.** Every rank moves the whole mesh and rebuilds its part every
step: on this small mesh three ranks take about five times as long as one
(a scalable motion of the parts comes with the mesh-motion solver, MS1).
The variable density of stage 7c has no restart yet, so the closed-volume
piston does not restart and does not run on ranks before that work (the
variable density on ranks is PR #303). On the GPU the solver is built again
every step, with its device setup.

Reproduce (seconds):

```sh
cargo build --release -p foehncraft-cli
F=examples/cases/flow/motion_channel_ranks.toml
target/release/foehn flow $F --ranks 1 --out output/one --set 'output.fields_times=[1.0625]'
target/release/foehn flow $F --out output/three --set 'output.fields_times=[1.0625]'
target/release/foehn flow $F --ranks 2 --restart output/three/restart_000075.h5 --out output/cont
cmp output/one/fields.vtkhdf output/cont/fields.vtkhdf && echo bitwise
pip install matplotlib h5py numpy
python3 -m tools.plot.mesh_motion_ranks docs/figures/gallery output/one output/three output/cont
```

Recipe: [307](../recipes/moving-solids.md#deforming-mesh-ranks). Case file: `examples/cases/flow/motion_channel_ranks.toml`.

---

<a id="engine-motion-bundle"></a>
## engine-motion-bundle. A motion bundle moves the mesh: a piston on a crank, and the mesher's valve replayed

<img src="../figures/gallery/engine_bundle_piston.png" alt="Left: four views of the mid-plane of a box-shaped chamber between a head on the left and a grey piston on the right, at crank angles 180, 270, 315 and 360 degrees. The piston stands at 95.6, 58.9, 25.3 and 9.6 mm from the head; the 12 cell layers between them are squeezed evenly, and each view has one colour for the density of the gas: blue at 1.18, cyan at 1.91, yellow at 4.44 and red at 11.77 kg/m³. Right, top: the pressure p₀ against the volume on logarithmic axes; the run lies on the grey isentrope from 101 kPa at full volume to 2541 kPa at a tenth of it. Right, bottom: the difference of p₀ to the isentrope over the crank angle for three time steps; it is largest near the top dead centre, minus 0.105 percent, minus 0.026 percent and minus 0.0066 percent at 360 degrees, and returns to zero at 540 degrees." width="800" height="513">

For engine in-cylinder flow the mesh is moved by the mesher's plan, not by
an expression (D404, D405). KoflCraft writes a **motion bundle**: a
directory with `motion.json` and one mesh per epoch that carries a weight
per node and body. Inside an epoch every node follows the bodies by

    x(θ) = x₀ + Σ_b w_b · (s_b(θ) − s_b(θ_rest)) · a_b

with the scalar law s_b of the body (a crank-slider, a harmonic or a table
of the crank angle θ) and its axis a_b. A node of the piston has the weight
1, a node of the head 0, the nodes in between slide along the liner. The
solver reads the bundle (`[mesh_motion] bundle`), turns the time into the
crank angle (`[engine] speed`, `start_angle`), moves the nodes on the motion
device and takes the geometry and the swept volumes of the faces from it;
everything else is the deforming mesh of stage MS0
([gallery 296](#deforming-mesh)): the space conservation law holds to
round-off and the walls of a body move with the velocity of its law.

`engine_piston_bundle.toml` runs the bundle `examples/bundles/piston_box`
(written by `foehn motion example`): a chamber of 86 × 86 mm between the
head and a piston with 86 mm stroke on a 148 mm rod, compression ratio 10,
12 × 10 × 10 hexahedra stored at the bottom dead centre, at 1200 rev/min.
The closed gas volume between adiabatic walls must stay on the isentrope:

| | p₀ (kPa) | exact (kPa) | error |
|---|---|---|---|
| top dead centre (360°), Δt = 0.25 ms (100 steps per stroke) | 2541.49 | 2544.17 | −1.05·10⁻³ |
| the same with Δt = 0.125 ms and 0.0625 ms | 2543.49, 2544.00 | 2544.17 | −2.6·10⁻⁴, −6.6·10⁻⁵ |
| after the revolution (540°), Δt = 0.25 ms | 101.328 | 101.325 | 3.2·10⁻⁵ |

The error falls by four with half the time step (BDF2); the mass stays to
10⁻¹⁵. `engine_piston_expression.toml` is the same chamber with the motion
written as an expression (stage MS0): p₀, the volume and the mass of the
two runs agree to 7·10⁻¹⁵ in every step but the last, so the run driven by a
bundle is the run of stage MS0. In the last step the piston stands at the
bottom dead centre and the gas is at rest; the continuity residual, scaled
with a mass flow that vanishes, then stays at the tolerance of 10⁻¹⁰ of the
outer iterations, round-off decides when the step ends (12 and 18 outer
iterations in the two runs), and p₀ agrees to 4·10⁻¹¹ there.

<img src="../figures/gallery/engine_piston_layers.png" alt="Three panels at 270 degrees of crank angle. Left: the mid-plane of the chamber with the head on the left and a grey piston on the right moving at 5.40 m/s; the twelve cell layers are coloured in even vertical stripes from blue (gas at rest) at the head through green and yellow to red (5.2 m/s) at the piston. Middle: the gas speed towards the head over the position x/H, a straight grey line from zero to 5.4 m/s for the exact even compression; twelve blue dots lie on the line; of the twelve hollow red squares of the solver before the correction ten lie on the line, the eleventh lies above it at 4.9 m/s and the last one, at the piston, far below at 2.7 m/s. Right: the pressure over x/H, a grey parabola rising by 10.6 Pa from the head to the piston for the exact accelerated gas column; the blue dots lie on it, the last hollow red square lies above it at 11.6 Pa." width="800" height="276">

**The gas at the piston.** The fluid at a wall has the acceleration of the
wall, so at a wall that accelerates along its normal the momentum equation
gives the pressure the normal gradient ∂p/∂n = −ρ a_w·n. The least-squares
pressure gradient of the wall cells takes this in the row of the wall face
(the balanced-force arrays of D154; the acceleration is the second
difference of the wall's position over the time step, for a bundle from the
motion law of the body). Until 2026-12-04 that row said zero, as for a wall
at rest, since stage MS0: the pressure gradient of the cells at the piston
was about half of the true one and so was their velocity. For the even
compression of this case the exact flow is u = (x/H) dH/dt with the pressure
of an accelerated gas column, ∂p/∂x = −ρ (x/H) d²H/dt². At 270° (the piston
at 5.40 m/s):

| | before | now | exact |
|---|---|---|---|
| gas velocity in the cell layer at the piston (m/s) | 2.719 | 5.176 | 5.178 |
| largest deviation of a layer from the exact velocity | 47 % | 0.05 % | |
| kinetic energy of the gas (mJ) | 3.435 | 4.041 | 4.040 |
| pressure rise from the head layer to the piston layer (Pa) | 11.59 | 10.68 | 10.62 |
| rest of the kinetic-energy book over the compression, of the piston's work | 4.3 % | 0.23 % | |

The pressure on the face of such a wall, which the piston force and the
energy book take, has the same normal gradient (the mean of the cell's and
the wall's over the normal distance). p₀, the mass and the density are the
same to 10⁻⁹; walls at rest, among them the side walls here, whose nodes
only slide, get no such row, and cases without a wall that accelerates
keep their results bit for bit (the output files compared byte for byte
before and after: `cavity_re100`, `natural_convection_cavity_ra1e5`,
`vd_cavity_large_dt`, `vof_dam_break`, and on a deforming mesh
`motion_free_stream` and `motion_channel_ranks`, whose walls are at rest).
At the bottom dead centre, where the piston stands still, the gas is now
at rest: the largest Courant number of that step is 0.0004 instead of 0.074,
and over the revolution 0.069 instead of 0.160.
Over the full revolution the kinetic-energy book
still warns (BAL003), now at −1.3 µJ instead of −1.25 mJ: the work the
piston puts in (6 mJ up to 270°) comes back, the net work of the cycle is
only 0.1 mJ, and the rest of the discretisation is 1.3 % of that. It is
0.8 % with half the time step and 0.5 % with twice the cell layers.

<img src="../figures/gallery/engine_bundle_replay.png" alt="Top: two views of the upper half of a cut along the axis of a valve in a pipe, a narrow port on the left, a wide pipe on the right and the white valve head between them; the cells are coloured by the weight of the nodes, red (1) at the valve head falling to blue (0) at the right end of the pipe, blue in the port. In the left view the valve is 1 mm from its seat and the gap is a thin stripe; in the right view it is 8 mm away and the gap holds four cell layers coloured from blue at the seat to red at the valve. Bottom left: the lift over the crank angle, a smooth curve from 1 mm up to 8 mm at 180 degrees and back, and the domain volume, which falls by 200 cubic millimetres and returns. Bottom right: on a logarithmic axis the differences between the solver's replay and the mesher's certificate at 74 angles, all between 10⁻¹⁷ and 2·10⁻¹³, and the closure of the space conservation law at 10⁻¹⁵, far below the dashed bound at 10⁻¹²." width="800" height="443">

**Replay without flow.** `foehn motion replay DIR` (tool `motion.replay`)
moves every epoch of a bundle through its certified range on the motion
device, exactly as a run would, and checks what a run relies on: positive
volumes, the space conservation law of every cell (≤ 10⁻¹²), the quality
limits of the bundle at every angle, the volume the bundle expects, the
numbers of the mesher's certificate, the volumes of the two meshes at an
epoch change, and with `--check-host` that the device gives the bits of the
host's reference geometry. The picture shows the replay of KoflCraft's test
bundle of a valve in a pipe (stage KE0): the solver finds the mesher's
domain volume to 4·10⁻¹⁴, its smallest volume ratio to 10⁻¹⁵, its largest
non-orthogonality to 10⁻¹³ degrees and its largest aspect ratio to
1.2·10⁻¹³. All five KE0 bundles pass the 12 checks: cylinder and valve with
one epoch, the same with 10 and 7 epochs of cell layers (at every change
both meshes fill the same volume to 2·10⁻¹⁵), and a valve on a 720° lift
table. The replay writes `replay.json`, `replay.csv` (one row per epoch and
angle, with a digest of everything the device computed) and VTKHDF frames
of the moved mesh.

**Limits of stage EN0.** The events between epochs came with stage EN1
([engine-epoch-handover](#engine-epoch-handover)), closing valves with stage
EN2 ([593](#engine-valve-closure)). The solver's operators are still built again in every
step, as in stage MS0. The motion kernels are single-source (D31) and the
CUDA and HIP launchers are written, but the motion device has not run on a
GPU yet: `foehn motion replay DIR --backend cuda --check-host` is the check
to run there.

Reproduce (the replays take a second each, each flow run 10 to 50 s):

```sh
cargo build --release -p foehncraft-cli
target/release/foehn motion example output/engine/piston_box        # the bundle in examples/bundles/piston_box
target/release/foehn motion replay examples/bundles/piston_box --out output/engine/replay_box --check-host
target/release/foehn flow examples/cases/flow/engine_piston_bundle.toml --out output/engine/dt1 \
  --set 'output.fields_times=[0.0125,0.01875,0.025]'
target/release/foehn flow examples/cases/flow/engine_piston_bundle.toml --out output/engine/dt2 --set time.time_step=1.25e-4
target/release/foehn flow examples/cases/flow/engine_piston_bundle.toml --out output/engine/dt4 --set time.time_step=6.25e-5
target/release/foehn flow examples/cases/flow/engine_piston_expression.toml --out output/engine/expression
# the mesher's valve bundle (KoflCraft, stage KE0): {"case": "valve_in_pipe", "lift_min": 0.001, "lift_max": 0.008, "gap_cells": 4}
kofl motion build valve.config.json output/engine/valve
target/release/foehn motion replay output/engine/valve --out output/engine/replay --frames 4 --check-host
pip install matplotlib h5py numpy
python3 -m tools.plot.engine_motion_bundle docs/figures/gallery output/engine/dt1 output/engine/dt2 output/engine/dt4 \
  output/engine/replay output/engine/valve
```

Recipe: [engine-motion-bundle](../recipes/moving-solids.md#engine-motion-bundle). Case files: `examples/cases/flow/engine_piston_bundle.toml`, `engine_piston_expression.toml`; bundle `examples/bundles/piston_box`.

---

<a id="engine-epoch-handover"></a>
## engine-epoch-handover. A run changes its mesh five times: the hand-over at the events of a motion bundle

<img src="../figures/gallery/engine_handover_events.png" alt="Left: four views of the mid-plane of a box-shaped chamber between a head on the left and a grey piston on the right, with the mesh lines, coloured by the temperature of the gas over that of the gas around a warm core, from blue at 1.00 to red at 1.10. At 248.04 degrees of crank angle the piston stands at 74 mm and the mesh has 28 cell layers; a round core in the middle of the chamber is red in its centre, 9.5 percent above the 332 K around it. Two steps later, at 249.84 degrees, the mesh has 18 thicker layers and the core looks the same, again 9.5 percent above. At 360 degrees, the top dead centre, the chamber is a slab 9.6 mm thick with 12 layers and the core is a thin lens, 7.7 percent above 752 K. At 433.44 degrees the chamber has expanded to 46 mm on 18 layers and the core is round again, 7.0 percent above 401 K. Right, top: the pressure p₀ relative to the isentrope over the crank angle from 180 to 540 degrees for the case with five events and for the same chamber on one mesh; the two curves lie on each other, fall to minus 0.15 percent near the top dead centre and return to zero; five dashed lines mark the events with the cell counts 504 to 324, 324 to 216, 216 to 216, 216 to 324 and 324 to 504. Right, bottom: bars on a logarithmic axis of what each event changed; the mass and p₀ lie at or below the round-off line at 2 times 10 to the minus 16, the kinetic energy at 3 and 8 times 10 to the minus 3 for the four events that change the mesh and at round-off for the event between equal meshes." width="800" height="518">

In an engine the mesh of one epoch cannot follow the piston and the valves
through the whole cycle. The mesher ends an epoch where the cells would get
too flat or too long and starts the next one on a new mesh of the same
domain; the change is an **event** of the motion bundle (D404). With stage
EN1 a run goes through the events: at the angle of the event it leaves the
mesh of one epoch and enters the mesh of the next one.

**What is handed over.** The transfer file of the event (written by the
mesher, `transfer_<k>.h5`) names for every new cell the old cells it
overlaps, with the overlap volumes V_ij and their centroids c_ij. A
conserved density w of the new cell j is the volume average of the linear
reconstruction in the old cells,

    w_j = Σ_i V_ij · ( w_i + ψ_i ∇w_i · (c_ij − x_i) ) / Σ_i V_ij

with a least-squares gradient and the limiter ψ of Barth & Jespersen (1989),
which keeps every value inside the range of the old cell and its
neighbours. The sum Σ V w is the same before and after to round-off,
whatever the limiter does, and a linear field arrives exactly. With a
variable density the quantities go per unit mass and the temperature by
its product ρT, so the gas law holds in every new cell and the
thermodynamic pressure does not jump. The time level before goes over the
same way with the volumes both meshes had one step earlier, so the time
scheme stays at second order. Cells that both meshes share (identity
cells, here the layers at the head) keep their values bit for bit.

**The faces.** A face flux cannot be transferred. A face between two
identity cells keeps its flux; every other face starts from the
interpolated velocity, and one pressure correction gives every new cell
the net outflow its old cells had. On a mesh that deforms that outflow is
not zero, it balances the change of the cell's mass; with it as the target
an event between two equal meshes changes no flux at all.

**The picture.** The chamber is the piston box of
[engine-motion-bundle](#engine-motion-bundle) at 1200 rev/min and
compression 10, here with cell layers that change in three bands of the
chamber height (`foehn motion example --layers`). For the views on the left
the gas starts with a core 30 K warmer than the 300 K around it, on a finer
bundle (16 × 16 cells across; 28, 18 and 12 layers). Across the event at
248.04° the core keeps its shape and its range, 9.5 % above the gas around
it before and after, on 28 and on 18 layers. The compression heats core and
surroundings by the same factor, so the ratio is the quantity to follow.
Over the whole revolution the peak falls from 10 % to 7.0 %; on one mesh
with 28 layers and no event it falls to 9.0 %. The difference is the
coarser mesh near the top dead centre (12 layers for a core 3 mm thick),
not the events. The core also drifts about 15 mm towards the head in both
runs: it is lighter than the gas around it, and the pressure gradient that
accelerates the gas column with the piston accelerates the light core
more.

**The numbers** are those of the case file
`engine_piston_layer_events.toml` (6 × 6 cells across, uniform start
temperature, bundle `examples/bundles/piston_box_layers`):

| Event | Crank angle | Cells | Handed over (cells, overlaps) | Faces that kept their flux | Mass, p₀ after / before − 1 | Kinetic energy | Continuity defect before → after the repair (kg/s) |
|---|---|---|---|---|---|---|---|
| 2 | 248.039° | 504 → 324 | 252, 648 | 156 of 828 | 0, 2·10⁻¹⁶ | −0.28 % | 5.7·10⁻⁷ → 2·10⁻¹⁷ |
| 3 | 288.286° | 324 → 216 | 144, 360 | 156 of 540 | 2·10⁻¹⁶, 0 | −0.75 % | 1.9·10⁻⁶ → 7·10⁻¹⁷ |
| 4 | 360° | 216 → 216 | 0, 0 | 540 of 540 | 2·10⁻¹⁶, 2·10⁻¹⁶ | +2·10⁻¹⁶ | 7·10⁻²⁰ → 1·10⁻²¹ |
| 0 | 71.714° | 216 → 324 | 252, 360 | 156 of 828 | 0, 0 | +0.76 % | 1.4·10⁻⁶ → 7·10⁻¹⁷ |
| 1 | 111.961° | 324 → 504 | 432, 648 | 156 of 1308 | 2·10⁻¹⁶, 2·10⁻¹⁶ | +0.28 % | 7.5·10⁻⁷ → 7·10⁻¹⁷ |

- **Mass and p₀** are the same before and after every event to round-off,
  and both time levels go over at every event.
- **The isentrope.** p₀ is 2541.53 kPa at the top dead centre, 0.103 %
  below the isentrope (the same chamber on one mesh: 0.105 %, the time
  error of the run), and 101.328 kPa after the revolution, 2·10⁻⁶ from the
  run on one mesh. The events add no entropy that could be measured.
- **The kinetic energy** is the one quantity an event changes. The
  transfer conserves the momentum, so the average over a coarser cell
  loses kinetic energy (−0.28 %, −0.75 %) and the linear profile in finer
  cells shows more of it (+0.76 %, +0.28 %). The energy ledger books the
  change as numerical dissipation.
- **A uniform stream** (the piston at constant speed pushes a fluid of
  constant density out through the head, test
  `a_uniform_stream_passes_layer_events_unchanged`) stays uniform through
  two events to 6·10⁻¹⁴ m/s of 3.44 m/s, with a pressure of 8·10⁻¹² Pa; on
  two ranks the same.
- **There and back** between 8, 16, 32 and 12, 24, 48 layers a smooth
  field comes back with an error of 1.3·10⁻³, 2.5·10⁻⁴ and 4.7·10⁻⁵:
  second order.
- **A restart** from a file written between two events passes the next
  event and ends as the run without a stop (p₀ the same to ten digits).

**The mesher's bundles** (KoflCraft, stage KE0; recorded runs of
2026-12-04, the bundles are not in this repository). `cylinder-layers`, a
closed cylinder with ten layer events over the revolution (2808 down to
312 cells and back): mass and p₀ to 7·10⁻¹⁶ at every event, p₀ at the top
dead centre 0.101 % below the isentrope, no warning. `valve-layers`, a
valve in a pipe that lifts from 1 to 8 mm, air entering at 2 m/s, six
events (3456 to 4416 cells, 3136 identity cells): mass and momentum
unchanged at every event, both time levels handed over, the continuity
defect from 10⁻⁵ to below 10⁻¹⁵ kg/s by the repair, kinetic energy
between +0.5 % and −1.0 %.

**Limits of stage EN1.** Events that change cell layers; closing valves
(regions that split and join) came with stage EN2 ([593](#engine-valve-closure)). Not handed over and refused
before the run (MOV007): field statistics, volume of fluid, two-fluid,
chemistry in the cells, fog. Wall quantities per face (wall films) have a
reserved place in the transfer file and are not read. The case file ends with the warning BAL003: the kinetic energy
book of a closed revolution is off by 9 % of its largest term, which is
small because the net work on the gas is almost zero (3 % on one mesh;
both fall with the time step). The list is in
[step 32](../requirements/step32-engine-in-cylinder.md), section 6.

```sh
python3 tools/check/engine_epoch_handover.py     # builds, tests, runs and draws all of this; one PASS or FAIL line per step
# or by hand:
target/release/foehn motion example output/handover/bundle_fine --cells 24,16,16 --layers 8,14,24 --keep 4 --period 360
target/release/foehn flow examples/cases/flow/engine_piston_layer_events.toml --out output/handover/fine \
  --set 'mesh_motion.bundle="'$PWD'/output/handover/bundle_fine"' \
  --set 'energy.initial="300 + 30*exp(-((x-0.055)^2 + (y-0.043)^2 + (z-0.043)^2)/(2*0.014^2))"' \
  --set 'output.fields_times=[0.009449861111111109,0.0097,0.025,0.03496027777777778,0.0352]'
target/release/foehn flow examples/cases/flow/engine_piston_layer_events.toml --out output/handover/events
target/release/foehn motion example output/handover/bundle_one --cells 12,6,6 --period 360
target/release/foehn flow examples/cases/flow/engine_piston_layer_events.toml --out output/handover/one \
  --set 'mesh_motion.bundle="'$PWD'/output/handover/bundle_one"'
pip install matplotlib h5py numpy
python3 -m tools.plot.engine_epoch_handover docs/figures/gallery output/handover/fine output/handover/events output/handover/one
```

Recipe: [engine-epoch-handover](../recipes/moving-solids.md#engine-epoch-handover). Case file: `examples/cases/flow/engine_piston_layer_events.toml`; bundle `examples/bundles/piston_box_layers`.

---

<a id="engine-valve-closure"></a>
## 593. A valve closes, the cylinder is compressed on its own, the valve opens again

<img src="../figures/gallery/engine_valve_cycle.png" alt="Left: four views of a flat engine chamber 86 mm wide with a port 30 mm wide left of the middle of the head, a grey plate valve below the port and a grey piston. At 300 degrees the valve is closed; the gas in the cylinder is green at 428 K and the gas in the port blue at 300 K. At 360 degrees, the top dead centre, the cylinder is a slab 16 mm high, red at 653 K, and the port is still blue. At 630 degrees, in the exhaust stroke, the valve is open and two jets of up to 107 m/s leave through its gaps and join to a curved jet in the port. At 810 degrees, in the intake stroke, two jets of up to 88 m/s enter past the valve and roll up into two large vortices of unequal shape in the cylinder. Right, top: the pressure over the crank angle from 180 to 900 degrees; between 200 and 540 degrees, shaded grey, the cylinder rises to 15.4 bar at 360 degrees and falls back, on top of the wide line of the isentrope, while the port stays at 1 bar. Right, bottom: the mass of the gas over the crank angle; with the closing valve it is a flat line at 114 mg in the grey range, with a gap that stays open it falls to 29 mg at 360 degrees and rises again; after 540 degrees the two curves lie on each other." width="800" height="529">

A valve that closes takes a region out of the flow. From that moment the
cylinder has a mass of its own and a pressure of its own, and nothing may
leak. Stage EN2 does this with the events of the motion bundle
(L55, D404).

**How a valve closes here.** The valve rests at the smallest lift of its
law, 0.5 mm in this example. The mesh of the epoch in which it is closed is
cut along the seat line: the faces between the cells of the gap there
become two walls, the two sides of a **seal**. A face that is not there
lets nothing through, so the leak is zero by construction. The cells are
the same before and after, and the event changes neither the mass nor the
momentum nor the kinetic energy of the gas. The closed gap keeps its small
volume.

**One pressure per region.** With the low-Mach form (`density =
"variable"`) a region that has an inlet or an outlet stands at the
operating pressure. A region without one is closed: its mass is fixed, and
its thermodynamic pressure p₀ follows from this mass and its volume. While
the valve is closed the port stays at 1 bar and the cylinder follows the
isentrope of its volume to 15.42 bar, never more than 0.028 % off it
(1° of crank angle per step). Its mass is constant to 2·10⁻¹⁶.

**The opening.** At 540° the cylinder is 2.7 % below the ambient, because
it was closed 20° after the bottom dead centre and opens at it. The
low-Mach form equalises such a difference within the event: the density of
every cell stays, the temperature follows the pressure. That is a good
approximation for a small difference and a bad one for an exhaust valve
that opens at several bar, which is a choked, compressible flow. Above
`[engine] max_pressure_jump` (10 %) the run therefore stops with MOV016.

**Without the closing** (the same valve, the gap left open at 0.5 mm) there
is no compression at all: in the low-Mach form the open cylinder stays at
the ambient pressure, and three quarters of the gas leave through the gap.

<img src="../figures/gallery/engine_valve_channel.png" alt="Top: four views of the same port and valve above a channel 86 mm wide, coloured by the speed of the fluid. At 120 degrees the valve is closing; two thin jets of up to 0.57 m/s leave the gaps sideways and curl down along the walls, the right one longer than the left. At 210 degrees, 10 degrees after the closing, the port is at rest and one large and one small vortex still turn below the valve at up to 0.17 m/s. At 600 degrees the valve is opening again; short jets of 0.24 m/s start at the gaps and the old vortex has almost stopped. At 720 degrees the valve is fully open with jets of up to 0.65 m/s down both walls. Bottom left: the mass flow over the crank angle; it rises to 59 mg/s at 55 degrees, falls to a little below zero before the closing at 200 degrees, is zero in the grey range up to 540 degrees and rises to 73 mg/s at 720 degrees; the inflow and the outflow lie on each other. Bottom right: the size of the flow on a logarithmic axis; with the closing valve it falls from 10 to the minus 7 to below 10 to the minus 20 kg/s in the grey range, with the gap that stays open it is constant at 1.5 times 10 to the minus 7." width="800" height="506">

**The same valve in a channel.** Here there is no piston; a pressure of
0.3 Pa drives a fluid of constant density through the port and past the
valve. The valve closes at 200° and opens at 540°. While it is closed at
most 5·10⁻¹⁹ kg/s pass, against 7.3·10⁻⁵ kg/s with the valve open; the
vortices in the channel go on turning and die away. With the gap left open
at 0.5 mm, 1.48·10⁻⁷ kg/s pass, 0.95 of the film flow of lubrication
theory, 2 h³ Δp b/(12 μ L). The flow turns slightly negative before the
closing: the rising valve pushes fluid back into the port faster than the
pressure drives it through the narrow gap.

| | Valve closes | Gap stays open |
|---|---|---|
| Flow through the channel at rest at 370° (kg/s) | 0 to 5·10⁻¹⁹ | 1.48·10⁻⁷ |
| Gas in port and cylinder at the top dead centre (mg) | 114 | 29 |
| Pressure of the cylinder at the top dead centre (bar) | 15.42 | 1.01 |

The views come from meshes of 2736 cells, the numbers and the curves
from the case files with 774 cells. Both flows are laminar and plane: they show the
method, not the gas exchange of an engine.

**Limits of stage EN2.** Prescribed valves on one rank (MOV015). The
low-Mach form cannot compute a blow-down; the all-speed form does ([@@PR2@@](#engine-blowdown)).
The step after an event with a seal is of first order in time. The bundles
here are written by `foehn motion example`; the mesher's own closing valve
is a stage of KoflCraft. No GPU run. The list is in
[step 32](../requirements/step32-engine-in-cylinder.md), sections 4c and 6.

```sh
python3 tools/check/engine_valve_closure.py     # builds, tests, runs and draws all of this; one PASS or FAIL line per step
# the two case files by hand:
target/release/foehn flow examples/cases/flow/engine_valve_cycle.toml
target/release/foehn flow examples/cases/flow/engine_valve_channel.toml
```

Recipe: [593](../recipes/moving-solids.md#engine-valve-closure). Case files: `examples/cases/flow/engine_valve_cycle.toml`, `examples/cases/flow/engine_valve_channel.toml`; bundles `examples/bundles/piston_valve`, `examples/bundles/channel_valve`.

---

<a id="engine-crank-angle"></a>
## 606. Five cycles of an engine, planned, run and compared in degrees of crank angle

<img src="../figures/gallery/engine_crank_tumble.png" alt="Six views of a flat engine chamber 86 mm wide with a port 30 mm wide left of the middle of the head, a grey plate valve below the port and a grey piston. Top row, the speed of the flow averaged over four cycles, with arrows. At 90 degrees, in the intake stroke, two jets of up to 43 m/s enter past the valve, run down along both side walls and turn up again in the middle, a small vortex on the left and a large one on the right. At 270 degrees, in the compression, the right vortex fills most of the chamber at up to 34 m/s. At 360 degrees, the top dead centre, a row of small vortices of unequal strength is left in a slab 16 mm high, the strongest on the right at 23 m/s. Bottom row, the root mean square change of the velocity from cycle to cycle: at 90 degrees up to 8 m/s, only at the lower right; at 270 degrees up to 20 m/s over the whole large vortex; at 360 degrees up to 18 m/s, strongest at the two ends of the slab." width="800" height="486">

An engine run is planned and read in degrees of crank angle. Stage EN3 puts
the angle into the case file, into the outputs and into two commands
(L55, D404).

**In the case file** the run is said in degrees: `cycles = 2.0`,
`step_angle = 1.0`, `fields_angles = [90.0, 270.0, 360.0]`. The solver turns
them into the end time, the time step and the times of the field files, and
refuses a case that says one thing in degrees and another in seconds.
`[engine.cylinder]` names the axis of the cylinder; the run then writes
`engine.csv` with the volume, pressure, mass, temperature, kinetic energy,
swirl and tumble ratio of the gas in it.

**Before the run**, `foehn engine estimate` goes through every epoch mesh of
the bundle: 1440 steps and 4 events for the two cycles of the case file, and
the wall time once a short run has measured the speed. It also asks whether
the low-Mach form fits. The piston sweeps a volume, and its gas must pass
the gap of the valve; at 600 rev/min this flow reaches Mach 0.16. At
6000 rev/min it would need Mach 1.58, which no gap lets through, and the
estimate refuses the case (ENG002).

**After the run**, `foehn engine report` gives the numbers per cycle and
their statistics.

<img src="../figures/gallery/engine_crank_cycles.png" alt="Four charts over the crank angle from 180 to 900 degrees for five cycles; the range from 200 to 540 degrees, in which the valve is closed, is grey. Top left: the pressure of the cylinder rises from 1 bar to 15.43 bar at 360 degrees and falls back; the five curves lie on each other. Top right: the pressure over the volume on logarithmic axes; compression and expansion lie on the dashed isentrope with the exponent 1.400, and the gas exchange is a flat line at 1 bar. Bottom left: the tumble ratio; the first cycle, which starts from rest, stays at zero while the valve is closed; the other four rise to values near 2.5 at 210 degrees, swing between minus 2.5 and 4 from 270 to 350 degrees with a different course in every cycle, and are small after the top dead centre. Bottom right: the kinetic energy of the gas on a logarithmic axis; the first cycle starts a hundred times lower, the others lie close together, with 30 mJ in the compression, 0.2 mJ at 540 degrees, a valley of 0.02 mJ at 720 degrees and 20 mJ in the intake stroke." width="800" height="529">

| Cycles 2 to 5, mesh of 2736 cells | Mean | Standard deviation |
|---|---|---|
| Peak pressure (bar) | 15.4261 | 6·10⁻⁷ |
| Indicated work ∮ p dV (J) | −0.1589 | 0.0002 |
| Mass at the top dead centre (mg) | 98.85 | 0.08 |
| Largest tumble ratio | 3.4 | 0.6 |
| Tumble ratio at the top dead centre | −0.13 | 0.15 |
| Kinetic energy at the top dead centre (mJ) | 7.4 | 0.6 |

- **The pressure repeats, the flow does not.** From one cycle to the next
  the pressure differs by 0.03 % of its range, while the tumble ratio at the
  top dead centre changes its size by more than its mean. The large vortex
  of the intake breaks into a row of small ones when the piston flattens the
  chamber, and small differences decide which ones win. A single cycle says
  little about such a flow; the averages at the same crank angle do.
- **The first cycle does not count.** It starts from gas at rest at the
  bottom dead centre and has no intake stroke behind it: `--from-cycle 2`
  leaves it out.
- **The closed cylinder is an exact check.** With adiabatic walls the gas
  follows p V^γ = const. The report fits the exponents 1.3998 to the
  compression and to the expansion of every cycle; c_p/(c_p − R/M) of the
  gas is 1.3998. The trapped mass stays to 4·10⁻¹⁶.
- **The work is negative**: nothing burns here, and the piston spends 0.16 J
  per cycle to push the gas out and to draw it in.

The averages are exact in every cell: the motion bundle repeats, so the
field files of one crank angle lie on the same mesh in every cycle.

**Limits.** The flow is plane and laminar, on one coarse mesh, with one gas
and adiabatic walls. It shows the tools; the differences from cycle to cycle
are those of this plane flow and not of an engine. The steps are 0.5° for
the pictures. Swirl and tumble are taken about the centre of mass of the
gas, the usual definition (Heywood 1988, section 8.3); while a valve is open
the cylinder ends at the head plane. The list is in
[step 32](../requirements/step32-engine-in-cylinder.md), sections 4d and 6.

```sh
python3 tools/check/engine_crank_angle.py     # builds, tests, runs and draws all of this; one PASS or FAIL line per step
# the case file by hand:
target/release/foehn engine estimate examples/cases/flow/engine_crank_cycles.toml
target/release/foehn flow examples/cases/flow/engine_crank_cycles.toml
target/release/foehn engine report output/engine_crank_cycles
```

Recipe: [606](../recipes/moving-solids.md#engine-crank-angle). Case file: `examples/cases/flow/engine_crank_cycles.toml`; bundle `examples/bundles/piston_valve`.

---

<a id="engine-blowdown"></a>
## @@PR2@@. A cylinder at 5 bar blows down through its opening valve

<img src="../figures/gallery/engine_blowdown_mach.png" alt="Eight views of the upper part of a flat engine chamber with a port 30 mm wide left of the middle of the head and a grey plate valve just below the port, in pairs of Mach number and temperature. At 545 degrees, 5 degrees after the opening, the gap below the head is 0.5 mm high; two jets of up to Mach 1.29 run from both sides towards the middle of the port, meet and rise as one jet at Mach 0.45; the cylinder is evenly red at 890 K, the port still holds blue gas of 300 K at its walls. At 560 degrees the port is full of hot gas but for two green bubbles beside the jet. At 580 degrees the jet reaches Mach 0.75 between two slow bands. At 600 degrees it leans to the right, the gap is 2 mm high with a supersonic patch on each side, fresh blue gas has come in along the left wall of the port, and the cylinder has cooled to 760 K." width="800" height="384">

An exhaust valve opens while the cylinder is still at several bar. For the
first part of its lift the gap is choked: the gas leaves at the speed of
sound or faster, and the pressure of the port does not matter. The low-Mach
form of the solver cannot compute this ([593](#engine-valve-closure) stops
there with MOV016). The all-speed form can, and it now runs through the
events of a motion bundle (L55, D404, D407).

**What the event does.** At 540° the mesh changes from the one with the
closed seat to the one with the open gap. The gas is handed over with its
mass, momentum and total energy; nothing is equalised. The cylinder still
has its 4.96 bar and the port its 1 bar, and the flow starts in the next
time step.

**The run.** The cylinder of 86 mm by 10 mm starts at 530° with 5 bar and
900 K, the engine turns at 1200 rev/min, and the valve lifts from 0.5 mm.
Two supersonic jets enter through the gap from both sides, meet in the
middle and leave the port as one jet at up to Mach 0.75.

<img src="../figures/gallery/engine_blowdown_curves.png" alt="Four charts. Top left: the pressure of the cylinder over the crank angle falls from 4.96 bar at the opening at 540 degrees to 1.63 bar at 620 degrees, on top of the wide line of the isentrope. Top right: the mass flow out of the cylinder rises from 5.4 g/s to 14 g/s at 605 degrees and falls to 12.3 g/s; the dashed ideal choked flow through the open gap lies above it, from 6.7 to 18.2 g/s. Bottom left: the pressure of a closed cylinder on a logarithmic axis rises from 1 bar at 180 degrees to 25.4 bar at 360 degrees and falls back to 1 bar at 540 degrees, on top of the wide line of the isentrope; five dotted lines at 250, 290, 362, 434 and 474 degrees mark changes of the mesh to 324, 216, 216, 324 and 504 cells. Bottom right: bars of the relative change of mass and total energy at these five events, all between 0 and 9 times 10 to the minus 16." width="800" height="529">

| Check | Exact | Computed |
|---|---|---|
| Mass and total energy at the opening | unchanged | to 10⁻¹⁶ |
| Pressure of the gas that stays in the cylinder, 4.96 to 1.63 bar | isentrope of its density | at most 0.32 % off |
| Flow through the gap | below the ideal choked flow | 0.72 to 0.83 of it |
| A closed cylinder, compressed by ten and expanded, five changes of the mesh: mass and total energy at every event | unchanged | to 10⁻¹⁵ |
| Its pressure, up to 25.43 bar | isentrope of its volume | at most 0.05 % off |

The factor 0.72 to 0.83 is the discharge coefficient of this sharp-edged,
plane gap in a laminar run on a few cells; it is not a number for a real
valve.

**Limits.** One ideal gas, laminar, plane, adiabatic walls. Species, real
gases and the explicit method are refused across an event (MOV007); a
closed valve still needs one rank (MOV015). The outlet sits 40 mm above the
head and does not reflect; at 600° the jet draws fresh gas in beside it. To which
side the jet leans there depends on small differences: a run with a looser
tolerance leaned to the other side, with the same pressure in the cylinder. The
views come from a mesh of 2796 cells with steps of 0.05°, the curves from
the case file with 774 cells and 0.1° (the finer run ends at 1.60 bar in
place of 1.63, at most 0.21 % off the isentrope). A measured exhaust valve on one mesh
is in [Energy equation](energy.md#exhaust-valve). The list is in
[step 32](../requirements/step32-engine-in-cylinder.md), sections 4e and 6.

```sh
python3 tools/check/engine_blowdown.py     # builds, tests, runs and draws all of this; one PASS or FAIL line per step
# the case file by hand:
target/release/foehn flow examples/cases/flow/engine_valve_blowdown.toml
```

Recipe: [@@PR2@@](../recipes/moving-solids.md#engine-blowdown). Case files: `examples/cases/flow/engine_valve_blowdown.toml`, `examples/cases/flow/engine_piston_layer_events.toml` with `density = "compressible"`; bundles `examples/bundles/piston_valve`, `examples/bundles/piston_box_layers`.

---

<a id="engine-measurements"></a>
## @@PR3@@. Two engine flows against measurements: a tumbling vortex and the jet around a valve

<img src="../figures/gallery/engine_square_chamber_tumble.png" alt="Eight pictures of the speed in the middle plane of a square chamber with streamlines, from 50 degrees in the intake to the top at 360 degrees. In the intake a jet along the lower wall turns up at the piston and winds one vortex that fills the chamber at the bottom of the stroke; the compression squeezes the vortex into a tall slender one that has nearly died at the top. A cross marks the vortex centre of the run and a circle the measured one, from 5 to 23 mm apart." width="800" height="405">

The engine stages before this one are held against exact results: a uniform
stream, the isentrope, a solid rotation. Stage EN4 (L55, D404) takes two
published experiments and holds the flow itself against what was measured.
Both run on layers of cells that follow the piston, and the mesh changes
several times in a revolution.

**A vortex that tumbles and breaks down.** The machine of Borée, Maurel &
Bazile is a square chamber, 100 mm × 100 mm, with glass walls. Air comes in
through a flat channel above the lower wall while the piston moves from
25 mm to 100 mm from the head, at 206 rev/min. The jet turns at the piston
and rolls up into one vortex that fills the chamber. A gate closes, and the
piston compresses the vortex by four. It spins up, stretches along the
piston and breaks down into turbulence near the top, which is what a tumble
engine lives on. The picture shows the velocity averaged over five cycles.

<img src="../figures/gallery/engine_square_chamber_path.png" alt="Three charts. Left: the path of the vortex centre in the intake, computed and measured, close for the piston at 30 and 80 mm from the head and 23 mm too high at 100 mm. Middle: the same for the compression, 10 mm apart on average. Right: the tumble ratio rises to 3.7 at 100 degrees, stays near 2.7 around the bottom and falls to 0.8 at the top, with the kinetic energy dashed." width="800" height="256">

| Piston from the head (mm) | 30 | 40 | 60 | 80 | 100 | 80 | 60 | 40 | 30 | 25 |
|---|---|---|---|---|---|---|---|---|---|---|
| | intake | | | | bottom | compression | | | | top |
| Distance of the vortex centre from the measured one (mm) | 2 | 8 | 15 | 5 | 23 | 13 | 7 | 14 | 7 | 11 |
| Scatter of single cycles (mm) | 11 | 5 | 4 | 13 | 5 | 9 | 10 | 8 | 20 | 18 |

- **One cycle proves nothing.** The first cycle that was run hit the
  measured centre to 1 to 5 mm at three positions of the compression. The
  next one missed the same positions by 14 to 21 mm. The measured centres
  are averages over many cycles, and only an average can be held against
  them.
- **What does not fit.** With the piston at 60 mm in the intake and at the
  bottom the vortex lies 15 and 23 mm too high, in every cycle. Finer cells
  do not cure it: at 60 mm the distance is 13, 15 and 14 mm with 2, 4 and 8
  cells across the jet. At the bottom the gate of the machine is half
  closed, since it slides shut between 155° and 205°; in the run it is there
  at 180° or not at all.

**The jet around an open valve.** Morse, Whitelaw & Yianneskis measured the
flow in a round cylinder, 75 mm bore and 60 mm stroke, at 200 rev/min. The
valve in the middle of the head never moves, so nothing is compressed. The
air enters through a gap of 4 mm as a hollow jet.

<img src="../figures/gallery/engine_fixed_valve_speed.png" alt="Four sections through the cylinder and the port with its fixed valve, coloured by the speed. At 36 and 90 degrees the air comes through the gap as a hollow jet that points outwards and down, at 144 degrees it meets the cylinder wall and the whole chamber is turbulent, at 270 degrees the piston pushes the air out and the jet lies along the walls of the port." width="800" height="352">

<img src="../figures/gallery/engine_fixed_valve_profiles.png" alt="Twelve charts of the axial velocity over the radius, the measured points and the computed curve: mean and fluctuation at 36 and at 144 degrees, 10, 20 and 30 mm below the head. At 36 degrees the narrow jet of 8.7 at 23 mm is met in place and height, at 144 degrees the jet along the wall and the return flow in the middle; 30 mm below the head the computed edge between them is less steep." width="800" height="512">

The profiles are averages around the axis and over three cycles. All velocities are
given over the mean piston speed of 0.4 m/s; the jet reaches 8.7 at 36° and 9.7
at 144°.

| Distance from the measurement, 10 / 20 / 30 mm below the head | Mean velocity | Fluctuation |
|---|---|---|
| 36° after the top | 0.7 / 0.8 / 0.3 | 0.3 / 0.6 / 0.1 |
| 144° after the top | 0.8 / 1.0 / 2.7 | 0.9 / 0.8 / 1.1 |

- **The jet goes where the measured one goes**: straight down at 36°, along
  the wall at 144° with a return flow in the middle. The weakest place is
  30 mm below the head at 144°: the edge between the two is less steep than
  the measured one, and the return flow reaches 5 instead of 7.
- **The mesh changes leave no trace in the mass**: the 9
  hand-overs of cycles three and four change it by nothing in 16 digits.

- **The first cycle is wrong in kind, not only in detail.** It starts from
  still air. The ring vortex behind the jet stays perfectly round and pulls
  the jet to the axis, where the measured one follows the wall: the mean
  profiles at 144° are 4.8, 7.3 and 12.4 mean piston speeds off. In the
  second cycle the leftover turbulence breaks the ring, the jet attaches to
  the wall, and the distances are 0.8, 0.8 and 2.1. Leave the first cycle out.

**Limits.** Both flows are slow and their meshes coarse for a large-eddy simulation: 2 to 6 mm in the chamber, 1.3 to 2 mm around the valve. The time step of the valve case gives a Courant number of 3 in the jet; a smaller one has not been tried. The averages rest on five and three cycles. No wall heat transfer was measured or compared.

```sh
python3 tools/check/engine_measurements.py          # tests, meshes, the first revolution, the jet at 36 degrees
python3 tools/check/engine_measurements.py --full   # the runs of this page and the pictures (hours)
```

Recipe: [@@PR3@@](../recipes/moving-solids.md#engine-measurements). Case files: `examples/cases/flow/engine_square_chamber.toml`, `engine_fixed_valve.toml`.

The measurements: J. Borée, S. Maurel, R. Bazile, Phys. Fluids 14 (2002)
2543, as shown in case UFR 4-13 of the ERCOFTAC knowledge base; A. Morse,
J. H. Whitelaw, M. Yianneskis, J. Fluids Eng. 101 (1979) 208, with the
dimensions and the profiles as printed by R. Verzicco et al., Center for
Turbulence Research, Proc. Summer Program 1998, p. 171.

---

<a id="relief-valve-body"></a>
## 417. A relief plate on a spring law pops off at its preload, strikes the stop and reseats

<img src="../figures/gallery/relief_valve_body.png" alt="Three panels. Left: the lift of a relief plate over 150 ms under a pressure pulse that rises to 6 bar in 30 ms, the line coloured by the velocity from minus 7 to plus 7 metres per second; the plate stays on its seat until 7.0 ms, shoots up at up to 7 m/s, strikes the stop at 60 mm at 20 ms, rides near the stop while the pressure load and the spring force, drawn in red and blue on a second axis, stay near 28 to 30 kN, falls back from 40 ms as the load decays and lands on the seat at 82 ms with a few small bounces. Middle: two spring laws against the lift: the plate's linear main spring from 15 kN with the conical spring that touches at 20 mm and stiffens until its coils are solid at 70 mm, and the spring library case with a soft and a hard spring in series, a progressive spring, a monotone table and a cubic expression, rising from 0.3 to 37 kN over 50 mm; dashed, the stiffnesses on a logarithmic axis. Right: the lift under a pressure ramp against the exact solution: the plate leaves the seat at exactly 30 ms and the computed and exact curves lie on each other, maximum error 2.6e-12 m." width="800" height="249">

A body with one degree of freedom (a plate that lifts along an axis, or a
flap that turns about a hinge) moves between its seat and its stop under
the forces on it:

m x″ = F_load(x, v, t) + F_gravity − F_spring(x) − c v − F_expr(x, v, t) − F_friction

This is the core of the bodies moved by the flow (L52, stage MS2 of the
[moving solids plan](../assessments/moving-solids-reed-valves-plan.md)) and
the first stage of the hydrogen relief valve case (RV1). The load comes
from the case here (`[bodies.load]`: a force or a pressure times an area,
expressions of x, v and t); from RV2 on the flow adds the pressure and
shear on the plate's faces.

The spring law is built in the case file from named elements
(`[[bodies.springs]]`) and combined in `[bodies.spring_law]`, in parallel
(forces add) and in series (deflections add), nested to any depth:
`linear` (stiffness with a preload, or free and installed length, and the
solid length as a block), `progressive` (rates between knees), `conical`
(an analytic conical spring whose coils close one after another from the
large end, so the stiffness rises until every coil is solid; continuous
coil model after Wahl, *Mechanical Springs*, 1963), `table` (measured
points, linear or monotone cubic after Fritsch and Carlson 1980),
`expression` (any F(x, v, t)), `damper` (viscous) and `friction`
(Coulomb, with sticking). Every elastic element takes a `gap` after which
it touches and a `block` deflection at which it is solid; the body's stop
is the smaller of its given stop and the block of its springs.
`foehn body spring-curve` prints the law before any run (middle panel).

The body is integrated by the classical Runge–Kutta method in sub-steps
of the outer step (100 per period of the stiffest part of the law by
default). Every event is located inside its sub-step by bisection: an
impact on the seat or the stop (the velocity is reversed and scaled by the
restitution coefficient; the body comes to rest when the rebound is
negligible), the lift-off from the seat (when the opening force passes
the preload plus the guide friction), the turn of the velocity under
friction (stick or slip), and a latch that holds the body open once it
passed `latch_lift`. A work ledger integrates the work of every force and
books the impact losses; it closes the kinetic energy to round-off.

`relief_plate_pulse.toml` is the gallery case (left panel): a 4 kg plate
on a 0.05 m² opening, a linear main spring with 15 kN preload (3 bar
opening pressure), a conical spring that touches after 20 mm, a damper
and friction in the guide, under a pulse p(t) = p_max (t/t_peak) e^(1 −
t/t_peak) with 6 bar at 30 ms. The plate pops off at 7.01 ms, when the
pressure force passes the preload and the guide friction, strikes the
stop at 6.4 m/s, rides near it while the pressure is high, falls back as
it decays and reseats at 82 ms after 15 impacts. `relief_plate_pop_off.toml`
is the exact check (right panel): under a ramp of 10 MPa/s the plate
leaves the seat at t₀ = P/(r A) = 30 ms, to 10⁻¹² s, and then follows
x(τ) = (r A/k)(τ − sin ωτ/ω) to 2.6·10⁻¹² m until the conical spring
touches.

<img src="../figures/gallery/relief_valve_ledger.png" alt="Two panels of the pulse run over 150 ms. Left: the work of the load rising to 1500 J and falling to 250 J as the plate closes, the work of the springs mirroring it down to minus 1300 J and back to zero, the damper taking about 140 J, the friction a few joules, the impact losses about 80 J drawn negative, and the kinetic energy a small bump near 20 ms. Right: the defect of the ledger, the kinetic energy minus all works plus the losses, on a logarithmic axis: zero until the lift-off, then about 1e-6 J, relative 6.5e-10." width="800" height="259">

The analytic tests (`crates/foehncraft-structure/tests/bodies.rs`) check
the free and the damped oscillator against their closed forms, the pop-off
time and lift with and without friction, impact times, speeds and apexes,
Coulomb friction (the amplitude falls by 2F_c/k per half cycle and the
body sticks where |k(x − x_e)| ≤ F_c), the cylindrical and conical spring
closed forms, series and parallel stiffnesses, tables, the latch, a bitwise
restart and the closed ledger.

**Limits of stage RV1.** No flow yet: the load is given by the case; the
fluid force, the mesh motion with a rigid zone and the closure gap come
with RV2. The body is integrated explicitly with event location instead
of the generalised-α of D288, which is exact for stick-slip and impacts;
an added-mass stabiliser for bodies in liquids is not there yet. The
conical spring is the continuous-coil model without the stress (Wahl)
correction or coil surge. A series stack holds elastic elements only.
D288's effective spring mass, linear state-space block, FMI and
WebAssembly user models are later stages.

Reproduce (each run takes well under a second):

```sh
cargo build --release -p foehncraft-cli
target/release/foehn body run examples/cases/body/relief_plate_pulse.toml --out output/relief_plate_pulse
target/release/foehn body run examples/cases/body/relief_plate_pop_off.toml --out output/relief_plate_pop_off
target/release/foehn body spring-curve examples/cases/body/spring_library.toml
python3 -m tools.plot.relief_valve_body docs/figures/gallery target/release/foehn output/relief-valve-pictures
```

or check the whole feature with one command:

```sh
python3 tools/check/relief_valve_body.py
```

Recipe: [417](../recipes/moving-solids.md#relief-valve-body).

---

<a id="relief-valve-flow"></a>
## 419. The gas of a box lifts a relief plate off its seat, the mesh follows, the seal closes again

<img src="../figures/gallery/relief_valve_flow_speed.png" alt="Three panels of the speed of the gas around a relief valve in a 2D section, the roof of the box and the plate drawn in grey, speed from 0 (blue) to 240 m/s (red). At 4 ms the plate has lifted 4 mm and thin jets leave the gap at both ends. At 12 ms, at a lift of 22 mm, the gas accelerates through the vent and under the plate to about 200 m/s and leaves as two wall jets along the roof at about 150 m/s. At 30 ms the plate is back near its seat, 1 mm up, and only the remains of the wall jets move along the roof." width="800" height="633">

The body of [417](#relief-valve-body) in a flow: a 2D box of air at
1.8 bar (1.6 m × 0.8 m) with a vent of 0.4 m in its roof, closed by a
plate 0.6 m wide that rests 1 mm above two seat lands. The plate
(20 kg per metre, a linear spring of 500 kN/m per metre with a preload of
25 kN per metre) opens when the pressure on the 0.5 m between the seal
lines passes 1.513 bar, the set pressure. The gas pushes on the plate's
wall faces (pressure and shear, as the `force` monitor sums them); the
body of RV1 takes that force with its spring law, seat, stop and
impacts; the mesh follows the plate. This is stage RV2 of the hydrogen
relief valve plan and the cold smoke test RV3, before the box is filled
with a burning hydrogen mixture.

**Coupling.** Explicit and staggered: a time step first moves the body
from tⁿ to tⁿ⁺¹ with the force of the converged flow of tⁿ (the body's own
sub-steps locate its events inside the step), then moves the mesh to the
new lift and solves the flow on it. A plate much heavier than the gas it
pushes is stable that way. The added mass of the fluid is estimated
before the run (ρ π r² per metre for a plate of half-width r): a body
lighter than it is refused (MOV010), one lighter than three times it is
warned about (MOV011); here 0.3 kg per metre against 20.

**Morphing with a rigid zone (MS1).** Every node moves by (x − x_seat) w a,
with the weight w ∈ [0, 1] computed once before the run: 1 on the body
and within `rigid` of it (5 mm here), 0 on every other boundary but the
symmetry planes, whose nodes slide along the axis. Three methods are
built and compared on this mesh (6 480 cells) with the plate at its
40 mm stop, 41 times the gap of the mesh file:

| `morphing` | smallest volume ratio | largest non-orthogonality | largest aspect ratio | first folded face | weights |
|---|---|---|---|---|---|
| (mesh file) | 1 | 0° | 91.7 | | |
| `harmonic` (default): Laplace equation on the mesh edges, k = 1/length | 0.40 | 73.9° | 90.8 | at 60 mm | 0.08 s |
| `distance`: smoothstep of the distances to the fixed walls and to the body | 0.47 | 73.5° | 91.7 | at 80 mm | 0.01 s |
| `idw`: inverse distance weighting, exponent 3 | 0.52 | 71.5° | 100.0 | at 80 mm | 0.03 s |

The cells in the gap stretch to 56 times their height. On this 2D mesh
the explicit methods keep the cells a little better; the harmonic weights
need no search over the boundary nodes and stay cheap on a large 3D mesh,
so they are the default. A first version let the nodes of every boundary
along the axis slide: the 50 mm side walls of the vent then carried their
nodes past the fixed corner of the seat land and the run stopped at
27 mm with GEN001, so walls now hold their nodes. Longer travel needs
cell layers (MS1b).

**The seal (MS3).** `[[mesh_motion.seal]]` names a line of interior faces
across the gap on each seat land. While the plate sits on its seat these
faces carry no mass flux and the cells on their two sides leave each
other out of their least-squares gradients (the weights of the rest
corrected by Sherman–Morrison, so a linear field keeps its exact
gradient): the gas under the plate keeps the pressure of the box and the
opening force is exact, 39.34 kN per metre at the start. The seal opens
with the lift-off and closes when the plate is back on its seat.

<img src="../figures/gallery/relief_valve_flow_history.png" alt="Three panels over 80 ms. Top: the lift of the plate in the flow run rises to 27.4 mm at 17 ms, falls back to the seat at 28.8 ms, lifts again to 7 mm at 40 ms and then barely leaves the seat; dashed, the own 0D model with the plate free reaches the 40 mm stop at 13 ms and seats at 24 ms. Middle: the box pressure from 1.80 bar to 1.52 bar, inside the shaded band of the 0D model driven by the lift of the run with discharge coefficients 0.6 to 1.0, near its upper edge after 30 ms. Bottom: the force of the flow on the plate falls from 39 kN per metre to about 28 kN while the spring force rises to 39 kN at the largest lift; a short peak of the flow force as the plate lands, then both near 25 kN per metre while the plate simmers on its seat." width="800" height="840">

**The run.** The plate leaves its seat in the first step, rises to
27.4 mm at 17 ms and strikes the seat again at 28.8 ms at 2.8 m/s. It
never reaches its 40 mm stop: with the plate open the pressure under it
falls from the box pressure over the vent to the ambient one at the
edges of the lands, so the gas pushes with 28 to 32 kN per metre, not
with the (p_box − p_out) · 0.5 m = 33 to 39 kN per metre of a closed
plate. An own 0D model with the full box pressure on the plate (dashed,
`tools/plot/relief_valve_0d.py`) strikes the stop at 13 ms. The gas
cushion under the landing plate gives a short peak of the force before
the impact. After that the box is only a little above the set pressure;
the plate lifts twice more, 7 mm at 40 ms and 1 mm at 64 ms, and then
simmers on its seat with small bounces (21 impacts), the seal closing and opening, and
the box ends at 1.521 bar, 0.5 % above the set pressure, as a relief
valve that has done its work. The same 0D model, driven by the lift of
the run instead of its own plate, gives a band for the box pressure
with discharge coefficients of the curtain from 0.6 to 1.0: the run
stays inside it (an effective coefficient of 0.64 to 0.72, the range of
a sharp-edged orifice). The mass of every step closes to 2 · 10⁻⁶ (the
outer tolerance is 10⁻⁶), the work ledger of the plate to 1.6 · 10⁻¹⁰ J.

<img src="../figures/gallery/relief_valve_flow_pressure.png" alt="The gauge pressure across the valve at 12 ms, lift 22.3 mm, from minus 12 to plus 78 kPa: the box below the roof at about 70 kPa (dark red), a sharp fall at the two upper corners of the vent where the gas turns into the gap, about 10 kPa (cyan) in the gap over the seat lands and near ambient above the plate, with small low-pressure spots at the outer edges of the plate where the jets separate." width="800" height="278">

**Limits of stage RV2.** A demonstration, not validated against
measurements (the case is a smoke test; the hydrogen case is a hero
case, maintainer's card 9). One body that translates, on one rank (on
a GPU since [430](#relief-valve-gpu)); morphing only (cell layering for long lifts is MS1b, hinged
bodies later); the coupling is explicit, with no iteration inside the
step and no added-mass stabiliser, so liquids and light bodies wait for
MS2. The seal is a set of faces switched to walls; heat still conducts
across them and there is no leak flow. The flow force jitters by about
±2 kN per metre while the plate simmers (the coarse mesh in the 1 mm
gap and the acoustic Courant number of 23 of the 20 µs step); the
plate's motion does not show it. The body's ledger is its own; it does
not join the flow's energy ledger yet.

Reproduce (about 4 000 time steps, 25 to 45 minutes on 4 cores):

```sh
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/relief_valve_cold_blowdown.toml --out output/relief_valve_cold_blowdown
python3 -m tools.plot.relief_valve_flow docs/figures/gallery output/relief_valve_cold_blowdown
python3 tools/plot/relief_valve_0d.py --lift output/relief_valve_cold_blowdown/body_relief_plate.csv
```

or check the whole feature with one command:

```sh
python3 tools/check/relief_valve_flow.py
```

Recipe: [419](../recipes/moving-solids.md#relief-valve-flow).

---

<a id="relief-valve-deflagration"></a>
## 421. Lean hydrogen burns in a container and blows a spring plate off its roof vent

<img src="../figures/gallery/relief_valve_deflagration_frames.png" alt="Four panels of the temperature in a 2D section of a container 6 m wide and 2.4 m high with a roof vent of 1 m closed by a relief plate, the roof and plate drawn in grey, temperature from 280 K (black) to 2600 K (yellow). At 75 ms a burnt ball of about 1 m sits low on the left of the container and the plate is still seated. At 105 ms the ball has grown to the vent, the plate has lifted 102 mm and burnt gas leaves under its left edge. At 148 ms the plate is on its stop at 150 mm, the burnt gas fills the left two thirds of the container and leaves as two hot wall jets along the roof that roll up at the edges of the open region above. At 248 ms burnt gas at about 1900 K fills the container except a strip of fresh mixture on the right; warm plumes of about 900 K rise above the roof." width="800" height="245">

Stages RV4 and RV5 of the hydrogen relief valve plan:
lean hydrogen (20 vol% in air) burns in a container and the pressure of
its burnt gas opens the spring relief plate of [419](#relief-valve-flow)
in the roof. A 2D section of a container 6 m wide and 2.4 m high, with a
roof vent of 1 m; above the roof still air at 1.013 bar, open to the
sides and the top. The container starts at 1 bar and 300 K; a burnt
kernel of 10 cm on the lower left ignites it.

**The flame burns by its speed** (`interaction = "flame-speed"`, stage
RV4). A mesh of 8 cm cells cannot carry a hydrogen flame 0.4 mm thick:
the reaction rate is ρ_u S |∇c| (Y_F,u − Y_F,b), with the progress
variable c from the element fractions of H2, O2 and H2O, and the speed S
the laminar burning speed of the fresh gas, which the pressure rise
compresses and heats (S_L ∝ (T_u/T_0)^1.54 (1 + 0.43 ln(p/p_0))), times
the leading-point factor of lean hydrogen and the Darrieus–Landau
wrinkling of a flame that grows from its ignition point ((r/R_0)^1/3, at
most 3); with a turbulence model Zimont's turbulent speed takes over
where it is larger. The heat is the enthalpy of the one global step
H2 + ½ O2 → H2O. Checked first in a closed 1 m box: once the hydrogen has
burnt the box holds 6.646 bar against 6.649 bar of the adiabatic
isochoric complete combustion of its start fields (−0.05 %):

<img src="../figures/gallery/hydrogen_deflagration_box.png" alt="Left three panels: the temperature of a closed 1 m box of lean hydrogen ignited at (0.3 m, 0.35 m): a burnt disc of about 0.4 m at 20 ms, a rounded square of 0.7 m at 35 ms, and at 50 ms burnt gas at about 2200 K fills almost the whole box, the hottest gas near the ignition point where it burnt first and was compressed most. Right: the pressure of the box at its centre and in its far corner, on top of each other, from 1 bar to 6.65 bar in 70 ms, flat from there, on the dashed line of the exact end pressure of complete combustion, 6.649 bar." width="800" height="293">

**The plate is a mass-spring-damper with the spring's mass.** 30 kg per
metre of plate on a linear spring of 60 kN/m with a preload of 12 kN per
metre, a damper of 1500 N s/m, gravity and a stop at 150 mm. The spring
weighs 9 kg per metre; a third of it, Rayleigh's share for coils that
deflect evenly, moves with the plate (33 kg of moving mass), half its
weight rests on the plate. The plate opens at 10.3 kPa over the outside
(preload and weights over the 1.2 m inside the seal lines): it lifts at
64 ms at 9.8 kPa, accelerates to 13 m/s and strikes its stop at 110 ms,
rebounds a few times (restitution 0.3) and stays there. The container
pressure goes on rising while the flame grows, to 96 kPa over the
outside at 172 ms, and falls to 63 kPa by 250 ms; a closed container
would reach 5.6 bar over.

<img src="../figures/gallery/relief_valve_deflagration_history.png" alt="Three panels over 250 ms. Top: the container overpressure rises slowly from minus 1.3 kPa to 10 kPa at 65 ms, then faster to 60 kPa at 110 ms and to a peak of 96 kPa at 172 ms, and falls to 63 kPa at 250 ms. Middle: the plate lift stays at zero until about 65 ms, creeps for 15 ms, then rises steeply to the 150 mm stop at 110 ms, dips once after the impact and stays on the stop. Bottom: the force of the flow on the plate per metre crosses the spring force of 12 kN at 65 ms, rises with a jump to 72 kN at the stop impact and to 105 kN at 170 ms and falls to 70 kN; the spring force rises from 12 to 21 kN as the plate lifts and stays at 21 kN." width="800" height="840">

The burnt gas leaves through the curtain under the plate in two hot wall
jets at up to Mach 0.8 along the roof:

<img src="../figures/gallery/relief_valve_deflagration_fields.png" alt="Four panels at 115 ms, plate lift 150 mm. Temperature: a burnt region of about 2000 K fills the left half of the container and reaches through the vent; a burnt tongue curls out over the roof on the left. Gauge pressure, from minus 8 to plus 68 kPa: the container uniform at about 60 kPa (red), a sharp fall across the two curtains of the vent, near zero above the roof with a weak positive bulge on the left where the jet stagnates. Water mass fraction, 0 to 0.16: the same burnt region at 0.15. Mach number, 0 to 0.8: the gas accelerates through the curtains and runs along the roof in two wall jets at Mach 0.6 to 0.8 out to both open sides." width="800" height="727">

And as an animation, the temperature with the lift as an inset:

<img src="../figures/gallery/relief_valve_deflagration.gif" alt="Animation over 250 ms of the temperature in the container section: the burnt ball grows from the lower left, the plate lifts, burnt gas leaves along the roof in two jets and warm plumes rise above it, while the inset curve of the plate lift rises to its stop and stays there." width="512" height="512">

The mass account of the whole run closes to 1.7 · 10⁻⁷, the work ledger
of the plate to 2 · 10⁻¹² of the spring's work.

**Limits of stages RV4 and RV5.** A demonstration (hero case), not a
validated vented deflagration: no measured overpressure is compared
(maintainer's card 9); the leading-point factor and the wrinkling are
set values, and a 2D flame grows differently from a 3D one. One global
step, complete combustion (about 2240 K at 20 vol%). The species and
the temperature need bounded transport across the front
(`barth-jespersen`, `bounded = true`): with the default limiter the fuel
of the burnt gas undershoots below zero and the closed box ends 1.3 %
too high. Ten outer iterations per step do not converge every step: the
continuity of the last step is −5.7 · 10⁻⁴ of the largest boundary flow
(its only failed end check, accepted in CI), and the first-law balance
of the run closes to 2.3 %. Harmonic morphing folds the mesh past about
22 cm of lift, so the stop is at 15 cm (cell layering is MS1b). No
detonation: that is [530](#relief-valve-detonation); rigid
container walls; explicit coupling of the plate as in [419](#relief-valve-flow).

Reproduce (the box about 8 minutes, the container about 70 minutes on 4
cores):

```sh
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/hydrogen_deflagration_closed_box.toml --out output/hydrogen_deflagration_closed_box
python3 -m tools.plot.deflagration_vessel_exact output/hydrogen_deflagration_closed_box
target/release/foehn flow examples/cases/flow/hydrogen_container_relief_valve.toml --out output/hydrogen_container_relief_valve
python3 -m tools.plot.relief_valve_deflagration box docs/figures/gallery output/hydrogen_deflagration_closed_box
python3 -m tools.plot.relief_valve_deflagration valve docs/figures/gallery output/hydrogen_container_relief_valve
```

or check the whole feature with one command:

```sh
python3 tools/check/relief_valve_deflagration.py
```

Recipe: [421](../recipes/moving-solids.md#relief-valve-deflagration).

<a id="relief-valve-block-mesh"></a>
## 424. A relief plate lifts on a block grid of one topology that a variational smoother keeps valid during the run

<img src="../figures/gallery/relief_valve_block_grid.png" alt="Six panels of a quadrilateral grid around the roof vent of a container section, the roof in light grey and the relief plate in dark grey. Top row, the region from x 2 to 4 m and y 2.15 to 2.85 m at 1 ms (lift 0.2 mm), 15 ms (lift 24.9 mm) and 29 ms (lift 64.1 mm): the grid lines run smoothly from the container through the vent and around the plate; dense fans of lines meet at the vent's corners and at the plate's edges, and as the plate rises the rows under it open up evenly with no folded or flattened cells. Bottom row, the right gap from the vent corner at x 3.5 m to the plate edge at 3.7 m, stretched in y: at the seat the 3 mm gap holds 8 rows of cells, crowded at both walls, with dense columns at both corners; at 25 mm and 64 mm of lift the same rows and columns have spread evenly over the open gap, the columns at the two corners still fine and straight." width="800" height="405">

Stages BV2 and BV3 of the relief valve block-mesh plan: the relief plate
of [421](#relief-valve-deflagration) on a block grid of KoflCraft's block
mesher instead of a morphed mesh. The mesh is one fixed topology for the
whole run, with no remeshing: `[mesh.block]` builds the 2D block grid of
KoflCraft's shared crate `block-smoother` (template `valve-section`:
20 blocks, mirrored about the vent's middle), with graded conforming
cells of 0.5 mm at the four critical corners of the gap, the two where
the gas enters it at the vent and the two where it leaves at the plate's
edge, and 0.25 mm across the gap at its walls.

**The grid follows the plate in two ways.** Every step the nodes move to
the grid of the last smoothing, shifted by the change of the transfinite
interpolation (TFI) of the topology since that lift. Each time the lift
has moved 0.5 mm (`smooth_lift`), the variational smoother of Garanzha
et al. (2021, "Foldover-free maps in 50 lines of code"; L-BFGS with an
ε continuation) runs again, warm-started from the moved grid with the
TFI grid of the new lift as its target. The corners keep their small
cells and every cell corner stays valid. A guard smooths at once when a
corner of the moved grid gets poor (sine below 0.05). The roof top, the
vent's side walls and the plate's underside **slide**: their nodes move
along the wall, so those faces sweep no volume and the walls keep their
physical velocity (zero, or the plate's own). The seal lines stay where
the TFI puts them, so the closed seal is always the same 16 interior
faces.

**Cold blowdown** (`relief_valve_block_blowdown.toml`): the container
of 421 holds air at 1.25 bar against 1.013 bar outside, with the same
plate, spring and damper. The pressure under the plate beats the preload
at once. The plate lifts off in the first step and rises to 66.7 mm in
30 ms, still opening (the stop is at 150 mm). On the way the smoother ran
127 times, for 45 s in all against 29 minutes of flow solution on 2
threads. The guard never had to step in, and the smallest corner sine of
the whole run is 0.50, the value of the grid at rest. The air leaves
through the curtain under the plate in two wall jets at up to 250 m/s
(Mach 0.76):

<img src="../figures/gallery/relief_valve_block_fields.png" alt="Two panels at 29 ms, plate lift 64 mm, the grid drawn faintly on top. Left, speed from 0 (blue) to 190 m/s (red): the air in the container is nearly still, accelerates through the two curtains between the vent edges and the plate, and runs along the roof top in two thin red wall jets out to both sides, where they lift off the roof into coarser cells. Right, gauge pressure from minus 20 to plus 20 kPa: the container and the vent uniformly red at about 20 kPa, a sharp drop across the two curtains, small blue pockets of suction just outside them at the plate's edges, and near zero above the roof." width="800" height="286">

<img src="../figures/gallery/relief_valve_block_history.png" alt="The plate lift over 30 ms rises smoothly from zero, curving up in the first 10 ms and then almost straight to 67 mm. The container gauge pressure stays at 23.7 kPa until about 8 ms, while the pressure wave crosses the container, and then falls with small acoustic ripples to 20.5 kPa at 30 ms." width="600" height="320">

The mass account of each step closes to 8.4 · 10⁻⁸ and the plate's work
ledger to 1.6 · 10⁻¹⁵ of the spring's work. The continuity of the last
step is −1.1 · 10⁻⁶ of the largest boundary flow, just above the 10⁻⁶ of
the end check (the step's outer iterations stop at 20).

**Hydrogen container** (`hydrogen_container_relief_valve_block.toml`):
the case of 421 on the block grid, with 60 cells over the container
height as on the morphing mesh (12 672 cells). Its first 20 ms (the plate
lifts off at about 64 ms) ran in 6 minutes on 2 threads. The flame grows
from its ignition point, the plate stays on its seat, and the closed seal
holds:

<img src="../figures/gallery/relief_valve_block_hero.png" alt="Three panels of the hydrogen container at 18 ms, plate seated. Left, the temperature from 280 K (black) to 2600 K (yellow): a small burnt kernel of about 30 cm at about 2000 K low on the left of the dark container. Middle, gauge pressure from minus 0.3 to plus 0.5 kPa: weak acoustic waves, blue and cyan in the container, red and yellow in the open air above the roof. Right, the Mach number in the right gap from the vent corner to the plate edge, stretched in y, scale 0 to 0.05: uniformly blue, the gas at rest on both sides of the seal line." width="800" height="260">

The first run of this case found a bug in the seal of stage RV2. On
skewed faces the cell-quality remediation switches the pressure gradient
from least squares to Gauss (`LIM006`), and the block grid has 6 such
faces. The Gauss weights still saw the pressure across the closed seal,
so the 1.3 kPa between the container and the outside drove a jet of
Mach 1.2 along the closed gap. The Gauss gradient now leaves the seal
faces out as the least squares do (`gauss_weights_sealed`, test
`gauss_gradient_drops_the_closed_seal`), and the gap is at rest.

**Limits of stages BV2 and BV3.** One template (`valve-section`) and one
topology, 2D, one body that translates, one rank (a GPU since
[430](#relief-valve-gpu)), as for
[419](#relief-valve-flow). The corner cells keep their 0.5 mm at every
lift, so an adaptive step at Courant 0.8 gets short after the lift-off:
the blowdown runs a fixed 20 µs step at Courant numbers of about 10 in
those cells. The full hydrogen run (250 ms) is not part of the check.
The smoother runs on the CPU between steps and is not yet threaded. A
demonstration, not validated against a measurement (RV card 9).

Reproduce (the blowdown about 30 minutes, the hydrogen container's
first 20 ms about 6 minutes, on 2 threads each):

```sh
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/relief_valve_block_blowdown.toml --out output/relief_valve_block_blowdown
target/release/foehn flow examples/cases/flow/hydrogen_container_relief_valve_block.toml --out output/hydrogen_container_relief_valve_block --set time.end_time=0.02 --set 'run.restart_times=[]'
python3 -m tools.plot.relief_valve_block_mesh blowdown docs/figures/gallery output/relief_valve_block_blowdown
python3 -m tools.plot.relief_valve_block_mesh hero docs/figures/gallery output/hydrogen_container_relief_valve_block
```

or check the whole feature with one command:

```sh
python3 tools/check/relief_valve_block_mesh.py
```

Recipe: [424](../recipes/moving-solids.md#relief-valve-block-mesh).

---

<a id="relief-valve-gpu"></a>
## 430. The relief valve runs on a GPU: the flow on the device, the body and the mesh motion on the host

<img src="../figures/gallery/relief_valve_gpu.png" alt="Left: the lift of the plate against time, the CPU as lines and the GPU as circles, for the cold blowdown on the morphing mesh (up to 17.9 mm at 10 ms) and the blowdown on the block grid (up to 4.1 mm at 5 ms); the two runs lie on each other. Right: the seconds of each run, split into the mesh motion on the host (orange) and the flow (green); on the GPU the host part is larger." width="1100" height="440">

Stage RV2g, the hybrid first step of the relief valve on a GPU
(maintainer's card "hybrid first, full device later"): a body that moves
the mesh runs with `[run] backend = "cuda"` (or `"hip"`). Every step the
body advances under the force of the step before, the mesh follows it
(morphing with a rigid zone, or the block grid with its smoother), the
geometry and the discretisation are built on the host and go up with the
solver rebuilt on the moved mesh, as for every deforming mesh (stage
MS0); the outer iterations of the flow then run on the device. The seal
needs nothing of its own: the least-squares and Gauss weights without the
closed faces are part of the discretisation that goes up, and the
pressure-correction coefficients and predicted fluxes of those faces are
zeroed in the device buffers each outer iteration. The force on the plate
comes from the solution of the step brought back to the host.

The hydrogen container needs one more piece: in the all-speed form a
GPU refused every `[chemistry]`, because the stiff reactor kernel on the
device has no per-cell pressure. The flame-speed closure of the hero has
no stiff integration; it runs on the CPU threads with the fields of the
step and the absolute pressure of every cell, so it now runs with a GPU
flow too (as do `edm` and `table`); a stiff reactor in the all-speed form
runs on the GPU since GPU plan G7 ([gallery 445](benchmarks.md#gpu-g7)).

**CPU and GPU agree.** The CPU sums exactly and a GPU keeps its block
sums, so the runs agree to rounding. `tools/check/motion_gpu.py`
compares them on an NVIDIA GeForce RTX 2080 (compute capability 7.5):

| Case | Lift on the CPU | Lift on the GPU | Relative difference of the lift | Fields (printed, not gated) |
| --- | --- | --- | --- | --- |
| cold blowdown on the morphing mesh, 10 ms | 17.9454 mm | 17.9399 mm | 3.1e-4 | velocity_x differs by the whole range (1.0) at some cells |
| blowdown on the block grid with the smoother, 5 ms | 4.0831 mm | 4.0829 mm | 5.1e-5 | entropy differs by 0.91 of the range |
| hydrogen container, 5 ms (the plate stays seated) | 0 mm | 0 mm | 0 | Mach number differs by 2e-11 of the range |

The check gates the lift at 2e-3 relative; the lift agrees far inside it. The fields are printed, not gated: the valve is sensitive, and on the CPU alone a change of the spring preload by one part in 10^12 moved the lift at 10 ms by about 1e-3, so the rounding of the GPU sums is enough to change the plate's path in time.

**Where the time goes.** `flow.json` gives the seconds of the mesh
motion (`transient.mesh_motion.host_seconds`): the body, the morphing or the
smoother, the geometry and the rebuild of the solver, the host part of a
step on a GPU. The cold blowdown (10 ms, 500 steps, 6,900 cells) takes 344 s on the CPU and 332 s on the GPU here, about 1.0e5 and 0.96e5 ns per cell and step: at this size the GPU gains little. The block blowdown takes 306 s on the CPU and 210 s on the GPU (about 1.25e5 and 0.86e5 ns), and the hydrogen container 61 s and 50 s (0.90e5 and 0.74e5 ns, 12,672 cells). The host part of the mesh motion is 9.5 s of the cold blowdown on the CPU and 43.2 s on the GPU, 15.4 s and 31.3 s for the block grid, 4.2 s and 7.2 s for the hydrogen container: that is the cost of the rebuild each step (on the GPU every rebuild loads the kernel module again, which the module cache of the G3 stage (PR 446) removes; the later full-device stage removes the rest). The same check also passes the free-stream, channel and piston cases on the GPU: closure 1e-15, CPU and GPU agree to 1e-12 of the range or better, and a continued GPU run equals the unbroken run bit for bit.

**Limits of stage RV2g.** The host part is done again every step,
including the setup of the solver on the moved mesh; moving the geometry
and the rebuild to the device (the refill kernels of #423 are the start)
is the later full-device stage. One rank, as before. A stiff reactor in
the all-speed form stays on the CPU.

Reproduce (on a machine with an NVIDIA GPU of compute capability 7.0 or
newer; select one GPU of several by its UUID):

```sh
CUDA_VISIBLE_DEVICES=GPU-... python3 tools/check/motion_gpu.py
python3 -m tools.plot.relief_valve_gpu docs/figures/gallery target/motion-gpu-check/valve_summary.json
```

Recipe: [430](../recipes/moving-solids.md#relief-valve-gpu).

---

<a id="piston-first-law"></a>
## 453. The work of a piston in the first law of a closed gas: internal energy, heat to the walls and the open p–V loop

<img src="../figures/gallery/piston_first_law.png" alt="Three panels. Left: the temperature of the cylinder with walls at 300 K at the top dead centre, a rectangle 2 cm wide and 1 cm high on a rainbow scale: a uniform red core near 490 K, orange and yellow layers and a thin dark blue rim at 300 K along all four walls; the layer under the piston at the top is wavy, with two dips of the warm core. Middle: the adiabatic cylinder, power in mW over one period of 1 s: a thick light orange curve, the work on the moving wall, rises from zero to 1130 mW at 0.38 s, falls through zero at the top dead centre at 0.5 s to −1130 mW at 0.62 s and returns to zero; a dashed black curve, the change of the energy of the gas, lies exactly on it; a box gives the run: work −1.27e-4 J, heat −1.4e-17 J, ΔE −1.27e-4 J, balance 1.5e-10 J. Right: the cylinder with walls at 300 K: the orange work rises to 1010 mW at 0.37 s and falls to −900 mW at 0.62 s; a blue curve, the heat from the walls, falls to −440 mW at 0.43 s, crosses zero at 0.6 s and rises to +160 mW at 0.8 s; the dashed black change of the energy of the gas is the sum of the two, 640 mW at 0.35 s and −900 mW at 0.6 s; the box gives work +0.0334 J, heat −0.0769 J, ΔE −0.0435 J, balance 1.1e-10 J." width="800" height="245">

The piston of [gallery 296](#deforming-mesh) compresses a closed gas of the
low-Mach form (the closed volume of stage 7c), so the only thing that heats
the gas is the pressure work V dp₀/dt in its energy equation. In the first
law this term used to sit inside `heat sources`, and the work of the piston
did not show. Now every time step takes it apart, exactly for the discrete
time scheme:

V dp₀/dt = d(p₀V)/dt + Σ_b W_b,  W_b = −((a₁ p₀ⁿ + a₂ p₀ⁿ⁻¹) δV_bⁿ⁺¹ + a₂ p₀ⁿ⁻¹ δV_bⁿ)/Δt.

Here δV_b is the volume the faces of boundary b sweep in a step, and
(a₀, −a₁, −a₂) are the coefficients of BDF2. With a constant p₀, W_b is
−p₀ Ḟ_b, the familiar −p dV/dt. The domain table then becomes the first law
of the internal energy U = H − p₀V plus the kinetic energy. E_work holds a
row `work on the moving wall` per moving boundary, the content is
`enthalpy` + `pressure, −p₀ V` + `kinetic energy`, and V dp₀/dt is listed
inside. The table closes as the heat balance does, since it only regroups
it.

**Adiabatic walls, compressed by four (check in the test).**
`motion_piston_adiabatic.toml` to the top dead centre (50 steps):

| | value |
|---|---|
| work of the piston, row `work on the moving wall` | 0.30022 J |
| (p₂V₂ − p₁V₁)/(γ − 1) of the isentrope, γ = 1.39983 | 0.30033 J (4·10⁻⁴) |
| internal energy stored, enthalpy − Δ(p₀V) | equal to the work to 6·10⁻⁹ |
| work on the side walls (nodes slide) and the floor | 0 (below 10⁻¹² of the piston) |
| balance of the run | 1.5·10⁻¹⁰ J (the kinetic energy's numerical dissipation) |

Over the whole period the piston takes back what it did, to −1.27·10⁻⁴ J
(4·10⁻⁴ of the compression work). That remainder is not a ledger error: a
run table adds the BDF2 rates of its steps, which telescope to the change of
the content only up to a part of the change of the first and last step. The
change of the gas has the same −1.27·10⁻⁴ J.

**Walls at 300 K (`motion_piston_cooled_walls.toml`, 40 × 80 cells).** The
compressed gas is hotter than the walls and loses heat to them; in the
expansion it ends up colder and takes heat back, as the right-hand panel
shows. Over the period the piston does a net work of +0.0334 J on the gas
(the area of the open p–V loop of gallery 296). The walls take 0.0769 J and
the gas ends 0.0435 J lower (at 90 kPa instead of 101 kPa), so
ΔU = Q_wall + W_piston closes to 1.1·10⁻¹⁰ J. Of the heat, the floor takes
0.0290 J, the piston 0.0191 J and each side wall 0.0144 J.

Without `[mesh_motion]`, a closed box that is heated gets the same table
with no wall rows: its heat becomes internal energy (Q = ΔU) instead of
enthalpy. What does not change: the all-speed form keeps its own table of
the total energy, with the same row name ([gallery
397j](energy.md#all-speed-moving-mesh)). An open domain on a deforming mesh
keeps the enthalpy table, because the work of p₀ there is in the enthalpy
of the open boundaries. On ranks the closed volume keeps the enthalpy table,
with V dp₀/dt inside `heat sources`.

Reproduce (the two cases take about a minute):

```sh
python3 tools/check/piston_first_law.py
```

or by hand:

```sh
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/motion_piston_adiabatic.toml --out output/adiabatic --set output.history_every=1
target/release/foehn flow examples/cases/flow/motion_piston_cooled_walls.toml --out output/cooled --set output.history_every=1
pip install matplotlib h5py numpy
python3 -m tools.plot.piston_first_law docs/figures/gallery output/adiabatic output/cooled
```

Recipe: [453](../recipes/moving-solids.md#piston-first-law). Case files: `examples/cases/flow/motion_piston_adiabatic.toml`, `motion_piston_cooled_walls.toml`.

---

<a id="structure-coupling"></a>
## 529. Water bends a steel reed open and lets it close, and an elastic flag behind a cylinder

<img src="../figures/gallery/structure_coupling_reed.png" alt="Six panels of the water speed around a thin grey reed over a port in a grey plate, from blue (at rest) over green and yellow to red (3.5 m/s). At 6 ms the reed is 0.29 mm open and thin green streams run under it. At 10 ms, 0.74 mm open, a red jet starts under the tip. At 15 ms the tip is at its stop, 1.00 mm, and the red jet leaves the gap to the right and curls into a vortex. At 20 ms the reed is closing, 0.87 mm, the jet still runs. At 23 ms, 0.35 mm, the jet is weak and water flows back into the port. At 28 ms the reed lies on its seat and only the vortices are left." width="800" height="520">

A reed valve is a thin strip of spring steel over a port. The flow lifts it,
the strip pushes back, and in a liquid the water around it outweighs it many
times. Neither side can be solved first: the force depends on the motion and
the motion on the force. Stage MS6 solves both together. Every time step is
repeated from the same start, with the wall where the structure went in the
pass before, until the two agree.

- **Structure.** The linear finite elements of the
  [structural cases](structure.md): beams, shells or solids with clamps, a
  seat and a stop. The flow case names the structural case file and the walls
  that are its surface.
- **Interface.** The displacement of a wall node is a fixed combination of
  the structure's degrees of freedom. The transpose of the same map takes the
  forces back, so the work on both sides is equal to round-off.
- **Iteration.** The interface quasi-Newton method with a least-squares model
  (Degroote, Bathe & Vierendeels 2009, *Computers & Structures* 87) learns
  from the passes of this and earlier steps. Three to five passes are normal.
- **Mesh.** The nodes between the reed and the walls follow a Laplace
  equation on the mesh edges, stiffer near the reed (after Jasak & Tuković
  2006) and even across a narrow gap.

**The reed valve.** A steel reed, 30 mm long and 0.2 mm thick, covers a 6 mm port
in water. A pressure pulse of 4 kPa opens it in 11 ms to its stop, 1 mm above
the rest position. The jet under the tip reaches about 3.5 m/s and rolls up
into a vortex. When the pressure turns round, the reed closes and lands on its
seat at 26 ms. In the first 7 ms the total force on the reed points down: the
water has to get into the widening gap, and its suction holds the reed back.
All 400 steps converge, with 3.6 passes on average and at most 10, at the
strike on the stop. The mass of the domain closes to 8 × 10⁻¹⁵.

Two things make the landing work. In a pass the light reed alone would hit 40
to 50 seat nodes that it never reaches in the water, others in every pass; so
in steps with a contact the reed is solved together with the added mass that
the earlier passes have shown. And the layers of the mesh in the gap share the
squeeze evenly, because its stiffness follows the width of the gap.

<img src="../figures/gallery/structure_coupling_histories.png" alt="Three graphs. Left: the displacement of the end of an elastic bottom over 2.5 s; red dots of the coupled run lie on the dark exact curve that swings twice between 0 and 1.9 mm; a thin blue curve without the liquid swings five times faster. Middle: the lift of the reed over 40 ms; the tip rises to the stop at 1 mm in 11 ms, stays until 19 ms, falls and reaches the seat at minus 0.1 mm at 26 ms; the point over the port follows with at most 0.86 mm. Right: the forces on the reed; the flow pushes with up to 285 N per metre while the reed is open, the stop pushes back with up to 70 N, and the seat carries 20 to 100 N after the landing." width="800" height="235">

**Check 1, an exact motion.** The elastic bottom of a liquid layer, 1 m long
and 10 mm thick, is set swinging by loads put on at t = 0. In potential flow
the liquid adds the mass ρ tanh(kH)/k, here 29 times that of the strip, and
the period grows from 0.22 s to 1.212 s. The coupled run on 40 × 20 cells
with 121 steps per period stays within 0.57 % of the amplitude of the exact
motion over two periods, with 3.4 passes per step. With one flow correction
per pass (`outer_iterations = 1`) the error is 9 %. With one pass per step the
run blows up, as theory says it must for a liquid that outweighs the
structure (Causin, Gerbeau & Nobile 2005).

<img src="../figures/gallery/structure_coupling_flag.png" alt="Two panels of a channel with a grey cylinder and a grey flag behind it. Top: the speed, red (0.4 m/s) above and below the cylinder, blue at the walls and in the wake along the flag. Bottom: the pressure, red in front of the cylinder, blue at its shoulders and at the end of the flag. A dashed line shows the bend of the flag drawn 20 times, upwards." width="800" height="596">

**Check 2, a published benchmark.** FSI1 of Turek & Hron (2006, LNCSE 53): a
flag of soft material behind a cylinder in a channel at Re = 20, 6 662 cells.

| | This run | Reference | Difference |
|---|---|---|---|
| drag of cylinder and flag (N/m) | 14.278 | 14.295 | −0.12 % |
| lift (N/m) | 0.7604 | 0.7638 | −0.44 % |
| lift of the tip (mm) | 0.8112 | 0.8209 | −1.2 % |
| travel of the tip along the channel (mm) | 0.0234 | 0.0227 | +3.2 % |

The last row is larger because a linear structure does not shorten when it
turns.

**Which mesh motion lasts longest?** The four methods on the mesh of the reed,
bent as a cantilever: the lift of the tip at which the first face folds, the
largest non-orthogonality at 1 mm, and the height left to the flattest cell of
the gap when the reed lies on its seat (half of the gap is left there):

| Method | Folds at a lift of | Non-orthogonality at 1 mm | Flattest cell of the closed gap |
|---|---|---|---|
| Laplace equation, one stiffness everywhere (`stiffness = 0`) | 0.6 mm | folded | 42 % |
| Laplace equation, stiffness by the width of the gap (`harmonic`, default) | above 2 mm | 63° | 45 % |
| nearest wall node, blended with the distances (`distance`) | 1.1 mm | 70° | 31 % |
| inverse distance weighting (`idw`) | 1.5 mm | 69° | 7 % |

**Limits.** The reed is a demonstration: laminar, two-dimensional and not
compared with a measurement. The published lifts of Gasche et al. (2012) leave
out the length, the width and the material of their reed. The structure is
linear, so rotations must stay small. A closed reed keeps a thin open gap in
the mesh, through which a little water leaks. One structure, one rank and a
constant density in this version; the GPU path is not checked.

Reproduce (about 15 minutes on four cores):

```sh
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/fsi_liquid_beam.toml --out output/beam --threads 1
target/release/foehn flow examples/cases/flow/fsi_flag.toml --out output/flag
target/release/foehn flow examples/cases/flow/fsi_reed_valve.toml --out output/reed
pip install matplotlib h5py numpy
python3 -m tools.plot.structure_coupling docs/figures/gallery output/beam output/flag output/reed
```

or everything with one command, `python3 tools/check/structure_coupling.py`.

Recipe: [529](../recipes/moving-solids.md#structure-coupling). Keys:
[elastic structures in a flow](../cases/structures.md).
<a id="relief-valve-detonation"></a>
## 530. A detonation crosses the container before the relief plate has opened

<img src="../figures/gallery/container_detonation_fields.png" alt="Four panels of a 2D container section 6 m wide and 2.4 m high with a relief plate over a 1 m roof vent and open air above. Pressure at 1.4 ms on a logarithmic scale: a steep, slightly wrinkled front at x = 3 m with 20 bar behind it, still air at 1 bar ahead of it, reflected waves crossing behind it, the plate on its seat. Temperature at 1.4 ms: 2700 to 3100 K behind the front, 300 K ahead. Pressure at 3.4 ms: the wave reflected from the right wall runs back with 25 to 40 bar behind it, the plate has lifted and two round blast waves leave under its edges into the open air. Highest pressure of the run: a net of diamond-shaped lines between 10 and 40 bar over the whole container, the highest at the far wall and in the corners, and a half-round blast footprint of 1 to 4 bar above the roof." width="800" height="560">

Stage RV6 of the hydrogen relief valve plan, the contrast to the slow
flame of [421](#relief-valve-deflagration): the same 6 m container section
with the same spring relief plate over its 1 m roof vent, now filled with
30 vol% hydrogen in air and started by a strong igniter at the left wall
(a pocket of 30 cm at 100 bar and 3000 K). A detonation runs through the
container at about 2000 m/s. It
passes below the plate at 1.5 ms with 24 bar and reaches the far wall at
2.9 ms, where its reflection stands at 51 bar for a moment. The gas pushes
the plate with up to 2.4 MN per metre, two hundred times its spring's
preload of 12 kN, and it still needs its time: 45 mm of lift when the wave
hits the far wall, the stop at 100 mm at 3.7 ms. Its own inertia, not
the spring, sets the pace. A relief valve sized for the slow flame does
nothing for the pressure of a detonation; what leaves the vent afterwards
is a blast wave into the open air.

<img src="../figures/gallery/container_detonation_history.png" alt="Three panels over 12 ms. Top: the pressure below the plate jumps from 1 to 24 bar at 1.6 ms and falls to 5 bar, the pressure at the far wall jumps to 51 bar at 2.9 ms and falls with a second peak of 34 bar at 3.5 ms; the returning wave passes the plate at 5.2 ms. Middle: the force of the flow on the plate rises from zero to 2.4 MN per metre at 2 ms while the spring force stays a flat line near zero. Bottom: the plate lift leaves zero at 1.5 ms, has 45 mm at 2.9 ms and strikes the 100 mm stop at 3.7 ms, rebounds to 82 mm and returns." width="800" height="800">

<img src="../figures/gallery/container_detonation.gif" alt="Animation of the pressure in the container section on a logarithmic colour scale: a curved front runs from the igniter on the left to the right wall, reflects there, and the reflected wave runs back; the plate rises off the roof while a blast wave spreads from the vent into the open air above." width="640" height="470">

**An explicit path for waves like this one** (`[compressible] method =
"explicit"`, D560). The all-speed solver steps implicitly over the sound
and pays for it with outer iterations; a detonation needs the time step of
the sound anyway. The explicit path solves the Euler equations of the
mixture by a Godunov scheme (HLLC flux, HLL at strong shocks, limited linear
reconstruction, two Runge–Kutta stages) on the same case file, with the
moving plate, its morphing mesh and its seal. It takes about one
microsecond per cell and step; mass and energy close to round-off
although the gas burns and the mesh moves.

**Ignition by induction time** (`[chemistry.detonation]`, D561). The
reaction zone of the wave is 0.2 mm long, the cells are 2 cm. So the gas
carries an induction progress that grows with the ignition delay of its
temperature and pressure (a table of the detailed mechanism `konnov-h2`);
when it is over, the cell burns to the equilibrium of its products, with
the dissociation of water. The speed of the wave is then a matter of
the conservation laws alone. In a 2 m tube it runs at 1993 m/s against the
exact Chapman–Jouguet speed of its gas of 1986 m/s (+0.35 %; 1975 m/s
with every species of the mechanism):

<img src="../figures/gallery/detonation_tube.png" alt="Three panels of a detonation in a 2 m tube of stoichiometric hydrogen-air. Left: pressure over the length at ten times from 0.1 to 1.0 ms: each curve is a sharp front at 23 to 24 bar followed by a fall through the Chapman-Jouguet pressure of 16 bar to a plateau of 6 bar; the last one has hit the end wall at 47 bar. Middle: the temperature, 298 K ahead of the front, 3100 K at it, falling to a plateau of 2650 K. Right: the time of ignition over the length, a straight line of 1993 m/s on top of the dashed line of the Chapman-Jouguet speed, 1986 m/s." width="800" height="258">

A shock tube with a shock at Mach 4.8, the strength of the one that leads
the detonation, lies within 0.15 % (density), 0.42 % (velocity) and 0.10 %
(pressure) of the exact Riemann solution on 400 cells, as the mean over
the tube.

**Limits of stage RV6.** A demonstration (hero case), not a validated
blast: 2D, rigid container walls, no friction and no heat loss, a stop
that holds whatever hits it. The cells do not resolve the cellular
structure of a detonation: the net of lines in the picture of the highest
pressure looks like a soot foil, but its size follows the mesh. The
igniter is a strong one by choice; how a flame turns into a detonation by
itself is shown in [531](#relief-valve-flame-to-detonation). The stop is at 10 cm, since the morphing folds
this mesh past 12 cm.

Reproduce (the tubes in seconds, the container in about 15 minutes on 4
cores):

```sh
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/shock_tube_mach5.toml --out output/shock_tube_mach5
target/release/foehn flow examples/cases/flow/detonation_tube.toml --out output/detonation_tube
target/release/foehn flow examples/cases/flow/hydrogen_container_detonation.toml --out output/hydrogen_container_detonation
python3 -m tools.plot.detonation tube docs/figures/gallery output/detonation_tube
python3 -m tools.plot.detonation container docs/figures/gallery output/hydrogen_container_detonation
```

or check the whole feature with one command:

```sh
python3 tools/check/relief_valve_detonation.py
```

Recipe: [530](../recipes/moving-solids.md#relief-valve-detonation).

<a id="relief-valve-flame-to-detonation"></a>
## 531. A flame between stacks of cargo turns into a detonation

<img src="../figures/gallery/container_ddt_fields.png" alt="Six panels of a 2D container section 6 m wide and 2.4 m high with four brown stacks of cargo of different heights on the floor, a relief plate over the roof vent and open air above. Temperature at 23 ms: a flame tongue of 2500 K has filled the left end, runs over the first stack and curls into the gap behind it, the rest is cold, the plate has lifted 1 mm. At 25 ms the flame has passed the second stack and touches the open plate, 10 mm of lift. At 26.2 ms a round front of 3200 K stands right of the third stack and a second burnt pocket in the gap before it, hot gas puffs out under both edges of the plate, 42 mm of lift. Pressure at 26.2 ms on a logarithmic scale: 4 bar in the burnt left part, 20 to 50 bar behind the round front, still air at 1 bar ahead of it. At 26.6 ms the front has nearly reached the right wall and turns down into the last gap. Highest pressure of the run: 5 to 10 bar in the left half, 15 to 100 bar in the right half, the most in the corners." width="800" height="827">

Stage RV7, the case between the slow flame of
[421](#relief-valve-deflagration), for which a relief valve is made, and the
detonation of [530](#relief-valve-detonation), for which it is useless. The
same container, vent, plate and spring with 30 vol% hydrogen in air, four
stacks of cargo on the floor, and only a small burnt kernel of 8 cm to start
from. For 20 ms nothing seems to happen. Then the flame runs over the first
stack, is drawn into the gaps and gets faster with every stack. The plate
does its work: it lifts at 21 ms. But the flame pushes the fresh gas ahead
of it, and at 25.2 ms some of this gas ignites by itself, first in the slot
under the plate's edge, then in the corners between the second and the
third stack. From there a detonation starts: 2400 m/s at first, 1979 m/s in
the last metre. It strikes the far wall at 26.8 ms with 43 bar, while the
plate stands at 66 of its 100 mm. After 23 ms a twelfth of the
hydrogen had burnt; from 26 to 27 ms more than a third of it burns.

<img src="../figures/gallery/container_ddt_history.png" alt="Two panels from 15 to 30 ms. Top: the pressure below the plate rises slowly from 1 bar at 15 ms to 1.4 bar at 23 ms, then to 6 bar at 25 ms and 8 bar at 25.8 ms; the pressure at the far wall stays at 1.1 bar until it jumps to 43 bar at 26.8 ms. A dotted line at 26.3 ms marks the detonation in the last metre, 1979 m/s. Bottom: the plate lift leaves zero at about 21 ms, passes 46 mm at the dotted line and strikes the 100 mm stop at 27.5 ms." width="800" height="580">

<img src="../figures/gallery/container_ddt.gif" alt="Animation of the container with four stacks of cargo, temperature above and pressure below: a small flame ball grows at the left wall, runs over the stacks and into the gaps, the plate begins to lift, then bright round fronts start between the stacks and cross the right part of the container in a few frames; blast waves leave under both edges of the plate." width="512" height="704">

**Nothing switches from one model to the other.** The flame burns at its
burning speed (`[chemistry.deflagration]`), and all fresh gas carries its
induction progress (`[chemistry.detonation]`). Where the flame compresses
and heats the gas ahead of it for long enough, the gas ignites; where
enough of it ignites at once, the pressure wave ignites its neighbour, and
that is the detonation. Its speed is a result: it starts overdriven and
settles at 1979 m/s, 0.6 % below the exact Chapman–Jouguet speed of the
fresh gas, 1991 m/s.

**What is set, not computed.** The factor of the flow on the burning speed.
Cells of 2 cm do not see how the flow between the stacks wrinkles the
flame front; the case lets this factor grow with the radius of the flame up
to 16 times the laminar speed of 2.1 m/s. With at most 6 the flame, on
cells of 4 cm, had burnt nearly all of the gas before the last corner
ignited, and no detonation ran. So the case shows how such an accident goes, not whether it
happens in a given container, and the place and the time of the first
ignition move with the factor and with the mesh.

**Limits of stage RV7.** A demonstration (hero case) with the limits of
530: 2D, rigid walls and cargo, no friction, no turbulence model, no
measurement to compare with. A single corner cell saw 350 bar for a moment;
such a number belongs to the mesh.

Reproduce (about 8 minutes on 4 cores):

```sh
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/hydrogen_container_ddt.toml --out output/hydrogen_container_ddt
python3 -m tools.plot.detonation ddt docs/figures/gallery output/hydrogen_container_ddt
```

or with its numbers judged:

```sh
python3 tools/check/relief_valve_detonation.py --only cargo
```

Recipe: [531](../recipes/moving-solids.md#relief-valve-flame-to-detonation).

<a id="relief-valve-3d"></a>

## 533. A container in 3D: a detonation under a plate on four coil springs

<img src="../figures/gallery/container_3d.png" alt="Four views of a transparent container 6 m long and 2.4 m wide with six brown blocks of cargo on the floor and a steel plate on four small conical coil springs over a vent in the roof. At 26.0 ms a blue balloon of burning gas at 2 bar fills the left end, runs over the first stack and hangs into the gap behind it. At 28.4 ms, plate lift 7 mm, the burning gas has filled the left half, green at 4 to 6 bar, and stands yellow and red at 10 to 30 bar against the tall third stack. At 29.0 ms, lift 19 mm, a red front of 20 to 50 bar has jumped over the third stack. At 29.6 ms, lift 39 mm, the front is a tall curved sheet at 10 to 20 bar close to the right wall, and hot gas and a pressure wave leave under the plate." width="800" height="549">

Stage RV8, the relief valve of [417](#relief-valve-body) to
[531](#relief-valve-flame-to-detonation) as a thing with a width: a 20 ft
container 2.4 m wide, a square vent of 0.96 m in its roof, a plate of
1.36 m on four conical coil springs, and four stacks of cargo, two of them
with an aisle between them. 30 vol% hydrogen in air, lit by a burnt kernel of
12 cm at the left end. The pictures show the surface of the burning gas,
coloured by its pressure, and as a pale veil the front of the pressure wave.

The flame needs 24 ms to climb over the first stack; then the plate lifts off.
At 27.7 ms gas behind the first stack ignites by itself, at 28.5 ms gas at
the edge of the vent ignites above the Chapman–Jouguet pressure, and a
detonation runs over the third stack into the right part of the container.
It strikes the far wall at 29.9 ms with 39 bar. By then the plate has lifted
50 mm; it reaches its stop at 100 mm at 31.0 ms, when most of the gas has burnt.

<img src="../figures/gallery/container_3d_springs.png" alt="Close view of the plate over the vent on four conical coil springs held by two steel frames. Left, at 24.0 ms, the plate is closed and the coils stand open. Right, at 31.0 ms, the plate has lifted 100 mm and the springs are pressed to half their height with their wide coils flat against the frame, while blue and green burning gas and pale pressure waves stream out on all sides under the plate." width="800" height="283">

**The springs are those of [532](structure.md#coil-spring).** The
force on the plate is the table that `structure.coilcurve` computed from the
wire with beam elements, and the pictures draw the wire in the shape these
beams have at the lift of the plate: the wide coils lie down first, and each
spring pushes with 3.1 kN on the seat and 6.8 kN at the stop. The colour of
the wire is how far it has moved from its free shape, from 0 (blue) to 300 mm
(red). The gas does not see the wire.

<img src="../figures/gallery/container_3d_history.png" alt="Three panels from 0 to 33 ms. Pressure on a logarithmic scale: below the plate it stays near 1 bar until 23 ms and climbs to 5 to 10 bar at 28 ms; at the far wall it stays at 1 bar until it jumps to 39 bar at 30 ms. Force of the four springs: 12.4 kN until 26 ms, then up to 27.4 kN at 31 ms. Plate lift: zero until 25 ms, 100 mm at 31.0 ms, a rebound to 89 mm and up again." width="800" height="780">

<img src="../figures/gallery/container_3d.gif" alt="Animation of the transparent container: a small dark blue ball of burning gas grows slowly at the left end, swells over the first stack, turns green and yellow as the pressure rises, bursts over the tall third stack and crosses the right half in a few frames; the plate on its four springs rises, and burning gas and pressure waves spread over the roof." width="640" height="400">

**What is new for 3D.** The explicit path of 530 needed nothing: it works on
any hexahedral mesh. New is the way the mesh follows the plate.
`morphing = "column"` lets every column of cells over the plate share the lift
evenly; so a cell folds only when the lift has used up the whole space above
the plate, while the harmonic weights fold cells of 4 cm after 3 cm of lift.
The cells in the gap stretch from 1 to 6 cm, their number stays.

**The same story as in 2D, 3 ms later.** The flame starts as a ball, not as a
cylinder, and has a third direction to spread into, so it takes longer to
reach the stacks (first self-ignition at 27.7 ms against 25.2 ms). 84 % of the
hydrogen that burnt did so in the flame, 16 % by self-ignition. Over the last
0.9 m the front runs at 2080 m/s, 4 % above the exact Chapman–Jouguet speed
of 1991 m/s: it is still slowing down when it meets the wall. Mass and energy
close to 1e-13 on the moving mesh.

**Limits of stage RV8.** A demonstration (hero case) with the limits of 530
and 531: the wrinkling factor of the burning speed is a set value, 4 cm
cells on one mesh, rigid walls and cargo, no friction, no measurement to compare
with. The plate only translates; it does not tilt. A single corner cell saw 238 bar for a moment; such
a number belongs to the mesh. The run is one half of a container that is
the same on both sides of its middle plane.

Reproduce (about 35 minutes on 4 cores, 21 GB of field files):

```sh
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/hydrogen_container_3d.toml --out output/hydrogen_container_3d
target/release/foehn call structure.coilcurve --input examples/cases/tools/relief_valve_coil.json
python3 -m tools.plot.container_3d output/hydrogen_container_3d output/relief_valve_coil docs/figures/gallery
```

or with its numbers judged (without `--full` only the first millisecond):

```sh
python3 tools/check/relief_valve_3d.py --full
```

Recipe: [533](../recipes/moving-solids.md#relief-valve-3d).

<a id="container-hero-video"></a>

## 588. The loaded container as a rendered video: flame, detonation and relief plate

<img src="../figures/gallery/container_hero.png" alt="Rendered picture of a blue steel container cut open along its near wall on a dark floor. Inside, crates and cartons stand in four stacks while pale orange burning gas fills most of the container and white curved fronts of the pressure wave run to the right; on the roof a steel plate on four coil springs under two yellow frames has lifted off its seat." width="800" height="450">

<img src="../../assets/readme/hero_container.webp" alt="Video of 18.6 seconds: the closed container, whose near wall fades away; a small flame at the left end grows over the first stack in fast forward; in slow motion it turns into a detonation that runs to the far wall while the plate on the roof lifts; then the same milliseconds again from close to the plate, its four springs pressed flat as pale shells of the pressure wave and reddish gas stream out from under it." width="800" height="450">

[MP4, 1280 x 720](../../assets/readme/hero_container.mp4).

The run of [533](#relief-valve-3d), rendered. **The gas is the result of the
run and nothing else:** its light grows with its density and temperature
(dark below 1300 K) and at the flame front, its colour is that of a black body
at a temperature that follows the gas, and the pale shells are where the
pressure jumps from cell to cell. A real hydrogen flame is almost invisible:
the colour shows the temperature. **The rest is drawn:** the steel container,
the crates and cartons, the plate, the frames and the floor are props of the
sizes of the case; the four springs have the wire shape that
`structure.coilcurve` computed, at the lift of the plate in the run.

Time runs at three speeds, and every picture carries the time of the run:
the flame in fast forward up to 26.2 ms, then 26.2 to 30.8 ms in slow motion,
and 27.2 to 33 ms once more from close to the plate. Between two snapshots of
the run the fields are mixed linearly. The camera closes by one stop when the
detonation starts.

**Limits.** Those of 533: a demonstration, not a validated blast. The
pictures add no accuracy; cells of 4 cm are drawn smoothed, and the gas
casts its light on the walls through point lights that stand for it.

Reproduce: recipe [588](../recipes/moving-solids.md#container-hero-video).

