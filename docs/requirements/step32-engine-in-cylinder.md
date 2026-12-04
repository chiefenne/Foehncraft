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
owned by KoflCraft; this solver reads version 0.2 and refuses others):

| File | Content |
|---|---|
| `motion.json` | bodies with motion laws, axes and check values; the four patch lists (body, body sliding, sliding, fixed); epochs with `start`, `end` and the certified range `valid_from`, `valid_to`; events; the quality certificate per epoch and angle; expected domain volumes; BLAKE3 digests |
| `epoch_<k>.vtkhdf` | the mesh of epoch k at its rest angle with `PointData/weight_<body>` |
| `transfer_<k>.h5` | overlap volumes and centroids of event k (stage EN1) |

No mesher call happens during a run. Both sides have tools with structured
input and output (D77, D196): `motion.build` and `motion.check` in
KoflCraft, `motion.replay` and `motion.example` here.

## 3. Stages

Solver (this repository):

| Stage | Content | State |
|---|---|---|
| EN0 | Bundle reader; node motion by weights; geometry on the device; `motion.replay`; refresh of the solver's operators in place, measured against the rebuild | reader, motion, replay and example built (section 4); the refresh in place is open |
| EN1 | Event: transfer of all fields and old time levels, limiter, flux repair, ledger rows of the event, restart across events, ranks | not started |
| EN2 | Closure and opening as epochs: regions split and joined, p₀ per closed region | not started |
| EN3 | Engine frame: crank angle as time axis in outputs, `engine.estimate`, `engine.report`, cycle statistics | not started |
| EN4 | Validation on low-speed cases with exact results and published measurements | not started |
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
  certified range that reaches more than one period beyond its epoch).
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
  velocity of the case; restart and ranks as in stage MS0. A run uses one
  epoch and stops with MOV007 at its end.
- **Replay** (`motion.replay`): 12 checks per bundle (the recipe lists
  them), `replay.json`, `replay.csv`, VTKHDF frames. All five test bundles
  of KoflCraft's stage KE0 pass; the solver finds the mesher's certificate
  numbers to 10⁻¹³.
- **Example** (`motion.example`): a box chamber with a piston on a crank,
  as a fixture that needs no mesher.

Evidence and gaps: `engine.motion-bundle` in
[features.toml](../verification/features.toml); gallery and recipe
`engine-motion-bundle`.

## 5. Open after EN0

- **Pressure at an accelerating wall (defect of stage MS0).** The
  least-squares pressure gradient of a wall cell takes a zero normal
  gradient of the pressure at the wall. At a wall with a normal
  acceleration a_w the momentum equation gives ∂p/∂n = −ρ a_w·n instead.
  On the piston box the gas velocity in the cell layer at the piston is
  about half of the exact one; p₀, mass and density are not affected. The
  fix gives the wall row of the gradient its value (through the
  balanced-force arrays of D154) and is checked against the exact uniform
  compression. Needs the maintainer's go.
- **Refresh in place.** The solver's operators are built again in every
  step (an algebraic multigrid setup per step). Refreshing coefficients on
  a fixed pattern on the device, and the multigrid on a fixed hierarchy,
  is measured against the rebuild; this is solver-speed work and needs the
  maintainer's go.
- **GPU run** of the motion device (`foehn motion replay DIR --backend
  cuda --check-host`), on the maintainer's GPU.
