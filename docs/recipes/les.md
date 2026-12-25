# Large-eddy simulation

Part of the [Recipes](../recipes.md): large-eddy and hybrid RANS-LES
simulation (step 37; keys on the
[key page](../cases/flow-keys.md#les-numerics)).

| # | Recipe |
|---|---|
| 479a | [Run a transient flow with low numerical dissipation](#les-numerics) |
| 479b | [Run a large-eddy simulation with a subgrid model](#les-subgrid) |
| 479c | [Average an LES over its homogeneous directions](#les-statistics) |
| 479d | [Run a hybrid RANS-LES on k-ω SST](#les-hybrid) |
| 479e | [Feed turbulence into an LES through a velocity inlet](#les-inflow) |
| 479f | [Run a wall-modelled LES on a mesh that does not resolve the wall layer](#les-wall-model) |
| 479g | [Take explicit Runge–Kutta steps instead of Crank–Nicolson](#les-time) |
| 479h | [Run an LES of thermal mixing in a pipe junction](#les-tjunction) |
| 479i | [Keep an LES on polyhedra stable without damping it everywhere](#les-blend) |
| 479j | [Get the wall heat flux of a wall-modelled LES right, also at high Pr](#les-thermal-wall) |
| 479k | [Run an LES on ranks](#les-ranks) |
| 479l | [Take Runge–Kutta steps on a wall-resolved mesh](#les-imex) |
| 479m | [Run an LES of a free jet fed by synthetic turbulence](#les-jet) |
| 479n | [Run a periodic channel on ranks](#les-ranks-periodic) |
| 479p | [Let a DDES shear layer become turbulent early](#les-grey-area) |
| 479o | [Let the subgrid model find its own coefficient](#les-dynamic) |
| 507 | [Run a large-eddy simulation of two fluids](#les-vof) |
| 522 | [Choose the closures of two fluids for your mesh, and prove the choice](#les-vof-closures) |

---

<a id="les-numerics"></a>
## 479a. Run a transient flow with low numerical dissipation

**Take the kinetic-energy-preserving convection and the transient
Rhie–Chow form, and read the loss from the ledger.**

```toml
[solver]
algorithm = "piso"
outer_iterations = 20        # converged outer iterations (Crank–Nicolson)
outer_tolerance = 1e-9
rhie_chow = "transient"      # pressure smoothing scales with the step

[solver.momentum]
scheme = "central"
kinetic_energy_preserving = true   # arithmetic face mean, no limiter, no bounding

[time]
scheme = "crank-nicolson"

[balance]
every = 10
```

- `kinetic_energy_preserving` needs `scheme = "central"` and
  `central_blending = 1` (CASE004 otherwise). Face fluxes must be divergence
  free: converge the pressure tightly and use outer iterations.
- `rhie_chow = "transient"` is refused in steady runs; results at a steady
  state then depend on the step, which is why the default stays D27.
- The numerical dissipation of the run is in `balance.csv` (columns
  `scheme_dissipation` and `pressure_dissipation`) and in the log; compare it
  with the subgrid dissipation of `[les]` ([479b](#les-subgrid)).
- `python3 tools/check/les0_numerics.py` runs the Taylor–Green case with all
  variants and prints PASS or FAIL per step.

---

<a id="les-subgrid"></a>
## 479b. Run a large-eddy simulation with a subgrid model

**Add `[les]` to a transient case with the low-dissipation numerics of
[479a](#les-numerics); read the subgrid and numerical dissipation from the
ledger.**

```toml
[les]
model = "sigma"              # sigma (default) | wale | vreman | amd | none
# constant = 1.35            # the published value of the model by default
filter_width = "cube-root"   # cube-root (default) | max-extent | face-distance

[solver]
algorithm = "piso"
outer_iterations = 10
rhie_chow = "transient"

[solver.momentum]
scheme = "central"
kinetic_energy_preserving = true

[time]
scheme = "crank-nicolson"

[balance]
every = 4                    # balance.csv gets the column subgrid_dissipation
```

- `[les]` needs a transient, laminar case (no `[turbulence]`; hybrid
  RANS-LES is `[turbulence.hybrid]`), no regions, no multiphase model, no
  all-speed form and for now no species (LES001). Energy and passive
  scalars work, with a subgrid flux at their turbulent Prandtl number, and
  several ranks give the same bits as one.
- σ is the default: it vanishes at walls with the right y³ and in pure shear,
  so a wall-resolved LES needs no damping function. WALE is closest in time on
  the Taylor–Green vortex; Vreman and AMD are there for comparison.
- `model = "none"` runs an implicit LES with the same fields and ledger
  rows: compare its numerical dissipation with the subgrid dissipation of a
  model run.
- The quality check is in the ledger: at the dissipation peak the subgrid row
  should be clearly above the numerical row. The fields `nu_sgs`,
  `sgs_viscosity_ratio` and `filter_width` show where the model acts.
- `python3 tools/check/les_subgrid.py` runs the five models on the
  Taylor–Green vortex at Re 1 600 and checks the peak against the DNS.

---

<a id="les-statistics"></a>
## 479c. Average an LES over its homogeneous directions

**Name the homogeneous directions in `[output.statistics]`; the profile,
spectra and correlations come out as tables.**

```toml
[output.statistics]
start = 70.0                 # after the start-up has washed out
homogeneous = ["x", "z"]     # a channel: average over the planes y = const
spectra = true               # E(k) and R(r) along x and z
```

- The cells must form equally spaced lines along each homogeneous direction
  (a generated or structured hex mesh); otherwise the run stops with an
  error at the start.
- `statistics_profile.csv`: the plane means, rms and covariances over the
  remaining coordinate; `statistics_spectra_<axis>.csv` (E_uu, E_vv, E_ww
  over the wavenumber, m³/s²) and `statistics_correlation_<axis>.csv`
  (R_uu, R_vv, R_ww over the separation).
- Start the statistics after the transient: in a channel watch the wall
  force in `forces.csv` level off.
- `python3 tools/check/les_statistics.py --output DIR` reads a channel run
  in wall units against the law of the wall and Dean's correlation.

---

<a id="les-hybrid"></a>
## 479d. Run a hybrid RANS-LES on k-ω SST

**Take a transient SST case with low-dissipation numerics and add
`[turbulence.hybrid]`.**

```toml
[turbulence]
model = "k-omega-sst"
wall_treatment = "low-re"      # first cell at y+ ≈ 1

[turbulence.hybrid]
model = "iddes"                # ddes (default) | iddes | shielded-sigma
# length = "sla"               # ddes and shielded-sigma: the shear-layer-adapted length

[solver]
algorithm = "piso"
rhie_chow = "transient"

[solver.momentum]
scheme = "central"
kinetic_energy_preserving = true

[time]
scheme = "crank-nicolson"
```

- IDDES resolves attached boundary layers away from the wall (wall-modelled
  LES); DDES keeps them in RANS and resolves only separated regions.
- `shielded-sigma` needs no `[les]` section: it uses the σ model with its
  published constant in the LES region.
- The output has `les_region` (0 RANS, 1 LES) and `hybrid_length` (Δ).
- Steady cases and ranks are refused (LES001); other turbulence models
  cannot take the option.

---

<a id="les-inflow"></a>
## 479e. Feed turbulence into an LES through a velocity inlet

**Add `[[synthetic_inflow]]` for the inlet with the Reynolds stresses and
the eddy size you expect there.**

```toml
[boundary.inlet]
type = "velocity-inlet"
velocity = [1.0, 0.0, 0.0]

[[synthetic_inflow]]
boundary = "inlet"
reynolds_stress = [0.01, 0.01, 0.01, 0.0, 0.0, 0.0]   # uu vv ww uv uw vw (m²/s²)
length_scale = 0.15          # eddy size σ (m), at least two cells
method = "divergence-free"   # divergence-free (default) | sem
seed = 2026
```

- The inlet must be a velocity inlet whose values do not change in time;
  steady cases and ranks are refused (LES002).
- The tensor must be positive semi-definite (realizable); a boundary-layer
  inlet takes uv < 0.
- Keep `divergence-free`: `sem` puts several times more pressure noise into
  the domain ([479e](../gallery/les.md#les-inflow)).
- Read the development of the turbulence from `[output.statistics]` with
  `homogeneous` set to the directions along the inlet
  ([479c](#les-statistics)).
- `python3 tools/check/les_inflow.py` runs both methods and prints PASS or
  FAIL per step.

---

<a id="les-wall-model"></a>
## 479f. Run a wall-modelled LES on a mesh that does not resolve the wall layer

**Add `[les.wall_model]` to an LES whose first cells are far above the
viscous sublayer; read the wall stress from the wall forces.**

```toml
[les]
model = "sigma"

[les.wall_model]
exchange_layer = 3           # the exchange point in the third cell from the wall
# boundaries = ["bottom"]    # default: every wall
# time_filter = 0.5          # s: filter the exchange velocity
# tssc = true                # total-shear-stress-conserved correction below it
# tssc_average = 5.0         # s: time scale of its averages
```

- Size the cells for the outer layer: in a channel at Re_τ 1 000, 32 × 24 ×
  24 uniform cells (Δx⁺ 200, Δy⁺ 85) give the wall stress of Dean's
  correlation ([479f](../gallery/les.md#les-wall-model)). Keep the exchange
  point in the log layer (y⁺ above about 50, y below about 0.3 δ).
- The exchange layer is found by walking along the wall normal from cell to
  cell; on hex meshes this is exact, on other cells the walk stops where no
  face lies within 45° of the normal.
- The wall stress is in `forces.csv`; the velocity gradient at the wall of
  a wall-modelled run is not the wall stress.
- The wall model runs on one rank only for now (LES001). With energy or a
  passive scalar the walls of the model also take their heat flux from the
  exchange point ([479j](#les-thermal-wall)).
- `python3 tools/check/les_wall_model.py` runs the kernel tests, two
  refusals and short channel runs, and with `--output` reads full runs.

---

<a id="les-time"></a>
## 479g. Take explicit Runge–Kutta steps instead of Crank–Nicolson

**Set `scheme = "rk3"` in `[time]` and size the step by the Courant
number; the outer iterations go.**

```toml
[solver]
algorithm = "piso"
correctors = 2               # per stage; the momentum matrix is diagonal
rhie_chow = "transient"

[time]
scheme = "rk3"               # three projected stages per step, third order
time_step = 0.1              # Courant number about 0.45 on the 32³ vortex
# adaptive = true            # or follow the Courant number:
# max_cfl = 0.8
```

- One rk3 step costs three momentum assemblies and three pressure solves,
  but no outer iterations: on the Taylor–Green vortex at Re 1 600 it is
  1.7 times faster than Crank–Nicolson at the same step with the same peak
  dissipation, and 3.3 times faster at twice the step (peak +4 %,
  [479g](../gallery/les.md#les-time)).
- The step is stable up to a Courant number of about 1.7 (√3) for central
  convection and a diffusion number ν Δt/Δx² of about 0.6 in one
  direction (0.2 on a cube mesh in 3D, with ν + ν_sgs); the vortex runs
  at 0.83 without trouble, but the numerical dissipation in the ledger
  doubles. Keep the Courant number below about 0.5 for LES statistics.
- With `rhie_chow = "transient"` the pressure smoothing scales with the
  step for every scheme, so the kinetic energy of a vortex converges at
  first order in Δt; the step itself is third order (the shear wave of the
  check has no pressure).
- Laminar and LES runs only (no RANS or hybrid model) on the plain
  incompressible solver; energy and passive scalars take one BDF2 step
  after the last stage (LES003 lists what is refused). Several ranks give
  the bits of one rank.
- `python3 tools/check/les_time.py` checks the order and a short vortex
  against Crank–Nicolson; `--full` runs the four vortex runs of the gallery.

---

<a id="les-tjunction"></a>
## 479h. Run an LES of thermal mixing in a pipe junction

**Put the pieces of step 37 together: polyhedra from a Gmsh mesh, the σ
model with its subgrid heat flux, synthetic eddies on the inlet, the
explicit step, and time statistics of the temperature.**

```toml
[mesh]
file = "../../meshes/tjunction_les.msh"   # gmsh -3 examples/meshes/tjunction_les.geo
polyhedral = true

[energy]
initial = 300.0

[[synthetic_inflow]]
boundary = "inlet_main"
reynolds_stress = [0.000625, 0.000625, 0.000625, 0.0, 0.0, 0.0]   # 5 % of 0.5 m/s
length_scale = 0.01

[solver]
algorithm = "piso"
rhie_chow = "transient"
[solver.momentum]
scheme = "central"
kinetic_energy_preserving = true   # the Gauss pressure gradient comes with it here (D174)

[les]
model = "sigma"              # its subgrid heat flux uses the turbulent Prandtl number 0.85

[time]
scheme = "rk3"
time_step = 5.0e-4           # Courant number about 0.5 in the branch jet

[output.statistics]
start = 1.0                  # after one flow-through of the mixing zone
```

- `statistics.vtkhdf` holds `mean_temperature` and `rms_temperature`; the
  rms near the wall downstream of the junction is the measure of thermal
  fatigue ([479h](../gallery/les.md#les-tjunction)).
- Size the step by the fastest stream in the smallest cells: the branch jet
  at 1 m/s in cells of 1.25 mm here.
- The kinetic-energy-preserving convection runs on these polyhedra with the
  Gauss pressure gradient, which the solver sets on a mesh with skewed faces
  (a note in the log). With the least-squares gradient the run diverged at
  step 414 ([479i](#les-blend)).
- Gmsh's own optimisation of the tetrahedra gives polyhedra the solver
  takes; the Netgen optimisation left one face whose centre distance points
  against its normal (GEN001). Without buoyancy the temperature is passive.
  With `[gravity]` and a Boussinesq term the hot branch fluid would rise.
- `python3 tools/check/les_tjunction.py` makes the mesh, runs 40 steps and
  checks the heat balance; `--output DIR --figure PREFIX` reads the full
  run (about 45 minutes on 4 cores).

<a id="les-blend"></a>
## 479i. Keep an LES on polyhedra stable without damping it everywhere

**Run the kinetic-energy-preserving convection on an unstructured mesh, and
add linear upwind only on the faces that need it.**

```toml
[solver]
rhie_chow = "transient"
# pressure_gradient = "gauss"     # set by the solver on skewed meshes (remediation = "auto")

[solver.momentum]
scheme = "central"
kinetic_energy_preserving = true
blending = "wiggle"               # or "mesh-quality", "mesh-quality-wiggle"; default "constant"
blending_upwind = 0.2             # the largest linear-upwind share of a face
# blending_skewness = [0.2, 0.5]           # mesh-quality ramps
# blending_non_orthogonality = [30.0, 60.0]
# wiggle_threshold = 1e-3
```

- Start with the pure form: on polyhedra from Gmsh tetrahedra (46 000 cells,
  [479i](../gallery/les.md#les-blend)) the kinetic-energy-preserving
  convection with the Gauss pressure gradient ran 5 000 steps without any
  upwind. The log says when the solver switched the gradient; keep
  `solver.remediation = "auto"`.
- Read `pressure_dissipation` and `scheme_dissipation` in `balance.csv`.
  Negative values feed kinetic energy. A pressure part that stays negative
  and grows is the least-squares gradient on skewed faces; a negative scheme
  part that grows calls for `blending = "wiggle"`.
- `wiggle` turns a share of the central face value into linear upwind only
  where the velocity zigzags from cell to cell, and leaves smooth regions
  untouched (the Taylor–Green vortex loses the same energy as without it).
  `mesh-quality` adds a fixed share on faces of poor quality; the log lists
  the quality percentiles, so the ramps can be set where the poor faces are.
  A good mesh (99 % of faces below skewness 0.17 here) gets almost none.
- `constant` with `central_blending` below 1 is the old way: the same
  linear-upwind share on every face, which damps the resolved turbulence
  everywhere.

---

<a id="les-thermal-wall"></a>
## 479j. Get the wall heat flux of a wall-modelled LES right, also at high Pr

**Nothing to switch on: with `[les.wall_model]`, the energy equation and
the passive scalars take the wall heat flux from the exchange point with
their `wall_function`. For liquids and oils choose the integrated wall
layer and the high-Pr turbulent Prandtl number.**

```toml
[fluid]
specific_heat = 1000.0
conductivity = 0.0071428571         # Pr = μ c_p/k = 7

[energy]
initial = 300.0
wall_function = "integrated"        # D173: the wall layer integrated from the wall
turbulent_prandtl_model = "kays-crawford-hp"   # D172: Pr_t rises at the wall with Pr
# wall_function = "kader"           # default; fine at Pr ≈ 1
# wall_function = "none"            # molecular conduction at the wall (no model)

[les]
model = "sigma"

[les.wall_model]
exchange_layer = 3

[boundary.bottom.energy]
temperature = 300.0                 # or heat_flux: the flux stays, the model
                                    # gives the wall temperature
```

- The wall flux is q_w = ρ c_p u_τ (T_w − T_e)/T⁺(h⁺) with the u_τ of the
  wall stress and the temperature T_e of the exchange cell; it is the
  conductivity of the wall face, so `heat.csv`, the energy ledger and the
  wall values carry it ([479j](../gallery/les.md#les-thermal-wall)).
- At Pr 0.71 `kader` and `integrated` agree within a few per cent. At
  Pr 7 and above the conductive sublayer is far thinner than the first cell
  and its resistance (the P-function) dominates T⁺: use `integrated` with
  `kays-crawford-hp` (set 2019; `kays-crawford-hp-2016` for the older set).
  `integrated-van-driest` takes van Driest's damping instead of the
  variable one.
- The same keys work in RANS: `wall_function = "integrated"` on the heated
  pipe at Re 10⁵ gives Nu within 3.2 % of Gnielinski at Pr 0.71, 7 and 50.
- Properties are taken constant across the wall layer (the variable-property
  form of D173 is not built yet); keep the exchange point in the log layer
  as for the wall stress.
- `python3 tools/check/les_thermal_wall.py` runs the kernel tests (the
  step 21 tables), the RANS pipe at three Prandtl numbers and short heated
  channel runs; with `--output` it reads full runs.

---

<a id="les-ranks"></a>
## 479k. Run an LES on ranks

**Set `rank_count` (or pass `--ranks N`); the output is that of one
rank, also on meshes with periodic pairs ([479n](#les-ranks-periodic)).**

```toml
[run]
rank_count = 4          # threads of this process, or mpirun -n 4 foehn flow (mpi build)

[les]
model = "sigma"

[les.wall_model]        # the columns of all walls on every rank
exchange_layer = 3

[[synthetic_inflow]]    # the eddies of the whole inlet on every rank
boundary = "xmin"
reynolds_stress = [0.01, 0.01, 0.01, 0.0, 0.0, 0.0]
length_scale = 0.15

# or hybrid RANS-LES:
# [turbulence]
# model = "k-omega-sst"
# [turbulence.hybrid]
# model = "ddes"
# length = "sla"
# [initial]
# turbulence_intensity = 0.05   # give the start values of k and omega on ranks
# viscosity_ratio = 10.0
```

- `foehn flow case.toml --ranks 1` runs the same case on one rank; every
  table, field file and the restart file have the same bytes
  ([479k](../gallery/les.md#les-ranks)). ranks.vtkhdf holds the rank of
  every cell.
- The wall model runs on ranks with `rank_count` (also its TSSC
  correction and the thermal wall model), not in the `[run] ranks` check.
  Periodic channels and the Taylor–Green vortex run on ranks since MPI
  step W10 ([479n](#les-ranks-periodic)).
- With k-ω or k-ε, set the start values of k and ω (or ε) in `[initial]`:
  the default from the inlet faces is taken per rank and differs from one
  rank.
- `--backend cuda` runs the subgrid model in the device kernels
  `sgs_cells` and `sgs_faces` (build the PTX module with
  `python3 gpu/ptx-kernels/build.py`).
- `python3 tools/check/les_ranks.py` compares one and several ranks for the
  σ model, synthetic inflow, DDES, IDDES, shielded σ, the periodic
  Taylor–Green vortex and the wall model with columns that cross the cuts.
  Case
  `les_wmles_channel_inflow_ranks.toml`: a heated channel entrance with the
  wall model and synthetic inflow on four ranks.

---

<a id="les-imex"></a>
## 479l. Take Runge–Kutta steps on a wall-resolved mesh

**Set `scheme = "rk3-imex"`: the convection stays explicit, the diffusion
becomes implicit in every stage, and the step is sized by the Courant
number alone.**

```toml
[solver]
algorithm = "piso"
correctors = 2               # keep two: one diverges on stiff wall cells
rhie_chow = "transient"

[time]
scheme = "rk3-imex"          # Wray RK3 for convection, implicit diffusion
time_step = 0.2              # 125 times the explicit diffusion limit at the wall
# adaptive = true            # or follow the Courant number:
# max_cfl = 0.8
```

- On a wall-resolved mesh (Δy⁺ ≈ 1) the diffusion number ν Δt/Δy² of the
  wall cells, not the Courant number, limits the explicit `rk3` (about 0.6
  in one direction). `rk3-imex` lifts that limit: the suddenly forced
  channel of [479l](../gallery/les.md#les-imex), whose first cell is
  0.0048 high, runs at Δt = 0.4 (250 times the explicit limit) within
  0.08 % of the analytic solution, where `rk3` diverges above Δt = 0.0016.
- The scheme is the low-storage RK3 of Spalart, Moser & Rogers (1991) in
  Butcher form: third order for convection, second order with diffusion
  (measured 2.0 on the channel and 3.0 on the convection-dominated shear
  wave). The implicit part is the two-point difference of the molecular
  and subgrid stress; the gradient corrections of graded or skewed meshes
  and the transposed stress stay explicit.
- A step costs about 10 % more than `rk3` (one more face assembly per
  stage, a Jacobi-preconditioned solve with neighbours); where the
  diffusion does not limit the step, `rk3` is the cheaper choice.
- Keep `correctors = 2`: with one PISO corrector the stiff start-up
  diverges, as it does with Crank–Nicolson.
- The same refusals as `rk3` (LES003): laminar and LES only, no RANS or
  hybrid model, no variable density, multiphase, sprays, moving meshes.
- `python3 tools/check/les_imex.py` runs the stiff channel start-up against
  the analytic series, the order studies and the Taylor–Green vortex
  against `rk3`; `--full` the vortex to t = 12. Case
  `les_imex_channel_startup.toml`.

---

<a id="les-jet"></a>
## 479m. Run an LES of a free jet fed by synthetic turbulence

**Cut the nozzle out of a generated box with `remove`, put the synthetic
eddies on the nozzle's inlet and open the sides of the box at the ambient
pressure, so that the jet can draw in air.**

```toml
[mesh.generate]
type = "hex"
lower = [-0.02, -0.12, -0.12]     # a duct of one side length upstream of x = 0
upper = [0.4, 0.12, 0.12]         # 20 D downstream, 12 D across
cells = [70, 34, 34]
segments.y = [                    # D/10 across the jet, graded outwards
  { to = -0.01, cells = 12, ratio = 0.1 },
  { to = 0.01, cells = 10 },
  { to = 0.12, cells = 12, ratio = 10.0 },
]
# segments.x and segments.z alike; four boxes take the cells around the duct
remove = [
  { lower = [-0.02, -0.12, -0.12], upper = [0.0, -0.01, 0.12], name = "nozzle" },
  # ... three more around the duct, all named "nozzle"
]

[boundary.xmin]                   # now only the duct's inlet, D × D
type = "velocity-inlet"
velocity = [10.0, 0.0, 0.0]
[boundary.nozzle]                 # the duct walls and the plate around the exit
type = "wall"
[boundary.ymin]                   # and ymax, zmin, zmax, xmax: openings
type = "static-pressure-outlet"
pressure = 100000.0               # absolute; inflow takes it as total pressure

[[synthetic_inflow]]
boundary = "xmin"
reynolds_stress = [0.25, 0.25, 0.25, 0.0, 0.0, 0.0]   # 5 % of 10 m/s
length_scale = 0.006                                    # three cells across the duct

[solver.momentum]
scheme = "central"
kinetic_energy_preserving = true
blending = "wiggle"               # damps the zigzag of the thin lip shear layer
blending_upwind = 0.2

[les]
model = "sigma"

[time]
scheme = "rk3"
time_step = 1.0e-4                # Courant number about 0.5 at the exit

[output.statistics]
start = 0.15                      # after the jet front has left the box
```

- Several `remove` boxes may share one name: the faces they expose form
  one boundary. The box face that keeps only the duct's cells is the
  inlet, so the synthetic eddies (which cover a whole velocity inlet) feed
  the jet alone and not the ambient air.
- Pressure outlets let the ambient air in where the jet entrains it
  (`backflow = "total-pressure"`, the default): the sides must not be
  walls or symmetry planes, which would starve the jet of entrained air.
- The lip shear layer is only a few cells thick: without a sensor the
  first cells behind the lip zigzag along x. The wiggle sensor of
  [479i](#les-blend) adds linear upwind only where it sees the zigzag and
  leaves the rest of the jet central.
- Start with the duct full and the box at rest
  (`velocity = ["if(x < 0, 10.0, 0.0)", "0", "0"]`); begin the statistics
  once the jet front has left the box.
- `python3 tools/check/les_jet.py` checks the case, a 50-step run (mass
  balance, inflow, Courant number) and, with `--output DIR`, the mean jet
  of the whole run against the self-similar round jet (centreline decay,
  spreading, entrainment); case `les_square_jet.toml`, gallery
  [479m](../gallery/les.md#les-jet).

---

<a id="les-ranks-periodic"></a>
## 479n. Run a periodic channel on ranks

**Nothing to change in the case: set `rank_count` (or pass `--ranks N`)
on a mesh with periodic pairs; every output file is that of one rank.**

```toml
[boundary.xmin]
type = "periodic"
partner = "xmax"
mass_flow = 6.283185307179586   # held as an exact sum over the ranks
[boundary.xmax]
type = "periodic"
[boundary.zmin]
type = "periodic"
partner = "zmax"
[boundary.zmax]
type = "periodic"

[output.statistics]             # statistics and spectra over x and z, as on one rank
start = 10.0
homogeneous = ["x", "z"]
spectra = true

[run]
rank_count = 3                  # or foehn flow case.toml --ranks 3, or mpirun -n 3 foehn flow
```

- The partition may cut through a pair: a periodic face goes to the rank
  of its owner cell, and the cell behind its partner comes with the halo,
  like a neighbour across a cut; hexahedra, polyhedra and tetrahedra
  alike.
- `foehn flow case.toml --ranks 1` runs the same case on one rank; history,
  balance, statistics, spectra, field and restart files have the same bytes
  ([479n](../gallery/les.md#les-ranks-periodic)). ranks.vtkhdf holds the
  rank of every cell.
- A periodic domain without an open boundary (the Taylor–Green vortex)
  takes its pressure reference from the rank that owns the reference cell.
- Refused on ranks (with a message; run them on one rank, whose worker
  threads still run in parallel with `--threads`): a pair in the heat-flux
  mode (`periodic = "heat-flux"`, D109), the vertex limiter
  (`limiter = "mlp"`) of scalars or energy on a periodic mesh, and several
  fluid parts joined by periodic pairs (conjugate periodic modules).
- `python3 tools/check/ranks_periodic.py` runs the decomposition and rank
  tests and compares one and several ranks for the LES channel, a laminar
  channel held at its mass flow and polyhedra periodic in x and z;
  `--figure PREFIX` draws the picture of the gallery. Case
  `les_channel_ranks.toml`.

---

<a id="les-dynamic"></a>
## 479o. Let the subgrid model find its own coefficient

**Add `[les.dynamic]` to an `[les]` case; pick the averaging that matches
the directions in which the flow is homogeneous.**

```toml
[les]
model = "smagorinsky"           # or sigma, wale, vreman, amd: the constant becomes a start value

[les.dynamic]
averaging = "planes"            # one coefficient per plane y = const of a channel
homogeneous = ["x", "z"]        # the directions averaged over
# max_coefficient = 0.1         # an upper clip of C (none by default)
# filter_ratio = 2.0            # a fixed test-filter ratio instead of the stencil's own
```

- The averaging decides where the coefficient is constant: `volume` for
  homogeneous turbulence (the Taylor–Green vortex, a periodic box),
  `planes` with `homogeneous` for a channel or a boundary layer on a
  structured mesh, `lagrangian` (default) for anything else: it averages
  along the path lines of the resolved flow and needs no homogeneous
  direction. `local` (the stencil only) is noisy; give it a
  `max_coefficient`.
- The coefficient multiplies the model operator: C = C_s² for Smagorinsky,
  σ and WALE, C = c for Vreman and AMD. The field
  `sgs_dynamic_coefficient` holds C; in the Taylor–Green vortex the
  dynamic Smagorinsky model gives C_s 0.11 to 0.13 near the peak of the
  dissipation ([479o](../gallery/les.md#les-dynamic)).
- Planes need cells that share their coordinates outside the homogeneous
  directions (to 1e-6 of the domain size): a generated or extruded mesh.
  On an unstructured mesh take `lagrangian`.
- The test filter uses the face neighbours; on polyhedra its width follows
  from the stencil by itself, so no ratio needs setting. A periodic pair
  counts as a neighbour.
- On ranks and through a restart the coefficient is bitwise that of one
  rank and of an uninterrupted run; the Lagrangian averages are in the
  restart file. A restart without them (written before this item) starts
  the averages again from the static constant.
- `python3 tools/check/les_dynamic.py` runs the tests, the refusals, the
  Taylor–Green vortex with dynamic Smagorinsky and dynamic σ, and the
  rank and restart comparisons of all four averagings (about 8 minutes);
  `--channel FOLDER` judges a finished `les_channel_dynamic_re180.toml`
  run, `--figure PREFIX` draws the gallery pictures. Cases
  `les_taylor_green_dynamic.toml`, `les_channel_dynamic_re180.toml`.

---

<a id="les-grey-area"></a>
## 479p. Let a DDES shear layer become turbulent early

**Behind a step, an edge or a trailing edge, take the shear-layer-adapted
length; feed the inlet from a 2D RANS run of the same model.**

```toml
[turbulence]
model = "k-omega-sst"
wall_treatment = "automatic"   # cells of 0.01 H at the step top, not y+ 1

[turbulence.hybrid]
model = "ddes"
length = "sla"                 # instead of max-extent, the largest cell size

[boundary.xmin]
type = "velocity-inlet"
profile = "table"              # u, k and ω per cell of the 2D SST run
table = "les_backstep_ddes_inflow.csv"
table_coordinate = "y"

[solver]
outer_iterations = 4           # two let the Δ_SLA shear layer diverge on a finer mesh

[output.statistics]
start = 20.0
homogeneous = ["z"]            # means over the periodic span: a 2D mean field
```

- The shield of DDES keeps the attached boundary layer RANS; the shear
  layer that leaves the edge has to make its own resolved turbulence. On
  cells that are long along the span, `max-extent` gives it the eddy
  viscosity of a coarse LES and the roll-up comes late (the grey area);
  `sla` takes the cell extent normal to the vorticity and shrinks it where
  the flow is still quasi-two-dimensional.
- On a block mesh the cells of the step-top wall run through the whole
  wake at y = H. With y⁺ ≈ 1 there (Δy 0.001 H) the eddies of the shear
  layer cross that sheet at Courant numbers above 100: the `max-extent`
  run went unstable once its shear layer rolled up. Cells of 0.01 H with
  the automatic wall treatment of SST keep the Courant number at or below 5.
- On that first mesh Δ_SLA also left the shear layer at the edge almost
  without eddy viscosity (Δ ≈ 0.005 H, Courant numbers up to 30): with two
  outer iterations per step the velocity there grew without bound after
  about 50 steps (also with half the step and with the wiggle sensor),
  three grew slowly, four stayed bounded. The case keeps four.
- A table with the columns `u_n`, `k` and `omega` sets the turbulence of
  the inlet face by face; one row per cell of the 2D run, at the cell
  centroids, keeps the wall layer.
- With `homogeneous = ["z"]`, `statistics_profile.csv` holds the span and
  time means per line of cells (x, y): the mean wall shear behind the step
  comes from its first row of cells.
- `python3 tools/check/les_grey_area.py` runs the precursor, compares its
  table with the committed one and runs a few steps with each length;
  `--output MAX_DIR SLA_DIR` judges finished runs against the experiment
  ([479p](../gallery/les.md#les-grey-area)). Cases
  `les_backstep_ddes_precursor.toml`, `les_backstep_ddes.toml`.

---

<a id="les-vof"></a>
## 507. Run a large-eddy simulation of two fluids

**Start with a subgrid model and no interface terms, read what the run says
it leaves out, and switch a closure on only where a fine run shows that it
helps.**

```toml
[les]
model = "k-equation"              # or sigma, wale, vreman, amd, none

[les.interface]
volume_fraction_flux = "scale-similarity"  # none (default) | scale-similarity | bimodal
central_blending = 0.5            # upwind share where the density jumps

[vof]
scheme = "thinc"
surface_tension = 0.072

[solver.momentum]
scheme = "central"
central_blending = 0.9

[time]
scheme = "bdf2"
adaptive = true
max_cfl = 0.4
```

- **Any `[les]` model works with `[vof]`.** The subgrid stress takes the
  density and the viscosity of the mixture. `k-equation` solves one more
  equation, for the subgrid energy; the work of the interface terms goes
  into it.
- **Read LIM012** in the log or in `result.json`: it names each term at the
  interface that the case leaves out.
- **Which closure?** In the mixing of [gallery 507](../gallery/les.md#les-vof)
  the two models of the volume-fraction flux correlate with the exact term,
  the model of the subgrid surface tension hardly does. Leave
  `surface_tension` at `none` unless your own fine run says otherwise.
- **Air over water with waves**: 90 % central everywhere is too much at a
  density ratio of 800. `central_blending = 0.5` in `[les.interface]` acts
  only on the faces where the density jumps.
- **Is the interface resolved?** Look at the field
  `cells_per_drop_diameter`: below about 4 the drop is smaller than the mesh
  can bend an interface.
- **Is it the model or the scheme that dissipates?** Compare
  `subgrid_dissipation`, `subgrid_dissipation_interface` and
  `numerical_dissipation` in `balance.csv`.

**Measure the closures on your own fine run.** Run a small piece of the
flow on a uniform box mesh that resolves the interface, without a model.
Then filter it:

```sh
cat > apriori.json <<'JSON'
{ "source": "output/rt_fine/fields_000600.vtkhdf", "widths": [2, 4],
  "periodic": ["x", "y"], "viscosity": [3e-4, 3e-4] }
JSON
target/release/foehn call post.apriori --input apriori.json
```

It prints for each filter width the correlation of each model with the exact
term and the coefficient of the best fit. Put the coefficient into
`flux_constant` if it is far from 1 (scale similarity). For the bimodal
model multiply the default 0.5 with it.

**Water gauges.** `[[vof.gauge]]` with a `name` and a `point` writes the
height of the water on a wire through that point to `vof.csv` in every step.

- `python3 tools/check/les_vof.py` checks the whole feature. Cases
  `les_vof_rayleigh_taylor.toml`, `les_vof_dam_break_obstacle.toml`,
  `les_vof_plunging_jet.toml`; keys [here](../cases/flow-keys.md#les-interface).

<a id="les-vof-closures"></a>
## 522. Choose the closures of two fluids for your mesh, and prove the choice

**Take `model = "k-equation"`. Add the flux of the volume fraction where
gravity mixes the fluids, leave the other interface terms off. Then make one
fine run of a small piece of your flow and compare.**

```toml
[les]
model = "k-equation"

[les.interface]                        # only where gravity mixes the fluids
volume_fraction_flux = "bimodal"
flux_constant = 1.0                    # twice the default: for cells 3 times or more too coarse
```

- **Turbulence that folds and tears an interface:** the subgrid model decides
  the energy at every mesh ratio, the k equation best of all
  ([gallery 522](../gallery/les.md#les-vof-closures)). The flux of the volume
  fraction changes little there and smears the interface a bit.
- **A heavy fluid that sinks into a light one:** without the flux the layer
  grows too slowly and the k equation knows nearly nothing of the energy below
  the mesh, because the work of gravity on the small folds is what feeds it.
  The flux gives both. It cannot repair a start that the mesh does not hold:
  give the shortest wave that starts the mixing at least six cells.
- **Do not damp ν_sgs at the interface, and do not cap the central share
  there,** unless your comparison asks for it: the first leaves too much
  energy, the second takes the small scales away.
- **The subgrid surface tension** changes nothing you would notice.
- **Nothing here gives back the drops and folds that the mesh cannot hold.**
  If they matter to you, refine.

**Compare your own runs.** Make a fine run without a model and the coarse runs,
each on a uniform box mesh whose cells are blocks of 2, 3, 4, … fine cells, and
write the fields at the same times (`output.fields_every` times the step). Then:

```sh
cat > compare.json <<'JSON'
{ "reference": "output/fine",
  "runs": [ {"name": "none", "directory": "output/coarse_none"},
            {"name": "k",    "directory": "output/coarse_k"} ],
  "density": [3.0, 1.0], "periodic": ["x", "y"], "axis": "z" }
JSON
target/release/foehn call post.aposteriori --input compare.json
```

It filters the fine run to the mesh of each coarse one and prints for every
common time, both as numbers and as ratios:

| Read | What it tells |
|---|---|
| `kinetic_energy_ratio` | above 1: the closures take too little energy |
| `small_scales_ratio`, `spectrum_error` | energy piles up at the mesh (above 1) or the scheme eats it (below 1) |
| `subgrid_energy` of `fine` and `run` | does the k equation know how much energy is below the mesh? |
| `interface_area_ratio`, `mixed_volume_ratio` | below 1 and above 1: the interface is smeared |
| `layer_thickness_ratio`, `profile_error` | how far the fluids have mixed |
| `drops_1`, `drops_2` | number, volume and diameters of the drops of each phase |
| `field_correlation` | how long the coarse run follows the fine one eddy by eddy; it falls in every turbulent flow and is no fault |

- **Is the fine run fine enough?** Look at `numerical_dissipation` in its
  `balance.csv`: it must be small against `viscous_dissipation`.
- **One time proves little.** Compare over a stretch of time, and at two mesh
  ratios at least.
- `python3 tools/check/les_vof_closures.py` checks the feature,
  `--study` makes the runs of the gallery. Case
  `les_vof_decaying_turbulence.toml`; keys
  [here](../cases/flow-keys.md#les-interface).
