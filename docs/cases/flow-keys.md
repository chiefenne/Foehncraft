# Flow case-file keys

Part of the [Case catalogue](../cases.md): every key of a flow case, the boundary conditions (D29) and their sensible combinations (D30).

`[mesh]`, `[mesh.generate]` as in the [mesh cases](meshes.md#mesh-case-file-keys).
Unknown keys and values are errors with a "did you mean" hint (D39). SI
units. The complete list, generated from the code with types, defaults,
units and whether a key may change during a run, is
[keys.md](../keys.md); `--set key=value` overrides any key from the command
line (recipe 26).

| Key | Default | Meaning |
|---|---|---|
| `fluid.density` | 1 | ρ (kg/m³), or from `fluid.material` |
| `fluid.viscosity` | 1e-3 | dynamic viscosity μ (Pa s), or from `fluid.material`; an expression of x, y, z gives a viscosity that varies in space |
| `fluid.material` | none | a material of `[materials]` or of the database (`foehn materials`), below |
| `fluid.temperature` | 293.15 | the temperature at which the material properties are evaluated (K; isothermal until the energy equation) |
| `fluid.pressure_values` | `"absolute"` (format 0.7; older files `"gauge"`) | what every pressure value of the file is (D239): absolute static pressures, or `"gauge"` values relative to the operating pressure, p = p_op + p_gauge; the outputs follow the same convention ([recipe 220](../recipes/boundary-conditions.md#absolute-pressure)) |
| `fluid.operating_pressure` | from the outlets (absolute values), 101325 (gauge values) | p_op (Pa): the level of the solver's gauge pressure and the pressure at which the properties are evaluated; with absolute values each fluid part takes it from its own pressure boundaries |
| `regions.<name>.operating_pressure` | the part's own outlet | p_op of a fluid region's part (Pa); the reader sets it with absolute values |
| `flow.convection` | true | false: Stokes flow |
| `flow.body_force` | `[0, 0, 0]` | body force per unit volume (N/m³); each component a number or an expression of x, y, z, t |
| `gravity.vector` | none | the gravitational acceleration g (m/s²); with it the solved pressure is the reduced pressure p′ = p − ρ_ref g·(x − x_ref) and the output has `static_pressure` p as well (D153, [recipe 186](../recipes/energy.md#buoyancy)) |
| `gravity.reference_point` | `[0, 0, 0]` | x_ref of the reduced pressure (m) |
| `buoyancy.model` | `"none"` | `"boussinesq"`: the body force [(ρ₀ − ρ_ref) − ρ₀ β (T − T_ref)] g with the balanced force of D154; needs `[gravity]` and `[energy]`. `"variable-density"`: the body force (ρ − ρ_ref) g with ρ(T, p₀) in every cell, and the variable density of `[energy] density = "variable"` with it (stage 7c, D151, [recipe 195](../recipes/energy.md#variable-density)) |
| `buoyancy.expansion_coefficient` | from the material | β (1/K); default −(1/ρ) dρ/dT of the fluid's density at T_ref (1/T_ref for an ideal gas) |
| `buoyancy.reference_temperature` | `fluid.temperature` | T_ref (K) |
| `buoyancy.reference_density` | ρ₀ | ρ_ref (kg/m³) of the reduced pressure |
| `flow.frame_rotation` | `[0, 0, 0]` | angular velocity Ω (rad/s) of a frame in which the whole domain is solved: the velocity is the one relative to the frame, the momentum equations take the Coriolis force −2ρ Ω × u, the centrifugal force stays in the pressure (p − ½ρ\|Ω × r\|² is solved); for periodic flows in system rotation (the rotating channel of 9.8); not with `[[mrf]]` or `[[sliding]]` |
| `initial.velocity` | `[0, 0, 0]` | start velocity (m/s) |
| `initial.pressure` | each fluid part from its own pressure boundaries | start pressure (Pa) of every cell; left out, each fluid part starts at the value of its pressure boundaries, or on a Laplace solve between two different values (D238; not with a reference cell or gravity) |
| `initial.potential_flow` | false | start from potential flow instead of `initial.velocity` (D52): the irrotational velocity that carries the inflow to the pressure boundaries, one Laplace solve with the pressure multigrid and four non-orthogonal correction passes |
| `pressure.reference_point` | lower corner of the bounding box | the cell containing it holds the pressure level when no boundary fixes it |
| `pressure.reference_value` | 0 | pressure in that cell (Pa) |
| `boundary.<boundary>` | required for every boundary | condition, table below |
| `solver.algorithm` | `"simplec"` | `simplec` (Van Doormaal & Raithby 1984), `simple`, or `coupled`: momentum and continuity of an outer iteration as one linear system, with pseudo-time steps (D176 to D178, [recipe 78](../recipes/flow.md#coupled)) |
| `solver.coupled.tolerance`, `solver.coupled.max_iter` | 0.1, 30 | `coupled`: relative residual of the coupled system per outer iteration and the largest number of Krylov iterations (flexible GMRES) |
| `solver.coupled.momentum_sweep` | `"multigrid"` | `coupled`: the momentum sweep of the preconditioner, per velocity component: `multigrid`, V-cycles of a reduction multigrid (D179, [recipe 80](../recipes/flow.md#momentum-multigrid)), or `bicgstab` with a diagonal preconditioner |
| `solver.coupled.momentum_cycles`, `solver.coupled.momentum_reuse` | 1, 0.02 | `multigrid` sweep: cycles per sweep; a hierarchy is kept while the momentum matrix has changed by at most this part since its setup (0: a setup in every outer iteration) |
| `solver.coupled.multigrid.strength`, `.restriction_strength`, `.drop_tolerance`, `.max_coarse`, `.max_levels`, `.precision` | 0.3, 0.05, 10⁻⁴, 64, 30, `"mixed"` | the multigrid of the momentum sweeps: strength thresholds of the splitting and of the restriction, the part of the diagonal below which coarse entries are dropped, the size of the coarsest level, the number of levels, float32 (`mixed`) or float64 (`double`) hierarchy |
| `solver.coupled.momentum_tolerance`, `solver.coupled.momentum_max_iter` | 0.01, 10 | `bicgstab` sweep: tolerance and largest number of iterations per component |
| `solver.coupled.pressure_tolerance`, `solver.coupled.pressure_max_iter` | 0.3, 20 | `coupled`: the pressure solve of the preconditioner (CG with the preconditioner of `[solver.pressure]`); the Krylov iteration corrects what it leaves, so 0.3 costs no Krylov iterations (0.1 before #82) |
| `solver.coupled.pressure_reuse` | 0.05 | `coupled`: the multigrid hierarchy of the pressure solve is built anew when its matrix has changed by more than this fraction since its setup (the measure of `momentum_reuse`), besides every `solver.amg_rebuild` iterations; 0: whenever it has changed; 1: only every `amg_rebuild` iterations (before #83) |
| `solver.pseudo_time.step` | automatic | pseudo-time step Δτ of a steady run (s), the same in every cell; automatic: `factor` × L/U, L the volume of the domain over the area of its boundaries without symmetry planes, U the larger of the largest prescribed boundary speed (inlets, moving walls) and the root mean square of the cell speeds |
| `solver.pseudo_time.factor` | 1 | factor on the automatic step |
| `solver.pseudo_time.momentum` | true | the momentum equations of `coupled` take the step; false: relaxation only |
| `solver.pseudo_time.turbulence` | 0.5 with `coupled`, else 0 | c_T: the turbulence equations take the step min(Δτ, c_T T), T the time scale of the model; 0: relaxation only |
| `solver.momentum.scheme` | `"linear-upwind"` | convection of momentum: `upwind`, `linear-upwind` or `central` (bounded central, D25) |
| `solver.momentum.central_blending`, `solver.momentum.central_bounding` | 1, 0.1 | with `central`: share of the central correction (rest linear upwind) and the bound β (as for the scalar cases) |
| `solver.momentum.limiter` | `"none"` | gradient limiter: `none`, `venkatakrishnan`, `venkatakrishnan-wang`, `barth-jespersen` (`mlp` is for the scalars and the energy equation only) |
| `solver.momentum.limiter_k` | 5 | constant K of the limiter |
| `solver.nonorth_correction` | true | deferred non-orthogonal and skewness correction of the viscous term |
| `solver.momentum.relaxation` | 0.7; 0.98 with `coupled`, 0.995 for the k-ε family with `solver.turbulence.preconditioner = "reduction"` (D180) | under-relaxation α_u of the momentum equations (implicit, Patankar 1980); with `coupled` it only caps the local Courant number of the pseudo-time step at α/(1 − α) |
| `solver.pressure.relaxation` | 1 (SIMPLEC), 0.3 (SIMPLE) | relaxation α_p of the pressure correction |
| `solver.pressure_gradient` | `"least-squares"` | gradient of the pressure in the momentum source, the Rhie–Chow flux and the wall pressure: `least-squares` (second order on every mesh) or `gauss` (the face sum of the face pressures; robust on skewed faces) |
| `solver.face_velocity` | `"interpolated"` | face velocity of the Rhie–Chow mass flux: `interpolated` (w u_P + (1 − w) u_N moved to the face centroid with the interpolated gradient) or `bounded` (the mean of the two limited extrapolations to the face centroid; exact for a linear field, and on a skewed face it stays between the values the two cells see) |
| `solver.transposed_stress` | `"full"` | turbulent flow: the explicit transposed part of the viscous stress, `full` or `trace-free` (without −μ (∇·u) I: the same term where ∇·u = 0, without the grad-div part that cell gradients on tetrahedra leave in it; a further safety net for poor meshes, not switched by the remediation) |
| `solver.remediation` | `"auto"` | cell-quality remediation (D50): `auto` switches to the `gauss` pressure gradient, the Venkatakrishnan limiter and the `bounded` face velocity when a face of the mesh is skewed beyond `skewness_limit`, and reports it (`MESH001`, `MESH002`, the report); the limiter and the bounded velocity act on cells with five faces or fewer and near faces with a skewness above 0.5, on all cells where the case sets one of the two itself (D609); `off` keeps the schemes as set. A mesh without such faces runs unchanged ([recipe 36](../recipes/meshes.md#skewed-tets)) |
| `solver.skewness_limit` | 0.9 | faces with a larger skewness (distance of the face centroid from the line through the two cell centroids, over the centroid distance) are poor |
| `solver.max_iterations` | 2000 | largest number of outer iterations |
| `solver.tolerance` | 1e-8 | converged when every scaled residual (momentum, continuity) is below it; on fine wall-resolved meshes an integral quantity can still move after 10⁻⁶ is reached (the channel on 768 cells across: U_b⁺ 2.9 % from its converged value at 10⁻⁶, 0.001 % at 10⁻⁹; [verification](../verification/stage6.md#the-level-3-channel-drop-pr-128)), so check the monitored quantity or tighten the tolerance |
| `solver.momentum.tolerance` | 1e-2 steady, 1e-8 transient | relative tolerance of each momentum solve (BiCGStab, Jacobi) |
| `solver.momentum.max_iter` | 50 | largest number of BiCGStab iterations per solve |
| `solver.pressure.tolerance` | 1e-2 steady, 1e-8 transient | relative tolerance of each pressure-correction solve |
| `solver.pressure.max_iter` | 100 | largest number of CG iterations per solve |
| `solver.pressure.preconditioner` | `"amg"` | `amg` (stage 3) or `jacobi` |
| `solver.pressure.amg.*` | as `linear.amg.*` of the [Poisson cases](poisson.md#poisson-case-file-keys) | multigrid settings |
| `solver.amg_rebuild` | 10 | rebuild the hierarchy every N outer iterations |
| `case_format` | current (`"0.8"`; absent = `"0.5"`) | version of the case-file format; keys renamed later are mapped on reading and logged, defaults changed later keep their old value in an older file (`fluid.pressure_values = "gauge"` before 0.7, surface files in metres before 0.8), `foehn case upgrade` rewrites the file |
| `monitor[].name`, `.quantity`, `.boundaries`, `.zone`, `.region`, `.phase`, `.field`, `.axis`, `.origin`, `.omega`, `.parts`, `.of`, `.direction`, `.area`, `.length`, `.expression`, `.unit` | none | user monitors into `monitors.csv`, the log column `monitor.<name>` and `result.json` (D425, [recipe 402](../recipes/runs.md#monitors)) |
| `monitors.every` | 0 | a row of `monitors.csv` every N outer iterations or time steps (0: every iteration of a steady run, every `output.monitor_every` steps of a transient one) |
| `log.style` | `"asterisk"` | frames of the log: `asterisk` (horizontal rules only) or `box` (drawn with box characters); console and `flow.log` are identical, without colour |
| `solver.log_every` | 10 | a log line every N outer iterations |
| `schedule[].at_iteration` | none | steady: the iteration from whose start the values of `set` hold (one trigger per entry, entries in ascending order, D128) |
| `schedule[].at_step`, `schedule[].at_time` | none | transient: the step or the time (s) from whose start the values hold; the run lands a step on `at_time` |
| `schedule[].set` | none | the settings that change, dotted keys of the case file (`solver.momentum.relaxation = 0.9`); only keys a re-read may change, without `run.limits.*` and `run.reread_every` |
| `analytic.type` | none | exact solution for the checks: `uniform`, `couette`, `poiseuille` or `pipe-poiseuille` |
| `analytic.amplitude`, `analytic.width`, `analytic.centre`, `analytic.sound_speed` | none, none, 0, none | `sound-pulse` (all-speed form, [recipe 397c](../recipes/energy.md#all-speed-compressible)): a Gaussian pressure pulse A exp(−((x − x_c)/w)²) in a gas at rest splits into two halves that run apart at the speed a (d'Alembert): p = p_ref + (A/2)(g(ξ − a t) + g(ξ + a t)), u = (A/(2 ρ a))(g(ξ − a t) − g(ξ + a t)); `analytic.pressure` is the level p_ref relative to the operating pressure (0); valid until a pulse reaches a boundary |
| `analytic.upper`, `analytic.lower`, `analytic.length`, `analytic.x_inlet`, `analytic.inlet_pressure`, `analytic.outlet_pressure` | none, 0, none, 0, none, none | `gas-film` (all-speed form, [recipe 397d](../recipes/energy.md#all-speed-coupled)): an ideal gas at one temperature creeping through a gap between walls at y = `lower` and `upper` from the absolute pressure p₁ at `x_inlet` to p₂ after the length L, the Reynolds equation of a gas film: p² = p₁² − (p₁² − p₂²)(x − x_inlet)/L, u = (p₁² − p₂²)/(4 μ L p) η (h − η), v = 0; exact for h/L → 0 and Re h/L → 0, and not within about one gap height of the ends |
| `analytic.lower`, `analytic.upper` | 0, 1 | channel walls (y) |
| `analytic.wall_velocity` | 1 | Couette: speed of the upper wall |
| `analytic.mean_velocity` | 1 (`buoyant-slot`: 0) | Poiseuille: mean velocity; `buoyant-slot`: the net flow U_m along +y of mixed convection (Aung & Worku, [recipe 272](../recipes/energy.md#natural-convection)), v = 6 U_m η(1 − η) + (g β ΔT D²/(48 ν))(ξ³ − ξ) |
| `analytic.x_outlet`, `analytic.pressure` / `pressure_outlet` | 1, 0 | Poiseuille: outlet position and pressure; Couette: the constant pressure |
| `verification.levels` | none | refinement levels of `[mesh.generate]` or `[mesh.cylinder]`: a sweep; with `[analytic]` the observed order of the errors, with three or more levels the discretisation uncertainty of the monitored quantities (D67, [recipe 34](../recipes/verification.md#gci)) |
| `verification.expected_order` | none | accepted range of the observed order on the finest pair (needs `[analytic]`) |
| `verification.max_error` | none | largest accepted relative L2 velocity error |
| `verification.reference` | none | `ghia-re100` or `ghia-re1000`: centre-line data of the unit cavity |
| `verification.reference_tolerance` | none | largest accepted deviation, in lid speeds |
| `verification.lid_velocity` | 1 | lid speed for the reference comparison and the Reynolds number |
| `verification.require_convergence` | none | fail unless the outer iterations converge |
| `run.threads` | all cores | CPU threads (meshes below 20 000 cells run on one; the results are bitwise the same) |
| `run.backend` | `cpu` | where the flow loop runs: `cpu`, `cuda` in a build with the `cuda` feature (NVIDIA GPU of compute capability 7.0 or newer), or `hip` in a build with the `hip` feature (AMD GPU with ROCm, L16); the results were bitwise those of `cpu` up to v0.7; since MPI step W2 the CPU dot products and norms are exact and the GPU's are block sums, so the two agree to rounding, not bitwise, until v1.1 (D31). `foehn flow --backend` overrides it |
| `run.ptx` | `target/nvptx64-nvidia-cuda/release/foehncraft_ptx_kernels.ptx` | kernel module of the GPU backend: the PTX of `cuda` (`python3 gpu/ptx-kernels/build.py`); for `hip` an AMD code object (`.hsaco`) or a directory of them, the default meaning `target/amdgcn-amd-amdhsa/release` (`build.py --amd`); `foehn flow --ptx` overrides it |
| `output.directory` | `output/<case name>` | output directory |
| `output.vtkhdf` | true | write `fields.vtkhdf` |
| `output.history_every` | 1 | a row of `residuals.csv` every N outer iterations |
| `output.wall_csv` | true | write `wall_<boundary>.csv` for every wall: pressure, wall shear stress and per scalar `<name>_wall`, `<name>_flux`, `<name>_h` (kinematic, m/s; of the temperature the heat flux in W/m² and the heat transfer coefficient in W/(m² K)), with a turbulence model also `y_plus`, `u_tau` and `<name>_t_plus` |
| `output.lines` | none | sampling lines `[[output.lines]]` with `name`, `from`, `to`, `points` (101) |
| `output.fields_every` | 0 | transient: write `fields_<step>.vtkhdf` every N steps (0: only the final `fields.vtkhdf`) |
| `output.fields_at` | none | transient: also write the fields at these steps |
| `output.fields_interval`, `output.fields_times` | none | transient: also write the fields at the multiples of this simulated time (s) and at these times; the steps land on them exactly (D66) |
| `output.monitor_every` | 1 | a row of `forces.csv` and `probes.csv` every N steps (`probes.csv` has `<probe>_T`, the temperature of the probe's cell, with the energy equation; in a conjugate case the probes are found on the whole mesh, solids included) |
| `output.monitor_interval` | none | transient: a row of `forces.csv` and `probes.csv` at the multiples of this simulated time (s) instead of every `monitor_every` steps, landed on exactly (equally spaced samples for spectra, D66) |
| `output.probes` | none | point probes `[[output.probes]]` with `name` and `point`: velocity and pressure in `probes.csv`; with a turning zone also the velocity relative to it, `<name>_u_rel`, `_v_rel`, `_w_rel` (D183) |
| `output.wall_probes` | none | wall probes `[[output.wall_probes]]` with `name`, `boundary`, `point`: wall shear stress, C_f (with `output.reference.velocity`), y⁺ and the wall value and flux of each passive scalar (the Nusselt number of a heated wall, 6g) at a point of a wall, in the report and the uncertainty table of a level sweep |
| `output.wall_crossings` | none | wall crossings `[[output.wall_crossings]]` with `name`, `boundary`, `from`, `direction` (x), `kind` (`reattachment`: the wall shear along `direction` turns from negative to positive; `separation`: from positive to negative), `width` (only the faces within this distance of the line; default all), `skip` (leave out the faces closer than this to `from`, e.g. the corner vortices behind a step; default 0): the first such point after `from`, linear between the two face centroids, as the distance from `from` (the reattachment length of a step), in the report and with its GCI in a level sweep (6g) |
| `output.coefficients` | none | force coefficients C = 2F/(ρU²A) of the sum over `boundaries`, with `velocity` U, `area` A, `drag_direction` (x), `lift_direction` (y) |
| `output.derived` | none | derived fields in every `fields*.vtkhdf` (D72): `vorticity`, `q-criterion`, `lambda2`, `enstrophy`, `strain-rate`, `pressure-coefficient`, `total-pressure`, `relative-velocity`, `frame-velocity`, `turbomachinery`, `relative-total-pressure`, `rothalpy` (with a turning zone, D183), `wall-shear-stress`, `y-plus`, `wall-heat-flux`, `heat-transfer-coefficient`, `nusselt-number` (with `[energy]`), `wall-distance`, `turbulence-features`, `turbulence-scales`, `reynolds-stress`, `wall-normal` (EB), `turbulence-wall` (with a turbulence model), `curvature-correction` (SST with `turbulence.curvature_correction`), `humidity` (with `[energy]` and the species `H2O`), `fog-optics` (with `[fog]`, C9), `flashback` (with a wall and `[output.flashback]`, stage H7); see [Derived fields](#derived-fields-d72) |
| `output.statistics` | none | transient: time means, RMS and covariances of the fields, probes and force coefficients from `start` (s), the batch-means confidence interval with `batches` (20) and the phase averages over `phase_period` (s) in `phase_bins` (24) bins, `tolerance` (10⁻³) of the verdict; `fields` (true) writes `statistics.vtkhdf` (D71); see [Statistics](#statistics-of-transient-runs-d71) |
| `output.machines` | none | `[[output.machines]]` tables `name`, `rotor` (a turning zone; default: the only one), `inlet`, `outlet` (lists of boundaries) and `gravity` (9.80665 m/s²): volume flow, total pressure rise, head, hydraulic and total-to-static efficiency and Euler work between inlet and outlet (D184, [recipe 101](../recipes/flow.md#torque-power)) |
| `output.nozzle` | none | `[[output.nozzle]]` tables: the exit of an injector's hole, `name`, `exit` (a boundary, or `{ point, normal, radius }` for the interior faces in a plane), `inlet` (its total pressure), `outlet` (its static pressure), `from` (s; start of the averaging, default half of the run) and `flow_share` (default the angle of `[mesh] wedge` over 360°, else 1): mass flow, momentum flux, C_d, C_v, C_a, vapour fraction and turbulence at the exit in `nozzle.csv` and in `nozzle.json`, which an injector reads as `nozzle_file` (step 36, D475, [recipe 502](../recipes/multiphase.md#injector-nozzle-handover)); the diagnostics are NOZ001 to NOZ003 |
| `mrf.walls`, `sliding.walls` | the walls inside the zone | the walls of the rotor, whose torque gives the shaft power −Ω·T (D184) |
| `output.frame` | none | the `zone` of an `[[mrf]]` or `[[sliding]]` table whose frame the fields of rotating machinery take in every cell (D183); default: each turning zone in its own frame, the rest in the fixed one |
| `output.reference.velocity`, `.pressure`, `.density` | `[output.coefficients] velocity`, 0, `[fluid] density` | reference state U_ref (m/s), p_ref (Pa), ρ_ref (kg/m³) of `pressure-coefficient` |
| `output.reference.length` | none | reference length L_ref (m) of `nusselt-number` |
| `output.flashback.critical_gradient` or `.laminar_speed`, `.thermal_diffusivity`, `.penetration_peclet` | none, none, none, 10 | the critical velocity gradient g_c (1/s) of boundary layer flashback for the derived field `flashback`: given directly, or g_c = S_L²/(Pe_p α) from the laminar burning speed S_L (m/s, for example of `foehn chemistry flamelet`) and the thermal diffusivity α = λ/(ρ c_p) of the fresh mixture (m²/s), with the Péclet number Pe_p = δ_p S_L/α of the penetration distance δ_p (Lewis & von Elbe 1943; stage H7, [recipe hydrogen-flashback-h7](../recipes/species.md#hydrogen-flashback-h7)) |

Transient cases (stage 5):

| Key | Default | Meaning |
|---|---|---|
| `time.scheme` | `"bdf2"` | `bdf1` (backward Euler), `bdf2` (variable steps), `crank-nicolson` or `rk3` (explicit, step 37, LES7: three projected stages of the third-order strong-stability-preserving Runge–Kutta scheme, the momentum matrix only the time term; laminar and LES runs with `algorithm = "piso"`, no RANS model, regions, multiphase, variable density, sprays, moving meshes, rotating frames, immersed bodies or convective outlets, LES003; the outer iterations are not used, the scalars take one BDF2 step after the last stage; [recipe 479g](../recipes/les.md#les-time)) or `rk3-imex` (the same with the convection in the explicit RK3 of Wray and the compact diffusion implicit in every stage, Spalart, Moser & Rogers 1991: the step is limited by the Courant number alone, for wall-resolved meshes; keep `correctors = 2`; [recipe 479l](../recipes/les.md#les-imex)); the first step of BDF2 and Crank–Nicolson is a BDF1 step |
| `time.time_step` | required | Δt (s); with `adaptive` the first step |
| `time.end_time`, `time.steps` | one of them required | end time (s), number of steps |
| `time.start_time` | 0 | time of the initial fields (s) |
| `time.adaptive` | false | adapt Δt to the largest Courant number `max_cfl` |
| `time.max_cfl` | 1 | target Courant number with `adaptive` |
| `time.max_growth` | 1.2 | largest ratio of successive steps, below 1 + √2 (zero stability of BDF2) |
| `time.min_time_step`, `time.max_time_step` | 0, none | bounds of the adaptive Δt (s) |
| `time.error_tolerance` | none | with `adaptive` and `bdf2` or `crank-nicolson`: relative tolerance of the local time-integration error per step (D65); the step follows from the error estimate, inside `max_cfl` and `max_growth`, and a step above the tolerance is repeated shorter (at most 8 times, not below `min_time_step`). Keep it at least ten times above the linear-solver tolerances |
| `time.error_absolute` | 1e-6 | absolute tolerance of the error estimate (m/s), added to `error_tolerance` × the RMS velocity |
| `solver.algorithm` | `"piso"` with `[time]` | PISO (Issa 1986) |
| `solver.correctors` | 2 | pressure corrections per outer iteration (one diverges on meshes with high diffusion numbers, such as the cylinder) |
| `solver.outer_iterations` | 1 | outer iterations per time step (1: plain PISO; more: PIMPLE-type, for large steps) |
| `solver.outer_tolerance` | 1e-6 | ends the outer iterations of a step when the residuals at the start of one are below it |
| `solver.extrapolation` | true | extrapolate the convecting flux, velocity gradients and limiters to the new time in the first outer iteration (keeps plain PISO second order) |
| `solver.momentum.relaxation` | 1 transient | below 1 needs `outer_iterations` > 1 |
| `run.restart` | none | restart file to continue from (D42) |
| `run.restart_every` | 0 | write `restart.h5` every N steps or iterations |
| `run.restart_at` | none | also write `restart_<N>.h5` at these steps |
| `run.restart_interval`, `run.restart_times` | none | transient: write `restart.h5` at the multiples of this simulated time (s), and a numbered `restart_<N>.h5` at these times; landed on exactly (D66) |
| `run.restart_final` | true | write `restart.h5` at the end |
| `run.reread_every` | 0 | re-read the case file every N steps or iterations (0: only on `.read_toml_N`), D40 |
| `run.limits.max_wall_time` | none | stop after this wall time (s) with the restart file and results, exit code 3 (D83) |
| `run.limits.max_steps`, `max_iterations` | none | stop after this many time steps (transient) or outer iterations (steady) |
| `run.limits.max_output` | none | stop when the output directory holds this many bytes |
| `balance.every` | 0 | the full balance table (mass, kinetic energy per boundary and term) in the log every N iterations or steps; 0: at the end only (D89) |
| `balance.tolerance_step` | 1e-8 | relative mass imbalance of a time step or of the final steady state before the warning `BAL001` |
| `balance.tolerance_run` | 1e-4 | relative mass imbalance over the run (`BAL002`) |
| `balance.tolerance_energy` | 1e-2 | negative numerical dissipation of kinetic energy, relative to the largest term (`BAL003`); the first-law balance of the domain or a region (`BAL004`) |
| `balance.action` | `"warn"` | `"stop"`: a transient run stops at the step with exit code 3 |
| `verification.time_steps` | none | a time-order sweep on one mesh: three or more steps, largest first |
| `verification.expected_time_order` | none | accepted range of the observed time order on the smallest steps |
| `verification.benchmark` | none | `schafer-turek-2d1` (steady, Re 20) or `schafer-turek-2d2` (periodic, Re 100) |
| `verification.benchmark_boundary` | `"cylinder"` | boundary of the cylinder |
| `verification.benchmark_tolerance` | none | largest accepted distance from the reference ranges, relative to their midpoints |
| `verification.evaluation_start` | half the run | start of the evaluation window of 2D-2 (s) |
| `analytic.type = "taylor-green"` | | the decaying Taylor–Green vortex with `velocity` U (1), `length` L (1, the period) and `pressure` p₀ (0) |
| `analytic.type = "uniform"` | | uniform flow with `velocity` ([1, 0, 0]), `pressure` (0) and `length` (1, for the Reynolds number): exact between slip walls |
| `analytic.type = "taylor-couette"` | | laminar Taylor–Couette flow between coaxial cylinders about the z axis (or `axis`, a unit vector through the origin: [1, 0, 0] for a wedge, D469) with `inner_radius` r₁ (0.05), `outer_radius` r₂ (0.10; r₁ = 0 for a turning pipe), `inner_omega` ω₁ (1) and `outer_omega` ω₂ (0): u_θ = A r + B/r; the pressure is known up to a constant, so the error compares the volume means |
| `analytic.type = "swirling-outflow"` | | swirling flow out of a cylinder about the `axis` ([1, 0, 0]), D469: from `inner_radius` r₁ (0.05) at `radial_velocity` U₁ with the swirl `swirl` W₁ (both required) to an outlet at `outer_radius` r₂ (0.10) with `pressure_outlet` (0): u_r = U₁ r₁/r, w = A/r + B r^m with m = 1 + r₁U₁/ν, w(r₁) = W₁ and ∂w/∂r = 0 at r₂; the pressure follows ∂p/∂r = ρ (w²/r + u_r²/r) |
| `analytic.type = "pipe-poiseuille"` | | Hagen–Poiseuille flow along the x axis with `radius` R (1), `mean_velocity` (1), `x_outlet` (1) and `pressure_outlet` (0) |

Built-in cylinder mesh `[mesh.cylinder]` (D34; boundaries `inlet`, `outlet`,
`walls`, `cylinder`, `zmin`, `zmax`): an O-grid around the cylinder that
fills the square 0 ≤ x, y ≤ height and a graded wake block to the outlet.

| Key | Default | Meaning |
|---|---|---|
| `length`, `height`, `depth` | 2.2, 0.41, 0.01 | channel length, height and the layer thickness in z (m) |
| `center`, `diameter` | [0.2, 0.2], 0.1 | cylinder centre (x, y) and diameter (m) |
| `n` | 32 | intervals per side of the O-grid (4n around the cylinder) |
| `radial`, `radial_ratio` | 32, 6 | intervals from the cylinder to the square, ratio of the last to the first |
| `wake`, `wake_ratio` | 64, 8 | intervals in x of the wake block, ratio of the last to the first |
| `refine` | 0 | halve every interval this many times (refine 0: 6 144 cells, each level four times more) |

Built-in annulus mesh `[mesh.annulus]` (boundaries `inner`, `outer`, `zmin`,
`zmax`): the gap between two coaxial cylinders about the z axis, a ring of
hexahedra; one layer in z is a 2D case.

| Key | Default | Meaning |
|---|---|---|
| `r_inner`, `r_outer`, `depth` | 0.05, 0.10, 0.01 | the radii and the extent in z (m) |
| `n_theta`, `n_r`, `n_z` | 64, 16, 1 | intervals around the axis, from cylinder to cylinder and layers in z (`refine` halves `n_z` only above 1) |
| `radial_ratio`, `symmetric` | 1, false | grading of the radial intervals: ratio of the last to the first (of the middle to the ends when symmetric) |
| `rotor_layers` | 0 | the innermost radial intervals that form the cell zone `rotor` (the rest is `stator`); 0: one zone `fluid` |
| `refine` | 0 | halve every interval this many times (the grading is nested) |

Rotating zones, the steady moving reference frame (D55, [recipe 94](../recipes/flow.md#mrf)):
one `[[mrf]]` table per zone.

| Key | Default | Meaning |
|---|---|---|
| `zone` | all cells | the cell zone of the mesh that turns; without it all cells turn, which needs a single table |
| `omega` or `rpm` | none | the angular velocity in rad/s or in revolutions per minute (exactly one), positive about the axis by the right-hand rule |
| `axis`, `origin` | [0, 0, 1], [0, 0, 0] | direction of the axis (any length) and a point on it (m) |

The case is steady, or transient with a `[time]` table (the transient
frozen rotor, D185: the rotor stays where it is; `MRF001` for a zone that a
`[[sliding]]` table turns as well); the solved velocity is the
absolute one, its convecting flux, and that of the turbulence variables and
passive scalars, is relative to the frame. A wall that turns with the frame
takes its absolute velocity in `velocity` (an expression, D53).

The transient form, the sliding mesh with conformal stepping (D56, D182,
[recipe 95](../recipes/flow.md#sliding-mesh)): one `[[sliding]]` table, the
rotor of a ring of identical sectors that advances by whole sectors in every
time step.

| Key | Default | Meaning |
|---|---|---|
| `zone` | all cells | the cell zone of the mesh that turns |
| `omega` or `rpm` | none | the angular velocity (exactly one, nonzero) |
| `axis`, `origin` | [0, 0, 1], [0, 0, 0] | direction of the axis and a point on it (m) |
| `shift` | 1 | sectors the rotor turns per time step; the time step must be `shift` · 2π / (N · \|Ω\|) for the N sectors found in the mesh (`SLD003` gives the value) |

The case is transient (`SLD001` for a steady one), the time step is fixed
(`SLD003` for the adaptive step, the error tolerance or several verification
levels), and the mesh must be a ring of identical sectors about the axis
(`SLD002`/`SLD004`: the zone, the sector count, the rotor boundaries).
Turbulence models run on both sliding variants (the rotor carries k, ε, ω,
ζ and f with their old time levels; the wall distance of the turning rotor
is updated in every step). The solved velocity is the absolute one; the convecting
flux is relative to the moving mesh, and there is no Coriolis source.

The general form, with a pitch ratio that is not one and a free time step
(D182 variant B, [recipe 96](../recipes/flow.md#sliding-mesh-imprint)): the
same table with the two boundaries of the interface, and a mesh in which the
rotor and the stator are separate meshes (`[mesh.annulus] n_theta_stator`).

| Key | Default | Meaning |
|---|---|---|
| `rotor_interface`, `stator_interface` | none | the boundaries of the mesh that hold the faces of the rotor and of the stator on the interface (both or neither; they get no `[boundary]` table); the interface is imprinted at the rotor angle of every time step |

With them `zone` is needed, `shift` is not allowed (the time step is free),
and the scheme must be fully implicit (`[solver] extrapolation = false`,
`outer_iterations` ≥ 2, `SLD003`); a restart is not available (`SLD005`).

Several rotors (D185, [recipe 102](../recipes/flow.md#several-rotors)): one
`[[sliding]]` table per rotor, each with its own `zone`, speed, `axis`,
`origin` and pair of interface boundaries to the stator; every table needs
the interface by imprinting (`SLD002` for conformal stepping with several
rotors, for a zone named twice), and a rotor may not border another rotor
(`SLD005`: each needs its interface with the stator). The rotors turn at
their own speeds and are imprinted together in every step; the log columns
`rotor.<zone>.angle`, `.torque` and `.power` name each rotor.
`[mesh.annulus] outer_rotor_layers` (with `n_theta_outer`) makes a second
rotor ring at the outer cylinder, the zone `rotor_outer` with the interface
boundaries `stator_interface_outer` and `rotor_interface_outer`.

# Derived fields (D72)

`[output] derived` adds fields computed from the solution to every
`fields*.vtkhdf`; `foehn post derive CASE` writes the same file afterwards
from a restart file ([recipe 30](../recipes/post-processing.md#derived-fields)).
G is the cell velocity gradient (Gᵢⱼ = ∂uᵢ/∂xⱼ, the weighted
least-squares gradient of the solver), S = ½ (G + Gᵀ), Ω = ½ (G − Gᵀ),
‖·‖ the Frobenius norm.

| Name | Datasets | Definition | Unit |
|---|---|---|---|
| `vorticity` | `vorticity_x`, `_y`, `_z`, `vorticity_magnitude` | ω = ∇ × u | 1/s |
| `q-criterion` | `q_criterion` | ½ (‖Ω‖² − ‖S‖²), vortex cores where Q > 0 | 1/s² |
| `lambda2` | `lambda2` | middle eigenvalue of S² + Ω², vortex cores where λ₂ < 0 | 1/s² |
| `enstrophy` | `enstrophy` | ½ ω·ω | 1/s² |
| `strain-rate` | `strain_rate` | √(2 S:S) | 1/s |
| `pressure-coefficient` | `pressure_coefficient` | (p − p_ref)/(½ ρ_ref U_ref²); needs a reference velocity | - |
| `total-pressure` | `total_pressure` | p + ½ ρ u·u | Pa |
| `relative-velocity` | `relative_velocity_x`, `_y`, `_z`, `relative_velocity_magnitude` | **w** = **c** − **u**, the velocity relative to the turning zone of the cell; **c** (the solved velocity) in the other cells (D183) | m/s |
| `frame-velocity` | `frame_velocity_x`, `_y`, `_z`, `frame_velocity_magnitude` | **u** = **Ω** × (**x** − **x**₀) of the turning zone of the cell (the blade speed), 0 in the other cells | m/s |
| `turbomachinery` | `velocity_radial`, `velocity_circumferential`, `velocity_axial`, `velocity_meridional`, `relative_velocity_circumferential`, `flow_angle`, `relative_flow_angle` | c_r, c_u, c_a, c_m = (c_r² + c_a²)^½ and w_u about the axis of the zone, which points along **Ω** (so the blade speed and a swirl with the rotation are positive); α = atan2(c_m, c_u) between **c** and the circumferential direction, β = atan2(c_m, −w_u) between **w** and the negative circumferential direction (90° without relative swirl) | m/s, ° |
| `relative-total-pressure` | `relative_total_pressure` | p + ½ ρ w·w | Pa |
| `rothalpy` | `rothalpy` | I = p/ρ + ½ w·w − ½ u·u, constant along a relative streamline of a steady flow without losses | m²/s² |
| `wall-shear-stress` | `wall_shear_stress_x`, `_y`, `_z`, `wall_shear_stress_magnitude`, on the boundary blocks | tangential viscous stress of the fluid on the wall (as `wall_<boundary>.csv`), zero off walls | Pa |
| `wall-distance` | `wall_distance` | exact distance of the cell centroid to the nearest face of the `wall` boundaries (BVH closest-point search, D48, D108); needs a wall | m |
| `y-plus` | `y_plus`, on the boundary blocks | d √(τ_w/ρ)/ν, d the wall distance of the cell centroid, zero off walls | - |
| `wall-heat-flux` | `wall_heat_flux`, `wall_temperature`, on the boundary blocks | q_w = k_f (T_w − T_P)/d_n, the heat conducted from the wall into the fluid in the last energy solve (positive where the wall heats the fluid, the sign of `heat_flux` in `[boundary.<name>.energy]`; the thermal wall function of a turbulent flow included; the orthogonal part, as `wall_<boundary>.csv`), and the wall temperature T_w; zero off walls; with `[energy]` only | W/m², K |
| `heat-transfer-coefficient` | `heat_transfer_coefficient`, on the boundary blocks | h = q_w/(T_w − T_P) with T_P the temperature of the wall cell (0 where T_w = T_P): k/d_n of a laminar wall, so it depends on the mesh only; the coefficient of the thermal wall function of a turbulent wall; zero off walls; with `[energy]` only | W/(m² K) |
| `nusselt-number` | `nusselt_number`, on the boundary blocks | Nu = h L_ref/k(T_w) with `output.reference.length` and the conductivity of `[fluid]` at the wall temperature (L_ref/d_n of a laminar wall); for the Nusselt number against a free stream or a bulk temperature T_ref take q_w L/(k (T_w − T_ref)) from `wall_heat_flux`; with `[energy]` only | - |
| `turbulence-features` | `feature_lambda1` … `feature_lambda5`, `feature_wall_reynolds`, `feature_time_ratio`, `feature_viscosity_ratio`, `feature_shielding`, `feature_q`, `feature_pressure_gradient`, `feature_curvature` | the invariant inputs of data-driven corrections (D106, D166), with a turbulence model only: the five invariants of Pope (1975) of the normalised Ŝ = S/ω and Ω̂ = Ω/ω (tr Ŝ², tr Ω̂², tr Ŝ³, tr Ω̂²Ŝ, tr Ω̂²Ŝ²), the wall Reynolds number min(√k d/(50 ν), 2), the time-scale ratio ‖S‖/ω, ν_t/ν, the shielding function F₁, (‖Ω‖² − ‖S‖²)/(‖Ω‖² + ‖S‖²), the pressure gradient along the streamline u·∇p/(‖∇p‖‖u‖ + ε) and the streamline curvature of the strain, each bounded to [−1, 1] or [0, …] as in D166 | - |
| `turbulence-scales` | `dissipation_rate`, `specific_dissipation_rate`, `time_scale`, `length_scale`, `viscosity_ratio` | ε (β* k ω for SST), ω (ε/(C_μ k) for the ε models), the time scale T of the model (1/(β* ω) for SST, k/ε for the k-ε family, the bounded T of ζ-f and EB), k^{3/2}/ε and ν_t/ν; with a turbulence model only (D72) | m²/s³, 1/s, s, m, - |
| `reynolds-stress` | `reynolds_stress_xx`, `_yy`, `_zz`, `_xy`, `_yz`, `_xz` | the Boussinesq estimate ⅔ k δᵢⱼ − 2 ν_t Sᵢⱼ of u'ᵢu'ⱼ; with a turbulence model only | m²/s² |
| `wall-normal` | `wall_normal_x`, `_y`, `_z` | n = ∇α/\|∇α\| of the elliptic-blending k-ε (zero where ∇α vanishes), the wall direction of the GGDH of stage 7; EB only | - |
| `turbulence-wall` | `friction_velocity`, `y_star`, `blending`, on the boundary blocks | u_τ of the wall treatment, y* = d C_μ^¼ k_P^½/ν of the wall cell and the viscous weight of the wall treatment (1 where the wall is resolved, `low-re` and the sublayer of `standard`; 1 − tanh((y⁺/5)²) of `automatic`; e^{−Γ} of `compound`; Γ = dU⁺/dy⁺ of `compound-2023`; 0 in the log layer and for `scalable`), zero off walls; with a turbulence model only. h_w and T⁺ of the scalars are the columns `<name>_h` and `<name>_t_plus` of `wall_<boundary>.csv` | m/s, -, - |
| `flashback` | `wall_velocity_gradient`, `flashback_margin`, on the boundary blocks | g_w = \|τ_w\|/μ_w, the velocity gradient of the flow at the wall (u_τ²/ν of the viscous sublayer under a wall function), and g_w/g_c against the critical gradient of `[output.flashback]`: a premixed flame runs upstream along the wall where the margin is below 1 (Lewis & von Elbe 1943; in a tube g_w = 8U/D, in a plane channel 6U/H); zero off walls; needs a wall and `[output.flashback]` | 1/s, - |
| `curvature-correction` | `rotation_function` | f_r1 of the curvature correction of SST (D170): 1 in pure shear, above 1 where curvature or system rotation amplify the turbulence, below where they damp it, 1.25 where the vorticity vanishes; with `turbulence.curvature_correction` only | - |
| `humidity` | `relative_humidity`, `saturation_ratio`, `dew_point`, `humidity_ratio` | water vapour in the gas from `Y_H2O`, T and the absolute pressure (operating pressure): p_v = X_v p with X_v the vapour mole fraction against the molar mass of the other species, S = p_v/p_sat(T) (IAPWS-95 auxiliary equation, over liquid; above 1 supersaturated, not capped), the relative humidity (= S), the dew point (p_sat(T_d) = p_v; NaN without vapour) and x = Y/(1 − Y); needs `[energy]` and the species `H2O` | -, -, K, kg/kg |
| `fog-saturation` | `fog_saturation`, `fog_dew_point` | the saturation ratio p_v/p_sat(T) of the vapour of `[fog]` over its own liquid, whatever the vapour, and the temperature at which it would be saturated (C11, D551); local pressure in the all-speed form | -, K |
| `fog-optics` | `fog_number_density`, `fog_liquid_content`, `fog_d32`, `fog_extinction`, `fog_visibility`, `fog_absorption`, `fog_scattering`, `fog_asymmetry` | the optics of the droplets of `[fog]` (fog track C9, D497) from the quadrature of their moments, the number scaled so that the droplets hold the conserved liquid ρ Y_l: the number, the liquid, the Sauter diameter 2 Σ w r³/Σ w r², the extinction β = Σ π r² Q_ext w of green light (0.50 to 0.60 µm), Koschmieder's visibility 3.912/β (at most `[fog.optics] clear_visibility`), and the Planck-mean absorption and scattering coefficients and asymmetry factor at the cell temperature that the radiation sees (needs `[fog]` and `[energy]`; `[fog.optics]`, or its defaults: the Mie table of liquid water or the geometric limit) | 1/m³, kg/m³, m, 1/m, m, 1/m, 1/m, - |

The datasets are written in the order of this table, whatever the order of
the list. `output.derived` and `output.reference` may change during a run.
The fields of rotating machinery need an `[[mrf]]` or `[[sliding]]` table; a
cell outside every turning zone takes its cylindrical components about the
axis of `output.frame`, else of the first table. On the sliding mesh **x** is
the current position of the cell. A sample line (`[[output.lines]]`) of a case
with a turning zone has the columns `u_rel`, `v_rel`, `w_rel`, `c_r`, `c_u`,
`c_a`, `w_u` at the end.

# Statistics of transient runs (D71)

`[output.statistics]` averages a transient run in simulated time, each step
weighted with its time step ([recipe 110](../recipes/post-processing.md#transient-statistics)).

| Output | Contents |
|---|---|
| `statistics.vtkhdf` | `mean_<f>` and `rms_<f>` of `velocity_x`, `velocity_y`, `velocity_z`, `pressure`, `k` (with a turbulence model) and every scalar; `covariance_velocity_xy`, `_yz`, `_xz`; `covariance_velocity_<c>_<scalar>` for c = x, y, z. Needs `[output] vtkhdf` and `fields = true` |
| `statistics_profile.csv` | with `homogeneous` (LES2): the plane averages of the means, rms and covariances over the remaining coordinate; see [Statistics over homogeneous directions](#les-statistics) |
| `statistics_spectra_<axis>.csv`, `statistics_correlation_<axis>.csv` | with `spectra = true`: energy spectra and two-point correlations along each homogeneous direction |
| `statistics.csv` | per series (`probes.<name>.u`, `.v`, `.w`, `.p`, `coefficients.cd`, `.cl`): `mean`, `rms`, `min`, `max`, `half_width_95` (Student t of the batch means), `batch_correlation` r1, `verdict` |
| `statistics_phase.csv` | with `phase_period`: `phase` (bin centre), `weight` (time in the bin, s) and the mean of every series in the bin |
| `result.json` | `solves[].statistics`: window, samples, batches, the series and the field datasets |

The verdict is `sufficient` when r1 passes the one-sided 95 % von Neumann
test, r1 ≤ 1.645 √((B − 2)/(B² − 1)) for B batches, else `too short` with
the warning STAT001: the batch means are correlated, so the half width
understates the uncertainty (a trend, or too short a window). With
`phase_period` the batches hold whole periods. A series also passes when its half width, widened by
√((1 + r1)/(1 − r1)), is below `tolerance` (10⁻³) of √var + |mean|. The
section is refused for a steady run (CASE005), and `batches` < 2 or a
`phase_period` ≤ 0 give CASE004.

# Boundary conditions (D29)

| `type` | Keys | Velocity | Pressure | Mass flux |
|---|---|---|---|---|
| `wall` | `velocity` (default 0; only the tangential part is kept), `mass_flux` (kg/(m² s) into the domain through the wall, D124 W3: blowing > 0, suction < 0; a number or an expression) | prescribed (with the transpiration velocity m''/ρ along −n) | extrapolated | 0, or −m''·\|S\| |
| `slip-wall` | none | no shear stress, zero normal component (as `symmetry`, on any surface) | extrapolated | 0 |
| `velocity-inlet` | one of `velocity`, `normal_velocity` (into the domain), `profile = "analytic"` (the exact solution, in a transient case at each time level), `profile = "parabolic"` with `max_velocity` and `profile_axes` (developed laminar inflow, for example `["y"]`), `profile = "table"` with `table` and `table_coordinate` (a measured or computed profile, below) | prescribed | extrapolated | ρ u_b·S |
| `mass-flow-inlet` | `mass_flow` (kg/s, spread by area) | normal, from the mass flow | extrapolated | prescribed |
| `static-pressure-inlet` | `pressure` | normal to the face, from the flux | prescribed | Rhie–Chow |
| `total-pressure-inlet` | `total_pressure` | normal to the face, from the flux | p₀ − ½ρu_n² | Rhie–Chow |
| `static-pressure-outlet` | `pressure`, `backflow` | extrapolated; on backflow by `backflow` | prescribed; on backflow by `backflow` | Rhie–Chow |
| `total-pressure-outlet` | `total_pressure`, `backflow` | extrapolated; on backflow by `backflow` | p₀ − ½ρu_n² | Rhie–Chow |
| `convective-outlet` | `convection_velocity` U_c (default: the mean outflow speed) | ∂u/∂t + U_c ∂u/∂n = 0 (transient cases) | extrapolated | ρ u_b·S, balanced with the inflow |
| `symmetry` | none | no shear stress, zero normal component | extrapolated | 0 |
| `wedge` | none | as `symmetry`: the two side planes of an axisymmetric wedge mesh ([`mesh.generate.wedge`](meshes.md)) | extrapolated | 0 |
| `periodic` | `partner`, one of `mass_flow` (kg/s) and `pressure_gradient` (Pa/m) on one side of the pair, `translation` (m) | across the pair: the partner's cells are the neighbours, translated by the period | periodic, with the driving as a uniform body force along the translation | through the pair |

**Pressure boundaries with gravity** (`pressure_kind`, D153). With
`[gravity]` the solver works with the reduced pressure
p′ = p − ρ_ref g·(x − x_ref). The values of the four pressure boundaries
are p′ by default (`pressure_kind = "reduced"`): 0 is an opening to an
ambient at rest at ρ_ref, at every height. `pressure_kind = "static"`
reads the value as the static pressure p and converts it per face,
p′_b = p_b − ρ_ref g·(x_f − x_ref). A uniform static value over a tall
opening therefore pushes fluid in at the bottom and out at the top
(BUO006); give the hydrostatic profile as an expression, or the reduced
value. Without gravity the key changes nothing ([recipe
186](../recipes/energy.md#buoyancy)).

**Backflow at pressure outlets** (`backflow`). Where the flow enters
through an outlet face (a vortex crossing the outlet, a recirculation
reaching it):

| `backflow` | Velocity of the entering fluid | Pressure | Suits |
|---|---|---|---|
| `"total-pressure"` (default) | normal to the face | the prescribed value as the total pressure, p − ½ρu_n² | outlets that vortices or a recirculation cross; converges like an outflow |
| `"zero-gradient"` | extrapolated | the prescribed value as the static pressure | the treatment before stage 5; converges slowly where the flow enters |
| `"suppress"` | the face is closed for the iteration: a slip wall with the extrapolated pressure | | outlets where nothing may enter; a closed face opens when the prescribed pressure drives the flow out |

**Convective outlet.** The velocity leaves the domain by the convection
equation ∂u/∂t + U_c ∂u/∂n = 0, discretised with the backward difference
of the run between the face and its cell, so vortices pass the outlet with
little reflection and the outlet can sit close behind a body. It needs a
transient case. The outlet flow is balanced with the prescribed inflow in
every iteration; without a pressure boundary the reference cell fixes the
pressure level. U_c defaults to the mean outflow speed (the prescribed
inflow over the outlet area); give `convection_velocity` when nothing
prescribes an inflow.

**Periodic pairs** (stage 6 part 6p, D29, D109 (1); [gallery 67](../gallery/boundary-conditions.md#periodic),
[recipe 67](../recipes/boundary-conditions.md#periodic)). Two boundaries of
`type = "periodic"` that name each other as `partner` (one of them may
leave it out) form a translational pair: the faces of one are translated
copies of the faces of the other, matched by their centroids (within 1e-6
of the face size), with the translation from the area-weighted centroids
or from `translation` (from this boundary to its partner). Each side keeps
its own faces; the neighbour of a face is the cell behind its partner,
seen shifted by the period, in every face loop, gradient and limiter. The
pressure is periodic and its level fixed in the reference cell; the flow
is driven by a uniform body force β along the translation, either fixed
(`pressure_gradient = G`: the mean pressure falls by G per metre from the
boundary that gives it towards its partner, β = G) or adjusted after every
pressure correction so that the mass flow through the pair is `mass_flow`
(kg/s, from the boundary that gives it towards its partner). The log, the
report (`periodic`: `mass_flow`, `driving_force`) and the restart file
carry β. Without a driving, without a body force and without an inlet or
an outlet in the case the check warns (BC031): the flow decays. A pair
without a driving beside an inlet and an outlet makes the sides of a
channel periodic; this form also runs with the variable density, species
and chemistry (a driven pair and the heat-flux mode do not, ENE006). The mesh needs at least two cells across the
periodic direction, is renumbered before the pairing and runs on one
partition for now; generated boxes keep the perturbed nodes of
`xmin`–`xmax` (and of y, z) translated copies when the case pairs them.
Errors: BC030.

**Inlet profile from a table** (`profile = "table"`). `table` is a file
(relative to the case file) of rows of a coordinate and either the normal
speed into the domain (two columns) or the three velocity components (four
columns); `#` starts a comment, columns are separated by commas,
semicolons or blanks, a first line that is not numeric is a header, and
the coordinate increases. Between the rows the values are linear, beyond
the ends constant (the check warns, BC020). `table_coordinate` is `"x"`,
`"y"`, `"z"` or `"radius"`, the distance from the axis through
`table_origin` (default the origin) along `table_direction` (needed). The
table's sha256 is part of the case hash (D85), and the table must lie
inside the read root of the run (D82).

A header can name the columns after the coordinate (stage 6, 6g): the
velocity as `u_n` or as `u_x`, `u_y`, `u_z`, and the turbulence of the
inlet as `k` with `epsilon` or `omega`, and `zeta` (ζ of k-ε-ζ-f, φ of
the elliptic-blending k-ε), in any order. The turbulence columns set k,
ε or ω and ζ face by face (ε and ω converted with the model's C_μ), so
that the developed profile of a periodic pipe or channel run feeds a jet
or a duct (`python3 -m foehncraft.profiles LINE.csv TABLE.csv` makes the
table from a line of `[[output.lines]]`). A boundary that gives
turbulence values as well (`k`, `turbulence_intensity`, …, or `zeta`
with a `zeta` column) is refused (BC029), and so is a header that names
an unknown column (BC019).

**Wedge** (axisymmetric flow). `mesh.generate.wedge = θ` (degrees, up to
90) revolves a 2D mesh of the half plane y ≥ 0 about the x axis (y is the
radius) into a wedge one cell thick, symmetric about the x–y plane; nodes
on the axis merge, so the cells next to it become prisms or polyhedra with
an edge on the axis and there is no axis boundary. `zmin` and `zmax` are the
wedge planes and take `type = "wedge"`. The faces are planar, so a wedge
of θ is a slice of a pipe whose section is a polygon of 360°/θ sides: the
result differs from the axisymmetric one by about θ²/8 (1e-3 at 5°); the
check warns above 10° (BC024). `[mesh] wedge = θ` revolves the mesh of a
file the same way (a 2D SU2 file extruded by `thickness`, y ≥ 0 the
radius; a marker on the axis disappears).

**Swirl in a wedge** (D469). A wedge carries a swirl, a velocity w about
the axis, when the start velocity, a prescribed velocity (an inlet, a
moving wall) or a turning frame has a part along e_θ. Each wedge plane
then takes the image of its cell turned by the wedge angle in place of
its mirror: that image gives the face velocity of the gradients (the
shear ∂w/∂r and the production of turbulence by it) and the viscous flux
through the plane (the hoop stresses), and the cells get the centrifugal
and Coriolis terms ρ w/r (w e_r − u_r e_θ). The planes still carry no
mass. Give the swirl in Cartesian components, about the x axis for
example `velocity = [u, "-w*z/sqrt(y^2 + z^2)", "w*y/sqrt(y^2 + z^2)"]`.
The turned image differences the swirl over the wedge angle, an error of
order θ² of the hoop terms: about 1e-3 of the swirl at 5°, 4e-5 at 1°
([swirling outflow](../../examples/cases/flow/swirling_outflow_wedge.toml),
second order to 1e-5 with 1°). The swirl has no pressure to couple it
across a laminar gap, so at low Reynolds numbers it spreads by viscosity
alone, slowly with the momentum relaxation 0.8: the laminar verification
cases take 0.98. A sector of several cells in the angle is refused with
swirl (give it periodic sides). A wedge without swirl gives the numbers
of before, bit for bit.

Inlets also take the turbulence values of the
[turbulence models](#turbulence-d129d139): `turbulence_intensity` with
`turbulence_length_scale` or `viscosity_ratio`, or `k` with `omega`
directly (or `k` with `epsilon` for the k-ε family). Pressure outlets take them, and `zeta`, for the backflow:
on the faces where the flow enters (ṁ < 0) they are fixed values, where
it leaves zero gradient, decided face by face in every outer iteration
([gallery 140](../gallery/turbulence.md#outlet-backflow)); without them
the entering fluid carries the values of the cell. In laminar flow the
check reports them as unused (BC009). Walls take `roughness`.

# Sensible combinations (D30)

The check runs before every solve and with `--check`. Errors stop the run
and name the boundary and what to change (a missing or unknown boundary with
"did you mean", a net mass flow with no pressure boundary to take it, a
flow path whose rate is prescribed twice, a wall with a normal velocity, a
negative mass flow); warnings and notes say what the run will do (no
pressure boundary: the reference cell holds the level; nothing drives a
flow; unused turbulence values; a symmetry boundary that is not planar; a
table that is missing or malformed; a convective outlet in a steady case
or without a convection velocity; wedge planes that do not form one
wedge).

| Combination | Suits | Pressure level |
|---|---|---|
| velocity-inlet + static-pressure-outlet (+ walls, symmetry) | internal flows with a known flow rate: channels, pipes, ducts, the Poiseuille case | outlet pressure |
| mass-flow-inlet + static-pressure-outlet | as above when the mass flow is known rather than a velocity profile | outlet pressure |
| total-pressure-inlet + static-pressure-outlet | pressure-driven flows: the flow rate is a result (fans, valves, plenum to plenum) | both |
| static-pressure-inlet + static-pressure-outlet | pressure-driven flows with a known static pressure drop | both |
| static-pressure-inlet + total-pressure-outlet | flows that exhaust into a large volume at a known total pressure | both |
| walls only, one wall moving (+ symmetry) | enclosed flows: the lid-driven cavity | reference cell |
| velocity-inlet + velocity-inlet + static-pressure-outlet | mixing of two streams: the T-junction | outlet pressure |
| velocity-inlet + convective-outlet (transient) | wakes and vortex streets with the outlet close behind the body | reference cell |
| velocity-inlet + static-pressure-outlet + slip walls | external flow in a finite box: the slip walls stand for the far field | outlet pressure |
| velocity-inlet + static-pressure-outlet + wedges (+ walls) | axisymmetric flow: pipes, nozzles, jets | outlet pressure |
| periodic pair (`mass_flow` or `pressure_gradient`) + walls (+ symmetry, wedges, further periodic pairs) | fully developed flow in one module: channels, pipes, ribbed passages, heat transfer with the heat-flux jump | reference cell |

# Expressions, materials and regions (D53, D102, D112)

Stage 5 part 6a ([gallery 23](../gallery/properties.md#expressions-materials),
[recipe 31](../recipes/properties.md#expressions),
[recipe 32](../recipes/properties.md#materials)).

**Expressions.** Wherever the table below says so, a value may be a string
of the expression language instead of a number. The variables are `x`,
`y`, `z` (m, the face or cell centroid) and `t` (s, simulated time); the
constants `pi`, `e` and those of `[constants]`; the operators
`+ - * / % ^` (also `**`), `< <= > >= == !=`, `and or not` (true is 1);
the functions `sin cos tan asin acos atan sinh cosh tanh exp log log10
sqrt abs floor ceil round sign erf erfc` (one argument; `log` is the
natural logarithm, `erf` the error function and `erfc` = 1 − erf, for the
exact solutions of transient conduction), `atan2 pow min max hypot step`
(two; `step(a, b)` is 1 where
a ≥ b), `clamp(a, lo, hi)`, `if(condition, a, b)` and every
`[tables.<name>]` as a function of one argument. Each string is checked
and compiled when the case is read; the solver evaluates the compiled
program, on the CPU and the GPU alike, with the in-house elementary
functions of D93 (6), so a result does not depend on the platform's
mathematics library. A number stays a number: a case without expressions
runs bit for bit as before.

| Key | Takes | Meaning |
|---|---|---|
| `constants.<name>` | number or expression of other constants | a named constant; the order does not matter, cycles are errors |
| `tables.<name>.x`, `.y` | numbers | a piecewise linear table, clamped at the ends, called as `name(arg)` |
| `tables.<name>.file` | path | the same from a two-column file (CSV or blanks, `#` comments, header allowed) |
| `boundary.<boundary>.velocity`, `normal_velocity`, `mass_flux` | x, y, z, t | inlet and wall values per face |
| `boundary.<boundary>.pressure`, `total_pressure` | x, y, z, t | pressure boundaries per face |
| `boundary.<boundary>.mass_flow` | t | one value for the boundary |
| `flow.body_force` | x, y, z, t | per cell; an expression is added to the momentum source, a uniform number keeps the kernel path |
| `fluid.viscosity`, `materials.<name>.viscosity` | x, y, z | per face (properties do not change during a run, D100) |

`t` is allowed only in a transient case; time-dependent values are
evaluated at the new time level of every step.

**Materials.** `fluid.material` names a material of the case's
`[materials]` or of the built-in database; a `[materials.<name>]` table
with `base = "<database name>"` overrides single properties of a database
entry. Each property is a number, an expression or a table:

| Key | Meaning |
|---|---|
| `materials.<name>.base` | the material it starts from |
| `materials.<name>.kind` | `gas`, `liquid` or `solid` |
| `materials.<name>.temperature_range` | `[T_min, T_max]` (K): outside it the properties are clamped, with warning MAT003 |
| `materials.<name>.molar_mass` | kg/mol (the ideal-gas density) |
| `materials.<name>.density`, `.viscosity` | a number, an expression, or a table with `form` = `constant` (`value`), `polynomial` (`coefficients` a₀, a₁, … in T), `sutherland` (`mu_ref`, `t_ref`, `s`), `power-law` (`value_ref`, `t_ref`, `exponent`), `table` (`temperature` and `values`, or `file`; `interpolation` = `linear` or `monotone-cubic`), `ideal-gas` (density p M / (R T)), `peng-robinson` and `soave-redlich-kwong` (density of a real gas from a cubic equation of state: `critical_temperature`, `critical_pressure`, `acentric_factor`, optionally `molar_mass`; with `[energy] density = "compressible"` at the local pressure, step 33 AS4b), `if97` (water and steam of IAPWS-IF97 at the operating pressure: density, viscosity, specific heat or conductivity; `phase` = `liquid` or `vapour`, SF7a), each with `source` and optionally `range`; the complete list is in [keys.md](../keys.md) |

The density must be constant in the domain (a density that varies comes
with the energy equation, MAT002). The run writes the resolved property
program into `case.resolved.toml`, and its hash into the provenance of
every output file (`properties_hash`, `materials_database`).

**Regions.** `[regions.<name>]` assigns cell zones to a material:

| Key | Meaning |
|---|---|
| `regions.<name>.kind` | `fluid`, `solid` (with `[energy]`, conjugate heat transfer) or `porous` (a fluid region with a resistance, D270; needs `porous`) |
| `regions.<name>.porous.viscous` | viscous resistance K⁻¹ (1/m²): one value, or three principal values along the axes of the region (POR001 without `axes`) |
| `regions.<name>.porous.inertial` | inertial resistance F (1/m), as `viscous`; the sink is (μ K⁻¹ + ½ ρ \|u\| F) u |
| `regions.<name>.porous.porosity` | open volume fraction ε (0 < ε ≤ 1) |
| `regions.<name>.porous.honeycomb` | `{ channel, pitch, length, blocking }` (m, m, m, ratio): square channels along the first axis, instead of `viscous`, `inertial` and `porosity` (Shah & London 1978; `blocking` default 10⁴) |
| `regions.<name>.porous.source` | where the values come from (text) |
| `regions.<name>.porous.solid` | with `[energy]`: the material of the matrix (density, specific_heat, conductivity); the region carries a matrix temperature of its own (D271) |
| `regions.<name>.porous.heat_transfer_coefficient` | h between gas and matrix (W/(m² K)); a honeycomb takes Nu k_gas / d_h |
| `regions.<name>.porous.specific_area` | a, wetted surface per volume (1/m); a honeycomb takes 4 ε / d_h |
| `regions.<name>.porous.solid_conductivity` | effective conductivity of the matrix (W/(m K)), one value or three along the axes; default (1 − ε) k_s, of a honeycomb (1 − ε) k_s along and (1 − √ε) k_s across the channels (D272) |
| `regions.<name>.porous.effective_conductivity` | one temperature for fluid and matrix (D402): k_eff as a number (W/(m K)) or `{ model = "parallel" \| "series" \| "maxwell" \| "sintered" \| "halpin-tsai", shape }` from the conductivities of the fluid and of `solid`; not together with the keys of the two-temperature model |
| `regions.<name>.porous.solid_initial` | start temperature of the matrix (K), a number or an expression of x, y, z (default: that of the gas) |
| `regions.<name>.porous.honeycomb.nusselt` | Nu = h d_h / k_gas of the channels, fixed; left out: with `length` the mean Nu of the developing laminar flow over one brick per cell (D273, Muzychka & Yovanovich 2004), without it 2.98 (fully developed square duct, constant wall temperature) |
| `regions.<name>.porous.honeycomb.development` | what restarts at each brick joint (with `length`, without `nusselt`): `"simultaneous"` (default, velocity and temperature profiles) or `"thermal"` (the temperature profile only) |
| `regions.<name>.porous.table` | a TOML file (next to the case) with the mean Nusselt number of the channels: `reynolds` (rising), optional `temperature` (K, rising), `nusselt` (one row, or one row per temperature), `source`; linear in ln Re and T, held at the ends with warning POR004 (D273); needs `honeycomb` |
| `regions.<name>.porous.storage` | `{ hot, cold }` (K): the storage outputs of the region (D275) in `storage.csv` and `result.json`: stored heat above `cold`, utilisation, depth and thickness of the thermocline along the first axis |
| `regions.<name>.zones` | cell zones of the mesh (each zone in one region; unknown zones are REG002) |
| `regions.<name>.material` | its material (default: that of `[fluid]`) |
| `regions.<name>.axes` | the first two principal axes of an orthotropic conductivity or of the porous resistance in this region (porous: along the mesh axes for now, POR002), `[[..], [..]]` in the mesh frame (default: those of the material; one material oriented differently in every part) |
| `regions.<name>.initial.velocity`, `.pressure` | start values of a fluid region (numbers or expressions of x, y, z; the pressure in the file's convention), before `[initial]` (D238, [recipe 221](../recipes/energy.md#start-values)) |
| `regions.<name>.initial.temperature` | start temperature of the region (K, a number or an expression), or `"inlet"` for a fluid region: the inflow-weighted inlet temperature of its fluid part; the only key of a solid region (REG007) |
| `regions.<name>.initial.k` with `.omega` or `.epsilon` | turbulence start values of a fluid region |

<a id="adjoint"></a>
**Derivatives of monitors: `[adjoint]`** (L17 stage A1). Read by
`foehn adjoint` and the tools `adjoint.solve`, `gradient.check` and
`adjoint.estimate`; a run of the flow alone does not use it
([gallery 537](../gallery/adjoint.md#adjoint-bend),
[recipe 537](../recipes/adjoint.md#adjoint-derivatives)).

| Key | Default | Meaning |
|---|---|---|
| `adjoint.objectives` | `[]` | names of `[[monitor]]` tables, `<name>.x` for a component of a force; one linear solve each |
| `adjoint.parameters` | `[]` | keys of the case file that hold a number or a list of numbers: `fluid.viscosity`, `boundary.inlet.velocity[0]`, `constants.speed` |
| `adjoint.tolerance` | 1e-8 | reduction of the residual of the adjoint equations |
| `adjoint.max_iterations` | 1000 | largest number of iterations of the linear solver per objective (ADJ005 when it stops there) |
| `adjoint.restart` | 100 | directions the linear solver keeps before it restarts; each costs two copies of the unknowns |

<a id="species"></a>
**Species** (steam furnace stage SF1, [recipe 278](../recipes/species.md#species-transport)).
`[species]` names the species of an ideal-gas mixture; their mass
fractions are the fields `Y_<name>`:

| Key | Meaning |
|---|---|
| `species.names` | the species, names of GRI-Mech 3.0 (`CH4`, `O2`, `N2`, `H2O`, `CO2`, `CO`, `H2`, `AR`, …); at least two. With `[chemistry]` they are the mechanism's species and take its thermo and transport data |
| `species.closure` | the species by Y = 1 − Σ of the others (default: the last name) |
| `species.initial` | start composition: `mole_fractions = { … }` (numbers) or `mass_fractions = { … }` (numbers or expressions of x, y, z); a species left out is 0, the closure species takes the rest |
| `species.diffusion` | `schmidt` (ρ D_i = μ/Sc_i, default), `lewis` (ρ D_i = λ/(c_p Le_i), needs `[energy]`) or `mixture-averaged` (ρ D_km from the binary coefficients of kinetic theory with the ∇ln W̄ term and a correction velocity, needs `[energy]` and Lennard-Jones data for every species; stage H0) |
| `species.soret` | `true`: the thermal diffusion of the light species H and H₂ (needs `mixture-averaged`; default `false`) |
| `species.schmidt`, `species.lewis` | one number, or one per species `{ CH4 = 0.71 }` (defaults 0.7 and 1) |
| `species.turbulent_schmidt` | Sc_t of the turbulent diffusivity μ_t/Sc_t (default 0.7) |
| `species.properties` | `mixture` (default, needs `[energy]`): c_p, λ, μ of the mixture (NASA-7, Chapman–Enskog, Wilke, Mathur); `fluid`: the fluid's own (only the molar mass follows the mixture) |
| `species.exact` | exact mass fractions per transported species (expressions of x, y, z, t), for the verification |
| `boundary.<name>.species` | composition at a boundary, as `species.initial`; every inlet needs one (SPE001) |
| `boundary.<name>.species.convective_only` | `true` on an inlet: the species enter by convection only, with no diffusion across its faces (the Danckwerts inlet; step 35, BFB-4a), so that turbulent diffusion does not carry the gas next to the inlet back out through it; refused on other boundaries, in `species.initial` and in `[[sources]]` |

With `[energy] density = "variable"` the density is p₀ M/(R T) with the
mixture's molar mass; the fluid must be a material with `molar_mass` and
`density = { form = "ideal-gas" }`. Species run in one fluid region
(SPE002). SPE003 warns when the transported fractions sum above 1 + 10⁻⁴.

<a id="fog"></a>
**Fog in the gas** (fog track C2, QMOM). `[fog]` lets droplets nucleate
and grow in a supersaturated gas. The fog liquid is a condensed species
(`H2O(L)` for water, [other vapours](#fog-vapours) below) of `[species] names` (a dusty gas: mass, c_p and enthalpy, no
moles, no transport properties); its size spread is carried by the 2N
moments μ_k = ∫ r^k n(r) dr, transported with the gas as the scalars
`fog_m0` … `fog_m{2N−1}` (scaled: 10⁻¹² per kg, radii in µm). Each time
step, before the flow, every cell takes a sub-stepped fog step
(nucleation at the critical radius, growth with the Kelvin effect and the
Fuchs–Sutugin transition regime); the vapour goes to the liquid as a
reaction H2O → H2O(L), its heat in the energy equation and in the first
law (row `reaction heat release`, the standard heat of condensation).
The fog takes at most the supersaturated excess, which shares the vapour
safely with a spray. With `[[fog.nuclei]]` (fog track C6) the
droplets also form on condensation nuclei: soluble ones are activated after
κ-Köhler theory, insoluble ones after the heterogeneous rate of Fletcher
([below](#fog-nuclei)). History in `fog.csv`. Transient cases with
`[energy]`, `properties = "mixture"` and `[solver] outer_iterations` ≥ 2
only (the mixture's h-form correction is deferred in the temperature:
with the species solved before the energy equation one outer iteration
leaves 7·10⁻⁴ of the first law open in a fog box, 2 per step close it to
10⁻¹⁰ and 3 to 10⁻¹⁴). It runs with `[chemistry]` ([below](#fog-vapours)).

Each moment is transported and limited on its own, so the moments of a
cell need not stay a realisable set (for example μ₀ near zero with μ₁
not, at the edge of a fog). The fog step (fog track C5) takes the liquid
from the species `H2O(L)` alone: μ₃ is set to it (one node: the radius of
the liquid over the number), so liquid and moments cannot drift apart.
It then starts from the nearest realisable set (no fog without
droplets or liquid; node radii held between 0.1 nm and 50 µm). A node
that shrinks below its critical size leaves the fog at the end of the step
(QMOM has no flux through r = 0): in a sub-saturated gas, a node that
shrinks below the larger of the Köhler critical radius of the mean nucleus
of its droplets, 1.05 times their mean core and 1 nm frees its nuclei
again and gives its liquid back to the vapour (a growing node never
leaves); `fog.csv` counts them in `removed_s`. Within
the step (fog track C8) every quadrature node moves along the radius at
its own growth rate, newborn droplets grow from the moment of their
birth, and the answer of the gas (the vapour it loses and the latent heat
it gains) is solved exactly within each sub-step; a sub-step goes at most
a fifth of the way to saturation, a fiftieth while a burst of nucleation
lasts. Against droplets followed one by one through a burst of 1 ms the
number comes out within 40 %, the liquid within 2 % and the temperature
within 0.1 K, in one step of the flow as in fifty. The sinks of the nuclei
fields sit on the diagonal with the rate that takes exactly the change of
the step (a₀ f/((1 + f) Δt) for the part f with the leading BDF
coefficient a₀), so a population cannot be activated twice. The moments
keep the sink of 390d (f/Δt, at most the whole moment per step): it is
softer, and the exact sink made the quench duct of 390d nucleate again
where the fog had just evaporated. The fog fields (moments,
nuclei, core and solute) are integrated to first order in time also in a
BDF2 case: their sources are events (a burst of nucleation or activation)
that BDF2 carries on as a trend (half as many droplets again after one
burst); flow, energy and species keep BDF2.

| Key | Meaning |
|---|---|
| `fog.vapour`, `fog.liquid` | the vapour (default `H2O`) and its condensed species (default: the vapour with `(L)`); the liquids of `H2O`, `NC7H16`, `NC12H26`, `IC8H18`, `CH3OH` and `NH3` are built in (C11, [below](#fog-vapours)) |
| `fog.liquid_properties` | the liquid of any other vapour by its numbers: `antoine`, `surface_tension`, `critical_temperature`, `specific_heat`, `latent_heat`, `temperature` (C11, [below](#fog-vapours)) |
| `fog.nodes` | quadrature nodes N, 1 to 3 (default 2: 4 moments) |
| `fog.nucleation` | `self-consistent` (classical theory with the Girshick–Chiu correction, default), `classical`, or `none` (growth only) |
| `fog.factor` | factor on the nucleation rate (> 0, default 1; `fog.nucleation = "none"` switches nucleation off). It scales J before the cut-off of one droplet per m³ and hour, so a very large factor can make fog where the theory gives none; that is a calibration, not physics |
| `fog.liquid_density` | density of the fog liquid (kg/m³). Default: 998 for water, for the other built-in liquids their density at 25 °C (ammonia: at its boiling point). The nucleation rate depends on it, so give the density at the temperature of the fog; required with `fog.liquid_properties` |
| `fog.diffusivity` | molecular diffusivity of the moments (m²/s, default 10⁻⁹) |
| `fog.max_sub_steps` | sub-steps of a cell's fog step at most (default 400); FOG002 when used up |
| `fog.handover_radius` | radius (m) above which a quadrature node is handed over to spray parcels (fog track C3, D400; off by default) |
| `fog.nuclei` | populations of condensation nuclei, `[[fog.nuclei]]` tables (C6, at most 4; [below](#fog-nuclei)) |
| `fog.turbulence` | the turbulence–nucleation interaction, a presumed β-PDF of the two-stream mixture fraction (C7, D488; [below](#fog-turbulence)) |
| `fog.optics` | optics of the droplets (Lorenz-Mie), their visibility and their part in `[radiation]` (C9, D497; [below](#fog-optics)) |
| `fog.growth` | the growth law of the droplets (C10, [below](#fog-compressible)): `auto` (default: `droplet-temperature` in the all-speed form and in a pure vapour, `mason` otherwise), `mason` (the droplet temperature linearised, C1–C9) or `droplet-temperature` (solved per droplet: Young/Gyarmathy in a pure vapour, Stefan flow through a carrier gas) |
| `fog.non_isothermal` | the non-isothermal correction of Kantrowitz (1951) of the nucleation rate, J/(1 + φ) (C10; unset: on in a pure vapour, off with a carrier gas) |
| `fog.coagulation` | droplets that meet and merge (C8, D513; [below](#fog-drift)): `brownian`, `turbulent`, `gravitational` (each on by default), `factor` on the rate (default 1) |
| `fog.drift` | droplets that fall and deposit on the walls (C8, D513; [below](#fog-drift)): `settling` (default: on with `[gravity]`), `deposition` (`"wood"`, the default with a RANS model, `"settling"` or `"none"`) |
| `fog.initial` | the sizes of the fog liquid the gas holds at the start: `median_radius` (m) and `spread` (geometric standard deviation, default 1: one size), a log-normal; the number follows from the liquid `H2O(L)` of `[species] initial` |
| `fog.boundary` | the same per inlet, `boundary = { <name> = { median_radius, spread } }`, for the liquid of `[boundary.<name>.species]`: fog enters with the gas |

<a id="fog-vapours"></a>
**Other vapours, and fog in a reacting gas** (fog track C11, D551,
[recipe 523](../recipes/fog.md#fog-vapours)). `fog.vapour` names the
species that condenses. Its liquid comes from one of two places:

| `fog.vapour` | Liquid | Condensed species |
|---|---|---|
| `H2O` | water (IAPWS-95 auxiliary equation, surface tension of IAPWS 2014) | `H2O(L)` |
| `NC7H16`, `NC12H26`, `IC8H18` | n-heptane, n-dodecane, iso-octane of the liquid library (D320) | `NC7H16(L)`, `NC12H26(L)`, `IC8H18(L)` |
| `CH3OH`, `NH3` | methanol, ammonia of the liquid library | `CH3OH(L)`, `NH3(L)` |
| any other species of the case | `[fog.liquid_properties]` | made by the solver from these numbers |

The fits of the library end at the melting point; a fog is often far
colder. Below it the vapour pressure continues with the latent heat of the
melting point, and the surface tension along its fit, down to half the
melting temperature: the droplets are supercooled liquid, there is no ice.

`[fog.liquid_properties]` (needs `fog.liquid_density`):

| Key | Meaning |
|---|---|
| `antoine` | A, B, C of log₁₀(p/bar) = A − B/(T + C), T in K, the form of the NIST Chemistry WebBook |
| `surface_tension` | N/m at `temperature`; it follows (1 − T/T_c)^(11/9) (Guggenheim 1945) |
| `critical_temperature` | K |
| `specific_heat` | of the liquid (J/(kg K)) |
| `latent_heat` | J/kg at `temperature`; default: from the Antoine equation (Clausius-Clapeyron, ideal vapour) |
| `temperature` | where the numbers hold (K, default 298.15) |

Classical nucleation theory carries over to these liquids, but not its
accuracy: against the rates of n-heptane measured in supersonic nozzles
(Ogunronbi et al. 2018, 150 to 165 K) the self-consistent rate is within a
factor of 4, the plain classical one five to eight decades too low.
Polar and associating liquids can be further off; `fog.factor` is the knob
for a calibration.

*With `[chemistry]`* each time step takes the fog step first and then the
reactions; both act on the species and the energy equation of the same
step. The condensed species needs no place in the mechanism. In
`result.json` and the first law the row `reaction heat release` holds both
heats; `fog.csv` has the latent part. It runs with the laminar rates and
with `interaction = "edm"`, `"edc"` and `"pasr"`. FOG001 refuses the
flamelet tables and the flame speed, whose temperature or progress would
not know of the latent heat, and `[fog.turbulence]`, whose mixing line has
no reactions.

Water only, so far: nuclei with κ > 0 (their activity data are those of
aqueous solutions) and the built-in Mie table of `[fog.optics]` (give a
table of the tool `radiation.mie` or `model = "geometric"`). Insoluble
nuclei work with every vapour, and `fog.handover_radius` with a spray that
evaporates into the vapour of the fog.

<a id="fog-nuclei"></a>
**Condensation nuclei** (fog track C6, [recipe 407x](../recipes/fog.md#fog-nuclei)).
Each `[[fog.nuclei]]` table is a population of particles in the gas with
log-normal dry radii. Two scalars carry it: all its nuclei per kg
(`fog_nuclei_<name>`) and those not yet activated (`fog_free_<name>`);
the droplets carry the dry volume of their nuclei, Σ r_d³ (`fog_core`), and
its hygroscopic part, Σ κ r_d³ (`fog_solute`), per kg. At every sub-step
of a cell's fog step the free nuclei above the dry radius activated at the
saturation S become droplets: soluble ones (κ > 0) above r_d = (4a³/(27 κ
ln²S))^⅓ (κ-Köhler theory of Petters and Kreidenweis 2007, a = 2σ/(ρ_l
R_v T)), born at 1.05 times their critical radius √(3κ r_d³/a);
insoluble ones (κ = 0) above the radius where the heterogeneous rate of
Fletcher (1958), with the homogeneous barrier times f(cos θ, R/r*)/2,
reaches one event per particle and second, born at the larger of 1.05
times their radius and of r*. The activated nuclei are the largest of a
population (they activate first), so the free ones are the log-normal
below the radius that holds their share. The water of the new droplets
comes from the supersaturated excess. The droplets then grow with the
water activity of κ-Köhler theory, (r³ − r_d³)/(r³ − r_d³ + κ r_d³), in
the growth law (mean core and solute per droplet), and fall back to free
nuclei when they shrink below the critical radius in a sub-saturated
gas. Homogeneous nucleation runs alongside
(`fog.nucleation = "none"` switches it off). `fog.csv` gains
`activated_s` and `removed_s`.

| Key | Meaning |
|---|---|
| `name` | name of the population: letters, digits, `_` (in the field names) |
| `number` | nuclei per kg of gas at the start and in the gas of every inlet that gives its species |
| `median_radius` | median dry radius (m, 1 nm to 10 µm) |
| `spread` | geometric standard deviation of the dry radii (1 to 4, default 1.8; 1 is one size) |
| `kappa` | hygroscopicity κ (0 to 2): sodium chloride about 1.28, ammonium sulphate 0.61, aged organic aerosol about 0.1; 0 for insoluble particles (soot, dust) |
| `contact_angle` | contact angle of water on insoluble particles (degrees, 0 wets fully; needed with κ = 0, refused with κ > 0) |
| `initial` | nuclei per kg at the start (default `number`) |
| `boundary` | nuclei per kg in the gas entering through a boundary, by boundary name (default `number`) |

The kinetic prefactor of the heterogeneous rate is fixed at 10²⁹ m⁻² s⁻¹
(Pruppacher and Klett 1997); the threshold it gives is insensitive to it.
Not yet: the core volume in the moments (μ₃ is the whole droplet, the core
is at most about 10⁻³ of a newly activated droplet) and nuclei that are
scavenged by droplets. The activation in the fluctuations of a turbulent
mixing layer: `[fog.turbulence]` ([below](#fog-turbulence)).

<a id="fog-turbulence"></a>
**Turbulence–nucleation interaction** (fog track C7, D488,
[recipe 407y](../recipes/fog.md#fog-turbulence)). The nucleation rate
depends on the saturation ratio like exp(−c/ln²S), and in a turbulent
mixing layer the saturation of the unmixed pockets on the mixing line can
lie far above that of the cell mean, or below it at the peak. With
`[fog.turbulence] model = "beta-pdf"` the fog carries the mixture
fraction ξ of its two streams (`fog_mixture_fraction`: 1 in the gas of the
`stream` boundaries, 0 in that of every other boundary with species and,
by default, in the start gas) and its variance ξ''², algebraic by default,
(ν_t/Sc_t)(k/ε)|∇ξ̃|² (the balance of production and dissipation with
C_d = 2, as for the flamelet tables), or transported
(`fog_mixture_variance`, production 2 (ν_t/Sc_t)|∇ξ̃|², dissipation
C_d (ε/k) ξ''², 0 at the inlets), with the turbulent Schmidt number of
`[species]`. Each cell's fog step then averages over a presumed β-PDF of
the mean ξ̃ and the segregation s = ξ''²/(ξ̃(1 − ξ̃)), on `points` bins over
ξ̃ ± 6σ (one point per bin at its conditional mean, the probability from
the incomplete β-function, so the weights and the mean are exact). The
state at a point ξ lies on the mixing line through the cell mean: every
species moves by (ξ − ξ̃) times the difference of the streams (the vapour
by that of the whole water), the mixture enthalpy likewise, the
temperature follows from the enthalpy, and the fog liquid of the cell is
taken the same at every ξ. So the PDF's mean is the cell mean, and what a
cell holds beyond adiabatic mixing (latent heat, wall heat, fog) is held
at every point. Averaged over the PDF are the nucleation rate and the
activation of nuclei (the fraction of a population that stays free): the
PDF decides how many droplets form. They grow and evaporate at the cell
mean, and the step limits are those of the cell mean. Growth averaged over
the PDF with the droplets the same at every ξ (the uncorrelated closure of
presumed-PDF models of turbulent precipitation) let a few cold pockets of
high S drive the condensation of the whole cell, because their latent heat
warmed every point and not the pockets: a closed cell at ξ̃ = 0.35 condensed
27 g/kg in one step of 1 ms and ended 56 K above its saturation
temperature. A droplet born in a supersaturated pocket leaves its Kelvin
barrier there within microseconds, far below the time the pocket takes to
mix: new droplets join the fog at 1.05 times the larger of their critical
radius and the radius a/ln S̄ that the saturation S̄ of the cell mean
holds, while that radius is below 0.1 µm (S̄ above about 1.01; nearer
saturation it diverges, and with it the water of each new droplet). A
cell below that keeps none of its pockets' droplets, a sub-saturated one
activates no nuclei (they would evaporate as their pockets mix out), and an
unmixed cell (segregation near 1, the PDF two peaks at the streams)
nucleates far less than its mean state would. A cell whose PDF is a delta
(no variance, ξ̃ at 0 or
1) takes the cell-mean step unchanged.

| Key | Meaning |
|---|---|
| `model` | `mean` (the cell mean, default) or `beta-pdf` (needs a RANS model) |
| `stream` | boundaries of stream 1 (mixture fraction 1); they carry the same gas at a constant temperature and constant mass fractions |
| `ambient` | the boundary whose gas is stream 0 (default: the start gas, `[energy] initial` and `[species] initial`, which must then be constant) |
| `variance` | `algebraic` (default) or `transported` |
| `points` | bins of the PDF's quadrature, 8 to 128 (default 32) |
| `diffusivity` | molecular diffusivity of ξ and its variance (m²/s, default 2·10⁻⁵) |
| `initial` | ξ at the start (0 to 1, default 0) |

The two streams must differ in temperature or water (FOG001 otherwise).
The output gets the cell fields `fog_segregation`, `fog_pdf_saturation`
(the saturation ratio averaged over the PDF), `fog_pdf_nucleation` (the
nucleation rate over the PDF of the droplets the cell keeps, 1/(m³ s))
and `fog_mean_nucleation` (the
rate at the cell mean, for comparison), all at the start of the step;
`fog.csv` gains `pdf_cells`, `max_pdf_saturation`, `pdf_nucleation_s` and
`mean_nucleation_s`. Not yet: a third stream, a PDF of the
temperature apart from ξ (wall cooling), a subgrid variance for LES, and
droplets correlated with ξ (conditional moments, which would let them
grow in their pockets).

<a id="fog-optics"></a>
**Optics of the fog and the fog in the radiation** (fog track C9, D497,
[recipe 407z](../recipes/fog.md#fog-optics)). `[fog.optics]` gives the
droplets the efficiencies of Lorenz-Mie theory from a table over radius
and temperature: the Planck means of the absorption and scattering
efficiencies and of the asymmetry factor (weighted by Q_sca B_λ) over 0.2
to 200 µm at the radiation temperature, and the extinction efficiency of
green light (0.50 to 0.60 µm). The built-in table is liquid water (the
refractive index of Hale and Querry 1973; 81 radii from 1 nm to 100 µm,
47 temperatures from 200 to 2500 K; below the first radius Q_abs ∝ r,
Q_sca ∝ r⁴). A cell sums them over the quadrature nodes of its moments,
with the number scaled so that the droplets hold the conserved fog liquid
ρY_L (the moments of fog-front cells can drift far from it). With
`[radiation]` the droplets' absorption κ_p = Σ π r² Q_abs n is added to
every grey gas (grey, WSGG, FSCK and SLW tables), their scattering
coefficient σ_p = Σ π r² Q_sca n scatters the Monte Carlo bundles after
the Henyey-Greenstein phase function with the cell's asymmetry factor,
and `result.json` gets `radiation.fog` (`model`, `scattering`,
`absorption_max`, `scattering_max`, `asymmetry_mean`, `emitted`).
The droplets scatter on the CPU threads and on a GPU alike (`[radiation] device`, GPU plan G5).

| Key | Meaning |
|---|---|
| `model` | `mie` (default) or `geometric` (Q_abs = 1, no scattering, visible Q_ext = 2: large droplets) |
| `table` | a Mie table of the tool `radiation.mie` (JSON, format `foehncraft-mie-table-1`, relative to the case); default the built-in table of water; not with `geometric` |
| `radiation` | the droplets take part in `[radiation]` (default `true`; `false`: a transparent fog, for a reference run) |
| `scattering` | the droplets scatter in the radiation (default `true`; `false`: absorption only) |
| `clear_visibility` | visibility of fog-free gas, the cap of `fog_visibility` (m, > 0, default 10⁵) |

FOG001 refuses a table with the geometric model, a table that cannot be
read and a visibility ≤ 0. Not yet: spectral particle properties per grey
gas or band, the Mie phase function, the parcels of `[spray]` in the
radiation.

**Handover to parcels** (fog track C3, D400). With `fog.handover_radius`
the fog is the Eulerian part of a hybrid: after each cell's fog step,
every quadrature node whose radius exceeds the threshold leaves the fog
whole (its radius clamped to the largest fog radius of 50 µm; a node with
less liquid than 10⁻¹² of the gas mass is numerical dust of a nearly empty
cell and stays in the fog). Its moments leave the transported set, its liquid leaves the gas as
a mass sink of `H2O(L)` at the gas's own state (continuity, the species
with the concentration by the mass removed, and the mixture's h-form at
the liquid's sensible enthalpy, so the gas temperature is not disturbed),
and one parcel per cell and node is born at the cell centre with the gas
velocity and the temperature at the end of the fog step, holding the
node's droplets (the diameter from the mass and `[spray.liquid] density`,
so the parcel carries exactly the liquid the gas gave up). The parcels are
born when the step is taken (a rejected step makes none) and evaporate,
grow and move as any spray parcel from the next step on. Their
identities use the reserved injector slot 65535 and a running number, so
two runs give the same parcels. The ledger books the pair `fog to
parcels` for the mass (2806, gas sink against `from the fog` of the
parcel mass) and for the enthalpy in the parcels' reference m c_l T (2807,
against the parcel enthalpy); the gas's own enthalpy of the liquid, m
h_s,l(T), differs from it by the row `fog to parcels enthalpy` (the change
of reference, like `spray vapour enthalpy`), and the `gas + liquid` first
law moves the exchange inside. The momentum the liquid had in the gas is
booked on the parcel side only (`from the fog`): the gas momentum
equation keeps no sink for it. Needs a `[spray]` with water whose vapour
is the fog's (`[spray.liquid] vapour = "H2O"`), evaporation on,
`[spray.coupling] mode = "two-way"`, no `[spray.steady]`, and `[energy]
mixture_enthalpy` on; injectors are not needed (FOG001). `fog.csv` gains
`handover_kg_s`, `handover_parcels` and `water_kg` (vapour plus fog
liquid in the gas at the start of the step). One parcel per cell and node
and step: a fine mesh with a low threshold makes many parcels.
A closed domain cannot give up the mass: with a constant density the sink
goes into the continuity defect, and a closed volume (`thermodynamic_pressure
= "closed-volume"`) holds its mass fixed; give a handover case an opening.

<a id="fog-drift"></a>
**Merging, settling and deposition** (fog track C8, D513, [recipe 504](../recipes/fog.md#fog-drift)).
Without these tables the droplets go where the gas goes and keep their
number. With them each time step first moves the droplets against the gas,
then lets them merge, then takes the fog step above. Each quadrature node
is one droplet size and moves at its own speed.

- **Merging**, `[fog.coagulation]`. Smoluchowski's equation in the moments
  of the volume: every pair of nodes meets at the rate β n_i n_j and gives
  one droplet with the volume of both, so the liquid stays exactly and the
  number falls. β is the sum of the Brownian kernel of Fuchs (1964), from
  the free-molecular to the continuum regime; the turbulent kernel of Saffman
  and Turner (1956) with the dissipation ε of the RANS model; and the
  gravitational one, the difference of the fall speeds with Long's (1974)
  collision efficiency. The step is split so that a sub-step loses at most
  10 % of the droplets.
- **Settling**, `[fog.drift] settling`. A droplet falls at Stokes' speed with
  Cunningham's slip and the drag correction of Schiller and Naumann. The
  fall is carried from cell to cell by first-order upwind; the gas it
  pushes aside flows back, so the mass of a cell stays, and both take their
  enthalpy along. What reaches a wall stays there.
- **Deposition from turbulence**, `[fog.drift] deposition = "wood"`. The
  eddies throw droplets through the wall layer. Their deposition velocity
  is Wood's (1981) fit to the measurements on smooth pipe walls, V⁺ =
  0.057 Sc^(−2/3) + 4.5·10⁻⁴ τ⁺² and at most 0.13, with the friction velocity of
  the wall function and the relaxation time τ⁺ of the droplet. The fit is
  over the mean concentration of the pipe; the resistance between the
  first cell and the pipe's mean, Sc_t (20 − u⁺), is taken off. On an
  inclined or horizontal wall the fall is added (Lai and Nazaroff's form).
  `"settling"` keeps the fall alone, `"none"` lets no droplet touch a wall.

The liquid on the walls leaves the gas: the continuity, the species, the
moments and the enthalpy each lose it (ledger rows `fog deposition` and
`fog deposition enthalpy`), and a closed volume grows lighter by it.
Condensed species diffuse with a Schmidt number of 1.5·10⁴ unless
`[species]` names another, like the moments: a droplet does not diffuse as
a gas does.

`fog.csv` gains `merged_s` (droplets lost by merging per second),
`deposited_kg_s`, `deposited_s` and `limited_cells`; `fog_deposition.csv`
holds per wall the area, the liquid and the droplets since the start of
the run and the rate at its end. Cell fields: `fog_merging_rate`
(1/(m³ s)), `fog_fall_speed` (m/s, over the liquid), and at the walls
`fog_deposition_rate` (kg/(m² s)) and `fog_deposited` (kg/m²).

A droplet size leaves a cell with at most 90 % of its content per step (25 %
with BDF2); FOG003 warns when that cuts the drift. Take a time step in
which the droplets fall less than a cell, and `scheme = "bdf1"`.

Not yet: impaction in bends and on obstacles (the droplets have no inertia
of their own away from the walls), thermophoresis, rough walls, merging of
fog droplets with the parcels of a spray, turbulent merging and deposition
without a RANS model (LES, laminar shear), settling through an open
boundary. The drift does not run in the all-speed form, on several ranks or on
a deforming mesh. Use wall functions (y⁺ of 30 or more): on a mesh that
resolves the wall layer the turbulent deposition comes out too low. The
deposited totals start at zero again after a restart.

<a id="fog-compressible"></a>
**Compressible fog and wet steam** (fog track C10, [recipe 450](../recipes/fog.md#fog-compressible)).
`[fog]` runs in the all-speed form (`[energy] density = "compressible"`):
the fog step of a cell takes its local absolute pressure p_op + p for the
vapour pressure, the diffusivity and the mean free path, and the latent
heat goes into the total energy like the heat of a reaction. A mixture of
the vapour and the fog liquid alone (`names = ["H2O(L)", "H2O"]`) is a pure
vapour: the vapour pressure is the pressure, and the supersaturated excess
is the liquid whose latent heat lifts the gas to the saturation
temperature of the pressure, c_p (T_s(p) − T)/L. The derived field
`humidity` takes the local pressure as well.

At the supersaturations of a nozzle (S of 3 to 10, 30 to 40 K below the
saturation temperature) Mason's linearisation of the droplet temperature
grows the droplets too fast. `growth = "droplet-temperature"` (the default
there) solves it per droplet. In a pure vapour the droplet sits at the
saturation temperature of the vapour pressure over its curved surface,
p_sat(T_d) e^(a/r) = p_v, and grows by conduction, ρ_l L dr/dt = k (T_d −
T)/(r (1 + 3.18 Kn)) with Gyarmathy's Kn = l̄/(2r), l̄ = 1.5 μ √(R T)/p
(Young 1982). With a carrier gas the mass flux has Stefan flow, ρ_l dr/dt =
f(Kn) D p M_v/(R T̄ r) ln((p − p_vs)/(p − p_v)), balanced against the
conduction of its heat (Fuchs–Sutugin for both; T_d by the Illinois
method). In a pure vapour the rate takes the non-isothermal correction of
Kantrowitz, J/(1 + φ) with φ = 2(γ − 1)/(γ + 1) (L/(R_v T))(L/(R_v T) − ½),
about 60 for steam near 330 K; `non_isothermal` switches it. Steam is an
ideal gas of the species data (below 1 bar its compressibility factor
differs from 1 by under 1 %; a real-gas steam for turbine pressures is a
later stage). Not with `handover_radius` (the parcels do not run in the
all-speed form, CMP001).

<a id="chemistry"></a>
**Chemistry in the cells** (steam furnace stage SF2b, [recipe 298](../recipes/species.md#reacting-flow-cells)).
`[chemistry]` lets the species of `[species]` react: at the first outer
iteration of each time step every cell is integrated as a constant-pressure
reactor over the step, and the change of its mass fractions and its heat
release become sources of the species and energy equations (Lie
splitting). Needs `[species]` with exactly the species of the mechanism,
`[energy]` with `density = "variable"`, and either a `[time]` table and a
laminar flow, or a turbulence model with a turbulence–chemistry
interaction (stage SF3, [recipe 351](../recipes/species.md#turbulent-flames)),
steady or transient; a steady laminar case, a turbulence model without
`interaction` and sprays are refused (CHM003).

| Key | Meaning |
|---|---|
| `chemistry.mechanism` | a built-in mechanism (`gri30`, `westbrook-dryer-2`, `jones-lindstedt-4`; for the gas of solid fuels `westbrook-dryer-oxy`, `jones-lindstedt-oxy`, `westbrook-dryer-oxy-h2` and our fit `fuel-gas-gri-refit`, gallery 406e and 406u; and from stage H0 the Lund model: `konnov-h2` for hydrogen, 11 species, and `konnov-nh3` for ammonia and its blends with hydrogen, 35 species with pressure-dependent PLOG rates) or a YAML mechanism file relative to the case file (D103) |
| `chemistry.min_temperature` | cells colder than this (K) do not react (default 0: every cell) |
| `chemistry.integrator.rtol`, `.atol`, `.atol_temperature`, `.max_steps` | the stiff integrator in every cell (defaults 10⁻⁶, 10⁻¹², 10⁻⁶ K, 100 000); CHM002 when a cell does not reach the end of the step |
| `chemistry.flame_speed.fuel`, `.inlet` | report the burning velocity S_c = −ṁ_F/(ρ_u (Y_F,u − Y_F,b) A) of a premixed flame from the fuel the reactions consume (the consumption speed); ρ_u, Y_F,u and A of the inlet, Y_F,b the fuel left in the gas that leaves through the outflow boundaries at the end (hydrogen near stoichiometry leaves about 9 %, stage H0) |
| `chemistry.flame_speed.average_from` | average over the part of the run after this fraction of the end time (default 0.5) |
| `chemistry.flame_speed.range` | `[low, high]` (m/s): the run fails when the mean is outside, as a `[verification]` band |
| `chemistry.interaction` | `"laminar"` (default: the cell's own rates), `"edc"` (eddy dissipation concept: the fine structures integrated over their residence time τ*, mean rate ρ κ (Y* − Y)) or `"edm"` (eddy dissipation model: each reaction at the mixing rate A ε/k, capped by its Arrhenius rate); `edc` and `edm` need a turbulence model (SF3, D349); `"table"` (stage H2: a flamelet table, laminar or with a turbulence model; the flow transports Z and C, the table gives temperature, species, density and the source of C); `"pasr"` (stage H3, D361: the partially stirred reactor, a fraction κ = τ_c/(τ_c + τ_mix) of each cell reacts, τ_mix = C_mix k/ε, the reactor runs from the mean state over the residence time τ* and the mean rate is ρ κ (Y* − Y)/τ*; needs a turbulence model); `"flame-speed"` (relief valve stage RV4: a premixed hydrogen deflagration on cells far coarser than the flame, the one step H2 + ½ O2 → H2O at the rate ρ_u S \|∇c\| (Y_F,u − Y_F,b) of its burning speed S, laminar or with a turbulence model, transient only; needs `[chemistry.deflagration]` and the species H2, O2, H2O, e.g. the mechanism `hydrogen-global-1`) |
| `chemistry.deflagration.laminar_speed` | `interaction = "flame-speed"`: the laminar burning speed S_L,0 of the fresh mixture (m/s) at `fresh_temperature` (default the fluid's) and `fresh_pressure` (default the number of `[initial] pressure`, else the operating pressure). S_L = S_L,0 (T_u/T_0)^α (1 + β ln(p/p_0)) with the fresh gas compressed adiabatically, T_u = T_0 (p/p_0)^((γ−1)/γ); `temperature_exponent` α (default 1.54), `pressure_exponent` β (default 0.43; Iijima & Takeno 1986, hydrogen-air), `fresh_gamma` γ (default 1.4) |
| `chemistry.deflagration.leading_point` | Ξ_lp ≥ 1, the factor by which lean hydrogen burns faster than its flat flame (thermodiffusive cells; default 1) |
| `chemistry.deflagration.wrinkling` | `{ ignition = [x, y, z], radius = R_0, exponent = β, max_wrinkling }`: the Darrieus–Landau wrinkling of a flame that grows from the ignition point, Ξ_DL = (r/R_0)^β between 1 and `max_wrinkling` (defaults R_0 = 1 m, β = 1/3, 3) |
| `chemistry.deflagration.a`, `fresh_diffusivity` | with a turbulence model: S_T = A u'^¾ (Ξ_lp S_L)^½ α_u^−¼ l_t^¼ of Zimont (A = 0.52, α_u default 3·10⁻⁵ m²/s); the burning speed is the larger of S_T and Ξ_lp Ξ_DL S_L. Fields `burning_speed`, `reaction_progress` |
| `chemistry.edc.version` | `"2005"` (default: γ* = γ_λ², Magnussen 2005) or `"1981"` (γ* = γ_λ³) |
| `chemistry.edc.c_gamma`, `.c_tau` | the constants of γ_λ = C_γ (ν ε/k²)^¼ and τ* = C_τ (ν/ε)^½ (defaults 2.1377 and 0.4083) |
| `chemistry.edc.constants` | `"standard"` (default: C_γ and C_τ as given) or `"local"` (stage H3, D361: C_τ = min(c₁/√(Da (Re_t + 1)), 2.1377) and C_γ = c₂ √(Da (Re_t + 1)) within [0.4082, 5] in each cell, with Re_t = k²/(ν ε) and Da = (ν/ε)^½/τ_c within [10⁻¹⁰, 10]: the closed form of the Sandia Fuego theory manual of the local constants of Parente et al. 2016) |
| `chemistry.edc.c1`, `.c2` | the constants of the local C_τ and C_γ (defaults 0.05774 and 0.5) |
| `chemistry.pasr.c_mix` | the mixing constant of τ_mix = C_mix k/ε (default 0.5 = 1/C_d of the algebraic scalar variance; Ferrarotti et al. 2018 found 0.5 to 0.7 best) |
| `chemistry.pasr.residence` | the residence time τ* of the reacting part: `"shorter"` (default: τ* = min(τ_c, τ_mix), rate ρ κ (Y* − Y)/τ*; where the chemistry is fast it goes to the mixing rate ρ (Y* − Y)/τ_mix) or `"mixing"` (τ* = τ_mix in every cell, Li, Cuoci & Parente 2018; the same where τ_c ≥ τ_mix, but where the chemistry is fast κ lowers the rate once more, and the DLR H3 jet flame died with it) |
| `chemistry.pasr.species` | the species whose rates give the chemical time τ_c = max Y_i/\|dY_i/dt\| of a cell, the slowest of them (default: every species with Y ≥ 10⁻³ in the cell); also used by the local EDC constants. Fields `chemical_time`, and with PaSR `reacting_fraction`, `mixing_time` and `residence_time` |
| `chemistry.edc.max_fine_fraction` | the guard on γ* (default 0.75, below 1); cells held at it are counted in the log and `chemistry.csv` |
| `chemistry.edm.a`, `.b` | the constants of the eddy dissipation model (defaults 4.0 and 0.5) |
| `chemistry.edm.kinetic_limit` | cap every reaction at its Arrhenius rate (default true; a reaction and its exact reverse are then capped as a pair, their net rate by the mixing rate); the mechanism must have reactions in one direction only (CHM001 otherwise) |
| `chemistry.update_every` | steady runs: renew the reaction sources every N outer iterations (default 1) |
| `chemistry.relaxation` | steady runs: relax the rate and its implicit part between renewals, in (0, 1] (default 1); with `interaction = "table"` the held temperatures and the species move by this fraction towards the table's per iteration |
| `chemistry.splitting` | laminar flames: `"lie"` (default: each cell's reactor alone over the step, its change the source of the flow; first order in the step) or `"balanced"` (the reactor also carries the transport rate of the cell as a constant forcing c, first that of the last step, c = (z^n − z^{n−1})/Δt − S, then in a second pass that of the step itself (`passes`), and the flow takes the reactor's change less c Δt, so a steady flame balances transport and reaction exactly, whatever the step; the forced reactor starts from the mass fractions as the flow holds them, and one that fails or ends with a mass fraction below −10⁻⁶ takes the reactor alone in that pass; CPU threads, laminar flames and the low-Mach density only, CHM003 otherwise; the first step of a new run takes c = 0 in its first pass, the first after a restart c = −R(z^n)) |
| `chemistry.passes` | balanced splitting: the reactor passes of a time step, 1 to 3 (default 2). The first pass carries the transport rate of the step before. A second pass, before the second outer iteration, starts again from the states at the start of the step and carries the transport of this step; a front that moves across the mesh needs it (a lean hydrogen flame whose front moves at 0.15 m/s with 40 µs steps burns 4.7 % slow where it recedes and 4.2 % fast where it advances with one pass, 0.6 % with two; a third brings nothing more). Each pass costs the chemistry of a step once more, and a step takes at least as many outer iterations as passes. CHM001 with another splitting or outside 1 to 3 |
| `chemistry.table` | `interaction = "table"`: the header file of the flamelet table (`table.json` of `foehn chemistry table`), relative to the case file; `[species] names` must be the table's species |
| `chemistry.mixture_fraction`, `.progress` | `interaction = "table"`: the `[scalars]` entries that carry Z and C (defaults `mixture_fraction`, `progress`); their diffusivities come from the table (λ/c_p for Z, ρD_C for C), with a turbulence model plus μ_t over their `turbulent_prandtl`; the segregations follow from the algebraic balance of the variances ([recipe hydrogen-flamelet-tables-h2](../recipes/species.md#hydrogen-flamelet-tables-h2)) |
| `chemistry.transported` | `interaction = "table"` (stage H4): a species too slow to follow the flamelets, carried by a `[scalars]` entry of its own, `{ NO = "nitric_oxide" }`; the table must hold its production and destruction (`[table] transported_species`). The scalar's source is the table's production plus its destruction scaled by the ratio of the carried to the table's mass fraction, S = ω̃⁺/ρ̄ + (ω̃⁻/ρ̄) Y/Ỹ_table (Ihme & Pitsch 2008; the destruction implicit in Y), its diffusivity that of Z; its rows store ρY like those of Z and C. The field of the scalar is the carried mass fraction, `Y_<species>` the table's |
| `chemistry.enthalpy_deficit` | `interaction = "table"` with a table that has heat-loss levels (`[table] heat_loss`, stage F1): the `[scalars]` entry that carries the enthalpy deficit ψ (J/kg, ≤ 0), the heat a unit of mass has given to the walls. Its source is the heat the walls of the energy equation take from each wall cell (the wall's boundary coefficients at the held temperature, linearised in ψ through dT/dψ = 1/c_p), its diffusivity λ/c_p; inlets give it 0. The cells read the table at the level η whose enthalpy lies ψ below the adiabatic one (exact: h is linear in η between the levels); past the last level the table is held there, and the log counts those cells. Field `heat_loss_level`; the chemistry line of the log gives the walls' heat and the range of levels. Without it a table with levels is read at η = 0, the same as a table without levels, bit for bit. CHM001 for a scalar that is Z, C or a transported species, or a table without levels |
| `chemistry.karlovitz` | `interaction = "table"` with a premixed table that has a stretch axis (`[table] karlovitz`, stage H5): the Karlovitz number Ka = a δ_L/S_L the cells read it at. A number reads the whole flow at one stretch (a fixed-strain manifold); `"turbulent"` gives each cell the stretch of its turbulence by the intermittent turbulent net flame stretch model (ITNFS, Meneveau & Poinsot 1991), K_t = Γ_K ε/k, over S_L/δ_L of the unstretched flamelet at its mixture fraction; eddies smaller than about 0.4 δ_L do not strain the flame. Default Ka = 0 (the unstretched flamelets). The field `karlovitz` shows it. CHM001 without a stretch axis, with a diffusion table, or `"turbulent"` without a turbulence model |
| `chemistry.progress_source` | `interaction = "table"`, premixed table and a turbulence model (stage H5): the source of the progress variable C. `"table"` (default) reads the flamelets' source; `"flame-speed"` takes the turbulent flame speed closure of Zimont (2000), ω̇_C = ρ_u S_T \|∇c̃\| (C_b − C_u), with c̃ the progress normalised between its fresh and burnt bounds at the cell's Z and ρ_u the density of the fresh mixture there. The heat of the closure is that of the flamelets' formation enthalpies per unit of C. The field `turbulent_flame_speed` shows S_T. CHM001 with a diffusion table or without a turbulence model |
| `chemistry.turbulent_flame_speed.a`, `.laminar_speed` | `progress_source = "flame-speed"`: S_T = A u'^¾ S_L^½ α_u^−¼ l_t^¼ with u' = (2k/3)^½, l_t = 0.37 u'³/ε and α_u = λ/(ρ c_p) of the fresh mixture; `a` (default 0.52, Zimont 2000) and the laminar speed: `"unstretched"` (default, S_L of the unstretched flamelet at the cell's Z) or `"leading-point"` (the largest consumption speed of the stretched flamelets at that Z, S_L,max, Lipatnikov & Chomiak 2005; needs a stretch axis): a lean hydrogen flame burns faster when stretched, which S_L alone misses ([recipe hydrogen-lean-premixed-h5](../recipes/species.md#hydrogen-lean-premixed-h5)) |

With `[run] backend = "cuda"` the cells are integrated on the GPU (PTX
entry `chemistry_react`, the same body as the CPU threads). The log has a
line per run with the flame speed; `chemistry.csv` has per step (per
renewal in a steady run) the heat release, the net production of every
species, the integrator steps and, with `edc`, the failed cells (CHM004),
the cells at the γ* guard and the range of τ*. With `interaction`, the
fields have `heat_release_rate` (W/m³) and, with `edc`,
`fine_structure_fraction` γ* and `fine_structure_time` τ* (s).

**Interfaces** (conjugate cases, stage 7d2, [recipe 160](../recipes/energy.md#cht-contact)).
`[interfaces.<name>]` puts a resistance into the faces between two regions:

| Key | Meaning |
|---|---|
| `interfaces.<name>.regions` | the two regions: solid regions, a fluid region of `[regions]`, or `fluid` (every fluid cell); not two fluids (CHT004) |
| `interfaces.<name>.contact_resistance` | R″_c (m² K/W, ≥ 0) |
| `interfaces.<name>.thin_wall` | `{ thickness, conductivity }` or `{ thickness, material }`: the resistance t/k of a wall that is not meshed (no heat capacity) |
| `interfaces.<name>.phase_change` | `{ pore_radius, accommodation, saturation_point, latent_heat, surface_tension, pressure_relaxation, mass_relaxation, initial_temperature, saturation_temperature }`, all optional: the surface between a liquid-filled porous region (named first in `regions`) and a vapour region evaporates and condenses at the saturation temperature of the local vapour pressure (heat pipes, D401; [recipe](../recipes/energy.md#heat-pipe)) |

**Region heat sources.** `[[energy.sources]]` with `region` (a solid or
fluid region, or `fluid`) and one of `power` (W over the region, spread by
volume; a number or an expression of t) and `power_density` (W/m³, a
number or an expression of x, y, z, t), added to `[energy] source`
(ENE008).

<a id="volume-sources"></a>
**Volume sources** (step 35, BFB-4a; [gallery 406h](../gallery/energy.md#volume-sources),
[recipe 406h](../recipes/energy.md#volume-sources)). Each `[[sources]]`
table puts mass, species, scalars, heat and momentum into a set of cells
of the fluid; every part is a `volume sources` row of the ledger and of
the first law, and `result.json` `sources` reports each source.

| Key | Meaning |
|---|---|
| `name` | unique name (SRC001) |
| `zone`, `box` | the cells: a zone of the mesh, the cells whose centroid lies in `box = { lower, upper }`, or both; no cell: SRC004 |
| `profile` | weight per cell besides its volume, a number or an expression of x, y, z, ≥ 0 (default 1) |
| `mass` | kg/s over the cells, a number or an expression of t; negative takes gas out at the state of its cells |
| `temperature` | K, the temperature of the mass put in: it brings h_s(T, Y) (needed with `[energy]`) |
| `composition` | `mass_fractions` or `mole_fractions` of the mass put in (needed with `[species]`; numbers) |
| `velocity` | m/s, the velocity of the mass put in (default at rest) |
| `scalars` | `{ name = value }`, the passive scalars of the mass put in (default 0) |
| `power` | W over the cells, a number or an expression of t |
| `conductance`, `ambient` | a heat exchange G (T_amb − T), G in W/K over the cells, implicit |
| `force` | N over the cells |
| `drag` | a linear drag −β u, β in kg/s over the cells, implicit |

Mass taken out must not have `temperature`, `composition`, `velocity` or
`scalars`; a table with nothing to put in is refused (SRC002). Refused
with ranks, regions, VOF, two-fluid, the all-speed form, the coupled
algorithm and a moving mesh (SRC003).

Regions with different viscosities give a viscosity per face, the harmonic
mean across a zone boundary.

# Passive scalars (D51, D116)

Stage 6 part 6a ([gallery 63](../gallery/scalars.md#passive-scalars),
[recipe 63](../recipes/scalars.md#passive-scalars)). Each
`[scalars.<name>]` table adds the equation
ρ ∂φ/∂t + ∇·(ṁ φ) − φ ∇·ṁ − ∇·(ρΓ ∇φ) = ρ S with the current mass fluxes;
the bounded form (the term −φ ∇·ṁ) keeps the upwind operator an M-matrix
while continuity is not converged.

| Key | Default | Meaning |
|---|---|---|
| `scalars.<name>.diffusivity` | required | Γ (m²/s), a number or an expression of x, y, z (per face) |
| `scalars.<name>.initial` | 0 | start value, a number or an expression of x, y, z |
| `scalars.<name>.source` | 0 | source per unit mass S, expression of x, y, z and t; explicit |
| `scalars.<name>.bounds` | none | [lower, upper]: the bounded BDF2 (D28 (1)) and the extremes against them in the log |
| `scalars.<name>.exact` | none | exact solution: L2 and largest error, observed order of a sweep |
| `boundary.<boundary>.scalar.<name>.value` | per kind | fixed value at inlets and walls (x, y, z, t) |
| `boundary.<boundary>.scalar.<name>.flux` | per kind | diffusive flux Γ ∂φ/∂n into the fluid at walls, slip walls, symmetry planes and wedges (x, y, z, t) |
| `boundary.<boundary>.scalar.<name>.periodic` | `"periodic"` | on one boundary of a periodic pair: `"periodic"` (unchanged across the pair) or `"heat-flux"` (the jump Δ = Q/ṁ of D109 (1): Q = ρ times the flux and source integrals, ṁ the mass flow through the pair; refused with fixed values on walls or inlets) |
| `boundary.<boundary>.scalar.<name>.bulk` | 0 | `"heat-flux"`: the bulk (mixing-cup) value on this boundary, the level of a steady run |
| `solver.scalar.scheme` | `linear-upwind` | `upwind`, `linear-upwind`, `central` (bounded, with `central_blending` and `central_bounding`) |
| `solver.scalar.limiter`, `limiter_k` | `venkatakrishnan`, 5 | limiter of the scalar gradients: `none`, `venkatakrishnan`, `venkatakrishnan-wang`, `barth-jespersen` (faces), `mlp` (vertices, D237, [recipe 211](../recipes/scalars.md#mlp-limiter)); the same keys in `[solver.energy]` |
| `solver.scalar.limiter_function` | `r3` | `mlp`: `r3`, `r4`, `r5` (Nishikawa), `barth-jespersen`, `venkatakrishnan` |
| `solver.scalar.limiter_epsilon` | 0.01 | `mlp`: c of the threshold ε = c (φ_max − φ_min), in the units of the field; 0 is strictly bounded |
| `solver.scalar.limiter_epsilon_scaling` | `domain` | `mlp`: `domain` (one ε) or `cell` (ε √(V_c/V_domain), shrinks with the mesh) |
| `solver.scalar.limiter_relaxation` | 0.5 | `mlp`: β of ψ ← ψ + β (ψ_new − ψ) between outer iterations |
| `solver.scalar.bounded` | false | linear-upwind face value clipped to the interval of its two cells |
| `solver.scalar.relaxation` | 0.9 steady, 1 transient | under-relaxation |
| `solver.scalar.tolerance`, `max_iter` | 1e-3 steady, 1e-8 transient; 50 | relative tolerance and iterations of each BiCGStab solve |
| `solver.scalar.sweeps` | 1 | solves per outer iteration, each with new deferred corrections |
| `verification.scalar_order` | none | accepted observed order of the scalar errors (mesh sweep) or of the differences of successive solutions (time-step sweep) |
| `verification.scalar_max_error` | none | largest accepted L2 error on the finest mesh |
| `verification.scalar_range` | none | [lower, upper]: every scalar (and the temperature) within it on every mesh |

The defaults per boundary kind: zero flux on walls, slip walls, symmetry
planes and wedges; the value 0 at inlets; zero gradient at outlets.
Periodic boundaries carry the scalar across the pair, plainly or with
the heat-flux jump. Scalar names may not be
those of output fields, derived fields or the expression language
(`T`, `k`, `omega`, `Y`, ... are reserved for the energy equation, the
turbulence models and the species). Errors in these tables are `SCAL001`.

# Turbulence (D129–D139)

Stage 6 part 6b ([gallery 68](../gallery/turbulence.md#sst),
[recipe 68](../recipes/turbulence.md#sst)): the k-ω SST model of Menter,
Kuntz & Langtry (2003) with its production limiter, the wall treatments
`low-re` (integration to the wall, y⁺ ≲ 1) and `automatic` (any y⁺),
rough walls after Aupoix (2015). Part 6c
([gallery 71](../gallery/turbulence.md#k-epsilon),
[recipe 71](../recipes/turbulence.md#k-epsilon)): the standard and
realizable k-ε models with the wall functions `scalable`, `standard` and
`compound`, rough walls after Cebeci & Bradshaw (1977). Part 6d
([gallery 73](../gallery/turbulence.md#zeta-f),
[recipe 73](../recipes/turbulence.md#zeta-f)): the k-ε-ζ-f model of
Hanjalić, Popovac & Hadžiabdić (2004) with the treatments `compound` and
`low-re`, its elliptic f equation and the multigrid of the turbulence
equations. Part 6d2 ([gallery 74](../gallery/turbulence.md#zeta-f0),
[recipe 74](../recipes/turbulence.md#zeta-f0)): the k-ε-ζ-f₀ model of
Popovac (2023) with his compound treatment of 2023, robust from y⁺ 0.3
to 30. Part 6e ([gallery 88](../gallery/turbulence.md#elliptic-blending),
[recipe 88](../recipes/turbulence.md#elliptic-blending)): the
elliptic-blending k-ε of Billard & Laurence (2012) with the treatments
`compound` and `low-re`. Specification:
[stage 6](../requirements/stage6-turbulence.md).

| Key | Default | Meaning |
|---|---|---|
| `turbulence.model` | `"laminar"` | `"k-omega-sst"`, `"k-epsilon"` (Launder & Spalding 1974), `"realizable-k-epsilon"` (Shih et al. 1995), `"k-epsilon-zeta-f"` (Hanjalić, Popovac & Hadžiabdić 2004), `"k-epsilon-zeta-f0"` (Popovac 2023, with the deviations of specification 3.3.1), `"elliptic-blending-k-epsilon"` (Billard & Laurence 2012, the BL-v²/k model: k, ε, φ = v²/k and the blending parameter α) |
| `turbulence.wall_treatment` | SST `"automatic"`, k-ε `"scalable"` | SST: `"automatic"` (Menter, Kuntz & Langtry 2003: blended viscous and log-law u_τ, ω and production in the first cell) or `"low-re"` (k = 0 and ω_w = 60ν/(β₁ d₁²) on the wall face, d₁ the wall-cell height). k-ε family: `"scalable"` (log law at max(y*, 11.06), any y⁺, accurate from y⁺ 30), `"standard"` (log law, 30 ≤ y⁺ ≤ 300), `"compound"` (blended profile of Popovac & Hanjalić; with the high-Re k-ε claimed from y⁺ 30 like the wall functions). k-ε-ζ-f: `"compound"` (default: k and ζ by zero gradient, ε and P_k of the first cell and the wall value of f blended between the viscous sublayer and the log law) or `"low-re"` (k = ζ = 0, ε_w = 2νk₁/d₁², f_w = −2νζ₁/d₁²); also `"compound-2023"`. k-ε-ζ-f₀: `"compound-2023"` (default: the blend u⁺ = [y*^{−10/3} + u⁺_log^{−10/3}]^{−3/10} of Popovac 2023 with the non-equilibrium factor ψ from the convection and the pressure gradient, ε and P_k of the first cell from its slope; f₀,w = 0), `"compound"` or `"low-re"`. Elliptic-blending k-ε: `"compound"` (default, as for ζ-f, with ε_w = νk₁/d₁² in the blend and α_w = 0) or `"low-re"` (k = φ = α = 0, ε_w = νk₁/d₁²) |
| `turbulence.production_limiter` | SST `"menter"`, k-ε `"durbin"` | `"menter"` (SST: P̃ = min(ν_t S², 10 β* k ω); k-ε: min(P_k, 10ε)), `"kato-launder"` (ν_t S Ω), `"durbin"` (the realisability bound with `durbin_coefficient`), `"none"`; the realizable k-ε takes `"none"` only |
| `turbulence.k_sink` | `"wall"` | k-ε-ζ-f and k-ε-ζ-f₀: the sink of k; `"wall"`: max(k/T_K, 2νk/d²), ε at the wall (k ~ y², converges with the mesh) and k/T_K away from it (k stays positive in laminar regions); `"epsilon"`: −ε of the papers; `"kolmogorov"`: k/T_K, T_K = max(k/ε, C_T (ν/ε)^½), the ζ-f₀ default before #141 (specification 3.3.2, [gallery 141](../gallery/turbulence.md#k-sink)) |
| `turbulence.ambient.k`, `turbulence.ambient.omega` or `epsilon` | none | sustaining terms of Spalart & Rumsey (2007): destruction at these free-stream values is balanced, so k and ω (or ε) do not decay ahead of a body; SST takes `omega`, the k-ε family, ζ-f and the elliptic-blending k-ε `epsilon` |
| `turbulence.max_viscosity_ratio` | 1e5 | cap of ν_t/ν; capped cells are counted, and a cap that still acts at the end warns (TURB008); wind and plumes in the atmosphere need about 1e7 or more |
| `turbulence.smooth_limits` | false | smooth min and max in the model (specification 2.6, for the adjoint) |
| `turbulence.curvature_correction` | false | SST: the curvature and rotation correction of Spalart & Shur (1997) in the form of Smirnov & Menter (2009): the production of k and ω times f_r1 = max[0, min(f_rotation, 1.25)], from r* = S/Ω and r̃ with the material derivative of the strain rate (D170, specification 3.6); f_r1 = 1 in pure shear; sees system rotation from `[[mrf]]` zones and `flow.frame_rotation`; not with `[[sliding]]` yet; constants `c_r1`, `c_r2`, `c_r3` |
| `turbulence.qcr` | "none" | SST: the quadratic constitutive relation, an explicit non-linear stress in the momentum equations (D170, specification 3.6): `"qcr2000"` (Spalart 2000), −C_cr1 (O_ik τ_jk + O_jk τ_ik) with O = 2W/|∇u|; `"qcr2013"` (Mani, Babcock, Winkler & Spalart 2013) adds −C_cr2 μ_t √(2 S*:S*) δ_ij (in incompressible flow a pressure shift only); drives the secondary flow of non-circular ducts; constants `c_cr1`, `c_cr2` |
| `turbulence.wall_distance` | `"exact"` | `"exact"` (BVH, D48) or `"pde"` (Poisson distance, one solve at the start) |
| `turbulence.constants` | literature values | overrides by name: SST `beta_star`, `a1`, `kappa`, `gamma1`, `gamma2`, `beta1`, `beta2`, `sigma_k1`, `sigma_k2`, `sigma_omega1`, `sigma_omega2`, and `c_r1` (1), `c_r2` (2), `c_r3` (1) of the curvature correction, `c_cr1` (0.3), `c_cr2` (2.5) of the QCR; k-ε `c_mu`, `c_epsilon1`, `c_epsilon2` (realizable: C₂), `sigma_k`, `sigma_epsilon`, `a0` (realizable), `kappa`; ζ-f `c_mu`, `c_epsilon1`, `c_epsilon2`, `c_1`, `c_2`, `sigma_k`, `sigma_epsilon`, `sigma_zeta`, `c_t`, `c_l`, `c_eta`, `kappa`, `c_epsilon1_zeta` (C″ε1 = 0.012; ζ-f₀ 0.009), `c_epsilon1_power` (1: C_ε1 = C′ε1(1 + C″ε1/ζ); ½: C″ε1/√ζ, as printed for ζ-f₀), `a` (0.6, the realizability bound of T and L; ζ-f₀ 0.849); ζ-f₀ also `n_zeta` (N_ζ = 2); the elliptic-blending k-ε `c_mu` (0.22), `c_epsilon1` (1.44), `c_epsilon2` (1.83), `c_epsilon3` (2.3, the E term), `c_epsilon4` (0.4, the lower end of C*_ε2; 1.83 makes C*_ε2 constant), `c_1` (1.7), `c_2` (0.9), `sigma_k` (1), `sigma_epsilon` (1.5), `sigma_phi` (1), `c_t` (4), `c_l` (0.164), `c_eta` (75), `a` (0.6, the realizability bound of T in ν_t), `kappa`; a warning names each changed constant (TURB007) |
| `initial.k`, `initial.omega` or `initial.epsilon` | from the first inlet | start values, numbers or expressions of x, y, z; ω converts to ε = C_μ k ω and back |
| `initial.zeta` | 2/3 | start ζ = v²/k of k-ε-ζ-f and ζ-f₀, or φ = v²/k of the elliptic-blending k-ε, in (0, 2]; f starts at 0, α at 1 |
| `initial.turbulence_intensity`, `initial.viscosity_ratio` | 0.01, 1 | start values from the intensity of `initial.velocity` and ν_t/ν |
| `boundary.<inlet>.turbulence_intensity` | 0.05 | I, k = 1.5 (I U)² with U the inlet speed |
| `boundary.<inlet>.turbulence_length_scale` or `viscosity_ratio` | ν_t/ν = 10 | ω = √k/(β*^¼ ℓ) or ω = k/(ν · ratio) |
| `boundary.<inlet>.k`, `omega` or `epsilon` | none | k and ω or ε directly, numbers or expressions (ω and ε together: BC029) |
| `boundary.<inlet>.zeta` | 2/3 | ζ = v²/k at an inlet (k-ε-ζ-f, ζ-f₀; φ of the elliptic-blending k-ε; in (0, 2]; BC028 with another model) |
| `boundary.<wall>.roughness` | 0 | equivalent sand-grain roughness k_s (m); SST: the wall values of k and ω of Aupoix (2015); k-ε: the log-law shift ΔB of Cebeci & Bradshaw (1977); BC027 when k_s exceeds the first-cell height on more than a tenth of the wall |
| `boundary.<wall>.roughness_constant` | 0.5 | C_s of Cebeci & Bradshaw (k-ε family); 0.4 brings the fully rough friction factor of pipes to Colebrook's within 3 % |
| `solver.turbulence.scheme` | `"linear-upwind"` | convection of k and ω: `upwind`, `linear-upwind`, `central` (transient runs only, TURB006) |
| `solver.turbulence.limiter`, `limiter_k` | `venkatakrishnan`, 0 | limiter of the gradients of k and ω; the threshold is relative, ε = K (φ_max − φ_min) |
| `solver.turbulence.relaxation` | 0.8 steady, 1 transient; 0.98 with a pseudo-time step (`solver.pseudo_time.turbulence`), 0.995 with the `"reduction"` preconditioner | under-relaxation of k and ω, ε, ζ |
| `solver.turbulence.viscosity_relaxation` | 1 | relaxation of ν_t |
| `solver.turbulence.tolerance`, `max_iter` | 1e-2 steady, 1e-8 transient; 50 | relative tolerance and iterations of each BiCGStab solve |
| `solver.turbulence.preconditioner` | `"reduction"` for the k-ε family with `coupled`, else `"jacobi"` | preconditioner of the BiCGStab solves of k, ω or ε and ζ: `"jacobi"`; `"reduction"`, the reduction multigrid of D179 on each equation's matrix with the settings of `[solver.coupled.multigrid]`, kept while the matrix changes by at most `reuse` (D180); or `"amg"` (the aggregation multigrid of `[solver.pressure.amg]`, one hierarchy per equation, built from the symmetric part ½(A + Aᵀ) and rebuilt every `solver.amg_rebuild` iterations; not with a pseudo-time step) |
| `solver.turbulence.reuse` | 0.02 | `"reduction"`: a hierarchy is kept while Σ\|Δa\| / Σ\|a\| of its equation's matrix stays at most this value, and rebuilt when BiCGStab needs more than 8 iterations with it; 0 builds one for every solve |
| `solver.elliptic.preconditioner` | `"amg"` | the CG solve of the elliptic f equation of ζ-f (α of the elliptic-blending k-ε): `"amg"` (own hierarchy) or `"jacobi"` |
| `solver.elliptic.tolerance`, `max_iter` | 1e-2 steady, 1e-8 transient; 100 | relative tolerance and iterations of the f (α) solve |
| `solver.turbulence.destruction` | ω `"newton"`, ε `"picard"` | linearisation of the ω or ε destruction: `newton` (2βω in the diagonal) or `picard` |

The checks: TURB001 (the first-cell y⁺ does not suit the wall treatment
on more than a tenth of a wall: above 2 with `low-re`, or
above 300 with `automatic` (validated on the flat plate for y⁺ 0.24 to 85,
C_f within 2.6 %); below 30 with `scalable`, outside 30 … 300 with `standard`
and `compound` of the k-ε family; above 2 with `low-re` of ζ-f, ζ-f₀ and the elliptic-blending k-ε,
whose `compound` and `compound-2023` cover every y⁺), TURB002 (the floor of k or ω acted in the final tenth of the
solves), TURB003 and TURB009 (inlet turbulence out of the usual range, or
defaulted), TURB005 (no wall), TURB006 (a scheme the model does not allow),
TURB007 (changed constants), TURB008 (ν_t capped).
The log shows the first-cell y⁺ per wall, the largest ν_t/ν and the floor
counts; `run.jsonl` adds the rows `turbulence` and `turbulence_floors`.

<a id="les-numerics"></a>
**Numerics for large-eddy simulation** (step 37, LES0a, D487, D174). Keys for
transient runs whose numerical dissipation must stay below the subgrid
dissipation; all off by default, so no existing result changes
([gallery 479a](../gallery/les.md#les-numerics),
[recipe 479a](../recipes/les.md#les-numerics)).

| Key | Default | Meaning |
|---|---|---|
| `solver.momentum.kinetic_energy_preserving` | false | with `scheme = "central"`: the face value of convection is the arithmetic mean ½ (u_P + u_N), no gradient correction, no limiter, no bounding; the convective term is then skew-symmetric when the face fluxes are divergence free (CASE004 with another scheme). The share 1 − `central_blending` (per face with `blending`) is linear upwind. On a mesh with skewed faces (largest skewness above 0.01) `solver.remediation = "auto"` gives it the Gauss pressure gradient (a note in the log): the least-squares gradient lets the pressure do work on the cell velocities, which made a run on polyhedra from tetrahedra diverge (D174, [gallery 479i](../gallery/les.md#les-blend)) |
| `solver.rhie_chow` | `"step-independent"` | `"transient"`: the old-level term of D27 is dropped, so the pressure smoothing and the kinetic energy it dissipates scale with the time step; transient runs only (CASE004 in a steady run) |
| `solver.momentum.blending` | `"constant"` | with `scheme = "central"` (CASE004 otherwise): how the central fraction is spread over the interior faces (D174). `constant`: `central_blending` on every face (bitwise as before). `mesh-quality`: a linear-upwind share `blending_upwind` × r on faces of poor quality, r the larger of the ramps in skewness and non-orthogonality, fixed for the run. `wiggle`: the share `blending_upwind` × s where the velocity shows an odd–even pattern along the two cells of a face (s from 0 to 1, found anew in every momentum assembly). `mesh-quality-wiggle`: both. The log names the faces affected and the quality percentiles; the ledger's scheme part shows the dissipation the blend adds |
| `solver.momentum.blending_upwind` | 0.2 | the share of the central fraction that a face of the worst quality or a full wiggle turns into linear upwind, 0 to 1 |
| `solver.momentum.blending_skewness` | [0.2, 0.5] | `mesh-quality`: face skewness (D50) where the share starts and where it is full |
| `solver.momentum.blending_non_orthogonality` | [30, 60] | `mesh-quality`: angle (degrees) between the face normal and the line through the two cell centroids where the share starts and where it is full |
| `solver.momentum.wiggle_threshold` | 0.001 | `wiggle`: differences across a face below this fraction of the larger speed of its two cells are noise |

<a id="les-subgrid"></a>
**Large-eddy simulation: `[les]`** (step 37, LES1, D481). An equation-free
subgrid viscosity from the resolved velocity gradient and the filter width,
added to the face viscosity of the momentum rows every outer iteration;
transient laminar cases only, no regions, two-fluid model, all-speed form or
species yet (LES001); with `[vof]` see [below](#les-interface). Energy and passive scalars get a subgrid flux
ν_sgs/Pr_t with the `turbulent_prandtl` of the scalar (0.85 by default;
walls conduct molecularly). The subgrid viscosity is computed in the
device entries `sgs_cells` and `sgs_faces` (CPU and GPU). Several ranks
give the bits of one rank, also in the output (LES6,
[gallery 479k](../gallery/les.md#les-ranks)); periodic meshes run on one
rank ([gallery 479b](../gallery/les.md#les-subgrid),
[recipe 479b](../recipes/les.md#les-subgrid)).

| Key | Default | Meaning |
|---|---|---|
| `les.model` | `"sigma"` | `sigma` (Nicoud et al. 2011), `wale` (Nicoud & Ducros 1999), `vreman` (Vreman 2004), `amd` (Rozema et al. 2015), `smagorinsky` (ν = (C_s Δ)² \|S\|; not zero at walls: use it with `[les.dynamic]`), `k-equation` (one transport equation for the subgrid kinetic energy, [below](#les-interface)), or `none` (implicit LES: no model, the same fields and ledger rows) |
| `les.constant` | the published value | σ 1.35, WALE 0.325, Vreman 0.07, AMD 0.3, Smagorinsky 0.17, C_k of `k-equation` 0.094; > 0; not with `none`; with `[les.dynamic]` only the start of the Lagrangian averages |
| `les.filter_width` | `"cube-root"` | `cube-root` V^{1/3}, `max-extent` the largest face-normal distance δ_f = \|S_f\|/(d_f·n_f) of the cell (twice the centroid-to-face distance on a boundary), `face-distance` the area-weighted rms of the δ_f |

Output: cell fields `nu_sgs` (m²/s), `filter_width` (m) and
`sgs_viscosity_ratio` (ν_sgs/ν); the column `subgrid_dissipation` (W) of
`balance.csv` and `result.json`, the part of the viscous dissipation that the
subgrid viscosity makes.

<a id="les-interface"></a>
**One equation for the subgrid energy, and two fluids: `[les.k_equation]`
and `[les.interface]`** (step 38, LM3, D490, D491, D493).
`model = "k-equation"` solves (Yoshizawa & Horiuti 1985)

∂(ρk)/∂t + ∇·(ρuk) = ∇·((μ + ρν)∇k) + ρν 2S:S − ρ C_ε k^{3/2}/Δ + P,
ν = C_k Δ √k,

in every outer iteration, with k = 0 at walls. It works with one fluid and
with `[vof]`; P is the work of the interface terms below on the subgrid
motion.

`[les]` with `[vof]` works without `[les.interface]`: the subgrid stress takes
the density and the viscosity of the mixture of each face. The section adds
the terms that only an interface has, each behind its own switch. The ones
that are left out are named in the log and in `result.json` (LIM012)
([gallery 507](../gallery/les.md#les-vof), [recipe 507](../recipes/les.md#les-vof)).
Which of them to switch on, for cells two to six times too coarse:
[recipe 522](../recipes/les.md#les-vof-closures).

| Key | Default | Meaning |
|---|---|---|
| `les.k_equation.dissipation` | 1.048 | C_ε |
| `les.k_equation.initial` | in balance | k at the start (m²/s²); by default the value at which production and dissipation of the start field balance |
| `les.k_equation.inflow` | 0 | k of the fluid that comes in (m²/s²) |
| `les.interface.volume_fraction_flux` | `"none"` | the subgrid flux of α: `scale-similarity` (from the values of the cell and its neighbours) or `bimodal`, ½ α(1 − α) Δ (n·∇)u, two fluids on the two sides of a plane. Its face fluxes are limited (Zalesak 1979): α stays in [0, 1] and both volumes are conserved to round-off. They carry mass, and momentum with it. Not with `[energy]` |
| `les.interface.flux_constant` | 1 or 0.5 | its coefficient: 1 of the scale similarity, 0.5 of the bimodal model |
| `les.interface.surface_tension` | `"none"` | `scale-similarity`: the subgrid surface tension with means weighted by the interface area (Hasslberger et al. 2020), in balance with the pressure at the faces |
| `les.interface.tension_constant` | 1 | its coefficient |
| `les.interface.damping` | off | C of the factor 1 − exp(−(d/(C Δ))²) on ν_sgs, d the distance to the interface |
| `les.interface.damping_side` | both | the name of the phase in which the damping acts |
| `les.interface.central_blending` | as everywhere | the central fraction of the momentum convection at the interface, at most; with `scheme = "central"` |

Output: the cell fields `k_sgs` (m²/s²), `sgs_interface_damping` and
`cells_per_drop_diameter` (the diameter of the sphere with the curvature of
the interface, in filter widths: below about 4 a drop is not resolved),
`les_interface.csv`, and the column `subgrid_dissipation_interface` of
`balance.csv`. The restart file has `les_k` and `les_k_old`: a run continues
bitwise. Several ranks give the bits of one rank.

<a id="vof-gauge"></a>
**Water gauges and an inflow through a part of a side.** `[[vof.gauge]]`
(`name`, `point`) is a wire along gravity through a point: the length of it
that phase 1 covers (m) is the column `<name>_height` of `vof.csv`.
`[vof.inflow]` takes an expression of x, y and z in place of a number, as the
velocity of a `velocity-inlet` does.

```toml
[[vof.gauge]]
name = "h2"
point = [1.732, 0.5, 0.0]       # its height does not count

[vof.inflow]
xmin = "if((y/0.02)^2 + ((z - 0.045)/0.02)^2 < 1, 1, 0)"   # a round jet
```

<a id="les-dynamic"></a>
**The dynamic procedure: `[les.dynamic]`** (step 37, item 7). The
coefficient C of ν_sgs = C Δ² 𝒟(∇u) of the model (C = c² for σ, WALE and
Smagorinsky, c for Vreman and AMD) comes from the resolved field in every
outer iteration (Runge–Kutta: every stage): the Germano identity with
Lilly's least squares, C = ⟨L:M⟩/⟨M:M⟩ clipped to [0, `max_coefficient`].
The test filter is the volume mean over each cell and its face neighbours
(the periodic partners included); its width follows from the second
moment m of that stencil, Δ̂² = Δ² + 4m (Δ̂/Δ ≈ 2.1 on hexahedra). On
ranks every averaging gives the bits of one rank; the Lagrangian averages
are in the restart file (`les_dynamic_lm`, `les_dynamic_mm`), so a run
continues bitwise ([gallery 479o](../gallery/les.md#les-dynamic),
[recipe 479o](../recipes/les.md#les-dynamic)).

| Key | Default | Meaning |
|---|---|---|
| `les.dynamic.averaging` | `"lagrangian"` | `lagrangian`: along the path lines (Meneveau, Lund & Cabot 1996), the averages of the last step carried by one implicit upwind sweep and relaxed over T = θ Δ (I_LM I_MM)^{−1/8}; any mesh and flow; the first step starts from the static constant. `volume`: one C for the whole fluid (homogeneous turbulence). `planes`: one C per plane of cells that share their coordinates outside `homogeneous` (a channel). `local`: over the test-filter stencil of each cell |
| `les.dynamic.homogeneous` | — | with `planes` only: one or two of `"x"`, `"y"`, `"z"`, the directions averaged over (a channel along x with walls at y = const: `["x", "z"]`) |
| `les.dynamic.filter_ratio` | per cell from the stencil | a fixed Δ̂/Δ > 1 |
| `les.dynamic.max_coefficient` | none | the upper clip of C (> 0) |
| `les.dynamic.lagrangian_theta` | 1.5 | θ of the Lagrangian time scale (> 0) |

Output: the cell field `sgs_dynamic_coefficient` (C). LES001 refuses
`[les.dynamic]` with `model = "none"`, a `filter_ratio` not above 1, a
clip or θ not above 0, and `planes` without one or two homogeneous
directions.

<a id="les-wall-model"></a>
**Wall-modelled LES: `[les.wall_model]`** (step 37, LES5, D484). The wall
stress of the walls from the equilibrium wall model, U⁺(h⁺) = ∫ dy⁺/(1 +
κ y⁺ D), D = (1 − e^{−y⁺/A})², κ 0.41, A 17, with the velocity of the
exchange cell; it enters as the wall-face viscosity ρ u_τ² d_n/|u_t,P| of
the wall cell. On ranks (`rank_count`, LES6) every rank updates the
columns of all wall faces from the gathered cell values, so the result is
bitwise that of one rank ([gallery 479k](../gallery/les.md#les-ranks));
the `[run] ranks` check refuses it (LES001)
([gallery 479f](../gallery/les.md#les-wall-model),
[recipe 479f](../recipes/les.md#les-wall-model)).

| Key | Default | Meaning |
|---|---|---|
| `les.wall_model.boundaries` | every wall | the walls of the model |
| `les.wall_model.exchange_layer` | 3 | the cell layer of the exchange point along the wall normal (1 = the wall cell; the walk crosses the face opposite to the one it came through, on hex meshes) |
| `les.wall_model.time_filter` | 0 | the time scale T (s) of the exponential filter of the exchange velocity, ε = Δt/T, once per step; 0: none |
| `les.wall_model.tssc` | false | the total-shear-stress-conserved correction (after Liu, Xu & Huang 2024, in our form): ν_sgs of the cells up to the exchange layer set so that the time-averaged (ν + ν_sgs) dU/dy − ⟨u'v'⟩ runs linearly from the mean wall stress to the total stress of the cell above, held between 0 and κ⟨u_τ⟩y |
| `les.wall_model.tssc_average` | 100 Δt | the time scale (s) of the running averages of the correction |

The wall forces of `forces.csv` carry the modelled wall stress.

The energy equation and the passive scalars take their wall flux from the
same exchange point (the thermal wall model, D172/D173 on L41): with the
u_τ of the wall stress and the scalar's `wall_function` (`kader`,
`jayatilleke`, `integrated`, `integrated-van-driest`; `none` keeps the
molecular conductivity), q_w = ρ c_p u_τ (T_w − T_e)/T⁺(h⁺), h⁺ = h u_τ/ν.
It enters as the conductivity of the wall face, k_w = h_e d_n r,
r = (T_w − T_e)/(T_w − T_P) held within a factor 4 of the ratio
T⁺(h⁺)/T⁺(y⁺_P) of the equilibrium profile, so `heat.csv`, the wall values
and the energy ledger carry the modelled flux; a heat-flux wall keeps its
flux and gets the wall temperature of the equilibrium profile
([gallery 479j](../gallery/les.md#les-thermal-wall),
[recipe 479j](../recipes/les.md#les-thermal-wall)). For high Pr use
`wall_function = "integrated"` with `turbulent_prandtl_model =
"kays-crawford-hp"` (both keys of `[energy]` or `[scalars.<name>]`).

<a id="les-hybrid"></a>
**Hybrid RANS-LES: `[turbulence.hybrid]`** (step 37, LES3, D482). An option
of k-ω SST: SST near walls, LES away from them; the destruction of k is
multiplied by l_RANS/l_hybrid, with l_RANS = √k/(β*ω) and l_hybrid the
model's blend of l_RANS and C_DES Δ; transient
cases only (LES001; another turbulence model: CASE_INCONSISTENT); on ranks
bitwise one rank (LES6)
([gallery 479d](../gallery/les.md#les-hybrid),
[recipe 479d](../recipes/les.md#les-hybrid)).

| Key | Default | Meaning |
|---|---|---|
| `turbulence.hybrid.model` | `"ddes"` | `ddes`: SST-DDES (Gritskevich, Garbaruk, Schütze & Menter 2012; C_d1 20, C_d2 3, C_DES 0.78 F1 + 0.61 (1 − F1)); `iddes`: improved DDES with the wall-modelled LES branch (Shur, Spalart, Strelets & Travin 2008; Δ = min(max(C_w d, C_w h_max, h_wn), h_max), f_dt, f_B, f_e); `shielded-sigma`: the DDES shield f_d blends the stresses, ν_t = (1 − f_d) ν_SST + f_d ν_σ, with the σ model of `[les]` in the LES region |
| `turbulence.hybrid.length` | `"max-extent"` | the LES length Δ of `ddes` and `shielded-sigma`: `max-extent` the largest face-normal distance of the cell, `sla` the shear-layer-adapted length (Shur, Spalart, Strelets & Travin 2015: Δ̃_ω over the face centroids times F_KH of the vortex-tilting measure, between 0.1 and 1 for VTM 0.15 to 0.3); IDDES builds its own length |

Output: cell fields `les_region` (1 − f_d, of IDDES 1 − f̃_d: 0 RANS, 1 LES)
and `hybrid_length` (Δ, m).

<a id="les-statistics"></a>
**Statistics over homogeneous directions** (step 37, LES2): two keys of
`[output.statistics]` for flows with directions of statistical homogeneity
(channels, boundary layers, wakes). The cells must form lines of equal
spacing along the homogeneous directions (structured hex meshes)
([gallery 479c](../gallery/les.md#les-statistics),
[recipe 479c](../recipes/les.md#les-statistics)).

| Key | Default | Meaning |
|---|---|---|
| `output.statistics.homogeneous` | `[]` | the homogeneous directions, `"x"`, `"y"`, `"z"` (one or two): the time statistics are also averaged over the planes (or lines) of cells normal to the others into `statistics_profile.csv` (index the remaining coordinate; mean, rms and covariances about the plane-time mean) |
| `output.statistics.spectra` | false | with `homogeneous`: one-sided energy spectra E_uu, E_vv, E_ww (m³/s²) over the wavenumber of each homogeneous direction (`statistics_spectra_<axis>.csv`) and the two-point correlations R_uu, R_vv, R_ww over the separation (`statistics_correlation_<axis>.csv`), averaged over the lines of cells and in time |

<a id="les-inflow"></a>
**Synthetic inflow turbulence: `[[synthetic_inflow]]`** (step 37, LES4). Fluctuations with set Reynolds stresses and eddy size on the faces of
a velocity inlet, every time step, on top of the set velocity; eddies ride
through a box around the inlet with its mean normal speed (Taylor's frozen
turbulence) and are a function of the time alone, so a repeated step or a
restart sees the same ones. Transient cases, a velocity inlet whose set
values do not change in time (LES002); on ranks (`run.rank_count`) every
rank takes the eddies of the whole inlet, bitwise one rank (LES6)
([gallery 479e](../gallery/les.md#les-inflow),
[recipe 479e](../recipes/les.md#les-inflow)).

| Key | Default | Meaning |
|---|---|---|
| `synthetic_inflow.boundary` | required | the velocity inlet |
| `synthetic_inflow.reynolds_stress` | required | uu, vv, ww, uv, uw, vw (m²/s²), positive semi-definite; u' = a u* with the Cholesky factor a of the tensor |
| `synthetic_inflow.length_scale` | required | the eddy size σ (m); take at least two cells |
| `synthetic_inflow.method` | `"divergence-free"` | `divergence-free`: u* the curl of a vector potential of the eddies, φ = (1 − ρ²)² (our construction in the family of the divergence-free eddy methods); `sem`: the synthetic-eddy method of Jarrin, Benhamadouche, Laurence & Prosser (2006), tent shapes, not divergence free |
| `synthetic_inflow.eddies` | V_B/σ³ | the least number of eddies in the box (the bounding box of the inlet widened by σ, 2σ thick) |
| `synthetic_inflow.seed` | 2026 | the seed of the eddy positions and signs |
