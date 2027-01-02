# Pitfalls: lessons and experiments not to repeat

This page keeps what earlier work found out the hard way (decision D200),
so that nobody spends hours of runs finding it again. The rules that follow
from it are in [AGENTS.md](../AGENTS.md). Add a lesson here in the pull
request that learns it: what was tried, what it measured, and what to do
instead.

## Contents

- [Steady runs: budget and stopping](#steady-runs)
- [Bodies in a periodic unit: the drive, the start and the average](#periodic-unit-bodies)
- [Coupled solver: experiments not to repeat](#coupled-solver)
- [Multi-rank: local geometry must be canonical](#multi-rank)
- [Skewed Gmsh tetrahedra](#skewed-tets)
- [Observers must not change the run](#observers)
- [Timing small meshes](#timing)
- [Iteration counts in tests](#counts)
- [Counts a file declares](#declared-counts)
- [Memory of a mesh reader](#reader-memory)
- [Node order of VTK's wedge](#vtk-wedge)
- [Arrays of a blocked VTKHDF file](#blocked-vtkhdf)
- [Reference numbers of other solvers](#other-solver-numbers)
- [Coupling loops: the solid must see the flow's response](#coupling-loops)
- [Limiters on tetrahedra and polyhedra](#limiters)
- [Porous resistances and the Rhie–Chow factor](#porous-rhie-chow)
- [Deforming meshes: the grid flux and the old levels](#deforming-mesh)
- [High-pressure phase equilibrium](#high-pressure-equilibrium)
- [Property solves and new kernels on ranks](#property-solves)
- [Spray diagnostics and small test sprays](#spray-diagnostics)
- [Cut cells: check what the solver takes, cell by cell](#cut-cells)
- [Sprays on a sector of an injector](#spray-sectors)
- [Long-lived branches and the one test program per crate](#stale-branches)
- [Wall functions on cut cells](#cut-wall-functions)
- [Wall functions of particles on turning walls](#sph-turning-walls)
- [A pair of gears as particle walls](#sph-gear-pair)
- [Two fluids as particles, one of them a gas](#sph-two-fluids)
- [Surface tension of particles](#sph-surface-tension)
- [Making a particle run faster with the same numbers](#sph-speed)
- [Two fluids of particles that shear: the pressure level and the start](#sph-reference-density)
- [A surface tension between particles of two fluids](#sph-gas-surface)
- [Loads of particle walls in shares, empty spaces, angular momentum](#sph-wall-loads)
- [A particle inside a wall](#sph-inside-walls)
- [Natural circulation loops behind a coupled wall](#circuit-branches)
- [Conjugate heat transfer on cut cells](#cut-cht)
- [Conditions on cut bodies](#cut-patches)
- [Near-body refinement](#refine)
- [Boundary-fitted layers on immersed bodies](#immersed-layers)
- [Shocks in the all-speed form](#all-speed-shocks)
- [Moving meshes with the all-speed form](#all-speed-moving-mesh)
- [Restart and time steps of the all-speed form](#all-speed-restart)
- [The all-speed form on several ranks](#all-speed-ranks)
- [A real gas in the all-speed form](#all-speed-real-gas)
- [Pressure solves of the all-speed form](#all-speed-pressure-solves)
- [Species mixtures in the all-speed form](#all-speed-species)
- [Turbulence in the all-speed form](#all-speed-turbulence)
- [Fog in supersonic nozzles (time-marched from rest)](#all-speed-fog-nozzles)
- [Moments of a droplet size distribution](#fog-moments)
- [HDF5 files and started programs](#hdf5-lock)
- [Laminar flames: accounts, balanced splitting and periodic sides](#laminar-flames)
- [Turbulent jet flames in a slow coflow](#jet-flames-coflow)
- [Derivatives and their checks](#gradients)
- [Volume sources and species next to a turbulent inlet](#volume-sources)
- [Premixed flames by their speed on coarse meshes](#flame-speed)
- [Turned periodic pairs near an axis](#turned-periodic-axis)
- [A light structure in a liquid, and its contacts](#structure-in-a-liquid)
- [CI caches and case sets](#ci-caches-case-sets)
- [Moving host loops onto the device bit for bit](#host-loops-to-device)
- [Melting: the front cell](#melting-front-cell)
- [Cavitation runs: the sheet onset and the cavity pressure](#cavitation-runs)
- [A GPU entry with one thread for a block of particles](#gpu-serial-threads)
- [A new stable Rust can fail every branch at once](#new-stable-lints)
- [Making large CPU runs faster](#run-time)
- [Plumes in the atmosphere](#plumes-in-the-atmosphere)
- [Heat sinks against measurements (metal and air on one mesh)](#measured-heat-sinks)
- [Settings searches: what makes a gain look larger than it is](#settings-searches)
- [Judging the closures of two fluids](#two-fluid-closures)
- [Supercritical jets and dense sprays](#real-gas-and-dense-sprays)

<a id="steady-runs"></a>
## Steady runs: budget and stopping

- **Check at 2 000 to 3 000 iterations.** A steady run that has not settled
  by then has a reason (relaxation, tolerance, mesh, a model switch);
  diagnose it there and change the settings or stop. More iterations do
  not fix it and waste CI time. Never let a run go to 10 000 or more.
- **The residual is no stop measure.** On the backward-facing step the
  scaled residual sits at 5e-5 to 2e-4 when the reattachment length has
  settled, so a tolerance of 1e-6 is never reached (gallery and recipe 74).
- **The other direction too: a small residual is no proof.** In the
  turbulent channel the residuals passed 1e-6 while the bulk velocity
  U_b+ still moved: SST stopped 2.9 % low on the fine mesh, EB k-epsilon
  1.5 % high. The SST omega residual sits at 1e-11 to 1e-13 (its scale is
  dominated by the fixed near-wall rows) and never decides anything.
  Grid-convergence studies of wall-resolved steady runs need tolerance
  1e-9, or a check of the monitored quantity. An earlier study at 1e-6 was
  wrong by up to 3 %.
- **The temperature settles after the flow.** On the laminar flat plate
  (gallery 346, coupled algorithm, 320 × 160 cells) the run stopped at a
  tolerance of 1e-8 after 331 iterations with the energy residual at 1e-8,
  but the thermal layer downstream had not settled: Nu_x was 2 % high at
  x = 0.75 L and 6 % at the trailing edge, and the heat balance closed only
  to 2e-4. At 1e-11 (617 iterations) Nu_x is within 0.4 % and the balance
  closes to 1e-7. Check the heat balance line and the wall heat flux of a
  heat-transfer study, not only the flow residuals.
- **Judge settling by a monitored value** (reattachment length, torque,
  bulk velocity, Nusselt number), read from monitors or intermediate
  results.
- **A design search must not throw out runs because they swing.** In the
  vane study (gallery 698) the wakes of stalled vanes kept a steady run from
  settling, and a limit on the swing of the inlet pressure rejected the most
  even of the first four designs. Averages over the iterations 400 to 800
  held within 2 % up to iteration 2500 although the unevenness itself swung
  by 20 %. Average the targets, reject a design only when the averages of two
  halves differ, and repeat the winners on a
  finer mesh and in time: the averages ranked the designs rightly, but the
  best one had 0.68 in time where its iterations averaged 0.24.
- **A swinging steady run can hide a settled flow.** Two vane designs of
  gallery 700 averaged an unevenness of 0.22 from the potential-flow start.
  Started from the end of a run in time, the same solver converged to 0.73
  and 0.75. Before a design is called good, run it in time and start the
  steady case again from there (recipe 700).
- **Relaxation ramp for separated SIMPLEC cases:** momentum relaxation 0.5,
  then 0.8 from iteration 100 (`[[schedule]]`). With 0.5 throughout the
  count doubles; 0.9 stalls the residual at 1e-4. The count roughly
  triples when the spacing halves.
- **Uniform start velocity into a solid face** (for example a heat sink
  started with the inflow speed everywhere) upsets the first SIMPLEC
  iterations. This is an open finding; until it is fixed, start such cases
  from rest, as the heat-sink case does.
- **A start from rest needs the net inflow of a cell on its diagonal.** In
  the first iteration only the inlet has a flux. The conservative momentum
  row leaves the net outflow in a_P, so the first cells had the inflow
  momentum on the right-hand side and nothing but the viscous terms on the
  diagonal: u* was 10⁵ m/s behind a 5 m/s inlet, and every algorithm
  (SIMPLE, SIMPLEC, PISO with large steps) blew up within five iterations at
  a high Reynolds number. The row now carries the part of the net inflow that
  the diagonal cannot hold on both sides (`momentum_row`), and D^C has a floor
  measured on the balanced cell. The floor takes the net outflow of all faces,
  not of the interior ones: with the interior ones a cell at the outlet looks
  far from balanced, and time steps of Courant number 1000 wobbled. The first
  small case to try when a large run fails at the start: a plain box of 40 x 40
  cells at the same Reynolds number.
  With a variable density the net inflow is no error by itself: the cell gains
  the mass. What counts is Σ ±ṁ_f + ∂(ρV)/∂t; with the net inflow alone a
  water drop fell through air too slowly.
- **A diagonal that bounds the velocity hides a divergence.** Before, a run
  that blew up reached values that are not finite within a few iterations. Now
  the raw Gmsh pipe without its remediation went on at 10¹⁴ m/s with residuals
  of 0.2. A velocity above the speed of light therefore ends the run
  (`stop_a_runaway`).

<a id="periodic-unit-bodies"></a>
## Bodies in a periodic unit: the drive, the start and the average

- **A uniform force does not keep continuity where something blocks the
  unit.** The mass-flow drive (D29) added the velocity a unit force gives,
  D t̂, in every outer iteration. In a straight channel that velocity keeps
  continuity. With a finned tube across the unit it pushed through the
  metal, and the run diverged within ten iterations. The same case with a
  fixed `pressure_gradient` ran, which showed that the drive was the cause.
  Now the pressure the force raises is solved with it.
- **A violent start changes the pressure matrix faster than the multigrid
  is rebuilt.** With `amg_rebuild = 10` the pressure solve sat at its limit
  of 100 iterations in the second iteration, and the run diverged in the
  third or fourth. `amg_rebuild = 1` with upwind and a momentum relaxation
  of 0.3 for the first 60 iterations gets over it; a `[[schedule]]` then
  goes to second order. The same happened without any drive in the
  T-junction of the quick start (87 055 polyhedra, potential-flow start):
  the pressure solve reached its 100 iterations in iteration 5 and the run
  diverged in iteration 10. `amg_rebuild = 1` alone cures it (196
  iterations). The report of the divergence names the boundary condition
  and the relaxation, not the pressure solve: look at the column of the
  pressure iterations first.
- **A steady run of a shedding wake ends at the wrong heat flow.** The
  residuals stop falling at about 1e-3. At 1 m/s the steady run of the
  bare tube gave 25 % of the heat to the coolant, the average of the
  time-resolved run 35 %. Fins break up the wake: there the steady share
  was off by 1 to 3 % of its value. Take the steady run as the start of a
  time-resolved run and average that.
- **The first body behind an inlet sheds harder than a body in a periodic
  unit.** The row of four units broke down after 0.14 s with the settings
  that carry the periodic unit (2 ms, `amg_rebuild = 10`). Half the time
  step and `amg_rebuild = 5` got it through.
- **Scale the density of the solids, not the time.** With constant
  properties and no buoyancy the average temperature does not depend on
  the ρ c_p of the solids. With the true values the glass needs hours, with
  ρ × 5e-4 it follows the air within seconds. The heat that leaves the
  plate and the heat the coolant takes (`<boundary>_heat` in `heat.csv`)
  must agree before anything is read off.
- **The default tolerances of a time step can be far tighter than its
  error.** The momentum solves ran into their limit of 50 iterations at
  1e-8. With 1e-3 the heat flows agreed to four digits for 60 % of the
  cost.

<a id="coupled-solver"></a>
## Coupled solver: experiments not to repeat

The coupled pressure-velocity solver (step 22,
[docs/requirements/step22-coupled-solver.md](requirements/step22-coupled-solver.md),
section 7) was measured in detail. Its speed work is finished; ask the
maintainer before starting more.

- **Schur-complement variants: do not try again.** SIMPLER (Klaij and Vuik
  2013) saved a little Krylov work but needs a second pressure solve and
  was slower (21.2 s against 16.3 s on the coarse step). The LSC commutator
  (Elman et al. 2006) sat at the Krylov limit and did not converge in 200
  iterations (69.3 s), a known boundary weakness. The cause is spectral: no
  diagonal approximation of the momentum inverse fits both smooth and
  rough modes (section 7.9). Only a coupled block multigrid would remove
  this.
- **The cap alpha_u = 0.98 stays.** With 0.999 the fine step settles in
  fewer iterations but every Krylov solve hits its limit; run time is
  about four times longer.
- **Turbulence relaxation 0.98 with the coupled solver.** 1.0 diverges
  k-epsilon in iteration 3; 0.9 is several times slower.
- **`[solver.turbulence] preconditioner = "amg"` fails with the coupled
  algorithm** (coarsest level not positive definite). The reduction
  multigrid (D180) is the one to use.
- **Algebraic multigrid choices for the momentum sweep were settled in the
  lab** (D179, section 7.7): smoothed-aggregation AMG was useless for the
  momentum block, reduction (AIR) multigrid works. Do not re-run that
  comparison.
- **Pressure preconditioner tolerance 0.3 and hierarchy reuse at 5 %
  change** (D181) are the measured optimum of 0.02, 0.05 and 0.2.
- **Small laminar cavities do not gain** from the coupled solver; that is
  expected, not a bug.
- **Measure a phase before naming it the limit.** An early note blamed the
  turbulence BiCGStab iterations for 42 % of the run; measured, the
  transport solves were 13 %.

<a id="skewed-tets"></a>
## Skewed Gmsh tetrahedra

- **Raw Gmsh tetrahedra have 0.6 to 0.8 % faces with skewness above 0.9**
  (up to 1.3), mostly tets with two wall faces. The least-squares pressure
  gradient on those faces drives divergence. Optimise the mesh with Netgen
  (`Mesh.OptimizeNetgen = 1;` or `gmsh -optimize_netgen`); `Algorithm3D`
  alone does not help. Grading the mesh from the boundary
  (`Mesh.MeshSizeExtendFromBoundary = 1`) also lowers the worst skewness.
- **On tetrahedra, local fixes do not converge.** First order, local
  Green-Gauss or damping at the skewed cells alone were tried and failed;
  the cure is global. `solver.remediation = "auto"` (D50, the default)
  switches to the Gauss pressure gradient with a limiter and to the bounded
  Rhie-Chow face velocity (`solver.face_velocity = "bounded"`) when a face
  is skewed beyond `solver.skewness_limit`.
- **On polyhedra, a global limiter changes the answer (D609).** Five poor
  faces among 177 668 cells of the quick start junction switched the limiter
  on everywhere: the pressure drop fell by 10 % and the temperature behind
  the branch moved by up to 4 K, on the fine and the finest mesh alike, so a
  grid study did not show it. A mesh of blocks without poor faces disagreed,
  and looked like the wrong one. The Gauss gradient is harmless there; the
  limiter and the bounded velocity each do it alone. They now act on
  polyhedra and hexahedra only near a face with a skewness above 0.5, with
  one layer of neighbours (without that layer the raw Gmsh pipe diverges).
  Raw tetrahedra keep them everywhere: a stirred tank on three raw Gmsh
  meshes ran away with the local form.
- **The Gauss gradient can feed on its own wall pressure (D478).** It takes
  the wall and inlet pressure extrapolated with the gradient of the last
  iteration, p_b = p_P + ∇p_P·r_b. In a thin, folded or merged polyhedron
  on a wall, or a cell with fewer than three faces inside the domain, that
  feedback reaches a factor of 1 or more and the gradient grows by itself:
  the residuals stop falling after a few dozen iterations and climb, the
  speed in a few wall cells rises by a fixed percentage per iteration, and
  the pressure solve hits its iteration limit only at the very end. The
  solver now takes the cell value as the wall pressure of the cells with a
  feedback of 0.8 or more and names their number in the log. Taking the
  extrapolation implicitly is no cure: (I − M)⁻¹ is near singular there.
- **Not the cause on the stirred tank** (ruled out by switching terms off):
  the turning shaft, the pseudo-time step, the Coriolis term, the Reynolds
  number, the non-closure of the MRF interface (MRF003), non-orthogonal
  correction, a stronger limiter. The cause was the unlimited gradient
  shift of the face velocity on skewed faces. Reproducer:
  `examples/studies/skewed_tets.py`.
- **A home-made mini mixer with thin baffles** had more than 300 faces
  above 70 degrees non-orthogonality and diverged for another reason; it is
  not a representative test.
- **Keep the weight of a face in [0, 1].** A bent cell (joined pieces round a
  corner) can have its centre beyond the plane of its own face. The ratio of
  the two distances along the normal is then outside [0, 1] and one side
  gets a negative weight. On a box of 108 such cells and a liquid of 88 Pa s
  the speed grew fourfold per step, or the pressure matrix was refused.
  Solver tolerances, outer iterations, limiters and the non-orthogonal
  correction only change the rate.
- **Cut the spot out and calculate one step a second time.** A few hundred
  cells around the fault, closed with walls, show the same growth in a
  second. A small dense model of one step, compared with `restart.h5` term
  by term (gradients, momentum, pressure), points at the number that
  differs. Switching settings on and off does not.
- **A least-squares stencil can be flat.** Where all neighbours of a cell lie
  in one plane through its centre, the gradient across it is undefined. The
  weights damp that direction (D24); do not refuse the mesh, and do not
  invert the matrix as it is.

<a id="observers"></a>
### Wall faces written in pieces

A polyhedral mesher that keeps a curved wall exact cannot write the wall
face of a cell as one polygon: the solver fans a polygon about the mean of
its corners, so the wall point in the middle would be lost and the wall
would move inward. It writes small faces round that point instead (about
twelve triangles for a wall-layer cell of KoflCraft). Each piece alone
stands far beside the cell centre, and in a thin cell the line from the
centre to its centroid is nearly parallel to the wall: counted piece by
piece, 86,527 of 87,873 boundary faces of a two-tube mesh were above 70
degrees, although its cells sit squarely on their walls (joined: 11). Do
not read such a count as poor cells, and do not ask the mesher to merge
the pieces. Since #518 the quality report judges the pieces of one cell
that lie side by side on a smooth wall as one face
(`quality::JoinedBoundary`), and its line "boundary faces that are pieces
of one wall face" says how many there are.

The fluxes need the same care. The pieces of a curved wall lie at
different heights below the cell centre, by as much as a thin first layer
is high. With a distance of its own for each piece, the wall heat of a
ring gap (radii 50 and 100 mm, first layer 0.1 mm, edges of 8 mm,
conduction with an exact answer) came out in the wall tables as 4.74 times
the exact one on the inner wall and 0.64 times on the outer, although the
temperature in the gap was right, and a finer mesh of the gap diverged
after 70 iterations. Since #616 the pieces of a bent wall face share the
distance of the face they form (`JoinedBoundary::distance`, in the
diffusion coefficient and in y of the wall treatment): both walls give
1.02 of the exact heat, single faces scatter by 0.02, and the finer mesh
converges. Give them the distance only. With the area vector and the centroid of the joined
face as well, the Gauss gradient of the pressure no longer fits the cell,
and the finer mesh does not converge.

### Polyhedra from Netgen tetrahedra

Converting tetrahedra into polyhedra (`mesh.polyhedral = true`) can end the
run with GEN001 (the centre of a boundary cell lies behind its face, found
on the T-junction of gallery 196, 2026-11-22): every mesh of the geometry
optimised by Netgen failed, plain Gmsh meshes converted on three of four
sizes (h = 0.0050 m failed, 0.0055 m passed). Use plain Gmsh tetrahedra,
try another size, or run the tetrahedra; the cause in the dual of boundary
nodes at the concave junction edge is not fixed.

### Sharp wall corners and thin wall cells (the asymmetric diffuser)

The steady SST diffuser of gallery 199 looked as if it did not settle on
fine meshes (2026-11-22). Four causes, each found by switching one thing:

- **A sharp corner of the wall breaks the least-squares gradient of the
  thin wall cells.** Across the corner the wall cell next door has the same
  wall distance but lies lower by about Δx tan θ / 2 (θ the kink angle), that
  is A tan θ / 2 wall-cell heights for a wall cell of aspect ratio A: 13
  heights at A = 150 and θ = 10°. The large wall-normal gradient leaks into
  ∂u/∂x, which is wrong by O(1) on every mesh with the same cell shapes (the
  face extrapolation error falls only as Δx). Linear upwind without a
  limiter from the first iteration on extrapolates it: the velocity of the
  wall row grows downstream by a factor 2 to 10 per iteration and the fine
  meshes diverged in about 10 iterations. Three remedies, each run on the
  diffuser (2026-11-22):
  - start with upwind for 200 iterations, then linear upwind
    (`[[schedule]]`): the sharp diffuser with Δx = 0.25 H (A = 150 at the
    kink) then converges on levels 0 and 1 (494 and 1 378 iterations);
  - shorten the wall cells towards the corner: A about 11 at the kink
    (`diffuser.py --sharp`, case `diffuser_sst_sharp.toml`), one wall-cell
    height of offset instead of 13, converges on levels 0 and 1 (1 087
    and 2 699 iterations) and reaches residuals of 4·10⁻⁷ on level 2 at
    the cap of 8 000 iterations, with the probes steady from iteration
    4 000;
  - round the corner where the geometry has a radius (the experiment has
    4.3 H): the error then falls as Δx² (0.10 and 0.017 of the velocity on
    levels 0 and 1, against 0.55 and 0.27 with the sharp corner).

  Upwind or the Venkatakrishnan limiter alone only hide the error. Behind a
  sharp corner the wall shear stays near zero for about 1.5 H, and small
  bubbles there come and go with the mesh: take the longest stretch of
  reverse flow as the separated region, not the first sign change.
- **Trapezoidal wall cells look skewed.** Where a channel widens, the wall
  cells (aspect ratio 300 to 600) are trapezoids whose centroids shift
  along the wall by more than their height; the face skewness (over the
  centroid distance) reaches 1.8 on Δx = 0.5 H and switches the D50
  remediation on, on the coarse levels only, so the levels of a grid study
  run with different numerics. Make Δx small enough (0.25 H here) that the
  skewness stays below 0.9 on every level (now at most 0.42, 0.25 and 0.13
  on the three levels).
- **A uniform start breaks continuity in a widening.** u = 1 everywhere
  carries 4.7 times the inflow out of the diffuser; the finer meshes
  diverged in iteration 6. Start from potential flow, and from upwind for
  the first 200 iterations (`[[schedule]]`), then linear upwind: the
  potential flow slips along the walls, and linear upwind on that start
  diverges on the coarse mesh.
- **SIMPLEC at relaxation 0.5 converges a large, weak separation very
  slowly.** The reverse flow is about 2 % of the inflow; at 0.5 the bubble
  was still growing after 1 700 iterations (reattachment 21.7 H) and the
  residual stalled near 5·10⁻⁵, which looked like a missing steady state.
  At 0.8 the same mesh converges to 10⁻⁷ with the reattachment at 29 H. A
  transient run from the stalled state moves the same way, so check with
  one before concluding that a steady state does not exist.

### Sharp 180° turns need a gentler start (the U-bend)

The U-bend of gallery 204 with a square divider end and a square end wall
(`ubend_sst_sharp.toml`, square cells at the kinks) did not run with the
settings of the rounded bend (2026-11-22):

- relaxation 0.8 from the potential-flow start diverged in 10 iterations
  in the cells at the concave corners of the end wall, where the potential
  flow stagnates; start at 0.5;
- switching to linear upwind and to relaxation 0.8 in the same iteration
  (201) diverged behind the divider end; switch the scheme first (601),
  the relaxation later (1 201);
- relaxation 0.5 throughout converges, but the separated region behind the
  divider end grows very slowly: on 50 400 cells it was still growing at
  6 000 iterations (residual 2·10⁻⁵). With the raise to 0.8 the same mesh
  converges in 5 964. Watch the probe in the bubble, not the residual.

## Observers must not change the run

Writing an intermediate result or a balance table between two outer
iterations used to update boundary values and gradients and leave them in
place. Both are not idempotent, so the next iteration started from a
different lagged state (momentum residual 7 % off on a small duct). Any
new observer (monitors, output, fields of later stages) wraps its work in
`Flow::lagged` / `Flow::set_lagged`, and `Lagged` is extended when a new
equation brings its own boundary values or gradients. The test
`intermediate_results_and_balances_do_not_change_the_run` checks this bit
by bit.

<a id="timing"></a>
## Timing small meshes

A thread pool of one thread used to hand every kernel launch to the pool
(about 2 000 hand-offs per outer iteration). It is fixed, but every run
time written down before that fix (2026-11-18) is too long; compare only
timings taken after it, on a quiet machine. Profile with `strace -c -f` and
`valgrind --tool=callgrind`.

Up to #416 the host setup of the multigrid hierarchies ran on rayon's
global pool (every core) and not in the run's own pool of `--threads`
threads, so the setup time of a run did not change with `--threads`.
Compare setup times only from runs after #416, and put any new parallel
host work of a run inside its pool (`pool.install`).

Up to #418 the setups of the energy equation of a conjugate case (its own
device, the energy view) were booked under "Passive scalars", not under
"Multigrid setup"; compare the two rows only from runs after #418.

The coupled solver applies its pressure multigrid inside FGMRES: one
outer iteration solves the pressure several times, with 1 to 50 inner
iterations each. A guard that judges a refreshed hierarchy (#418) by the
inner iterations of one solve against one solve before it never fires
there and would fire at random elsewhere; judge a refresh by the inner
iterations summed over the run, or by the outer iterations to
convergence.

A cache that a run carries from one setup to the next (the refresh plan
of #418 warm-started each λ_max from the last refresh's vector) makes a
restart drift unless the restart file holds all of it. Make such state
depend only on what is cheap to store (since #422 a refresh starts from
the vectors of the last full setup, and the settings and matrix of that
full setup rebuild the plan), then store that in the restart file and in
every in-memory snapshot (session, adjoint checkpoints) next to the
multigrid matrices.

<a id="counts"></a>
## Iteration counts in tests

Iteration counts repeat bitwise for the same input but react to the last
digit of an input (one ulp in the pseudo-time step: 423 against 452
iterations on the cavity), because of loose linear tolerances, truncated
sweeps and single-precision multigrid cycles. Quote counts to about 10 %
and never assert exact counts in tests.

<a id="declared-counts"></a>
## Counts a file declares

A mesh reader that trusts a count of the file (`NELEM= 99999999999999`,
`(10 (0 1 ffffffffffff 0 3))`, a Gmsh node tag of 2^63) and calls
`Vec::with_capacity`, `resize` or `vec![x; n]` with it aborts the whole
program: a failed allocation is not a panic and cannot be caught. The
broken-input corpus (D202) found this in four of the six readers. Check
the count against the size of the file first (`format::declared`: every
item takes one byte at least), map sparse tags with a hash map instead of
a table up to the largest tag, and compute `last - first + 1` with checked
arithmetic (tests run in debug, where an overflow panics).

<a id="reader-memory"></a>
## Memory of a mesh reader

A reader that loads the file whole and parses it into general containers
needs many times the size of the mesh. The VTK reader before PR #245 read
a 1.2 GB ASCII `.vtu` of 1 M polyhedra with a peak of 5.6 GB: the file, a
copy without the appended data, the text of every element again, every
number as `f64`, one `Vec` per polyhedron face in a hash map, a clone of
those for the builder, then a sorted copy of every face to match them. A
10 M-cell mesh would have needed some 56 GB. Read through a buffer, put the
numbers straight into the arrays the mesh keeps (`u32` node ids, flat face
streams, see `format::Polyhedra`), move arrays instead of cloning them,
drop each input as soon as it is used, and match faces in groups of their
smallest node (`builder::match_faces`) instead of sorting copies. The
peak is then about twice the finished mesh (1 GB per million
polyhedra). Measure the peak resident memory, not only the time
(`/usr/bin/time -v` or `-l` on macOS).

<a id="vtk-wedge"></a>
## Node order of VTK's wedge

Older VTK documentation and face tables of `vtkWedge` had the base
`(0, 1, 2)` pointing away from `(3, 4, 5)`, the opposite of the
hexahedron. VTK 9.7 lists `(0, 2, 1)` as the outward base, so `(0, 1, 2)`
points towards `(3, 4, 5)`, as for the hexahedron, the tetrahedron and the
pyramid; its parametric coordinates, its Jacobian and the volumes of
`vtkCellSizeFilter` and `vtkMeshQuality` all agree. FoehnCraft's VTKHDF
writer has always written that order; a "fix" proposed from the old
documentation would have turned every prism inside out in ParaView. Check
a node order with a volume computed by VTK itself
(`tools/check/vtkhdf.py`) or against VTK's `GetFace` table, as
`vtkhdf::tests::standard_cells_in_vtk_order` does, not with a comment.

<a id="blocked-vtkhdf"></a>
## Arrays of a blocked VTKHDF file

`fields.vtkhdf` is written in blocks (layout 1, shared with MurmelCraft
and KoflCraft): partitions of 65,536 cells along a Hilbert curve, each with
its own points and a layer of ghost cells that repeat the cells of the
neighbouring blocks with their values. Thirteen plot tools and examples
read `Points`, `Connectivity` and `CellData` of `internal` whole; on a
file of several blocks that indexes the points of one partition with the
local ids of another, counts every ghost twice in a sum or a volume
integral, and the cells no longer come in the order of their ids even in
one block. Read the arrays through `foehncraft.vtkhdf.internal` (the
tools through `tools.plot.vtkhdf`), which drops the ghosts and returns the
cells and points in the order of their identities, the arrays of the
single-piece file before; check a reader on a file of several blocks
(`vtkhdf::write_blocks` with a small block size), not only on a small case
that fits in one.

<a id="other-solver-numbers"></a>
## Reference numbers of other solvers

A value computed by another code (a benchmark page's mean of two solvers,
the authors' own model result in a paper, the velocity planes of a paper)
is not a reference (D201). Two cases showed how it creeps in: a model
constant of the automatic wall treatment was fitted so that the flat plate
met such a value (6g), and a gallery entry drew its figures against another
code's planes. Use measurements, DNS (published scalar values with their
citation), correlations and analytic solutions, and our own mesh sweep
(Richardson value, GCI) for verification. When a constant is fitted, fit it
to one of those and say which. The audit of 2026-11-21 and its rework of
2026-11-22 are in `docs/verification/DATA_SOURCES.md` (rule 5) and the
changelog fragment 176.

<a id="multi-rank"></a>
## Multi-rank: local geometry must be canonical

Found by the MPI spike of 2026-11-22
([assessment](assessments/mpi-multi-rank-sizing.md)). The local mesh of a
rank (`decompose::extract`) re-orients faces so that the owner is the lower
local cell and sums every cell over its faces in local face order. Geometry
and matrix rows then differ in the last bits from the one-rank run for about
40 % of the entities, and the halo cannot repair that, because the face
quantities are recomputed on each rank. **Do instead:** evaluate every face
with the node order and orientation of the global mesh (sign flip only),
sum every cell over its faces in ascending global face id, copy halo values
from the owner. Done in MPI step W1 (#200): `Mesh::face_flip` marks the
flipped faces, `extract` lists cell faces in global order, and
`Geometry::compute` is canonical on any local mesh; `foehn mesh` and the
example `mpi_matrix` (1 to 4 ranks, four cell types, in CI) check it.
**Flipping a face is not enough for the solver** (W3, #230): exact for the
geometry (a sign), but the face formulas are asymmetric (the owner weight w
against 1 − w, the upwind choice at a zero mass flux), so a flipped face
gave 146 of 210 cells a different φ on one rank. Since W3 `extract` keeps
every face in its global orientation (a processor face may be owned by the
halo cell), and every face is computed on both of its ranks from the same
inputs; `Mesh::face_flip` is all false there. Do not flip faces of a
rank's part again; code that needs the own cell of a processor face takes
the one of owner and neighbour below `n_cells`.
Do not compare partitions by tolerance when a bitwise comparison is
possible: a tolerance hides the cause (D93).

**A decision taken on the local mesh** (W5, #234). The flow solver picks a
pressure reference cell when no boundary fixes the pressure; on ranks a
part without the outlet decided "no pressure boundary" on its own and
pinned a cell, and every field of every rank differed from one rank. The
same holds for the mesh skewness that switches gradient corrections, and
for any choice made from what a rank sees. **Do instead:** reduce such a
decision over all ranks (`any`, `comm.max`) before it is used, and agree
on anything that steers a collective (for example the kind of a device
buffer, which decides whether it is exchanged) with `comm.min`, so that
no rank skips an exchange the others wait for. Start fields from a global
construction (potential flow, smooth fields) are computed on the global
mesh and each rank keeps its cells (`local.cell_position`).

**Sums over ranks in rank order.** A pairwise or block sum per rank,
combined in rank order, changes in the last bits with the rank count (0 to
2 ulps on the 1 280-cell box of gallery 219, for each of volume, first
moment and boundary area). **Do instead (W2, #219):** accumulate into
`foehncraft_core::exact::ExactSum` (or `.exact_sum()` on an iterator) and
reduce with `Communicator::sum_exact`; never `f64` partial sums. Several
sums go in one all-reduce with `sum_exact_many`. For min and max use
`min_total` and `max_total` (NaN propagates, −0 < +0), not `f64::min`,
whose result for ±0 depends on the order.

**Collective restart maps (W6, #262).** The gather and scatter of a
restart communicate inside `Restart::map_fields`, so every rank must map
the same arrays in the same order; a length check that fails on one rank
only would leave the others waiting in the all-gather. Agree such checks
with `comm.min` before the collective. The momentum sweep state keeps
`matrix` per hierarchy and `slot` per velocity component: mapping them
under one index dropped a hierarchy and made the gathered coupled-solver
file differ from one rank in `momentum_amg_use`.

**Runs on ranks take every branch together (W7, #279).** Every rank runs
the loop of the case, so a decision made from rank-local state parts the
ranks and leaves them waiting in different collectives: the wall clock of
`[run.limits]`, control files (rank 0 reads the output directory, the
others a scratch directory), signals and the live control port. Rank 0
decides and `OnRanks::agree` hands its bits to all ranks before the
branch. Output that reads the solver of a rank directly (the scalar and
energy summaries, the turbulence wall summary and floor counters, the
remediation counts) sees only its part: read it from the gathered
`Solution` or from the global discretisation, never from `fl`.

**A count over all ranks needs a total over all ranks (W7 part 2, #290).**
The device reductions on ranks are global, so a count such as the floored
cells of the turbulence model is the count of the whole mesh; comparing it
with `n_cells` of the solver (the rank's own cells) made the floor
statistics (TURB001) differ from one rank. Measure a global count against
`comm.all_sum_i64` of the own cells. The same holds for any summary that
loops over device arrays in cell or face order (heat balance, y⁺ per
wall, ν_t/ν max and its cell): gather the arrays with `OnRanks::fields`
and run the one-rank loop on the whole mesh, since plain `+=` sums in
another order give other bits even where the set of values is the same.

**Host arrays that faces read need the halo (#303).** `download` of a
cell buffer on ranks returns the own cells only, so a host loop over
faces that indexes `owner` and `neighbour` (the face density of the
variable density, ρ_f = w ρ_O + (1 − w) ρ_N) runs past the end of the
array at a processor face, whose owner may be the halo cell. Read the
input with `download_with_halo` (`Flow::fluid_temperature_with_halo`),
keep per-cell results with their halo, and restrict sums and extremes to
the first `n_cells` entries (the own cells) before reducing them over the
ranks. A vertex stencil (the MLP limiter) is the same in another shape:
the vertices of a processor face are also bounded by the cells of the
other rank, so the ranks that share a vertex combine their bounds.

**Geometry of a whole boundary is global (#303).** A quantity taken over
the faces of a boundary (the extent that scales a parabolic inlet
profile) is that of the rank's own part on a local mesh. It agreed with one
rank only while the partition left the boundary on one rank. Take such
extents from the global mesh before the solver is built
(`bc::global_profile_extents`), and test with a partition that cuts the
boundary.

<a id="coupling-loops"></a>
## Coupling loops: the solid must see the flow's response

The first build of the cycle-averaged loop (D204) gave the solid phase the
Robin pair of the first fluid cell, as the classic mapped loop does. It
converged no sooner than the fully coupled run (gallery 190): the
first-cell conductance (205 W/K there) is the answer of the heat flux with
the fluid held, while the flow answers with about ṁ c_p and h A (8 and
30 W/K), because the near-wall fluid follows the wall and the bulk warms.
Aitken, IQN-ILS, a per-face and a global secant on top did not fix it (the
secants overshot by hundreds of kelvin). What worked: the solid phase
solves fluid and solid together, steady, with the cycle-mean mass flux, and
a per-face defect on the solid cells brings the heat flows to the measured
cycle means (3 to 4 updates). The defect goes into the solid cells only;
put into the fluid cells it changed the fluid's answer (75 W instead of
160 W). Before building a partitioned loop, compare the interface
conductance the partner sees with the true response of the other side.
The classic loop with an h against the bulk temperature (about h A) is
much closer than the first-cell h and converges in a few passes where
ṁ c_p is large against h A; it is slow where the bulk follows the wall.

Three more from the skin swing (#202):
- **A lagged swing oscillates.** The swing of the held wall changes the
  flux it is computed from; updated after the fact it swung between 0.08
  and 0.49 K per update. Its amplitudes belong in the unknowns of the
  quasi-Newton update next to the wall temperatures.
- **Release into fully coupled cycles from the full skin profile.** Freed
  from the mean, the solids lack the energy of the swing in the skin, and
  that error leaves with the time constant of the whole wall, not of the
  skin (0.3 K after three cycles); started from the damped and delayed
  swing in depth it was 0.016 K.
- **Material values, not the face values, before the first step.** The
  conductivity and c_p on the faces of the energy equation are the
  fluid's until the first refresh; an effusivity taken from them at the
  start was 12 % off on a wall with k_s = k_f, and wrong by the ratio of
  conductivities on any other.

Three more from the frozen-flow march (#208):
- **A settling test with extrapolation never passes for a flow that
  follows the temperature.** The flow drifts with the warming fluid, so
  the ratio of two window changes stays near 1 (0.98) and the change
  still to come, c r/(1 − r), stays large. For such a flow the change of
  the last window alone decides; the refreshes catch the drift.
- **A restart of a conjugate run must carry μ(T).** The viscosity on the
  faces of a flow that follows the temperature is lagged state; without it
  in `restart.h5` a restart in a refresh was 5·10⁻⁵ K off instead of bit
  for bit.
- **A viscosity written as an expression is not seen as a function of
  T.** Only the property forms (power law, polynomial, table, ...) tell
  the march that the flow follows the temperature; an expression string
  of T made the march hold the flow once and never refresh it. Use a
  form.

<a id="limiters"></a>
## Limiters on tetrahedra and polyhedra

Found with the vertex limiter of D237 (#211):
- **A face limiter does not keep a scalar bounded on tetrahedra.** Linear
  upwind with Venkatakrishnan or Barth–Jespersen keeps a face value in
  the range of the face neighbours of the upwind cell, not of the cell it
  flows into. The air of the heat exchanger reached 12.6 K above its
  inlet temperature with Venkatakrishnan and 44 K with Barth–Jespersen;
  a bounded oblique step on polyhedra stays bounded with Barth–Jespersen,
  so one mesh type proves nothing. Look at the extremes of the report
  against the boundary values on the real mesh.
- **A strictly bounded limiter stalls a steady run.** With ε = 0, the
  Barth–Jespersen function at the vertices or a per-cell ε that shrinks
  with the mesh, the limiter value of a few cells in a mixing layer
  switches every outer iteration and the scalar residual stops between
  10⁻⁵ and 10⁻³ while the flow has converged (T-junction). Keep ε at
  about 1 % of the range and relax ψ (`limiter_relaxation`).
- **A limiter that wins on bounds can lose on a grid study.** The vertex
  limiter clips smooth extrema within ε: the T-junction's scalar
  difference on the coarse mesh drops by a third, and the two cases with
  an exact smooth solution move away from it. Do not switch a default on
  a sharp-front case alone; run the smooth ones too.
- **What a step reads before it is refreshed belongs to the restart.** The
  body force of buoyancy is refreshed after the energy equation, so the
  first momentum solve of a continued run read the force of the start
  temperature, and the flow took a kick (Courant number 28 in place of 4).
  A field that one step leaves for the next must be stored or computed
  again when the restart file is loaded; the test is sixteen steps against
  eight and eight, bit by bit, for each driving force.
- **A limiter with memory belongs in the restart file.** The relaxation
  of ψ makes the limiter value state: before #214 a restart started from
  ψ = 1, and in its first iteration the exchanger's air inlet nozzle went
  60 K above the inlet temperature (it healed within 150 iterations).
  Every quantity that carries from one outer iteration to the next goes
  into restart.h5, with a bit-identical restart test; do not take images
  or results from the first iterations after a restart of an older file.

<a id="porous-rhie-chow"></a>
## Porous resistances and the Rhie–Chow factor

Found with the porous regions of D270 (#273):
- **A scalar Rhie–Chow factor cannot carry a turned resistance tensor.**
  The factor D of the face fluxes is one number per cell. A honeycomb with
  its channels turned 30° against the mesh (resistance 10⁴ times larger
  across than along) stalled at a continuity residual of 5·10⁻³ whatever
  the relaxation; with the smallest principal value in D the pressure
  correction does not see the blocked direction, with the largest it does
  not see the open one. Axes along the mesh axes converge. Turned axes need
  a tensor (or face-projected) factor; until then they are refused
  (POR002), do not try a scalar compromise again.
- **Defer the off-diagonal part of the tensor.** Put Σ|a_ij| of the
  off-diagonal resistance on the diagonal and the off-diagonal product
  on the right side (deferred correction); the plain explicit
  off-diagonal term with a 10⁴ blocking ratio broke BiCGStab (NaN).
- **A block that closes the channel converges slowly.** Channels across
  the main flow (the block an obstacle) left the x-momentum residual near
  0.8 after 2 500 iterations while the pressure drop was settled; judge
  such runs by the monitored drop, not the residual.

<a id="chemistry-mechanisms"></a>
## Reaction mechanisms and their units

- **Check the units of a global mechanism against a second source.** The
  rate constants of Jones & Lindstedt (1988) are in m, kmol, s; read as cm,
  mol, s they are 178 to 1000 times too slow and the mechanism does not
  ignite. A later paper that tabulates them in cm, mol, s (Si et al. 2020,
  table 1) settles it; the unit test `the_built_in_mechanisms_load` keeps
  both numbers side by side.
- **A global mechanism need not end at its own equilibrium.** The 2-step
  Westbrook–Dryer mechanism dissociates CO₂ by a reaction of its own, not
  as the reverse of the CO oxidation, so its reactor ends far above the
  equilibrium temperature (277 K from 1400 K). That is the published
  mechanism, not a bug of the integrator: check an integrator with
  GRI-Mech 3.0, whose reversible reactions stop at the Gibbs equilibrium.
- **Finite differences of the Jacobian need an absolute floor in the
  step.** A species at zero (AR in the global mechanisms) with a step
  relative to its value gives a step of zero or round-off size; use
  `1e-6·|z| + 1e-9`.
- **YAML 1.1 reads the species `NO` as the boolean false.** PyYAML (YAML
  1.1) turns the unquoted keys `NO`, `ON`, `YES`, `OFF` into booleans, so
  a species table generated from GRI-Mech 3.0 had `[species."False"]`
  instead of nitric oxide, and a flow with all 53 species failed to find
  `NO`. The Rust importer (yaml-rust2) is YAML 1.2 and reads `NO` as a
  string; `tools/data/gri30_species.py` uses a loader with the YAML 1.2
  booleans only, and the species test checks that every species of every
  built-in mechanism is in the data.
- **Field names come from species names.** `CH2(S)` is not a valid scalar
  name; the field of a species is `Y_` and the name with every character
  that is not a letter or digit replaced by `_` (`Y_CH2_S`).
- **The software square root dominates a mixture of many species.** The
  in-house `sqrt` (D93) is a correctly rounded integer routine, far
  slower than the hardware instruction; Wilke's rule called it N² times
  per cell and face: 10 s per time step for 53 species on 200 cells. The pair
  factors that depend only on the molar masses are computed once
  (`wilke_pairs`) and the per-species √μ once per cell: 0.3 s per step.
  Since then a CPU takes its own instruction, and an NVIDIA GPU
  `sqrt.rn.f64` (#632): both are correctly rounded, so the bits are those
  of the integer routine. Only AMD GPUs still run the routine.

**A rank does not know the cell zone of its halo cells (turning zones on
ranks, #301).** `extract` gives the local mesh the zones of the own cells
only (`cell_zone` has `n_cells` entries), so anything that reads the zone
of the cell across a face, such as the frame flux of a rotating zone on a
face between two ranks, must get the zone of the halo cell from its owner:
upload the own values of a cell array and read it back with
`download_with_halo`. A per-rank decision like "this part has a pressure
boundary" must be taken on the global arrays (`OnRanks::arrays`), or ranks
start from different pressures.

<a id="deforming-mesh"></a>
## Deforming meshes: the grid flux and the old levels

Found with the deforming mesh of stage MS0 (#296):
- **Set the grid flux before the first convecting flux of the step.** The
  transient step computes the convecting flux (ṁ − ρ Ḟ) at its start; with
  the grid flux of the step uploaded later (in the density step) a uniform
  flow on a moving mesh lost its uniformity (pressure 4 % of the dynamic
  pressure, momentum residual 7·10⁻³). `grid_step_start` is the first call
  of `step_with`; free-stream preservation is the test that catches it.
- **With a density that varies, the grid flux is a mass flux and needs
  the same care.** The rule above was kept for a constant density only:
  with a variable density the grid mass flux ρ_f Ḟ_f was uploaded with
  the density refresh, after the first convecting flux of the step, and a
  uniform gas stream on a moving mesh lost its uniformity in the same way
  (found with the all-speed form in stage AS4, 2026-12-05; the low-Mach
  form had it since stage MS0, where the only variable-density case is a
  closed piston with no flow through it). `grid_step_start` now uploads it
  with the face density of the level before. The free-stream test needs
  a through-flow **and** a variable density to catch it.
- **Mass flows at a moving wall are relative.** The boundary summaries, the
  balances and the scalar books must subtract the grid flux too; with the
  absolute flux a piston wall showed a mass flow and the heat book of the
  closed volume failed (BAL001).
- **Keep ρⁿ through the rebuild.** The flow is rebuilt on the moved mesh
  every step; refreshing the density with the new volumes before the step
  starts overwrote level n. The density keeps (ρⁿ, p₀ⁿ) aside and the step
  starts from them.

Found with the relief plate moved by the flow (RV2, #419):
- **Nodes of a wall along the motion must not slide.** The first morphing
  let the nodes of every boundary parallel to the plate's axis slide along
  it. The short side walls of the vent under the plate (50 mm, five
  cells) then carried their inner nodes up past the fixed corner at the
  seat land, and the run stopped at 15 ms and 27 mm lift with GEN001 (a
  face whose cell centres no longer straddle it). Only symmetry-like
  planes (the side planes of a 2D case) let their nodes slide; walls and
  outlets hold them. The morphing benchmark checks every face, not only
  the cell volumes: the volumes stayed positive.
- **An anisotropic Laplacian did not help.** Softer edges along the axis
  (to let columns of cells stretch) folded faces at a smaller lift than
  the isotropic harmonic weights on the same mesh; it was dropped.

Found with the plate on the block grid (BV2, BV3, #424):
- **A closed seal must leave every gradient, also the remediation's.**
  The seal took its faces out of the least-squares weights, but on a mesh
  with skewed faces the cell-quality remediation (D50) switches the
  pressure gradient to Gauss after the case checks, and the Gauss weights
  were built from the whole mesh. The 1.3 kPa across the closed seal then
  drove a Mach 1.2 jet along a closed 3 mm gap. Anything that removes
  faces from the discretisation must reach every operator built later.
- **Small corner cells stay small.** A block grid whose topology is fixed
  keeps its 0.5 mm corner cells at every lift (morphing stretches them),
  so a Courant limit of 0.8 makes the steps after the lift-off very short;
  the implicit solver ran the blowdown at Courant numbers near 10.

<a id="high-pressure-equilibrium"></a>
## High-pressure phase equilibrium

- **A bias of a mixture fit is not always the pure-fluid vapour pressure.**
  Peng-Robinson with one k_ij was 5 to 7 % low on the measured N₂ +
  n-dodecane bubble points at 562 and 594 K; the pure n-dodecane vapour
  pressure of the plain κ(ω) is within 1.3 % of the measured equation
  there, so the bias is the mixture term (the measured Henry constant falls
  faster with T). Check the pure-fluid vapour pressure against a measured
  equation that is valid to T_c (Ambrose and Walton 1989) before blaming
  it, and check the sensitivity of the quantity you use (the surface fuel
  fraction moves by only 2 to 6 % between the two k_ij).
- **The plain κ(ω) is far off at low reduced temperature.** For n-dodecane
  it is 16 % off at 300 K, for water 11 % at 320 K; a liquid injected cold
  needs a Mathias-Copeman α fitted to its measured vapour pressure.
- **Raoult's limit is reached only as p → 0.** At 0.1 MPa the
  Peng-Robinson surface fraction is 2 to 3 % above Raoult's law (Poynting
  factor and second virial terms, linear in p), so a low-pressure check
  needs a band that grows with p, not 1 % at 0.1 MPa.
- **`python3 -m tools.release.changelog` without `--print` moves every
  fragment into `CHANGELOG.md`.** It is the release step; `--help` is not an
  option and runs it too. Use `--print` (as CI does), and if it ran by
  mistake, `git checkout -- CHANGELOG.md changelog.d/` and recreate any
  untracked fragment of the branch.
- **Newton on the surface equilibrium can stall at round-off, not fail.**
  From a cold start of the surface table (250 K and below at 6 MPa) the
  steps fell to 2e-11 and stopped shrinking near 260 K, above the absolute
  tolerance; the table took this as the critical end, so every droplet
  above 260 K had no latent heat. Test convergence relative to the size of
  ln K and accept a step that no longer halves once it is below 1e-8 of
  it; retry a failed node from Wilson's K. Check that a table reaches the
  same end from several start temperatures (#324).
- **Chung's conductivity needs η° in Pa s and M in kg/mol together.** The
  printed form λ° = 7.452 η°Ψ/M is in cgs units; mixing them with SI gave a
  conductivity 10 times off. Write it as λ° = 3.75 R η° Ψ/M in SI units
  and check one NIST point at low pressure first.
- **A real-fluid film can raise the diffusivity.** ρD falls with pressure
  (Riazi and Whitson), but D = ρD/ρ and the dense film's density is ρ_ig/Z
  with Z > 1 at 900 K, so D of the film came out 1 to 2 % above the ideal
  one at 6 MPa, not below. Expect the sign from Z, not from ρD alone.

<a id="property-solves"></a>
## Property solves and new kernels on ranks

Found with the IAPWS-IF97 states of SF7a (#277):
- **Plain Newton inside a bracket can cycle.** T(p, h) just above the
  critical pressure (h(T) rises steeply at the pseudo-critical
  temperature) bounced between 611 K and 780 K for 200 iterations while
  every step stayed inside the bracket, and returned a wrong state. Take a
  Newton step only when it is at most half the step before the last one,
  else bisect (the rtsafe rule), and test a fine (p, h) grid around the
  critical point, not only the verification points.
- **Run a new model once with `[run] ranks` before claiming it.** A
  temperature-dependent c_p (any table, not only IF97) crashed on ranks
  in the h-form correction of the energy equation (halo cells indexed in
  own-cell arrays), and the variable density of stage 7c crashed as well;
  W5 had checked only constant properties. The c_p path is fixed; the
  variable density is refused on ranks until it is ported.

<a id="spray-diagnostics"></a>
## Spray diagnostics and small test sprays

Found with the ECN diagnostics of SA3 (#319):
- **Dense beds: the exchange must use the weights that made the solids
  share.** With the solids share spread linearly to the nodes and the drag
  exchanged with the own cell only, the share and the force disagree by up
  to 60 % between neighbouring cells and the bed boils at a gas velocity
  where it should rest; with the same weights for both the noise is 4 %.
  Check a resting bed first: inside it the pressure gradient is Ergun's.
- **A book that records what was applied finds no error.** The impulse of
  the particle stress was booked as the reaction of the walls, so the
  account always closed while a bubbling bed got a net force of 13 % of
  its weight. Compute the reaction from the stress on the walls and compare
  it with what the parcels got. The outside check that found it: the
  pressure drop of a bubbling bed is its weight per area, at any velocity.
- **A tighter bed is a time step too long.** `solids_max` far above
  `close_packing` for many steps comes from particles that crossed too much
  of a cell per step, not from the constants of the particle stress.
- **A PLV threshold below one parcel measures the farthest parcel.** The
  projected liquid volume of a bin is the parcels' volume over the bin
  area; when one parcel alone exceeds the threshold, the "liquid length"
  is the tip of the spray. Check the volume of one parcel over `bin`²
  against the smaller threshold (aim for several parcels per bin) before
  reading a length; raise `parcels_per_second` or the bin, or choose the
  thresholds for the case.
- **A planar test spray in still air saturates its own core.** 0.5 g/s of
  water in a 2D slab 1 cm deep needs more hot air than the jet entrains:
  the core sat at 326 K and 9 % vapour, the droplets stopped evaporating
  and the liquid length grew with the tip. Estimate the air the
  evaporation needs (water mass flow per depth times the air-to-water
  ratio at saturation) against the entrainment of the jet before choosing
  the mass flow; 12 mg/s gave a liquid length that settles.
- **A text replace on a case file also hits its comments.** Inserting a
  table before `[spray.evaporation]` with a plain `replace` also changed
  the comment that quotes `[spray.evaporation]`; match the table header on
  its own line (`"\n[spray.evaporation]\n"`), after turning `"\r\n"` into
  `"\n"`: a Windows checkout has CRLF line ends, and a match on `"\n[..]\n"`
  finds nothing there, so the table is silently not inserted.

Found with the Spray A runs of SA4 (#326):
- **A PLV on a half or quarter domain needs the mirror images.** Seen
  across a symmetry plane that contains the spray axis, the domain holds
  half of every line of sight, so the projected liquid volume was half and
  the liquid lengths too short. `[spray.ecn]` now adds the images of the
  parcels in the symmetry planes and slip walls through the axis; a sector
  whose images do not tile the spray (not 180°/n) is refused. Check the
  first run of a new symmetric case against the whole spray.
- **A limiter that is right at low pressure can be wrong at the critical
  state.** The saturation limiter (D253) gave a gas above the critical
  mixing temperature (651 K at 6 MPa) no room for vapour, because the
  Peng-Robinson surface takes no latent heat there. It then held back 35
  times the vapour that still evaporated, 1 µm drops heated to 900 K, and
  the liquid length grew with the vapour tip (35 mm at 1 ms instead of
  about 9). When the liquid length follows the vapour, look at the
  limiter columns of `spray.csv` (`limiter_cells`, `limiter_kg_s`) before
  the breakup.
- **Liquid lengths need parcels, and parcels cost substeps.** At 10⁶
  parcels per second one parcel of Spray A projects 1.4·10⁻⁵ m, 70 times
  the smaller PLV threshold, so the length jumped with single parcels;
  2·10⁷ per second (about 9000 in the flow) settles it. The run time is
  set by the substeps of the 1 µm drops after breakup (the 2 K default of
  `max_temperature_change`), not by the gas: 27 to 36 minutes for 0.6 ms
  on 2 threads.

Found with the dense Spray A (#527):
- **An enthalpy of formation of the vapour belongs to the gas model, not to
  the surface.** The gas booked its vapour with the latent heat of the
  Peng-Robinson surface at the gas temperature, zero above the critical
  mixing temperature, and stayed 19 K too hot in a closed balance. All
  ledger pairs were zero, because both sides used the same wrong number.
  Test the end state of a box where all liquid evaporates: it cannot depend
  on the surface law.
- **A finer mesh can break a two-way spray.** With the exchange in the
  parcel's own cell the gas of a cell gets less as the cell shrinks and the
  load does not. Look at `coupling_max` in `spray.csv`; above about 1 use
  `[spray.coupling] spreading_radius` with a physical length.
- **Two runs must not share an output directory.** A run that still ended
  in the background mixed its last rows into the `spray.csv` of the next
  one. Take a new directory per run.

<a id="cut-cells"></a>
## Cut cells: check what the solver takes, cell by cell

Found while adding STL bodies to the cut (L13 stage 2, #322):
- **Totals hide cell errors.** The fluid volume and wall area of the cut
  converged at second order while single cells were wrong by half their
  volume: the joined face of two merged cells, fanned about the mean of
  its nodes, folds when its parts are not coplanar and moves volume into
  the neighbour. Compare the volume of every group of input cells a cut
  cell covers with the exact moments (`Surface::cut_moments`), not only
  the sums. Avoiding folds in the choice of the merge neighbour left 48 on
  the 32³ sphere array; keeping the parts apart as separate faces between
  the same two cells (#329) made the cell errors equal the total's on
  hexahedra and tetrahedra. Code that maps a pair of cells to one face
  (graph edges for partitioning, a face per matrix entry) must allow
  several.
- **A mesh check can change the schemes of the whole run.** The separate
  pieces first cost the 32³ sphere array its force balance (0.94 of the
  driving force instead of 1.004), and the flux coefficients, the gradient
  stencil and the interpolation weight were each suspected in turn without
  effect. The log had it: a small piece nearly parallel to the line between
  the cell centroids counted as a face of skewness 5.2, and the cell-quality
  remediation (D50) switched the pressure gradient, the limiter and the face
  velocity for every cell. Read the MESH001/MESH002 lines of a run before
  suspecting the discretisation, and measure a cut mesh the way the solver
  does (the faces of one cell pair as one face).
- **A better surface point can make a face the solver refuses.** The
  dual-contouring point on a sharp edge, and the face points, made concave
  cut cells whose centroid lies behind a face (d · S ≤ 0): 13 to 861 such
  faces on a turned box where the closest point had none. Flatness tests
  and merging the folding neighbour as well made it worse (larger,
  snake-like groups). What works: pick the merge neighbour by the validity
  of the union, and cut the cells around a refused face again with fewer
  points, finest first. Count the refused faces in every benchmark row.

<a id="spray-sectors"></a>
## Sprays on a sector of an injector

- **Keep the cells on the axis out of a sector that the plumes draw gas
  into.** The 22.5° sector of ECN Spray G reaching the axis (D309) went
  unstable at 0.13 ms in every trial: the cells on the axis are prisms
  whose faces have a skewness of 1/(4Δφ), 5 with 8 angular cells, and they
  were the first to diverge once the plumes drew gas to the axis (12
  angular cells failed sooner). The parcels in the diverging gas then spent
  `max_substeps` each and their exchange records filled the memory, so the
  run died without a message (since 2.4.3 it stops with `RUN014`). A slip core of 0.3 mm (`ymin` symmetry) with
  three graded cells next to it has no skewed face and runs clean; the gas
  on the axis of a symmetric injector moves only along it anyway.
- **Do not blame the breakup before comparing a second model.** G1 ran
  33 % ahead of the measured liquid at 1.2 ms with KH-ACT, whose drops are
  twice the measured size; the obvious reading was "too large drops". KH-RT
  with drops of the measured size ran exactly as far, so the cause is
  elsewhere. Run both models (one `--set`) before tuning breakup constants.
- **A source sampled from random eddies must not carry their zero-mean
  products.** The two-way turbulence term of KIVA-II written as
  u′·Δv (D330), with Δv the drag change of a parcel's velocity, contains
  the eddy times the change of the mean slip: zero on average, a hundred
  times the work near the nozzle. Its noise made the first SST run of G1
  blow up at step 2 (the parcels in the broken gas then filled the memory).
  Book only the part correlated with the eddy (the parcel's response to
  it), whose sign is known.
- **A string slice can drop the exponent.** `str(x)[:8]` of 1.2345678e-05
  is `1.234567`: a liquid volume fraction read that way looked above 1 and
  sent the search the wrong way for a while. Format numbers with `:.3e`.

<a id="stale-branches"></a>
## Long-lived branches and the one test program per crate

Found when the SF7a branch (#277) was merged with main a day later for
SF7b (#312):
- **A test file written before #288 is never compiled after it.** Since
  #288 every crate builds one test program (`tests/main.rs`); a file in
  `tests/` without a `mod` line there is silently skipped. Run
  `python3 -m tools.check.test_modules` after merging main into an old
  branch.
- **Run `cargo fmt --all` after resolving a conflict in a `mod` list.**
  Keeping both sides of a conflict leaves the module lines out of order,
  and the format check of CI fails on it.

<a id="start-into-rest"></a>
## Tests that pick the largest value of a decayed field

Found with the start-up bound of the turbulence (#334):
- **A decayed patch is flat or a ring, and its largest value is a tie.**
  `sliding::turbulence_is_carried_by_the_rotor` took the place of the
  largest k on a line; after 16 steps two cells of the ring agreed to the
  last digits and a change in the last digit moved the "peak" by 0.02 m.
  Locate a patch by the centroid of the field above its least value.

<a id="cut-wall-functions"></a>
## Wall functions on cut cells

- **A cut wall cell's own velocity is not a wall-function input.** Its
  centroid distance runs from a fifth to one and a half cells with the cut
  fraction, and its velocity does not follow the log law (10 to 40 % low in
  the first rows of a tilted plate), so the skin friction of single faces
  scattered ±45 %. Sample one layer out along the wall normal (the default)
  and give the cut wall faces the exact A / y_P without a non-orthogonal
  correction, or the momentum equation sees a different wall stress than
  the wall function computed (#357).
- **The sample has to sit in the log layer.** On a plate with 2 mm first
  cells the sample landed at y/δ ≈ 0.25, in the wake, and C_f came out 17 %
  high; a test case on too coarse a mesh measures the mesh, not the method.
- **A uniform start velocity across a cut body diverges at high Re.** A
  start along x across a 2° plate at ν = 2·10⁻⁷ pushed net inflow into the
  cut cells and the pressure CG broke down in iteration 1 (the SIMPLEC
  coefficient floor); the laminar case and a plate along the mesh were
  fine. Start with the velocity along the body.

<a id="sph-turning-walls"></a>
## Wall functions of particles on turning walls

A disc in a housing had a third too little torque with the particle solver
(#499). It took five cures, each found only after the one before
([step 40](requirements/step40-sph.md#findings-of-s7), #521):

- **The layer of a turning wall is not as thick as the particle is far.**
  A law of the wall that takes the distance of the first particle or cell
  as the thickness of the layer is right on a plate and too low on a disc,
  where the turning ends the layer at about 1 % of the radius. Take the
  stress of the turning layer beyond it.
- **A slope of the wall velocity as steep as the stress tears the rows
  apart.** The strain rate of the particle on the wall took the slope from
  the stress, seven times the linear one. The torque started right and fell
  to a quarter within half a turn, with the first row ahead of its
  neighbours and the second behind. Beyond the layer the slope is that of
  the outer flow.
- **A liquid that slips does not have the acceleration of the wall.** The
  pressure at a wall was carried on with the wall's acceleration also along
  the wall. Beside a turning disc that held the slipping liquid on its
  circle as if it turned with the disc, and the rows on the disc flowed
  towards the axis. The sign of the flow along the walls is the check:
  outwards on the faster wall.
- **A measure made from the neighbours on one side needs its own limits.**
  The turning rate of the liquid was faded out below a fill that every
  particle on a wall has. Print the measure for a particle on a flat wall
  before choosing the limit.
- **The particle on the wall is the mean of its slice.** With a layer
  thinner than the particle, the particle's velocity is not the velocity at
  the edge of the layer; the difference is the displacement thickness over
  the size of the particle, 5 to 25 % of the slip here.
- **The exact root of the `Real` numbers does not belong into a pair
  loop.** `sqrt_of` was the correctly rounded root in software everywhere,
  an integer root with divisions, so that case-file expressions give the
  same bits (since #632 only AMD GPUs run it, the others take their
  instruction, which rounds the same way). The law of the wall took it for every wall particle in reach,
  and with the new layer on top it was half the time of a run. In a pair
  loop take the root from `PairReal::rsqrt`, and work out what is the same
  for all the particles of a wall once. A profile shows it in a minute
  (`gdb -p <pid> -batch -ex "thread apply all bt 6"`, forty times, after
  the particles are packed).
- **A closed housing needs tens of turns to its balance.** A short run from
  a guessed swirl measures the law at that swirl, not the torque of the
  housing. Judge such a case where the torques of the turning and of the
  standing walls are equal, and start near that swirl.
- **Do not start a disc check where the layers change over.** At Re = 10⁵
  a disc in a liquid at rest is laminar in the experiment and turbulent in
  a law that takes the larger stress: 20 % too much torque that no cure of
  the law removes. The exact laminar check runs at Re = 10⁴.

<a id="sph-gear-pair"></a>
## A pair of gears as particle walls

From the second measured gear rig of the particle solver
([step 40](requirements/step40-sph.md), D515, #553):

- **The flanks of a real pair touch.** Two gears at their working centre
  distance leave no gap for a particle, and none for a cell. Scale both to
  98 % about their axes, as the finite volume runs of gear pairs do; with
  module 4.5 mm that leaves 0.7 mm. Say so in the case, because the oil then
  leaves the gaps of the teeth more easily than in the rig.
- **Check the two outlines against each other before the run.** A profile
  shift moves the tooth thickness, the root and the tip circle, and the
  partner must be turned by half a pitch. Turn both outlines through one
  pitch in a script and look for the least distance: it is zero without the
  scaling when the shift, the tip circles and the centre distance belong
  together.
- **A trial of a pair must turn it by more than one pitch.** At 10 ms of a
  slow start the gears have turned two degrees and nothing has meshed yet.
- **The direction of the turning decides what the mesh sees.** When the
  teeth come to the mesh from above, they arrive dry at low speed; the
  other way round they carry the oil of the sump into it.
- **A cut through wall particles needs a layer, not a plane.** The layers of
  a wall of even width lie on both sides of its middle plane, so a cut of
  "nearer than half a size to the plane" shows a few stray particles and no
  gear. Take one layer beside the plane.

<a id="sph-two-fluids"></a>
## Two fluids as particles, one of them a gas

Found with air as particles
([step 40](requirements/step40-sph.md#findings-of-s8), #556):

- **A weight that is right between two fluids can halve the stable time
  step.** The pressure difference of a pair evens out in the density rate
  with 2 ρ_i/(ρ_i + ρ_j): 1 between two particles of one fluid, 2 for water
  beside air. The top row of the water swung odd against even and blew up
  after 0.08 s; with a Courant number of 0.35 it did not. Cap the weight at
  that of one fluid.
- **The force on a particle is its own pressure over its density times the
  error of its kernel sum.** For a liquid that is noise. For a gas with a
  thousandth of the density it is the whole motion as soon as the pressure
  is of the size of ρ_gas c₀²: at rest under a start pressure of 0.3 of
  that, the air reached the speed of sound of the run within half a second.
  Keep the pressure of a gas near zero: on top of the liquid, no start
  pressure.
- **A gas under tension is pulled into the next wall.** Behind a tooth the
  oil is under tension, and the air beside it, soft as it is with the speed
  of sound of the run, is stretched to its limit and attracted by all its
  neighbours. Let a gas bear no tension; it leaves a gap, as the liquid
  alone does at its surface.
- **Trace one particle before changing the method.** The run stopped with a
  particle at the speed of sound. A restart from the last file with a
  particle file every 0.1 ms, and the pressure, density, mass and nearest
  wall of the fastest particle through the frames before, showed all of the
  above in ten minutes.
- **Squeezed air is far faster than what squeezes it.** A tooth that enters
  the oil shuts air in against it, and the air breaks out at up to
  √(ρ_liquid/ρ_gas) times the speed of the liquid, 27 times for oil and air.
  A speed of sound of ten times the speed of the teeth does not hold that:
  single particles reached 49 m/s in two turns of the gear, 74 m/s on a
  flat wheel in 2D, where the air cannot leave to the side; with twice the
  `max_speed` it was 101 m/s. Look at the largest speed in the monitor file
  of a run with a gas, not only at its particle files, which miss the
  moments.
- **A case of seconds shows what a run of hours hides.** The fast particles
  of the gear came once in a hundred minutes. A flat wheel with teeth in a
  box of oil and air, 20 000 particles and 2.5 minutes, had them at a fixed
  time; a particle file every 0.1 ms around it showed the air between tooth
  and oil at twice its density before it broke out.
- **Particles lose energy where their lattice is sheared under pressure.**
  The first sloshing mode under a gas a fifth as heavy as the water lost
  28 % of its height in a period, 38 % with 1000 Pa more everywhere, and
  12 % under air, where the pressure at the surface is small. It was not
  the stabilisation, the shifting or the walls. A check with a light gas
  alone does not see it.

<a id="sph-surface-tension"></a>
## Surface tension of particles

Found with drops as particles
([step 40](requirements/step40-sph.md#findings-of-s9), #571):

- **A form that keeps the momentum puts the surface row under tension.**
  The surface stress, a film of pair pulls and an energy of the surface all
  carry the tension γ over the thickness of one row of particles, about
  1.2 kPa for water at 50 µm against 72 Pa in the drop, and a row of
  particles under tension clumps within a fraction of a millisecond unless
  a gas as particles presses on it. Do not try them again for a liquid
  alone. The surface force as a pressure on the surface has no tension; its
  forces add up to zero only within about 1 %, and a free drop wanders.
- **A curvature added to the pressure of every pair does nothing.** It is
  the gradient of a field, and the pressure of the liquid takes it up at
  once. The force must act on the particle with what its own kernel lacks.
- **Take the curvature from the first row only.** The divergence of unit
  normals over a kernel that the surface cuts is a third short and noisy,
  and it is worst in the second and third row, whose normals are those of
  noise. A least-squares line through the directions of the first row over
  their places along the surface gave the pressure in a drop within 1 %.
- **A round surface on a lattice is a stair.** Its curvature is noise of
  the size of the curvature. Relax the particles (`start = "packed"`).
- **Measure a period where the run is still the run.** A swinging drop in
  no gravity is the same on threads and device code for two periods and
  then parts, as the drop begins to wander: periods fitted over 30 to 40 ms
  differed by 1.7 points between two builds of one code. Fit the shape of
  all particles, the mean of x² less that of y², over the first two
  periods, and take the radius from the volume of the particles.
- **At a contact line, give the surface its direction, not a force.** A
  force of Young along the wall overshot (133° to 144° for 120°) and made
  drops slide. The direction of the contact angle in the row of particles
  on the wall, in full, with an advancing and a receding angle that hold
  the edge, gave 60°, 105° and 120° within 3°.
- **Look at the load on the wall of a body at rest.** A drop on a wall
  loaded it with seven times its weight: the wall felt the pressure of the
  drop through the pair forces, but the pull of the surface at the edge,
  which balances it, acts on no pair. A force on the liquid that is not a
  pair force needs its reaction on the wall written by hand; here the
  stress of the surface on the wall particles.
- **Try the next combination before the documentation promises it.** The
  kernels had the surface tension between two fluids, by the same sums. A
  drop of water in air as particles then had 15 to 50 % too much pressure
  and did not come to rest. A five-minute run decided that the case is
  refused.

<a id="sph-speed"></a>
## Making a particle run faster with the same numbers

Found with the gear and its fine particles
([step 40](requirements/step40-sph.md#findings-of-s10), #576):

- **Count what a method can save before building it.** A time step of its
  own for every size of particles saves at most the share of the particles
  that are not of the finest size, weighted by their steps. In a short run
  of the gear 62 to 69 % of the particles were of the finest size with
  1 mm at the teeth and 80 % with 0.5 mm: a quarter and an eighth of the
  work at best, for a change in every pass. The count took minutes.
- **Time the passes before choosing one.** The neighbour lists took 35 to
  37 % of the steps with 1 mm, more than any pair sum, and 13 % with 2 mm. A
  timer around every pass (on a device after a wait for the stream, in one
  step of 16) shows it in one run; a profiler that stops the run every
  second does not.
- **Never time against a profiled run.** A run with a debugger attached
  every 1.5 s took twice its time, and a change looked 1.95 times as fast
  that gained 1 %. Time two fresh builds back to back on a quiet machine,
  and expect 10 % between two runs in the cloud.
- **A search through bins looks by direction first.** With search cells
  cut into bins for particles of several sizes, every particle tested
  every bin of its 27 cells, 729 or 1728 of them, to find the 25 it
  reaches: the tests were two thirds of the time of a list. Leave out the
  rows of bins that are out of reach in one direction, with the reach of
  the largest particle of the run, and keep the exact test for the rest:
  the lists are then the same entry by entry. Test one direction at a
  time; a sum of two squares may be fused with a product on a GPU and
  round the other way than in the exact test.
- **Do not run a sum twice to read a part of it.** The loads on the walls
  were the pair sums of the forces again, with a callback for the wall
  particles. The callback fits into the pass of the forces.
- **In a run that splits and merges, the same results are the same bits.**
  A form of a root that agreed within 1e-12 moved the kinetic energy of
  the gear by 0.5 % and its torque by 0.7 % within 700 steps. A change
  that must not change results is checked byte by byte against the build
  before (`tools/check/sph_speed.py --before REF`); one that may is checked
  on means over turns.
- **Test a search with the bins it will have.** The tests with several
  sizes had one and two bins per cell and direction; the gear has three
  with 1 mm and four with 0.5 mm. The lists are now tested against a plain
  search with one to four.
- **A restart takes every sum the way the steps take it.** The device code
  took the mean density from the sum of the host after a restart and from
  its own block sums in the steps. The two had the same bits until another
  change moved a last bit.

<a id="sph-reference-density"></a>
## Two fluids of particles that shear: the pressure level and the start

Found with water that sloshes under a heavy gas
([step 40](requirements/step40-sph.md#findings-of-s11), #580):

- **Split a loss into its parts before curing it.** "The wave loses 28 % in
  a period" was two losses: 7.4 % from every turning point to the next,
  and 22 % in the first half period alone. Read the height at every
  turning point, not only after one period; the two parts have different
  causes and different cures, and one cure alone missed the band by a
  point.
- **The pressure level where two fluids shear costs their motion.** The
  force on a particle is its pressure over its density times what the
  kernel sum of its neighbours lacks of zero, and particles that slide
  past each other never settle that sum. Take the level out of the
  pressure: count it from the weight of the lightest fluid
  (`reference_density`), so that the fluids shear under the start pressure
  of the container. More start pressure than needed costs again (300 Pa:
  three points of 84).
- **A fluid without weight needs a pressure to stand under.** At the
  reference density a fluid feels no gravity. Without a start pressure it
  comes under tension where the flow pulls, and a fluid of particles under
  tension tears: late with coarse particles (after two periods), at once
  with fine ones. Some 100 Pa cure it. A run that looks good for one
  period is not yet a stable run.
- **A lattice in a full box is at rest under the packing.** The packing
  moves particles by the error of their kernel sums, which is zero on a
  lattice between walls on the lattice: `start = "packed"` returns the
  lattice. Its rows break in the first shear, at the cost of 13 % of the
  wave where a later half period costs 4 %. Shake the particles by a fifth
  of a spacing first, with the same numbers in every run.
- **A reference pressure needs the place of the particle, not its place
  in its cell.** The pair sums take positions relative to the search cell
  of a particle. A pressure that is linear in space, taken from those,
  jumps from cell to cell: the tank carried −90 % of the weight of its
  fluids. Work out such a term from the 64-bit position in the caller and
  pass it in.
- **Check the loads at rest when the weight is taken out of the forces.**
  Without a reference density the weight on a closed tank is exact by the
  balance of the pair forces, whatever the pressure does. With one, the
  weight of the reference reaches the walls through a sum of its own, so
  two layers at rest are the test of it: the weight on the tank, and the
  whole pressure in the files with the start pressure added to the exact
  one.
- **Switch a suspect off before blaming it.** The density diffusion, the
  limiter of the Riemann dissipation and the shifting each looked like
  the cause of the rest of the loss; each moved the height by less than
  two points when switched alone.
- **A text replace in a case file finds the comment first.** A test
  replaced `density = 200.0` and `"shaken"` in a case file whose head
  comment names both: the run was the unchanged case, twice. Replace a
  whole line with its line end, or the key below its table header, and
  assert in the test that the case has the value.

<a id="sph-gas-surface"></a>
## A surface tension between particles of two fluids

Found with a drop in air and water on walls, both fluids as particles
([step 40](requirements/step40-sph.md#findings-of-s12), #596):

- **A surface stress needs the other fluid around it, and a weight that
  pushes apart close up.** The stress pairs particles with the tension, and
  particles that are only pulled together clump. Let the weight of a pair
  grow with the distance where the stress pulls, and keep a gas around the
  surface.
- **Weak false surfaces make pressure.** The colour gradient inside a
  moving fluid is not zero. Count a particle as surface only above a
  threshold, and a higher one where no other fluid is within reach. A flat
  surface at rest is the test: its pressure jump must be zero (it was
  -10 Pa).
- **Put Young's force at the edge, not a stress along the wall.** A stress
  along the wall pushed particles in the corners and the meniscus did not
  come to rest.
- **A closed tank under tension drifts.** A liquid that wets a wall in a
  full container sits under tension. Give a start pressure and a speed of
  sound that keeps the gas nearly incompressible; judge a long run, not
  the first 20 ms.

<a id="sph-wall-loads"></a>
## Loads of particle walls in shares, empty spaces, angular momentum

Found with the outputs of what a wall feels
([step 40](requirements/step40-sph.md#findings-of-s13), #671):

- **Spread the particles over the cells before counting empty space.** With
  every particle counted in the cell it lies in, the room between the
  particles of a liquid in disorder came out as closed regions: 94 to 286
  on the gear with 2 mm, thousands with particles of several sizes on cells
  of the finest one. A box of the size of the particle on finer cells is no
  cure (814 false regions on a lattice). Spread every particle as a tent of
  its own size over the cells and call a cell filled when half of it is
  covered.
- **An angular momentum budget needs the torque of every step.** With the
  torque of the walls taken at the monitor rows only, the budget of
  cylinders set turning at once was off by 7 %.
- **Prove a budget with forms that conserve, then read the default forms.**
  The friction in its stress form, the shifting of particles and the
  pressure of liquid under tension (entered as a difference) do not keep
  the angular momentum. With all three off the rest is rounding; with them
  on it is a finding about the forms, not an error of the output.
- **Compare two back ends from row 0, not only at the end.** A device solver
  is built from a host state, and the positions it took for the neighbour
  lists carry no pressure. The first row of `sph.csv` on a GPU showed loads
  of a twentieth of the weight, for as long as that back end exists, while
  every later row agreed to rounding. The comparison of the back ends now
  holds the first row too.
- **Measure the sum of shares against the largest share, not against the
  sum.** A wall that is loaded evenly all around has no net force: its
  force in the monitor file is rounding noise, and a relative difference to
  it says nothing. Take the largest force share, or the largest torque
  share over the size of the liquid.
- **Read a small cost from the faster of two runs each.** One pair of runs
  on a cloud machine showed 4.6 % for the outputs where the passes
  themselves gave 1 %.
- **A parallel reduce gives a sum that depends on the threads.** The
  angular momentum summed with rayon's `reduce` differed in the last digit
  between two runs of one case, which showed in the rest of the budget.
  Sum fixed blocks of particles on the threads and add the blocks in their
  order. The fault showed only while other tests kept the threads busy.
- **A frame has volumes of wall particles only with several sizes.** With
  several fluids of one size the list holds the liquid alone; the wetted
  share read past its end, and only the older tests with two fluids found
  it. Run every older case with a new output that is on by default.

<a id="circuit-branches"></a>
## Natural circulation loops behind a coupled wall

Found with the circuits behind the walls (SF7c, #356):
- **A loop without heat stands still, and its Newton solve cannot be
  warm-started from that.** The start solve of a coupled circuit takes the
  heat of the circuit file. When the risers have none, the drum loop
  converges to a flow near zero, and the next solve, started from it, has
  a singular Jacobian. The coupling therefore falls back to the start
  flows of the case when a warm start fails. Give the coupled tubes a
  `heat_flux` near the expected one as the start of the coupling.
- **At small heat a drum loop has a second steady state with the flow
  reversed.** Below about 15 kW/m² on the risers of the evaporator pass
  the Newton solve found the risers flowing down and wet steam rising in
  the downcomer (2.5 % quality there), at heat that is a fifth of the
  normal one. That is a physical branch (flow reversal of a thermosiphon),
  not a bug, but it is not the boiler one wants. Start flows near the
  solution keep the solve on the normal branch. Check the sign of the
  riser flows in the summary of every new loop.
- **Piecewise-constant water temperatures make a sawtooth in the wall heat
  flux.** With one T_water per segment, the faces at each segment end see
  a step of the water temperature, and the slab conducts across it (±0.2 %
  on the slab check). U and T_water are now linear between the segment
  midpoints. The heat of each face still goes to its own segment.

<a id="cut-cht"></a>
## Conjugate heat transfer on cut cells

- **Cut both sides from one set of crossings.** Cutting the solid with the
  complement of the body in a second pass gives cut faces that meet only
  as well as two root finds agree. Take the solid rings from the same
  crossing points and bent chords as the fluid, and match the fluid wall
  faces of a cell to their solid twins by the node set (#359).
- **Merged pieces can pinch.** On tetrahedra a union of small pieces
  used one directed edge twice (two pieces touching along an edge only);
  the union score now refuses non-manifold unions, the fluid cut did not
  change.
- **Polyhedral cut faces are not planar**, so the solid side of a poly
  mesh keeps a few flat three-face slivers; the poly test does not check
  the solid merge.
- **The energy solve of a stiff solid needs its own settings.** With k_s /
  k_f = 200 in one matrix the pin of the channel stalled at an energy
  residual of 7·10⁻⁶ and a heat imbalance of 33 % with the default
  `[solver.energy]`; relaxation 1, tolerance 10⁻¹⁰ and 300 linear
  iterations closed it to 10⁻¹² W.
- **A level sweep needs the full case for the mesh.** With regions the run
  works on a fluid view of the case; the sweep built the meshes of levels
  1 and 2 from that view and lost the solid zone (REG002). Build every
  level's mesh from the full case.

<a id="cut-patches"></a>
## Conditions on cut bodies

- **The torque of a turning cut wall needs the exact transposed stress.**
  The torque takes the full stress μ(∇u + ∇uᵀ) (D184); on a turning
  cylinder the transposed part is a third of the wall stress, and from the
  gradient of the cut cells it came out 2.8 % off on every mesh of the
  Taylor–Couette case while the outer wall converged. On a no-slip wall in
  rigid motion the transposed part is that of the rigid motion, μ ω × S;
  with it the inner torque converges at second order (#360).
- **A boundary inside the solid has no faces.** The box around an inverted
  cylinder lost all its faces in the cut and still asked for a condition
  (BC001); the cut now leaves such boundaries out, except those the case
  gives a condition (older cases list conditions for them, and BC002 then
  refused the missing boundary).

- **A closed surface with a positive volume can still be wrong.** A cavity
  wound like the outside only makes the enclosed volume larger, and every
  edge has its two triangles in opposite directions. Its winding number is 2,
  so inside ≥ ½ takes it as solid. Judge every closed piece for itself: how
  many others hold it (#589).

<a id="refine"></a>
## Near-body refinement

- **Refine a region fixed in metres for a convergence study.** With the
  band of each level given in cells (`layers`), the refined region narrows
  as the input cells shrink, and the order from the cell counts of a
  manufactured solution came out 2.3 to 2.4 on three levels (the share of
  fine cells changes). `distance` keeps the region in metres; the order is
  then 2.04 and 1.99 (#361).
- **Merged cut cells may share several faces with a neighbour in every
  view of the mesh.** A refined mesh gave more merged cut cells, and the
  fluid view of a conjugate case refused two cells with two shared faces
  (GEN001), which the full mesh allows (D228). The fluid view now allows
  them too.
- **The lift needs a wide fine band.** On the Schäfer–Turek cylinder the
  drag reached its range with a fine band of 0.2 D, the lift stayed 5 %
  below it until the band was 0.8 D wide: the lift comes from the whole
  near field, not from the wall cells.
- **Split cells on a wall with wall functions keep a steady run from
  settling.** `[mesh.refine]` halves a cell in all three directions, so the
  y⁺ of a split wall cell falls from 30 to 15 while the whole cell beside it
  keeps 30. On the T-junction of the quick start the run then did not settle
  (its residuals stayed near 1e-3 from iteration 75 to 250, where it was
  stopped); with the two cells on the wall left whole
  (`keep = { walls = 0.003 }`) it converges in 133 iterations. One kept
  cell is not enough: the 2:1 rule still splits it once where the cell above
  it was split twice. Keep as many cells from the wall as `levels` (#656).

<a id="immersed-layers"></a>
## Boundary-fitted layers on immersed bodies

Learned while building `[immersed] method = "layered"` (L13 stage 3):

- **Thin wall cells need a gradient limiter.** First cells are hundreds of
  times wider than high. On an SST plate the unlimited second-order scheme
  put waves into the skin friction behind the leading edge, and the run
  stalled at a k residual of 10⁻³. On an airfoil it is worse: where the wall
  turns by a degree between two cells 4 µm high and 2 mm long, the
  neighbour's centre lies several cell heights off the plane of the cell, and
  the run diverged. With the limiter of Venkatakrishnan both converge, and a
  turbulent case with layers sets it by itself. Laminar runs do not need it:
  on the coarsest Taylor–Couette mesh it raises the velocity error from
  1.95·10⁻³ to 2.70·10⁻³.
- **A box of 20 chords is too small for an airfoil's drag.** At 10° the
  lift bends the stream at the boundary, and a fixed inflow direction there
  turns part of the lift into drag. At 200 chords the
  drag was 11 % lower on the same cells. Compare two box sizes before you
  blame the wall.
- **Lift settles last.** In a box of 200 chords the residuals of the airfoil
  were below 3·10⁻⁵ after 2000 iterations on 1 mm cells, and the lift still
  rose by 2 % in the next 1500 (1.044 to 1.065) and the drag fell by 5 %. Read
  against the coarser mesh the first numbers said that a finer mesh is worse.
  Put lift and drag into the log and stop when they stand still.
- **Do not end the fine cells right behind the body.** The layers can be
  perfect while the wake falls into cells a hundred times wider: the wake
  spreads at once and the pressure behind the body drops. `layers` of
  `[immersed.refine]` counts the rings of fine cells per level; 16 instead of 6
  took 3 % off the drag of the airfoil at twice the cells.
- **Keep a planar mesh thin.** The surfaces of a 2D case are prisms over the
  depth of the mesh. With a depth of 1 m and cells of 2 mm every rule that
  compares an area with a length squared goes wrong; a depth near the size of
  the refined cells is safe. The builder now measures in the plane, but other
  tools may not.
- **A narrow strip is not a line.** Slivers of the outer cut were closed when
  their area was a small share of the faces around them. At a sharp trailing
  edge the fan has a strip a third of a millimetre wide that belongs there;
  closing it folded the cells next to it (skewness 93) and the run diverged in
  its first iteration. Look at the skewness line of the log before you change
  a scheme.

## Two-fluid bubbly flow

- **The drag partner of each phase is the other phase.** The gas row took
  its own velocity as the liquid's in the drag source and the slip of a
  bubble column came out at 1.8 m/s instead of 0.22 m/s (#368).
- **Drag that is renewed in every outer iteration swings.** K changes about
  25-fold between the Stokes value at zero slip and the distorted regime;
  renewed per iteration, the gas at a pipe inlet corner swung by ±7 m/s
  between iterations. The interphase arrays are taken once per step and
  the drag pair is eliminated exactly per cell (D353).
- **Explicit dispersion has a diffusion limit.** The Burns dispersion
  drifts the gas by C_TD (ν_t/σ_TD)/α_l ∇α. Held for a whole step it is
  stable only below Γ Δt/h² = ½; a near-wall layer of α_g ≈ 0.7 reached 4
  and α alternated from cell to cell. Halving the step did not help, no
  dispersion diverged; the dispersion is now implicit in α (D354).
- **The wall force grows as 1/y² below a bubble radius.** In 0.3 mm wall
  cells with 3 mm bubbles the Hosokawa force drove the gas at 60 m/s at
  the inlet corner and the run diverged; y is taken at least d/2 (D353).
- **Cells smaller than the bubbles pile the gas into the wall cells.** On a
  pipe mesh graded to 0.3 mm the gas filled the two wall cells (0.88);
  1.2 mm cells, about d/2.5, put the peak where it was measured.
- **Give the inlet the turbulence of a developed pipe.** With ν_t/ν = 10 the
  core of a 42 D pipe at Re 62 000 stayed nearly laminar (ν_t ≈ 10⁻⁵ m²/s),
  the dispersion was weak and k-ω broke down near the axis; ν_t/ν = 100 is
  about u_τ R/15.
- **The run's mass check of a two-fluid case is the volume of both
  phases.** The liquid mass alone changes while the gas spreads; the check
  is the boundary volume account (`phys.two_fluid_volume`). The `[balance]`
  ledger still accounts the liquid only and warns (BAL001, BAL003).
- **Wedge meshes have prisms at the axis.** A plot tool that reshaped the
  VTKHDF connectivity to eight nodes per cell failed; use `Offsets`.

## Several dispersed phases in the two-fluid model

- **A light phase hides a wrong start velocity.** The dispersed phases
  started with their terminal rise speed alone, without the liquid's start
  velocity (the phases are set up before the start field of the liquid).
  Nobody saw it: a bubble without added mass follows the drag within one
  step. With the virtual mass the first step was a jolt of the whole
  column. Check a start field with the heaviest inertia the model can
  have, and test a start from rest against the exact acceleration (MP5a).
- **An inlet that brings more volume than the start field pushes the
  whole column in the first step.** In the virtual mass test the gas
  entered at the liquid's speed plus its rise speed: the liquid jumped by
  0.012 m/s in the first step and the bubbles by three times that, which
  is the right answer to the wrong question. Let the gas enter at the
  liquid's speed when the start acceleration is what is measured (MP5a).
- **The virtual mass needs the liquid fraction.** C_VM ρ_l α_k alone
  keeps its full size where no liquid is left; the lagged pair of
  accelerations then stops converging. The force is C_VM ρ_l α_l α_k.
- **Added mass makes a nearly empty cell's momentum equation fragile.**
  The convecting flux of a phase with virtual mass is C_VM ρ_l/ρ_k (400
  to 800 for gas in water) times its own, while the time term of an
  empty cell holds only the residual fraction. Two things went wrong in
  the turbulent pipe: a face flux that turned in the outer iterations
  kept the step-start face fraction of the full neighbour (the cell's
  diagonal fell to 1/250 of its neighbours'), and the Rhie-Chow weight
  1 − D/D^s stayed near 1 because the added inertia was only in D (the
  face flux drifted 400-fold from the cell velocities). With virtual
  mass the face fraction is upwind of the current flux and d^s carries
  the added inertia. Look at one cell's row (diagonal, sink, faces) in
  the step that fails before changing time step or iterations: neither
  helped here.
- **Do not try again: fading lift and dispersion where the gas packs.**
  A smooth fade of both between 30 % and 10 % liquid made the pipe with
  virtual mass fail earlier (0.64 s against 0.77 s). The packed steam
  layer needs the continuous-phase blending of MP5e.

- **An absent phase still has a velocity, and it must not reach the
  interface.** In a cell of pure water the air carries the rise speed of
  its last bubble, in a cell of pure air the water falls at metres per
  second. Three ways it stirred layers at rest: through the distance
  weights of the face velocity (take the fractions into the weights),
  through the linear face fraction in the viscous stress (take the two
  half cells in series), and through the start fluxes, which held the
  terminal rise although the velocities had been set to zero (#526).
  Sampling has the same trap: a line interpolates α and the velocities one
  by one, and their product between an air cell and a water cell gave
  6 cm/s in a box where every cell moved at 2·10⁻⁸ m/s. Form the velocity
  of the mixture in the cells.
- **Do not weigh falling drops as part of the air.** With the density of
  the mixture in the hydrostatic jump, 0.1 % of water in the air above a
  water surface lowered the pressure there and pulled the water up; the
  growth did not depend on the time step, so it looked like physics. The
  drops load the air only through their drag. Leaving that drag out was
  wrong too: the layers came apart again and the sloshing wave grew above
  its start height (#526, D555).
- **Upwind face fractions can add up to zero.** At a sharp interface at
  rest each phase drifts towards its own side, so both upwind fractions
  come from the cell where the phase is absent, the face drops out of the
  pressure equation, and the two layers lose their link. The volume
  balance takes linear fractions with the face force (#526).
- **A wave of two layers needs phases that do not slip.** With 1 mm drops
  and bubbles the sloshing box was 5 % slow and lost half its height in
  half a swing; that was the drag of the model, not the force. Lock the
  phases (0.1 mm) before comparing with a theory of one velocity (#526).

- **"Bit for bit" includes the order of the sums of the booking.** The
  first version added the boundary volume of a step to `volume_out` once
  per step instead of once per α sub-step: the solution and every field
  were identical, but the last digits of `volume_out` differed from the
  MP4 binary. Compare the tables and the field files with the old binary
  (`cmp`, `md5sum`) before calling a refactor bitwise, and accumulate the
  running totals exactly as before (#375, D381).
- **A new phase relaxes over a length, not at once.** The inlet gas
  velocity is the liquid's plus the rise speed of one isolated bubble; in
  a mixture the slip is smaller, and the phase relaxes over about its
  momentum time times the speed (2 cm for 2 mm oil droplets at 0.5 m/s).
  A drag-balance test must start its window beyond that (the first
  version took y > 0.03 m and was 3 % off at the first rows).
- **A fixed-size argument block limits the phases.** The elimination entry
  carries its buffers for up to 8 phases in one argument block of the
  device launch (at most 4096 bytes, tested in `entry.rs`); more phases
  need a launch per group or a smaller block.
- **A boundary is an inflow for all phases or for none.** The face arrays
  have one flag per boundary face; a phase without an entry at an inflow
  boundary has α = 0 there (not a zero-gradient value), or its face
  value would copy the cell and feed the phase from the wall.

## Wall boiling in the two-fluid model

- **Mass leaves a phase at its own enthalpy.** With the exchange written as
  Γ c_p,g (T_sat − T_g) for condensing vapour, the vapour temperature of a
  B-7 run fell to −6·10²¹ K in 300 steps: that term grows the departure
  from T_sat where the vapour condenses (rate about 1200 1/s at 2 ms). The
  mass that crosses the interface leaves at its own enthalpy and arrives
  at saturation, Γ_i divides the interface heat by the enthalpy jump of
  that mass, and every exchange term damps (#373, D357).
- **Wall cells thinner than half a bubble fill with vapour.** With 0.25 mm
  wall cells in the 12 mm Bartolomei tube the wall cells reached α = 0.99
  and the run diverged; 0.5 mm cells (12 across the radius) are the MP3
  rule of about d/2 again.
- **The sudden void rise is the net vapour generation point.** The
  wall-cell void of B-7 jumps from 0.03 to 0.5 within 25 ms near x = 0.65 m.
  That is where the bulk is 38 K below saturation, the point of Saha &
  Zuber: the bulk bubble size grows with the falling subcooling, the
  condensing area falls with it, and the vapour stays. Not a numerical
  fault; it moves neither with the step nor without lift.
- **Low pressure needs a shorter step.** At 6.8 MPa the vapour made at the
  wall has about four times the volume of the liquid coming in; the
  mixture accelerates and the Courant number reached 2.5 at 1 ms, where
  the outer iterations stopped converging and the run diverged after 1 s.
  The 6.8 MPa cases take 0.5 ms, the 14.7 MPa cases 1 ms. B-9 (2 MW/m²)
  diverged even at 0.25 ms, after 1.1 s, as its void passed 0.7: beyond
  the bubbly regime of the closures, it has no case file.
- **A wall cell nearly full of vapour.** The bubbly-flow closures have no
  annular regime: a B-7 wall cell at α = 0.999 drove the liquid k to
  16 m²/s² and the pressure CG to NaN after 1 s. The phase change caps α
  at 0.95; in B-7 the cap acts in some wall cell in half the steps. The
  excess condenses and its latent heat must go to the liquid: without
  that source B-9 lost 19 % of its wall heat.
- **Backflow at the outlet.** Where the heated
  wall ends at a pressure outlet, liquid and vapour flowed back in through
  the outlet beside the wall at 1 to 2 m/s in B-9 (2 MW/m², 0.5 ms), into
  the cells that boil hardest; within one step the outer iterations
  diverged and the gas left a cell at 10⁸ m/s. `backflow = "suppress"`
  moved the failure on by 23 steps only; at 0.25 ms the run got to 1.1 s.
- **The outlet enthalpy swings.** The enthalpy out less in of
  `two_fluid.csv` swings by several times the wall heat from step to step
  while vapour patches form and condense (each changes the outlet volume
  flow at once in an incompressible model); compare its average over the
  last 0.5 s with the wall heat.
- **`fields_last_valid.vtkhdf` carries the ν_t of the failed step.** After
  a divergence, the turbulent viscosity in that file had hit its limit
  everywhere while k and ω were those of the last valid step; read ν_t from
  k/ω there, not from the file.

## Monte Carlo radiation coupled to the energy equation

- **Average only what is absorbed, never the net power.** A running mean
  of the net powers (absorbed minus emitted) holds the emission of the
  temperatures of earlier calls. In a grey gas slab of negligible
  conductivity this lag stopped a steady run at Ψ 0.518 instead of the
  exact 0.553, with the walls out of balance by 16 %. The emission is known
  exactly from the temperatures of each solve; only the absorbed powers
  need the mean (R1b, #380).
- **The residuals cannot tell when the radiation has settled.** Between
  two calls the energy converges to the sources of the last call, so a
  run stopped after two iterations with no radiation in it, or ran on at a
  residual set by the Monte Carlo noise. The stop needs the mean to settle
  (`[radiation] tolerance`) and its balance to close (`balance`).
- **With calls far apart, the running mean remembers temperatures the
  field has left.** With the adaptive interval of RA1 the calls of a
  steady slab came every 100 solves once the field settled, so the window
  of 10 calls still held the absorbed powers of the first iterations: the
  run never stopped, the gas and wall powers out of balance by 5.5 %. The
  mean now starts again whenever the emission has moved by more than the
  noise of one call since the last call (#384).
- **In an optically thick gas the noise of a call moves every cell.** With
  the FSCK and SLW tables of real H₂O/CO₂ (gallery 387f, κ up to 296 1/m)
  each cell absorbs nearly what it emits, so the noise of one call shifts
  each cell's temperature, and its emission, at random. The controller
  summed |E(T) − E(T*)| cell by cell, read that noise as a moving field,
  called at every `interval` and restarted the mean at every call: 600
  calls in 3000 iterations and no stop, the energy residual held at the
  noise (7·10⁻⁶). The change is now summed with its sign within blocks of
  about √n neighbouring cells (faces of a wall group): 20 calls, steady in
  198 iterations, the same heat to 0.2 %. Summing over whole groups
  instead also stopped the duct, but missed a front moving within a group
  and lost accuracy in the honeycomb charge (3 K against the dense
  schedule instead of about 2 K). `result.json` `radiation` `in_mean` 1 at
  the end of a run is the sign of such a restart loop.
- **A running mean whose calls each move little can still be stale.** With
  a low `change` the calls of the honeycomb charge came often, each after
  a small move, so the mean never restarted (it restarted on the move
  since the last call only) and averaged absorbed powers of temperatures
  long left: 15 to 20 K off the dense schedule. The mean now restarts on
  the drift since its first call.
- **A frozen-flow step does not reach its own tolerance with radiation in
  it.** Each call brings new statistical noise into the source, so the
  energy solves of a step run to `iterations` (20) instead of stopping at
  10⁻⁸ of the temperature span; the honeycomb channel of gallery 384 pays
  that in solves, not in radiation calls (the controller calls only when
  the emission moved).
- **Compare the bundles on a device with the same flow, not with a CPU
  run.** The transport gives the same bits on the threads and on a device
  (whole quanta, integer atomics), but a flow on a GPU differs from the
  flow on the CPU in the last bits of its temperatures, and that flips
  the whole-number bundle counts of single emitters: the two runs then
  differ by the Monte Carlo noise, not by rounding. The check of GPU plan
  G5 (`tools/check/gpu_radiation.py`) therefore runs each case twice on
  the same backend, with `[radiation] device = "cpu"` and with the
  device, and asks for the same bits there; against the CPU run it only
  reports.

## Line-by-line spectra (RA3)

- **A line list's intensities belong to 296 K and to its lower-state
  energies.** A synthetic list that gave every line the same intensity at
  296 K and lower-state energies up to 6000 cm⁻¹ produced lines 10⁸ times
  stronger at 1500 K (the Boltzmann factor exp(−c₂E″(1/T − 1/296))), κ of
  10⁹ 1/m and a Monte Carlo slab whose bundles all died in their own layer.
  Draw synthetic intensities at a hot temperature and scale each line to
  296 K with its own lower state, as a real band behaves (#383).
- **Two-grid line sums cancel to rounding, not to zero.** Where no line
  reaches, the exact profile minus its coarse interpolant plus that
  interpolant gave κ ≈ −10⁻²⁰, and a negative optical depth stopped the
  exponential integral. The sum is clamped at zero (#383).
- **Compare band models with the line-by-line slab over the same band.**
  A line-by-line grid covers a finite band; its black walls and gas emit
  only there. FSCK tables normalised to σT⁴ would put the energy outside
  the grid into the k = 0 window and shift every wall flux. The FSCK of
  `lbl::kdist` normalises to the Planck integral over the grid; a WSGG fit
  normalised to σT⁴ is fine, its transparent window takes the rest (#385).
- **FSCK in a slab between 600 and 1800 K misses the cold layers.** With
  the synthetic gas the wall fluxes come out 6 to 10 % low whatever the
  reference state, the hot core within 5 %: the spectrum is not correlated
  over such a temperature range. Do not tune the reference state to hide
  it; the multi-scale form (RA4) is the remedy (#385).
- **SLW with a few grey gases over a wide cross-section range swings.**
  With 1 to 3 gases between 10⁻⁵ and 100 m²/mol the cells are decades
  wide and the slab wall flux misses by −62 to +109 %; from 7 gases on it
  settles within 1 % of FSCK. Choose the number of gases from a
  `convergence` sweep, not from a published default, and narrow the
  cross-section range to the gas before cutting gases (#386).
- **k-distribution tables: do not interpolate the logarithm in the mole
  fraction.** Between two mole fractions k(g) grows nearly in proportion to
  x, and log-linear interpolation in x put the slab wall flux 3.5 % low;
  linear in x and log-linear only in T keeps it within about 1 %. And the
  walls are look-ups too: a table that starts above the coldest wall
  temperature clamps every wall emission, so start the temperature axis at
  or below the coldest wall (#387).

## Interfaces are inside the domain

Found with the FSCK duct (RA4) and the flue-gas channel, 2026-11-30:

- The temperature summary of a conjugate case lists each interface as a
  row next to the boundaries (`interface-<region>`), for the report. The
  energy is solved on the full mesh, so an interface is an interior face:
  a ledger that books such a row as a boundary counts the interface heat
  once, from one side, and reports it as an imbalance. Book interfaces as
  internal pairs (both sides) and close a domain account on true
  boundaries, sources, work and storage only. A case where fluids and
  solids alternate in series (the concentric pipes) hides the mistake,
  because the one-sided rows nearly cancel; test on a case with one solid
  between the fluid and an outer boundary.
- The energy equation is weighted with ρ c_p, so its face coefficient is
  the conductivity k, not ρ Γ: k (T_w − T_P)/d_n is already W/m². Code
  written for passive scalars (divide by ρ for the kinematic flux) gives
  1/ρ times the heat flux on the temperature.
- `hdf5-metno` with only the `static` feature builds HDF5 without zlib:
  every deflate-compressed dataset (h5py `compression="gzip"`, VTK's
  compressed VTKHDF) fails to read with "can't open directory …/plugin",
  which looks like a plugin path problem. Keep the `zlib` feature on, and
  test readers on files written by others (`tests/data/vtkhdf/h5py`).

<a id="all-speed-shocks"></a>
## Shocks in the all-speed form

Found in stage AS3b of step 33 (the hybrid flux, 2026-12-04; numbers in
[the step page](requirements/step33-all-speed-compressible.md), section
9.5):

- **A sensor that follows the iterate cycles with it.** The blending of
  the shock flux is computed from the fields of each outer iteration, and
  the fields answer: a face at the edge of a shock went on and off in a
  cycle of two iterations (a steady nozzle that never converged; time
  steps whose mass account stayed open at 10⁻⁶). In a steady run the
  blending is relaxed between iterations; within a time step it only
  grows. A relaxation alone did not stop the cycle in a time step. Any
  new switch on the iterate (a limiter, a sensor, a model switch) needs
  the same care, and the test for it is the mass account of every step
  (BAL001), not the result at the end, which looked fine.
- **Mark cells, not faces.** With the compression of each face as the
  gate, the faces along a plane shock carried no flux and the shock broke
  up along its length (the plane nozzle failed after 130 iterations). A
  one-dimensional check cannot show this: run a new flux on a plane case
  before fixing its form.
- **Not to try again** (each measured on the nozzle and the Sod tube):
  the largest wave speed |u_n| + c as the speed of the shock flux (shocks
  of 10 to 14 cells), limited linear reconstructions for its jumps (half
  of the ringing stays), the compression alone as the sensor (weak shocks
  smeared over ten cells), the pressure switch alone (ringing left, or
  the rarefaction smeared).
- **A time step with a shock must be converged.** Three outer
  iterations, fine for sound waves, leave the mass account of the steps
  of the Sod tube open at 3·10⁻⁴ (BAL001, and the run fails with the mass
  that left); six close it to 3·10⁻⁶. Give the steps a tolerance
  (`outer_tolerance = 1e-8`, up to 25 iterations). What stage AS3b found
  beyond that (the shock 20 cells from its place with three iterations,
  a negative pressure with four to six, a momentum relaxation of 0.7 as
  the cure) was the defect that stage AS4c fixed
  ([Restart and time steps of the all-speed form](#all-speed-restart)):
  the relaxation is no longer needed below an acoustic Courant number of
  about 3.
- **Regions do not run with the all-speed form yet**, so two start
  states come from `[analytic] type = "shock-tube"` with `from_analytic`.
- **The pressure of a line output is relative** to the operating
  pressure; the fields file holds the absolute one. A comparison with an
  exact solution adds the operating pressure of `case.resolved.toml`.

Found in stage AS3c (the supersonic inflow, the wedge and the expansion
corner, 2026-12-05; section 9.6 of the step page):

- **A weak oblique shock cycles with its sensor, and relaxation does
  not stop it.** On a wedge of 10° at Mach 2 the pressure switch of the
  shock cells lies on the ramp of the blending function; the blending and
  the shock drive each other in a cycle of about 22 iterations and the
  residual stays at 10⁻³. Not to try again (each measured): a relaxation
  of the blending of 0.1 or 0.02, one that falls with the iteration
  count, hysteresis of the thresholds (one factor converged, two others
  stalled at 3·10⁻⁵ to 6·10⁻⁵), a relaxation that follows the residual
  (it converges, but leaves the shock flux on 150 cells away from the
  shock), a larger threshold (0.02 converges with the flux nearly off:
  29 % overshoot), and freezing the blending as soon as it disagrees
  little with its target (thirteen holds and releases, no convergence).
  What works: hold the blending when the residual has made no progress
  for 200 iterations and the marked faces are still largely the same.
  With 100 iterations the plane nozzle, which converges by itself, was
  held too early and then stalled: a hold must not act on a run that is
  still converging slowly.
- **The multigrid of the pressure equation does not fit supersonic
  flow.** The pressure matrix is then ruled by convection; BiCGStab with
  the aggregation multigrid of its symmetric part is three times slower
  than with the Jacobi preconditioner, and on a finer mesh the solves
  stopped at the default `max_iter` of 100 without a word and the run
  failed in its sixth iteration with a pressure that is not a number.
  Supersonic cases set `[solver.pressure] preconditioner = "jacobi"` and
  a `max_iter` above the number of cells along the flow, until the
  solver chose both itself (stage AS5, see "Pressure solves of the
  all-speed form"). A pressure
  floor did not help (the whole field was wrong, not a few cells). When a
  run fails early, look at `pressure_solves_at_limit` first.
- **Pressure solves at their limit make a steady start chaotic.** The
  plane nozzle with the hybrid flux converged here and stopped with
  CMP003 on the maintainer's Mac (the last bits of another machine);
  a start velocity of 19.999 m/s in place of 20 did the same here. A
  third of its pressure solves stopped at the limit of 100 iterations
  (the supersonic part needs up to 274). A smaller pressure relaxation
  or the Jacobi preconditioner with 300 iterations only moved the
  failure to other starts; with `max_iter = 1000` every start converged
  in the same number of iterations to the same flow. Before calling a
  case robust, run it from a few perturbed starts (`--set
  initial.velocity=[19.999, 0, 0]`), and keep `pressure_solves_at_limit`
  at zero in steady cases. Since stage AS5 the solves go on past the
  limit and `max_iter = 1000` is gone from the files.
- **A check on boundary values must not hide a run that has diverged.**
  The first version of the inflow check (CMP011) read a temperature that
  was not a number and reported "subsonic (lowest Mach number inf)". It
  now leaves a non-finite value to the error of the run itself.
- **Start an expansion corner from the potential flow.** From a uniform
  field the flow can leave the turned wall in the first iterations.
- **Limiters of the velocity gradient do not smooth the ripples behind
  an expansion fan** (Venkatakrishnan, Barth–Jespersen: the run stalls at
  5·10⁻⁶ to 9·10⁻⁶ with the same ripples), and without the limiter of the
  face density the run fails (CMP003 in iteration 39).

<a id="all-speed-moving-mesh"></a>
## Moving meshes with the all-speed form

Found in stage AS4 of step 33 (2026-12-05; section 9.7 of the step page):

- **Everything that looks at the direction or the speed of the flow
  through a face must take the flux relative to the face.** In the
  all-speed form that is more than the convection: the upwind cell of the
  compressibility term of the pressure equation, the upwind cell of the
  flux correction, the upwind-biased face density and its limiter, and
  the Mach number of the shock sensor. A face that moves with the gas is
  a low-Mach face however fast both are. The free-stream check on a mesh
  that swings faster than sound exercises all of them.
- **Take the old total energy with the old volumes.** The flow is
  rebuilt on the moved mesh before the step starts; the total energy of
  the start of a step computed then was off by p ΔV.
- **The work of the pressure on moving faces needs the face pressure,
  and the same one on both sides.** d(pV)/dt of a cell less Σ p_f Ḟ_f:
  with the cell pressure in the second term the work of a face would be
  counted differently by its two cells, and a uniform pressure on a
  swinging mesh would not give zero. With p_f − p_P the uniform state is
  exact (the swept volumes add up to the change of the volume) and the
  work of an inner face cancels between its cells.
- **A piston that starts at once leaves its first cells wrong for good.**
  A velocity jump of the wall at t = 0 leaves the cells next to it too
  warm (9 to 13 K at a piston pushed in at 200 m/s; 8 K and 35 m/s too
  slow at one pulled away at 150 m/s). Those cells move with the gas, so
  nothing is convected through them, and the pressure, which is right,
  does not correct a temperature. It is the wall heating of Noh (1987),
  a property of the equations discretised without heat conduction, not a
  defect of the moving mesh: do not tune the scheme for it. Checks start
  the piston smoothly or read the solution away from it.
- **The table of a run is the sum of step rates, not a difference of
  states.** With BDF2 the storage rate of a step is not (E_new −
  E_old)/Δt, so Σ Δt × rate differs from E_end − E_start by half of
  (last change − first change): 0.30056 J against 0.30021 J for the
  compression of the closed cylinder. Every step closes and the table
  closes; a test that compares the work of a wall with the change of the
  total energy of the fields must run BDF1, where the two are equal to
  round-off.
- **A closed tube with a shock has a first law in which nothing crosses
  the boundary** while enthalpy, kinetic energy and −pV exchange 100 W
  among themselves. A balance of 10⁻⁷ W measured against the boundary
  terms (all zero) is a false alarm (BAL004): the scale of the table of
  the total energy includes its largest storage row.
- **A weak sound wave has storage rows that cancel as well.** In a pulse
  of 100 Pa in a closed tube (`sound_pulse_tube.toml`) the compressed
  cells and the expanding ones exchange 0.43 W, and every row of the
  table is their difference, 10⁻⁹ W. What three outer iterations leave
  open, 5.6·10⁻¹¹ W, is 4.6 % of those rows and 1.3·10⁻¹⁰ of what the
  cells do: a second false alarm (found by the whole check script, not
  by the tests of the stage). The scale therefore also includes Σ |q| V,
  the source of the total energy summed over the cells without sign; the
  table lists it inside as `exchange between the parts, Σ |q| V`. Do not
  widen the tolerance for such a case: the scale is what was wrong.
- **The flux relative to a moving wall is not exactly zero.** The mass
  flux of the wall takes the density of the boundary of the current outer
  iteration, the grid flux the face density of the last refresh; what is
  left (2·10⁻⁹ of ρ u A at the pushed piston) shows as a tiny `convected
  enthalpy` of the wall in the first-law table. It is the tolerance of
  the outer iterations: do not assert zero, assert it small against the
  work.
- **Snapshots of a tube for a picture over place and time must be close
  enough in time.** With a snapshot every 20 steps the shock moved eight
  cells between two of them and the interpolated map showed a saw-tooth
  along the shock; every 5 steps (two cells) it is a line.

<a id="all-speed-restart"></a>
## Restart and time steps of the all-speed form

Found in stage AS4c of step 33 (2026-12-05; section 9.8 of the step page):

- **When the density of a cell changes, its velocity must change with
  it.** The time term of the momentum equation is conservative, so the
  predictor gives the velocity that belongs to the density of that
  moment. The pressure correction changed the density and corrected the
  velocity by −D ∇p′ only: for one outer iteration the cell had a
  momentum, and a kinetic energy in the total energy, that it does not
  have. In smooth flow nobody sees it. At a shock that moves through
  supersonic flow the outer iterations diverge (an eigenvalue of
  −(g + √(g² + 4g))/2 with g = (γ − 1) M²: above one from Mach 1.12, 2.3
  at Mach 2). The momentum relaxation of stage AS3b hid it in the shock
  tubes, where it was taken for the cure, but not on the wedge at Mach 2
  (a growth of 1.3 to 1.4 per iteration with 0.7). The velocity is now
  divided by 1 + σ ρ′/ρ after the density refresh, σ the share of the
  time term in the momentum row. Any new place that changes the density
  inside a time step (a real-gas state, a species source) must go through
  the same call (`Flow::compressible_momentum`).
- **Find such a defect with a one-cell model before trying settings.**
  Settings (relaxations, more pressure correctors, smaller steps, the
  other flux) did not find it; the 3 × 3 matrix of δp/p, δρ/ρ, δu/u of
  one cell gave the growth factor that the wedge showed (1.42 against
  1.3 to 1.4) and the cure.
- **Under-relaxed boundary values belong in the restart file.** The
  Mach number of the inflow through a total-pressure inlet is relaxed
  between steady iterations; a continuation without it took 59 % more
  mass through the inlet of the nozzle in its first step. The same holds
  for the boundary coefficients of the temperature (the density of a
  boundary face follows the static temperature of the last iteration,
  not the given total one): the first face flux after a load reads them
  before any solve has rebuilt them. A bit-identical continuation of a
  steady run finds each of these; a test that only looks at the result
  of the continued run does not.
- **Compare end states with end states.** `restart.h5` is written after
  the update of the output, `restart_NNNNNN.h5` before it; the two differ
  for the same step. The comparison runs the case once to the end and
  once from a file written on the way, and compares the two files of the
  end and the two field files.
- **No pressure relaxation in a time step.** A case that goes on from a
  steady file inherits `[solver.pressure] relaxation = 0.3`; the
  continuity of its steps then stays open at 3·10⁻³. Set it to 1.0.
- **A closed domain has no boundary flow to measure a mass error
  against.** The continuity of the report divided round-off by the
  storage of a steady flow, which is zero: −1.5·10⁻³ and a failure for
  the lid cavity. The scale of a domain without a pressure boundary
  includes the mass flow that circulates (Σ ρ |u| V/L). Do not raise the
  limit for such a case.
- **Flat cells set the acoustic Courant number.** The cells at the
  throat of the nozzle are 0.5 mm high and 2.5 mm long; a step that gives
  3 along the nozzle gives 12 to 13 across them. Above about 3 the outer
  iterations of a step with a shock need the momentum relaxation (0.7)
  again: the vessel fails without it at 5 µs and runs with it at 10 µs.
- **On one row of cells the multigrid of the pressure equation costs
  more than it saves.** 92 % of the vessel run went into it; the Jacobi
  preconditioner with `max_iter = 300` is ten times faster with the same
  result. Since stage AS5 the solver finds it by itself at every rebuild
  of the multigrid.
- **A valve that opens at once rings.** The vessel keeps a wave with the
  period of its acoustic time (0.75 ms) for milliseconds; a law for a
  vessel at rest is compared from a time at which the ringing is small,
  with the state of that time as its start, not from t = 0.

<a id="all-speed-ranks"></a>
## The all-speed form on several ranks

Found in stage AS4d of step 33 (2026-12-05; section 9.9 of the step page).
The rules of [the MPI steps](#multi-rank) and of [property solves on
ranks](#property-solves) hold; these are the ways they were broken:

- **A loop over faces that adds to owner and neighbour gives other bits
  on ranks.** Every own cell lists its faces in the order of the whole
  mesh, so a sum per cell over `cell_faces` has the bits of one rank; a
  face loop adds the same parts in the order of the local faces (inner,
  processor, boundary), which differs in two and three dimensions. The
  filling tube differed on two ranks from step 5 (10⁻¹² in the energy
  residual). Compute the part of every face once into a face array and
  add it per cell in the face order of the cell (`add_by_cell` in
  compressible.rs). On one rank the order is that of the face loop, so
  nothing changes there.
- **A face loop also miscounts periodic faces.** A periodic face is
  stored once per side and listed by its owner only; a loop that adds the
  neighbour part counts it twice. The per-cell sum has no such case.
- **A face between ranks needs the reconstruction of the other cell.**
  Not only the cell value: the gradient and the limited value at the face
  (three components and one value per field) go through a cell buffer
  and the halo exchange (`reconstruction_with_halo`). The kinetic energy
  of a halo upwind cell taken as its cell value was the cause of the
  difference above.
- **A rank-local decision before a collective call stops the run.** A
  rank that kept a shock flux in its restart and one that did not issued
  different gathers ("gather: the parts do not match"); a pressure matrix
  that changed on one rank only gave "expected i64 values from 2". Take
  the decision on the values of all ranks (`comm.max` of a flag) before
  any collective call that depends on it.
- **A host sum that the balance reads must be a sum over all ranks.**
  `phys.mass_rate` was the sum of one rank, so the mass account of the
  balance on ranks read −6.7·10⁻³ instead of −3·10⁻⁹ (the low-Mach
  variable density had the same defect). Use `comm.sum_exact`.
- **A solver rebuilt on ranks has new buffers.** A deforming mesh on
  ranks rebuilds the solver in every step; state that holds a device
  buffer (the halo buffer of the all-speed state) must take the one of
  the new solver, or it writes into a buffer of the old device. Host
  arrays handed over need their halo too (the temperatures).
- **Ranks cost halo exchanges.** The all-speed form exchanges about ten
  small halos more per outer iteration than the low-Mach form; on a few
  hundred cells ranks are several times slower than one rank. Do not
  quote a speed-up for a small case; tuning is solver-speed work (ask
  first).

<a id="all-speed-real-gas"></a>
## A real gas in the all-speed form

Found in stage AS4b of step 33 (2026-12-05; section 9.10 of the step
page): a cubic equation of state (Peng–Robinson, Soave–Redlich–Kwong) in
place of the ideal gas.

- **A secant heat capacity is no heat capacity for a real gas.** The
  implicit part of the energy of the shock flux took
  (h_N − h_P)/(T_N − T_P). With a real gas h depends on the pressure as
  well; across a jump of the pressure with nearly equal temperatures the
  secant takes any size and sign, and the outer iterations crawl
  (contraction 0.9 per iteration, the mass account of seven steps of the
  CO₂ tube left at 9·10⁻⁶). Take the c_p of the real gas as the
  coefficient of an implicit split; the split is exact at convergence
  with any coefficient, so only the convergence changes.
- **Do not count a departure twice.** The temperature equation carries
  the real c_p in its deferred correction already (c_p,dep ΔT of the
  second-order part). A face value of h − h^ig reconstructed from the
  cells counts that part again: the total enthalpy of the nozzle drifted
  by 6·10⁻⁴ of h₀. Take the departure at the upwind temperature and the
  reconstructed pressure.
- **The root of the lower Gibbs energy can be the liquid.** Below the
  critical temperature and above the vapour pressure of the equation the
  stable root is the liquid one; a gas solver that takes it jumps to the
  liquid density and fails later with a negative pressure. The all-speed
  form takes `cubic::Gas::gas_state`, which has no state there, and stops
  at once with CMP009. A liquid can also have only one root: above the
  largest pressure of the spinodal the isotherm crosses its liquid branch
  alone (CO₂ at 280 K and 6 MPa), so "one root" does not mean "gas" below
  the critical temperature; the kernel calls a single root a liquid where
  its volume is below the critical volume of the equation. An expansion cools the gas: check that the
  isentrope of the coldest state stays on the gas side
  (`tools/plot/real_gas_exact.py` finds the same CMP009 with an error).
- **New per-boundary rows of the ledger must be gathered on ranks.** The
  rows of the convected departure were summed in the order of the local
  faces: `balance.csv` on two ranks differed from one rank at 10⁻²⁹ in
  E_in and E_out. Every new per-face part of `EnergyParts` goes through
  `g.boundary` in `scalar.rs` like `kinetic_flow`.
- **An ideal-gas solution is not the reference of a real gas.** The
  `[analytic] type = "shock-tube"` table is an ideal-gas Riemann
  solution; with a real gas it holds the start states only, and the
  solver computes no error norms against it. Compare with the exact
  solutions of the same equation of state (`tools/plot/real_gas_exact.py`).
- **A gas at rest gives false alarms** (any gas): the relative accounts
  of a closed domain whose flow is zero divide round-off by round-off
  (BAL001, BAL004; the check of the net mass flow until stage AS7, which
  gave the continuity a floor), and every step runs
  to the limit of its outer iterations. Not fixed; a stationary contact
  is judged by its pressure and velocity (5·10⁻¹² and 10⁻⁹ m/s for CO₂
  between 320 and 450 K at 10 MPa).

<a id="all-speed-pressure-solves"></a>

## Pressure solves of the all-speed form

From stage AS5 of step 33 (the solver's own choice of the preconditioner
and of the iterations; `crates/foehncraft-flow/src/compressible.rs`).

- **A restarted BiCGStab can end worse than it started.** The first
  version went on past `max_iter` in rounds and stopped when a round
  made no progress: two solves of the plane nozzle still ended open,
  because the round that made none had also moved the iterate away from
  its best. Keep the best iterate (`State::best`), go on from the
  current one, and take the best back only at the end or when the
  multigrid stalls. Then every start of the plane nozzle converged.
- **Decide on counts and residuals, never on timings.** The choice
  between Jacobi and the multigrid compares iterations (four Jacobi
  iterations count as one of the multigrid), so a run takes the same
  path on every machine and every rank takes the same decision; the
  timers only report. A choice by measured seconds would break the
  restart and the ranks bit for bit.
- **Try the cheap preconditioner first, and keep the iterate.** At each
  rebuild point Jacobi gets the budget of four times the multigrid
  iterations measured since the last rebuild; if it does not converge,
  the multigrid is set up and goes on from the Jacobi iterate, so the
  trial costs no more than that budget. The measured number goes into the
  restart file (`all_speed_multigrid_record`), else a continued run tries
  with another budget.
- **A tiny `max_iter` no longer makes a run diverge.** With `max_iter = 2`
  the wedge used to fail in its third iteration; now it runs. A test that
  needs CMP003 from unconverged solves needs a start the solver cannot
  recover from (`max_iter = 1` with a uniform start field).
- **A changed preconditioner moves a start that is on the edge.** The
  nozzle with a back pressure of 0.15 p₀ (just below the 0.21 p₀ of a
  shock at the outlet) passes a shock near the outlet in its first 60
  iterations; from 20 m/s it converged with the solves of stage AS4b and
  failed (a negative pressure, CMP003) with those of AS5, and the AS4b
  solves failed from 19.999 and 19.9 m/s instead. The test now takes
  0.05 and 0.1 p₀, which converge from every start tried. A test that
  fails after a change of the linear solves: first run it from a few
  perturbed starts with the old binary too.
- **The GPU is not the CPU bit for bit.** The block sums of a GPU change
  the last bits; the all-speed form on `cuda` is compared to the CPU to
  10⁻³ of the range of each field (`tools/check/gpu_same.py`), and a
  steady run with a shock may need a few outer iterations more or less.
- **A switch amplifies the last bits.** Where the blending of the shock
  flux flips in a cell, the shock moves by a fraction of a cell: a
  change of the inflow of the wedge by 2·10⁻¹⁶ moved up to 0.26 of the
  range in 1000 of its 5400 cells (its blending is held, so the steady
  field depends on the path), and the GPU run differed as much. Before
  calling a CPU–GPU difference a defect, perturb the CPU run in its last
  bit (`--set` a boundary value one ulp off) and compare the two CPU
  runs; judge such cases by their exact solutions.
- **A check band at the edge of a case fails on another machine.** The
  pushed piston kept the mass account of each step below 10⁻⁸ with 30
  outer iterations, but at 3·10⁻⁹ to 9·10⁻⁹ depending on the last bits;
  on the GPU one step went above (BAL001). 40 iterations bring it to
  3·10⁻¹⁰. A margin of less than ten under a band is a case setting to
  fix, not a pass.

<a id="all-speed-species"></a>
## Species mixtures in the all-speed form

Found in stage AS7 of step 33 (2026-12-09; section 9.12 of the step
page): hydrogen and air as a species mixture, with and without a
reaction.

- **BDF2 and a reaction that uses up a species within one step.** The
  chemistry sub-step hands the flow a source held over the step; BDF2
  extrapolates with it, the mass fraction of the species that runs out
  overshoots below zero, and the reactor clips it, which makes elements.
  The closed hydrogen vessel ended 159 K too hot with 9 % too much
  pressure and 0.019 too much water. With `[time] scheme = "bdf1"` it
  ends on the exact equilibrium (to 10⁻⁴ K). Take BDF1 where the
  chemistry is faster than the time step; judge a reacting case by its
  element accounts.
- **Mass fractions at a contact with a large density ratio.** At the
  hydrogen–air contact (density ratio 14) the limiter of Venkatakrishnan
  let mass fractions 10⁻⁴ out of [0, 1], MLP 10⁻³;
  `[solver.scalar] limiter = "barth-jespersen"` keeps them to round-off
  (−3·10⁻¹³). The shock flux of the species is implicit with a
  positive coefficient and does not cause it; the reconstruction does.
- **The middle of a smeared contact depends on what you measure.** With
  a density ratio of 14 the middle of the jump of the hydrogen mass
  fraction lies 2.7 cells behind the exact contact and that of its mole
  fraction 1.8 cells ahead. Neither is an error of the contact speed
  (the velocity is right to 0.3 %); `tools/plot/two_gas_tube_exact.py`
  prints both.
- **A closed domain starts at `[initial] pressure`.** The all-speed form
  of a closed domain started at the reference pressure (1.01325 bar), so
  a vessel meant to be at 1 bar held 1.3 % more mass. Fixed in AS7; the
  low-Mach form keeps its reference value.
- **A vessel at rest and the continuity of the run.** Nothing flows
  through the walls and nothing circulates, so the continuity was
  scaled with zero and the run failed with "net mass flow" while every
  step closed its mass to 10⁻¹². The scale has a floor of 10⁻⁶ of the
  mass per step. BAL001 and BAL004 of a gas at rest stay (see
  [A real gas](#all-speed-real-gas)).
- **The non-conservative storage of a mass fraction loses species.**
  The rows ρ (a₀Y + a₁Yⁿ + a₂Yⁿ⁻¹) − Y ∇·ṁ of the low-Mach stages miss
  Σ_k a_k (ρ_k − ρ)(Y_k − Y): not harmless even at low speed. Where a
  shock meets a contact the hydrogen tube gained 6·10⁻⁵ of its hydrogen
  while its mass stayed to 3·10⁻¹¹, and in the low-Mach form a
  hydrogen–air contact carried at 10 m/s drove the air behind it between
  3 and 19 m/s from one step to the next (the mass of the cells and their
  equation of state disagreed every time the contact entered a cell).
  Check the mass of each species, not only the total, and the velocity
  behind a moving contact over time, not only at the end. Every form
  adds the sum since stage AS8c (all-speed since AS7).
- **Too hot where two gases mix.** An energy equation that convects the
  enthalpy of the upwind composition while the species convect their
  second-order face values books a different enthalpy than the species
  carry: a hydrogen–air contact moved at 100 m/s left the air next to it
  48 K too hot, and Barth–Jespersen on T too made it worse (621 K); in
  the low-Mach form 27 K at 10 m/s. The energy now convects
  h_s(T_U, Y_f) with the species' own face values in every form (step
  page sections 9.14 and 9.16). Test any change of the species or energy fluxes with a
  moving contact of two gases at one pressure (exact: nothing changes;
  `hydrogen_air_contact_keeps_its_temperatures`), at two different
  temperatures: at equal temperatures near 298 K the enthalpies of the
  gases nearly agree and the error does not show.
- **An interpolated face density at a contact of two gases.** The
  continuity moves ρ_f u with ρ_f interpolated between hydrogen and air,
  the species move the composition of their face values: the cell gets
  the mass of one gas with the species of the other, and the pressure
  answers with waves (±1.7 % of the pressure and ±15 % of the velocity at
  100 m/s). The face density takes the molar mass of the species' face
  composition since stage AS8c. Take the upwind side of that composition
  from the flux at the step start: with the current flux a contact face
  whose flux nearly vanishes flips its upwind cell between outer
  iterations, and the first step of the hydrogen tube never converged.
- **Do not add the composition part of the shock flux twice.** The
  explicit part of the energy's shock flux (`Flow::shock_energy`)
  already takes h_s(T, Y) of both cells; a second composition term in
  the h-form correction let the hydrogen cylinder stop with BAL001 at its
  outer-iteration limit.
- **The pressure-based flux does not run the hydrogen tube.** Without
  the shock flux the tube of 10 bar hydrogen against 1 bar air stops
  with CMP003; take `[compressible] flux = "hybrid"` for any shock that
  meets a contact of two gases.

<a id="all-speed-turbulence"></a>
## Turbulence in the all-speed form

Found in stage AS8 of step 33 (2026-12-09; section 9.13 of the step
page): k-ω SST on a flat plate at Mach 0.2 and 0.8 and in the transonic
diffuser of Bogar, Sajben & Kroutil.

- **Thin wall cells on a curved wall.** The diffuser meshes with
  vertical lines and wall cells of 10 to 50 µm diverged in the first or
  second iteration at the upper wall where it curves into the throat:
  with SST, laminar, with slip walls and even in the low-Mach form, so
  the mesh, not the model. Two things skew such cells by many cell
  heights: vertical lines on a sloping wall shift the centres of
  neighbouring wall cells by the slope times their length, and along a
  wall of the curvature κ the centres of two cells of the length Δx lie
  κΔx²/4 off the line between them. Let the lines meet the wall at a
  right angle and keep Δx ≤ √(h₁/κ) where the wall curves (h₁ the first
  cell height): `examples/meshes/sajben.py`, function `along`; skewness
  at most 0.24. A mesh with a first cell of 0.2 mm ran before, which
  hid it. Starting from a potential-flow field does not help (the run
  still diverged).
- **Which algorithm.** The plate at Mach 0.8 does not converge with
  SIMPLEC (its residuals rise again after 400 iterations; with a
  symmetry top it stops with CMP003 ahead of the leading edge); the
  coupled algorithm converges in 906 iterations. The diffuser is the
  other way round: the coupled algorithm gives NaN in its fifth
  iteration, SIMPLEC with `[solver.pressure] relaxation = 0.3`
  converges in about 2 550. Try both before changing the mesh or the
  model.
- **The modified pressure.** The low-Mach forms solve p + ⅔ρk; the
  all-speed form solves the static pressure and leaves ⅔ρk out
  (`Turbulence::modified_pressure_factor` is 0). Code that turns the
  solver's pressure into the static one, or back, must take that factor,
  never ⅔ directly.
- **Comparing with the measurements.** The measured wall pressures of
  the diffuser are not in the repository and a comparison with them needs
  the maintainer's decision first (A10 of the step page); the checks use
  the normal-shock relations and the plate correlations only.

## Starting steady all-speed runs (the step per cell)

Found in stage AS9a of step 33 (2026-12-09; section 9.15 of the step
page): a strong under-expanded jet started from still air.

- **One limited cell must not brake the run.** A ramp of the Courant
  number that also held every cell back while any cell was limited kept
  the jet at Co 2 for 500 iterations because of one cell at the outlet.
  Cut the step of the limited cell alone.
- **The reference speed needs a cut-off, and not a whole one.** With the
  local flow speed alone the still air round a jet takes steps a hundred
  times those of the jet and is clipped at 5000 K within a few
  iterations; with the largest speed of the run as the cut-off the thin
  wall cells of a boundary layer take that speed across their thin side
  and a flat plate needs more than twice the iterations; with a tenth of
  it the still air cools to 237 K. 0.3 of the largest speed keeps both.
  The first iteration knows only the speed of the start field: the
  pressure jump of a face (√(δp/ρ), also towards a boundary's pressure)
  gives the sound to a total-pressure inlet that opens onto still gas.
- **Store the total enthalpy, not h.** An energy row whose pseudo-time
  storage holds h alone runs ahead of the momentum rows that accelerate
  the gas: the jet reached three times its total temperature. The
  kinetic part K − Kᵏ goes in as a source with the same step as the
  momentum rows, which is also why the step on the energy alone (with
  SIMPLEC's relaxation on the momentum) diverged.
- **Sums per cell in the cell's order.** A per-cell sum of face values
  added in the order of the faces is not the same bits on several ranks;
  sum over each cell's faces (`add_by_cell`). A host decision before an
  upload must be the same on every rank (the upload swaps the halo): the
  first positivity uploaded only on the ranks that changed a value, and
  the halo exchange of the ranks no longer matched.
- **SIMPLEC keeps its relaxation.** Its under-relaxation is already a
  step per cell; the step on top made its shock cases two to three times
  slower.

Found in stage AS9b (2026-12-09; section 9.17 of the step page): the same
jet on meshes of 171 400 and 381 500 cells.

- **A fine mesh does not start from rest.** Whatever the acoustic Courant
  number (20, a ramp from 5, or 5 throughout), the starting vortices of a
  jet that opens into still air either empty their cores (16 K, near
  vacuum) or stay beside the nozzle for hundreds of iterations. Converge
  a coarse mesh and start the fine one from it (`[initial.from]`).
- **Do not tie the acoustic ramp to the residuals.** Those of a jet start
  fall by a factor of 100 in 60 outer iterations: a ramp that follows
  them is at its end before the jet has left the nozzle. Count outer
  iterations.
- **Do not ramp the acoustic Courant number by default.** A ramp from 5
  to 20 over 500 outer iterations kept the low-Mach and transonic counts
  but cost the supersonic nozzle of the coupled check 322 outer
  iterations instead of 178, and a jet 500 more: a run that converges
  inside the ramp pays for all of it. It is off unless
  `courant_acoustic_start` is given.
- **ω at a turbulence front in still air.** ω falls to its floor there,
  and the explicit positive cross diffusion of SST then grows it without
  a bound (10¹⁷ in one run). Bounding the turbulence step where the gas
  is at rest was not enough: the same happened in hot fast gas. Taking
  the term by its tangent (S_u = 2 CD, S_p = −CD/ω*) was.
- **The shock flux must see the shock crossings on an axis.** On the finer
  mesh the oblique shocks of the shock cells stay below the default
  pressure switch (0.005) where they cross on the axis; the gas there
  loses entropy and runs away within 250 outer iterations in second
  order. `[compressible] blending_threshold = 0.001` keeps it. A gas
  whose entropy falls below that of every inflow is the sign to look for.
- **A steady check by the shock positions, not the residuals.** The
  coarse plume at 3000 outer iterations had residuals of 10⁻⁴ and looked
  converged; its shock cells behind x = 0.86 m moved on for another 2000.
  (The plume had no steady state to reach: see the next point. With the
  turbulence of the entering air given the same case goes to 10⁻⁷.)
- **A mixing-limited reaction has no reverse** (reacting afterburner,
  2026-12-25). The eddy dissipation model without its Arrhenius cap ran both steps
  of the CO oxidation at the mixing rate; the CO₂ of lean exhaust gas
  then came apart at 1000 K and cooled the gas by 200 K, long before any fuel.
  Look at a run without fuel first: nothing may happen there.
- **Thrust does not show the flame at a fixed throat** (same case). At a
  given total pressure the mass flow falls as 1/√T₀ and the exhaust speed
  rises as √T₀: 89.3 kN out, 88.9 kN lit. Compare at one air flow.
- **Total temperature from the local c_p is wrong by 2 %** when the gas
  has cooled from 1000 to 550 K in a nozzle: c_p falls on the way. Integrate
  c_p(T) (`total_temperature` in `tools/plot/afterburner.py`).
- **Air that enters through an open boundary needs its own turbulence**
  (stage AS9, 2026-12-25). A jet draws surrounding air in through the
  pressure boundaries of its box. Without `k` and `omega` (or an
  intensity) there, the entering air takes the turbulence of the cell
  behind the face, and that feeds itself: ν_t of the still air grew to
  1 m²/s, 60 000 times its viscosity, and the Mach disk of a round jet
  stood 10 to 19 % too far downstream. Nothing fails and the residuals
  look normal; look at `nu_t` in the still gas. Give every outside
  boundary its values (`examples/cases/flow/underexpanded_round_jet.toml`).
- **A scalar that enters with the value of the cell has no level**
  (stage AS10a). Where fluid enters through an outlet without a value for
  its scalars, nothing outside fixes them, and a steady solve can grow
  until the numbers overflow. Such a run once passed as converged,
  because a finite residual over an infinite scale is zero. Give the
  value at the outlet (`[boundary.<name>.scalar.<scalar>]`).
- **Friction heat on a symmetry or wedge plane** (stage AS9). The energy
  source took τ·u from every boundary face, also from planes without
  shear: their face velocity lags the pressure correction by an
  iteration, so μ Δu/d is not zero there. On the thin cells at the axis
  of a wedge with an eddy viscosity this heated and cooled the gas (total
  temperatures of 112 to 494 K in air of 300 K). Only faces with a given
  velocity do friction work now. A quantity that is zero by a boundary
  condition must be left out, not computed.
- **A wedge of a mesh of several blocks was refused** (stage AS9). The
  revolution of a 2D mesh took the faces of a cell as stored; their
  normals point out of the owner and into the neighbour, and the builder
  needs one orientation per cell. With cells numbered row by row the
  volume had the right sign by luck; a mesh of several blocks ended in
  BC023 ("the wedge boundary is not planar"). The faces are turned
  outward now; a test revolves a shuffled mesh.
- **A step of 0.3 mm decides the pressure on a valve's seat** (stage AS9,
  check V9). The first mesh of the exhaust valve smoothed its corners and
  turned the ledge ahead of the seat into a ramp: no separation behind it
  and the wrong pressure on the seat, with residuals that looked the same. Put a
  mesh line on every corner of the drawing, and look at the wall of the
  mesh, not only at its quality.
- **Take the flow of a valve at the valve** (stage AS9). Behind a choked
  gap the shocks in the pipe settle last. After 1500 iterations the flow at the
  end of the pipe differed by 0.4 % from that through the gap while the net
  mass flow printed at the end was 10⁻⁶: that number includes what the
  pseudo-time step stores in the cells. After 2000 the two agreed.
- **A sudden pressure step in a narrow gap fails at once** (stage AS9).
  5 bar against 1 bar between two cells of a gap of 1 mm ended the first
  time step with a negative temperature (CMP003), at any step size. Let pressure and
  temperature fall together over the length of the gap
  (`examples/cases/flow/poppet_valve_blowdown.toml`).
- **The shock flux acts at a sharp edge** (stage AS9, check V17). The
  pressure falls steeply where a gas leaves an edge. With
  `[compressible] blending_threshold = 0.001` (right for the shock cells
  of a strong jet) the hybrid flux takes that for a shock and drops to first
  order there: an orifice passed 8.5 % too much at a pressure ratio of
  1.5, +0.9 % with 0.05 on the same mesh. Finer meshes hide it slowly
  (3.3 % on four times the cells). Below Mach 1 use `flux =
  "pressure-based"`.
- **Under-relaxed total energy settles last** (stage AS9, check V17). With
  the default `[solver.energy] relaxation` of 0.9 the slow gas round a
  jet still carried a wrong total enthalpy after 1000 iterations, while every
  residual looked settled: the first law stayed open by 14 % of its
  largest term (BAL004), 0.4 % after 4000 iterations. With 1.0 it closes
  to 0.1 % in 1000. A BAL004 at the end of a steady run is a reason
  to look, not a property of jets. A run that converges closes with 0.9
  too, and 1.0 is not safe everywhere: the lit afterburner diverges
  with it from a cold start. Start such a case with the default.
- **One value after 1000 iterations is not a result** (stage AS9, check V17).
  The flow of a slot stood at one value for 700 iterations, then moved by 1.3 %, and
  on a finer mesh never settled: the edge of the jet had next to no
  viscosity and rolled up. Give such a case a `[[monitor]]` and look at the history.
- **A valve that shuts at once rings** (stage AS10b): a front one cell
  wide overshoots the pressure of a water hammer by half after its first
  reflection. Shut it within some cells of travel (c Δt_valve ≥ 20 Δx);
  the plateaus are the same. And give `compressible-liquid` the speed of
  the pressure waves in the pipe, not of sound in the free liquid.
- **Gas that enters through an outlet keeps the composition of the cell
  behind it** (stage AS10a) unless the outlet says otherwise: beside a
  burning jet the box slowly fills with burnt gas, with small residuals.
  Give `[boundary.<name>.species]` on every pressure outlet that can draw
  gas in; a far field asks for it.
- **ω stuck at its floor where air enters** (stage AS9). In SST a
  negative cross diffusion is a sink C/ω. Air with a small k and a large
  ω that enters a cell with more k makes C negative; once ω of the cell
  is small the sink beats every inflow, ω stays at its floor (4·10⁻⁵ 1/s
  against 10⁴ in the entering air) and the scaled residual of ω at 1. In
  the steady all-speed form, which has the tangent cross diffusion since
  AS9b, the sink is at most ten times β ω² (`CROSS_SINK_FACTOR`). An ω
  residual that stays at 1 while the others fall means such cells.

<a id="fog-moments"></a>
## Moments of a droplet size distribution

Found in fog stage C8 (2026-12-24, gallery 504).

- **Never overwrite one moment alone.** The transport limits every moment
  and the liquid on its own, so μ₃ and the liquid of a cell differ by some
  per cent at a front. Setting μ₃ to the liquid and leaving μ₀ to μ₂ makes
  μ₀μ₂ − μ₁² or μ₁μ₃ − μ₂² small or negative, the quadrature falls back
  to one node, and that node's own μ₃ differs from the liquid again in the
  next step: the state locks, and the size spread is gone in everything
  downstream (a settling chamber lost half of its deposition). Scale all radii by the
  same factor instead (`fog::tie_moments`): number, liquid and shape stay.
- **Look at a picture of d32, not only at the books.** Mass, number and the
  first law all closed while the sizes were wrong; the flaw showed as a
  stair in the picture of the Sauter diameter.
- **Moments grow along the radius, not at their rates.** The rate
  k Σ w r^(k−1) G is right at the start of a step only. A newborn of 1 nm
  grows many times over in a sub-step, so μ₁ came out right and μ₃ far
  too small, and the set was not realisable right after the burst. Move
  the nodes (r + G h) and take the moments of the moved nodes.
- **Limit the first sub-step of a burst.** With no droplets in the cell
  there was nothing that limited it: the rate of the start, frozen over
  the whole flow step, made up to 200 times too many droplets, more with a larger
  time step. The newborns' own growth within the sub-step limits it.
- **Count the latent heat in the distance to saturation.** In warm fog the
  heat closes the gap five to ten times sooner than the loss of vapour.
  A sub-step of "a fifth of the excess vapour" overshot and the gas swung
  between 325 and 345 K about its saturation, with all books closed.
- **Check a sub-stepped source against a reference that follows every
  droplet**, over one, five and fifty flow steps. Closed books and a
  plausible picture showed none of the three flaws above.
- **BDF2 after a burst in the very first step.** The first step runs with
  BDF1, and BDF2 carries its source on to 1.5 times its size: the state
  settles where it should, but the sum of the booked heat does not match
  the liquid. Let the first step be small, or start with BDF1.
- **A deposition law has a reference concentration.** Wood's velocity
  belongs to the mean of the pipe. Used with the concentration of the
  wall cell it comes out up to 40 % low, because the flow solver resolves
  the resistance of the core a second time.

<a id="all-speed-fog-nozzles"></a>
## Fog in supersonic nozzles (time-marched from rest)

Found in fog stage C10 (2026-12-21, gallery 450): wet steam in the
Barschdorff nozzle and humid air in a slender plane nozzle, transient
(the fog step needs time steps).

- **A supersonic nozzle marched from rest at its design back pressure
  blows up** at the outlet corner within the first steps (negative
  pressure or temperature, CMP003), with or without fog, also with one
  ideal gas. Neither an isentropic start field (it makes the whole
  divergent part nucleate at once) nor a non-reflecting outlet (its
  pressure relaxes too slowly) helps. What works: start at rest, ramp the
  outlet back pressure by a table in t from about 0.98 p0 to an end value
  that keeps a normal shock inside the divergent part, as a tunnel starts.
- **Do not add the fog to a converged dry supersonic run** (a restart):
  the vapour of the frozen field is 30 K or more below its saturation
  temperature everywhere behind the throat and nucleates in every cell at
  once; humid air blew up. Let the condensation grow with the flow.
- **Do not expand too far before the shock.** In humid air a back
  pressure of 0.45 p0 cooled the gas to 140 K, where S reached 5·10⁴ and
  the run broke down. With 0.76 p0 the supersonic pocket grows slowly
  and its shock stops converging at about 2.45 ms (Mach 1.5 to 1.9 ahead
  of it), with and without fog, on the 120 × 8 mesh: open; the case
  stops at 2.25 ms.
- **Fully supersonic to the outlet: the time step is set by the outlet
  cells** (stage C11, gallery 523). Where the gas leaves faster than sound,
  a time step above an acoustic Courant number (|u| + c) Δt/Δx of about 0.3
  in the outlet cells ends in a negative pressure within a few steps, with
  12 or 40 outer iterations, with either flux, with under-relaxation, with
  the outlet pressure extrapolated from the cell or held at its value; at
  0.2 the n-heptane nozzle runs to its end. This is what blew up the
  isentropic start above. The one-dimensional expansion of the carrier gas
  as the start field, with the vapour only before the throat, then starts
  such a nozzle in one flow-through: the vapour front condenses as it is
  blown through.
- **More outer iterations alone do not close such a step.** In the same
  nozzle the net mass flow of the last step stayed between 10⁻⁵ and 10⁻⁴ of
  the inflow with 8, 16, 30 or 60 plain outer iterations and with 2 to 10
  correctors. With `solver.momentum.relaxation = 0.7` and 60 iterations it
  fell to 10⁻¹¹. A `[[schedule]]` that switches to these for the last 20
  steps costs little and changes the fields by less than the plot shows.
- **Outer iterations.** With 8 outer iterations per step the continuity of
  the last step stayed at 2·10⁻⁶ to 2·10⁻⁵ of the largest boundary flow,
  above the run check of 10⁻⁶; 12 pass. Test such a change on a restart of
  the end state for 10 steps instead of the whole run.

<a id="hdf5-lock"></a>

## HDF5 files and started programs

From the engine-bundle tests that failed now and then on a Mac only
(2026-12-05; `foehncraft_mesh::vtkhdf::hdf5_file`).

- **A started program keeps the lock of an HDF5 file.** HDF5 opens its
  files without close-on-exec and places a `flock` on them. A program
  started while a file is open (on macOS a run asked the `hostname`
  program for its log header; Linux reads `/proc`) inherits the open
  file and keeps the lock after the run has closed it, so a file written
  and opened again within those milliseconds fails with "unable to lock
  file, errno = 35" (11 on Linux). A test process runs many cases at
  once, so it happened on a Mac now and then, and a scratch folder per
  process did not help. Open every HDF5 file through `hdf5_file()`
  (without HDF5's file lock) and start no programs during a run.
- **One process, one locking setting.** HDF5 refuses to open a file that
  is still open with another locking setting ("file locking flag values
  don't match"); a test that opens a file directly with
  `hdf5_metno::File::open` while a dataset handle of it is still alive
  fails then. Tests open files through `hdf5_file()` too.

<a id="laminar-flames"></a>

## Laminar flames: accounts, balanced splitting and periodic sides

From the fixes of the cellular hydrogen flame (stage H1, 2026-12-09).

- **The ledger must book the storage as the row takes it.** A cell whose
  BDF2 start value leaves the bounds of its field takes the first-order
  row (bounded BDF2, D28). The species ledger booked every cell at second
  order, so the element accounts of a step of the two-dimensional front
  looked open by up to 2·10⁻² of the element flow, and a run without
  chemistry showed the same. Nothing was lost: with the storage booked by
  `scalar::bounded_difference`, the selection of the kernel, the accounts
  close to 10⁻⁵ with eight outer iterations and to 5·10⁻¹² with 24. Two
  guesses cost time first, the lag of the outer iterations and a missing
  diffusion term. When an account does not close, compare the row of one
  cell with the formula of the ledger before changing the solver.
- **Name the columns of a table from the order the solver takes.** The
  species are solved before the energy in a transient mixture; the header
  of `history.csv` listed the energy first, so every column after `cg`
  carried the wrong name. `Scalars::history_columns` gives the names in
  the solve order.
- **Test a splitting on a front that moves across the mesh, not only on
  one that stands.** Balanced splitting with one reactor pass carries the
  transport of the step before. A planar flame that stands still in the
  mesh is its best case: the transport of a cell does not change from
  step to step, and the step study (0.2063, 0.2059, 0.2058 m/s at 40, 20,
  10 µs) looked finished. With the inflow at 0.35 or 0.05 m/s in place of
  0.2 the same flame moves across the cells at 0.15 m/s, and with 40 µs
  steps it burned 4.7 % slow where the front recedes and 4.2 % fast where
  it advances (1.4 % at 20 µs, 0.5 % at 10 µs): the reactor of a cell
  spends the supply of radicals of the step before, and when the supply
  falls, the cell is overdrawn. In the cellular flame every bulge advances
  and every trough recedes, so the error fed the instability the case was
  built to show. A second reactor pass with the transport of the current
  step (`[chemistry] passes`, default 2) leaves 0.5 and 0.6 %, which Lie
  splitting and the 10 µs runs show too: the time discretisation of the
  moving front, no longer the coupling. A third pass brings nothing more.
  The steps "front recedes" and "front advances" of
  `tools/check/chemistry_splitting.py` keep it.
- **Do not clip the start of a forced reactor at zero.** The reactor took
  max(Y, 0) as its start, a habit from Lie splitting, where it is
  harmless. With a forcing it hides a species that an earlier step
  overdrew from the reactions: the flow holds −5·10⁻⁵ of atomic hydrogen,
  the reactor starts from zero, nothing repays the debt, and the forcing
  forgets it only by 1/(k Δt) per step. Atomic hydrogen stayed below
  −10⁻⁶ in 400 to 2100 of the 19 200 cells of every written field, ahead
  of the troughs, at up to half its peak; with a second pass the first
  steps left H₂O₂ at −5·10⁻³ in the burnt gas. Started from the mass
  fractions as the flow holds them, the reverse rates repay an overdrawn
  species within the step, the transport of a step is exactly the change
  of the flow less its source, and after 4 ms no radical of the cellular
  flame is below −2·10⁻⁷. Look at every radical in the first fields, not
  only at the one the last error showed.
- **A forced reactor can leave the physical range.** The forcing is a
  constant over the step; where the transport takes more of a species
  than the cell holds and makes, the reactor ends below zero (balanced
  splitting gives no guarantee that concentrations stay positive: Speth,
  Green, MacNamara & Strang 2013), and a reaction of second order in a
  negative species then runs away (HO₂ at −3·10⁻² in a pinching trough;
  the integrator's step becomes too small, and more steps or a looser
  tolerance do not help). A forced reactor that fails, or ends below
  −10⁻⁶ and below its start, takes the reactor alone for that pass, from
  Y ≥ 0. The threshold matters: at 10⁻⁹ the reactor alone took 37 cells
  of every step of the cellular flame, 2 % of its front; at 10⁻⁶ none of
  the planar flames. In the cellular flame with 40 µs steps none
  fell back in the first 4 ms, but later, as troughs recede and pockets of
  fresh gas pinch off, about 20 cells of every step did (6.9·10⁻⁴ of the
  cell steps over 37 ms, 1.1·10⁻³ over the last 4 ms, CHM002; 7.7·10⁻⁴
  over the whole run after the all-speed species change AS8c and with the
  strictly bounded limiter of the species); the same
  stretch with 20 µs steps had none. Compare two time steps of a cellular
  front before its cells split, not over a long mean: the step moves the
  time of a split, and after AS8c the 40 µs run split its large cell at
  34 ms, ending 7 % below the 20 µs run over 12 to 40 ms where the two had
  burned within 0.4 % over 12 to 26 ms. The overdraft
  of a step grows with the step (the forcing takes c Δt from a cell), so
  a smaller step is the cure, not a looser threshold. The report counts them
  (`chemistry.reactor_fallbacks`), the first ten steps of a run, its
  start-up, left out.
- **Host loops that add to both cells of a face count a periodic face
  twice** ([the same lesson on ranks](#all-speed-ranks)). With periodic
  sides and the variable density these were: the explicit part of the
  mixture-averaged species flux and its divergence in the summary
  (species.rs), the enthalpy-form correction and the mean of the viscous
  heating (scalar.rs), the face mean of the viscosity for the chemistry
  (chemistry/flow.rs) and the pressure dilatation of the kinetic energy
  account (balance.rs). Add the neighbour part only for faces below
  `periodic_start`.
- **A vertex stencil must reach across a periodic pair.** The MLP limiter
  took, at a vertex on the pair, only the cells of its own side: tighter
  bounds there, so the solution knew where the pair lay (a flame shifted
  by 8 cells across the pair differed by 3.5 K after 20 steps of 40 µs;
  4·10⁻⁹ K with the cells of the twin vertex, 3.5·10⁻⁷ K after 20 steps
  of the case's 20 µs with two reactor passes, `limiter::vertex_stencil`). A field
  that jumps across the pair (the heat-flux mode) keeps the own-side
  stencil.
- **Test periodic sides by a shift, not by a mirror.** A seed
  cos(2π y/W) puts the pair on a mirror line: nothing crosses it and a
  double-counted face passes unseen. Shift the start fields by a
  quarter of the period, so that the pair lies in the flank of a wave,
  and compare the fields shifted back (`tools/check/periodic_sides.py`).
  A half channel between slip walls or symmetry planes is no field
  reference either: the pressure gradient at a wall face is one-sided,
  the cells at the wall differ from the first step (4·10⁻³ m/s) and the
  igniting front amplifies it to 17 K after 20 steps; its heat release
  agrees to 3·10⁻⁴, and that is what the check compares.
- **The limiter's ε lets a thin tail go below zero.** The vertex limiter
  (MLP) lets smooth extrema pass within ε, 1 % of a field's range over the
  domain by default (`limiter_epsilon`, the value that keeps steady runs
  converging). For water, whose range in a lean hydrogen flame is 0.1,
  that is 10⁻³, far above its tail in the cold gas ahead of the front:
  there the reconstruction carried more water out of a cell than it held,
  and the tail dipped to −1.4·10⁻⁵ by 40 ms of the cellular flame,
  growing as the cells grew (−3.3·10⁻⁵ with 40 µs steps). The drift part
  of the mixture-averaged diffusion was suspected first; a face value
  bounded by the cell it drains changed nothing (the same −1.65·10⁻⁵ after
  1 ms from the 40 ms state). With ε = 0 the dip was gone within that
  millisecond (−6·10⁻²⁸), the burning speed the same to 10⁻⁵ and the run
  as fast. A transient flame takes `limiter_epsilon = 0` for its species;
  test a suspect by continuing the state that shows the error with and
  without the change, before re-running a whole study.

<a id="jet-flames-coflow"></a>

## Turbulent jet flames in a slow coflow (stage H3)

- **Solve k and ε to a tight tolerance when they span many decades.** A
  steady turbulence solve stops at 10⁻² of its starting residual by
  default. In the DLR H3 jet flame k is 20 m²/s² in the shear layer and
  6·10⁻⁶ m²/s² in the coflow of 0.2 m/s: the residual is that of the
  shear layer, the coflow's rows are not solved at all, and within 1000
  iterations its k sank in a band across the whole coflow to the
  positivity floor (TURB002 in 394 of the last 400 solves, ε at its floor
  too), although k/ε there is 12 s against a residence of 2 s. Ambient
  terms (`[turbulence] ambient`) and start fields at the coflow's own k
  and ε did not change it; `[solver.turbulence] tolerance = 1e-6` with
  `max_iter = 200` did (no cell at the floor). The table jet of stage H2
  happened not to show it.
- **Start a jet as a jet.** From the potential flow of the inlets the
  steady EDC jet flame took more than 4000 iterations to carry its
  momentum down the axis (the axis velocity at x/D 37 was 0.6, 8.8 and
  18 m/s after 2000, 3000 and 4000 iterations), while its hydrogen atoms
  and peak temperature looked settled. A start velocity that decays as a
  spreading jet does, with k of the shear layer and ε ~ k^1.5, puts the
  jet there from the first iteration. Judge a steady jet by its axis
  velocity too, not only by its temperatures.

<a id="gradients"></a>
## Derivatives and their checks

Lessons of the adjoint (gallery 537).

- **A finite difference across an upwind switch is wrong, not noisy.** A
  face whose flux changes its sign between the two runs changes its upwind
  cell, and the objective has a kink there: a step of 1 % of an inlet speed
  put 2 × 10⁻⁴ of error into a derivative that three exact ways agreed on.
  Compare gradients with a step near 10⁻⁵ of the parameter on states solved
  to round-off, and show that the difference converges as the step falls
  (`gradient.check` does both).

<a id="volume-sources"></a>

## Volume sources and species next to a turbulent inlet (step 35, BFB-4a)

- **A plain species inlet lets the gas next to it diffuse back out.** In
  the staged furnace the volatiles released over the splash zone sit on
  the bed surface, a mass-flow inlet of air with 10 % turbulence. Its
  species are fixed values at the faces, so the turbulent diffusion
  carried 2.8 % of the volatiles' carbon and hydrogen out through the
  inlet, against the convection. That is what such a condition says, and
  wrong for an air distributor: give the inlet
  `[boundary.<name>.species] convective_only = true` (the Danckwerts
  inlet), as BFB-1 did for the age scalars.
- **Read a diffusivity where the rows read it.** The species ledger took
  the face diffusivity from the field after the solve, but the mixture
  refresh at the end of every species solve puts the molecular one back
  there: the turbulent diffusion through the inlet went unbooked, and the
  element balance showed a 2.8 % loss that no term explained (a 2 m
  turbulent duct showed 1.2 %). The ledger now keeps the diffusivity of
  the last assembly. To find such a gap, shrink the case until it shows
  in a second: here a laminar duct closed to 10⁻⁹ and the same duct with
  k-ε did not, only when the source touched the inlet.
- **A small steady mixture case converges before its h-form starts.**
  The h-form correction of a mixture starts at `mixture_enthalpy_start`
  (default 500) and ramps over 100 iterations; a duct that converged in
  200 iterations closed its first law to 1.3·10⁻² only. Such cases take
  `mixture_enthalpy_start = 20`.
- **One outer iteration per step leaves the density of a variable-density
  step behind.** A transient duct with a heater alone closed the mass of
  each step only to about 10⁻³ of the step's flow; the sources are not
  the cause. Test transient sources at constant density (the mass of
  every step then closes to 10⁻¹⁶).

<a id="flame-speed"></a>
## Premixed flames by their speed on coarse meshes

Relief valve stages RV4 and RV5 (PR #421).

- **Bound the species across the front.** A flame two cells thick is a
  jump of the fuel from its fresh value to zero. Linear upwind with the
  default Venkatakrishnan limiter undershoots it: the burnt gas held fuel
  down to −5·10⁻⁴, the flame burnt it, and the closed box ended 1.3 %
  above the exact complete-combustion pressure while every element and
  the energy still closed. Use `limiter = "barth-jespersen"` and
  `bounded = true` in `[solver.scalar]` and `[solver.energy]`. Clamping the
  source did not help (half the cell's fuel per step: +1.5 %), nor did a
  source that follows every outer iteration on its own.
- **Check a closed box against complete combustion from the start
  fields, not the nominal mixture.** A smooth kernel edge changes the
  fuel in the box; `tools/plot/deflagration_vessel_exact.py` integrates
  the start cells. And give an all-speed closed volume its start pressure
  as an expression only after #421: before, the solver replaced it with
  the operating pressure (+1.3 % on the reference).
- **Morphing folds long lifts.** Harmonic morphing of the container mesh
  folded a face at 23 cm of plate lift (GEN001); the stop is at 15 cm.
  Long strokes need cell layering (MS1b).
- **More outer iterations are not always better.** Twenty instead of ten
  per step drove the temperature of a cell at the vent edge negative
  (CMP003) when continued from the vented run's restart.

<a id="detonation"></a>
## Detonations on coarse meshes

Relief valve stage RV6 (PR #530).

- **An igniter can be too small or too weak without a word.** A pocket of
  5 cm at 30 bar and 2500 K in a tube, or 15 cm at 50 bar in a container,
  sends out a shock that ignites nothing, or a wave that fades and starts
  again at a wall. Look at the front speed over the first metre before
  the picture.
- **Complete burning to water makes the wave 5.5 % too fast.** Behind the
  wave the water is partly dissociated; the cell has to burn to the
  extent of the full equilibrium and go on burning as it cools.
- **One halving of the mesh does not show the order at a shock.** The
  mean distance from the exact shock tube falls by 1.4 and 2.8 in turn,
  because the shock stands somewhere inside its cell at the end. Compare
  over two halvings.
- **A time step that collapses is a mesh about to fold.** With a plate that
  lifts, the step of the explicit path fell from 1.3 µs to 0.05 µs and the
  temperature ran to 9800 K before anything refused: a cell beside the
  plate's corner had almost no volume. The stop is at 10 cm; the
  morphing alone folds this mesh past 12 cm.

<a id="turned-periodic-axis"></a>
## Turned periodic pairs near an axis

- **Do not defer the turn of a turned periodic pair.** Coupling u_N per
  component in the matrix and deferring c_N (R u_N − u_N) is exact at
  convergence and fine on a ring sector (Taylor–Couette between 0.05 and
  0.10 m), but it diverges where the coefficients across the angle
  outweigh those along the radius: a sector to the axis, and a ring
  sector down to r = 0.5 mm, both diverged within 30 iterations, Stokes
  flow too. The deferred part acts on the near-null mode of the angular
  loop with a gain of about cot(θ/2). The three components are solved in
  one system instead (#426).
- **Make the limiters commute with the turn.** Per-component limiters on
  the two sides of a turned face give the two faces of a pair different
  fluxes (R(ψ ⊙ v) ≠ ψ ⊙ R v): the continuity residual stalls. Take one
  limiter for the three components on a turned face, and turn the
  neighbour velocity in the limiter's bounds.
- **A generated sector to the axis switches the mesh remediation on**
  (its wedge cells have skewness 1.9): test turned pairs with the
  remediated schemes, not only the plain ones.

<a id="structure-in-a-liquid"></a>
## A light structure in a liquid, and its contacts

Stage MS6 (#529): a steel reed in water, whose added mass is many times its
own.

- **Solve the contact with the added mass in it.** In a pass of the coupling
  the reed alone, light and under a force that was computed for another
  position, hit 40 to 50 nodes of its seat, others in every pass, and 30
  passes did not agree on the first step of the landing; a contact penalty a
  thousand times softer brought it to 12. With what the passes show of the
  flow's answer to the motion in the contact solve, as a low-rank stiffness,
  it takes 6 with the full penalty.
- **The answer of the flow is not symmetric.** The symmetric part alone
  (added mass) stalls at a residual of some 10⁻³, because the pressure drop
  of the narrow gap depends on the tip and acts on the whole reed. Keep the
  rest of the secants too.
- **A mesh stiffness by the distance from the moving wall folds a closing
  gap.** It leaves the whole squeeze to the layer at the seat, which is gone
  when a third of the gap is. Use the distance from the moving wall plus that
  from the nearest wall that stays: in a gap it is constant.
- **A coupling that cannot reach its solution looks like a stiff flow.** The
  solver shortens a displacement that folds the mesh. The shortened first
  guess stopped the whole reed, and the water answered with 7 kN instead of
  50 N. When the force jumps, compare the displacement of the pass with the
  one asked for before you touch the flow or the contact; `MOV014` now says
  when the mesh was the reason.

<a id="ci-caches-case-sets"></a>
## CI caches and case sets

Found in the CI review of 2026-12-20 (#433):
- **Set `CARGO_*` variables only after the rust-cache step.**
  Swatinem/rust-cache hashes every environment variable that starts with
  `CARGO` or `RUST` into its cache key. The Linux test job wrote
  `CARGO_BUILD_JOBS=2` to `GITHUB_ENV` before the cache step, so its key
  differed from the one warm-ci-cache saves, and it printed "No cache
  found" on every pull request for weeks. Compare the "Cache Key" lines of
  two jobs that should share a cache.
- **Check the swap a runner really has.** The Linux test job added an
  8 GB swap file only when no swap was active, but the runner image
  ships its own 3 GB file, so the job ran with 3 GB: both halves lost
  their runner ("The runner has received a shutdown signal") while
  compiling the release-profile test programs, in every nightly from
  12-17. Read the `Swap:` line of `free -m` in the job log; the job now
  adds 8 GB at `/swapfile-ci` beside the image's file.
- **Do not compile the test programs in the `release` profile.** The swap
  above was not enough: on 12-21 and 12-22 the runners were lost again
  ("The hosted runner lost communication with the server"; no log is
  kept). Measured on 4 cores and 16 GB with two compile jobs: the test
  program `flow2` took more than 9.6 GB beside a second compile of 4 GB,
  and the kernel killed it. Without LTO and debug info it still died,
  7.2 GB beside 6.1 GB for `flow`: with one codegen unit the compiler
  holds the whole program at once. The test programs use `ci` in every
  tier now (#486); the nightly cases still run the `release` build.
- **Do not hand-balance the case sets.** The three PR sets were balanced
  to 8 minutes each on 11-26; by 12-19 linux-3 took 70 minutes and the two
  others 12, because every new case was appended to it. Put a new case in a
  pool of `tools/check/ci_cases.py` (`linux` or `long`) and let `deal()`
  place it; refresh `tools/check/ci_case_times.json` with `--record-times`
  when cases were added or got slower.

<a id="host-loops-to-device"></a>
## Moving host loops onto the device bit for bit

Found in GPU plan G1b (the all-speed terms as kernel entries, #435):

- **Keep the order of every sum.** A kernel gives the bits of the host
  loop only when it adds in the same order: the faces of a cell in the
  order of the host loop, the open boundary faces after the interior
  ones, the upwind side chosen by the same sign test. Compare all arrays
  of the field and restart files with the run before, not the residuals.
- **The kernels' power function is not the host's.** `core::math::pow` in
  the kernel crate differs from `f64::powf` in the last bit; the
  isentropic temperature update stays on the host for that reason. `sqrt`
  is correctly rounded on both sides and safe to move.
- **NaN in a maximum.** The host takes `0.0.max(ratio)`, which drops a
  NaN; a block reduction keeps it. Set NaN ratios to 0 in the kernel.
- **One build folder for two worktrees serves the old binary.** A
  worktree built with the main checkout's `CARGO_TARGET_DIR` shares the
  fingerprints of the workspace crates: the next build in the main
  checkout reports nothing to do and keeps the worktree's `foehn`. Give a
  baseline worktree its own target folder, or `cargo clean -p` the
  changed crates, and check a before/after run on one model first.
- **The top line is not the top function.** The sweep names the source
  line that moves the most bytes; a function that copies many arrays a
  little each (the all-speed density refresh: T twice, p twice, both
  energy boundary coefficients, the mass flux, up to three times per
  outer iteration) can outweigh it several times. Group the lines of
  `timings.host_transfers` by function before choosing what to move
  (G1c, #438: the top line was 12 % of the copies, its function 45 %).
- **A zero added is not always nothing.** Adding a zero-padded array
  turns a `-0.0` coefficient into `+0.0`. Keep a host loop's
  condition (only the faces it touches) in the kernel instead of padding.
- **`#[track_caller]` goes on the trait method too.** The book of the host
  copies names the caller of a `FlowDevice` method. The attribute on the
  implementation alone is not enough for a call through `dyn FlowDevice`:
  the copy is then booked at the line of the implementation
  (`device/kernel.rs`). Put it on the declaration in the trait as well
  (G6, #449: the new methods of the wall model were booked there first).
- **A sum of an empty range is −0.0.** `Iterator::sum` of `f64` starts
  from −0.0, a kernel loop written with `let mut s = 0.0` from +0.0; a
  sum whose terms are all −0.0 then differs in the sign bit. Start the
  kernel's sum from −0.0 where the host uses `sum()` (G6: the average of
  the vortex-tilting measure over a cell and its neighbours).
- **State that lives on the device needs its own "is it current".** A
  kernel that writes a few faces of a device buffer (the synthetic inflow
  writes the inlet faces of the boundary velocity) relies on the rest of
  the buffer being the host's last upload. Count the uploads of that
  buffer and fall back to the full upload when another part of the
  solver has uploaded in between (`Flow::ub_uploads`), and after every
  rebuild of the solver.
- **A test that edits a case file as text must not match across lines.**
  A Windows checkout has CRLF line ends, so a search string with `\n` in
  it (a section header with its line breaks) is not found there, and the
  Windows tests run only on main. Match within one line, or set the field
  of the parsed case (G6: `les_wall_model_stays_on_the_device` failed on
  main for this, fixed forward).
- **Copy time in the host-transfer book may be kernel time.** A download
  waits for the kernels queued before it, and its timer runs meanwhile.
  Many seconds with few bytes are a wait: look at the line that books them,
  put a `sync` before and after the kernel in front of it, and measure on
  the card before naming a cause. #495 moved a wait in another file on a
  guess and changed nothing; the trace showed a slow kernel (#498).
- **A root search on a GPU costs what its slowest cell costs.** 32 cells run
  in lockstep. Test for convergence before a bracket or a limiter can reject
  the step (rounding puts a converged step on the bracket), take the
  function once per step, and bound the count in a test, not the mean
  (`turb/wall_model.rs`: 77 evaluations at worst, now 13).
- **"At rest only" may hide one formula.** The device path of G1b-G2
  was refused on any moving mesh, which kept the valve and the pistons on
  the host loops (1,800 copies per step on the valve); the only
  difference was the relative flux ṁ − ρ_f Ḟ_f, which the device forms
  bit for bit as 1·ṁ + (−1)·(ρ_f Ḟ_f) (G3, #446). Form it in an array of
  its own: `Flow::grid_relative` writes the convecting-flux work array that
  a caller may still hold. A product `a·x·y` with a = 1 gives the host's
  `x * y` (and `y * x`) exactly.
- **A backend made per step must not load its kernels per step.** A
  deforming mesh builds the flow device again in every step; each CUDA
  backend read and JIT-compiled the PTX file on creation, twice per step.
  Load a module once per process and GPU (`foehncraft_cuda::module`,
  `foehncraft_hip::hip::load_kernels`).

Found in GPU plan G8 (the copies of a spray run, #451):

- **A whole host state for one field.** `Flow::state()` downloads every
  field of the flow with its gradients and boundary values (several
  dozen cell fields); a reader that needs the velocity at a few cells, or a state
  that is built "for later" and dropped, costs as much as the rest of the
  step. Half of the copies of a two-way spray were three such states per
  pass and step. Download the fields a reader uses, or gather its cells.
- **`gather` keeps its index lists.** The device `gather` (G1a) caches the
  uploaded index list by content, which is right for the fixed faces of a
  boundary and a leak for a list that changes every call (the cells that
  hold drops). For those use `gather_many` and `scatter_many`: one index
  buffer reused by size, several fields per call, and a whole-field copy
  when the list is longer than half the field.
- **A share of a small run is not the share of a large one.** The parcel
  passes take 19 % of the two-way jet at 4500 cells and 0.2 % at 288k
  cells with the same injector: the parcels do not grow with the mesh.
  Judge a host part by parcels per cell of the cases that matter (an
  engine spray chamber: 55 %), not by one case.

Found in GPU plan G8, second part (the parcels on the flow device, #455):

- **A kernel that mirrors a host loop must mirror its order.** The
  tracking kernel gives the bits of `Spray::track` only because every
  operation stands where the host has it: the eddy time is reduced at the
  top of a sub-step, the eddy is cleared after the gas sample, the cell
  size is the cube root the host computed (a device `cbrt` may differ in
  the last bit, so the host uploads it). Write the equivalence test first
  (`kernel_tracker.rs`: both trackers on every parcel, bit for bit) and
  let it find the order.
- **A fixed number of records per parcel does not survive a finer mesh.**
  A two-way coupled parcel leaves one exchange record per cell it
  crosses. Sixteen were plenty at 4500 cells and too few at 288,000: more
  than half of the parcels fell back to the host, and one parcel on the
  host brings the gas fields back. Size the result by what most parcels
  need and run the few others again with more room (`Begun::round`).
- **A loop over parcels is not a loop over cells.** The CPU device runs
  loops of up to 4096 indices on one thread and meshes below 20,000 cells
  on one thread altogether, which is right for a cell kernel of a few
  nanoseconds and three times slower for a parcel that takes microseconds
  (`Exec::launch_heavy`: a few indices per task on the threads of the
  caller).
- **Count the seconds of a copy, not of the work before it.** A timer
  started before the kernel launch booked the tracking itself as a host
  transfer (15 % of the run where the copies were under 1 %).
- **Fewer fields is not always fewer numbers.** The packed results of the
  parcels (28 numbers and 11 per exchange record) replace the 14 gas
  fields of a pass. On a mesh of a few thousand cells with hundreds of
  parcels that is about as many numbers as before (sized by the parcel
  with the most records it was more: 98 to 108 fields per step); on a
  mesh a GPU is used for it is a small part. Say which, with the mesh
  size.

Found in GPU plan G8, stage 2 (turbulent dispersion in the parcel kernel, #460):

- **Random numbers of a kernel: draw them on the host when the bits must
  stay.** The eddies of the dispersion need standard normal numbers. A
  keyed integer generator is the same on every device, but the logarithm
  and the cosine of Box and Muller are not: the host tracker uses those
  of the standard library, the kernels their own, a GPU a third. Moving
  the draw into the kernel would have changed every dispersed spray in
  the last bit and made CPU and GPU runs differ. The host draws the
  numbers of the next eddies of each parcel (three per eddy) and sends
  them with the parcel; the kernel multiplies. When a count is not known
  in advance (eddies per pass, exchange records), give most parcels what
  the last pass needed and run the few that need more once again; do not
  size the launch by the worst parcel.
- **Time a change on a quiet machine.** The parcel time of the dispersion
  case looked 2.8 times higher with the kernel, measured while a build
  ran on the same four cores; alone it was 1.2 times. Never quote a time
  taken beside another job.

Found in GPU plan G8, stage 3 (evaporating drops in the parcel kernel, #461):

- **A kernel item that runs out of room goes on, it does not start
  again.** Stages 1 and 2 gave a parcel that needed more exchange
  records than its launch had room for a second launch from its start
  with four times the room. With evaporating drops (several sub-steps
  per cell) that was a fifth of the work twice, and room for 19 of 20
  parcels was three times what a pass filled: the CPU run of the ECN
  chamber took 40 % longer in its parcel passes and copied twice the
  fields. Now the kernel returns the parcel as it stood at the start of
  the sub-step that found no room, with the few numbers a later launch
  needs to continue (time left, the walk's tetrahedron, the sums so
  far); room for three of four parcels is enough. A restart is only
  right when the item's work is small against the launch.
- **Check what a default switches on before saying what a kernel
  covers.** The film of an evaporating drop is `one-third` by default,
  with the carrier gases of `[species]`. A first kernel without the
  film rule covered no case of the catalogue; the test with the film
  off passed all the same.
- **A host step that reads the whole field decides the copies, not the
  kernel.** With every parcel on the device the saturation limiter
  (D253) still needs temperature, vapour and face fluxes of the whole
  mesh on the host. Skipping the host gas because "no parcel came back"
  changed the vapour of two cases (the limiter was silently off): give
  such a step exactly the fields it reads, and compare the cases that
  use it bit for bit.
- **Count packed items against the mesh they replace.** On a 2000-cell
  case with 1600 parcels, 15 numbers per sub-step and parcel are more
  than the 14 gas fields the host tracker fetched: the copies of the
  small cases rise while those of the 162k mesh fall. Quote both, with
  the cell and parcel counts.

<a id="melting-front-cell"></a>
## Melting: the front cell

- **Do not blend the conductivities of a front cell by its liquid
  fraction.** The cell sits at T_m; what conducts to a colder neighbour is
  solid, to a warmer one liquid. The blend k_s + f (k_l − k_s) made the ice
  1 % too thin on 200 cells, and a switch by the state of the cell jumps,
  so that some steps have no solution. The mean ∫k dT/ΔT between the two
  temperatures (Kirchhoff) has neither fault (0.01 %).
- **Cells that change phase take turns.** When every cell past the end of
  its change switches at once, two neighbours at the front can switch back
  and forth without end, and the heat of that step does not close. After six
  passes only the one of each neighbouring group that is furthest past its
  end switches. A cell that switched six times in one step has no solution in
  either state; it stays in its change and keeps the heat beyond the end for
  the next step. Without this an ice store lost 4·10⁻⁴ of its heat flow in
  such steps, with it 2·10⁻⁶; more passes did not help. And a solve of
  relative tolerance 10⁻⁵ per pass was too loose for 10⁻⁷ in the heat
  balance: 10⁻⁶.
- **A melt in a narrow gap needs `[solver] corrector = "simplec"`.** With
  one outer iteration the default corrector diverges when ν Δt/Δx² is
  large, also in a plain channel without ice (at 29 with cells of aspect
  ratio 10). The time step of a freezing front is seconds, that of the
  viscous flow in its gap is far below that.
- **A sharp front starts at the wall, not in the cell centre.** With
  `front = "sharp"` a cell whose centre stays warmer than T_m can still
  hold a thin layer of ice at a cold plate: the face starts the front. And
  a thin layer conducts so well that the first solve melts or freezes the
  whole cell; a cell may end its change only when the place of the front has
  reached that end too.
- **A bracket around the place of the front goes out of date.** The heat
  flow of a front cell depends on its neighbours, which move in the same
  repeats. Limits kept from earlier repeats then exclude the solution and
  the step runs into the limit of 50 solves. A secant that forgets limits
  which its neighbours have overtaken needs 5 to 12 solves.
  The same again in 2D: one end of the bracket no longer held, the front
  stood 0.01 of a cell short of its place until the 50 solves were over, in
  every step of the cold pipe (`MEL003`), while the heat closed to 10⁻⁸. A
  bracket much narrower than the error left starts anew. A run that needs
  all its iterations in every step is a fault to look for, also when the
  balance is right.
- **Two pressure correctors, two cases.** With a free surface above ice in
  a mould the SIMPLEC corrector diverges in the first step, and in a column
  that freezes from below, where the water moves up as a whole, Issa's does
  with more than one outer iteration. Try the other one before the time
  step.
- **The volume that freezing takes comes a step late.** The heat of a step
  tells how much froze only after its pressure equation was solved. The
  expansion enters the next one, the volume fraction the one after. What is
  still owed is in the restart file; forgetting it changes the mass by what
  two steps freeze.
- **A front that rests on a face needs its friction there too.** The friction
  of the melt was corrected beside a cell that holds the front only. Where
  the front came to rest between two cells, the melt felt the solid at the
  far cell centre again, slipped past the ice and brought 5 to 11 % more heat
  in the cold pipe; the thinner ice was in balance with it, so the front
  stayed on whole cells, 3.4 % outside the exact radius. A front that stands
  on cell faces in a steady run is a sign of two rules that do not meet.
- **Two front cells that end and wake each other store heat without end.**
  Beside a jump of the wall temperature (the start of a cold pipe) one cell
  ended its freezing, its neighbour its melting, and each took the other up
  again in the same call. Nothing bounded their liquid fractions then: they
  went to −197 and +142 while the heat balance closed. A cell that ends once
  in a call goes on by the enthalpy method, which bounds it. Look at the
  extremes of every field, not at the balance alone.
- **The SIMPLEC corrector overshoots beside held solid.** It takes the
  velocity correction of the neighbours for that of the cell, D = V/(a_P −
  Σ|a_N|), but a neighbour that the drag holds does not move. In a flow
  that recirculates beside its solid the error grows from step to step (the
  octadecane case blew up after 70 steps, water in a mould in the first).
  Where something melts, `corrector = "auto"` is therefore Issa's form with
  outer iterations too. The parallel flow of a narrow gap has no such
  correction and may take `simplec`.
- **Keep the pressure inside held solid away from the melt.** The pressure of
  a cell that stands still is whatever closes the fluxes of its faces. The
  plain Rhie–Chow flux takes the mean pressure gradient of two cells times
  their mean D, so a face between solid and melt moved the melt by the
  gradient inside the solid: around ice with a stair-shaped edge the kinetic
  energy grew 2.5 times per step and water ran at 80 mm/s where 1 mm/s was
  right. The D-weighted flux (each cell's gradient times its own D) cured
  it. Time step, scheme, corrector and tolerances changed nothing. The heat
  balance closed all the time: compare the speeds with √(g Δρ/ρ L), and look
  at the pressure work in `balance.csv`.
- **Cold solid must not lend its buoyancy to the melt.** The body force of a
  cell enters the face values of its neighbours, and ice at −8 °C has by the
  density curve of the water twelve times the force of the water beside it.
  The force is that of the melt, at the melting point at least.
- **One pass per step has a Courant limit.** The higher-order part of the
  convection is explicit in a single pass. The octadecane case broke down at
  1420 s with a step of 1 s (Courant number near 5), after 1300 s without a
  sign; the numerical dissipation in `balance.csv` turned negative some 80
  steps before. With 0.5 s it holds.
- **Where nothing flows, do not solve for the pressure.** Before the first
  cell has melted the drag damps the speeds to 1e-30 m/s and below, and the
  CG breaks down on a system of nothing but round-off. Net fluxes that small
  now count as rest.
- **Limit the drag of the solid.** A drag that is more than about 10⁶ times
  the other coefficients makes the coarse levels of the pressure multigrid
  lose their positive definiteness, and the pressure solve stops with
  garbage or a breakdown. Limited to 10⁴ ρ/Δt the solid still stands still
  (10⁻⁴ of the velocity) and the solver holds.
- **Repeat the energy solve to a tight tolerance.** With a loose linear
  tolerance per pass the imbalance adds up (1.5e-7 of the heat flow against
  4e-9 with 1e-5 per pass).

<a id="cavitation-runs"></a>
## Viscosity laws: faces, outlets and the start

- **Evaluate the viscosity on the faces, not in the cells.** Cell values
  of η(γ̇) that are interpolated to the faces gave orders of 1.2 and 1.7 for
  a power-law fluid in a slit; the law evaluated on each face, from the
  interpolated gradient corrected with the difference of the two cell
  values along the line between them, gave 1.93 and 1.90. The stress is
  η times a gradient, and both must belong to the same place.
- **An outflow face needs the transposed stress too.** Where the momentum
  equation has μ ∇uᵀ inside (it must with a viscosity that varies), an
  outlet without that term on its own faces pulls at the sheared profile:
  a kink in the last cells and an error that does not fall with the mesh.
  The momentum kernel has the term behind the input `outflow_stress`,
  switched on for a fluid with a law only, so that other flows keep their
  bits. In creeping flow the fault is large, at high Reynolds numbers small.
- **A melt has no viscosity at room temperature.** `[fluid] temperature`
  is 20 °C by default; a Cross-WLF melt is glass there and its viscosity
  the cap of 10¹² Pa s. A run that started with it looked like a divergence
  of the law (temperatures of millions of kelvin from the friction heat).
  The start viscosity is taken at the start temperature of `[energy]`.
- **A steady run starts from a velocity without shear.** The first
  viscosities are then the cap inside and the smallest value at the walls;
  a power law diverged in the first iteration. The viscosity of a face
  changes by at most a factor of 2 per outer iteration.
- **A thick fluid in time needs the SIMPLEC corrector.** With ν Δt/Δx² of
  a thousand and more, Issa's corrector of PISO diverged after about forty
  steps in the slit that the SIMPLEC form runs without trouble; `auto`
  takes the SIMPLEC form for a fluid with a law.
- **A viscosity at its cap swings.** On the centre line of a power-law
  fluid the smallest change of the velocity moves the viscosity between
  the cap and a fraction of it; with an index of 0.3 the residuals stalled
  at 10⁻⁶. `relaxation = 0.5` of the viscosity ends it.
- **Never relax the viscosity in a run in time.** The same `relaxation =
  0.5` in the press of a paste with 8 outer iterations per step gave 10 to
  17 % too much force, without a message: the viscosity of the step is still
  on its way when the step ends. With 1 (the default) or 20 outer iterations
  the force was within 2 %.
- **One step of a press is noise.** The force of a dab scatters by up to
  10 % from step to step, when its edge enters new cells. Compare means of
  ten steps.
- **The shear rate of the mixture at a surface does no harm.** A paste under
  a liquid that shears fifty times as fast gets a low viscosity in the cells
  of the surface. Taking the paste's own shear rate there would make the cell
  stiffer and the result worse, since the cell has one viscosity for both:
  the stress is too high already, by 4.6 % on 33 cells, and that halves with
  the cell size.

## Mould filling: a thick melt beside air

- **The corrector of a cell the melt has just entered used the density of
  the air.** The row sum of a momentum row is its time term less the mass
  the cell gains, ρⁿ⁺¹V/Δt + Σ ṁ = ρⁿ V/Δt, so the SIMPLEC mobility
  V/(a_P + Σ a_N) of a cell at the front is Δt over the density of the air
  that was there, while the reconstruction of the pressure force of two
  fluids scales with the new density. The velocity of such a cell was
  corrected 134 times too strongly (15 to 500 m/s in the first step of a
  filling at 0.2 m/s); the run then lived or died by the time step. The
  mobility is bounded by Δt/(a₀ ρⁿ⁺¹) for a phase with a law
  (`Vof::bound_mobility`). Runs of water and air use Issa's corrector and
  do not show it.
- **One pressure correction per outer iteration at a melt front.** The
  second corrector of PISO hands the velocity correction of the neighbours
  on; across a front where the mobility jumps by the ratio of the
  viscosities it left wiggles of 1 m/s in the cells of the front.
- **A momentum solve that stops at its limit is a wrong answer, not a
  slow one.** The rows of a melt of 1000 Pa s beside air are a diffusion
  with coefficients 10⁷ apart; the solver reached its 50 iterations, and
  some steps later the air 10 mm ahead of the front ran away (490 m/s).
  With 300 iterations the same run passed; the limit is at least 500 for a
  phase with a law. Look at the iteration counts of the log before
  anything else.
- **One pass per time step leaves the pressure at the front behind.** The
  correction of a time step knows the inertia ρ/Δt only; a thick melt
  answers a pressure with its viscosity, and the pressure of short waves
  (across the gap, at the front) builds up over many passes. The gradient
  of the developed melt behind the front was right with one pass, the gate
  pressure moved by 6 % with the time step; with three outer iterations by
  1.4 %. Tried and dropped: adding −η ∇·ũ to the pressure (the rotational
  form of projection methods) diverged at once with the mixture viscosity
  of the front cells.
- **Air stays at a wall that does not vent.** A front that rolls onto a
  wall with no slip leaves the cells at the wall half full; the melt then
  slides on a film of air and the pressure of a slit came out 22 % low. A
  sink of a fixed rate only draws air from ahead of the front; the sink of
  `[vof.venting]` acts where the pressure of the cell lies above that
  behind the vents, which is where the melt presses.
- **The load of a wall that vents was too small.** The force on a wall took
  the pressure and μ ∂u/∂n. With `[vof] full_stress` the momentum rows hold
  the transposed stress too; its normal part is zero on a wall without slip,
  but not where liquid moves into the place of the air that leaves, and
  there the pressure is lower by that part. A slot pour of 5 Pa s showed up
  to 9 % less load than the particles; the force now has the whole stress
  (#670).
- **A vent that follows the old pressure lets the load swing.** A film of
  air under 1 cm of syrup of 5 Pa s: the load of the plate jumped from step
  to step between 0 and twice the weight (right only in the mean), and with
  a `pressure_scale` of a few cells of liquid up to 9 000 times the weight
  at the start. More outer iterations do not help, the rate is that of the
  step before. With `[vof.venting] open = true` the rate is in the pressure
  rows, the load does not swing and it is the weight once the air is out.
  While a film of one cell leaves, the load is up to a third too small
  (#670).
- **The pressure at the surface of a thick liquid was several times too
  small.** The pressure force of a cell came from (∇p)_f/ρ_f of its faces
  times its own density. That gives a cell beside air the acceleration of
  the air, as a flow needs that only its density holds back. A thick liquid
  resists by its viscous stress, which is a force: the two cells of a face
  took (ρ_P + ρ_N)/(2 ρ_f) of the pressure difference, so the pressure that
  balanced the stress was too small by that factor. A falling sheet of
  5 Pa s carried 15 to 35 % of the sideways pressure of theory and fell up
  to 12 % too fast, a drop pulled itself round at a rate that hung on the
  time step, and two pools of syrup at rest weighed 9 % too much. Smaller
  steps and more outer iterations changed nothing in the sheet. With
  `full_stress` the faces now divide by the mean density of their cells,
  which gives each face exactly its pressure difference (#670).
- **The gas beside a thick liquid sped itself up.** Honey that runs over a
  surface cut out of the mesh: at the edge of the pool the air reached 15 m/s
  within 20 ms and the time step fell from 4e-3 to 5e-5 s. The transposed
  stress of a face took half its gradient from the air, a thousand times
  that of the honey, times the viscosity of the honey: a force on the air
  that grows with its own gradient. Not the cause were the vent of the wall
  and the pressure force (the run fell without either), and a larger
  implicit share at the walls did not help. The gradient of the face is now
  weighted by the densities, so the stress at the surface is that of the
  liquid (#678).
- **Do not hold a nozzle as hard as you can.** The force that holds the
  closed end of a tube on a path was 1 000 and 10 000 times ρ/Δt: the CG
  broke down ((r, z) < 0) after 0.6 and 0.06 s. Times the density of liquid
  over air the coefficients differ by a million and more, too much for the
  multigrid in single precision. A nozzle on its way is now held 100
  times, which keeps the air out; one that stands 10 000 times (#678).
- **The transposed stress did not survive the front.** As a flux, with an
  implicit share, with weights per face that end it at the front, and as a
  force per cell from the gradient of the viscosity inside the melt: each
  diverged where the viscosity jumps by seven orders at the density of
  air. A filling runs without it.
- **A plan view in two dimensions is not a thin part.** Its only walls are
  the edges of the cavity, the front is that of a deep channel (the middle
  half a width ahead of the walls) and a long layer of air lies along the
  edges. Mesh the thickness.
- **A closed cavity needs the vent in the pressure equation.** Two gates
  and no outlet diverged in the first steps: the air has nowhere to go,
  and a vent that acts as a source of the old pressure lets the pressure
  of the enclosed air swing without bound. The open vents
  (`[vof.venting] open = true`) put the slope of their rate by the
  pressure on the diagonal of the pressure rows (`Flow::vent_rows`), and
  the pocket settles just above the vent pressure within the step.
- **Vents at the walls leave a sheet of air where two fronts meet.** The
  bulging fronts touch in the middle of the gap first and enclose air at
  both sides of it, away from the cells that a wall vent reaches when the
  cells at the wall are already half full (fraction 0.64 stayed in the
  meeting plane). `everywhere = true` vents every cell. The gas cannot be
  compressed here, so a pocket without a vent stops the melt at once.
- **A gate pressure that stands from the first step diverges in it.** A
  constant `static-pressure-inlet` of some bar on a cavity at rest failed
  in step 1, with the operating pressure given too; the same pressure as
  an expression that rises within 0.02 s runs. Not solved, only avoided:
  the cases ramp. A case whose pressures are all expressions needs
  `[fluid] operating_pressure`.
- **A full cavity levels its pressure out slowly.** After two gates at
  5 bar had filled the slit, the middle lay 1.8 bar below the gates 0.03 s
  later, 0.4 bar after 0.23 s and 0.25 bar after 0.43 s, although nothing
  flowed any more. The corrector of a time step moves the melt with the
  mobility Δt/ρ of a plug that slides along the walls, ten thousand times
  that of a melt that sticks to them; the momentum equation takes most of
  each correction back, and the pressure creeps to its level over some
  hundred steps. Tried and dropped: a mobility bounded by the friction at
  the walls, 1/(ρ/Δt + η/d²): the melt at rest has the cap of its law as
  viscosity, and the first step failed. Packing (stage P3) needs a
  pressure equation that knows the friction.
- **The mobility of a melt between walls is the answer of its momentum
  rows, not their row sum.** What cured the slow levelling: D = A⁻¹V,
  one more solve of the momentum matrix with the cell volumes on the
  right, per outer iteration. Summed over a gap it is H³/(12 η), the
  conductance of the lubrication theory, and a pressure then spreads
  through a compressible melt as the exact diffusion law says (1.5 % on
  8 cells across; 17 % with Δt/ρ). Two things it needs. It must not
  reach the front: used in every cell it put the gate pressure of a
  filling 7 % low and a cold slit diverged; with one layer of melt
  around a cell 5 % low; with three layers the fillings give the numbers
  they gave. And it is on only for a phase with a `pvt` table, so that
  nothing else moves. (*2026-12-30:* the front needed the viscosity of a
  face from the fractions of its cells, see the next item; with that a
  phase without `pvt` takes the mobility up to the front.)
- **A cell that is thin, at a wall and half full of gas runs ahead of a
  thick liquid.** A syrup of 88 Pa s pushed into a channel at 1 m/s had up
  to 4.2 m/s beside its front (1.5 m/s is exact), and with `[energy]` such
  shear comes back as friction heat. Two causes, and one alone does not cure
  it. (1) The corrector
  moved it with Δt/ρ of the light mixture, although its neighbours hold it.
  Now the melt takes D = A⁻¹V and the gas Δt/ρ, in a cell of both
  1/D = α/D_melt + (1 − α)/D_gas. A switch at a small fraction gave bursts
  when the front crossed it, and D = A⁻¹V in the gas as well let a filling
  channel run away. (2) The viscosity of a face used the volume fraction that
  its flux carries, which is 0 or 1 beside a front: a mixed cell between two
  "gas" faces felt no friction. Now it takes the fraction interpolated from
  the two cells. The channel then has 1.5 m/s. The gate pressure of a filled slit rises as exactly as
  before (−2.7 % instead of −2.9 % on 8 cells). Without (2), (1) gives
  −4.9 %. More outer iterations do not help.
- **A sink of the melt belongs in the advance of the volume fraction
  too.** The volume a compressible melt gives up is taken out of the
  pressure rows; left out of the advance of α, the fraction of full
  cells drifted above one in a heated box and the clipping ate mass.
  With the same rate in both, α stays one to 1e-11 and the mass of a
  closed box to 3e-9.
- **A melt carries no tension, and the rule for it took three tries.** A
  part that cools after the pressure is gone would fall to −50 bar and
  lower in a closed cavity (the law goes on linearly below its reference
  pressure). Now the gas phase takes the room there. (1) A rate by the
  distance below the reference pressure alone, stiff and in the pressure
  rows with its slope, kept a cooled box exact but turned a dip of the
  pressure at the gate of a hot part let go quickly into gas at once: 2 %
  of the melt was blown out. (2) Bounded by the room that the cooling
  melt of the cell gives up, with no slope where the bound holds, the
  rule switched on and off between outer iterations and the cooled box
  diverged; bounded by exactly that room, a pressure that had fallen
  below never came back (0.3 bar below the air). (3) What stands: a band
  of 1000 Pa around the reference pressure, no gas above it, twice the
  shrink rate of the cell below it, exactly the shrink rate in its
  middle, and the slope in the pressure rows all through. The cooled box
  stays within a hundredth of a pascal of the air and leaves the exact
  void. Book the gas in the volume account as the pressure rows took it:
  a bound applied afterwards put the account of a run 1.4e-5 off.
- **The thermal shrinkage must not be lost between two pressure
  solves.** The temperature moves after the pressure solve of a step.
  Taking the old volume from the new temperature dropped the thermal
  part of the change; the volume is now measured from the temperature
  and pressure that the last pressure solve saw, so the shrinkage arrives
  one step late and whole.
- **The Tait law jumps at its transition under pressure.** With b6 > 0
  the melt branch and the solid branch do not meet at T_t(p) for p > 0.
  A row of cells that passes it together changes its volume at once: the
  weight of a held part dips by 0.03 % and the pressure inside lies above
  the gate for a moment. It is the law, not the solver; a check that asks
  for a weight that never falls fails on it.
- **Carry the integral of the crystallisation rate, not the
  crystallinity.** The rate form of Nakamura's model, ∂χ/∂t = n K (1 − χ)
  (−ln(1 − χ))^((n−1)/n), is 0 at χ = 0 and never starts without a seed,
  and it is stiff near χ = 1. θ = ∫ K(T) dt has a source that does not
  depend on θ; it rides as an ordinary transported scalar (per unit mass,
  so the air in a cell does not count) and χ = 1 − exp(−θⁿ) comes after.
  The Avrami curve then holds to round-off with any time step.
- **The heat of crystallisation is the heat of the step the scalar just
  made.** Taken as χ(θ) − χ(θ − K Δt) over Δt, the heat of a run sums to
  the crystallinity it made: an insulated melt warms by 25.00005 K of
  25 K. The rate form n K θⁿ⁻¹ exp(−θⁿ) at the new state would only meet
  that to the order of the time step.
- **A transported scalar needs a diffusivity above zero, and a heat per
  cell needs the source buffer of the energy field.** The scalar of the
  crystallisation gets 1e-30 m²/s. Its heat did nothing in a case without
  any other heat source, because the energy field allocates its source
  only for the features that are known to need it; a phase with a
  `crystallisation` table is now one of them.
- **A mould behind a wall: the flux to the steel, the temperature to the
  melt.** The steel takes the heat flux that the wall condition of the
  energy solve took (2k/Δ (T_wall − T₁) with the wall temperature of the
  solve and the layer temperature the solve saw), then steps; the melt
  gets the new layer temperature as the far side of a convection
  condition. That order keeps the heat to round-off and is stable with
  any time step; a steel temperature given to the melt as a fixed wall
  value, with the flux worked out afterwards, loses heat in every step.
- **The energy equation of a compressible melt carries heat by volume.**
  The `density` of a phase with a `pvt` table stays the density of its
  heat capacity, so the heat of the volume the melt gives up as it
  shrinks leaves the books, and the melt the holding pressure pushes in
  brings its heat anew: 5.6 % of the heat of a cycle in the slit. The
  account of the mould showed it (`shrinkage_heat`); before that it
  looked like a leak of the gate account. Not repaired: the part cools as
  if it were lighter by that share.
- **A gate fed at the melt temperature never cools.** "The hottest place
  of the part below the ejection temperature" was never true for the
  slit: the cells at the gate stay at 180 °C by conduction from the
  boundary. The ejection rule is a share of the volume
  (`ejection_share`).
- **A boundary named in a table of the case may be no wall.** The reader
  of `[mould]` first gave every named boundary a thermal condition; a
  symmetry plane among them then failed in the energy reader with its
  code (THM003) before the mould could name the mistake (MLD001).
- **The largest difference between the front directions of neighbours is
  not a weld line.** It marked the bent front along every wall. A weld
  cell is a cell that fills after two neighbours on opposite sides (a
  ridge of the fill time); its angle comes from the directions on the two
  sides. Fill times of whole time steps make the ridge two cells wide and
  the angles coarse: the time is taken within the step, where the
  fraction passes one half.
- **The heat balance of the report counts a filling with the heat
  capacity of the gas.** The ledger of the first law takes the storage and
  the heat that comes in with the mass flow at the specific heat of
  `[fluid]`, also where the melt is; in a filling the balance lacks about
  half of the flows. The temperatures themselves use the mixture. Open.

**Large deflection, buckling and fibres in the structural solver (step 41,
stage R4, #568).** (1) A beam of solid elements checked against beam
theory needs the reference that fits it: a bar held at both ends buckles
between its points of inflection, half its length apart, and at ten
thicknesses the shear takes 2 % off Euler's load (Engesser). The first
run was 2.2 % low against Euler alone; the reference was wrong, not the
solver. (2) The end of a cantilever bent far turns by a radian: a point
on the edge of its end face is not on its axis any more (1 % of the
length here). Compare the mean of two opposite edge points. (3) A part
that is exactly flat stays flat in a large-deflection run past its
buckling load, and nothing fails: the only sign is a negative pivot of
the tangent (`negative_pivots`). It takes an `imperfection`. (4) The
stress at a node between two elements with other fibres is the mean of
two stresses that differ. Sums of nodal stresses over a section are not
the balance of the elements (5 % off in the strip); judge the balance by
the forces at the supports. (5) Twenty-node hexahedra have no node in the
middle of a face: name edge points in `[points]`.

**The stress of a moulding: the melt pressure in the stress march (R2,
#564).** Three things failed before the march ran on the fields of a
moulding. (1) The melt as a stress −p at its integration points leaves
forces at nodes inside the melt wherever the pressure falls along the
flow path; nothing in the march resists them (the melt has a stiffness of
10⁻⁶), and the step never reaches balance. Those differences are the
flow's: the march now takes ∫ N ∇p off, with p linear between the corners
of an element so that the 2 × 2 × 2 rule integrates it exactly, and nodes
that no solid element reaches carry no force. (2) An element that is
solid at some of its points has shapes that strain no solid point; the
pressure pushes on them, with a force v · ∇p that no stiffness answers
(the step stalled at 1.5 · 10⁻⁶ of the forces, just above the limit).
**Do instead:** under a melt pressure an element sets as a whole. Without
a pressure the points set one by one as before (R1). (3) A relaxation
table that is linear between 20 °C with 10⁹ s and 90 °C with 20 s gives
half of 10⁹ s at 55 °C: nothing relaxes at mould temperature. Give the
table a point at every decade. Which way relaxation moves the stress of
the free part is not fixed (the layers that were solid longer give up
more); only the stress in the held mould must fall.

**Fibre orientation (P6, #566).** (1) The tensor is turned after the
step, cell by cell, as an ordinary differential equation with substeps
by strain; a source term in the scalar equations would tie the time step
of the flow to the strain per step and lose the trace. (2) Runge-Kutta
substeps of 0.1 of strain missed 10⁻⁶ in a stretch (the motion is
exponential there); 0.05 holds it. (3) The cells of a generated mesh are
not stored row by row: a check that reshapes a cell field into rows
compares the wrong cells (it showed errors of 0.5). Use the cell centres
of the file. (4) A section through the thickness shows the skins (shear)
and a core that keeps what it came with; the fibres across the flow in
the core of a real plate come from the spreading of the melt in the
plane, which such a section does not have: it takes a second case in the
plane, or three dimensions. (5) A fluid of 10 Pa s on
0.5 mm cells diverged with the default corrector within 13 steps, as the
thick melts of P2 did: `corrector = "simplec"`.

**Resins that cure (P7, #572).** (1) The cure is advanced after the
step, cell by cell, like the fibres: its rate depends on the cure
itself, so it is no source that is a function of the temperature alone,
as the Nakamura integral of P4 is. (2) The heat of a step enters the
energy equation of the next step. The sum is exact (an insulated resin
ends ΔH/c_p warmer), but the temperature lags the cure by one step: keep
the step well below the time of the fastest cure. (3) `heat.csv` books
this heat, and that of the crystals of P4, in its column `released`, as
the solve of the step took it. (4) A power-law resin of 200 Pa sⁿ with
n = 0.6 filled the 40 mm slit in 20 ms at 20 bar; shear thinning makes
the fill time go with the pressure to the power −1/n. 1 bar gives the
0.50 s of the case. (5) The probe at the wall sits in hot air until the
resin arrives: its first rows show the wall temperature, not the resin.
(6) After a restart the viscosity factor of the cure is 1 for the first
step (it is renewed when the cells cure at the end of a step).

**The heat of two fluids (#579).** The surface and the temperature must
move with the same flux. α moves at the start of a step with the fluxes
of the step before; until #579 the energy equation took the fluxes after
the pressure solve, and it stored the ρ c_p of the new α. A front cell
that goes from air (ρ c_p = 1.2 kJ/(m³ K)) to melt (2 MJ/(m³ K)) then
gets melt that is too cold: a filling lost 1.3 % of its heat, 6 % in its
first milliseconds. The rows now take the fluxes that moved α (`m_moved`)
and the ρ c_p of level n, ((ρc_p)ⁿ(Tⁿ⁺¹ − Tⁿ))V/Δt + Σ Ċ_f (T_f − Tⁿ⁺¹):
with Σ Ċ_f = −Δ(ρc_p)V/Δt this is the conservative step, as the passive
scalars had it before. A scalar that runs beside the temperature (cure,
crystals, fibres) moves the same way now. Cases with `[vof.phase_change]`
or with ice below a free surface keep the old rows: their front cells are
held at the temperature of the change.

## Cavitation runs: the sheet onset and the cavity pressure

- **Let the liquid give way when a cavity closes for good.** When the last
  vapour of a cycle collapses, a liquid of constant density stops within one
  time step, and the pressure of that step has no bound. The erosion rig
  (`two_fluid_cavitation_erosion.toml`) ended there at 3.14 ms: −9·10¹² Pa in
  the next step. For water set `liquid_density = "if97"` in
  `[two_fluid.energy]`: the compressibility enters the pressure equation, the
  collapse gives a water hammer of about 100 bar that dies out, and the run
  goes on.
- **Half pressure steps carry a run over a rebound.** The same rig broke at
  3.3 ms, when the first sheet had collapsed and the water sprang back.
  `[solver.pressure] relaxation = 0.5` with 8 outer iterations passed.
- **A failed volume check at the end can be a matter of the last step.** With
  loose tolerances the volume account of a step lags by 2·10⁻⁴ to 5·10⁻⁴ of
  the flow while there is vapour, and `foehn` ends with a failed check; a run
  that happens to stop without vapour passes. Converged steps (40 outer
  iterations, pressure tolerance 1e-4) closed it to 6·10⁻⁹, so nothing is
  lost. Let `[[schedule]]` converge the last few steps.
- **Loose tolerances pay.** With vapour in the domain most of the time goes
  into the pressure equation. `[solver.pressure] tolerance = 1e-3` and 5
  outer iterations took 1.07 s per step where 1e-8 and 10 took 2.8 s, and the
  vapour volume differed by 0.2 %.
- **The first steps of a sheet are the hardest of a cavitation run.**
  Vapour fills cells within a few steps next to a steep pressure rise; the
  outer iterations of such a step stall at their cap and the next step
  diverges (Hord's ogive: 312B, 312C, hydrogen, the mesh twice as fine).
  From a restart a few steps before the failure, a momentum relaxation of
  0.85 (or 0.7) passed; 30 outer iterations, 500 pressure iterations and,
  on the fine mesh, half the time step did not. Switch it on with
  `[[schedule]]` just before the sheet forms: from the start, 0.85 cost
  2.5 times the outer iterations of the gentle start-up (0.7 took every
  step to the cap), in the cavity it saves some.
- **A restart file written at a divergence is not a state to continue
  from.** It held the failed step (α sub-steps of `usize::MAX`, GEN001 on
  the first step). Give long runs `run.restart_interval` or
  `run.restart_times` before the expected trouble.
- **The outlet of a cavitating body sets the closure, not the inlet
  pressure.** With the inlet velocity given, the inlet pressure follows the
  cavity pressure (the vapour pressure of the cooled liquid): 8 kPa less at
  the outlet gave 0.4 kPa less at the inlet and a 1 mm longer cavity. Do
  not tune the outlet to match a measured upstream pressure.
- **A run continued into its own output folder rewrites `run.jsonl` and
  the CSV files.** The times of the earlier fields are then only in
  `series.json`; scripts that map steps to times read it first
  (`examples/studies/hord_ogive/compare.py`).
- **An injector nozzle at the full pressure drop from rest starts with a
  vortex that spoils the run.** The jet's front rolls up in the chamber,
  its core falls below the vapour pressure and a vapour cavity forms there.
  In the Winklhofer throttle it held the pressure at the hole's exit at 20
  instead of 30 bar; Spray A diverged in it. Start with a chamber pressure
  at which nothing cavitates, let the first vortex leave, then lower the
  outlet pressure with a table of time (`[tables.…]`) and shorten the step
  with a `[[schedule]]` (`two_fluid_cavitation_winklhofer.toml`).
- **Look at the worst cells of `divergence.md` before blaming the vapour.**
  The throttle at 60 and 70 bar failed at the same time, just when the sheet
  was expected. The cells named were in the sac on the axis, slanted by up to
  79°. A mesh whose lines meet the wall and the axis at right angles (largest
  slant 13°) runs through.
- **In a sheet at injector pressures the vapour runs away from the liquid.**
  Vapour of 0.03 kg/m³ in a pressure gradient of 10⁹ Pa/m reaches thousands
  of m/s when only drops of 5 µm hold it back. The throttle at 80 bar broke
  on it at 133 µs, half the time step and a momentum relaxation of 0.85
  moved that by 1 µs. Drops of 1 µm (`two_fluid.blending.liquid_diameter`)
  keep the two together, as the homogeneous mixture models of nozzle flows
  assume: the flow is the same within 0.2 %, the run passes, and a step takes
  2 to 5 outer iterations instead of 10.
- **At 1500 bar the shed vapour collapses in the chamber and ends the run.**
  Spray C broke at 18.2 to 18.6 µs with every setting tried: half the time
  step, momentum relaxation 0.5 to 0.7 with 30 outer iterations, pressure
  relaxation 0.5, 1000 pressure iterations, a full multigrid setup for every
  stalled solve, limiters, drops of 0.1 µm, first-order velocity. The last
  fields show why: where the cloud that left the hole collapses in the
  liquid-filled chamber, neighbouring cells stand at +4200 and −1200 bar, the
  water hammer of a liquid that cannot be compressed. The hole does not
  notice. Take the means before the cloud collapses; a longer window needs a
  compressible liquid or a chamber of gas.
- **Do not judge a cure by its residual.** `two_fluid.virtual_mass = 0.5`
  with drops of 0.1 µm lowered the continuity residual of Spray C a
  hundredfold and halved the outer iterations, and looked like the cure. The
  run still broke in the collapse, and started before the pressure falls it
  broke at 14.4 µs in the inlet radius, from a residual of 2·10⁻⁴ within one
  step. A cure counts when the whole run from its start gets through.
- **A growing sheet pushes liquid out of the hole.** The mass flow at the
  exit is then larger than what the hole takes in (by 2.6 g/s of 12.8 in
  Spray C, by 0.5 of 8.5 in the throttle). Average after the sheet has
  reached the exit, or check the vapour volume in `cavitation.csv`.
- **Do not hand the volume of growing parcels to the continuity step by
  step.** The first two versions of `[nuclei.hybrid]` did. With the growth of
  all parcels as a source one step behind, the pressure and the bubbles
  answered each other and the run diverged at step 3. With the volume of a
  bubble given in the one step in which it became vapour, every change over
  gave a pulse of 10 kPa that drew more bubbles past their threshold; the run
  broke at 1.5 ms. Spread over ten steps (`smoothing_steps`) the same run goes
  through.
- **Start a cavitating machine from its steady flow.** Water that starts at
  one speed everywhere hits the blades with a water hammer. `--restart` with
  the file of a steady run of one liquid starts the two-fluid run from its
  velocity, pressure and turbulence. Keep the pressure behind the machine high
  at first and lower it with a table of time.
- **Relax the pressure on a mesh with slanted cells.** The passage of the
  Potsdam propeller has cells slanted by up to 83° beside the blade edge. With
  the full pressure correction the outer iterations of a time step grew
  instead of shrinking. `[solver.pressure] relaxation = 0.4` made them
  converge. The same setting (0.5) carried the erosion rig through the
  rebound after its first collapse.
- **Relax the velocity when a small cavity at a wall breaks the run.** The
  propeller broke at 18.8 ms in the cavity between blade root and hub.
  Stricter outer iterations made each step up to ten times dearer and cured
  nothing. `[solver.momentum] relaxation = 0.8` passed at no extra cost, and
  so did half the time step.
- **A thin cell full of vapour runs away.** In the propeller run the vapour
  of a few cells at the blade reached speeds that asked for 2 000 sub-steps of
  the volume fraction. With drops of 10 µm and bubbles of 100 µm nothing held
  it back. Drops of 1 µm and bubbles of 20 µm do. Set them from the start: the
  switch in the middle of a run broke it in the first step.
- **No tetrahedra on a knife-sharp blade edge.** Their layers fold there. The
  steady run of the propeller broke in its first iterations on them, and runs
  on hexahedra laid round the section.


<a id="host-round-trips"></a>
## Host round trips of a GPU run: count them by source line

- **The number of downloads in a profiler does not say whose they are.**
  Nsight showed 450 downloads per iteration of the heat pipe; the book of
  copies (`timings.host_transfers` in `flow.json`, by source file and
  line, the same on a CPU run) gave 59 of them to host loops. Read the
  book before planning which loop to move.
- **Time between two phases of the run-time table is easy to miss.** The
  search for the nearest wick surface took 15 s at the start of each heat
  pipe run and stood in no row: compare the sum of the rows with the
  elapsed time first.
- **A comparison script removes the tables of its earlier runs first.**
  `gpu_before_after.py` copied a sweep's summary only when every row passed
  and then read whatever lay in its folder: after two failed rows it printed
  the copies and speed-ups of another change, all marked PASS. Delete the
  outputs at the start, and take a sweep's table whenever this run wrote it.
- **A kernel is not faster because it is on the device.** The parcel
  tracker moved into a kernel in three stages, each judged by copies and
  CPU time; the first GPU run showed evaporating sprays up to 18 times
  slower than with the host tracker (a few thousand long serial walks in
  double precision). Get one GPU timing of the first stage before building
  the next, and keep the old path as the default until the GPU run says
  otherwise.

<a id="vof-layers"></a>
## Volume of fluid: layers, periodic pairs, restarts

- **Gravity in `[vof]` is explicit in α.** A layered flow with a step above
  the period of the interface's gravity waves on one cell mixes the layers
  although the Courant number is tiny. Check the wave limit before looking
  for a bug in the pair.
- **The density of a face is that of the fluid that crosses it, not of the
  fluid beside it.** Where the flow turns at an open top, it changes from
  water to air in one step. The velocity of the cell below took the pressure
  force of that face divided by the light density and jumped by a factor of
  a hundred; the run went on with a tiny step or stopped much later. A jump
  of the kinetic energy in `balance.csv` shows the step where it began.
- **A viscosity jump with ν Δt/Δx² far above 1 needs outer iterations.** The
  transposed part of the viscous stress is explicit within an outer
  iteration, and a short periodic box diverged with one of them. Three are
  stable.
- **A slope across a face, Δp/(d·n̂), has no bound on a slanted face.** The
  pressure force of a cell in `[vof]` came from such slopes. On faces that
  stand almost edge-on to the line between the centres, and in flat layer
  cells, the velocity then grew from step to step although the same mesh ran
  with one fluid. The fix is the least-squares weights of the pressure
  gradient, which one fluid uses as well. Test for it with two fluids of the
  same properties: they must flow as one.
- **Take the growth rate of an interface wave from the full viscous
  dispersion relation** (Chandrasekhar 1961, eq. X(113)). A common
  approximation was 7 % off at the viscosity of the test, which looked like
  an error of the solver.
- **Whatever a kernel takes from a neighbour cell goes through the pair:**
  its centroid with the shift, its gradient with the turn. α alone is
  right without either, and then only the normals and the curvature of
  the faces on the pair are wrong.
- **On ranks, sum over the neighbours of a cell in the order of
  `cell_faces`**, never by the local face number: a rank numbers its faces
  another way, and the evaporated mass differed at 1e-15. Sums over all
  cells (the volume, the latent heat, the clipped volume) go through
  `ExactSum`, in one `add_slice` per field: value by value cost 4 % of the
  run.
- **On a deforming mesh a wall that speeds up leaves the old fluxes
  discontinuous**, and a full cell beside it would over- or underfill. One
  projection of the volume fluxes with a uniform coefficient before the
  advection repairs it. The Courant number of THINC takes the volume of the
  sub-step, not that of the end of the step.
- **A slug pushed through a pipe: the cell velocity at the interface lags
  behind the face flux** by 8 % with the default `rhie_chow` (its old-level
  term keeps the difference alive while the density of the cell changes)
  and by 0.5 % with `"transient"`. The pressure and the volume are right
  with both. It looks like an error of the moving mesh and is not.
- **Never let the sign of a flux that should be zero choose a value.** The
  flux through the side plane of a wedge is round-off of either sign, and it
  chose between the fluid of the cell and air for the viscosity there. The
  drop got a swirl, and one bit in the input grew to 1 % in 40 steps. It
  showed as "CPU and GPU differ". When they do, first compare two CPU runs
  whose input differs in one bit: if these differ as much, the GPU is not
  the cause, but the sensitivity may still be a fault. The two-fluid model
  had the same fault, and its cases had been called chaotic for days.
- **A dam break on a coarse mesh gains more kinetic energy than gravity
  gives.** With 17 cells over the height of the water the surplus is 6 to
  11 % in the first 0.15 s and then stays, with every time scheme, with and
  without a subgrid model. Judge a balance of energy against a finer mesh,
  not against 100 %.
- **Compare a measured pressure peak with the same mean in time.** The peak
  of the impact on a box lasts some milliseconds. As raw values the run was
  14 % low, as means over 0.02 s 3 % low.
- **Averaging two-fluid fields over a file with several blocks:** the points
  of each block count from 0. Without the offsets of the blocks the cells get
  wrong corners and no error is raised.

<a id="gpu-serial-threads"></a>
## A GPU entry with one thread for a block of particles

The reductions of the particle solver use one thread for a block of 64 or
256 particles. That is cheap for a few loads and additions for each
particle, and dear for real work: a thread of a GPU alone is many times
slower than a CPU core. The loads on the walls ran the whole pair sum of
every particle of its block in one thread. As long as they were read only
for a monitor row nobody noticed; sampled every fourth step (#499) they
cost 4 to 6 ms a step at every size, and the solver on the GPU was 1.7 to
6 times as slow (Tesla T4 and RTX 2080), with the same results. The CPU
code was as fast as before, so no test showed it.

- Per particle work that walks a list belongs into an entry with one thread
  for each particle; blocks only add up.
- A change to what runs in every step of a solver with a GPU path needs a
  run of its check command on a GPU, and the speeds compared with the
  table in the gallery: the results alone say nothing.

<a id="new-stable-lints"></a>
## A new stable Rust can fail every branch at once

The gate runs `stable` with `-D warnings`. On 2026-12-24 Rust 1.101 changed
what clippy reports and every pull request, and `main`, turned red with no
change of the sources.

- Look at whether the lines named are your own before you touch a branch.
- Fix it once, in a small pull request of its own, after `rustup update
  stable`; the other branches then take `main` and run again.
- `then_some` evaluates its value in both cases: check that each one the
  lint asks for cannot panic (floating point only here).

<a id="plumes-in-the-atmosphere"></a>
## Plumes in the atmosphere (fog track C12)

- **Real temperatures need the cooling of rising air.** Air with a measured
  sounding cools with height and yet lies stable. Without
  `energy.pressure_work = "hydrostatic"` the solver reads the same sounding
  as unstable, and a plume keeps its heat: over 200 m that is 2 K, as much
  as the whole excess of a diluted plume.
- **The outlet needs the weight of the air around.** With a density that
  changes over the height a uniform reduced pressure on the outlet drives a
  false wind. Take g ∫ (ρ_ref − ρ) dz of the undisturbed air as a table over
  z (`examples/meshes/cooling_tower.py NAME --profiles` prints it), with the
  density as the solver takes it, at the one thermodynamic pressure.
- **Start small.** The first steps push a warm column into standing cold
  air. A fixed step of 1 s (Courant number 14) diverged in the pressure
  equation; an adaptive one from 0.05 s that grows 1.5 times per step to the
  same Courant number runs.
- **Raise the cap of the eddy viscosity.** 100 m over the ground a neutral
  wind has ν_t = κ u* z of about 20 m²/s, a million times the viscosity of
  air. The default cap `turbulence.max_viscosity_ratio = 1e5` held it at
  1.4 m²/s in nearly every cell: the plume of Lünen hardly mixed, rose too
  steeply, and looked plausible. Nothing warned; since then a cap that
  still acts at the end gives TURB008. Look at ν_t of the undisturbed wind
  before you compare a plume.

<a id="run-time"></a>
## Making large CPU runs faster

- **Split work by matrix entries, not by rows.** On a stretched mesh a
  coarse multigrid level has a few thousand rows with hundreds of entries
  each. A rule "small levels on one core" that counts rows left most cores
  idle there and cost much of the time of the pressure solver.
- **Look for the windows in which one thread works.** `perf record -g` and
  the share of time slices with samples of a single thread show the serial
  parts at once; a list of the most expensive functions does not.
- **Large pages and other allocators gave nothing** (15.1 to 15.7 s against
  14.7 s).
- **The order of the cells decides more than most settings:** 1 million
  cells in random order took 2.5 times as long as in the order of the
  mesher. The run names it (`cell-order`).

<a id="measured-heat-sinks"></a>
## Heat sinks against measurements (metal and air on one mesh)

Lessons of the printed heat sinks of gallery 511.

- **The energy solve of metal and air needs the multigrid preconditioner.**
  Printed aluminium conducts 5 000 times better than air. With the default
  Jacobi preconditioner the energy solve hit its limit of 300 iterations in
  every outer iteration, and took most of the run time. `[solver.energy]
  preconditioner = "reduction"` needs about 20 iterations and gives the
  same result.
- **A steady run of an array of blunt fins may never settle, and that need
  not hurt.** On the whole strip of the pin array the wake behind the last
  pin swings from side to side on the medium mesh at every speed. The
  residuals stay near 10⁻³, the run ends as not converged, the pressure
  drop swings by 1.4 % and the thermal resistance by 0.04 %. The coarse
  mesh hides the swing and converges. Look at the monitors before you
  trust or reject such a run; where the fin row is its own mirror image,
  half a row between two symmetry planes holds the steady flow and gives
  the same thermal resistance to 0.1 %.
- **A monitor reads boundaries of the flow mesh only.** The boundaries of
  a solid region and the faces between two regions (`interface-<region>`)
  are unknown to `[[monitor]]` (MON003). Their mean temperature and heat
  flow are in `flow.json` (`solves[0].scalars[0].boundaries`) at the end of
  the run.
- **A published air speed may be a point reading.** The source converts a
  pitot reading in the middle of the duct with an assumed profile. Set the
  run against the measured pressure drop, which needs no such assumption,
  and report the speeds as a result.
- **Read first what the reference part is.** The planning text called the
  reference of the source a sink with straight fins; its drawings show an
  array of rectangular pins. The dimensions decide, not the summary.

<a id="settings-searches"></a>
## Settings searches: what makes a gain look larger than it is

Lessons of the three searches of gallery 535 (`foehn study settings`, D566).
Each one first gave a wrong or flattering number; the tool now guards
against all of them, and they apply to any comparison of settings by hand.

- **A quantity that is zero but for round-off has no relative deviation.**
  The mass flow through a wall (10⁻³⁵ kg/s), the pressure force on a
  symmetry plane, the pressures of plane Couette flow (10⁻¹³ Pa) and a force
  component across the flow gave "deviations" of order 1 to 100 between two
  runs that agree to twelve digits. A quantity is measured against the
  scale of its group (for pressures and temperatures the spread, not the
  level), walls carry no mass flow and symmetry planes no load in the
  answer, and pressures that differ by less than 10⁻⁸ of the largest stress
  on a boundary are one pressure.
- **Wall times on a machine that does other work move by 10 to 20 %.** The
  first run of the case as it is took 11.4 s, its two repeats 9.6 s. Run the
  case as it is and the candidates that matter again, in turn, take the
  median, and let no gain count that is within the spread of the case as it
  is. Measure that spread on each mesh: one slow first run on the search
  mesh must not decide what holds on the finer one. A cost counted in
  iterations has no such noise.
- **A finer mesh at the same time step is another problem.** The start of
  the cavity with two pressure corrections per step and a time step of 0.1 s
  holds on 128 × 128 cells (Courant number 12) and not on 256 × 256: the
  kinetic energy came out three times too high and the run failed its own
  check against Ghia (RUN007), while the reference with three corrections
  and tight linear solves was right. Halve the time step with the cell
  size. A search that finds the case as it is off its own reference on the
  finer mesh confirms nothing there, whatever the candidate does.
- **A gain bought by stopping earlier is not a gain of the settings.** With
  `solver.tolerance` among the settings the fastest candidate is nearly
  always one that stops earlier, at a deviation that is still inside the
  bar. Report the gain at the stopping test of the case beside it; on the
  coupled backward-facing step that second number is zero.
- **A conservative case file is an easy baseline.** The conjugate cases of
  the catalogue ask for an energy solve to 10⁻¹⁰ in up to 300 iterations
  (see [Heat sinks against measurements](#measured-heat-sinks)); most of
  the gain on the heated wall is that solve cut short. Say what the
  baseline was before quoting the gain.

<a id="two-fluid-closures"></a>
## Judging the closures of two fluids (large-eddy simulation)

Lessons of the 84 runs of gallery 522.

- **A closure that correlates well on filtered fields need not improve a
  run.** The flux of the volume fraction correlates 0.6 to 0.9 with the exact
  term. In decaying turbulence it changes the energy by 1 %, in a mixing
  driven by gravity it matters. Compare runs with `post.aposteriori`.
- **One flow and one mesh ratio mislead.** At mesh ratio 2 the mixing asks for
  more dissipation, at ratios 4 and 6 a run without a model has the energy of
  the fine run at 3 s, because it started late and dissipates too little. Look
  at the thickness of the layer beside the energy.
- **Half upwind at the interface** gives the best energy at ratio 6 in the
  turbulence and takes half of the small scales away. Look at the spectrum.

<a id="sph-inside-walls"></a>
## A particle inside a wall

The 1 mm runs of the gear (#501) stopped after 0.43 s with a particle faster
than sound. One particle of oil had got into a tooth.

- **Inside a solid the density can only rise.** Only the motion along the
  normal of a wall particle compresses, and liquid that leaves a wall opens a
  gap. With wall particles on all sides every motion comes nearer to one of
  them and nothing opens. A particle beside a wall now stops at 10 %
  compression and is moved away from the nearest wall particle.
- **Do not take the pressure away to cure it.** The first guard gave such a
  particle no pressure at all: on the gear more particles got into the teeth,
  because the pressure is also what keeps them out.
- **Look at where the fast particle is, not only at what it does.** The first
  suspects were the splitting and the tension limit, because the first fast
  particle of a run was one born of a split. That one was harmless. The one
  that stopped the run had no liquid neighbour: a test of the point against
  the surface of the gear found it inside.
- **A limit must hold in every pass that reads the value.** With that cured
  the run at 3000 rpm still stopped after 0.27 s, 6 mm away from the gear.
  The density was held at the largest tension (`tension`, 90 kPa) at the end
  of a step, but the forces read the density half a step on, without the
  limit: a particle that pulled away had -6.8 MPa. The pairs inside the
  liquid turn a tension into a push, against clumping, so it pulled away
  faster still. The output files showed -90 kPa; printing each force of the
  fastest particle inside the step found it.
- **A one-sided wall force is a pump beside passing teeth.** With the runs
  stable the gear had half the measured torque: no oil got between the teeth.
  The wall damped an approach and not what left. That is right
  for a floor, but a tooth that passes comes nearer and leaves 880 times a
  second, and the pushes added up: the oil stayed two spacings away at every
  size of the particles.
- **A void one particle thick at a wall is no free surface.** The ends of the
  same gear lost their oil within two turns: the first row of particles was
  flung out, the rest of the row counted as free surface, a free surface
  bears no tension, and nothing drew oil after it. The mean over the whole
  bath hid it; the fill by distance from the wall showed it, together with
  the friction that the theory of the boundary layer gives for the ends.
- **A switch for a test belongs where both solvers read it.** The CPU solver
  and the GPU step each find the free surface on their own. A trial written
  into one of them ran for half an hour with the bits of the run before.
- **Try a cure on the real geometry too.** The first one passed every test
  and gave a flat gear the same torque at two sizes; the gear in 3D then had
  five times the measured torque.
- **Two sizes that agree can both be wrong.** 1 and 2 mm gave nearly the same
  torque, and that was taken for "fine enough". A simpler case that must lie
  below, a smooth wheel of the same radius, had more torque than the gear and
  showed the fault in minutes.

<a id="real-gas-and-dense-sprays"></a>
## Supercritical jets and dense sprays

Lessons of the real-gas mixture of gallery 540.

- **The sudden start of a dense jet needs first-order scalars.** The first
  setup of the case started a jet of 351 kg/m³ into gas of 22 kg/m³ at rest.
  The run went to its end, and yet its velocity field was wrong: gas flowed
  back at 20 m/s ahead of the jet and the Courant number peaked at 9. The
  sign was in `history.csv`: the residuals of the outer iterations did not
  fall within a step, and with 20 instead of 5 outer iterations the run
  diverged. Relaxation, other limiters, smaller steps and a ramp of the
  inlet did not help; upwind for the species and the energy did. With the
  ideal gas (ratio 8) the second-order run converges. Always repeat a
  variable-density start with more outer iterations before you trust it.
- **Scalars on the exact line do not prove the flow.** In the same wrong
  run every cell lay on the exact mixing line, because mass and heat mix
  alike in any velocity field. Look at the velocity too.
- **The steady jet stays unsettled for a long time and then converges at
  once.** Its residuals stand near 10⁻³ until the old gas has left the
  domain (1400 of 1635 iterations). A picture taken before that shows cells
  far below the mixing line.

Lessons of the Spray A validation of gallery 545.

- **Run a new case of the long pool to the end of its CI step before the
  merge.** The long pool runs only on main, so a pull request is green
  without it. `spray_a_dense.toml` ended with a failed mass check (3.5·10⁻⁴
  of the largest boundary flow, limit 10⁻⁶) from the day it was merged. Its
  three outer iterations did not settle the density with the pressure; twelve
  close the mass to 10⁻⁸.
- **One outer iteration is not enough for a spray into gas at rest.** The
  default of a transient run is `outer_iterations = 1`; the passes of the
  parcels raise it to 3. The gas then moved at up to 10 m/s everywhere in
  the vessel, also ahead of the jet, and the jet itself looked fine. With 8
  the gas far away is at rest. Look at the velocity where nothing should
  move.
- **The jet is born at the size of the cells.** On cells of 0.5 mm an 84 µm
  jet starts almost 2 mm wide, its momentum moves too much gas, and the
  vapour comes far too late, whatever the breakup model. Refine the first
  10 mm before you touch a constant.
- **A vessel at rest is not laminar.** With a start value of k near 10⁻⁴
  m²/s² the first centimetre of the jet stays laminar and the liquid runs 15
  to 19 mm instead of 10. The measured fluctuation of the vessel (0.7 m/s)
  cures that; the length scale matters too: with 1 mm or more in place of
  0.2 mm the jet spreads too fast behind the transition.
- **Drops that are too small stop the spray and then the run.** KH-ACT
  breaks this spray to drops below 1 µm within 2 mm; they stop at once. With
  KH-RT and `c_rt = 0.3`, or `b1 = 20`, part of the drops falls far below
  0.1 µm; within one time step gas and drops then drive each other to
  impossible speeds (thousands of m/s), every parcel needs up to 100 000
  sub-steps, and the run seems to hang instead of reporting a divergence.
  Look at the percentiles of the drop diameter, not only at the Sauter mean.
- **Change the drops last.** `c_rt` 0.5 or 0.7 moves the liquid length from
  8.7 to 10.4 mm and the vapour penetration by 0.1 mm at most.

Lessons of the wall slip of gallery 685.

- **A gas beside a paste must not slide.** The friction that holds a paste is
  a hundred times stiffer than what air can pull with. Solved as slip, the
  edge cells of a pressed dab ran away after 350 to 950 quiet steps, always at
  the same step. More outer iterations only hid it. Where the friction is
  stiffer than 20 μ/d beside a gas, the fluid sticks.
- **Do not use that switch where there is no gas.** In a slit it turned
  second order into 1.4 and kept one law from converging, because cells
  changed sides between iterations.
- **Strong slip stretches the layer.** The thin-layer force of a press leaves
  out the normal stress, π R² μ V/h (1 + 2 s). It looked like an error of the
  solver of 5 %, and no mesh cured it. Check what the reference leaves out
  before you look for the bug.
- **A yield stress loses order on randomly moved points** from 128 × 64 cells
  on, with or without slip. Judge a wall condition with a law without a yield
  stress.
