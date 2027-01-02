# What works today

The full list of what Foehncraft does on `main` now. The
[README](../README.md#what-works-today) has the short version; the
[Example gallery](gallery.md) shows every feature with pictures and the
commands, and the [Engineering Gallery](applications.md) puts them together
on industrial geometries.

Everything below is on `main` (the [changelog](../CHANGELOG.md) says which
release brought it), checked by the
verification cases of the [case catalogue](cases.md) and shown in the
[gallery](gallery.md). How well each feature is checked (verified,
partial or unverified, with the evidence and the known gaps) is on the
[verification status](verification/status.md) page (the generated
[verification manual](verification/manual.md) names the release it was
last run on), and every run
lists its limitations (a partial feature in use, a value outside the
validated range, one mesh only, …) in its report and its JSON result.

- **Meshes.** Arbitrary polyhedral cells in 2D and 3D; the Gmsh v4, SU2, CGNS (HDF5),
  OpenFOAM polyMesh, Fluent `.msh`, VTK (`.vtk`, `.vtu`) and VTKHDF (also
  blocked) readers behind one mesh-format interface (2D SU2 files extruded
  one layer), a VTU writer; two cells may share several faces in VTK and
  VTKHDF files that say so;
  a built-in test mesher (hexahedra, tetrahedra, prisms, polyhedra; graded
  segments, the cylinder O-grid, annuli for rotors); a quality report (the
  pieces of a wall face of one cell judged as one face, which also give the
  wall one distance for its heat and friction) with
  automatic remediation of skewed cells (Gauss pressure gradient, limiter,
  bounded Rhie–Chow face velocity); an operator exactness check that flags
  the cells where the velocity gradient or Hessian is not exact for a
  quadratic field (D236); partitioning with METIS and halos;
  VTKHDF output for ParaView, in blocks that MurmelCraft reads in parts,
  written block by block.
- **Numerics.** Cell-centred finite volumes with weighted least-squares
  gradients, Venkatakrishnan(-Wang) limiters, for the scalars and the
  temperature also the vertex-based MLP limiter with Nishikawa's R3
  (bounded on tetrahedra and polyhedra, D237), linear upwind and bounded
  central convection, non-orthogonal correction, the time-step-independent
  Rhie–Chow interpolation; BDF2 and Crank–Nicolson; reproducible
  (gather-based) assembly in double precision; exact dot products, norms
  and sums on the CPU, bitwise the same for any thread count, cell order
  and number of ranks (MPI step W2); the steady scalar solver, multigrid
  included, and the flow solver (SIMPLEC, PISO and the coupled solver,
  k-ω SST and k-ε, passive scalars and the energy equation) run on several
  ranks with bitwise the result of one (MPI steps W3 to W5); a restart
  gathered from the ranks is byte for byte the one-rank file and continues
  on any rank count (W6); `foehn flow case.toml --ranks N` (or `mpirun -n N
  foehn flow`) solves a run on ranks, steady or transient, laminar or with
  k-ω SST and k-ε, with passive scalars, species, the energy equation on a
  constant or variable density, gravity, two fluids by the volume of fluid,
  statistics, a rotating frame, the rotating
  zones of `[[mrf]]` and the sliding mesh (conformal
  stepping and imprinting), also in closed vessels and on meshes with
  periodic pairs (W10: a pair may cross the cuts, the mass flow held as an
  exact sum over the ranks), and writes every output file byte for byte as
  one rank does (W7).
- **Pressure–velocity coupling.** SIMPLEC and SIMPLE for steady flow, PISO
  with outer correctors for transient flow (SIMPLEC-type correctors with
  outer iterations, stable on thin wedge cells at an axis), a time step from the
  integration error, and a coupled pressure–velocity algorithm with
  pseudo-time steps and multigrid sweeps (the backward-facing step 6 times
  faster than SIMPLEC).
- **Linear solvers.** Aggregation multigrid with CG for the pressure (mixed
  precision, hypre as the reference), reduction multigrid for momentum and
  turbulence, BiCGStab; the multigrid setup can keep the structure of a
  hierarchy and refresh only its values (`[solver] multigrid_refresh =
  "values"`, the default; `"full"` as before, D498); on a GPU the refresh
  runs as kernels and the matrix stays on the device, and a full setup
  computes its values on the device too (the host keeps the structure;
  partial rebuilds below a drifted level). A heat pipe keeps the sink of
  its wicks and the checks of its matrices on the device and copies only
  the cells and faces of its interfaces
  ([gallery 464](gallery/benchmarks.md#gpu-heat-pipe-loops)).
- **Turbulence (RANS).** k-ω SST (2003), standard and realizable k-ε,
  k-ε-ζ-f (Hanjalić, Popovac & Hadžiabdić 2004), k-ε-ζ-f₀ (Popovac 2023)
  and the elliptic-blending k-ε; wall treatments `low-re`, `automatic`,
  `scalable`, `standard`, `compound` and `compound-2023`, rough walls; the
  exact wall distance; a sink of k for the ζ-f models that is ε at the
  wall, so their results converge with the mesh; the curvature and
  rotation correction of SST
  (Smirnov & Menter 2009), a whole domain in a turning frame, and the
  quadratic constitutive relation QCR2000/QCR2013 for the secondary flow
  of non-circular ducts; both converge on tetrahedra and perturbed cells
  through a quadratic least-squares velocity fit (gradient and Hessian)
  on the cells the operator check flags (D236).
  Second order verified with manufactured
  solutions of every model on hex, polyhedral and tetrahedral cells
  (the QCR stress is first order on tetrahedra); validated on the flat plate, the channel against DNS, the backward-facing step and
  the impinging jet.
- **Heat and mass transfer.** Passive scalars (temperature, concentration)
  carried by laminar and turbulent flow, with the turbulent Prandtl number
  (constant or Kays–Crawford) and thermal wall functions (Kader,
  Jayatilleke): the heated pipe, plate and channel against correlations and
  DNS, the Nusselt number of the impinging jet against the experiment.
  The energy equation of the fluid (stage 7): c_p(T), k(T) and μ(T) from
  the material database, viscous heating, temperature, heat-flux, heat-flow
  and convection walls, and a heat balance in the report; second order on
  manufactured and exact solutions. Conjugate heat transfer: solid regions
  of a mesh join the temperature equation, the flow runs on the fluid
  cells and the report gives the heat flow through every fluid–solid
  interface (a composite wall exact to round-off). Two printed heat sinks
  in an air duct, a pin array and topology-optimised fins, are set against
  their measured thermal resistance: within about 10 %, the gain of the
  optimised sink within 2 to 3 points
  ([gallery 511](gallery/energy.md#printed-heat-sink)). With a turbulence model
  the thermal wall function sits in series with the solid's half cell at
  every interface, and the turbulent channel over a conducting wall gives
  the same heat flow as the independent wall-function path to 10⁻⁴. In
  time, the fluid and the solids heat up in one matrix with the time terms
  of both: two bodies brought into contact keep the exact contact
  temperature and follow the erf profiles at second order in space and
  time, and a heated wall switched on closes its heat balance (input,
  outflow, heat stored per region, written every step) to 10⁻¹¹ in every
  step. Contact resistances and thin walls sit in the faces between two
  regions, solids may conduct orthotropically (axes per region), a region
  can carry its own heat source, and with one-sided gradients at the
  interfaces a piecewise-linear temperature is exact on a skewed mesh (a
  rotated laminate, a fluid and a block behind a contact resistance, to
  3·10⁻¹¹ K); a chip on a thermal pad on a circuit board with copper
  planes is the gallery example. Thermal acceleration of the solids
  (`[energy.acceleration]`): ρ c_p of the solids is scaled down until they
  settle (the factor measured from each solid's time constant, or given),
  then the true ρ c_p comes back, at once or ramped over a few periods in a
  periodic flow; the heated wall reaches its steady state five times sooner,
  and the heat the true solid would have stored is booked in the balance.
  The cycle-averaged loop (`[energy.cycle]`) couples a periodic flow with
  slow solids: the flow runs a few cycles with the solids held, the solids
  are solved steady under the cycle-mean heat transfer (answering with the
  response of the cycle-mean flow), and the new wall temperatures go back,
  until they settle; a pulsating channel over a heated wall converges in 4
  updates to within 0.4 % of the fully coupled periodic state. With
  `skin = "effusivity"` the held wall swings like a thin skin of its
  effusivity, and `resolved_cycles` ends the loop with a few fully coupled
  cycles: a thin-skin wall ends at 1250 s within 0.016 K and 0.1 % on the
  swing of the periodic state the fully coupled run reaches after about
  5000 s; `solid = "transient"` gives the warm-up history instead, marched
  under the cycle-mean flow with the clock jumped by whole periods (within
  0.6 % of the rise, 780 steps against 6000). The frozen-flow march
  (`[energy.frozen_flow]`) holds a settled flow and marches only the
  temperatures with long steps, refreshing a flow that follows the
  temperature when the fluid has moved: a heated wall under a fluid whose
  viscosity halves over 17 K warms up in 557 steps instead of 6000, within
  0.06 K of the fully coupled run. Conjugate runs, the loop and the march
  restart bit-identically. Several fluids in one case (D194): any number
  of fluid regions, each with its own material (liquids and gases) and
  the temperature at which it is evaluated, beside any number of solids;
  fluids that touch only through solids are separate parts of the flow,
  each with its own pressure level, and with a variable density each
  fluid follows its own density curve at its own operating pressure
  (stage MF-B); a fluid region can be laminar beside turbulent ones and
  have its own turbulent Prandtl number (stage MF-C: laminar air beside
  turbulent water within 0.12 K of the exact laminar solution); a closed
  fluid part has its own reference cell, every fluid its own buoyancy and
  every closed gas its own thermodynamic pressure (a window with sealed
  argon and krypton gaps, V7.34); a thin wall without cells may part two
  fluids, a no-slip wall with its own wall treatment for each (stage MF-D),
  and `[[output.exchangers]]` gives duty, effectiveness, NTU and UA
  between two streams (a tube-and-fin coil with laminar air, turbulent
  water, aluminium fins and copper tubes in one case); a water / oil
  counterflow exchanger
  across a steel plate meets ε–NTU to 0.07 %, with the plate as a thin
  wall within 0.07 % of the meshed one, and a shell and tube
  exchanger runs hot air, water and steel in one case on 0.48 M
  tetrahedra (application 203, a demonstration on one mesh). Periodic
  conjugate heat transfer (D109 (1)): periodic pairs through fluids and
  solids, a mass-flow drive and a pressure level per fluid part, and the
  thermally developed heat-flux mode of the energy equation with a bulk
  temperature per fluid (steady); one module of two concentric pipes with
  an air gap (three fluids, three solids, no inlet or outlet) passes 28.733
  W/m against the exact series of the developed laminar resistances,
  28.73 W/m.
  The mass-flow drive also holds where solids block the unit, such as a
  finned tube across the flow, steady or resolved in time
  ([gallery 509](gallery/energy.md#finned-tube-gap)).
- **Gravity and buoyancy.** `[gravity]` and the Boussinesq buoyancy
  (`[buoyancy] model = "boussinesq"`) in SIMPLEC and the coupled algorithm.
  The solver works with the reduced pressure p′ = p − ρ_ref g·(x − x_ref)
  and writes the static pressure beside it. Values of pressure boundaries
  are p′ by default, or the static pressure with
  `pressure_kind = "static"`. The buoyancy enters the faces like the
  pressure gradient (balanced force), so a stratified box at rest on a
  perturbed hex, tet, poly or mixed mesh stays at rest to 10⁻¹⁵ m/s; the
  buoyant slot meets its exact profile at second order, and a warm strip
  in a closed air enclosure drives a laminar plume (gallery 186). Laminar
  natural convection benchmarks (gallery 272): the heated square cavity
  at Ra 10³ to 10⁶ (mean Nu with GCI ≤ 0.12 %), the vertical plate within
  0.4 % of the Ostrach similarity solution, and mixed convection with
  flow reversal at second order against its exact profile.
- **Variable density.** The low-Mach density ρ(T, p₀) of an ideal gas or a
  liquid in every cell and face (`[energy] density = "variable"`, or
  `[buoyancy] model = "variable-density"` with the body force (ρ − ρ_ref)
  g), with SIMPLEC and the coupled algorithm, steady and transient,
  turbulent and in conjugate heat transfer. p₀ is the operating pressure
  of an open domain, or follows from the fixed mass of a closed volume,
  with the pressure work that makes a closed gas heat with c_v. A heated
  duct meets its exact balances, a closed box heated uniformly its exact
  p₀(t), a manufactured solution with ρ = 1/T converges at second order,
  and air between walls at 960 K and 240 K has a heat flow with GCI
  0.02 % (gallery 195). The sides of a channel may be a periodic pair
  (without a driving; also with species and chemistry): a flame shifted
  across the pair gives the shifted fields to 3.5·10⁻⁷ K
  (gallery [hydrogen-cellular-flame-h1](gallery/species.md#hydrogen-cellular-flame-h1)).
- **All-speed compressible flow, first stages (step 33, AS1 to AS5, AS7, AS8, AS9a, the jet of AS9 and AS10).** `[energy]
  density = "compressible"`: the density of an ideal gas follows the
  local pressure, ρ(p_op + p, T), and the pressure equation carries the
  storage and the convection of the density (Karki & Patankar 1989;
  Demirdžić, Lilek & Perić 1993), solved with BiCGStab and Jacobi or the
  multigrid. Sound waves travel, a closed volume stores an inflow, and at
  a low Mach number the flow is that of the low-Mach form (the lid cavity
  to 4 × 10⁻⁷). A sound pulse meets the solution of d'Alembert at second
  order (`[analytic] type = "sound-pulse"`) ([gallery
  397c](gallery/energy.md#all-speed-compressible)). The energy equation
  is the conservative total energy (stage AS2, D415): a compressed gas
  warms along its isentrope, sound travels at √(γ R T/M), a closed
  adiabatic volume keeps its total energy to round-off, a tube filled
  through an inlet follows the exact e^(γ u t/L), and the work of a
  moving lid is the heat of the gas ([gallery
  397e](gallery/energy.md#all-speed-total-energy)). With the coupled
  algorithm (stage AS1b) the continuity row and the pressure block of the
  preconditioner carry the same terms: a gas creeping through a gap from
  2 bar to 1 bar, whose density falls to half, meets the square-root law
  of a gas film (mass flow within 3 × 10⁻⁵, order 2.0) in 36 outer
  iterations (with the step per cell of stage AS9a; 27 with the global
  step), where SIMPLEC needs 385 and the low-Mach form gives two
  thirds of the mass flow ([gallery
  397d](gallery/energy.md#all-speed-coupled)). The boundaries of a
  high-speed flow (stage AS3, D419): a total-pressure inlet with its
  `total_temperature`, a mass-flow inlet that takes the density of the
  local pressure, outlets that do not impose their pressure where the gas
  leaves supersonic, and `non_reflecting` ends that let sound out (2.4 %
  of a pulse comes back, all of it with a fixed pressure); above Mach 0.9
  the density of a face is upwind-biased with a limiter (`[compressible]
  limiter`), `time.max_acoustic_cfl` bounds the adaptive step, and the
  fields file holds `mach`, `sound_speed`, `compressibility`,
  `total_energy`, `total_enthalpy` and `entropy`. A converging-diverging
  nozzle meets the exact quasi-one-dimensional flow: the choked mass flow
  to 3 × 10⁻⁵, the normal shock within a third of a cell for back
  pressures from 0.5 to 0.98 of the total pressure, the total pressure
  behind it to 4 × 10⁻⁴, a supersonic outlet at Mach 3.36 ([gallery
  397g](gallery/energy.md#all-speed-boundaries)). The hybrid flux (stage
  AS3b, D414), `[compressible] flux = "hybrid"`: in the cells of a shock
  (a pressure switch times a compression gate; field `flux_blending`,
  listed with CMP008) the dissipative part of a central scheme is added
  to the fluxes of mass, momentum and total energy, and nowhere else (a
  low-Mach case runs bit for bit as before). The overshoot behind the
  nozzle shock falls from 15 to 22 % of the jump to 1 to 2.5 %. Four
  shock tubes (Sod, Lax, two rarefactions, a pressure ratio of 30) meet
  the exact Riemann solution, which is a start field and a reference
  (`[analytic] type = "shock-tube"`): shocks within 0.06 cells of their
  place, the closed Sod tube keeps mass and total energy to 3 × 10⁻¹⁰ and
  5 × 10⁻¹⁰ J ([gallery 397h](gallery/energy.md#all-speed-shock-flux)).
  The supersonic inflow (stage AS3c): a `velocity-inlet` with `pressure`
  gives the whole state of a gas that enters faster than sound (refused
  where the inflow is subsonic, CMP011; a supersonic inflow without the
  key is listed, CMP012). A wedge of 10° at Mach 2 meets the exact
  oblique shock (the pressure behind it to 2 × 10⁻⁴, the shock within
  0.35 cells, the wave drag to 0.6 %; 9 % of the jump as an overshoot
  with the hybrid flux, 32 % without), an expansion corner the fan of
  Prandtl and Meyer (the pressure behind it 1.1 % low at 60 cells
  across). A steady run with the hybrid flux that stops converging at a
  weak oblique shock holds its blending and says so (CMP008) ([gallery
  397i](gallery/energy.md#all-speed-supersonic-inflow)).
  Deforming meshes (stage AS4): with `[mesh_motion]` the continuity, the
  pressure equation, the face density and the shock sensor take the flux
  relative to the moving faces, and the total energy takes the work of
  the pressure on them. A piston pushed into a gas at 200 m/s drives its
  exact shock (within 0.05 cells of its place, the pressure behind it to
  10⁻⁴), a piston pulled away its exact expansion wave (1.3 × 10⁻⁴ of the
  pressure in the mean), a closed cylinder follows the isentrope at
  second order in the time step, and a uniform stream stays uniform to
  round-off on a mesh that swings faster than sound. The first-law table
  of an all-speed case is that of the total energy, with the rows `work
  on the moving wall`, `kinetic energy convected` and `pressure, −p V`,
  and is checked in every time step (BAL004): the work of the piston is
  the change of the total energy of the gas to 10⁻⁸ ([gallery
  397j](gallery/energy.md#all-speed-moving-mesh)).
  Restart (stage AS4c): a run of the all-speed form continues from a
  restart file bit for bit, time-dependent and steady, with its levels
  of the total energy, the shock flux, the blending of a steady run and
  the multigrid of its pressure matrix in the file; time steps start
  from a steady solution. After a pressure correction the velocity of a
  cell follows its density, which time steps with a shock in supersonic
  flow need (they diverged before; the shock tubes now converge without
  a momentum relaxation). A vessel that empties through a choked nozzle
  follows the exact law of an isentropic vessel within 1.3 × 10⁻³ of its
  pressure over 16 ms, while the shock in the nozzle walks to the throat
  on the quasi-steady exact flow ([gallery
  397k](gallery/energy.md#all-speed-vessel)). It runs on several ranks
  with every output file byte for byte that of one rank, and a restart
  file continues on any number of ranks ([gallery
  397l](gallery/energy.md#all-speed-ranks)).
  A real gas (stage AS4b, D417): `density = { form = "peng-robinson" }` or
  `"soave-redlich-kwong"` with the critical point and the acentric factor
  gives ρ(p, T), the speed of sound, the heat capacities and the enthalpy
  departure of a cubic equation of state in every cell and on every
  boundary face; inlets and outlets follow the isentrope of the real gas,
  and the first-law table has rows of the enthalpy departure. Carbon
  dioxide at 100 bar meets the exact solutions of its equation of state:
  a shock tube to 0.2 to 0.4 % in the mean (the ideal gas misses its
  velocity by 9 %), a nozzle whose choked mass flow (5 % above the ideal
  gas) it meets to 10⁻⁵ with the shock within 0.03 cells; a gas that
  would condense stops with CMP009; field `compressibility_factor`
  ([gallery 397m](gallery/energy.md#all-speed-real-gas)). Against the
  reference data of NIST the cubic equations give the density of
  nitrogen and carbon dioxide to 3 %, of n-dodecane near its critical
  point to 20 %.
  The pressure solve (stage AS5): the solver tries the Jacobi
  preconditioner at every rebuild of the multigrid and keeps it where it
  is cheaper, decided on iteration counts so that runs and ranks stay
  reproducible, and lets a solve that reaches `max_iter` go on from where
  it stopped, up to ten times, keeping its best iterate. No case sets the
  pressure solver by hand any more, and the plane nozzle with the shock
  flux converges from every start to the same mass flow to eight digits
  (two perturbed starts stopped with CMP003 before) ([gallery
  397n](gallery/energy.md#all-speed-own-pressure-solves)). On `cuda` and
  `hip` the form runs on one rank, the compressible terms assembled on
  the host; its comparison with the CPU on the T4 has not run yet.
  Species mixtures and reacting flows (stage AS7): with `[species]` and
  `[chemistry]` the gas constant, c_p(T), γ and the enthalpy of every
  cell follow its composition, the mass fractions have their part of the
  shock flux and stay within [0, 1], ρY is stored conservatively, and
  the reactor of a cell runs at its own pressure (CPU). Hydrogen at
  10 bar drives a shock into air within 0.3 % of the exact solution of
  two gases, a closed vessel of hydrogen and air burns to its exact
  equilibrium to 10⁻⁴ K, and a shock rolls up a cylinder of hydrogen
  ([gallery 403a](gallery/energy.md#all-speed-species)); the energy
  convects the enthalpy of the composition the species carry, so a layer
  where hydrogen and air mix stays within 1 to 2 K of the two gases
  (stage AS8b, section 9.14 of the step page), and the face density takes
  the molar mass of that composition, so a contact of two gases moves
  without pressure waves (stage AS8c, section 9.16).
  Turbulence (stage AS8): the RANS models run with the static pressure
  (the term ⅔ρk left out), and the friction heats the turbulent layer
  through μ + μ_t in the total energy. The TMR flat plate at Mach 0.2
  has the friction of the incompressible plate to 0.4 %; at Mach 0.8 its
  adiabatic wall takes the recovery factor 0.876 (Pr^⅓ = 0.896) and its
  friction the ratio of van Driest II to 0.01 %. The transonic diffuser
  of Bogar, Sajben & Kroutil with k-ω SST runs with a weak and a strong
  shock, the strong one separating the upper boundary layer
  ([gallery 403b](gallery/energy.md#all-speed-turbulence)); its
  comparison with the measurements is not made yet, and wall functions
  with the compressible log law are a later stage.
  The jet start (stage AS9a): a steady run with the coupled algorithm
  marches every cell at its own Courant number (a pseudo-time step per
  cell with the reference speed of low-Mach preconditioning, 200 where
  the flow is slow and 20 where the sound sets the step, the total
  enthalpy on the step), and every steady all-speed run cuts a fall of
  the pressure or temperature of a cell beyond a fifth per iteration and
  halves that cell's step (CMP013). A plane nozzle at 13.9 times the
  ambient pressure and 1710 K, which stopped with a negative pressure in
  its second iteration before, starts from still air into a plume with
  shock cells ([gallery 403d](gallery/energy.md#all-speed-jet-start)).
  Start velocity and pressure take expressions of x, y and z; SIMPLEC
  keeps its relaxation. The Mach disk of a round jet from a sonic nozzle
  (stage AS9) stands 2 to 4 % from the measured law of Ashkenas &
  Sherman (1966) ([gallery 524](gallery/energy.md#mach-disk)). An
  exhaust valve on a flow bench passes 3 to 7 % more than measured by
  Winroth, Ford & Alfredsson (2018) at lifts of 2 to 6 mm, and opens
  while its cylinder empties ([gallery 552](gallery/energy.md#exhaust-valve)).
  Behind a sharp edge the jet out of a slot meets its exact solution
  (Chaplygin 1902) within 0.4 %, that out of a round orifice the
  measurements of Callaghan & Bowden (1949) within 0.9 %, their flow
  meter being accurate to 2 % ([gallery 601](gallery/energy.md#sharp-edged-orifice)).
  `type = "far-field"` (stage AS10a) closes a box in the open air: each
  face solves the meeting of the cell's gas with the stream far away, so
  the gas enters or leaves by itself below and above the speed of sound,
  and waves that arrive along the normal of the face leave without an
  echo; a diamond airfoil at Mach 2 has the exact lift to 0.2 % and the
  exact wave drag to 0.4 % ([gallery 536](gallery/energy.md#far-field)).
  Stage AS10b: a liquid with its speed of sound (`form =
  "compressible-liquid"`), so that a water hammer has its exact pressure
  rise and period to 0.1 %, and `plenum`, a vessel behind an outlet that
  fills and empties without a mesh ([gallery 539](gallery/energy.md#water-hammer)).
  Laminar and RANS, SIMPLEC, PISO and the coupled algorithm, CPU and one GPU, up to
  Mach 3.3 in the nozzle; on small meshes ranks are slower than one rank. A time step with a shock must be converged
  with a tolerance, and needs a momentum relaxation above an acoustic
  Courant number of about 3; very strong shocks and expansions towards a
  vacuum fail (CMP003); a piston that starts at once leaves its first
  cells too warm. Property tables in (p, T), mixtures of real gases,
  sprays, the chemistry on a GPU, device kernels for the
  compressible terms and GPUs on ranks are
  later stages of the
  [step page](requirements/step33-all-speed-compressible.md).
- **Lagrangian sprays (L12, SP1).** Droplets as parcels in a transient flow run (`[spray]` with an included injector file): exact exponential integration of drag (Schiller and Naumann) and gravity, tracking on the mesh locator, stick, rebound, escape or mirror at boundaries, a mass book that stops the run when it does not close, parcel files and restart, results bitwise equal on 1 to 4 threads, one source for CPU and GPU kernels. One process ([gallery 242](gallery/sprays.md#spray-duct)).
- **Datums and spray statistics (SP1b).** Rosin-Rammler and log-normal droplet sizes; `[[datum]]` planes (cut through the cells or moved to the faces, discs, rectangles), STL surfaces, boundaries, zone interfaces, boxes, cylinders and zones; the liquid through each datum bitwise equal on any thread count, the gas mass, volume and momentum flow and area averages; D10 to D43, Dv10/50/90, histograms, a Rosin-Rammler fit and the penetration, in `datums.csv`, `spray_hist_<datum>.csv` and `result.json`, also as the tools `post.datums`, `post.droplets` and `post.penetration`; `series.json` lists the files of a run for a viewer ([gallery 265](gallery/sprays.md#spray-datums)).
- **Two-way spray coupling, momentum (SP2a).** `[spray.coupling] mode = "two-way"`: the drag on the droplets is an implicit source of the gas momentum (value plus slope), parcel passes inside the time step until the coupling lag is small (at most 3), a closing step that gives the parcels what the gas received, so the ledger pair cancels to the bit; bitwise equal for any parcel order and thread count, stable and without overshoot at steps of 100 droplet response times. ([gallery 280](gallery/sprays.md#spray-two-way)).
- **Two-way spray coupling, sensible heat (SP2b).** With `[energy]`, every parcel carries a temperature that relaxes exactly towards the gas (Ranz-Marshall), and the heat is an implicit source of the gas energy with the same passes and closing step; the enthalpy pair cancels to the bit. Water droplets cool a 300 °C air stream by about 50 K in the gallery duct ([gallery 283](gallery/sprays.md#spray-cooling)).
- **Turbulent dispersion of the sprays (SP2c).** `[spray] dispersion = "eddy-lifetime"` (Gosman and Ioannides): Gaussian eddies of variance 2k/3 with lifetime and crossing time, keyed per parcel and eddy so runs stay bitwise reproducible on any thread count; tracers spread as the exact random walk to 1.3 % ([gallery 285](gallery/sprays.md#spray-dispersion)).
- **Steady spray mode (SP2s).** In a steady case `[spray.steady]` follows droplet streams through the frozen gas and hands it relaxed momentum and heat sources every few outer iterations; the run is converged only when the gas and the source residual are, the ledger pairs cancel to the bit, and the streams are keyed so runs are bitwise equal on any thread count. The spray-cooled duct converges in 14 s and comes within 3 % of the transient run's heat ([gallery 292](gallery/sprays.md#spray-steady)).
- **Evaporating sprays (SP4, SP5).** `[spray.evaporation]` (Ranz-Marshall or Abramzon-Sirignano) lets water droplets evaporate into a vapour species of `[species]`: d² law and wet-bulb relaxation inside each sub-step, vapour, mass and enthalpy as implicit sources of the gas with the same passes and closing step, the vapour ledger pair cancelling to the bit, and a counted saturation limiter as a safety net. A closed box of air and water ends at the exact adiabatic saturation; 4000 droplets in one nearly saturated cell never oversaturate it and give the same bits on 1 and 4 threads. In the steady mode the duct with more water than the air can take saturates, but its source residual stalls at about 0.1 ([gallery 306](gallery/sprays.md#spray-evaporation)).
- **Numerics for large-eddy simulation (step 37, LES0a, D487).** `[solver.momentum] kinetic_energy_preserving = true` (with `scheme = "central"`) takes the arithmetic face value ½ (u_P + u_N) with no gradient correction, limiter or bounding, and `[solver] rhie_chow = "transient"` lets the pressure smoothing scale with the time step (transient runs). On an inviscid 3D Taylor–Green vortex the convective dissipation of the energy ledger is 54 times below bounded central and 210 times below linear upwind, and the pressure-coupling loss falls from 0.52 W to 0.08 W and 0.04 W at halved steps ([gallery 479a](gallery/les.md#les-numerics)). Not yet: a GPU run.
- **Per-face convection blend and kinetic-energy-preserving LES on polyhedra (step 37, D174).** `[solver.momentum] blending` spreads the central fraction per face: `mesh-quality` (linear upwind on faces of poor skewness or non-orthogonality), `wiggle` (only where the velocity zigzags from cell to cell, an odd–even sensor recomputed in every momentum assembly, CPU and GPU kernels), `mesh-quality-wiggle`, or `constant` (default, the same bits). The kinetic-energy-preserving form takes the Gauss pressure gradient on meshes with skewed faces: on polyhedra from tetrahedra the least-squares gradient fed kinetic energy through the pressure until the run diverged, as the ledger's pressure part showed. The T-junction LES runs without any linear upwind ([gallery 479i](gallery/les.md#les-blend)). Not yet: the DES blending of Travin et al., the blend for scalars and energy.
- **Large-eddy simulation with an equation-free subgrid model (step 37, LES1, D481).** `[les]` adds the subgrid viscosity of the σ model (default), WALE, Vreman or AMD, or none (implicit LES), from the resolved velocity gradient and the filter width (`cube-root`, `max-extent` or `face-distance`) to the face viscosity every outer iteration; fields `nu_sgs`, `filter_width`, `sgs_viscosity_ratio`, and the ledger column `subgrid_dissipation`. On the Taylor–Green vortex at Re 1 600 (32³) all four models put the peak dissipation within 12 % of the DNS value 0.0127, with four to seven times more subgrid than numerical dissipation at the peak ([gallery 479b](gallery/les.md#les-subgrid)). Energy and passive scalars get a subgrid flux at the turbulent Prandtl number; LES runs on ranks with its output, synthetic inflow, the wall model (also its TSSC correction and the thermal wall model) and the hybrid models, bitwise against one rank, and the subgrid model is a device kernel (`sgs_cells`, `sgs_faces`; LES6, [gallery 479k](gallery/les.md#les-ranks)). Periodic meshes run on ranks too (MPI step W10: the plane channels and the Taylor–Green vortex, [gallery 479n](gallery/les.md#les-ranks-periodic)). The dynamic procedure (`[les.dynamic]`, Germano identity with Lilly's least squares on a test filter over the face neighbours of any polyhedron) gives the coefficient of every model, also of the static Smagorinsky model now in, from the resolved field, averaged along path lines (Lagrangian, default), over the volume, over homogeneous planes or over the stencil; bitwise on ranks and through a restart ([gallery 479o](gallery/les.md#les-dynamic)). Not yet: species, a run on a GPU.
- **Large-eddy simulation of two fluids (step 38, LM3, D490).** `[les]` works with `[vof]`, with every subgrid model of the single fluid and with `model = "k-equation"`, one transport equation for the subgrid energy. `[les.interface]` adds the terms that only an interface has, each behind a switch: the subgrid flux of the volume fraction, the subgrid surface tension, a damping at the interface and a cap on the central convection there; LIM012 names what a case leaves out, and `foehn call post.apriori` measures each closure on a fine run. In a Rayleigh–Taylor mixing at density ratio 3 on half the resolution the kinetic energy at 3 s is 5 % off the fine run (26 % without a model). A dam break onto a box follows the pressures and water heights of Kleefsman et al. (2005), first peaks within 3 % ([gallery 507](gallery/les.md#les-vof)). On a Quadro RTX 4000 ten steps of the dam break run 5.2 times as fast as on the CPU, with the same fields to rounding. On meshes 2 to 6 times too coarse (LM5) the k equation keeps the energy of decaying turbulence around two interfaces within 11 to 21 % of the fine run, where no model leaves 28 to 187 % too much; the flux of the volume fraction helps where gravity mixes the fluids; `foehn call post.aposteriori` makes this comparison for your own runs ([gallery 522](gallery/les.md#les-vof-closures)). Not yet: the dynamic procedure and wall models with two fluids.
- **LES statistics over homogeneous directions (step 37, LES2).** `[output.statistics] homogeneous` averages the time statistics also over the planes of cells (`statistics_profile.csv`); `spectra = true` adds energy spectra and two-point correlations along each homogeneous direction. Wall-resolved channel at Re_τ ≈ 180 (48 × 48 × 48, σ model, `rk3`): Re_τ 170 against Dean's 182, the total shear stress within 3 % of its line, the profile within 1.26 of the log law (band 2; 32 × 48 × 32 cells missed it with 2.24) ([gallery 479c](gallery/les.md#les-statistics)). Not yet: unstructured meshes, a stop on statistics convergence.
- **Hybrid RANS-LES on k-ω SST (step 37, LES3, D482).** `[turbulence.hybrid]` `model` ddes (Gritskevich et al. 2012), iddes (Shur et al. 2008) or shielded-sigma (the DDES shield blends SST and σ-model stresses), `length = "sla"` for Δ_SLA; fields `les_region`, `hybrid_length`. Channel at Re_τ ≈ 1 000 on 32 × 48 × 24 cells: IDDES Re_τ 965 against Dean's 1 016, log law within 0.9, outer layer resolved; DDES stays shielded ([gallery 479d](gallery/les.md#les-hybrid)). The grey area behind the backward-facing step of Driver & Seegmiller (Re_H 36 000, 116 480 cells, 50 H/U of statistics, inflow from a 2D SST precursor by `profile = "table"`): with `length = "sla"` the shear layer is turbulent at once (resolved stress at x/H 1 7.2 against the measured 7.05) and x_r/H is 6.00 against 6.26; with `max-extent` the roll-up comes late, 3.5 and 7.47 (+19 %) ([gallery 479p](gallery/les.md#les-grey-area)). On ranks since LES6. Not yet: shielded-sigma in a separated flow, GPU.
- **Synthetic inflow turbulence (step 37, LES4).** `[[synthetic_inflow]]` lays fluctuations with set Reynolds stresses and eddy size on a velocity inlet every step, divergence-free eddies (default) or the synthetic-eddy method of Jarrin et al. (2006), deterministic in time (repeated steps and restarts see the same eddies); inlet rms within 10 % of the set value ([gallery 479e](gallery/les.md#les-inflow)); on ranks since LES6. Show case LES8: a square jet from a duct fed by the eddies decays, spreads and entrains within 12 %, 12 % and 2 % of the self-similar round jet ([gallery 479m](gallery/les.md#les-jet)). Not yet: inlet profiles, precursor mapping, the anisotropic DFSEM.
- **Wall-modelled LES (step 37, LES5, D484).** `[les.wall_model]` gives the wall stress of a coarse LES from the equilibrium wall model (mixing-length ODE with van Driest damping) with the velocity of an exchange point a few cells from the wall, an optional time filter and `tssc = true`, our form of the total-shear-stress-conserved correction (Liu, Xu & Huang 2024). Channel at Re_τ ≈ 1 000 on 32 × 24 × 24 uniform cells (Δy⁺ ≈ 85): Re_τ 1 016 (1 004 with TSSC) against Dean's 1 016, U⁺ within 0.7 of the log law; without a wall model 623 ([gallery 479f](gallery/les.md#les-wall-model)). Not yet: ranks, separated flows.
- **Thermal wall model of wall-modelled LES, integrated wall layer and high-Pr turbulent Prandtl number (step 37 with D172/D173).** The walls of `[les.wall_model]` take the heat flux of the energy equation and the passive scalars from the exchange point, q_w = ρ c_p u_τ (T_w − T_e)/T⁺(h⁺), with each scalar's `wall_function`, through the conductivity of the wall face (ledger and wall values included). New thermal law `wall_function = "integrated"` (D173: the wall layer of Steiner & Irrenfried 2019 integrated from the wall, variable damping; `integrated-van-driest`) and `turbulent_prandtl_model = "kays-crawford-hp"` (D172, sets 2019 and 2016), in RANS and LES. Heated channel at Re_τ ≈ 1 000 on the LES5 mesh: the walls take the heat of the source (Pr 0.71 and 7), against about 40 % with molecular wall conduction; RANS heated pipe Re 10⁵: Nu within 3.2 % of Gnielinski at Pr 0.71, 7 and 50 ([gallery 479j](gallery/les.md#les-thermal-wall)). On ranks since LES6 ([gallery 479k](gallery/les.md#les-ranks)). Not yet: properties varying across the wall layer (D173 H-2).
- **Explicit Runge–Kutta step (step 37, LES7, D483).** `[time] scheme = "rk3"`: three projected stages of the third-order SSP Runge–Kutta scheme of Shu & Osher, the momentum matrix only the time term, no outer iterations; third order on an advected shear wave (Crank–Nicolson second); Taylor–Green vortex at Re 1 600 with the peak of Crank–Nicolson at 60 % of its wall time, or 30 % at twice the step ([gallery 479g](gallery/les.md#les-time)). Laminar and LES runs on the plain solver (LES003). Not yet: RANS, multiphase, variable density.
- **IMEX Runge–Kutta step (step 37, LES7, D483).** `[time] scheme = "rk3-imex"`: the convection in the explicit low-storage RK3 of Wray, the compact molecular and subgrid diffusion implicit in each stage (Spalart, Moser & Rogers 1991, in Butcher form, every stage projected); the step is limited by the Courant number alone, so wall-resolved meshes are no longer held at the diffusion limit. A suddenly forced channel with its first cell 0.0048 high runs at 250 times the explicit limit within 0.08 % of the analytic solution, second order in Δt (third on a convection-dominated wave); Taylor–Green vortex on a par with `rk3` ([gallery 479l](gallery/les.md#les-imex)). Same refusals as `rk3` (LES003).
- **Spray breakup (SP6).** `[spray.breakup]` breaks fuel jets into drops: blobs from the nozzle hole (`hole_diameter`, `area_contraction`, a measured `rate` table), stripped into child parcels by the nozzle turbulence, the cavitation or the Kelvin-Helmholtz waves, whichever is fastest (KH-ACT, Som and Aggarwal 2010; `kh-rt` without the nozzle terms), Rayleigh-Taylor breakup beyond the breakup length, and the TAB distortion that raises the drag of a drop towards a disc's. The liquid is kept to round-off at every split and the results are the same bits on any thread count. A 60 MPa diesel-like spray reaches the penetration of the Hiroyasu-Arai correlation within 1 % at 1 ms ([gallery 318](gallery/sprays.md#spray-breakup)). On ECN Spray G (G1, a 22.5° sector of the 8-hole injector, `wedge` with `dimension = 3`) the untuned model follows the measured liquid and vapour penetration to 0.4 ms and then runs ahead, 33 % (liquid) and 21 % (vapour) at 1.2 ms, with KH-RT as well, while the gas the plumes draw along the axis matches the PIV ([gallery 323](gallery/sprays.md#spray-g)). Since the KH-ACT children have the Kelvin-Helmholtz size of the paper (D348) and with collisions, G1 is 8 % ahead (liquid) and 1 % short (vapour) at 1.2 ms, 23 % ahead at 0.3 ms, with drops of 14.5 µm at 15 mm against 7 to 10 µm ([gallery 344](gallery/sprays.md#spray-child-size)).
- **The drops damp the gas turbulence (D330).** `[spray.coupling] turbulence = "dispersion-work"` takes the work the eddies of the dispersion do on the drops out of k, with the matching ε (or ω) term of KIVA-II, booked only from the part of the drop's motion that follows its eddy, so the term is never positive and free of the noise of the mean slip. The work over ρV is what k loses to 3 % in a lumped cell. Off by default: on ECN Spray G (measured before collisions) it removes nearly all of the plume turbulence and the spray runs further ahead of the measurement ([gallery 333](gallery/sprays.md#spray-turbulence)).
- **High-pressure droplet surface (Spray A, SA1).** `[spray.evaporation] equilibrium = "peng-robinson"` replaces Raoult's law at the droplet surface by the Peng-Robinson phase equilibrium of the fuel with the ambient gases, with the latent heat from the same equation, zero at the critical mixing state (counted parcels). Built-in n-dodecane: vapour pressure within 1 % of measurements up to 655 K, measured N₂ bubble points within 2.7 % on average; at 6 MPa the surface holds 1.5 to 1.9 times Raoult's fuel vapour. The Spray A flow case is stage SA6 ([gallery 314](gallery/sprays.md#spray-a-surface)).
- **Real-fluid droplet film (Spray A, SA2).** With the Peng-Robinson surface the gas film of each droplet takes the Peng-Robinson density and c_p, the dense-fluid viscosity and conductivity factors of Chung et al. (1988) and the high-pressure diffusivity factor of Riazi and Whitson (1993) (`[spray.evaporation.peng_robinson] film = "real-fluid"`, the default). Nitrogen against NIST: factors within 1.3 % (viscosity) and 4.8 % (conductivity) up to 15 MPa. At Spray A conditions the film moves by 1 to 7 % and a droplet lives 3 % shorter; at 15 MPa by up to 14 % ([gallery 324](gallery/sprays.md#spray-a-film)).
- **The Spray A mixing line (SA1 part 2, D319).** `realfluid::Streams` is the adiabatic mixing line of a fuel and an ambient gas at one pressure, frozen, in Peng-Robinson equilibrium (Michelsen's stability test and an isothermal flash) or ideal (ideal gas, Raoult's law), with the saturation mixture fraction Z_sat where the last liquid evaporates; `siebers_liquid_length` gives the mixing-limited liquid length from it. n-dodecane gets its ideal gas (Scott 1974, within 0.11 % of Lemmon and Huber 2004), also as the vapour species `NC12H26` of the flow. At 6 MPa and 900 K the energy balance holds to 7e-16 and Z_sat is 0.357 (equilibrium) against 0.320 (ideal); Siebers' length with these is 20 to 48 % below the measured Spray A lengths, a recorded gap ([gallery 320](gallery/sprays.md#spray-a-mixing-line)).
- **Liquid property library and film state (D320, D321).** `[spray.liquid] library` takes water, n-heptane, n-dodecane, iso-octane, methanol or ammonia with temperature-dependent vapour pressure, density, specific heat, latent heat, surface tension and viscosity (fits to the NIST WebBook tables; iso-octane to published correlations), with the vapour species NC7H16, IC8H18 and NC12H26. The evaporation takes the gas properties of the droplet film by the 1/3 rule from the species data (default `[spray.evaporation] film = "one-third"`), which halves the error against measured n-heptane droplets: +16 to +59 % against Chauveau et al. instead of +93 to +99 % with far-field properties, a gap shared by this model class ([gallery 321](gallery/sprays.md#spray-liquid-library)).
- **ECN liquid length and vapour penetration (Spray A, SA3).** `[spray.ecn]` writes per injector and step the liquid length of the ECN modelling standard (where the projected liquid volume across the spray falls to 0.2·10⁻³ and 2·10⁻³ mm³/mm²) and the vapour penetration (0.1 % fuel), the same bits on any thread count. On a half, quarter or sector domain the projection adds the mirror images of the parcels in the symmetry planes through the axis (#326). In a chamber of still hot air a water spray's liquid length settles after 100 ms while its vapour keeps going ([gallery 319](gallery/sprays.md#spray-ecn)).
- **Distorted drops (Spray A, SA4).** `[spray.breakup] drag = "corrected-distortion"` gives each drop the drag of a viscous spheroid of its TAB distortion and the heat and mass transfer of its shape, larger surface and internal circulation (the Corrected Distortion model of Nguyen, Dahms, Pickett and Tagliante 2022) in place of the disc-like dynamic drag. In an ECN Spray A run at 900 K and 6 MPa it shortens the liquid length from 8.5 to 7.6 mm, the direction of the paper; both stay short of the measured 11.2 mm, a recorded gap ([gallery 326](gallery/sprays.md#spray-a-distortion)).
- **Dense sprays (Spray A, SA4 part 2).** `[spray.coupling] spreading_radius` lets every parcel see the gas and give its momentum, heat and vapour within a sphere of fixed radius in place of its own cell (after Torelli et al. 2014; symmetry planes and slip walls mirror the sphere), and `liquid_volume = "displaces-gas"` makes the liquid take its volume from the gas in the continuity, momentum, energy, species and turbulence equations. Gas and parcel books close to round-off, the same bits on any thread count ([gallery 527](gallery/sprays.md#spray-dense)).
- **Real-gas mixtures in the low-Mach solver (Spray A, SA5).** `[species] equation_of_state = "peng-robinson"` takes the density, the enthalpy (with the partial enthalpies of the diffusing species) and the c_p of a mixture of N2, O2, CO2, H2O, AR and n-dodecane from the Peng-Robinson equation of state at the operating pressure, the same equation as at the droplet surface; one phase, no chemistry ([gallery 540](gallery/species.md#real-gas-mixture)).
- **ECN Spray A against its measurements (SA6).** The inert diesel reference spray for 1.4 ms with the pieces above: liquid length 10.4 mm against the measured 10.0 mm (Mie) and 11.1 mm (projected liquid volume), with one breakup constant fitted to it; vapour penetration within 2.3 mm of two sets of schlieren images from 0.1 to 1.4 ms (54.1 mm at the end, measured 55.1 and 53.8); the fuel share on the axis agrees at 20 mm and is 15 to 24 % too low from 25 mm on ([gallery 545](gallery/sprays.md#spray-a-validation)).
- **Drop collisions (D331).** `[spray.collision] model = "ntc"` lets the drops of two parcels in one cell collide: the no-time-counter sampling of Schmidt and Rutland (2000) with the outcomes of O'Rourke (1981), coalescence below the critical impact parameter and grazing separation above it, as in the reference set-ups of the ECN. Mass, momentum and liquid enthalpy are kept to round-off, the collision rate matches the exact pair rate within 3 %, and the drops are the same for any thread count or parcel order. In ECN Spray G (G1) it cuts the liquid lead at 0.8 ms from 19 % to 12 % ([gallery 335](gallery/sprays.md#spray-collisions)). `outcomes = "post"` adds the bouncing and reflexive separation of Post and Abraham (D378, [gallery 363](gallery/sprays.md#spray-collision-post)), and `cell = h` lets the drops meet in cubes of their own, turned and shifted at random every step (D379): G1 with cubes of 0.6 mm has drops of 10.8 µm at 15 mm (7 to 10 µm measured) and the liquid on the measurement at 0.3 ms, 10 % ahead at 0.8 ms; smaller cubes merge more ([gallery 369](gallery/sprays.md#spray-collision-cells)).
- **Fog in the gas (fog track C1, C2, C4).** `[fog]` lets water droplets nucleate in a supersaturated gas (classical theory with the Girshick-Chiu correction, a factor on the rate) and grow or evaporate (Kelvin effect, Fuchs-Sutugin regime); the fog liquid is the condensed species `H2O(L)` of the mixture, its size spread 2N transported moments closed by QMOM, the latent heat booked like a reaction (`fog.csv`, first-law row `reaction heat release`). Fog where warm humid gas mixes with cold air: a humid plume and an exhaust duct diluted with cold air ([gallery 390d](gallery/fog.md#fog-mixing)). Condensation nuclei (fog track C6, `[[fog.nuclei]]`): soluble ones activated after κ-Köhler theory (Petters and Kreidenweis), insoluble ones after Fletcher's heterogeneous rate by their contact angle, log-normal dry radii, the droplets growing with the water activity of their nucleus and giving it back when they shrink below their critical radius; exhaust at 40 °C and 95 % into air at 0 °C makes fog of about 10³ droplets per cm³ of 2 to 10 µm at S ≈ 1.9, where homogeneous nucleation gives none ([gallery 407x](gallery/fog.md#fog-nuclei)). The liquid is carried once (μ₃ follows the species), shrinking nodes leave the fog, the fog fields are first order in time (C5). Turbulence–nucleation interaction (fog track C7, `[fog.turbulence]`, D488): the fog carries the mixture fraction of its two streams and its variance (algebraic or transported), and nucleation and the activation of nuclei are averaged over a presumed β-PDF of it, the state at each point on the mixing line through the cell mean; the droplets grow and evaporate at the cell mean. In the humid plume the cold edge of the mixing layer, a few per cent of jet gas in the coflow whose cell mean is barely supersaturated, keeps nucleating in its pockets near the peak of the mixing line to the end of the run, about 300 times the droplets of the cell mean (10⁶ to 10⁸ per cm³ of 0.4 to 1.3 µm against 10⁴ to 10⁵ of 4 to 13 µm), with nearly the same fog liquid ([gallery 407y](gallery/fog.md#fog-turbulence)). Fog optics and the fog in the radiation (fog track C9, `[fog.optics]`, D497): Lorenz-Mie efficiencies of liquid water (Hale & Querry 1973) tabulated over radius and temperature, summed over the QMOM nodes with the number scaled to the fog liquid; the droplets absorb in every grey gas of `[radiation]` and scatter the Monte Carlo bundles (Henyey-Greenstein); the derived field `fog-optics` gives the visible extinction, the visibility (Koschmieder), the liquid content and the Sauter diameter; the tool `radiation.mie` tabulates other liquids. Under a ceiling at 200 °C a duct fog of 5 µm droplets (up to 14 g/m³, visibility down to 44 cm) shields the floor below it by 22 % ([gallery 407z](gallery/fog.md#fog-optics)). Compressible fog and wet steam (fog track C10, D499): `[fog]` runs in the all-speed form, each cell's fog step at its local pressure, the latent heat in the total energy, a pure vapour (H2O and H2O(L) alone) at the saturation temperature of its pressure; the droplets grow after the droplet-temperature law (`fog.growth`: Young/Gyarmathy conduction in pure steam, Stefan flow through a carrier gas) and the classical rate of a pure vapour takes Kantrowitz's non-isothermal correction (`fog.non_isothermal`). Steam at 783.9 mbar and 107.4 °C in the ITSM/Barschdorff arc nozzle nucleates 40 mm behind the throat (45 mm measured), with 35 K of subcooling and a pressure rise of 0.085 p0; humid air condenses 11 mm behind the throat of a slender nozzle during its start ([gallery 450](gallery/fog.md#fog-compressible)). Ideal-gas steam only (below about 1 bar), about 17 times fewer droplets than measured. Merging, settling and wall deposition (fog track C8, D513): `[fog.coagulation]` lets the droplets meet by Brownian motion (Fuchs), in the eddies (Saffman and Turner) and by their fall (Long's collision efficiency); `[fog.drift]` lets each droplet size fall at its own speed against the gas and deposit on the walls, from a turbulent flow at Wood's velocity; the liquid on the walls leaves the gas with exact books of mass and enthalpy (`fog_deposition.csv`, ledger rows `fog deposition`), and fog of a given droplet size can start in the gas or enter with an inlet (`fog.initial`, `fog.boundary`). The merging meets Smoluchowski's equation solved on size classes within 1 %, the settling the exact rate, the deposition in a pipe Wood's fit to the measurements within 6 to 16 % for droplets of 0.4 to 4 µm radius ([gallery 504](gallery/fog.md#fog-drift)). No impaction in bends and no thermophoresis of the fog droplets, droplets not correlated with the mixture fraction; transient. Other vapours and chemistry (fog track C11, D551): `fog.vapour` condenses n-heptane, n-dodecane, iso-octane, methanol or ammonia with their properties from the liquid library, or any other species by the numbers of `[fog.liquid_properties]`, supercooled below the melting point; `[fog]` runs with `[chemistry]`, reactions and condensation in the same time step; the derived field `fog-saturation` gives the saturation ratio and the dew point of whatever vapour condenses. n-Heptane in argon condenses in a small supersonic nozzle at 167 K, where Ogunronbi et al. (2018) measured 165 K, with a rate of 2.2·10¹⁷ against 1.9·10¹⁷ cm⁻³ s⁻¹ and twice the measured number of droplets, without a fitted factor. The exhaust of a lean hydrogen burner that burns on in air at −35 °C makes a visible plume; its highest saturation ratio without droplets is 1.826 against 1.830 on the exact mixing line of Schmidt and Appleman, and in air at −20 °C it stays clear, as the line says ([gallery 523](gallery/fog.md#fog-vapours)). One vapour per case, no ice. The visible plumes of two cooling towers (Lünen 1972, Gardanne 1975) are computed in the air measured that day and set against photographs (fog track C12): the upper edge of the plume lies 22 m too high at Lünen and right on average at Gardanne (28 m r.m.s.), the length is 174 m against 226 m at Lünen and far too long at Gardanne, in air at 90 % humidity ([gallery 569](gallery/fog.md#fog-towers)); `[energy] pressure_work = "hydrostatic"` lets rising air cool by g/c_p.
- **Spray injection from measured droplets (D322) and the Brno spray.** `[[spray.injector]] samples = "table.csv"` starts every parcel or steady stream from one measured droplet of a plane (radius, diameter, axial, radial and optional tangential velocity, optional mass weight), drawn by mass and placed on a random azimuth, and `sector` with `flow_share` models part of a round spray between symmetry planes. The case `spray_brno` runs the air-blast water spray of Rácz et al. from its measured plane at z = 20 mm and compares the planes at 40 and 60 mm per size class with the phase Doppler data ([gallery 325](gallery/sprays.md#spray-brno), recipe 325).
- **Injector devices (D340 to D345).** `[[spray.device]]` gives an injector as it is mounted (tip, axis, zero of the azimuth, clocking) and drilled (`[[device.hole]]`, or rings of equal holes in `[[device.pattern]]`); an `[[injector]]` may name `device` and `hole` instead of a position and direction, `hole = "all"` makes one injector per hole, and old injector files read exactly as before ([gallery 341](gallery/sprays.md#spray-device)). The device carries a surface, a standard gasoline or diesel tip of our own drawing or the user's STL in its own frame, written once per run as `spray/devices.vtu` with the hole axes and injector cones and listed in `series.json`; a picture, not a wall ([gallery 343](gallery/sprays.md#spray-device-surface)).
- **Adjoint: derivatives of a result (L17 A1).** `foehn adjoint case.toml` gives the derivatives of any monitor (pressure drop, force, torque, mean value, expression) of a steady laminar case by any numbers of its case file (inlet velocity, outlet pressure, viscosity, density, a constant several keys use), with one linear solve per monitor whatever the number of parameters. It writes three kinds of maps: what a force, a mass source or an obstacle in each cell and a wall flow or pressure on each boundary face would change, which is the gradient a topology or shape optimisation needs. `--check` compares every derivative with the tangent, a full solve in complex numbers and finite differences: 41 derivatives of four cases agree within 5·10⁻⁸. Tools `adjoint.solve`, `gradient.check`, `adjoint.estimate`. Turbulence, energy, periodic boundaries and shape derivatives are later stages and are refused with the reason ([gallery 537](gallery/adjoint.md#adjoint-bend)).
- **Adjoint, first stage (L17 A0).** The steady residual R(q) of SIMPLEC and the coupled solver as one callable (`Flow::steady_residual`, steady laminar flow), and the scatter-free reverse sweep of the momentum face kernel from local dual-number Jacobians, checked by a dot-product test and finite differences ([gallery 271](gallery/verification.md#adjoint-a0)).
- **Wet solid parcels (sugar drying, variant A).** `[spray.wet_solid]` makes the parcels of a spray wet solids: a core (a sugar crystal) with a film of water and dissolved sugar, or with `film = "solution"` droplets of solution without a core that dry to amorphous particles. The film's water activity (Norrish) gives a falling rate from the physics alone; the film crystallises onto the core at a rate that drops near its glass transition (Gordon-Taylor, WLF); CDC and REA serve other materials. An optional shrinkage curve D/D₀(X) holds the shell diameter. Stickiness T − T_g − ΔT_sticky per parcel; `capture_sticky` and `capture_speed` keep particles at the walls as deposits; `result.json` `spray.wet_solids` gives the product and the deposits per boundary. Two-way coupled; water and energy close to round-off in a closed box ([gallery sugar-flash-dryer](gallery/sprays.md#sugar-flash-dryer), [sugar-spray-dryer](gallery/sprays.md#sugar-spray-dryer)).
- **Dense particle flow (MP-PIC; sugar drying, variant B).** `[spray.dense]` lets the parcels fill a good part of the room, as in a fluid bed: the gas flows through what they leave, the drag is that of a crowd (Gidaspow, Wen-Yu, Beetstra or Ergun), heat and vapour transfer after Gunn, a particle stress (Harris and Crighton) solved implicitly keeps them below close packing, and collisions damp their velocity fluctuations (Haff). `[[spray.fill]]` lays a bed in at the start. The books of mass, momentum and energy with the gas close to round-off on hexahedra, tetrahedra and polyhedra, with the same digits on any thread count and after a restart; a resting bed has 97 to 99 % of Ergun's pressure gradient. Cases: the fluidisation curve of glass beads and a sugar fluid bed dryer-cooler ([gallery 549](gallery/sprays.md#sugar-fluid-bed)).
- **Porous regions (D270, PM1).** `kind = "porous"` with a Darcy–Forchheimer resistance in the superficial velocity: one value or three principal values along the axes of the region, or the `honeycomb` shorthand for square ceramic channels (Shah & London). A duct filled with the matrix gives the exact pressure drop, a block in a duct reaches it with second order. Axes along the mesh axes, laminar flow, one process; on the CPU, and on the GPU backend for porous flow without the energy equation and for regions of one temperature (heat pipe stage HP9, checked on a Colab GPU); with `[energy]` and a `solid`, gas and matrix carry temperatures of their own, coupled by h·a in one energy matrix (D271, PM2; Schumann's bed exact to second order, a honeycomb store charged); the matrix can hold moisture that evaporates into the humid gas or takes up its vapour, by a sorption isotherm (GAB, a table, or the sucrose film of crystalline sugar), with the latent heat implicit, the drying curve in `moisture.csv` and the dryer figures in `result.json` (sugar drying baseline: a conditioning silo, a batch of wet sugar). Honeycomb thermal stores (PM3, D273 to D275): the mean Nusselt number of the developing flow over one brick per cell from its channel Reynolds number (Muzychka & Yovanovich 2004) or from a Nusselt table (Re, T), the matrix conducting into the solid regions it touches (a housing), the frozen-flow march for porous matrices, the matrix in conjugate restarts, and storage outputs (stored heat, utilisation, thermocline depth and thickness) in `storage.csv` and `result.json`; a 3D store of 2 × 2 × 5 bricks in a housing charged at 873 K ([gallery 273](gallery/porous.md#porous-flow), [275](gallery/porous.md#porous-two-temperatures), [407p](gallery/porous.md#porous-storage-3d), [sugar drying](gallery/porous.md#porous-moisture)).
- **Melting and solidification (step 41, D540 to D548, stages C1 to C4 and I1).** `[materials.<name>.melting]` lets a material melt or freeze at one temperature (ice, `water-ice` and `gallium` in the database) or between solidus and liquidus (waxes, alloys), as the fluid, at rest or moving, or as a solid region: the enthalpy method on the fixed mesh with the latent heat implicit in the energy rows, the properties of both phases, the heat balance closed in every step. Neumann's freezing front: 20.361 mm of ice after an hour against 20.363 mm on 200 cells, the temperature between first and second order in the cell size. `melting.csv` has the volumes and the latent heat, the fields the liquid fraction; restarts bit for bit ([gallery 508](gallery/melting.md#latent-heat), recipe 508). The melt flows by pressure, moving walls and buoyancy, and the solid holds it by an implicit drag (Voller & Prakash 1987; `drag` or `dendrite_spacing`), on the CPU and the GPU kernels: water past growing ice against the exact gap flow, and octadecane that melts beside a warm wall against the measurement of Vogel & Bauer (2018) ([gallery 510](gallery/melting.md#melting-flow), recipe 510). `[energy.melting] front = "sharp"` places the front of a pure substance as a plane inside the cell, for the heat and for the friction of the melt: errors two to eleven times smaller on the same mesh ([gallery 512](gallery/melting.md#melting-sharp-front), recipe 512). A phase of `[vof]` can freeze with a solid of another density (`[[vof.phase]] melting`): ice takes 9 % more room and lifts the surface, on the exact solution of a column that freezes from below; water in an open mould ends with its hump ([gallery 514](gallery/melting.md#melting-surface), recipe 514). `[buoyancy] expansion = "curve"` lets the density curve of the fluid drive the melt, for water that is densest at 4 °C: ice on a cold wall against a measurement, ice in a cold pipe against Graetz's heat transfer, an ice store with five pipes ([gallery 516](gallery/melting.md#ice-water), recipe 516). Castings (stage M1, D584): an alloy freezes on the lever rule, on Scheil's curve or on a table (`path`), with the rest as eutectic; `[interfaces.<name>] casting_gap` lets the metal shrink away from its mould; `[energy.melting.casting]` keeps the solidification times, the cooling rate and the criterion of Niyama, counts the pools of melt that do not touch and names the hot spots. Two fronts of an alloy against Tien & Geiger's exact solution, and a boss that its feeder reaches only through a thicker plate ([gallery 584](gallery/melting.md#casting), recipe 584). The pore itself is not modelled. Segregation (stage M2, D592): `[materials.<name>.melting.solute]` lets the melt carry the solute of the alloy through the mush, moves the melting range with it and drives the flow by it; the ingot of Hebditch & Hunt against its measured tin, and melt that feeds a mush against a closed solution ([gallery 592](gallery/melting.md#segregation), recipe 592). Structure (stage M3, D594): spacing of the dendrite arms, grain size and the hot tear index of Clyne & Davies from the cooling of each cell, by laws and not by resolved grains ([gallery 594](gallery/melting.md#microstructure), recipe 594). Laminar, one rank, the solid at rest.
- **Viscosity laws for melts and other non-Newtonian fluids (step 41, L24, D550, stage P1).** `[materials.<name>.rheology]` gives a fluid a viscosity by the shear rate: `power_law`, `cross`, `carreau_yasuda`, `herschel_bulkley` and `casson` (a yield stress, regularised after Papanastasiou) and `cross_wlf` for thermoplastic melts, with the temperature and the pressure by a shift of the curve (Arrhenius or WLF, a pressure coefficient) or by the WLF form of the law itself. The viscosity is evaluated on every face in every outer iteration from the velocity gradients, the stress has its transposed part (at outlets too), and `[energy] viscous_heating` heats with the viscosity of the law. A power-law fluid in a slit lies on its exact profile at second order on meshes with randomly moved points for the indices 0.3, 0.5, 1 and 1.5 (orders 1.82 to 1.96), the temperature of its friction heat on the exact one (orders 2.15 and 2.02). A melt through a 4:1 slit die: 103 to 1765 Pa s, 904 1/s at the wall, 3.07 K of shear heating, the heat balance closed to 3 · 10⁻⁸. Cell fields `viscosity` and `shear_rate`. Laminar single-phase flows on one rank; in device kernels, not run on a GPU yet. [Gallery 519](gallery/plastics.md#melt-viscosity), [recipe 519](recipes/plastics.md#melt-viscosity). Pastes (D676): Herschel-Bulkley, Casson, Cross with `infinite_shear` and Carreau-Yasuda on their exact slit profiles at second order (`[analytic] type = "law-slit"`, any law), and the force on a dab of paste pressed from 0.4 to 0.2 mm within 2.2 % of a thin layer with a yield stress; the paste sticks to the walls ([gallery 676](gallery/plastics.md#paste-laws), [recipe 676](recipes/plastics.md#paste-laws)).
- **Wall slip of pastes and melts (step 41, D685).** `[boundary.<name>.slip]` lets a thick liquid slide along a wall against a friction, `friction` (τ = β s) or `consistency` and `index` (τ = k sᵐ), also on walls that move or turn, in moving meshes and beside a gas (`[vof]`), with the heat of the friction. Exact: the slit profile at second order for three laws, the stress and the heat between sliding plates, the torque between sliding cylinders to 1.1 %, the force of a press within 3 % on average for slip lengths of 0.1 and 1 mm. Laminar, one rank, constant density, no melting; not run on a GPU. [Gallery 685](gallery/plastics.md#paste-slip), recipe 685.
- **Mould filling (step 41, D552, stage P2, part one).** A melt with a viscosity law fills a cavity that holds air: `[[vof.phase]] rheology` gives one phase of a volume-of-fluid run the laws of stage P1, `[vof.venting]` makes the walls vents (gas in a cell at a wall leaves where the pressure lies above that behind the vents), and the field `fill_time` holds the time at which the melt reached each cell. Behind the front of a slit a power-law melt has the exact pressure gradient to −2.9 %, −1.4 % and −0.8 % on 8, 12 and 16 cells across, the front is where the mean speed puts it and the volume of the melt is the volume that came in to nine digits. A melt at 230 °C in a slit with walls at 50 °C leaves a frozen layer at the walls (the cap of the law, at rest) and needs 48 bar at the gate against 32 bar between hot walls; in a thin 3D cavity two fronts meet behind a core pin and the lines of the fill time show the weld notch. For a phase with a law a time step takes the density of the new time in its corrector, one pressure correction per outer iteration and up to 500 momentum iterations; three outer iterations are advised. The heat balance of the report closes to round-off: the front and its heat move with the same flux (#579). Not yet: the transposed stress at the front, a measured case. One rank, in device kernels, not run on a GPU yet. [Gallery 544](gallery/plastics.md#mould-filling), [recipe 544](recipes/plastics.md#mould-filling).
- **Packing and holding (step 41, D556, stage P3).** A melt that can be compressed: `[vof.phase.pvt]` gives one phase of a filling its specific volume v(T, p), `model = "tait"` (the two-domain Tait equation with b1m to b4m, b1s to b4s, b5 to b9, C = 0.0894) or `"constant"` (a compressibility and an expansion). A cell of melt loses the share 1 − v/v_old of its volume per step; the rate enters the pressure equation with its slope and the volume fraction with the same sink, and where the pressure would fall below the reference pressure of the law the melt gives up volume to the gas instead (voids). The pressure correction of such a phase uses the answer of the momentum rows to a unit pressure gradient as mobility (H³/(12 η) summed over a gap, the lubrication conductance) in place of Δt/ρ, three cells and more behind the front. `[output] derived = ["packing"]` writes `melt_density` (kg/m³) and `volumetric_shrinkage` (the share of its volume a cell still loses on the way to `ambient_temperature`); `vof.csv` has the column `pvt_mass` (kg). Exact: the pressure of a gate spreads through a Newtonian compressible melt in a slit as ∂p/∂t = H²/(12 η κ) ∂²p/∂x², within 1.5 % of the gate pressure on 8 cells across; a melt heated by 100 K in a closed cavity rises by β ΔT/κ (9.998 bar) with its mass kept to eight digits; cooled by 100 K it stays at the pressure of the air and leaves a void of 1 − exp(−β ΔT). A slit filled at 80 bar and held at 200, 400 and 600 bar for 2.7 s gains 4.7, 5.8 and 6.7 % of its weight and loses most of it again through a gate that has not frozen; behind a gate 0.6 mm high cut out of the mesh (`mould_packing_gate.toml`) the gate freezes after 0.7 s, the weight of the part stands from there whatever the holding time (78.72, 80.83, 80.89 mg for a release at 0.45, 0.9, 3 s), and the cavity pressure falls from 380 bar to that of the air within 1.7 s of cooling. Diagnostics `PVT001`, `PVT002`. Cases `mould_packing_slit.toml`, `mould_packing_gate.toml`, `melt_pressure_diffusion.toml`, `melt_heated_cavity.toml`; check `python3 tools/check/mould_packing.py`; [gallery 555](gallery/plastics.md#packing-holding), [recipe 555](recipes/plastics.md#packing-holding). Not yet: a no-flow temperature (frozen is the cap of the viscosity), the convective part of the density change, stress in the frozen layer, a GPU run, ranks, a measured case.
- **Crystallisation by cooling rate (step 41, D553, stage P4).** A melt that crystallises: `[vof.phase.crystallisation]` gives one phase of a volume-of-fluid run with `[energy]` the model of Nakamura, carried with the melt as the transported scalar `nakamura` (θ = ∫ K(T) dt; relative crystallinity χ = 1 − exp(−θⁿ)). Rates: `hoffman_lauritzen` (K₀, U, T_g, T_m, K_g, the correction factor 2T/(T + T_m) on or off, an `undercooling_factor` for nuclei that grow in number with the undercooling) and `gaussian` (largest rate, its temperature, its width). `ultimate` and `heat` put the heat of fusion of the crystals into the energy equation; `viscosity_factor`, `viscosity_h`, `viscosity_m` multiply the viscosity law by 1 + f exp(−h/χᵐ). `[output] derived = ["crystallinity"]` writes the mass share of crystal, every probe has the column `_crystallinity`. A `rheology` table takes a `no_flow_temperature`, below which the law returns its `max`. Exact checks: the Avrami curve at a constant temperature (to round-off), the temperature rise X∞ ΔH/c_p of an insulated melt (25.00005 K of 25 K), cooling at 5, 20 and 600 K/min against the integral of the rate (peak within 0.05 K). Against measurements: with the published kinetics of a polypropylene (Koscher & Fulchiron 2002) the peak is 3.6 and 2.2 K above measured calorimeter peaks of another polypropylene at 5 and 20 K/min (band 10 K), 14 K below at 600 K/min (outside the band). In a mould: the wall layer of a slit sets at 2.4 s, the core holds at 117 °C for three seconds and sets at 9.5 s, 2.3 s later than without the heat. Not yet: flow-induced crystallisation, a rate by pressure, a specific volume by crystallinity; no GPU run, one rank. Diagnostics CRY001, CRY002. Check `python3 tools/check/crystallisation.py`; [gallery 560](gallery/plastics.md#crystallisation), [recipe 560](recipes/plastics.md#crystallisation).
- **Whole moulding cycles: the mould and its coolant (step 41, D562, stage P5).** `[mould]` puts the mould behind the named cavity walls of a volume-of-fluid run with `[energy]`: per wall face a plate of the mould material (`thickness`, `layers`, `conductivity`, `density`, `specific_heat`) with heat only along its normal, cooled on its far side by `coolant_coefficient` (T − `coolant_temperature`). The energy equation sees a convection condition towards the first layer; the flux it took is the given flux of the plate's implicit step, so the heat is kept exactly. A run is one cycle: `mould_walls.csv` holds the steel at its end, `start_from` starts the next cycle from it, `open_time` is the pause with the mould open. Table `mould.csv`: per wall the surface temperature and the heat flows, and the account `mould_heat`, `coolant_heat`, `mould_stored`, `gate_heat`, `part_heat`, `shrinkage_heat`, the part's volume, mean and hottest temperature, and `part_cold_share` below `ejection_temperature` (the log names the time from which `ejection_share` of the part is below it). Exact checks: the steady wall temperature of melt, steel and coolant film in a row (to 10⁻⁹) and the books of a closed mould (to round-off). Six chained cycles of the crystallising slit: wall peak 51.6 °C in the first cycle, 58.2 °C from the fourth on, the coolant then takes what the mould gets (34.2 J per cycle), ejection at 11.6 s in place of 10.9 s. The cavity side of the account misses 0.1 %; with a `pvt` table the heat of the volume given up leaves the books (`shrinkage_heat`, 6.2 %). Not yet: heat along the steel, channels as geometry, ejector forces, a measured mould; the plates on the host, no GPU run, one rank, no restart inside a cycle. Diagnostics MLD001 to MLD003. Check `python3 tools/check/mould_cycle.py`; [gallery 562](gallery/plastics.md#mould-cycle), [recipe 562](recipes/plastics.md#mould-cycle).
- **The stress, the shrinkage and the warpage of a moulded part (step 41, D564, stage R2).** `[solidification]` of a structural case marches through the fields of a moulding run with the melt pressure (`pressure`, `pressure_reference`): the melt carries its pressure, a layer starts from the pressure at which it set (the frozen-in pressure; Baaijens 1991, Jansen and Titomanlio 1996), σ = −p_s I + C : (ε − ε_s − α (T − T_s)). `set_field`, `set_above`: a field such as the crystallinity decides where the part is solid. `held`: the surfaces the mould holds; `release`: the time it lets go of all of them at once; then the part cools to `cool_to`. `relaxation_time` of a material: the stress deviator relaxes (one Maxwell element). Fields `frozen_pressure`, `set_temperature`. Exact: stress and strain of a slab that sets layer by layer (10⁻⁶), the curvature of a strip (0.1 %), a moulded block through field files (10⁻⁹), relaxation. Cases `moulded_strip.toml` (skin −7.0 MPa, core +2.9 MPa, 0.22 % shrinkage, the layer formula within 2.6 %) and `moulded_strip_warped.toml` (bow 0.16 mm over 40 mm, curvature within 0.5 % of its layers). No ejector pins, ejection force or friction; the mould holds even in tension; small strains; no measured stress profile. [Gallery 564](gallery/plastics.md#moulding-stress).
- **The orientation of short fibres (step 41, D554, stage P6).** `[fibres]`: the second-order orientation tensor A of Advani and Tucker (1987) as six transported scalars `fibre_xx` … `fibre_zx`, turned after every time step by the law of Folgar and Tucker (1984), DA/Dt = W·A − A·W + ξ (D·A + A·D − 2 A₄:D) + 2 C_I γ̇ (I − 3 A), with the velocity gradient of the cell in Runge-Kutta substeps of at most 0.05 of strain. `interaction` (C_I), `aspect_ratio` (ξ), `closure` = `hybrid` (default), `quadratic`, `linear`, `initial` (start and inlets; default: all directions). In a filling the law acts where the melt is. Exact: aligned fibres in a shear and in a stretch (10⁻⁶), random fibres start at (2/5) D. Cases `fibres_shear_flow.toml` (every cell within 0.007 of the law along its streamline), `fibres_diverging_flow.toml` (0.91 across the flow where it spreads), `mould_filling_fibres.toml` (skins along the flow, 0.89, around a core that is not). No effect on the viscosity, no slowed kinetics (reduced strain closure and successors), no measured orientation; no GPU run, one rank, transient only (FIB001, FIB002). [Gallery 566](gallery/plastics.md#fibre-orientation).
- **Resins that cure: thermosets, rubber, casting resins (step 41, D572, stage P7).** `[vof.phase.cure]`: the degree of cure α as the transported scalar `cure`, with the rate of Kamal and Sourour (1973), dα/dt = (k₁ + k₂ αᵐ)(1 − α)ⁿ with k_i = A_i exp(−E_i/(R T)) (`rate`, `activation_energy`, `autocatalytic_rate`, `autocatalytic_energy`, `exponent_m`, `exponent_n`); an induction time t_i = t₀ exp(E_i/(R T)) for rubber (`induction_time`, `induction_energy`; the cure starts when ∫ dt/t_i reaches 1, scalar `cure_induction`); the heat of the cure (`heat`, J/kg) in the energy equation; the viscosity times (α_g/(α_g − α))^(C₁ + C₂ α) up to the gel point (`gel`, `viscosity_c1`, `viscosity_c2`; Castro and Macosko 1982), no flow from there on. After every time step every cell cures for the step at its temperature (Runge-Kutta substeps of at most 0.02 of cure). Probe column `<name>_cure`. Exact: the logistic cure curve at a constant temperature (10⁻¹⁰), the temperature of an insulated resin against ΔH/c_p times its cure (5·10⁻¹¹ K), a rubber after its induction time (2·10⁻¹²). Cases `cure_isothermal.toml`, `cure_insulated.toml`, `rubber_scorch_isothermal.toml`, `mould_filling_cure.toml` (a hot slit filled with cool resin: walls at the gel point after 9.3 s, core after 12.0 s and 39 K above the mould at 13.3 s); check `python3 tools/check/cure.py`. No measured case, no diffusion control, no cure shrinkage, no GPU run, one rank. Diagnostics CUR001, CUR002. [Gallery 572](gallery/plastics.md#cure), [recipe 572](recipes/plastics.md#cure).
- **Gas assisted moulding (step 41, D599, stage P8).** `[vof] full_stress = true` takes the whole viscous stress of two phases, μ(∇u + ∇uᵀ), which a melt far thicker than the gas beside it needs. A finger of gas then leaves the published skin on the walls of flat and round channels (`gas_assist_slit.toml`, `gas_assist_tube.toml`; [gallery 599](gallery/plastics.md#gas-assist)).
- **Resin infusion (step 41, D600, stage P8).** `[vof.preform]` fills the mesh with dry fibres of a `porosity` and a `permeability` (a number or an expression): Darcy drag with the viscosity of the resin or the air, and a front that runs faster by the room the fibres take up. Checked on the exact fronts in a strip and around a round gate; `infusion_plate.toml` shows resin that runs ahead along a gap ([gallery 600](gallery/plastics.md#resin-infusion)).
- **Two melts in one mould (step 41, D602, stage P8).** Both phases of `[vof]` may have a viscosity law (`[vof.phase.rheology]`), each at the shear rate, temperature and pressure of the place: co-injection with a core inside a skin, melts in layers. Checked on the exact profile of two power-law melts and on the exact boundary between two like ones ([gallery 602](gallery/plastics.md#two-melts)).
- **Compression moulding (step 41, D603, stage P8).** A mould that closes (`[mesh_motion]`) presses a charge of melt flat (`[vof]`, `[vof.venting]`); the force of the press is within 5.5 % of the exact one of a thin charge ([gallery 603](gallery/plastics.md#compression-moulding)).
- **Foam moulding (step 41, D604, stage P8).** `[vof.phase.foam]`: gas comes out of a melt into bubbles that grow against its viscosity, with diffusion, solubility and surface tension; the melt swells and fills the mould ([gallery 604](gallery/plastics.md#foam-moulding)).
- **Large deflection, buckling and stiffness by fibre direction (step 41, D568, stage R4).** A structural material with `[materials.<name>.fibres]` (`young`, `poisson`, `expansion`, `volume_fraction`, `aspect_ratio`, `closure`) is the matrix of a plastic with short fibres: the aligned material after Halpin and Tsai with Schapery's expansion, averaged over the orientation tensor (Advani and Tucker 1987; Camacho and others 1990) of each solid element, from `[[fibre_fields]]` (the fields `fibre_xx` … of a flow run) or the part's `orientation`. `[analysis] buckling = n`: the smallest positive multiples of the loads, thermal strains and prescribed displacements at which a model of solids buckles, with their shapes (stress stiffness, Lanczos). `large_deflection = true` (`load_steps`, `imperfection`): total Lagrangian form with the strain of Green and Lagrange, Newton's method with the full tangent. Exact in the tests: a bar stretched by 30 %, the elastica (cantilever within 1 %, a column past its load within 2 %), Euler's column and a heated bar (1 %), aligned and random fibres. Cases: `structure/fibre_plate_warpage.toml` (buckles at 0.77 of 100 K of cooling, corner 5.6 mm out of the plane), `structure/fibre_strip_shrinkage.toml` (0.17 % along the flow, 0.85 % across). Solids only, no contact, not with `[solidification]`.
- **Weld lines, trapped air and short shots (step 41, D552, stage P2, part two).** A filling at a given gate pressure in a closed cavity: `[vof.venting] open = true` lets the gas of a cell leave through the vents whether melt presses on it or not (the rate enters the pressure equation with its slope, so a cavity without an outlet can be filled), `everywhere = true` from every cell. `[output] derived = ["filling"]` writes `weld_angle` (°; the angle at which two fronts met in a cell, from the ridge of the fill time; 180° where one front filled it) and `air_trap` (1 in a cell that filled after all its neighbours). The fill time is taken within the time step. Behind the core pin of the 3D plate the fronts meet at 34°, the angle passes 135° after 4 mm (weld line, then meld line) and 171° after 7 mm; two gates fill a closed slit to its last cell (volume to ten digits, the melt then at rest) with a weld line one cell wide, 9° in the middle and 162° at the walls; the front at a given pressure runs within 1.5 mm ahead of its exact law. A Cross-WLF melt at 230 °C in a slit 1 mm high with walls at 50 °C stops at 10.5, 18.6 and 30.2 mm of 40 mm with the gate at 15, 40 and 80 bar. Limits: the gas is incompressible (a pocket without a vent stops the melt); a gate pressure has to rise over some steps; a full cavity levels its pressure out only over some hundred steps; no weld temperature; the vent terms in device kernels, not run on a GPU yet, one rank; no measured case. [Gallery 547](gallery/plastics.md#weld-lines-short-shots), [recipe 547](recipes/plastics.md#weld-lines-short-shots).
- **Heat pipes and vapour chambers (step 31, D401 to D403).** `[interfaces.<name>] phase_change` turns the surface between a wick (a porous region of one temperature, `effective_conductivity` as a number or by the `parallel`, `series`, `maxwell`, `sintered` or `halpin-tsai` model) and a vapour region into a phase-change interface: the surface is held at the saturation temperature of the local vapour pressure, the conducted heat evaporates or condenses mass, which is blown into and sucked out of both flows, and the saturation level of the closed pipe follows from the heat load and the cooling. Water by IAPWS-IF97 or another fluid by a saturation point; optional kinetic resistance (Schrage). The report gives the saturation state, the latent heat flow, the pressure drops of liquid and vapour and the capillary pressure against 2σ/r, with a warning above the limit; the heat pipe report (stage HP4) adds the thermal resistance with its evaporator and condenser parts, the equivalent conductivity, the uniformity of the wall temperature, the vapour Mach and Weber numbers and the capillary, sonic, entrainment and viscous limits ([gallery](gallery/energy.md#heat-pipe-report)). A flat pipe at 1 W: 99.99 % of the heat as latent heat, heat balance to 10⁻⁸, liquid pressure drop within 0.2 % of Darcy's law ([gallery](gallery/energy.md#heat-pipe)). With `[gravity]` (stage HP6) each fluid part takes its own reference density and the hydrostatic head of the liquid enters the saturation temperature, the capillary pressure and the capillary limit: a tilted pipe ([gallery](gallery/energy.md#heat-pipe-tilt)). A wick that cannot hold the capillary pressure dries out (stage HP7, on by default with a pore radius): it drains above the entry pressure 2σ/r on the Brooks–Corey curve, its liquid permeability falls, and the surface it no longer wets stops evaporating, so the heated wall runs hotter; the report gives the dry share of the surface and the lowest saturation ([gallery](gallery/energy.md#heat-pipe-dryout)). The boiling limit (stage HP8) compares the resolved superheat of the wall at the wick with the superheat at which the vapour nuclei of its cavities grow, T_sat(p_l + 2σ/r_n) − T₀, and names the face that decides it ([gallery](gallery/energy.md#heat-pipe-boiling)). Steady, laminar, one process; on the CPU threads or the GPU backend (stage HP9: the porous and interface rows pass through the device once per outer iteration, the same code on every device; the GPU check passed on a Colab GPU).
- **Two fluids by the volume of fluid (L3, MP1).** `[vof]` puts water and air, or any two immiscible fluids, into a transient case. α is advected sharply by THINC (or CICSAM), gravity and surface tension act as balanced face forces, and the pressure rows keep the volume. It runs in the same device kernels as the single-phase solver. A water column collapsing in air follows the measured front of Martin & Moyce (1952) to within 5 to 17 %, independent of the mesh. Zalesak's disk keeps its slot (L1 0.048), and the water volume is conserved to round-off. Periodic pairs carry the interface across, and a run continues from its restart file bit for bit; a Rayleigh-Taylor wave across a periodic pair grows at the viscous rate of Chandrasekhar to 0.5 % ([gallery 470](gallery/multiphase.md#vof-rayleigh-taylor)). It runs on several ranks with the bytes of one ([gallery 472](gallery/multiphase.md#vof-ranks)), and on deforming meshes with moving walls: pistons, wave makers, shaken tanks ([gallery 479](gallery/multiphase.md#vof-wave-maker)). It works with k-ω SST and the k-ε models and damps the turbulence at the interface ([gallery 480](gallery/multiphase.md#vof-hydraulic-jump)). Walls can have a static contact angle: a drop spreads on one wall and jumps off another ([gallery 481](gallery/multiphase.md#vof-drop-impact)). Bodies can be cut out of a plain mesh by their shape alone ([gallery 482](gallery/multiphase.md#vof-cylinder-impact)). Passive scalars go with the fluids and can stay in one of them ([gallery 483](gallery/multiphase.md#vof-dye)). Stirrers run with rotating frames and sliding meshes ([gallery 484](gallery/multiphase.md#vof-oil-water)). On an RTX 2080 it runs 2.2 to 5.9 times as fast as on the CPU from 7,000 cells on ([gallery 490](gallery/benchmarks.md#vof-gpu)). First case ([gallery 317](gallery/multiphase.md#vof-dam-break)).
- **Evaporation and boiling in the volume of fluid (L3, MP2).** With `[energy]` both phases carry their own heat capacity and conductivity, and `[vof.phase_change]` turns liquid into vapour (or back) where the interface is off its saturation temperature: the interface cells are held at T_sat, the heat they take is the latent heat of the rate, and the continuity takes the volume the vapour needs. Water at 1 atm (density ratio 1604) follows the exact Stefan and sucking problems to within 2 % and Scriven's growing bubble to within 3.4 %, and a vapour film on a hot wall breaks up into bubbles by the Rayleigh-Taylor instability, with a wall Nusselt number 14 % below Berenson's correlation ([gallery 358](gallery/multiphase.md#vof-phase-change)). T_sat is fixed (no pressure or curvature shift), and the heat account of `heat.csv` does not close yet.
- **Dispersed bubbles: the two-fluid model (L3, MP3).** `[two_fluid]` adds a gas of one bubble size to the liquid of the case, with a momentum equation for each phase and one pressure from the volume continuity of both, in the shared CPU/GPU kernels. Ishii–Zuber drag, implicit between the phases by partial elimination; Tomiyama lift damped near walls; Hosokawa wall lubrication; Burns turbulent dispersion, implicit in the gas fraction; Sato's bubble-induced viscosity with the liquid's turbulence model. A uniform bubble column gives the drag-balance slip to four digits in two outer iterations per step. Bubbly up-flow in a 57 mm pipe puts the wall peak where Wang et al. (1987) measured it and the core within 3 % at j_G = 0.4 m/s (39 % low at 0.1), but the peaks are about twice as high ([gallery 368](gallery/multiphase.md#two-fluid-pipe)). Transient BDF1, one process; no size groups yet (MP5 to MP8).
- **Subcooled wall boiling in the two-fluid model (L3, MP4).** `[two_fluid.boiling]` heats walls with a given flux and splits it after Kurul & Podowski into convection, quenching and evaporation (Lemmert–Chawla sites, Tolubinsky–Kostanchuk departure, Cole frequency, Del Valle–Kenning quenching), with the liquid temperature at y⁺ = 250. The liquid and the vapour each have an energy equation, so the vapour can superheat; above a near-wall void of 0.9 a growing dry part of the wall heats the vapour. In the bulk the bubbles condense or grow by Ranz–Marshall, their size following the subcooling. Saturation state and steam by IAPWS-IF97. Against the void of Bartolomei et al. (1982) in a 12 mm tube: at 14.7 MPa the runs lie within the measured ±0.04 (mean deviations 0.021 to 0.039) with the onset of boiling where it was measured; at 6.8 MPa B-5 is within the band (0.034) and B-7 starts boiling at the right place but its void is low before saturation (0.071); B-9, at 2 MW/m², leaves the bubbly regime and diverges. The wall heat leaves the tube to within 1.3 %. Water only, heat flux walls, one bubble size per cell, transient BDF1, one process ([gallery 373](gallery/multiphase.md#wall-boiling)).
- **Several dispersed phases in the two-fluid model (L3, MP5).** `[[two_fluid.phase]]` gives the two-fluid model any number of dispersed phases (up to 8) against the liquid, each with its own momentum equation, size, slip and closures, one pressure from the volume continuity of all phases, the liquid as the remainder and closures on the total dispersed fraction; the drag of a cell is eliminated exactly in O(N). One phase is bit for bit the model of MP3 and MP4. A gas–oil–water column holds the drag balance of each phase to 0.3 %; two bubble sizes (3 and 7 mm) in the Wang pipe split by the lift reversal, the small ones at the wall and the large ones in the core; water with air and steam bubbles runs isothermal ([gallery 375](gallery/multiphase.md#n-phase-two-fluid)). Drag between dispersed phases, a second liquid and boiling with a second dispersed phase are later cards.
- **Numerics base of the two-fluid model (L3, MP5a).** `[two_fluid] transport = "bounded"` moves the liquid and all dispersed phases together in the mixture form with second-order limited face fractions, so the fractions of a cell keep the sum 1 (`alpha_sum_error` at most 2e-9 after the first step of the water, air and steam pipe against mostly 0.007 to 0.02) and fronts are much narrower (2 rows in place of 9 in the column test). `virtual_mass` adds the virtual mass force C_VM ρ_l α_l α_k (D u_l/Dt − D u_k/Dt), exact for a bubble released at rest; the turbulent water, air and steam pipe runs with it to 0.77 s, and to its end with the blending below. Two-fluid runs restart from a file (TWF003 for a file that does not fit), and the log ends with the seconds of each part of the model. Defaults unchanged. [Gallery 375a](gallery/multiphase.md#two-fluid-numerics-base), [recipe 375a](recipes/multiphase.md#two-fluid-numerics-base).
- **Nozzles inside the mesh of the volume of fluid (step 42, D678, stage PO5).** `[[vof.nozzle]]` pours the first phase out of round or slot nozzles that stand in the air of the mesh, in any place and direction, in rows, rings or grids, with a flow over time and on a path, with the keys of a particle nozzle. The volume poured is the integral of the flow on any mesh. A falling sheet of syrup has its exact speed within 0.2 %, and a slot that moves over a plate lays a layer as thick as flow over speed within 1 % ([gallery 678](gallery/multiphase.md#vof-nozzles)). One rank, on the CPU.
- **Blending of the continuous phase in the two-fluid model (L3, MP5e).** `[two_fluid.blending]` lets each phase be the continuous one by its own fraction (fully from 70 %, not at all below 30 %): a packed steam layer carries water drops, an oil layer water drops, the water below oil drops. The drag of every pair of phases blends the law of either dispersed in the other (Ishii & Zuber, Schiller & Naumann with `liquid_diameter`), two dispersed phases drag each other where one is continuous (one N × N solve per cell), and lift, wall force, dispersion, bubble-induced viscosity and virtual mass fade with the liquid's weight. The water, air and steam pipe with virtual mass runs its 2.5 s (it stopped at 0.77 s in the packed steam), and oil and water separate in a closed box in 7 s (the oil layer stays at 92 % without it). Cells at walls across gravity carry the weight of the mixture in their pressure gradient, so a layer at rest stays at rest. The fractions 0.3/0.7 and the drop size are choices, not validated. [Gallery 375b](gallery/multiphase.md#two-fluid-blending), [recipe 375b](recipes/multiphase.md#two-fluid-blending).
- **Layers at rest in the two-fluid model (L3, D555).** `[two_fluid] pressure_force = "face"` builds the pressure force of the phases from the pressure jumps of the faces less the weight of the mixture, so that oil on water or air on water at rest stays at rest: 1.3·10⁻⁵ m/s for air on water where the force of the cells stirred the box at 12 m/s, 0.75 mm/s in place of 9 cm/s in the settling box after 30 s. A water surface sloshes at the period of linear theory within 0.4 %. `initial` takes an expression of x, y and z. Default unchanged, bit for bit. The drag of a large, sharp surface is still that of drops and bubbles. [Gallery 526](gallery/multiphase.md#two-fluid-face-force), [recipe 526](recipes/multiphase.md#two-fluid-face-force).
- **Turbulence of the phases in the two-fluid model (L3, MP5b).** `[two_fluid.turbulence]` adds the turbulence the bubbles make in the liquid, sources in its k and ε or ω after Ma et al. (2017) (S_k = min(0.18 Re_b^0.23, 1) F_D · u_r, S_ε = 0.3 C_D S_k/τ; Sato's viscosity off then), and an own k and ε or ω for every dispersed phase, relaxed to the response of its particles to the liquid's eddies (Tchen, with added mass) and entering its momentum with its own eddy viscosity (`dispersed = "own"`; `"liquid"` keeps the liquid's). In the Wang et al. pipes the wall peaks of the void fall from 0.32 to 0.14 at j_G = 0.1 m/s (measured 0.16) and from 0.93 to 0.32 at 0.4 m/s (measured 0.42); the core at 0.4 m/s rises to 0.22 (measured 0.12). The air's own k changes the bubbly pipe by nothing measurable. The exchange of the phases' turbulence is theory with little data to test it. Restart of turbulent two-fluid runs now identical. [Gallery 375c](gallery/multiphase.md#two-fluid-phase-turbulence), [recipe 375c](recipes/multiphase.md#two-fluid-phase-turbulence).
- **Heat of every phase in the two-fluid model (L3, MP5c).** `[two_fluid.energy]` gives the liquid and every dispersed phase its own temperature equation, the heat exchange of each phase with the liquid (Ranz & Marshall outside, conduction inside, in series, solved implicitly per cell), densities of pressure and temperature (`ideal-gas`, IAPWS-IF97 water and steam) whose change enters the fractions and the volume continuity with the pressure part implicit, and the phase change of water at the saturation temperature of the local pressure (`phase_change`, flashing and condensation). Exact checks: the two-temperature relaxation to 1e-13, the heat balance of a heated box to 1e-10; a 5 m air column keeps its gas mass flux to 1.0 % as its volume flux grows 1.92 times; superheated water flashes to T_sat(10 bar). The momentum keeps reference densities and there is no pressure work in the temperatures. [Gallery 407b](gallery/multiphase.md#two-fluid-energy), [recipe 407b](recipes/multiphase.md#two-fluid-energy).
- **Rotating zones and blade sectors in the two-fluid model (L3, step 36, CV5).** `[[mrf]]` runs with `[two_fluid]`: every phase takes its own flux relative to the turning zone and its own Coriolis force, and the added mass of the bubbles the accelerations of the frame, so bubbles gather in the core of a vortex and behind the blades of a stirrer. Periodic pairs run with `[two_fluid]`, also turned ones (`rotation_angle`): one blade passage in place of the whole rotor. The turned pairs now also run in time, with `k-omega-sst` and with rotating zones for one fluid ([gallery 551](gallery/multiphase.md#two-fluid-rotating-zone)).
- **Cavitating propellers (step 36, CV5).** One blade passage with vapour from the equation of Rayleigh and Plesset, in the frame of the blade. The run starts from a steady run of the water alone (`--restart`), and the fluxes of the turning frame close exactly in the twisted cells round a blade. Shown on the Potsdam propeller, whose CAD file you download from SVA Potsdam ([gallery 561](gallery/multiphase.md#cavitating-propeller)).
- **Cavitation in the two-fluid model (step 36, CV1, CV2, CV2b, CV3).** `[two_fluid.cavitation]` makes the vapour a dispersed phase on the full enthalpy of MP5c: bubbles grow and collapse at the Rayleigh–Plesset speed √(2/3 |p_v − p|/ρ_l), integrated exactly over each step, on a transported bubble number density with nuclei at the inlets and break-up at a largest size; Γ enters the volume continuity with its pressure derivative (the tangent, or the chord through p_v where that is steeper) on the diagonal and is corrected with the pressure correction after each pressure solve, so the volume account closes; the liquid gives the latent heat, the bubbles hold saturated vapour at their temperature, and drag, lift and wall force take the local bubble size. With the blending a cell holds up to 99 % vapour (`vapour_max`; 90 % without), and dense clouds keep running when the liquid of their vapour-continuous cells is drops of 10 µm (`liquid_diameter`). The vapour pressure is a number, p_sat(T_l) of IF97, or that of a liquid of the library (`{ liquid = "nitrogen" }`, `"parahydrogen"`, the fuels) with its latent heat and saturated vapour density (`density = "saturated"`); a thermal bound keeps the latent heat of a step from taking the liquid past the saturation temperature of its pressure, the thermal delay of a cryogen. Checks: bubbles after a pressure step on the growth curve to 4.3e-4, collapse, restart identical, a slot orifice that chokes (the upstream pressure at outlets of 20, 12 and 8 kPa within 0.3 %, C_d/√K 0.643 against 0.611 for a sharp slot; 8 kPa through 4 ms), a vapour sheet in the Delft venturi at σ = 1.0 against the X-ray void fractions of Jahangir et al. 2019 (the sheet ends at x/L 0.37 as measured; the time-mean void of the cross-sections within 0.005 of the measurement from x/L 0.29 on, less than half of it near the throat) and at σ = 0.40 for 20 ms (vapour to the last station as measured; the sheet still grows), and liquid nitrogen and hydrogen on Hord's ogive (NASA CR-2242: in nitrogen, runs 312B, 312C and 312D, the liquid under the cavity cools by about half of the measured 1.5 to 2.1 K, because the model's cells mix the thin cooled layer at the cavity surface with the liquid around it; in hydrogen, run 349B, the wall temperatures are as measured, 0.49 K of cooling at the first thermocouple). The ogive cases switch on a momentum relaxation where the sheet forms, so the runs pass the onset of the sheet. Rouse–McNown and NACA 66 deferred (sources). [Gallery 407c](gallery/multiphase.md#two-fluid-cavitation), [407m](gallery/multiphase.md#two-fluid-cavitation-venturi), [407n](gallery/multiphase.md#two-fluid-cavitation-cryogen), [454](gallery/multiphase.md#two-fluid-cavitation-thermal), [recipe 407c](recipes/multiphase.md#two-fluid-cavitation), [407m](recipes/multiphase.md#two-fluid-cavitation-venturi), [407n](recipes/multiphase.md#two-fluid-cavitation-cryogen), [454](recipes/multiphase.md#two-fluid-cavitation-thermal).
- **Where cavitation erodes a wall (step 36, CV6).** `[two_fluid.cavitation.erosion]` adds up the energy the vapour gives up when it collapses, (p_d − p_v) times the volume that condenses, and sends it to the walls by the solid angle each face covers. The energy goes off where the vapour condenses (`release = "rate"`) or where the bubbles reach their end (`"collapse-end"`). Output: `erosion.csv` over time, `erosion_<wall>.csv` per wall face (energy, mean power, aggressiveness, largest power, largest pressure) and three fields. The indicators only observe the run ([gallery 554](gallery/multiphase.md#cavitation-erosion)).
- **Injector nozzles handed over to the spray (step 36, CV4).** `[[output.nozzle]]` measures the exit of a hole in a nozzle run (an outlet or a plane inside the mesh, one or two fluids): the mass flow and the momentum flux, from them the discharge, velocity and area coefficients, the exit velocity, the vapour fraction and the turbulence, as time means in `nozzle.json` and over time in `nozzle.csv`. An injector with `nozzle_file` takes the hole, the flow (constant or `rate_shape` times it), the area contraction and the exit turbulence of KH-ACT from the file, so the spray leaves with the mass and the momentum flux of the nozzle. Against measurements: the throttle of Winklhofer chokes at a pressure drop of about 70 bar as measured, with a mass flow 3 to 7 % too high; a hole of the size of ECN Spray C cavitates down to its exit (10.36 g/s, measured 10.1); one of the size of Spray A does not (C_d 0.904, measured 0.90). [Gallery 502](gallery/multiphase.md#injector-nozzle-handover), [recipe 502](recipes/multiphase.md#injector-nozzle-handover).
- **Nuclei of cavitation as parcels (step 36, CV7).** `[nuclei]` fills a liquid with gas nuclei of given sizes and carries them through a transient flow (added mass, pressure gradient, drag, lift). The radius of each follows the equation of Keller and Miksis with an implicit solver of its own, through collapse and rebound. The run lists which share of each size cavitated, next to the threshold of Blake. With `[nuclei.hybrid]` a bubble that outgrows a tenth of its cell becomes vapour of the two-fluid model, and vapour that shrinks comes back as a parcel ([gallery 558](gallery/multiphase.md#cavitation-nuclei)).
- **Immersed bodies by penalisation (L13 stage 1).** Cylinders, spheres and boxes put into any mesh without meshing them (`[immersed]`): solid fraction per cell, an implicit Brinkman sink inside the momentum rows (CPU and GPU, SIMPLEC and coupled), the force on every body. Laminar and isothermal only, the wall smeared over a cell: the Re 20 cylinder on a plain box mesh gets drag and Δp within 1 % of the benchmark, lift 35 % high ([gallery 270](gallery/immersed.md#penalised-cylinder)). A density-field topology search (`[immersed.topology]`) designs a duct bend in a few seconds and writes the result as a watertight STL; the penalised equations converge at second order, and a sweep sets the permeability at about 0.01 h² ([gallery 291](gallery/immersed.md#topology-bend)). A Helmholtz filter, a Heaviside projection and a continuation in stages (`filter = "helmholtz"`, `[[immersed.topology.stage]]`) fix the length scale of the design, and a fixed solid body makes the channel go around it ([gallery 392a](gallery/immersed.md#topology-filters)). The optimiser can be MMA (own crate `foehncraft-opt`, with GCMMA), which also solves the least fluid volume at a pressure-drop limit ([gallery 392b](gallery/immersed.md#topology-mma)). `extrusion_axis` designs an extruded part: one cross-section along an axis, exactly ([gallery 392c](gallery/immersed.md#topology-extrusion)).
- **Immersed bodies as cut cells (L13 stage 2a, 2b).** `[immersed] method = "cut"` cuts the same bodies out of any polyhedral mesh: watertight clipped faces, wall faces fanned around a point on the surface, split and merged small cells, the body surface as an ordinary wall boundary. Volume and area converge at second order on hexahedra, tetrahedra and polyhedra (benchmarked against marching cubes and the dual-contouring surface point); the Re 20 cylinder on a plain box mesh gets drag in the benchmark range, lift 1.4 % and Δp 1 % below it ([gallery 313](gallery/immersed.md#cut-cylinder)). CHT and near-body refinement are next.
- **Wall functions on cut bodies (L13 stage 2c).** A turbulent case with wall functions on a cut body: every cut and merged wall cell takes the exact distance of its centroid to the body (D108), the wall function samples the velocity one cell layer out along the wall normal (`[immersed.cut] wall_sample`), the cut wall faces carry the wall shear stress without a non-orthogonal correction, and LIM011 gives the y⁺ range of every body. A flat plate tilted by 2° against the mesh (`shape = "plane"`) gets C_f within 7 % of White's correlation from s = 0.5 on, single faces within about ±15 % (±45 % without the sample) ([gallery 357](gallery/immersed.md#cut-plate)).
- **Conjugate heat transfer through cut cells (L13 stage 2d).** A cut body named as the zone of a solid region (`[regions.<name>] zones = ["<body>"]`) is kept as cells of that region: the cut takes the same crossing points and cut faces for both sides, the fluid and solid parts of every cut cell share each cut face, and the shared faces are the region interface (D160) with the series conductance; small solid pieces are merged into solid neighbours, bodies thinner than about two cells are refused (IMM205, pointing to the thin wall of D189). Concentric cylinders converge at second order for conductivity ratios 9 to 900 with the heat balance to round-off; a heated pin in the Schäfer–Turek channel ([gallery 359](gallery/immersed.md#cut-cht)).
- **Conditions on cut bodies (L13 stage 2e).** Named surface patches of an STL body (`patches`: the solids of an ASCII file or the attribute tags of a binary one) become boundaries `<body>-<patch>` with any condition (inlets, outlets, walls); `omega` turns the wall of a body about its axis with the torque in the boundary summary; `invert` keeps the fluid inside a cylinder, sphere or box. Taylor–Couette flow with both cylinders cut out of a box mesh: velocity second order, torque within 0.23 % on 176 cells across; a cylinder blowing through a slot ([gallery 360](gallery/immersed.md#cut-patches)).
- **Refinement where a finished run asks for it (first step of L14).** `[mesh.refine]` halves the hexahedra of any mesh where the quantities of a result file are largest: cell fields (`k`) or the size of their gradients (`grad(pressure)`), one or several together, up to a share of the volume and a number of levels. The cells near a boundary can stay whole (`keep`); the result may lie on another mesh. Between runs, serial, hexahedra only; no coarsening and no refinement during a run yet ([gallery 557](gallery/meshes.md#refine-by-result)).
- **Near-body refinement with hanging-node faces (L13 stage 2f).** `[immersed.refine]` halves the hexahedra near the immersed bodies up to `levels` times before the cut (`layers` cells per level, or `distance` in metres), 2:1 balanced across faces, edges and corners; the faces between levels are split into the faces of the finer side with the hanging nodes on every edge, so the solver sees a closed polyhedral mesh (D57). Volume and face areas are kept to round-off, the result is deterministic and serial; planar meshes are refined in their plane, other cell types kept whole. A conduction MMS converges at second order across the hanging faces; the Schäfer–Turek cylinder on a D/10 box refined to D/40 near the body matches the uniform D/40 mesh with a seventh of its cells (IMM206; [gallery 361](gallery/immersed.md#refine)).
- **Refinement without split cells.** `examples/quickstart/refine.py` reads a finished run, finds where the pressure gradient or the turbulence intensity is largest and asks KoflCraft for small cells there; KoflCraft makes a new mesh ([quick start, second part](quickstart-refine.md#2-refine-only-where-it-matters)). For immersed bodies `[mesh.generate.segments]` makes a box mesh that is fine at the body and grows away from it ([gallery 656](gallery/immersed.md#graded-box), [recipe 656](recipes/immersed.md#graded-box)).
- **Boundary-fitted layers on immersed bodies (L13 stage 3).** `[immersed] method = "layered"` cuts the background one stack of layers away from the body and fills the space between that cut and the wall with prisms that follow the wall, the first one as high as `[immersed.layers] first_height` says: y⁺ below 1 on a body that is in no mesh. The columns fan out at sharp edges, get thinner in gaps and inner corners and give way to the cut where there is no room. A NACA 0012 airfoil at Re 6·10⁶, a turbulent plate whose skin friction agrees with a mesh made for it to 0.3 %, the Re 20 cylinder with drag, lift and pressure drop in the published range, Taylor–Couette torque within 0.05 % on 44 cells across. Steady bodies, one rank (IMM207 to IMM209; [gallery 639](gallery/immersed.md#immersed-layers), [recipe 639](recipes/immersed.md#immersed-layers)). The first height can also follow from the y⁺ you want: `y_plus = 1` finds it in short trial runs, so one case file serves every Reynolds number ([gallery 640](gallery/immersed.md#immersed-layers-y-plus), [recipe 640](recipes/immersed.md#immersed-layers-y-plus)). A body can stay in the mesh as a solid region, with layers in the fluid and, for thin temperature fronts, inside the solid too: a finned heat sink with layers in the gaps, a hot block in contact with cold water whose heat flow is within 3 % where the cut is 27 % off ([gallery 643](gallery/immersed.md#immersed-layers-solid), [recipe 643](recipes/immersed.md#immersed-layers-solid)). In narrow gaps the stacks get thinner by the rules KoflCraft uses too (crate `mesh-layers`), on request with the first layers at full height (`keep_first`).
- **Broken STL surfaces: check and repair (L13 stage 0, D589).** `mesh.surface` lists what is wrong with a surface before it becomes a body (IMM001 to IMM009, exact predicates, now also a cavity wound like the outside, which counted as solid); `mesh.heal` repairs a copy: near points joined, duplicates out, pieces wound the right way, and with `all` holes filled, fins and small loose pieces removed, crossings cut. The checks, repairs and geometry queries are the crates `mesh-features` and `mesh-query` that KoflCraft and MurmelCraft use too, so all three programs judge a file the same way ([gallery 589](gallery/immersed.md#surface-heal)).
- **Bodies straight from CAD (L13, D589).** `[[immersed.body]] shape = "surface"` reads STEP and MurmelCraft's surface file besides STL: the unit comes from the file (an STL is in millimetres), the named faces or painted patches can carry their own conditions, and the log says what was read and how large it is. Surface data, injector drawings, SPH shapes and `mesh.surface` read the same files. A bored sphere from its STEP file and from the surface file MurmelCraft makes of it differ by 0.08 % in drag ([gallery 595](gallery/immersed.md#step-body)).
- **STL bodies (L13 stage 2).** `shape = "surface"` (older name `"stl"`) reads a triangle surface (`file`, `scale`) for the penalisation (exact cut volumes as solid fractions) and for the cut: exact segment–triangle crossings, the vertex of dual contouring where a sharp edge or corner runs through a cell, face points that bend the clipped faces onto the surface (`[immersed.cut] face_point`), a merge that keeps every face valid and the cell volumes exact (faces at a bend stay separate faces, so two cells may share several, which the solver treats as one face) and a per-cell fallback to fewer points where the discretisation would refuse a face. Against the exact moments of the triangles the cut converges at second order on hexahedra, tetrahedra and polyhedra, also in the wall area of a sharp box (first order without the dual-contouring point); Stokes flow through an array of STL spheres reaches the series within 0.9 % on 48³ cells, second order ([gallery 322](gallery/immersed.md#stl-cut)).
- **Deforming meshes and the piston (stage MS0, L22).** `[mesh_motion]` moves the nodes of a transient case by an expression of place and time: swept volumes per face that close the space conservation law to round-off on any cell type, the flux relative to the moving faces, the volume of each time level, walls that move with their nodes; at a wall that accelerates along its normal the pressure takes its normal gradient −ρ a_w·n, so the gas at a piston follows the exact even compression to 0.05 % ([gallery](gallery/moving-solids.md#engine-motion-bundle)). A uniform flow on a swinging mesh stays uniform to 10⁻¹⁵, and a piston compressing a closed gas volume by four follows p₀V^γ with an error that falls as Δt² ([gallery 296](gallery/moving-solids.md#deforming-mesh)). The first law of such a closed volume is that of its internal energy U = H − p₀V, with the work of p₀ on every moving wall as a row of its own (`work on the moving wall`, exact for the time scheme): the compression does 0.30022 J on the gas against the isentrope's 0.30033 J, and a cooled cylinder shows the work, the heat into its walls and ΔU in every step ([gallery 453](gallery/moving-solids.md#piston-first-law)). Prescribed motion; on ranks and from restart files bitwise as one rank and as the unbroken run ([gallery 307](gallery/moving-solids.md#deforming-mesh-ranks)); mesh-motion solver and valves moved by the fluid follow (MS1, MS2).
- **Motion bundles for engine in-cylinder flow (stage EN0, L55, D404, D405).** `[mesh_motion] bundle` with `[engine] speed`, `start_angle` moves the mesh by the plan of the mesher: a directory with `motion.json` (bodies with crank-slider, harmonic or tabulated laws, four lists of patches, epochs, events, a quality certificate, digests) and one mesh per epoch with a weight per node and body (format `koflcraft.motion-bundle` 0.2 to 0.4; anything else is refused with MOV005 or MOV006). The node positions, the geometry and the swept volumes come from the motion device (one set of kernel bodies for CPU threads, CUDA and HIP; on the CPU the bits of the host's reference geometry on every cell type; not yet run on a GPU); walls of a body move with the velocity of its law. `foehn motion replay` moves a bundle through its cycle without flow and checks it (space conservation law, limits, the mesher's certificate, epoch changes, device against host): all five test bundles of KoflCraft's stage KE0 pass, the certificate numbers agree to 10⁻¹³. `foehn motion example` writes a piston box as a fixture; on it a closed gas volume at compression 10 and 1200 rev/min follows the isentrope to 0.105 % with an error that falls as Δt², and the run agrees with the same motion written as an expression to 10⁻¹⁰ (7·10⁻¹⁵ while the gas moves) ([gallery engine-motion-bundle](gallery/moving-solids.md#engine-motion-bundle)).
- **Hand-over between epoch meshes at an event (stage EN1, L55, D404).** A run on a bundle with several epochs changes its mesh at every event: the transfer file of the bundle (overlap volumes and centroids, `koflcraft.motion-transfer` 0.2, held against both meshes before the run, MOV009) carries every field and the time level before to the new cells, conservative and of second order with a limiter that creates no new extremum; with a variable density per unit mass and by ρT, so the mass and the thermodynamic pressure of a closed volume are the same before and after to round-off. Cells that both meshes share keep their values and their face fluxes; one pressure correction gives every other cell the net outflow its old cells had, so an event between equal meshes changes nothing. `events.csv` and `result.json` hold a row per event, the energy ledger books the kinetic energy an event changes (0.3 to 0.8 % on the example), restart files name their epoch and hold the state of a variable density (a time-dependent run with a variable density can now be restarted), ranks work, and the replay holds the transfer files (check 13). Checked on a uniform stream through two events (uniform to 6·10⁻¹⁴ m/s), on a closed gas volume compressed by ten through five events (mass and p₀ to 2·10⁻¹⁶ per event, p₀ at the top dead centre 0.103 % below the isentrope against 0.105 % on one mesh) and on the mesher's bundles with ten layer events and with a valve in a pipe ([gallery engine-epoch-handover](gallery/moving-solids.md#engine-epoch-handover)). Events that change cell layers only; not handed over and refused before the run (MOV007): field statistics, volume of fluid, two-fluid, chemistry in the cells, fog.
- **Valves that close during a run (stage EN2, L55, D404).** A motion bundle of format 0.4 names the seals of its valves: while a valve is closed the mesh is cut along its seat line, so nothing leaks, and the gas behind it is a region with a mass and a thermodynamic pressure of its own (`p0_<region>` in `history.csv`). A cylinder closed from 200° to 540° keeps its mass to 2·10⁻¹⁶ and follows the isentrope of its volume to 0.028 % up to 15.42 bar; a valve in a channel lets at most 5·10⁻¹⁹ kg/s pass against 7·10⁻⁵ kg/s when open. An opening valve equalises the pressures of its two sides within the event; above `[engine] max_pressure_jump` (0.1) the run stops (MOV016), because a blow-down is a compressible flow (next but one entry). One rank; restart works while a valve is closed; `foehn motion example --valve` writes a chamber or a channel with a plate valve, and the replay checks the regions of every event ([gallery 593](gallery/moving-solids.md#engine-valve-closure)). The mass ledger of a constant density now books the change of the domain volume on every deforming mesh.
- **Engine runs over the crank angle (stage EN3, L55).** `[engine] cycles`, `end_angle`, `step_angle`, `fields_angles` and `fields_angle_interval` say a run in degrees, and every table of the run has the column `crank_angle`. `[engine.cylinder]` gives `engine.csv`: volume, pressure, mass, temperature, kinetic energy, swirl and tumble of the gas in the cylinder. `foehn engine estimate` counts steps, memory and wall time over every epoch mesh and holds the flow through the valves against the low-Mach form (ENG002). `foehn engine report` gives indicated work and mean effective pressure, strokes, trapped mass, polytropic exponents, swirl and tumble per cycle, their statistics with a 95 % confidence interval, the mean cycle, charts, and phase averages of the fields over the cycles. Checked with a solid rotation, a closed revolution (exponent 1.3998 against 1.3998 exact, mass to 4e-16) and five cycles with a closing valve ([gallery 606](gallery/moving-solids.md#engine-crank-angle)).
- **Events of a motion bundle in the all-speed form: layers and blow-down (L55, D404, D407).** `density = "compressible"` runs through the events of a motion bundle. An event keeps mass, momentum and total energy (`total_energy_before`, `total_energy_after` in `events.csv`); the kinetic energy that the averaging takes becomes heat, and with a constant specific heat a uniform pressure stays uniform. No pressure is equalised at an opening valve: a cylinder at 5 bar empties through the opening gap in a supersonic jet, the gas left in it at most 0.32 % off its isentrope, the flow 0.72 to 0.83 of the ideal choked one. A closed cylinder through five changes of its mesh stays within 0.05 % of the isentrope up to 25.43 bar. One ideal gas; species, real gases and the explicit method are refused (MOV007). Ranks and restart work ([gallery 610](gallery/moving-solids.md#engine-blowdown)).
- **Engine flows against measurements (stage EN4, L55).** Two published experiments run on a mesh that changes its layers with the piston, as large-eddy simulations averaged over the cycles. In a square compression machine a flat jet rolls up into one tumbling vortex that breaks down near the top: its centre lies 2 to 23 mm from the measured one in a chamber of 100 mm, 10 mm on average. In a round cylinder with a fixed open valve the measured mean velocity is met to 1.0 mean piston speeds on average, with a jet of 8.7. `foehn motion example --gate` and `--fixed-valve` write the two meshes ([gallery 611](gallery/moving-solids.md#engine-measurements)).
- **Species of gas mixtures (L2, steam furnace stage SF1).** `[species]` with the 53 species of GRI-Mech 3.0: N − 1 mass fractions carried by the flow, the closure species as 1 − Σ, Schmidt or Lewis diffusion, compositions in mole or mass fractions; the density follows the mixture's molar mass on the low-Mach variable density, and c_p, λ, μ are those of the mixture (NASA-7, kinetic theory). The energy equation is conservative in the mixture's sensible enthalpy h_s(T, Y): the h-form correction of D150 with the enthalpy of the diffusing species and the standard heat of reaction (steady runs from `[energy] mixture_enthalpy_start`, default 500; not yet with sprays and phase change); the EDM jet flame closes its first-law balance to 0.2 %, a laminar flame to 10⁻⁵ ([gallery 387e](gallery/energy.md#mixture-enthalpy)). Species and element accounts in the ledger. As in the all-speed form, the energy convects the enthalpy of the composition the species carry through a face, the face density takes its molar mass, and in a time step the species store ρY conservatively (stage AS8c): a hydrogen–air contact carried at 10 m/s keeps its two temperatures and its speed ([gallery 403g](gallery/energy.md#low-mach-contact)). Binary diffusion meets its exact decay, a methane jet in air closes its element accounts to the solver tolerance (gallery [278](gallery/species.md#species-transport)). The species react in the cells with SF2b (below).
- **Gas-phase chemistry (L2, D120, steam furnace stage SF2a).** Reaction mechanisms read from the YAML format of D103 (built in: GRI-Mech 3.0 with 325 reactions, the global methane schemes of Westbrook & Dryer and Jones & Lindstedt): Arrhenius, three-body and Lindemann/Troe fall-off rates, reverse rates from the equilibrium constants, an analytic Jacobian, and the stiff Rosenbrock integrator RODAS3 as a cell-local kernel for CPU and GPU. Chemical equilibrium by Gibbs minimisation; `foehn chemistry reactor` and `foehn chemistry equilibrium`. Methane–air ignites at 3.4 ms from 1400 K and ends 4·10⁻⁵ K from its equilibrium; the adiabatic flame temperature is 2224.9 K (gallery [289](gallery/species.md#gas-chemistry)).
- **Reacting flows in the cells (L2, D120, steam furnace stage SF2b).** `[chemistry]` integrates every cell of a transient laminar flow over each time step with the stiff kernel and feeds the species changes and the heat release back into the flow on the variable density; the same cell body runs on the CPU threads and as a GPU entry (`[run] backend = "cuda"`). A laminar methane–air flame with GRI-Mech 3.0 burns at 0.348 m/s against the measured 0.360 ± 0.017 m/s (gallery [298](gallery/species.md#reacting-flow-cells)).
- **Hydrogen chemistry base (stage H0, D430–D432).** Two built-in mechanisms adapted from the detailed NH₃ model of Lund University (Padhi & Konnov, CC BY 4.0): `konnov-h2` (H₂/O₂ with N₂ and Ar, 11 species, 39 reactions) and `konnov-nh3` (35 species, 346 reactions, 13 pressure-dependent in the PLOG form, now read and integrated with an analytic Jacobian). The species of a reacting flow take the thermo and transport data of their mechanism. `[species] diffusion = "mixture-averaged"`: ρ D_km from the Chapman–Enskog binary coefficients, the ∇ln W̄ term and a correction velocity (explicit, lagged), their enthalpy in the h-form of the energy equation; `soret = true` adds the thermal diffusion of H and H₂. The consumption speed takes off the fuel left in the burnt gas. A stoichiometric hydrogen–air flame burns at 2.093 m/s against the measured 2.11 ± 0.11 m/s (2.098 m/s with half the time step); the lean speeds depend on the step to first order (Lie splitting: 0.452 m/s at φ = 0.5 with 5 µs, 0.475 m/s extrapolated); hydrogen and ammonia–hydrogen reactors end at their Gibbs equilibrium; detailed balance and the Jacobian hold at 1 and 20 atm (gallery [hydrogen-flames-h0](gallery/species.md#hydrogen-flames-h0)).
- **Balanced splitting of transport and chemistry (D438).** `[chemistry] splitting = "balanced"`: the reactor of each cell of a laminar flame carries the transport rate as a constant forcing, and the flow takes the reactor's change less that transport (the idea of balanced splitting, Speth et al. 2013), so a steady flame balances transport and reaction exactly, whatever the time step. Two reactor passes per step (`passes`, default 2): the second carries the transport of the step itself, so a front that moves across the mesh at 0.15 m/s burns within 0.7 % of one that stands (4.2 % with one pass at 40 µs). The forced reactor starts from the unclipped mass fractions; one that ends below zero takes the reactor alone (CHM002 counts them). A planar lean hydrogen flame at φ = 0.4 burns at 0.2043 m/s with 40, 20 and 10 µs steps, where the default Lie splitting (the reactor alone, first order in the step) gives 0.169, 0.187 and 0.196 m/s, and the lean flame at φ = 0.5 burns at 0.4733, 0.4734 and 0.4734 m/s with 20, 10 and 5 µs; CPU threads and laminar flames (gallery [balanced-splitting](gallery/species.md#balanced-splitting)).
- **Laminar hydrogen flames (stage H1, D430).** No new model: a lean hydrogen–air front at φ = 0.4 in two dimensions, seeded with three small waves, breaks into cells by the thermodiffusive instability with `konnov-h2` in every cell, mixture-averaged diffusion with Soret, balanced splitting with 20 µs steps and the strictly bounded limiter of the species (`limiter_epsilon = 0`, which keeps water at zero ahead of the front), between periodic sides: fuel consumption 0.556 m/s over 12 to 40 ms, 2.72 times the planar 0.2043 m/s; front 1.5 to 2.2 times as long as the channel is wide; burnt gas up to 1580 K behind the bulges against the adiabatic 1427 K (gallery [hydrogen-cellular-flame-h1](gallery/species.md#hydrogen-cellular-flame-h1)).
- **Hydrogen flamelet tables (stage H2, D430, D433; SF13 brought forward, D360, D364, D365).** `foehn chemistry flamelet` solves one-dimensional flames (freely propagating, premixed counterflow at a strain rate, counterflow diffusion) with mixture-averaged diffusion and Soret or unity Lewis number by a damped Newton method with grid refinement: the stoichiometric hydrogen–air flame burns at 2.098 m/s (measured 2.11 ± 0.11 m/s). `foehn chemistry table` builds premixed tables (flamelet-generated manifolds over φ, with an optional stretch axis of Karlovitz numbers) and diffusion tables (strain continuation to extinction by bisection), progress variable C = Y_H₂O, beta-PDF integrals over the segregations of Z and C, dense binary storage; a flame of C alone with a premixed table burns within 0.09 % of its flamelet. `[chemistry] interaction = "table"` transports Z and C and reads the temperature (held energy rows, booked in the first law), the species, the density and the source and diffusivity of C from the table, laminar or with RANS (algebraic segregations): the planar lean flame at φ 0.4 burns at −0.6 % of its flamelet in 5 s; the turbulent DLR H3 hydrogen–nitrogen jet flame runs steady with a unity-Lewis table in 5 minutes and carries out the heat its fuel releases (held temperatures 0.9 %). Not yet: unsteady igniting flamelets, a heat-loss axis, the cross-diffusion of H, tables on the GPU and on ranks, a measured comparison of the jet (gallery [hydrogen-flamelet-tables-h2](gallery/species.md#hydrogen-flamelet-tables-h2)).
- **Turbulent hydrogen jet flames with finite-rate chemistry (stage H3, D361, D434).** `[chemistry] interaction = "pasr"`, the partially stirred reactor: each cell reacts in the fraction κ = τ_c/(τ_c + τ_mix) of its mass over τ* = min(τ_c, τ_mix) (or τ_mix, `[chemistry.pasr] residence = "mixing"`), τ_mix = C_mix k/ε, τ_c the slowest active species. `[chemistry.edc] constants = "local"`: the constants of the eddy dissipation concept from the Damköhler and turbulent Reynolds numbers of each cell (Parente et al. 2016). Steady finite-rate runs solve their species before the energy, and the mixture energy carries the enthalpy of the turbulent diffusion of the species (a cold hydrogen jet into hot air stays on its mixing line within 9 K, 40 K off before). The DLR H3 jet flame with four closures on one mesh: axis peaks 1894 K (table), 1957 K (EDC), 1962 K (EDC, local constants) and 1935 K (PaSR with C_mix 0.1; with the default 0.5 the flame goes out), each finite-rate run burning its fuel to within 0.3 % of its heating value and staying below the 2026 K equilibrium. The lifted flame of Cabra et al. in a vitiated coflow (PaSR): the flame base stands at 5.7 jet diameters against the measured about 10. No measured profiles compared yet (terms not stated). Gallery [hydrogen-turbulent-jets-h3](gallery/species.md#hydrogen-turbulent-jets-h3).
- **NO of hydrogen flames by its own transport equation (stage H4, D435).** A table built with `transported_species = ["NO"]` holds the production and the destruction of NO of every flamelet point (the reactions that make and use it at that state, integrated over the PDFs); a flow carries NO with `[chemistry] transported = { NO = "nitric_oxide" }`: the production as it is, the destruction scaled by the ratio of the carried to the table's NO (Ihme & Pitsch 2008), the diffusivity of Z. The mechanism `konnov-nh3` brings the thermal, N₂O and NNH routes. The DLR H3 jet flame keeps its konnov-h2 flame (axis peak 1894 K at x/D 46) and gets an emission index of 0.66 g NO per kg H₂, the carried NO up to 33 ppm at the tip of the flame against 26 ppm read from the table. Not yet: fuel NO of ammonia, the routes told apart, NO after a converged flow (D118), a comparison with measured NO (terms of the DLR data not stated).
- **Turbulent lean premixed hydrogen (stage H5 part 1, D433).** A premixed table with a stretch axis is read at the Karlovitz number of the turbulence of each cell (`[chemistry] karlovitz = "turbulent"`: Ka = Γ_K (ε/k) δ_L/S_L with the efficiency function of the intermittent turbulent net flame stretch model, Meneveau & Poinsot 1991) or at one fixed stretch; `progress_source = "flame-speed"` gives C the source of the turbulent flame speed closure of Zimont, ρ_u S_T |∇c̃| (C_b − C_u), with S_T = A u'^¾ S_L^½ α_u^−¼ l_t^¼, and `laminar_speed = "leading-point"` takes as S_L the fastest stretched flamelet at the cell's mixture (Lipatnikov & Chomiak 2005), the thermodiffusive correction of lean hydrogen. Fields `karlovitz`, `turbulent_flame_speed`, `heat_release_rate`. A plane turbulent slot flame at φ = 0.5 burns at a global 1.30 m/s with the leading-point speed, 1.28 times as fast as with the unstretched speed (√(S_L,max/S_L) = 1.231 in the closure), the global speed within 6 % of the closure's S_T on its mean front. Not yet: the swirl burner with measured fields, a heat-loss axis, the cross-diffusion of H; the table's own source of C does not settle in that flame (gallery [hydrogen-lean-premixed-h5](gallery/species.md#hydrogen-lean-premixed-h5)).
- **Boundary layer flashback (stage H7, D436).** `[output] derived = ["flashback"]` writes on every wall the velocity gradient of the flow at the wall, g_w = |τ_w|/μ, and its margin to the critical gradient of Lewis & von Elbe, g_c = S_L²/(Pe_p α) with Pe_p = 10 (`[output.flashback]` takes g_c, or S_L and the fresh gas diffusivity α); `foehn chemistry flamelet` prints α and g_c of a free flame (lean hydrogen–air at φ = 0.5: S_L = 0.474 m/s, α = 31.9 mm²/s, g_c = 705 1/s). A lean hydrogen flame with chemistry in every cell in a cold 4 mm tube shows that the criterion is not conservative for lean hydrogen: at its critical velocity (0.35 m/s) the flame runs upstream at 0.42 m/s, its edge near the wall burning at 1.5 to 1.8 S_L; it is carried downstream at 1.4 m/s; at 0.7 m/s, twice the criterion's gradient, its front stands still: the resolved critical velocity is about 0.7 m/s (Pe_p ≈ 5 in place of 10). Turbulent flashback needs LES (later). Gallery [hydrogen-flashback-h7](gallery/species.md#hydrogen-flashback-h7).
- **Supersonic hydrogen (stage H6, D437).** No new model: the all-speed solver with k-ω SST, konnov-h2 on the compressible density of the mixture and the partially stirred reactor of stage H3 in every cell run the combustor of Burrows & Kurkov (1973), hydrogen at Mach 1 into vitiated air at Mach 2.44 and 1270 K, against the exit profiles of the NASA NPARC archive: the hot layer at its measured height, its peak total temperature 10 % low (2684 K against 2984 K), the profiles of the hydrogen layer on the measurements, ignition at 7.5 cm against the measured 18 cm. Gallery [hydrogen-supersonic-h6](gallery/species.md#hydrogen-supersonic-h6).
- **A reacting afterburner.** The all-speed solver with k-ω SST, species, the eddy dissipation model and far-field boundaries runs a jet engine's afterburner in one steady run, from the flame at Mach 0.2 through the nozzle to the under-expanded plume in flight: 1973 K at the nozzle exit and 48 % more thrust than unlit at the same air flow, as the square root of the temperatures asks. No measurement of this geometry. Gallery [538](gallery/species.md#reacting-afterburner).
- **Swirl burners as axisymmetric wedges (stage H5 part 2, D469).** The wedge planes carry swirl (the image of the cell turned by the wedge angle, centrifugal and Coriolis terms; verified on rigid rotation, Taylor–Couette flow and a swirling outflow, orders 1.9 to 2.5), `[mesh] wedge` revolves a 2D file mesh. The TU Delft partially premixed swirl burner on pure hydrogen (4TU.ResearchData, CC BY 4.0; φ 0.62, 11.1 kW) runs as a 5° wedge with k-ω SST and the stretched premixed konnov-nh3 table: the first law closes to 1.2 % of the hydrogen's heating value and the exit is at the flamelet temperature; the flame anchors at the tube lip as the OH-PLIF shows, but steady SST opens an inner recirculation the PIV does not have (RMS 63 % of the bulk velocity, shown, not judged), NO 8.9 ppm against the measured 6.28 (adiabatic). Gallery [hydrogen-swirl-burner-h5](gallery/species.md#hydrogen-swirl-burner-h5).
- **Flamelet tables with heat-loss levels, and ammonia (stages F1, F2).** `[table] heat_loss` gives a premixed table a sixth axis, the share η of the sensible enthalpy a state has lost, filled with burner-stabilised flamelets at fractions of ρ_u S_L (`burner_flux_ratios`; past the coolest one the composition freezes and the sources fade to zero at η = 1); `[chemistry] enthalpy_deficit` carries the deficit ψ that the walls of the energy equation take, and each cell reads the table at the level of its ψ (field `heat_loss_level`). The η = 0 level is the table without levels, bit for bit. A lean hydrogen slot flame beside a wall at 350 K: the walls' heat in ψ equals the ledger's conduction to 2e-4, the deficit out matches the walls and inlets within 2.0 %, the burnt gas cools to 395 K at the wall. Ammonia flamelets of konnov-nh3: NH₃–air 7.38 cm/s (measured 6 to 7), 60/40 NH₃–H₂ 28.1 cm/s (measured about 35); the blend's table with NO (31 minutes) and its cooled slot flame (walls' heat to 4e-4, deficit out +3.7 %; NO near the walls falls to the level of the cooled flamelets, shown). Not yet: the flame speed closure ignores the levels, radiation and conjugate interfaces do not feed ψ, non-adiabatic diffusion flamelets. Gallery [flamelet-heat-loss-f1](gallery/species.md#flamelet-heat-loss-f1).
- **Turbulent flames (L2, D349, steam furnace stage SF3).** `[chemistry] interaction = "edc"` burns the fine structures of every cell over their residence time with the stiff kernel (eddy dissipation concept, Magnussen 2005 constants, version 1981 selectable), `"edm"` is the eddy dissipation model with an Arrhenius cap as the fallback; steady and transient RANS, heat release into the energy equation, failed and guarded cells counted (CHM004). A piloted methane jet flame with the inlets of Sandia Flame D runs steady with both (gallery [351](gallery/species.md#turbulent-flames)); the comparison with the measurements is a gap.
- **Solid fuels as an equivalent gas (step 35, BFB-2a, D463, D464).** `foehn fuel surrogate` (tool `fuel.surrogate` for the CLI, Python and MCP) turns a solid fuel into the gas a furnace model burns, with what was measured (`[fuel.measured]`: ultimate analysis, ash, moisture, volatiles, heating value dry or as received) kept apart from what is assumed (`[fuel.assumed]`: the volatile species and the molar ratios beyond four). The split solves the C, H and O balances and the energy balance together (Thunman et al. 2001), so the gas carries exactly the measured heating value; the char is the fixed carbon as carbon, sulphur and chlorine are reported, not carried. The tool gives the range of heating values and CO/CO2 ratios the species can carry and refuses a fuel outside it (FUE001). With `[bed]` it writes the gas at the surface of a bed at its preset temperature as a `mass-flow-inlet` fragment, with the heat the bed must give off. A generic refuse-derived fuel: 16.3115 MJ/kg recovered exactly, elements to 2·10⁻¹⁶ ([gallery fuel-surrogate](gallery/species.md#fuel-surrogate)). One char of pure carbon, no tar; the bed is a balance, not a model.
- **Global mechanisms for fuel gas and their comparison (step 35, BFB-2b, D461).** The refits of Andersen et al. (2009) for diluted, CO2- and H2O-rich gas are built in: `westbrook-dryer-oxy`, `jones-lindstedt-oxy` (its printed hydrogen step sits 12 to 152 times off K_c, so the reverse rate comes from K_c) and `westbrook-dryer-oxy-h2` (one-way steps for the eddy dissipation model). `foehn chemistry compare` (tool `chemistry.compare`) runs mechanisms against a detailed reference over a matrix of 0D reactors (start temperature, oxygen, equivalence ratio, recirculation) and reports the equilibrium temperatures, the CO burnout from its peak and the ignition delays: on the surrogate gas against GRI-Mech 3.0 the equilibrium agrees within 3.7 K up to 5 % O2 and the CO burnout misses the factor-1.5 band for most states with all three schemes (Jones–Lindstedt 3 to 50 times fast, Westbrook–Dryer oxy near the band at φ = 1 and 4 to 6 times slow lean) ([gallery fuel-gas-mechanisms](gallery/species.md#fuel-gas-mechanisms)).
- **Our own fit of the CO burnout to GRI-Mech 3.0 (step 35, BFB-2d, D461).** `fuel-gas-gri-refit`: one-way steps for the eddy dissipation model, the CO oxidation refitted (first order in O2, no H2O order), a fitted water-gas shift pair and steam reforming so rich gas reaches its equilibrium, reverse steps from K_c. The CO burnout holds the factor 1.5 in 55 of 96 lean and stoichiometric states of the matrix (the closest published scheme: 19) and in 25 of 36 hold-out states; in the staged furnace with the EDM it burns the same 6.89 MW (chemistry relaxation 0.05); the misses (lean gas at 2 to 5 % O2, some states at 1100 K) are listed. The fit script `tools/data/fuel_gas_refit.py` refits it for another gas ([gallery fuel-gas-refit](gallery/species.md#fuel-gas-refit)).
- **A staged reacting furnace on the gas of a solid fuel (step 35, BFB-2c).** The generic freeboard of BFB-1 (6 m × 20 m, 2D) burns the bed stream of the surrogate with the eddy dissipation model over `westbrook-dryer-oxy-h2`, secondary and tertiary air at 200 °C, mean age and time above 850 °C carried: 6.89 MW heat release against the 6.87 MW of heating value, first law 0.2 %, exit CO 1.1·10⁻⁴. The eddy dissipation concept and the partially stirred reactor (C_mix 0.1) with finite-rate chemistry give the same exit within 10 K and 10 % CO, while the partially stirred reactor with the default C_mix 0.5 leaves 15 times the CO at the exit (no measurement here to choose C_mix); the eddy dissipation model burns the premixed bed gas at the mixing rate of the assumed bed turbulence instead of its kinetics (a known flaw of the model), which moves 2 to 5 % of the heat release above the secondary air ([gallery furnace-reacting](gallery/species.md#furnace-reacting)). No radiation yet; the bed is preset. Mass-flow inlets now hold their mass flow with the low-Mach variable density (before, the velocity came from the start density: air at 200 °C into a furnace started at 850 °C took 2.4 times its flow; no shipped case was affected).
- **One solid fuel particle on a shared kernel (step 35, BFB-5, D462).** `foehn fuel particle` (tool `fuel.particle` for the CLI, Python and MCP) follows one particle of a solid fuel in a frozen gas: drying (`thermal` at the heat-transfer limit, `kinetic`, `diffusion` from a wet surface), devolatilisation (one step, up to six parallel fractions for a TGA, or two competing routes with their own char yield, Kobayashi et al. 1977), char oxidation with kinetic and film resistances in series and the CO/CO2 ratio of Arthur (1951), gasification by CO2 and H2O, convection and radiation. It runs on the `no_std` kernel `solid_fuel` (fixed-size arrays, no allocation) that the bed model and the fuel parcels are to call. The particle comes from the `[fuel]` of the surrogate, so its volatiles leave as the surrogate gas and it holds exactly the formation enthalpy of the fuel; enthalpies are absolute, so the heats of drying, pyrolysis and the char reactions are booked once. Ten exact single-particle cases hold their bands (inert heating 6·10⁻¹⁰, drying time 3·10⁻¹⁴, isothermal release 3·10⁻⁹, TGA ramp 8·10⁻¹¹, char kinetic limit to round-off, d² law 2.5·10⁻⁵, competing routes 2·10⁻¹⁶); a 1 mm particle of the generic RDF at 850 °C dries in 0.25 s, releases its volatiles by 0.8 s and burns out in 25 s with mass, elements and energy closed to 10⁻¹⁵ ([gallery fuel-particle](gallery/species.md#fuel-particle)). Thermally thin, no Stefan flow, char of pure carbon; the parcels do not call it yet.
- **A reduced fluidized bed at its preset temperature (step 35, Level 3A, BFB-6a, D463).** `foehn fuel bed` (tool `fuel.bed` for the CLI, Python and MCP) holds a 0D well-stirred bed at the temperature the plant measures and solves the share of the volatiles that burns in the bed and its splash zone so that its energy balance closes: fuel and fluidising gas in, gas and ash out, radiation to the freeboard, immersed tubes, walls (`[bed.heat]`). At a fixed temperature the balance is affine in the share, so the solve is exact (closure 4·10⁻¹⁷, the gas at the preset temperature to the last bit); the share is bounded by the oxygen of the fluidising gas, and a bed that cannot hold its temperature is reported too hot or oxygen-limited with the heat it has too much or lacks (FUE004). `[bed]` in a steady flow case couples it to the freeboard: every N iterations the bed reads the emission and the absorbed radiation the Monte Carlo radiation computes on its boundary and puts its gas composition on the bed inlet until the bed is in balance with the freeboard within a tolerance of the fuel heat input; the bed books its own ledger account whose radiation row pairs with the freeboard's. The generic staged furnace on the bed settles at 0.246 of the volatiles burnt in the bed (the 0.25 assumed before), coupling residual 4·10⁻⁵, the radiation pair to 2·10⁻¹¹ W ([gallery 406o](gallery/species.md#bed-reduced)). Preset temperature only (the computed bed temperature is next), one well-stirred zone without elutriation, steady, one rank.
- **Generic conservative volume sources (step 35, BFB-4a).** `[[sources]]` puts mass with its temperature, composition, velocity and scalars, heat (`power`, `conductance` to an `ambient` temperature, implicit) and momentum (`force`, a linear `drag`, implicit) into a `zone` or a `box` of cells, weighted by a `profile`; mass taken out leaves at the state of its cells. Mass put in brings its sensible enthalpy h_s(T, Y); its chemical enthalpy is reported apart. Every part is a `volume sources` row of the mass, kinetic, thermal, species and element accounts and of the first law, and `result.json` → `sources` reports each source. A mixture duct mixes its species and tracer to 10⁻⁹ with ledgers to 2·10⁻¹¹; a plug flow takes the momentum of a jet, a fan and a screen within 4·10⁻⁵; the staged furnace of BFB-2c releases its fuel gas over the splash zone ([gallery 406h](gallery/energy.md#volume-sources)). `[boundary.<name>.species] convective_only` stops the turbulent back-diffusion of species through an inlet (the Danckwerts inlet), and the species ledger now books the turbulent diffusion across the boundaries (it took the molecular diffusivity alone before). Not with ranks, regions, VOF, two-fluid, the all-speed form, the coupled algorithm or a moving mesh (SRC003).
- **Water and steam (D102, steam furnace stage SF7a).** The materials `water-if97` and `steam` take their states from IAPWS-IF97 (regions 1 to 5 and the saturation line) with the IAPWS viscosity, conductivity and surface tension at the operating pressure, for the energy equation and the variable density; `foehn steam` gives any state from (p, T), (p, h), (p, s) or a quality, and the same kernel runs as a GPU entry. The IF97 verification tables are met to the last printed digit, and a heated steam duct meets its exact energy balance (gallery [277](gallery/properties.md#steam-if97)).
- **Water and steam circuits (L3, steam furnace stage SF7b).** One-dimensional tube circuits of a boiler on the IAPWS-IF97 states: tubes, headers, pressure nodes and steam drums, solved together by a Newton method, so that the natural circulation of a drum loop follows from gravity against the losses. Two-phase friction by Friedel or the homogeneous model, void by drift flux (Rouhani–Axelsson), wall temperatures by Gnielinski, Chen or Gungor–Winterton, subcooled boiling from the Saha–Zuber point with the Levy profile, the critical heat flux margin by Bowring or a look-up table, run as the tool `circuits.run`. Checked by the exact split of laminar parallel tubes, the heat and momentum balances of a riser and the closed mass, energy and pressure balances of a drum loop ([gallery 312](gallery/circuits.md#water-steam-circuits)). The coupling to the 3D furnace walls follows below (SF7c).
- **Circuits behind the walls (steam furnace stage SF7c, D350).** `[circuits]` puts a circuit behind the wall boundaries of a steady flow with the energy equation. Each `[[circuits.walls]]` entry maps the faces of one wall to the segments of one tube by their position along the tube axis. The water side enters the 3D energy matrix as a Robin condition per face, U (T_water − T_b), with U the series of `wall_resistance`, `fouling` and the inner heat transfer coefficient of the segment. U and T_water are linear along the tube between the segment midpoints. Every `every` outer iterations the face heats are summed per segment (exact sums) and the circuit is solved again from its last solution. The run converges when the flow and the coupling residual Σ|Q_3D − Q_circuit|/Σ|Q_3D| both meet their tolerances. The ledger books the circuit's thermal account and its exchange pair with the wall conduction. Checked by a slab on a water tube against an independent march of the heat balance (outlet within 1.2·10⁻⁴ K), the same slab on a boiling tube, and a convective evaporator pass whose two walls share one drum loop ([gallery 356](gallery/circuits.md#circuit-walls)). Steady runs on one rank (CPU, GPU); transient circuits are SF18.
- **Internal flows (D45).** Turbulent pipe flow against DNS, the
  asymmetric plane diffuser of Buice & Eaton, the U-bend of Monson et al.
  and a laminar T-junction mixing a passive scalar on polyhedra, each with
  a grid convergence study (GCI) on three meshes and, for the diffuser and
  the U-bend, also with sharp edges (gallery
  [193](gallery/turbulence.md#pipe-turbulent), [196](gallery/flow.md#tjunction-mixing),
  [199](gallery/turbulence.md#diffuser), [204](gallery/turbulence.md#ubend)).
- **Thermal radiation (R1a).** Monte Carlo transport of energy bundles
  through grey absorbing-emitting gas on a prescribed temperature field,
  with grey diffuse walls, symmetry planes and openings: emission from
  scrambled Sobol points, the exact path length in every cell, integer
  tallies with an energy account that closes exactly, bitwise the same on
  any number of threads and ranks; the bundle transport also runs on
  NVIDIA GPUs, on a Tesla T4 with the bits of the CPU and 5 to 15 times
  faster than two CPU threads. Checked against six exact cases (slab, enclosure, parallel
  plates, cube of grey gas) and shown on a box furnace with cooled tubes
  ([gallery 259](gallery/radiation.md#furnace)), where chosen bundles
  of the call are traced and drawn over the net flux into the walls
  ([gallery 281](gallery/radiation.md#furnace-paths)).
- **Radiation across gas gaps in conjugate cases (R1b).** `[radiation]`
  makes any set of gas regions radiate. Their faces to the solids (and to
  fluids that do not radiate) are grey diffuse walls at the face
  temperature with the material's `emissivity`, and the gas is transparent
  or absorbs with `absorption_coefficient`. Symmetry and wedge planes are
  mirrors, and bundles wrap through periodic pairs. The net powers enter
  the energy equation as linearised sources every few iterations, from a
  running mean that damps the statistical noise; the ledger books them.
  Radiation across the air gap of two concentric pipes gives 44.233 W/m
  against the exact 44.226 W/m, and a grey gas slab reaches radiative
  equilibrium with the exact flux to 0.3 %
  ([gallery 380](gallery/radiation.md#radiation-gaps)).
- **Radiation without solid regions (BFB-3a, D460).** `[radiation]` runs
  on the flow's own mesh when the case has no solid region: a furnace or
  flue-gas pass needs no artificial solids. Every wall that bounds the gas
  takes its `emissivity.<boundary>`, and its net radiative flux joins the
  wall's own thermal condition, linearised about the wall temperature of
  the last call and implicit in the wall temperature: a fixed temperature
  takes it out of the domain, an adiabatic or flux wall heats up until its
  surface balances, a convection condition or a circuit passes its share
  to the outside (a contact resistance in front of a convection condition
  is part of its h). Exact slabs without solids, a convection wall and a
  flux wall against their surface balance; the flue-gas pass of 384a with
  its steel wall as a condition against the steel as cells
  ([gallery 406r](gallery/radiation.md#radiation-single-fluid)). One rank;
  no moving mesh or second phase with it.
- **WSGG of the local composition (BFB-3c).** `[radiation.gas]
  composition = "local"` takes the H₂O and CO₂ of every radiating cell from
  the species fields: κ_j and a_j from each cell's own molar ratio (the
  Bordbar 2014 form), held in the range of the set and counted in
  `result.json`; a cell without them is transparent. `uniform` stays the
  default, bit for bit. A layered slab matches the exact sum of grey gases
  to 1 % ([gallery 406s](gallery/radiation.md#radiation-local-wsgg)).
- **A reacting furnace with radiation (BFB-3).** The staged furnace of
  BFB-2c with local-composition WSGG and membrane walls of emissivity 0.8:
  the exit gas 439 K cooler than without radiation, 41 % of the heat
  release into the walls, 95 % of it by radiation. `[radiation] conserve =
  true` scales the mean absorbed powers before every energy solve so that
  the gas, walls and openings take what the gas emits, also while the
  temperatures swing (0.18 % averaged over the run against 0.9 % without).
  `radiation_walls.csv` gives the absorbed, emitted and net radiation of
  every wall face; `result.json` → `radiation.rest_mean` the radiation row
  of the ledger averaged over the solves
  ([gallery 406t](gallery/species.md#furnace-radiation)).
- **Cost control of coupled radiation (RA1).** `[radiation] error` sets
  the bundles of each call from a target statistical error of the running
  mean, and `max_interval` calls the radiation only when the emission has
  moved by more than that error since the last call (the source frozen
  and linearised in between). Inlets and outlets can look into black
  surroundings at a temperature (`surroundings.<boundary>`), and the ledger
  books what radiation takes out through each opening and fixed-temperature
  wall as a boundary row. A slab with conduction and radiation matches our
  own exact solution to 0.15 % with 17 calls; a honeycomb store channel
  charged with hot air for 20 minutes spends 2.8 % of its run time on
  radiation ([gallery 384](gallery/radiation.md#radiation-honeycomb)).
- **Weighted sum of grey gases (RA2, R1f).** `[radiation.gas] model =
  "wsgg"` lets a radiating gas of H₂O and CO₂ (`x_h2o`, `x_co2`,
  `pressure`) radiate as four grey gases and a window: the published set
  of Bordbar, Węcel & Hyppänen (2014, `coefficients = "bordbar2014"`, the
  default; molar ratios 0.01 to 4, 300 to 2400 K, 1 atm), the
  pressure-dependent sets of Bordbar et al. (2021, `bordbar2021`, ten
  pressures from 0.1 to 80 atm, up to 3000 K), the sets of Ehlmé et al.
  (2025, `ehlme2025` up to 5000 K, `ehlme2025_h2o` and `ehlme2025_co2` for
  one gas alone), or an own table (`coefficients = "table"`, `k`, `b`). Each grey gas is one Monte Carlo
  call with its share of the bundles; the set, its paper and the κ_j go
  into the run record. An isothermal slab matches the exact sum of grey
  gases to 4·10⁻⁵; in a flue-gas pass of a boiler the gas radiation
  carries most of the heat into the wall
  ([gallery 384a](gallery/radiation.md#radiation-wsgg)).
- **Line-by-line reference of gas radiation (RA3, part 1).** The tool
  `radiation.lbl` sums the absorption coefficient of every line of a
  HITRAN or HITEMP list (or an open synthetic list) with Voigt profiles on
  a fine wavenumber grid, at any number of gas states, and solves the exact
  line-by-line slab between black walls and spectral Monte Carlo in slabs
  and boxes of cells (one wavenumber per bundle, grey and mirror walls).
  It is the reference of the band models (WSGG, FSCK, SLW) and the source
  of our own tables; the databases stay out of the repository. Checked
  against the Elsasser band, the Ladenburg–Reiche equivalent width, the
  grey slab and cube, and the exact slab
  ([gallery 383](gallery/radiation.md#line-by-line)).
- **k-distributions, FSCK slab and own WSGG fit (RA3, part 2).** From the
  line-by-line spectra `radiation.lbl` writes k-distribution tables
  k(T_p, φ; g) on a two-panel Gauss–Legendre g quadrature, solves the
  slab with the full-spectrum correlated-k method (stretching factors of a
  reference state) against the exact slab, and fits our own WSGG
  coefficients (grey gases k_j, polynomial weights a_j(T)) to the
  line-by-line total emissivities ([gallery 385](gallery/radiation.md#fsck-wsgg)).
- **SLW model and ALBDF tables (RA4 groundwork).** From the same spectra
  `radiation.lbl` writes the absorption-line blackbody distribution
  function F(C; φ, T_b) of every state (the SLW tables) and solves the
  slab with the rank-correlated SLW model against the exact slab, with a
  sweep over the number of grey gases: it converges to line by line in
  isothermal slabs and to the FSCK answer in non-isothermal ones
  ([gallery 386](gallery/radiation.md#slw-albdf)).
- **FSCK and SLW look-up tables (RA4, part 1).** `radiation.lbl` builds
  FSCK and SLW tables from the line-by-line spectra over a grid of gas
  temperatures and mole fractions: the k-distribution at the reference
  temperature, the stretching factors of the reference spectrum and the
  band fraction, as JSON (`foehncraft-kdist-table-1`). The look-up
  interpolates linearly in the mole fractions and log-linearly in the
  temperature, and counts clamped states; in the slab the tables add
  0.2 % to the error of the direct models
  ([gallery 387](gallery/radiation.md#kdist-tables)).
- **FSCK and SLW tables in coupled radiation (RA4, part 2).**
  `[radiation.gas] model = "fsck"` or `"slw"` with `table` lets the gas of
  a conjugate case radiate by a look-up table of `radiation.lbl`: one grey
  Monte Carlo call per g point, κⱼ of every cell looked up at its
  temperature and mole fractions, cells and walls emitting the shares
  w·a·f of σT⁴, the rest of a wall's emission in a transparent window gas.
  The table's model, file, provenance and clamped look-ups go into the run
  record; tables of one grey gas give the grey result to 1 %, and in a
  flue-gas duct of synthetic gas FSCK and SLW agree within 0.2 % on the
  heat into the walls, where a grey gas of the Planck mean gives 7.5 % more
  ([gallery 387a](gallery/radiation.md#kdist-flow)). With tables of real
  H₂O/CO₂ built from HITEMP (in the repository, `hitemp_fsck.json` and
  `hitemp_slw.json`; the line lists stay outside) FSCK and SLW agree within
  0.4 % and WSGG of Bordbar 2014 lands 2 % above them
  ([gallery 387f](gallery/radiation.md#kdist-hitemp)). One k-distribution
  over the whole spectrum loses 6 to 11 % of the wall flux where a hot core
  radiates through thick cold layers; FSCK with spectral groups (`groups`
  in `[lbl.slab] fsck` and `[[lbl.table]]`, Zhang & Modest 2003) brings a
  slab of real H₂O/CO₂ within 1 and 2 % of the exact line-by-line solution
  with the same 32 grey gases, and the flow reads such a table like any
  other ([gallery 393c](gallery/radiation.md#kdist-multigroup)); the controller of
  the radiation calls sums the change of the emission with its sign over
  blocks of neighbouring cells, so a thick gas settles like a thin one.
- **Benchmark enclosures of the gas models (RA4).** `radiation.enclosure`
  solves a 2D or 3D box with prescribed temperature and H₂O/CO₂ fields
  with several gas models side by side, by Monte Carlo and, between black
  walls, along rays without noise. On the eight published enclosures of
  Goutière et al. (2000) and Coelho (2002) FSCK and SLW give the wall flux
  within about 5 % of the narrow-band results, multi-group FSCK within 2.5 % in
  the long flame, and the WSGG sets are 7 to 23 % high in the flames
  ([gallery 525](gallery/radiation.md#gas-benchmarks)).
- **Scattering particles in the Monte Carlo radiation (fog track C9,
  D497).** A cloud of particles (absorption, scattering coefficient and
  asymmetry factor per cell) adds its absorption to every grey gas and
  scatters the bundles: each bundle carries the optical depth to its next
  scattering event, the cells use it up at the scattering coefficient,
  and the event turns the bundle by the Henyey-Greenstein phase function
  inside the cell, with its weight kept, so the energy account still
  closes exactly. Checked against the exact solution of a plane slab with
  isotropic scattering between black walls (seven cases, optical
  thickness up to 4, within three standard deviations), bitwise the same
  on 1 to 4 ranks, bitwise the old call without particles; on a device the
  bits of the CPU threads (GPU plan G5). The fog droplets of `[fog.optics]`
  are its first user
  ([gallery 407z](gallery/fog.md#fog-optics)).
- **Residual stress of a part that freezes (step 41, R1, D549).**
  `[solidification]` of a structural case marches through the temperatures
  of a transient flow run: a point starts without stress when it falls
  through the solidus, shrinks, and yields after von Mises with E(T) and
  σ_y(T); Newton's method with the exact tangent, factorised or by conjugate
  gradients for large parts. The solidifying slab of Weiner & Boley (1963)
  within 0.13 % of its yield stress on 40 elements; a cast stress lattice
  ends with its thick bar in tension
  ([gallery 515](gallery/structure.md#residual-stress), recipe 515).
- **Coil springs from their wire (relief valve stage RV9).** `helix` winds a
  beam line into a cylindrical or conical coil, and `structure.coilcurve`
  presses it between two plates: coils land one after another, and the
  spring stiffens by itself. It writes the force curve, the spring as a table
  for a body or a flow case, and the shape of the wire at every deflection
  ([gallery 532](gallery/structure.md#coil-spring)). Small rotations; no
  contact between coils.
- **Structures (MS5, parts 1 to 4).** A small linear structural finite element
  solver for reed valves and other parts the flow moves (L53):
  Euler–Bernoulli and Timoshenko beams, MITC4 and MITC3+ shells (plates
  clamped along an edge, pressures), quadratic solids (ten-node
  tetrahedra and twenty-node hexahedra from a second-order Gmsh file or a
  generated block, with the von Mises stress), unilateral contact with
  rigid seats and stops, responses in time (generalised-α,
  mode superposition, Rayleigh damping, Craig–Bampton reduction), thermal
  strain loads from temperatures, given or mapped from the solid region
  of a flow case, supports, springs, point masses,
  clamp springs per length of the clamp line (D290) and their fit to a
  measured natural frequency, static deflection and modes by shift-invert
  Lanczos with a Sturm check that no mode was missed, run as the tools
  `structure.run` and `structure.fitclamp`. Checked against cantilever
  deflections and frequencies, the pinned Timoshenko beam and the
  frequency equation of a beam on a rotational clamp spring
  ([gallery 295](gallery/structure.md#reed-beam)), the shells by the
  MacNeal–Harder patch tests, the Navier plate, Leissa's plate modes and
  the Scordelis–Lo roof ([gallery 297](gallery/structure.md#reed-plate)).
  The dynamics are checked against the damped oscillator and the thermal
  loads against free thermal expansion and bending
  ([gallery 299](gallery/structure.md#reed-dynamics)), the solids by
  the patch test, a cantilever against beam theory and Lamé's thick
  cylinder ([gallery 300](gallery/structure.md#reed-stop)), the
  contact by the propped cantilever and a mass bouncing on a stop
  ([gallery 302](gallery/structure.md#reed-valve-contact)), the
  temperature mapping by linear fields mapped exactly and a free body
  that stays stress-free ([gallery 308](gallery/structure.md#heat-sink-hot)).
- **An elastic structure moved by the flow (L53, stage MS6, D289 to
- **Continuous casting (step 41, D598, stage M5).** `[energy.melting] strand_velocity`: the solid of a melting metal is drawn away at a given speed through a mesh that stands still, and the melt feeds it. Exact: a front that stands still in the moving metal, 0.2 mm off on 400 cells. Measured: the pool of a 510 mm aluminium sheet ingot, 438 and 598 mm deep at 60 and 80 mm/min (measured 480 and 580), 353 at 50 (425, outside the band of 15 %). Cases `strand_front_exact.toml`, `dc_cast_ingot.toml`; check `python3 tools/check/continuous_casting.py`. [Gallery 598](gallery/melting.md#continuous-casting), [recipe 598](recipes/melting.md#continuous-casting).
- **Stress of a casting (step 41, D605, stage R3).** `[solidification.strand]` lets a slice travel through the steady result of a continuous casting; `[materials.x.ludwik]` (hardening and rate in one law) and `[materials.x.creep]` (Norton, Garofalo) give the hot metal its flow. A billet of AA6063 has the stress that neutrons measured within 14 to 24 MPa, the faces of a sheet ingot come in by 17.1 and 22.7 mm (measured 19.2 and 23.5 mm). Cases `dc_cast_billet.toml`, `structure/billet_residual_stress.toml`, `structure/ingot_pull_in.toml`; check `python3 tools/check/casting_stress.py`. [Gallery 605](gallery/melting.md#casting-stress), [recipe 605](recipes/melting.md#casting-stress).
  D291).** `[[structures]]` in a flow case names a structural case file and
  the walls that are its surface; `[mesh_motion] structure` lets it move the
  mesh. Each time step is repeated from the same start until flow and
  structure agree, by the interface quasi-Newton method (`iqn-ils`), Aitken
  or a constant factor, so a liquid that outweighs the structure is stable.
  The forces go to the structure by the transpose of the map that moves the
  walls, so no work is lost. The mesh follows by a Laplace equation that is
  stiffer near the structure and even across a gap, by a distance blend or by inverse distance
  weighting. Seat and stop contacts, solved together with the added mass that
  the passes have shown; `structure_<name>.csv` with the energy book, bitwise
  restart. Checked against the exact motion of an elastic
  bottom under a liquid with 29 times its mass and against FSI1 of Turek and
  Hron; shown on a reed valve in water, which is not validated against a
  measurement ([gallery 529](gallery/moving-solids.md#structure-coupling)).
  One structure, small rotations, constant density, one rank.
- **Liquids as particles, without a mesh (L56, step 40, stages S1
  to S5, S7 and S8).**
  Smoothed particle hydrodynamics for liquids that splash, break up and
  meet moving parts, in 2D and 3D: weakly compressible, with a Riemann or a
  density-diffusion stabilisation, particle shifting, a free surface, slip
  and no-slip walls from boxes, spheres, cylinders and STL files that
  stand, slide or turn, with the force and torque on each; the particles
  start on a lattice or are packed onto the shapes. Run as `sph.run` and
  `sph.fill` on the CPU threads, with the same bits for any number of them,
  or on an NVIDIA or AMD GPU (`run.backend`), where all particles stay in
  the GPU memory for the whole run, with the flow of the CPU solver
  (checked on a Tesla T4: 25 million particle steps per second).
  Checked against water at rest, the collapsing column of Martin & Moyce
  and rotating cylinders
  ([gallery 471](gallery/particles.md#sph-splashing)), whose torque the
  viscous stress from corrected gradients meets within 2 %. A run goes on
  from its restart file with the same bits. Fine particles lie where `[[refine]]` asks for
  them, at a wall in motion or in a shape: particles split and merge on the
  way in and out, with the exact mass and momentum
  ([gallery 497](gallery/particles.md#sph-fine-zones)). For walls with
  boundary layers thinner than a particle there is a wall function, and the
  σ model for the eddies smaller than the particles: a gear in an oil bath,
  whose torque is still far below the measured one
  ([gallery 499a](gallery/particles.md#sph-gear)). On walls that turn and
  under liquids that turn the wall function takes the stress of the turning
  layer, laminar or turbulent: a disc in a closed housing lies 4 and 8 %
  below the measured torques at Re = 10⁶ and 10⁵, laminar discs within 2 %
  of the exact solutions, with four particles across the gap
  ([gallery 521](gallery/particles.md#sph-disc)). A second measured gear
  rig, with one wheel and with a pair of meshing gears as two turning walls,
  has its cases and its check command; its torque is not met, too high by
  0.08 to 0.41 N m where 0.1 is allowed, so the losses of gears are not to be
  taken from the particles
  ([gallery 553](gallery/particles.md#sph-gear-second-rig)).
  A case can name further fluids (`[fluids.<name>]`), air among them:
  every particle carries its fluid, and two fluids meet with the pressure
  and the velocity that their densities weigh. Water under air or oil stays
  at rest within 1 % of the hydrostatic pressure and sloshes under air
  within 1.4 % of the period of the linear theory; the gear in oil with air
  around it has 12 % more torque over its second turn than with the oil
  alone. A gas has to lie on top of the liquid, air that a body squeezes
  against the liquid gets fast enough to stop a run, and a second fluid of
  similar weight costs the waves height unless the container is full and
  takes a reference density
  ([gallery 556](gallery/particles.md#sph-two-fluids)).
  A liquid has a surface tension (`fluid.surface_tension`), as the pressure
  of the tension times the curvature on its free surface, and a wall a
  contact angle with an advancing and a receding one (`contact_angle`,
  `contact_hysteresis`). A drop of water of 1 mm has the pressure γ/R
  within 1 % and swings within 0.8 % of the period of Rayleigh with 40
  particles over its radius (4 % with 20; a ball in 3D 6 % with 10 and
  2.5 % with 32); drops set down on walls of 60°, 90° and 120° come to rest
  within 3° of the angle, in 2D and 3D. This is the surface tension of one
  liquid with a free surface, not inside a finite-volume flow; a free drop in
  no gravity wanders slowly, a drop on a wall needs a liquid more viscous
  than water at this size of the particles, and a meniscus in a tube is not
  formed ([gallery 571](gallery/particles.md#sph-surface-tension)). With a
  gas as particles (`[fluids]`) the surface tension is a stress between the
  particles that keeps the momentum: a drop in air has the pressure of its
  surface tension within 6 % and swings within 1.5 % of the exact period, drops
  at walls of 45° to 120° and a meniscus at 60° to 120° come within 10° of the
  contact angle
  (2D, water and air; above 120° they come out too wetting;
  [gallery 596](gallery/particles.md#sph-gas-surface)).
  A run says where its time went: the seconds of its passes are in the
  summary (`summary.passes` of `result.json`) and `sph.run` prints their
  shares. With particles of several sizes the search for the neighbour
  lists looks only into the bins that a particle can reach, and the loads
  on the walls come with the forces: the gear with 1 mm at the teeth runs
  1.35 times as fast on the CPU threads as before, with the same numbers
  bit by bit ([gallery 576](gallery/particles.md#sph-speed)).
  A container full of fluids takes a reference density
  (`reference_density`): the pressure of the particles counts from the
  weight of the lightest fluid, the walls and the particle files still get
  the whole weight and pressure, and a start without rows
  (`start = "shaken"`) spares the first shear. Water that sloshes under a
  gas a fifth as heavy keeps 88 % of its wave height over a period, where
  it kept 72 %; the wave still loses 4 % in every half period
  ([gallery 580](gallery/particles.md#sph-reference-density)).
  A run says what its walls feel: `sph_loads.csv` gives the load of every
  wall as push, suction, friction and surface tension for the faces that
  lead, trail and slide and for named parts (`[[wall.part]]`), with the
  wetted share; `sph_gaps.csv` counts the empty spaces that are open to the
  air or closed off; `sph_budget.csv` is the angular momentum budget of the
  liquid. None of them changes a bit of the run, and `[sph.rules]` switches
  the rules for fast walls and gaps for a study. With the default forms the
  liquid does not keep its angular momentum exactly (1.15 % of the torque
  between rotating cylinders)
  ([gallery 671](gallery/particles.md#sph-wall-loads)).
  Nozzles pour a liquid (`[[nozzle]]`): round or a slot, single or in a row,
  a ring or a grid, with a flow over time and moving on a path. The mass
  poured is exact to a layer of particles, and a falling jet has the speed
  of free fall within 3 % from three diameters below the opening on
  ([gallery 666](gallery/particles.md#sph-nozzles),
  [step 42](requirements/step42-pouring.md)).
  Thick liquids take the flow laws of the finite volumes
  (`[fluid.rheology]`): power law, Cross, Carreau-Yasuda, and
  Herschel-Bulkley with a yield stress, as pastes have. An implicit viscous
  step keeps the time step free of the viscosity
  ([gallery 672](gallery/particles.md#sph-flow-laws)); on the CPU.
  With `[wall.slip]` a thick liquid slides along a wall against a friction
  (τ = β s), also on walls that move or turn; the speed along the wall, the
  friction and its heat are in the results
  ([gallery 687](gallery/particles.md#sph-wall-slip)); on the CPU.
  A pour file (`pour-0.1`) says once what is poured, out of which nozzles and
  onto which surface; `pour.run` runs it with particles, as a volume of
  fluid, or with both, and measures them in the same way
  ([gallery 670](gallery/particles.md#pour-both-solvers)).
  With `[energy]` every particle has a temperature: heat is conducted between
  the particles, comes through walls (temperature, heat flux, or heat
  transfer coefficient) and the free surface (air and heat radiation), and
  from the friction; a flow law follows it, so honey stiffens on a cold
  plate ([gallery 674](gallery/particles.md#sph-temperature)); on the CPU,
  with constant density.
  Inside a volume-of-fluid case, `[sph]` makes the liquid of a box, or all of
  it, particles: the finite volumes carry the air, which the particles push
  and which presses on them, and the liquid around the box; liquid crosses
  the sides of the box both ways and keeps its volume
  ([gallery 499b](gallery/particles.md#sph-in-a-flow)). This coupling runs
  on the CPU, on one rank, without restart; an open side in water at rest
  stirs it slowly ([step 40](requirements/step40-sph.md)).
- **Bodies moved by forces, with a spring library (L52, MS2 core, relief
  valve stage RV1, D288).** A rigid body with one degree of freedom, a
  plate that lifts along an axis or a flap that turns about a hinge,
  between a seat and a stop: impacts with restitution coefficients, a
  latch that holds it open, gravity, and a spring law built in the case
  file from named elements (linear with preload or lengths and block
  length, progressive, an analytic conical spring whose coils close one
  after another, measured tables with monotone cubic interpolation,
  expressions of lift, velocity and time, viscous dampers, Coulomb
  friction that sticks), combined in series and in parallel to any depth.
  Runge–Kutta sub-steps with every event (impact, lift-off, stick, slip)
  located inside its sub-step, a work ledger that closes the kinetic
  energy, CSV histories, bitwise restart; run without flow by the tools
  `body.run` and `body.springcurve` (`foehn body run`, `foehn body
  spring-curve`). Checked against the free and damped oscillator, the
  pop-off at the preload under a pressure ramp (to 10⁻¹² s), impacts,
  Coulomb stick-slip and the closed forms of conical springs
  ([gallery 417](gallery/moving-solids.md#relief-valve-body)).
- **A body moved by the flow (L52, relief valve stage RV2, MS1 and MS3 in
  part, D286 to D288).** The same body in a flow case: `[[bodies]]
  boundary` names its wall, `[mesh_motion] body` lets it move the mesh.
  The pressure and shear of the gas on its faces drive it (explicit
  coupling: the force of the step before; a body lighter than the fluid it
  moves is refused, MOV010, and warned about below three times it,
  MOV011). The mesh follows by morphing with a rigid zone: weights of the
  Laplace equation on the mesh edges (`harmonic`), a distance blend or
  inverse distance weighting, or by columns of cells along the axis for long
  lifts off a flat seat (`column`, stage RV8), computed once; the nodes of walls and
  outlets hold still, those of symmetry planes slide; the first three compared
  on the blowdown mesh. `[[mesh_motion.seal]]` makes interior faces walls
  while the body sits on its seat (no flux, the cells across left out of
  each other's least-squares and Gauss gradients), opened by the lift-off. `body_<name>.csv`, the
  body's summary in `result.json`, events in the log, bitwise restart with
  the body's state; one body that translates, one rank, on the CPU or a
  GPU (stage RV2g, hybrid: the body, the morphing and the geometry on the
  host, the flow on the device;
  [gallery 430](gallery/moving-solids.md#relief-valve-gpu)). The
  cold blowdown of a box through a relief plate is checked against an own
  0D model ([gallery 419](gallery/moving-solids.md#relief-valve-flow)); a
  demonstration, not validated against measurements.
- **A real mass-spring-damper and a vented hydrogen deflagration
  (relief valve stages RV4 and RV5).** A spring element takes its own
  mass; the body moves with its mass plus the moving share of its
  springs (1/3 by Rayleigh, a conical spring's share from its coils) and
  carries half their weight. `[chemistry] interaction = "flame-speed"`
  burns a premixed hydrogen mixture on cells far coarser than its flame:
  the one step H2 + ½ O2 → H2O at the rate ρ_u S |∇c| (Y_F,u − Y_F,b) of
  the burning speed S of the fresh gas (heated and compressed by the
  pressure rise, with the leading-point factor of lean hydrogen and a
  Darrieus–Landau wrinkling that grows with the flame, or Zimont's
  turbulent speed). A closed box ends at the exact adiabatic isochoric
  complete combustion pressure; a 2D 20 ft container section vents its
  deflagration through a spring relief plate in the roof
  ([gallery 421](gallery/moving-solids.md#relief-valve-deflagration)); a
  demonstration, not validated.
- **Detonations and blast waves on an explicit path (relief valve stage
  RV6, D560, D561).** `[compressible] method = "explicit"` solves the Euler
  equations of a mixture by a Godunov scheme (HLLC, HLL at strong shocks,
  limited linear reconstruction, two-stage Runge–Kutta) beside the
  all-speed form, on the same case file, with a body that moves the mesh,
  its seal, probes, bitwise restart and thread counts; about a microsecond
  per cell and step, mass and energy closed to round-off.
  `[chemistry.detonation]` ignites shocked hydrogen-air after the induction
  time of a detailed mechanism (a shipped table) and burns it to
  equilibrium: a detonation runs within 0.4 % of the exact
  Chapman–Jouguet speed of its gas on cells of millimetres to centimetres.
  No friction, heat conduction, turbulence, gravity, GPU or ranks. The
  container with the relief plate detonates before the plate has opened
  ([gallery 530](gallery/moving-solids.md#relief-valve-detonation)); between
  stacks of cargo a flame turns into a detonation by itself (RV7,
  [gallery 531](gallery/moving-solids.md#relief-valve-flame-to-detonation)),
  also in 3D under a square plate on four conical coil springs drawn from
  their beam computation (RV8,
  [gallery 533](gallery/moving-solids.md#relief-valve-3d)).
  Demonstrations, not validated.
- **The relief valve on a block grid (relief valve block-mesh stages BV2
  and BV3).** `[mesh.block]` builds the block grid of KoflCraft's shared
  crate `block-smoother` (a container section with a relief plate on a
  roof vent, graded conforming cells of 0.5 mm at the four gap corners);
  `[mesh_motion] grid = "block"` keeps its one topology for the whole
  run, without remeshing: the transfinite interpolation every step, the
  variational smoother (Garanzha et al. 2021) every `smooth_lift` of lift
  or when a corner gets poor, the roof top, vent sides and plate
  underside sliding with their physical wall velocity; bitwise restart
  with the smoothed grid. A cold blowdown and the hydrogen container run
  on it ([gallery 424](gallery/moving-solids.md#relief-valve-block-mesh));
  one rank, this one topology; on a GPU the smoother stays on the host
  (stage RV2g).
- **Rotating machinery.** The moving reference frame (steady and transient
  frozen rotor), the sliding mesh by conformal stepping and by imprinting
  the interface in every step, several rotors at their own speeds,
  turbulence on all of them; torque per wall and rotor, shaft power in the
  energy balance, head and hydraulic efficiency; relative and frame
  velocities, flow angles and rothalpy as output.
- **Boundary conditions.** Velocity, mass-flow, static and total pressure
  inlets and outlets, freely combinable and checked; walls (moving,
  turning, with blowing or suction), slip walls and symmetry planes,
  axisymmetric wedges (also with swirl, D469, and revolved from a 2D file
  mesh by `[mesh] wedge`), periodic pairs driven by a mass flow or a pressure
  gradient or, beside an inlet and an outlet, as the sides of a channel,
  turned periodic pairs for one sector of a part that repeats round an
  axis (`rotation_angle`, D29: steady laminar flow and passive scalars,
  second order on Taylor–Couette flow in 45°, [gallery
  425](gallery/boundary-conditions.md#periodic-sector); also a sector
  that reaches its axis, with the turn across the pair implicit,
  [gallery 426](gallery/boundary-conditions.md#periodic-sector-axis)),
  inlet profiles from tables, backflow handling, convective
  outlets. Pressure values are absolute static pressures (case format
  0.7, gauge optional): every fluid part takes its operating pressure
  from its own outlet, and the solver keeps the gauge pressure, so an
  absolute case and its gauge twin run the same bits (D239).
  Every region and fluid part starts on its own: start tables per
  region, `"inlet"` temperatures, and each part's start pressure from its
  own boundaries (a Laplace solve between two values, D238).
- **Cases and properties.** TOML case files with checks and guidance;
  boundary values, sources and viscosities as expressions; a material
  database (air, water, oils, glycols) with sources.
- **Runs and results.** Restart (a transient run may also start from a
  steady result), control files (`.stop`, `.result_N`, `.read_toml_N`),
  settings that change on a schedule (also the momentum scheme, from a
  first-order start to linear upwind), probes, forces,
  derived fields (vorticity, Q, λ₂, wall shear stress, y⁺, the wall heat flux, heat transfer coefficient and Nusselt number of the energy equation, and the Reynolds stress, scales and wall values of the turbulence models),
  statistics of transient runs (time mean, RMS, covariance, phase averages,
  a confidence interval that says whether the window is long enough), mass and
  kinetic-energy ledgers (named terms per quantity, ready for further quantities), a divergence report, a log that can be
  circulated, JSON records for scripts and agents; an iteration budget
  shown before the run and a diagnosis of a steady run at 2000 iterations
  (trend of each residual, verdict, advice, optional stop); the seconds per
  phase of every iteration while the run goes on, a message that names why an
  iteration was slow, and the settings that make a slow run faster; budgets
  per study (cell-hours, GPU-hours, output volume) beside the estimate, and
  the limitations of every run (LIM001 to LIM006, D199).
- **Tools for scripts and agents.** One registry of typed tools (D196):
  `foehn commands` prints the catalogue of every tool with its input and
  output schemas and action kind, `foehn call <id> --input file.json` runs
  any of them from JSON ([tools.md](tools.md)): system, case check,
  estimate, resolve, schema and upgrade, diagnostic codes, materials,
  expressions, meshes, flow runs (streaming their run record, stoppable),
  results, derived fields and the scalar, Poisson and G1 studies. Every
  command and Python function goes through these tools, and `cargo xtask
  layering` checks that no front end reaches the engine past them. The
  Python package reaches the same tools (`foehncraft.call`,
  `foehncraft.commands`); [gallery 171](gallery/runs.md#tool-registry).
  With `--journal FILE` every call goes into a journal with its typed
  input, a run keeps the call that started it in `run.jsonl`, and
  `foehn run --script` replays a journal or a run record without a window
  (D197).
- **A search of the solver settings (D566).** `foehn study settings FILE`
  (tool `study.settings`) looks for settings of a flow case that give the
  same answer at less cost: a reference run with tight tolerances, the case
  as it is, then candidates over case keys of your choice or the usual ones
  of the kind of case, each read as a case before it runs and capped in
  cost, under a required budget of evaluations. The result is the Pareto
  front of cost (wall time, outer or linear iterations) against the
  deviation of the answer, the effect of every setting alone, the fastest
  settings with the same answer ready for `--set`, the gain at the stopping
  test of the case where those settings stop earlier, and their check on a
  finer mesh. A gain below the measured noise of the wall time does not
  count, and "the settings of the case stay" is a result. Three searches
  with their numbers: [gallery 535](gallery/runs.md#settings-search),
  [recipe 535](recipes/runs.md#settings-search).
- **The next designs of a study (D208, D210).** The tool `study.propose`
  takes the parameters of a design with their bounds and the table of the
  designs evaluated so far, and answers with the designs to run next: Sobol
  points that fill the box, offspring of the best designs (NSGA-II, Deb et
  al. 2002), or the places where a kriging model expects the largest
  improvement (Jones, Schonlau and Welch 1998; for several targets Knowles
  2006). It works for one target or several, returns the trade-off front,
  keeps away from designs that failed, and holds no state: how a design
  becomes a mesh and a run is the caller's. The example moves and turns a
  row of vanes in a duct, meshed anew by KoflCraft for every design:
  [gallery 698](gallery/runs.md#vane-row), [recipe 698](recipes/runs.md#vane-row).
- **An MCP server for assistants.** `foehn mcp` serves every tool to an
  assistant over the Model Context Protocol (L18): only inside the read and
  write roots it is started with, with an action table per project that
  allows, asks the person or refuses each kind of action (start a run,
  exceed the estimate, write outside the roots, overwrite results), run
  limits required, progress and cancellation, summaries with their
  limitations first and histories paged by `result.page`, and every call
  journaled for `foehn run --script`. A running case can be watched and
  steered through its live control port (L19): `run.status` with the live
  residuals, `run.set` for run-time settings (never limits), `run.stop`.
  [Connect an assistant](agents.md), [gallery 175](gallery/runs.md#mcp),
  [gallery 177](gallery/runs.md#control-port). A recorded study of an
  assistant (four fin pitches of the heat sink under run limits and a study
  budget, with the refused calls) replays without a window:
  [gallery 181](gallery/runs.md#heat-sink-study). A recorded chat sizes a
  spray cooler from one question: the assistant writes the case, runs it
  three times and answers with the water flow, the outlet temperature
  across the duct and the limitations ([gallery 316](gallery/runs.md#spray-cooler-chat)).
- **Monitors and tables a viewer can read (D425).** `[[monitor]]` follows
  forces, torques, power, mass and volume flows, heat flow and flux,
  averages, extremes, standard deviations (how well a dye is mixed),
  integrals, over one phase of a VOF case too, coefficients and expressions
  in `monitors.csv`, the log (`monitor.<name>`) and `result.json`. Every CSV
  table starts with a TOML header (version 2: unit, label and group of each
  column), reaches the disk with each log line and continues over a
  restart; `flow.log` names its table layout, and the control port answers
  `tables` and `rows` ([gallery 402](gallery/runs.md#monitors),
  [recipe 402](recipes/runs.md#monitors); mixing: [gallery 633](gallery/runs.md#dye-mixing)).
- **Model-correction fields (D104).** `[corrections]` takes a per-cell
  multiplier β on the production of k and added sources of the k, ω or ε
  and momentum equations, as numbers, expressions of x, y, z, cell fields
  of a VTKHDF file, or arrays set through a flow session. A learned or
  inferred correction enters the solver this way, inside the step and
  never as inference in the run; β = 1 is the model to the bit.
  [Diffuser with a β field](gallery/turbulence.md#correction-fields).
- **The stepping API (D105).** A flow session holds the solver of a case
  in memory between calls: `foehncraft.Session` (tools `session.*`)
  advances it by n outer iterations or time steps, reads and sets the cell
  fields as arrays (velocity, pressure, k and ω or ε, scalars, temperature,
  cell centres and volumes), keeps snapshots in memory and goes back to
  them, bit-identically when advanced again. For a solver started from a
  surrogate's state, solver-as-teacher training targets, online data and
  control loops; models stay outside the solver. One mesh on one process,
  without sprays, chemistry, radiation, solids, two-phase models or moving
  meshes for now (SES001). [Gallery 388a](gallery/python.md#solver-as-teacher).
- **Training-data export (D106).** `post.dataset` writes a run as one
  learning sample (HDF5: cell centres and volumes, fields, the face graph
  of owner and neighbour cells with area vectors, the boundary faces, the
  provenance); `foehncraft.dataset.export_study` turns a whole study into
  a dataset with a manifest and a Parquet table of parameters, fidelity
  (the mesh level) and files, optionally with the invariant features of
  D166. [Gallery 388c](gallery/python.md#dataset-export).
- **Field inversion without an adjoint (D167).** `foehncraft.inversion`
  finds a correction field (D104) from measurements by ensemble Kalman
  inversion: an ensemble of smooth random β fields runs through flow
  sessions from a converged snapshot and moves towards the data. On the
  backward-facing step it fits β of k-ω SST to the C_f, C_p and velocity
  profiles of Driver & Seegmiller. The β is case-specific; making it carry
  over to other flows is the later step of L37.
  [Gallery 388d](gallery/turbulence.md#field-inversion).
- **GPU and Python.** The flow loop on NVIDIA GPUs; its results agree
  with the CPU to rounding (the CPU sums exactly, the GPU in blocks); the Python package `foehncraft` that builds, runs and
  studies cases; the grid convergence index of every mesh sweep.
- **Host transfers and the GPU sweep (GPU plan G0).** Every copy between
  the flow device and the host is booked by the source file and line that
  asked for it: `flow.json` (`timings.host_transfers`) and a "Host
  transfers" line in the run-time table. The counts and bytes are the same
  on every device, so a CPU run shows where a GPU run goes through the
  host. `tools/check/gpu_sweep.py` runs 32 models on the CPU and on a GPU
  (fields compared, speed-up, host share) and four meshes of 10⁵ to 10⁶
  cells; on an RTX 2080 against 16 threads: 2.7x (core, 970k) to 7.4x
  (LES, 262k), all-speed 1.8x with 18.5 % of the run in copies
  ([gallery 431](gallery/benchmarks.md#gpu-sweep),
  [recipe 431](recipes/gpu.md#gpu-sweep)).
  First fixes (GPU plan G1a): a device gather for the few values a run
  needs of a field (periodic heat-flux planes, wedge inlets, two-fluid
  boundary faces) and one host copy of the state per transient step; up
  to 4x fewer copies, results bit for bit the same
  ([gallery 434](gallery/benchmarks.md#gpu-g1a)).
  Host work on all threads: the energy balance of a transient step and
  the forces of gravity and surface tension of a VOF step ran on one
  thread and now use all on large meshes, with the same bits for any number
  of threads; a VOF step copies 15 to 28 % less. RTX 2080: a dam break of
  356,400 cells takes 17 % less time per step, 5.6x the CPU
  ([gallery 493](gallery/benchmarks.md#host-work-threads)).
  All-speed terms on the device (GPU plan G1b): the rows of the pressure
  matrix, the compressibility fluxes, the supersonic outflow faces, the
  shock terms and the momentum density factor of each pressure
  correction run as kernel entries; the boundaries read only their edge
  cells and faces. 11 to 28 % fewer copies on all-speed runs, results
  bit for bit the same; ranks and moving meshes keep the host loops.
  Quadro RTX 4000: 5.5x on the Sajben diffuser (29k cells), 1.9x on the
  262k cavity, copies still 10 to 17 % of the GPU run
  ([gallery 435](gallery/benchmarks.md#gpu-g1b)).
  The density refresh on the device (GPU plan G1c): the boundary
  temperature and the Mach test of the face density on the device, the
  pressure once per refresh, the shock-flux coefficients added on the
  device. 7 to 31 % fewer copies on the all-speed models of the sweep,
  results bit for bit the same; the total-energy source stays on the
  host for now. RTX 2080, same card before and after: the 262k cavity
  1.90x to 2.04x, copies 17.4 to 14.1 % of the GPU run
  ([gallery 438](gallery/benchmarks.md#gpu-g1c)).
  The total-energy source on the device (GPU plan G1d): kinetic energy,
  its limited reconstruction, viscous work and their sum per cell as one
  kernel entry; only the source per cell crosses. 3 to 30 % fewer copies
  on the all-speed cases, results bit for bit the same; its time terms and
  shock part stay on the host for now. RTX 2080, same card before and
  after: the 262k cavity 2.08x to 2.74x, sound burst 2.05x to 2.60x
  ([gallery 440](gallery/benchmarks.md#gpu-g1d)).
  The energy assembly on the device (GPU plan G2): for a gas whose c_p and
  k do not follow T, ṁ c_p and μ c_p are products on the device and the
  face conductivity stays there; 5 to 51 % fewer copies, results bit for
  bit the same; species mixtures, real gases, conjugate cases and
  properties that follow T keep the host loop. RTX 2080, same card before
  and after: the 262k cavity 2.73x to 2.80x, copies 13.8 to 10.1 % of the
  GPU run ([gallery 442](gallery/benchmarks.md#gpu-g2)).
  Coupled radiation on the device (GPU plan G5): with a GPU backend the
  radiation coupling keeps one device for its radiation mesh and moves the
  Monte Carlo bundles of every call on it, for grey gases, the weighted
  sum of grey gases, FSCK and SLW tables and the scattering fog, in
  conjugate cases and on the flow's own mesh; before, a GPU run moved them
  on the CPU threads and a device refused scattering. `[radiation] device`
  chooses `auto`, `cpu` or `cpu-device-path` (the data path of the GPU on
  the CPU threads); `result.json` → `radiation.device` books launches,
  seconds and bytes. The tallies are whole quanta, so seven cases give
  the bits of the run on the threads. The device emits the bundles too:
  a launch sends the records of its emitters (40 bytes each, not 184 per
  bundle), which takes the host part of a call from 4 to 24 % to 0 to
  6 % in the CPU dry run. On an RTX 2080 the calls are 2.6 to 3.3x faster than
  on the threads on 256 000 cells and mostly slower below 10 000 cells
  ([gallery 447](gallery/benchmarks.md#gpu-g5),
  [457](gallery/benchmarks.md#gpu-g5-emission)).
  The LES add-ons on the device (GPU plan G6): the shear-layer-adapted
  length and the shielded blend of the hybrid RANS-LES models, the
  fluctuations of a synthetic inflow (both methods) and the wall model
  (exchange layer, time filter, wall law, TSSC) are kernel entries; the
  thermal wall model reads and writes only its wall faces. Wall model
  50.5 to 29.6 cell fields copied per step, heated 119.8 to 60.3, DDES
  with Δ_SLA 72.8 to 42.2, shielded σ 112.4 to 42.2, results bit for bit
  the same; the wall model on several ranks keeps the host loop. RTX
  2080, same card before and after: the wall-modelled channel 1.57x to
  4.43x over the CPU (heated 1.53x to 4.29x; with the cheaper wall model
  solve of #498 6.63x and 5.83x, 8.07x at 262k cells), DDES with Δ_SLA 8.91x to
  10.82x, shielded σ 6.75x to 10.86x; no gain for the synthetic inflow on
  its small box
  ([gallery 449](gallery/benchmarks.md#gpu-g6)).
  Stiff chemistry on the GPU (GPU plan G7): the reactor kernel takes a
  pressure and a forcing per cell, so the stiff reactor of the all-speed
  form (was CMP001) and balanced splitting (was CHM003) run on a GPU,
  bitwise with the CPU threads; flamelet tables stay on the host (their
  lookup is 8 % of the copies of a table flame, the species mixture 61 %)
  ([gallery 445](gallery/benchmarks.md#gpu-g7)).
  Sprays in a GPU run (GPU plan G8, first part): the parcels are tracked
  on the CPU threads beside the GPU flow; the passes take velocity, its
  gradient and the turbulence variables only, lag and closing step gather
  the cells that hold sources, and the source rows are scattered to those
  cells: 44 to 79 % fewer copies per step, results bit for bit the same;
  the run-time table shows the time of the parcel passes (2 to 55 % of a
  CPU run) ([gallery 451](gallery/benchmarks.md#gpu-g8)). Second part:
  the parcels of sprays with sphere drag and heat exchange (no
  evaporation, breakup, wet solids or datums) are tracked by
  a single-source kernel that runs as an entry of the flow device, with
  the bits of the host tracker; no gas field comes to the host for their
  passes, a one-way step builds no host state (288k-cell jet: 109 to 73
  copied fields per step). Other sprays, and parcels the kernel gives
  back, keep the host tracker
  ([gallery 455](gallery/benchmarks.md#gpu-g8-parcels)). Stage 2: the
  kernel covers the eddy-lifetime dispersion; the eddies are entered on
  the device from k and ω or ε, with normal numbers the host draws, so
  the bits stay (dispersion case at 162k cells: 87 to 63 copied fields
  per step) ([gallery 460](gallery/benchmarks.md#gpu-g8-dispersion)).
  Stage 3: the kernel covers drops that evaporate or take up vapour (the
  d² law, Raoult's law with the vapour pressure of water or a library
  liquid, the film by the 1/3 rule); it reads vapour fraction and
  temperature on the device, and a parcel that runs out of room for its
  exchange records goes on where it stood instead of starting again.
  All parcel tracks of the evaporating spray cases run on the flow
  device with the bits of the host tracker; the saturation limiter and
  the sums of the sources stay on the host (162k-cell duct: 1147 to 1063
  copied fields per step, the spray module 122 to 54; small cases with
  as many parcels as cells copy more)
  ([gallery 461](gallery/benchmarks.md#gpu-g8-evaporation)).
  The host tracker is the default: on an RTX 2080 the kernel was slower
  than the host on every case measured (runs with evaporating drops up to
  18 times as long). `[spray] tracker = "kernel"` selects it.
  Moving meshes on the device (GPU plan G3): on a deforming mesh (one
  rank) the all-speed terms take the device path of a mesh at rest, with
  the flux relative to the moving faces and the grid mass flux formed on
  the device, and a GPU loads its kernel module once per run instead of in
  every rebuild; 8 to 59 % fewer copies on the moving-mesh rows of the
  sweep, results bit for bit the same. The discretisation and multigrid
  setup of each moved mesh stay on the host. RTX 2080, same card before
  and after: the relief valve 1.14x to 1.59x over the CPU, the 250k moving
  piston 4.40x to 4.59x; pistons and bundles of a few hundred cells stay
  slower than on the CPU
  ([gallery 446](gallery/benchmarks.md#gpu-g3)).
  Two niche refusals lifted (GPU plan G9): a porous matrix with a
  temperature of its own (stage PM2/PM3, was POR002) and turned periodic
  pairs (the sides of a sector, was BC030) run on a GPU backend as
  hybrids: the device assembles the rows, the extended gas and matrix
  system or the coupled momentum system of the pair is solved on the host
  and the solution goes back each outer iteration. Quadro RTX 4000: a
  70k-cell store 2.86x, a 49k-cell sector 1.68x, fields within rounding
  ([gallery 444](gallery/benchmarks.md#gpu-g9)).
- **AMD GPUs (L16).** `--features hip` and `run.backend = "hip"`: the same
  Rust kernel bodies compiled for AMD (`build.py --amd`: code objects for
  Instinct MI200, MI300, MI350 and Radeon RX 6000, 7000, 9000), launched
  through the HIP runtime by `foehncraft-hip`, which mirrors the NVIDIA
  backend for the flow loop, the scalar operators and multigrid, radiation,
  chemistry, steam and gate G1. The code objects pass the R10 check (no
  contraction, no fast math, denormals kept, integer atomics only in the
  radiation). Built and checked; no run on AMD hardware yet, so
  `backend.hip` is unverified ([recipe](recipes/gpu.md#amd-gpu)).
