# Step 33: all-speed compressible flow (L10)

Maintainer decisions of 2026-12-04 (seven cards of the all-speed
assessment, which followed card 4 of the engine assessment: "plan it now,
in parallel"). This page is the detail of L10 and of the gas part of L23,
stage MS8 of the [moving solids plan](../assessments/moving-solids-reed-valves-plan.md)
and stage EN6 of the engine plan (step 32). Ids taken by this page: D414 to
D420 and the diagnostic family `CMP`. No new L row: L10 and L23 carry it.

Stages AS1 to AS4d and AS4b are built (sections 9.1 to 9.10, each with what was
found and what stays open). Section 9 says which stage builds what;
the keys of section 6 and the codes of section 7 are fixed here so that the
stages, the engine track and the tools can rely on them.

## 1. Why, and what was decided

The low-Mach form of stage 7c (D151) splits the pressure into a
thermodynamic pressure p₀(t), one number per fluid part, which enters the
density, and a dynamic pressure, which drives the flow and does not enter
the density. That removes sound waves and is exact as the Mach number goes
to zero. It cannot run:

| Flow | Why the low-Mach form fails |
|---|---|
| Blow-down of a cylinder into a port (two pressures in one connected domain) | there is no single p₀ |
| A choked valve or reed gap, an under-expanded jet | the mass flow is limited by the sound speed; without ρ(p) the flow never chokes |
| Intake flow at Mach 0.3 to 0.6 | the density follows the dynamic pressure by 5 to 15 % |
| Pressure waves in ports, knock, any transonic machine | sound waves do not exist in the low-Mach form |

ENE004 already warns above Mach 0.3. The decisions:

| Id | Question | Decision |
|---|---|---|
| D414 | Which approach leads? | Pressure-based all-speed in conservative form, as an extension of the present solver, plus the hybrid central shock flux in the first milestone (stage AS3b). A density-based solver is not built; the semi-implicit variant stays a later option. *2026-12-25:* opened by D560 for detonations and blast waves only: the explicit path of section 9.19 |
| D415 | Which energy form? | Specific total energy in conservative form, solved for the temperature increment |
| D416 | Which algorithms? | PISO, SIMPLEC and the coupled algorithm from the start (stage AS1b); no speed study |
| D417 | Scope of the first milestone? | Ideal gas up to about Mach 3 and real gas (cubic equations of state, property tables; stage AS4b). Far field and hypersonic flow later |
| D418 | What happens to the low-Mach form? | Both stay. All-speed is opt-in, `[energy] density = "compressible"`; every other case is bit for bit as before |
| D419 | Non-reflecting boundaries? | In the first milestone (stage AS3); plenum and far field later |
| D420 | When? | Now, stage by stage, on keyword branches off `dev-integration`; each stage waits for the maintainer's test on his machine |

## 2. What exists and what changes

| Piece | Today | Change |
|---|---|---|
| Collocated finite volumes, Rhie–Chow flux independent of relaxation and time step (D19, D27) | built | the pressure term stays; the face density becomes an upwind-biased, limited value; the size of the pressure damping must be right at both ends of the Mach range (section 3.2) |
| Pressure correction: symmetric matrix, conjugate gradients with aggregation multigrid (D35) | built | two more terms (section 3.1); non-symmetric at finite Mach number; identical to today when ψ = 0 |
| PISO with BDF1, BDF2, Crank–Nicolson and outer iterations; SIMPLEC and SIMPLE | built | same loops; density and energy join the outer iterations |
| Coupled algorithm (D176), flexible GMRES, SIMPLE-type preconditioner | built | the continuity row and the pressure block take the compressibility terms (D416) |
| Low-Mach variable density ρ(T, p₀), closed-volume p₀(t) (D151) | built | untouched; all-speed is a third value of the same switch (D418) |
| Energy: temperature solve with the residual in enthalpy (D150), optional dp₀/dt and viscous heating | built | a total-energy residual with the same "solve for the temperature increment" technique; kinetic energy and pressure work become exact terms (D415) |
| Equation of state: constant, ideal gas, curves of T; absolute pressure values (D239) | built | ρ(p, T) and ψ = (∂ρ/∂p)_T in every cell; cubic equations and (p, T) tables (D417) |
| Boundary conditions for incompressible flow | built | total conditions with the Mach number, outlets that know supersonic outflow, non-reflecting ends (D419) |
| Deforming meshes with exact swept volumes (MS0, D91) | built | the grid flux enters the compressible continuity and energy rows; the wall work gets its ledger row |
| Ledgers (D88, D119), first-law summary, exact reductions (D31), CPU and GPU bitwise | built | the total energy closes to round-off by construction |
| Reduction multigrid for convection-dominated matrices (D179, D180) | built for momentum and turbulence | first candidate for the non-symmetric pressure matrix |
| Peng–Robinson mixture kernel of the sprays (`kernels/realfluid.rs`, SA1) | built for the droplet surface and film | reused for the gas phase (stage AS4b) |

## 3. Method

### 3.1 Equations and unknowns (D414)

Unknowns are the pressure, the velocity and the temperature, as today. The
pressure is stored relative to the operating pressure, so that small
dynamic pressures keep their digits at low Mach number; the density uses
the absolute value (D239).

- **Density.** ρ = ρ(p, T, composition) with the local pressure, and
  ψ = (∂ρ/∂p)_T from the same property data (the rule of D92: one data
  set, no second fit). Ideal gas: ρ = pM/(RT), ψ = M/(RT). The sound speed
  is c² = (c_p/c_v)/ψ.
- **Continuity.** The time term with the volumes of each time level and
  the flux relative to moving faces (D91), as in stage 7c; the density
  change now comes from the pressure too.
- **Pressure correction.** With ρ′ = ψ p′ the mass flux correction has two
  parts, ρ u′ (as today) and ψ p′ u (new):

      ψ V a₀/Δt · p′  +  Σ_f ψ_f (u·S)_f p′_upwind  −  Σ_f c_f (p′_N − p′_P)  =  − mass defect

  with c_f the coefficient of today and a₀ that of the time scheme. The
  first term is the storage of mass by compression, the second carries
  pressure information with the flow, the third is today's elliptic part.
  At low Mach number the third rules, at high Mach number the second: the
  equation changes its character with the local Mach number by itself, and
  no switch is involved. With ψ = 0 it is today's equation.
- **Linearisation.** The product ρu in the continuity row is linearised in
  both factors (Newton), following Denner (2018).
- **Momentum.** As today; the −⅔ μ ∇·u part of the viscous stress is
  checked in AS1 and added where it is missing.

### 3.2 Face flux and shock capturing

- The face density is upwind-biased and second order, with the limiters of
  D25 and D237. For a uniform density it is today's value.
- The Rhie–Chow pressure term is needed at low Mach number against
  checkerboards and must become small at high Mach number. Stage AS1
  compares two published forms that need no switch: the momentum-weighted
  interpolation of Bartholomew et al. (2018) and an AUSM-type scaling
  (Liou 2006). The judges are the checks V1 and V6 (section 10); one form
  is kept, and it stays independent of time step and relaxation (D27).
- Gradients of pressure and density are limited at shocks. The fraction of
  faces where a limiter acts is written to the run record, so a
  first-order fallback is never silent (`CMP004`).
- **Hybrid flux (D414, stage AS3b).** The dissipative part of a central
  flux of the Kurganov–Tadmor type is added to the pressure-based flux at
  shocks. The same face coefficient acts on mass, momentum and total
  energy, one flux per face, so the scheme stays conservative. The blending
  is a fixed, smooth function of a shock sensor; where the sensor is below
  its threshold the function is exactly zero and the low-Mach results do
  not change by a bit. The threshold has one fixed default and is a named
  key; the blending field is an output and its activity a number of the run
  record (`CMP008`). *As built* (section 9.5): the sensor is the pressure
  switch of Jameson, Schmidt & Turkel (1981) times a compression gate, not
  the function of the local Mach number and the acoustic Courant number
  this page planned at first (Kraposhin, Bovtrikova & Strijhak 2015): a
  function of the Mach number alone would also act in smooth supersonic
  flow, and the Courant number would make a steady result depend on the
  step (D27). A steady run holds the blending when it has stopped
  converging while the blending followed the fields (the weak oblique
  shock of V5, section 9.6).

### 3.3 Energy (D415)

The residual is that of the specific total energy E = e + ½|u|² in
conservative form: the storage of ρE, the flux ṁ (h + ½|u|²), heat
conduction, the work of the viscous stress, the enthalpy carried by
diffusing species, and the sources. It is solved for the temperature
increment with ρ c_v on the diagonal, the technique of D150, so heat
conduction stays implicit in the temperature and one matrix spans the
materials of a conjugate case. What is conserved is exact; the
linearisation only affects the convergence. The temperature follows from
the energy by the inversion of D92 (Newton's method, safeguarded).

A temperature form with a local c_p and a "compressible" label is not
offered: it puts the shock in the wrong place. Kinetic energy lost by
numerical damping becomes heat inside the conserved total, as at a real
shock, and the amount is a row of the first-law summary.

### 3.4 Time integration and linear solves (D416)

- **Transient.** PISO with outer iterations (Issa 1986 gives the
  compressible form); density, energy and properties are refreshed inside
  the loop, species before energy. BDF2 with its bounding (D28) at shocks;
  Crank–Nicolson stays for waves that must not be damped. After the
  density has followed a pressure correction, the velocity of the cell is
  scaled so that the cell keeps the momentum its time term stands for
  (stage AS4c, section 9.8): without it the outer iterations of a time
  step diverge at a shock in supersonic flow.
- **Step control.** Two Courant numbers are reported and can be limited:
  that of the flow (`time.max_cfl`) and that of the sound speed
  (`time.max_acoustic_cfl`). The acoustic one matters only where waves
  are wanted; elsewhere it may be large.
- **Steady.** SIMPLEC with the same pressure equation, and the coupled
  algorithm with its pseudo-time steps.
- **Coupled algorithm (D176).** The continuity row becomes D(ρ δu) + C δp
  with C the two new terms; the SIMPLE-type preconditioner takes C into
  its pressure block. The energy stays segregated. This is a feature
  extension: only the terms needed, no speed study (the rule of AGENTS.md
  on solver speed stands).
- **Pressure solve.** Conjugate gradients when ψ = 0 (today's path,
  untouched); BiCGStab otherwise, with a multigrid preconditioner. Two
  candidates are measured in AS1 and AS5: the reduction multigrid of D179
  and the aggregation hierarchy of the symmetric part. The fall-back is
  the Jacobi preconditioner. (As built in AS5, section 9.11: the solver
  chooses between Jacobi and the aggregation hierarchy by iteration
  counts; the cases did not need the reduction multigrid.) The time term adds to the diagonal, so the
  matrix gets easier as the step shrinks and the Mach number grows.

### 3.5 Boundary conditions (D419, stage AS3)

| Condition | Change |
|---|---|
| Total-pressure inlet | total pressure and total temperature with the isentropic relations at the local Mach number; subsonic and choked |
| Mass-flow inlet | density from the local pressure and the given temperature |
| Velocity inlet with `pressure` (a supersonic inflow, stage AS3c) | velocity, temperature and static pressure are all given, nothing comes from the cells; refused where the inflow normal to a face is subsonic (`CMP011`). A velocity inlet without `pressure` is the subsonic one as before; if its inflow is supersonic the run says so (`CMP012`) |
| Static-pressure outlet | the pressure is imposed while the outflow is subsonic and extrapolated when it is supersonic (`CMP006`); backflow with total conditions |
| Non-reflecting inlet and outlet | characteristic form (Poinsot & Lele 1992) with a relaxation length; needed for ports, since a fixed pressure reflects every wave |
| Walls, symmetry, periodic, conjugate and sliding interfaces | unchanged in kind; a moving wall does the work p V̇_f, booked in the ledger |
| Far field (`far-field`, stage AS10) | the waves of the cell and of the stream meet at the face; every face finds its direction and whether it is supersonic (section 9.22) |
| Plenum (an outlet tied to a lumped volume) | later |

### 3.6 Moving meshes and the ledger (stage AS4)

Built with stage AS4 (section 9.7 has the form as built and its
numbers).

- The swept volumes of MS0 are exact (closure 1e-12). The flux of total
  energy through a moving face is ṁ_rel (h + ½|u|²) + p V̇_f, with ṁ_rel
  the mass flux relative to the face and V̇_f its swept volume per time.
  At a moving wall ṁ_rel = 0 and p V̇_f is the work of the wall.
- A uniform state stays uniform on a moving mesh, also with a variable
  density (check V7a). The piston check MS0.2 is repeated with the
  all-speed form; the entropy stays constant to the order of the scheme
  and never falls.
- Mass and total energy close to round-off in every step. The first-law
  summary gets its missing row, the work on moving walls; this closes the
  open item "piston work" of the energy ledger.
- For the engine track (not built: a motion bundle of several epochs is
  refused with the all-speed form, CMP001): an epoch event transfers ρ,
  ρu and ρE, so mass, momentum and total energy pass exactly; each closed
  or open region has its own pressure field by itself, so "p₀ per closed
  region" is not needed in the all-speed form.

### 3.7 Real gas (D417, stage AS4b)

Density, ψ, sound speed, c_v and the departure of the energy from the
Peng–Robinson mixture equation that the spray kernels already have
(bitwise on CPU and GPU); Soave–Redlich–Kwong beside it. The temperature
follows from the total energy by Newton's method with the real c_v.
Property tables in (p, T) are read by the kernels (D96), never library
calls in the kernels (L23). Transport properties at high pressure come
from a published correlation (the dense-fluid factors of Chung et al.
1988, which the spray film of SA2 already uses, are the first candidate). Transcritical injection is not promised by
the first milestone (risk A13).

### 3.8 What follows the first milestone

Species, reacting flows and sprays on the compressible density (AS7:
the mixture density and the chemistry sub-step take the local pressure,
built 2026-12-09, section 9.12; the parcel energy source with the
kinetic energy, for sprays, moved later); turbulence (AS8: the RANS
models, the viscous heating of the turbulent layer, the weak- and
strong-shock diffuser, built 2026-12-09, section 9.13; wall functions
with the compressible log law moved later); the under-expanded jet and the poppet
valve (AS9); far field, plenum, liquids with a sound speed and the
semi-implicit variant (AS10). The volume of fluid and the two-fluid model
stay on the incompressible and low-Mach forms.

## 4. GPU

New kernels are face or cell loops with single-source bodies, as today:
the face density with its limiter, the compressible continuity row, the
total-energy residual, kinetic energy and viscous work, the boundary
relations. The matrix keeps the stencil and pattern of today's pressure
matrix; only its values change. The non-symmetric Krylov method and the
reduction multigrid exist on both backends. A few more fields per cell
(ψ, the total-energy levels, limiter fields): an estimated 10 to 15 % more
memory than a 7c run. CPU and GPU agree to rounding: since MPI step W2
the CPU sums exactly and the GPU keeps its block sums (maintainer
decision of 2026-11-23; D31 holds per backend). Stage AS5 is the GPU
check and the timing on the T4 (section 9.11).

## 5. Honest limits

- Strong shocks above about Mach 3, hypersonic flow and detonations are
  not the target of the first milestone. The scheme stays conservative
  there, but overshoots grow.
- BDF2 damps sound waves at acoustic Courant numbers above about one
  (`CMP010`). Port waves are long and well resolved; high frequencies need
  small steps or Crank–Nicolson.
- Start fields that do not fit together launch sound waves that live long.
  A run starts with a damped first phase; D45 already forbids uniform
  start fields.
- A fixed-pressure boundary reflects waves. The limitation list (D199)
  says so for every transient all-speed run that has one (`CMP007`).
- The mass flow through a choked valve depends on the separation at the
  seat: mesh and turbulence model decide more than the algorithm. The
  nozzle check gives the algorithm's share as a number.

## 6. Case keys

Planned keys; each appears in `docs/keys.md` (generated) with the stage
that reads it. Without `density = "compressible"` none of them is read and
every case runs bit for bit as before (D418).

| Key | Values | Stage | Meaning |
|---|---|---|---|
| `energy.density` | `"constant"` (default), `"variable"`, **`"compressible"`** | AS1 | `compressible`: ρ(p, T) with the local pressure, the all-speed form of this page. With it `energy.thermodynamic_pressure` and `energy.pressure_work` are refused (`CMP001`): the pressure work is an exact term, and a closed volume needs no p₀(t) |
| `solver.pressure.preconditioner` | `"amg"` (default), `"jacobi"`, **`"reduction"`** | AS5 | `reduction`: the reduction multigrid of D179 on the non-symmetric pressure matrix, if the measurement of AS5 shows a gain (not built: the cases of V1 to V15 converge with the choice of AS5, section 9.11). Since AS5 `"amg"` lets the solver choose between Jacobi and the multigrid at every rebuild, and a solve goes on past `max_iter` up to ten times. The Krylov method is not a key: conjugate gradients when ψ = 0, BiCGStab otherwise. Since AS1 `"amg"` means: the aggregation multigrid of the symmetric part, and the Jacobi preconditioner by itself while the storage term rules the matrix (section 9.1) |
| `time.max_acoustic_cfl` | number, optional | AS3 | with `time.adaptive`: the largest Courant number of the sound speed, (\|u\| + c) Δt/Δx; default none (not limited). The acoustic Courant number is reported since AS1 (`flow.json`: `density.compressible.acoustic_courant`) |
| `analytic.type = "sound-pulse"` | `amplitude` (Pa), `width` (m), `centre` (m), `sound_speed` (m/s), `pressure` (Pa, relative to the operating pressure) | AS1 | the exact solution of d'Alembert for a plane pulse of small amplitude in a gas at rest, as start field and for the error norms (check V1) |
| `energy.viscous_heating` | – | AS2 | not read in the all-speed form: the work of the viscous stress is always part of the total energy |
| `boundary.<name>.total_temperature` | number, K | AS3 | total temperature of a total-pressure inlet (required in the all-speed form, `CMP005`; it replaces `[boundary.<name>.energy] temperature`) and, optional, of the backflow of an outlet |
| `boundary.<name>.non_reflecting` | boolean, default `false` | AS3 | characteristic, non-reflecting form of a static-pressure inlet or outlet; time steps only (a steady run refuses it, `CMP001`) |
| `boundary.<name>.relaxation_length` | number, m | AS3 | with `non_reflecting`: the length over which the boundary pressure relaxes to the given value (default: the largest extent of the domain) |
| `boundary.<name>.pressure` of a `velocity-inlet` | number or expression, Pa (absolute or gauge as the other pressure values of the file, D239) | AS3c | the static pressure of a supersonic inflow: with the velocity and `[boundary.<name>.energy] temperature` the whole state of the gas that enters. All-speed form only; the inflow normal to every face must be supersonic (`CMP011`). If no outlet or pressure inlet gives the operating pressure of the fluid part, this value does |
| `compressible.limiter` | `"venkatakrishnan"` (default), `"barth-jespersen"`, `"none"` | AS3 | limiter of the linear reconstruction of the upwind-biased face density (faces above Mach 0.9). Venkatakrishnan's function with the domain scale of Wang (2000), ε = 0.05 (ρ_max − ρ_min); the default was fixed with V3. The gradients of the velocity and the temperature keep their own limiters (`[solver.momentum] limiter`, `[solver.energy] limiter`, D25 and D237) |
| `compressible.flux` | `"pressure-based"` (default), `"hybrid"` | AS3b | `hybrid`: the shock flux of D414 at the faces of shock cells (section 9.5); elsewhere, and in a run without a shock, the pressure-based flux bit for bit. The default stays `"pressure-based"` until the maintainer decides with the numbers of section 9.5 |
| `compressible.blending_threshold` | number > 0 | AS3b | with `flux = "hybrid"` only: the value of the pressure switch at which the shock flux starts; it is full at twice the value. Default 0.005, fixed with V2, V3 and V6 |
| `analytic.type = "shock-tube"` | `position` (m), `left_pressure`, `right_pressure` (Pa, absolute), `left_temperature`, `right_temperature` (K), `left_velocity`, `right_velocity` (m/s, default 0), `gas_constant` (J/(kg K)), `heat_capacity_ratio` | AS3b | the exact solution of the Riemann problem of an ideal gas with constant heat capacities (Toro 2009, chapter 4), along x: start field (`[initial] from_analytic = true` sets pressure, velocity and temperature) and reference of the error norms (check V2). All-speed form only |
| `analytic.right_gas_constant`, `analytic.right_heat_capacity_ratio` | numbers, J/(kg K) and – | AS7 | with `type = "shock-tube"`: the gas on the right of `position`, when it is another gas (default: `gas_constant` and `heat_capacity_ratio` on both sides); the exact solution is then the Riemann problem of two gases |
| `analytic.density` of `type = "sound-pulse"` | number, kg/m³ | AS7 | the density of the gas at rest, when it is not that of the fluid (a species mixture); it scales the velocity of the pulse, Δp/(ρ c) |
| `[materials.<name>] density.form` | adds `"peng-robinson"`, `"soave-redlich-kwong"`, `"table-pt"` | AS4b | the equation of state of a real gas, with the critical data of the material (`critical_temperature`, `critical_pressure`, `acentric_factor`), or a table in (p, T) |

## 7. Diagnostics (`CMP`)

Planned codes of the registry (D78). A code enters `diag.rs` and
`docs/interfaces.md` with the stage that raises it; it is never reused for
another meaning.

| Code | Severity | Stage | Meaning |
|---|---|---|---|
| `CMP001` | error | AS1 | `[energy] density = "compressible"` together with a table or key the all-speed form does not run with (yet); the message names it. The list is on the page of each stage and shrinks from stage to stage |
| `CMP002` | error | AS1 | The density of the fluid does not depend on the pressure (a constant, a curve of T): the all-speed form needs an equation of state ρ(p, T) |
| `CMP003` | error | AS1 | The absolute pressure, the density or the temperature of a cell is not positive: the run stops and names the cell, its place and the value (with D63) |
| `CMP004` | note | AS3 | The limiter of the face density acted on the stated number and fraction of the faces: the face density is first order there. Listed in the limitations of the run (D199) |
| `CMP005` | error | AS3 | A total-pressure inlet without `total_temperature` in the all-speed form |
| `CMP006` | note | AS3 | The outflow through faces of a pressure outlet is supersonic: the given pressure is not imposed there, the pressure of those faces is extrapolated from the cells. Listed in the limitations of the run (D199) with the number of faces. (A supersonic inflow, which needs all quantities, is the velocity inlet with `pressure` of AS3c) |
| `CMP007` | note | AS3 | A transient all-speed run with a fixed-pressure boundary that is not `non_reflecting`: it reflects pressure waves; listed in the limitations of the run (D199) |
| `CMP008` | note | AS3b | The shock flux of the hybrid form acted on the stated number and fraction of the interior faces at the end of the run, and on at most the stated number during the run (field `flux_blending`). Listed in the limitations of the run (D199) |
| `CMP009` | error | AS4b | A real-gas state without a valid root of the equation of state, a state where its stable root is the liquid one (the gas would condense), or one outside the range of its table |
| `CMP010` | note | AS1 | The acoustic Courant number is above one with BDF1 or BDF2: sound waves are damped; a smaller time step keeps them (`time.max_acoustic_cfl` from AS3). Listed in the limitations of the run (D199), not as a warning |
| `CMP011` | error | AS3c | A velocity inlet with `pressure` (a supersonic inflow) whose inflow normal to some of its faces is subsonic: the message gives the number of faces and the lowest Mach number. A subsonic inflow takes its pressure from the domain: remove `pressure`, or use a total-pressure or a mass-flow inlet |
| `CMP012` | note | AS3c | The inflow through faces of a velocity inlet without `pressure` is supersonic: the pressure of those faces is extrapolated from the cells and nothing fixes it. Listed in the limitations of the run (D199) with the number of faces; `pressure` on the inlet gives the missing quantity |
| `CMP013` | warning | AS9a | The positivity of a steady all-speed run (`[solver.limits]`, D451) acted in an outer iteration: falls of the absolute pressure or the temperature cut to `positivity_rate`, values set to a limit; the step of those cells was halved. The message gives the counts and the cell with the largest fall; a run that still limits in its last outer iteration is not converged |
| `CMP014` | note | AS10b | The pressure of a `compressible-liquid` in the all-speed form is negative at the end of the run: a real liquid would boil there (cavitation, column separation); the all-speed form has one phase, so the result holds only while the liquid stands the tension. |

ENE004 (Mach number above 0.3 with the low-Mach density) stays and gains
the fix `energy.density=compressible` once AS2 is merged. The validated
Mach range of each feature row is checked by LIM002 (`range`, key `mach`).

## 8. Outputs and feature rows

- Fields: `mach`, `sound_speed`, `density`, `compressibility` (ψ),
  `total_energy`, `total_enthalpy`, `entropy` (ideal gas, for the checks;
  all written since AS3), `flux_blending` (AS3b).
- Log and run record: both Courant numbers, the largest Mach number, the
  limiter fraction, the blending fraction, the iterations of the pressure
  solve and its method.
- Ledger: mass and total energy per step. Since AS4 the first-law table
  of an all-speed case (`balance.first_law`, `first_law_run`, the frame
  of the log, `balance.csv`) is that of the conserved total energy, flag
  `conservative`: the rows `work on the moving wall` and `viscous work`
  (E_work), `kinetic energy convected` beside the enthalpy (E_in,
  E_out), the change of the content as `enthalpy`, `kinetic energy` and
  `pressure, −p V`, and the kinetic energy turned into heat by friction
  and by the scheme (listed inside, not summed). Since AS2 `flow.json`
  has the total energy of the domain at the start and at the end of a
  transient run (`density.compressible.total_energy`,
  `total_energy_start`).
- Restart: since AS4c the restart file of an all-speed run holds its
  section `all_speed_*` (the pressure and the kinetic energy of the level
  before, the shock flux of the faces, the blending of a steady run, the
  Mach numbers of the inflow, the start mass, the pressure matrix of the
  last multigrid setup; section 9.8 and docs/interfaces.md). A run
  continues bit for bit, time-dependent and steady; time steps start from
  a steady file.

Rows of `docs/verification/features.toml`, added with the stage that
builds the feature (a row is never written before its evidence exists):

| Id | Title | Stage | `range` |
|---|---|---|---|
| `compressible.all_speed` | All-speed pressure equation: PISO, SIMPLEC | AS1 | mach |
| `compressible.coupled` | All-speed form of the coupled algorithm | AS1b | mach |
| `compressible.total_energy` | Conservative total energy | AS2 | mach |
| `compressible.boundaries` | Total conditions, supersonic outlets, non-reflecting boundaries | AS3 | mach |
| `compressible.hybrid_flux` | Hybrid central shock flux | AS3b | mach |
| `compressible.moving_mesh` | All-speed form on deforming meshes, wall work | AS4 | mach |
| `compressible.real_gas` | Cubic equations of state and (p, T) tables of the gas | AS4b | mach (the pressure and temperature range of the property data: `CMP009`) |
| `compressible.species` | Species mixtures and reacting flows in the all-speed form | AS7 | mach |
| `compressible.turbulence` | RANS turbulence models in the all-speed form | AS8 | mach |

## 9. Stages

Code is written by the agent; runs are on the maintainer's machine with
the commands given each time (no CI, no cloud run, rule of 2026-11-29).
Every stage ends with a gallery entry with at least one image, cases and
a recipe (D18); physics stages with 1 to 3 colourful field images (the
shock tube as a time–distance picture, Mach fields of nozzle and
diffuser, an under-expanded jet). One command checks the stages built so
far on a machine, `python3 tools/check/all_speed.py`: the build, the
tests, the cases against their exact solutions and the pictures, one PASS
or FAIL line per step (rule of 2026-12-04, AGENTS.md); every stage adds
its steps to it.

| Stage | Content | Checks | State |
|---|---|---|---|
| AS0 | This page: decisions, keys, diagnostics, feature rows, limits | – | done 2026-12-04 |
| AS1 | ρ(p, T) and ψ; compressible continuity and pressure equation; non-symmetric pressure solve; PISO with outer iterations, SIMPLEC and SIMPLE; closed domains (section 9.1). Laminar, ideal gas, CPU. The flux study of 3.2 and the upwind-biased face density moved to AS3, where the first cases above Mach 0.3 need them | V1, V1b, V6 | built 2026-12-04, waits for the maintainer's test |
| AS1b | The coupled algorithm with the compressibility terms (D416): continuity row and pressure block of the preconditioner; same discrete equations as SIMPLEC (section 9.2). The coupled algorithm is a steady algorithm, so the sound pulse V1 stays with PISO | V6, V6b; V3 and V4 steady after AS3 | built 2026-12-04, waits for the maintainer's test |
| AS2 | Total-energy residual on the temperature equation: the change of the pressure, kinetic energy and viscous work as a source per cell; the isentropic compressibility of a time step (section 9.3). The shock checks V2 and V5 moved to AS3b (they need its flux and the limiters of AS3), the ledger rows and the restart to AS4 | V1 and V1b with the energy, V6 and V6b unchanged; the total energy of a closed and of an open tube | built 2026-12-04, waits for the maintainer's test |
| AS3 | Boundary conditions of 3.5 (total state, mass flow with the local density, supersonic outlets, non-reflecting ends); the upwind-biased face density above Mach 0.9 with its limiter and the reported fraction; the acoustic Courant limit of the adaptive step; the fields of section 8 (section 9.4). The flux study of 3.2 moved to AS3b, where the shock flux is built; turbulence with the all-speed form and the diffuser V4 to AS8 | V3; the mass-flow inlet and the non-reflecting ends against exact solutions | built 2026-12-04, waits for the maintainer's test |
| AS3b | Hybrid flux (D414): the shock flux for mass, momentum and total energy with its sensor; the flux study of 3.2 with the ringing behind the shocks of V3 as a judge; the exact Riemann solution as start field and reference (section 9.5). The wedge V5 moved to AS3c: it needs a supersonic inflow | V2 (four shock tubes); V3 without ringing; V6 unchanged | built 2026-12-04, waits for the maintainer's test |
| AS3c | Supersonic inflow: a velocity inlet with its static pressure (all quantities given at the boundary); the blending of the shock flux held in a steady run that has stopped converging; wedge and expansion corner against their exact solutions (section 9.6) | V5 | built 2026-12-05, waits for the maintainer's test |
| AS4 | Moving mesh: the flux relative to the moving faces in continuity, pressure equation, face density and shock sensor; the work of the pressure on the moving faces in the total energy; the first-law table of the total energy with the work on moving walls, checked in every step (section 9.7). Restart, ranks and the vessel V8 moved to AS4c | V7 | built 2026-12-05, waits for the maintainer's test |
| AS4c | Restart of the all-speed form: the levels of the total energy, the shock flux, the blending of a steady run, the inflow and the multigrid of the pressure matrix in the file, bit-identical continuation of time-dependent and steady runs, time steps from a steady file; the velocity keeps the momentum of the cell after a pressure correction (time steps with a shock in supersonic flow diverged without it); the continuity scale of a closed domain; the vessel that empties through the choked nozzle (section 9.8). Several ranks moved to AS4d | V8 | built 2026-12-05, waits for the maintainer's test |
| AS4d | Several ranks: the face density, the shock sensor and the shock flux across rank borders, the sums of the ledger parts, the restart section gathered and scattered; every check of the stages before on two and on four ranks against one (section 9.9) | the cases of V1 to V8 on ranks | built 2026-12-05, waits for the maintainer's test |
| AS4b | Real gas (D417): the cubic equations of Peng–Robinson and Soave–Redlich–Kwong for one gas in the all-speed form, with the departure functions in the total energy, the boundaries on the isentrope of the real gas and the first-law table (section 9.10). Property tables in (p, T), the transport properties at high pressure and the throttling check V15 (d) moved to a later stage | V15 (a) to (c) | built 2026-12-05, waits for the maintainer's test |
| AS5 | GPU backends on one rank, the compressible terms assembled on the host; parity with the CPU (to rounding) and the timing on the T4; the pressure preconditioner and the iterations of a solve chosen by the solver (section 9.11). Device kernels for the compressible terms and GPUs on ranks moved to a later stage | V13 | built 2026-12-05; the maintainer's Mac check passed all 67 steps and his second Colab GPU run all 16 (2026-12-06); merged into dev-integration |
| AS7 | Species and reacting flows on the compressible density: the gas constant, c_p(T), γ and h_s of the composition of every cell, the mass fractions through the shock flux, the reactor of a cell at its own pressure; the exact Riemann problem of two gases (section 9.12). Sprays and fog, the chemistry on the GPU and mixtures of real gases moved to a later stage | V12, V16 | built 2026-12-09, waits for the maintainer's test; merged into dev-integration 2026-12-09 (maintainer's "merge") |
| AS8 | Turbulence in the all-speed form: the RANS models with the static pressure (⅔ρk left out), the viscous heating of the turbulent layer in the total energy, flat plates at Mach 0.2 and 0.8, the transonic diffuser with weak and strong shock (section 9.13). Wall functions with the compressible log law and compressibility corrections of the k equation moved to a later stage | V4 weak and strong (numbers of the code; the comparison with the measurements waits for the maintainer, A10) | built 2026-12-09, waits for the maintainer's test; merged into dev-integration 2026-12-09 (maintainer's "merge") |
| AS8b | The enthalpy of the species' face composition in the energy convection of the all-speed form: the hot rim where hydrogen and air mix (section 9.14). The low-Mach forms of a mixture kept the upwind composition (changed in AS8c) | V16 with the rim of the contact; a moving hydrogen–air contact | built 2026-12-09; merged into dev-integration 2026-12-09 (maintainer's "merge", without his Mac run) |
| AS8c | The face density of the species' face composition (the wiggles at a contact of two gases), and the low-Mach forms of a mixture: the energy of AS8b and the conservative species storage of AS7 (section 9.16) | moving hydrogen–air contacts in the all-speed and the low-Mach form | built 2026-12-09; merged into dev-integration 2026-12-09 (maintainer's "merge", without his Mac run) |
| AS9a | The jet start (D450 to D452): the pseudo-time step per cell of steady coupled runs with the total enthalpy on the step, the positivity of steady runs (CMP013), start velocity and pressure as expressions, fields of steady runs at chosen iterations, the CMP003 report with the temperature and the lowest cell (section 9.15). The Mach disk V10 stays in AS9 | the jet started from still air; the coupled steady cases again | built 2026-12-09, waits for the maintainer's test |
| AS9b | The start of a fine mesh (D453 to D456): the acoustic Courant number from `courant_acoustic_start` over `courant_acoustic_ramp` outer iterations (off unless given), the turbulence step bounded in gas at rest and the positive cross diffusion of SST implicit in steady all-speed runs, the start from a run on another mesh by the conservative transfer of EN1 (`[initial.from]`, RUN027, RUN028), the coarse plume to 5000 outer iterations (section 9.17) | the gas film started from its coarse mesh; the AS9a cases with their counts; the plume on 31 284, 171 400 and 381 500 cells | built 2026-12-09, waits for the maintainer's test |
| AS9 | Under-expanded round jet (section 9.18); poppet valve on a flow bench and in blow-down (section 9.25); a sharp-edged orifice (section 9.26) | V9, V10, V17 | built 2026-12-25 |
| AS10 | Far field (section 9.22), liquids with a sound speed (water hammer) and the plenum (section 9.24); the semi-implicit variant stays a later option | V11 | built 2026-12-25 |

Order: AS1 with AS1b, then AS2 to AS4 in sequence (AS3b and AS3c after
AS3; AS4c, AS4d and AS4b after AS4); AS5 after AS4b (its T4 run when the maintainer has time for Colab); AS7 and
AS8 in any order after AS3. None of AS1 to AS3 depends on the engine mesh
track; AS4 needs only MS0, which is built. The motored engine (EN7) needs
AS4. (AS6 was the coupled algorithm as a later stage; D416 made it AS1b.)

### 9.1 Stage AS1 as built (2026-12-04)

`crates/foehncraft-flow/src/compressible.rs`, with a few call sites in the
steady solver; without `[energy] density = "compressible"` none of it runs.

- **Density.** The cell and face densities, their time levels and the mass
  source V ∂ρ/∂t are those of the variable density of stage 7c, with the
  factor (p_op + p)/p_op per cell and boundary face in place of p₀. The
  density is recomputed after every pressure correction.
- **Pressure equation.** The storage term ψ V a₀/Δt on the diagonal and
  the convection term Σ ±ṁ (ψ/ρ)_u p′_u, upwind, are added to the rows of
  the incompressible equation; the flux correction takes the matching
  term. For an ideal gas at a given temperature ρ is linear in p, so the
  corrected fluxes close the continuity of the new density to the
  tolerance of the linear solve. Boundary faces carry no implicit density
  term. The terms are assembled on the host from device buffers; device
  kernels for them are not built (AS5, section 9.11).
- **Linear solve.** BiCGStab. While the storage term rules the matrix
  (Σ|a_ij| ≤ ½ a_ii in every row, an acoustic Courant number below about
  0.6 to 1) the preconditioner is Jacobi: about three iterations per
  solve, and the aggregation would find no strong connections to coarsen.
  Otherwise the aggregation multigrid of the symmetric part; a failed
  setup falls back to Jacobi until the next rebuild and is counted
  (`multigrid_fallbacks`).
- **Closed domains.** In a time step the storage term fixes the pressure
  level through the mass, so there is no reference cell, and an inflow
  without an outlet is stored (the incompressible form refuses it,
  BC014). A steady closed domain keeps the mass of its start state: the
  reference cell fixes the pressure correction only, and after each
  correction the pressure is shifted by one value until Σ ρ V is the start
  mass. Its pressure level is a result, as p₀ of a closed volume in the
  low-Mach form. BC015 states which rule holds.
- **Sound speed until AS2.** In stage AS1 alone the energy equation was
  the temperature form without the work of the pressure, so a gas at one
  temperature stayed at it and sound travelled at the isothermal speed
  √(R T/M) (293.5 m/s for air at 300 K, not 347.2 m/s). Stage AS2
  (section 9.3) replaced this; the numbers of V1 and V1b in section 10
  are those of AS2.
- **Refused (CMP001).** `thermodynamic_pressure`, `pressure_work`,
  gravity and buoyancy, Crank–Nicolson, a
  turbulence model (AS8), regions, species, chemistry, sprays, fog, the
  volume of fluid and the two-fluid model, immersed bodies, radiation,
  circuits, a deforming mesh (until AS4, section 9.7), the thermal
  acceleration, cycle and frozen-flow switches, a GPU backend (until AS5,
  section 9.11),
  several ranks (AS4d), a restart
  (until AS4c, section 9.8; since the engine stage EN1 a restart file
  holds the density levels of the low-Mach form, not the pressure and
  the kinetic energy of the old level). From stage 7c: passive scalars, periodic meshes,
  convective outlets, wall mass fluxes and rotating zones (ENE006).
- **Report.** `flow.json` has `density.compressible`: the operating
  pressure, the range of the absolute pressure, the acoustic Courant
  number (|u| + a) Δt/Δx with Δx = V/A_max and a the speed at which the
  stage carries sound, the continuity of the last step with the weights of
  its time scheme, and the pressure solves, their iterations and how many
  took Jacobi. The mass check at the end of a transient run is that
  continuity. A Mach number above 0.3 is outside the validated range of
  the feature (LIM002).
- **Ledger, open until AS4 (closed there, section 9.7).** The mass account of a step compares the
  change of the mass over the step with the boundary flow at its end;
  BDF2 closes the continuity with its own weights of two steps. With a
  boundary flow that changes in time the two differ by a few 10⁻³ of the
  flow (BAL001 unless `[balance] tolerance_step` is raised), although the
  continuity is closed; with BDF1 the account closes to round-off. The
  first-law table of a time step is printed, but its check (BAL004) is
  off for the all-speed form until the ledger rows of AS4.

### 9.2 Stage AS1b as built (2026-12-04)

A few call sites in `coupled.rs`; the terms themselves are those of
`compressible.rs`. Without `[energy] density = "compressible"` the
coupled algorithm is bit for bit as before.

- **Coupled system.** The continuity row is D δu + (L + C) δp with
  C δp = Σ ±ṁ* (ψ/ρ)_u δp_u, upwind, for the Rhie–Chow fluxes of the
  current fields; the pressure block of the SIMPLE-type preconditioner is
  Ŝ + C. Both matrices take the rows of AS1; the coupled algorithm is a
  steady algorithm, so there is no storage term.
- **Linear solves.** Flexible GMRES as before. The pressure block is no
  longer symmetric: BiCGStab with the multigrid of its symmetric part,
  set up again when the matrix has changed by more than
  `[solver.coupled] pressure_reuse`, as for the symmetric block.
- **Update.** The fluxes take ṁ* (ψ/ρ)_u δp_u with the increment; the
  pressure correction that closes the continuity at the end of the outer
  iteration is the one of SIMPLEC with its density terms; then the
  density follows the new pressure, and a steady closed domain keeps its
  mass. The residuals are those of SIMPLEC, so the converged result is
  the same: with both converged to round-off, the lid cavity of V6 to
  2·10⁻¹¹ of the lid velocity and the gas film of V6b to 3·10⁻¹⁰ of the
  mass flow.
- **A transient case** with `algorithm = "coupled"` is refused as before
  (it runs PISO), so the sound pulse V1 is not a check of this stage.
- **Found with V6b, open.** On cells several hundred times longer than
  high (air in a gap of 10 µm over 20 mm: 100 × 16 cells have an aspect
  ratio of 320) the non-symmetric pressure solve does not converge, with
  SIMPLEC and with the coupled algorithm: the multigrid is weak on such
  a mesh (conjugate gradients of the low-Mach form need up to 100
  iterations there and still converge), BiCGStab is not, and its result
  drives the absolute pressure negative (CMP003) within a few outer
  iterations. The check V6b therefore uses a model gas on cells of 16 to
  1. This is risk A1 on a stretched mesh. Since AS5 a solve goes on past
  its limit and a stalled multigrid gives way to Jacobi (section 9.11);
  the stretched case was not run again, and the reduction multigrid of
  D179 was not built.
- **Not studied.** The outer iterations of the coupled algorithm grow
  with the mesh on the gas film (27, 74, 247 on 1 600 to 25 600 cells)
  with the automatic pseudo-time step: feature work only (A9).

### 9.3 Stage AS2 as built (2026-12-04)

`compressible.rs` (`total_energy_source`, `compressible_temperature`),
one hook in the scalar solve and one in the corrections of `simplec.rs`.
Without `[energy] density = "compressible"` none of it runs.

- **The residual.** The matrix is the one of the temperature equation of
  stage 7 (ρ c_p on the diagonal, conduction implicit, the enthalpy
  correction of D150), not a new one with ρ c_v as section 3.3 planned:
  the conserved residual is the same, the linearisation differs. At
  convergence that equation holds ρ ∂h/∂t + Σ ṁ (h_f − h_P) = conduction
  + source. The source of a cell that turns this into the conservative
  total energy, V ∂(ρE)/∂t + Σ ṁ (h + K)_f, K = ½|u|², is

  V ∂p/∂t − [ρ V ∂K/∂t + Σ ṁ (K_f − K_P)] + Σ (τ·u)_f·S + V/Δt Σ_k a_k (ρ − ρ^k) [(h^k − h) + (K^k − K)],

  with the weights a_k of the backward differences. The last sum makes
  the storage that of ρ(h + K) when the discrete continuity holds; K_f is
  upwind; the viscous stress on a face is μ (∇u + ∇uᵀ − ⅔ ∇·u I) from the
  interpolated cell gradients with the compact correction along the line
  of the two centres, on a boundary face the wall shear on the boundary
  velocity (the work of a moving wall; zero on a wall at rest). A steady
  run has the kinetic energy convection and the viscous work only.
- **What is conserved.** The sum over the cells of
  V (ρ (h_s + K) − p): it changes by the enthalpy and kinetic energy the
  flow carries through the boundaries, by conduction and by the work of
  moving walls. Kinetic energy that the momentum equation loses, by
  friction or by the scheme, is heat in the same cell; `viscous_heating`
  is not read, `pressure_work` is refused.
- **Isentropic compressibility.** The energy equation is solved after
  the pressure correction and then raises the temperature with the
  pressure. With the isothermal ψ = ∂ρ/∂p the density after the energy
  solve is ρ* + ψ p′/γ, not the ρ* + ψ p′ the pressure equation closed the
  continuity with, and the defect falls by only (γ − 1)/γ per outer
  iteration: three outer iterations left 4 % error on the sound pulse. In
  a time step the pressure equation therefore takes ψ/γ = 1/a², and after
  every pressure correction the temperature is moved along the isentrope,
  T (p_new/p_old)^((γ − 1)/γ), before the density follows; the energy
  equation then corrects it for conduction and friction. Three outer
  iterations give the converged step below an acoustic Courant number of
  one. The converged step does not depend on this choice. A steady run
  keeps ψ. (Own derivation; the convergence of segregated and coupled
  pressure-based forms at low Mach number is analysed by Nerinckx,
  Vierendeels & Dick 2005.)
- **Time levels.** pⁿ, pⁿ⁻¹, Kⁿ, Kⁿ⁻¹ are kept by the module, ρ by the
  density of stage 7c, Tⁿ and Tⁿ⁻¹ are read from the energy equation's own
  levels (its start guess of a BDF2 step is extrapolated and is not Tⁿ).
- **Report.** `density.compressible.total_energy` and
  `total_energy_start` (J, transient runs), with h_s from 298.15 K as in
  every heat balance. `acoustic_courant` takes the isentropic speed. The
  first-law table names the viscous dissipation "kinetic to heat".
- **Measured.** Section 10, V1 and V1b; the closed tube keeps its total
  energy to 2·10⁻¹⁴ J of 0.62 J in 420 steps (4·10⁻¹⁵ J with a pulse of
  20 kPa and eight outer iterations); the tube filled without conduction
  gains (h_s + ½u²) ΔM to 7·10⁻¹¹; the heat source over the lid cavity is
  the work of the lid, 3.507 mW, to 3·10⁻⁶; the low-Mach cavity V6 and
  the coupled algorithm against SIMPLEC are unchanged (4·10⁻⁷, 2·10⁻¹¹).
- **Outer iterations above an acoustic Courant number of one.** The
  mass account of a step then needs more of them: the filling tube at
  1.4 closes to 7·10⁻⁵ of the inflow with three, 8·10⁻⁸ with eight
  (BAL001) and 5·10⁻⁹ with twelve; the sound pulse at 2.8 runs clean
  with eight. One outer iteration diverges on the sound pulse (CMP003).
  This is risk A3; an implicit treatment of the pressure term in the
  energy equation would remove it and is not built.
- **The gas film V6b with the total energy.** Friction heats the gas at
  the walls and expansion cools it in the middle of the gap, 0.07 W each,
  and over a cross-section the two cancel. With the conductivity of air
  and the viscosity of the model gas (a Prandtl number of 4800) the
  middle is 4.5 K colder and the mass flow 0.5 % above the isothermal
  film solution, so the model gas now has the Prandtl number of air
  (183 W/(m K)) and stays within 10⁻³ K. With the default
  under-relaxation of the temperature (0.9) the heat balance is still
  open by 7·10⁻⁴ W when the coupled algorithm has converged (ENE007,
  BAL004); the case sets `[solver.energy] relaxation = 1.0` and closes to
  10⁻¹⁰ W in the same 27 iterations.
- **Moved.** The shock tubes V2 and the wedge V5 to AS3b: the central
  scheme without limiter and shock flux rings at a shock, and a check
  that needs them would test the wrong stage. The ledger rows of the
  total energy, the first-law check of a time step (BAL004) and the
  restart (refused, CMP001) to AS4 (the restart later to AS4c).
- **Open.** The viscous work is checked as a sum (the lid cavity), not
  as a field: the Couette flow heated by its friction needs a periodic
  mesh, which the variable density does not run on (the variant with an
  inlet and an outlet did not converge to the exact profile and was
  dropped). The fields of section 8 (`mach`, `sound_speed`,
  `total_energy`, `total_enthalpy`, `entropy`) are not written yet; they
  come with AS3, where the first cases above Mach 0.3 need them.

### 9.4 Stage AS3 as built (2026-12-04)

`compressible.rs` (`compressible_face_density`, `compressible_boundaries`,
`compressible_mass_inlets`, `compressible_open_faces`, `inflow_mach`,
`acoustic_courant`, `compressible_fields`), hooks in `simplec.rs`
(density refresh, boundary update, pressure correction), three keys in
`bc.rs`, `[compressible]` and `time.max_acoustic_cfl` in `case.rs`. All of
it runs on the host after the device kernels, as stage AS1. Without
`[energy] density = "compressible"` none of it runs and the keys are
refused.

- **Face density.** Above a face Mach number of 0.9 the density of an
  interior face moves from the central value of stages 7c and AS1 to the
  upwind one with the share 1 − (0.9/M)²: the retarded density of the
  pressure-based methods (Karki & Patankar 1989; Demirdžić, Lilek & Perić
  1993), here second order. The upwind value is reconstructed linearly
  from the cell (Green–Gauss gradient) and limited so that it stays
  inside the bounds of the face neighbours: Venkatakrishnan's function
  with the domain scale ε = 0.05 (ρ_max − ρ_min) (Wang 2000), the limiter
  of Barth and Jespersen, or none. Below Mach 0.9 the face densities are
  those of the earlier stages bit for bit. `flow.json` counts the
  upwind-biased faces and those where the limiter is below one (CMP004).
  The pressure-correction matrix takes the upwind compressibility ψ/ρ of
  these faces as before (section 9.1).
- **Kinetic energy on the faces.** With a second-order convection scheme
  of the energy the kinetic energy of a face in the total-energy source
  is now reconstructed like the enthalpy (K_u + φ ∇K·r with the same
  limiter), so that h + K of a face is one reconstruction. With the
  first-order K of stage AS2 against a second-order h the total enthalpy
  along the nozzle wandered by 6·10⁻³; now by 2·10⁻⁵ in the smooth parts.
  The checks of stages AS1 and AS2 did not move.
- **Total-pressure inlet.** Per face, the Mach number follows from the
  mass flux of the face: G = p₀ √(γ/(R T₀)) M (1 + ½(γ − 1) M²)^(−(γ +
  1)/(2(γ − 1))) solved for M by Newton's method from below, capped at
  M = 1 (choked; `flow.json` lists the boundary). Then T = T₀/(1 + ½(γ −
  1) M²), p = p₀ (T/T₀)^(γ/(γ − 1)) and the velocity normal to the face;
  the energy equation takes the static temperature per face, so the total
  enthalpy that enters is c_p T₀ exactly. In a steady run the Mach number
  of a face is under-relaxed (0.2). The relations assume a constant γ
  over T₀ to T (an ideal gas with constant c_p is exact).
- **Mass-flow inlet.** The mass flux per face (from `mass_flow` over the
  area, or from the velocity the case gives) is held, and the velocity of
  the face is G/ρ_b with the density of the local pressure at the inlet
  temperature, set again at every density refresh.
- **Outlets.** Where the normal velocity of the cell is at or above the
  speed of sound the face is "open": its pressure is extrapolated from
  the cell with the pressure gradient, and the pressure-correction
  equation takes the face as an upwind outflow (diagonal ṁ ψ/ρ, no
  Dirichlet value). `flow.json` lists the faces per boundary (CMP006).
  A total-pressure outlet takes its static pressure from the isentropic
  relation. Backflow with `total_temperature` enters with that total
  temperature (rules "static-pressure-outlet" and "total-pressure-outlet"
  with `backflow = "total-pressure"`).
- **Non-reflecting ends.** Time steps only. The pressure of a boundary
  face follows the outgoing characteristic and relaxes to the given
  value (Poinsot & Lele 1992; Rudy & Strikwerda 1980):
  p_b = [p_bⁿ + ρ c (u_n − u_nⁿ) + Δt K p_∞]/(1 + Δt K), K = 0.25 c (1 −
  M²)/L, with the cell values of the face and L = `relaxation_length`
  (default: the largest extent of the domain). A rejected step restores
  the old boundary pressures. A transient run with a fixed-pressure
  boundary without the key lists it (CMP007).
- **Time step and fields.** `time.max_acoustic_cfl` bounds the growth of
  the adaptive step by (|u| + a) Δt/Δx of the step just taken.
  `fields.vtkhdf` holds `mach`, `sound_speed`, `compressibility`,
  `total_energy`, `total_enthalpy` and `entropy` (∫ c_p/T dT from
  298.15 K minus (R/M) ln(p/p_op)).
- **Mass account of a step.** The ledger took the storage of the mass as
  (M − M_old)/Δt, the continuity of the solver with the weights of the
  time scheme: with BDF2 and a flow through the boundaries that changes
  in time the two differed by 10⁻⁴ to a few 10⁻³ of the flow (BAL001; the
  tone burst box of AS1 had its tolerance raised for it). The ledger now
  takes the storage the density refresh computed (`Physics.mass_rate`):
  2·10⁻⁹ in the open tube and in the tone burst box, whose raised
  tolerance is gone. The check for a negative numerical dissipation of
  the kinetic energy (BAL003) is off for the all-speed form, where the
  pressure does work on the gas; the ledger rows of AS4 replace it
  (section 9.7: the first law of the total energy is checked instead).
- **Checks.** V3 (section 10) with `nozzle_shock.toml` and its back
  pressures, `nozzle_plane.toml` (16 cells across: the shock a straight
  line at 2.104 l, the mass flow 4·10⁻⁵ below the choked one);
  `compressible_tube_mass_inflow.toml` (mass gain ṁ t to 10⁻¹⁰, pressure
  115 507.5 Pa against p₀ + γ (R/M) T ṁ t/V = 115 508.6 Pa);
  `sound_pulse_open_tube.toml` (2.4 % of the pulse comes back with the
  default length, 3.9 % with 0.3 m, 10.6 % with 0.1 m, 100 % inverted
  with fixed pressures); the adaptive step with `max_acoustic_cfl = 0.5`
  on the pulse tube (steps up to 3.6·10⁻⁶ s). Seventeen tests
  `compressible::`, eight of them new.
- **Found: the cells next to a shock ring.** The shock takes three
  cells; the pressure of the first cell behind it is up to 15 % too
  high, and after eight cells the ringing is gone. The limiters of the
  velocity gradients halve the overshoot at most (and stop the coupled
  algorithm from converging). The cause is the central pressure
  coupling, which has no sensor for a shock: risk A2, and the reason for
  the hybrid flux of AS3b, where the flux study of section 3.2 now
  belongs. Shock position, mass flow and total pressure loss are not
  affected.
- **Found: starting a run.** A steady run from a gas at rest fails in
  its second iteration with SIMPLEC and with the coupled algorithm
  (CMP003): the first iteration predicts a mass flux far above the choked
  one, because the momentum matrix of a nearly inviscid gas at rest has
  an empty diagonal. A start velocity (20 m/s in the nozzle) and a
  pressure relaxation of 0.3 give 390 to 1070 iterations for the nine
  back pressures. A time-marching start from rest needs under-relaxed
  outer iterations (20 with a momentum relaxation of 0.7); more outer
  iterations without relaxation diverge earlier. At an acoustic Courant
  number of 26 (the flat cells of the one-row nozzle with a step of
  2·10⁻⁵ s) the mass account of its steps stays open at 2·10⁻⁵ (BAL001).
- **Found: one row of cells in a steep nozzle.** With a wall slope of
  0.66 at the outlet a single row of cells holds a cross velocity of
  43 m/s there (from the least-squares pressure gradient of the one
  cell), whose kinetic energy shows as 0.3 % missing in the static
  temperature. It is not an energy error: the source sums correctly. The
  check nozzle is therefore slender (a throat of 1 mm, slopes up to
  0.066).
- **Open.** A shock in the last cells before the outlet (a back pressure
  of 0.25 p₀) does not converge, the outlet faces change between the two
  forms; a back pressure below the design pressure of the nozzle
  (0.016 p₀) fails at the start (0.1 p₀ gives the same supersonic exit).
  A shock of Mach 1.04 right behind the throat (0.99 p₀) stalls at a
  residual of 4·10⁻⁷. An unchoked nozzle converges slowly with SIMPLEC
  (the residual halves every 500 iterations; the coupled algorithm takes
  1100 to 1450). The coupled algorithm fails on the strongest shock
  (0.5 p₀) and has no open-face terms for a supersonic outlet (CMP003 in
  both). A plane nozzle with a wall slope of 0.66 does not converge in
  2000 iterations. The backflow with `total_temperature`, the choked
  inlet and a mass-flow inlet in a steady run have no case of their own.
  The plenum and the far field came with stage AS10 (the supersonic inflow
  came with AS3c, section 9.6). The
  pressure of a line output is relative to the operating pressure while
  the fields file holds the absolute one (D239 did not reach the line
  output).

### 9.5 Stage AS3b as built (2026-12-04)

`[compressible] flux = "hybrid"` adds a shock flux to the pressure-based
flux at the faces of shock cells. Without the key, and in every cell the
sensor does not mark, the run is the one of AS3 bit for bit.

- **The flux.** With κ_f the blending of a face (0 to 1), a_f a wave
  speed and |S_f| the face area, k_f = κ_f ½ a_f |S_f|, and the face gets
  for mass, momentum and total energy

  ṁ_f += k_f (ρ_P − ρ_N), F_f += k_f ρ̄ (u_P − u_N),
  E_f += k_f [ρ̄ (H_P − H_N) − (p_P − p_N)]:

  the dissipative part of the central scheme of Kurganov & Tadmor (2000)
  with one speed for both sides, written for the variables of this solver
  (ρ̄ the mean density of the two cells, H the total enthalpy; with the
  total enthalpy that the mass part carries across the face the energy
  part is the jump of ρE = ρH − p). The central part of their flux is the
  flux the solver has already. The mass part enters the pressure
  correction through ρ′ = ψ p′ (an implicit diffusion of the pressure),
  the momentum part the
  momentum matrix, the energy part the temperature matrix with k ρ̄ c̄_p
  and the remainder as a source; the shock flux is left out of the
  Rhie–Chow memory terms, so the result does not depend on the step or
  the relaxation (D27). Cell values are taken, not limited
  reconstructions: with them 9 % of the jump stayed as an overshoot.
- **The sensor.** κ_f = B(max(ν_P, ν_N), ν₀) · B(max(σ_P, σ_N), σ₀) with
  B(x, x₀) = 0 up to x₀, 1 from 2 x₀ and a cubic in between. ν is the
  pressure switch of Jameson, Schmidt & Turkel (1981) of a cell,
  |Σ (p_N − p_c)/d| / Σ (p_N + p_c)/d over its faces with the absolute
  pressure; ν₀ is `compressible.blending_threshold`, default 0.005. σ is
  the largest compression of a cell, max(0, (u_P − u_N)·n̂)/c over its
  faces, with the fixed threshold 0.02: a shock compresses, a rarefaction
  and a contact surface do not. Both are cell values: a face-wise
  compression gate broke a plane shock in two dimensions (the plane
  nozzle failed at iteration 127), because the faces along the shock
  carried no flux. a_f = 2 |c_f − |u_n||, at least ¼ c_f and at most
  |u_n| + c_f: twice the speed of the slower sound wave across the face.
  With it a shock takes about one cell on either side at any strength.
- **The sensor in the iterations.** κ follows the fields and the fields
  follow κ: a face at the edge of a shock can go on and off in a cycle of
  two iterations. In a steady run κ is therefore under-relaxed by 0.5
  between iterations (without it the nozzle at 0.5 p₀ ends in a cycle).
  Within a time step κ only grows from one outer iteration to the next
  (the first one takes it from the fields): the outer iterations of a
  step then converge with a fixed κ. Without it six of the 680 steps of
  the Sod tube and every sixteenth step of the Lax tube ended in such a
  cycle, the mass account of the step open at 10⁻⁶ to 10⁻⁵ (BAL001); a
  relaxation of 0.5 was not enough there.
- **Why this form (the flux study).** The compression alone as a sensor
  smears weak shocks over ten cells and would act in a shear layer on a
  mesh that is not aligned with it; the pressure switch alone leaves 3 to
  10 % overshoot with a threshold of 0.02 and smears the rarefaction of
  the Sod tube with 0.005; the full speed |u_n| + c gives shocks of 10 to
  14 cells. The Rhie–Chow pressure term was left as it is: the two
  published scalings of section 3.2 were not compared, since the shock
  flux removes the ringing they were to be judged by (open; the term is
  the one of AS1, checked by V1 and V6). The nozzle of V3 on 120 cells
  (shock offset in cells; cells that differ by more than 2 % of the jump;
  overshoot behind the shock in % of the jump; iterations):

  | Back pressure / p₀ | Mach in front | pressure-based | hybrid |
  |---|---|---|---|
  | 0.5 | 2.46 | +0.35; 6; 21.9 %; 409 | +0.20; 6; 2.5 %; 456 |
  | 0.6784 | 2.07 | +0.29; 7; 19.8 %; 391 | +0.05; 5; 1.3 %; 416 |
  | 0.85 | 1.70 | +0.32; 7; 17.2 %; 472 | +0.08; 4; 0.8 %; 427 |
  | 0.95 | 1.40 | +0.33; 8; 15.4 %; 673 | −0.16; 6; 0.9 %; 616 |

  The shock flux acts on 8 of the 119 interior faces (at most 12 during
  the run); the mass flow of the two forms is the same to 6·10⁻⁶. The
  plane nozzle (2880 cells) converges in 932 iterations against 648, with
  the shock flux on 90 of its 5564 faces (with `[solver.pressure]
  max_iter = 1000` since stage AS4b, section 9.10).
- **Shock tubes (V2).** `[analytic] type = "shock-tube"` is the exact
  Riemann solution (Toro 2009, chapter 4; the five star states of his
  table are reproduced by the Rust and by the Python implementation) as
  start field and reference. Four tubes of 400 cells, BDF2, compared at
  the end time with `tools/plot/shock_tube_exact.py` (mean errors of
  density, velocity and pressure over the largest density, sound speed
  and pressure; shock offset in cells; overshoot in % of the jump):

  | Tube | hybrid | pressure-based |
  |---|---|---|
  | Sod (pressure ratio 10) | 0.0026, 0.0050, 0.0020; +0.02; 1.7 % | 0.0024, 0.0038, 0.0018; −0.54; 34.1 % |
  | Lax (moving left state) | 0.0135, 0.0027, 0.0029; +0.01; 6.5 % | 0.0123, 0.0021, 0.0028; −0.46; 27.2 % |
  | Two rarefactions (Mach 0.845 apart) | 0.0035, 0.0049, 0.0035; no shock | 0.0040, 0.0056, 0.0038 |
  | Strong (pressure ratio 30) | 0.0025, 0.0066, 0.0016; +0.06; 6.2 % | 0.0027, 0.0062, 0.0019; −0.24; 28.1 % |

  The shock flux acts on 9 to 11 of the 399 faces (at most 14; in the
  tube without a shock weakly on 4, at the inner ends of the
  rarefactions). The closed Sod tube keeps its mass to 3·10⁻¹⁰ and its
  total energy to 5·10⁻¹⁰ J of 1.9 J (after stage AS4c); the mass account of every step
  of the four tubes closes to 3·10⁻⁹. The mean errors are those of the
  contact surface (five to eight cells wide with both forms) and of the
  corners of the rarefaction, where both forms are the same scheme; the
  shock flux changes the shock: its place and the overshoot behind it.
- **Low Mach number (V6).** The lid cavity of V6 with `flux = "hybrid"`
  is the pressure-based run bit for bit: no face is marked, `CMP008` is
  not raised.
- **Outputs.** The cell field `flux_blending` (the largest κ of the faces
  of a cell); `flow.json` `density.compressible.flux`,
  `blending_threshold`, `shock_faces`, `shock_faces_max`; the note
  `CMP008` in the limitations of the run; the feature row
  `compressible.hybrid_flux`. Pictures: `tools/plot/shock_flux.py`.
- **Found: the outer iterations of a time step at a shock.** With both
  flux forms the outer iteration of a PISO step converges slowly at a
  shock (a factor of about 0.5 per iteration at first, then 0.8). Three
  iterations without relaxation, the setting of the smooth cases, run to
  the end with the shock of the Sod tube 20 cells from its place and the
  mass account of the steps open at 3·10⁻⁴ (BAL001); four to six fail
  with a negative pressure (CMP003); eight run with a mass drift of 5 to
  8·10⁻⁴. The tubes run with `[solver.momentum] relaxation = 0.7` and up
  to 25 outer iterations
  (`outer_tolerance = 1e-8`; 22 on average in the Sod tube, 25 in every
  step of the Lax tube). More pressure correctors do not help. With the
  same settings the pressure-based flux leaves steps of the Lax tube
  open at 10⁻⁷ (BAL001). This is the cost of the segregated energy
  coupling of section 9.3 at a shock (risk A3); it is not worked on
  without the maintainer's go. **Replaced by stage AS4c (section 9.8):**
  the cause was found there, the velocity lagged the density by one
  outer iteration, and the numbers of this paragraph are those before
  its fix. Since then three iterations without relaxation leave the
  shock in its place, and the tubes converge without relaxation in 13 to
  17 iterations per step.
- **Limits found.** A start with a vacuum between two rarefactions (Mach
  2.7 apart: Toro's test 2; Mach 1.27 fails too), a pressure ratio of 10⁵
  (Toro's test 3) and a ratio of 100 at one temperature fail in the first
  steps with a negative pressure (CMP003); the likely cause, not
  examined further, is that the pressure correction takes the density
  change as linear in the pressure change. A ratio of 30 at one
  temperature needs a
  relaxation of 0.5 and up to 30 outer iterations (none since AS4c:
  section 9.8). The cases of V2 are
  therefore the moderate ones of the table; section 5 says the same for
  shocks above about Mach 3.
- **Open.** 6 to 7 % of the jump stay as an overshoot behind the shocks
  of the Lax tube and of the ratio 30; the two-rarefaction tube keeps
  start-up wiggles of the velocity in its middle. The observed order at a
  shock and the entropy condition of V2 are not measured. The coupled
  algorithm with the shock flux has no check. The shock flux has no code
  for faces between ranks and no device kernels: several ranks and a GPU
  backend are refused for the whole all-speed form until AS4d and AS5
  (CMP001). The pressure switch has no check on a stretched or an
  unstructured mesh. Whether `"hybrid"` becomes the default is the
  maintainer's decision.
- **Moved.** The wedge and the expansion corner (V5) to a stage of their
  own, AS3c: they need a supersonic inflow, where all quantities are
  given at the boundary, and AS3 built none.

### 9.6 Stage AS3c as built (2026-12-05)

A `velocity-inlet` takes the static pressure of the gas that enters,
`pressure`: the supersonic inflow. With it the wedge and the expansion
corner of check V5 run against their exact solutions. Without the key
every case is the one of AS3b bit for bit, but for steady runs with the
hybrid flux that stall for 200 iterations (the hold below).

- **The supersonic inflow.** Where gas enters faster than sound, all
  three waves run into the domain and none comes back: the boundary must
  give the whole state. A velocity inlet with `pressure` does: the
  velocity and the temperature as before, and a fixed pressure on its
  faces (the faces of a pressure boundary in the pressure equation, with
  the mass flux of the given velocity and of the density ρ(p, T) of the
  given state). The value is an absolute pressure like every pressure of
  the file (D239); a fluid part whose only pressure value it is takes its
  operating pressure from it. A velocity inlet without `pressure` stays
  what it was, the subsonic inflow whose pressure comes from the cells.
- **What is checked.** With every update of the boundary values the run
  computes the Mach number of the inflow normal to each face,
  M = −u_b·n̂/√(γ R T_b), which the given velocity and temperature fix
  alone. An inlet with `pressure` and a face below M = 1 stops the run
  (`CMP011`, with the number of faces and the lowest Mach number): the
  pressure that arrives from the cells would contradict the given one. An
  inlet without `pressure` whose inflow is supersonic is listed
  (`CMP012`): on the wedge of V5 its pressure drifted to twice the
  intended one within 2000 iterations and the run did not converge.
  Without the all-speed form the key is refused.
- **The blending held (steady runs with the hybrid flux).** A weak
  oblique shock (Mach 2 at a wedge of 10°: Mach 1.27 normal to the shock)
  spreads over three cells of a mesh that is not aligned with it, and the
  pressure switch of its cells lies on the ramp of the blending function
  (section 9.5), not above it. The blending κ and the shock then drive
  each other: about 800 of the 970 marked faces change their κ in every
  iteration, in a cycle of about 22 iterations, and the residual stays at
  10⁻³ whatever the relaxation of κ (0.5, 0.1, 0.02, falling with the
  iteration count), with hysteresis of the thresholds, or with a
  relaxation that follows the residual. The rule that is built: when the
  largest residual of a steady run has not fallen below 0.9 times its
  lowest value for 200 outer iterations, and the marked faces are still
  largely the ones of 200 iterations ago (Σ min(κ, κ₀)/Σ max(κ, κ₀) ≥ 0.3;
  0.53 on the wedge), κ is held as it stands and the run converges with
  that fixed κ like a run with a given dissipation. If the held run stalls
  for another 200 iterations, κ is released again. The run says since
  which iteration κ is held (`CMP008`, `flow.json` `blending_held`). The
  nozzles of V3 do not stall and are not touched (with 100 instead of 200
  iterations the plane nozzle was held too early and then did not
  converge). The price: the held κ is a snapshot of the cycle, so the
  shock offset and the overshoot of the table below can change in the
  last digit shown with the iteration the hold falls on.
- **The pressure solve at supersonic speed.** Where the flow is
  supersonic the pressure equation is ruled by its convection term. The
  aggregation multigrid of the symmetric part (section 9.1) does not fit
  it: on the expansion corner BiCGStab with it takes three times as long
  as with the Jacobi preconditioner (19 s against 5.8 s), and on a finer
  mesh of the corner (120 × 80 cells) the solves stopped at the default
  limit of 100 iterations, unconverged and without a word, and the run
  diverged in its sixth iteration. The cases set `[solver.pressure] preconditioner =
  "jacobi"` and `max_iter = 300` (the Jacobi-preconditioned solve needs
  about as many iterations as there are cells along the flow). The run
  now counts the pressure solves that stop at their limit (`flow.json`
  `pressure_solves_at_limit`), and the error of a run that then fails
  (`CMP003`) names the count and the two settings. Since AS5 the solver
  chooses both itself and the cases no longer set them (section 9.11).
- **The wedge (V5).** `wedge_mach2.toml`: air at Mach 2, 300 K and
  101 325 Pa meets a wedge of 10° (slip wall; 90 × 60 cells of 16.7 mm,
  the mesh of `examples/meshes/wedge.py`; start from the potential flow).
  Exact (Anderson 2003; NACA Report 1135): a straight shock at 39.31°
  from the corner, behind it p₂/p₁ = 1.7065, T₂/T₁ = 1.1701, Mach 1.6406,
  the flow along the wedge. Compared with `tools/plot/wedge_exact.py` on
  a line across the flow at x = 1.4 m and a line along it at y = 0.4 m:

  | | hybrid | pressure-based |
  |---|---|---|
  | p₂/p₁, mean behind the shock | 1.7062 | 1.7019 |
  | Mach number, flow angle there | 1.6403, 9.999° | 1.6424, 9.944° |
  | Shock from its exact place (across, along) | +0.4 mm, +5.9 mm (0.02 and 0.35 cells) | −11.5 mm, +13.8 mm |
  | Largest pressure above p₂, of the jump | 9.3 % | 32.2 % |
  | Force on the wall against the exact 126.2 N (drag) and −715.9 N | +0.64 %, +0.94 % | – |
  | Outer iterations (run time) | 595, κ held from 286 (11 s) | 426 (7.5 s) |

  The mass flow is the given 8.170354 kg/s to round-off and leaves to
  3·10⁻⁹. The shock flux acts on 978 of the 10 650 interior faces. Both
  boundaries are listed as supersonic (inflow 60 of 60 faces; outflow 60
  of 60, `CMP006`: the outlet pressure is not imposed). Variants: a
  uniform start gives the same flow (597 iterations, overshoot 8.4 %);
  the coupled algorithm converges in 277 iterations (held from 222;
  1.7072, overshoot 11.0 %); 120 × 80 cells give 1.7063 and 8.0 %.
- **The expansion corner (V5).** `expansion_corner_mach2.toml`: the same
  stream past a corner that turns away by 10°. Exact: a fan of straight
  rays between the Mach lines at 30° and at 14.79° from the corner, in
  which the state follows the Prandtl–Meyer function; behind it p₂/p₁ =
  0.5480, T₂/T₁ = 0.8422, Mach 2.3848. The case has no shock and runs
  with the pressure-based flux (317 iterations, 5.3 s): behind the fan
  p₂/p₁ = 0.5421 (−1.1 %), T₂/T₁ = 0.8399, Mach 2.3910 (+0.26 %), the
  flow at −10.18°; mean differences on the two lines 0.015 p₁ in the
  pressure, 0.016 in the Mach number and 0.39° in the angle; the force on
  the wall +1.1 % and +1.2 % of the exact 80.75 N and 458.0 N. With the
  hybrid flux the numbers are the same (0.5422; 319 iterations): the
  shock flux acts on 80 faces at the corner and nothing is held. On
  120 × 80 cells the pressure behind the fan is 0.5434 (−0.8 %).
- **Outputs.** `flow.json` `density.compressible`: `supersonic_inflow`
  (boundary, faces, of), `inflow_without_pressure`, `blending_held`,
  `blending_releases`, `pressure_solves_at_limit`; the notes `CMP012` and
  the hold in `CMP008`; the error `CMP011`. `supersonic_outflow` no
  longer counts velocity inlets. Tools: `examples/meshes/wedge.py`,
  `tools/plot/wedge_exact.py` (the exact flows, the comparison of a run),
  `tools/plot/wedge_flow.py` (pictures).
- **Limits found.** The fan is too wide and not smooth behind: at 60
  cells across, its head is rounded over about seven cells, and behind it
  the pressure waves between 0.509 and 0.569 p₁ around the exact 0.548
  (the ripples leave the corner cell, whose Mach number is 2.53 against
  2.38). The limiters of the velocity gradient (`[solver.momentum]
  limiter`) do not remove them and stall the run at 5·10⁻⁶ to 9·10⁻⁶;
  without the limiter of the face density (`[compressible] limiter =
  "none"`) the run fails in iteration 39 (`CMP003`). Behind the corner
  of the wedge one row of cells at the wall keeps a Mach number of 1.72
  instead of 1.64 (the entropy the corner cell makes, carried along the
  wall), and faint streaks of Mach 1.62 to 1.66 run behind the shock. A
  tenth of the jump stays as an overshoot behind the weak oblique shock
  with the hybrid flux (0.8 to 2.5 % behind the normal shocks of V3): κ
  is 0.2 to 1 along it, not 1.
- **Open.** The observed order of the two flows on a sequence of meshes
  (two meshes only so far). A wedge with a detached shock, a stronger
  oblique shock (Mach 3 at 20°), a viscous wall and a turbulence model
  (AS8) have no case. The supersonic inflow has no check with a profile
  (expressions of x, y, t run through the same code but are not tested),
  none in a time-dependent run and none with the coupled algorithm in a
  test (the wedge runs with it). An inlet whose inflow is supersonic on
  some faces only is refused with `pressure` and listed without it; a
  boundary that switches by itself (a far field with Riemann invariants)
  is AS10. The automatic choice of the pressure preconditioner at
  supersonic speed (above).

### 9.7 Stage AS4 as built (2026-12-05)

The all-speed form runs on a deforming mesh (`[mesh_motion]` of stage
MS0: a displacement as expressions of x, y, z, t, or a motion bundle of
one epoch), and the first-law table of every all-speed case is now that
of the conserved total energy, with the work on moving walls as a row and
its check in every time step. On a mesh at rest the fields of every case
of the earlier stages are what they were.

- **Continuity and pressure equation.** A cell of a moving mesh holds
  d(ρV)/dt + Σ_f (ṁ_f − ρ_f Ḟ_f) = 0, with the volume of each time level
  and Ḟ_f the volume a face sweeps per time (stage MS0; Σ ±Ḟ_f = dV/dt
  of the cell exactly, the space conservation law of Demirdžić & Perić
  1988). What convects is the flux relative to the face, ṁ − ρ_f Ḟ_f.
  The storage of the pressure rows is ψ V a₀/Δt with the volume of the
  new level; their convection term takes the predicted relative flux and
  its upwind direction; the flux correction of a face is ṁ* (ψ/ρ)_u p′_u
  with u the upwind cell of the relative flux, and the grid flux is
  renewed with the density. The upwind-biased face density above Mach
  0.9, its limiter (3.2) and the sensor of the shock flux measure the
  Mach number relative to the face: a face that runs at the speed of the
  gas is a low-Mach face however fast both are.
- **Energy.** The source of the total energy (9.3) of a cell on a moving
  mesh is, per time step,

  q V = Σ_i b_i Vⁱ (pⁱ − p)/Δt − Σ_f (p_f − p_P) Ḟ_f − M dK/dt
        + Σ_i b_i (M − Mⁱ)(hⁱ − h + Kⁱ − K)/Δt − Σ_f ṁ_rel (K_f − K_P) + viscous work,

  with the old levels i, their weights b_i of the time scheme, M = ρV and
  K = ½|u|². The first two terms are d(pV)/dt less the work of the
  pressure on the faces of the cell, Σ p_f Ḟ_f: the pressure of an inner
  face is the interpolated one, that of a boundary face the pressure of
  the boundary. A uniform pressure gives zero to round-off because the
  swept volumes add up to the change of the volume. At a wall that moves
  with the mesh the relative flux is zero and p_f Ḟ_f is the work of the
  wall on the gas.
- **The ledger.** While it builds the source, the solver sums its parts
  (`compressible::EnergyParts`): d(pV)/dt and d(MK)/dt of the domain, the
  time-level terms of the enthalpy, and per boundary face the work of the
  pressure on a moving face, −p Ḟ_f, the kinetic energy the flow carries
  in, −ṁ K_f, and the viscous work. With the continuity closed, the
  source is exactly the sum of those parts, so the heat balance of the
  temperature equation (conduction + convected enthalpy + sources =
  storage) is the first law of E = Σ V (ρ (h + ½|u|²) − p), the total
  energy of the gas. The heat balance carries the parts
  (`scalars[].energy.total_energy`), and the first-law table reads:
  E_in and E_out the conduction, the enthalpy and the kinetic energy that
  cross the boundaries; E_source the heat sources of the case; E_work the
  rows `work on the moving wall` and `viscous work` per boundary; dE/dt
  the rows `enthalpy`, `kinetic energy` and `pressure, −p V`. The kinetic
  energy that friction and the scheme turn into heat stays inside E and
  is listed, not summed. The balance is what the outer iterations left
  open, measured against the largest row (in a closed tube with a shock
  the three parts of the content move 94 W between them while nothing
  crosses the boundary) and against what the cells exchange between the
  parts, Σ |q| V of the source of the total energy (listed inside as
  `exchange between the parts, Σ |q| V`): in a weak sound pulse the
  compressed and the expanding cells cancel in every row, 10⁻⁹ W from
  cells that exchange 0.43 W, and the 5.6·10⁻¹¹ W that three outer
  iterations leave would read as 4.6 % instead of 1.3·10⁻¹⁰ (the sound
  pulse of stage AS1 showed it in the whole check script). The check of
  every time step (BAL004) is on for
  the all-speed form; the check for a negative numerical dissipation of
  the kinetic energy (BAL003) stays off, because a gas that expands is
  not a scheme that adds energy.
- **A defect of stage MS0, found and fixed.** With a density that varies
  (the low-Mach form of stage 7c as well) the grid mass flux ρ_f Ḟ_f was
  renewed only when the density was, so the first outer iteration of
  every time step convected with the absolute flux. A uniform stream
  through a moving mesh did not stay uniform: a residual of 7·10⁻³ in the
  first step and ±90 Pa. `Flow::grid_step_start` now sets the grid mass
  flux with the density of the level before. Cases with a constant
  density never had the defect; variable-density cases on a deforming
  mesh change within the tolerance of their outer iterations
  (docs/pitfalls.md, "Moving meshes with the all-speed form").
- **Checks.** V7 (section 10), four cases with exact solutions:
  `compressible_moving_mesh_free_stream.toml` (V7a),
  `compressible_piston_adiabatic.toml` (V7b),
  `compressible_piston_shock.toml` (V7c) and
  `compressible_piston_expansion.toml` (V7d); the tests
  `compressible::uniform_stream_on_a_swinging_mesh_stays_uniform`,
  `closed_piston_follows_the_isentrope`,
  `piston_work_is_the_change_of_the_total_energy`,
  `pushed_piston_drives_the_exact_shock`,
  `pulled_piston_leaves_the_simple_wave`,
  `bundle_of_several_epochs_is_refused` and the unit test
  `first_law::tests::total_energy_lists_the_work_on_the_moving_wall`.
  Tools: `tools/plot/piston_exact.py` (the exact shock, the exact simple
  wave for any path of the piston, the isentrope, the comparison of a
  run), `tools/plot/piston_flow.py` (pictures). Gallery and recipe 397j.
- **Found.**
  - A piston whose velocity jumps at t = 0 leaves an error in the cells
    next to it that does not go away: the first three cells of the pushed
    piston stay 13, 11 and 9 K too warm and the first is 8 m/s slower
    than the piston; a piston pulled away at once leaves its first cell at
    −115 instead of −150 m/s and 8 K too warm. The cells at the piston
    move with the gas, so nothing is convected through them, and the
    pressure, which is right there, does not correct them. It is the wall
    heating of Noh (1987); only heat conduction (real or artificial)
    removes it. The check of the expansion therefore starts its piston
    smoothly (the simple wave is exact for any path), and the shock check
    reads the plateau away from the piston and reports the first cell.
  - The sum of the steps of a run (the column of the first-law table in
    J) is Σ Δt × the rates at the ends of the steps. With BDF1 the storage
    of a step is the change of the content over the step, so the sum is
    the difference of the total energy between end and start to round-off
    (test `piston_work_is_the_change_of_the_total_energy`). With BDF2 the
    rate at the end of a step is not that difference, and the sum is off
    by half of (last change − first change): 0.30056 J against 0.30021 J
    for the compression of V7b. Every step closes; the table of the run
    closes; the comparison with the state needs BDF1.
  - The time step with the shock needs 30 outer iterations here: with 25
    the mass account of a few steps stays open at 3·10⁻⁸ (BAL001). (Not
    since stage AS4c, section 9.8: 25 are enough, and without the
    momentum relaxation the steps take 15 iterations on average instead
    of 23.)
  - On the swinging mesh the faces move at up to 377 m/s through gas at
    100 m/s: the flow relative to 36 faces is supersonic, their density is
    the upwind-biased one and the limiter note (CMP004) is printed. The
    uniform state is kept all the same.
- **Moved.** The restart of the all-speed time levels, several ranks and
  the vessel V8 to a stage of their own, AS4c: none of them needs the
  moving mesh, and the stage with the moving mesh and its ledger is
  complete without them. The refusals (CMP001) name the stage.
- **Open.** A motion bundle of several epochs is refused with the
  all-speed form (CMP001): the hand-over at an event carries the density
  levels of the low-Mach form, not the pressure and the kinetic energy of
  the old level (the engine track); a bundle of one epoch goes through the
  same code as a displacement but has no case of its own. No case has a
  boundary with through-flow that moves (an inlet on a moving face), a
  moving wall with heat transfer, or friction at a moving wall as a
  number (the viscous work is checked on the lid cavity of AS2 only). The
  parts of the ledger are summed on one rank (ranks: AS4d). The observed
  order in space of V7c and V7d is not measured (one mesh each). The
  wall heating above has no remedy in the code.

### 9.8 Stage AS4c as built (2026-12-05)

A run of the all-speed form continues from a restart file bit for bit,
time-dependent or steady, and time steps start from a steady file. Two
defects showed on the way and are fixed: time steps with a shock in
supersonic flow diverged in their outer iterations, and a closed steady
domain that went on in time steps failed with a false mass alarm. The
vessel that empties through the choked nozzle (V8) is the check of the
stage. On the cases of the stages before, converged steps have the same
solution as before (the corrector below changes the path of the outer
iterations, not their fixed point); their numbers moved in the last
digits shown.

- **Restart.** Beside the fields, the density levels and the swept
  volumes of a moving mesh, the restart file holds what the all-speed
  form cannot rebuild from them (`restart::AllSpeedRestart`, datasets
  and attributes `all_speed_*`, docs/interfaces.md): the pressure and
  ½|u|² at the start of the last step (level n − 1 of the total energy
  with BDF2); the part of the mass flux that is the shock flux (the
  relaxation and the time-step term of the next face flux leave it out);
  in a steady run the blending factor κ per face, the κ of the stretch
  that is watched and the iteration from which it is held (9.6); the
  Mach numbers of the inflow through total-pressure boundaries; the mass
  of the start state, which a steady closed domain keeps; the
  non-symmetric pressure matrix of the last multigrid setup, from which
  the hierarchy is rebuilt (a setup is kept for several steps, so the
  file is usually written between two setups). After the load the
  boundary coefficients of the temperature are put back
  (`Scalars::load_boundary`): the density of a boundary face follows the
  temperature of the face, which at a total-pressure inlet is the static
  temperature of the last iteration, not the given total one. A file
  that the all-speed form did not write is refused (CMP001): its
  pressure is not the local pressure of the gas.
- **Time steps from a steady file.** `[run] restart` with a `[time]`
  table starts from the steady solution as from start fields: the
  density follows the loaded pressure and temperature, its mass is the
  start mass of the run, and the inflow begins with the Mach numbers of
  the file. Those were not restored at first: the first step of the
  nozzle took 59 % more mass through its inlet, and the wave needed 200
  steps to die. With them the steady nozzle with its shock stays what it
  is (mass flows within 4·10⁻⁸ after 20 steps of 2 µs). The pressure
  correction must not be under-relaxed in a time step: the 0.3 of the
  steady case leaves the continuity of a step open at 3·10⁻³, so the
  continued case sets `[solver.pressure] relaxation = 1.0`.
- **The velocity keeps the momentum of the cell.** The time term of the
  momentum equation is conservative, (a₀ ρ u − Σ_i b_i ρⁱ uⁱ) V/Δt, so
  the predictor gives the velocity that belongs to the density of that
  moment. The pressure correction then changes the density (ρ′ = ψ p′),
  but the corrector changed the velocity by −D ∇p′ only: until the next
  predictor the cell had the new density with a velocity of the old one,
  and the kinetic energy in the total energy was that of a momentum the
  cell did not have. For small changes δp/p, δρ/ρ, δu/u of one cell
  whose time term dominates, the outer iteration is a linear map with
  the eigenvalue λ = −(g + √(g² + 4g))/2, g = (γ − 1) M²: |λ| > 1 above
  Mach 1.12, a factor of 2.3 per iteration at Mach 2. Where the flow is
  smooth, the changes are small and the iteration ends before it shows;
  at a shock that moves through supersonic flow it did not (the wedge at
  Mach 2 continued in time steps grew by 1.3 to 1.4 per iteration with a
  momentum relaxation of 0.7; the model gives 1.42 at Mach 1.9). Now,
  after the density has followed a pressure correction, the velocity of
  each cell is divided by 1 + σ ρ′/ρ, with σ = a₀ ρ d/Δt the share of the
  time term in the diagonal of the momentum row (d the coefficient of
  the corrector; σ → 1 for small steps, 0 in a steady run, where nothing
  changes). With σ = 1 the cell keeps ρ u exactly and the map above has
  only zero eigenvalues (`Flow::compressible_momentum`, called from
  `corrections` of the segregated algorithms; the coupled algorithm is a
  steady one and has no time term). Measured: the wedge from its steady
  file runs 100 steps of 2 µs and stays; the nozzle starts from its start
  fields in time steps of 2 µs with either flux; the outer iterations
  converge by about 0.6 per iteration (wedge, vessel) and 0.3 (Sod tube).
- **What this changes for shocks (9.5, 9.7).** The tubes and the pushed
  piston keep their settings (momentum relaxation 0.7, 0.5 for the
  pressure ratio of 30) and their results. Without the relaxation and
  with the same tolerance of 10⁻⁸ they now give the same errors with
  fewer outer iterations per step: 12.7 instead of 21.6 in the Sod tube
  (L2 error 3.6515·10⁻² against 3.6516·10⁻², 11 s instead of 19 s),
  15.9 instead of 23.1 in the Lax tube, 17.0 instead of 30 (every step
  at its limit) at the pressure ratio of 30, 14.9 instead of 22.6 for
  the pushed piston, which no longer needs 30. Three iterations without
  relaxation leave the shock of the Sod tube in its place (L2 error
  3.70·10⁻²), but the steps stay open at 3·10⁻⁴ (BAL001, and the run
  fails with the mass that left); six close them to 3·10⁻⁶. A step with
  a shock still has to be converged with a tolerance; it no longer needs
  the relaxation below an acoustic Courant number of about 3. Above it
  the relaxation is still needed: the vessel below fails without it at a
  step of 5 µs (a number of 6.5 across its throat cells) and runs with
  0.7 at 10 µs.
- **The continuity of a closed domain.** The report measures the mass
  that the steps left open, (storage + net boundary flow), against the
  largest of the boundary flows and of the storage Σ |V ∂ρ/∂t|. A closed
  steady flow that goes on in time steps has neither: the lid cavity
  from its steady file read −1.5·10⁻³, round-off against nothing, and
  failed ("net mass flow out of the domain"). For a domain without a
  pressure boundary the scale now includes the mass flow that circulates,
  Σ ρ |u| V/L with L the largest extent of the domain along an axis; the
  cavity reads −1.2·10⁻⁸.
- **Several ranks are refused cleanly.** `[run] rank_count`, `--ranks`
  and `[run] ranks` with more than one rank stop with CMP001 before the
  run (with `rank_count` or `--ranks` such a run started and failed at
  its output). The message names stage AS4d.
- **Check V8** (section 10): `vessel_emptying_nozzle.toml` on the mesh
  `nozzle_vessel.su2` (`examples/meshes/nozzle.py --vessel`: a vessel of
  0.1 m in front of the nozzle of V3, joined with its slopes, one row of
  180 cells); the test
  `compressible::vessel_empties_through_the_choked_nozzle` (8 ms of the
  case). The reference is exact for a vessel at rest that expands along
  its isentrope into a choked throat; the tool
  `tools/plot/vessel_exact.py` has the law, the volume of the mesh in
  front of the throat (the converging part counted with ρ/ρ₀ of the
  area–Mach relation) and the comparison of a probe;
  `tools/plot/vessel_emptying.py` draws the pictures. Gallery and recipe
  397k.
- **Tests.** `compressible::restart_continues_bit_identically` (the
  sound pulse, the same with ten times the step so that the multigrid
  is rebuilt from its matrix, an adaptive step, the open tube with its
  non-reflecting ends, the Sod tube with the hybrid flux, the pushed
  piston on its moving mesh), `steady_restart_continues_bit_identically`
  (the wedge after its blending was held, the nozzle with its
  total-pressure inlet, the closed cavity with SIMPLEC and with the
  coupled algorithm), `time_steps_start_from_a_steady_restart`,
  `restart_file_of_another_form_is_refused`, the ranks in
  `compressible_settings_are_checked`. The check script runs three of
  the comparisons from the command line as well
  (`tools/check/restart_continues.py`: a run, the same run from a file
  written on the way, the bytes of `restart.h5` and `fields.vtkhdf`).
- **Found.**
  - The file of the end, `restart.h5`, is written after the update of
    the output; a file written on the way, `restart_NNNNNN.h5`, before
    it. The two differ in a few datasets for the same step: compare end
    states with end states.
  - On the row of 180 cells the multigrid-preconditioned BiCGStab took
    92 % of the time of the vessel run (512 000 iterations in 57 000
    solves); with `[solver.pressure] preconditioner = "jacobi"` and
    `max_iter = 300` the same results come ten times faster (13 s
    against 128 s for 10 ms). The case sets it by hand, as the wedge of
    9.6 did; since AS5 the solver finds it itself (section 9.11).
  - A valve that opens at once leaves a ringing in the vessel (a period
    of 0.75 ms, the acoustic time of vessel and contraction, ±1.3·10⁻³
    of the pressure at 4 ms, 2·10⁻⁴ in the last millisecond): the law
    is compared from 4 ms on. The start costs the vessel 0.8 ms against
    the law from t = 0 (the pressure is 2.1 % above it later on).
  - The mass flow through the outlet is 1.7 % below that of the choked
    throat while the shock walks upstream: the gas between throat and
    shock grows. It is not a check of the throat flow.
  - The remaining factor of 0.6 per outer iteration at a shock is the
    segregated coupling of energy and pressure (risk A3). Not worked on.
  - Not every step of the pushed piston (V7c) reaches its tolerance of
    10⁻⁸: 36 of the 700 steps stop at the limit of 30 outer iterations
    (12 without the momentum relaxation), with their mass account below
    the warning level. (Since AS5 the case allows 40: 7 steps reach the
    limit; with 30 the account of a step ended between 3·10⁻⁹ and
    9·10⁻⁹ depending on the last bits, and a GPU run went above the
    10⁻⁸ of BAL001, section 9.11.) What is left moves the shock by a few hundredths
    of a cell: it stood −0.06 cells from its place with the settings of
    the case (−0.005 with the 40 iterations of AS5, −0.045 with the
    speed of the piston changed in its last bit), −0.02 with at most 25 iterations, −0.08 without the
    relaxation, and the work of the piston is 0.378565, 0.378563 and
    0.378558 J. Before the corrector the case read +0.03 cells and
    0.378561 J. The band of the test is half a cell.
- **Moved.** Several ranks to a stage of their own, AS4d: the shock flux
  and the sensor have no code for faces between ranks, the parts of the
  ledger are summed on one rank and the restart section is written by
  one rank. None of it is needed for the restart or for V8, and it is a
  stage with its own checks (every case of V1 to V8 on two and four
  ranks against one).
- **Open.** A restart file is not read by a run with another number of
  ranks (AS4d; done since, section 9.9). A file with another renumbering of the cells is mapped
  by identity, the multigrid matrix is dropped and the continuation is
  not bit-identical (as for every restart). A motion bundle of several
  epochs is still refused (9.7). The time when choking ends in V8 (27.8
  ms, at 102.0 kPa in the vessel) is computed, not run: the case stops at
  20 ms, and the law ends there by its own assumption. The vessel has no
  check with the pressure-based flux, with friction or in three
  dimensions.

### 9.9 Stage AS4d as built (2026-12-05)

The all-speed form runs on several ranks, and every rank computes the
bits of its cells in the run on one rank (D93). The check built into the
solver (`[run] ranks = [2, 4]`) finds the bits of one rank on two and on
four ranks, and the restart file gathered from four ranks has the bytes
of the file of one rank, for fourteen cases: the filling tube, the tube
filled by a mass flow, the sound pulse in a closed and in an open tube,
the Sod tube (40 steps and all 680), the Lax tube (200 steps), the lid
cavity, the tone burst in the box, the nozzle with its shock with both
fluxes, the plane nozzle, the wedge and the expansion corner at Mach 2,
the gas film with the coupled algorithm and the vessel (30 steps). Runs on
ranks (`[run] rank_count`, `--ranks`) write every output file byte for
byte as one rank, `flow.json` but for its timings: the history or the
residuals, `balance.csv` with the first-law table, `heat.csv`,
`boundaries.csv`, `forces.csv`, the lines, `fields.vtkhdf` and
`restart.h5`, for the Sod tube, the hybrid nozzle, the box, the vessel,
the cavity, the wedge, and on a moving mesh the closed cylinder, the
swinging free stream and the pushed piston. A restart file written on
four ranks continues on two and on one to the bytes of the run on one
rank that was not interrupted (the Sod tube, the pushed piston on its
moving mesh, the steady nozzle).

- **Per-cell sums in the order of the whole mesh.** On ranks every own
  cell lists its faces in the order of the faces of the whole mesh, so a
  sum over the faces of a cell has the bits of one rank, while a loop
  over the faces that adds to owner and neighbour does not (the parts
  arrive in another order in two and three dimensions). The loops of the
  reconstruction (gradient and limiter of the face density and of the
  kinetic energy), of the source of the total energy and its rate on a
  moving mesh, of the shock energy and of the pressure switch and the
  squeeze of the shock sensor now compute the part of every face once
  and add it per cell (`add_by_cell`). On one rank the order is the
  order of before, and the results did not change in any bit.
- **Halo.** A face between two ranks needs the reconstruction of the
  cell of the other rank: the gradient (three components) and the
  limited value of ρ and of the kinetic energy, the pressure switch and
  the squeeze of the sensor, the temperature. They go through a cell
  buffer of the state (`State::scratch`, allocated on ranks only) and the
  halo exchange of the device. A deforming mesh rebuilds the solver on
  ranks in every step: the state takes the buffer of the new solver
  (`State::moved`), and the temperatures of the hand-over carry their
  halo.
- **Sums and decisions of all ranks.** The five sums of the total-energy
  source, the overlap of the residual, the continuity sums and counts of
  the run record, the start mass, the mass storage of the balance and
  the total energy that enters are exact sums over all ranks; extremes
  (pressure range, dominance, acoustic Courant number, extent of the
  domain) are those of all ranks. Every decision that changes the run or
  comes before a collective call is taken on the values of all ranks:
  the upwind-biased face density on or off, the shock flux kept in the
  restart, the change of the pressure matrix of the coupled algorithm,
  the hold of the blending, the supersonic inflow (CMP011 over the faces
  of all ranks).
- **Restart and output.** The rank check writes the section `all_speed_*`
  and the density levels and reads them back on every count; the output
  fields of the form (`mach`, `flux_blending`, …) are gathered into the
  field file; the first-law table of the total energy with its rows of
  wall work, convected kinetic energy and viscous work is summed over the
  boundary faces of all ranks.
- **Refusals lifted.** `[run] ranks`, `[run] rank_count` and `--ranks`
  run with `density = "compressible"`; `compressible::validate_ranks` is
  gone. Only the CPU runs on ranks, as for every form.
- **Check script.** `tools/check/ranks_same.py` runs a case from the
  command line on one rank and on the given counts, compares every
  `.csv`, `.vtkhdf` and `.h5` file and continues the restart file of the
  largest count on one rank and on the smallest count. Four steps of
  `tools/check/all_speed.py` use it: the Sod tube on 2 and 4 ranks with
  the restart of step 80, the pushed piston on 2 and 4 with the restart
  of step 60, the steady nozzle with the hybrid flux on 2 and 4 with the
  restart of iteration 150, and the new case `ranks_run_wedge_mach2.toml`
  on its three ranks, judged against the exact oblique shock too
  (1.7062 times the pressure, exact 1.7065). The script has 53 steps.
  Gallery and recipe 397l; `tools/plot/wedge_ranks.py` draws the Mach
  number with the cuts between the ranks.
- **Tests.** `compressible::ranks_find_the_bits_of_one_rank` (the rank
  check of eight shortened cases: the Sod and the open tube, the tube
  filled by a mass flow, the box, the hybrid nozzle, the wedge, the
  cavity, the gas film), `run_on_ranks_writes_the_files_of_one_rank`
  (the Sod tube on 1, 2 and 3 ranks with a restart written on three
  ranks and continued on two and on one; the closed cylinder on its
  moving mesh with the row `work on the moving wall`; the hybrid nozzle),
  and `compressible_settings_are_checked`, which now expects the ranks to
  be accepted.
- **Found.**
  - A periodic face is stored once on each side and listed by its owner
    only; the loops over the faces added its neighbour part twice in the
    reconstruction, the energy source and the shock sensor. The
    all-speed form refuses periodic meshes (ENE006), so nothing showed;
    the per-cell sums are right for them when they come.
  - `phys.mass_rate`, the mass storage of the balance with a variable
    density, was the sum of one rank: on ranks the mass account of the
    balance read −6.7·10⁻³ instead of −3·10⁻⁹. It is the exact sum over
    all ranks now, for the low-Mach variable density as well.
  - `Grid::cell_sum` (motion.rs), the swept volume per cell of a
    deforming mesh, looped over the faces and indexed cells of other
    ranks: a variable density on a deforming mesh had never run on
    ranks. It sums per cell now, for the low-Mach form as well.
  - A decision taken by one rank before a collective call stops the run:
    "gather: the parts do not match" when one rank kept a shock flux and
    the other did not, a panic "expected i64 values from 2" when one
    rank found its pressure matrix changed. Every such decision is now
    taken on all ranks.
  - The mapping of the restart fields reset a failed multigrid setup
    (`Some(false)`) to none, so the file of several ranks differed from
    that of one rank in one attribute. It keeps the flag now.
  - Ranks cost time on small meshes: each outer iteration exchanges
    about ten small halos more than the low-Mach form and adds a few
    sums over all ranks. The Sod tube of 400 cells takes 4 s on one
    rank, 22 s on two and 41 s on four, the wedge of 5400 cells 12 s on
    one and 18 s on three (threads as ranks, 4 cores). Not tuned: it is
    solver-speed work and waits for the maintainer's word.
- **Open.** The ranks ran as threads of one process; a build with the
  `mpi` feature was not run with the all-speed form (it uses the same
  calls of the communicator). The built-in rank check refuses a
  deforming mesh, as for every form: the moving-mesh cases were checked
  by runs with `--ranks`. Time steps started from a steady file were
  checked on one rank only (9.8). A motion bundle of several epochs is
  still refused (9.7). A GPU run is one rank (section 9.11).

### 9.10 Stage AS4b as built (2026-12-05)

A gas of the all-speed form can follow a cubic equation of state:
`density = { form = "peng-robinson", critical_temperature, critical_pressure,
acentric_factor }` or `form = "soave-redlich-kwong"` on the fluid's
material, with `[energy] density = "compressible"`; the material's
`specific_heat` is the ideal-gas part c_p^ig(T). One gas, no mixture.
Checks V15 (a) to (c) hold; V15 (d) and the property tables moved (below).

- **Kernel.** `foehncraft_kernels::cubic` (one gas, both equations): the
  root of the cubic in Z of the lower Gibbs energy, the density and its
  derivatives (∂ρ/∂p)_T and (∂ρ/∂T)_p, the departure functions of the
  enthalpy, the entropy and the heat capacities from the residual
  Helmholtz energy, the speed of sound √((c_p/c_v)/(∂ρ/∂p)_T), the
  Joule–Thomson coefficient; `gas_state` has no state where the stable
  root is the liquid one (of three roots the smallest, or a single root
  below the critical temperature with a volume below the critical one). It takes the cubic roots and Ω constants of
  the spray kernel `realfluid` and the in-house `exp`, `ln` and `sqrt`
  (bitwise on CPU and GPU, D93 (6)); the mixture kernel of the sprays was
  not reused, because the flow needs the stable root of one gas and the
  Soave–Redlich–Kwong equation beside Peng–Robinson. The low-Mach form
  takes the equation at the operating pressure, ρ(T).
- **The all-speed form with a real gas.** ρ(p, T) in every cell and on
  every boundary face; ψ = (∂ρ/∂p)_T in steady runs and the isentropic
  1/(ρ c²) of a time step; an effective γ = ρ c²/p in the state, so that
  every place that computes √(γ p/ρ) (Mach number, acoustic Courant
  number, the shock sensor and the wave speed of the shock flux, the
  fields) has the speed of sound of the real gas; the isentropic
  temperature change of a time step with the real (∂T/∂p)_s (Heun's
  step). Inlets with a total pressure find their static state on the
  isentrope of the real gas (`real_gas::Total`: the entropy of the total
  state, the sonic point, bisection in ln p, the Mach number
  under-relaxed as for the ideal gas); outlets compute their total
  pressure with the isentropic exponent of the real gas (Kouremenos &
  Antonopoulos 1987).
- **Energy.** The temperature equation stores and convects h_s(T) with
  the c_p of the real gas in ρ c_p and in its face heat capacity flux
  (the ratio c_p/c_p^ig per cell with its halo); its h-form correction
  (D150) keeps the residual in h_s. The departure h − h^ig is explicit in
  the source of the total energy: its storage over the time levels and
  its convection Σ ṁ (h_dep,f − h_dep,P), the face value at the upwind
  temperature and the reconstructed pressure (the second-order part of
  the temperature comes with the real c_p already). The shock flux
  carries h with its departure. The first-law table of the total energy
  has two rows more, `real-gas enthalpy departure` (storage) and
  `real-gas enthalpy departure convected` (per boundary), and is checked
  in every step (BAL004). `flow.json` lists the equation, its critical
  data and the range of the compressibility factor (`density.compressible.real_gas`);
  the field `compressibility_factor` joins the fields of section 8, and
  `sound_speed`, `total_enthalpy` and `entropy` have the departure
  functions. The error norms of `[analytic] type = "shock-tube"` (an
  ideal-gas solution) are not computed for a real gas: its table holds
  the start states only.
- **V15 (a), (b).** The kernel tests: the derivatives against centred
  differences of the equation (10⁻⁷ for the density), the critical point
  of the equation, the dilute limit, the stable root; against the NIST
  Chemistry WebBook (reference equations of state, read 2026-12-05;
  `docs/verification/DATA_SOURCES.md`, section 3o) nitrogen (126 to
  300 K, 5 to 20 MPa) and carbon dioxide (350 to 500 K, 10 MPa) within
  3 % in density, 5 % in the speed of sound (Peng–Robinson; up to 8 %
  with Soave–Redlich–Kwong) and 14 % in the Joule–Thomson coefficient,
  n-dodecane at 700 K within 15 to 20 % in density and 18 % in the speed
  of sound.
- **V15 (c).** Exact solutions of the same equation of state in
  `tools/plot/real_gas_exact.py` (Python only; Colella & Glaz 1985 for
  the Riemann problem of a general gas). CO₂, Peng–Robinson, c_p^ig =
  900 J/(kg K), 10 MPa and 420 K against 2 MPa and 320 K, 400 cells,
  hybrid flux, 1 ms: mean differences 0.23 % (density), 0.37 %
  (velocity), 0.21 % (pressure), 0.16 % (temperature), 4.4158 MPa and
  174.02 m/s between the waves (the ideal gas: 4.539 MPa, 189.8 m/s),
  the shock 0.12 cells behind; mass 2·10⁻¹¹, total energy 3·10⁻¹⁰ J, the
  first law of the run 7·10⁻¹¹. Soave–Redlich–Kwong to 0.5 ms: 0.22 %,
  0.37 %, 0.20 %, 0.15 %. A near-critical tube (10 and 8 MPa at 350 K):
  below 10⁻³. The nozzle of V3 with CO₂ from 10 MPa and 500 K against
  6.9 MPa (c_p^ig = 970 J/(kg K)): the mass flow 1.0·10⁻⁵ above the exact
  choked one (5.0 % above the ideal gas; Soave–Redlich–Kwong
  +4.8·10⁻⁶), the shock 0.03 cells behind 2.1016 l, the total pressure
  behind it to 3·10⁻⁴, the total enthalpy away from the shock to 6·10⁻⁴
  of h₀ − h*. A contact of CO₂ at 10 MPa between 320 K (423 kg/m³,
  Z = 0.39) and 450 K (132 kg/m³) stays at rest for 1 ms: the pressure
  to 5·10⁻¹², the velocity below 10⁻⁹ m/s, so no pressure wiggles at a
  cold–warm contact (the risk A13; the pressure is a solved variable).
  Restart and ranks: the tube and the nozzle continue bit for bit from a
  restart file and run on 2 and 4 ranks with the files of one rank.
- **Cases, tests, check.** `real_gas_shock_tube_co2.toml`,
  `real_gas_nozzle_co2.toml`, `real_gas_nozzle_plane_co2.toml` (gallery
  and recipe 397m, pictures by `tools/plot/real_gas.py`); tests
  `compressible::real_gas_shock_tube_follows_the_exact_solution`,
  `real_gas_nozzle_has_the_exact_choked_flow` (both equations),
  `real_gas_that_condenses_is_refused`,
  `real_gas_on_ranks_writes_the_files_of_one_rank`, the kernel tests of
  `cubic.rs` and `first_law::total_energy_lists_the_real_gas_departure`;
  the steps `real gas …` of `tools/check/all_speed.py`.
- **Found.**
  - The implicit part of the energy of the shock flux took the secant
    heat capacity (h_N − h_P)/(T_N − T_P). With a real gas h depends on
    the pressure as well, and across a jump of the pressure with nearly
    equal temperatures the secant takes any size and sign: seven steps
    of the CO₂ tube crawled to the limit of 30 outer iterations
    (contraction 0.9 per iteration) and left the mass account at
    9·10⁻⁶ (BAL001). The real gas takes the mean c_p of the two cells
    now (the split is exact at convergence with any coefficient): every
    step converges in 12 to 26 iterations, 13 in the mean, and closes
    the mass account to 2·10⁻¹⁰. The ideal gas keeps its secant, bit for
    bit.
  - The face departure was first the reconstructed h_dep of the cells.
    With the real c_p in the deferred correction of the temperature that
    counted c_p,dep ΔT twice: the total enthalpy of the nozzle drifted by
    6·10⁻⁴ of h₀. At the upwind temperature and the reconstructed
    pressure the drift is gone (the numbers above).
  - The root of the lower Gibbs energy is the liquid below the critical
    temperature and above the vapour pressure of the equation. A
    rarefaction of CO₂ from 10 MPa and 350 K into 1 MPa reached it near
    6 MPa and 295 K; the density jumped to that of the liquid and the run
    stopped later with a negative pressure (CMP003). The all-speed form
    takes `gas_state` now and stops at once with CMP009, which names the
    liquid. The flag of the liquid first looked at three roots only; a
    liquid with one root (CO₂ at 280 K and 6 MPa, above the largest
    pressure of the spinodal) passed as a gas. Below the critical
    temperature a single root with a volume below the critical volume of
    the equation is the liquid now (the kernel test holds it); the
    rarefaction above stops at once where it falls below the critical
    temperature, near 8.7 MPa and 303 K.
  - On ranks the per-boundary rows of the convected departure were not
    gathered in the order of the whole mesh: `balance.csv` differed from
    one rank in E_in and E_out at 10⁻²⁹. Gathered now.
  - A gas at rest in a closed domain gets false alarms of its relative
    accounts, with the ideal gas as well: the stationary contact above
    ends with BAL001, BAL004 and the failed check of the net mass flow
    (1.7·10⁻² "of the largest boundary flow", which is round-off), and
    every step runs to the limit of its outer iterations, because the
    scales of these accounts vanish. Not fixed here (it is not a matter
    of the real gas); noted for the maintainer.
  - On the maintainer's Mac the plane nozzle with the hybrid flux (stage
    AS3b) stopped with CMP003 after 2 s, here it converged. The same
    happened here with a start velocity of 19.999 m/s in place of 20: a
    backflow grew at the outlet and the pressure of a cell there went
    negative in iteration 124. About 290 of the 932 pressure solves of
    the run stopped at the limit of 100 iterations (BiCGStab with the
    multigrid; the supersonic part needs up to 274), and the unconverged
    corrections made the start chaotic: a pressure relaxation of 0.2 or
    the Jacobi preconditioner with 300 iterations failed on other start
    velocities. With `[solver.pressure] max_iter = 1000` no solve stops
    at its limit, and starts from 19.9 to 20.1 m/s converge in 931 to
    933 iterations to the same mass flow (seven digits). Both plane
    nozzles carry it now (the pressure-based one in 648 iterations, the
    real gas in 1176); the check script fails a plane nozzle whose
    pressure solves reach their limit. The solver choosing the budget
    and the preconditioner itself is stage AS5 (the maintainer's answer
    of 2026-12-05); since then both files run without `max_iter = 1000`
    (section 9.11).
- **Moved.** Property tables in (p, T) (`form = "table-pt"`, D96, L23),
  the transport properties at high pressure (Chung et al. 1988), mixtures
  and the throttling through a choked gap V15 (d) to a later stage; the
  plan of 3.7 to solve the temperature from the total energy by Newton's
  method with the real c_v was replaced by the temperature equation with
  the departure as a source (the form of stage AS2, so restart, ranks and
  the ledger stay as they are).
- **Open.** The equation is evaluated in every cell and on every
  boundary face in every outer iteration: the plane nozzle takes 57 s
  against 9 s with the ideal gas (solver-speed work, waits for the
  maintainer's word). On a GPU the real gas runs with the host assembly
  of AS5 (section 9.11); the kernel is not used on the device yet.

### 9.11 Stage AS5 as built (2026-12-05)

The maintainer's go of 2026-12-05 ("Start AS5 now"): the all-speed form
on the GPU backends, and the preconditioner and iteration budget of the
pressure solve chosen by the solver (his answer of the same morning:
"With stage AS5, as planned"). Check V13 ran on his Colab GPU runs
(not on a T4: Colab gave an L4); everything else below ran on the CPU
here, and on his Mac (all 67 steps of the check, 2026-12-06).

- **The solver chooses the preconditioner.** With `[solver.pressure]
  preconditioner = "amg"` (the default) the solver tries Jacobi at
  every rebuild point of the multigrid (`[solver] amg_rebuild`, every 10
  outer iterations or steps), with a budget of four times the multigrid
  iterations per solve measured since the last rebuild (20 before the
  first measurement). When Jacobi converges within it, Jacobi stays to
  the next rebuild point and no hierarchy is set up; otherwise the
  multigrid is set up and goes on from the Jacobi iterate, so a failed
  trial costs at most its budget. The choice of AS1 stays in front of it
  (Jacobi where the storage term rules the matrix, and after a failed
  setup). Every decision is taken on iteration counts and residuals,
  never on seconds: a run takes the same path on every machine and every
  rank takes the same decision. The state of the hierarchy (none, ready,
  failed, Jacobi cheaper, stalled) and the measured count are in the
  restart file (`all_speed_multigrid`, `all_speed_multigrid_record`), so
  the bit-identical continuation of 9.8 holds.
- **A solve goes on past `max_iter`.** A BiCGStab solve that reaches
  `max_iter` goes on from its iterate in rounds of `max_iter`, each a
  restarted BiCGStab with the tolerance that is left, up to ten times
  `max_iter`. A Jacobi solve at its limit tries the multigrid once; a
  multigrid round that leaves more than half of its residual gives way
  to Jacobi until the next rebuild point (a stall). A restarted BiCGStab
  can end worse than it started, so the best iterate is kept, and a
  solve that has not converged after the ten rounds ends with it.
  `pressure_solves_at_limit` now counts these solves, and CMP003 names
  them with the advice to raise `max_iter`. The coupled algorithm goes on
  the same way in its final pressure correction. New counts in
  `flow.json` (`density.compressible`): `multigrid_solves`,
  `jacobi_trials`, `jacobi_cheaper`, `multigrid_stalls`,
  `pressure_solves_continued`.
- **The hand settings are gone.** Six case files of AS3c to AS4d set
  the pressure solver by hand; now none does (CPU, the profile `ci`, the
  check script):

  | Case | by hand (until AS4b) | the solver's choice (AS5) |
  |---|---|---|
  | wedge at Mach 2, hybrid flux | Jacobi, `max_iter = 300`: 595 iterations, 12.7 s | 596 iterations, 12.5 s; Jacobi at 59 of 61 trials |
  | wedge, pressure-based flux | the same: 9.0 s | 426 iterations, 9.6 s |
  | expansion corner | the same: 6.7 s | 317 iterations, 8.4 s |
  | emptying vessel, 2000 steps | the same: 46.4 s | the same iterations, 47.2 s; Jacobi at 200 of 200 trials |
  | plane nozzle, hybrid flux | `max_iter = 1000`: 932 iterations | 934 iterations, 17 s |
  | CO₂ plane nozzle, hybrid flux | `max_iter = 1000`: 1176 iterations, 59.9 s | 1185 iterations, 52.9 s |

  The results are those of the hand settings (the wedge 1.7062 p₁ behind
  the shock, the vessel on its law); the run times differ by a few
  seconds either way.
- **The start that failed.** The plane nozzle with the hybrid flux and
  the default `max_iter = 100` converges from the starts 20, 19.999 and
  20.1 m/s in 934 iterations to the same mass flow (4.7281282 g/s, eight
  digits), with no solve left open (230, 216 and 232 solves went on past
  100). With the binary of AS4b the two perturbed starts stopped with
  CMP003 in iterations 124 and 145. A `max_iter` of 5, 2 or 1 no longer
  makes the wedge diverge.
- **GPU backends.** `run.backend = "cuda"` and `"hip"` are accepted
  (CMP001 before) on one rank: the device solves momentum, pressure
  (BiCGStab with the same rounds) and energy; the compressible terms are
  assembled on the host from device buffers (a download and an upload
  per pressure matrix). `tools/check/gpu_same.py` runs a case on the CPU
  and on the GPU and compares every cell field to 10⁻³ of its range;
  `python3 tools/check/all_speed.py --gpu` does that for eleven cases of
  V1 to V15 (sound pulse to the CO₂ nozzle), a restart on the GPU and a
  timing of the wedge on 86 400 cells, 16 steps; the notebook
  `tools/notebooks/all_speed_colab.ipynb` runs it on Colab. The first
  run (2026-12-05, an NVIDIA L4, sm_89) needed three fixes of the check
  itself: PTX ISA 7.8 for sm_89 (`gpu/ptx-kernels/build.py`), the result
  line read whole, the timing run allowed to stop unconverged. Then 14
  of 16 steps passed. Nine cases agree with the CPU to 10⁻¹² to 10⁻⁷ of
  the range of every field. The wedge and the pushed piston did not:
  the switch of the shock flux (`flux_blending`, 0 or 1 per cell) flips
  in some cells, which moves the shock by a fraction of a cell, and two
  CPU runs whose inputs differ in the last bit (the inflow of the wedge
  changed by 2·10⁻¹⁶, the speed of the piston by 3·10⁻¹⁶) differ as
  much: the piston 10⁻² of the range in about 10 of 400 cells, the
  steady wedge, whose blending is held, up to 0.26 in 1000 of 5400
  cells near the shock. Their numbers against the exact solutions stay
  in the bands (the wedge on the GPU p₂/p₁ 1.7075, the perturbed CPU
  run 1.7070, exact 1.7065). `gpu_same.py` now counts the cells where the
  switch differs; a run with such cells is judged by its exact solution
  alone. The pushed piston on the GPU also warned BAL001: with at most
  30 outer iterations the mass account of a step ended between 3·10⁻⁹
  and 9·10⁻⁹ depending on the last bits; the case now allows 40 (7 steps
  at the limit, 3·10⁻¹⁰ from any start). The GPU is slower than the CPU
  on the small cases (the vessel of 180 cells 720 s against 66 s: a few
  hundred kernel launches and two copies per outer iteration) and 3
  times faster on the wedge of 86 400 cells. The second run
  (2026-12-06) passed all 16 steps: nine cases agree with the CPU to
  10⁻¹³ to 10⁻⁷ of the range of every field; the switch flipped in 545
  cells of the wedge (p₂/p₁ 1.7075, Mach 1.6394; exact 1.7065 and
  1.6406) and in 12 of the piston (behind the shock 215.99 kPa and
  377.00 K, exact 216.01 and 377.08; the wall work equals the change
  of the total energy to 3·10⁻⁹ J); the restart on the GPU is
  bit-identical; the wedge on 86 400 cells took 47 s against 249 s on
  the CPU of that machine (5.3 times).
- **Tests.** `pressure_solves_go_on_past_their_limit` (the plane nozzle
  from three starts), `compressible_settings_are_checked` (cuda and hip
  accepted), the restart test with the states of the hierarchy (ready
  with its matrix at step 7, Jacobi cheaper at step 13), the limit test
  with `max_iter = 2` (counted, the run goes on) and `max_iter = 1` from
  a uniform start (CMP003 with its count). The check script has three
  steps more (two perturbed starts and the picture of the pressure
  solves).
- **Moved.** Device kernels for the compressible terms, GPUs on several
  ranks, the reduction multigrid of D179 (no case of V1 to V15 needed it;
  the stretched cells of 9.2 were not run again), the real-gas kernel
  on the device.

### 9.12 Stage AS7 as built (2026-12-09)

A species mixture runs in the all-speed form, with and without reacting
flows: `[species]` with `properties = "mixture"` (the default) beside
`[energy] density = "compressible"` (CMP001 before), and `[chemistry]`
with it. Hydrogen is the gas of the checks (the hydrogen plan, D430 to
D437, starts from this stage). Sprays and fog stay refused.

- **The gas of every cell.** `mixture_gas::Gas` gives per cell and per
  boundary face R/M = R Σ Y_i/M_i, c_p(T, Y) = Σ Y_i c_p,i(T),
  h_s(T, Y) = Σ Y_i h_s,i(T), γ = c_p/(c_p − R/M) and the entropy with
  the entropy of mixing, from the NASA-7 polynomials of the species data
  (GRI-Mech 3.0). Everything that took γ, R or c_p of the one gas takes
  them from the composition: the speed of sound, the Mach number, both
  Courant numbers, the shock sensor and the wave speed of the shock flux,
  the static state of a total-pressure inlet, the total pressure of an
  outlet, the isentropic compressibility of a time step and the fields
  of section 8. Hydrogen at 300 K has γ = 1.41 and c = 1 320 m/s, its
  burnt mixture with air at 2 400 K γ ≈ 1.24. The density is that of the
  furnace stage SF1 (the molar factor M/M_fluid) times the pressure
  factor of AS1.
- **Total energy of a mixture.** The energy equation keeps its sensible
  enthalpy h_s(T, Y) (the h-form of D150 for mixtures, 387e); the total
  energy stores ρ (h_s + k) − p with the composition of each time level
  (the mass fractions of the levels n and n − 1 come from the species
  fields). The heat of reaction enters as the heat release of the
  chemistry sub-step (387d), which turns chemical into sensible
  enthalpy, so the total energy of a closed vessel stays while its
  temperature rises. `[energy] mixture_enthalpy = false` is refused
  (CMP001).
- **Species through the shock flux.** At the faces of shock cells the
  hybrid flux adds k ρ̄ (Y_P − Y_N) to each mass fraction, implicit in
  its row, so that ρY has the flux that ρ, ρu and ρE have (the mass part
  carries the upwind Y). The coefficient is positive on both sides and
  keeps 0 ≤ Y ≤ 1. The energy part of the shock flux takes the mean c_p
  of the two cells where the composition jumps: the secant
  (h_N − h_P)/(T_N − T_P) takes any size and sign there, as for the real
  gas of AS4b.
- **Chemistry at the local pressure.** The reactor of each cell runs at
  the absolute pressure of that cell (`react_cpu_at`), not at the
  operating pressure: a closed vessel that burns rises to 2.3 bar. CPU
  only; the GPU kernel of the chemistry has one pressure, so a stiff
  reactor (`laminar`, `pasr`, `edc`) with a GPU backend is refused
  (CMP001). The interactions without a stiff integration (`flame-speed`,
  `edm`, `table`) run on the CPU threads with the pressure of every cell
  also when the flow runs on a GPU (relief valve stage RV2g, PR #430).
- **Refused (CMP001), with the key in the message:**
  `species.properties = "fluid"` (γ and h would not follow the
  composition), `energy.mixture_enthalpy = false`, `run.backend` other
  than `cpu` with `[chemistry]`, sprays and fog. A species mixture with a
  cubic equation of state stops at SPE001 (a mixture is an ideal gas;
  mixing rules later). Turbulence stays refused until AS8.
- **Exact solutions.** `[analytic] type = "shock-tube"` takes another
  gas on the right (`right_gas_constant`, `right_heat_capacity_ratio`):
  the Riemann problem of two gases with constant heat capacities (Toro
  2009, chapter 4, with γ_L and γ_R), the start field of the tube.
  `tools/plot/two_gas_tube_exact.py` solves it with c_p(T) of the
  species (thermally perfect: the Riemann invariant ∫ c_p/(c T) dT
  through the rarefaction, the Rankine–Hugoniot relations with h(T) at
  the shock) and compares a run with it.
  `tools/plot/closed_vessel_exact.py` gives the end state of a closed
  vessel: the temperature and composition at which H₂ + ½ O₂ ⇌ H₂O
  stands in equilibrium (K_c from the NASA Gibbs energies) with the
  internal energy, mass and volume of the start. `[analytic] type =
  "sound-pulse"` takes `density`, for a gas whose density is not that of
  the fluid.
- **Two hydrogen checks, V16 and V12.** The tube
  `hydrogen_shock_tube.toml` (hydrogen at 10 bar against air at 1 bar,
  300 K, 400 cells, hybrid flux, Barth–Jespersen limiter): after 0.25 ms
  the mean differences from the exact solution with c_p(T) are 0.26 %
  of the pressure, 0.28 % of the velocity and 0.63 % of the temperature
  (5.626 bar and 517.2 m/s between the waves, a shock at 773.4 m/s that
  heats the air to 559 K); the shock stands 0.04 cells from its place;
  the middle of the jump of the hydrogen mass fraction lies 2.7 cells
  behind the contact and that of its mole fraction 1.8 cells ahead (a
  contact smeared over about five cells, with a density ratio of 14 the
  two middles differ); the mass fractions stay in [−3·10⁻¹³, 1]; the
  mass of the closed tube kept to 3·10⁻¹¹, its hydrogen and oxygen to
  10⁻⁶ (summed along the line output), the total energy to 2·10⁻⁹; at
  most 21 outer iterations a step, 29 s. The vessel
  `hydrogen_closed_vessel.toml` (lean hydrogen and air, equivalence
  ratio 0.5, 1 000 K and 1 bar, the hydrogen step of Jones–Lindstedt):
  2 532.947 K, 231 628.5 Pa and Y_H2 = 2.1149·10⁻⁴ at the end, the exact
  equilibrium to 1·10⁻⁴ K, 4·10⁻⁸ and 5·10⁻⁷; the elements H and O to
  10⁻⁶, the mass to 10⁻¹², no failed reactor. The pulse
  `sound_pulse_hydrogen_air.toml` (stoichiometric hydrogen and air, no
  chemistry) runs at 408.78 m/s, the speed of sound of its composition
  (18 % faster than in air): velocity error 1.2·10⁻³ against
  d'Alembert's solution (air 1.0·10⁻³); at the speed of air the error is
  above 0.3. The first acoustic mode of a cylinder (V12) was not run: the
  pulse checks the same speed of sound.
- **Found on the way.** (1) A closed domain of the all-speed form
  started at the reference pressure, not at its `[initial] pressure`
  (the vessel of 1 bar started at 1.01325 bar); it now starts at
  `[initial] pressure`. (2) A vessel at rest has no flow through its
  boundaries and nothing that circulates, so the continuity of the run
  was scaled with zero and the run failed with "net mass flow": the
  scale has a floor of 10⁻⁶ of the mass per time step. (3) BDF2 with a
  reaction that uses up a species within one step: the source of the
  reactor is held over the step, BDF2 overshoots, the mass fraction
  falls below zero and the clipping of the reactor makes elements; the
  vessel ended 159 K too hot with 9 % too much pressure. With BDF1 it
  ends on the exact state (docs/pitfalls.md). (4) At a contact with a
  density ratio of 14 the limiter of Venkatakrishnan let mass fractions
  10⁻⁴ out of [0, 1], MLP 10⁻³; Barth–Jespersen (`[solver.scalar]
  limiter`) keeps them to round-off. (5) The pressure-based flux
  (without the shock flux) stops the hydrogen tube with CMP003. (6) The
  species rows store ρ (a₀Y + a₁Yⁿ + a₂Yⁿ⁻¹) and take −Y ∇·ṁ with the
  continuity of the step (the form of the low-Mach stages); their sum
  differs from the change of ρY by Σ_k a_k (ρ_k − ρ)(Y_k − Y), small when
  the density changes slowly, not where a shock meets a contact: the
  tube gained 6·10⁻⁵ of its hydrogen and lost 3·10⁻⁵ of its oxygen
  while its mass stayed to 3·10⁻¹¹. In the all-speed form the rows now
  add that sum (implicit where it adds to the diagonal; a cell where the
  bounded BDF2 falls back to first order takes BDF1): hydrogen and
  oxygen to 4·10⁻¹⁰ (`Scalars::set_species_storage`). A deforming mesh
  keeps the old form.
- **Limit: too hot where two gases mix (fixed, section 9.14).** The
  energy equation convected the enthalpy of the upwind composition, the
  species rows their second-order face values (each with its limiter):
  the enthalpy the energy carried was not the one the species carried. A
  hydrogen–air contact at 1 bar moved at 100 m/s through the tube
  (hydrogen 300 K, air 560 K) left the air next to it at 608 K; in the
  tube of V16 the air next to the contact was 52 K too hot (611 K for
  559 K), in the hydrogen cylinder the cells with 5 to 20 % of hydrogen
  up to 32 K hotter at 0.3 ms than any pure gas within three cells (half
  of them more than 16 K). Barth–Jespersen on the temperature too did
  not help (621 K); first-order face values of both removed it and
  smeared the contact. Section 9.14 has the fix: 560.5 K, +1.4 K and
  +0.7 K.
- **Gallery case.** `hydrogen_bubble_shock.toml`: a shock of Mach 1.22
  in air hits a cylinder of hydrogen of 50 mm (the shock–bubble problem
  of Haas & Sturtevant 1987, with hydrogen for their helium); 200 × 45
  cells on the half, 300 steps of 1 µs.
- **Tests.** `riemann_solution_of_two_gases` (the exact solver against
  the Rankine–Hugoniot relations and the isentrope of either gas),
  `species_settings_are_checked`, `hydrogen_drives_a_shock_into_air`,
  `closed_vessel_of_hydrogen_and_air_ends_in_equilibrium`,
  `sound_pulse_in_hydrogen_and_air_runs_at_its_speed`, the unit tests of
  `mixture_gas` (γ, R/M, h_s against the NASA polynomials; the entropy
  of a mixture against ∫ c_p/T dT and its continuity at 1 000 K). The
  hydrogen and oxygen of the closed tube are kept to 10⁻⁸ (measured
  4·10⁻¹⁰). The check script has the steps of the tube and the vessel
  against their exact tools.
- **Moved.** Sprays and fog on the compressible density (the parcel
  energy with the kinetic energy); the chemistry at the local pressure on
  the GPU; mixtures of real gases; mixture-averaged diffusion
  coefficients (the hydrogen stage H0, D432: the cases here use Schmidt
  numbers, and the species transport of H0 serves both forms).

### 9.13 Stage AS8 as built (2026-12-09)

The RANS models run in the all-speed form: `[turbulence] model` =
`k-omega-sst`, `k-epsilon` or `k-epsilon-zeta-f` beside `[energy] density
= "compressible"` (CMP001 before). The checks use k-ω SST.

- **The static pressure.** The low-Mach forms solve the modified
  pressure p̂ = p + ⅔ρk (D130), which takes the isotropic part of the
  Reynolds stress into the pressure. The all-speed form needs the static
  pressure itself: the density ρ(p, T), the total state of the
  boundaries, the total energy and the shock flux all take p. It solves p,
  and the term ⅔ρk of the Boussinesq relation is left out of the momentum
  and energy equations, which the NASA Turbulence Modeling Resource
  allows ("sometimes ignored", the variant SSTm). In the diffuser below it
  is at most 0.7 % of the total pressure (weak shock) and 1.6 % (in the
  shear layer of the strong shock's separation). In the code
  `Turbulence::modified_pressure_factor` is ⅔ in the low-Mach forms and 0
  in the all-speed form; the pressure faces of the turbulence no longer
  carry ⅔ρk there, and the field `modified_pressure` equals the pressure
  (relative to the operating pressure, as before).
- **Viscous heating and the turbulent heat flux.** The viscous work of
  the total energy (AS2) takes μ_eff = μ + μ_t, and the energy equation
  the turbulent conductivity c_p μ_t/Pr_t (`[energy] turbulent_prandtl`,
  0.85): nothing new was needed. The production of k and ω is that of the
  low-Mach forms (μ_t S², with the divergence part of S); compressibility
  corrections of the k equation (dilatation dissipation, pressure
  dilatation) are not built.
- **Flat plate at Mach 0.2 and 0.8.** `tmr_plate_sst_compressible.toml`
  is the TMR plate of `tmr_plate_sst.toml` (the same mesh, Re = 5·10⁶
  per metre) in air at 300 K and 1 bar, with `low-re` walls. At M = 0.2
  (SIMPLEC, 639 iterations) C_f at x = 0.97 m is 2.6579·10⁻³ against
  2.6680·10⁻³ of the incompressible plate (−0.38 %). At M = 0.8 (the
  viscosity and the conductivity four times larger, so that Re and Pr
  stay) the adiabatic wall takes 333.58 K under an edge of 299.79 K and
  278.53 m/s: a recovery factor of 0.8756 against Pr^⅓ = 0.896 (−2.3 %;
  measured recovery factors of turbulent layers in air lie between 0.87
  and 0.91). C_f falls to 2.5129·10⁻³, 0.9419 of the incompressible value;
  the transformation of van Driest (II, in the form of Hopkins & Inouye
  1971, with the wall temperature of the run, a constant viscosity and
  C_f,inc = 0.455/ln²(0.06 Re_x)) gives 0.9418. SIMPLEC does not
  converge at M = 0.8 (the residuals rise again after 400 iterations); the
  coupled algorithm converges in 906.
- **Transonic diffuser (V4).** `examples/meshes/sajben.py` writes the
  diffuser of Bogar, Sajben & Kroutil (1983) from the 81 upper-wall
  points of the NASA NPARC Alliance Validation Archive (a work of the
  United States government; the maintainer's card of 2026-12-09), joined
  by the monotone cubic of Fritsch & Carlson (1980): 364 × 80 = 29 120
  cells, first cell 5 µm at the throat (y⁺ 0.1 to 4.2 on both walls,
  mean 2.0 to 2.7), the automatic wall treatment of SST, the hybrid
  flux. `sajben_diffuser.toml`: total-pressure inlet 135 kPa and 277.8 K,
  outlet 0.82 p₀ (110 661 Pa, the weak shock) or 0.72 p₀ (97 216 Pa,
  `--set boundary.outlet.pressure=97216.0`, the strong shock). Both
  converge to 10⁻⁶ in 2 507 and 2 586 iterations (12 minutes each on
  four cores). On the line y = h*/2 (`tools/plot/sajben_diffuser.py
  --shock`):

  | | weak | strong |
  |---|---|---|
  | shock at x/h* | 1.68 | 2.43 |
  | Mach ahead / behind | 1.224 / 0.788 | 1.369 / 0.809 |
  | total pressure ahead, of the inlet | 0.9973 | 0.9978 |
  | total pressure behind/ahead (5 mm behind the shock) | 0.985 | 0.979 |
  | the same of a normal shock at that Mach number | 0.990 | 0.966 |
  | reversed flow at the upper wall, x/h* | 1.66 to 1.75 (the foot of the shock) | 2.17 to 6.59 |
  | reversed flow at the lower wall, x/h* | 1.71 (one cell) | 2.46 to 2.67 |

  The shock is smeared over about six cells; the total pressure inside it
  is not that of a sharp shock, so the loss is read 5 mm behind it,
  where the core flow of the strong case already speeds up again round
  its separation (−0.5 % and +1.4 % against the normal shock). These are
  numbers of the code. The measured wall pressures and shock positions
  stay out of the repository, and a comparison with them waits for the
  maintainer's decision (A10).
- **Found on the way: thin cells on a curved wall.** The first meshes
  had vertical lines and wall cells of 10 to 50 µm; every run (SST,
  laminar, slip walls, even the low-Mach form) diverged in the first or
  second iteration at the upper wall where it curves into the throat.
  Along a wall of the curvature κ the centres of two neighbouring wall
  cells of the length Δx lie κΔx²/4 off the line between them, and
  vertical lines on a sloping wall shift them by the slope times Δx: a
  skewness of many cell heights. The lines now meet the upper wall at a
  right angle, and the cells along the channel are as short as
  √(first/κ) where the wall curves (skewness at most 0.24; the
  docstring of `along`); a coarse mesh with a first cell of 0.2 mm ran
  before. The coupled algorithm stops the diffuser with NaN in the fifth
  iteration; SIMPLEC with a pressure relaxation of 0.3 runs it
  (docs/pitfalls.md).
- **Tests.** `compressible_settings_are_checked` (the three models pass
  `compressible::validate`),
  `turbulent_plate_at_mach_0_2_has_the_friction_of_the_incompressible_plate`
  (band 1 %),
  `adiabatic_plate_at_mach_0_8_has_the_recovery_temperature_and_the_friction_of_van_driest`
  (recovery factor to Pr^⅓ ± 0.03, C_f ratio to van Driest II ± 2 %).
  The check script has the steps of both plates and of the two diffuser
  runs (their shock against the normal-shock relations and the total
  pressure ahead of it against the inlet) and the pictures.
- **Moved.** Wall functions with the compressible log law (the van Driest
  velocity) for wall cells far from the wall: the log law of the
  automatic and the wall-function treatments takes the density and
  viscosity of the wall cell, and the checks here integrate to the wall
  (y⁺ ≤ 4). Compressibility corrections of the k equation; the turbulence
  models of the all-speed form on several ranks and on the GPU (not
  run); the comparison of V4 with the measurements (A10).

### 9.14 Stage AS8b: the enthalpy of the species' face composition (2026-12-09)

The limit of section 9.12, too hot where two gases mix, as its own stage
after AS8 and before the hydrogen jets (maintainer's card 2026-12-09
"After AS8, before hydrogen jets"; go 2026-12-09).

- **Cause.** The energy equation of a mixture is solved for T in its
  h-form (D150 for mixtures): the matrix convects c_p T, and its
  right-hand side corrects the convection to ṁ h_s(T_U, Y_U), the
  enthalpy of the upwind cell. The species rows convect ṁ Y_f with the
  face values of their linear-upwind scheme and limiter. Where the
  composition changes from cell to cell the two differ by
  ṁ Σ_i (Y_i,f − Y_i,U) h_s,i: the hydrogen that crosses a face carries
  h_s of hydrogen (3.8 MJ/kg at 560 K, air 0.27 MJ/kg) into the next cell,
  and the energy equation books less or more of it than the species
  bring. Where hydrogen moves into air the air beside the contact got the
  difference as heat.
- **Fix.** On the interior faces the energy convects
  h_s(T_U, Y_f) = h_s(T_U, Y_U) + Σ_i (Y_i,f − Y_i,U)(h_s,i − h_s,N)(T_U),
  with Y_f the face values of the species' own convection: their face
  kernel with the gradients and limiters of their last solve and ρΓ = 0
  (`Scalars::species_face_flux`, one face pass per transported species
  per outer iteration; N the closure species). The temperature of the
  face stays upwind (the matrix part); only the composition follows the
  species. Boundary faces keep the composition of the boundary (inflow)
  or of the owner (outflow), as the ledger books it. The shock flux of
  the energy already takes h_s(T, Y) of both cells
  (`Flow::shock_energy`), so it matches the shock flux k ρ̄ (Y_P − Y_N)
  of the mass fractions and is unchanged (a first version added its
  composition part a second time; the hydrogen cylinder then stopped
  with BAL001 at its outer-iteration limit).
- **Only the all-speed form.** The low-Mach forms of a mixture kept the
  upwind composition: the same mismatch, smaller at low speed. Changing
  them changes the results of the reacting low-Mach cases; done in stage
  AS8c on the maintainer's go (section 9.16).
- **Results.** The moving contact (hydrogen 300 K, air 560 K, 100 m/s):
  560.5 K and 299.2 K within 20 cells of it (608.4 K and 299.4 K
  before). The tube of V16: the hottest cell within ten cells of the
  exact contact +1.4 K above the shocked air of the solution with c_p(T)
  (+52 K before), the mean errors 0.26 %, 0.28 % and 0.62 % (0.63 %
  before), the shock 0.07 cells from its place. The hydrogen cylinder at
  0.3 ms: of 72 cells with 5 to 20 % of hydrogen by volume next to a pure
  gas, 7 are hotter than every pure gas within three cells, by at most
  0.7 K (48 of 69 before, up to 31.6 K); 16.8 outer iterations per step
  as before.
- **Left.** The pressure and velocity wiggles at a contact of two gases
  stay: in the moving contact ±1 % of the pressure and −9 to +13 % of the
  velocity within 20 cells, ±1.7 % and ±15 % at equal temperatures (300 K
  both sides, where the enthalpies of the two gases nearly agree and the
  fix changes nothing). Conservative schemes are known for such
  oscillations at contacts of two gases (Abgrall 1996); fixed in stage
  AS8c (section 9.16).
- **Tests.** `hydrogen_air_contact_keeps_its_temperatures` (new: the
  moving contact within 295 and 565 K), `hydrogen_drives_a_shock_into_air`
  with the rim of the contact (at most 5 K above 559.12 K, the shocked air
  with c_p(T); the γ at 300 K of `[analytic]` gives 564.6 K). The check
  script judges the rim of the tube (`two_gas_tube_exact.contact_rim`,
  printed by `python3 -m tools.plot.two_gas_tube_exact <run>` too).

### 9.15 Stage AS9a as built (2026-12-09)

The afterburner plume of the 2.0 picture (a reservoir at 13.9 times the
ambient pressure and 1710 K) could not be started in a steady run: with
the global pseudo-time step of D177 every attempt stopped with a negative
pressure (CMP003), the first in its second outer iteration. The
maintainer's cards of 2026-12-09 (D450 to D452) asked for a stage before
AS9 with the items of the gap list that a start from rest needs.

- **The step per cell (D450, D452).** A steady run of the all-speed form
  with the coupled algorithm marches every cell P at its own Courant
  number (local time stepping):

  ```text
  1/Δτ_P = (1/V_P) Σ_f ( |ṁ_f|/ρ_f + U_f |S_f| ) / Co_f
  U_f    = min(c_f, max(|u|_f, 0.3 U_max, 10⁻³ c_f, √(|δp_f|/ρ_f)))
  Co_f   = Co_a + (Co − Co_a)(1 − U_f/c_f),   Co_a = min(Co, courant_acoustic)
  ```

  U_f is the reference speed of low-Mach preconditioning (Weiss & Smith
  1995): the pressure equation carries the sound, so slow flow marches at
  its own speed with `courant` (200) and the faces where U_f is the speed
  of sound take `courant_acoustic` (20). U_max is the largest flow speed
  of the run (ranks: the largest of all); δp_f the pressure jump across
  the face, or from the cell to the pressure of a boundary face, so that a
  wave in still gas and a total-pressure inlet that opens onto still gas
  march at the speed of sound from the first iteration. Symmetry faces are
  left out (on a mesh of one layer they would tie the step to the
  thickness); the viscous rate is left out (the diffusion is implicit; in
  the gas film, whose viscous rate is a thousand times its convective one,
  a step with it did not converge in 2000 iterations). The Courant number
  ramps by switched evolution relaxation (Mulder & van Leer 1985),
  Co_n = Co_start R₀/R_n between `courant_start` (2) and `courant`.
- **Every equation takes the step.** The momentum rows ρ_P V_P/Δτ_P with
  the current iterate as the old level (D_P, the Rhie–Chow pseudo-time
  term and the diagonal D̂ of the coupled preconditioner hold the step of
  the cell); the continuity rows ψ_P V_P/Δτ_P; the energy row the total
  enthalpy, ρ_P V_P/Δτ_P ((h + K) − (h + K)ᵏ) with K = ½|u|², as
  (ρc_p)_P V_P/Δτ_P on the row and the kinetic part as a source
  (`[solver.pseudo_time] energy`); the turbulence equations
  min(Δτ_P, c_T T) with Δτ_P from the convective rates alone (they carry
  no sound). Every term acts on the increment and vanishes at
  convergence: the converged result is that of the global step.
- **SIMPLEC and SIMPLE keep their relaxation.** Their under-relaxation is
  already a step per cell, ρV/Δτ_P = (1 − α)/α a_P. With the step above as
  well every shock check of SIMPLEC took two to three times the outer
  iterations (the wedge 1635 in place of 596, the plane nozzle did not
  converge in 2000) and lived only by the limits; with the step on the
  energy alone the wedge diverged in 50 outer iterations, because the
  kinetic source then takes the change of a velocity that did not march
  with the same step. D452 asked for the step in every steady all-speed
  run; the maintainer kept the narrower default (card "Coupled only,
  SIMPLEC relaxes", 2026-12-09).
- **Positivity (D451).** After every density refresh of a steady
  all-speed run (any algorithm) a cell whose absolute pressure or
  temperature falls by more than `[solver.limits] positivity_rate` (0.2)
  takes exactly that fall, and values beyond `pressure_min` (10⁻³ of the
  operating pressure), `temperature_min` (10 K) and `temperature_max`
  (5000 K) are set to them. The step of such a cell is halved (down to
  1/32) and doubles back after an outer iteration without a limit. The
  counts and the cell with the largest fall are reported (CMP013,
  warning) and in `flow.json` (`density.compressible.local_step`: the
  Courant number, the range of Δτ_P, the outer iterations that limited
  cells and the counts of the last one); a run that still limits in its
  last outer iteration is not converged.
- **Start fields, output, failures.** `[initial] velocity` and `pressure`
  take expressions of x, y and z (a jet core in still air); a steady run
  writes `fields_every` and `fields_at`. CMP003 checks the temperature as
  well as the pressure, names the lowest cell, counts the cells, says
  which pressure solves stopped at their limit, and the run leaves the
  last valid fields and the report of a diverged run (D63).
- **Restart and ranks.** The restart file keeps the Courant number, R₀,
  the count of limited iterations (`all_speed_local_step`) and the factors
  of the cut cells (`all_speed_local_damp`); the coupled cavity continues
  bit for bit. The sums of the face rates run per cell over its faces in
  the cell's order, and a rank uploads the limited fields whenever any
  rank changed one (the uploads swap the halo): the gas film runs on two
  and four ranks byte for byte as on one.
- **The check case.** `underexpanded_jet_start.toml`: a plane
  converging–diverging nozzle (exit Mach 2.0, `examples/meshes/jet_plume.py
  --small`, 31 284 cells) at p₀ = 1 408 349 Pa and T₀ = 1709.7 K opens into
  a box of still air at 1 bar and 300 K; k-ω SST, the hybrid flux, the
  coupled algorithm. The run takes 2000 outer iterations in 11 minutes
  (three threads). The first iteration cuts the temperature fall of 266
  cells at the inlet (the largest speed of the run is not known before
  it); the limits then act during the start, while the jet head crosses
  the box (468 outer iterations with a limit, the last logged at 500,
  two values clipped at 350), and none at the end. The residuals fall to
  3·10⁻⁴ (momentum) and 3 to 4·10⁻⁵ (continuity, k, ω) at 2000: a
  turbulent plume with a nearly steady mean. Peak Mach 2.96, lowest
  pressure 40.9 kPa, as a run with a fixed acoustic Courant number of 20;
  the hottest cell 1704.7 K against T₀ = 1709.7 K, the coldest 298.3 K.
  With the automatic global step of D177 the case stopped with CMP003 in
  its second outer iteration. No reference data: the
  Mach disk against measurements is V10 (section 9.18). **Changed with
  stage AS9 (2026-12-25):** this plume was not steady: from 3000 to 3600
  outer iterations its shear layers still widened (90 m/s at x = 1.7 m),
  and its net mass flow passed the limit of 10⁻⁶ by chance (2·10⁻⁷ at
  3000, 1.3·10⁻⁶ at 3600 with the same solver). With `k` and `omega` of
  the entering air, `blending_threshold = 0.001` and the default
  relaxation it converges to 10⁻⁷ in 1226 outer iterations: limits in
  64 of them, peak Mach 2.89, lowest pressure 44.9 kPa, hottest cell
  1704.9 K, net mass flow 4·10⁻¹¹. **Changed again (2026-12-26):** the
  eddy viscosity of the plume sat on its cap of 10⁵ ν in 14 % of the
  cells (TURB008, a warning since #569). With `max_viscosity_ratio =
  1e7` it reaches 2.1·10⁵ ν: 1224 outer iterations, peak Mach 2.92, lowest pressure
  43.1 kPa, first law closed to 3·10⁻⁵; the shear layer 1.5 m
  downstream has up to 1.5 times the eddy viscosity, and the largest speeds at x = 0.5 to
  1.9 m change by less than 0.5 %.
- **The steady all-speed cases again (D452).** The coupled cases changed:
  the gas film 36, 98 and 315 outer iterations on its three meshes (27, 74
  and 247 with the global step; the same mass flows), the TMR plate at
  Mach 0.8 848 (906; the same recovery factor and friction to the bands of
  AS8), the coupled cavity at Mach 0.003 the same flow as SIMPLEC. The
  SIMPLEC cases (wedge, expansion corner, nozzles, real-gas nozzles, the
  cavity, the plate at Mach 0.2 and the diffuser) keep their numbers.
- **Found on the way.** (1) A first form of the ramp also braked the
  Courant number of every cell while any cell was limited: one cell at
  the outlet held the whole jet at Co 2 for 500 iterations; the brake now
  acts per cell only. (2) With the flow speed alone as the reference the
  still air round the jet took steps a hundred times those of the jet,
  and in the first iteration the largest speed of the run was the 20 m/s
  of the start field: thousands of cells were clipped at 5000 K. The cut-off
  U_max and the pressure jump δp took that away. (3) With the whole of
  U_max as the cut-off the thin wall cells of a boundary layer took the
  step of that speed across their thin side, and the plate at Mach 0.8
  needed more than 2000 outer iterations; with 0.1 U_max the still air of
  the jet cooled to 237 K. 0.3 U_max keeps both (848 iterations; the air
  above 296 K). (4) With the storage of h alone the energy row ran ahead
  of the momentum rows and the jet reached a total temperature of
  5581 K, three times that of its reservoir; the old global step also
  overshot by about 13 %. The storage of the total enthalpy keeps every
  cell below T₀.
- **Tests.** `gas_film_follows_the_square_root_law` (the step at its
  Courant number and no cell limited at the end; SIMPLEC without a step),
  `start_fields_take_expressions`,
  `supersonic_inflow_without_its_pressure_is_listed` (the CMP003 report
  with the solves at their limit), `steady_restart_continues_bit_identically`
  and `ranks_find_the_bits_of_one_rank` with the step, and the unit tests
  of the limits in `local_step.rs`. The check script runs the jet case
  (no cell limited at the end, no cell above T₀ or below 250 K, Mach 2.5
  to 3.5) and draws its pictures.
- **Moved.** The Mach disk against measurements (V10) and the poppet valve
  stay in AS9; the far field in AS10; the step on several ranks with a jet
  and on the GPU (the step is computed on the host) are not run; the
  Courant numbers are not tuned beyond the cases here.

### 9.16 Stage AS8c: the face density of the species' composition, and the low-Mach forms of a mixture (2026-12-09)

What section 9.14 left open, on the maintainer's go of 2026-12-09 ("fix
what is left open"): the wiggles at a contact of two gases, and the
low-Mach forms of a mixture, which still convected the enthalpy of the
upwind composition. A test of the low-Mach form found a larger defect
there, fixed in the same stage.

- **Cause of the wiggles.** The continuity moves ṁ = ρ_f u_f through a
  face with ρ_f interpolated between its two cells; the species move
  ṁ Y_f with Y_f the face values of their own scheme, close to the
  upwind cell. At a contact of hydrogen (0.08 kg/m³) and air (1.2 kg/m³)
  the interpolated ρ_f is that of a half-and-half mixture while the gas
  that crosses the face has the composition Y_f: the cell receives the
  mass of one gas with the species of the other, its density from the
  equation of state disagrees with its mass, and the pressure equation
  answers with a wave. This is the contact oscillation of conservative
  schemes for two gases (Abgrall 1996).
- **Fix.** The density of an interior face is the molar concentration
  p/(R T) of its two cells, interpolated, times the molar mass of the
  composition the species convect through it:
  ρ_f = w ρ_o M(Y_f)/M(Y_o) + (1 − w) ρ_n M(Y_f)/M(Y_n), with
  1/M = Σ max(Y_i, 0)/M_i over the gaseous species
  (`Scalars::species_face_molar`, applied in `Flow::refresh_density`).
  Where the composition is the same in both cells the ratios are 1 and
  ρ_f is the one before, bit for bit (one gas: the Sod tube is
  unchanged). Y_f comes from the species' face kernel with the gradients
  and limiters of the current fields (a function of the state, so that a
  restart continues bit for bit; `limiter = "mlp"` takes the limiter of
  the last solve, which the restart file keeps). In a time step the
  upwind side of a face is that of the mass flux at the step start
  (`density::Variable::step_flux`): with the current flux the contact
  face of the hydrogen tube changed its upwind cell from one outer
  iteration to the next in the first step and the iterations cycled (the
  mass account of the step open at 10⁻³ after 120 iterations). A
  deforming mesh and rotating frames keep the interpolated face density
  (not covered).
- **The low-Mach forms.** (a) The energy convects h_s(T_U, Y_f) as in
  stage AS8b, now in every form. (b) The species rows of a time step
  store ρY conservatively, the correction Σ_k a_k (ρ_k − ρ)(Y_k − Y) of
  stage AS7 (`Flow::species_storage_rates`), which only the all-speed
  form had: without it a hydrogen–air contact at 300 K carried at
  10 m/s drove the air 0.3 m behind it between 3.2 and 19.0 m/s from one
  step to the next. (c) The face density of the fix above: without it the
  cells of the contact moved between 9.1 and 13.1 m/s even with (b).
- **Check of the transient mass.** A transient species mixture of
  variable density is now judged by the mass account of the ledger, as
  runs with reactions or fog were: the mass in the domain changes as
  hydrogen replaces air, and the boundary flows alone reported a net
  outflow of 10⁻³ of the largest boundary flow as a failure.
- **Results, all-speed form.** A contact moved at 100 m/s through the
  tube (`hydrogen_shock_tube.toml` with 1 bar on both sides), within
  0.05 m of it: both gases at 300 K, velocity 99.6 to 100.0 m/s and
  pressure −39 to +1 Pa (±15 % and ±1.7 kPa before); hydrogen at 300 K
  and air at 560 K, velocity 98.2 to 101.9 m/s and pressure −131 to
  +234 Pa (−9 to +13 % and ±1 kPa before), temperatures 299.9 to
  560.3 K. The tube of V16: 0.26 %, 0.27 % and 0.50 % off the exact
  solution in pressure, velocity and temperature (0.26, 0.28 and
  0.62 %), the shock +0.03 cells, the rim of the contact +0.6 K (+1.4 K);
  16 outer iterations in the first step as before. Hydrogen cylinder,
  closed vessel, sound pulse, the Sod tube and the four restarts of the
  check script as before; the hydrogen tube continues bit for bit from a
  restart, and its cell fields on 2 and 4 ranks are those of one rank.
- **Results, low-Mach form** (new case `hydrogen_air_contact.toml`:
  hydrogen at 300 K pushes air at 560 K along a tube at 10 m/s, 20 ms):
  the temperature within 300.00 and 560.00 K (up to 586.9 K before), the
  air at x = 0.9 m between 9.80 and 10.25 m/s from step 41 on (9.65 to
  10.83); with both gases at 300 K between 9.987 and 10.016 m/s (3.2 to
  19.0); the mass account of a step at most 7·10⁻¹⁰; 24 outer
  iterations per step (23 before).
- **Left.** The ±2 % of the velocity with gases of different
  temperatures is the temperature's part: one gas with the same density
  ratio (air at 300 K against air at 3 500 K) wiggles as much in the
  all-speed form (98.6 to 103.5 m/s). It comes from the upwind face
  temperature of the energy against the interpolated face density;
  changing that changes the results of every gas with a varying
  temperature and is not done.
- **Changed results.** Every species mixture: the energy (every form),
  the face density (every form, where the composition varies) and the
  species storage (low-Mach time steps). The low-Mach reacting, spray,
  fog and moisture tests and the catalogue cases with mixtures pass with
  their bands (list in the hand-over of the stage).
- **Tests.** `hydrogen_air_contact_keeps_its_temperatures` now also holds
  the velocity within 3 % of 100 m/s, and
  `hydrogen_air_contact_at_one_temperature_keeps_its_speed` (new) the
  equal-temperature contact within 1 % and 300 Pa; the low-Mach case in
  `low_mach_hydrogen_air_contact_stays_sharp` (new, `species` tests).

### 9.17 Stage AS9b as built: the start of a fine mesh (2026-12-09)

With the step per cell of AS9a the plume of the 2.0 picture converged on
its check mesh of 31 284 cells, but not on the meshes of the picture
(171 000 and 381 500 cells): the fine runs grew pockets of near vacuum
behind the starting vortices, ω ran away in still air, and the coarse run
that came through (3000 outer iterations) broke down when it was carried
on to 5000. The maintainer's cards of 2026-12-09 (D453 to D456) asked for
four items.

- **ω in still air (D455).** Diagnosed on the fine mesh (381 500 cells):
  at the front of a turbulent region in slow or hot laminar gas ω falls to
  its floor, k_floor/(0.01 ν) ≈ 10⁻⁷, and the positive cross diffusion of
  SST, 2 σ_ω2 ∇k·∇ω/ω, which was an explicit source, then grows without a
  bound: one pseudo step took ω from 10⁻⁷ to 3·10⁵ in a still box, and in
  the run of the picture to 2·10¹⁷ in the hot cloud ahead of the jet head
  (x ≈ 1.1 m, 320 m/s), where the step of the cell is small. Two parts:
  (1) the pseudo step of the turbulence equations, which comes from the
  convective rates alone, is bounded by the reference speed across the
  longest side of the cell, 1/Δτ_P ≥ 0.3 U_max/(Co V_P/A_min), so that it
  no longer grows without a bound where the gas is at rest; (2) in steady
  all-speed runs the positive cross diffusion is linearised by its tangent
  (Patankar 1980, §7.2), S_u = 2 CD, S_p = −CD/ω*: the same value at
  convergence, and at most a doubling of ω per solve. With the bound
  alone the fine run broke down at its outer iteration 316 (ω 2·10¹⁷);
  with both it ran clean past 450 (ω from 370 to 1.9·10⁵). No floors of
  k or ω and no sustaining terms (the card).
- **The start from another run (D456).** `[initial.from]` names the mesh,
  the `fields.vtkhdf` and the overlaps (`kofl motion transfer OLD NEW
  OUT`) of a converged run on another mesh; the fields are handed over by
  the conservative transfer of the engine hand-over (EN1): the density by
  its limited second-order reconstruction, velocity, k and ω per unit mass,
  the temperature from ρT and the absolute pressure as the plain volume
  average, so that every new cell keeps the equation of state of an ideal
  gas exactly. `closure` (default 0.05) bounds the share of a cell that
  the other mesh does not cover (curved walls cut with different chords).
  Transient cases, restarts, ranks, moving meshes and the potential-flow
  start are refused (RUN027); the start is reported in the log (RUN028)
  and in the start values of `flow.json`. The meshes of the plume: 31 284
  to 171 000 cells with a closure of 3.4·10⁻², all ranges kept.
  KoflCraft reads the SU2 meshes of the plume for it (2D files extruded by
  `--thickness`) and measures the moments about the cell's centroid (a
  partial cover no longer depends on the origin).
- **The acoustic Courant number (D454).** With
  `courant_acoustic_start` it starts there and grows geometrically to
  `courant_acoustic` (20) over `courant_acoustic_ramp` (500) outer
  iterations: Co_a,n = Co_a,0 (Co_a/Co_a,0)^min(n/N, 1); without it
  Co_a is `courant_acoustic` from the first outer iteration, as in AS9a.
  The form was measured on the fine plume (381 500 cells, first order,
  from rest): its residuals fall by a factor of 100 in the first 60
  outer iterations, so a ramp tied to them (as the one of `courant`) is
  at 20 before the starting jet has left the nozzle. At 20 from the
  start the cores of the starting vortex pair emptied (16 K by outer
  iteration 400); at 5 throughout the start stayed calm (no limits after
  the first iteration) but slow, the jet head at x = 0.73 m after 600
  outer iterations and the vortex pair held beside the nozzle at
  x ≈ 0.2 m, |y| ≈ 0.23 m; with the ramp from 5 the cores emptied again
  once Co_a passed about 10 (102 K and 11 kPa at outer iteration 500).
  No form of the ramp brings a fine mesh from rest to a steady plume; the
  start from a coarser run does (below).
  A ramp from 5 as the default kept most counts of AS9a (the gas film 35,
  98 and 316 outer iterations against 36, 98 and 315, the plates at Mach
  0.2 and 0.8 641 and 839 against 639 and 848, the diffusers 2511 and
  2585 against 2507 and 2586), but the supersonic nozzle of
  `coupled_algorithm_finds_the_same_shock` took 322 outer iterations
  against 178 (204 with a ramp of 100, 238 with 200), and the jet of the
  check case settled about 500 outer iterations later. Since the counts
  of AS9a were to stay within about 10 % (D454), the ramp is off unless
  `courant_acoustic_start` is given: the nozzle takes 178 outer
  iterations again, the gas film 36, 98 and 315, and the other counts of
  AS9a stay within 3 % (the plate at Mach 0.2 641, at Mach 0.8 821
  against 848, the weak diffuser 2511 against 2507: item B). A violent start may still take
  `courant_acoustic_start = 5`; the jet of the check case then limits
  cells in 215 outer iterations instead of 468, with the same plume.
- **The check jet to 3000.** With items B and C the jet of the check case
  ends its 2000 outer iterations with a net mass flow of −8.5·10⁻⁷ of the
  inflow (−8.1·10⁻⁷ in AS9a, 1.4·10⁻⁶ with the ramp from 5): the plume
  still swings by about 10⁻⁶, the size of the case's mass check. The case
  now runs 3000 outer iterations (about 13 minutes): the net mass flow is
  −1.9·10⁻⁷ of the inflow, the first law closes to 1.1 %, the residuals
  are 9·10⁻⁵ (momentum) and 2 to 6·10⁻⁵, and the plume is the same
  (Mach 2.96 at most, 298 to 1705 K, lowest pressure 40.9 kPa; limits in
  457 outer iterations of the start, none at the end).
- **The diffuser judge.** It measured the Mach number ahead of the
  strong shock at a dip of 5·10⁻⁴ in front of it; it now takes the
  largest Mach number of the quarter throat height ahead (band
  unchanged): the shock at x/h* 2.43, Mach 1.368 ahead, its total
  pressure 0.996 of the inlet (+1.6 % against the exact normal shock).
- **The coarse plume to 5000 (item D).** The plume on 171 400 cells
  (`jet_plume.py --coarse --wide`) from rest with items B and C, 1500
  outer iterations of first order, 1500 of second order and eight times
  250 with the Mach number along the axis kept (GitHub run 48397792469,
  2026-12-09): it is not steady by the card's measure (the shock cells
  move by less than 1 % of their distance from the exit over the last
  1000 outer iterations). The first three shock cells (x = 0.028, 0.244
  and 0.42 m) hold from outer iteration 3250 on; behind x ≈ 0.86 m the
  maxima along the axis keep moving, and the largest Mach number of the
  field at the end of the 250-iteration stages is 3.14, 3.17, 3.46,
  8.67, 17.9, 6.88, 4.48, 2.99 and 4.47: spots of nearly empty, very fast
  gas on the axis that come and go. Before item B the same run broke down
  from outer iteration 3750 on.
- **What item D found: the axis of the second-order plume.** The plume
  of the check mesh (31 284 cells, converged) handed to 171 400 cells
  with `[initial.from]` breaks on the axis in second order within 150 to
  250 outer iterations, whatever the acoustic Courant number (the ramp,
  or 2 throughout); in first order (upwind momentum, energy and
  turbulence) the same start runs 1220 outer iterations to residuals of
  10⁻⁴ with no limit after outer iteration 150. With fields every ten
  outer iterations the defect is a loss of entropy where the oblique
  shocks of the shock cells cross on the axis (x = 0.9 to 1.2 m): after
  90 outer iterations the gas there is 148 J/(kg K) below the entropy of
  the jet core (−4 J/(kg K) in the converged plume of the check mesh,
  −11 J/(kg K) in the first-order run), its total temperature 1.4 % above
  that of the reservoir, and the shock flux is off there (its sensor sees
  no shock); the loss grows to −800 J/(kg K) by 150 and the cells run
  away (Mach 30, 10 K). A shock can only raise the entropy. The same
  loss appears in first order (−209 J/(kg K) at outer iteration 100) and
  decays there (−18 at 300); first order in momentum alone, in energy
  alone, in both, or in the turbulence alone does not stop the runaway.
  The shock flux does: with `[compressible] blending_threshold = 0.001`
  (default 0.005) it acts at those crossings, the loss stays at −100 to
  −142 J/(kg K) and falls to −34 by outer iteration 200, and the second-
  order run goes on without a limit. The pressure switch of the sensor
  falls with the strength of a wave, so the weak oblique shocks of a
  finer mesh stay below the default; the plume of the picture runs with
  0.001. Whether the default or the sensor should change (a check of the
  entropy, which the pressure switch does not see) is left open.
- **The plume of the picture.** On 171 400 cells with 0.001 the run goes
  on to 2500 outer iterations (from the hand-over of the converged
  31 284-cell plume, `courant_acoustic_start` 5): the first three shock
  cells on the axis (x = 0.25, 0.42 and 0.90 m) move by less than 0.6 %
  of their distance from the exit over the last 1000, the loss on the
  axis is −3 to −6 J/(kg K), Mach 3.01, 293 to 1705 K; the residuals stay
  near 3·10⁻⁴ and the net mass flow at 1.4·10⁻⁶ of the inflow (the plume
  still breathes downstream of x = 1.2 m). This is the hero picture of
  2.0 (maintainer card 2026-12-09, "The 171k plume now"). On 381 500
  cells, started from it, the run is calm for 300 outer iterations, then
  loses entropy in its first shock cells, now off the axis where the
  shock flux acts (−191 J/(kg K) at x = 0.43 m, y = −0.05 m, blending
  0.8; Mach 3.5 and 213 K by 600): a later item.
- **Tests.** `the_tangent_cross_diffusion_keeps_its_value_and_bounds_the_growth`
  (kernels), `a_coarse_run_starts_a_fine_mesh_conservatively` and
  `broken_starts_end_in_run027` (start_from.rs),
  `a_fine_gas_film_starts_from_the_coarse_one` (the gas film of V6b on
  200 × 32 cells started from its 100 × 16 run: the same mass flow, fewer
  outer iterations), and in KoflCraft
  `two_su2_meshes_hand_over_and_report_a_partial_cover` and
  `the_moment_measure_does_not_depend_on_the_origin`.

### 9.18 Stage AS9, first part, as built: the Mach disk of a round jet (2026-12-25)

The owner's go of 2026-12-25 covers the stages left of this step (AS9,
AS10) and a reacting afterburner built on them. This part is check V10;
the poppet valve (V9) is section 9.25.

- **The case.** `underexpanded_round_jet.toml`: air at 300 K from 15 bar
  through a round converging nozzle of 10 mm into still air at 1 bar, on a
  wedge of 2 degrees (`examples/meshes/round_jet.py`), k-ω SST, the
  coupled algorithm and the step per cell of AS9a. The reference is the
  measured law x/D = 0.67 √(p₀/pₐ) of Ashkenas & Sherman (1966); Crist,
  Sherman & Glass (1966) give a law 3.7 % shorter. The disk is where the
  Mach number on the axis falls through 1. No computed results of others
  are used (D201).
- **Result.** Distance of the disk from the exit over the exit diameter,
  steady runs with every residual below 10⁻⁵ unless noted:

| p₀/pₐ | measured x/D | 20 cells across the exit | 30 cells | 40 cells (the case) |
|---|---|---|---|---|
| 10 | 2.119 | 2.655 (+25 %) | 2.259 (+6.6 %) | 2.153 (+1.6 %) |
| 15 | 2.595 | 2.856 (+10 %) | 2.706 (+4.3 %) | 2.681 (+3.3 %) |
| 20 | 2.996 | 3.206 (+7.0 %) | 3.163 (+5.6 %) | does not settle |

  A captured shock is spread over about six cells and its sonic point lies
  at the downstream end of them, so the disk comes closer to the exit on
  a finer mesh. The check asks for 5 % at the ratio 15 on 21 280 cells.
- **Friction heat on planes without shear.** The energy equation took
  τ·u from every boundary face. On a symmetry or wedge plane and on an
  open boundary there is no shear, but the face velocity lags the pressure
  correction, so μ Δu/d was not zero; on the thin cells at the axis of a
  wedge and with an eddy viscosity the axis broke down (total temperatures
  of 112 to 494 K in gas of 300 K). Only faces with a given velocity
  (`MOM_FIXED`) do friction work now, on the host and in the kernel.
  Plane jets and meshes without an axis did not show it.
- **Turbulence of the air that enters.** The jet draws air in through the
  pressure boundaries around it. Without turbulence values there the air
  takes those of the cell behind the face, which feeds itself: ν_t of the
  still air grew to 1 m²/s and the disk moved 10 % (ratio 10) to 19 %
  (ratio 20) downstream. The case gives `k` and `omega`.
- **ω at its floor where air enters.** A negative cross diffusion of SST
  is a sink C/ω. Where the entering air has less k and much more ω than
  the cell, the sink beats every inflow once ω of the cell is small; the
  cells under the upper boundary stayed at the floor (4·10⁻⁵ 1/s, 10⁴ in
  the entering air), the ω residual at 1 and the jet unsteady. In steady
  all-speed runs, which have the tangent cross diffusion since AS9b, the
  sink is now at most ten times the destruction β ω²
  (`CROSS_SINK_FACTOR`); in turbulent layers the ratio is of order one,
  so the term is the published one there. Before it none of the jets
  with turbulence values in the outside air converged.
- **The sensor.** With the default `blending_threshold` of 0.005 the gas
  ahead of the disk ripples and the jets of ratio 20 on 40 cells do not
  settle (cells limited to the end); the case sets 0.001, with which they settle on 30 cells across
  the exit. The default stays: it is the one of the exact checks V2, V3, V5
  and V7 (section 9.5), and 0.001 marks more of a weak shock.
- **Open: strong disks on fine meshes.** At the ratio 20 on 40 cells the
  run stays at residuals of 10⁻³ also with 0.001. The gas in front of the
  disk loses entropy near the axis and the Mach number jumps from 4.5 to
  6.7 there: the defect of the fine plume of section 9.17, an entropy the
  pressure switch does not see. A sensor that watches the entropy is the
  next candidate.
- **Open, smaller.** The disk at the ratio 10 on 30 cells has a small bubble of
  reversed flow behind it that the finer mesh does not have. The shock
  flux acts in a strip of cells ahead of the disk and a shear layer that
  is not aligned with the mesh. Ratios above 20, a laminar jet and ranks
  or a GPU were not run.

### 9.19 Stage RV6 as built: the explicit path for detonations (D560, D561; 2026-12-25)

The hydrogen relief valve (L52) needs a detonation: a wave at Mach 5 with a
pressure ratio of 28 across its leading shock. The all-speed form carries
such a shock in an inert tube (Mach 4.8 with 30 outer iterations: velocity
within 4.8 % of the exact solution), at about 100 µs per cell and step,
and the time step of a detonation is that of the sound anyway. So D414
was opened for this one purpose: `[compressible] method = "explicit"`, in
`crates/foehncraft-flow/src/explicit/`, beside the all-speed form, with
the same case file, mesh, moving body, seal, flame-speed closure,
probes and field files.

**Equations.** The Euler equations of the mixture with
U = (ρ, ρu, ρE, ρY_k, ρθ), E the internal energy with the enthalpy of
formation plus ½|u|². A reaction moves mass between the species and
leaves the rest of U alone, so the ledger of mass and energy closes to
round-off whatever burns.

- **Flux.** HLLC (Toro, Spruce & Speares 1994) with Einfeldt's wave
  speeds; HLL on the faces of cells that touch a pressure ratio above 1.5
  (Quirk 1994: HLLC alone lets a shock along the mesh lines grow a
  carbuncle); the low-Mach correction of Thornber et al. (2008) elsewhere.
- **Reconstruction.** ρ, u, p, Y and θ linear from the least-squares
  gradients, limited by van Leer's function; two-stage Runge–Kutta of Shu &
  Osher (1988); the step from the acoustic Courant number (`courant`,
  default 0.5).
- **Moving mesh.** The faces sweep the volumes that the mesh loses and
  gains (the space conservation law of section 3.6), so a gas at rest
  stays at rest. The body and the mesh move once every 8 steps.
- **Seal.** A face of `[[mesh_motion.seal]]` is open by the share
  lift/(lift + gap). The gap of the mesh can then be centimetres high,
  and its cells do not set the time step.
- **Open boundary.** Gas at the given pressure and the start's temperature
  and composition stands outside; the flux between it and the cell is the
  same HLLC flux.

**Ignition (D561).** The reaction zone of a hydrogen–air detonation is
about 0.2 mm long. The gas carries an induction progress θ that grows
with 1/t_i(T_u, p, X_H2), a table of ignition delays of `konnov-h2` in
constant-volume reactors (`data/detonation-konnov-h2.txt`, written by
`examples/detonation_table.rs`); at θ = 1 the cell burns within
`excitation_time` (after Ettner, Vollmer & Sattelmayer 2014). T_u is the
temperature the fresh gas would have at the enthalpy of the cell, so a
half-burnt flame cell does not ignite by its mean temperature. Complete
burning to water made the wave 5.5 % too fast; the cell therefore
burns to the share λ_eq(T, p, X_H2) that has the enthalpy of the full
equilibrium with its OH, H and O, and burns on as it cools. With that the
Chapman–Jouguet wave of the four species of the flow (1986 m/s, 16.0 bar at
stoichiometry) lies within 0.7 % of the one of the full equilibrium
(1975 m/s, 15.9 bar). The run prints both.

**Checks.**

| check | result |
|---|---|
| shock tube at Mach 4.8, 400 cells, exact Riemann solution | mean distance: density 0.15 %, velocity 0.42 %, pressure 0.10 % |
| detonation tube, 2 m, 800 cells | 1992 m/s at its end, 1986 m/s exact for its gas (+0.3 %); the same speed on 100 to 1600 cells |
| closed 1 m box of 20 % hydrogen, slow flame | all hydrogen burnt; mass and energy to 4·10⁻¹³ |
| gas at rest on a moving mesh | stays at rest to round-off |
| run and restart, one and several threads | the same bits |
| container with the plate, moving mesh | mass and energy to about 10⁻¹⁵ |
| cost | about 1 µs per cell and step on 4 cores alone, 1.8 µs while sharing them |

**Limits.** No viscosity, heat conduction, turbulence model, gravity,
radiation, liquid, GPU or ranks; at most four species; an ignition table
from 700 K up for hydrogen in air only. The cells of centimetres do not
resolve the cellular structure of the wave: the pattern in the peak
pressure follows the mesh, not the 1 cm of a measured soot foil. An
igniter must be strong and large enough: 5 cm at 30 bar and 2500 K sends
out a shock that ignites nothing.

### 9.20 Stage RV7 as built: from a flame to a detonation (D561; 2026-12-25)

No new model: the flame-speed closure burns the front, all fresh gas carries
its induction progress, and gas that the flame has compressed for long
enough ignites by itself. `hydrogen_container_ddt.toml` puts four stacks of
cargo into the container of RV6 and lights it with a burnt kernel of 8 cm.

| event | time | plate lift |
|---|---|---|
| lift-off | 20.7 ms | 0 |
| first self-ignition, in the slot under the plate's edge | 25.2 ms | 12 mm |
| detonation in the last metre, 1979 m/s (exact Chapman–Jouguet speed 1991 m/s) | 26.3 ms | 46 mm |
| wave at the far wall, 43 bar | 26.8 ms | 66 mm |
| plate at its stop | 27.5 ms | 100 mm |

The burning speed decides whether a detonation comes: the wrinkling factor
of at most 16 stands for the flow between the stacks, which cells of 2 cm do
not resolve. With at most 6, on cells of 4 cm, only the last corner ignited
by itself. The place and the time of the ignition are therefore not a
prediction. Open: the transition against a measured tube with obstacles
(the owner's card 9 leaves the hero cases without a validation).

### 9.21 Stage RV8 as built: the container in three dimensions (2026-12-25)

The explicit path knew no dimension from the start; `hydrogen_container_3d.toml`
is its first case in 3D: half of the container of RV7 with a width of 2.4 m,
378 136 cells of 4 cm, a square vent and plate, two of the four stacks with
an aisle along the middle.

**The mesh for the lift.** The plan foresaw layers of cells that come and
go under a plate that lifts far (MS1b). They are not needed for a plate that
lifts off a flat seat: `[mesh_motion] morphing = "column"` gives every node
the weight w = g(s)(1 − σ(r/R)), linear along the axis between seat, plate and
the end of the domain, and falling to zero across it before the first wall.
Nodes move along the axis only, so a hexahedron folds only when one of its
edges along the axis vanishes, at a lift of the whole space above the plate.
The gap cells stretch with the lift: their count stays, their resolution
does not. The harmonic weights folded a 4 cm mesh at 3 cm of lift.

**The springs.** Four conical coils of stage RV9; the case holds twice
their table (half model). The pictures draw the wire in the shape its beam
elements have at the lift of the plate, card 7's "visual first"; the gas does
not see the wires.

**Result.** Lift-off 24.1 ms, first self-ignition 27.7 ms, far wall 39 bar at
29.9 ms, stop 31.0 ms; the front runs at 2080 m/s over the last 0.9 m (CJ 1991).
7009 steps, 35 minutes on 4 cores. In 2D the same events lie about 3 ms earlier.
Not built: tilting of the plate, cell layering (MS1b), the wires in the gas
(card 7's second part), GPU and ranks for the explicit path. The restart file
now carries the highest pressure and the first ignition, which a continued
run had named again.

### 9.22 Stage AS10, first part, as built: the far field (2026-12-25)

`type = "far-field"` closes a box in the open: a given stream (`pressure`,
`velocity`, `temperature`, with turbulence its values and with
`[species]` its composition) far away, and every face finds out by itself
whether gas enters or leaves, below or above the speed of sound.

- **The face state.** The wave of the cell and the wave of the stream
  meet at the face with one pressure and one velocity, both taken as
  isentropic: the two-rarefaction solution of the Riemann problem (Toro
  2009, section 9.4.1), in closed form. For one entropy on both sides it
  is the pair of Riemann invariants u ± 2c/(γ − 1) of the usual
  characteristic condition; where hot or cold gas touches the boundary,
  the invariants of the raw speeds of sound would push the pressure away
  from that of the stream, this solution does not. Entering gas has the
  temperature on the isentrope of the stream, its composition and its
  turbulence; leaving gas those of the cell. Above the speed of sound the
  face takes the state of the upstream side alone.
- **In the solver** a far field is a pressure boundary whose value is
  renewed in every outer iteration, so SIMPLEC, PISO and the coupled
  algorithm, steady and transient runs take it without a form of its own.
- **Refused:** without the all-speed form, with a cubic equation of
  state (its waves are not those of an ideal gas), without the turbulence
  values or the composition of the stream when the case needs them.
- **An airfoil at Mach 2, exact.** `diamond_airfoil_mach2.toml`: a
  diamond of 10 % thickness at 3 degrees in a box of four far fields, the
  incidence only in the velocity of the stream. On 17 280 cells
  (80 along the chord) the run converges to 10⁻⁸ in 662 outer iterations.
  Pressures of the four faces over that of the stream: upper front 1.1626
  (exact 1.1624), upper back 0.5928 (0.5949), lower front 1.5983
  (1.5974), lower back 0.8534 (0.8577); lift 0.1230 against 0.1232
  (−0.2 %), wave drag 0.02995 against 0.02984 (+0.4 %). The check asks
  for 2 %.
- **A pulse that leaves, exact.** `pressure_pulse_far_field.toml`: the
  benchmark of Tam & Webb (1993), a round pressure pulse in a stream of
  Mach 0.5 along the diagonal of the box, so that the ring meets the
  sides at every angle. Largest difference from
  the exact solution, over the height of the pulse: 2.2 % before the ring
  reaches the sides (1 ms), 4.0 % at the end (2 ms); root mean square
  0.8 %. A condition that looks along the normal of the face only returns
  (1 − cos θ)/(1 + cos θ) of a wave that arrives at the angle θ, 17 % at
  45°, of a ring that has fallen to a seventh of the pulse by then. With
  the usual conditions (`pressure_pulse_fixed_outlets.toml`) the
  difference is 22 %. The check asks for 5 %.
- **Where not to use it.** A jet that draws gas in from the side or a
  wake that leaves: the far field holds the stream there and pushes
  against both. Take `static-pressure-outlet` behind the body, and around
  a jet into still air.
- **Tests** (`crates/foehncraft-flow/tests/compressible.rs`):
  `far_field_faces_take_the_waves_of_both_sides`,
  `far_field_lets_the_pulse_leave`,
  `far_field_brings_the_stream_into_the_box`,
  `far_field_settings_are_checked`.
- **Open.** No vortex correction for the lift of a subsonic airfoil in a
  small box; no real gas; not run on several ranks or a GPU.

### 9.23 All parts together: a reacting afterburner (2026-12-25)

The case the all-speed plan was made for beside the hydrogen work: a
flame at Mach 0.2 and an under-expanded plume in one steady run
([gallery 538](../gallery/species.md#reacting-afterburner)).

- **The case.** `afterburner.toml`, a wedge of 2 degrees, 18 770 cells:
  exhaust gas (3.1 bar, 1000 K, 17 % oxygen) in a pipe of 0.8 m, methane
  from two rings, two V-shaped flame holders, a converging-diverging
  nozzle (throat 0.56 m), the air at 11 km at Mach 0.8 through two far
  fields and a pressure outlet behind the jet. k-ω SST, hybrid flux with
  the threshold of stage AS9, eddy dissipation with the two steps of
  Westbrook & Dryer. `afterburner_unlit.toml`: no fuel, the throat closed
  to 0.455 m, the same air flow.
- **Numbers.** Converged to 10⁻⁶ in 1068 and 635 outer iterations. Lit:
  62.24 kg/s, 1973 K at the nozzle exit, 88.9 kN; unlit: 59.72 kg/s,
  999 K, 60.3 kN. Thrust per mass flow 1.416 times larger, root of the
  total temperatures 1.405. The first law of the lit run closes to
  7·10⁻⁵ of the energy flows; read from the cells of one cross-section at the
  nozzle exit, carbon is 0.7 % and the heat 2.1 % above what was given.
  On 9 265, 18 770 and 36 162 cells the thrust is 88.6, 88.9
  and 89.1 kN, the temperature 2007, 1973 and 1955 K, the released share 76 %.
- **The solver fix.** Without `kinetic_limit` the eddy dissipation model
  ran the reverse of the CO oxidation at the mixing rate. The first
  reaction of a pair now runs alone; with the limit nothing changed.
- **What failed.** Fuel rings on the radii of the flame holders: wakes at
  twice the stoichiometric fuel, blow-out. The Arrhenius limit: blow-out,
  the two-step scheme is too slow at 1000 K. A mesh of 75 080 cells from
  the same rough start: the opening jet broke down on its axis after
  113 outer iterations.
- **Not a validation:** no measurement of this geometry. Checks are the
  balances and the thrust law.

### 9.24 Stage AS10, second part, as built: liquids with a speed of sound, the plenum (2026-12-25)

- **The liquid.** `density = { form = "compressible-liquid", density,
  sound_speed }` is the stiffened gas ρ = (p + π)/((c_p − c_v) T),
  h = c_p T (Le Métayer, Massoni & Saurel 2004). Its two constants follow
  from the density and the speed of sound at the operating pressure and
  the temperature of the case: γ = 1 + c²/(c_p T), π = ρ c²/γ − p. For
  water at 20 °C and 20 bar γ = 2.791 and π = 7844 bar.
- **In the solver** such a liquid is an ideal gas at the pressure p + π:
  the operating pressure of the density is raised by π, every other
  equation, the total energy included, stays as it is, and the reported
  pressures are lowered by π. So the coupled algorithm, the boundaries
  and the far field take liquids without a form of their own.
- **Its limits.** The thermal expansion of the form is 1/T, about
  fifteen times that of water at 20 °C: it is for pressure waves, not for
  heating or buoyancy. One phase: below zero pressure the run goes on
  with a tension and names it (CMP014). Refused outside the all-speed
  form and with `[species]`.
- **Water hammer, exact (check V11).** `water_hammer.toml`: water of
  1 m/s in a pipe of 10 m, a valve that shuts within 1 ms. Pressure rise
  1.0003 of ρ c Δu (Joukowsky 1898), fall after the reflection 0.9990,
  period 0.9993 of 4 L/c; root mean square difference from the exact
  pressure at the valve 1.1 % of the rise over two periods, largest
  overshoot 6.7 %. A valve that shuts at once makes the same plateaus,
  but the front is one cell wide and rings: +10 % at the start, +50 %
  after the first reflection (the pressure-based flux has no dissipation
  for a weak jump, and the switch of the hybrid flux follows the relative
  jump of p + π, 0.2 % here).
- **The plenum.** `plenum = { volume, temperature }` on a static-pressure
  outlet replaces its fixed pressure by that of a vessel: mass and energy
  of one well-mixed ideal gas, dM/dt = ṁ, dE/dt = Σ ṁ (h + ½ u²), taken
  with the trapezoidal rule and renewed in every outer iteration with the
  fluxes of that iteration, so vessel and flow close together. Gas that
  flows back has the temperature of the vessel. `discharge_area` and
  `discharge_pressure` add an isentropic nozzle out of it, choked where
  the pressures ask for it. The state is part of the restart file, the
  sums are the same bits on any number of ranks.
- **A tube with a vessel, exact.** `plenum_resonator.toml`: the standing
  wave of a closed tube with a vessel of its own volume, tan(k L) =
  −k V/A: frequency to 10⁻⁴, amplitude 0.9995 after two periods.
- **A nozzle fills a vessel, exact.** `nozzle_fills_vessel.toml`: dp/dt
  0.9971 of γ R T₀ ṁ*/V (the nozzle stores 0.7 % of the vessel's volume
  itself), the shock walks from 2.34 l to the throat along its
  quasi-steady place.
- **Tests:** `a_vessel_at_the_end_of_a_tube_sets_its_tone`,
  `a_closing_valve_raises_the_pressure_by_joukowskys_law`,
  `plenum_settings_are_checked`,
  `compressible_liquid_settings_are_checked`, the case `plenum` of
  `restart_continues_bit_identically`, and the unit tests of `plenum.rs`
  and `materials.rs`.
- **Open.** A plenum in a steady run, with a mixture, a real gas or a
  liquid; a liquid with its own thermal expansion; the semi-implicit
  variant of the stage stays a later option. Not run on a GPU.

### 9.25 Stage AS9, second part, as built: an exhaust valve (2026-12-25)

Check V9: the bench of Winroth, Ford & Alfredsson (2018), one exhaust
valve of 41 mm between a cylinder of 2 litres and a pipe of 35 mm, held at
a fixed lift, and opened while the cylinder empties. No solver code
changed; the stage is a mesh, two cases and their comparison.

- **The mesh.** `examples/meshes/poppet_valve.py` makes one block of
  quadrilaterals at any lift from 1 to 8 mm, whose lines leave the valve
  and the seat at right angles; no engine mesher is needed for one valve
  on a wedge. Its smallest open area at 7 mm is 0.776 of the largest in the paper's own
  curve (the paper: 0.775). The paper has no dimensioned drawing: its
  text gives the port, the head, the angles and the cylinder, the rest is
  read off its figure 3 (a sketch); the mesh lies on its lines within
  0.05 mm, apart from a groove of 1 mm behind the seat that is left out.
  The reading is worth about 5 % of the gap at 1 mm and 1 % at 4 mm.
- **The valve's cone is 45.5 degrees on the bench**, the seat's 45. The
  mesh has 45 for both. The paper does not say which edge touches first:
  the smallest area is the same if it is the inner one, and 3.8 % (1 mm)
  to 0.7 % (6 mm) larger if it is the outer one. A larger area does not
  explain a bench that passes less.
- **At a fixed lift** (`poppet_valve_bench.toml`, 300 kPa and 293 K in the
  cylinder, k-ω SST, the coupled algorithm). The discharge coefficient is
  the mass flow over that of a choked flow without losses through the
  smallest open area:

| lift (mm) | coefficient, computed | measured | difference | p₀/p_seat, computed | measured |
|---|---|---|---|---|---|
| 1 | 0.960 | 0.745 | +29 % | 1.51 | 1.51 |
| 2 | 0.972 | 0.908 | +7 % | 1.59 | 1.74 |
| 3 | 0.967 | 0.903 | +7 % | 1.81 | 1.95 |
| 4 | 0.965 | 0.910 | +6 % | 2.03 | 2.19 |
| 5 | 0.964 | 0.934 | +3 % | 2.32 | 2.43 |
| 6 | 0.973 | 0.939 | +4 % | 2.47 | 2.52 |

- **Not the numerics.** At 4 mm the coefficient stays between 0.962 and
  0.967 with 1.5 times the cells in both directions, with 40 % of the
  cells, with a
  `blending_threshold` of 0.001 to 0.05, with the Kato–Launder production
  and without a turbulence model. At 1 mm the gap is a slot of 0.7 mm
  with thin layers on its walls, in which friction cannot take a quarter
  of the flow. The missing flow of the bench is that of a lift 0.13 to
  0.22 mm smaller, at all six lifts; a play or a bending of that size
  in the valve's drive would explain it, but this is a guess and the paper does not
  say it. No band was moved to hide it: the check asks for 10 % at 4 mm,
  and the feature's grade stays *partial*.
- **The seat's ledge.** The bench's seat starts with a ledge of 0.3 mm.
  The gas separates behind it, and the bubble sets the pressure on the
  seat, 2 % (6 mm) to 9 % (2 mm) too high: SST closes the bubble too early
  (without a turbulence model it is longer and p₀/p_seat at 4 mm is
  2.23). A first mesh whose smoothing turned the ledge into a ramp had
  no bubble at all.
- **The pipe settles last.** After 1500 iterations the residuals stand at
  10⁻³ and the flow out of the pipe is up to 0.4 % off that into the gap;
  after 2000 it is 10⁻⁴ and 0.01 %, in five minutes on one core.
- **While it opens** (`poppet_valve_blowdown.toml`). The whole cylinder is
  in the mesh, at 497 kPa; the valve opens from 1 to 7.1 mm in 4.7 ms as
  the measured lift at 1350 rpm. The nodes between valve and seat follow by one
  expression of the case file, d_s/(d_s + d_v) of the stroke with the distances
  along x to the two walls; no cell folds.
  The gas left in the cylinder stays on its isentrope to 0.003 %. The
  mass flow follows from the mass in it, a mean over eight places
  along the cylinder (sound runs to and fro there), and from the volume that
  the valve takes as it moves in:

| lift (mm) | mass flow, computed (kg/s) | measured | difference | coefficient, computed | held at that lift |
|---|---|---|---|---|---|
| 2 | 0.187 | 0.130 | +43 % | 0.964 | 0.972 |
| 3 | 0.279 | 0.201 | +39 % | 0.965 | 0.967 |
| 4 | 0.364 | 0.268 | +36 % | 0.955 | 0.965 |
| 5 | 0.446 | 0.335 | +33 % | 0.952 | 0.964 |
| 6 | 0.522 | 0.404 | +29 % | 0.953 | 0.973 |

  In the run the opening valve passes what the valve held at the same
  lift passes, less up to 2 %: the flow is quasi-steady. The bench found about 0.68 for
  the opening valve, a quarter below its own values at a fixed lift, and
  its authors conclude that the discharge is not quasi-steady. An
  axisymmetric RANS run with the valve's motion does not reproduce that,
  and the cause of the difference is open. A part is in the evaluation:
  the bench takes the volume of the cylinder as fixed, while the valve
  that moves in carries 2 to 4 % of the mass flow with it. The check judges
  the isentrope and the coefficient, and prints the measured values
  beside them without judging them.
- **What the bench can prove (2026-12-26).** The solver meets the exact
  choked-flow and emptying cases within 0.3 % (V3: mass flow 3·10⁻⁵, V8:
  pressure 1.3·10⁻³, the nozzle that fills a vessel 3·10⁻³); separation
  at a sharp edge is check V17 (section 9.26). The remaining difference
  to the bench is within a plausible error of the lift for the fixed
  valve; the data for the opening valve are not consistent enough to
  validate against. This is our reading, not the authors':
  - *Fixed, 1 mm.* The measured flow and the measured seat pressure
    together leave 71 % of the gap at the pressure tap open to the flow,
    0.2 mm of 0.7 mm blocked; in the run it is 8 %. A lift 0.2 mm smaller
    than the nominal one gives the same.
  - *Fixed, 2 to 6 mm.* 0.13 to 0.22 mm of lift are enough. The paper
    states no uncertainty of the lift. But a part of our geometry is read
    off a sketch, and the seat pressure of the run is up to 9 % off: the
    3 to 7 % cannot be given to one side.
  - *Opening, filling pressure.* The start temperature is the same and
    the gap is choked, so the coefficient at a lift can depend on the
    filling pressure through the Reynolds number only, which hardly
    matters at the fixed valve. The opening valve of the bench has 0.67 at
    300 kPa and 0.50 at 500 kPa (figure 16, 800 rpm, 3.5 mm).
  - *Opening, speed.* The slower the valve opens, the closer it should
    come to the fixed one (0.91). The bench goes the other way: 0.68 at
    1350 rpm, 0.50 at 800 rpm (figure 17, 500 kPa, 3.5 mm). The authors
    explain both by the time scale of the emptying cylinder.
  - *Opening, lift.* The narrowest place jumps along the seat at a lift of
    6.9 mm, and with it the pressure at the tap. Fixed runs at 6.0, 7.1,
    7.5 and 7.9 mm give 0.41, 0.56, 0.63 and 0.65 of the cylinder's
    pressure: the jump has begun by 7.1 mm. On the bench it comes at 7.6 to
    7.8 mm, at every speed (figure 15), as if the lift were 0.7 mm smaller
    than stated. That would explain about half of the missing flow at 7 mm; the
    rest has no explanation.
- **How long it takes.** 470 steps of 10 µs with 10 outer iterations on
  8 928 cells: 17 minutes on three cores. The mesh of the fixed lifts
  (22 288 cells with the cylinder) needed 9 s per step.
- **Open.** Pressures other than 300 kPa at a fixed lift; the groove
  behind the seat and the valve's guide in the pipe (left out); a cylinder
  with a piston and two valves (EN7, with the engine mesher).

### 9.26 Separation at a sharp edge as built (2026-12-26)

Check V17, asked for by the maintainer after the valve of section 9.25:
is a difference of some percent the fault of the bench or of the solver?
Every exact case so far has smooth walls. In a valve the gas leaves the
seat at an edge, and nothing had tested that by itself.

- **References.** Exact: S. A. Chaplygin, *On gas jets* (1902, NACA TM
  1063), the plane jet out of a slot in the wall of an endless vessel, by
  a series in the plane of speed and direction, up to Mach 1 on the edge
  of the jet. `tools/plot/orifice.py --exact` sums it: 0.6110 for a liquid (π/(π + 2)),
  0.7446 at Mach 1. The usual hypergeometric series loses all digits
  beyond some ten terms; a Riccati equation for the logarithmic
  derivative of each term does not. Measured: E. E. Callaghan & D. T.
  Bowden, NACA TN 1947 (1949), round holes in a plate of 1/16 inch,
  ratios 1.15 to 3.2, flow meter accurate to 2 %; their fit in the
  pressure ratio and the Reynolds number.
- **Cases.** `sharp_edged_slot.toml` (plane, slipping walls, vessel 60 half
  heights high, no turbulence model, pressure-based flux) and
  `sharp_edged_orifice.toml` (wedge, a hole of 5/8 inch in a pipe of 6
  inches, k-ω SST, hybrid flux with the threshold 0.05). One tensor grid,
  `examples/meshes/orifice.py`, N cells from the axis to the edge, the
  smallest 0.24/N of that length; 800 iterations with the coupled algorithm.
- **Slot**, computed over exact:

  | ratio | exact | N = 24 | N = 48 |
  |---|---|---|---|
  | 1.4286 | 0.679 | 0.680 (+0.2 %) | 0.678 (−0.1 %) |
  | 1.6667 | 0.713 | 0.715 (+0.2 %) | – |
  | 1.8929 | 0.745 | 0.747 (+0.4 %) | 0.745 (0.0 %) |

  The set viscosity (10⁻³ Pa s, Reynolds number 3000 of the slot) thickens the edge of the
  jet; four times as much gives about +1 % at the first ratio.
  Even so the thin edge of the jet never quite comes to rest: the momentum
  residual stays near 10⁻², the first law 1 to 4 % open (BAL004) and the mass balance up to
  3·10⁻⁶, just above foehn's limit of 10⁻⁶, while the flow holds within 0.2 %. Other limiters,
  smaller steps and a shorter stretch of still air change neither; twenty times the
  viscosity settles it, at +1.8 %. The check script allows both for this step.
- **Round hole**, computed over measured:

  | ratio | measured | N = 24 | N = 48 | N = 72 |
  |---|---|---|---|---|
  | 1.5 | 0.669 | 0.675 (+0.9 %) | 0.675 (+0.8 %) | 0.674 (+0.8 %) |
  | 2.0 | 0.739 | – | 0.745 (+0.9 %) | – |
  | 2.5 | 0.778 | – | 0.783 (+0.5 %) | – |
  | 3.0 | 0.805 | 0.805 (0.0 %) | 0.801 (−0.5 %) | 0.800 (−0.6 %) |

  The Kato–Launder production gives 0.0 % at the ratio 3 on N = 24.
- **The shock flux at the edge.** The first set of runs used the threshold
  0.001 of the round jet of section 9.18. The hybrid flux then takes the
  fall of the pressure at the edge for a shock and is first order there.
  Hole at the ratio 1.5: +8.5 % (N = 24) and +3.3 % (48); at 3:
  +3.5 and +1.7 %; slot: +2.3 % (24).
- **The open first law was a setting.** With `[solver.energy] relaxation`
  at its default 0.9 the first law of the end state was open by 14 %
  (slot) and 6 % (hole) of its largest term after 1000 iterations (BAL004): the
  relaxation holds back the total energy of the slow gas round the jet. After 4000 iterations 0.4 %
  were left, with a relaxation of 1.0 0.1 % and less after 1000 (hole 2·10⁻⁴). The bench valve of section 9.25 closes to 10⁻⁵ with
  1.0, with the same discharge coefficient.
- **The older jets hold (checked 2026-12-26).** They run until
  converged, not for a set number of iterations, and close the first law with the default too:

  | Case | Relaxation 0.9 | 1.0 |
  |---|---|---|
  | round jet (V10): Mach disk, first law | 2.681 D, 5·10⁻⁸ | 2.681 D |
  | jet start (9.15, with the old cap of ν_t): largest Mach number, first law | 2.893, 2·10⁻⁵ | 2.897, 9·10⁻⁶ |
  | afterburner, unlit: thrust, first law | 60.26 kN, 5·10⁻⁴ | 60.28 kN, 2·10⁻⁵ |
  | afterburner, lit: thrust, first law | 88.92 kN, 7·10⁻⁵ | diverges from the cold start in iteration 86 (RUN014) |

  They keep the default. So 1.0 is for a subsonic jet that settles
  slowly, not for the start of a flame.
- **The lit afterburner is not at rest at its stopping point.** Run on
  past 10⁻⁶ its residuals go back to 5·10⁻⁴ every 600 iterations and fall again, with
  either relaxation. After 1700 iterations: 88.95 kN and 1977 K with 0.9, 88.91 kN and
  1984 K with 1.0, first law open by 0.5 and 0.8 %. The thrust is good to
  0.1 %, the exit temperature to about 10 K. The round jet likewise: at 1.0 it was at 10⁻⁸
  after 2600 iterations and back at 10⁻³ after 3000, with the disk in place.
- **A slot without viscosity has no steady flow.** With k-ω SST and the viscosity
  of air the slot stood at +1.0 % for some 700 iterations, on eddy viscosity left over from
  the start, and then moved to +2.3 % (N = 24) or wandered between +0.2 and +4 % (36).
- **For the valve.** At an edge the solver is right within 0.9 % on
  meshes like that of the valve. The +3 to +7 % of the bench valve do not come from
  the way the jet leaves an edge (bubbles that close again on the seat are not
  covered here); the shock flux is not the cause either, since the valve passes the same
  at thresholds of 0.001 to 0.05.

## 10. Checks

D201: exact solutions and measurements only; no numbers of other codes.

| # | Case | Reference | Stage | What is checked |
|---|---|---|---|---|
| V1 | Sound pulse in a tube, one and two dimensions | exact (linear acoustics) | AS1 | speed, damping against step and mesh, order. **AS1, AS2:** one dimension, `sound_pulse_tube.toml`, at the isentropic speed 347.2 m/s since AS2: velocity error 1.0·10⁻³ (L2) and 3.1·10⁻³ (largest), pressure 2.7·10⁻³; observed order 1.99; the pulses 42 mK warm, the gas of the start pulse 85 mK cold; total energy to 2·10⁻¹⁴ J; at an acoustic Courant number of 2.8 (eight outer iterations) the pulses keep 94 % of their height. Two dimensions: the tone burst `sound_burst_box.toml` as a picture; the exact two-dimensional pulse is open |
| V1b | A closed tube filled through an inlet | exact for a uniform pressure and no conduction: p/p₀ = exp(γ u t/L), M/M₀ = 1 + (exp(γ u t/L) − 1)/γ, T(x) = T_in (1 − x/L)^(−(γ − 1)) up to the contact at L (1 − e^(−u t/L)) and T_in e^((γ − 1) u t/L) behind it | AS1, AS2 | **AS2:** `compressible_tube_filling.toml`: pressure ratio 1.150254 to 1.150257 against 1.150254 after 10 ms, mass ratio 1.107349 against 1.107337 (the time error of BDF1), 312.239 K at the closed end against 312.238 K; without conduction the total energy rises by (h_s + ½u²) ΔM to 7·10⁻¹¹; the mass account of every step to 5·10⁻⁹ with twelve outer iterations. (AS1 alone, at constant temperature: e^(u t/L)) |
| V2 | Shock tubes: Sod, Lax, two rarefactions, strong shock | exact Riemann solution (Toro 2009) | AS3b | shock position and plateaus, total energy to round-off, order near 1 at the shock, entropy never falls. **AS3b:** `shock_tube_sod.toml`, `shock_tube_lax.toml`, `shock_tube_two_rarefactions.toml`, `shock_tube_strong.toml` on 400 cells with the hybrid flux: shocks within 0.06 cells of the exact place (pressure-based: 0.24 to 0.54 cells behind), overshoot behind the shock 1.7 % (Sod), 6.5 % (Lax) and 6.2 % (ratio 30) of the jump against 27 to 34 %; mean errors of density, velocity and pressure 0.16 to 1.35 % (table of section 9.5); mass of the closed Sod tube to 3·10⁻¹⁰, total energy to 5·10⁻¹⁰ J, the mass account of every step to 3·10⁻⁹. The tubes are moderate ones: Toro's tests 2 and 3 fail at the start (section 9.5). Order and entropy condition are not measured yet |
| V3 | Converging–diverging nozzle | exact quasi-one-dimensional theory | AS3 | choked mass flow, shock position against back pressure, total pressure loss. **AS3:** `nozzle_shock.toml`, A/A* = 1 + 2.2 (x/l − 1.5)² on one row of 120 cells, steady: mass flow 3.1·10⁻⁵ below the choked one; shock at 2.107 l against 2.099 l for a back pressure of 0.6784 p₀ (a third of a cell), within 0.009 l for nine back pressures from 0.5 to 0.98 p₀ (shock Mach numbers 1.25 to 2.46); total pressure behind the shock 0.6879 against 0.6882 p₀; pressure within 1.4·10⁻³ in front of the shock and 3·10⁻⁴ behind it, total enthalpy within 2·10⁻⁴, outside the cells that ring; supersonic outlet at Mach 3.359 against 3.344 and 0.01640 p₀ against 0.01640. The coupled algorithm gives the same shock at 0.68 and 0.85 p₀ in 99 and 68 iterations (SIMPLEC 391 and 472). **AS3b:** with `flux = "hybrid"` the overshoot behind the shock is 0.8 to 2.5 % of the jump against 15 to 22 %, the shock within 0.2 cells of the exact place, for back pressures of 0.5 to 0.95 p₀ (table of section 9.5) |
| V4 | Transonic diffuser, weak and strong shock | measurements of Bogar, Sajben & Kroutil (1983); comparison only, no data in the repository until the terms are known | AS8 (it needs a turbulence model, which the all-speed form refuses until then) | wall pressure, shock position; the strong case separates and is hard for RANS: a number, not a promise. **AS8:** `sajben_diffuser.toml` with k-ω SST on 29 120 cells (wall points of the NPARC archive in `examples/meshes/sajben.py`): the weak shock at x/h* = 1.68 with Mach 1.224 ahead, the strong one at 2.43 with Mach 1.369 and reversed flow along the upper wall from 2.17 to 6.59; total pressure ahead of the shocks 0.997 and 0.998 of the inlet, behind them −0.5 % and +1.4 % from the normal-shock ratio (section 9.13). The comparison with the measured wall pressures waits for the maintainer's decision (A10) |
| V5 | Supersonic wedge and expansion corner | exact (oblique shock relations, Prandtl–Meyer) | AS3c (it needs a supersonic inflow) | shock angle, states behind. **AS3c:** `wedge_mach2.toml` (Mach 2, 10°, 90 × 60 cells, hybrid flux): p₂/p₁ 1.7062 against 1.7065, Mach 1.6403 against 1.6406, the flow at 9.999°; the shock within 0.4 cells of its place on two lines (39.31°); 9.3 % of the jump as an overshoot (32 % with the pressure-based flux); wave drag and lift of the wall +0.6 % and +0.9 %. `expansion_corner_mach2.toml` (10° away, pressure-based flux): p₂/p₁ 0.5421 against 0.5480, Mach 2.3910 against 2.3848, −10.18°; the fan too wide and with ripples of −4 % to +2 % of p₁ behind it at this mesh (section 9.6). The observed order is not measured yet |
| V6 | Low-Mach limit: lid cavity, the 7c cavity with a large temperature difference, a step | our own low-Mach results on the same mesh and their references | AS1 | the difference falls with the Mach number squared; no checkerboard; steady state independent of the step. **AS1:** the lid cavity with a lid 3 K warmer, `cavity_re100_compressible.toml`, Mach 0.003: 4·10⁻⁷ of the lid velocity from the low-Mach form (M² = 7·10⁻⁶), the same 446 iterations, the same pressure level of the closed cavity. The 7c cavity with gravity and the step follow with their stages (gravity AS4, turbulence AS3) |
| V6b | A gas film: an ideal gas at one temperature creeping through a gap with a pressure ratio of 2 | exact for h/L → 0 and Re h/L → 0: the Reynolds equation of a gas film, p² linear, mass flow h³(p₁² − p₂²)/(24 μ R T L) (Reynolds 1886; Harrison 1913; the limit without slip of Arkilic, Schmidt & Breuer 1997) | AS1b | a density change by a factor of 2 at Mach 0.004, which the low-Mach form cannot give; SIMPLEC and the coupled algorithm on the same solution. **AS1b:** `gas_film_gap.toml`: mass flow of observed order 2.02 on 100 × 16 to 400 × 64 cells, on N cells across the gap 1 + 2/N² times the exact value to 2·10⁻⁵, extrapolated within 3·10⁻⁵; pressure within 1 Pa away from the ends; 27, 74 and 247 coupled iterations, SIMPLEC 385 on the first mesh with the same mass flow to 3·10⁻⁸ (3·10⁻¹⁰ with both converged to 10⁻¹¹); the low-Mach form 0.66668 of the mass flow. **AS2:** with the total energy and a model gas of the Prandtl number of air the same numbers (on N cells 1·10⁻⁵ and 1·10⁻⁶, extrapolated within 3·10⁻⁵), the gas within 10⁻³ K of the walls, the heat balance closed to 10⁻¹⁰ W. Within one gap height of the outlet the velocity differs by 1 to 2 % on every mesh (the outlet condition, not the scheme) |
| V7 | Moving mesh: (a) uniform state on a swinging mesh; (b) closed piston, isentropic; (c) piston pushed into a gas at constant speed (exact shock); (d) piston pulled away (exact rarefaction) | exact | AS4 | round-off for (a); p V^γ and entropy for (b); shock speed for (c); mass and total energy to round-off; the wall work row. **AS4:** (a) `compressible_moving_mesh_free_stream.toml`, 200 perturbed cells that swing 3 cm 2000 times per second (faces up to 377 m/s) in a stream of 100 m/s: after 50 steps 2·10⁻¹² m/s, 5·10⁻¹⁰ Pa and 9·10⁻¹³ K from uniform on two lines, the mass to 2·10⁻¹⁵ (the low-Mach form of the same case: 4·10⁻¹¹ m/s and 2·10⁻⁶ Pa, ±90 Pa before the fix of 9.7). (b) `compressible_piston_adiabatic.toml`, compression 4 in 0.5 s and back: 705.38 kPa and 522.12 K at the top dead centre with 100 steps per period (isentrope 705.50 kPa, 522.21 K: 1.7·10⁻⁴ below; 5.0·10⁻⁵ with 200 steps, second order), +6·10⁻⁵ after the period, the mass to 10⁻¹², the first law of every step to 3·10⁻¹⁰ of the work of the piston. (c) `compressible_piston_shock.toml`, a piston at 200 m/s, shock Mach number 1.4036, 400 cells, hybrid flux: after 1.4 ms the shock is 0.06 cells from its exact place (0.6823 m), 215.99 kPa and 376.99 K behind it (exact 216.01 kPa, 377.08 K), the gas at 199.98 m/s, 3.0 % of the jump as overshoot, the mass to 5·10⁻⁹; the work of the piston, 0.37857 J, is the change of the total energy to 3·10⁻⁹ J. (d) `compressible_piston_expansion.toml`, a piston pulled away at 150 m/s (reached in 0.4 ms), 400 cells: after 2 ms the mean differences from the exact simple wave are 1.3·10⁻⁴ p₁, 0.04 m/s and 0.014 K (largest at the head of the wave: 2.8·10⁻³ p₁), 53 830.9 Pa at the piston (exact 53 830.8), the entropy within −0.4 and +0.9 J/(kg K); the gas does 0.09282 J on the piston, the fall of its total energy to 2·10⁻⁹ J. (The numbers of (a), (c) and (d) are those after the corrector of stage AS4c, section 9.8; before it the shock of (c) stood 0.03 cells from its place with 2.7 % overshoot) |
| V8 | Vessel emptying through a choked nozzle | exact for an isentropic vessel with the nozzle of V3 | AS4c | pressure history, the time when choking ends. **AS4c:** `vessel_emptying_nozzle.toml`, a vessel of 52.7 cm³ at 2 atm and 300 K in front of the nozzle of V3 (throat 1 mm, plane, 10 mm deep; 180 cells in a row), opened to 1 atm at t = 0, hybrid flux, 20 ms in steps of 10 µs: the pressure of the vessel falls from 202.65 to 123.61 kPa (law from the state at 4 ms: 123.58 kPa; time scale τ = 53.1 ms); from 4 ms on it follows p₀(t)/p₀(t₁) = (1 + (γ − 1)/2 (t − t₁)/τ)^(−2γ/(γ − 1)) within 1.3·10⁻³ (the ringing of the sudden opening; 2·10⁻⁴ in the last millisecond), the temperature within 4·10⁻⁴, the vessel stays on its isentrope within 7·10⁻⁵; the cells beside the throat are at Mach 0.978 and 1.019; the shock stands at 2.225 l after 7 ms and at 1.939 l after 20 ms (quasi-steady exact flow for the pressure ratio of the moment: 2.213 l and 1.928 l; a cell is 0.025 l), the Mach number along the nozzle within 0.005 of it away from the shock; continuity of the run −2·10⁻¹⁰, first law −3·10⁻⁹. The throat stays sonic down to 102.0 kPa in the vessel, which the law reaches after 27.8 ms: computed, the run ends before |
| V9 | Poppet valve: steady bench and blow-down | Winroth, Ford & Alfredsson (2018) | AS9 | discharge coefficient, steady and dynamic. **AS9:** `poppet_valve_bench.toml`, 300 kPa, k-ω SST: 0.960 to 0.973 at lifts of 1 to 6 mm, measured 0.903 to 0.939 from 2 mm up (+3 to +7 %) and 0.745 at 1 mm (+29 %); cylinder over seat pressure 1 to 9 % low. `poppet_valve_blowdown.toml`: the opening valve passes 0.95 to 0.97, within 2 % of the valve held at the same lift; the bench measured 23 to 30 % less, which stays open; its data for the opening valve contradict each other (section 9.25) |
| V10 | Under-expanded jet | measured Mach-disk position (Ashkenas & Sherman 1966; Crist, Sherman & Glass 1966) | AS9 | Mach-disk distance against pressure ratio. **AS9:** `underexpanded_round_jet.toml`, a round sonic nozzle on a wedge, k-ω SST, 21 280 cells: x/D 2.681 at the ratio 15 against 2.595 (+3.3 %), 2.153 at 10 against 2.119 (+1.6 %); the ratio 20 settles on 30 cells across the exit only (+5.6 %) (section 9.18) |
| V11 | Water hammer in a pipe | exact (Joukowsky) | AS10 | pressure rise ρ c Δu, wave speed. **AS10b:** `water_hammer.toml`, 400 cells: rise 1.0003 of ρ c Δu, period 0.9993 of 4 L/c (section 9.24) |
| V12 | Closed vessel with heat release; first acoustic mode of a cylinder | exact thermodynamics; analytic mode frequency | AS7 | end pressure, frequency. **AS7:** `hydrogen_closed_vessel.toml`, lean hydrogen and air (equivalence ratio 0.5) at 1 000 K and 1 bar, the hydrogen step of Jones–Lindstedt, BDF1: 2 532.947 K, 231 628.5 Pa and Y_H2 = 2.1149·10⁻⁴ at the end against the exact equilibrium at the internal energy of the start (`tools/plot/closed_vessel_exact.py`) to 1·10⁻⁴ K, 4·10⁻⁸ and 5·10⁻⁷; elements H and O to 10⁻⁶, mass to 10⁻¹². Instead of the mode of a cylinder the pulse `sound_pulse_hydrogen_air.toml` in stoichiometric hydrogen and air: at the speed of its composition, 408.78 m/s, the velocity error is 1.2·10⁻³ (air 1.0·10⁻³) |
| V13 | Ledgers and parity | – | all | mass, momentum and total energy closed every step; CPU and GPU to rounding (since 2026-11-23 the GPU keeps block sums; `tools/check/gpu_same.py`, 10⁻³ of the range of each field) |
| V14 | Motored engine with gas exchange | the project's own pent-roof engine of the engine plan, against a zero-dimensional model of the same engine | EN7 | pressure trace, trapped mass, ledgers |
| V15 | Real gas: (a) identities of the property set (Maxwell relations, c_p − c_v, sound speed) to round-off; (b) density, sound speed and Joule–Thomson coefficient of nitrogen, carbon dioxide and n-dodecane against reference property data; (c) nozzle and shock tube with the cubic equation against the exact solution for that equation; (d) throttling through a choked gap | reference property data (source and terms checked at the stage); exact for (a) and (c) | AS4b | errors as numbers; total enthalpy conserved in (d); no pressure wiggles at a cold–warm contact surface |
| V16 | Shock tube of two gases: hydrogen at 10 bar against air at 1 bar | exact Riemann solution of two thermally perfect gases (c_p(T) of the species; Toro 2009 with γ_L ≠ γ_R for the start) | AS7 | **AS7:** `hydrogen_shock_tube.toml`, 400 cells, hybrid flux, Barth–Jespersen: after 0.25 ms mean differences of 0.26 % (pressure), 0.28 % (velocity), 0.63 % (temperature) from the exact solution of `tools/plot/two_gas_tube_exact.py` (5.626 bar, 517.2 m/s, 559 K behind the shock); the shock 0.04 cells from its place, the contact smeared over about five cells; mass fractions in [−3·10⁻¹³, 1]; mass to 3·10⁻¹¹, total energy to 2·10⁻⁹ |
| V17 | Sharp-edged orifice: how far the jet narrows | exact for a slot (Chaplygin 1902, NACA TM 1063); measured for a round hole (Callaghan & Bowden 1949, NACA TN 1947) | AS9 | flow coefficient against pressure ratio. **AS9:** `sharp_edged_slot.toml`, ratios 1.43 to 1.89: within 0.4 %; `sharp_edged_orifice.toml`, ratios 1.5 to 3: within 0.9 % on 20 664 cells, the measurement being accurate to 2 % (section 9.26) |

## 11. Risks

| Id | Risk | Mitigation |
|---|---|---|
| A1 | Non-symmetric pressure matrix; multigrid less effective at transonic speed | the time term strengthens the diagonal; two preconditioners measured in AS1 and AS5; Jacobi as the fall-back. *Seen in AS1b:* on cells with an aspect ratio of several hundred BiCGStab with the multigrid of the symmetric part fails (section 9.2). *AS5:* a solve goes on past its limit and a stalled multigrid gives way to Jacobi (section 9.11); the stretched case was not run again |
| A2 | Rhie–Chow damping wrong at high Mach number: smeared or wiggly shocks | the flux study of AS1 with V1 and V6 as judges; the hybrid flux takes over at shocks. *Seen in AS3:* 15 to 22 % overshoot behind a shock; *AS3b:* 1 to 2.5 % with the hybrid flux in the nozzle, 2 to 7 % in the tubes (section 9.5) |
| A2b | The hybrid flux acts where it should not (boundary layers, low-Mach zones) or switches in time | fixed default, smooth function, blending field written out, V6 must stay unchanged with the flux on. *AS3b:* a pressure switch times a compression gate; V6 bit for bit; the blending did switch between iterations: relaxed in a steady run, only growing within a time step (section 9.5). Shear layers on unaligned meshes are not checked yet |
| A3 | Outer iterations per step grow at strong coupling (start of a blow-down) | Newton linearisation; both Courant numbers; the coupled algorithm. *Seen in AS3b:* a time step with a shock needs up to 25 under-relaxed outer iterations (section 9.5); open |
| A4 | The total energy loses digits of the temperature at low Mach number or at high speed | residual in total energy, solve for the temperature increment; pressure relative to the operating pressure; V6 checks it |
| A5 | Sound waves from the start fields | damped first phase (BDF1); start fields that fit together (D45) |
| A6 | Wave reflection at fixed-pressure boundaries | non-reflecting conditions in AS3; `CMP007` |
| A7 | Choked gap cells need small steps near valve closure | implicit form; a minimum lift as a case key of the engine plan; measured in AS9 |
| A8 | The switch touches shared kernels: a constant-density or low-Mach case changes bits | opt-in value of the density switch; the bitwise tests of the existing cases are the gate, as in 7c |
| A9 | The coupled-algorithm work reopens closed solver work | only the terms needed; no speed study without asking |
| A10 | Measured references without stated terms (the diffuser page) | the exact cases carry the verification; data never in the repository; ask before publishing a comparison. The valve paper of V9 is CC BY 4.0: single values with their source are in `tools/plot/poppet_valve.py` |
| A12 | No runs in the cloud: every check waits for the maintainer's machine | cases sized for minutes; commands given in full each time |
| A13 | Real gas with a conservative energy: pressure wiggles at contact surfaces with a large density ratio near the critical point (Terashima & Koshi 2012; Ma, Lv & Ihme 2017) | the pressure is a solved variable here, which helps; V15 has the contact-surface case; if needed a documented, reported correction at those faces only |
| A14 | Real-gas properties cost a cubic root and departure functions per cell and iteration | the kernel exists and is bitwise; tables as the fast path; on the GPU of AS5 evaluated on the host, not timed there yet |

## 12. Flaws of industry practice that are not copied

- **Two solvers with two feature lists.** One solver, one list.
- **A "compressible" option with a non-conservative energy equation.** The
  total energy is conserved and the ledger shows it per step.
- **Mach-number knobs.** The hybrid flux has one parameter with a fixed
  default; its activity is reported and written as a field.
- **Silent first order at shocks.** The limiter fraction is a number of
  the run record.
- **Results that depend on the time step through the face flux.** D27 is
  kept and tested in the compressible form.
- **Reflecting outlets without a word.** Listed in the limitations.
- **Kinetic energy that vanishes from the books.** It turns into heat
  inside a conserved total, and the amount is listed.

## References

Papers the method is built from (clean room, D201). Each one is read in
full at the stage that uses it; until then the statements above rest on
abstracts and on the textbook form of the methods.

- K. C. Karki & S. V. Patankar, AIAA Journal 27, 1989 (pressure-based method for all speeds).
- R. I. Issa, Journal of Computational Physics 62, 1986 (PISO, also compressible).
- I. Demirdžić, Ž. Lilek & M. Perić, International Journal for Numerical Methods in Fluids 16, 1993 (collocated, all speeds).
- I. Demirdžić & M. Perić, International Journal for Numerical Methods in Fluids 8, 1988 (space conservation law).
- F. Moukalled & M. Darwish, Journal of Computational Physics 168, 2001; M. Darwish & F. Moukalled, Numerical Heat Transfer B 65, 2014 (coupled, all speeds).
- C.-N. Xiao, F. Denner & B. van Wachem, Journal of Computational Physics 346, 2017; F. Denner, F. Evrard & B. van Wachem, arXiv:2002.10482 (conservative framework for incompressible, ideal-gas and real-gas fluids at all speeds).
- F. Denner, arXiv:1807.04232 (Newton linearisation in a coupled pressure-based algorithm).
- P. Bartholomew, F. Denner, M. H. Abdol-Azis, A. Marquis & B. van Wachem, Journal of Computational Physics 375, 2018 (momentum-weighted interpolation).
- M.-S. Liou, Journal of Computational Physics 214, 2006 (AUSM⁺-up).
- A. Kurganov & E. Tadmor, Journal of Computational Physics 160, 2000 (central scheme).
- M. Kraposhin, A. Bovtrikova & S. Strijhak, Procedia Computer Science 66, 2015 (central flux blended with PISO; the idea of D414. The blending of section 9.5 is an own form, the paper's formulas were not used).
- A. Jameson, W. Schmidt & E. Turkel, AIAA Paper 81-1259, 1981 (the pressure switch as a shock sensor).
- E. F. Toro, M. Spruce & W. Speares, Shock Waves 4, 1994 (HLLC); B. Einfeldt, SIAM Journal on Numerical Analysis 25, 1988 (wave speeds); J. J. Quirk, International Journal for Numerical Methods in Fluids 18, 1994 (carbuncle); B. Thornber et al., Journal of Computational Physics 227, 2008 (low Mach); C.-W. Shu & S. Osher, Journal of Computational Physics 77, 1988 (Runge–Kutta) (section 9.19).
- F. Ettner, K. G. Vollmer & T. Sattelmayer, Journal of Combustion 2014, 686347, doi 10.1155/2014/686347 (induction time on coarse cells, section 9.19).
- G. A. Sod, Journal of Computational Physics 27, 1978; P. D. Lax, Communications on Pure and Applied Mathematics 7, 1954 (the shock tubes of check V2).
- T. J. Poinsot & S. K. Lele, Journal of Computational Physics 101, 1992 (characteristic boundary conditions).
- D. H. Rudy & J. C. Strikwerda, Journal of Computational Physics 36, 1980 (non-reflecting outflow with a relaxation of the pressure).
- T. J. Barth & D. C. Jespersen, AIAA Paper 89-0366, 1989; V. Venkatakrishnan, Journal of Computational Physics 118, 1995; Z. J. Wang, International Journal for Numerical Methods in Fluids 33, 2000 (limiters of a linear reconstruction and the domain scale of the threshold).
- H. W. Liepmann & A. Roshko, *Elements of Gasdynamics*, Wiley, 1957 (the shock ahead of a piston, check V7c); L. D. Landau & E. M. Lifshitz, *Fluid Mechanics*, 2nd ed., Pergamon, 1987 (section 101: the simple wave behind a piston, check V7d). Textbook relations, cited from memory of the standard forms; the numbers of the checks are computed by `tools/plot/piston_exact.py`.
- W. F. Noh, Journal of Computational Physics 72, 1987 (errors at a wall when a shock starts there: "wall heating"; cited for the name of the effect, not read in full).
- J. D. Anderson, *Computational Fluid Dynamics: The Basics with Applications*, McGraw-Hill, 1995 (chapter 7: the quasi-one-dimensional nozzle of check V3).
- J. D. Anderson, *Modern Compressible Flow: With Historical Perspective*, 3rd ed., McGraw-Hill, 2003 (chapters 4 and 9: the oblique shock and the Prandtl–Meyer expansion of check V5).
- Ames Research Staff, "Equations, tables, and charts for compressible flow", NACA Report 1135, 1953 (the relations and tables of the oblique shock and of the Prandtl–Meyer function).
- E. F. Toro, *Riemann Solvers and Numerical Methods for Fluid Dynamics*, 3rd ed., Springer, 2009.
- T. J. Bogar, M. Sajben & J. C. Kroutil, AIAA Journal 21, 1983 (transonic diffuser).
- NPARC Alliance Validation Archive, "Transonic Diffuser" (NASA Glenn Research Center, www.grc.nasa.gov/www/wind/valid/transdif/transdif.html): the 81 upper-wall points of the diffuser (`upper.pts`), a work of the United States government (the measured wall pressures there stay out of the repository, A10).
- F. N. Fritsch & R. E. Carlson, SIAM Journal on Numerical Analysis 17, 1980 (monotone piecewise cubic interpolation; the wall between the points).
- E. R. van Driest, Journal of the Aeronautical Sciences 18, 1951; E. J. Hopkins & M. Inouye, AIAA Journal 9, 1971 (the friction of compressible turbulent layers, van Driest II); F. M. White, *Viscous Fluid Flow*, 3rd ed., McGraw-Hill, 2006 (C_f = 0.455/ln²(0.06 Re_x), recovery factor of turbulent layers).
- NASA Turbulence Modeling Resource, "The Menter Shear Stress Transport Turbulence Model" (tmbwg.github.io/turbmodels/sst.html, read 2026-12-09): the ⅔ρk term "sometimes ignored" (variant SSTm).
- M. Winroth, C. L. Ford & P. H. Alfredsson, Experiments in Fluids 59:24, 2018, CC BY 4.0 (discharge from poppet valves).
- H. Ashkenas & F. S. Sherman, Rarefied Gas Dynamics, 1966; S. Crist, P. M. Sherman & D. R. Glass, AIAA Journal 4, 1966 (under-expanded jets).
- D.-Y. Peng & D. B. Robinson, Industrial & Engineering Chemistry Fundamentals 15, 1976.
- T.-H. Chung, M. Ajlan, L. L. Lee & K. E. Starling, Industrial & Engineering Chemistry Research 27, 1988 (dense-fluid transport properties).
- H. Terashima & M. Koshi, Journal of Computational Physics 231, 2012; P. C. Ma, Y. Lv & M. Ihme, Journal of Computational Physics 340, 2017 (real-gas contact surfaces).
- R. Abgrall, Journal of Computational Physics 125, 1996 (pressure oscillations of conservative schemes at a contact of two gases; cited for the name of the effect in section 9.14, not read in full).
- M. Tavelli & M. Dumbser, arXiv:1612.08866 (semi-implicit variant, later option).
- K. Nerinckx, J. Vierendeels & E. Dick, Journal of Computational Physics 206, 2005 (Mach-uniformity of pressure-correction algorithms; cited for the analysis of the segregated energy coupling, not read in full: section 9.3 is an own derivation).
