# Step 37: LES and scale-resolving simulation (LES0 to LES8, D480 to D487)

Status: requirements and plan, 2026-12-12. All seven cards answered by the
maintainer on 2026-12-12. This page continues
[step 21](step21-les-high-prandtl.md) (D172 to D175, L39 to L43, which stay
valid and are scheduled here). **LES0a implemented 2026-12-12** (`kinetic_energy_preserving`,
`rhie_chow = "transient"`, [gallery 479a](../gallery/les.md#les-numerics)).
**LES1 implemented 2026-12-13** with the filter widths and the subgrid row
of the ledger of LES0b (`[les]`: σ, WALE, Vreman, AMD, none,
[gallery 479b](../gallery/les.md#les-subgrid)); the per-face blending field
(D174) followed after LES8. **LES2 to LES4 implemented 2026-12-13**: statistics over
homogeneous directions with spectra and correlations
([gallery 479c](../gallery/les.md#les-statistics)), DDES, IDDES, Δ_SLA and
the shielded-sigma blend on SST ([gallery 479d](../gallery/les.md#les-hybrid)),
synthetic inflow turbulence, divergence-free eddies and SEM
([gallery 479e](../gallery/les.md#les-inflow)). The log-law band of the
Re_τ 180 channel, missed on 32 × 48 × 32 cells (2.24 against 2), is met on
48 × 48 × 48 cells with the explicit Runge–Kutta step (1.26, Re_τ 170).
Open from these stages: the stop on statistics convergence, the precursor
mapping and the anisotropic DFSEM (the grey-area case followed with item 7,
[gallery 479p](../gallery/les.md#les-grey-area)). **LES5 implemented 2026-12-13**: the equilibrium
wall model with the exchange point, the time filter and our form of the
total-shear-stress-conserved correction (`[les.wall_model]`,
[gallery 479f](../gallery/les.md#les-wall-model)). **The thermal wall
model followed 2026-12-13**: the walls of the wall model take the heat flux
of the energy equation and the passive scalars from the exchange point
with each scalar's thermal law, among them D173 `integrated` (the wall
layer integrated from the wall, constant properties) with D172
`kays-crawford-hp`, also in RANS; the heated channel at Pr 0.71 and 7
([gallery 479j](../gallery/les.md#les-thermal-wall)). Open there: the
variable-property integration of D173 (H-2). **LES6 in part, 2026-12-13**: `[les]` on ranks, bitwise against
one rank and through a restart, and the subgrid heat and scalar flux at the
turbulent Prandtl number (energy and passive scalars); the GPU kernels, the
wall model, the hybrid models and synthetic inflow on ranks are open.
**LES6 continued 2026-12-13**: the subgrid model as the device entries
`sgs_cells` and `sgs_faces` (one body for CPU and GPU; on the CPU bitwise
the former host path), the LES output on ranks (the subgrid and hybrid
fields gathered; it stopped with an index error before), synthetic inflow,
DDES, IDDES and shielded σ and the wall model (with TSSC and the thermal
wall model; every rank updates the columns of all wall faces from gathered
cell values, so columns may cross the cuts) on ranks, every output file
bitwise one rank ([gallery 479k](../gallery/les.md#les-ranks)). Found and
fixed on the way: the k and ω floors of a rank came from its own inlet
faces (transient k-ω runs on ranks left the one-rank result). Periodic
meshes on ranks followed on 2026-12-13 as MPI step W10 (the periodic
faces in the decomposition; the channels and the Taylor–Green vortex run
on ranks bitwise one rank, [gallery 479n](../gallery/les.md#les-ranks-periodic)).
Open: a GPU run.
**LES7 implemented 2026-12-13**: `[time] scheme = "rk3"`, the explicit
third-order SSP Runge–Kutta step with a projection per stage, measured
against Crank–Nicolson ([gallery 479g](../gallery/les.md#les-time)); the
IMEX variant `scheme = "rk3-imex"` (explicit convection, implicit compact
diffusion, Spalart, Moser & Rogers 1991) followed the same day
([gallery 479l](../gallery/les.md#les-imex)). **LES8 implemented 2026-12-13**: the thermal-mixing
T-junction ([gallery 479h](../gallery/les.md#les-tjunction)) and the free
square jet fed by synthetic eddies ([gallery 479m](../gallery/les.md#les-jet):
decay, spreading and entrainment within 12 %, 12 % and 2 % of the round
jet). **D174 implemented 2026-12-13**: the per-face blending field
(`[solver.momentum] blending`: `constant`, `mesh-quality`, `wiggle`,
`mesh-quality-wiggle`, [gallery 479i](../gallery/les.md#les-blend)). The
kinetic-energy-preserving face value had diverged on the polyhedra of the
T-junction; the energy ledger put the source in the pressure part, the work
of the least-squares pressure gradient on the cell velocities, not in the
convection. With the Gauss pressure gradient, which the solver now sets for
the kinetic-energy-preserving form on meshes with skewed faces, the
T-junction runs without any linear upwind. **The dynamic procedure (P17)
followed 2026-12-13** (item 7 of the remaining list): `[les.dynamic]`, the
Germano identity with Lilly's least squares for every eddy-viscosity model
and the new static Smagorinsky model, the test filter over the face
neighbours of any polyhedron with its width from the stencil's second
moment, and Lagrangian, volume, plane and local averaging, on ranks and
through a restart bitwise ([gallery 479o](../gallery/les.md#les-dynamic)).
The data-driven wall model of the same item waits for a model whose weights
carry a licence (D168). **The grey-area case followed the same day**: SST-DDES
of the backward-facing step of Driver & Seegmiller with `max-extent` against
Δ_SLA, the inflow from a 2D SST precursor; Δ_SLA makes the shear layer
turbulent at once and reattaches at x_r/H 6.00 (6.26 measured), `max-extent`
at 7.47 ([gallery 479p](../gallery/les.md#les-grey-area)). Its first mesh,
with y⁺ ≈ 1 at the step top, went unstable where those cells cross the wake;
cases now get checked against published practice before their runs. Stage LES0 started on the
maintainer's go of 2026-12-12; on 2026-12-12 the maintainer asked for the
stages to be built one after the other in plan order. Method sources are the
cited papers only (D201); other codes are not named.

Contents

1. [What the code has today](#1-what-the-code-has-today)
2. [Decisions](#2-decisions)
3. [Stages](#3-stages)
4. [Validation cases](#4-validation-cases)
5. [Quality measures](#5-quality-measures)
6. [References](#6-references)

## 1. What the code has today

Checked on the integration branch, 2026-12-12: no subgrid model, no
kinetic-energy-preserving (KEP) face scheme, no filter width, no synthetic
inflow, no hybrid RANS-LES, no wall-modelled LES, and D172 (`kays-crawford-hp`)
and D173 (`integrated`) are not built. What is there: the kinetic-energy
ledger with a pressure part and a scheme part (`balance.rs`), PISO in
increment form, BDF1, BDF2 and Crank–Nicolson with outer correctors, running
means, RMS and covariances with batch-means confidence intervals
(`output.statistics`), mass-flow and pressure-gradient periodic forcing,
the exact wall distance with nearest face and normal (D48), the shielding
function f_d of delayed DES in `turb/invariants.rs` (unused), Q-criterion
output, one kernel source for CPU, CUDA and HIP, ranks bitwise equal to one
rank, and the counter-based random streams of D122. The `central` momentum
scheme is bounded central with distance weights and a gradient correction; it
is not KEP, and `central_blending` is one number for all faces.

## 2. Decisions

| Id | Question | Decision |
|---|---|---|
| D480 | Order | Pure LES first (LES0 to LES2), the hybrid RANS-LES (LES3) right after. |
| D481 | Default subgrid model | **σ model** (Nicoud et al. 2011) by default; WALE as the option for comparison with industry runs; Vreman and the anisotropic minimum-dissipation model (AMD) as extras in the same equation-free slot (D175). The dynamic procedure stays P17 (implemented 2026-12-13, `[les.dynamic]`, [gallery 479o](../gallery/les.md#les-dynamic)). |
| D482 | Hybrid models | DDES and IDDES on SST (the IDDES wall-modelled branch included), the shear-layer-adapted filter width Δ_SLA against the grey area, and an own **shielded stress blend**: RANS and LES stresses blended by the published shielding, the explicit subgrid model (σ or WALE) in the LES region, a grey-area flag in the output. SAS is not built. |
| D483 | Time integration | Crank–Nicolson with converged outer correctors first (energy-conserving). Explicit or IMEX Runge–Kutta projection (pseudo-symplectic and segregated schemes) follows in LES7 as a `time.scheme` option, judged by the ledger and the wall time. |
| D484 | Wall-modelled LES | The equilibrium thin boundary-layer ODE with an exchange point above the first cell and time filtering of its input (against the log-layer mismatch), on the same kernel as the thermal wall function D173; **and** the total-shear-stress-conserved correction of the near-wall subgrid viscosity (Liu, Xu & Huang 2024) as an option (LES5). A data-driven wall model waits for a licence check (D168). *Licence check 2026-12-13:* the building-block-flow wall model (Lozano-Durán & Bae, J. Fluid Mech. 2023, arXiv 2211.07879) and the general-purpose data-driven wall model (Ling, Hayat, Goc & Lozano-Durán, arXiv 2511.16511, 2025) are papers under CC BY 4.0, but neither publishes its trained weights, code or training data with a licence (no availability statement; the 2025 paper names datasets that cannot be released), so no model artefact can carry the SPDX identifier and source hash of D168. Not built; an own model would be trained on Foehncraft's own wall-resolved data (D106) later. |
| D485 | Validation runs | Tracked cloud background runs of at most 2 h on coarse meshes (3D Taylor–Green 64³, channel Re_τ 180 on about 0.5 M cells); no hand-over to the maintainer; fine meshes wait for hardware. |
| D486 | Start | Requirements page into the integration branch, then LES0. |
| D487 | Numerics rules (LES0a implemented: `kep` and the transient Rhie–Chow form; a cell-velocity correction after Mahesh et al. was tested in the diagnosis and not needed: the loss sat in the steady-size smoothing of D27. D174 implemented 2026-12-13 with the wiggle sensor and the Gauss pressure gradient for `kep` on skewed meshes) | `kep` face scheme (arithmetic face mean, no gradient correction, no bounding); the blending becomes a per-face field (D174: `constant`, `mesh-quality`, `wiggle`; never Ducros); the filter width is a mesh field with the cube root of the cell volume as reference, the rational length scale (Trias et al. 2025), the largest cell extent and the Scotti correction as options; the numerical dissipation of convection, time stepping and pressure coupling and the subgrid dissipation are reported per run from the ledger. |

## 3. Stages

Times are agent time (code and checks), runs 1 to 2 h in the background.
Every stage adds a gallery entry with one to three field images (vorticity,
Q, instantaneous and mean velocity), case files, a recipe, the README
"What works today" and current docs (D18).

| Stage | Content | Code | Checks and runs |
|---|---|---|---|
| LES0 | `kep` scheme, per-face blending field (D174), filter width field, converged-CN mode, ledger rows for the subgrid and the numerical dissipation | 3 to 5 h | inviscid 3D Taylor–Green 32³ (minutes), Re 1600 at 64³ (1 to 2 h) |
| LES1 | Equation-free subgrid slot (D175), σ, WALE, Vreman, AMD; scalar flux with Pr_sgs (D172 `sgs`); quality fields | 3 to 4 h | analytic model properties, decaying isotropic turbulence, channel Re_τ 180 |
| LES2 | LES statistics: averaging over homogeneous directions, spectra and two-point correlations along lines, stop on statistics convergence, JSON verdict for agents | 2 to 3 h | channel planes |
| LES3 | DDES, IDDES, Δ_SLA, shielded stress blend, grey-area flag | 4 to 5 h | cylinder Re 3 900, periodic hill Re 10 595 |
| LES4 | Divergence-free synthetic eddy inlet (D122 streams, partition independent); mapping from a periodic precursor | 2 to 4 h | channel inflow development length |
| LES5 | Wall-modelled LES (D484), builds D172 `kays-crawford-hp` and D173 `integrated` | 5 to 8 h | channel Re_τ 1000 and 2000, heated channel |
| LES6 | LES kernels on GPU and ranks; cost per cell and step | 2 to 4 h | GPU against CPU, ranks bitwise |
| LES7 | Explicit or IMEX Runge–Kutta projection option | 3 to 5 h | against CN: ledger, spectra, wall time |
| LES8 | Show cases: thermal mixing in a T-junction, a jet | 2 to 3 h and runs | gallery images |

Later, without a size yet (the dynamic procedure is built, 479o): one-equation k_sgs,
data-driven wall model, zonal embedded LES with a volumetric synthetic
source, LES of reacting flows with filtered flamelet tables, acoustic
sources.
LES with the volume-of-fluid and the Euler–Euler models is planned in
[step 38](step38-les-multiphase.md) (D489 to D496, 2026-12-13).

## 4. Validation cases

Inviscid Taylor–Green 3D (K constant); analytic checks of every subgrid
model; decaying isotropic turbulence (Comte-Bellot & Corrsin 1971);
Taylor–Green at Re 1 600 (van Rees et al. 2011); channels at Re_τ 180 and
395 (Moser, Kim & Mansour 1999) and wall-modelled at 1 000 to 5 200 (Lee &
Moser 2015); periodic hill Re 10 595 (Breuer et al. 2009); cylinder Re 3 900
(Parnaudeau et al. 2008); backward-facing step (Le, Moin & Kim 1997); heated
channel and pipe (open Pirozzoli 2023; other DNS data only as published
values and local scripts, see the DNS licence rule). Pass bands are set after
the first runs from the reference uncertainty and the GCI, never before.

## 5. Quality measures

Per run, in the run record and as fields: ν_sgs/ν, the resolved share of the
turbulent kinetic energy, the Courant number, y⁺, Δx⁺ and Δz⁺ at walls, the
share of numerical against subgrid dissipation (ledger), the grey-area flag
of hybrids and the confidence interval of every statistic. An agent action
returns one structured verdict "resolved and converged or not, and why".

## 6. References

Artiano, Capuano, De Michele & Coppola, arXiv 2409.08851 (2024); Bakhvalov,
arXiv 2506.09519 (2025); Bose & Park, Annu. Rev. Fluid Mech. 50 (2018);
Felten & Lund, J. Comput. Phys. 215 (2006); Gritskevich, Garbaruk, Schütze &
Menter, Flow Turb. Combust. 88 (2012); Kawai & Larsson, Phys. Fluids 24
(2012); Liu, Xu & Huang, arXiv 2411.12402 (2024); Nicoud & Ducros, Flow Turb.
Combust. 62 (1999); Nicoud et al., Phys. Fluids 23 (2011); Poletto, Craft &
Revell, Flow Turb. Combust. 91 (2013); Rozema et al., Phys. Fluids 27 (2015);
Shur, Spalart, Strelets & Travin, Int. J. Heat Fluid Flow 29 (2008) and Flow
Turb. Combust. 95 (2015); Spalart et al., Theor. Comput. Fluid Dyn. 20
(2006); Trias, Ruano, Duben & Gorobets, arXiv 2512.22717 (2025); Trias et
al., arXiv 2502.08165 (2025); Yang, Park & Moin, Phys. Rev. Fluids 2 (2017).
