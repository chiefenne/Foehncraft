# Step 30 – General topology and design optimisation (L54): staged plan

Plan of 2026-11-29. Maintainer request: review the heat-sink topology
optimisation paper of Haertel, Engelbrecht, Lazarov & Sigmund (COMSOL
Conference 2015) and its main references, and plan topology optimisation for
Foehncraft. Maintainer rule of the same day: **the adjoint and the
optimisation are general**; the heat sink is one application among those the
solver physics already handles, and is a preset, not the design target.
**No code yet**: each stage starts on the maintainer's go. Clean room (D201):
methods from published papers; numbers produced by other codes are context,
never reference values. Sizes are agent time (code in minutes per pull
request, long runs separately), otherwise "not sized yet".

Builds on [step 26](step26-design-optimization.md) (D205 to D212, L49),
[step 27](step27-adjoint-solver.md) (L17, D220 to D224), the
[L13 immersed boundary plan](l13-immersed-boundary-plan.md) (D225 to D234;
stage 1 holds today's density-field topology search `[immersed.topology]`,
stages 2 to 2f the cut cells with conjugate heat transfer both ways) and
D271 (two temperatures per porous cell). Full assessment with the literature
table: [topology and design optimisation assessment](../assessments/topology-design-optimisation-assessment.md).

Ids taken by this page: D384 to D396, L54. Ids D397 to D399 were taken by the step 27 DiFVM decisions of 2026-11-30; next free after both: D400, L55.

Contents: [1](#1-the-paper-and-its-references) paper and references,
[2](#2-where-we-stand-checked-in-the-repository) where we stand,
[3](#3-method-choices) method choices,
[4](#4-the-general-optimisation-core) general core,
[5](#5-geometric-primitives-and-manufacturing) primitives,
[6](#6-adjoint-and-the-l17-order) adjoint,
[7](#7-verification-and-validation) verification,
[8](#8-agents-first) agents,
[9](#9-stages) stages,
[10](#10-decisions-of-the-maintainer-2026-11-29) decisions,
[11](#11-graphics-algorithms-to-benchmark) graphics benchmarks,
[12](#12-sources) sources.

## 1. The paper and its references

The paper optimises a 2D air-cooled heat sink with the three-field density
method: a Brinkman sink −ᾱ (1 − γ)/(1 + b_α γ) u in steady laminar
Navier-Stokes (Re ≤ 150), one-way coupled heat transfer with RAMP
interpolations (Stolpe & Svanberg 2001) of the conductivity and of the
exchange to a heated base plate (a "pseudo-3D" two-layer model), a Helmholtz
PDE filter −r²∇²γ̃ + γ̃ = γ (Lazarov & Sigmund 2011, r = 1.5 × cell size,
fluid imposed on inflow and outflow boundaries), a smoothed Heaviside
projection (η, β; Wang, Lazarov & Sigmund 2011), GCMMA (Svanberg 2002) and
continuation of the interpolation and projection parameters. The objective is
the mean plate temperature at a **prescribed pressure drop**, so no
constraint beyond the box bounds is needed. It is a recipe paper: complete
and usable, without new methods, 2D only, with no body-fitted re-check.

Follow-ups and references read (in full or in part) confirm three points:

- the density method dominates fluid topology optimisation (144 of 186
  papers, Alexandersen & Andreasen 2020); level sets gain accuracy only with
  body-fitted or cut meshes;
- every serious study re-simulates the result with a sharp wall (Haertel et
  al. 2018 in 2D and 3D; Dilgen et al. 2018 with k-ω; Navah,
  Lamarche-Gagnon & Ilinca 2023 on four meshes). Brinkman leakage shifted the
  Reynolds number by 12 to 17 % in Haertel 2018;
- penalty scaling α = μ/κ with Da = κ/L² of 10⁻⁶ to 10⁻⁸, continuation from a
  permissive start, MMA for several constraints (Alexandersen 2023).

No open experimental data set exists for a topology-optimised
forced-convection heat sink. Lazarov et al. (2018) measured natural-convection
coolers; their data are a table only and the geometries are not files.

## 2. Where we stand (checked in the repository)

| Piece | State |
|---|---|
| Brinkman sink, SIMPLEC and coupled, CPU and GPU | built (L13 stage 1, #270); coupled solver breaks down from rest above μ/K ≈ 10⁵ × viscous diagonal; K ≈ 0.01 h² advised |
| Density search `[immersed.topology]` | built (#291): Borrvall-Petersson χ(γ), linear hat filter, optimality criteria with one volume constraint, self-adjoint dissipation gradient, iso-surface by marching tetrahedra to `topology.stl` |
| Energy with a penalised body | refused (IMM102) |
| Cut cells, CHT both ways, refinement, SDF | built (L13 stages 0, 2 to 2f) |
| Two temperatures per cell | built for porous regions (D271) |
| Adjoint | L17 stage A0 only (#271): residual callable, reverse sweep of one kernel; no adjoint solve |
| Boussinesq buoyancy | built (stage 7b1) |

## 3. Method choices

- **Density for topology, sharp walls for the answer.** Topology is searched
  with the density field on a fixed mesh. The iso-surface goes to cut cells
  (or a body-fitted Gmsh mesh) for a mandatory re-check (D390). Shape
  refinement afterwards uses the L17 surface sensitivity on cut cells. There is
  no separate level-set topology method; the signed distance carries the shape stage.
  This confirms step 26 card 1 and D211.
- **Penalisation acts on every equation present** through declared
  interpolations: the momentum sink; conductivity and capacity for energy;
  diffusivity for species and passive scalars; later, turbulence quantities
  to wall values and radiation absorption (D387).
- **Filter and projection**: Helmholtz PDE filter on the scalar CG and AMG
  path (D384); smoothed Heaviside projection and continuation as data (D385).
- **Optimiser**: own MMA and GCMMA in Rust from Svanberg's papers (D386).

## 4. The general optimisation core

D395: one core for all design optimisation, with topology and heat sinks as
presets.

| Part | Requirement |
|---|---|
| Design kinds | per-cell fields (density, porosity, heat source, permeability), boundary and property parameters (D104), primitive parameters (D393), shape (L17 A2, cut-cell surface); each kind supplies its map into the residual and its chain rule back |
| Functionals | a registry of differentiable objectives and constraints built from existing outputs: pressure drop and total-pressure loss, dissipation, forces and moments, mass-flow split, outlet uniformity, mixing index, mean and p-norm maximum temperature, wall heat flux, species fractions, volume, length scale; any number of them (D389) |
| Optimiser | MMA/GCMMA as a library crate, also for size, shape, parameter and calibration problems (with D167, D205) |
| Tolerance schedule | primal and adjoint solves start coarse and are tightened only as far as the optimiser's progress needs, after PRDP (Bhatia, Koehler & Thuerey, ICLR 2025); the final design is always re-solved to full convergence (D396) |
| Tool | one D196 tool `optimise`; `topology` is a preset of it |

## 5. Geometric primitives and manufacturing

Maintainer request: the design must be able to follow manufacturable
primitives, such as aluminium extrusions with straight fins. Decided: the
**full pipeline**.

1. Freeform density search, with the **extrusion constraint** (D392) when the
   part is an extrusion: one variable per cell of a 2D cross-section,
   constant along the axis, exact by construction, sensitivities summed along
   each column.
2. **Fit primitives** to the result (D394): planes, slabs and cylinders by
   RANSAC, the Hough transform or variational shape approximation.
3. **Optimise the primitive parameters** (D393, geometry projection):
   plate fins (position, thickness, height, length, angle) and pins (centre,
   radius, height). Each gives a smoothed signed distance turned into density
   by the same projection, combined with a smooth union. Bounds cover minimum
   thickness, gap and aspect ratio. The fin count is a size variable that can
   reach zero, or an agent sweep over integers.
4. Re-check on cut cells with the exact primitive SDF (D390). The objective
   difference to the freeform optimum is reported as the **price of
   manufacturability**.

Later (stage T7): the robust erode, intermediate and dilate formulation (Wang
2011), minimum length scale, and overhang rules for additive manufacturing.

## 6. Adjoint and the L17 order

Temperature and most other functionals are not self-adjoint, so the
dissipation gradient of #291 is not enough. Decided: the topology search is
the **first customer of L17**. The order becomes **field parameters before
geometry**: A1 (steady laminar), then a one-way coupled adjoint for any
transported scalar or the energy (A4-lite: transposed scalar system at a
frozen velocity, then the flow adjoint with the source from it), then A2
(geometry chain), A3, A4 (full). Topology needs no mesh derivatives. A
"frozen flow" gradient is allowed as a test only.

## 7. Verification and validation

Decided: analytic cases, plus an in-solver re-check of every design, plus an
experiment-backed baseline.

| Level | Case |
|---|---|
| exact | Helmholtz filter keeps constants and its transpose is exact; projection derivative; MMA on Svanberg's analytic test problems; gradient of every functional against central differences and, after A0b, complex step |
| manufactured | penalised energy equation with smooth γ(x) and k(γ), order 2 |
| analytic | penalised parallel-plate channel, walls as Brinkman solid: fully developed Nu = 8.235 (constant flux) and 7.54 (constant temperature) against Da and cells per wall; straight-fin efficiency tanh(mL)/(mL) for a penalised fin |
| consistency | Borrvall-Petersson bend (exists) and double pipe; extruded 3D bend equals the 2D result per unit depth; each optimum re-simulated on cut cells and on a body-fitted mesh, difference recorded (D390) |
| experiment | straight plate-fin heat sink against an experimentally validated plate-fin model (to be read at stage T4); the optimised design compared with this baseline in the same solver |

## 8. Agents first

- All settings as data (`[optimise]` / `[topology]`, design region,
  functionals, interpolation, filter, projection, continuation table,
  extrusion axis, `[[topology.primitive]]`, optimiser, budget). There are no
  interactive paths; the existing `[immersed.topology]` keys migrate.
- Each design iteration gets a structured record: objective, constraints, β,
  q, grey level, **leakage index** (flow through cells with γ̃ < 0.5 over the
  total), smallest feature in cells, KKT residual (D391). Outputs:
  `topology.stl`, the primitive list (JSON), the parameter file (fin count,
  thickness, pitch), the re-check difference.
- D199 limitations the agent reads: grey level, leakage, features thinner
  than 3 cells, Brinkman-vs-cut-cell difference.
- The optimiser runs inside the tool and the agent orchestrates (step 26 §1).
  The pressure-drop sweep is an agent study (D62) that returns a **Pareto
  front** of temperature against pressure drop.

## 9. Stages

Each stage starts on the maintainer's go and carries the maintainer rules:
changelog fragment, README "What works today", docs, a gallery example with
field images, case files and a recipe. Flow-only demos (bend, flow-split
manifold, mixing) run alongside the thermal ones.

| Stage | Content | Depends on | Size (agent) |
|---|---|---|---|
| T0 | this page and the entries | — | docs only |
| T1a | Helmholtz filter, projection, continuation schedule; filter benchmark (section 11) | — | code about 45 min; runs minutes |
| T1b | MMA/GCMMA crate; analytic tests; bend with an inlet-pressure constraint | — | code about 60 min; runs minutes |
| T1c | extrusion constraint (D392) | T1a | code about 40 min; runs minutes |
| T2 | penalised scalars and energy in the design region (D387); MMS, channel Nu, fin efficiency, leakage | — | code about 60 min; runs about 1 h |
| T3 | L17 A1 and A4-lite (one-way scalar and energy adjoint); gradient checks per functional | L17 go, A0b decision | not sized yet |
| T4 | general core D395 with functional registry; 2D heat sink at fixed Δp; pseudo-3D two-layer model on the D271 rows (D388); Δp Pareto sweep; re-check D390; flow-split manifold demo | T1, T2, T3 | code about 45 min per PR; runs 1 to 2 h |
| T4b | primitives by geometry projection (D393), gradient check | T1b, T3 | code 60 to 90 min, two PRs; runs about 1 h |
| T4c | primitive fitting (D394) and the four-step pipeline on the 2D heat sink | T4, T4b | code about 45 min; runs about 1 h |
| T5 | 3D laminar, periodic fin-pitch cell option (periodic CHT), ranks and GPU | T4 | code about 60 min; runs not sized yet |
| T6 | natural convection (Boussinesq, two-way adjoint) | T5, L17 coupled energy | not sized yet |
| T7 | turbulent (SST/SA penalised to wall values), robust formulation, additive-manufacturing rules, shape refinement on cut cells | L17 A2, A3 | not sized yet |

## 10. Decisions of the maintainer (2026-11-29)

| Question | Answer |
|---|---|
| First target | 2D and pseudo-3D laminar forced convection first; 3D after |
| Adjoint route | first customer of L17: A1, then A4-lite, before A2 |
| Optimiser | own MMA/GCMMA in Rust |
| Validation | analytic cases + re-check on cut cells and body-fitted + experiment-backed straight-fin baseline |
| Primitives | full pipeline (extrusion constraint, fitting, parametric optimisation, re-check) |
| Generality | adjoint and optimisation general; heat sink is a preset |
| TUM update | PRDP tolerance schedule into the core (D396); the learning doorway D104 to D106 is built separately |

## 11. Graphics algorithms to benchmark

Maintainer rule for geometry topics. Each is benchmarked on the bend and the
heat-sink fields (volume change, Hausdorff distance to the fine-mesh
iso-surface, smallest feature, smoothness, cost):

- filter: hat convolution, Helmholtz (screened Poisson), implicit fairing
  (Desbrun et al. 1999), one heat-kernel step (Crane et al. 2013);
- length scale and robustness: SDF offsets ±r versus projection with
  η = 0.5 ± δ (morphological opening and closing);
- feature size: medial-axis estimate versus the heat-method |∇u| dip
  (layered-SDF prototype) versus the eroded-design test;
- extraction: marching tetrahedra (exists), dual contouring, subgrid
  marching tetrahedra (Baktash, Gillespie & Crane 2025);
- surface clean-up: Taubin λ|μ smoothing (1995) versus Laplacian smoothing;
- primitive detection: efficient RANSAC (Schnabel, Wahl & Klein 2007),
  Hough transform, variational shape approximation (Cohen-Steiner, Alliez &
  Desbrun 2004).

## 12. Sources

Read in full or in part on 2026-11-29: Haertel, Engelbrecht, Lazarov &
Sigmund, COMSOL Conference 2015; Haertel et al., IJHMT 121 (2018); Dilgen et
al., SMO 57 (2018); Lazarov et al., Applied Energy 226 (2018); Alexandersen &
Andreasen, Fluids 5 (2020) 29; Alexandersen, SMO (2023), arXiv 2207.13695
(methods only, no code taken); Alexandersen, Sigmund & Aage, IJHMT (2016),
arXiv 1508.04596; Navah, Lamarche-Gagnon & Ilinca, arXiv 2302.04745; Bhatia,
Koehler & Thuerey, PRDP, arXiv 2502.19611. Named from the paper's list and from
memory, to be read when their stage starts: Borrvall & Petersson 2003;
Wang, Lazarov & Sigmund 2011; Lazarov & Sigmund 2011; Stolpe & Svanberg 2001;
Svanberg 2002 and 2007; Sigmund & Petersson 1998; Alexandersen et al. 2014;
McConnell & Pingen 2012; Feppon, Allaire, Dapogny et al. 2020;
Papoutsis-Kiachagias & Giannakoglou (finite-volume continuous adjoint
topology); Zhou, Fleury et al. 2002; Gersborg & Andreasen 2011; Guo, Zhang &
Zhong 2014; Norato et al. 2015; Wein, Dunning & Norato 2020; and the
graphics papers of section 11.
