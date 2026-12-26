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

**Update of 2026-12-24** (sections 13 to 15): the best published methods
were surveyed again, with the bionic path as one of them; a finned tube in a
heated gap joins as a second demonstration case; fourteen questions were
decided (D520 to D533; D512 to D519 were left to pull requests open on that
day). Stages T0 to T1c are built (gallery 392a to 392c). The order of the
open stages is that of [section 15](#15-stage-order-from-2026-12-24).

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
[12](#12-sources) sources,
[13](#13-update-of-2026-12-24-best-published-methods-and-fourteen-decisions) update of 2026-12-24,
[14](#14-preset-finned-tube-in-a-heated-gap) finned tube in a heated gap,
[15](#15-stage-order-from-2026-12-24) stage order.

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
| Helmholtz filter, projection, continuation; own MMA and GCMMA (crate `foehncraft-opt`); extrusion constraint | built after this plan (stages T1a to T1c, gallery 392a to 392c) |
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

Planned at first for stage T7, and moved forward on 2026-12-24 into stage
T1d, before the first thermal search (D526, D527,
[13.4](#134-decisions-of-the-maintainer-2026-12-24)): the robust erode,
intermediate and dilate formulation (Wang 2011) with a minimum length scale,
and the rules of extrusion, casting, milling and additive manufacturing.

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
| exact | Helmholtz filter keeps constants and its transpose is exact; projection derivative; MMA on Svanberg's analytic test problems; gradient of every functional against central differences and complex step (`gradient.check`) |
| manufactured | penalised energy equation with smooth γ(x) and k(γ), order 2 |
| analytic | penalised parallel-plate channel, walls as Brinkman solid: fully developed Nu = 8.235 (constant flux) and 7.54 (constant temperature) against Da and cells per wall; straight-fin efficiency tanh(mL)/(mL) for a penalised fin |
| consistency | Borrvall-Petersson bend (exists) and double pipe; extruded 3D bend equals the 2D result per unit depth; each optimum re-simulated on cut cells and on a body-fitted mesh, difference recorded (D390) |
| experiment | straight plate-fin heat sink against an experimentally validated plate-fin model (to be read at stage T4); the optimised design compared with this baseline in the same solver |

*Amended 2026-12-24:* one measured optimised part is rebuilt from its paper
and compared with the measurements (D532, stage V1,
[13.3](#133-measured-optimised-parts)), and every final design gets a
thermal stress run with the structure solver (D531).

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
| T3 | L17 A1 and A4-lite (one-way scalar and energy adjoint); gradient checks per functional | L17 A1 built (#537, A0b dropped); A4-lite open | not sized yet |
| T4 | general core D395 with functional registry; 2D heat sink at fixed Δp; pseudo-3D two-layer model on the D271 rows (D388); Δp Pareto sweep; re-check D390; flow-split manifold demo | T1, T2, T3 | code about 45 min per PR; runs 1 to 2 h |
| T4b | primitives by geometry projection (D393), gradient check | T1b, T3 | code 60 to 90 min, two PRs; runs about 1 h |
| T4c | primitive fitting (D394) and the four-step pipeline on the 2D heat sink | T4, T4b | code about 45 min; runs about 1 h |
| T5 | 3D laminar, periodic fin-pitch cell option (periodic CHT), ranks and GPU | T4 | code about 60 min; runs not sized yet |
| T6 | natural convection (Boussinesq, two-way adjoint) | T5, L17 coupled energy | not sized yet |
| T7 | turbulent (SST/SA penalised to wall values), robust formulation, additive-manufacturing rules, shape refinement on cut cells | L17 A2, A3 | not sized yet |

*Amended 2026-12-24:* T0 to T1c are built. The open stages follow the order
of [section 15](#15-stage-order-from-2026-12-24), which adds T0b, T1d, T4d,
T7a, T7b, T8, the stages F0 to F4 of the finned tube in a heated gap and the
validation stage V1; the robust formulation and the manufacturing rules
leave T7 for T1d.

## 10. Decisions of the maintainer (2026-11-29)

The decisions of 2026-12-24 are in
[13.4](#134-decisions-of-the-maintainer-2026-12-24).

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

Read on 2026-12-24 for the update of section 13, with the level reached in
brackets: Galanos, Papoutsis-Kiachagias & Giannakoglou, The cut-cell method
for the conjugate heat transfer topology optimization of turbulent flows
using the "Think Discrete-Do Continuous" adjoint, Energies 17 (2024) 1817
(page, in part); Picelli et al., SMO 65 (2022) 34 (page); a level-set XFEM
topology optimisation of turbulent conjugate heat transfer, SMO (2022), doi
10.1007/s00158-022-03353-3 (page; title and authors to be completed when it
is read); Feppon, Allaire, Dapogny & Jolivet, Body-fitted topology
optimization of 2D and 3D fluid-to-fluid heat exchangers, HAL 02924308
(abstract); Luo, Yaji, Chen & Tao, IJHMT 240 (2025) 126659 (page); Yang,
Yaji, Yamasaki & Fujita, SMO 68 (2025) 148 (page); Kawabe, Yaji & Aoki,
arXiv 2409.04692 (abstract); Hirotani, Shintani, Furusawa & Yaji, arXiv
2603.28137 (abstract); Furusawa, Shintani, Hirotani & Yaji, arXiv 2607.12473
(abstract); Saito, Kikuchi, Ushijima & Yaji, arXiv 2510.18882 (abstract);
Ohtani et al., arXiv 2510.10622 (abstract); Yanagihara et al., arXiv
2512.10207 (abstract); Ozguc et al., Appl. Therm. Eng. 258 (2025) 124741
(page); Dede, Zhou & Nomura, arXiv 1911.05832 (abstract); Pimanov et al.,
arXiv 2508.04261 (abstract); Pollini, Sigmund, Andreasen & Alexandersen,
arXiv 1904.00182 (abstract); Høghøj et al., arXiv 2007.01759 (abstract);
Yang, Implicit-adjoint finite-volume topology optimization of
two-dimensional conjugate heat transfer, arXiv 2608.19426 (abstract; close
to our way of verification, with manufactured solutions and Taylor tests);
Li, Ma, Zhang & Zhao, Renew. Sustain. Energy Rev. 222 (2025) (page); Dong et
al., Energy 319 (2025) 135027 (page); Tian et al., Appl. Therm. Eng. 194
(2021) 117104 (page); Li et al., Int. Commun. Heat Mass Transf. 83 (2017) 55
(page); Lin et al., J. Heat Transfer 142 (2020) 114503 (page); Ikonen,
Marck, Sóbester & Keane, SMO (2018) (page); Wu, Chen & Sun, Sci. China E 49
(2006) 332 (page); Park et al., Additive-manufactured topology-optimized
heat sinks for enhancing thermoelectric generator conversion efficiency,
engrXiv preprint 4142 (2025), CC BY 4.0 (page and text through a fetch);
Shi et al., Micromachines 16 (2025) 1213 (page);
Blommaert et al., arXiv 2504.03436 (abstract); Chen, Kumar, Kametani &
Hasegawa, arXiv 2309.06016 (abstract); Anand (2025) (page); Li et al., IJHMT
144 (2019) 118638 (title only). Named from memory, to be read when their
stage starts: Yan, Wang & Sigmund, IJHMT 122 (2018); Sigmund, SMO 43 (2011);
Yaji, Yamasaki & Fujita, CMAME 388 (2022); Takezawa et al. (2019); Zhou,
Lazarov, Wang & Sigmund, CMAME 293 (2015); Langelaar, SMO 55 (2017) and his
paper on machining of 2019; Baumgartner, Harzheim & Mattheck, Int. J.
Fatigue 14 (1992); Cheng, Li & Guo, Sci. China E 46 (2003); Sun,
Liebersbach & Qian, Appl. Therm. Eng. 178 (2020).

## 13. Update of 2026-12-24: best published methods and fourteen decisions

Maintainer request of 2026-12-24: settle the requirements of the heat-sink
topology optimisation before the implementation goes on, introduce 2D and 3D
bionic topology optimisation, check the gold standards and see what fits.
Bionic methods are one path among others; the aim is the best published
algorithms. A second demonstration case, a finned tube in a heated gap, joins
the chip heat sink ([section 14](#14-preset-finned-tube-in-a-heated-gap)).
The questions were decided one at a time; the answers are in
[13.4](#134-decisions-of-the-maintainer-2026-12-24). Numbers of other codes
quoted below are context, never reference values (D201).

### 13.1 Method families

| # | Family | What it is | Published evidence | Fit to Foehncraft | Role |
|---|---|---|---|---|---|
| 1 | Density, three fields, adjoint, MMA (Sigmund, Lazarov, Alexandersen) | density per cell, Brinkman sink, Helmholtz filter, projection, continuation | the widest base; 3D natural convection up to 330 million unknowns; two-fluid heat exchangers (Høghøj et al. 2020) | stages T1a to T1c are built; T2 and T3 are needed | **backbone**, unchanged |
| 2 | Cut cells inside the search loop (Galanos, Papoutsis-Kiachagias & Giannakoglou 2024) | the 0.5 iso-surface of the field cuts the cells of a background grid; flow in the fluid cells only, with wall conditions; temperature in both; finite volume, Spalart-Allmaras with wall functions, MMA | 2D turbulent conjugate cases with a verified gradient; no 3D case found | the closest published match to our cut cells with heat transfer both ways, wall functions on cut walls and refinement near the body; needs the geometry chain of the adjoint on cut cells (L17 A2) and a turbulence adjoint (A3) | exact-wall search for turbulent flows, **later** (D523) |
| 3 | Level sets with cut or body-fitted elements (Maute; Feppon, Allaire, Dapogny) | sharp interface inside elements, or a new body-fitted mesh per iteration | turbulent conjugate 2D; laminar 2D and 3D fluid-to-fluid exchangers | our counterpart is family 2; holes do not appear without topological derivatives | no separate method (as decided 2026-11-29) |
| 4 | Binary designs with trimmed geometry (Picelli et al. 2022) | 0/1 variables, an integer linear programme per step, the solid cut out of the analysis model | 2D bend at a Reynolds number of 2000 | cut cells already give an analysis without the solid | not adopted |
| 5 | Data-driven multifidelity topology design (Yaji et al. 2022 to 2025) | a cheap gradient search (laminar, 2D) makes candidates; a generative model recombines them; a selection keeps the best under a high-fidelity evaluation (3D RANS); no gradient at high fidelity | 3D turbulent natural-convection fins; a 2D turbulent channel at a Reynolds number of 5000 | needs **no turbulence adjoint**; uses the laminar search of T4 and the RANS, wall functions and heat transfer on cut cells that exist; fits D207 and D210 | **first turbulent path** (D523) |
| 6 | Feature mapping: moving morphable components, geometry projection (Guo; Norato; Hirotani et al. 2026) | explicit components (walls, fins) with a few parameters each, mapped to density | cooling channels by a wall stage followed by a fin stage | equals the primitives stage T4b (D393) | confirmed; the two-stage order is an option |
| 7 | Homogenised graded pin and lattice fields, rebuilt as real parts (Takezawa; Yaji; Ozguc, Pan & Weibel; Dede, Zhou & Nomura) | the design variable is the local pin diameter, lattice density or wall thickness; flow by Darcy-Forchheimer laws from unit-cell runs; temperature by a porous model; the optimum is rebuilt as real pins, lattices or channels and re-checked | a printed cold plate with measurements (Ozguc et al. 2025): mean error of the prediction 5.5 % in pressure drop and 9.7 % in thermal resistance | fits the porous regions with two temperatures per cell (D270, D271); coarse meshes, 3D and high Reynolds numbers at low cost; manufacturable by construction | **own stage** (D524) |
| 8 | Sparse narrow band (Pimanov et al. 2025) | solid cells leave the analysis and the optimisation | 5 × 10⁷ design variables on one workstation, Stokes flow | an accelerator for 3D | with the 3D stage (D530) |
| 9 | Reduced models (two-layer model, Haertel et al. 2018; Darcy natural convection, Pollini et al. 2020) | cheap physics for the search, full physics for the check | 5 to 20 % of the cost of full Navier-Stokes (Pollini) | the two-layer model is planned (D388) | fidelity levels of D207 |

Wall functions inside a density search are at the research front and not
mature, and a penalised RANS search without them is limited to meshes with
y⁺ near 10 (Dilgen et al. 2018). The turbulent stage therefore takes
families 5 and 2 and plans no penalised RANS search before them.

### 13.2 The bionic path

"Bionic" has three meanings in the literature: growth rules copied from
nature (Mattheck's CAO and SKO for structures; growth of conducting paths
along the temperature gradient, Cheng, Li & Guo 2003, Li et al. 2017),
templates from nature (tree and lung channels with Murray's law, leaf veins,
honeycombs, webs), and recent papers that start a density search from such a
template or note the organic look of an ordinary density result (Dong et al.
2025, Tian et al. 2021).

Comparisons that were done with care say that the template is not the
method. Tree structures are not optimal for heat conduction: lamellar
needle structures beat them (Yan, Wang & Sigmund 2018). Growth by L-systems
with a genetic algorithm loses to the density method where conduction
matters most (Ikonen et al. 2018). In Dong et al. (2025) the leaf-vein
template gains 6.45 % in thermal resistance over plate fins and the density
search on top of it a further 36.40 %. Organic, branching shapes are an
*outcome* of a good search and a useful *start*, not a competing algorithm.

Decided (D520): the adjoint search stays the method, and three bionic items
join the general core (D395).

| Item | Content | Stage |
|---|---|---|
| B1 seeds | a library of start designs (leaf vein, bifurcating tree, radial needles, web) for searches from several starts; the problem is not convex and the start matters | T4 |
| B2 families | bifurcating channels with Murray's law, branched fins, leaf-vein and web layouts as primitive kinds with parameters and bounds, optimised by the same adjoint and MMA | T4b (D393) |
| B3 channel growth | reaction-diffusion (Turing) patterns that turn an optimised anisotropic porous field into many real channels (Dede, Zhou & Nomura 2020) | T8 (D524) |

A separate growth optimiser of the SKO kind is not built: it is heuristic,
limited to conduction and dominated by the adjoint search. The evolutionary
branch of bionics lives on in family 5.

### 13.3 Measured optimised parts

The statement of section 1, that no open experimental data set exists,
needs an update: measured, optimised, forced-convection parts do exist, but
no open geometry files were found for any of them.

| Source | Part | Reported |
|---|---|---|
| Ozguc et al. 2025 | printed liquid cold plate with a pin-fin field (family 7), eight heat sources | prediction against measurement: 5.5 % in pressure drop, 9.7 % in thermal resistance (mean absolute) |
| Park et al. 2025 | printed air-cooled sink of 20 × 20 mm for a thermoelectric generator; a 2D layout extruded to 7 mm | thermal resistance 33.5 % below an array of rectangular pins (eight rows of six) at a pressure drop of 12 Pa; charts from 6 to 30 Pa |
| Shi et al. 2025 | eight machined liquid-cooled sinks, two of them topology optimised | temperatures and pressure drop, in charts |
| Li et al. 2019 | liquid-cooled sink, several objectives | experiment and simulation |
| Lazarov et al. 2018 | natural-convection coolers | a table only |

Decided (D532): one of these parts is rebuilt and run on exact walls
against the **measurements** (stage V1); the model results of a paper are
not reference values (D201). The check of 2026-12-24 found that none of the
papers gives its optimised geometry in numbers or files, and none gives its
measured values in tables: the cold plate of Ozguc et al. has the best
experiment, with stated uncertainties, but its pin-diameter field is a
colour map. The maintainer chose the air-cooled sink of Park et al., whose
preprint is under CC BY 4.0: its 2D layout is traced from the figure and
extruded, and the reference is built from its dimensions (an array of
rectangular pins, not straight fins as first recorded here). The
target is the **measured gain** in thermal resistance against the reference,
33.5 % at 12 Pa, and its trend from 6 to 30 Pa; a gain between two parts in
the same rig cancels most unknowns of the test. Limits, recorded with the
case: the layout is as exact as the figure, the measured values are read
from charts, and the paper states no uncertainty.

*Implemented 2026-12-24 (stage V1,
[gallery 511](../gallery/energy.md#printed-heat-sink)):* both sinks run as
conjugate cases over 6 to 30 Pa. On the medium meshes the computed thermal
resistance is 3 to 4 % (pin array) and 1 to 3 % (optimised sink) above the
measured one, and the gain at 12 Pa is 34.6 % against 33.4 % read from the
chart. The fine meshes add 1.4 and 2.2 %, properties that follow the
temperature 3 to 5 %, fins thicker by the tolerance of the tracing 4 %;
on the fine meshes the gain at 12 Pa is 34.1 %. The claim that the
measurement supports is an agreement within about 10 % in the thermal
resistance and within 2 to 3 points in the gain. For the
searches this means: a laminar, steady conjugate run ranks two layouts
whose measured thermal resistances differ by a third correctly and gets
the size of the difference right; differences of a few per cent between
two designs are below what this comparison can confirm.

### 13.4 Decisions of the maintainer (2026-12-24)

| # | Question | Answer | Id |
|---|---|---|---|
| 1 | Role of the bionic path | seeds, families and channel growth (B1 to B3); no separate growth optimiser | D520 |
| 2 | Finned tube in a heated gap as a demonstration case | taken up as the second preset, with generic geometry | D521 |
| 3 | Condition of the heated plate | a source of 800 W/m² plus a loss upward to the ambient; designs are judged by the captured share of the heat and by the plate temperature | D522 |
| 4 | Domain and drive of the finned-tube search | the search runs on one periodic unit at a given cross-flow speed; final designs are re-run in a row of several units with an inlet and an outlet; buoyancy as the drive is a stage of its own | D521 |
| 5 | Turbulent path | multifidelity design first (family 5); cut cells inside the search loop later (family 2) | D523 |
| 6 | Graded pin and lattice fields on the porous model | a stage of its own (T8), which carries the channel growth B3 | D524 |
| 7 | Presets and their order | air-cooled chip heat sink, finned tube in a heated gap, liquid cold plate; natural-convection sinks and two-fluid heat exchangers later | D525 |
| 8 | Length scale and manufacturing rules | all of them before the first thermal search: the robust formulation with minimum fin thickness and gap width as inputs, the rules of extrusions, and the rules of casting, milling and additive manufacturing (the maintainer went beyond the proposal, which left the last three for later) | D526, D527 |
| 9 | Several objectives and operating points | one objective, the others as constraints, and a sweep of the limit by the agent for the Pareto front; several operating points in one search, as a sum or as the worst case; weighted sums as an option | D528 |
| 10 | Radiation in the finned-tube case | the baselines run with and without surface radiation; the searches are convective at first; radiation then joins the exact-wall re-check and the ranking, with the emissivity of the fins as a parameter | D529 |
| 11 | 3D target | cluster scale, 10⁸ cells and more, so the penalised energy and the adjoint are designed for several ranks with GPUs from the start (the maintainer went beyond the proposal of one GPU) | D530 |
| 12 | Thermal stress, phase change, forecasting | a thermal stress run of every final design with the structure solver; melting and neural forecasting stay outside this plan; no stress limit inside the search | D531 |
| 13 | Validation beyond section 7 | one measured optimised part rebuilt (13.3); after the check of the papers: the air-cooled sink of Park et al. 2025, traced from its figure, with the measured gain against its reference, an array of pins, as the target | D532 |
| 14 | Order and first go | the order of [section 15](#15-stage-order-from-2026-12-24); go for this update, the baselines F0 and the rebuild V1; every later stage needs its own go | D533 |

What the decisions add to the general core of section 4:

- **Robust length scale (D526).** Each design is evaluated as an eroded, a
  nominal and a dilated version (projection thresholds η = 0.5 ± δ; Wang,
  Lazarov & Sigmund 2011), and the worst of the three counts. The minimum
  fin thickness and the minimum gap width are inputs in metres; the filter
  radius and δ follow from them. The cost is three primal and three adjoint
  solves per design; the tolerance schedule of D396 applies to each.
  Without it the feature size follows the mesh and a result cannot be made.
- **Manufacturing rules (D527)**, each a declared filter or constraint on
  the design field, as data: for extrusions the mass per metre, the
  circumscribed circle of the die, zones that stay solid (around a tube, a
  clamp) or stay open, and the clearance to walls, on top of the extrusion
  constraint D392; for castings a draw direction, so that no undercut
  remains (Gersborg & Andreasen 2011); for milled parts a tool direction
  and a largest depth (Langelaar 2019); for additive manufacturing a build
  direction and a largest overhang angle (Langelaar 2017). The three papers
  named here are known from memory and are read when the stage starts.
- **Objectives and operating points (D528).** A functional is an objective
  or a constraint (D389); the sweep of a constraint level is an agent study
  (D62) that returns the Pareto front, including its non-convex parts,
  which a weighted sum misses. The registry gains the temperature variance
  (uniformity), the pumping power and the heat taken up by a named region.
  The flow is driven by a given pressure drop, a given flow rate or a given
  pumping power, as data. Several operating points (flow speeds, heat loads,
  coolant temperatures) enter one search as a weighted sum or as the worst
  case through an aggregate. A weighted sum of objectives is an option.
- **Multifidelity design for turbulent flows (D523).** Laminar searches over
  a spread of settings (starts, Reynolds numbers, limits) make candidates;
  each candidate is evaluated by RANS with wall functions on cut cells; a
  generator recombines the best and the loop repeats (Yaji et al. 2022, Luo
  et al. 2025). The agent orchestrates and deterministic tools do the work
  (D210). Whether the generator is written in Rust or reached through the
  Python doorway is decided when the stage starts.
- **Graded pin and lattice fields (D524).** The design field is the local
  pin diameter or lattice density of a porous region with two temperatures
  per cell (D270, D271); the laws of resistance and heat exchange come from
  unit-cell runs of the solver itself; the optimum is rebuilt as real pins
  or channels (B3) and re-checked on exact walls with RANS (D390).
- **Cluster scale (D530).** The kernels of the penalised energy and of the
  adjoint run on the device and across ranks from their first version, with
  exact sums as in the flow solver. No cluster exists yet and ranks with
  GPUs are not built: until both are there, 3D runs have the size of the
  hardware at hand (about 1 to 2 million cells on a card with 8 GB, from
  the GPU sweep of 2026-12-20) and the rank path is checked by small runs
  on several ranks. A narrow band (family 8) joins the 3D stage.
- **Thermal stress (D531).** The temperatures of the solid cells of the
  re-check are mapped onto the structure model (gallery 308), and the
  stress run is part of the record of a final design.

## 14. Preset: finned tube in a heated gap

The second demonstration case (D521, D522, D529). It is a preset of the
general core like the chip heat sink, with generic geometry.

### 14.1 The case

| Item | Value |
|---|---|
| Parts | one or two finned tubes side by side form a unit; fins straight or of any shape; the profile is constant along the tube (an extrusion, D392) |
| Space | the gap between a glass plate of 8 mm above and an insulated wall below; gap height 50 to 100 mm |
| Heat | the glass plate takes 800 W/m² as a source and loses heat upward to the ambient through a given coefficient (case inputs: coefficient and ambient temperature); the tubes carry a coolant that takes heat away |
| Flow | cross flow of air through the gap, normal to the tubes, at a given speed (0.1 to 2 m/s); later driven by buoyancy |
| Domain | one unit, periodic across the flow from unit to unit and periodic along the tube (one layer of cells); final designs in a row of several units with an inlet and an outlet |
| Figures of merit | the share of the heat that the coolant takes up, and the temperature of the plate, at a given aluminium mass per metre of tube and a given speed; the pressure drop of the unit |
| Radiation | between plate, fins and wall; in the baselines with and without it, later in the re-check and the ranking, with the emissivity of the fins as a parameter (D529) |

A fixed heat flux forced into the gap was rejected as the plate condition:
every design would carry the same heat, and only a plate temperature far
above that of a real plate would answer.

### 14.2 How it fits what exists

| Need | State |
|---|---|
| Profile constant along the tube | extrusion constraint (stage T1c, built) |
| Periodic units through air and metal | periodic pairs through any number of fluids and solids (#379); with a heated plate and a cooled tube the temperature is plainly periodic |
| Air, fins, tube wall, coolant side | conjugate heat transfer with any number of fluids and solids; contact resistance and thin walls for the joint of tube and profile and for the film inside the tube |
| Baselines with exact walls | body-fitted meshes, or cut cells with heat transfer both ways (#359) and refinement near the body (#361); no topology code needed |
| Buoyancy | Boussinesq and variable density exist; in a search it needs the two-way coupled adjoint |
| Radiation between plate, fins and wall | surface radiation across gas gaps in conjugate cases (#380); in no search yet |
| Search with heat transfer | stages T2 and T3, as for the chip heat sink |

### 14.3 First estimates

From textbook correlations for air at about 300 K. The runs of stage F0 are
in [14.5](#145-what-the-baselines-gave-stage-f0).

| Quantity | Estimate | Consequence |
|---|---|---|
| Conduction across the still gap | 0.26 to 0.52 W/(m² K) | negligible: the air must move, or the fins must reach close to the plate |
| Reynolds number of the gap (hydraulic diameter) | 600 to 1250 at 0.1 m/s; 6000 to 25 000 at 1 to 2 m/s | laminar only at the lowest speeds; transitional to turbulent above |
| Wake of a profile 70 mm high | Reynolds number about 440 at 0.1 m/s | vortex shedding is likely even at the lowest speed; a steady laminar search is a proxy |
| Flux Rayleigh number of the gap | 2 × 10⁷ to 3 × 10⁸ | buoyancy matters at low speed |
| Plate to air in a smooth gap | 0.7 to 1.4 W/(m² K) laminar and developed; 5 to 9 W/(m² K) turbulent at 1 to 2 m/s | 800 W/m² into the air alone would need 90 K and more between plate and air |
| Radiation from the plate to dark fins | about 5.7 W/(m² K); 0.7 with bare aluminium | as large as convection at low speed, so the coating of the fins is a design question |
| Conductance needed to take up 800 W/m² | 16 to 27 W/(m² K) of plate area for 50 to 30 K between plate and coolant | a demanding target for convection alone |

### 14.4 Stages of the preset

| Stage | Content | Needs |
|---|---|---|
| F0 | baselines without optimisation: bare tubes, straight fins and a generic branched-fin family in the periodic gap and in a finite row; laminar at low speed and RANS at higher speeds; with and without radiation; heat balance, captured share, plate temperature, pressure drop. **Built** (#509, [14.5](#145-what-the-baselines-gave-stage-f0)) | nothing new was planned; the mass-flow drive of a blocked unit had to be corrected |
| F1 | laminar search of the extruded cross-section (freeform) with the robust length scale and the aluminium mass per metre; several speeds in one search | T1d, T2, T3 |
| F2 | primitives: straight fins and branched-fin families (B2) fitted to F1 and optimised, with the price of manufacturability; radiation in the re-check and the ranking | T4b, T4c |
| F3 | buoyancy as the drive of the cross flow (mixed convection), with the direction of gravity as a case input | two-way coupled adjoint |
| F4 | higher speeds: RANS evaluation of every candidate on exact walls, then the multifidelity loop | T7a |

Published relatives of this case: shape optimisation of periodic fin arrays
on a unit cell with an adjoint (Blommaert et al. 2025), adjoint shape
optimisation of fins with a streamwise periodic solver (Anand 2025), and
level-set topology optimisation of heat-transfer surfaces in a finite-volume
code (Chen, Kumar, Kametani & Hasegawa 2023).

### 14.5 What the baselines gave (stage F0)

*Implemented 2026-12-24 (#509).* Mesh script, four cases, study and check:
[gallery 509](../gallery/energy.md#finned-tube-gap). Consequences for the
stages that follow:

- **The bar for a search.** At 1 m/s 11 straight fins capture 61 % of the
  heat at 11.9 Pa per unit, 7 branched fins with the same aluminium
  (1.13 kg/m) 60 % at 9.3 Pa, the bare tube 36 % at 0.26 Pa. The conductance
  from plate to coolant is 4, 15 and 26 W/(m² K) with fins at 0.1, 1 and
  2 m/s. A search needs the pressure drop as a constraint or a second
  objective: against it the three designs lie close to one curve.
- **Radiation** adds 19 points with a dark coating at 0.1 m/s and 6 at
  1 m/s, and keeps the order of the two finned designs, which supports D529.
- **Ranking with RANS (T7a, F4)** can use steady runs for finned tubes (off
  by 1 to 3 % of the share), not for the bare tube, whose wake sheds.
- **The periodic unit is the state deep in a row.** With an inlet of
  ambient air at the temperature of the coolant, unit 4 captures 17 % and
  unit 12 44 % where the periodic unit captures 60 %; the air warms up over
  about 13 units. The re-check in a row (D521) therefore compares with a row
  of the baseline, not with the periodic unit.

## 15. Stage order from 2026-12-24

Decided (D533). It replaces the order of the open stages in
[section 9](#9-stages); the rules of that section for every stage stand.
The go of 2026-12-24 covers the first two rows. Sizes: not sized yet.

| Order | Stages | Content | New solver code |
|---|---|---|---|
| 1 | T0b | this update | none |
| 2 | F0, V1 | baselines of the finned tube in a heated gap (14.4; built, #509); rebuild of one measured optimised part (13.3) | none: cases, gallery, recipes |
| 3 | T1d | robust length scale (D526) and manufacturing rules (D527) on the flow-only search that exists, shown on the bend cases | filters and constraints |
| 4 | T2, T3 | penalised energy in the design region; adjoint A1 and A4-lite; the functionals, drives, constraint sweeps and operating points of D528; device kernels and ranks from the start (D530) | the largest stage |
| 5 | T4, T4b, T4c | chip heat sink in 2D and pseudo-3D: Pareto front, exact-wall re-check, straight-fin baseline, thermal stress run (D531); primitives; bionic seeds and families (B1, B2) | preset, tools, primitives |
| 6 | F1, F2 | searches of the finned tube in a heated gap | preset |
| 7 | T7a, F4, F3 | turbulent path by multifidelity design (D523); higher speeds; buoyancy as the drive | generator, ranking tool, two-way coupled adjoint |
| 8 | T4d, T8 | liquid cold plate preset (2D channel layout on the two-layer model, extruded, re-checked in 3D); graded pin and lattice fields with channel growth (D524, B3) | porous design fields, rebuild tool |
| 9 | T5 | 3D on several ranks with GPUs, narrow band, 3D chip heat sink; cluster-scale runs once a cluster exists | yes |
| 10 | T6, T7b | later: natural-convection sinks, two-fluid heat exchangers, cut cells inside the search loop (L17 A2 and A3), shape refinement on cut cells | yes |

Why this order: the text is fixed before code; F0, V1 and T1d need neither
the penalised energy nor the adjoint, so they give results and pictures
early, and F0 replaces the estimates of 14.3 by runs before the search is
designed; T2 and T3 are the gate of every thermal search; the chip heat sink
proves the method on a published case before the finned tube relies on it.
