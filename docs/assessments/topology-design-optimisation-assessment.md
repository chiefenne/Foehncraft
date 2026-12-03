# Topology optimisation of heat sinks: paper review and plan for Foehncraft

Assessment, 2026-11-29 (owner request in thread "Plan topology optimization
for heat sinks"). **Assessment and plan only, no code** until the owner gives
an explicit go. Clean room (D201): methods are taken from the papers; the
numbers other codes produced are context, never reference values. Commercial
codes are named where it helps (COMSOL, as in the paper). Sizing is agent
time: code in minutes per PR, long runs separately, otherwise "not sized yet".

Proposed ids (checked free in `docs/` on 2026-11-29): D384 to D391, L54.
They become real only through the requirements PR after the cards.

Builds on, does not repeat:
- step 26 design optimisation (D205 to D212, L49) and its assessment
  `design-optimization-surrogates-immersed-assessment.md` (card 1: cut cells
  plus a Brinkman topology pre-stage);
- L13 immersed boundary plan (D225 to D234), stage 1 = Brinkman penalisation
  and the density-field topology search `[immersed.topology]` (#270, #291),
  stages 2 to 2f = conservative cut cells including CHT both ways (#359) and
  refinement (#361);
- L17 adjoint plan (step 27, D220 to D224, L51), stage A0 merged (#271);
  A0b (solver generic over `Real`) and A1 wait for a go;
- periodic CHT for any number of fluids and solids (#376, #377, #379, #381);
- the meta-solver paper assessment (settings search with a Pareto front, later).

---

## 1. The paper in one page

Haertel, Engelbrecht, Lazarov & Sigmund, "Topology Optimization of Thermal
Heat Sinks", COMSOL Conference 2015 (DTU Orbit, peer-reviewed version).

| Item | What they do |
|---|---|
| Problem | 2D air-cooled heat sink: a design layer of fins/fluid over a heated copper base plate. Minimise the mean base-plate temperature for a **prescribed pressure drop** (0 to 1.5 Pa) and fixed heat (0.025 or 0.05 W). No volume constraint; the pressure drop is a boundary condition, so the only constraints are the box bounds 0 ≤ γ ≤ 1. |
| Flow | Steady laminar incompressible Navier-Stokes, Re up to about 150, **one-way coupled** (flow does not see temperature; ΔT < 20 K). First-order P1/P1 elements, pseudo-time stepping for robustness. |
| Brinkman term | F = −ᾱ (1 − γ)/(1 + b_α γ) u, γ = 1 fluid, γ = 0 solid (Borrvall & Petersson interpolation, the variant of Alexandersen 2014). |
| Heat | Fluid layer: convection-diffusion with k_fl I_k(γ); solid plate: 2D conduction with the heat source; the two layers are coupled by a volumetric exchange q = h_min I_h(γ)(T_s − T_fl) per unit thickness (a "pseudo-3D" two-layer model). I_k and I_h are RAMP functions (Stolpe & Svanberg 2001) with convexity b_k, b_h and contrast C_k = k_fl/k_s, C_h = h_min/h_max. |
| Regularisation | **Three-field** scheme (Wang, Lazarov & Sigmund 2011): design γ → Helmholtz PDE filter −r_f²∇²γ̃ + γ̃ = γ (Lazarov & Sigmund 2011), r_f = 1.5 × min cell size → smoothed Heaviside projection with threshold η = 0.5 and steepness β. Filter BC: γ = 1 (fluid) on in/outflow boundaries so solid does not stick to them; zero flux on symmetry and walls. |
| Optimiser | GCMMA (Svanberg 2002) from the COMSOL Optimization Module, element-wise constant design field, gradients by COMSOL's automatic adjoint. **Continuation** of b_α, b_k, b_h and β driven from MATLAB. |
| Result | 4 fins / 3 channels at Δp = 0.75 Pa, fins with small bumps; plate temperature falls monotonically with Δp; Re peaks at about 140 and drops when a new fin appears (topology change in a sweep). |
| Admitted gaps | 2D only, symmetry half domain, no body-fitted or 3D check yet ("future work"), no experiments. |

**Verdict on the paper itself.** It is a short, clean recipe paper, not a
new method. Its value for us is the *complete recipe* of a working
thermofluid density method: the fixed-pressure-drop formulation, the RAMP
interpolations for conductivity and exchange, the Helmholtz filter with its
boundary conditions, the projection and the continuation. The numbers are
COMSOL results on a tiny 2D model and are not reference data (D201).

## 2. Main references and follow-ups (checked)

Read in full or in part on 2026-11-29: the paper; Alexandersen (2023, SMO,
arXiv 2207.13695, educational code paper, full); Alexandersen, Sigmund & Aage
(2016, IJHMT, arXiv 1508.04596, part); Navah, Lamarche-Gagnon & Ilinca (2023,
arXiv 2302.04745, part); Haertel et al. (2018, IJHMT 121), Dilgen et al.
(2018, SMO 57), Lazarov et al. (2018, Applied Energy 226) and Alexandersen &
Andreasen (2020, Fluids 5) through a fetch summary (some sections summary
level only, marked *[s]*). The rest are named from the paper's reference list
and known from earlier reading; to be re-read when their stage starts.

| Ref | What it gives us | Fit |
|---|---|---|
| Borrvall & Petersson 2003 [12] | Brinkman density method for Stokes; the interpolation; minimum-dissipation self-adjointness | **Already built** (#291) |
| Wang, Lazarov & Sigmund 2011 [4] | Three-field scheme; projection; robust formulation (eroded, intermediate, dilated designs) for manufacturing tolerance and a minimum length scale | Projection: yes (stage T1). Robust: later (T7) |
| Lazarov & Sigmund 2011 [15] | Helmholtz PDE filter: one SPD solve per filter, parallel without neighbour searches, transpose = same operator | **Yes, better than our hat filter** on polyhedral meshes and across ranks |
| Stolpe & Svanberg 2001 [14] | RAMP interpolation: nonzero slope at γ = 0 avoids the zero-gradient trap of SIMP for conductivity | Yes (T2) |
| Svanberg 2002 [16] (and his 2007 MMA/GCMMA notes) | MMA/GCMMA: convex separable approximations, any number of constraints, globally convergent variant | Yes: own implementation from the papers (T1b) |
| Sigmund & Petersson 1998 [17] | Checkerboards, mesh dependence, local minima; continuation | Design rules for T1 |
| Alexandersen et al. 2014 [11]; Alexandersen, Sigmund & Aage 2016 | Natural convection (Boussinesq) density TO, 2D and large-scale 3D (40 to 330 M dofs, PETSc); branch count grows with Gr in 3D, opposite to 2D | Buoyancy stage T6 |
| McConnell & Pingen 2012 [13]; Haertel et al. 2018 | Pseudo-3D two-layer model; 2018 adds **body-fitted 2D and 3D re-simulation** (3D about 0.4 M elements) and reports up to 13.6 % lower thermal resistance than size-optimised straight fins *[s]*; Brinkman leakage shifts Re by 12 to 17 % *[s]*; the design-layer solid conductivity had to be lowered for stability | Pseudo-3D as a cheap fidelity level (D207); re-simulation as a **mandatory** step |
| Dilgen et al. 2018 (follow-up) | Turbulent (k-ω) density TO with conjugate heat; discrete adjoint by automatic differentiation; MMA; q continuation 0.01 → 10; β = 6; body-fitted 2D re-check agrees on the objective but thin channels are over-predicted; k and ω penalised in the solid; y+ ≈ 10 only; 3D about 10 h on 100 cores | Turbulent stage T7, after L17 A3 |
| Lazarov et al. 2018 (follow-up) | **Experiments**: additively manufactured natural-convection coolers (topology-optimised against pin-like and a commercial cooler), measured base temperature rise, 2 to 5 days per design on 1000 to 2500 cores | Only experimental data set found; geometry not published as files, data only in a table → weak open reference (section 7) |
| Alexandersen 2023 (educational) | Practical rules: α_max = μ/κ (scale the penalty as a porous friction so the solid/fluid velocity ratio is Re-independent); Da ≈ 10⁻⁶ to 10⁻⁸ needed for little leakage; continuation of q_α from an initial penalty that lets fluid explore the whole domain; random start when the symmetric start stalls; MMA objective scaling | Directly usable defaults (T1) |
| Navah et al. 2023 (follow-up) | Cooling-channel TO with a full V&V chain: adjoint checked by finite differences, **penalised vs body-fitted CHT on 4 meshes**, effect of penalty parameters on leakage and temperature, hyper-parameter study (filter radius, volume, weight of Δp) | Template for our verification ladder (section 7) |
| Alexandersen & Andreasen 2020 (review) | 186 papers: 77 % density, 17 % level set; level set gains accuracy only with X-FEM/CutFEM/body-fitted remeshing *[s]*; turbulent work RANS only, "frozen turbulence" gives inexact gradients; no standard benchmark | Confirms the choice in section 3 |
| Feppon, Allaire, Dapogny et al. 2020 (follow-up, not re-read) | Level set with body-fitted remeshing for thermal fluid-structure systems and 3D heat exchangers | Our analogue is level set + cut cells (section 3) |
| Papoutsis-Kiachagias, Giannakoglou et al. (follow-up, not re-read) | Continuous adjoint topology optimisation with porosity in a **finite-volume** code, turbulent (Spalart-Allmaras), industrial cases | Closest to our discretisation; read before T7 |

## 3. Density versus level set

| | Density (SIMP/RAMP/Brinkman) | Level set (with cut cells or remeshing) |
|---|---|---|
| Topology changes | free (holes appear and merge) | merging easy, **nucleating** holes needs topological derivatives |
| Gradient | smooth; exact discrete adjoint per cell | shape derivative on the interface; cut topology changes give piecewise-smooth gradients (our L13 plan, §7) |
| Interface accuracy | smeared over ~1 to 2 cells, leakage, wall heat flux and shear poor | sharp: with our cut cells (stage 2, CHT both ways) the wall is exact to second order |
| Fit to Foehncraft today | **exists** (`[immersed.topology]`, Brinkman sink in SIMPLEC and coupled, iso-surface to STL) | exists in parts: SDF and winding numbers (stage 0), cut cells (2 to 2f); missing the shape gradient (L17 A2) |
| Literature weight | 77 % of fluid TO papers | 17 % |

**Recommendation (confirms step 26 card 1, D211):** density method for the
topology search; then iso-surface → cut cells (or a body-fitted Gmsh mesh)
for the verification and, later, a sharp-interface **shape** refinement with
the L17 surface sensitivity. No second, level-set topology method. The level
set enters only as the signed distance that carries the shape stage. This is
the same chain Feppon et al. reach with remeshing; our cut cells replace the
remesher.

## 4. Brinkman penalisation versus our immersed boundary

| Question | Brinkman (stage 1) | Cut cells (stages 2 to 2f) |
|---|---|---|
| Use in TO | the design model: differentiable in γ per cell | the check and shape model: same STL that comes out of the search |
| Leakage | yes; Alexandersen 2023 needs Da 10⁻⁶ to 10⁻⁸; Haertel 2018 sees 12 to 17 % Re offset *[s]* | none |
| Heat transfer at the wall | interpolated k(γ) and, in pseudo-3D, h(γ); copper/air contrast about 15 000 makes it stiff (Haertel lowered k_s) | exact series conductance at the cut face (#359) |
| Our measured limits | coupled solver breaks down from rest above μ/K ≈ 10⁵ × viscous diagonal; SIMPLEC takes any K; advice K ≈ 0.01 h² (#270, #291) | tet results scheme-sensitive (gap from #329) |

So the paper's formulation fits stage 1 directly, and the right K is set by
the cell size rule we already measured (0.01 h²), which is in the
paper's Da range for 100 to 1000 cells across. What is **missing**: the
energy equation is refused with a penalised body (IMM102, Q9 of the L13 plan).
Lifting that inside the design region is stage T2.

One reuse worth noting: the pseudo-3D two-layer model (a second temperature
per cell, coupled by h(γ)(T_s − T_f)) is structurally the same as the
two-temperature porous model D271 (PM2: a matrix row per cell coupled to the
gas row, solved monolithically). The base plate can be that second row.

## 5. Adjoint needs

- The heat-sink objective (mean or p-norm maximum of a solid temperature) is
  **not** self-adjoint. Our existing search uses the Borrvall-Petersson
  self-adjoint dissipation gradient; it cannot be reused for temperature.
- One-way coupling (as in the paper and in Dilgen) makes the adjoint a
  two-step chain: first the transposed energy system (linear in T at a
  frozen u), then the flow adjoint with the source −(∂R_T/∂u)ᵀ λ_T. The
  energy transpose is within reach of D59 (transposable matrices); the flow
  adjoint is **L17 A1**.
- A "frozen flow" gradient (energy adjoint only) misses how the channels
  move the flow; the review calls frozen-turbulence gradients inexact. It is
  acceptable only as a test, never as the method.
- Therefore the heat-sink TO is the natural **first customer of L17**: A1
  (steady laminar) with γ as the first parameter field, then an **A4-lite**:
  one-way energy in one region with interpolated properties. The step 27 A4
  text already names "the heat sink study" as the demo. Proposed change: move
  A4-lite before A2 (geometry chain), because topology needs no mesh
  derivatives at all (fixed mesh, design per cell). This is the main place
  where the paper **changes** the adjoint plan's order.
- Verification: gradient vs central differences (exists for dissipation,
  `topology_gradient_matches_central_differences`) and, after A0b, complex
  step to round-off.

## 6. Filtering and projection

- Replace or complement the linear hat filter with the **Helmholtz PDE
  filter** (D384): one SPD solve per filter on the existing CG + aggregation
  AMG (the same path as the elliptic f of ζ-f, D136), works on polyhedra and
  across MPI ranks without neighbour searches, transpose is the same solve.
  Filter BCs as in the paper: fluid on inlets/outlets, zero flux elsewhere.
- **Projection** (D385): smoothed Heaviside with η and β; β continuation
  (e.g. 1 → 2 → 4 → 8 → 16) and RAMP/q continuation from a design file, not
  hard-coded.
- **Graphics benchmark (owner rule for geometry topics).** Each of these is a
  known graphics/image-processing algorithm and is benchmarked side by side
  on the duct bend and the heat-sink fields (volume change, Hausdorff
  distance to the fine-mesh iso-surface, smallest feature, smoothness, cost):
  - filter: hat convolution vs Helmholtz (= screened Poisson, Kazhdan &
    Hoppe 2013) vs implicit fairing (Desbrun et al. 1999) vs one heat-kernel
    step (Crane et al. 2013 heat method);
  - minimum length scale and robust erode/dilate = morphological opening and
    closing; done on a signed distance as ±r offsets (stage 0 SDF) vs the
    projection with η = 0.5 ± δ (Wang 2011, Sigmund 2007 morphology filters);
  - feature size: medial-axis estimate vs the |∇u| dip of the heat method
    (found in the layered-SDF prototype) vs the eroded-design test;
  - extraction: marching tetrahedra (have) vs dual contouring (used in the
    STL crossings) vs subgrid marching tetrahedra (Baktash, Gillespie &
    Crane 2025);
  - STL clean-up: Taubin λ|μ smoothing (1995, no shrinkage) vs Laplacian
    smoothing (shrinks), checked by volume and the cut-cell result.

## 7. Turbulence, buoyancy and validation

**Turbulence.** Density TO with RANS exists (Dilgen 2018 k-ω, Kontoleontos/
Papoutsis-Kiachagias with Spalart-Allmaras in finite volumes, Bayat, Li &
Alexandersen 2026 with an implicit wall function). The smeared wall breaks
wall functions; k and ω (or ν̃) must be penalised to their wall values in
the solid; meshes stay at y+ ≈ 10 or need low-Re models. Needs L17 A3. Plan:
laminar first; turbulent only after A3, SST/SA with Brinkman sinks, every
design re-checked on cut cells with our wall treatment (#357 exact first-cell
distance).

**Buoyancy.** Boussinesq exists (stage 7b1). Natural convection TO is two-way
coupled (adjoint of the full coupled system), and 3D designs are expensive
(Lazarov: days on 1000+ cores). Later stage, after forced convection works.

**Validation ladder (no other code's numbers):**

| Level | Case | Reference |
|---|---|---|
| exact | Helmholtz filter transpose and constant preservation; projection derivative; MMA on Svanberg's analytic test problems; adjoint gradient vs central differences / complex step | exact |
| manufactured | penalised energy equation with a smooth γ(x) and k(γ) (as `immersed_mms` for momentum) | MMS, order 2 |
| analytic | penalised **parallel-plate channel**, walls as Brinkman solid with heat flux: fully developed Nu = 8.235 (constant flux) and 7.54 (constant temperature) vs Da and cells per wall; straight **fin efficiency** tanh(mL)/mL for a penalised fin in a uniform h field | textbook analytic |
| consistency | Borrvall-Petersson bend (have) and double pipe; heat-sink optimum re-simulated on cut cells and on a body-fitted Gmsh mesh in Foehncraft: objective and Δp difference recorded as a limitation and used as the D207 correction | self-consistency, as Haertel 2018 and Navah 2023 do |
| experiment | baseline straight plate-fin heat sink in forced convection against an experimentally validated plate-fin model (e.g. Teertstra et al. 2000, to be read), then the optimised design compared with the baseline **in the same solver**. Lazarov 2018 measured data exist only as a table and the geometries are not published as files: usable only if the owner wants to model the pin-like reference from its paper dimensions | partial, open question |

There is **no open experimental data set for a topology-optimised forced
convection heat sink** that we found. Card 4 asks how strict to be.

## 8. MCP and agents-first fit

- One registered tool (D196) `topology.run` with a typed settings block
  (`[topology]`: design region, objective, constraints, interpolation,
  filter, projection, continuation schedule as a table, optimiser, budget);
  no interactive paths. The existing `[immersed.topology]` keys stay valid
  (migration, not a break).
- Structured output per design iteration: `topology.csv` plus a JSON record
  with objective, constraints, β, q, grey level, a **leakage index** (flow
  rate through cells with γ̃ < 0.5 over total), the smallest feature in cells,
  KKT residual; `topology.stl`; the re-simulation result and its difference.
- Limitations (D199) the agent reads before it trusts a design: grey level
  above a limit, leakage index above a limit, features thinner than 3 cells,
  Brinkman-vs-cut-cell difference above the uncertainty.
- The agent orchestrates, the optimiser optimises (step 26 §1): MMA runs
  inside the tool; the agent chooses Δp levels, continuation and budget and
  runs the **Δp sweep as a Pareto front** (the paper's Fig. 5 is exactly a
  temperature-vs-pressure-drop front). This is the first concrete use of the
  settings-search-with-Pareto-front idea from the meta-solver assessment.
- Hand-off D211: after the search the agent re-simulates on cut cells, and if
  the difference is larger than the remaining gain, it switches to shape
  refinement (after L17 A2) or reports.

## 9. Where this confirms or changes earlier decisions

| Earlier | Effect |
|---|---|
| Step 26 card 1 / L13 D226: Brinkman as topology pre-stage, cut cells as the sharp method | **Confirmed**; the literature (77 % density, level set only with body-fitted tools) agrees |
| D211 hand-off immersed → body-fitted | **Confirmed and sharpened**: re-simulation becomes mandatory after every topology result (Haertel 2018, Dilgen 2018, Navah 2023 all do it) |
| L13 stage 1 search: hat filter, OC update, self-adjoint dissipation only | **Extended**: Helmholtz filter, projection, MMA with general constraints, real adjoint |
| IMM102 refuses energy with a penalised body (L13 Q9) | **Change**: allow energy inside a topology design region (penalised CHT in one region) |
| L17 order A1 → A2 → A3 → A4 | **Proposed change**: A1 → A4-lite (one-way laminar energy) → A2 …, because topology needs no mesh derivatives |
| D207 multi-fidelity | **Confirmed**: 2D / pseudo-3D two-layer as cheap level, 3D penalised, cut-cell re-simulation as top level |
| Meta-solver assessment: Pareto settings search later | **First use case found**: Δp-vs-temperature front |
| Periodic CHT (#379) | Useful later: a periodic fin-pitch cell as the design domain (one channel of a heat sink with periodic sides) cuts the cost by the number of fins |

## 10. Proposed entries (become real after the cards and a requirements PR)

| Id | Entry |
|---|---|
| D384 | Helmholtz PDE density filter on the scalar CG + AMG path; filter BCs per boundary kind; transpose test |
| D385 | Three-field scheme: filter → smoothed Heaviside projection (η, β); continuation schedule as data |
| D386 | Own MMA and GCMMA (Svanberg 2002, 2007 notes), any number of constraints, deterministic dual solve |
| D387 | Penalised conjugate heat transfer in a topology design region: RAMP k(γ), ρc_p(γ), heat source in the solid phase; outside the region the normal CHT |
| D388 | Pseudo-3D two-layer heat-sink model on the D271 two-temperature rows |
| D389 | Topology objectives: mean and p-norm maximum solid temperature, Δp, dissipation, heat removed; fixed-Δp formulation |
| D390 | Mandatory re-simulation of each topology result on cut cells (and optionally a body-fitted mesh); difference as limitation and D207 correction |
| D391 | Topology diagnostics for agents: grey level, leakage index, smallest feature, KKT residual |
| L54 | Topology optimisation of thermofluid devices (density method; laminar forced convection first; buoyancy and turbulence later) |

## 11. Staged plan

Each stage is one or two PRs, starts only on the owner's go, and carries the
maintainer rules: changelog fragment, README "What works today", docs, a
gallery example with colourful field images, case files and a recipe.

| Stage | Content | Depends on | Size (agent) |
|---|---|---|---|
| T0 | Requirements PR: step 30 page from this assessment, D384 to D391, L54, the L17 order change | cards | docs only, about 15 min, CI separate |
| T1a | Helmholtz filter + projection + continuation schedule in the existing search; graphics benchmark of filters (section 6) on the bend | none | code about 45 min; runs a few minutes |
| T1b | MMA/GCMMA in Rust from the papers; analytic test problems; bend with a second constraint (inlet pressure, as Alexandersen 2023) | none | code about 60 min; runs minutes |
| T2 | Penalised CHT forward model in the design region (D387); MMS order; parallel-plate Nu and fin efficiency vs Da and cells; leakage measured | none | code about 60 min; runs about 1 h |
| T3 | L17 A1 (steady laminar adjoint, γ as first parameter) + A4-lite (one-way energy); gradient vs finite differences | A0b decision, L17 go | **not sized yet** (A0 measured the sweep cost, not the solve) |
| T4 | 2D heat-sink demo of the paper's type: fixed Δp, minimum mean plate temperature; pseudo-3D two-layer model (D388); Δp sweep as a Pareto front by the agent; STL → cut-cell and body-fitted re-simulation (D390) | T1, T2, T3 | code about 45 min; runs 1 to 2 h |
| T5 | 3D laminar forced-convection heat sink (periodic fin-pitch cell option), multi-rank and GPU | T4 | code about 60 min; runs **not sized yet** |
| T6 | Natural convection (Boussinesq, two-way adjoint) | T5, L17 coupled energy adjoint | not sized yet |
| T7 | Turbulent TO (SST/SA penalised to wall values), robust erode/dilate formulation, minimum size and overhang for additive manufacturing; then shape refinement on cut cells with the L17 surface sensitivity | L17 A2, A3 | not sized yet |

## 12. Open questions (cards, one at a time)

1. First target: 2D plus pseudo-3D laminar forced convection (the paper)
   first, or go straight to 3D? **Answered 2026-11-29: 2D plus pseudo-3D first.**
2. Adjoint route: topology heat sink as the first customer of L17 (A1 then
   A4-lite, before A2), a separate topology-only adjoint, or wait? **Answered 2026-11-29: first customer of L17.**
3. Optimiser: own MMA/GCMMA in Rust, a library (IPOPT, EPL licence, C++
   dependency), or keep optimality criteria? **Answered 2026-11-29: own MMA/GCMMA in Rust.**
4. Validation: accept analytic cases plus in-solver cut-cell/body-fitted
   re-simulation plus an experimentally validated straight-fin baseline,
   or require an experiment-backed optimised design? **Answered 2026-11-29: analytic cases + re-check on cut cells and body-fitted + experiment-backed straight-fin baseline.**

All four cards were answered as recommended (2026-11-29, 10:18 to 10:19 UTC). Next step: T0, the docs-only requirements PR, after the owner's go.

## 13. Sources

- J. H. K. Haertel, K. Engelbrecht, B. S. Lazarov, O. Sigmund, Topology
  optimization of thermal heat sinks, Proc. COMSOL Conference 2015 (the paper).
- J. H. K. Haertel et al., Topology optimization of a pseudo 3D thermofluid
  heat sink model, IJHMT 121 (2018) 1073-1088,
  https://backend.orbit.dtu.dk/ws/files/146463945/Haertel_et_al_2018.pdf
- S. B. Dilgen, C. B. Dilgen, D. R. Fuhrman, O. Sigmund, B. S. Lazarov,
  Density based topology optimization of turbulent flow heat transfer
  systems, SMO 57 (2018), https://core.ac.uk/download/157777579.pdf
- B. S. Lazarov et al., Experimental validation of additively manufactured
  optimized shapes for passive cooling, Applied Energy 226 (2018) 330-339,
  https://core.ac.uk/download/158595978.pdf
- J. Alexandersen, C. S. Andreasen, A review of topology optimisation for
  fluid-based problems, Fluids 5 (2020) 29, https://mdpi.com/2311-5521/5/1/29
- J. Alexandersen, A detailed introduction to density-based topology
  optimisation of fluid flow problems with implementation in MATLAB, SMO
  (2023), https://arxiv.org/abs/2207.13695 (methods only; no code taken)
- J. Alexandersen, O. Sigmund, N. Aage, Large scale three-dimensional
  topology optimisation of heat sinks cooled by natural convection, IJHMT
  (2016), https://arxiv.org/pdf/1508.04596
- F. Navah, M.-É. Lamarche-Gagnon, F. Ilinca, Thermofluid topology
  optimization for cooling channel design, https://arxiv.org/pdf/2302.04745
- F. Feppon, G. Allaire, C. Dapogny et al., Topology optimization of thermal
  fluid-structure systems using body-fitted meshes and parallel computing,
  JCP (2020), https://hal-univ-tlse3.archives-ouvertes.fr/hal-02518207 (not re-read)
- Continuous adjoint for turbulent shape and topology optimisation in a
  finite-volume code (Papoutsis-Kiachagias, Giannakoglou et al.),
  https://portal.mardi4nfdi.de/wiki/Publication:338791 (title level)
- Paper references [4], [11] to [17] as listed in section 2 (known, to be
  re-read at their stage).

---

## 14. Addendum (owner request, 2026-11-29 11:21 Vienna): constraining the design to geometric primitives

**The need.** Many real heat sinks are aluminium extrusions with straight
plate fins (or pins, or bars). A freeform density result cannot be made that
way. We need a way to keep the design inside a family of manufacturable
primitives during the search, or to turn a freeform result into one after it.

Literature named from memory (to be read before the stage starts, as the
other memory-only references): the extrusion and casting constraints of
density topology optimisation (Zhou, Fleury et al. 2002; Gersborg &
Andreasen 2011), Moving Morphable Components (Guo, Zhang & Zhong 2014),
the geometry projection method for bars and plates (Norato et al. 2015)
with size or "membership" variables that let a primitive vanish, and the
feature-mapping review of Wein, Dunning & Norato (2020). Graphics side
(benchmark rule): primitive detection by efficient RANSAC (Schnabel, Wahl &
Klein 2007), the Hough transform, and variational shape approximation
(Cohen-Steiner, Alliez & Desbrun 2004).

### 14.1 Three tools, which combine

| Tool | When | How | Gradient | Fits |
|---|---|---|---|---|
| **P1 Extrusion constraint** | during | one design variable per cell of a 2D cross-section and **constant along the extrusion axis**: γ(x, y, z) = γ₂D(x, y). Exact by construction, no penalty term; the filter and projection run on the cross-section | sum of 3D sensitivities along each column (exact chain rule) | any extruded profile, also branched fins; casting/draw direction as a later variant (monotone along an axis) |
| **P2 Primitive parametrisation (geometry projection)** | during | the design is a list of primitives (plate fin: position, thickness, height, length, angle; pin: centre, radius, height; base plate fixed). Each gives a smoothed signed distance (stage 0 SDF code), turned into density by the same projection, combined with a smooth max. The Brinkman/CHT pipeline does not change | chain rule: cell sensitivity (from the L17 adjoint) × ∂γ/∂parameters; MMA handles bounds such as minimum fin thickness, gap, maximum aspect ratio from the extrusion die | straight fins, pins, bars; fin **count** as a size variable that can go to zero, or an outer sweep over N by the agent |
| **P3 Primitive fitting after a freeform run** | after | fit planes, slabs and cylinders to the freeform iso-surface (RANSAC, Hough on the 2D cross-section, or VSA), snap to a parametric family, and hand the parameters to P2 as the start | none needed (geometry step) | turns "where should the fins be" (freeform) into "the best straight-fin sink near that" |

### 14.2 Recommended pipeline

1. Freeform density search with the **extrusion constraint** (P1) when the
   part is an extrusion: the cross-section is free, so the search still finds
   the number, pitch and branching of fins.
2. **Fit primitives** to the result (P3) when the profile must be straight
   plate fins (or pins).
3. **Parametric optimisation** of those primitives (P2) with the same
   adjoint and MMA: fin thickness, pitch, height, count.
4. Re-check on cut cells with the exact primitive SDF (sharp walls, D390),
   and compare with the freeform optimum: the difference is the "price of
   manufacturability", reported to the user and the agent.

P2 alone (skipping freeform) is fine when the family is already known; the
pipeline gives both the freeform bound and the manufacturable design.

### 14.3 Agents-first fit

- `[topology.extrusion] axis = "x"` and `[[topology.primitive]]` tables with
  kind, parameters, bounds; everything as data, one D196 tool call.
- Outputs: freeform objective, fitted primitive list (JSON), parametric
  optimum, price of manufacturability, and an STL plus a parameter file
  (fin count, thickness, pitch) a CAD tool or the extrusion supplier can use.
- The fin-count sweep is an agent study (D62) over integers, with the Δp
  Pareto front of section 8 per count.

### 14.4 Stages and sizes (fit into section 11)

| Stage | Content | Depends on | Size (agent) |
|---|---|---|---|
| T1c | P1 extrusion constraint (+ filter/projection on the cross-section); test: 3D extruded bend equals the 2D result per unit depth | T1a | code about 40 min; runs minutes |
| T4b | P2 primitives: plate fin and pin with smoothed SDF, smooth union, parameter bounds; gradient check vs finite differences | T1b, T3 (flow-only tests can use the existing dissipation gradient earlier) | code about 60 to 90 min, two PRs; runs about 1 h |
| T4c | P3 primitive fitting (RANSAC and Hough benchmark on 2D cross-sections) and the four-step pipeline on the 2D heat sink | T4, T4b | code about 45 min; runs about 1 h |

Proposed ids: D392 (extrusion constraint), D393 (primitive parametrisation
by geometry projection), D394 (primitive fitting and the price of
manufacturability). Checked free in `docs/` on 2026-11-29.

**Decided 2026-11-29 (owner card): full pipeline (P1 + P3 + P2 + re-check).**

---

## 15. Addendum (owner, 2026-11-29 18:00 Vienna): general, not heat-sink specific

Owner rule: the adjoint and the optimisation must be general; the heat sink
is one application among those the solver physics already handles. What
that changes in this plan:

| Part | General form (requirement) | Heat sink is then only |
|---|---|---|
| Adjoint (L17) | Stays the generic discrete adjoint of the converged residual R(q, x, p) of step 27 (D220 to D224), any equation set the residual holds. The reordering asked in card 2 is phrased generally: **field parameters before geometry** (A1, then the one-way coupled scalar/energy adjoint for *any* transported scalar or temperature, then A2 geometry). | the first demo case |
| Design variables | One interface for all kinds: per-cell fields (density γ, also porosity, heat source, permeability), boundary and property parameters (D104), primitive parameters (P2), shape (L17 A2, cut-cell surface). Each kind supplies its map to the residual and the chain rule back. | γ in one design box |
| Penalisation per equation | The density field acts on every equation present through declared interpolations: momentum sink, conductivity and capacity for energy, diffusivity for species and passive scalars, turbulence quantities to wall values (later), radiation absorption (later). No equation is special-cased for heat sinks. | momentum + energy |
| Objectives and constraints | A registry of differentiable functionals built from existing outputs: pressure drop / total-pressure loss, dissipation, forces and moments, mass-flow split, outlet uniformity, mixing index, mean / p-norm-max temperature, wall heat flux, species fractions, volume and length scales. Any number as objectives or constraints (MMA). | mean plate temperature at fixed Δp |
| Optimiser | MMA/GCMMA (card 3) as a generic library crate, also usable for size, shape, parameter and calibration problems (with D167/D205), not only topology. | one call site |
| Filters, projection, extrusion, primitives | Generic geometry tools on any mesh and region; the primitive library (plates, pins, bars, cylinders, boxes) also serves duct, manifold, mixer and valve designs. | straight fins |
| Validation | Each generic piece gets its own exact/analytic checks (adjoint vs finite differences per functional, MMA test problems, filter transpose). Application cases: Borrvall-Petersson bend and double pipe (flow), a flow-split manifold (constraints), a mixer/scalar case, then the heat sink. | one of several gallery cases |
| Agents (MCP) | One generic `optimise` tool (D196) with design kinds, functionals and the optimiser as data; `topology` is a preset of it. | a preset |

Consequences for the stages: T1a, T1b, T1c, T4b, T4c become generic pieces
with a flow-only first test (they need no energy); T2 becomes "penalised
scalars and energy" (any scalar); T3 is L17 A1 plus the one-way scalar
adjoint; T4 keeps the heat sink as the first thermal demo, with a flow-only
manifold or bend demo alongside. Proposed requirement entry: **D395 (generic
design-optimisation core: design kinds, functional registry, MMA crate,
`optimise` tool; topology and heat sinks are presets)**. The step 30 page of
T0 is titled for general design and topology optimisation, not heat sinks.
