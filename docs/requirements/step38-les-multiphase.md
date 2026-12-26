# Step 38: LES with volume of fluid and with the Euler–Euler model (LM0 to LM7, D489 to D496)

Status: requirements and plan, 2026-12-13. **All five cards answered by
the maintainer on 2026-12-13** (D489, D490, D491, D494, D495; two of them
not the recommendation: D490 and D491). No code before the maintainer's
go; every stage needs its own go. This page continues [step 37](step37-les-scale-resolving.md)
(D480 to D487) and the multiphase plan of L3 (D293, D352 to D356, D373 to
D376, D380 to D383, step 36). Method sources are the cited papers only
(D201); other codes are not named.

**LM3, LES with VOF, implemented 2026-12-24** on the maintainer's go of the
same day (#507): see [LM3 as built](#lm3-as-built). **LM5, comparison of its
closures in runs, implemented 2026-12-25** (#522): see
[LM5 as built](#lm5-as-built). LM0, LM1, LM4, LM6 and LM7 are open.

Contents

1. [What the code has today](#1-what-the-code-has-today)
2. [Decisions](#2-decisions)
3. [Stages](#3-stages)
4. [Validation cases](#4-validation-cases)
5. [Quality measures](#5-quality-measures)
6. [References](#6-references)

## 1. What the code has today

Checked on the integration branch `cbb5c70`, 2026-12-13:

- `[les]` refuses `[vof]` and `[two_fluid]` ("a multiphase model",
  `les.rs`, LES001); `rk3` and `rk3-imex` refuse them too (`rk.rs`, LES003).
- `[vof]` refuses **every turbulence model**, a restart and periodic
  boundaries (`vof.rs`, VOF002): VOF is laminar only. Its mass flux is the
  one that moved α (consistent mass and momentum transport); ρ and μ are
  arithmetic in α; surface tension by the balanced continuum force with the
  curvature of α smoothed twice; contact angle 90° only.
- `[two_fluid]` runs **BDF1 only** and refuses periodic boundaries and
  convective outlets (`twofluid.rs`, TWF002). Its turbulent dispersion
  (Burns et al. 2004) and the Tchen response of the dispersed phases
  (MP5b) take the RANS k and ν_t.
- `[two_fluid]` with SST and `[turbulence.hybrid]` (DDES, IDDES, shielded
  σ) is **not refused and has never been run or checked**.
- On ranks, gravity is refused (`ranks.rs`), so every VOF and two-fluid
  case runs on one rank.
- The LES of step 37 (σ, WALE, Vreman, AMD, Smagorinsky, the dynamic
  procedure, `kep` with the per-face blend, CN, BDF2, `rk3`, wall models,
  synthetic inflow, hybrids, statistics, ranks) is single-phase.

## 2. Decisions

| Id | Question | Decision |
|---|---|---|
| D489 | Order | Maintainer decision 2026-12-13 (card 1: "Euler–Euler LES first", the recommendation): Euler–Euler LES first (LM1, runs on one rank, Deen et al. 2001 column), then multiphase on ranks (LM2), then LES with VOF (LM3); the dynamic procedure and one-equation subgrid energy for both (LM4), interface subgrid closures (LM5), hybrid RANS-LES with multiphase (LM6), LES of the morphology-adaptive hybrid after MP6 and MP8 (LM7). |
| D490 | LES-VOF formulation and level | Maintainer decision 2026-12-13 (card 2: "Interface closures from the start"; **not the recommendation**, which was the basic level first): the interface is resolved by the mesh and treated like a deformable wall for the turbulence: the subgrid stress ρ_f ν_sgs with the face density of the mixture, ν_sgs from the resolved velocity (σ default, every D481 model), an optional damping of ν_sgs towards the α = ½ surface (distance in filter widths), the interface subgrid terms (subgrid α transport, subgrid surface tension, viscous jump terms) neglected and named in the run record. The interface subgrid closures are part of the first LES-VOF stage LM3 (α flux ∝ α(1−α) or scale-similar; subgrid surface tension by scale similarity with a surface-weighted filter, Hasslberger et al. 2020; surface-tension production in the subgrid energy, Saeedipour & Schneiderbauer 2019), built behind switches so that each can be switched off and compared; the stage begins with the a-priori tool on Foehncraft's own fine VOF runs (D106 datasets) that fixes the filter and the coefficients. The a-posteriori comparison of the closure variants follows in LM5. The literature has a-priori tests and few a-posteriori ones; the run record says which closures were on. Geometric VOF (PLIC, height-function curvature, contact angles) and a dual-scale interface grid (Herrmann 2013) are separate later decisions. |
| D491 | Euler–Euler LES formulation | Maintainer decision 2026-12-13 (card 3: "One-equation k_sgs from the start"; **not the recommendation**, which was the eddy viscosity first): the subgrid model acts on the continuous phase (α_l ρ_l ν_sgs); the dispersed phases are laminar or take ν_sgs scaled by the Tchen response of MP5b; a **transported one-equation subgrid kinetic energy k_sgs** on the liquid from the first stage, with the Ma et al. (2017) bubble sources rescaled to the subgrid part (Niceno, Dhotre & Deen 2008; Pfleger-type sources), the eddy viscosity ν_sgs = C_k Δ √k_sgs (σ and WALE stay as comparison runs); k_sgs feeds the Burns turbulent dispersion and the Tchen response (the resolved dispersion is explicit in the resolved fields); the added bubble viscosity (Sato key) is an option; a field Δ/d of the filter width over the bubble diameter with a warning below 1.2 (Milelli 2002; Dhotre et al. 2013). The same k_sgs equation serves LES with VOF (surface-tension production, D493). |
| D492 | Prerequisites | BDF2 and Crank–Nicolson for the two-fluid model with the explicit α sub-steps keeping the exact sum (LM1); gravity, VOF and the two-fluid model on ranks bitwise one rank, a VOF restart, periodic boundaries for VOF and the two-fluid model, convective outlets for the two-fluid model (LM2); `[vof]` with k-ω SST and k-ε with the interface damping of the ω or ε source (Egorov 2004) before hybrid RANS-LES of VOF (LM6). *2026-12-22:* the VOF restart and periodic boundaries for VOF are built (#470); gravity and VOF on ranks are bitwise one rank (#472), the two-fluid model on ranks stays open; VOF on deforming meshes (`[mesh_motion]`, not in the original list) is built (#479); VOF with k-ω SST, k-ε and realizable k-ε and the interface damping is built (#480); a static contact angle at walls (not in the original list) is built (#481), dynamic angles are open; VOF around bodies cut out of the mesh (not in the original list) is built (#482); passive scalars with a diffusivity per phase (not in the original list) are built (#483); VOF with `[[mrf]]` and with sliding meshes by imprinting (not in the original list) is built (#484), conformal stepping stays refused; a periodic pair driven by a mass flow stays refused |
| D493 | Dynamic procedure and subgrid energy in multiphase flows | The Germano identity in Favre form; the averaging of the coefficient kept inside one phase (cells whose test-filter stencil crosses α = ½ masked) or along pathlines (Lagrangian); clipping reported. The transported k_sgs (the "later" one-equation model of step 37, built in LM1 for the two-fluid model) with a surface-tension production for VOF (LM3); the Favre dynamic procedure for both in LM4. |
| D494 | Hybrid RANS-LES with the two-fluid model | Maintainer decision 2026-12-13 (card 4: "Refuse it now, validate in LM6", the recommendation): refuse `[turbulence.hybrid]` with `[two_fluid]` in the first build stage (LM0) until LM6 validates it: DDES, IDDES and shielded σ on the liquid's SST with the bubble sources switched between their RANS form and their subgrid form by the shielding. |
| D495 | Validation set | Maintainer decision 2026-12-13 (card 5: "Core set of four", the recommendation): core set: Deen et al. (2001) square bubble column (Euler–Euler), turbulent Rayleigh–Taylor mixing growth α_b (Dimonte et al. 2004), dam break with an obstacle (Kleefsman et al. 2005), plunging jet (Deshpande et al. 2012). Extended set (added per stage, not part of the first milestone): Akbar et al. (2012) column, Becker et al. (1994) flat column plume period, breaking waves (Ting & Kirby 1994, 1996), hydraulic jump at Fr 2 (Mortazavi et al. 2016), Wang and Hosokawa pipes for LM6. Published numbers only; data files only with a licence that allows it. |
| D496 | Numerics and reporting rules | `kep` with the per-face blend (D174, `wiggle`) acting on interface faces; the energy ledger gets the surface energy σA (VOF) and the drag work (two-fluid) as rows and reports the numerical dissipation in mixed cells apart; Δ/d (two-fluid) and the interface resolution (cells per bubble or drop diameter, VOF) are quality fields; pass bands are set after the first runs (as D485); the run record names every neglected subgrid term. |

## 3. Stages

Times are agent time (code and checks); runs are tracked cloud background
tasks of at most 2 h on coarse meshes (D485). Every stage adds a gallery
entry with one to three field images, case files, a recipe, the README
"What works today", current docs (D18) and a check script with one PASS
or FAIL line per step.

| Stage | Content | Code | Checks and runs |
|---|---|---|---|
| LM0 | Guard of D494 | minutes | one validation test |
| LM1 | Euler–Euler LES (D491) with the one-equation k_sgs and bubble sources, BDF2 and CN for the two-fluid model (D492) | 6 to 9 h | Deen column (1 to 2 h), plume spectra, laminar limit |
| LM2 | Multiphase on ranks, VOF restart and periodic boundaries, two-fluid periodic and convective outlets (D492) | 5 to 8 h | ranks bitwise, restart continues |
| LM3 | LES with VOF (D490): interface as deformable wall, k_sgs with surface-tension production, a-priori tool on own fine runs, subgrid α flux and subgrid surface tension closures behind switches, subgrid heat flux per phase | 8 to 12 h | a-priori correlations, Rayleigh–Taylor mixing (periodic), dam break with obstacle, plunging jet coarse |
| LM4 | Favre dynamic procedure for multiphase (D493) | 3 to 5 h | Deen column and RT mixing against LM1 and LM3 |
| LM5 | A-posteriori comparison of the closure variants of LM3 (switches on and off, coefficients) | 3 to 5 h | RT mixing and decaying turbulence with a flat interface, drop size distributions |
| LM6 | VOF with SST and k-ε, hybrid RANS-LES for VOF and two-fluid (D492, D494) | 5 to 8 h | Wang and Hosokawa pipes, open channel |
| LM7 | LES of the morphology-adaptive hybrid (D376) with the subgrid terms of Meller, Schlegel & Klein (2022) | not sized yet | rising bubble, phase inversion, plunging jet |

### LM3 as built

- `[les]` works with `[vof]`; every equation-free model and the new
  `model = "k-equation"` (C_k 0.094, C_ε 1.048), which also works with one
  fluid. `[les.interface]` holds the interface terms, each behind a switch
  and off by default: the subgrid flux of α (scale similarity or bimodal),
  the subgrid surface tension (scale similarity), the damping of ν_sgs and a
  cap on the central fraction at the interface. Keys on the
  [key page](../cases/flow-keys.md#les-interface).
- The a-priori tool is `foehn call post.apriori`. On the project's own fine
  Rayleigh–Taylor run the two models of the α flux correlate 0.6 to 0.97 with
  the exact term, a gradient diffusion 0.1 to 0.3, the subgrid surface
  tension 0.07 to 0.3 ([gallery 507](../gallery/les.md#les-vof)). So the last
  one is not recommended.
- D496: the ledger has the subgrid dissipation of the mixed cells apart, the
  surface energy is in `les_interface.csv`, `cells_per_drop_diameter` is a
  field, LIM012 names the terms that are left out.
- Refused (LES001): the dynamic procedure (LM4) and wall models with two
  fluids, the α flux with `[energy]` (it would have to carry the enthalpy).
  Without that flux the heat of the two fluids gets the subgrid flux
  ρ c_p ν_sgs/Pr_t of the mixture.

### LM5 as built

- `foehn call post.aposteriori` filters a fine run to the mesh of coarse ones
  and compares energy, subgrid energy, spectra, interface area, mixed volume,
  thickness of the layer and drops at every common time.
- 84 runs: 12 closure variants at mesh ratios 3, 4 and 6, six of them at 2, in
  Rayleigh–Taylor mixing (fine run 72 × 72 × 144 cells) and in turbulence that
  decays around two flat interfaces (72³ cells, new case
  `les_vof_decaying_turbulence.toml`).
- Results, [gallery 522](../gallery/les.md#les-vof-closures): in the turbulence the k
  equation keeps the resolved energy 11 to 21 % above the fine run (no model
  28 to 187 %), and no interface term adds to that. In the mixing a coarse mesh
  starts late; the flux of the volume fraction wins back a part of the layer,
  best with twice its constant, and feeds the k equation. The subgrid surface
  tension, the damping and the upwind cap at the interface do not help.
- The defaults of `[les.interface]` stay as they are (all off).
- Open: a subgrid model for the energy that goes into interface below the
  mesh; the comparison at the density ratio of air and water.

Later, without a size yet: geometric VOF with PLIC and height functions;
the dual-scale interface; learned subgrid interfacial area (only with
weights that carry a licence, D168); size groups (MP6) driven by ε_sgs.

## 4. Validation cases

See D495 and the [assessment](../assessments/les-multiphase.md#7-validation-data),
section 7. Interface subgrid terms are checked a-priori against
Foehncraft's own fine runs (decaying turbulence with a flat interface after
Trontin et al. 2010, phase inversion after Vincent et al. 2008).

## 5. Quality measures

Per run, in the run record and as fields: ν_sgs/ν per phase, Δ/d
(two-fluid), cells per bubble or drop diameter (VOF), the resolved share of
the turbulent kinetic energy in the continuous phase, the numerical against
the subgrid dissipation (ledger) with the mixed cells apart, the clipped
volume (VOF003) and the α sum error (two-fluid), and the confidence
interval of every statistic. An agent action returns one structured
verdict, as in step 37.

## 6. References

The [assessment](../assessments/les-multiphase.md#11-references) lists all
references and says which were read for it. Key ones: Deen, Solberg &
Hjertager, Chem. Eng. Sci. 56 (2001); Dhotre, Deen, Niceno, Khan & Joshi,
Int. J. Chem. Eng. 2013, 343276; Hasslberger, Ketterl & Klein, Flow Turb.
Combust. 105 (2020); Herrmann, Comput. Fluids 87 (2013); Ma, Ziegenhein,
Lucas, Krepper & Fröhlich, Int. J. Heat Fluid Flow 56 (2015); Meller,
Schlegel & Klein, Flow Turb. Combust. 108 (2022); Niceno, Dhotre & Deen,
Chem. Eng. Sci. 63 (2008); Saeedipour & Schneiderbauer, Int. J. Multiphase
Flow 121 (2019) and 144 (2021); Valle, Trias & Castro, J. Comput. Phys. 400
(2020).
