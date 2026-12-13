# Step 38: LES with volume of fluid and with the Euler–Euler model (LM0 to LM7, D489 to D496)

Status: requirements and plan, 2026-12-13. **Proposed: the decisions below
are the recommendations of the [assessment](../assessments/les-multiphase.md)
and wait for the maintainer's cards, one at a time; each row says so until
it is answered.** No code before the maintainer's go; every stage needs its
own go. This page continues [step 37](step37-les-scale-resolving.md)
(D480 to D487) and the multiphase plan of L3 (D293, D352 to D356, D373 to
D376, D380 to D383, step 36). Method sources are the cited papers only
(D201); other codes are not named.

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
| D489 | Order | *Proposed (card 1 pending):* Euler–Euler LES first (LM1, runs on one rank, Deen et al. 2001 column), then multiphase on ranks (LM2), then LES with VOF (LM3); the dynamic procedure and one-equation subgrid energy for both (LM4), interface subgrid closures (LM5), hybrid RANS-LES with multiphase (LM6), LES of the morphology-adaptive hybrid after MP6 and MP8 (LM7). |
| D490 | LES-VOF formulation and level | *Proposed (card 2 pending):* the interface is resolved by the mesh and treated like a deformable wall for the turbulence: the subgrid stress ρ_f ν_sgs with the face density of the mixture, ν_sgs from the resolved velocity (σ default, every D481 model), an optional damping of ν_sgs towards the α = ½ surface (distance in filter widths), the interface subgrid terms (subgrid α transport, subgrid surface tension, viscous jump terms) neglected and named in the run record. Interface subgrid closures (α flux ∝ α(1−α) or scale-similar; subgrid surface tension by scale similarity with a surface-weighted filter, Hasslberger et al. 2020; surface-tension production in the subgrid energy, Saeedipour & Schneiderbauer 2019) come in LM5, judged first a-priori on Foehncraft's own fine VOF runs (D106 datasets). Geometric VOF (PLIC, height-function curvature, contact angles) and a dual-scale interface grid (Herrmann 2013) are separate later decisions. |
| D491 | Euler–Euler LES formulation | *Proposed (card 3 pending):* the subgrid model acts on the continuous phase (α_l ρ_l ν_sgs); the dispersed phases are laminar or take ν_sgs scaled by the Tchen response of MP5b; the bubble-induced part is an added subgrid viscosity (the existing Sato key) or off; the Burns turbulent dispersion and the Tchen response take a subgrid k estimated from the model (the resolved dispersion is explicit in the resolved fields); a field Δ/d of the filter width over the bubble diameter with a warning below 1.2 (Milelli 2002; Dhotre et al. 2013). The one-equation k_sgs with the Ma et al. (2017) sources rescaled to the subgrid part follows in LM4 (Niceno, Dhotre & Deen 2008). |
| D492 | Prerequisites | BDF2 and Crank–Nicolson for the two-fluid model with the explicit α sub-steps keeping the exact sum (LM1); gravity, VOF and the two-fluid model on ranks bitwise one rank, a VOF restart, periodic boundaries for VOF and the two-fluid model, convective outlets for the two-fluid model (LM2); `[vof]` with k-ω SST and k-ε with the interface damping of the ω or ε source (Egorov 2004) before hybrid RANS-LES of VOF (LM6). |
| D493 | Dynamic procedure and subgrid energy in multiphase flows | The Germano identity in Favre form; the averaging of the coefficient kept inside one phase (cells whose test-filter stencil crosses α = ½ masked) or along pathlines (Lagrangian); clipping reported. A transported k_sgs (the "later" one-equation model of step 37) with bubble sources (two-fluid) and a surface-tension production (VOF). LM4. |
| D494 | Hybrid RANS-LES with the two-fluid model | *Proposed (card 4 pending):* refuse `[turbulence.hybrid]` with `[two_fluid]` in the first build stage (LM0) until LM6 validates it: DDES, IDDES and shielded σ on the liquid's SST with the bubble sources switched between their RANS form and their subgrid form by the shielding. |
| D495 | Validation set | *Proposed (card 5 pending):* core set: Deen et al. (2001) square bubble column (Euler–Euler), turbulent Rayleigh–Taylor mixing growth α_b (Dimonte et al. 2004), dam break with an obstacle (Kleefsman et al. 2005), plunging jet (Deshpande et al. 2012). Extended set: Akbar et al. (2012) column, Becker et al. (1994) flat column plume period, breaking waves (Ting & Kirby 1994, 1996), hydraulic jump at Fr 2 (Mortazavi et al. 2016), Wang and Hosokawa pipes for LM6. Published numbers only; data files only with a licence that allows it. |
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
| LM1 | Euler–Euler LES basic (D491) with BDF2 and CN for the two-fluid model (D492) | 4 to 6 h | Deen column (1 to 2 h), plume spectra, laminar limit |
| LM2 | Multiphase on ranks, VOF restart and periodic boundaries, two-fluid periodic and convective outlets (D492) | 5 to 8 h | ranks bitwise, restart continues |
| LM3 | LES with VOF basic (D490), with the subgrid heat flux per phase | 3 to 5 h | Rayleigh–Taylor mixing (periodic), dam break with obstacle, plunging jet coarse |
| LM4 | Dynamic procedure and k_sgs for multiphase (D493) | 4 to 6 h | Deen column and RT mixing against LM1 and LM3 |
| LM5 | Interface subgrid closures (D490), a-priori tool on own fine runs | 5 to 8 h | a-priori correlations, then a-posteriori RT and decaying turbulence with a flat interface |
| LM6 | VOF with SST and k-ε, hybrid RANS-LES for VOF and two-fluid (D492, D494) | 5 to 8 h | Wang and Hosokawa pipes, open channel |
| LM7 | LES of the morphology-adaptive hybrid (D376) with the subgrid terms of Meller, Schlegel & Klein (2022) | not sized yet | rising bubble, phase inversion, plunging jet |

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
