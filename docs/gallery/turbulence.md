# Turbulence models

Part of the [Example gallery](../gallery.md): the RANS turbulence models of stage 6 with their wall treatments (D129–D139), checked against measurements, DNS and correlations (the set-ups of the flat plate and the step follow the NASA Turbulence Modeling Resource, TMR; no result of another code is used as a reference, D201).

| # | Example | Stage | Feature |
|---|---|---|---|
| 68 | [k-ω SST on the TMR flat plate and in a channel](#sst) | 6 | `[turbulence] model = "k-omega-sst"`, `wall_treatment`, inlet turbulence values, `roughness`, derived field `turbulence-features` |
| 71 | [k-ε family with wall functions: flat plate, channel, Moody chart](#k-epsilon) | 6 | `model = "k-epsilon"`, `"realizable-k-epsilon"`, `wall_treatment = "scalable"`, `"standard"`, `"compound"`, `epsilon` at inlets, `roughness_constant` |
| 73 | [k-ε-ζ-f to the wall: channel and flat plate](#zeta-f) | 6 | `model = "k-epsilon-zeta-f"`, `wall_treatment = "compound"`, `"low-re"`, `zeta` at inlets and in `[initial]`, `[solver.elliptic]`, `solver.turbulence.preconditioner = "amg"` |
| 74 | [k-ε-ζ-f₀ at any y⁺: channel, flat plate, backward-facing step](#zeta-f0) | 6 | `model = "k-epsilon-zeta-f0"`, `wall_treatment = "compound-2023"`, `constants.n_zeta`, `a`, `mesh.generate.remove` |
| 88 | [Elliptic-blending k-ε: channel at three Re_τ, flat plate, backward-facing step](#elliptic-blending) | 6 | `model = "elliptic-blending-k-epsilon"`, `constants.c_epsilon4`, `zeta` as φ |
| 89 | [Backward-facing step against the experiment: six models, three meshes](#step-validation) | 6 | `[[output.wall_crossings]]` (`skip`, `kind`, `direction`, `width`), `verification.levels`, the TMR layout of the step, `examples/studies/backstep_validation.py` |
| 90 | [Impinging jet at H/D = 2: a pipe profile as the inlet, Nusselt number, the stagnation-point anomaly](#impinging-jet) | 6 | `profile = "table"` with `k`, `epsilon`/`omega`, `zeta` columns, `foehncraft.profiles`, wall probes with scalars, `production_limiter`, `examples/studies/impinging_jet.py` |
| 113 | [Curvature and rotation correction of SST: channel in spanwise rotation, backward-facing step](#curvature-correction) | 6 | `turbulence.curvature_correction`, `flow.frame_rotation`, constants `c_r1` … `c_r3`, derived field `curvature-correction` |
| 115 | [Quadratic constitutive relation of SST: secondary flow in a square duct](#qcr) | 6 | `turbulence.qcr`, constants `c_cr1`, `c_cr2` |
| 141 | [The sink of k near walls of the ζ-f models: grid convergence at the wall](#k-sink) | 6 | `turbulence.k_sink`, constants `c_epsilon1_zeta`, `c_epsilon1_power` |
| 184 | [Manufactured solutions of k-ε-ζ-f₀, the curvature correction and the QCR: orders and two findings](#mms-turbulence) | 6 | `cargo test turbulence::mms`, `Flow::explicit_stress_force`, `tools/plot/mms_turbulence.py` |
| 194 | [The QCR stress on tetrahedra and perturbed meshes: a consistent divergence](#qcr-consistency) | 6 | quadratic least-squares velocity gradient on flagged cells, skewness-corrected face stress, `MESH006` (D236) |
| 197 | [The curvature correction on tetrahedra and perturbed meshes: a consistent DS/Dt](#curvature-consistency) | 6 | quadratic least-squares fits of the velocity and of S_ij on flagged cells, `MESH005` (D236) |
| 140 | [Turbulence of the backflow at a pressure outlet: an outlet inside the recirculation](#outlet-backflow) | 6 | `k`, `omega`/`epsilon`, `turbulence_intensity`, `zeta` on `static-pressure-outlet` and `total-pressure-outlet` |

---

<a id="sst"></a>
## 68. k-ω SST on the TMR flat plate and in a channel

<img src="../figures/gallery/sst.svg" alt="Left: the skin friction along the TMR flat plate on 256 x 192 cells against White's correlation and the Coles–Fernholz fit at x = 0.97. Middle: the velocity at x = 0.97 and in the channel at Re_τ = 395 in wall units against Spalding's law. Right: C_f at x = 0.97 with the automatic wall treatment for first-cell y⁺ from 2 to 100 against our own finest-mesh result, with the ±2 % band" width="800" height="298">

**The model.** The k-ω SST model of Menter, Kuntz & Langtry (2003): the
blend F₁ between k-ω near walls and k-ε away from them, the eddy
viscosity ν_t = a₁k/max(a₁ω, S F₂) and the production limiter
P̃ = min(ν_t S², 10 β* k ω). k and ω are two transport equations of the
generic scalar path of stage 6a, solved after each pressure correction
with a point-implicit (Newton) linearisation of the destruction, so k and ω
stay positive without clipping in a converging run. Two wall treatments:

```toml
[turbulence]
model = "k-omega-sst"
wall_treatment = "low-re"   # or "automatic" (the default)
```

`low-re` integrates to the wall (y⁺ ≲ 1): k = 0 and ω = 60ν/(β₁ d₁²) on
the wall face, d₁ the height of the wall cell, as in the TMR's own codes.
`automatic` takes any first-cell y⁺: the wall shear stress and ω in the
first cell are blended between their viscous-sublayer and log-law values,
and above the sublayer the first cell takes the equilibrium production of
the constant-stress layer (6g, PR #112).

**The flat plate** (`tmr_plate_sst.toml`). The 2D zero-pressure-gradient
plate at Re = 5·10⁶ per metre with the free-stream values of the TMR set-up
(k = 2.25·10⁻⁷ U², ν_t/ν = 0.009), on the built-in mesher's copy
of the TMR grid family (point counts and stretching, not the TMR files; the set-up, not a result):
four meshes from 32 × 24 to 256 × 192 cells, first-cell y⁺ 0.09 on the
finest. The skin friction at x = 0.97 converges monotonically:

| Cells | C_f(0.97) | against the fit | C_D (one side) |
|---|---|---|---|
| 768 | 2.6937e-3 | | – |
| 3 072 | 2.6682e-3 | | 2.8259e-3 |
| 12 288 | 2.6868e-3 | | 2.8476e-3 |
| 49 152 | 2.7005e-3 | +1.45 % | 2.8605e-3 |
| extrapolated (Richardson, GCI 1.76 %) | 2.7385e-3 | | |

The reference is the Coles–Fernholz fit to measured zero-pressure-gradient
layers (C_f = 2[ln(Re_θ)/0.384 + 4.127]⁻², Nagib, Chauhan & Monkewitz
2007) at the Re_θ of the run (7 848), and White's correlation, which lies
6.1 % above the finest C_f at x = 0.97. The validation band is ±8 %
against both and holds. The verification band does not: the observed order
of the three finest meshes is 0.44 for C_f (GCI 1.76 %) and 0.75 for C_D
(GCI 0.83 %), where the specification asks for p ≥ 1.5 and GCI ≤ 1 %.
This is recorded as a finding: on the coarsest mesh the stretched grid
puts only a few cells into the laminar leading-edge region, and the
convergence is not yet in its asymptotic range. White's correlation lies
5 to 9 % above the computed C_f along the plate (−8.5 to −5.4 %), the
Coles–Fernholz fit −1.4 to +2.5 % from it, so the correlation, not the
code, sets the difference to White. u⁺ at x = 0.97
follows Spalding's law (κ = 0.41, B = 5.0) within 2.3 % for
1 ≤ y⁺ ≤ 300.

**The automatic treatment** on the second mesh with the wall grading
changed so that the first cell sits at y⁺ ≈ 2 to 100:

| First-cell y⁺ at x = 0.97 | 1.7 | 4.2 | 8.7 | 27 | 92 |
|---|---|---|---|---|---|
| C_f against our own finest-mesh value | −0.5 % | −2.3 % | −0.8 % | +0.7 % | −1.8 % |
| before 6g (PR #112) | +1.9 % | +15.2 % | +14.4 % | −0.7 % | −1.1 % |

The treatment now holds C_f within about 2 % from the sublayer to the
log layer. Its first version, with the quartic weight of Menter et al.
(2003) for ω and the log-layer production, gave a wall shear stress up to
16 % high in the buffer layer (3 ≲ y⁺ ≲ 20). Since PR #112 the near-wall
cell takes ω_P = (ω_vis^1.2 + ω_log^1.2)^{1/1.2} and the equilibrium
production of the constant-stress layer, with the weight tanh((y⁺/5)²).
The sweep with `examples/studies/sst_wall_sweep.py` over first-cell y⁺
0.24 to 85 stays within −2.6 to +1.2 % of our own finest-mesh result on this
mesh and the next finer one; n = 1.2 and y₀ = 5 were first fitted to the
value of another solver and, rechecked against our own result, stay. TURB001 warns only above y⁺ 300.

**The channel** (`channel_sst.toml`). Fully developed flow between two
walls at Re_τ = 395 on one periodic module (stage 6p) driven by the bulk
velocity of the DNS of Moser, Kim & Mansour (1999), 96 cells across,
first-cell y⁺ 0.28. The driving force gives u_τ and with it
Re_τ = 397.8 and U_b⁺ = 17.43: −0.7 % from the DNS (17.55) and +1.1 %
from Dean's correlation C_f = 0.073 Re_b^−¼ (17.24), inside the ±3 %
band. On three meshes (96, 192 and 384 cells across) U_b⁺ is 17.427, 17.381 and 17.346: the observed order is 0.40, the extrapolated value 17.237 (Dean: 17.24) and GCI_fine 0.78 %, outside the verification band of the specification (finding, as for the plate: the convergence is slow). The fourth mesh did not reach its tolerance in 30 000 iterations and is left out. The centreline velocity U_c⁺ = 19.64 lies about 2.4 % below the DNS
(about 20.1), inside ±4 %.

| Check | Result |
|---|---|
| Homogeneous decay of k and ω (periodic box, no walls) against the exact ODE solution | BDF2 time order of k 1.92 and 1.96, of ω 2.07 and 2.03 (band 1.8–2.2) |
| Restart in the middle of a steady SST run | bit-identical to the run without restart |
| 1 against 4 threads on the flat plate | bit-identical |
| Wall distance by the Poisson PDE on a plane wall | exact to round-off |
| Bad input (unknown model, constants, central convection in a steady run, k without ω) | refused with CASE002/CASE004/CASE005/TURB006 |
| Inlet turbulence values out of range, defaulted, or given at an outlet | BC029, TURB009, BC028 |

| | |
|---|---|
| Code | kernels `turb::sst` (closure, blending, production), `turb::wall` (low-re, automatic and Aupoix wall values), `turb::invariants` (the D166 features), `scalar` (the fractional first-cell fix); `foehncraft_flow::turbulence` (`Turbulence`, settings, health counts, `summary`), `turbulence::wall` (thickness, Poisson distance), `turbulence::inlet` (intensity, length scale, viscosity ratio), `derived` (`turbulence-features`) |
| Tests | `tests/turbulence.rs`, `turbulence/inlet.rs`, `turbulence/wall.rs`, kernel tests of `turb::sst` and `turb::wall` |
| Case files | `flow/tmr_plate_sst.toml`, `flow/channel_sst.toml` |
| Recipe | [68](../recipes/turbulence.md#sst) |

```
target/release/foehn flow examples/cases/flow/tmr_plate_sst.toml --out output/plate \
    --set 'verification.levels=[0, 1, 2, 3]'
target/release/foehn flow examples/cases/flow/channel_sst.toml --out output/channel
for r in "2 7983.6" "5 2859.1" "10 1298.9" "30 361.1" "100 83.3"; do set -- $r
  target/release/foehn flow examples/cases/flow/tmr_plate_sst.toml --out output/yp$1 \
      --set 'turbulence.wall_treatment="automatic"' --set "mesh.generate.grading.y.ratio=$2"
done
python3 -m tools.plot.sst_chart docs/figures/gallery/sst.svg output/plate output/channel \
    output/yp2 output/yp5 output/yp10 output/yp30 output/yp100
```

[↑ back to top](#turbulence-models)

---

<a id="k-epsilon"></a>
## 71. k-ε family with wall functions: flat plate, channel, Moody chart

<img src="../figures/gallery/keps.svg" alt="Left: C_f at x = 0.97 on the TMR flat plate with the standard k-ε model against the first-cell y⁺ from 1 to 100, scalable and compound wall treatments, with White's correlation and its ±5 % band. Right: the Darcy friction factor of rough pipes from Re 3·10⁴ to 10⁷ and k_s/D from 0 to 10⁻² against Colebrook's equation" width="800" height="319">

**The models.** The standard k-ε of Launder & Spalding (1974) and the
realizable k-ε of Shih et al. (1995), with its variable C_μ and the
destruction C₂ε²/(k + √(νε)), share one kernel. The standard model is
bounded by Durbin's realizability limit by default, which is inactive in
an equilibrium boundary layer and keeps the impulsive start of the
near-wall cells in check; the ε destruction is linearised in the Picard
form, which lets ε follow k when the free stream decays. Inlets take k
with ε or with ω (ε = C_μ k ω), and a run can start from an SST restart
file.

```toml
[turbulence]
model = "k-epsilon"            # or "realizable-k-epsilon"
wall_treatment = "scalable"    # "standard", "compound"
```

**The wall treatments.** All take the velocity scale u* = C_μ^¼ k^½ of
the first cell, so they need no iteration. `scalable` evaluates the log
law at max(y*, 11.06) and fixes ε and the production of the first cell
from it; `standard` falls back to the viscous sublayer below 11.06;
`compound` blends sublayer and log law with the function of Popovac &
Hanjalić. Rough walls shift the log law by ΔB of Cebeci & Bradshaw.

**The flat plate** (`tmr_plate_keps.toml`). The TMR plate of gallery 68
on 64 × 48 cells, its free-stream values held by the sustaining terms
(without them the free stream of the k-ε family decays before the plate).
With the wall grading changed so that the first cell sits at y⁺ 1 to 100
at x = 0.97, `scalable` gives C_f within −2.6 to −0.3 % of White's
correlation at every y⁺ (left). `compound` agrees from y⁺ 30
(−2.3 to −3.6 %) but overpredicts below, by 21 % at y⁺ 11 and 58 % at
y⁺ 1: the high-Re models have no damping in the buffer layer. This is a
finding, and TURB001 warns below y⁺ 30; walls resolved to y⁺ ≈ 1 are for
the ζ-f and EB models. The realizable model gives 3 to 7 % less friction
(finding).

**The channel** (`channel_keps.toml`). Re_τ = 395 on 12 uniform cells
(first-cell y⁺ 32): U_b⁺ = 18.31, +4.3 % from the DNS, inside the ±5 %
band of wall functions; +4.3 to +4.9 % for every y⁺ from 9 to 47.

**Rough pipes** (`pipe_rough_keps.toml`, `examples/studies/moody_study.py`).
A wedge pipe of one periodic module; the friction factor follows from the
driving force (right). Smooth pipes lie 2 to 5 % below Colebrook's
equation. Fully rough pipes lie 8 to 11 % above with the default
C_s = 0.5 and within 3 % with C_s = 0.4 (finding). In the transitional
range the Cebeci–Bradshaw shift follows Nikuradse's sand-grain dip and
lies below Colebrook's monotonic curve for commercial pipes.

| Check | Result |
|---|---|
| Plate, `scalable`, y⁺ 1 to 100: C_f(0.97) against White | −2.6 % to −0.3 % (band ±5 %) |
| Plate, `compound`, y⁺ 30 / 60 / 100 | −2.3 / −3.6 / −3.4 %; below y⁺ 30 up to +58 % (finding, TURB001) |
| Channel Re_τ 395, `scalable`, y⁺ 32: U_b⁺ | 18.31, +4.3 % (band ±5 %) |
| Realizable k-ε, plate and channel | 3 to 7 % low friction (finding) |
| Rough pipe Re 10⁶, k_s/D 10⁻³ | f 0.02081, +4.4 % from Colebrook |
| Moody study, 16 runs | smooth −5.0 to −1.7 %, fully rough +8 to +11 % (C_s 0.4: +1 to +3 %) |
| Homogeneous decay of k and ε, BDF2 | second order (asserted 1.8 to 2.2) |
| SST restart continued with k-ε; 1 against 4 threads | converted; bit-identical |
| Bad input (SST treatment with k-ε, realizable with a limiter, ω ambient, ω and ε at one inlet) | CASE005, BC029 |

| | |
|---|---|
| Code | kernels `turb::keps` (both closures, sources, Durbin bound), `turb::wall` (`keps_wall_face`, `roughness_shift`, `compound_gamma`), `entry` (`KepsCells`, the k-ε branch of `WallFaces`, the field update of `WallCells`); `foehncraft_flow::turbulence` (model and treatment keys, ω–ε conversion of inlets, initial values and restart files) |
| Tests | `tests/keps.rs`, kernel tests of `turb::keps` and `turb::wall`, `turbulence/inlet.rs` |
| Case files | `flow/tmr_plate_keps.toml`, `flow/channel_keps.toml`, `flow/pipe_rough_keps.toml`; study `examples/studies/moody_study.py` |
| Recipe | [71](../recipes/turbulence.md#k-epsilon) |

```
target/release/foehn flow examples/cases/flow/tmr_plate_keps.toml
target/release/foehn flow examples/cases/flow/channel_keps.toml
target/release/foehn flow examples/cases/flow/pipe_rough_keps.toml
python3 examples/studies/moody_study.py output/moody --jobs 4 --chart output/moody.svg
```

[↑ back to top](#turbulence-models)

---

<a id="zeta-f"></a>
## 73. k-ε-ζ-f to the wall: channel and flat plate

**The model.** The k-ε-ζ-f model of Hanjalić, Popovac & Hadžiabdić
(2004) adds ζ = v²/k, the wall-normal share of the turbulence, and the
elliptic relaxation f of its pressure-strain term to k and ε:
ν_t = C_μ ζ k T with C_μ = 0.22, the time scale
T = max[min(k/ε, 0.6/(√6 C_μ S ζ)), C_T (ν/ε)^½] and the length scale L
of the elliptic equation −∇·(L²∇f) + f = (C₁ − 1 + C₂′ P/ε)(2/3 − ζ)/T
bounded by realizability above and by the Kolmogorov scales below. ζ
falls to zero towards a wall by itself, so the model needs no damping
functions. One outer iteration solves k and ε, then f (CG with its own
multigrid hierarchy), then ζ with the new f. A solve may lower k, ε or ζ
by at most a factor 10 per iteration: an unconverged iterate that drops
ε to its floor would otherwise blow up T, L and P/ε in the source of f.

```toml
[turbulence]
model = "k-epsilon-zeta-f"
wall_treatment = "compound"    # or "low-re"
```

**The wall treatments.** `low-re` sets k = ζ = 0, ε_w = 2νk₁/d₁² and
f_w = −2νζ₁/d₁² on the wall faces and needs y⁺ ≲ 2 (TURB001).
`compound` (the default) takes k and ζ by zero gradient, which is exact
at the wall, fixes ε and P_k of the first cell and the wall value of f by
the blend of viscous sublayer and log law of Popovac & Hanjalić (2007),
and covers every y⁺.

**The channel** (`channel_zeta_f.toml`). Re_τ = 395 on 96 cells across
(first-cell y⁺ 0.27): U_b⁺ = 17.87, +1.8 % from the DNS of Moser, Kim &
Mansour with `compound`, +1.2 % with `low-re` (band ±3 %), in about 370
iterations of the coupled algorithm. The k⁺ peak and U⁺ up to y⁺ ≈ 25
follow the DNS.

**The flat plate** (`tmr_plate_zeta_f.toml`). The TMR plate on 64 × 48
cells at first-cell y⁺ 1: C_f(0.97) = 2.931·10⁻³, +2.0 % from White's
correlation, and +0.03 % / −0.4 % on 128 × 96 / 256 × 192 cells (GCI
0.15 %), every field converged. Since PR #141 (gallery 141) the sink of
k is max(k/T_K, 2νk/d²); with the published −ε the laminar part near
the leading edge had no positive steady k while T sat at its Kolmogorov
bound, the floor held k there (TURB002), and C_f came out at +5.1 %
with the k residual stalled at 7·10⁻⁶. A finding remains: from the
free stream of the TMR (ν_t/ν = 0.009) the model keeps the boundary
layer laminar over the whole plate, because the length scale of the
weak free stream exceeds the layer and f drives ζ to zero across it, so
the case starts from a turbulent field.

**The scalar multigrid.** The f equation is symmetric positive definite
and runs CG with the aggregation multigrid by default
(`[solver.elliptic]`). The transport equations take it with
`solver.turbulence.preconditioner = "amg"`: one hierarchy per equation,
built from the symmetric part ½(A + Aᵀ) of the convection matrix. All
hierarchies are rebuilt on the schedule of the pressure
(`solver.amg_rebuild`), which halved the run time of the channel
(56 s → 26 s) against a rebuild in every solve, and their matrices go
into the restart file, so a continued run is bit-identical.

| Check | Result |
|---|---|
| Channel Re_τ 395, y⁺ 0.27: U_b⁺, `compound` / `low-re` | 17.87 (+1.8 %) / 17.77 (+1.2 %) (band ±3 %) |
| Plate, `compound`, y⁺ 1: C_f(0.97) against White, 64 × 48 / 128 × 96 / 256 × 192 cells | +2.0 / +0.03 / −0.4 %, converged (band ±3 %; +5.1 % with the k floor before #141) |
| Plate from the TMR free-stream values | laminar, C_f = 3.0·10⁻⁴ (finding; turbulent start) |
| Homogeneous decay: k, ε (C_ε2 = 1.9) and the return of ζ to 2/3, BDF2 | second order (asserted 1.8 to 2.2) |
| Sustaining terms: k, ε held, ζ = 2/3 and f = 0 a fixed point | to 10⁻¹⁰ |
| Restart (multigrid of all four equations), 1 against 4 threads | bit-identical |
| k-ε restart continued with ζ-f | ζ = 2/3, f = 0 at the start |
| Bad input (wall functions of the k-ε family, a production limiter, ω ambient, ζ outside (0, 2]) | CASE005, CASE002, CASE004 |

| | |
|---|---|
| Code | kernels `turb::zeta_f` (scales, ν_t, source split, right-hand side of f), `turb::wall` (`zeta_f_wall_values`), `entry` (`ZetaFCells`, the ζ-f branches of `TurbFaces` and `WallFaces`, the relative bound of `Floor`); `foehncraft_fv` (hierarchy slots, `Csr::symmetric_part`, `setup_amg_with`); `foehncraft_flow::turbulence` (solve order, the elliptic solve, the multigrid schedule and its restart matrices) |
| Tests | `tests/zeta_f.rs`, kernel tests of `turb::zeta_f`, `amg_slots_keep_the_pressure_hierarchy` (fv `tests/stage3.rs`), `symmetric_part_of_a_convection_matrix` |
| Case files | `flow/channel_zeta_f.toml`, `flow/tmr_plate_zeta_f.toml` |
| Recipe | [73](../recipes/turbulence.md#zeta-f) |

```
target/release/foehn flow examples/cases/flow/channel_zeta_f.toml
target/release/foehn flow examples/cases/flow/tmr_plate_zeta_f.toml
```

[↑ back to top](#turbulence-models)

---

<a id="zeta-f0"></a>
## 74. k-ε-ζ-f₀ at any y⁺: channel, flat plate, backward-facing step

**The model.** Popovac (2023) solves f₀ = f + (N_ζ − 1)ζ/T in place of
the f of k-ε-ζ-f (gallery 73). With N_ζ = 2 its wall value is zero, so
the stiff wall value −2νζ/y² of f is gone, and with the compound wall
treatment of the same paper the model is meant to run on any near-wall
mesh. No code of the author is available, so Foehncraft takes its own
default, which keeps the constants of the paper (ν_t = (0.09/0.41) ζ k T)
and deviates where the validation asked for it (specification 3.3.1):
the sign of the (N_ζ − 1) term of the f₀ equation, which the paper
prints the other way round; ε/k in the (N_ζ − 1) terms; the k sink
max(k/T_K, 2νk/d²), which is ε at the wall and keeps k positive in
laminar regions (gallery 141); C_ε1 = 1.4(1 + 0.009/ζ) in place of the
printed 1.4(1 + 0.012/√ζ); and the realizability coefficient of T,
a = 0.6 √2 instead of 0.6.

```toml
[turbulence]
model = "k-epsilon-zeta-f0"
wall_treatment = "compound-2023"   # default; "compound", "low-re"
```

**The wall treatment.** `compound-2023` blends the viscous sublayer and
the log law in one profile, u⁺ = [y*^(−10/3) + u⁺_log^(−10/3)]^(−3/10)
with u* = C_μ^¼ k^½, and corrects the log law by ψ for the convection and
the pressure gradient next to the wall (non-equilibrium). ε and P_k of
the first cell follow from the slope of the blend; k and ζ have zero
flux through the wall and f₀,w = 0.

**The channel** (`channel_zeta_f0.toml`, Re_τ = 395). U_b⁺ = 17.34, −1.2 %
from the DNS at first-cell y⁺ 1 (band ±3 %), and 17.54, 17.58, 17.58 on
two, four and eight times the cells across (+0.2 %, mesh-converged). The
same channel at y⁺ 10 and 30: −3.4 and −1.2 %; ζ-f with its 2007
treatment gives −7.1 and +4.8 %. Every run converges.

**The flat plate** (`tmr_plate_zeta_f0.toml`). The run starts from the
free stream of the TMR (ν_t/ν = 0.009), and the boundary layer turns
turbulent on its own, which ζ-f does not do. C_f(0.97) = 2.926·10⁻³,
+1.8 % from White's correlation, and
+0.2 / −0.2 % on the two finer meshes; at y⁺ 10 and 30 −0.3 and −2.7 %.
Every field converges to 10⁻⁷ without a positivity floor, at all three
y⁺.

**The backward-facing step** (`backstep_zeta_f0.toml`). Driver &
Seegmiller (1985), Re_H = 36 000, the step cut out of the box by the
built-in mesher (`mesh.generate.remove`), the wall from x = −85 H so
that the boundary layer is about 1.5 H thick at x = −4 H. The
reattachment length x_r/H is 6.44, +3 % from the experiment's 6.26
(band ±10 %; 6.50 on 32 800 cells). With a = 0.6 the realizability bound of T is active in the
separated shear layer, halves ν_t there and the bubble grows to 7.4 H;
ζ-f of 2004 has the same bound and gives 7.82 (+25 %), and 6.80 with `constants = { a = 0.849 }`.

**Three models on the same step** (`examples/studies/backstep/`, the
fine mesh of 32 800 cells, 3 000 iterations). k-ε with scalable wall
functions reattaches at 5.36 H (−14 %), k-ε-ζ-f₀ at 6.35 H (+1.5 %; 6.50
H since PR #141, the figures are those of 6d2) and k-ω SST at 6.80 H
(+9 %). The streamwise velocity with streamlines, the
line U = 0 in white, the computed reattachment point in red and the
experiment's in black:

<img src="../figures/gallery/backstep_velocity.png" alt="The streamwise velocity U/U_ref behind the backward-facing step from x/H = −3 to 14 with streamlines, one panel per model: k-ε with scalable wall functions (x_r/H = 5.36), k-ε-ζ-f₀ (6.35) and k-ω SST (6.80). The white line is U = 0, the red dot the computed reattachment point, the black dot the experiment's 6.26" width="800" height="576">

The turbulent kinetic energy on one scale, with the line U = 0 in
cyan. k-ε and ζ-f₀ reach the same peak, k/U_ref² = 0.039, k-ε at
x = 4.4 H and ζ-f₀ further downstream at 5.5 H; SST stays lower in the
shear layer (0.030), mixes less and has the longest bubble:

<img src="../figures/gallery/backstep_k.png" alt="The turbulent kinetic energy k/U_ref² behind the backward-facing step, one panel per model on the same colour scale from 0 to 0.039: k-ε with scalable wall functions, k-ε-ζ-f₀ and k-ω SST, with the line U = 0 in cyan and the reattachment points" width="800" height="576">

| Check | Result |
|---|---|
| Channel Re_τ 395, U_b⁺ at first-cell y⁺ 1 / 10 / 30 | −1.2 / −3.4 / −1.2 % (band ±3 % at y⁺ 1); +0.2 % mesh-converged (GCI 0.02 %) |
| Plate C_f(0.97) from White at y⁺ 1 / 10 / 30 | +1.8 / −0.3 / −2.7 %, all converged without a floor (band ±3 %); GCI 0.20 % |
| Plate from the TMR free stream | turbulent on its own, the same C_f |
| Step x_r/H, 8 200 / 32 800 cells | 6.44 (+3 %) / 6.50 (+3.8 %): within 1 % (band ±10 %) |
| Step x_r/H with a = 0.6 / ζ-f | 7.44 / 7.82 (6.80 with a = 0.849) |
| Step x_r/H, 32 800 cells: k-ε scalable / ζ-f₀ / SST | 5.36 (−14 %) / 6.35 (+1.5 %) / 6.80 (+9 %); SST 6.81 on 8 200 cells |
| Step iterations to x_r within 1 %, 8 200 / 32 800 cells (relaxation 0.5, then 0.8 from iteration 100) | k-ε 600 / 1 500, ζ-f₀ 550 / 1 750, SST 600 / 1 750 |
| 1 against 4 threads (plate, 20 480 cells) | bit-identical |
| Bad input (wall functions of the k-ε family, `compound-2023` with k-ε, `n_zeta` with ζ-f) | CASE005, CASE005, CASE002 |

| | |
|---|---|
| Code | kernels `turb::zeta_f` (`FORM_F0`, `ZetaFConstants::popovac_2023`), `turb::wall` (`compound_2023`, `COMPOUND_2023`), `entry` (C_U of `WallFaces`); `foehncraft_flow::turbulence` (model and treatment, the non-equilibrium inputs); `foehncraft_mesh::generate` (`RemoveBox`) |
| Tests | `tests/zeta_f0.rs`, kernel tests of `turb::zeta_f` and `turb::wall`, `removed_box_builds_a_step` |
| Case files | `flow/channel_zeta_f0.toml`, `flow/tmr_plate_zeta_f0.toml`, `flow/backstep_zeta_f0.toml`; the model comparison `examples/studies/backstep/{keps,zf0,sst}.toml` |
| Figures | `tools/plot/backstep_paraview.py` (ParaView), `tools/plot/backstep_chart.py` (matplotlib) |
| Recipe | [74](../recipes/turbulence.md#zeta-f0) |

```
target/release/foehn flow examples/cases/flow/channel_zeta_f0.toml
target/release/foehn flow examples/cases/flow/tmr_plate_zeta_f0.toml
target/release/foehn flow examples/cases/flow/backstep_zeta_f0.toml
```

The model comparison and its two figures (recipe 74):

```
target/release/foehn flow examples/studies/backstep/keps.toml --out output/backstep_keps
target/release/foehn flow examples/studies/backstep/zf0.toml --out output/backstep_zeta_f0
target/release/foehn flow examples/studies/backstep/sst.toml --out output/backstep_sst
pvpython tools/plot/backstep_paraview.py docs/figures/gallery/backstep \
    "k-ε (scalable)=output/backstep_keps" "k-ε-ζ-f₀=output/backstep_zeta_f0" "k-ω SST=output/backstep_sst"
```

[↑ back to top](#turbulence-models)

<a id="elliptic-blending"></a>
## 88. Elliptic-blending k-ε: channel at three Re_τ, flat plate, backward-facing step

**The model.** Billard & Laurence (2012), the BL-v²/k model: k, ε,
φ = v²/k and the blending parameter α, which solves α − L²∇²α = 1 with
α = 0 at walls and tends to 1 away from them. α³ blends the near-wall
and the homogeneous source of the φ equation, (1 − α³) f_w + α³ f_h, and
switches on two terms of the paper: the E term in the k equation, from
the second derivatives of the velocity near walls, and the variable
C*_ε2 = C_ε2 + α³(C_ε4 − C_ε2) tanh(|∇·(ν_t/σ_k ∇k)/ε|^{3/2}), which
lowers C_ε2 where the turbulent transport of k is large against ε. The
equations, the wall values (k = φ = α = 0, ε_w = νk/y²) and every
constant are those of the paper's Appendix A; the model runs on the
fields, solvers and wall treatments of k-ε-ζ-f (gallery 73), with φ in
the place of ζ and α in the place of f.

```toml
[turbulence]
model = "elliptic-blending-k-epsilon"
wall_treatment = "compound"   # default; "low-re"
```

**The channel** (`channel_eb.toml`). At the fixed mass flow of each DNS,
the driving force F is C_f over the C_f of the DNS (Moser, Kim & Mansour
1999). The DNS is the acceptance target:

| Re_τ | Cells, first-cell y⁺ | C_f / C_f,DNS | U_b⁺ |
|---|---|---|---|
| 180 | 96, 0.13 | 97.8 % | +1.1 % |
| 395 | 96 / 192, 0.28 / 0.14 | 99.0 % / 98.8 % | +0.5 % / +0.6 % |
| 590 | 128, 0.25 | 99.1 % | +0.5 % |

At Re_τ 180 the start of the case (I = 0.05, ν_t/ν = 100) lets the
channel turn laminar; I = 0.15 and ν_t/ν = 20 keep it turbulent.

**The flat plate** (`tmr_plate_eb.toml`). C_f(0.97) = 2.889·10⁻³,
+0.5 % from White's correlation, from the turbulent start of the ζ-f
plate. From the TMR free stream the layer turns turbulent on its own at
x ≈ 0.25 (ζ-f stays laminar) and C_f(0.97) is +2.5 %.

**The backward-facing step** (`backstep_eb.toml`, the case of gallery 74
with the model changed). x_r/H = 7.59, +21 % from the experiment's 6.26:
outside the band of ±10 %, close to ζ-f of 2004 (7.82). The variable
C*_ε2 makes the bubble long; with `constants = { c_epsilon4 = 1.83 }`
(C*_ε2 = C_ε2) x_r/H = 6.24, but the plate is then +4.9 % from White
and the channel C_f at Re_τ 395 101 % of the DNS.

| Check | Result |
|---|---|
| Channel C_f / C_f,DNS at Re_τ 180 / 395 / 590 (paper 100 / 98 / 100 %) | 97.8 / 99.0 / 99.1 % (band ±3 % on U_b⁺) |
| Plate C_f(0.97) from White: turbulent start / TMR free stream / C*_ε2 constant | +0.5 / +2.5 / +4.9 % (band ±3 %) |
| Step x_r/H, 8 200 cells, SIMPLEC / C*_ε2 constant | 7.59 (+21 %, finding) / 6.24 (−0.3 %) |
| Step x_r/H on 32 800 cells, SIMPLEC (converged) / coupled (not converged) | 7.68 (+23 %, 1.2 % from the coarse mesh) / 7.84 |
| Homogeneous decay: k, ε (C_ε2 = 1.83) and the return of φ to 2/3, BDF2 | second order (asserted 1.8 to 2.2) |
| k-ε restart continued with the elliptic blending; 1 against 4 threads | φ = 2/3, α = 1 at the start; bit-identical |
| Bad input (`compound-2023`, wall functions, a production limiter, `sigma_zeta`) | CASE005, CASE005, CASE002 |

| | |
|---|---|
| Code | kernels `turb::eb` (`eb_cell`, `eb_scales`), `turb::zeta_f` (`FORM_EB`, `ZetaFConstants::billard_laurence_2012`), `entry` (`squares_add`, `scale_vector`); `foehncraft_flow::turbulence` (the inputs of the E term and of C*_ε2) |
| Tests | `tests/eb.rs`, kernel tests of `turb::eb` |
| Case files | `flow/channel_eb.toml`, `flow/tmr_plate_eb.toml`, `flow/backstep_eb.toml` |
| Recipe | [88](../recipes/turbulence.md#elliptic-blending) |

```
target/release/foehn flow examples/cases/flow/channel_eb.toml
target/release/foehn flow examples/cases/flow/tmr_plate_eb.toml
target/release/foehn flow examples/cases/flow/backstep_eb.toml
```

[↑ back to top](#turbulence-models)

<a id="step-validation"></a>
## 89. Backward-facing step against the experiment: six models, three meshes

**The case** (`backstep_validation.toml`). The step of Driver &
Seegmiller (1985), Re_H = 36 000, in the layout of NASA's Turbulence
Modeling Resource (TMR): walls from x = −110 H, outlet at 50 H, and a
no-slip top wall at 9 H like the experiment's channel (expansion ratio
1.125). The step cases of gallery 74 and 88 have a slip top and walls
from −85 H; with the top wall the C_p of ζ-f₀ comes from an RMS
difference of 0.033 to 0.018 against the experiment, and x_r moves by
less than 1 %. The built-in mesher cuts the step out of the box: 11 040
cells, and `verification.levels = [0, 1, 2]` halves every interval once
and twice (44 160 and 176 640 cells).

**The reattachment length as a result.** A new output,
`[[output.wall_crossings]]`, finds the first point along a direction
where the wall shear changes sign: reattachment (from negative to
positive, the default) or separation. Its position is in the log and the
report, and in a level sweep it is a monitored quantity of the
discretisation uncertainty (D67), so x_r/H gets its observed order and
GCI without a script. `skip` starts the search 2 H behind the step: on
the finer meshes the corner vortices change the sign of the shear up to
x ≈ 1.5 H (SST on the finest mesh: negative to 0.14 H, positive to
1.44 H, then the main bubble), and their crossing would come first:

```toml
[output]
wall_crossings = [ { name = "xr", boundary = "ymin", from = [0.0, 0.0, 0.05], skip = 2.0 } ]
```

**Six models** (`examples/studies/backstep_validation.py`). k-ω SST,
k-ε and realizable k-ε with scalable wall functions and k-ε-ζ-f₀ run with
the coupled algorithm; k-ε-ζ-f and the elliptic-blending k-ε need
SIMPLEC (the coupled algorithm does not converge them). x_r/H on the
three meshes, the rest on the finest mesh against the experiment (ζ-f
and EB on the middle mesh), C_p shifted to zero at x/H = 37.5 and both
coefficients on the experiment's reference speed (u at x/H = −4,
y/H = 5):

| Model | x_r/H on 11 040 / 44 160 / 176 640 cells | From 6.26 | GCI_fine | C_p RMS | C_f RMS ×10³ |
|---|---|---|---|---|---|
| k-ω SST (`automatic`) | 6.793, 6.747, 6.747 | +7.8 % | < 0.01 %, oscillatory | 0.023 | 0.375 |
| k-ε (`scalable`) | 5.237, 5.321, 5.372 | −14.2 % (+0.5 % from the published k-ε) | 1.94 %, p 0.69 | 0.018 | 0.373 |
| realizable k-ε (`scalable`) | 6.274, 6.337, 6.407 | +2.4 % | – (steps grow) | 0.026 | 0.153 |
| k-ε-ζ-f₀ (`compound-2023`) | 6.329, 6.297, 6.296 | +0.6 % | < 0.01 %, p 4.8 | 0.017 | 0.463 |
| k-ε-ζ-f (`compound`, SIMPLEC) | 7.686, 7.741, – | +23.7 % | – | 0.037 | 0.593 |
| elliptic-blending k-ε (`compound`, SIMPLEC) | 7.446, 7.556, – | +20.7 % | – | 0.034 | 0.410 |

The bands of the specification (9.5): x_r/H within ±10 % of the
experiment for SST, ζ-f (both forms) and EB with GCI_fine ≤ 2 %, the
standard k-ε within ±5 % of a published k-ε result (5.22 and 5.47 from
two solvers, Mizukami, Georgiadis & Cannon 1993), and the C_p RMS
≤ 0.02 for SST, ζ-f and EB. ζ-f₀ is closest to the experiment, 6.296
(+0.6 %), with the lowest C_p RMS (0.017); its two finer meshes agree
to 0.02 %. SST is inside the x_r band and just outside the C_p band;
its sweep is oscillatory (the two finer meshes agree to 0.008 %). k-ε
meets its band. ζ-f and EB reattach 21 to 24 % late, as on the step of
gallery 74 and 88, and miss both bands; they need
SIMPLEC, and their finest mesh (an estimated 30 000 iterations) follows
in the next 6g PR. The k-ε models run their wall functions at first-cell
y⁺ 1.5 to 0.3, below the y⁺ ≥ 30 they are claimed for; their order of
0.69 and the growing steps of realizable k-ε may come from that.

C_p and C_f along the lower wall against the experiment (ζ-f and EB on
the middle mesh):

<img src="../figures/gallery/backstep_validation_wall.svg" alt="C_p and C_f along the lower wall behind the step for the six models against Driver &amp; Seegmiller (1985): C_p from x/H = −6 to 36, C_f × 10³ with the zero line" width="800" height="236">

The velocity and the turbulent shear stress at the four stations of the
experiment; the models' −u'v' is ν_t ∂u/∂y:

<img src="../figures/gallery/backstep_validation_profiles.svg" alt="The velocity u/U_ref and the turbulent shear stress −1000 u'v'/U_ref² at x/H = 1, 4, 6 and 10 for the six models against the experiment" width="800" height="459">

| Check | Result |
|---|---|
| Step x_r/H, SST: three meshes, finest against 6.26 | 6.793, 6.747, 6.747; +7.8 % (band ±10 %); oscillatory, GCI < 0.01 % |
| Step x_r/H, k-ε: finest against the published 5.345 | 5.372, +0.5 % (band ±5 %); GCI 1.94 % (band 2 %), p 0.69 |
| Step x_r/H, realizable k-ε | 6.407, +2.4 %; steps 0.063, 0.070: no GCI (finding) |
| Step x_r/H, ζ-f₀ | 6.329, 6.297, 6.296; +0.6 % (band ±10 %); GCI < 0.01 %, p 4.8 |
| Step x_r/H, ζ-f / EB, two meshes, SIMPLEC | 7.741 (+23.7 %) / 7.556 (+20.7 %): outside ±10 % (finding) |
| C_p RMS on the lower wall (band 0.02 for SST, ζ-f, EB) | SST 0.023, k-ε 0.018, realizable 0.026, ζ-f₀ 0.017, ζ-f 0.037, EB 0.034 |
| Slip top (gallery 74) against the no-slip top wall, ζ-f₀, coarse mesh | C_p RMS 0.033 against 0.018, x_r within 1 % |
| Wall crossing against the sign change of the wall file (laminar step), upstream, `width`, `skip` | 10⁻¹² |
| A level sweep of the laminar step | GCI of x_r < 5 % |
| Bad input (a zero direction, `width = 0`, `skip < 0`, an unknown kind) | CASE004, CASE004, CASE004, the parse error |

| | |
|---|---|
| Code | `foehncraft_flow::case` (`WallCrossing`, `wall_crossings`), `uncertainty::quantities` (`wall_crossings.<name>.position`), `logblocks::flow_category` |
| Tests | `tests/wall_crossing.rs` |
| Case files | `flow/backstep_validation.toml`; the study `examples/studies/backstep_validation.py` with the TMR data in `examples/studies/backstep/data` (CC0) |
| Recipe | [89](../recipes/turbulence.md#step-validation) |

```
target/release/foehn flow examples/cases/flow/backstep_validation.toml
python3 examples/studies/backstep_validation.py output/backstep_validation --jobs 4 --chart docs/figures/gallery
```

[↑ back to top](#turbulence-models)

<a id="impinging-jet"></a>
## 90. Impinging jet at H/D = 2: a pipe profile as the inlet, Nusselt number, the stagnation-point anomaly

**The case** (`impinging_jet.toml`). A round jet leaves a long pipe of
diameter D and hits a heated plate two diameters away, Re = U D/ν =
23 750, the heat-transfer experiments of Baughn & Shimizu (1989) and
Baughn et al. (1991). Axisymmetric on a 0.5° wedge about the jet axis
(x): the plate is x = 0, the pipe exit the plane x = 2 D for r < D/2,
the rest of that plane lets ambient fluid in at the total pressure 0,
and the wall jet leaves at r = 6 D. 10 400 cells, the first cell at the
plate 5·10⁻⁴ D (y⁺ below 1), clustered at the pipe lip. k-ε-ζ-f₀ with
the coupled algorithm converges in 873 iterations (about a minute on
four cores).

**The developed pipe flow as the inlet.** The jet's turbulence comes
from the pipe, so the inlet carries the velocity, k, ε and ζ of a
developed pipe flow: a periodic wedge pipe at the same Re
(`jet_pipe_profile.toml`, Darcy f 0.0253 against 0.0255 of Blasius)
samples the radius, and `python3 -m foehncraft.profiles` writes the line
as a table with one row per cell and a wall row. The table's header now
names its columns, and the turbulence columns set the inlet face by
face:

```toml
[boundary.xmax]
type = "velocity-inlet"
profile = "table"
table = "impinging_jet_profile.csv"   # r, u_n, k, epsilon, zeta
table_coordinate = "radius"
table_direction = [1.0, 0.0, 0.0]
```

**The Nusselt number.** A passive temperature θ (Pr = 0.71) with a
uniform flux q through the plate and θ = 0 at both inlets gives
Nu(r) = q D/(Γ θ_w(r)), Γ = ν/Pr, from the wall file. A wall probe now
also reports the wall value and flux of each scalar, so the probe `stag`
at the axis gives Nu₀ and `r01` the Nu at r/D = 0.1, each with its GCI
in a level sweep:

```toml
[output]
wall_csv = true
wall_probes = [
  { name = "stag", boundary = "xmin", point = [0.0, 0.0, 0.0] },
  { name = "r01", boundary = "xmin", point = [0.0, 0.1, 0.0] },
]
```

**Six models on three meshes** (`examples/studies/impinging_jet.py`).
Each model runs its own pipe and then the jet with `verification.levels`
0, 1, 2 (2 600, 10 400 and 41 600 cells); ζ-f and EB with SIMPLEC, the
others coupled. Nu₀ is the probe `stag` at the axis, with the probe
`r01` at r/D = 0.1 next to it:

| Model | Nu₀ (axis) on 2 600 / 10 400 / 41 600 cells | Nu at r/D = 0.1 | GCI_fine at r/D = 0.1 | secondary maximum, r/D: Nu |
|---|---|---|---|---|
| k-ε-ζ-f₀ (`compound-2023`) | 166.1, 156.9, 151.6 | 164.2, 156.1, 151.7 | 5.3 %, p 0.74 | 1.95: 128.7 |
| k-ε-ζ-f (`compound`, SIMPLEC) | 178.6, 174.6, 173.8 | 177.7, 174.3, 173.9 | 0.03 %, p 3.2 | 2.27: 118.4 |
| elliptic-blending k-ε (`compound`, SIMPLEC) | 236.7, 247.3, 249.2 | 206.8, 205.6, 205.0 | 0.40 %, p 0.95 | 2.31: 93.4 |
| k-ω SST, Kato–Launder (`automatic`) | 151.9, 144.6, 141.2 | 149.5, 142.4, 141.1 | 0.31 %, p 2.3 | 1.84: 111.6 |
| k-ε, Durbin bound (`scalable`) | 155.0, 154.7, 155.0 | 154.7, 155.2, 155.6 | 0.67 %, p 0.52 | 1.55: 143.2 |
| realizable k-ε (`scalable`) | 208.3, 205.1, 207.2 | 208.6, 205.4, 207.8 | oscillatory (the two coarser meshes stall) | 1.65: 141.1 |

<img src="../figures/gallery/impinging_jet_nusselt.svg" alt="Nu(r/D) on the plate for the six models on 41 600 cells, and the stagnation-point anomaly on 10 400 cells: k-ε and SST with each production limiter" width="800" height="249">

**What the runs show.** Nu is flat towards the axis with every model
except EB, and the stagnation value converges: Nu₀ at the axis has a GCI
of 0.12 % for ζ-f and 2.9 % for SST, and Nu at r/D = 0.1 of 0.03 to
0.40 % for ζ-f, EB and SST. ζ-f₀ is not yet in its asymptotic range
there (it falls 2.8 % from the middle to the finest mesh, GCI 5.3 %).
The first runs of this study had Nu of the face next to the axis low on
the finest mesh with every turbulence model (ζ-f₀ 7 %, ζ-f and SST 4 %): the symmetry
faces lacked the transposed part of the stress, which on the planes of
a wedge is half of the hoop stress (fixed in PR #91, finding 2 of the
verification page). EB's Nu peaks sharply at
the axis (249 at the face next to it, 238 at r/D 0.055) because its k
does. Without a limiter
the standard k-ε shows the stagnation-point anomaly, Nu₀ 211 and 6.6
times the k of ζ-f₀ on the axis; its default Durbin bound removes 71 % of
the excess k (Nu₀ 155) and Kato–Launder 111 % (Nu₀ 75). The realizable
k-ε has the anomaly as well (Nu₀ 207, 4.6 times the axis k of ζ-f₀). SST has no
anomaly to remove: its own bound ν_t = a₁k/(F₂S) holds along the whole
axis, so `none`, `menter` and `durbin` give the same Nu₀ (160.5) and
only Kato–Launder changes it (144.6). Against the
experiment (ERCOFTAC case 025, Nu/Re^0.7 of Baughn et al. scaled to Re
23 750, Nu₀ 141.4) Nu₀ is −0.2 % for SST and +7.2 % for ζ-f₀, but
+22.9 % for ζ-f and +76 % for EB (the band is ±15 %); the RMS difference
of Nu for 0 ≤ r/D ≤ 4 is 13.7 % for SST and 21 to 32 % for the others;
at r/D = 1, where the experiment has its dip, every model is 18 to 45 %
above (finding 8 of the verification page). The data are not in the
repository (the wiki of the database is licensed CC BY-NC-SA 4.0, which
does not fit the MIT licence here), so the charts show the models only; the study draws the experiment when its files are in
`examples/studies/impinging_jet/data`.

The radial velocity of the wall jet at the stations of Cooper et al.:

<img src="../figures/gallery/impinging_jet_profiles.svg" alt="The radial velocity u_r/U over the distance from the plate at r/D = 0.5, 1, 2, 2.5 and 3 for the six models on 41 600 cells" width="800" height="249">

| Check | Result |
|---|---|
| Nu₀ at the axis, three meshes (band GCI ≤ 3 %) | ζ-f 0.12 %, SST 2.9 %, EB 0.19 %; ζ-f₀ 7.2 %, p 0.67 (finding) |
| Nu at r/D = 0.1, three meshes | ζ-f 0.03 %, EB 0.40 %, SST 0.31 %; ζ-f₀ 5.3 % (finding) |
| Nu₀ against the experiment (±15 % ζ-f, EB; ±20 % SST) | SST −0.2 %, ζ-f₀ +7.2 % (inside); ζ-f +22.9 %, EB +76 % (outside, findings) |
| RMS of Nu(r/D), 0 to 4, against the experiment (band 15 %) | SST 13.7 % (met); ζ-f₀ 23.7 %, ζ-f 31.5 %, EB 21.2 % (not met) |
| Secondary maximum (ζ-f, EB) | ζ-f 118.4 at r/D 2.27, EB 93.4 at 2.31 (weak); ζ-f₀ 128.7 at 1.95 |
| Anomaly, k-ε `none` / `durbin` / `kato-launder` (10 400 cells) | Nu₀ 210.7 / 154.7 / 74.5; excess k removed 71 % / 111 % |
| Anomaly, SST `none` / `menter` / `durbin` / `kato-launder` | Nu₀ 160.5 / 160.5 / 160.5 / 144.6; k on the axis below that of ζ-f₀, no excess |
| Symmetry and wedge planes with the full stress (`tests/symmetry_stress.rs`) | a linear flow with constant stress balances in every cell to 10⁻¹⁴ (without the transposed part on the planes 3.6 % and 65 % of a face flux) |
| Thermal law of the k-ε family in u* (section 5.2) | k-ε Nu₀ 37 with u_τ, 157 with u* |
| The coarse jet in CI (`tests/impinging_jet.rs`) | ζ-f₀ Nu₀ 166.1, secondary maximum 128.2 at r/D 2.01 |
| Inlet table with turbulence columns | constant columns = constant inlet bit for bit; BC029, BC019 |

| | |
|---|---|
| Code | `bc::ProfileTable::columns`, `turbulence::inlet::InletSpec::Table`, `case::WallProbeScalar`, `turb::wall` (`y_star` of the wall kernel), `python/foehncraft/profiles.py` |
| Tests | `tests/inlet_table.rs`, `tests/impinging_jet.rs`, `tests/thermal.rs`, `python/tests/test_profiles.py` |
| Case files | `flow/jet_pipe_profile.toml`, `flow/impinging_jet.toml` with `impinging_jet_profile.csv`; the study `examples/studies/impinging_jet.py` |
| Recipe | [90](../recipes/turbulence.md#impinging-jet) |

```
target/release/foehn flow examples/cases/flow/impinging_jet.toml
python3 examples/studies/impinging_jet.py output/impinging_jet_study --jobs 2 --no-experiment \
    --chart docs/figures/gallery
```

[↑ back to top](#turbulence-models)

---

<a id="curvature-correction"></a>
## 113. Curvature and rotation correction of SST: channel in spanwise rotation, backward-facing step

<img src="../figures/gallery/curvature_correction.png" alt="Three panels behind the backward-facing step with k-ω SST and the curvature correction on 44 160 cells: the rotation function f_r1 (blue below 1 where the curvature of the shear layer damps the turbulence, red above 1 in the corner vortex and the outer part of the shear layer, 1.25 in the irrotational free stream), the eddy-viscosity ratio, and its change against plain SST (up to 10 % less in the shear layer); the reattachment points 6.74 (SST) and 6.87 (corrected) are marked" width="800" height="576">

`turbulence.curvature_correction = true` multiplies the production of k
and ω of SST by the rotation function f_r1 of Spalart & Shur (1997) in
the form of Smirnov & Menter (2009), f_r1 = max[0, min(f_rotation,
1.25)], from the ratio r* = S/Ω of strain rate and vorticity and from r̃,
the rotation of the principal axes of the strain rate along a streamline
(the material derivative DS_ij/Dt, from the gradients of the six
components). In pure shear f_r1 = 1 and the model is SST. Behind the step
it damps the turbulence where the shear layer curves round the separation
bubble (the change of ν_t in the lower panel) and the bubble grows by
1.9 % (x_r/H 6.74 to 6.87, the experiment 6.26). In the free stream,
where the vorticity vanishes, r* is large and f_r1 sits at its limit 1.25,
which acts on a production that is zero there.

**System rotation.** `flow.frame_rotation = [0, 0, Ω]` solves the whole
domain in a frame that turns at Ω (the velocity is the relative one, the
Coriolis force −2ρ Ω × u acts, the centrifugal force stays in the
pressure). The channel at Re_b = 5 800 (the DNS of Kristoffersen &
Andersson 1993) turning about its spanwise axis at Ro = 2Ωh/U_b = 0.15:

<img src="../figures/gallery/rotating_channel.svg" alt="The velocity u/U_b and the turbulence kinetic energy across the rotating channel: plain SST keeps both halves alike (equal wall shear stress), the corrected model has more turbulence on the lower, unstable side and less on the upper, stable side, a velocity profile shifted towards the stable side and a wall shear stress ratio of 1.63" width="800" height="320">

Linear SST does not see the rotation: its production depends on S only,
so both walls keep the same shear stress (ratio 1.00). With the
correction the turbulence grows on the unstable (pressure) side, where
the mean vorticity opposes the rotation, and is damped on the stable
side; the core takes the slope dU/dy ≈ 2Ω of zero absolute vorticity,
and the wall shear stresses differ by a factor 1.63. The specification
compares that ratio with the DNS (band ±15 %, open: the data of the paper
are not in the repository).

| Check | Result |
|---|---|
| Pure shear: channel without rotation, with and without the correction (band 10⁻⁶) | equal driving force to the last digit (`tests/curvature.rs`) |
| f_r1 by hand in a rotating shear flow; the same flow in the inertial and in the turning frame | 10⁻¹² and 10⁻¹⁴ (kernel tests) |
| Rotating channel, Ro = 0.15, wall shear stress lower/upper | SST 1.000, corrected 1.627 |
| Backward-facing step, 44 160 cells, x_r/H | 6.743 (SST), 6.869 (corrected), experiment 6.26 |

| | |
|---|---|
| Code | `turb::sst::rotation_function`, `entry::{StrainCells, ConvectiveDerivative, CurvatureCells}`, `turbulence::Turbulence::curvature_inputs`, `frame::attach_rotating_domain`, `derived::Derived::CurvatureCorrection` |
| Tests | `tests/curvature.rs`, the kernel tests of `turb/sst.rs` |
| Case files | `flow/channel_rotating_sst.toml`; the step `flow/backstep_validation.toml` with `--set` |
| Recipe | [113](../recipes/turbulence.md#curvature-correction) |

```
target/release/foehn flow examples/cases/flow/channel_rotating_sst.toml --out output/rot_on
target/release/foehn flow examples/cases/flow/channel_rotating_sst.toml --out output/rot_off \
    --set turbulence.curvature_correction=false
python3 -m tools.plot.rotating_channel_chart docs/figures/gallery/rotating_channel.svg \
    output/rot_on output/rot_off
```

The step figure: the commands in `tools/plot/curvature_fields.py`.

[↑ back to top](#turbulence-models)

---

<a id="qcr"></a>
## 115. Quadratic constitutive relation of SST: secondary flow in a square duct

<img src="../figures/gallery/square_duct_qcr.png" alt="The cross-section of a square duct at Re_b 3 500, streamwise velocity u/U_b in colour: left plain k-ω SST, with no secondary flow and isotachs that follow the walls; right SST with QCR2000, eight corner vortices in red streamlines that carry fluid into the corners along the diagonals, isotachs pushed towards the corners, largest secondary velocity 1.56 % of U_b" width="800" height="368">

A linear eddy-viscosity model makes the Reynolds stress proportional to the
strain rate, so in a straight duct the normal stresses of the
cross-section are equal and nothing drives a secondary flow (left: the
in-plane velocity is zero to round-off). `turbulence.qcr = "qcr2000"` adds
the quadratic constitutive relation of Spalart (2000),

  τ_ij,QCR = τ_ij − C_cr1 (O_ik τ_jk + O_jk τ_ik),  O_ik = 2 W_ik / |∇u|,
  C_cr1 = 0.3,

an explicit stress in the momentum equations. The normal stresses now differ near the
walls, and the duct develops the secondary flow of Prandtl's second kind:
a pair of vortices in each corner that carries fluid into the corner
along the diagonal (right). The isotachs bulge towards the corners and
the wall shear stress evens out along the wall. `"qcr2013"` (Mani,
Babcock, Winkler & Spalart 2013) adds −C_cr2 μ_t √(2 S*:S*) δ_ij
(C_cr2 = 2.5). That term is isotropic, so in incompressible flow it only
shifts the pressure, and the velocity is the one of QCR2000.

| Check | Result |
|---|---|
| Linear SST in the duct | secondary velocity 0 (below 10⁻¹⁰ U_b, `tests/curvature.rs`) |
| QCR2000, quarter duct 2 × 48 × 48 and 2 × 72 × 72 cells | largest secondary velocity 1.55 % and 1.56 % of U_b, on the diagonal at 0.35 h and 0.33 h from the corner, towards the corner |
| QCR2013 against QCR2000 | the same velocity (the isotropic term goes into the pressure) |
| Driving force (wall friction), 72 × 72 | +1.9 % against linear SST |
| Kernel: the stress of a simple shear flow by hand | 10⁻¹² (`turb/sst.rs`) |

The specification compares the largest secondary velocity with the DNS
of Pinelli, Uhlmann, Sekimoto & Kawahara (2010) (band ±30 %). That
comparison is open, because the DNS data are not in the repository.

| | |
|---|---|
| Code | `turb::sst::qcr_stress`, `entry::{QcrCells, ExplicitStressFaces}`, `turbulence::Turbulence::add_explicit_stress` (called after the momentum face kernel) |
| Tests | `tests/curvature.rs` (`qcr_drives_the_secondary_flow_of_a_duct`, `qcr_is_refused_without_sst`), the kernel test `qcr_of_a_shear_flow` |
| Case file | `flow/square_duct_qcr.toml` |
| Recipe | [115](../recipes/turbulence.md#qcr) |

```
target/release/foehn flow examples/cases/flow/square_duct_qcr.toml --out output/duct_qcr
target/release/foehn flow examples/cases/flow/square_duct_qcr.toml --out output/duct_sst \
    --set turbulence.qcr=\"none\"
python3 -m tools.plot.square_duct_fields docs/figures/gallery/square_duct_qcr.png \
    output/duct_qcr output/duct_sst
```

[↑ back to top](#turbulence-models)

---

<a id="k-sink"></a>
## 141. The sink of k near walls of the ζ-f models: grid convergence at the wall

**The problem.** The grid-convergence study of the channel (gallery 25,
PR #128) showed that k-ε-ζ-f₀ did not converge with the mesh below a
first-cell y⁺ of 1: U_b⁺ rose from 17.79 to 18.39 over four meshes. Its
sink of k was k/T_K, with T_K = max(k/ε, C_T (ν/ε)^½). The Kolmogorov
bound keeps 1/T_K finite at the wall, so the sink is linear in k there
and k falls like y instead of y²; the wall value of ε, 2νk_P/y_P², then
grows with every refinement. The papers' sink −ε is right at the wall
but has no positive steady k in a laminar boundary layer, where it held
k of the ζ-f plate at its floor.

**The sink since PR #141**, for ζ-f and ζ-f₀:

  sink of k = max(k/T_K, 2νk/d²),  d the wall distance.

At the wall k = ε d²/(2ν), so the sink is ε and k falls like y²; away
from walls 2ν/d² is negligible and the sink is k/T_K, which keeps k
positive in laminar regions. It has no feedback from ε, unlike the
blends with −ε that were tried and drove a limit cycle in the wall jet
of the impinging jet. ζ-f₀ takes C_ε1 = 1.4 (1 + 0.009/ζ) with it: the
printed 1.4 (1 + 0.012/√ζ) gives U_b⁺ −11 % with a sink that is ε at the
wall (specification 3.3.2, maintainer decision 2026-11-20).

```toml
[turbulence]
model = "k-epsilon-zeta-f0"
k_sink = "wall"          # default; "epsilon" (the papers' −ε), "kolmogorov" (k/T_K, 6d2)
# constants = { c_epsilon1_zeta = 0.009, c_epsilon1_power = 1.0 }   # the defaults of ζ-f₀
```

**The flat plate with ζ-f.** k on the TMR plate near the leading edge:
with −ε (top) k sits at its floor of 10⁻⁹ U∞² from x = 0.03 to 0.24
and the run stops at its iteration limit; with the new sink (bottom) k
grows smoothly from the leading edge, the run converges in 1 364
iterations and C_f(0.97) moves from +5.1 % to +2.0 % of White's
correlation (+0.03 % on 128 × 96 cells):

<img src="../figures/gallery/zeta_f_sink_plate.png" alt="Two panels of k over U-infinity squared on a log colour scale from 10 to the minus 9 to 3 times 10 to the minus 3, on the TMR flat plate from x = -0.05 to 1 m and y up to 0.02 m. Top, with the sink minus epsilon: a black band of k at its floor along the plate from x = 0.03 to 0.24, then a turbulent boundary layer. Bottom, with the new wall sink: the boundary layer grows from the leading edge without the black band" width="800" height="368">

**The wall layer of the impinging jet with ζ-f₀.** k within 0.012 D of
the plate, from the axis to r/D = 1.5, on a log scale. With k/T_K (top)
k of the wall cell stays near 10⁻³ U_b²; with the new sink (bottom) it
falls to 3·10⁻⁵, k falls like y² to the wall, and the buffer layer above
holds more k:

<img src="../figures/gallery/zeta_f_sink_jet.png" alt="Two panels of k over U_b squared on a log colour scale from 10 to the minus 5 to 2 times 10 to the minus 2, in the wall layer of the impinging jet from r/D = 0 to 1.5 and up to 0.012 D above the plate. Top, with the sink k over T_K: k stays near 10 to the minus 3 down to the wall cell. Bottom, with the new wall sink: k falls to about 10 to the minus 5 at the wall and the layer above holds slightly more k" width="800" height="400">

The jet converges with the mesh with the new sink (Nu₀ 198, 196, 196 on
2 600, 10 400 and 41 600 cells, GCI 0.01 %; before 166, 157, 152, GCI
7.2 %), but Nu₀ is +38 % from the experiment's 141 (finding): the k of
the buffer layer near the stagnation point raises the heat transfer.
ζ-f₀ has no production limiter at stagnation points; one is a follow-up.

| Check | Result |
|---|---|
| Channel Re_τ 395, ζ-f₀, 48 / 96 / 192 / 384 cells across (first-cell y⁺ 1 to 0.1) | U_b⁺ 17.34 / 17.54 / 17.58 / 17.58: p 2.2, GCI 0.02 %, +0.2 % from the DNS (before 17.79 to 18.39, divergent) |
| Channel, ζ-f, 96 to 768 cells across | 17.87 / 17.90 / 17.91 / 17.91: p 2.8, +2.1 % (before the finest did not converge) |
| Plate C_f(0.97), ζ-f₀ / ζ-f, 64 × 48 to 256 × 192 cells | +1.8 / +0.2 / −0.2 % (GCI 0.20 %) / +2.0 / +0.03 / −0.4 % (GCI 0.15 %), all converged |
| Step x_r/H, ζ-f₀, 8 200 / 32 800 cells | 6.44 / 6.50 (+3 / +3.8 %; before 6.38) |
| Jet Nu₀, ζ-f₀, three meshes | 198 / 196 / 196, GCI 0.01 % (finding: +38 %) |
| First-cell y⁺ 10 / 30, ζ-f₀ | channel −3.4 / −1.2 %, plate −0.3 / −2.7 % |
| The sink at the wall and away from it | ε at the wall to 1 %, k/T_K away (kernel test `wall_sink_is_epsilon_at_the_wall_and_k_over_t_away_from_it`) |
| Free stream (sustaining terms) | held for every sink: the ambient source is the sink at the ambient state |
| `k_sink` with EB, `c_epsilon1_power` other than 1 or ½ | CASE005, CASE004 (`bad_zeta_f0_input_is_refused`) |

| | |
|---|---|
| Code | kernels `turb::zeta_f` (`k_sink_rate`, `K_SINK_*`, `ZetaFConstants::c_e1_power`), `entry` (`ZetaFCellArgs::dist`); `foehncraft_flow::turbulence` (`KSink`, the wall distance of the cells) |
| Tests | kernel tests of `turb::zeta_f`, `tests/zeta_f.rs`, `tests/zeta_f0.rs`, `tests/coupled.rs`, `tests/impinging_jet.rs` |
| Case files | `flow/channel_zeta_f0.toml`, `flow/channel_zeta_f.toml` (both now coupled), `flow/tmr_plate_zeta_f0.toml`, `flow/tmr_plate_zeta_f.toml`, `flow/impinging_jet.toml` (inlet table remade) |
| Study | `examples/studies/plate_channel_gci.py` (channel with the coupled algorithm, at most 3 000 iterations) |
| Figures | `tools/plot/zeta_f_sink_fields.py` |
| Recipe | [141](../recipes/turbulence.md#k-sink) |

```
target/release/foehn flow examples/cases/flow/tmr_plate_zeta_f.toml --out output/pl_eps \
    --set output.vtkhdf=true --set turbulence.k_sink=\"epsilon\" \
    --set solver.max_iterations=3000 --set verification.require_convergence=false
target/release/foehn flow examples/cases/flow/tmr_plate_zeta_f.toml --out output/pl_wall \
    --set output.vtkhdf=true
target/release/foehn flow examples/cases/flow/impinging_jet.toml --out output/jet_kol \
    --set output.vtkhdf=true --set turbulence.k_sink=\"kolmogorov\" \
    --set turbulence.constants.c_epsilon1_zeta=0.012 --set turbulence.constants.c_epsilon1_power=0.5
target/release/foehn flow examples/cases/flow/impinging_jet.toml --out output/jet_wall \
    --set output.vtkhdf=true
python3 -m tools.plot.zeta_f_sink_fields plate docs/figures/gallery/zeta_f_sink_plate.png output/pl_eps output/pl_wall
python3 -m tools.plot.zeta_f_sink_fields jet docs/figures/gallery/zeta_f_sink_jet.png output/jet_kol output/jet_wall
python3 examples/studies/plate_channel_gci.py output/gci --cases channel --levels 0,1,2,3
```

[↑ back to top](#turbulence-models)

---

<a id="outlet-backflow"></a>
## 140. Turbulence of the backflow at a pressure outlet: an outlet inside the recirculation

<img src="../figures/gallery/outlet_backflow.png" alt="Turbulent kinetic energy k behind a backward-facing step whose outlet sits at x/H = 4, inside the recirculation, k-omega SST, white line u = 0. Top: the outlet gives k and omega of the entering fluid, so a thin dark band of low k enters along the lower part of the outlet. Bottom: the default, the entering fluid carries the k of the cell next to the outlet and the high k of the shear layer reaches down to the wall there" width="682" height="550">

A domain that ends too close behind a body, a step or a jet has fluid
entering through part of its outlet. Without further data that fluid
carries the turbulence of the cell next to the outlet (bottom: the high k
of the shear layer is copied into the entering stream). An outlet can now
say what the entering fluid brings, with the same keys as an inlet:

```toml
[boundary.xmax]
type = "static-pressure-outlet"
pressure = 0.0
k = 1.5e-4          # or turbulence_intensity with turbulence_length_scale or viscosity_ratio
omega = 0.6         # epsilon for the k-ε family; zeta for ζ-f, ζ-f₀ and EB
```

On every outlet face where the flow enters (ṁ < 0) these values are fixed
values of k, ω or ε and ζ; where it leaves, the face stays zero gradient.
The state is set again face by face in every outer iteration from the
current fluxes, so the inflow part of the outlet can move. Top: the
entering band near the wall carries the free-stream k.

| Check | Result |
|---|---|
| Duct between two pressure outlets, the flow entering through one (`tests/turbulence.rs`, `outlet_backflow_takes_the_given_turbulence_values`) | entering faces hold k = 10⁻², ω = 20 exactly; the leaving outlet stays zero gradient; first-cell k more than 10 times that of the run without values |
| The same run continued from a restart of step 5 | bit for bit equal to the uninterrupted run (turbulence state, u, p) |
| The step of the figure, outlet at x/H = 4, 4 600 cells | both runs converge (1 005 and 1 312 iterations); entering band y/H < 0.51, k there 2.9·10⁻⁴ to 0.023 with the values, 4.2·10⁻³ to 0.024 without |

A finding on the way: after a restart, the prescribed modified pressure
p̂ = p + ⅔ρk of the pressure boundaries came from the start fields until
the first turbulence solve, so a continued turbulent run with pressure
boundaries was not bit-identical to the uninterrupted one (10⁻⁷ in u
in the test duct, 1 % with backflow values). The restart now sets p̂ from
the loaded k.

| | |
|---|---|
| Code | `turbulence::Turbulence::set_backflow`, `apply_backflow`, `turbulence::inlet::has_backflow_values`; `Simplec::load` (p̂ after a restart) |
| Tests | `tests/turbulence.rs` (`outlet_backflow_takes_the_given_turbulence_values`, `inlet_turbulence_checks`) |
| Case file | `flow/backstep_outlet_backflow.toml` |
| Recipe | [140](../recipes/turbulence.md#outlet-backflow) |

```
target/release/foehn flow examples/cases/flow/backstep_outlet_backflow.toml --out output/bf_values
# the same case without the lines k and omega of [boundary.xmax]:
target/release/foehn flow backstep_outlet_backflow_default.toml --out output/bf_default
python3 -m tools.plot.outlet_backflow docs/figures/gallery/outlet_backflow.png \
    output/bf_values/fields.vtkhdf output/bf_default/fields.vtkhdf
```

[↑ back to top](#turbulence-models)

---

<a id="mms-turbulence"></a>
## 184. Manufactured solutions of k-ε-ζ-f₀, the curvature correction and the QCR: orders and two findings

<img src="../figures/gallery/mms_turbulence.png" alt="Top left: the prescribed two-cell flow of the curvature test with white streamlines, coloured by the rotation function f_r1 from 0 (dark blue) to 1.25 (yellow). Other panels: the relative L2 error against the cell size on hexahedra, polyhedra and tetrahedra for k-ε-ζ-f₀ (second order on all three), for the curvature correction (second order on hexahedra and polyhedra, flat on tetrahedra) and for the explicit QCR2000 stress force (second order on regular hexahedra and polyhedra, first order on tetrahedra, flat on perturbed hexahedra)" width="1000" height="800">

**What is checked.** A manufactured solution puts smooth exact fields
into the model equations and adds the residual as a source; the discrete
solution must then approach the exact one at the order of the scheme. The
turbulence equations were checked this way for every model in
pull request #148; this one adds the last three: k-ε-ζ-f₀ with its
own sink of k, C_ε1 and f₀ equation, the curvature correction of SST
(production of k and ω times f_r1, with the material derivative of the
strain) and the explicit stress of the QCR in the momentum equations.

**Results.** ζ-f₀ converges at order 1.85 to 2.27 on all three cell types.
The curvature correction does at 1.9 to 2.1 on hexahedra and polyhedra,
in a flow whose strain axes turn so that every term of r̃ acts (top left:
f_r1 of that flow, clipped to 0 and 1.25 in much of the domain). The QCR
stress force converges at order 2 on regular hexahedra and polyhedra.

**Two findings, not fixed here.** (1) On tetrahedra the curvature
correction does not converge: DS_ij/Dt takes the gradient of the gradient
of the velocity, which is not consistent on irregular tetrahedra. (2) The
divergence of the explicit QCR stress is first order on tetrahedra and
does not converge on meshes with randomly perturbed vertices (5 % of the
largest force at 15 % perturbation); a skewness correction would remove it.
Both were written into the grades as gaps of the two features and are
fixed since (D236): the QCR stress in [194](#qcr-consistency), the
curvature correction in [197](#curvature-consistency). Details and numbers:
[verification page](../verification/stage6.md#manufactured-solutions-of-k-ε-ζ-f₀-the-curvature-correction-and-the-qcr-pr-184).

| | |
|---|---|
| Test | `crates/foehncraft-flow/src/turbulence/mms.rs` (release build) |
| Case file | none: the manufactured sources are set by the test; the set-ups of the features are `flow/channel_rotating_sst.toml`, `flow/square_duct_qcr.toml`, `flow/channel_zeta_f0.toml` |
| Recipe | [184](../recipes/development.md#mms-turbulence) |

```
cargo test --release -p foehncraft-flow --lib turbulence::mms -- --nocapture
python3 -m tools.plot.mms_turbulence docs/figures/gallery/mms_turbulence.png
```

[↑ back to top](#turbulence-models)

---

<a id="qcr-consistency"></a>
## 194. The QCR stress on tetrahedra and perturbed meshes: a consistent divergence

<img src="../figures/gallery/qcr_consistency.png" alt="Top: the error of the QCR force per cell, |f_h − f| over the largest force on a log scale from 0.001 (dark blue) to 0.3 (yellow), on the finest tetrahedral mesh with 15 % perturbed vertices, in one quarter of the test window; left before the change, mostly 0.03 to 0.3 with a cell-to-cell pattern; right after, mostly 0.005 to 0.03. Bottom: the L2 error of the force against the cell size on log axes: before, the perturbed hexahedra level off at 5.5 % and the tetrahedra at about 10 %; after, both fall, the hexahedra to 0.65 % and the tetrahedra to 3.6 % at first order" width="1000" height="920">

**What changed.** The QCR adds an explicit stress to the momentum
equations, built from the velocity gradient; its divergence differentiates
that gradient once more. With the face-neighbour least-squares gradient
(first order on irregular cells, gallery 189) and the linear face
interpolation of the cell stress, the divergence carried an error that did
not fall with the mesh: about 5 % of the largest force on hexahedra with
15 % perturbed vertices (gallery 184). Two changes make it consistent
(D236, step 2):

- On the cells the operator check flags for the QCR, the velocity gradient
  of the stress is a quadratic least-squares fit over the neighbours of
  the neighbours (a third ring where fewer than twice the unknowns are in
  reach, boundary faces as points with their values). It is exact for
  quadratic fields, so it is second order there. Elsewhere the gradient is
  the face-neighbour one, unchanged.
- The stress at a face is the weighted mean of the two cell values plus
  the skewness correction ∇τ̄_f·(x_f − x_w) with cell gradients of the
  stress (x_w the point where the line between the centroids meets the
  face).

**Results.** In the manufactured solution of the QCR force
(`turbulence::mms`, QCR2000 on the frozen manufactured flow, three
levels): on perturbed hexahedra the error now falls 4.6 %, 1.5 %, 0.65 %
(order 1.2 to 1.6; before 8.5 %, 5.7 %, 5.5 %), on perturbed tetrahedra
15.6 %, 7.3 %, 3.6 % (order 1; before 27.8 %, 14.6 %, 10.3 %, levelling off). The remaining first order
on tetrahedra is the midpoint rule of the face sum on irregular cells, not
the stress. Regular hexahedra and polyhedra keep order 2. The figure: the
error per cell on the finest tetrahedral mesh before (left) and after
(right), in one quarter of the test window, and the convergence (bottom). The operator check now reports
`MESH006` only for cells where the quadratic fit itself fails.

| | |
|---|---|
| Code | `foehncraft_fv::exactness::quadratic_gradient`, `entry::{QuadraticGradient, ExplicitStressFaces}`, `operators::quadratic_velocity_gradient`, `turbulence::QcrDev` |
| Tests | `turbulence::mms::qcr_stress_on_perturbed_meshes_converges`, `qcr_stress_manufactured_solution_orders`, `exactness` tests of `foehncraft-fv`, `operators::tests::quadratic_fit_is_exact_on_tetrahedra` |
| Case file | `flow/cavity_sst_operator_check.toml` (QCR2000 on perturbed tetrahedra) |
| Recipe | [194](../recipes/turbulence.md#qcr-consistency) |

```
FOEHN_MMS_QCR_DUMP=output/qcr_new cargo test --release -p foehncraft-flow \
    --lib qcr_stress_on_perturbed -- --nocapture 2> output/qcr_new.log
python3 -m tools.plot.qcr_consistency docs/figures/gallery/qcr_consistency.png \
    output/qcr_old output/qcr_new    # output/qcr_old: the same test on a build before #194
```

[↑ back to top](#turbulence-models)

---

<a id="curvature-consistency"></a>
## 197. The curvature correction on tetrahedra and perturbed meshes: a consistent DS/Dt

<img src="../figures/gallery/curvature_consistency.png" alt="Top: the error of k per cell, |k_h − k| over the largest k on a log scale from 0.00001 (black) to 0.03 (light yellow), on the finest tetrahedral mesh with 15 % perturbed vertices of the manufactured solution of the curvature correction; left before the change, mostly 0.003 to 0.03 with large bright regions; right after, mostly 0.0001 to 0.001. Bottom: the L2 errors of k and ω against the cell size on log axes: before, flat at about 1.3 % and 0.7 % on regular and perturbed tetrahedra; after, falling along the order-2 line to 0.036 % and 0.015 %" width="1000" height="940">

**What changed.** The curvature correction of SST (Smirnov & Menter 2009)
multiplies the production of k and ω by f_r1, which takes the material
derivative of the strain, DS_ij/Dt = u·∇S_ij. With S_ij from the
face-neighbour least-squares velocity gradient and ∇S_ij as the
least-squares gradient of that, the second derivative of the velocity is
not consistent on irregular cells, and in the manufactured solution of
gallery 184 the error of k stayed at about 1.3 % on tetrahedra at every
level. Two fits make it consistent (D236, step 3):

- S_ij comes from a velocity gradient that is second order on every cell:
  the quadratic least-squares fit of gallery 194 on the cells where the
  face-neighbour gradient is first order.
- On the cells where the operator check (gallery 189) finds the gradient
  of the gradient inexact, ∇S_ij is a quadratic least-squares fit of S_ij
  over interior cells only (the neighbours of the neighbours, more rings
  at corners), so no boundary values of S_ij are needed.

A first version took ∇S_ij from the Hessian of the velocity fit. It
converged too, but changed a channel in pure shear by 2 %: the
second-order terms of a fit of the steep wall profile pick up its
non-polynomial part. Fitting S_ij itself keeps pure shear exact.

**Results.** On tetrahedra with 15 % perturbed vertices the error of k
falls 0.54 %, 0.14 %, 0.036 % and that of ω 0.25 %, 0.063 %, 0.015 %
(order 2.0 and 2.05); regular tetrahedra alike (1.93, 2.00). Hexahedra and
polyhedra keep order 2. The figure: the error of k per cell on the finest
perturbed mesh before (left) and after (right), and the convergence on
both kinds of tetrahedra (bottom). `MESH005` is now reported only where a
fit fails; a run whose cells take the fits says so in the log and keeps
the check in `flow.json` and `operators.csv`.

| | |
|---|---|
| Code | `foehncraft_fv::exactness::{quadratic_gradient, quadratic_linear_errors}`, `operators::quadratic_fits`, `turbulence::Turbulence::curvature_inputs` |
| Tests | `turbulence::mms::curvature_correction_on_tetrahedra_converges`, `curvature_correction_manufactured_solution_orders`, `exactness` tests of `foehncraft-fv`, `operators::tests` |
| Case file | `flow/cavity_sst_operator_check.toml` (curvature correction and QCR2000 on perturbed tetrahedra) |
| Recipe | [197](../recipes/turbulence.md#curvature-consistency) |

```
FOEHN_MMS_CURV_DUMP=output/curv_new cargo test --release -p foehncraft-flow \
    --lib curvature_correction_on_tetrahedra -- --nocapture 2> output/curv_new.log
python3 -m tools.plot.curvature_consistency docs/figures/gallery/curvature_consistency.png \
    output/curv_old output/curv_new    # output/curv_old: the same test on a build before #197
```

[↑ back to top](#turbulence-models)
<a id="pipe-turbulent"></a>
## 193. Turbulent pipe flow at Re_b 5300: friction against the DNS, three meshes with GCI

<img src="../figures/gallery/pipe_turbulent.png" alt="Fully developed turbulent pipe flow at Re_b 5300, k-omega SST. Left: axial velocity on a cross section, fast core in dark red and a thin slow layer at the wall in blue and green. Middle: eddy viscosity over molecular viscosity, up to 20 at the axis and zero at the wall. Right: mean velocity in wall units against y+, following the linear law below y+ 5 and the log law above 30, with the DNS centreline value as a red dot above the curve" width="800" height="337">

The first of the general-purpose internal flows of D45 (stage 8). A pipe
of radius R = 0.5 m on an axisymmetric wedge of 0.5° (as the rough pipe,
recipe 71), one periodic module of 0.1 m, driven by the mass flow of
U_b = 1 m/s, ν = 1/5300 so that Re_b = U_b D/ν = 5 300. The solver
adjusts the body force F; with the wall shear F R/2 the friction
velocity is u_τ = √(F R/2ρ), and Re_τ = u_τ R/ν, u_τ/U_b and the friction
factor follow from the driving force in the log. The reference is the
DNS of El Khoury et al. (2013), Table 2: Re_b 5 300, Re_τ 181,
u_τ/U_b = 0.0683, so C_f = 2 (u_τ/U_b)² = 9.33·10⁻³ (a published scalar;
no data set is used).

| Mesh (cells across the radius) | u_τ/U_b | Re_τ | iterations |
|---|---|---|---|
| 48 (96 cells) | 0.07106 | 188.3 | 557 |
| 96 (192 cells) | 0.07128 | 188.9 | 1 083 |
| 192 (384 cells) | 0.07139 | 189.2 | 3 000 (limit) |

The observed order is 0.98, the extrapolated value 0.0715 and GCI_fine
(Celik et al. 2008) 0.20 % for u_τ/U_b (0.40 % for C_f). On the finest mesh the friction
velocity is **+4.5 % above the DNS** (the friction factor +9.3 %, band ±12 %), the
known direction of the SST model in low-Reynolds-number wall flow; the
centreline velocity U_cl⁺ = 18.2 lies 5 % below the DNS value 19.13. First-cell y⁺ is 0.2 on the
base mesh. The observed order is close to 1, not 2 (the channel of recipe 68 also converges slower than second order); the cause is not investigated here, the GCI of 0.2 % stays inside the band of the specification.

Convergence: the base mesh needs the momentum relaxation 0.95 (the
default 0.7 did not reach 10⁻⁹ in 3 000 iterations on 192 cells across);
the finest mesh stops at the limit of 3 000 iterations at the residual
1·10⁻⁸ with the residuals falling steadily; its u_τ differs by 3·10⁻⁵
(relative) from the value after 4 000 iterations, far below the GCI.

| | |
|---|---|
| Code | no new code: wedge (D3), driven periodic pair (D29), SST low-Re (D130) |
| Case files | `flow/pipe_turbulent_sst.toml` |
| Study | `examples/studies/pipe_gci.py`; figure `tools/plot/pipe_chart.py` |
| Recipe | [193](../recipes/turbulence.md#pipe-turbulent) |

```
target/release/foehn flow examples/cases/flow/pipe_turbulent_sst.toml --out output/pipe
python3 examples/studies/pipe_gci.py output/pipe_gci --levels 0,1,2
python3 -m tools.plot.pipe_chart docs/figures/gallery/pipe_turbulent.png output/pipe_gci/pipe_sst_2
```

[↑ back to top](#turbulence-models)

---

<a id="diffuser"></a>
## 199. Asymmetric plane diffuser: separation on one wall, rounded corners and three meshes with GCI

<img src="../figures/gallery/diffuser_sst.png" alt="Turbulent flow through an asymmetric plane diffuser with rounded corners, k-omega SST, coarse mesh. Top: speed, a fast jet along the straight upper wall and a slow, separated region along the lower wall that opens at 10 degrees. Middle: turbulent viscosity ratio, large in the separated shear layer behind the diffuser. Bottom: pressure coefficient along the upper and the lower wall, rising to about 0.54 behind the diffuser" width="800" height="608">

The third general-purpose internal flow of D45 (stage 8): a channel of
height H whose lower wall opens at 10° to an area ratio of 4.7
(Buice & Eaton 1995; the diffuser is 20.98 H long), then a straight outlet
duct. Both corners of the lower wall are **rounded with a radius of
4.3 H**, as in the experiment (Kaltenbach 1994, CTR Annual Research
Briefs, p. 176: "both corners are rounded with a radius of 8.6 δ", H = 2δ).
The lengths of the ducts (inlet 20 H, outlet 50 H) are our choice. The
Reynolds number is Re_H = U_c H/ν = 20 000 with the **centreline
velocity** U_c = 1 m/s of the inlet profile, H = 1 m and
ν = 5·10⁻⁵ m²/s (inside the range 10 000 to 30 000 of the experiment; the
bulk velocity is U_b = 0.893 m/s, so Re_b = 17 900). The inlet takes the
**developed profile of a periodic channel run**
(`diffuser_channel_profile.toml`, SST, velocity, k and ω written to
`diffuser_inlet_profile.csv` by `examples/studies/diffuser_inlet_profile.py`),
as the experiment has a fully developed channel flow at the inlet. C_p
uses U_c. k-ω SST with the low-Re treatment on structured quadrilaterals
(`examples/meshes/diffuser.py`: Δx = 0.25 H along the diffuser on
level 0, tanh grading across the channel; mean first-cell y⁺ 0.75 and
1.15 on the lower and the upper wall of level 0).

The run starts from **potential flow** with first-order upwind momentum
and switches to linear upwind at iteration 201 (`[[schedule]]` on
`solver.momentum.scheme`, new in this pull request), SIMPLEC at
relaxation 0.8. On level 0 (6 960 cells) it converges to 10⁻⁷ in 580
iterations (19 s): the flow separates from the lower wall at x = 1.65 H
and reattaches at x = 29.25 H, 8.3 H behind the diffuser; C_p reaches
0.49 at the end of the diffuser and 0.54 at x = 45 H
(C_p = (p − p(−10 H)) / ½ρU_c²).

**Three meshes** (every interval halved; `examples/studies/diffuser_gci.py`,
GCI after Celik et al. 2008, ratio 2):

| Quantity | 6 960 cells | 27 840 | 111 360 | order | GCI_fine |
|---|---|---|---|---|---|
| separation x/H | 1.646 | 2.060 | 2.199 | 1.58 | 4.0 % (extrapolated 2.27) |
| reattachment x/H | 29.25 | 29.04 | 28.94 | 1.12 | 0.36 % (extrapolated 28.86) |
| C_p at 21 H | 0.4925 | 0.4970 | 0.4976 | 2.83 | 0.03 % |
| C_p at 45 H | 0.5428 | 0.5462 | 0.5465 | 3.46 | below 0.01 % |
| iterations to 10⁻⁷ | 580 | 1 483 | 4 909 | | |

All four quantities converge monotonically. The pressure recovery is
independent of the mesh to 0.03 % or better, the reattachment point has a
GCI of 0.36 % at an order of 1.1, and the separation point, where the wall
shear passes zero slowly on the straight 10° wall, has a GCI of 4 % at an
order of 1.6. The number of iterations grows by a factor of 2.6 and 3.3
per halving of Δx (below).

**Why the first version did not converge** (numerics check of
2026-11-22; the details are in the
[pitfalls](../pitfalls.md#sharp-wall-corners-and-thin-wall-cells-the-asymmetric-diffuser)):

- **Sharp corners.** At a kink of the wall the least-squares gradient of
  the thin wall cells is wrong by O(1) (0.55 of the velocity on level 0):
  the large wall-normal gradient leaks into ∂u/∂x. Linear upwind without
  a limiter extrapolates it into the wall row, and the finer meshes
  diverged in about 10 iterations. With the rounded corners the error is
  0.10 and 0.017 on levels 0 and 1; it falls as Δx². Sharp corners run
  as well now, with the first-order start (below).
- **Skewed wall cells.** With Δx = 0.5 H the trapezoidal wall cells of the
  widening reached a face skewness of 1.8 and switched the D50 remediation
  on, on the coarse levels only, so the levels ran different numerics.
  Δx = 0.25 H keeps the skewness at 0.42, 0.25 and 0.13: all three levels
  run the same scheme.
- **Uniform start.** u = 1 everywhere carries 4.7 times the inflow out of
  the widening; the potential start with 200 upwind iterations replaces it.
- **Relaxation 0.5 was slow, not a missing steady state.** The jet first
  runs through the middle of the widening and then moves slowly to the
  upper wall. At 0.5 this was still under way after 1 700 iterations
  (reattachment at 21.7 H, residual stalled near 5·10⁻⁵); at 0.8 the same
  mesh converges. The number of iterations of this move grows with every
  halving of Δx (the pseudo-time step of SIMPLEC shrinks with the cell):
  on level 2 the momentum residual rose from 1.7·10⁻⁵ at 1 000 iterations
  to 4.4·10⁻⁵ at 2 400 while u in the jet core went from 0.15 to
  0.44 U_c, then fell to 10⁻⁷ at 4 909 iterations. The case therefore
  judges convergence on two probes in the jet core and in the separated
  region, printed in the log.

**Sharp corners** (`diffuser_sst_sharp.toml`, mesh `diffuser.py --sharp`).
The same diffuser with sharp corners runs with the same settings. The mesh
shortens the diffuser cells towards both corners (from 0.33 H in the
middle to 0.0175 H at the corners on level 0), so the wall cells at the
kinks have an aspect ratio of about 11 instead of 150. Behind the sharp
corner the wall shear drops to nearly zero and stays there for about
1.5 H (a suction peak at the corner, then incipient separation; small
bubbles of 0.1 H come and go with the mesh), so the separated region is
taken as the longest stretch of reverse flow:

| Quantity | 8 400 cells | 33 600 | 134 400 | order | GCI_fine |
|---|---|---|---|---|---|
| separation x/H | 1.822 | 1.950 | 2.033 | 0.63 | 9.4 % (extrapolated 2.19) |
| reattachment x/H | 29.29 | 29.12 | 29.03 | 0.83 | 0.51 % (extrapolated 28.91) |
| C_p at 21 H | 0.4895 | 0.4920 | 0.4923 | 3.46 | below 0.01 % |
| C_p at 45 H | 0.5401 | 0.5417 | 0.5417 | oscillatory | 0.15 % |
| iterations to 10⁻⁷ | 1 087 | 2 699 | 8 000 (cap) | | |

Level 2 stops at the iteration cap of 8 000 with the largest residual at
4·10⁻⁷ (turbulence); the probes in the jet core and in the separated
region have not changed in three digits since iteration 4 000. The
reattachment point and the pressure recovery converge well (GCI 0.51 %
and 0.15 % or less). On each level the reattachment lies 0.1 to 0.3 %
downstream of the rounded one (29.03 H against 28.94 H on the finest
mesh) and C_p is lower by 0.5 to 1.1 %. The separation point converges at order 0.6 only (GCI 9 %):
behind the sharp corner the wall shear stays near zero for 1.5 H, so a
small change of the shear moves the first point of reverse flow far.

With the plain 0.25 H cells and sharp corners (aspect ratio 150 at the
kinks), the runs converge too, in 494 and 1 378 iterations on levels 0
and 1 (the earlier divergence came from linear upwind from the first
iteration on); level 1 gives the separated region from 1.66 H to
29.19 H.

<img src="../figures/gallery/diffuser_corners.png" alt="Skin friction along the lower wall of the diffuser on level 1 for rounded corners (blue), sharp corners with short cells at the corners (red) and sharp corners with plain 0.25 H cells (yellow, dashed). All three are negative from about 2 H to 29 H and agree within the line width there. Enlarged start of the diffuser: the rounded corner has a smooth hump of 6.4 times ten to the minus 3 before the corner, the sharp corner a spike at the corner (12 times ten to the minus 3 with the short cells, 7.6 with the plain cells), then the skin friction of both sharp variants falls to nearly zero within 0.2 H" width="800" height="305">

**Transient runs from the steady state.** New in this pull request: a
transient case may start from the restart file of a steady run
(`--restart`, `time.time_step` set). On levels 0 and 1, 100 s
(t U_c/H = 100) of BDF2 at Δt = 0.1 s from the converged steady state
change the velocity at four probes by less than 2·10⁻⁵: the SST solution
is steady, with no shedding. From the stalled state of relaxation 0.5 the
transient moves the same way as the steady solver at 0.8: the jet core
speeds up from 0.18 to 0.42 U_c in 200 s and the separated region turns
from forward to reverse flow, still short of the converged state after
200 s.

<img src="../figures/gallery/diffuser_transient.png" alt="Four panels of the velocity u over time at probes in the diffuser, level 1, for two transient runs started from steady restart files. Dashed black lines: from the converged steady state, flat over 100 s. Coloured lines: from the stalled state of relaxation 0.5; in the separated region u falls from plus 0.025 to minus 0.004, in the shear layer it falls from 0.40 to 0.25, in the jet core it rises from 0.18 to 0.42, near reattachment it rises to 0.14 and falls to 0.02, all moving toward the converged values" width="800" height="512">

- **There is no comparison with the measurements of Buice & Eaton** (owner
  decision 2026-11-22: GCI first, reference later); the pressure recovery
  and the separation and reattachment points of the experiment are in the
  full report, which was not available. The case is grid-studied, not
  validated.

| | |
|---|---|
| Code | the momentum scheme may change between upwind and linear upwind on a schedule or at run time (`[[schedule]]`, `control.toml`); a transient case may start from the restart file of a steady run. Otherwise no new code: SU2 reader, SST low-Re (D130), wall crossings (6g) |
| Case file | `flow/diffuser_sst.toml` (mesh `meshes/diffuser_coarse.su2`), `flow/diffuser_sst_sharp.toml` (mesh `meshes/diffuser_sharp_coarse.su2`), `flow/diffuser_channel_profile.toml` (inlet table) |
| Study | `examples/studies/diffuser_gci.py` (levels 0 to 2, `--sharp` for the sharp corners); figures `tools/plot/diffuser_chart.py`, `tools/plot/diffuser_corners.py`, `tools/plot/diffuser_transient.py` |
| Recipe | [199](../recipes/turbulence.md#diffuser) |

```
python3 examples/meshes/diffuser.py examples/meshes/diffuser_coarse.su2 --level 0
target/release/foehn flow examples/cases/flow/diffuser_sst.toml --out output/diffuser
python3 examples/studies/diffuser_gci.py output/diffuser_gci
python3 -m tools.plot.diffuser_chart docs/figures/gallery/diffuser_sst.png
```

[↑ back to top](#turbulence-models)

---

<a id="correction-fields"></a>
## 388b. Model-correction fields: β on the production of k in the diffuser

<img src="../figures/gallery/correction_fields_diffuser.png" alt="The asymmetric plane diffuser, k-omega SST, coarse mesh, five panels. Top: the correction field beta on the production of k, 1 in the inlet and outlet ducts and down to 0.7 in the middle of the diffuser. Second and third: turbulent viscosity ratio without and with beta; with beta the shear layer above the lower wall carries less eddy viscosity inside the diffuser and its maximum moves further downstream. Fourth and fifth: speed without and with beta; with beta the separated region on the lower wall starts earlier and reaches 41 H instead of 29 H" width="800" height="840">

Learned turbulence models of the field-inversion kind (Parish & Duraisamy
2016, the physics-based learning assessment) do not run a network inside
the solver: they give the model a **correction field**, a multiplier β on
the production of k and added sources, found offline and passed in as data
(D104). `[corrections]` takes these fields as numbers, expressions of x,
y, z, the cell fields of a VTKHDF file on the mesh of the case, or arrays
set through a flow session (gallery 388a); no network inference enters the
solver.

Here the diffuser of gallery 199 runs with
`production = "1 - 0.3*exp(-((x - 10)/6)^2)"`: β falls to 0.7 in the
middle of the diffuser, where SST is known to give too much eddy
viscosity in an adverse pressure gradient. With less production the
shear layer over the lower wall holds less turbulent viscosity inside the
diffuser, mixes less momentum towards the wall and separates earlier and
longer:

| | SST | SST with β |
|---|---|---|
| separation on the lower wall | 1.65 H | 0.60 H |
| reattachment | 29.25 H | 40.96 H |
| iterations to the tolerance | 580 | 833 |

The β of this example is made up to show the hook, not fitted to the
measurements of Buice & Eaton; fitting β to data is the field inversion
(an adjoint of β, L17), which is not built.

- β = 1 gives the bits of the plain model, an expression and the same
  values as arrays give the same bits, and a momentum correction gives the
  bits of the same body force (`tests/corrections.rs`).
- β multiplies the production of k only, including the wall production of
  the wall functions; `k`, `omega` or `epsilon` add a source per unit mass
  to their equation, `momentum` a body force (N/m³).
- Wrong use ends in COR001: corrections on a laminar case, β < 0, an ε
  source on a k-ω model, a field missing from the file.

| | |
|---|---|
| Code | `crates/foehncraft-flow/src/corrections.rs`; the production multiplier in `turbulence/mod.rs`; session fields `beta`, `source_k`, `source_omega`/`source_epsilon`, `source_momentum_x/y/z` |
| Case file | `flow/diffuser_sst_corrected.toml` (the diffuser of `flow/diffuser_sst.toml` with `[corrections]`) |
| Figure | `tools/plot/correction_fields.py` |
| Recipe | [388b](../recipes/turbulence.md#correction-fields) |

```
target/release/foehn flow examples/cases/flow/diffuser_sst_corrected.toml --out output/diffuser_beta
python3 -m tools.plot.correction_fields docs/figures/gallery/correction_fields_diffuser.png
```

[↑ back to top](#turbulence-models)

---

<a id="field-inversion"></a>
## 388d. Field inversion without an adjoint: β of SST on the backward-facing step from measurements

<img src="../figures/gallery/inversion_backstep_sst.png" alt="Backward-facing step, k-omega SST. Top: the conditioned correction field beta found by ensemble Kalman inversion behind the step, about 2 in the shear layer from x = 4 to 14 H at y about 1.5 H, about 0.5 in a band inside the bubble at y = 0.2 H around x = 6 H, below 1 at the top of the early shear layer, and 1 at the wall; markers of the reattachment of the experiment at 6.26 H, of plain SST at 6.76 H and of SST with beta at 6.01 H. Middle: skin friction and wall pressure of the lower wall, experiment, SST and SST with beta, and the misfit falling to 0.96 over six iterations. Bottom: velocity profiles at x/H = 1, 4, 6 and 10; with beta the profiles at 6 and 10 H move onto the measurements" width="1650" height="1056">

**A correction field from data, with no adjoint.** Gallery 388b puts a
correction field β on the production of k by hand. Here it is found
from measurements with an ensemble Kalman inversion (D167,
`foehncraft.inversion`). β comes from a smooth random field f behind the
step: 20 Karhunen–Loève modes of a squared-exponential covariance, with
correlation lengths 2 H along the flow and 0.5 H across it, a standard
deviation of 0.5, and a taper to β = 1 at the edge of 0 < x < 14 H,
y < 2.5 H. Twenty members are run as flow sessions (D105). Each one
starts from the snapshot of the converged plain SST and advances 200
iterations with its β. The members are then moved together towards the
data by the Kalman gain that the ensemble estimates (Iglesias, Law &
Stuart 2013; Zhang, Xiao, Luo & He 2022). The data are those of Driver &
Seegmiller (1985), already in the repository for gallery 89:

- 18 values of C_f and 26 of C_p on the lower wall;
- 84 points of u/U_ref at x/H = 1, 4, 6 and 10.

Noise: the stated uncertainty of the experiment for C_f, 0.02 for C_p,
0.03 for u.

**Conditioning (L37).** A first, plain inversion fitted the data in an
unphysical way: β fell below 0.1 in a thin layer on the wall and rose to
4.5 in the shear layer. The result above is conditioned in three ways:

- `condition` shields the wall layer: f is zero within 0.05 H of the
  wall and reaches full strength at 0.3 H, so the near-wall behaviour of
  SST stays as it is.
- `bounded_exp` keeps β = exp(b tanh(f/b)) between 0.4 and 2.5.
- `balanced_noise` gives the three groups (C_f, C_p, profiles) the same
  weight, so the 84 profile points no longer dominate the fit.

| | SST | plain inversion | conditioned inversion | experiment |
|---|---|---|---|---|
| reattachment x_r / H | 6.76 | 5.88 | 6.01 | 6.26 ± 0.10 |
| misfit, C_f | 2.62 | 2.78 | 1.70 | |
| misfit, C_p | 0.98 | 1.05 | 0.58 | |
| misfit, profiles | 2.65 | 1.15 | 1.85 | |
| misfit, all 128 values | 2.40 | 1.48 | 1.65 | |
| β range | 1 | 0.08 to 4.5 | 0.44 to 2.19 | |

The misfit is the RMS of the residuals divided by the measured noise,
without the balancing.

With the conditions, C_f and C_p are now the closest of the three, in
the bubble as well as in the recovery. The profiles are fitted less
tightly than in the plain run, but without its near-wall backflow
artefact at x = 1 H. Reattachment moves from 8 % too late to 4 % too
early.

β reads as a model statement: about 2 in the separated shear layer, where
SST is known to give too little turbulent shear stress (its stress
limiter), and below 1 at the top of the early shear layer and in a band
inside the bubble. The six iterations take 140 session runs, 57 minutes
on one core.

The β of one case does not carry over to another flow. That needs the
expressions of the flow features that L37 fits to such fields, and a
held-out check (D165). The run with `--no-condition` reproduces the plain
inversion.

- The β runs on to 800 iterations for the final numbers. Its reattachment
  then moves by less than 0.01 H from the value after 200, so the short
  member runs were converged enough.
- The observations come from the cell fields of the session:
  - the wall shear from the first cell, ν u_P / y_P (y⁺ about 1);
  - the wall pressure from the first cell;
  - each profile from the cell column nearest its station.
- The seed (Philox generator, D47) and the whole history are written to
  `inversion.json`, so a run repeats exactly. A twin test recovers a known
  β of a turbulent cavity from its own data (`python/tests/test_inversion.py`).

| | |
|---|---|
| Code | `python/foehncraft/inversion.py` (`eki`, `RandomField`), on the session tools `flow.session.*` and the correction field `beta` (D104) |
| Case file | `flow/backstep_validation.toml` with k-ω SST (the switches of `examples/studies/backstep_validation.py`), data `examples/studies/backstep/data` |
| Script | `examples/python/inversion_backstep_sst.py` (`--redraw` draws the figure of a finished run again) |
| Recipe | [388d](../recipes/turbulence.md#field-inversion) |

```
pip install ./python
python examples/python/inversion_backstep_sst.py --out output/inversion_backstep \
    --image docs/figures/gallery/inversion_backstep_sst.png
```

[↑ back to top](#turbulence-models)

---

<a id="ubend"></a>
## 204. U-bend of Rc/H = 1: separation behind a 180° turn, three meshes with GCI, sharp edges

<img src="../figures/gallery/ubend_sst.png" alt="Turbulent flow through a two-dimensional U-duct with a centreline radius of one duct height, k-omega SST, coarse mesh, drawn with the flow entering at the upper left and leaving at the lower left. Top: speed, accelerated along the inner wall of the turn and a thin slow region on the inner wall behind the turn where the flow separates; the fast flow is pushed to the outer wall of the outlet leg. Middle: turbulent viscosity ratio, largest in the shear layer above the separated region. Bottom: wall pressure coefficient along the inner and the outer wall, a suction of minus 2.5 on the inner wall in the turn and a rise to plus 0.5 on the outer wall" width="800" height="656">

The field images are drawn as in the literature, with the flow entering at
the upper left and leaving at the lower left: the y axis points down, so
the coordinates are those of the case file and the mesh.

The fourth general-purpose internal flow of D45 (stage 8): the
two-dimensional U-duct of Monson, Seegmiller & McConnaughey (1990, AIAA
90-1484), a 180° turn of **centreline radius Rc = H** (Rc/H = 1: inner wall
radius 0.5 H, outer 1.5 H), at **Re_b = U_b H/ν = 10⁵**, the lower of the
two Reynolds numbers of the experiment (U_b = 1 m/s, H = 1 m,
ν = 10⁻⁵ m²/s). The lengths of the legs are our choice: 6 H upstream and
20 H downstream (the experiment has about 14 H downstream; the outlet is
kept further from the separation). The inlet takes the **developed
profile of a periodic channel run** at the same Re_b
(`ubend_channel_profile.toml`, SST, velocity, k and ω written to
`ubend_inlet_profile.csv` by `examples/studies/ubend_inlet_profile.py`).
k-ω SST with the low-Re treatment on structured quadrilaterals that follow
the centreline (`examples/meshes/ubend.py`: 96 cells uniform in angle over
the turn on level 0, the leg cells next to the turn as long as the turn
cells, tanh grading across the duct; mean first-cell y⁺ 1.8 to 1.9 on
level 0, about 0.9 and 0.45 on levels 1 and 2). C_p = (p − p_ref)/½ρU_b²
with p_ref the outer-wall pressure 2 H before the turn.

The run follows the diffuser (gallery 199): **potential-flow start**,
first-order upwind for 200 iterations, then linear upwind
(`[[schedule]]`), SIMPLEC at relaxation 0.8. On level 0 (8 832 cells) it
converges to 10⁻⁷ in 499 iterations. The flow accelerates round the inner
wall (C_p −2.5 at 90°), meets the adverse pressure gradient of the second
half of the turn and **separates from the inner wall at θ = 138°**; the
bubble closes 2.3 H behind the turn. The fast flow leaves the turn along
the outer wall of the outlet leg and needs about 10 H to spread over the
duct again.

**Three meshes** (every interval halved; `examples/studies/ubend_gci.py`,
GCI after Celik et al. 2008, ratio 2):

| Quantity | 8 832 cells | 35 328 | 141 312 | order | GCI_fine |
|---|---|---|---|---|---|
| separation θ (deg) | 138.42 | 139.42 | 139.78 | 1.45 | 0.19 % (extrapolated 140.0) |
| reattachment, H behind the turn | 2.318 | 2.189 | 2.192 | oscillatory | 2.9 % |
| C_p inner wall, 90° | −2.5251 | −2.5264 | −2.5280 | (0.39) | 0.27 % |
| C_p outer wall, 90° | 0.5076 | 0.5128 | 0.5135 | 2.84 | 0.03 % |
| C_p outer wall, 10 H behind the turn | −0.4744 | −0.4481 | −0.4448 | 2.99 | 0.13 % |
| iterations to 10⁻⁷ | 499 | 1 006 | 3 541 | | |

The separation angle and the outer-wall pressures converge monotonically
near second order. The reattachment point changes by 0.003 H between
levels 1 and 2 after a step of 0.13 H from level 0; Celik's method calls
that oscillatory and gives the 2.9 % from the range. The inner-wall C_p at
90° changes by 0.1 % over the three meshes with no clear order.

**Curvature correction.** With `turbulence.curvature_correction = true`
(Smirnov & Menter 2009, gallery 113) the bubble grows: on level 1 the flow
separates at 127.5° instead of 139.4° and reattaches 2.57 H behind the
turn instead of 2.19 H (level 0: 125.2° and 2.77 H). The correction
lowers the turbulence on the convex inner wall, which is what it is built
for; which of the two is closer to the experiment is open until the
comparison with the measurements is made (below). On these one-layer 2D
meshes the operator check of the correction (D236) reports `MESH005` on
every cell: the quadratic fit of the velocity Hessian is rank deficient in
z. The run is not affected in-plane, but the check is a false alarm for 2D
meshes (a gap, docs/verification/status.md).

<img src="../figures/gallery/ubend_friction.png" alt="Skin friction along the inner wall from 1 H before the end of the turn to 5 H behind it. The rounded bend on three meshes (blue lines, nearly on top of each other) turns negative at about minus 0.35 H in the turn and positive again at about 2.2 H behind the turn. The curvature correction (orange, dashed) turns negative earlier and positive later at 2.6 H. The sharp-edged duct (red) is negative along the divider end, has a spike at the corner and stays negative to 2.9 H" width="800" height="336">

**Sharp edges** (`ubend_sst_sharp.toml`, mesh `ubend.py --sharp`). The
same duct with a square divider end at x = 0 and a square end wall at
x = H (a turn gap of H): two convex and two concave kinks. Cartesian cells
on a tensor grid; the cells of the turn gap are clustered towards the
divider end and the end wall like the cells across the duct, so the cells
at the kinks are square (12 624 cells on level 0). Two settings differ
from the rounded case, each found by a run that failed:

- relaxation 0.8 from the start diverged in 10 iterations at the concave
  corners of the end wall; the case starts at 0.5;
- the switch to linear upwind at iteration 201 together with relaxation
  0.8 diverged behind the divider end; the case switches the scheme at
  iteration 601 and the relaxation to 0.8 at 1 201. At 0.5 throughout,
  level 1 drifted slowly (the bubble still growing at 6 000 iterations,
  residual 2·10⁻⁵); with the raise it converges in 5 964.

The flow separates at the first corner of the divider end and the reverse
flow covers the divider end and the divider behind it; the main bubble
on the outlet side closes 3.05 H and 2.89 H behind the divider end on
levels 0 and 1 (2 479 and 5 964 iterations). C_p at the middle of the end
wall is −0.80 and −0.81, and 10 H behind the turn −1.06 and −1.04: the
sharp turn loses more than twice the pressure of the rounded one (−0.44).

Three meshes with sharp edges (`ubend_gci.py --sharp`):

| Quantity | 12 624 cells | 50 400 | 201 600 | order | GCI_fine |
|---|---|---|---|---|---|
| reattachment, H behind the divider end | 3.046 | 2.891 | 2.846 | 1.76 | 0.85 % (extrapolated 2.83) |
| C_p divider end, middle | −3.4709 | −3.4457 | −3.4642 | oscillatory | 0.36 % |
| C_p end wall, middle | −0.8021 | −0.8059 | −0.8059 | 5.6 | below 0.01 % |
| C_p outer wall, 10 H behind the turn | −1.0628 | −1.0429 | −0.9946 | (divergent) | 4.3 % |
| iterations | 2 479 | 5 964 | 8 000 (limit) | | |

**Level 2 did not converge within its limit of 8 000 iterations**: the
residual fell slowly (to 3·10⁻⁶) and the probe in the bubble was still
rising (u from 0.19 to 0.23 between 5 000 and 8 000 iterations). The
level-2 values are therefore provisional; the pressure 10 H behind the turn
moved most (4.6 % from level 1) and its order is not meaningful. Running
past 10 000 iterations is against the run rules (AGENTS.md); a faster
route to the steady state of the sharp turn on fine meshes (a transient
run from the level-2 state, or a stronger start) is open.

<img src="../figures/gallery/ubend_sharp.png" alt="The same duct with sharp edges, coarse mesh, flow in at the upper left and out at the lower left. Top: speed; the flow turns in a jet around the square divider end, with slow corner vortices at the end wall and a long separated region on the divider behind the turn. Middle: turbulent viscosity ratio, large in the shear layers of the separated regions. Bottom: wall pressure coefficient along the inner and the outer wall, a suction of minus 3.5 on the divider end and a loss of about minus 1.05 behind the turn" width="800" height="656">

- **There is no comparison with the measurements of Monson et al.**
  (owner decision 2026-11-22: GCI first, reference later, D201); the
  measured wall pressures and the separation of the experiment are in the
  AIAA paper, which was not available. The case is grid-studied, not
  validated. The Re_b = 10⁶ case of the experiment is not run yet (wall
  cells about ten times thinner).

| | |
|---|---|
| Code | no new solver code: SU2 reader, SST low-Re (D130), the momentum scheme and relaxation on a schedule (gallery 199), table inlet from a periodic channel |
| Case file | `flow/ubend_sst.toml` (mesh `meshes/ubend_coarse.su2`), `flow/ubend_sst_sharp.toml` (mesh `meshes/ubend_sharp_coarse.su2`), `flow/ubend_channel_profile.toml` (inlet table) |
| Study | `examples/studies/ubend_gci.py` (levels 0 to 2, `--sharp` for the sharp edges); figures `tools/plot/ubend_chart.py`, `tools/plot/ubend_friction.py` |
| Recipe | [204](../recipes/turbulence.md#ubend) |

```
python3 examples/meshes/ubend.py examples/meshes/ubend_coarse.su2 --level 0
target/release/foehn flow examples/cases/flow/ubend_sst.toml --out output/ubend
python3 examples/studies/ubend_gci.py output/ubend_gci
python3 -m tools.plot.ubend_chart docs/figures/gallery/ubend_sst.png
```

[↑ back to top](#turbulence-models)

---
