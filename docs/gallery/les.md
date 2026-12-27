# Large-eddy simulation

Part of the [Example gallery](../gallery.md): large-eddy and hybrid RANS-LES
simulation, from the low-dissipation numerics to subgrid models, statistics,
hybrid models, inflow turbulence and wall models (step 37, [stages LES0 to LES8](../requirements/step37-les-scale-resolving.md);
keys on the [key page](../cases/flow-keys.md#les-numerics)).

| # | Example | Stage | Feature |
|---|---|---|---|
| 479a | [Where the kinetic energy goes in an inviscid vortex](#les-numerics) | LES0a | `[solver.momentum] kinetic_energy_preserving`, `[solver] rhie_chow = "transient"`, the kinetic-energy ledger as the measure |
| 479b | [Four subgrid models on the Taylor–Green vortex at Re 1 600](#les-subgrid) | LES1 (D481) | `[les]` (`model` sigma, wale, vreman, amd, none; `constant`; `filter_width` cube-root, max-extent, face-distance), fields `nu_sgs`, `filter_width`, `sgs_viscosity_ratio`, ledger column `subgrid_dissipation`, LES001, `tools/check/les_subgrid.py` |
| 479c | [A wall-resolved channel LES and its statistics over the homogeneous planes](#les-statistics) | LES2 | `[output.statistics] homogeneous`, `spectra`; `statistics_profile.csv`, `statistics_spectra_<axis>.csv`, `statistics_correlation_<axis>.csv`; `tools/check/les_statistics.py` |
| 479d | [Hybrid RANS-LES of a channel at Re_τ 1 000: DDES and IDDES](#les-hybrid) | LES3 (D482) | `[turbulence.hybrid]` (`model` ddes, iddes, shielded-sigma; `length` max-extent, sla), fields `les_region`, `hybrid_length`; `tools/check/les_hybrid.py` |
| 479e | [Synthetic turbulence at a velocity inlet](#les-inflow) | LES4 | `[[synthetic_inflow]]` (`reynolds_stress`, `length_scale`, `method` divergence-free, sem; `eddies`, `seed`), LES002; `tools/check/les_inflow.py` |
| 479f | [Wall-modelled LES of a channel at Re_τ 1 000](#les-wall-model) | LES5 (D484) | `[les.wall_model]` (`boundaries`, `exchange_layer`, `time_filter`, `tssc`, `tssc_average`), LES001; `tools/check/les_wall_model.py` |
| 479g | [Explicit Runge–Kutta steps against Crank–Nicolson](#les-time) | LES7 (D483) | `[time] scheme = "rk3"`, LES003; `tools/check/les_time.py` |
| 479h | [Thermal mixing in a T-junction](#les-tjunction) | LES8 | the pieces of step 37 together on polyhedra: `[les]` with energy, `[[synthetic_inflow]]`, `scheme = "rk3"`, `[output.statistics]`; `tools/check/les_tjunction.py` |
| 479i | [Kinetic-energy-preserving LES on polyhedra: where the energy came from](#les-blend) | D174 | `[solver.momentum] blending` (`constant`, `mesh-quality`, `wiggle`, `mesh-quality-wiggle`), `blending_upwind`, the Gauss pressure gradient for `kinetic_energy_preserving` on skewed meshes; `tools/check/les_blend.py` |
| 479j | [The wall heat flux of a wall-modelled LES, also at high Pr](#les-thermal-wall) | D172, D173 | the heat flux of `[les.wall_model]` walls from the exchange point; `wall_function = "integrated"`, `"integrated-van-driest"`; `turbulent_prandtl_model = "kays-crawford-hp"`, `"kays-crawford-hp-2016"`; `tools/check/les_thermal_wall.py` |
| 479k | [LES on ranks, and the subgrid model as a device kernel](#les-ranks) | LES6 | `[run] rank_count` / `foehn flow --ranks N` with `[les]`, `[les.wall_model]`, `[[synthetic_inflow]]` and `[turbulence.hybrid]`; kernels `sgs_cells`, `sgs_faces`; `tools/check/les_ranks.py` |
| 479l | [Runge–Kutta steps past the diffusion limit of a wall-resolved mesh](#les-imex) | LES7 (D483) | `[time] scheme = "rk3-imex"`; `tools/check/les_imex.py` |
| 479m | [A free jet fed by synthetic turbulence](#les-jet) | LES8 | `[[synthetic_inflow]]` on a nozzle cut out of a generated box (`remove`), pressure openings for the entrained air, `blending = "wiggle"`, `[output.statistics]`; `tools/check/les_jet.py` |
| 479n | [A periodic channel LES on three ranks](#les-ranks-periodic) | MPI step W10 | `[run] rank_count` / `foehn flow --ranks N` on meshes with periodic pairs (the pairs cut by the partition, the mass flow held as an exact sum over the ranks); `tools/check/ranks_periodic.py` |
| 479o | [The subgrid model finds its own coefficient](#les-dynamic) | item 7 (P17) | `[les.dynamic]` (`averaging` lagrangian, volume, planes, local; `homogeneous`, `filter_ratio`, `max_coefficient`, `lagrangian_theta`), `[les] model = "smagorinsky"`, field `sgs_dynamic_coefficient`, restart datasets `les_dynamic_lm`, `les_dynamic_mm`, kernels `sgs_dyn_*`; `tools/check/les_dynamic.py` |
| 479p | [The grey area of DDES behind a backward-facing step](#les-grey-area) | LES3 (D482), item 7 | `[turbulence.hybrid] length` max-extent against sla on a separated shear layer, inlet `profile = "table"` with `u_n`, `k`, `omega` from a 2D RANS precursor, `[output.statistics] homogeneous = ["z"]`; `tools/check/les_grey_area.py` |
| 507 | [Two fluids that mix, a dam that breaks onto a box, a jet that plunges into a pool](#les-vof) | LM3 of [step 38](../requirements/step38-les-multiphase.md) (D490, D491, D493, D496) | `[les]` with `[vof]`, `[les.interface]` (`volume_fraction_flux`, `surface_tension`, `damping`, `central_blending`), `model = "k-equation"`, `[[vof.gauge]]`, `[vof.inflow]` as an expression, `foehn call post.apriori`, LIM012; `tools/check/les_vof.py` |
| 522 | [Which closure for two fluids, on meshes two to six times too coarse](#les-vof-closures) | LM5 of [step 38](../requirements/step38-les-multiphase.md) (D490) | `foehn call post.aposteriori`, `les_vof_decaying_turbulence.toml`; `tools/check/les_vof_closures.py` |

---

<a id="les-numerics"></a>
## 479a. Where the kinetic energy goes in an inviscid vortex

<img src="../figures/gallery/les_taylor_green_energy.png" alt="Two bar charts on logarithmic axes for five runs of an inviscid 3D Taylor-Green vortex. Left, the numerical dissipation of the convective scheme: linear upwind 0.35 W, bounded central 0.09 W, kinetic-energy-preserving 0.0017 W, with the transient Rhie-Chow form 0.0007 W and at half the step 0.0002 W. Right, the numerical dissipation of the pressure coupling: 0.54, 0.53 and 0.52 W for the first three, 0.08 W and 0.04 W for the last two." width="1760" height="672">

An inviscid vortex in a periodic box keeps its kinetic energy, so every loss
the energy ledger shows is numerical, and the ledger splits it by source: the
convection scheme and the pressure coupling. In large-eddy simulation the
numerical dissipation must stay well below the subgrid dissipation, so both
parts matter.

Two options of LES0a ([D487](../requirements/step37-les-scale-resolving.md#2-decisions)):

- `kinetic_energy_preserving = true` (with `scheme = "central"`) takes the
  arithmetic face value ½ (u_P + u_N) with no gradient correction, no limiter
  and no bounding. The scheme part of the dissipation falls by a factor of 54
  against the bounded central scheme and 210 against linear upwind (24³ cells,
  Crank–Nicolson, t = 0 to 2 s).
- `rhie_chow = "transient"` removes the old-level term of D27, which keeps the
  pressure smoothing at its steady size whatever the step. The pressure part
  falls from 0.52 W to 0.080 W at Δt = 0.05 and to 0.043 W at Δt = 0.025 (the
  box loses 2.5 %, 0.39 % and 0.21 % of its energy). The default keeps D27, so
  RANS and steady results do not change; the transient form is for LES, where
  a steady state does not exist.

| Run (Δt 0.05) | scheme part (W) | pressure part (W) | energy lost |
|---|---|---|---|
| linear upwind | 0.349 | 0.544 | 3.76 % |
| bounded central | 0.090 | 0.532 | 2.76 % |
| kinetic-energy-preserving | 0.0017 | 0.522 | 2.46 % |
| + transient Rhie–Chow | 0.0007 | 0.080 | 0.39 % |
| same, Δt 0.025 | 0.0002 | 0.043 | 0.21 % |

Run `python3 tools/check/les0_numerics.py` (about 1 minute); case
[`les_taylor_green_3d_kep.toml`](../cases/flow.md#transient-flow). Not yet in
LES0a: the per-face blending field (D174). The filter width, the subgrid
terms of the ledger and the viscous Taylor–Green at Re 1 600 came with LES1
([479b](#les-subgrid)).

---

<a id="les-subgrid"></a>
## 479b. Four subgrid models on the Taylor–Green vortex at Re 1 600

<img src="../figures/gallery/les_channel_fields.png" alt="Two colour maps of the channel LES at Re_tau 180 with the sigma model. Top, the streamwise velocity on a wall-parallel plane at y+ about 15: long low-speed streaks in blue and high-speed streaks in red, stretched along x, about 100 wall units apart. Bottom, the ratio of the subgrid to the molecular viscosity on a cross-section through the channel: zero at both walls, patches up to about 1.5 in the outer layer where the resolved gradients are strongest." width="1920" height="1632">

<img src="../figures/gallery/les_taylor_green_subgrid.png" alt="Left, the total dissipation rate minus dK/dt per unit volume against time for five 32 cubed runs: sigma, WALE, Vreman and AMD peak between 0.0112 and 0.0119, sigma, Vreman and AMD near t = 6.3 and WALE at t = 8.3; the run without a model peaks at 0.0106 at t = 8.6; a black star marks the DNS peak 0.0127 at t = 9. Right, a stacked area chart of the sigma run: the subgrid dissipation is the largest part, then the resolved viscous part, with a thin band of numerical dissipation on top." width="1840" height="704">

The Taylor–Green vortex of [479a](#les-numerics), now with the viscosity of
Re = 1 600: the vortex sheets roll up, stretch and break down into
turbulence, and the dissipation rate −dK/dt rises to a peak of 0.0127 per
unit volume near t = 9 (the DNS of Brachet et al. 1983, the reference of the
high-order workshops). On 32³ cells the smallest scales are not resolved:
`[les]` adds a subgrid viscosity ν_sgs from the resolved velocity gradient
and the filter width, every outer iteration, to the face viscosity of the
momentum rows. Four equation-free models are in ([D481](../requirements/step37-les-scale-resolving.md#2-decisions)):

| Model | Constant | Vanishes in | Peak −dK/dt (32³) | at t | subgrid / numerical at the peak |
|---|---|---|---|---|---|
| `sigma` (default; Nicoud et al. 2011) | 1.35 | pure shear, solid rotation, axisymmetric expansion, at walls (ν ∝ y³) | 0.0119 (−6 %) | 6.3 | 0.0077 / 0.0019 |
| `wale` (Nicoud & Ducros 1999) | 0.325 | pure shear, at walls (y³) | 0.0112 (−12 %) | 8.3 | 0.0071 / 0.0010 |
| `vreman` (Vreman 2004) | 0.07 | pure shear (two-dimensional gradients) | 0.0118 (−7 %) | 6.4 | 0.0079 / 0.0017 |
| `amd` (Rozema et al. 2015) | 0.3 | pure shear | 0.0113 (−11 %) | 6.3 | 0.0070 / 0.0027 |
| `none` (implicit LES) | | | 0.0106 (−16 %) | 8.6 | 0 / 0.0052 |

All four models put the peak within 12 % of the DNS value; σ, Vreman and AMD
reach it early, at t ≈ 6.3, because their viscosity grows already while the
vortex is still laminar and three-dimensional; WALE is closest in time. The
kinetic-energy ledger shows what carries the cascade: with a model, the
subgrid row is four to seven times the numerical one at the peak (the
condition of an LES whose model, not its scheme, dissipates); without a
model the numerics take half of the dissipation. The kinetic-energy-preserving
convection and the transient Rhie–Chow form of [479a](#les-numerics) keep the
numerical part small.

On 64³ cells with σ the subgrid share falls to 0.0044 of 0.0102 at t = 5.5
(32³: 0.0068 of 0.0107), as the resolved field takes over.

The field picture is the plane channel of [479c](#les-statistics) with
the σ model: the subgrid viscosity vanishes at the walls by itself
(ν_sgs ∝ y³) and reaches about 1.5 ν in the outer layer (2.5 ν on the
coarser first mesh of 32 × 48 × 32 cells), so the wall-resolved LES needs
no damping function.

The filter width is a field of its own (`filter_width` in the output):
`cube-root` V^{1/3} (default), `max-extent` the largest face-normal distance
of the cell, or `face-distance` the area-weighted rms of the face-normal
distances. On the cubes of this box all three are 2π/32. The output also has
`nu_sgs` and `sgs_viscosity_ratio` (ν_sgs/ν), and `balance.csv` the column
`subgrid_dissipation`: the part of the viscous dissipation of the discrete
viscous operator that the subgrid viscosity makes.

Run `python3 tools/check/les_subgrid.py` (about 20 minutes: five runs of
about 3 minutes, the bands against the DNS peak); case
[`les_taylor_green_re1600.toml`](../cases/flow.md#transient-flow), recipe
[479b](../recipes/les.md#les-subgrid).

* **Not yet.** The subgrid scalar flux (energy, species and scalars are
  refused with `[les]`, LES001), dynamic procedures, hybrid RANS-LES (LES3),
  wall models (LES5), ranks and GPU (LES6). The models run on the host
  between the gradients and the momentum rows: one download of the velocity
  gradient per outer iteration.
* **Coarse.** 32³ is the coarsest LES of this case in the literature; the
  64³ run shows the trend, a 128³ run waits for faster hardware. The 64³ σ
  run peaks at 0.0102 already at t = 5.5 and stays near 0.010 to t = 8: it
  does not reproduce the DNS peak at t = 9.

---

<a id="les-statistics"></a>
## 479c. A wall-resolved channel LES and its statistics over the homogeneous planes

<img src="../figures/gallery/les_channel_fields.png" alt="Two colour maps of the channel LES at Re_tau 180 with the sigma model on 48 x 48 x 48 cells. Top, the streamwise velocity on a wall-parallel plane at y+ about 15: long low-speed streaks in blue and high-speed streaks in red, stretched along x and about 0.5 apart in z. Bottom, the ratio of the subgrid to the molecular viscosity on a cross-section through the channel: zero at both walls, patches up to about 1.5 in the outer layer." width="1920" height="1632">

<img src="../figures/gallery/les_channel_statistics.png" alt="Three charts of the channel LES. Left, U+ against y+ on a logarithmic axis: the points of 48 x 48 x 48 cells (blue, Re_tau 170) follow U+ = y+ below y+ 5 and lie 1.0 to 1.3 above the log law 2.5 ln y+ + 5.5 between y+ 30 and 100; the points of 32 x 48 x 32 cells (grey, Re_tau 165 (−9 %)) lie higher. Middle, the resolved rms of u, v, w and the Reynolds shear stress against y+: u_rms+ peaks at 2.87 near y+ 14 (grey dashes: 3.09 on the coarser mesh), minus u'v'+ peaks at 0.67 near y+ 34. Right, the plane-averaged spectra of u along x and z on logarithmic axes, falling by about six decades along x." width="2400" height="736">

A plane channel between two walls is homogeneous in the streamwise and
spanwise directions, so a statistic converges much faster when it is
averaged over the planes y = const as well as in time. LES2 adds this to
`[output.statistics]`: `homogeneous = ["x", "z"]` groups the cells into
planes and writes the plane-time means, rms values and covariances over y
into `statistics_profile.csv` (the moments are taken about the plane-time
mean, not the mean of each cell). `spectra = true` adds the one-sided
energy spectra E_uu, E_vv, E_ww over the wavenumber and the two-point
correlations over the separation along each homogeneous direction, from a
discrete Fourier transform of every line of cells, averaged over the lines
and in time.

The case is the classical wall-resolved LES of a channel at Re_τ ≈ 180
(Re_b = 5 600): box 2π × 2 × π, 48 × 48 × 48 cells graded to the walls
(first cell at y⁺ ≈ 0.8, Δx⁺ ≈ 22, Δz⁺ ≈ 11), the bulk velocity held by
the mass flow of the periodic pair, the σ model, the explicit Runge–Kutta
step of [479g](#les-time) with Δt = 0.05 and the low-dissipation numerics
of [479a](#les-numerics). A start with streaks and streamwise vortices
breaks down into turbulence by t ≈ 50; the statistics run from t = 70 to
150 (1 600 steps; the whole run of 3 000 steps took 86 minutes on two
cores beside another run).

| Quantity | LES 48 × 48 × 48, rk3 | 32 × 48 × 32, Crank–Nicolson (first version) | 32 × 48 × 32, rk3 | Reference | Band of the check |
|---|---|---|---|---|---|
| Re_τ from the wall gradient | 170 (−7 %) | 163 (−10 %) | 165 (−9 %) | 182 (Dean 1978) | 12 % |
| U⁺ = y⁺ below y⁺ 3 | within 1.2 % | within 0.7 % | within 1.2 % | exact | 10 % |
| U⁺ against 2.5 ln y⁺ + 5.5, 30 < y⁺ < 100 | 1.0 to 1.26 above: met | 1.5 to 2.24 above: **not met** | 1.3 to 1.91 above: met | log law | 2 |
| peak u_rms⁺ | 2.87 at y⁺ 14.0 | 3.16 at y⁺ 16.5 | 3.09 at y⁺ 16.7 | 2.6 at y⁺ ≈ 15 (DNS, Moser, Kim & Mansour 1999) | 2.2 to 3.6 at 8 < y⁺ < 30 |
| total stress ν dU/dy − ⟨u'v'⟩ against u_τ² (1 − y/δ) | within 0.025 u_τ² | within 0.018 u_τ² | within 0.043 u_τ² | exact for the mean | 0.10 |
| fall of E_uu(k_x) to the last wavenumber | 9·10⁵ | 4·10⁵ | 2·10⁵ | | 10² |
| wall time | 86 min on 2 cores (beside a run) | 81 min on 4 cores (beside runs) | 32 min on 4 cores | | |

The mean flow carries the known errors of an LES whose cells are too long
for the near-wall streaks: the wall stress comes out low, the profile above
the buffer layer is shifted up and the streamwise fluctuations are too
strong. On 32 × 48 × 32 cells (Δx⁺ ≈ 36, Δz⁺ ≈ 18) the shift reached 2.24
and missed the band; 48 × 48 × 48 cells bring Re_τ closer (−7 % against
−10 %), the shift down to 1.26 and the peak of u_rms⁺ to within 10 % of the
DNS. The third column, the coarse mesh with the step and the statistics
window of the fine run, lands just inside the band (1.91): the step or the
shorter, earlier window moved the shift by 0.3, the finer mesh by a further
0.65, and only the finer mesh brings Re_τ and the fluctuations closer. The
total stress is
the check of the statistics themselves: in a developed channel it must
fall linearly from u_τ² at the wall to zero at the centre, and the resolved
and viscous parts together do so within 3 %. The spanwise spectrum is
flatter than the streamwise one: the streaks are long along x and narrow
along z.

Run `python3 tools/check/les_statistics.py` (a short run that writes all
files, about 5 minutes with the unit tests after the build); with `--output
output/les_channel_re180` it checks a full run against the bands above and
`--figure PREFIX` draws these pictures (`--compare DIR` adds a second run
to the chart). Case
[`les_channel_re180.toml`](../cases/flow.md#transient-flow), recipe
[479c](../recipes/les.md#les-statistics), keys on the
[key page](../cases/flow-keys.md#les-statistics).

* **Not yet.** A stop on the convergence of the statistics with a JSON
  verdict for agents, homogeneous averaging on unstructured meshes (the
  cells must form equally spaced lines), Re_τ 395 and a mesh fine enough
  for the DNS values of the fluctuations (they wait for faster hardware).

---

<a id="les-hybrid"></a>
## 479d. Hybrid RANS-LES of a channel at Re_τ 1 000: DDES and IDDES

<img src="../figures/gallery/les_hybrid_channel_fields.png" alt="Two colour maps of a cross-section through the IDDES channel at Re_tau 1000. Top, the streamwise velocity: a thin slow layer at each wall and large turbulent bulges of fast and slower fluid in the core. Bottom, the les_region field: dark blue (RANS) in a layer of about 0.15 to 0.3 half-heights at each wall with a wavy edge, yellow (LES) in the whole core." width="1920" height="1152">

<img src="../figures/gallery/les_hybrid_channel_profiles.png" alt="Left, U+ against y+ on a logarithmic axis for IDDES (blue, Re_tau 965) and DDES (red, Re_tau 1021): both follow the near-wall profile; IDDES lies on the log law from y+ 100 and up to 0.9 above it further out, DDES 0.5 to 0.7 below it. Right, the resolved rms of u and the resolved shear stress against y over the half-height: IDDES has u_rms+ up to 2.4 and minus u'v'+ up to 0.67, DDES almost none (u_rms+ below 0.4, shear stress zero)." width="1920" height="736">

On a mesh far too coarse for a wall-resolved LES, a hybrid model keeps a
RANS model in the wall layer and resolves the turbulence away from it.
`[turbulence.hybrid]` is an option of k-ω SST
([D482](../requirements/step37-les-scale-resolving.md#2-decisions)): the
destruction of k is multiplied by l_RANS/l_hybrid, with the hybrid length
of SST-DDES (Gritskevich, Garbaruk, Schütze & Menter 2012) or of IDDES
(Shur, Spalart, Strelets & Travin 2008, with its wall-modelled LES branch),
or with `shielded-sigma`, our blend of the stresses
ν_t = (1 − f_d) ν_SST + f_d ν_σ under the DDES shield f_d. `length = "sla"`
takes the shear-layer-adapted length Δ_SLA of Shur et al. (2015) against
the grey area of free shear layers. The field `les_region` shows where the
model resolves (1) and where it is RANS (0).

The channel at Re_τ ≈ 1 000 (Re_b = 40 000) on 32 × 48 × 24 cells
(Δx⁺ ≈ 200, Δz⁺ ≈ 130, first cell at y⁺ ≈ 1), statistics from t = 80 to
160 (66 minutes per run on two cores):

| Model | Re_τ (Dean 1 016) | U⁺ against the log law, 50 < y⁺ < 500 | resolved −u'v'⁺, peak |
|---|---|---|---|
| IDDES | 965 (−5 %) | within 0.86 (mean +0.25) | 0.67 |
| DDES | 1 021 (+0 %) | within 1.17 (mean −0.74) | 0.008 |

IDDES does what it is for: the RANS layer ends at y ≈ 0.15 to 0.3 δ with a
wavy edge, the outer layer is resolved and carries two thirds of the shear
stress, and the mean profile follows the log law. DDES keeps the whole
attached boundary layer shielded, as its shield is designed to do: the run
is in effect a steady SST solution with almost no resolved turbulence. Its
wall stress is then that of SST, which is good in a channel, but nothing is
resolved. Use DDES for separated flows, and IDDES where attached boundary
layers should be resolved.

Run `python3 tools/check/les_hybrid.py` (kernel tests, two refusals and
short runs of IDDES, DDES with Δ_SLA and shielded-sigma, about 3 minutes);
`--output IDDES_DIR DDES_DIR` checks full runs against the bands (IDDES:
Re_τ within 15 % of Dean, U⁺ within 2 of the log law) and `--figure PREFIX`
draws these pictures. Case
[`les_channel_iddes_re1000.toml`](../cases/flow.md#transient-flow), recipe
[479d](../recipes/les.md#les-hybrid), keys on the
[key page](../cases/flow-keys.md#les-hybrid).

* **Not yet.** Shielded-sigma in a separated flow (Δ_SLA against the grey
  area behind a backward-facing step is [479p](#les-grey-area)), synthetic
  turbulence at the RANS-LES interface of an inlet (LES4 has it at inlets of
  a pure LES), the GPU (ranks: [479k](#les-ranks)).

---

<a id="les-inflow"></a>
## 479e. Synthetic turbulence at a velocity inlet

<img src="../figures/gallery/les_synthetic_inflow_fields.png" alt="Two colour maps of the plane y = 0.47 of a box four units long and one wide, the inlet on the left. Top, the streamwise velocity in a red-yellow-blue map between 0.85 and 1.25: blobs of fast and slow fluid the size of the eddies near the inlet, stretched and fading towards the outlet. Bottom, the vorticity magnitude in a magma map: bright small structures up to 4 near the inlet, darker and coarser downstream." width="1920" height="992">

<img src="../figures/gallery/les_synthetic_inflow_decay.png" alt="Left, the rms of the three velocity components against the distance from the inlet for the divergence-free eddies (blue) and the synthetic-eddy method (red): both start near the set 0.1 marked by a dash-dot line; the divergence-free rms falls quickly to 0.075 by x = 0.5 and to 0.04 at the outlet; the SEM streamwise rms first rises to 0.107 and then falls to 0.065. Right, the rms of the pressure falling linearly from the inlet to zero at the outlet: 1.0 Pa at the inlet with SEM, 0.28 Pa with the divergence-free eddies." width="1920" height="704">

An LES with an inlet needs turbulence that enters through it; a steady
profile would take many lengths to become turbulent. `[[synthetic_inflow]]`
lays fluctuations u' on the faces of a velocity inlet every time step, on top
of the set velocity ([stage LES4](../requirements/step37-les-scale-resolving.md)).
They come from eddies of size σ that ride with the mean inflow speed through a
box around the inlet plane; an eddy that leaves the box re-enters upstream at
a new place with new signs. Positions and signs are a hash of the seed, the
eddy and the number of its passages, so a step repeated by the time-step
control and a restart see the same eddies. The Cholesky factor of the set
Reynolds stresses shapes the field (Lund, Wu & Squires 1998).

Two methods:

- `sem`, the synthetic-eddy method of Jarrin, Benhamadouche, Laurence &
  Prosser (2006): tent-shaped eddies with random signs per component. The
  field has the set stresses but is not divergence free, so the pressure
  answers it with a noise of its own.
- `divergence-free` (default): the fluctuation is the curl of a vector
  potential made of the same eddies, with the shape φ = (1 − ρ²)², scaled so
  that ⟨u*²⟩ = 1. This is our construction in the family of the
  divergence-free eddy methods; the anisotropic form of Poletto, Craft &
  Revell (2013) is not built.

The box (4 × 1 × 1, 64 × 16 × 16 cells, U = 1, ν = 10⁻⁴, σ model) takes
uu = vv = ww = 0.01 (10 % intensity) with σ = 0.15. The statistics over the
planes x = const (`homogeneous = ["y", "z"]`, t = 4 to 8) give:

| Method | rms u, v, w at the first plane (set 0.1) | mean u there | rms u at x > 3.5 / at the inlet | rms p at the inlet |
|---|---|---|---|---|
| `divergence-free` | 0.099, 0.094, 0.093 | 1.002 | 0.40 | 0.28 Pa |
| `sem` | 0.099, 0.090, 0.091 | 1.008 | 0.64 | 1.00 Pa |

Both reach the set stresses at the inlet. The SEM field puts 3.6 times the
pressure noise into the box. Its streamwise rms also first rises above the
set value behind the inlet, while the pressure removes the divergent part.
The divergence-free eddies lose a quarter of their energy within the first
half unit: the eddies are only 2.4 cells across, so the σ model and the
mesh take the smallest scales. The linear fall of the pressure rms to zero
at the outlet is the whole column of fluid following the inflow rate, which
fluctuates with the eddies.

Run `python3 tools/check/les_inflow.py` (about 3 minutes: unit tests, two
refusals, both methods; `--figure PREFIX` draws these pictures); case
[`les_synthetic_inflow_box.toml`](../cases/flow.md#transient-flow), recipe
[479e](../recipes/les.md#les-inflow), keys on the
[key page](../cases/flow-keys.md#les-inflow).

* **Not yet.** Profiles of the stresses and length scale over the inlet (from
  a table or a RANS solution), the mapping from a periodic precursor run, the
  anisotropic DFSEM, a check of the
  development length in a channel or boundary layer, ranks and GPU (LES6).

---

<a id="les-wall-model"></a>
## 479f. Wall-modelled LES of a channel at Re_τ 1 000

<img src="../figures/gallery/les_wmles_channel_fields.png" alt="Two colour maps of the streamwise velocity in the wall-modelled channel LES at Re_tau 1000. Top, the plane parallel to the wall at the exchange point (y = 0.21 half-heights): elongated streaks of fast and slow fluid along the flow. Bottom, a cross-section at constant z: slow fluid near both walls and large turbulent bulges of faster fluid in the core, on a coarse uniform mesh." width="1920" height="1472">

<img src="../figures/gallery/les_wmles_channel_profiles.png" alt="Left, U+ against y+ on a logarithmic axis: the equilibrium wall model (blue, Re_tau 1016) and the wall model with the TSSC correction (green, Re_tau 1004) lie on or just below the log law 2.5 ln y+ + 5.5 from y+ 40 to 1000; without a wall model (red, Re_tau 623) the profile lies about 13 units above it. A dashed line marks the exchange point at y+ 210. Right, the resolved rms of u against y over the half-height for the three runs, from about 2.8 at the wall cell to 0.8 at the centre; the TSSC run dips to 1.6 at the exchange layer." width="1920" height="736">

When the cells at the wall are hundreds of wall units tall, an LES cannot
resolve the wall layer, and the velocity gradient at the wall gives far too
low a wall stress. `[les.wall_model]` gives the wall stress from a wall
model instead ([D484](../requirements/step37-les-scale-resolving.md#2-decisions)):

- the equilibrium wall model: the mixing-length ODE of the stress-constant
  layer with van Driest damping, U⁺(y⁺) = ∫ dy⁺ / (1 + κ y⁺ D),
  D = (1 − e^(−y⁺/A))², κ = 0.41, A = 17, solved for u_τ by a safeguarded
  Newton iteration on the velocity of a cell away from the wall;
- the exchange point: the velocity is taken from the `exchange_layer`-th
  cell of the column above each wall face (3 here), not from the wall cell,
  against the log-layer mismatch of Kawai & Larsson (2012);
- an optional exponential time filter of that velocity (`time_filter`, the
  filter time) after Yang, Park & Moin (2017);
- `tssc = true`: our form of the total-shear-stress-conserved correction of
  Liu, Xu & Huang (2024). Running time averages per column give the total
  stress, linear from the wall stress to the LES stress at the top of the
  layer, and the subgrid viscosity below the exchange point is set so that
  resolved plus modelled stress make it up.

The wall stress enters as the viscosity of the wall face, so the momentum
equation, the force report and the ledger see it without a special path.

The channel at Re_τ ≈ 1 000 (Re_b = 40 000) on 32 × 24 × 24 uniform cells
(Δx⁺ ≈ 200, Δy⁺ ≈ 85, Δz⁺ ≈ 130), σ model, statistics from t = 80 to 160
(about 26 minutes per run on four cores). U⁺ uses the u_τ of the wall force:

| Run | Re_τ (Dean 1 016) | U⁺ against the log law, 150 < y⁺ < 600 |
|---|---|---|
| equilibrium wall model | 1 016 (+0 %) | within 0.69 (mean −0.64) |
| wall model + TSSC | 1 004 (−1 %) | within 0.69 (mean −0.44) |
| no wall model | 623 (−39 %) | 12.9 above |

Both wall-modelled runs hit Dean's wall stress and follow the log law. TSSC
lifts the outer profile by 0.2 towards the log law; its resolved u_rms dips
at the exchange layer, where the corrected subgrid viscosity damps the
resolved motion. Without a wall model the same mesh misses the wall stress
by 39 %, and the profile lies 13 units too high.

The solve for u_τ is the cost of the wall model: each guess takes the
integral U⁺(h⁺), 65 points with two exponentials each. Until #498 every
Newton step computed it twice, and the bracket could reject a converged step
and send the search away from the root. For exchange velocities from 0.6 to
1.3 U_b that took 10.5 integrals on average and 42 for the slowest face; a
GPU, which runs 32 faces in lockstep and waits for the slowest, spent 44 to
49 % of this channel in the kernel (RTX 2080, 18,432 cells). One integral
per step and the convergence test before the bracket test take 6.0 on
average and at most 6; from h⁺ = 10⁻³ to 10⁶ never more than 13 (77
before). u_τ changes by at most 1e-12 of its value, so a run of the channel
is no longer bit for bit that of an earlier version, and its statistics
agree within their scatter. Both versions of the wall model run to t = 160:
Re_τ 1 015 before and 1 013 after, with 20-unit averages between 1 010 and
1 020 in either run; U⁺ within 0.06 of each other over the profile, the log
law within 0.68 and 0.66. Ten steps take 9.1 s before and 6.4 s after on
four cores (cloud machine, mean of three). On an RTX 2080 the speed-up over
the CPU, which got faster too, rises from 4.61x to 6.63x (heated walls 4.40x
to 5.83x), and from 7.07x to 8.07x for the same channel with 262,144 cells
and 16,384 wall faces.

Run `python3 tools/check/les_wall_model.py` (kernel tests, two refusals and
short runs with and without TSSC, about 1 minute after the build);
`--output WM_DIR TSSC_DIR NOWM_DIR` checks full runs against the bands
(Re_τ within 15 % of Dean, U⁺ within 2 of the log law) and `--figure PREFIX`
draws these pictures. Case
[`les_channel_wmles_re1000.toml`](../cases/flow.md#transient-flow), recipe
[479f](../recipes/les.md#les-wall-model), keys on the
[key page](../cases/flow-keys.md#les-wall-model). The wall heat flux of the same
walls is in [479j](#les-thermal-wall).

* **Not yet.** A
  check on a separated flow, columns on general meshes (they walk through
  opposite faces of hexahedra and prisms), the wall model on several ranks
  and GPU, the filter and TSSC averages kept in the restart file (they start
  again after a restart).

---

<a id="les-time"></a>
## 479g. Explicit Runge–Kutta steps against Crank–Nicolson

<img src="../figures/gallery/les_time_rk3.png" alt="Left, the dissipation rate of the Taylor-Green vortex at Re 1600 against time for Crank-Nicolson at step 0.05 (grey) and rk3 at steps 0.05 (blue), 0.1 (green, dashed) and 0.2 (red, dotted), with the wall times in the legend; the curves rise to a peak near t 6.2, rk3 at 0.05 lies on Crank-Nicolson, the larger steps peak slightly higher; a star marks the DNS peak 0.0127 at t 9. Right, a log-log plot of the error of the kinetic energy of an advected shear wave against the time step: rk3 falls with slope 3, Crank-Nicolson with slope 2, rk3 lower at every step." width="1920" height="736">

An LES needs small steps for the time accuracy of the resolved eddies
anyway, so an implicit step with outer iterations pays for a stability it
does not use. `scheme = "rk3"`
([D483](../requirements/step37-les-scale-resolving.md#2-decisions)) takes
the three-stage, third-order strong-stability-preserving Runge–Kutta scheme
of Shu & Osher (1988) and projects every stage: the stage velocity
u = uⁿ + Δt Σ a_sj R_j (R the convection and diffusion of the earlier
stages with their own fluxes and subgrid viscosity) is made divergence free
by the pressure of the stage, solved with the PISO correctors on a momentum
matrix that holds only the time term (the explicit projection methods of
Sanderse & Koren 2012). The pressure of the last stage is pⁿ⁺¹.

**Order.** On a periodic shear wave u = sin(y − t) e^(−νt), v = 1 (32 × 32
cells, convection and diffusion without pressure), the error of the kinetic
energy at t = 2 falls with order 3.0 for rk3 and 2.0 for Crank–Nicolson,
and rk3 is the more accurate one at every step.

**Cost.** The Taylor–Green vortex at Re 1 600 of
[479b](#les-subgrid) (32³ cells, σ model), to t = 12, one core per run:

| Step | Courant number | peak −dK/dt (DNS 0.0127) | wall time |
|---|---|---|---|
| Crank–Nicolson, Δt 0.05 | 0.25 | 0.01190 at t 6.25 | 142 s |
| rk3, Δt 0.05 | 0.25 | 0.01186 at t 6.20 | 83 s |
| rk3, Δt 0.1 | 0.42 | 0.01237 at t 6.20 | 42 s |
| rk3, Δt 0.2 | 0.83 | 0.01265 at t 6.20 | 22 s |

At the same step rk3 gives the result of Crank–Nicolson for 60 % of the
time, as three stage solves cost less than the outer iterations of
Crank–Nicolson. At larger steps it stays stable, but the numerical part of
the ledger grows (the mean numerical dissipation is 1.5 and 2.1 times that
of Δt 0.05 at Δt 0.1 and 0.2). With `rhie_chow = "transient"` the pressure
smoothing scales with the step for both schemes, which is why the kinetic
energy of the vortex itself converges at first order in Δt; the shear wave
has no pressure and shows the order of the step.

Run `python3 tools/check/les_time.py` (Butcher table, a refusal, the order
study for both schemes and a short vortex against Crank–Nicolson, about
1 minute after the build); `--full` adds the four vortex runs and
`--figure PATH` draws this chart. Case
[`les_taylor_green_rk3.toml`](../cases/flow.md#transient-flow), recipe
[479g](../recipes/les.md#les-time), key `time.scheme` on the
[key page](../cases/flow-keys.md).

* **Not yet.** Time-dependent boundary values per stage, rk3 with RANS,
  multiphase or variable density, a step size from the diffusion number, a
  GPU measurement. The IMEX variant for wall-resolved meshes, whose
  diffusion number limits the explicit step, is [479l](#les-imex).

---

<a id="les-tjunction"></a>
## 479h. Thermal mixing in a T-junction

<img src="../figures/gallery/les_tjunction_thermal_mixing.png" alt="Three colour maps of the plane through the axes of a T-junction: a main pipe from left to right and a branch from the top at x = 0.2 m. Top, the instantaneous temperature: cold main flow (black, 300 K), the hot branch jet (yellow, 330 K) bends into the lower half of the pipe and breaks into warm puffs from x = 0.3 m that fill the pipe downstream. Middle, the mean temperature: a smooth hot tongue bending from the branch into the lower half, spreading and cooling to about 309 K at the outlet. Bottom, the rms of the temperature: a bright band of 6 to 9 K along the upstream and lower edge of the jet from the branch to x = 0.35 m, close to the bottom wall from x = 0.3 m, fading to 2 to 3 K downstream" width="1920" height="1440">

A hot branch flow mixing into a cold main pipe swings the wall temperature
and can crack the pipe by thermal fatigue. This show case puts the pieces
of step 37 together on an unstructured mesh: about 46 000 polyhedra made
from Gmsh tetrahedra (`examples/meshes/tjunction_les.geo`), the σ model
with its subgrid heat flux (`[energy]` with `[les]`), divergence-free
synthetic eddies at 5 % intensity on the main inlet ([479e](#les-inflow)),
the explicit Runge–Kutta step ([479g](#les-time)) at Δt = 0.5 ms (Courant
number 0.49) and the time statistics of the temperature.

Main pipe D = 0.1 m with fluid at 0.5 m/s and 300 K, branch d = 0.05 m from
above with fluid at 1 m/s and 330 K, Re = 5 000 in both, Pr = 1, no
buoyancy; 5 000 steps to t = 2.5 s, statistics from t = 1 s, 49 minutes on
four cores. The convection is the kinetic-energy-preserving face value with
no linear upwind; on these skewed faces the solver gives it the Gauss
pressure gradient ([479i](#les-blend) shows why). The branch jet bends into
the lower half of the pipe, reaches the bottom wall from x ≈ 0.3 m and
breaks up downstream. The temperature swings most in the shear layer
where the jet enters, with an rms up to 9.4 K at the upstream edge of the
branch, and along the lower edge of the jet; near the bottom wall the rms
reaches 5.6 K at x ≈ 0.37 m: that is where a pipe would see thermal
fatigue. The heat balance of every step closes to 1.6 × 10⁻⁹ of the
largest heat flow, and the mean temperature stays between the inlet
temperatures (309.2 K at the outlet, 310 K for complete mixing). Over the
statistics window the pipe still takes up 3.9 W (7 % of the 58.9 W the
branch brings in): a longer window would settle it further.

The first version of this case kept 10 % linear upwind
(`central_blending = 0.9`), which damped the shear layer: its rms reached
only 4.8 K.

Run `python3 tools/check/les_tjunction.py` (makes the mesh with Gmsh, runs
40 steps and checks the heat balance, about 1 minute after the build);
`--output DIR --figure PREFIX` checks the full run and draws this picture.
Case [`les_tjunction_thermal_mixing.toml`](../cases/flow.md#transient-flow),
recipe [479h](../recipes/les.md#les-tjunction).

* **Not yet.** A comparison with a measured T-junction (the published
  benchmarks use other diameters and a hot main flow; their data need a
  licence check), the wall temperature of a conjugate pipe wall (regions are
  refused with `[les]`), buoyancy, a mesh fine enough for the near-wall
  layer. The jet show case is [479m](#les-jet).

<a id="les-blend"></a>
## 479i. Kinetic-energy-preserving LES on polyhedra: where the energy came from

<img src="../figures/gallery/les_kep_polyhedra_energy.png" alt="Two line charts over time for four LES runs of the T-junction on 46 000 polyhedra, all with the kinetic-energy-preserving convection. Left, the kinetic energy in the pipe: with the least-squares pressure gradient it leaves the chart at t = 0.1 s (the run diverges at step 414); with the Gauss gradient, and with the wiggle sensor on either gradient, it rises slowly from 1.8 to 2.1 mJ as the branch jet fills the pipe. Right, the pressure part of the numerical dissipation on a signed logarithmic axis: least squares falls below minus 100 mW, least squares with the wiggle sensor stays at about minus 0.2 mW, Gauss with the wiggle sensor at about minus 0.03 mW, and Gauss alone wanders around zero and turns positive, a small dissipation of about 0.1 mW." width="1920" height="736">

<img src="../figures/gallery/les_kep_tjunction_fields.png" alt="Two colour maps of the plane through the axes of the T-junction at t = 2.5 s, run with the kinetic-energy-preserving convection and no linear upwind. Top, the speed: the branch jet at about 1 m/s enters from above, bends along the lower half of the main pipe, reaches the bottom wall from x = 0.3 m and breaks into eddies downstream; a slow recirculation sits under the upper wall behind the branch. Bottom, the vorticity magnitude: thin bright layers on the walls and on the edges of the jet, and small eddies filling the pipe downstream of the junction." width="1920" height="992">

The kinetic-energy-preserving face value of [479a](#les-numerics) adds no
numerical dissipation, so nothing hides an energy source in the
discretisation: on the polyhedra of the T-junction ([479h](#les-tjunction))
the run diverged at step 414. The plan was a per-face blend of the
convection (D174), a little linear upwind on the faces that need it. The
energy ledger pointed elsewhere. Of the negative numerical dissipation,
about 90 % sat in its pressure part, the work the pressure does on the cell
velocities beyond the work at the boundaries, and only about 10 % in the
convection. The least-squares pressure gradient is the cause. The Gauss
gradient, the face sum of the face pressures, is nearly the negative
transpose of the face divergence, so the pressure does almost no work on
divergence-free velocities. The least-squares gradient has no such
relation, and on skewed faces its pressure work has either sign.

| Run (KEP, rk3, Δt 0.5 ms) | pressure part / viscous dissipation, steps 80 to 100 | result |
|---|---|---|
| least-squares gradient | −0.98 | diverges at step 414 |
| least squares, `blending = "mesh-quality"` | −0.98 | as without (2 200 of 306 000 faces touched; the mesh is good) |
| least squares, `blending = "wiggle"` | −0.23 | stable to step 980; the convection's upwind share pays for the pressure's energy |
| Gauss gradient | −0.03 | stable, no upwind: the whole show case of [479h](#les-tjunction), 5 000 steps, numerical dissipation +0.02 to +0.09 of the viscous one at the end |
| Gauss, `blending = "wiggle"` | −0.06 | stable to step 1 000 |

So the solver now gives `kinetic_energy_preserving = true` the Gauss
pressure gradient on any mesh with skewed faces (largest face skewness above
0.01) and says so in the log; hexahedral meshes, uniform or stretched, keep
least squares and their results, and `solver.remediation = "off"` keeps the
gradient as set. The per-face blend is built as planned for the cases that
still need damping:

- `blending = "wiggle"`: a linear-upwind share `blending_upwind` × s on the
  faces where the velocity zigzags from cell to cell. Along the line between
  the two cell centres the sensor compares the face difference u_N − u_P with
  the differences beyond each cell, reconstructed from the cell gradients;
  a sawtooth changes sign on both sides (s = 1), a straight line or a smooth
  extremum does not (s = 0). It runs in every momentum assembly, as one
  kernel for CPU and GPU. On the smooth inviscid Taylor–Green vortex it
  leaves the energy loss unchanged.
- `blending = "mesh-quality"`: a fixed share on faces whose skewness or
  non-orthogonality passes a ramp. The log lists the quality percentiles of
  the mesh so the ramps can be set; here 99 % of the faces are below
  skewness 0.17 and 27°.
- `mesh-quality-wiggle` combines both; `constant` is `central_blending` on
  every face, bit for bit as before.

The speed field of the pure form shows a fine cell-to-cell grain on top of
the eddies: with no damping at all, the shortest waves the mesh holds are
kept too. The ledger counts them as resolved energy; the wiggle sensor is
the tool to take them out where they zigzag, at the cost of a small
dissipation that the scheme part reports.

Run `python3 tools/check/les_blend.py` (the sensor and quality tests, the
Taylor–Green vortex with each blend, and 100 steps of the T-junction with
each pressure gradient; about 3 minutes after the build). Recipe
[479i](../recipes/les.md#les-blend), keys on the
[key page](../cases/flow-keys.md#les-numerics).

* **Not yet.** The blend for energy and passive scalars, the DES blending
  of Travin et al., the ½-weights of the Gauss gradient (exactly the
  transpose of the divergence), a mesh with poor faces to set the
  mesh-quality ramps on, a GPU run.

---

<a id="les-thermal-wall"></a>
## 479j. The wall heat flux of a wall-modelled LES, also at high Pr

<img src="../figures/gallery/les_wmles_heated_fields.png" alt="Four colour maps of the temperature in the heated wall-modelled channel LES at Pr 0.71, Re_tau 1000, walls at 300 K, on a shared colour scale per row. Left column with the thermal wall model, right column without it. Top row, a cross-section at constant z: with the model the fluid is about 316 K in the core and a cooler layer of 305 to 312 K hugs both walls, broken into turbulent bulges; without the model the whole section is hotter, about 320 to 322 K, and the colour reaches the walls almost unchanged. Bottom row, the plane parallel to the wall at the exchange point (y = 0.21 half-heights): with the model elongated cool and warm streaks between 310 and 318 K; without it the same streaks lie 4 to 5 K hotter." width="2400" height="1216">

<img src="../figures/gallery/les_wmles_heated_profiles.png" alt="Three line charts. Left, the heat the walls take over the heat source against time for three runs: Pr 0.71 with the Kader law and Pr 7 with the integrated wall layer stay near 1 (0.95 to 1.07) from the start to t = 160; without a thermal wall model the ratio starts at 0.4 and creeps up to 0.53. Middle, T+ against y+ on a logarithmic axis at Pr 0.71: the Kader run lies on the dotted Kader law from the exchange point at y+ 210 up to y+ 600 and a little above it near the centre, the wall cell lies below; without the model T+ is 30 to 42, more than twice the law. Right, T+ at Pr 7: the run with the integrated layer and kays-crawford-hp meets the Kader law for Pr 7 near the centre (T+ about 55) and lies about 1.4 units below it at the exchange point." width="2560" height="768">

The wall model of [479f](#les-wall-model) gives the wall stress from the
velocity at the exchange point. The walls of the energy equation and the
passive scalars used to conduct heat molecularly, with the temperature
gradient across a wall cell that is 40 wall units tall. That carries only
half the heat. Now the same walls take the heat flux from the exchange point
too ([D172, D173](../requirements.md); [step 37](../requirements/step37-les-scale-resolving.md)):

- q_w = ρ c_p u_τ (T_w − T_e)/T⁺(h⁺), with the u_τ of the wall stress, the
  temperature T_e of the exchange cell at h⁺ and the scalar's own
  `wall_function` (Kader by default). It enters as the conductivity of the
  wall face, so `heat.csv`, the energy ledger and the wall values carry it,
  on every backend, for temperature, heat-flux and convection walls.
- `wall_function = "integrated"`: the wall layer of Steiner & Irrenfried
  (2019) integrated from the wall, the mixing length with variable damping
  for the velocity and dT⁺/dy⁺ = 1/(1/Pr + (ν_t/ν)/Pr_t) for the
  temperature, with constant properties. At high Pr the conductive sublayer
  is far thinner than any LES wall cell; its resistance sets T⁺.
  `"integrated-van-driest"` takes van Driest's damping (A⁺ = 26).
- `turbulent_prandtl_model = "kays-crawford-hp"`: the Kays–Crawford form
  with the high-Pr constants of the same authors (set 2019; set 2016 as
  `"kays-crawford-hp-2016"`); Pr_t rises towards the wall with Pr. It is the
  closure inside the integrated layer and in the turbulent diffusivity of
  the cells.

The channel of 479f (Re_τ ≈ 1 000, 32 × 24 × 24 uniform cells, wall cell
y⁺ ≈ 40, σ model, equilibrium wall model, exchange point in the third cell
at y⁺ ≈ 210) with walls at 300 K and a uniform heat source of 50.8 W/m³, so
that T_τ ≈ 1 K. In steady state the walls must take the whole source, Q δ
per wall. Statistics from t = 80 to 160, about 40 to 50 minutes per run on
one core:

| Run | wall heat / Q δ | T⁺ against Kader, 150 < y⁺ < 600 |
|---|---|---|
| Pr 0.71, `kader` | 0.97 | within 6.2 % |
| Pr 7, `integrated` + `kays-crawford-hp` | 1.02 | within 2.6 % |
| Pr 0.71, no thermal wall model (`wall_function = "none"`) | 0.50, still rising | 2.4 times the law |

With the model the walls take the source within 3 % from the first time
units, and the temperature follows Kader's law above the exchange point.
The wall cell itself lies below the law (T⁺ 9.2 against 11.8): it is
under-resolved, as the velocity of 479f is, and the model reads only the
exchange cell. Near the
centre the Pr 0.71 profile lies up to 7 % above the law, the wake of a
channel heated in its volume. Without the model the core heats up until the
temperature gradient across the wall cell can carry the source; after 160
time units it carries half, and T⁺ is more than twice the law.

The same keys in RANS: the heated pipe at Re 10⁵ (k-ε, the test of
[gallery 85](flow.md)) against Gnielinski's correlation:

| Pr | Gnielinski Nu | `integrated` + `kays-crawford-hp` | `kader` | `integrated` with constant Pr_t |
|---|---|---|---|---|
| 0.71 | 180.2 | 185.6 (+3.0 %) | 182.6 (+1.3 %) | |
| 7 | 599.1 | 610.9 (+2.0 %) | −1.6 % | |
| 50 | 1 298.7 | 1 340.9 (+3.2 %) | −4.8 % | +8.6 % |

At Pr 50 the rise of Pr_t at the wall takes the integrated layer from
+8.6 % to +3.2 %. The tables of the step 21 page (P-function and T⁺ at
Pr 1 to 50, both parameter sets) are unit tests of the kernel.

Run `python3 tools/check/les_thermal_wall.py` (the kernel tests, a refusal,
the RANS pipe at three Prandtl numbers and short channel runs with each law
and without a model; about 5 minutes with the build, 2 minutes after it);
`--output KADER PR7 NONE` checks full runs against the bands (wall heat
within 5 % of the source, T⁺ within 10 % of Kader) and `--figure PREFIX`
draws these pictures. Cases
[`les_channel_wmles_heated_re1000.toml`](../cases/flow.md#transient-flow)
and [`les_channel_wmles_heated_pr7.toml`](../cases/flow.md#transient-flow),
recipe [479j](../recipes/les.md#les-thermal-wall), keys on the
[key page](../cases/flow-keys.md#les-wall-model).

* **Not yet.** The variable-property integration of D173 (viscosity ratio
  across the layer, H-2) and the high-Pr checks against the published DNS
  numbers of the step 21 page; the thermal wall model on several ranks
  (the wall model is one rank only); a heated LES at Pr above 7; a GPU run.

---

<a id="les-ranks"></a>
## 479k. LES on ranks, and the subgrid model as a device kernel

<img src="../figures/gallery/les_ranks_box_fields.png" alt="Four colour maps of the plane y = 0.47 through a box 4 long and 1 wide with synthetic turbulence entering at the left, solved on four ranks. Top, the rank of every cell: four slabs along the flow, x from 0 to 1, 1 to 2, 2 to 3 and 3 to 4. Second, the speed at t = 8: blobs of fast and slow fluid between 0.85 and 1.25 m/s near the inlet, weaker further downstream, crossing the slab borders without a seam. Third, the vorticity magnitude: up to 4 per second near the inlet, fading to below 1 at the outlet. Bottom, the ratio of subgrid to molecular viscosity of the sigma model as cell values: up to 6 near the inlet, mostly 1 to 2 downstream." width="1920" height="1696">

An LES runs on ranks with `[run] rank_count` or `foehn flow --ranks N`
(MPI step W7: threads of the process, or the processes of `mpirun` with
the `mpi` build), and every output file is bitwise that of one rank
(D93). Step 37 had put the σ model of LES1 on the solver of ranks; LES6
closes the rest:

- **The output.** The subgrid fields (`nu_sgs`, `filter_width`,
  `sgs_viscosity_ratio`) and the subgrid row of the ledger are gathered
  into the order of the whole mesh, as the other fields are. Before, the
  first field file of an LES on ranks stopped with an index error. The
  output fields of the hybrid models (`les_region`, `hybrid_length`) are
  gathered too.
- **Synthetic inflow** ([479e](#les-inflow)). The box of the eddies, their
  number and their path come from the whole inlet: every rank builds them
  from the whole mesh, which each rank holds at the start, and keeps the
  inlet faces of its part. So a face gets the same eddies on any number of
  ranks.
- **Hybrid RANS-LES** ([479d](#les-hybrid)). DDES, IDDES and the shielded
  σ blend run on ranks; the shear-layer-adapted length averages the
  vortex-tilting measure over the cell and its face neighbours, and a
  neighbour in the halo now takes the value of its owner. The rank test
  found an older fault of every transient k-ω run on ranks: the floors of
  k and ω came from the largest inlet k of each rank's own part, so a rank
  without the inlet floored ω 1 % lower and the run left the one-rank
  result after a few steps where ω reached its floor. The reference is now
  the largest over all ranks.
- **The wall model** ([479f](#les-wall-model), and its thermal part
  [479j](#les-thermal-wall)). Its columns run from each wall face along
  the wall normal to the exchange layer and may cross the cuts. Every rank
  now builds the columns of all wall faces from the whole mesh (which each
  rank holds at the start), gathers the velocity, density, viscosity and
  ν_sgs of their cells from the ranks that own them once per outer
  iteration, and updates every column as one rank does; it keeps the μ_w
  of its own wall faces and the TSSC values of its own cells. The time
  filter and the TSSC averages are thus the same on every rank, and the
  thermal wall model gathers the scalar at the exchange cells the same way.
- **The subgrid model as a device kernel.** ν_sgs per cell and the face
  viscosity μ + ρ_f ν_sgs,f are now the kernel entries `sgs_cells` and
  `sgs_faces`, one body for the CPU loops and the PTX module. Each outer
  iteration used to download nine gradient components and upload two face
  arrays; now nothing leaves the device unless the wall model needs ν_sgs,
  and the output fields come to the host only with the field files. On the
  CPU the Taylor–Green vortex of [479b](#les-subgrid) and a polyhedral
  channel are bitwise the former host path. The D174 sensor `blend_faces`
  was missing from the list of entries the CUDA backend loads; a kernel test
  now checks that every entry has its name.

What `tools/check/les_ranks.py` runs (`foehn flow --ranks N` against
`--ranks 1`, every table, field file and the restart file compared byte for
byte):

| Case | Ranks | Files bitwise one rank |
|---|---|---|
| σ model, polyhedral channel, Crank–Nicolson | 2, 3 | 11 |
| synthetic inflow and σ model, the box of the picture (64 × 16 × 16) | 4 | 8, with the statistics |
| DDES with the shear-layer-adapted length, polyhedra | 3 | 11 |
| IDDES, polyhedra | 2 | 11 |
| shielded σ, polyhedra | 4 | 11 |
| the periodic Taylor–Green vortex at Re 1 600 (32³, σ model, Crank–Nicolson, three steps; since MPI step W10, [479n](#les-ranks-periodic)) | 2, 3 | 5 |
| wall model with TSSC, the time filter and the thermal wall model; a box tallest along the wall normal, so the cuts run parallel to the walls and the columns (exchange layer 5) cross them | 2, 3, 4 | 12, with the wall tables |

The picture is the box of [479e](#les-inflow) with slip sides instead of
periodic ones: synthetic turbulence at 10 % intensity enters at the left
and decays along the box, solved on four ranks of a recursive coordinate
bisection (ranks.vtkhdf holds the rank of every cell). The eddies cross the
slab borders without a seam, as they must when every rank computes what
one rank computes.

<img src="../figures/gallery/les_ranks_wall_fields.png" alt="Four colour maps of the mid-span plane z = 1 of a channel 8 long and 2 high, solved on four ranks with the wall model. Top, the rank of every cell: four slabs along the flow, x from 0 to 2, 2 to 4, 4 to 6 and 6 to 8. Second, the speed at t = 12: turbulent blobs between 0.8 and 1.1 m/s fill the channel from the inlet on the left, slower in thin layers at both walls, crossing the slab borders without a seam. Third, the temperature on a power scale: the core stays at 290 K, thin heated layers at both walls grow downstream from about 291 K to 296 K at the outlet. Bottom, the ratio of subgrid to molecular viscosity as cell values: up to 35 at the inlet where the synthetic eddies enter, 5 to 15 elsewhere, small in the wall cells." width="1920" height="1984">

The second picture is the entrance of a heated channel with the wall model
on four ranks (case `les_wmles_channel_inflow_ranks.toml`): Re_b = 40 000,
the Reynolds number of the channel of [479f](#les-wall-model), synthetic
eddies at the inlet, air at 290 K between walls at 310 K whose heat flux
comes from the exchange point in the third cell. Here the cuts run across
the flow, so the columns stay in their parts; the check above cuts them on
purpose. The wall stress gives u_τ = 0.052 (Re_τ 1 040; Dean's correlation
gives 1 016 for the developed channel), the wall heat flux is 63 to 66 W/m²
along the whole wall, a Stanton number of 3.2·10⁻³ against 2.75·10⁻³ of
Gnielinski's correlation for the developed channel. That the flux does not
fall along the entrance is the model's limit here: the heated layer (one or
two cells) is thinner than the exchange height, so the exchange point
still sees the core temperature, where the model assumes an equilibrium
layer between the wall and that point.

Run `python3 tools/check/les_ranks.py` (the kernel tests and the rank
comparisons, about 1 minute after the build); `--figure PREFIX` also runs
the box (to t = 8, about 2 minutes) and the heated channel entrance (to
t = 12, about 4 minutes) on four ranks and draws both pictures.
Cases [`les_inflow_box_ranks.toml`](../cases/flow.md#transient-flow) and
[`les_wmles_channel_inflow_ranks.toml`](../cases/flow.md#transient-flow),
recipe [479k](../recipes/les.md#les-ranks).

Periodic meshes (the channels, the Taylor–Green vortex) run on ranks since
MPI step W10: [479n](#les-ranks-periodic).

* **Not yet.** A run on a GPU
  (the entries are in the PTX module, not run in the cloud); the hybrid
  length, the synthetic eddies and the wall model were computed on the host
  (kernel entries since GPU plan G6,
  [449](benchmarks.md#gpu-g6); the wall model on ranks still on the host,
  on every rank for all wall faces, which costs little next to the
  cells); the wall model on ranks of a sliding or deforming mesh
  (stops with a message); the `[run] ranks` check of a case with the wall
  model (refused; use `rank_count`). The state of the wall model (time
  filter, TSSC averages) is not in the restart file, on one rank or on
  ranks: a restarted run builds it again. A pre-existing gap of runs on
  ranks: without start values of k and ω in `[initial]` the k-ω and k-ε
  start values (the mean over the first inlet's faces) differ between
  ranks (the cases here set them).

---

<a id="les-imex"></a>
## 479l. Runge–Kutta steps past the diffusion limit of a wall-resolved mesh

<img src="../figures/gallery/les_imex_startup.png" alt="Left, the kinetic energy of a suddenly forced plane channel against time on a logarithmic axis, from 1e-6 to 1: the analytic Fourier series (thick grey) rises from zero to 0.33 at t 20; rk3 at step 0.0015 (grey, 13333 steps, 30 s) lies on it, rk3 at step 0.0017 (red) leaves it near t 1 and shoots off the top of the chart; rk3-imex at step 0.4 (blue dots, 50 steps, 0.3 s) and 0.1 (green dashes, 200 steps, 1 s) lie on the analytic curve. Right, a log-log plot of the error of the kinetic energy against the time step from 0.025 to 0.4: the channel start-up falls with slope 2 (order 2.02) from 1e-6 to 1.5e-8, the advected shear wave with slope 3 (order 3.02) from 2.4e-3 to 4.7e-6; dotted reference lines lie on both." width="1920" height="768">

On a wall-resolved LES mesh the first cell is about one wall unit high, and
the explicit step of [479g](#les-time) is held by the diffusion number
ν Δt/Δy² of the wall cells (about 0.6 in one direction), not by the Courant
number of the eddies. `scheme = "rk3-imex"`
([D483](../requirements/step37-les-scale-resolving.md#2-decisions)) takes the
convection with the explicit third-order Runge–Kutta scheme of Wray and the
diffusion (molecular and subgrid stress) implicitly in every stage, with the
coefficients of Spalart, Moser & Rogers (J. Comput. Phys. 96, 297, 1991). It
is written in Butcher form, so that every stage starts from uⁿ and is
projected by the pressure of the stage as in `rk3`; the stage matrix is the
time term and the stage's share of the diffusion. The implicit part is the
compact two-point difference with the boundary values; the gradient
corrections of graded and skewed meshes and the transposed stress stay in
the explicit part. (With them in the implicit part, where they are made of
the gradients of the stage's start, the step was first order on a graded
mesh.)

**Stiff diffusion.** A plane channel of half height 1, at rest at t = 0 and
driven by a body force from then on (2D, 64 cells across with a wall
grading of 20, the first cell 0.0048 high, ν = 0.01), has the analytic
solution u = G/(2ν)(1 − η²) − Σ 16G(−1)ⁿ/(νπ³(2n+1)³) cos((2n+1)πη/2)
exp(−(2n+1)²π²νt/4). `rk3` runs at Δt = 0.0015 and diverges at 0.0017 (13 333
steps to t = 20). `rk3-imex` runs at Δt = 0.4, 250 times that limit, in 50
steps: its kinetic energy at t = 20 lies within 0.08 % of the series for
Δt = 0.4 to 0.05 (the spatial error of the mesh), and its error against
Δt = 0.00625 falls with order 2.0. The stages reproduce the amplification
factor of the scheme to 15 digits on a periodic diffusion mode, also at
λΔt = 100, where it damps by 0.42 a step.

**Convection.** On the advected shear wave of [479g](#les-time) (ν k/U =
0.01, no pressure) the error falls with order 3.0: the explicit convection
rules it.

**Cost.** Where diffusion does not limit the step the IMEX step brings
nothing: on the Taylor–Green vortex at Re 1 600 (32³ cells, σ model, to
t = 12, one core per run) `rk3` and `rk3-imex` agree, and the implicit
part costs about 10 % more per step.

| Step | peak −dK/dt (DNS 0.0127) | wall time |
|---|---|---|
| rk3, Δt 0.05 | 0.01186 at t 6.2 | 74 s |
| rk3-imex, Δt 0.05 | 0.01190 at t 6.3 | 83 s |
| rk3-imex, Δt 0.1 | 0.01232 at t 6.3 | 44 s |

Keep `correctors = 2`: with one PISO corrector the stiff start-up diverges
(Crank–Nicolson does the same). The flux takes its old deviation with
γ_f = D^s_op/(D^s_op + D) in place of the 1 − D/D^s of `rk3`, which would
grow the deviation on stiff wall cells, where D/D^s_op tends to 1/θ > 2.

Run `python3 tools/check/les_imex.py` (the table test, a refusal, the
start-up channel against the series and with `rk3`, the order on the shear
wave and a short vortex against `rk3`, about 3 minutes after the build);
`--full` adds the three vortex runs and `--figure PATH` the chart (with the
two `rk3` runs at its limit). Case
[`les_imex_channel_startup.toml`](../cases/flow.md#transient-flow), recipe
[479l](../recipes/les.md#les-imex), key `time.scheme` on the
[key page](../cases/flow-keys.md).

* **Not yet.** A wall-resolved channel LES measured against `rk3` and
  Crank–Nicolson; runs on ranks and on the GPU (the scheme uses the kernels
  of the other steps, not run here); a restart test (a restart continues to
  the last digit of the kinetic energy, as for `rk3` and Crank–Nicolson);
  RANS, multiphase and variable density, as for `rk3`.

<a id="les-jet"></a>
## 479m. A free jet fed by synthetic turbulence

<img src="../figures/gallery/les_square_jet_fields.png" alt="Three colour maps of the plane z = 0 through a square jet that leaves a duct at the left (grey plate around the exit at x = 0) and runs to x = 40 cm. Top, the instantaneous speed: a yellow core of 10 m/s leaves the duct, its edges ripple from x = 5 cm and break into orange and purple puffs from x = 10 cm that spread to about 4 cm off the axis at x = 40 cm. Middle, the vorticity magnitude on a logarithmic scale: two bright thin shear layers start at the duct lips, thicken and merge into a broad cone of turbulence by x = 15 cm. Bottom, the rms of the axial velocity: two yellow bands of 2.5 m/s in the shear layers at x = 10 to 15 cm, a green cone of 1.5 m/s downstream, with the dashed half-velocity radius of the mean jet growing from 1 cm to 3.7 cm." width="1920" height="1824">

<img src="../figures/gallery/les_square_jet_decay.png" alt="Two charts against x/D_e from 0 to 17.5. Left, the inverse centreline velocity U_j/U_c: 1 up to x/D_e 5, then rising on a straight line to 3 at 17.5; the fit over 8 to 16 has B = 6.59, slightly flatter than the dotted line B = 5.8 of Hussein et al. and the dashed line B = 6.06 of Panchapakesan and Lumley, which lie just above it. Right, the half-velocity radius r½/D_e: 0.5 up to x/D_e 3.5, then growing to 1.6 at 17.5; the fit over 8 to 16 has slope S = 0.085, between and close to the two reference lines S = 0.094 and 0.102." width="1920" height="736">

The show case of synthetic inflow ([479e](#les-inflow)): air leaves a
square duct of side D = 20 mm at U_j = 10 m/s (Re_D = 13 300) into still
air. The duct, one side long, is cut out of a generated hex box with four
`remove` boxes of one name, so that the box face upstream is the duct's
inlet alone and the divergence-free synthetic eddies (5 % intensity,
length scale 6 mm) feed the jet and not the ambient air. The sides and the
end of the box are pressure openings, through which the jet draws in the
air it entrains. About 75 000 hexahedra, D/10 across the jet, graded
outwards and downstream to x = 20 D; the σ model, kinetic-energy-preserving
convection, the explicit Runge–Kutta step at Δt = 0.1 ms (Courant number
about 0.5 at the exit) and statistics over t = 0.15 to 0.45 s, after the
start-up front has left the box: 4 500 steps, 56 minutes on four cores.

The thin shear layers at the duct lips roll up, the core ends at 6.4 D
(where the centreline velocity falls below 95 %) and the jet becomes
self-similar downstream. Its mean is judged as a round jet with the
equivalent diameter D_e = 2D/√π (the same exit area) over x/D_e = 8 to 16:

| Quantity | LES | Reference (round jets) | Band |
|---|---|---|---|
| decay constant B of U_j/U_c = (x − x₀)/(B D_e) | 6.59 (x₀ = −0.7 D_e) | 5.8 (Hussein, Capp & George 1994), 6.06 (Panchapakesan & Lumley 1993) | 5.9 ± 25 % |
| spreading rate S = dr½/dx | 0.085 | 0.094 (hot wire) to 0.102 (laser Doppler), Hussein et al. | 0.097 ± 25 % |
| entrainment (D_e/ṁ₀) dṁ/dx | 0.314 | 0.32 (Ricou & Spalding 1961) | 0.32 ± 25 % |

The jet decays and spreads about 12 % slower than the far field of round
jets (x/D > 30), which is what a near field of 20 D on a mesh that grows to
D/1.5 at its end gives; the entrainment, which sums the whole profile, is
within 2 %. The axial mass flow is 4.3 times the exit flow at x/D_e = 13.3.

With pure central convection the first cells behind the lips zigzag along x
(the axial velocity reached 16 m/s, 60 % above U_j): the shear layer there
is only two cells thick. The wiggle sensor of [479i](#les-blend)
(`blending = "wiggle"`, up to 20 % linear upwind) cut the zigzag by 2 to 11
times in a 300-step test and leaves the rest of the jet central.

Run `python3 tools/check/les_jet.py` (checks the case and its mesh, runs 50
steps and checks the mass balance of every step, the inflow and the Courant
number, about 40 seconds after the build); `--output DIR` judges the whole
run against the bands above and `--figure PREFIX` draws these pictures.
Case [`les_square_jet.toml`](../cases/flow.md#transient-flow), recipe
[479m](../recipes/les.md#les-jet).

* **Not yet.** Measurements of a square jet as the reference (the
  round-jet far field is the reference here); a box long enough for the far field (x/D > 30) and a
  mesh fine enough for the lip boundary layer; the effect of the inflow
  intensity and length scale on the core length; the jet on ranks or on
  the GPU (the pieces run there, see [479k](#les-ranks), this case not).

---

<a id="les-ranks-periodic"></a>
## 479n. A periodic channel LES on three ranks

<img src="../figures/gallery/les_ranks_periodic_fields.png" alt="Three colour maps of a plane channel 2π long, 2 high and π wide, solved on three ranks. Top, the rank of every cell on the plane y+ about 15 near the lower wall: three slabs along the flow, x from 0 to about 2, 2 to 4.1 and 4.1 to 2π, with small steps in their borders. Middle, the streamwise velocity on the same plane at t = 20: long streaks along x, slow ones at 0.3 to 0.5 and fast ones at 0.9 to 1.15, with spots of fast fluid near x = 3, crossing the slab borders without a seam. Bottom, the vorticity magnitude on the plane z = π/2 on a logarithmic scale: bright layers of 5 to 15 at both walls, tilted streaks leaving the walls and dark patches of about 0.3 in the core." width="1920" height="2432">

A mesh with periodic pairs now runs on ranks (MPI step W10), so the plane
channels and the Taylor–Green vortex of step 37 run there too. Before, the
decomposition refused them. The partition cuts the mesh without looking at
the pairs. Each periodic face goes to the rank of its owner cell, and the
cell behind its partner face (possibly on another rank) comes with the
halo, like the neighbour across a cut. So a rank has a periodic face whose
partner lives on another rank. The faces keep their global orientation,
their shift and their pair, and the geometry of every part is bitwise that
of the whole mesh, for hexahedra, polyhedra and tetrahedra. The driving of
a pair by a pressure gradient or by its mass flow runs on ranks: the flux
through side b is a dot product over the faces of each rank's own cells,
summed exactly over the ranks, as every global sum is (D93). Every rank
holds every pair, with no faces where its part has none. The start
velocity of a mass-flow pair is now an exact sum too. On one rank this
moves the periodic Poiseuille channel only in the eighth digit of its
residuals, with the same 138 iterations, mass flow and driving force.

The picture is the channel of [479c](#les-statistics) on its first mesh
(32 × 48 × 32, Re_τ ≈ 180, σ model, explicit Runge–Kutta step), case
`les_channel_ranks.toml` with `[run] rank_count = 3`. A recursive
coordinate bisection cuts it into three slabs along the flow. The
streamwise pair joins the first slab to the last, and the spanwise pair
stays inside each slab. From the streaky start the near-wall streaks form
and break up across the slab borders without a seam: 400 steps to t = 20,
4 minutes on this machine, with Re_τ 167 from the driving force at the
end. Every output file has the bytes of `--ranks 1`: history, ledger,
forces, the statistics with the profiles, spectra and correlations over
the planes y = const, the fields and the restart file.

What runs on ranks against one rank (every file compared byte for byte):

| Case | Ranks | Check |
|---|---|---|
| decomposition of periodic hexahedra, polyhedra (perturbed by 15 %) and tetrahedra, 1, 2, 3 and 5 parts, 1 and 2 halo layers | — | each periodic face once, on its owner's rank; partner on the rank or its neighbour in the halo; canonical geometry, no face or cell differs (test `periodic_meshes_decompose`) |
| solver check cases: steady periodic channel with a pressure gradient; transient, mass flow, passive scalar; LES (σ, Runge–Kutta 3, mass flow) | 1 to 4 | velocity, pressure, gradients, scalars and residuals bitwise; a restart written on 4 ranks continues on 2 and 3 |
| run of a small periodic LES channel with statistics and spectra | 2, 3 | every file and the step rows of the run record (test) |
| `les_channel_ranks.toml` to t = 1 | 2, 3, 4 | 13 files bitwise, with the statistics, spectra and correlations |
| laminar periodic channel on hexahedra perturbed by 15 %, held at its mass flow, steady | 2, 3 | 7 files bitwise |
| polyhedra periodic in x and z, σ model, Crank–Nicolson | 2, 3 | 8 files bitwise |
| the Taylor–Green vortex at Re 1 600 (fully periodic, the pressure reference from the rank that owns its cell; `tools/check/les_ranks.py`) | 2, 3 | 5 files bitwise |

Run `python3 tools/check/ranks_periodic.py` (the decomposition and rank
tests and the comparisons, about 70 seconds after the build);
`--figure PREFIX` also runs the channel on three ranks to t = 20 and draws
the picture. Case [`les_channel_ranks.toml`](../cases/flow.md#transient-flow),
recipe [479n](../recipes/les.md#les-ranks-periodic).

* **Not yet.** Refused on ranks with a message: a periodic pair in the
  heat-flux mode of D109 (its jump and bulk temperature are host sums over
  the pair), the vertex limiter `mlp` of scalars or energy on a periodic
  mesh (its vertex twins across the pairs), and several fluid parts joined
  by periodic pairs (the conjugate periodic modules). MPI processes run in
  CI with the steady laminar case only; the threads of the tests run the
  same code.

---

<a id="les-dynamic"></a>
## 479o. The subgrid model finds its own coefficient

<img src="../figures/gallery/les_dynamic_taylor_green.png" alt="Left, the dissipation rate minus dK/dt per unit volume of the Taylor–Green vortex at Re 1600 on 32 cubed cells against time for four runs. The static Smagorinsky (C_s 0.17) and sigma models, dotted, rise first and peak near 0.012 at t 6.2; dynamic Smagorinsky with one coefficient over the volume, solid red, rises later and peaks at 0.0112 at t 8.55, close to the time of the DNS peak, a black star at 0.0127 and t 9; dynamic sigma with Lagrangian averages, solid blue, peaks at 0.0110 at t 6.8 and stays near 0.0105 to t 8.6. Right, the coefficient the procedure finds against time: C_s of dynamic Smagorinsky between 0.09 at t 1 and 0.135 at t 9, below Lilly's 0.17 drawn as a grey dotted line; the volume mean of the dynamic sigma coefficient, scaled to the same axis, near 0.10 to 0.11." width="800" height="283">

<img src="../figures/gallery/les_dynamic_channel.png" alt="Three panels of the plane channel at Re_tau 172 on 48 cubed cells with the dynamic Smagorinsky model averaged over the planes y = const. Left, C_s against y+ on a logarithmic axis for both halves: 0.002 at the wall cell, rising almost linearly to 0.04 at y+ 21 and to 0.09 to 0.105 in the core, well below the static 0.17 drawn as a dotted line. Middle, the mean velocity U+ against y+: on U+ = y+ near the wall and up to 0.9 above the log law 2.5 ln y+ + 5.5 further out. Right, a colour map of the ratio of the subgrid to the molecular viscosity on the cross-section z = pi/2: black at both walls, patches up to about 0.35 in the outer layer." width="800" height="230">

The static models of [479b](#les-subgrid) carry one constant, fitted
once to decaying isotropic turbulence. Where the flow is not that, in a
laminar vortex sheet that is only starting to roll up or near a wall,
the constant is too large. The dynamic procedure (Germano, Piomelli, Moin
& Cabot 1991, with Lilly's least squares of 1992) measures the
coefficient from the resolved field: filter the velocity once more with a
test filter of width Δ̂ > Δ; the stress between the two filter levels,
L = (u u)ˆ − û û, is resolved. If the model holds at both levels with the
same coefficient, L ≈ C M with M = 2[(Δ² 𝒟 S)ˆ − Δ̂² 𝒟(Ŝ) Ŝ], and
C = ⟨L:M⟩/⟨M:M⟩ clipped to [0, `max_coefficient`]. `[les.dynamic]` does
that in every outer iteration for every eddy-viscosity model: C = C_s²
for the new static Smagorinsky model (C_s 0.17) and for σ and WALE, C = c
for Vreman and AMD.

The test filter is the volume mean over a cell and its face neighbours, on
any polyhedron and across periodic pairs. Its width follows from the
second moment m of that stencil, Δ̂² = Δ² + 4m: 2.10 Δ on hexahedra
(√(1 + 24/7)), without a ratio to set. The averages ⟨·⟩ keep C from
jumping from cell to cell:

| `averaging` | ⟨·⟩ over | for |
|---|---|---|
| `lagrangian` (default) | the path line of each cell (Meneveau, Lund & Cabot 1996): the averages of the last step carried by one implicit upwind sweep, bounded for any Courant number, and relaxed over T = 1.5 Δ (⟨L:M⟩⟨M:M⟩)^{−1/8} | any mesh and flow |
| `volume` | the whole fluid, one C | homogeneous turbulence |
| `planes` | the cells that share their coordinates outside `homogeneous` (exact sums) | channels, boundary layers on structured meshes |
| `local` | the test-filter stencil | with a `max_coefficient` |

The Taylor–Green vortex of [479b](#les-subgrid) at Re 1 600 on 32³
cells, Crank–Nicolson with Δt = 0.05, to t = 10 (about 2 minutes per run
on four cores):

| Model | Coefficient | Peak −dK/dt (DNS 0.0127 at t 9) | at t | subgrid / numerical at the peak |
|---|---|---|---|---|
| Smagorinsky | C_s = 0.17 | 0.0121 (−5 %) | 6.2 | 0.0077 / 0.0023 |
| dynamic Smagorinsky, `volume` | C_s 0.09 (t 1) to 0.13 (t 8), 0.11 at t 10 | 0.0112 (−12 %) | 8.55 | 0.0062 / 0.0023 |
| σ | c = 1.35 (C = 1.82) | 0.0119 (−6 %) | 6.25 | 0.0077 / 0.0019 |
| dynamic σ, `lagrangian` | C 0.61 to 0.82 in the mean (√C 0.78 to 0.90), 0.10 to 1.76 per cell at t 8 | 0.0110 (−14 %) | 6.8 | 0.0060 / 0.0021 |

The procedure lowers the coefficient by itself where the static constant
is too large: dynamic Smagorinsky finds C_s ≈ 0.09 while the vortex is
still laminar and 0.12 to 0.13 once it has broken down, the values
reported for the Taylor–Green vortex and for channels, not Lilly's 0.17 of
isotropic turbulence. The early rise of the static models, which reach
their peak at t ≈ 6.2, is gone: dynamic Smagorinsky peaks at t = 8.55,
close to the DNS time of 9. The peak itself is 12 % low; 32³ cells resolve
less of the cascade than a smaller constant assumes. The model, not the
scheme, still carries the cascade (subgrid 2.7 to 2.9 times numerical
dissipation at the peak). Dynamic σ keeps C ≥ 0 in every cell with
Lagrangian averages and no clip; its mean coefficient is about a third of
the static one.

The plane channel of [479c](#les-statistics) at Re_τ ≈ 180 on 48³ cells
(explicit Runge–Kutta, statistics from t = 70 to 150, 1 h 47 min on
four cores shared with other runs), with dynamic Smagorinsky and one
coefficient per plane y = const (`averaging = "planes"`,
`homogeneous = ["x", "z"]`): the procedure takes C_s down to 0.002 at the
wall cell and 0.04 at y⁺ ≈ 20 without a damping function, and finds
0.09 to 0.105 in the core. Against the bands of
`tools/check/les_statistics.py`: Re_τ 172 from the wall gradient (Dean
182, −5 %, band 12 %), U⁺ = y⁺ within 1.4 % below y⁺ 3, U⁺ within 0.94 of
the log law for 30 < y⁺ < 100 (band 2; the static σ model on the same
mesh: 1.26), u_rms⁺ peak 2.88 at y⁺ 14, the total shear stress on its
line within 0.011 u_τ². The subgrid viscosity stays below 0.6 ν
everywhere.

On ranks every averaging gives the bits of one rank (the plane groups and
the volume means are exact sums, the Lagrangian transport exchanges its
halo), and a restart continues bitwise: the Lagrangian averages are in the
restart file (`les_dynamic_lm`, `les_dynamic_mm`); a restart without them
starts again from the static constant and leaves the uninterrupted run.

Run `python3 tools/check/les_dynamic.py` (the kernel and flow tests, three
refusals, the two dynamic Taylor–Green runs against the bands, and a small
vortex with each averaging on three ranks and through a restart; about
8 minutes after the build); `--channel FOLDER` judges a finished channel
run against the bands and `--figure PREFIX` also runs the static models
and draws the pictures. Cases
[`les_taylor_green_dynamic.toml`](../cases/flow.md#transient-flow) and
[`les_channel_dynamic_re180.toml`](../cases/flow.md#transient-flow), recipe
[479o](../recipes/les.md#les-dynamic), keys on the
[key page](../cases/flow-keys.md#les-dynamic).

* **Not yet.** A run on a GPU (the device entries `sgs_dyn_*` are tested
  on the CPU); a dynamic turbulent Prandtl number for the subgrid heat
  flux; polyhedra beyond the unit tests; a second test-filter pass or an
  explicit filter of the resolved field. The data-driven wall model of
  the same item is not built: the published models (Lozano-Durán & Bae
  2023; Ling et al. 2025) carry no licence for their weights or code
  (D168).

---

<a id="les-grey-area"></a>
## 479p. The grey area of DDES behind a backward-facing step

<img src="../figures/gallery/les_grey_area_fields.png" alt="Two colour maps of the vorticity magnitude on a logarithmic scale, black 0.05 to yellow 50, on the plane z = 0.94 H through the backward-facing step, x/H from −2 to 14 and y/H from 0 to 3, with the step as a grey block at the left and the instantaneous field at t = 70 H/U. Top, DDES with the largest cell extent as its length: the shear layer leaves the step edge as a smooth orange band that waves and rolls up into a few large smooth rollers between x/H 1 and 7, with a dark, quiet recirculation below it; small-scale turbulence appears only behind x/H 8. Bottom, DDES with the shear-layer-adapted length: the shear layer breaks into small orange and yellow eddies within half a step height of the edge and fills the recirculation down to the wall with fine-grained turbulence by x/H 2." width="800" height="406">

<img src="../figures/gallery/les_grey_area_profiles.png" alt="Four charts against the measurements of Driver and Seegmiller (black dots). Left, 1000 C_f of the lower wall against x/H from 0 to 16: both runs go negative behind x/H 2 and recover; the shear-layer-adapted run (blue) crosses zero at x_r 6.00 H next to the measured 6.26 and follows the measured points, the max-extent run (red) stays negative longer, crosses at 7.47 H and lies below the points up to x/H 12. Second, the mean velocity profiles at x/H 1, 4, 6 and 10 drawn at x/H + 1.8 u/U: both runs lie on the measured profiles above y/H 1.2; at x/H 6 the red profile still has backflow at the wall, the blue one has none. Third and fourth, the resolved shear stress −1000 u'v'/U² against y/H at x/H 1 and 4: at x/H 1 the blue profile peaks at 7.2 at y/H 0.97 like the measured 7.05 at y/H 0.9, the red one at only 3.5; at x/H 4 the blue profile peaks at 11.1 and the red at 9.2 near y/H 0.7, against the measured 12.0 lower down." width="800" height="192">

The shield of DDES ([479d](#les-hybrid)) keeps an attached boundary layer
in RANS. Where the layer separates at an edge, the free shear layer that
leaves it starts with the eddy viscosity of the RANS layer and has to make
its resolved turbulence on its own. With the LES length of DDES taken as
the largest cell extent (`max-extent`), that is the eddy viscosity of a
coarse LES on the spanwise cell size: it damps the Kelvin–Helmholtz
roll-up, so the shear layer stays quasi-laminar for a while (the grey
area), carries too little shear stress and the recirculation grows. The
shear-layer-adapted length `length = "sla"` (Shur, Spalart, Strelets &
Travin 2015) takes the cell extent normal to the vorticity and multiplies
it by a factor that falls to 0.1 where the vorticity is still
two-dimensional, so the shear layer gets almost no eddy viscosity until it
is three-dimensional.

The backward-facing step of Driver & Seegmiller (1985), Re_H = 36 000
(step height H, the reference speed U at x/H = −4, y/H = 5), the measured
reattachment at x_r/H = 6.26: SST-DDES on 116 480 cells (x/H from −4 to
30, span 2 H periodic, slip top at 9 H; Δx 0.09 H at the edge, Δz
0.125 H, Δy 0.01 H at y = H), the inflow at x = −4 H from a 2D SST run of
the same model (x_r/H 6.53 in 2D), Crank–Nicolson with Δt = 0.075
H/U and four outer iterations per step, statistics over the span and in
time from t = 20 to 70 H/U (50 H/U, as the published DDES of steps
average over 40 to 80 H/U; about 1 h 25 min per run on two cores, both runs at once on four):

| LES length | x_r/H (6.26) | resolved −1000 u'v'/U², peak at x/H = 1, 4, 6, 10 (measured 7.05, 12.0, 8.24, 4.61) | rms of (U − U_exp)/U at x/H = 1, 4, 6, 10 | rms of C_f, C_p for x/H ≤ 12 |
|---|---|---|---|---|
| `max-extent` | 7.47 (+19 %) | 3.5, 9.2, 7.0, 3.6 | 0.046, 0.077, 0.105, 0.062 | 0.00040, 0.032 |
| `sla` | 6.00 (−4 %) | 7.2, 11.1, 10.9, 6.0 | 0.038, 0.048, 0.066, 0.047 | 0.00014, 0.029 |
| 2D SST (RANS) | 6.53 (+4 %) | — (modelled) | | |

With Δ_SLA the shear layer is turbulent within half a step height of the
edge: at x/H = 1 its resolved shear stress peaks at 7.2 against the
measured 7.05, and the flow reattaches at 6.00 H. With `max-extent` the
shear layer rolls up into large, smooth two-dimensional rollers and breaks
into small eddies only behind x/H ≈ 7: half the measured stress at
x/H = 1, a bubble 19 % too long with backflow still on the wall at
x/H = 6, and C_f too low after reattachment. The 2D SST run that feeds the
inlet is closer to the experiment (6.53 H) than DDES with
`max-extent`: the grey area makes the hybrid worse than the RANS model it
starts from, which is what Δ_SLA is for. The two halves of the window
(t = 20 to 45 and 45 to 70) give x_r/H 6.18 and 5.61 with `sla`, 7.07 and
7.86 with `max-extent`: the bubble breathes on time scales of tens of H/U,
and the grey area of `max-extent` grows rather than shrinks once the
disturbances of the start have left (its stress at x/H = 1 falls from 4.6
to 2.6). Behind the reattachment, on cells of 0.15 to 0.2 H, the resolved
stress of `sla` is 30 % above the measured at x/H = 6 and 10.

The mesh has a lesson of its own. A block mesh carries the cells of the
step-top wall through the whole wake at y = H. A first mesh had y⁺ ≈ 1
there (Δy 0.001 H, the low-Re wall of SST): once the `max-extent` shear
layer rolled up, at t ≈ 16, its eddies crossed that sheet of cells at
Courant numbers above 100, the scheme began to feed kinetic energy that
the eddy viscosity took out again (the ledger showed it first), and the
run went unstable. With cells of 0.01 H at y = H and the automatic wall
treatment of SST the Courant number stays at or below 5 and both runs stay
clean. On the first mesh Δ_SLA had also left the shear layer at the edge
almost without eddy viscosity (Δ ≈ 0.005 H): with two outer iterations
per step it diverged there, so the case keeps four.

Run `python3 tools/check/les_grey_area.py` (the 2D precursor against the
experiment and against the committed inflow table, and four steps with
each length; about 2 minutes after the build); `--output MAX_DIR SLA_DIR`
judges finished runs (each may list the folders of a run and its
continuations from the restart file, comma-separated), `--figure PREFIX`
draws the pictures. Cases
[`les_backstep_ddes.toml`](../cases/flow.md#transient-flow) and
[`les_backstep_ddes_precursor.toml`](../cases/flow.md#transient-flow),
recipe [479p](../recipes/les.md#les-grey-area).

* **Coarse.** One mesh, three to nine times coarser than the published
  DDES of steps (0.014 to 0.04 H in the shear layer), with walls at y⁺ 2
  to 7 instead of below 1; a span of 2 H with 16 cells. The modelled part
  of the shear stress is not in the statistics, so the profiles compare
  the resolved part with the measured total. The shielded-σ blend and
  IDDES are not run here; the outlet is a pressure outlet behind cells
  that grow to 2.6 H, not a convective one.

---

<a id="les-vof"></a>
## 507. Two fluids that mix, a dam that breaks onto a box, a jet that plunges into a pool

A large-eddy simulation keeps the large eddies and models the small ones.
With two fluids the filter also cuts through the interface: it leaves a flux
of the volume fraction, and a surface tension of the folds that the mesh does
not see. `[les]` now runs with `[vof]`, every subgrid model of the single
fluid included, and `[les.interface]` adds these terms, each behind its own
switch. `model = "k-equation"` solves one more equation, for the energy of the
small eddies; the work of the interface terms goes into it. It also runs with
one fluid: on the [Taylor–Green vortex of entry 479b](#les-subgrid) (32³ cells)
the dissipation peaks at 0.0122 at t = 6.4, 4 % below the direct simulation,
with 0.0079 from the model and 0.0020 from the scheme. Like the static models
there it peaks too early (t = 9 in the direct simulation).

**First measure, then switch on.** `les_vof_rayleigh_taylor.toml` lays a heavy
fluid on a light one (density ratio 3) with twelve waves. The run on 64 × 64 ×
128 cells without a model is the reference. `foehn call post.apriori` filters
its fields, takes the exact subgrid terms and compares each model with them.

<img src="../figures/gallery/les_vof_apriori.png" alt="Two bar charts of the closures at 1.5, 3 and 5 s with filters of 2 and 4 cells. Left, the correlation with the exact term: the flux of the volume fraction by scale similarity 0.64 to 0.8, bimodal 0.92 at 1.5 s and 0.57 to 0.63 later, gradient diffusion 0.1 to 0.2, the surface tension by scale similarity about 0.2, the power of the surface tension 0.08 to 0.46. Right, the coefficient of the best fit: 1.4 to 2.6 for scale similarity, 0.3 to 2 for the bimodal model, near 0 for the diffusion, 3.5 to 10 for the surface tension." width="1300" height="540">

- **The flux of the volume fraction:** both models follow the exact term, the
  bimodal one with a correlation of 0.9 while the interface is one folded
  sheet and 0.6 once it is torn, scale similarity with 0.65 to 0.8 all the
  time. A gradient diffusion, the usual choice for a scalar, reaches 0.1 to
  0.2.
- **The surface tension:** the scale-similarity model reaches only 0.2, and
  needs a factor anywhere from 2 to 12. It is there to be tried and stays off by
  default. On one flow and one mesh ratio this is no general verdict.
- The later times are a harder test than they should be: the fine mesh itself
  no longer resolves every fold after about 3 s.

<img src="../figures/gallery/les_vof_mixing.png" alt="Density in a vertical plane at 2, 3 and 4 s for four runs. The heavy fluid (red) sinks in fingers with rolled-up caps into the light one (blue), and mixed fluid of every density fills the middle at 4 s. The fine run in the left column shows thin folds; the three coarse runs beside it, without a model, with the k equation and with the σ model, show the same large fingers without the folds, and a layer that has grown a little further." width="1340" height="1260">

<img src="../figures/gallery/les_vof_mixing_height.png" alt="Two charts against time from 0.5 to 5 s. Left, the height of the bubbles: the fine run rises to 0.52 m at 3 s and 0.98 m at 5 s; the coarse run without a model is highest, 0.59 m at 3 s, the k equation and the σ model lie between. Right, the depth of the spikes: 0.76 m at 3 s in the fine run, 0.88 m without a model, 0.83 to 0.84 m with one; all reach the floor by 4 s." width="1300" height="520">

The same flow on 32 × 32 × 64 cells, against the fine run at t = 3 s:

| | Bubble height | Spike depth | Kinetic energy | Dissipation since the start |
|---|---:|---:|---:|---:|
| Fine mesh, no model | 0.52 m | 0.76 m | 1 | 60 mJ |
| No model | 0.59 m | 0.88 m | 1.26 | 51 mJ |
| σ model | 0.56 m | 0.84 m | 1.11 | 57 mJ |
| k equation | 0.57 m | 0.84 m | 1.08 | 60 mJ |
| k equation, flux by scale similarity (the case) | 0.56 m | 0.83 m | 1.05 | 61 mJ |
| k equation, bimodal flux | 0.56 m | 0.83 m | 1.04 | 62 mJ |
| k equation, bimodal flux, surface tension | 0.56 m | 0.86 m | 1.06 | 61 mJ |

- Without a model the coarse run keeps energy that the fine run has already
  dissipated, and the two fluids fall through each other too fast. Every
  subgrid model takes most of that error away, and nearly all of its work is
  done in cells that hold both fluids.
- The flux of the volume fraction adds a little more. The subgrid surface
  tension adds nothing, as its correlation says.
- Before 2 s all coarse runs have too little energy (0.6 to 0.85 of the fine
  one): the mesh damps the first waves, and no subgrid model can give that
  back.
- The bubbles of the fine run rise with h = α_b A g t², α_b 0.05 to 0.06
  between 2.5 and 3.5 s. Experiments give 0.057 ± 0.008, simulations that
  start from short waves only 0.025 ± 0.003 (Dimonte et al. 2004). This start
  has long waves, as the experiments have.

**A dam breaks onto a box** (`les_vof_dam_break_obstacle.toml`), the
experiment of Kleefsman et al. (2005): 0.55 m of water in a tank of 3.22 m, on
95 775 cells, five over the height of the box.

<img src="../figures/gallery/les_vof_dam_break.png" alt="The surface of the water at four times, coloured by its speed. At 0.47 s the sheet has run round the dark box with more than 4 m/s and has reached most of the floor behind it; at 0.63 s water stands up in front of the box and falls over it; at 0.97 s it climbs the end wall; at 1.75 s the wave comes back over the box and breaks towards the reservoir, where the water is almost at rest." width="1400" height="940">

<img src="../figures/gallery/les_vof_dam_break_gauges.png" alt="Four charts against time, 0 to 3 s: the measured curve in black, the run with the k equation in red, the run without a model in blue. The pressures 25 and 63 mm above the floor jump at 0.4 s to about 9 and 7 kPa and fall off; both runs lie up to 1 kPa above the measurement from 0.6 to 1.6 s. The water heights at x = 1.732 and 2.228 m rise when the front passes and again when the wave comes back at 1.7 and 2.1 s; the run without a model overshoots to 0.34 m at 2.4 s, the run with it stays near the measured 0.29 m." width="1300" height="840">

| | Measured | k equation and interface terms | Without a model |
|---|---:|---:|---:|
| First peak 25 mm above the floor (mean over 0.02 s) | 9.3 kPa | 9.1 kPa | 8.8 kPa |
| First peak 63 mm above the floor | 7.2 kPa | 7.3 kPa | 8.1 kPa |
| Highest water at x = 1.732 m, the wave that comes back | 0.293 m | 0.291 m | 0.344 m |
| Highest water at x = 2.228 m | 0.333 m | 0.382 m | 0.373 m |
| Rms deviation of the water height, both gauges | – | 25 mm | 32 mm |

- Up to the first impact the model changes little: the water is one smooth
  sheet. It pays off when the wave comes back from the end wall and breaks.
- From 0.6 to 1.6 s the pressure on the box is up to 1 kPa too high in both
  runs, so another cause than the subgrid model.
- **The energy.** Of the energy lost in 3 s the subgrid model takes 0.30 kJ,
  92 % of it in cells that hold both fluids, and the numerical scheme
  0.52 kJ. Without a model the scheme takes 0.78 kJ. On this mesh the scheme
  is still the larger part.
- The water gains 6 to 11 % more kinetic energy than gravity gives in the
  first 0.15 s. It does so with every time scheme and without `[les]` too: a
  limit of the volume of fluid on such a mesh.

**A jet plunges into a pool** at 12.5° (`les_vof_plunging_jet.toml`), with the
Reynolds and Weber numbers of Deshpande et al. (2012), on five cells over the
diameter.

<img src="../figures/gallery/les_vof_plunging_jet.png" alt="Speed of the water in the middle plane at 0.23, 0.38, 0.46 and 0.58 s, the air left blank. At 0.23 s the fast red jet dives into the blue pool, with a long air pocket under it and an open crater with a tall thin wall of water above it. At 0.38 s the jet runs flat under the surface and its end curls up over a second air pocket, while the first one drifts away at a depth of 0.2 m. At 0.46 s the crest has rolled over and closed that pocket. At 0.58 s the surface behind the jet is broken into several pockets and crests." width="800" height="400">

<img src="../figures/gallery/les_vof_plunging_jet_gauges.png" alt="Water height over the still pool on four vertical wires against time. A crest and then a deep trough pass the wires one after the other: the trough at x = 0.25 m at 0.16 s, 5 cm deep, at 0.35 m at 0.22 s, 9 cm, at 0.45 m at 0.27 s, 6 cm, at 0.60 m at 0.34 s, 7 cm. After 0.4 s the heights change by 1 to 3 cm." width="800" height="283">

- **The first plunge** opens a crater that travels along the pool: its trough
  passes the wires at x = 0.25, 0.35, 0.45 and 0.60 m at 0.16, 0.22, 0.27 and
  0.34 s, up to 9 cm deep. The air under the jet is cut off and carried down
  to 0.2 m.
- **Then the jet turns up.** From 0.38 s on it runs flat below the surface,
  and its crest rolls over and closes the next pocket (0.46 s), as in the
  paper. These pockets are smaller than the first one.
- **What it does not show:** a period of the cavities. The run of 0.6 s is too
  short for one, so nothing here is compared with the published period.
- **The water:** 2 994 cm³ more than at the start, the same as the flow through
  the boundaries to 10⁻¹³ m³; 5 cm³ of spray left through the open top. While
  spray crosses the top (0.34 to 0.54 s) the mass balance of a step is off by
  up to 5·10⁻⁵ of the inflow, and the run warns (BAL001).
- **The energy:** the subgrid model takes 5.7 J, 98 % of it in cells that hold
  both fluids, and the numerical scheme 6.0 J. With five cells over the
  diameter this is a coarse simulation. The cells grow below z = −0.16 m,
  where the first cavity ends up.

```sh
C=examples/cases/flow
target/release/foehn flow $C/les_vof_rayleigh_taylor.toml --out output/rt_les
target/release/foehn flow $C/les_vof_rayleigh_taylor.toml --out output/rt_fine \
    --set les.model=none --set 'les.interface.volume_fraction_flux=none' \
    --set 'mesh.generate.cells=[64,64,128]' --set time.time_step=5e-3 --set time.steps=1000
target/release/foehn flow $C/les_vof_dam_break_obstacle.toml --out output/dam
target/release/foehn flow $C/les_vof_plunging_jet.toml --out output/jet
python3 -m tools.plot.les_vof mixing output/pictures output/rt_fine "k equation=output/rt_les"
python3 -m tools.plot.les_vof dam output/pictures "k equation=output/dam"
python3 -m tools.plot.les_vof jet output/pictures output/jet
```

Run `python3 tools/check/les_vof.py` for the tests, a restart, the first 2 s of
the mixing with its subgrid terms, and the first impact of the dam break
against the experiment. Keys on the
[key page](../cases/flow-keys.md#les-interface), recipe
[507](../recipes/les.md#les-vof), plan
[step 38](../requirements/step38-les-multiphase.md).

**On a GPU** (NVIDIA Quadro RTX 4000, 25 December 2026): ten steps of the dam
break on 95 775 cells give the same fields as on the CPU, to 1.6·10⁻¹⁰ of their
range. A cell and step takes 1 473 ns instead of 7 599 ns on the CPU of that
machine, 5.2 times as fast; copies between the two take 0.4 % of the run. The
row is `python3 tools/check/gpu_sweep.py --no-sizes --only "VOF: LES"`.

* **One mesh ratio.** The coarse runs have half the resolution of the fine
  one; larger ratios are in [entry 522](#les-vof-closures).
* **Not with** the dynamic procedure or a wall model (LES001); the flux of the
  volume fraction not with the energy equation. The run names what it leaves
  out (LIM012).

<a id="les-vof-closures"></a>
## 522. Which closure for two fluids, on meshes two to six times too coarse

[Entry 507](#les-vof) tested the closures of a large-eddy simulation of two
fluids on filtered fields, and in runs with half the resolution. Here every
closure runs on meshes with cells 2, 3, 4 and 6 times as large as those of a
fine run, in two flows: 84 runs in all. `foehn call post.aposteriori` filters
the fine run to each coarse mesh and compares energy, spectra, interface,
layer and drops at every common time.

**Turbulence that decays around two flat interfaces**
(`les_vof_decaying_turbulence.toml`), after Trontin et al. (2010) and
Saeedipour & Schneiderbauer (2021): a layer of one fluid in another of the same
density and viscosity, so that nothing but the surface tension tells them
apart. The fine run has 72³ cells and no model; its numerical scheme takes
0.1 % of the energy, so it resolves the flow.

<img src="../figures/gallery/les_vof_times_turbulence.png" alt="Speed in a vertical plane of the fine run with the two interfaces as black lines. At 0.1 s large red and green patches up to 3 m/s and two smooth waves; at 0.3 s the interfaces are folded and the patches stretched; at 0.5 s many small folds and closed loops, mostly below 2 m/s; at 1.2 s nearly everything is slow and blue, with a few round drops." width="1380" height="380">

<img src="../figures/gallery/les_vof_meshes_turbulence.png" alt="Speed at 0.5 s in the same plane, four columns: the fine run filtered, no model, σ model, k equation. At mesh ratio 2, above, all three runs show the folds of the fine run at nearly the same places, the one without a model with more red. At mesh ratio 4, below, the run without a model is red over a third of the plane, the other two have the colours of the fine run and a smoother interface with fewer closed loops." width="1380" height="700">

Mean of 0.4 to 0.8 s, run over the filtered fine run:

| Resolved kinetic energy at mesh ratio | 2 | 3 | 4 | 6 |
|---|---:|---:|---:|---:|
| No model | 1.28 | 1.56 | 1.92 | 2.87 |
| σ model | 1.14 | 1.24 | 1.27 | 1.38 |
| k equation | 1.11 | 1.17 | 1.18 | 1.21 |
| k equation, flux by scale similarity | 1.11 | 1.17 | 1.19 | 1.22 |
| k equation, bimodal flux | 1.12 | 1.18 | 1.19 | 1.22 |
| k equation, surface tension | 1.09 | 1.16 | 1.18 | 1.21 |
| k equation, surface tension × 4 | – | 1.15 | 1.17 | 1.21 |
| k equation, ν_sgs damped at the interface | – | 1.29 | 1.39 | 1.62 |
| k equation, half upwind at the interface | – | 1.11 | 1.09 | 1.01 |
| Flux by scale similarity without a subgrid model | – | 1.56 | 1.93 | 2.88 |

- **The subgrid viscosity does the work, and the more the coarser the mesh.**
  The k equation holds the energy at every ratio, and its own subgrid energy
  is right where it matters: 1.1 and 0.9 times the exact one at ratios 4 and
  6 (1.8 at ratio 2, where little is left to model).
- **Half upwind at the interface looks best and is not.** It takes the energy
  out of the small scales, down to 0.4 to 0.5 of what they should have; the
  k equation alone has 0.7 to 1.5.
- **Damping ν_sgs at the interface is wrong here.** With equal densities the
  interface is no wall for the eddies.
- **What is missing is below the mesh.** Up to 0.8 s the fine run spends 0.29 J
  of its 1.5 J on stretching the interface against the surface tension. The
  runs with the k equation see 0.22, 0.15, 0.10 and 0.06 J of it at ratios 2,
  3, 4 and 6, so energy stays in the flow that should have gone into folds and
  drops. The model of the subgrid surface tension gives back a tenth of the
  difference even with four times its coefficient.
- **Drops.** Their mean size (d₃₂) comes out within 10 % at every ratio with
  the k equation, their number does not: right at ratio 2, half at ratio 3,
  40 % at ratio 4, a quarter at ratio 6.
- **The flux of the volume fraction** carries the layer across the folds. In
  the first 0.3 s the layer is 5 to 6 % too thin at ratio 6 with the k equation
  alone, 2 to 4 % with a flux model and within 1.5 % with the bimodal flux at
  twice its constant. Later it only smears the interface a little more.

**Mixing by gravity** (`les_vof_rayleigh_taylor.toml`, density ratio 3), the
flow of entry 507 with a fine run of 72 × 72 × 144 cells.

<img src="../figures/gallery/les_vof_meshes_mixing.png" alt="Density in a vertical plane at 2.5 s, four columns: the fine run filtered, no model, k equation, k equation with the bimodal flux; three rows for the mesh ratios 2, 4 and 6. At ratio 2 all runs show the fingers and the round cap of the fine run. At ratio 4 the fingers are plain columns that end a little higher. At ratio 6 the fine run still fills 0.5 to 1.3 m with mixed fluid, the runs show only a wavy surface between 0.8 and 1.2 m." width="1380" height="1212">

| Run over the filtered fine run, at mesh ratio | 2 | 3 | 4 | 6 |
|---|---:|---:|---:|---:|
| **Thickness of the mixed layer**, mean of 2 to 3 s | | | | |
| No model | 0.98 | 0.89 | 0.74 | 0.53 |
| σ model | 0.97 | 0.87 | 0.72 | 0.51 |
| k equation | 0.97 | 0.88 | 0.74 | 0.52 |
| k equation, flux by scale similarity | 0.99 | 0.91 | 0.77 | 0.55 |
| k equation, bimodal flux | 1.01 | 0.93 | 0.79 | 0.56 |
| k equation, bimodal flux × 2 | – | 0.98 | 0.84 | 0.60 |
| **Resolved kinetic energy** at 3 s | | | | |
| No model | 1.35 | 1.42 | 1.21 | 0.96 |
| σ model | 1.22 | 1.19 | 0.95 | 0.73 |
| k equation | 1.19 | 1.18 | 1.00 | 0.86 |
| k equation, flux by scale similarity | 1.16 | 1.09 | 0.85 | 0.63 |
| k equation, bimodal flux | 1.15 | 1.07 | 0.83 | 0.68 |
| k equation, bimodal flux × 2 | – | 1.00 | 0.75 | 0.63 |

- **A coarse mesh starts late.** The shortest of the twelve waves at the start
  is 0.17 m long: 12 cells of the fine mesh, 6, 4, 3 and 2 of the coarse ones.
  At 2 s the layer is 7, 20, 35 and 57 % too thin without a model, and a
  subgrid viscosity makes it a little thinner still. So the energies at ratios
  4 and 6 are right or wrong for the wrong reason: too little potential energy
  has been set free, and too little of it dissipated.
- **Here the flux of the volume fraction pays.** It is the only closure that
  widens the layer, the bimodal one with twice its constant most.
- **It also feeds the k equation.** Alone, the equation has 0.7 of the exact
  subgrid energy at ratio 2, but 0.3, 0.13 and 0.02 at ratios 3, 4 and 6: what
  feeds the small scales here is gravity, through that flux. With the bimodal
  flux it is 1.6, 0.95, 0.6 and 0.2.
- **The surface tension model and the damping** take the k equation back to
  nearly nothing; those runs are close to the one without a model.
- **Drops** are out of reach: a tenth to a third of their number at every mesh
  ratio, with every closure.

**All of it in one chart:**

<img src="../figures/gallery/les_vof_ratios.png" alt="Eight charts over the mesh ratio 2 to 6, run over filtered fine run, six closures each. Mixing: the kinetic energy falls from about 1.1 to 0.5 to 0.65, the thickness of the layer from 1 to 0.5 to 0.56, highest with the bimodal flux, the interface area from 0.95 to 0.72, the number of drops is 0.3 or less. Turbulence: the kinetic energy without a model climbs from 1.3 to 2.9, with the σ model from 1.15 to 1.38, with the k equation from 1.1 to 1.2 whatever interface term is added; the small scales without a model from 2.5 to 12.6, with the k equation from 0.7 to 1.5; the interface area stays at 0.6 to 0.8; the number of drops falls from about 1 to 0.2." width="1500" height="870">

**What to use:** the k equation; with it the bimodal flux where gravity mixes
the fluids, with `flux_constant = 1.0` when the cells are three times too
coarse or more; none of the other terms. The defaults (every interface term
off) stay. A good correlation on filtered fields (entry 507) is not enough: in
the turbulence the same flux that correlates well changes the energy by 1 %.

* **Two flows are no proof for all.** The density ratios are 1 and 3; for air
  and water the comparison is still to be made.
* **The fine run of the mixing** is itself coarse for its drops: their number
  depends on its mesh.
* **Only averages count.** After about 0.4 s of the turbulence a coarse run
  no longer follows the fine one eddy by eddy.

```sh
python3 tools/check/les_vof_closures.py --study
S=target/les-vof-closures/study
python3 -m tools.plot.les_vof ratios output/pictures $S
python3 -m tools.plot.les_vof times output/pictures $S turbulence 0.1 0.3 0.5 1.2
python3 -m tools.plot.les_vof meshes output/pictures $S turbulence 0.5 none sigma k
python3 -m tools.plot.les_vof meshes output/pictures $S mixing 2.5 none k k+bimodal
```

The study takes about four hours on four cores. Run
`python3 tools/check/les_vof_closures.py` for a small version of it with one
line per step. Recipe [522](../recipes/les.md#les-vof-closures), keys on the
[key page](../cases/flow-keys.md#les-interface), plan
[step 38](../requirements/step38-les-multiphase.md).
