# Large-eddy simulation

Part of the [Example gallery](../gallery.md): the numerics that scale-resolving
simulation stands on (step 37, [stages LES0 to LES8](../requirements/step37-les-scale-resolving.md);
keys on the [key page](../cases/flow-keys.md#les-numerics)).

| # | Example | Stage | Feature |
|---|---|---|---|
| 479a | [Where the kinetic energy goes in an inviscid vortex](#les-numerics) | LES0a | `[solver.momentum] kinetic_energy_preserving`, `[solver] rhie_chow = "transient"`, the kinetic-energy ledger as the measure |
| 479b | [Four subgrid models on the Taylor–Green vortex at Re 1 600](#les-subgrid) | LES1 (D481) | `[les]` (`model` sigma, wale, vreman, amd, none; `constant`; `filter_width` cube-root, max-extent, face-distance), fields `nu_sgs`, `filter_width`, `sgs_viscosity_ratio`, ledger column `subgrid_dissipation`, LES001, `tools/check/les_subgrid.py` |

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

<img src="../figures/gallery/les_taylor_green_vorticity.png" alt="Two colour maps of the plane z = pi of a 64 cubed Taylor-Green vortex at t = 10 with the sigma model. Left, the vorticity magnitude in a magma colour map: thin sheets and rolled-up filaments of high vorticity, up to about 15, wind through the plane. Right, the ratio of the subgrid to the molecular viscosity on a logarithmic scale: zero in the quiet regions, up to about 5 in the sheets where the resolved gradients are strongest." width="1920" height="672">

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
  64³ run of the field image shows the trend, a 128³ run waits for faster
  hardware.
