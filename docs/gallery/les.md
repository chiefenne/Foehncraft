# Large-eddy simulation

Part of the [Example gallery](../gallery.md): the numerics that scale-resolving
simulation stands on (step 37, [stages LES0 to LES8](../requirements/step37-les-scale-resolving.md);
keys on the [key page](../cases/flow-keys.md#les-numerics)).

| # | Example | Stage | Feature |
|---|---|---|---|
| 479a | [Where the kinetic energy goes in an inviscid vortex](#les-numerics) | LES0a | `[solver.momentum] kinetic_energy_preserving`, `[solver] rhie_chow = "transient"`, the kinetic-energy ledger as the measure |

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
LES0: the filter width, the per-face blending field, the subgrid terms of the
ledger and the viscous Taylor–Green at Re 1 600 against the spectral reference
(LES0b, LES1). The field images of the stage come with the first subgrid
model, LES1.
