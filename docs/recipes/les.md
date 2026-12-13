# Large-eddy simulation

Part of the [Recipes](../recipes.md): large-eddy and hybrid RANS-LES
simulation (step 37; keys on the
[key page](../cases/flow-keys.md#les-numerics)).

| # | Recipe |
|---|---|
| 479a | [Run a transient flow with low numerical dissipation](#les-numerics) |
| 479b | [Run a large-eddy simulation with a subgrid model](#les-subgrid) |
| 479c | [Average an LES over its homogeneous directions](#les-statistics) |
| 479d | [Run a hybrid RANS-LES on k-ω SST](#les-hybrid) |
| 479e | [Feed turbulence into an LES through a velocity inlet](#les-inflow) |

---

<a id="les-numerics"></a>
## 479a. Run a transient flow with low numerical dissipation

**Take the kinetic-energy-preserving convection and the transient
Rhie–Chow form, and read the loss from the ledger.**

```toml
[solver]
algorithm = "piso"
outer_iterations = 20        # converged outer iterations (Crank–Nicolson)
outer_tolerance = 1e-9
rhie_chow = "transient"      # pressure smoothing scales with the step

[solver.momentum]
scheme = "central"
kinetic_energy_preserving = true   # arithmetic face mean, no limiter, no bounding

[time]
scheme = "crank-nicolson"

[balance]
every = 10
```

- `kinetic_energy_preserving` needs `scheme = "central"` and
  `central_blending = 1` (CASE004 otherwise). Face fluxes must be divergence
  free: converge the pressure tightly and use outer iterations.
- `rhie_chow = "transient"` is refused in steady runs; results at a steady
  state then depend on the step, which is why the default stays D27.
- The numerical dissipation of the run is in `balance.csv` (columns
  `scheme_dissipation` and `pressure_dissipation`) and in the log; compare it
  with the subgrid dissipation of `[les]` ([479b](#les-subgrid)).
- `python3 tools/check/les0_numerics.py` runs the Taylor–Green case with all
  variants and prints PASS or FAIL per step.

---

<a id="les-subgrid"></a>
## 479b. Run a large-eddy simulation with a subgrid model

**Add `[les]` to a transient case with the low-dissipation numerics of
[479a](#les-numerics); read the subgrid and numerical dissipation from the
ledger.**

```toml
[les]
model = "sigma"              # sigma (default) | wale | vreman | amd | none
# constant = 1.35            # the published value of the model by default
filter_width = "cube-root"   # cube-root (default) | max-extent | face-distance

[solver]
algorithm = "piso"
outer_iterations = 10
rhie_chow = "transient"

[solver.momentum]
scheme = "central"
kinetic_energy_preserving = true

[time]
scheme = "crank-nicolson"

[balance]
every = 4                    # balance.csv gets the column subgrid_dissipation
```

- `[les]` needs a transient, laminar case (no `[turbulence]`; hybrid
  RANS-LES comes with LES3), one rank, no regions, no multiphase model, no
  all-speed form, and for now no energy, species or scalars (LES001).
- σ is the default: it vanishes at walls with the right y³ and in pure shear,
  so a wall-resolved LES needs no damping function. WALE is closest in time on
  the Taylor–Green vortex; Vreman and AMD are there for comparison.
- `model = "none"` runs an implicit LES with the same fields and ledger
  rows: compare its numerical dissipation with the subgrid dissipation of a
  model run.
- The quality check is in the ledger: at the dissipation peak the subgrid row
  should be clearly above the numerical row. The fields `nu_sgs`,
  `sgs_viscosity_ratio` and `filter_width` show where the model acts.
- `python3 tools/check/les_subgrid.py` runs the five models on the
  Taylor–Green vortex at Re 1 600 and checks the peak against the DNS.

---

<a id="les-statistics"></a>
## 479c. Average an LES over its homogeneous directions

**Name the homogeneous directions in `[output.statistics]`; the profile,
spectra and correlations come out as tables.**

```toml
[output.statistics]
start = 100.0                # after the start-up has washed out
homogeneous = ["x", "z"]     # a channel: average over the planes y = const
spectra = true               # E(k) and R(r) along x and z
```

- The cells must form equally spaced lines along each homogeneous direction
  (a generated or structured hex mesh); otherwise the run stops with an
  error at the start.
- `statistics_profile.csv`: the plane means, rms and covariances over the
  remaining coordinate; `statistics_spectra_<axis>.csv` (E_uu, E_vv, E_ww
  over the wavenumber, m³/s²) and `statistics_correlation_<axis>.csv`
  (R_uu, R_vv, R_ww over the separation).
- Start the statistics after the transient: in a channel watch the wall
  force in `forces.csv` level off.
- `python3 tools/check/les_statistics.py --output DIR` reads a channel run
  in wall units against the law of the wall and Dean's correlation.

---

<a id="les-hybrid"></a>
## 479d. Run a hybrid RANS-LES on k-ω SST

**Take a transient SST case with low-dissipation numerics and add
`[turbulence.hybrid]`.**

```toml
[turbulence]
model = "k-omega-sst"
wall_treatment = "low-re"      # first cell at y+ ≈ 1

[turbulence.hybrid]
model = "iddes"                # ddes (default) | iddes | shielded-sigma
# length = "sla"               # ddes and shielded-sigma: the shear-layer-adapted length

[solver]
algorithm = "piso"
rhie_chow = "transient"

[solver.momentum]
scheme = "central"
kinetic_energy_preserving = true

[time]
scheme = "crank-nicolson"
```

- IDDES resolves attached boundary layers away from the wall (wall-modelled
  LES); DDES keeps them in RANS and resolves only separated regions.
- `shielded-sigma` needs no `[les]` section: it uses the σ model with its
  published constant in the LES region.
- The output has `les_region` (0 RANS, 1 LES) and `hybrid_length` (Δ).
- Steady cases and ranks are refused (LES001); other turbulence models
  cannot take the option.

---

<a id="les-inflow"></a>
## 479e. Feed turbulence into an LES through a velocity inlet

**Add `[[synthetic_inflow]]` for the inlet with the Reynolds stresses and
the eddy size you expect there.**

```toml
[boundary.inlet]
type = "velocity-inlet"
velocity = [1.0, 0.0, 0.0]

[[synthetic_inflow]]
boundary = "inlet"
reynolds_stress = [0.01, 0.01, 0.01, 0.0, 0.0, 0.0]   # uu vv ww uv uw vw (m²/s²)
length_scale = 0.15          # eddy size σ (m), at least two cells
method = "divergence-free"   # divergence-free (default) | sem
seed = 2026
```

- The inlet must be a velocity inlet whose values do not change in time;
  steady cases and ranks are refused (LES002).
- The tensor must be positive semi-definite (realizable); a boundary-layer
  inlet takes uv < 0.
- Keep `divergence-free`: `sem` puts several times more pressure noise into
  the domain ([479e](../gallery/les.md#les-inflow)).
- Read the development of the turbulence from `[output.statistics]` with
  `homogeneous` set to the directions along the inlet
  ([479c](#les-statistics)).
- `python3 tools/check/les_inflow.py` runs both methods and prints PASS or
  FAIL per step.
