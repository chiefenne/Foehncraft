# Large-eddy simulation

Part of the [Recipes](../recipes.md): the numerics that scale-resolving
simulation stands on (step 37; keys on the
[key page](../cases/flow-keys.md#les-numerics)).

| # | Recipe |
|---|---|
| 479a | [Run a transient flow with low numerical dissipation](#les-numerics) |
| 479b | [Run a large-eddy simulation with a subgrid model](#les-subgrid) |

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
