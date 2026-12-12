# Large-eddy simulation

Part of the [Recipes](../recipes.md): the numerics that scale-resolving
simulation stands on (step 37; keys on the
[key page](../cases/flow-keys.md#les-numerics)).

| # | Recipe |
|---|---|
| 479a | [Run a transient flow with low numerical dissipation](#les-numerics) |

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
  with the subgrid dissipation once LES1 is in.
- `python3 tools/check/les0_numerics.py` runs the Taylor–Green case with all
  variants and prints PASS or FAIL per step.
