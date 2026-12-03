# Fog in the gas

Part of the [Recipes](../recipes.md): water droplets that nucleate and
grow in a supersaturated gas (`[fog]`; the keys are on the
[key page](../cases/flow-keys.md#fog)).

| # | Recipe |
|---|---|
| 390d | [Let fog form where humid gas meets cold air](#fog-mixing) |

---

<a id="fog-mixing"></a>
## 390d. Let fog form where humid gas meets cold air

**Give the gas the fog liquid as a species and add `[fog]`.** The liquid
is the condensed species `H2O(L)` (not the closure species); the gas needs
the mixture properties and the energy equation, the case a `[time]` table.

```toml
[energy]
initial = 268.15
density = "variable"

[species]
names = ["H2O", "H2O(L)", "O2", "N2"]
initial = { mass_fractions = { H2O = 0.002, O2 = 0.2325, N2 = 0.7655 } }
properties = "mixture"

[fog]
nucleation = "self-consistent"   # classical theory with Girshick-Chiu (default)
nodes = 2                        # 4 moments fog_m0 .. fog_m3
max_sub_steps = 2000             # strong nucleation needs more than the default 400

[time]
scheme = "bdf1"                  # BDF2 undershoots the moments at nucleation fronts

[solver]
outer_iterations = 4             # at least 2 (FOG001): the mixture h-form correction is deferred

[output]
derived = ["humidity"]           # saturation_ratio, relative_humidity, dew_point
```

No fog enters with an inlet; give the inlets their vapour (and no
`H2O(L)`). Where fog is to form by mixing, look at the mixing line first:
homogeneous nucleation needs a saturation ratio of about 4 or more near
room temperature, which the mixing of an unsaturated warm humid stream
with cold air reaches (90 °C, Y_H2O = 0.40 with −5 °C air: S ≈ 8); a
cold spray in humid air does not (S ≈ 2 in the cell mean). `factor`
scales the rate for a calibration, but cannot replace missing nuclei.

**Run and look.**

```bash
target/release/foehn flow examples/cases/flow/fog_humid_plume.toml --out output/fog_humid_plume
target/release/foehn flow examples/cases/flow/fog_quench_duct.toml --out output/fog_quench_duct
python3 -m tools.plot.fog_fields OUT_DIR output/fog_humid_plume output/fog_quench_duct
```

`fog.csv` has per step the vapour turned into fog (kg/s), its latent heat
(W), the droplets nucleated per second, the fog liquid and droplets in the
domain, the largest saturation ratio, and the cells whose fog step used up
`max_sub_steps` (FOG002 at the end of the run; more sub-steps or a
shorter time step). The fields have `Y_H2O_L` (the fog liquid) and the
moments; the mean diameter is d10 = 2 μ₁/μ₀ (the scaled fields give µm:
`2 * fog_m1 / fog_m0`).

Gallery: [390d](../gallery/fog.md#fog-mixing).
