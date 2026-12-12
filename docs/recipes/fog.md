# Fog in the gas

Part of the [Recipes](../recipes.md): water droplets that nucleate and
grow in a supersaturated gas (`[fog]`; the keys are on the
[key page](../cases/flow-keys.md#fog)).

| # | Recipe |
|---|---|
| 390d | [Let fog form where humid gas meets cold air](#fog-mixing) |
| 407x | [Let fog form on condensation nuclei](#fog-nuclei) |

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
scheme = "bdf1"                  # the fog fields are first order in time anyway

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
scales the rate for a calibration, but cannot replace missing nuclei:
for those use `[[fog.nuclei]]` ([407x](#fog-nuclei)).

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

---

<a id="fog-nuclei"></a>
## 407x. Let fog form on condensation nuclei

**Add one `[[fog.nuclei]]` table per population of particles.** Give the
nuclei per kg of gas, the median dry radius and spread of their sizes and
their hygroscopicity κ; insoluble particles (κ = 0) take a contact angle
instead. `number` holds at the start and at every inlet; `initial` and
`boundary` set other values.

```toml
[fog]
nodes = 2
max_sub_steps = 2000

[[fog.nuclei]]
name = "sulphate"          # fields fog_nuclei_sulphate, fog_free_sulphate
number = 3e8               # per kg of gas: the ambient air
median_radius = 4e-8       # dry, m
spread = 1.8               # geometric standard deviation
kappa = 0.6                # ammonium sulphate; NaCl 1.28, aged organics 0.1
boundary = { xmin = 2e9 }  # the exhaust brings more

[[fog.nuclei]]
name = "soot"
number = 1e8
median_radius = 3e-8
kappa = 0.0                # insoluble
contact_angle = 30.0       # degrees: Fletcher's heterogeneous nucleation
```

Typical numbers: clean marine air 10⁸, continental 10⁹, polluted air and
exhausts 10¹⁰ particles per kg. Homogeneous nucleation still runs where
the saturation is high enough (`fog.nucleation = "none"` switches it
off). The droplets carry the dry volume of their nuclei (`fog_core`) and
its hygroscopic part (`fog_solute`), so they grow along their Köhler curve
and give their nuclei back when they shrink below the critical radius.

**Run and look.**

```bash
target/release/foehn flow examples/cases/flow/fog_nuclei_plume.toml --out output/fog_nuclei_plume
python3 -m tools.plot.fog_nuclei OUT_DIR output/fog_nuclei_plume
```

`fog.csv` has `activated_s` (nuclei activated per second) and `removed_s`
(droplets that fell back or evaporated away per second) next to the
homogeneous `nucleated_s`. The droplets per m³ are `fog_m0` × ρ × 10¹²,
the free nuclei per kg `fog_free_<name>` × 10⁹.

Gallery: [407x](../gallery/fog.md#fog-nuclei).
