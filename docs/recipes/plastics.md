# Plastics: melts and moulding

Part of the [Recipes](../recipes.md): polymer melts and other fluids whose viscosity follows the flow, on the way to mould filling ([step 41](../requirements/step41-melting-solidification.md), the plastics block).

| # | Recipe |
|---|---|
| 519 | [Give a melt its viscosity law](#melt-viscosity) |

---

<a id="melt-viscosity"></a>
## 519. Give a melt its viscosity law

**The material says it.** A material with a `rheology` table is a fluid
whose viscosity follows the shear rate, and with a shift also the
temperature and the pressure. The table replaces the material's
`viscosity`:

```toml
[fluid]
material = "melt"

[materials.melt]
density = 1000.0
specific_heat = 2000.0
conductivity = 0.2

[materials.melt.rheology]
model = "cross_wlf"
d1 = 1.0e11              # Pa s
d2 = 373.15              # K
d3 = 2.0e-7              # K/Pa
a1 = 25.0
a2 = 51.6                # K
critical_stress = 3.0e4  # Pa
index = 0.3
```

**Which law.** Take the one your data sheet or your fit is written in:

| `model` | Viscosity | Keys | For |
|---|---|---|---|
| `power_law` | K γ̇ⁿ⁻¹ | `consistency`, `index` | a first estimate, exact checks |
| `cross` | η₀ / (1 + (η₀ γ̇/τ*)¹⁻ⁿ) | `zero_shear`, `critical_stress`, `index` | melts at one temperature |
| `carreau_yasuda` | η∞ + (η₀ − η∞)(1 + (λ γ̇)ᵃ)^((n−1)/a) | `zero_shear`, `time`, `index`; `infinite_shear` (0), `transition` (2) | solutions, blood, melts |
| `herschel_bulkley` | τ_y (1 − e^(−m γ̇))/γ̇ + K γ̇ⁿ⁻¹ | `yield_stress`, `consistency`; `index` (1: Bingham), `regularisation` (1000 s) | pastes, slurries, gels |
| `cross_wlf` | the Cross law with η₀(T, p) = D₁ exp(−A₁ (T − T*)/(A₂ + T − T*)), T* = D₂ + D₃ p, A₂ = Ã₂ + D₃ p | `d1`, `d2`, `a1`, `a2`, `critical_stress`, `index`; `d3` (0) | thermoplastic melts |

`index` below 1 thins with shear, above 1 thickens. A key of another law
is refused (`RHE001`), so a typing mistake does not pass as a default.

**Temperature and pressure.** `cross_wlf` has both in its form. The other
laws take them by a shift of the whole curve, η(γ̇, T, p) = a η_ref(a γ̇):

```toml
shift = "arrhenius"            # or "wlf" with c1 and c2
activation_energy = 5.0e4      # J/mol
reference_temperature = 503.15 # K, where the values of the law hold
pressure_coefficient = 2.0e-8  # 1/Pa, the factor e^(β (p − p_ref))
```

The temperature is that of `[energy]`; without it the fluid has the
temperature of `[fluid] temperature`. The pressure is the absolute one.

**Shear heating.** `[energy] viscous_heating = true` adds Φ = η γ̇² to the
energy equation with the viscosity of the law. In a melt it is rarely
small: the layer at the wall of a gate or a die heats by several kelvin
while the walls stay at their temperature.

**What to look at.** The cell fields `viscosity` (Pa s) and `shear_rate`
(1/s) are in the field files beside the velocity, the pressure and the
temperature. The Reynolds number of the report uses the viscosity at a
shear rate of 1/s and the start conditions.

**Where nothing shears.** A power law has no viscosity at rest: on a
centre line or in a dead corner it would be endless. Shear rates below
`min_shear_rate` (default 10⁻⁶ 1/s) count as that, and `max` caps the
viscosity (default 10¹² Pa s). A cap a few hundred times the viscosity at
the wall changes nothing in the result and keeps the linear solvers at
ease; a law with a plateau (`cross`, `carreau_yasuda`, `cross_wlf`) needs
none.

**A steady run.** It starts from a uniform velocity, which has no shear
inside and all of it at the walls. The viscosity of a face therefore moves
by at most a factor of 2 per outer iteration, from the value at 1/s on;
near the end this limit does nothing. A melt is a slow, thick flow: the
march is about three times shorter with `[solver.momentum] relaxation =
0.97` than with 0.9 (`power_law_slit.toml`: 560 against 1500 outer
iterations on its finest mesh). If the residuals swing or stall,
`relaxation = 0.5` in the `rheology` table damps the viscosity itself; a
law without a plateau needs it where the viscosity sits at its cap (an
index of 0.3 stalled at a residual of 10⁻⁶ without it and converged in 560
iterations with it).

**A run in time.** With a law the pressure corrector of a transient run
is the SIMPLEC form by itself (`[solver] corrector = "auto"`): the other
one diverges in a thick fluid within some tens of time steps.

**The start temperature matters.** The start value of the viscosity is
taken at the start temperature of `[energy]` (one number), else at
`[fluid] temperature`, which is 20 °C by default: a thermoplastic is glass
there and the run would start with the largest viscosity there is. Give
the melt temperature in one of the two.

**The values are yours.** The material database has no polymer grades
yet. The numbers of `melt_slit_die.toml` are round ones in the range of an
amorphous thermoplastic, not a grade.

**Not yet with a law** (`RHE002`): turbulence models, `[les]`, `[vof]`,
`[two_fluid]`, `[species]`, `[regions]`, a material that melts, a variable
density, Runge–Kutta schemes, the coupled algorithm, several ranks. Mould
filling with a free surface is the next stage.

Cases: `power_law_slit.toml`, `power_law_slit_heating.toml`,
`melt_slit_die.toml`; [gallery 519](../gallery/plastics.md#melt-viscosity).
