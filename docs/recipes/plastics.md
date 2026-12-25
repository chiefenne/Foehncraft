# Plastics: melts and moulding

Part of the [Recipes](../recipes.md): polymer melts and other fluids whose viscosity follows the flow, on the way to mould filling ([step 41](../requirements/step41-melting-solidification.md), the plastics block).

| # | Recipe |
|---|---|
| 519 | [Give a melt its viscosity law](#melt-viscosity) |
| 544 | [Fill a mould with a melt](#mould-filling) |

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

**Not yet with a law** (`RHE002`): turbulence models, `[les]`,
`[two_fluid]`, `[species]`, `[regions]`, a material that melts, a variable
density, Runge–Kutta schemes, the coupled algorithm, several ranks. Under a
free surface the law belongs to a phase of `[vof]`:
[recipe 544](#mould-filling).

Cases: `power_law_slit.toml`, `power_law_slit_heating.toml`,
`melt_slit_die.toml`; [gallery 519](../gallery/plastics.md#melt-viscosity).

---

<a id="mould-filling"></a>
## 544. Fill a mould with a melt

**Two fluids, one with a law.** A filling is a volume-of-fluid run: the
cavity holds air, the melt comes in through an inlet. The melt takes its
viscosity law in its phase, in place of `viscosity`; the keys are those of
`[materials.<name>.rheology]` ([recipe 519](#melt-viscosity)):

```toml
[fluid]                        # the air that the cavity holds
density = 1.2
viscosity = 1.8e-5

[vof]
scheme = "thinc"

[[vof.phase]]
name = "melt"
density = 1000.0

[vof.phase.rheology]
model = "cross_wlf"
d1 = 1.0e11
d2 = 373.15
a1 = 25.0
a2 = 51.6
critical_stress = 3.0e4
index = 0.3

[[vof.phase]]
name = "air"
density = 1.2
viscosity = 1.8e-5

[[vof.region]]                 # some melt at the gate to start with
shape = "box"
lower = [-1.0, -1.0, -1.0]
upper = [0.002, 1.0, 1.0]

[vof.inflow]                   # what comes in is melt
xmin = 1.0

[vof.venting]                  # the walls let the air out
```

One phase can have a law; a run with it is a run in time (`[time]`).

**Let the air out.** `[vof.venting]` makes the walls vents: gas in a cell
at a wall leaves through it where the pressure of the cell lies above that
behind the vents, as it does through the parting plane and the vents of a
mould. Without it a film of air stays between the melt and the walls: the
melt slides on it and the pressure of a slit came out a fifth too low.
`walls = ["ymin", "pin"]` names the walls that vent (default: all),
`pressure` the pressure behind them (default the operating pressure),
`pressure_scale` the excess at which a cell vents at its full rate
(default 1000 Pa) and `steps` the time steps in which its gas leaves
(default 4). An outlet at the far end, or venting walls all around, lets
the air ahead of the front go.

**Three outer iterations.** `[solver] outer_iterations = 3`. A melt is so
thick that the pressure at its front does not settle in one pass per time
step: with one, the gate pressure of the slit changed by 6 % when the time
step was halved, with three by 1.4 %. The rest is chosen for a melt by
itself: the SIMPLEC form of the corrector, one pressure correction per
outer iteration, and up to 500 iterations of the momentum solves.

**The time step.** A Courant number of the front near one half was used in
all cases here (the fraction itself takes smaller steps of its own). A
law without a plateau needs its cap `max` where nothing shears.

**Cold walls.** With `[energy]`, a law with the temperature in it
(`cross_wlf`, or a `shift`) and walls below the temperature at which the
melt still flows, the melt at the walls reaches the cap `max` of its
viscosity and stands still: the frozen layer. `max` is then a property of
the model: 10⁵ Pa s held the layer at rest (below 0.01 m/s) in
`mould_filling_cold_slit.toml`. Each phase needs `specific_heat` and
`conductivity`, and the start temperature of `[energy]` is that of the
melt.

**What to look at.** `fill_time` (s) is the time at which the melt reached
a cell (its fraction passed one half), −1 where it has not come: its lines
of equal time are the fronts, a notch in them is a weld line, and what is
still −1 at the end is not filled. `viscosity`, `shear_rate` and
`temperature` show the frozen layer and the sheared layers beside it;
`boundaries.csv` has the gate pressure (the mean pressure of the inlet),
`vof.csv` the volume of the melt and the place of the front per step.

**A thin part in three dimensions.** Mesh the thickness, with four cells
or more over half of it and a plane of symmetry in the middle
(`mould_filling_pin.toml`): the friction at the cavity walls decides how
the fronts run. A plan view in two dimensions has no such walls, and its
fronts are those of a deep channel, round and far ahead in the middle.

**Not yet.** The transposed part of the stress in a filling, a weld-line
field, trapped air and short shots (a limit of the injection pressure), a
melt that can be compressed (packing, the next stage), several ranks. The
heat balance of the report does not close in a filling yet; the mass
balance warns (`BAL001`, `BAL002`) because the air that the vents take is
not in it.

Cases: `mould_filling_slit.toml`, `mould_filling_cold_slit.toml`,
`mould_filling_pin.toml`; check
`python3 tools/check/mould_filling.py`;
[gallery 544](../gallery/plastics.md#mould-filling).
