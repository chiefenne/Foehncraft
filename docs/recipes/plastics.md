# Plastics: melts and moulding

Part of the [Recipes](../recipes.md): polymer melts and other fluids whose viscosity follows the flow, on the way to mould filling ([step 41](../requirements/step41-melting-solidification.md), the plastics block).

| # | Recipe |
|---|---|
| 519 | [Give a melt its viscosity law](#melt-viscosity) |
| 544 | [Fill a mould with a melt](#mould-filling) |
| 547 | [Fill at a given pressure; find weld lines, air traps and short shots](#weld-lines-short-shots) |
| 555 | [Pack and hold: give the melt its pvT law](#packing-holding) |
| 560 | [Let the melt crystallise](#crystallisation) |
| 562 | [Run whole cycles: the mould, its coolant, the ejection](#mould-cycle) |
| 564 | [Get the stress, the shrinkage and the warpage of the part](#moulding-stress) |
| 566 | [Follow the orientation of short fibres](#fibre-orientation) |
| 568 | [Find out whether a fibre-filled part buckles when it cools](#fibre-warpage) |
| 572 | [Cure a thermoset, a rubber or a casting resin in its mould](#cure) |
| 590 | [Compare a moulding with cavity transducers and measured stress](#measured-moulding) |
| 599 | [Blow gas into a melt and read the skin](#gas-assist) |
| 600 | [Find where the resin leaves dry fibres](#resin-infusion) |
| 602 | [See how far a core melt runs](#two-melts) |
| 603 | [Press a charge and read the force](#compression-moulding) |
| 604 | [Let a melt foam](#foam-moulding) |
| 676 | [Set up a paste with a yield stress, and press it](#paste-laws) |
| 685 | [Let a paste slide along a wall](#paste-slip) |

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
| `cross` | η∞ + (η₀ − η∞) / (1 + (η₀ γ̇/τ*)¹⁻ⁿ) | `zero_shear`, `critical_stress`, `index`; `infinite_shear` (0) | melts at one temperature, pastes without a yield stress |
| `carreau_yasuda` | η∞ + (η₀ − η∞)(1 + (λ γ̇)ᵃ)^((n−1)/a) | `zero_shear`, `time`, `index`; `infinite_shear` (0), `transition` (2) | solutions, blood, melts |
| `herschel_bulkley` | τ_y (1 − e^(−m γ̇))/γ̇ + K γ̇ⁿ⁻¹ | `yield_stress`, `consistency`; `index` (1: Bingham), `regularisation` (1000 s) | pastes, slurries, gels |
| `casson` | (√η_p + √(τ_y (1 − e^(−m γ̇))/γ̇))² | `yield_stress`, `plastic_viscosity`; `regularisation` (1000 s) | pastes, inks, chocolate, blood |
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

**Not yet.** The transposed part of the stress in a filling, a melt that
can be compressed (packing, the next stage), several ranks. Weld lines,
trapped air and short shots: [recipe 547](#weld-lines-short-shots). The mass
balance of the report warns (`BAL001`, `BAL002`) because the air that the vents take is
not in it.

Cases: `mould_filling_slit.toml`, `mould_filling_cold_slit.toml`,
`mould_filling_pin.toml`; check
`python3 tools/check/mould_filling.py`;
[gallery 544](../gallery/plastics.md#mould-filling).

---

<a id="weld-lines-short-shots"></a>
## 547. Fill at a given pressure; find weld lines, air traps and short shots

**A gate at a pressure.** Give the gate a `static-pressure-inlet` in place
of the velocity. The pressure must rise over some time steps (a pressure
that stands at the gate from the first step diverges in it), and a case
whose pressures are all expressions needs the level they are measured
from:

```toml
[fluid]
operating_pressure = 101325.0

[boundary.gate]
type = "static-pressure-inlet"
pressure = "101325 + 4.0e6*min(t/0.02, 1)"   # 40 bar above the air, within 0.02 s

[vof.inflow]
gate = 1.0                     # what comes in is melt
```

**A closed cavity.** A mould has no outlet: its other boundaries are
walls, and the air leaves through the vents.

```toml
[vof.venting]
open = true                    # the vents take the air that is there
everywhere = true              # ... from every cell, not only at the walls
```

`open = true` lets the gas of a cell leave whether melt presses on it or
not, at the pressure behind the vents (`pressure`, default the air
outside). Leave it away with a velocity inlet and an outlet, as in
[544](#mould-filling): there the air ahead of the front leaves through
the outlet and the walls take only the film that the melt presses
against them. `everywhere = true` also empties the pocket that two
fronts enclose away from every wall; without it such a pocket stops the
filling (the air cannot be compressed here), which is the answer to the
question where the mould needs a vent.

**Weld lines and air traps.**

```toml
[output]
derived = ["filling"]
```

writes two fields beside `fill_time`:

- `weld_angle` (°): the angle at which two fronts met in this cell, 180°
  where one front filled it. 0° is a head-on meeting. Below about 135° the
  mark is a weld line, above it a meld line; colour the cells below 180°.
- `air_trap` (-): 1 in a cell that the melt reached after all its
  neighbours: the last place of a pocket, where a vent belongs. Cells cut
  by a curved wall can show it too; look for those inside the cavity or at
  the end of a weld line.

Both need cells that resolve the front: a weld line is one cell wide, and
its angle is that of the fill times of the neighbours.

**A short shot.** Run with the energy equation, cold walls and the gate at
the pressure of the machine, for longer than the filling should take.
`vof.csv` has the volume of the melt per step: if it stops rising before
it reaches the volume of the cavity, the part is short; `fill_time` is −1
in what stays empty. `mould_filling_short_shot.toml` stops at 18.6 mm of
40; `--set 'boundary.xmin.pressure="101325 + 8.0e6*min(t/0.02, 1)"'`
carries it to 30.2 mm. The volume account of the run counts the gas that
the open vents take; the mass balance of `[balance]` does not and warns
(`BAL001`, `BAL002`), as in 544.

**After the cavity is full.** The melt comes to rest and the inlet flow
falls to nothing, but the pressure behind the gates levels out slowly,
over some hundred time steps. Do not read packing pressures from it; that
is the next stage.

Cases: `mould_filling_two_gates.toml`, `mould_filling_short_shot.toml`,
`mould_filling_pin.toml`; check `python3 tools/check/mould_filling.py`;
[gallery 547](../gallery/plastics.md#weld-lines-short-shots).

---

<a id="packing-holding"></a>
## 555. Pack and hold: give the melt its pvT law

**The table.** A melt that is to be packed needs a volume that follows
the pressure and the temperature. Give the melt phase of a filling a
`pvt` table beside its `rheology` table:

```toml
[[vof.phase]]
name = "melt"
density = 1000.0               # its inertia and heat capacity
specific_heat = 2000.0
conductivity = 0.2

[vof.phase.rheology]
model = "cross_wlf"
# ...

[vof.phase.pvt]
model = "tait"                 # volumes in m³/kg, pressures in Pa, kelvin
b1m = 1.0e-3
b2m = 6.0e-7
b3m = 1.5e8
b4m = 4.0e-3
b1s = 1.0e-3
b2s = 2.0e-7
b3s = 2.5e8
b4s = 3.0e-3
b5 = 373.15
b6 = 3.0e-7
source = "where the numbers come from"
```

| `model` | Specific volume | Keys |
|---|---|---|
| `tait` | v₀(T) (1 − 0.0894 ln(1 + p/B(T))) + v_t; above T_t = b5 + b6 p: v₀ = b1m + b2m (T − b5), B = b3m exp(−b4m (T − b5)); below: the same with b1s to b4s and v_t = b7 exp(b8 (T − b5) − b9 p) | `b1m` to `b4m`, `b1s` to `b4s`, `b5`; `b6`, `b7`, `b8`, `b9` (0) |
| `constant` (default) | v_ref exp(β (T − T_ref) − κ (p − p_ref)), v_ref = 1/`density` | `compressibility`; `expansion` (0) with `reference_temperature` |

These are the thirteen numbers of a data sheet's "two-domain Tait"
table; mind its units (data sheets often give cm³/g and MPa). p counts
from `reference_pressure` (default 101 325 Pa). A table in both phases, a
melt without a `rheology` table, or a volume that follows the temperature
in a case without `[energy]` is refused (`PVT002`); a law with a missing
or negative number, or a melt denser than its solid at the transition,
`PVT001`.

**The gate.** The filling, the switch to the holding pressure and the
release are one expression of the time at the gate; every step gets a
ramp of some hundredths of a second:

```toml
[boundary.gate]
type = "static-pressure-inlet"
# fill at 80 bar, hold 400 bar from 0.3 s, let go at 3 s
pressure = "101325 + 8.0e6*min(t/0.02, 1) + 3.2e7*min(max((t - 0.3)/0.05, 0), 1) - 4.0e7*min(max((t - 3.0)/0.05, 0), 1)"
```

**The time step.** A filling takes steps of a tenth of a millisecond, a
hold lasts seconds. Let the step grow once the melt stands:

```toml
[time]
scheme = "bdf1"
time_step = 2.0e-4
end_time = 4.0
adaptive = true
max_cfl = 0.5
max_time_step = 2.0e-3
```

Keep `outer_iterations = 3` and the vents of the filling
(`[vof.venting] open = true`, `everywhere = true`).

**What to read.**

- Probes at the gate, in the middle and at the end of the flow path give
  the cavity pressure curves (`probes.csv`, `<name>_p`). The pressure at
  the end falls behind the gate as the part freezes; where it falls to
  that of the air while the gate still holds, the holding no longer
  reaches that place.
- `pvt_mass` in `vof.csv` is the weight of the part (kg). Hold for longer
  and longer: the weight after the release stops rising once the gate is
  frozen (the gate freeze time). A gate that is a boundary of the mesh
  never freezes; put the gate into the mesh, as its own geometry or, for
  a first look, as blocks cut out of a generated mesh:

  ```toml
  [immersed]
  method = "cut"

  [[immersed.body]]              # the steel below the gate
  name = "gate_lower"
  shape = "box"
  lower = [-1.0, -1.0, -1.0]
  upper = [0.004, 0.0007, 1.0]

  [boundary.gate_lower]
  type = "wall"
  [boundary.gate_lower.energy]
  temperature = 323.15
  ```

  (and the same above it). Do not put the faces of a block on faces of
  the mesh.
- `[output] derived = ["packing"]` writes `melt_density` (kg/m³) and
  `volumetric_shrinkage`, the share of its volume a cell still loses on
  the way to `ambient_temperature` (default 293.15 K) at the reference
  pressure. Even shrinkage warps less; the hot core and the region at the
  gate shrink most.
- `volume` in `vof.csv` falls below the volume of the cavity once the
  pressure is gone and the part still cools: the difference is voids (in
  a real part, sink marks where the skin gives way).

**Check the law first.** `melt_heated_cavity.toml` with your table in
place of the constant law shows what pressure your melt builds per
kelvin; `melt_pressure_diffusion.toml` how fast a pressure travels
through it.

**Limits.** See [gallery 555](../gallery/plastics.md#packing-holding):
frozen means the cap of the viscosity, voids have no shape, no stress in the frozen layer, no
GPU run yet, one rank.

Cases: `mould_packing_slit.toml`, `mould_packing_gate.toml`,
`melt_pressure_diffusion.toml`, `melt_heated_cavity.toml`; check
`python3 tools/check/mould_packing.py`;
[gallery 555](../gallery/plastics.md#packing-holding).

---

<a id="crystallisation"></a>
## 560. Let the melt crystallise

**The table.** Give the melt phase of a case with `[energy]` and `[time]`
a `crystallisation` table:

```toml
[[vof.phase]]
name = "melt"
density = 900.0
specific_heat = 2100.0
conductivity = 0.2

[vof.phase.crystallisation]
model = "hoffman_lauritzen"    # the default; or "gaussian"
exponent = 3.0                 # Avrami's n
rate = 7.0e4                   # 1/s: K0
undercooling_factor = 0.052    # 1/K: more nuclei at lower temperature (default 0)
activation_energy = 6284.0     # J/mol (default 6270)
glass_temperature = 273.15     # K: nothing moves below T_g - 30 K
melting_temperature = 483.15   # K: nothing crystallises above
nucleation = 5.5e5             # K²
correction = false             # without the factor 2T/(T + T_m) (default true)
ultimate = 0.5                 # mass share of crystal at the end (default 1)
heat = 2.0e5                   # J/kg of crystal (default 0)
viscosity_factor = 1.0e4       # optional: η · (1 + f exp(-h/χ^m))
viscosity_h = 0.2
viscosity_m = 2.0
source = "where the numbers come from"
```

The rate is K = K0 exp(c (T_m − T)) exp(−U/(R (T − T∞))) exp(−K_g/(f T
(T_m − T))) with T∞ = T_g − 30 K. `model = "gaussian"` takes `rate` (the
largest rate), `peak_temperature` and `half_width` (K) in place of the
five numbers of Hoffman and Lauritzen.

**From a half time.** Data sheets and papers give the half time t½ of
the crystallisation at a temperature. The rate there is
K = (ln 2)^(1/n)/t½. From nuclei N (1/m³) and a growth rate G (m/s):
K = (4π N/3)^(1/3) G for n = 3.

**What the run carries.** The scalar `nakamura` (θ = ∫ K dt) appears in
`[scalars]` of the resolved case by itself: it moves with the melt,
starts at 0 and comes in as 0. Do not declare a scalar of that name.

**The output.**

- `[output] derived = ["crystallinity"]`: the field `crystallinity`, the
  mass share of crystal X∞ χ, 0 outside the melt. The field `nakamura` is
  θ.
- every probe gets the column `<name>_crystallinity`.
- the heat of the crystals is in the temperature; `heat = 0` switches it
  off for a comparison.

**A no-flow temperature** for a melt that sets without crystals:

```toml
[vof.phase.rheology]
# ...
no_flow_temperature = 373.15   # K: below it the viscosity is `max`
```

**Check your numbers first** in a box: `crystallisation_cooling.toml`
with your table shows at which temperature your melt crystallises at a
cooling rate (`--set energy.source=...`, the cooling rate times ρ c_p),
`crystallisation_isothermal.toml` its half time at a temperature.

**Limits.** See [gallery 560](../gallery/plastics.md#crystallisation):
no flow-induced crystallisation, no pressure in the rate, the `pvt`
table does not follow the crystallinity, one crystal form, no GPU run
yet, one rank. Refused (CRY002): both phases with a table, no
`[energy]`, no `[time]`, `[vof.phase_change]`, `[energy.cycle]`.

Cases: `mould_crystallisation_slit.toml`, `crystallisation_isothermal.toml`,
`crystallisation_insulated.toml`, `crystallisation_cooling.toml`; check
`python3 tools/check/crystallisation.py`;
[gallery 560](../gallery/plastics.md#crystallisation).

---

<a id="mould-cycle"></a>
## 562. Run whole cycles: the mould, its coolant, the ejection

**The table.** Take the thermal tables off the cavity walls and name the
walls in `[mould]`:

```toml
[mould]
walls = ["ymin", "ymax", "xmax"]   # wall boundaries of the cavity
thickness = 0.010              # m of mould material between cavity and coolant
layers = 10                    # default 10
conductivity = 30.0            # W/(m K)
density = 7800.0               # kg/m³
specific_heat = 460.0          # J/(kg K)
coolant_temperature = 313.15   # K
coolant_coefficient = 5000.0   # W/(m² K) at the channel wall
initial = 313.15               # K, default the coolant temperature
ejection_temperature = 363.15  # K, optional
ejection_share = 0.95          # optional, default 1: the whole part
```

A wall of the mould takes no `[boundary.<name>.energy]` table. Walls that
are not named keep theirs (or none: no heat). The case needs `[vof]` with
the melt as a phase, `[energy]` and `[time]`.

**Thickness and coefficient.** `thickness` is the distance from the
cavity to the cooling channels. For water in a channel of diameter d the
coefficient follows the usual pipe correlation, Nu = 0.023 Re^0.8 Pr^0.4:
water of 40 °C at 1 m/s in 8 mm gives about 5000 W/(m² K). Channels cover
only part of the mould: take the coefficient times the share of the
channel wall in the plate area.

**One run is one cycle.** End the run when the mould opens. The next
cycle starts from the steel of the one before:

```sh
foehn flow mould_cycle_slit.toml --out cycle_1
foehn flow mould_cycle_slit.toml --out cycle_2 \
    --set 'mould.start_from="cycle_1"' --set mould.open_time=3.0
foehn flow mould_cycle_slit.toml --out cycle_3 \
    --set 'mould.start_from="cycle_2"' --set mould.open_time=3.0
```

`start_from` reads `mould_walls.csv` of that output (per wall face its
centre and the layer temperatures from the cavity to the coolant; the
same walls, mesh and layers, else MLD003). `open_time` cools the plates
towards the coolant alone for that long before the run starts. Repeat
until `mould_stored` at the end of a cycle stops changing: four to six
cycles for 10 mm of steel and cycles of 15 s; the steel needs about
ρ c d (d/k + 1/h) = 19 s to follow.

**The account.** `mould.csv` has per step, in joules above the coolant
temperature:

| Column | |
|---|---|
| `<wall>_surface_T` | mean temperature of the first steel layer behind the wall (K) |
| `<wall>_heat`, `<wall>_coolant_heat` | heat flow from the cavity into the steel and from the steel to the coolant (W) |
| `mould_heat`, `coolant_heat` | the same summed over the walls and the run (J); `coolant_heat` starts with the heat of the pause |
| `mould_stored` | heat the steel holds |
| `gate_heat` | heat that came through the open boundaries: with the flow (with the heat its crystals can still set free) and by conduction |
| `part_heat`, `part_mean_T`, `part_max_T`, `part_volume` | the part |
| `shrinkage_heat` | heat of the volume the melt gave up as it shrank (see the limits) |
| `part_cold_share` | share of the part's volume below `ejection_temperature` |

In every row `mould_heat` − `coolant_heat` is the change of
`mould_stored`, to round-off. In the periodic state `coolant_heat` of a
cycle equals its `mould_heat`.

**The ejection.** The log line of the mould at the end of the run names
the time from which `ejection_share` of the part is below
`ejection_temperature`; `part_cold_share` is the curve. A gate fed at the
melt temperature never cools: with the default share of 1 the answer is
"not at the end"; 0.95 leaves the gate out. Shorten or lengthen the run
to that time and repeat the cycles: the mould follows.

**Check your mould first** with `mould_wall_steady.toml` (your steel and
coolant against the exact wall temperature) and `mould_cooled_box.toml`
(how long your steel holds the heat of a part).

**Limits.** See [gallery 562](../gallery/plastics.md#mould-cycle): no
heat along the steel, one coolant for all walls, no channels as geometry;
the cavity side of the account misses about 0.1 %; with a
`pvt` table the heat of the make-up melt leaves the books
(`shrinkage_heat`); the plates are advanced on the host (no GPU run
yet), one rank. Refused
(MLD002): no `[energy]`, `[time]` or `[vof]`, `[run] restart`,
`[energy.cycle]`, `[regions]`, several ranks.

Cases: `mould_cycle_slit.toml`, `mould_wall_steady.toml`,
`mould_cooled_box.toml`; check `python3 tools/check/mould_cycle.py`;
[gallery 562](../gallery/plastics.md#mould-cycle).

---

<a id="moulding-stress"></a>
## 564. Get the stress, the shrinkage and the warpage of the part

**Two runs.** The flow run moulds the part and writes its fields often
enough to follow the pressure (here every 0.2 s); a structural case
marches through them:

```sh
foehn flow examples/cases/flow/mould_cycle_slit.toml --out output/mould_cycle_slit \
    --set output.fields_every=100
foehn call structure.run --input examples/cases/tools/structure_moulded_strip.json
```

**The structural case** is the part as a solid (a generated block or a
Gmsh mesh of second order), its material, and:

```toml
[materials.polymer]
young = 2.0e9
poisson = 0.35
density = 1000.0
expansion = 8.0e-5
# relaxation_time = [[293.15, 1.0e6], [323.15, 30.0], [363.15, 3.0]]   # K, s

[solidification]
series = "../../../output/mould_cycle_slit/series.json"
pressure = "pressure"          # the cell field of the melt pressure
pressure_reference = 101325.0  # taken off it (the fields are absolute)
set_field = "crystallinity"    # solid where this field is above ...
set_above = 0.25               # ... this value
steps_per_file = 2
cool_to = 293.15               # the free part cools to this
cool_steps = 4
# cool_time = 600.0            # s, only for a relaxation time
held = [                       # what the mould holds until it lets go
    { part = "strip", surface = "ymin", fix = ["all"] },
    { part = "strip", surface = "ymax", fix = ["all"] },
    { part = "strip", surface = "xmin", fix = ["all"] },
    { part = "strip", surface = "xmax", fix = ["all"] },
    { part = "strip", surface = "zmin", fix = ["uz"] },
    { part = "strip", surface = "zmax", fix = ["uz"] },
]
# release = 12.0               # s; default: when the fields end
```

1. **What decides "set".** With `set_field` the part is solid where that
   field is above `set_above` (the crystallinity of a melt that
   crystallises). Without it the `solidus` of the material decides, for an
   amorphous melt its glass or no-flow temperature. What is still melt
   when the fields end sets on the way to `cool_to`.
2. **What the mould holds.** Name every face of the cavity in `held`; the
   planes of a two-dimensional flow run hold `uz`. `[[supports]]` stay
   for good: give the free part three nodes that stop it from drifting
   and turning and hold nothing else (`at = [...]` with `all`, with two
   and with one direction; see `moulded_strip.toml`).
3. **Read the result.** `solidification_<step>.vtk` holds the state when
   the mould has let go and the state at the end: `displacement` (the
   shrinkage and the warpage, against the cavity), `stress_xx` …,
   `frozen_pressure` (Pa, what the melt pressed with when the layer set)
   and `set_temperature` (K). `result.json` has the same at the
   `[points]`.
4. **Check the layers.** The length of a strip follows from its layers,
   each with (1 − 2ν) p_s / E + α (T_room − T_s), and its bow from
   12/h³ ∫ ε (y − h/2) dy: `tools/check/moulding_stress.py` does both.

**Warpage** needs nothing more: mould the part with unequal walls and
run the same structural case on those fields
(`moulded_strip_warped.toml`).

**Limits.** See [gallery 564](../gallery/plastics.md#moulding-stress): the
mould lets go of the whole part at once (no ejector pins, no ejection
force, no friction); it holds the part even in tension; small strains;
under a melt pressure an element sets as a whole, so take at least eight
elements across a wall; no stress from the shear of the flow; no measured
stress profile to compare with. `release` needs `held`, and `set_field`
does not go with `initial` (STR001).

Cases: `structure/moulded_strip.toml`, `structure/moulded_strip_warped.toml`;
check `python3 tools/check/moulding_stress.py`;
[gallery 564](../gallery/plastics.md#moulding-stress).

---

<a id="fibre-orientation"></a>
## 566. Follow the orientation of short fibres

**The table.** Any transient case takes it, a filling (`[vof]`) as well
as a flow of one fluid:

```toml
[fibres]
interaction = 0.01     # C_I of Folgar and Tucker; 0: Jeffery's motion alone
closure = "hybrid"     # "hybrid" (default), "quadratic", "linear"
aspect_ratio = 20.0    # length over diameter; default: slender (ξ = 1)
initial = [0.333333333333, 0.333333333333, 0.333333333334, 0.0, 0.0, 0.0]
                       # xx, yy, zz, xy, yz, zx at the start and at the inlets
```

1. **Read the result.** The fields `fibre_xx`, `fibre_yy`, `fibre_zz`
   are the shares of the fibres along x, y and z (they add up to 1),
   `fibre_xy`, `fibre_yz`, `fibre_zx` the tilt between two axes. The main
   direction of the fibres is the principal direction of the largest
   principal value of the tensor (`tools/plot/fibre_orientation.py`
   draws it as short lines).
2. **An inlet with another orientation** gets its own values:
   `[boundary.gate.scalar.fibre_xx] value = 0.8`, and so on for the
   other five; they must make a tensor with the trace 1.
3. **Choose C_I** from the compound: 0.001 to 0.02 are usual; the larger,
   the less the fibres align (0.83 along a steady shear with 0.05, 0.89
   with 0.01, hybrid closure).
4. **Choose the closure.** `hybrid` is the usual choice. `quadratic` is
   exact for fibres that all lie in one direction and aligns too fast
   from a random start; `linear` is exact for random fibres and can leave
   the range of an orientation at high alignment.
5. **Time step.** The flow carries the tensor with its own step; the law
   is integrated inside the step in substeps of at most 0.05 of strain,
   so it sets no limit of its own.

**Limits.** See [gallery 566](../gallery/plastics.md#fibre-orientation):
no effect of the fibres on the viscosity, no slowed kinetics, no fibre
length, no GPU run yet, one rank. Refused: a case without
`[time]`, `[species]`, `[regions]` (FIB002); a table with a mistake
(FIB001).

Cases: `fibres_shear_flow.toml`, `fibres_diverging_flow.toml`,
`mould_filling_fibres.toml`; check
`python3 tools/check/fibre_orientation.py`;
[gallery 566](../gallery/plastics.md#fibre-orientation).

---

<a id="fibre-warpage"></a>
## 568. Find out whether a fibre-filled part buckles when it cools

**Two runs.** The flow run leaves the fibre orientation in its last field
file; the structural case reads it:

```sh
foehn flow examples/cases/flow/fibres_diverging_flow.toml --out output/fibres_diverging_flow
foehn call structure.run --input examples/cases/tools/structure_fibre_plate_warpage.json
```

**The structural case** is the part as a solid, its matrix and fibres,
the cooling, and the analyses:

```toml
[analysis]
static = true              # small deflections: does it stay flat?
buckling = 3               # at which multiples of the cooling does it buckle?
large_deflection = true    # where does it end?
load_steps = 10
imperfection = 1.0e-5      # m: starts out of shape by the first buckling shape

[materials.filled]
young = 3.0e9
poisson = 0.38
density = 1300.0
expansion = 8.0e-5

[materials.filled.fibres]
young = 72.0e9
poisson = 0.22
expansion = 5.0e-6
volume_fraction = 0.2
aspect_ratio = 25.0
# closure = "hybrid"       # or "quadratic", "linear"

[[fibre_fields]]
parts = ["plate"]
file = "../../../output/fibres_diverging_flow/fields.vtkhdf"
# offset = [0.0, 0.0, 0.0]   # added to the part's coordinates to reach the flow mesh

[[temperatures]]
part = "plate"
change = -100.0
```

1. **Where the fibres point.** `[[fibre_fields]]` reads `fibre_xx` …
   `fibre_zx` of a flow run with `[fibres]`; every element takes the cell
   nearest to its centre. A part with one orientation takes
   `orientation = [xx, yy, zz, xy, yz, zx]` in `[[solids]]` (trace 1).
   `result.json` lists under `fibres` the mean orientation of each part
   with the moduli and expansion coefficients along x, y and z that
   belong to it: look at them before anything else.
2. **Hold the part by three nodes** that stop it from drifting and
   turning and hold nothing else (`at = [...]` with three, two and one
   direction), as for any free part.
3. **Read the buckling factors.** `buckling.factors` are multiples of
   everything the case loads the part with. Below 1: the part buckles
   under these loads. Above 1 by a wide margin: the small-deflection
   answer can be trusted. `buckling_<i>` in `structure.vtk` are the
   shapes. A load that compresses nothing has no factor (STR007).
4. **Large deflections.** `large_deflection = true` solves the same case
   for displacements of any size in `load_steps` equal steps;
   `large_deflection.steps` lists for each the Newton iterations, the
   largest displacement and `negative_pivots` (0 on a stable path). A
   part that is exactly flat stays flat past its buckling load, with a
   negative pivot: give it an `imperfection`, a fraction of its
   thickness. `large_displacement` and `large_von_mises` are the fields.
   If a step does not converge (STR006), take more steps.

**Limits.** See [gallery 568](../gallery/plastics.md#fibre-warpage): solid
elements only, no contact, loads that keep their direction, a linear
material, equal load steps without arc length control, and not together
with `[solidification]`.

Cases: `structure/fibre_plate_warpage.toml`,
`structure/fibre_strip_shrinkage.toml`; check
`python3 tools/check/fibre_warpage.py`;
[gallery 568](../gallery/plastics.md#fibre-warpage).

---

<a id="cure"></a>
## 572. Cure a thermoset, a rubber or a casting resin in its mould

**The table** belongs to a phase of a filling (`[vof]`) with `[energy]`
and `[time]`:

```toml
[vof.phase.cure]               # dα/dt = (k₁ + k₂ αᵐ)(1 − α)ⁿ
rate = 2.4e6                   # A₁ (1/s), k₁ = A₁ exp(−E₁/(R T))
activation_energy = 7.0e4      # E₁ (J/mol)
autocatalytic_rate = 6.0e7     # A₂ (1/s); leave out for a reaction of order n
autocatalytic_energy = 7.0e4   # E₂ (J/mol)
exponent_m = 0.8               # default 1
exponent_n = 1.6               # default 1
heat = 1.5e5                   # ΔH (J/kg) of the whole cure; default 0
gel = 0.6                      # gel point α_g; needs the phase's `rheology`
viscosity_c1 = 2.0             # η · (α_g/(α_g − α))^(C₁ + C₂ α)
viscosity_c2 = 2.0
induction_time = 1.0e-6        # t₀ (s): rubber waits t_i = t₀ exp(E_i/(R T))
induction_energy = 6.0e4       # E_i (J/mol)
initial = 0.0                  # the cure at the start and at the inlets
```

1. **Get the numbers** from a calorimeter fit of your compound (the
   paper or the data sheet in `source`); the cases here carry round
   numbers. The heat of the whole cure over c_p is the temperature rise
   of a part that loses no heat: check it against the mould temperature
   before the run.
2. **Fill hot, enter cool.** Give the walls the mould temperature and the
   gate the temperature of the resin; a viscosity law with
   `shift = "arrhenius"` makes the resin thinner at the walls.
3. **Read the result.** The field `cure` is the degree of cure,
   `cure_induction` the share of the induction time that has passed (1:
   curing). A probe has the column `<name>_cure`. A part is ready to
   leave the mould when its slowest place has the cure you need; the
   place and the time of the highest temperature tell whether the core
   scorches.
4. **The gel point.** With `gel` the viscosity rises with the cure and
   ends at `max` of the rheology table: set `max` high enough that the
   gelled resin stands still (1e6 Pa s in the case).
5. **Time step.** The cure is integrated inside the time step in
   substeps of at most 0.02 of cure, so it sets no limit of its own; the
   heat of a step enters the next step, so keep the step well below the
   time the cure takes at its fastest (5 ms against about a second in
   the case).

**Limits.** See [gallery 572](../gallery/plastics.md#cure): no early
stop at the glass transition, no cure shrinkage, no GPU run yet, one rank. Refused: a case
without `[energy]` or `[time]`, a `gel` point without `rheology`, both
phases with a `cure` table, a `crystallisation` table of the same phase,
`[vof.phase_change]` (CUR002); a table with a mistake (CUR001).

Cases: `cure_isothermal.toml`, `cure_insulated.toml`,
`rubber_scorch_isothermal.toml`, `mould_filling_cure.toml`; check
`python3 tools/check/cure.py`;
[gallery 572](../gallery/plastics.md#cure).

---

<a id="measured-moulding"></a>
## 590. Compare a moulding with cavity transducers and measured stress

1. **Start at a transducer.** The machine, the runner and the gate are the
   uncertain part. Cut them off: let the mesh begin at the first pressure
   transducer and give its measured pressure as a table,

   ```toml
   [tables.gate]
   x = [0.0, 0.15, 1.17, 1.25]           # s
   y = [0.0, 2.8e6, 60.0e6, 44.0e6]      # Pa above the air outside

   [boundary.xmin]
   type = "static-pressure-inlet"
   ```

   as in `examples/cases/flow/mould_abs_strip.toml`. The others test the run.
2. **Let the mould give.** Add to the pvT law of the melt

   ```toml
   [vof.phase.pvt]
   mould_compliance = 2.4e-10             # 1/Pa: widening of the gap / gap, per pressure
   ```

   For a plate it is the widening of the mould per pressure (m/Pa) over the
   thickness of the part. Steel moulds with parts of 2 to 3 mm have about
   10⁻¹⁰ to 5·10⁻¹⁰ 1/Pa. It decides how long the pressure holds after the gate
   has frozen: the less, the faster it falls.
3. **Take all laws from one source.** Viscosity, specific volume and heat
   data of different grades do not fit together; the pressure after the gate
   has frozen is the difference of two large numbers, compression and
   shrinkage.
4. **Then the stress.** March through the fields ([recipe
   564](#moulding-stress)) with `solver = "direct"` in `[solidification]`: the
   melt beside the solid is too soft for the iterative solver. A slice of the
   part is enough: `held` on its ends while the mould is closed, `flat` where
   the part goes on.

**What to expect.** The core and the skins within 1 to 3 MPa. The outermost
twentieth of the thickness depends on the first layer of cells: do not read
a crazing risk off it.

---

<a id="gas-assist"></a>
## 599. Blow gas into a melt and read the skin

Start from `examples/cases/flow/gas_assist_tube.toml`:

```toml
[vof]
scheme = "thinc"
full_stress = true                   # both parts of the viscous stress
surface_tension = 50.0               # N/m: sets Ca = mu U/sigma, see below
[[vof.phase]]
name = "melt"
density = 200000.0                   # raised, see below
[vof.phase.rheology]                 # needed with full_stress
model = "power_law"
consistency = 1000.0                 # Pa s
index = 1.0
[[vof.phase]]
name = "gas"
density = 20000.0
viscosity = 1.0

[solver]
algorithm = "piso"
outer_iterations = 8
```

- **Your own Ca.** Only Ca counts, not σ and μ alone. A real melt has
  σ ≈ 0.03 N/m, so Ca is in the thousands and the skin is at its upper limit:
  0.42 of the half gap between plates, 0.6 of the area in a round channel.
  Any Ca above 5 is close to it.
- **Density.** Raise it until ρUH/μ is about 0.02, the density of the gas by
  the same factor. Check: halve the density and the time step, and the skin
  must stay as it is.
- **Time step** below a third of μ·cell/σ (here 10⁻⁴ s for σ = 50 N/m is on
  the safe side), for the surface tension is explicit.
- **Is the step short enough?** Look at the finger in ParaView: its sides are
  straight behind the nose. Waves or bulges mean a longer step than the
  solver can follow; raise `outer_iterations`, or shorten the step.
- **Viscosity of the gas.** A thousandth of the melt is thin enough to
  exert no force; the true value only costs iterations.
- **Mesh.** 24 cells over the half gap give the skin within about 5 to 8 %.
- **Read the skin** one to two gaps behind the tip: the mean of
  `volume_fraction` over the section.
- **Short shot first.** Fill the part to 70 or 80 % ([recipe
  547](#weld-lines-short-shots)), then go on with the gas at the gate.

---

<a id="resin-infusion"></a>
## 600. Find where the resin leaves dry fibres

Start from `examples/cases/flow/infusion_plate.toml`:

```toml
[vof]
scheme = "thinc"
[vof.preform]
porosity = 0.5                       # half of the volume is fibres
permeability = "if(y > 0.196, 2.0e-9, 1.0e-10)"    # m2: a gap along the edge
[[vof.phase]]
name = "resin"
density = 1100.0
viscosity = 0.1
[[vof.phase]]
name = "air"
density = 1.2
viscosity = 1.0e-4
```

- **Permeability** is the number that decides. Take it from the data sheet of
  the fabric at your fibre content, or measure it with a strip: the exact
  front of `infusion_strip.toml` turns a filling time into a permeability.
- **A gap** between fibres and mould of width w has a permeability of up to
  w²/12. Start with ten to thirty times that of the fabric and see how the
  filling changes.
- **Viscosity of the air.** A thousandth of the resin is thin enough; the
  true value moves the front by less than that and costs iterations.
- **Gate and vent.** `static-pressure-inlet` for the resin pot,
  `static-pressure-outlet` for the vent or the vacuum. Use absolute
  pressures.
- **Walls** are `slip-wall`: the drag of the fibres is far larger than that of
  the wall.
- **Time step.** The resin starts at once and slows down as it advances, so
  the first steps are the fastest: when `clipped` in `vof.csv` grows there,
  resin is lost and the step is too long. `substeps` says how often the
  surface moved in a step.
- **Resin in the part** is `porosity` times `volume` of `vof.csv`, for that
  column counts filled preform.
- **Try the vent** where the resin arrives last in the picture, and run again.

---

<a id="two-melts"></a>
## 602. See how far a core melt runs

Start from `examples/cases/flow/two_melts_core.toml`:

```toml
[vof]
scheme = "thinc"
full_stress = true
[[vof.phase]]
name = "core"
density = 200000.0                   # raised, as in recipe 599
[vof.phase.rheology]
model = "power_law"
consistency = 1000.0                 # Pa s^n
index = 1.0
[[vof.phase]]
name = "skin"
density = 200000.0
[vof.phase.rheology]
model = "power_law"
consistency = 1000.0
index = 1.0
[vof.inflow]
xmin = 1.0                           # core melt from the start
```

- **Your melts.** Give each phase the law of its data sheet (`cross_wlf`,
  `cross`, `power_law`). With `[energy]` both follow the temperature.
- **Skin first.** The slit is full of skin melt at the start: `[[vof.region]]`
  puts core melt where it already is.
- **Density.** What [recipe 599](#gas-assist) says about it holds here too.
- **Breakthrough.** Look for the time at which `volume_fraction` rises at the
  end of the part. A core that is thinner than the skin breaks through early.
- **Core in the part** is `volume` in `vof.csv`.
- **Even layers** (a barrier layer, coextrusion): start from
  `two_melts_layers.toml` and give the pressure gradient.

---

<a id="compression-moulding"></a>
## 603. Press a charge and read the force

Start from `examples/cases/flow/compression_disc.toml`:

```toml
[constants]
V = 0.001                            # speed of the upper half (m/s)
h0 = 0.002                           # height at the start (m)

[mesh_motion]
displacement = ["-V*t*x/h0", 0.0, 0.0]

[vof.venting]                        # the walls let the air out
```

- **The way of the press** is the expression in `displacement`: every node
  moves in proportion to its height, so the cells flatten evenly. Another
  profile over the time goes in place of `V*t`.
- **Vent the walls.** Without `[vof.venting]` a film of air stays on them, the
  melt slides on it and the force comes out up to 40 % too low, without a
  message.
- **The force** is `xmax_fx` in `forces.csv`. A wedge of 4 degrees holds a
  ninetieth of the disc.
- **Time step.** Raise the densities as in [recipe 599](#gas-assist) and halve
  the step once: the force must stay. As the cells flatten, the step that was
  short enough at the start may not be so at the end.
- **Mesh.** 12 cells over the gap; the rim needs no more than half the gap
  along the radius.
- **Speed and force.** With the power law the force goes with V to the power
  n: pressing twice as slowly with n = 0.5 saves 30 % of the force.

---

<a id="foam-moulding"></a>
## 604. Let a melt foam

Start from `examples/cases/flow/foam_mould.toml`:

```toml
[vof.phase.foam]
gas_content = 0.002                  # kg of gas per kg of melt
solubility = 4.0e-9                  # kg/(kg Pa)
diffusivity = 1.0e-9                 # m2/s
molar_mass = 0.04401                 # carbon dioxide
bubble_density = 1.0e12              # per m3 of melt
melt_density = 1000.0                # the true one
```

- **Does it foam at all?** The gas stays dissolved while the pressure is above
  `gas_content/solubility`, 5 bar here. Less than that outside, and it comes
  out.
- **How far does it rise?** Until the bubbles hold what the melt cannot:
  bubbles over melt = ρ R T (gas_content − solubility p)/(M p).
- **The number of bubbles** decides over their size and over the speed. A
  part under the microscope gives it: cells per volume of melt. A typical
  structural foam has 10¹¹ to 10¹⁴ per m³.
- **Raise the density of the phase**, not `melt_density`, as in
  [recipe 599](#gas-assist): the time step may then be long, the Reynolds
  number stays small.
- **Results.** `foam` is the volume of the bubbles over that of the melt, the
  density of the part follows as `melt_density/(1 + foam)`. The radius of the
  bubbles is (3 foam/(4π bubble_density))^(1/3).
- **Vent the walls** (`[vof.venting]`): the air of the mould has to leave.

---

<a id="paste-laws"></a>
## 676. Set up a paste with a yield stress, and press it

Start from `examples/cases/flow/paste_press.toml`:

```toml
[vof.phase.rheology]
model = "herschel_bulkley"
yield_stress = 200.0                 # Pa
consistency = 100.0                  # Pa sⁿ
index = 0.5
max = 2.0e4                          # Pa s, where the paste hardly moves
```

- **Which law.** A data sheet gives one viscosity at one shear rate, which is
  not enough. Take a flow curve, stress over shear rate, and fit: a straight
  line of √τ over √γ̇ is `casson`; a curve that starts at a stress and bends
  is `herschel_bulkley`; a curve that flattens out at low shear rates is
  `cross` or `carreau_yasuda`.
- **`max`** is the viscosity where the paste hardly moves. Some hundred to a
  thousand times the viscosity at the wall is enough; more makes the linear
  solves harder and changes nothing.
- **Leave `relaxation` of the law away in a run in time.** It makes the
  viscosity lag behind within the time step: with 0.5 and 8 outer iterations
  the force of this press came out 10 to 17 % too high, without a message. A
  steady run needs it where the viscosity sits at its cap
  (`paste_slit.toml`).
- **Read the force as a mean** of ten time steps and more. A single step
  scatters by up to 10 % when the edge enters new cells.
- **Cells.** 12 over the gap. With a thinner liquid than air beside the paste,
  put more cells at the surface: the error of the stress there goes with the
  cell size.
- **The true force is lower** in very thin gaps, because real pastes slide on
  the walls and this one sticks: [let it slide](#paste-slip).

**Check a law of your own** on its exact profile: put it into
`paste_slit.toml`. `[analytic] type = "law-slit"` takes the law from the case,
so nothing else changes but `pressure_gradient`, which sets the stress at the
walls: half the height times the gradient.

```toml
[analytic]
type = "law-slit"
upper = 0.001
pressure_gradient = 5.0e5            # Pa/m, 250 Pa at the walls
x_outlet = 0.002
```

Check the solver: `python3 tools/check/paste.py`. What it looks like:
[gallery 676](../gallery/plastics.md#paste-laws).

---

<a id="paste-slip"></a>
## 685. Let a paste slide along a wall

```toml
[boundary.plate]
type = "wall"
[boundary.plate.slip]
friction = 1.0e6                     # β (Pa s/m): stress = β · speed
```

or, for a law that bends,

```toml
[boundary.plate.slip]
consistency = 4564.0                 # k (Pa (s/m)ᵐ): stress = k · speed^m
index = 0.5                          # m, 0.1 to 3
```

- **From a measured law.** Rheometer papers mostly give the speed of the
  sliding, s = B τᵖ. Then `consistency` = B^(−1/p) and `index` = 1/p.
- **From a slip length** b (m) of a liquid with the viscosity μ:
  `friction` = μ/b.
- **From an oil film** of the thickness δ and the viscosity μ_oil under the
  paste: `friction` = μ_oil/δ.
- **Does it matter?** Compare b with the gap h. Without a yield stress the
  force of a press falls by the factor 1 + 6 b/h.
- **Moving walls** keep their `velocity`, and moving meshes work: s is the
  speed against the wall.
- **In a press**, take at least 12 × 280 cells and the real thin air
  (`viscosity` 0.01 and less). With 140 cells along the plate and 0.1 Pa s the
  cells at the edge of the dab added up to a tenth to the force.
- **Hardly any slip?** Leave the table away. Beside a gas the solver lets a
  fluid stick anyway where the friction is stiffer than 20 μ/d of the cell at
  the wall.
- **Heat.** `[energy] viscous_heating = true` heats the liquid at the wall with
  stress times sliding speed. All of it goes into the liquid.
- `wall_shear_stress` and the forces on a wall hold the friction.
- `type = "slip-wall"` is something else: a wall without any friction.

Check the solver: `python3 tools/check/paste_slip.py`. What it looks like:
[gallery 685](../gallery/plastics.md#paste-slip).
