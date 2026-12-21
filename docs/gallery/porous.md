# Porous regions

Part of the [Example gallery](../gallery.md): flow through porous matrices such as packed beds, foams and ceramic honeycombs, with a direction-dependent Darcy–Forchheimer resistance (D270) and gas and matrix with temperatures of their own (D271, [porous plan](../assessments/porous-two-temperature-plan.md)).

| # | Example | Stage | Feature |
|---|---|---|---|
| 273 | [A ceramic honeycomb in an air channel, and a porous block against the exact pressure drop](#porous-flow) | PM1 | `kind = "porous"`, `[regions.<name>.porous]`, `viscous`, `inertial`, `honeycomb`, `axes` |
| 275 | [Charging a honeycomb heat store, and Schumann's bed against the exact solution](#porous-two-temperatures) | PM2 | `porous.solid`, `heat_transfer_coefficient`, `specific_area`, `solid_conductivity`, `honeycomb.nusselt`, field `matrix_temperature` |
| 407p | [A 3D honeycomb heat store: developing flow per brick, thermocline, housing](#porous-storage-3d) | PM3 | `honeycomb.length` (developing flow), `development`, `table`, `storage = { hot, cold }`, `storage.csv`, `[energy.frozen_flow]` with porous matrices, contact with solid regions |
| 392d | [Sugar drying: a conditioning silo and a batch of wet sugar](#porous-moisture) | sugar drying baseline | `[regions.<name>.porous.moisture]`, `isotherm` (`gab`, `table`, `sucrose-film`), fields `matrix_moisture`, `matrix_water_activity`, `matrix_drying_rate`, `moisture.csv`, `dryer` |

---

<a id="porous-flow"></a>
## 273. A ceramic honeycomb in an air channel, and a porous block against the exact pressure drop

<img src="../figures/gallery/porous_honeycomb_channel.png" alt="Top: air speed with streamlines in a channel 60 cm long and 20 cm high with a honeycomb block of 15 cm by 12 cm in its middle, channels along the flow; the air inside the block runs straight and leaves only through its back face. Middle: the same block with the same resistance in every direction; the air that enters its front face turns out through the upper and lower faces. Bottom: the pressure on the axis of both runs, linear through the honeycomb, curved through the isotropic block." width="800" height="800">

`porous_honeycomb_channel.toml` blows air at 10 cm/s through a channel
with a block of the "Solarstone" ceramic honeycomb brick (square channels
of 6.9 mm on a pitch of 13.6 mm, open area ε = 0.256). The case gives the
matrix in one line, `honeycomb = { channel = 6.9e-3, pitch = 13.6e-3,
length = 0.15 }`: the resistance along the channels is that of laminar
square-duct flow, f_D Re = 56.9, the entrance loss of a brick 0.15 m long
comes from K(∞) = 1.43 (both Shah & London 1978), and across the channels
the resistance is 10⁴ times larger (`blocking`). The axes of the region put
the channels along x.

The block resists strongly, so most of the air goes around it in both
runs. The difference is inside: in the honeycomb the air that enters runs
straight through and leaves at the back face, and the pressure falls
linearly; with the same resistance in every direction (the second command,
`blocking = 1`) the air turns out of the block through its upper and lower
faces, and the pressure on the axis falls fast near the front face. The
velocity is the superficial one (volume flow over the whole cross section),
continuous across the block faces.

<img src="../figures/gallery/porous_block_convergence.png" alt="Left: the pressure along a duct with a porous block between x = 0.4 m and 0.6 m on 50, 100 and 200 cells against the exact piecewise linear profile. Right: the relative error of the pressure drop against the cell size, falling with the second power." width="800" height="293">

`porous_darcy_block.toml` checks the drop itself: a duct with slip walls
and a block of K⁻¹ = 10⁶ 1/m² and F = 10 1/m, through which
Δp = (μ K⁻¹ U + ½ ρ F U²) L = 4.8 Pa exactly. The resistance jumps at the
block faces, which the pressure gradient of the neighbouring cells sees
over one cell; the error of the drop is 0.41 % on 100 cells and falls with
the square of the cell size. A duct filled with the matrix has no jump and
gives the drop to the solver tolerance (10⁻⁸), along and across the
channels of a direction-dependent matrix.

**What this version does not do.** Axes turned against the mesh axes are
refused (POR002): the Rhie–Chow factor of the solver is one number per
cell and cannot hold the tensor, and a turned honeycomb stalls; a tensor
factor is follow-up work. Channels across the main flow (a block that
closes the channel) converge slowly. No scalars or turbulence in porous cases
(POR002; energy came with [275](#porous-two-temperatures)), one process. The
GPU backend accepts porous flow without the energy equation and regions of
one temperature (stage HP9 of the heat pipes, its GPU check passed on a
Colab GPU); a
matrix with a temperature of its own runs on the CPU only (PM5). The
kinetic-energy ledger does not book the work of the porous sink.

**What is checked.** The exact drop of a filled duct, along and across the
channels of a direction-dependent matrix (to 10⁻⁸), the order of the drop
over a block on 50, 100 and 200 cells (observed order above 1.5, error
below 0.5 % on 100 cells), the honeycomb values against the formulas, a
turned tensor stays symmetric, and the checks of the keys (POR001, POR002).

Files: `fields.vtkhdf` (ParaView), `result.json`. [Recipe 273](../recipes/porous.md#porous-flow),
[case rows](../cases/flow.md#porous-regions).

---

<a id="porous-two-temperatures"></a>
## 275. Charging a honeycomb heat store, and Schumann's bed against the exact solution

<img src="../figures/gallery/porous_storage_charge.png" alt="Left four panels: a section of a heat store 40 cm wide and 1 m high with a stack of ceramic honeycomb bricks from 15 to 85 cm. The matrix temperature after 1500, 3000 and 6000 s: a horizontal hot band moves down from the top of the stack and reaches the middle after 6000 s. Fourth panel: the gas temperature after 3000 s with white streamlines, a swirl in the upper plenum, straight downward lines in the stack. Right: gas and matrix temperature on the axis at the three times; the matrix lags the gas by up to about 30 K at the front." width="800" height="406">

`porous_storage_charge.toml` charges a section of a honeycomb store: air
at 573 K enters through an opening in the top right corner at 0.4 m/s,
crosses a plenum, flows down through a stack of the "Solarstone" bricks
(6.9 mm channels on a pitch of 13.6 mm, ε = 0.256, channels vertical) and
leaves through an opening in the bottom left. Gas and bricks start at
293 K. The stack is a porous region with `solid = "ceramic"`, so every cell
of it carries two temperatures: the gas, with ε ρ c and ε k, and the
matrix, with (1 − ε) ρ_s c_s and the conductivity of the brick walls,
(1 − ε) k_s along the channels and (1 − √ε) k_s across (D272). The two
exchange heat with h a, h = Nu k / d_h with Nu = 2.98 (laminar square
ducts, Shah & London 1978) and a = 4 ε / d_h: h = 15 W/(m² K) and a = 148 m²/m³ here.

The honeycomb holds the air in its channels, so the flow in the stack is
straight down and uniform within 1 % whatever the plenum does, and the
front is flat. The bricks hold about 7 000 times more heat than the air
in the channels, so the thermocline moves 7 000 times slower than the air:
half way down the stack after 6 000 s (3.4 mm/min).
Ahead of the front the matrix lags the gas by up to about 30 K; behind
it the two are within a few kelvin.

<img src="../figures/gallery/porous_schumann.png" alt="Gas and matrix temperature along a bed 1 m long after 1000, 2000 and 3000 s, every third of 100 cells as circles and squares, on the solid and dashed lines of the exact solution of Schumann (1929): the gas falls from 400 K at the inlet, the matrix lags below it." width="800" height="404">

`porous_schumann.toml` checks the coupling against the exact solution of
Schumann (1929): air at 400 K into a bed at 300 K, 0.1 m/s, h a =
603 W/(m³ K), no conduction. Gas and matrix lie on the exact curves at
every time; the L1 error falls with the square of the cell size (8.2·10⁻⁴,
2.1·10⁻⁴, 5.2·10⁻⁵ of the step on 25, 50 and 100 cells). The heat balance
of every step closes to 10⁻¹³ of the largest flow; the matrix is an account
of its own (`bed matrix` in the storage).

**How it is built.** The matrix temperature is one more row per porous cell
in the one energy matrix of the run (D271): a monolithic system, not a
loop between two equations, so a large h a costs no extra iterations and
the two temperatures relax to each other exactly (V3). The storage of the
matrix is in enthalpy form with the time scheme of the run (Euler or BDF2).

**What this version does not do.** This case keeps the matrix adiabatic at
the stack faces and the fully developed Nu = 2.98 (`nusselt = 2.98`); the
contact with a housing, the developing flow per brick and the frozen-flow
march came with PM3 ([407p](#porous-storage-3d)). Gas properties are
constant (no density that follows T in porous cases, POR002), no radiation
in the channels (R1b), no cycle-averaged or accelerated energy modes. The extended system is solved on the host, one process. The store
runs its flow with steps of 0.5 s until it has settled (30 s) and then
holds it while the temperatures march with steps of 30 s
(`[energy.frozen_flow]`): run fully coupled at 30 s (Courant number
2 400) the swirl in the upper plenum did not converge within a step and
wandered by up to 0.27 m/s, with the same thermocline within 0.1 K.

**What is checked.** V3: a closed box of gas and matrix relaxes to the
exact discrete decay, heat kept to 10⁻⁹. V4: Schumann's bed on 25, 50 and
100 cells, error below 10⁻⁴ on 100 cells and observed order above 1.8. V5:
with a large h a, gas and matrix are within 0.1 K and the front moves at
the speed of the mixture within 0.01 m. Every step of these runs closes its
heat balance to 10⁻⁹.

Files: `fields.vtkhdf` (`temperature`, `matrix_temperature`), `line_axis.csv`,
`heat.csv`, `result.json`. [Recipe 275](../recipes/porous.md#porous-two-temperatures),
[case rows](../cases/flow.md#porous-regions).

---

<a id="porous-storage-3d"></a>
## 407p. A 3D honeycomb heat store: developing flow per brick, thermocline, housing

<img src="../figures/gallery/porous_storage_stack_3d.png" alt="Middle plane of the 3D honeycomb store: matrix temperature at 1500, 3000 and 6000 s, the thermocline moving down the stack and bending back near the housing; gas and housing temperature with streamlines at 3000 s" width="800" height="560">

`porous_storage_stack_3d.toml` charges a whole store in 3D: a stack of
2 × 2 × 5 ceramic honeycomb bricks (150 mm, 11 × 11 channels of 6.9 mm,
ε = 0.257, channels vertical) inside a refractory housing 60 mm thick,
between a plenum above and below, each fed by a square duct of 180 mm. Air
at 873 K enters at the top at 1 m/s; bricks, housing and air start at
293 K. The stack is one porous region with two temperatures (D271); what
stage PM3 adds is visible in the picture:

- **Developing flow per brick (D273).** Without a `nusselt` the honeycomb
  takes the mean Nusselt number of the developing laminar flow over one
  brick length, the velocity and temperature profiles restarting at each
  joint (the maintainer's choice of 2026-11-24), per cell from its channel
  Reynolds and Prandtl numbers: Nu = 3.35 at a channel Reynolds number of
  190 for these bricks, 13 % above the fully developed 2.98.
- **The bricks conduct into the housing (D274).** The matrix of the cells
  at the side walls exchanges heat with the housing through its effective
  conductivity across the channels in series with the refractory; the
  housing warms along the hot part of the stack (right panel).
- **Frozen-flow march (D118 with porous matrices).** The flow is held after
  5 s (`[energy.frozen_flow] start = 5.0`); from then on only gas, matrix
  and housing temperatures march, with steps of 20 s: 50 flow steps and
  300 energy steps for 100 minutes of charging, about 15 minutes on one
  process for 31,904 cells.
- **Storage outputs (D275).** With `storage = { hot = 873.0, cold = 293.0 }`
  the region writes `storage.csv` every step and its figures into
  `result.json`: the stored heat above `cold`, the utilisation (stored heat
  over the heat of a stack all at `hot`), the depth of the thermocline (the
  matrix half way between cold and hot) from the hot end and its thickness
  (90 % to 10 %; once the 10 % level has left the stack, up to its cold
  end), with the mean Nusselt and Reynolds numbers of the channels.

<img src="../figures/gallery/porous_storage_stack_curves.png" alt="Gas and brick temperatures on the axis at three times, thermocline depth, thickness and utilisation over 100 minutes, and the pressure on the middle plane" width="800" height="345">

The hot air spreads over the stack in the upper plenum and passes the
channels nearly uniformly; the pressure falls by about 23 Pa, almost all of
it in the bricks. The front of the charge moves down at a steady 0.75 cm
per minute, but it is not flat: near the side walls the bricks give heat to
the cold refractory (1.76 kW of the 5.18 kW the air gives to the bricks at
the end), so the thermocline lags there and bends back. After 100 minutes
the thermocline is 0.71 m deep in the 0.75 m stack, the store holds 76 %
of the heat it could hold at 873 K, and the air leaves at about 670 K: the
store is close to full. The thermocline is thick, about 0.6 m after 39
minutes: the channels are laminar and the bricks short. From then on its
cold end has left the stack (the kink), the curve counts to the end of the
stack and falls as the hot part follows. The heat balance of every step closes to 4 × 10⁻¹⁰.

**What is checked** (`crates/foehncraft-flow/tests/porous_pm3.rs`). The
correlation has its limits (2.98 for long bricks, the Lévêque term for
short ones); in a duct of bricks every cell takes the correlation at its
own channel Reynolds number to 10⁻⁶; a Nusselt table is linear in ln Re
and T and warns (POR004) where a cell is outside its range; on Schumann's
bed the thermocline depth is within 0.02 m and the utilisation within 0.01
of the exact solution; the frozen-flow march of the bed reproduces the
coupled run with the same step and the exact utilisation within 1 % with
four times the step; a matrix beside a steel housing closes its own
balance (heat from the gas and from the housing against its storage); a
conjugate run continued from `restart.h5` keeps the matrix temperature.

**What this version does not do.** Constant gas properties (a density that
follows T beside a matrix with a temperature of its own comes later),
laminar flow only, no radiation in the channels (R1b, PM4), no friction
table (the resistance stays that of `honeycomb`, D270), one process on the
CPU (PM5). The correlation of the developing flow is a model of the series
solutions, good to a few per cent; resolved unit-channel tables are PM4.

Files: `fields.vtkhdf` (`temperature`, `matrix_temperature`, `pressure`),
`storage.csv`, `heat.csv`, `line_axis.csv`, `result.json`.
[Recipe](../recipes/porous.md#porous-storage-3d),
[case rows](../cases/flow.md#porous-regions).

```bash
target/release/foehn flow examples/cases/flow/porous_storage_stack_3d.toml --out output/store3d
python3 -m tools.plot.porous_storage_stack docs/figures/gallery output/store3d
```

---

<a id="porous-moisture"></a>
## 392d. Sugar drying: a conditioning silo and a batch of wet sugar


<img src="../figures/gallery/porous_sugar_silo.png" alt="Left three panels: a section of a sugar silo 0.5 m wide and 6 m high, coloured by the moisture of the crystals on a log scale after 0.5, 12 and 48 h. After 0.5 h the upper half is still red (0.05 %), the lower half dark blue (0.005 %); after 12 and 48 h a green band of 0.014 % grows up from the floor to 0.9 m and 3.5 m. Right: moisture, sugar temperature and relative humidity of the air on the axis at six times: a sharp drying front reaches the top within 1 h, a slower cooling front from 40 to 20 °C moves up behind it, and the air leaves at about 82 % relative humidity while the film lasts, 20 % after." width="800" height="418">

`porous_sugar_silo.toml` conditions white sugar in a silo: air at 20 °C
and 60 % relative humidity enters through the perforated floor at
0.02 m/s and flows up through crystals of 0.6 mm that come in at 40 °C
with 0.05 % moisture, a film of saturated sucrose solution on every
crystal. The bed is a porous region with two temperatures (D271) whose
matrix carries the moisture X (kg of water per kg of dry sugar),
`[regions.silo.porous.moisture]` with `isotherm = { model =
"sucrose-film" }`: the film has the activity of the saturated solution,
a_w ≈ 0.85 (Vavrinecz solubility, Norrish activity), and below the
critical moisture of 0.02 % the activity falls to zero with X. The water
evaporates at the rate G (Y_s − Y), G from h by the heat-mass analogy.

Two fronts move up. The drying front is fast: the air warms up in the
bed, takes up water until it is in equilibrium with the film and leaves
at about 82 % relative humidity; the free film is gone after about 1 h.
The cooling front is slow, because the sugar holds far more heat than the
air carries: 3.5 m in 48 h. Between the fronts the warm sugar holds the
air at about 20 % relative humidity and only 0.005 % moisture; behind the
cooling front the sugar is at 20 °C and takes water back up to the
equilibrium with the inlet air, 0.014 % (0.6/0.85 of the critical
moisture). In a real silo the conditioning takes days because of the
water bound in amorphous sugar; the baseline has no such layer (variant A
of the [drying assessment](../assessments/sugar-drying-granular-assessment.md)).

<img src="../figures/gallery/porous_sugar_batch_bed.png" alt="Three plots of a batch of wet sugar 0.2 m deep dried by air at 80 °C. Left: the mean moisture falls in a straight line from 1 % to nearly zero in about 90 s, with a band from the lowest to the highest moisture that shows the front passing. Middle: the drying rate against the mean moisture, constant at 0.11 g per kg of sugar and second over most of the range, falling to zero below about 0.2 %. Right: the moisture along the layer at 20, 45 and 70 s: a sharp front that runs from the bottom to the top." width="800" height="283">

`porous_sugar_batch_bed.toml` is the air side of a dryer in the
one-phase form: a fixed layer of 0.2 m of sugar with 1 % moisture at
50 °C, air at 80 °C through it at 0.3 m/s, in through the bottom face of
the layer and out through its top. The drying curve (`moisture.csv`)
has the two periods of a classic Krischer plot: a constant rate while the
film lasts, set by how much water the air can carry, and a falling rate
at the end. A drying front runs up the layer, and the layer is dry after
about 90 s. Most of the latent heat comes from the sugar, which cools from
50 to 35 °C while the front passes and then warms to the air temperature.

**How it is built.** The moisture is one more value per matrix row,
advanced by backward Euler after the vapour solve of every outer
iteration, never below zero. The latent heat sits in the matrix rows of
the energy matrix, implicit in the matrix temperature. The new moisture
is eliminated locally in the rate (Y_s(Xⁿ⁺¹) linearised in X), so a fine
bed, where the gas reaches equilibrium within 10⁻⁴ s, runs with steps of
a minute. The gas receives the vapour, its mass and its heat on the
channels of an evaporating spray, booked as `bed moisture` in the mass,
species and heat ledgers and the first-law summary, where every bed also has a block of its own
(the heat from the gas and the latent heat against the storage of the
matrix). `result.json` carries the
dryer figures: evaporation (kg/h), latent heat, the heat the air gives
up, the specific energy (kJ per kg of water), the thermal efficiency and
the outlet air (temperature, relative humidity, dew point, wet bulb). In
the batch the air leaves at 50 °C and 80 % relative humidity while the
film lasts, and the dried crystals behind the front sit near the wet
bulb of the inlet air, 28 °C, until the slower heating front reaches
them.
The liquid is water by default, or a liquid of the library; the isotherm
can also be GAB or a table of a_w(X), for other granular goods.

**What this version does not do.** The sugar is at rest: no fluid bed,
no mixing, no moving crystals (variants A and B, parcels). No bound water
in amorphous sugar, no stickiness or caking (variants A and C). The
porous limits hold: laminar, constant density, one process, CPU. Steady
runs keep the moisture at its start value and give the drying rate of
that state. The vapour in the gas of the bed is stored with ρ, not ε ρ.
A plenum of free gas below a bed of this resistance (μ/K ≈ 4·10⁴ Pa s/m²,
10⁶ times the storage of the gas at a step of a minute) breaks down the
pressure solver, with or without moisture, so the silo takes its air
through the floor of the bed. Where the pressure solve holds, the jump of
the resistance across one face still sets false velocities in the free
cells next to the bed (their pressure gradient takes in the kink of the
pressure): 24 to 34 m/s at 0.3 m/s in an earlier batch bed with a plenum
and a freeboard. So both cases let the air in and out through the faces
of the bed.

**What is checked.** A closed box of moist matrix and humid air reaches
the sorption equilibrium of the GAB isotherm: the gas holds Y_s(X, T_s)
within 10⁻³, the water the bed gives is the vapour the gas takes within
2·10⁻³, and the heat balance closes to 10⁻⁴ of the heat stored. A dry matrix takes
up vapour from the humid gas and warms by the latent heat.

Files: `fields.vtkhdf` (`matrix_moisture`, `matrix_water_activity`,
`matrix_drying_rate`, `matrix_temperature`, `Y_H2O`), `moisture.csv`,
`line_axis.csv`, `result.json`. [Recipe 392d](../recipes/porous.md#porous-moisture),
[case rows](../cases/flow.md#porous-regions).
