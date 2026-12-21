# Porous regions

Part of the [Recipes](../recipes.md): flow through porous matrices. The keys are on the [key page](../cases/flow-keys.md) (`regions.<name>.porous.*`).

| # | Recipe |
|---|---|
| 273 | [Put a porous block or a honeycomb into a flow](#porous-flow) |
| 275 | [Give the matrix a temperature of its own: a packed bed or a heat store](#porous-two-temperatures) |
| 407p | [Charge a honeycomb heat store: developing flow per brick, storage outputs, housing, frozen flow](#porous-storage-3d) |

---

<a id="porous-flow"></a>
## 273. Put a porous block or a honeycomb into a flow

**Mark the zone as porous and give its matrix.** A porous region is a fluid
region with a resistance; the velocity is the superficial one.

```toml
[regions.block]
kind = "porous"
zones = ["block"]
[regions.block.porous]
viscous = 1.0e6          # K⁻¹ (1/m²): one value, or three along the axes
inertial = 10.0          # F (1/m); the sink is (μ K⁻¹ + ½ ρ |u| F) u
porosity = 0.4           # optional here (needed with the two temperatures, 275)
porosity = 0.4           # optional here (used by the two temperatures, PM2)
source = "Ergun fit of the bed"
```

Direction-dependent values need the axes of the region, the first two
principal directions in the mesh frame (for now along the mesh axes):

```toml
[regions.brick]
kind = "porous"
zones = ["brick"]
axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]   # channels along x
[regions.brick.porous]
honeycomb = { channel = 6.9e-3, pitch = 13.6e-3, length = 0.15 }
```

`honeycomb` replaces `viscous`, `inertial` and `porosity`: ε = (channel /
pitch)², K⁻¹ along = (f_D Re / 2) / (ε d_h²) with f_D Re = 56.9, the
entrance loss F = K(∞) / (ε² L) with K(∞) = 1.43 when `length` is given,
and `blocking` (default 10⁴) times K⁻¹ across.

**Run and look.**

```bash
foehn flow examples/cases/flow/porous_darcy_block.toml --out output/porous_block
foehn flow examples/cases/flow/porous_honeycomb_channel.toml --out output/along
foehn flow examples/cases/flow/porous_honeycomb_channel.toml --set regions.brick.porous.honeycomb.blocking=1.0 --out output/iso
foehn flow examples/cases/flow/porous_darcy_block.toml --set 'mesh.generate.cells=[50, 4, 1]' --out output/block50
foehn flow examples/cases/flow/porous_darcy_block.toml --set 'mesh.generate.cells=[200, 4, 1]' --out output/block200
python3 -m tools.plot.porous_fields OUT_DIR output/along output/iso output/block50 output/porous_block output/block200
```

The inlet pressure is in `result.json` (`solves[0].boundaries`, `mean_pressure`
of `xmin`). Check the file only with `foehn flow FILE --check`: POR001 names
a missing or contradicting matrix, POR002 a setting this stage does not
support (scalars, turbulence, rotating zones, the GPU, axes turned against
the mesh).

---

<a id="porous-two-temperatures"></a>
## 275. Give the matrix a temperature of its own: a packed bed or a heat store

**Name the material of the matrix.** With `[energy]`, a porous region needs
`solid`, a material with density, specific heat and conductivity; the
region then carries a gas and a matrix temperature in every cell (D271).

```toml
[materials.ceramic]
kind = "solid"
density = 2300.0
specific_heat = 900.0
conductivity = 2.0

[regions.bed]
kind = "porous"
zones = ["bed"]
[regions.bed.porous]
viscous = 1.0e4
porosity = 0.4                      # needed: ε of the gas, 1 − ε of the matrix
solid = "ceramic"
heat_transfer_coefficient = 10.0    # h (W/(m² K)) between gas and matrix
specific_area = 60.3                # a (1/m), wetted surface per volume
solid_conductivity = 0.0            # optional: effective k of the matrix, one value or three along the axes
solid_initial = 300.0               # optional: start of the matrix (number or expression); default the gas start
source = "chosen values"
```

A `honeycomb` gives all of it from the geometry: h = Nu k_gas / d_h
(`nusselt`, default 2.98, laminar square ducts), a = 4 ε / d_h, and the
conductivity of the brick walls, (1 − ε) k_s along the channels and
(1 − √ε) k_s across (D272):

```toml
[regions.stack.porous]
honeycomb = { channel = 6.9e-3, pitch = 13.6e-3, length = 0.15 }
solid = "ceramic"
```

The gas in the region takes ε ρ c and ε k of `[fluid]`; the velocity
stays the superficial one. The matrix conducts into the solid regions it
touches and is adiabatic elsewhere at the faces of the region (recipe
[407p](#porous-storage-3d)).

**Run and look.**

```bash
foehn flow examples/cases/flow/porous_schumann.toml --out output/schumann
foehn flow examples/cases/flow/porous_storage_charge.toml --out output/storage
python3 -m tools.plot.porous_energy_fields OUT_DIR output/schumann output/storage
```

The field `matrix_temperature` is in `fields.vtkhdf` (the gas temperature
outside porous regions), and the restart file carries it. The heat balance
in the log and in `heat.csv` books the matrix as an account of its own
(`<region> matrix` in the storage). POR001 names a missing `solid`,
`porosity`, `heat_transfer_coefficient` or `specific_area`; POR002 refuses
`[energy.cycle]`, `[energy.acceleration]` and a density that follows the
temperature in porous cases. A conjugate restart (with solid regions)
carries the matrix too.
support (energy, scalars, turbulence, rotating zones, the GPU, axes turned
against the mesh).

<a id="porous-storage-3d"></a>
## 407p. Charge a honeycomb heat store: developing flow per brick, storage outputs, housing, frozen flow

**Give the brick length and leave out `nusselt`.** A honeycomb with
`length` takes the mean Nusselt number of the developing laminar flow over
one brick, per cell from its channel Reynolds number ρ u d_h/(ε μ) and the
Prandtl number of the gas (Muzychka & Yovanovich 2004; 2.98 for long
bricks): the velocity and temperature profiles restart at every joint
(`development = "simultaneous"`, the default) or only the temperature
profile (`"thermal"`, channels that line up from brick to brick).
`nusselt = 2.98` (or any number) keeps a fixed value.

```toml
[regions.stack]
kind = "porous"
zones = ["stack"]
axes = [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0]]   # channels along z
[regions.stack.porous]
honeycomb = { channel = 6.9e-3, pitch = 13.6e-3, length = 0.15 }
solid = "ceramic"
storage = { hot = 873.0, cold = 293.0 }      # the storage outputs (D275)
# development = "thermal"                    # only the temperature profile restarts
# table = "brick_nusselt.toml"               # Nu_m(Re[, T]) from resolved runs or a datasheet
```

**Or read the Nusselt number from a table** (D273): a TOML file next to the
case, linear in ln Re and in T; a cell outside the range takes the value
at the end of the range, and the run warns (POR004) with the range it met.

```toml
# brick_nusselt.toml
source = "resolved quarter channel, one brick"
reynolds = [50.0, 100.0, 200.0, 500.0, 1000.0]    # channel Re, rising
temperature = [400.0, 800.0]                      # optional (K)
nusselt = [[3.4, 3.7, 4.2, 5.4, 6.9],             # one row per temperature
           [3.3, 3.6, 4.1, 5.3, 6.8]]
```

**Put a housing around it.** A solid region that touches the porous region
takes heat from the matrix through the effective conductivity of the
matrix across the channels in series with its own (D274), and from the gas
as before; nothing to set.

**March the charge.** A charge lasts hours, the flow settles in seconds:
hold it and march only the temperatures (D118, now also for a porous
matrix without solid regions).

```toml
[energy.frozen_flow]
time_step = 20.0      # the step of the march (s)
start = 5.0           # hold the flow at 5 s ("settled": by the window test)
```

**Run and look.**

```bash
foehn flow examples/cases/flow/porous_storage_stack_3d.toml --out output/store3d
python3 -m tools.plot.porous_storage_stack OUT_DIR output/store3d
```

`storage.csv` has per step and region the stored heat above `cold` (J),
the utilisation, the thermocline depth from the hot end and its thickness
(m; zero until the hot end passes 90 %), the mean matrix and gas
temperature, the exchange (W) and the mean channel Nu and Re. The same
figures are in `result.json` (`porous[].storage`); `contact` there is the
heat from the matrix into the housing.

---

<a id="porous-moisture"></a>
## Sugar drying. Dry or wet a moist bed with humid air: a sugar silo, a batch dryer

*Entry 392d.* A porous region with
`solid` (two temperatures, recipe 275) carries the moisture of its matrix
with `[regions.<name>.porous.moisture]`. The gas needs the vapour as a
transported species, with `properties = "fluid"` in porous cases.

```toml
[regions.silo.porous.moisture]
initial = 0.0005                                          # kg liquid per kg dry solid (number or expression)
isotherm = { model = "sucrose-film", critical_moisture = 2e-4 }
# isotherm = { model = "gab", monolayer = 0.06, c = 10.0, k = 0.9 }
# isotherm = { model = "table", moisture = [0.01, 0.05, 0.2], activity = [0.2, 0.6, 1.0] }
vapour = "H2O"                       # default; the transported species
liquid = "water"                     # default; or a liquid of the library (needs vapour_specific_heat)
# mass_transfer_coefficient = 0.02   # β (m/s); default from h by the analogy, β = h/(ρ c_p Le^(2/3))
# lewis = 0.85                       # Le of the analogy

[species]
names = ["H2O", "O2", "N2"]
initial = { mole_fractions = { H2O = 0.0138, O2 = 0.2061, N2 = 0.7801 } }
properties = "fluid"
```

Choose the isotherm for the material. GAB fits most foods, grains,
pharmaceutical powders and polymers (X_m, C and K from sorption data). A
table takes measured points. `sucrose-film` is crystalline sugar from the
centrifuges: the water is a film of saturated sucrose solution with
a_w ≈ 0.85, which falls linearly below the critical moisture (default
0.02 %).

**Run and look.**

```bash
foehn flow examples/cases/flow/porous_sugar_silo.toml --out output/sugar_silo
foehn flow examples/cases/flow/porous_sugar_batch_bed.toml --out output/sugar_batch
python3 -m tools.plot.porous_moisture_fields output/figures output/sugar_silo output/sugar_batch
```

- `fields.vtkhdf` has `matrix_moisture` (kg/kg), `matrix_water_activity`
  and `matrix_drying_rate` (kg/(m³ s), negative where vapour condenses),
  next to `Y_H2O`, `temperature` and `matrix_temperature`.
- `moisture.csv` gives the drying curve: per moist region and step, the
  mean, lowest and highest moisture, the liquid held, the vapour into the
  gas, the latent heat, and the mean temperatures.
- In `result.json` the energy balance has `moisture` (the latent heat plus
  the vapour heat, the `bed moisture` row of the ledger and the first-law
  summary) and `dryer`, the figures of the last step: `evaporation_kg_h`, `latent_w`, `air_heat_w`,
  `specific_energy_kj_kg`, `thermal_efficiency` (latent heat over the
  heat from the air; above 1 while the bed gives up heat of its own, as a
  warm batch does) and `outlet`: the mixed-mean temperature and vapour of
  the outlet air with its `relative_humidity`, `dew_point`, `wet_bulb` and
  `humidity_ratio`.
- `[output] derived = ["humidity"]` adds the fields `relative_humidity`,
  `saturation_ratio`, `dew_point`, `humidity_ratio` and `wet_bulb` (the
  adiabatic saturation temperature, the coldest a wet bed can get in that
  air).
- The first-law summary (log, `flow.json`) has a block per bed,
  `<region> matrix` in thermal energy: the heat from the gas and the latent
  heat against the heat the matrix and its liquid store. The gas side stays
  in the `domain` block.

Transient runs advance the moisture. A steady run keeps it at the start
value and gives the drying rate of that state: a quick screening of the air
side.

**What this version does not do.** The solid is at rest (one phase). The
moving crystals of a fluid bed or a drum need the parcels of variants A and
B. There is one moisture per cell and no diffusion inside the particles,
which is right for non-porous crystals (sugar, salt) but not for porous
grains; the drying curve (CDC) and REA come with variant A. There is no
glass transition or stickiness yet (variant A). The vapour in the gas of
porous cells is stored with ρ instead of ε ρ, a small error because the bed
holds far more water than its gas. Moisture is not supported together with
sprays or solid regions (POR003), and porous cases stay laminar, CPU only,
one process (POR002).
A plenum of free gas next to a fine bed (μ/K above about 10⁹ m⁻², 10⁶
times the gas storage at the step) breaks down the pressure solver, and where it holds the free cells next
to the bed take false velocities from the kink of the pressure (24 to
34 m/s at 0.3 m/s); let the air enter and leave through the faces of the
bed, as the silo and the batch cases do.

