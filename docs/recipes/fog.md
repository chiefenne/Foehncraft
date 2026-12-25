# Fog in the gas

Part of the [Recipes](../recipes.md): water droplets that nucleate and
grow in a supersaturated gas (`[fog]`; the keys are on the
[key page](../cases/flow-keys.md#fog)).

| # | Recipe |
|---|---|
| 390d | [Let fog form where humid gas meets cold air](#fog-mixing) |
| 407x | [Let fog form on condensation nuclei](#fog-nuclei) |
| 407y | [Let fog nucleate in the fluctuations of turbulent mixing](#fog-turbulence) |
| 407z | [Let fog absorb and scatter thermal radiation, and see its visibility](#fog-optics) |
| 450 | [Let steam or humid air condense in a supersonic nozzle](#fog-compressible) |
| 504 | [Let fog droplets merge, settle and deposit on the walls](#fog-drift) |
| 523 | [Let another vapour condense, or make fog in a reacting gas](#fog-vapours) |
| C12NUM | [Predict the visible plume of a cooling tower or stack](#fog-towers) |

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

Give the inlets their vapour. Fog can enter with the gas as well: name
`H2O(L)` in the inlet's mass fractions and its droplet size in
`fog.boundary` ([504](#fog-drift)). Where fog is to form by mixing, look at the mixing line first:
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
shorter time step). Look at the first law of the run in `flow.md`: where
much fog forms in a flow that is still filling, four outer iterations may
not converge the step (a small duct of 40 % water lost 6·10⁻⁴ of its
energy with four and 4·10⁻⁵ with ten, with the cell mean and with the
β-PDF of [407y](#fog-turbulence) alike). The fields have `Y_H2O_L` (the fog liquid) and the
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

---

<a id="fog-turbulence"></a>
## 407y. Let fog nucleate in the fluctuations of turbulent mixing

**Add `[fog.turbulence]` with `model = "beta-pdf"` and name the inlet of
the second stream.** The fog then carries the mixture fraction of its two
streams and averages nucleation and the activation of nuclei over a
presumed β-PDF of it (fog track C7); the droplets then grow and evaporate
at the cell mean. It needs a RANS model; stream 0 is the start gas unless
`ambient` names its inlet.

```toml
[turbulence]
model = "k-omega-sst"

[fog]
nodes = 2
max_sub_steps = 2000

[fog.turbulence]
model = "beta-pdf"          # "mean" (default): the cell mean
stream = ["xmin"]           # the inlet(s) of stream 1: mixture fraction 1
# ambient = "coflow"        # stream 0: the start gas by default
variance = "algebraic"      # or "transported" (field fog_mixture_variance)
points = 32                 # bins of the PDF, 8 to 128
```

Both streams need a constant temperature and constant mass fractions, and
they must differ in temperature or water. Use it where fog forms by
mixing (plumes, exhausts diluted with cold air, breath): the nucleation
rate rises like exp(−c/ln²S), so the cold, moist pockets of a mixing layer
nucleate where the cell mean does not, while an unmixed cell (two peaks
at the streams) and a cell at the peak of the mixing line nucleate less
than their mean state. The plume of 407y took about 1.4 times the run time
of the cell mean (7.6 against 5.4 minutes on one core; 32 points per mixing-layer cell
and sub-step, and more sub-steps in the dense fog). Use the transported
variance where the variance made in a shear layer is carried far
downstream (a jet); the algebraic one is the balance of production and
dissipation at each cell.

**Run and look.**

```bash
target/release/foehn flow examples/cases/flow/fog_humid_plume.toml --out output/fog_humid_plume
target/release/foehn flow examples/cases/flow/fog_pdf_plume.toml --out output/fog_pdf_plume
python3 -m tools.plot.fog_turbulence_pdf OUT_DIR output/fog_humid_plume output/fog_pdf_plume
python3 tools/check/fog_turbulence_pdf.py      # tests, both runs, the picture
```

The fields `fog_mixture_fraction`, `fog_segregation`,
`fog_pdf_saturation`, `fog_pdf_nucleation` and `fog_mean_nucleation`
(the rate at the cell mean of the same state) show where the PDF matters;
`fog.csv` sums the two rates over the domain in `pdf_nucleation_s` and
`mean_nucleation_s` and counts the cells on the PDF in `pdf_cells`.

Gallery: [407y](../gallery/fog.md#fog-turbulence).

<a id="fog-optics"></a>
## 407z. Let fog absorb and scatter thermal radiation, and see its visibility

**Add `[fog.optics]` to a case with `[fog]`.** The fog then has optical
properties from Lorenz-Mie theory (fog track C9): the built-in table of
liquid water (Hale & Querry 1973) gives the Planck-mean absorption and
scattering efficiencies and the asymmetry factor per droplet radius and
temperature, and each cell sums them over its QMOM nodes, with the number
of droplets scaled to the conserved fog liquid.

```toml
[fog.optics]
model = "mie"              # or "geometric": Q_abs = 1, no scattering, visible Q_ext = 2
# table = "water_mie.json" # a table of the tool radiation.mie (default: built in)
radiation = true           # the droplets take part in [radiation] (default true)
scattering = true          # Henyey-Greenstein scattering in the Monte Carlo (default true)
clear_visibility = 1e5     # m, the visibility of fog-free gas (cap)

[output]
derived = ["fog-optics"]   # number, liquid, d32, extinction, visibility, absorption, scattering, asymmetry
```

With `[radiation]` the droplets add their absorption to every grey gas
(grey, WSGG, FSCK and SLW tables) and scatter the bundles; the
`radiation` record of `result.json` gains `fog` (largest absorption and
scattering coefficient, mean asymmetry, power the droplets emit). Use
`radiation = false` for a reference run in which the fog is transparent,
and the derived field alone where only the visibility matters (no
`[radiation]` needed). Scattering needs the CPU threads; a radiation
`device` refuses a scattering fog. Use `model = "geometric"` for large
droplets only (above about 10 µm), where both limits hold.

**Make a table of another liquid or other grids.** The tool
`radiation.mie` writes a table (format `foehncraft-mie-table-1`) from a
CSV of the complex refractive index (`wavelength_um,n,k`; `radii` are
the smallest and largest radius in metres and the points per decade):

```bash
echo '{"output":"water_mie.json"}' | target/ci/foehn call radiation.mie --input -
echo '{"output":"oil_mie.json","index":"oil_nk.csv","material":"oil","radii":[1e-8,1e-4,16]}' \
  | target/ci/foehn call radiation.mie --input -
```

**Run and look.**

```bash
target/ci/foehn flow examples/cases/flow/fog_optics_duct.toml --out output/fog_optics_duct
target/ci/foehn flow examples/cases/flow/fog_optics_duct.toml --out output/fog_optics_duct_off --set fog.optics.radiation=false
python3 -m tools.plot.fog_optics OUT_DIR output/fog_optics_duct output/fog_optics_duct_off output/water_mie.json
python3 tools/check/fog_optics.py      # tests, both runs, the tool, the pictures
```

The duct run takes about 4.5 minutes on one core; the radiation with the
fog about 1.4 times the time of the transparent fog (98 against 71 s), more
scattering means longer bundle paths.

Gallery: [407z](../gallery/fog.md#fog-optics).

---

<a id="fog-compressible"></a>
## 450. Let steam or humid air condense in a supersonic nozzle

**Put `[fog]` in an all-speed case.** With `[energy] density =
"compressible"` the fog step of each cell takes its local pressure, the
latent heat goes into the total energy, and the droplets grow after the
droplet-temperature law (fog track C10; the keys and the physics are on the
[key page](../cases/flow-keys.md#fog-compressible)). For wet steam the
mixture is the vapour and its liquid alone:

```toml
[energy]
density = "compressible"

[compressible]
flux = "hybrid"                # sharp, non-ringing shocks

[species]
names = ["H2O(L)", "H2O"]      # pure steam; add O2, N2 for humid air
initial = { mass_fractions = { "H2O(L)" = 0.0 } }
properties = "mixture"

[fog]
nucleation = "classical"       # steam: classical rate (+ Kantrowitz); humid air: "self-consistent"
nodes = 2
liquid_density = 980.0
max_sub_steps = 2000           # the burst behind the throat needs many sub-steps
# growth = "auto"              # droplet-temperature here (Young/Gyarmathy in steam, Stefan flow with air)
# non_isothermal = true        # Kantrowitz J/(1 + φ); default on in a pure vapour

[time]
scheme = "bdf1"                # the fog fields take BDF1
time_step = 4e-6

[solver]
outer_iterations = 12          # 8 left the continuity of the last step above the run check
```

**Start the nozzle as a tunnel does.** A supersonic nozzle marched in time
from rest with its design back pressure blows up at the outlet corner
(negative pressure or temperature, CMP003), with or without fog. Start at
rest and ramp the outlet back pressure from just below p0 to its end value
over one or two flow-throughs, so the flow chokes first and the supersonic
part and its condensation grow behind the throat; end subsonic, with a
normal shock held inside the divergent part:

```toml
[tables.back_pressure]
x = [0.0, 0.0015]              # s
y = [76822.2, 45000.0]         # Pa: 0.98 p0 to 0.57 p0

[boundary.outlet]
type = "static-pressure-outlet"
pressure = "back_pressure(t)"
```

Do not start the fog from a converged dry supersonic field (a restart with
fog added): the deeply subcooled vapour then nucleates everywhere at once.
Keep the end back pressure high enough that the gas is not cooled far below
the Wilson point before the shock (in humid air at 0.45 p0 the air reached
140 K and S ≈ 5·10⁴, and the run broke down).

**Run and look.**

```bash
target/ci/foehn flow examples/cases/flow/fog_steam_nozzle_barschdorff.toml --out output/fog_steam_nozzle
target/ci/foehn flow examples/cases/flow/fog_steam_nozzle_barschdorff.toml --out output/fog_steam_nozzle_dry --set fog.nucleation=none
target/ci/foehn flow examples/cases/flow/fog_humid_air_nozzle.toml --out output/fog_humid_air_nozzle
target/ci/foehn flow examples/cases/flow/fog_humid_air_nozzle.toml --out output/fog_humid_air_nozzle_dry --set fog.nucleation=none
python3 -m tools.plot.fog_nozzles OUT_DIR output/fog_steam_nozzle output/fog_steam_nozzle_dry \
    output/fog_humid_air_nozzle output/fog_humid_air_nozzle_dry --json OUT_DIR/fog_nozzles.json
python3 tools/check/fog_compressible.py   # tests, the four runs, the pictures, the bands
```

`fog.csv` counts the capped cell steps (`max_sub_steps` reached); a few in
the burst are normal, many mean a longer `max_sub_steps` or a shorter
time step. The frozen runs (`fog.nucleation = "none"`) give the pressure
rise of the condensation shock.

Gallery: [450](../gallery/fog.md#fog-compressible).

---

<a id="fog-drift"></a>
## 504. Let fog droplets merge, settle and deposit on the walls

**Add two tables to a case with `[fog]`** (fog track C8; the keys and the
physics are on the [key page](../cases/flow-keys.md#fog-drift)). Both work
without a single key inside:

```toml
[gravity]
vector = [0.0, -9.81, 0.0]     # the droplets fall along it

[fog.coagulation]              # droplets that meet merge
# brownian = true              # by their Brownian motion (small droplets)
# turbulent = true             # in the eddies, with ε of the RANS model
# gravitational = true         # the large ones catch up with the small ones
# factor = 1.0

[fog.drift]                    # droplets leave the paths of the gas
# settling = true
# deposition = "wood"          # turbulent deposition; "settling": the fall alone; "none"
```

**Blow fog in with an inlet.** The liquid goes into the mass fractions of
the inlet, the droplet size into `fog.boundary`; the number of droplets
follows from both. The same for the gas at the start with `fog.initial`:

```toml
[fog]
nucleation = "none"            # only the fog that enters
boundary = { inlet = { median_radius = 8e-6, spread = 1.6 } }

[boundary.inlet.species]
mass_fractions = { H2O = 0.014469, "H2O(L)" = 0.005, O2 = 0.228464, N2 = 0.752067 }
```

Saturate the gas if the droplets are to keep their size: at 20 °C and one
atmosphere that is 14.5 g of vapour per kg. In drier air they evaporate.

**Which of the two matters?** A look at the droplet size tells:

| Radius | Falls | Merges |
|---|---|---|
| 0.1 µm | 2 µm/s: goes with the gas | by Brownian motion: 10¹² per m³ halve in half an hour |
| 1 µm | 0.13 mm/s | slowly: 10¹⁰ per m³ take days to halve |
| 10 µm | 1.2 cm/s: a room of 2.5 m clears in some minutes | by the fall and the eddies, once the sizes differ |
| 50 µm | 0.27 m/s: a parcel is the better model (`fog.handover_radius`) | |

**Mesh and time step.** Turbulent deposition uses the friction velocity
of the wall function: keep the first cell at y⁺ of 30 to 100 (on a mesh
that resolves the wall layer it comes out too low). Use `scheme =
"bdf1"` and a time step in which the droplets fall less than a cell;
FOG003 says when the drift was cut.

**Run and look.** `fog_deposition.csv` has the liquid and the droplets on
each wall, `fog.csv` the rates over time, `fields.vtkhdf` the cell fields
`fog_fall_speed`, `fog_merging_rate`, `fog_deposition_rate` and
`fog_deposited` (kg/m², beside the walls):

```bash
target/ci/foehn flow examples/cases/flow/fog_settling_chamber.toml --out output/fog_settling_chamber
target/ci/foehn flow examples/cases/flow/fog_settling_box.toml --out output/fog_settling_box
target/ci/foehn flow examples/cases/flow/fog_merging_box.toml --out output/fog_merging_box
target/ci/foehn flow examples/cases/flow/fog_deposition_pipe.toml --out output/fog_pipe_1
python3 tools/check/fog_coagulation.py   # tests, all runs with six sizes, the pictures, the bands
```

Gallery: [504](../gallery/fog.md#fog-drift).

<a id="fog-vapours"></a>
## 523. Let another vapour condense, or make fog in a reacting gas

**Another vapour.** Name it in `[fog]` and list it with its liquid in
`[species]` (fog track C11; physics and keys on the
[key page](../cases/flow-keys.md#fog-vapours)). n-Heptane (`NC7H16`),
n-dodecane (`NC12H26`), iso-octane (`IC8H18`), methanol (`CH3OH`) and
ammonia (`NH3`) bring their liquids along:

```toml
[species]
names = ["NC7H16", "NC7H16(L)", "AR"]
initial = { mole_fractions = { NC7H16 = 0.0146, AR = 0.9854 } }
properties = "mixture"

[fog]
vapour = "NC7H16"
liquid_density = 795.0         # at the temperature of the fog (here 165 K)
```

**A vapour the library does not know** needs its liquid in numbers. The
NIST Chemistry WebBook lists the Antoine equation in this form (bar, K)
under "Phase change data"; for propane near its boiling point:

```toml
[fog]
vapour = "C3H8"                # a species of the data or of the mechanism
liquid_density = 581.0

[fog.liquid_properties]
antoine = [3.98292, 819.296, -24.417]   # log10(p/bar) = A - B/(T + C)
temperature = 231.0            # the numbers below hold here (default 298.15)
surface_tension = 0.0156       # N/m
critical_temperature = 369.9
specific_heat = 2250.0
latent_heat = 4.26e5           # J/kg; left out: from the Antoine equation
```

The solver makes the species `C3H8(L)` of it; put it into `[species]
names`. The vapour itself must be in the species data or in the mechanism
of `[chemistry]`.

**Fog with chemistry.** Take a case that reacts, add the liquid to
`[species] names` and a `[fog]` table. Nothing else: the liquid needs no
place in the mechanism.

```toml
[species]
names = ["H2", "O2", "H2O", "H2O(L)", "N2"]
properties = "mixture"
diffusion = "lewis"            # water and heat spread alike

[chemistry]
mechanism = "hydrogen-global-1"
interaction = "edm"            # or laminar rates, "edc", "pasr"

[fog]
[[fog.nuclei]]                 # the particles of the outside air
name = "aerosol"
number = 1e10
median_radius = 5e-8
spread = 1.8
kappa = 0.6
boundary = { xmin = 0.0 }      # none in the hot exhaust
```

**Will my exhaust make fog?** Without a run: draw the straight line from
the outside air to the exhaust in a chart of vapour pressure over
temperature. Its slope is G = p c_p EI/(ε Q), with EI the kilograms of
water per kilogram of fuel, Q the heating value and ε = 0.622; about
12 Pa/K for hydrogen that keeps its heat in the gas. Where the line
crosses the saturation curve of water there is fog. `Line` in
`tools/plot/fog_vapours.py` does it with the solver's species data. Then
look at the field `fog_saturation`:

```toml
[output]
derived = ["fog-saturation"]   # fog_saturation, fog_dew_point
```

**Run and look.**

```bash
target/ci/foehn flow examples/cases/flow/fog_hydrogen_exhaust.toml --out output/fog_hydrogen_exhaust
target/ci/foehn flow examples/cases/flow/fog_heptane_nozzle.toml --out output/fog_heptane_nozzle
python3 tools/check/fog_vapours.py   # tests, both cases and their variants, the pictures, the bands
```

**A supersonic nozzle** that is supersonic up to its outlet starts best
from the one-dimensional expansion of the carrier gas, with the vapour only
in front of the throat, as `fog_heptane_nozzle.toml` does. Keep the time
step below an acoustic Courant number of 0.2 in the outlet cells
([pitfalls](../pitfalls.md#all-speed-fog-nozzles)).

Gallery: [523](../gallery/fog.md#fog-vapours).

<a id="fog-towers"></a>
## C12NUM. Predict the visible plume of a cooling tower or stack

**1. The air of the day.** Take the temperature, the humidity and the wind
over the height, from a balloon sounding or a weather model, as real
temperatures (not potential ones). Put them into `[tables]` and use them on
the inlet and as start values. `cooling_tower.py NAME --profiles` prints the
tables, the turbulence of the wind and the reduced pressure for the outlet
from the soundings at its head; add your own there.

```bash
python3 examples/meshes/cooling_tower.py luenen --profiles
python3 examples/meshes/cooling_tower.py luenen examples/meshes/cooling_tower_luenen.su2
```

```toml
[energy]
initial = "temperature(z)"
density = "variable"
pressure_work = "hydrostatic"      # rising air cools by g/c_p

[turbulence]
model = "k-omega-sst"
max_viscosity_ratio = 1e8          # the default 1e5 is far too low for the wind

[boundary.outlet]
type = "static-pressure-outlet"
pressure = "pressure(z)"           # g ∫ (ρ_ref - ρ) dz of the undisturbed air
```

**2. What leaves the tower.** Saturated air at the measured temperature, the
liquid that comes with it, and the size of its droplets:

```toml
[boundary.tower_exit.species]
mass_fractions = { H2O = 0.02005, "H2O(L)" = 0.0017, O2 = 0.22647 }
[fog.boundary]
tower_exit = { median_radius = 2e-6, spread = 1.3 }
```

The particles of the outside air go into `[[fog.nuclei]]`; without droplets
from the tower the fog forms on them.

**3. Run and look.** Start with a small step and let it grow
(`time.adaptive`). The run is long enough when `liquid_kg` in `fog.csv`
stays level.

```bash
target/ci/foehn flow examples/cases/flow/fog_tower_luenen.toml --out output/tower_luenen
python3 -m tools.plot.fog_towers output/pictures output/tower_luenen
python3 tools/check/fog_towers.py     # both towers, the variants, the pictures
```

If the report says TURB008, the eddy viscosity sits on its cap: the plume
mixes too little and rises too steeply
([pitfalls](../pitfalls.md#plumes-in-the-atmosphere)).

Gallery: [C12NUM](../gallery/fog.md#fog-towers).
