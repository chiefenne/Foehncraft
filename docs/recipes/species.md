# Species and reacting flows

Part of the [Recipes](../recipes.md): mixtures of ideal gases carried by the flow (steam furnace stage SF1) and their chemistry (SF2). The keys are on the [key page](../cases/flow-keys.md#species) (`species.*`, `boundary.<name>.species`).

| # | Recipe |
|---|---|
| 278 | [Carry the species of a gas mixture with the flow](#species-transport) |
| 289 | [Run a mechanism in a constant-pressure reactor and find the equilibrium](#gas-chemistry) |
| 298 | [Let the species react in the cells of a laminar flow](#reacting-flow-cells) |
| hydrogen-flames-h0 | [Burn hydrogen or ammonia with mixture-averaged diffusion](#hydrogen-flames-h0) |
| balanced-splitting | [Make a laminar flame independent of the time step](#balanced-splitting) |
| hydrogen-cellular-flame-h1 | [Let a lean hydrogen flame grow cells](#hydrogen-cellular-flame-h1) |
| hydrogen-flamelet-tables-h2 | [Build a hydrogen flamelet table and run a flame with it](#hydrogen-flamelet-tables-h2) |
| hydrogen-nitric-oxide-h4 | [NOx from a hydrogen burner with a flamelet table](#hydrogen-nitric-oxide-h4) |
| hydrogen-lean-premixed-h5 | [Run a turbulent lean hydrogen flame with a stretched table and the leading-point flame speed](#hydrogen-lean-premixed-h5) |
| hydrogen-flashback-h7 | [Check a premixer for flashback](#hydrogen-flashback-h7) |
| hydrogen-supersonic-h6 | [Run a supersonic hydrogen reacting flow](#hydrogen-supersonic-h6) |
| hydrogen-swirl-burner-h5 | [Run a swirl burner as an axisymmetric wedge](#hydrogen-swirl-burner-h5) |
| flamelet-heat-loss-f1 | [Cool a tabulated flame at its walls, and burn ammonia with hydrogen](#flamelet-heat-loss-f1) |
| 351 | [Model a turbulent flame with the eddy dissipation concept or model](#turbulent-flames) |
| 406d | [Write a solid fuel as a gas and the gas at the surface of a bed](#fuel-surrogate) |
| 406e | [Compare global mechanisms with a detailed one over furnace conditions](#fuel-gas-mechanisms) |
| 406g | [Burn the gas of a solid fuel in a staged furnace](#furnace-reacting) |
| 406k | [Follow one solid fuel particle as it dries, releases its volatiles and burns its char](#fuel-particle) |
| 406o | [Hold a fluidized bed at its preset temperature and couple it to the freeboard](#bed-reduced) |
| 406u | [Use our CO burnout fit, or fit a global mechanism to a detailed one](#fuel-gas-refit) |
| 540 | [Give a species mixture a real-gas equation of state](#real-gas-mixture) |
| 538 | [Burn fuel in a duct with a supersonic nozzle: an afterburner, a ramjet, a burner with a choked exit](#reacting-afterburner) |

---

<a id="species-transport"></a>
## 278. Carry the species of a gas mixture with the flow

**Name the species.** The names are those of GRI-Mech 3.0 (53 species:
`H2`, `O2`, `H2O`, `CH4`, `CO`, `CO2`, `N2`, `AR`, `C2H6`, `C3H8`, `NO`,
`NO2`, …). The last one is the closure species, `1 − Σ` of the others;
take the one that dominates everywhere (N₂ in air).

```toml
[species]
names = ["CH4", "O2", "N2"]
initial = { mole_fractions = { O2 = 0.21, N2 = 0.79 } }
diffusion = "schmidt"     # rho D_i = mu/Sc_i; or "lewis": lambda/(c_p Le_i)
schmidt = 0.7             # or per species: { CH4 = 0.71, O2 = 0.76 }
turbulent_schmidt = 0.7   # with a turbulence model
properties = "mixture"    # c_p, lambda, mu of the mixture; "fluid": the fluid's
```

**Give every inlet its composition.** Mole fractions (numbers) or mass
fractions (numbers or expressions of x, y, z, t). A species left out is
zero; the closure species may be left out and takes the rest. An inlet
without a composition is an error (SPE001); walls and symmetry planes have
no species flux, outlets a zero gradient.

```toml
[boundary.fuel.species]
mole_fractions = { CH4 = 1.0 }
[boundary.air.species]
mass_fractions = { O2 = 0.233 }      # N2 takes 0.767
```

**Let the density follow the mixture.** With `[energy] density =
"variable"` the density is p₀ M/(R T) with the mixture's molar mass. The
fluid must be an ideal gas with its molar mass; its other properties are
only the start values when `properties = "mixture"`:

```toml
[materials.gas]
kind = "gas"
molar_mass = 0.0289647
density = { form = "ideal-gas" }
specific_heat = 1005.0
conductivity = 0.0263
viscosity = 1.85e-5
[fluid]
material = "gas"
[energy]
initial = 300.0
density = "variable"
```

Without `[energy]` set `properties = "fluid"`: an isothermal mixture with
the fluid's constant density and viscosity (a dilute tracer, or the
verification of the transport).

**Read the result.** The fields are `Y_<species>` for the transported
species (the closure species is 1 − Σ of them). The log gives the range of
every species and the closure of each element:

```
species CH4    Y in [-5.889788e-7, 1.000003e0]
element C  inflow 2.130009e-7 kg/s, imbalance 1.365e-15 kg/s (6.41e-9 of the inflow)
```

and `result.json` holds the accounts `species <name>` and `element <E>`
in `balance.last.ledger`, with the convected and the diffused mass per
boundary. An element that does not close to about the solver tolerance is
a sign of an unconverged run.

**Check the transport.** `[species] exact = { CH4 = "<expression>" }` gives
the error of a transported species as for a passive scalar, and
`[verification] scalar_max_error` makes it a check of the run:

    target/release/foehn flow examples/cases/flow/species_binary_diffusion.toml
    target/release/foehn flow examples/cases/flow/species_coaxial_jet.toml
    python3 -m tools.plot.species_fields output/img output/species_coaxial_jet output/species_binary_diffusion

Mixing only, no reactions yet (SF2, SF3); every species has a Schmidt or a
Lewis number (no mixture-averaged diffusion yet, SF2h); one fluid region.
[Gallery 278](../gallery/species.md#species-transport).

---

<a id="gas-chemistry"></a>
## 289. Run a mechanism in a constant-pressure reactor and find the equilibrium

**Write the reactor.** A reactor case file has one table `[reactor]`: the
mechanism, the pressure, the start temperature, the time and the mixture
(the keys are on the [chemistry case page](../cases/chemistry.md#reactor-case-file-keys)):

```toml
[reactor]
mechanism = "gri30"          # or "jones-lindstedt-4", "westbrook-dryer-2", "my_mech.yaml"
pressure = 101325.0          # Pa
temperature = 1400.0         # K
end_time = 0.1               # s
equivalence_ratio = 1.0      # or mole_fractions = { CH4 = 0.095, O2 = 0.19, N2 = 0.715 }
fuel = { CH4 = 1.0 }
oxidiser = { O2 = 0.21, N2 = 0.79 }
samples = 600
spacing = "log"              # output times evenly in log t
```

**Run it.** The trace (time, temperature, the mole fraction of every
species) goes to `output/<case>/reactor.csv`; the log gives the ignition
delay (the time of the largest dT/dt), the end state against the
equilibrium at the start enthalpy, the element drift and the steps:

    target/release/foehn chemistry reactor examples/cases/chemistry/reactor_methane_air_gri30.toml

```
reactor: gri30 (53 species, 325 reactions), p = 101325 Pa, T₀ = 1400 K, 0.1 s
  ignition delay 3.427905e-3 s
  T end 2697.701 K, equilibrium 2697.701 K, difference 4.105e-5 K
  largest |x_end − x_eq| 4.338e-9, element drift 2.229e-13
  2811 steps, 0 rejected, 0.379 s
```

**Make it a check.** `[reactor.check]` gives bands (`temperature_difference`,
`mole_fraction_difference`, `equilibrium_temperature`, `ignition_delay`,
`element_drift`); a band not met is reported and the exit code is 2, as for
a flow case with `[verification]`.

**Find the equilibrium.** The same file, at its enthalpy (the adiabatic
flame state) or with `--constant-temperature` at its temperature:

    target/release/foehn chemistry equilibrium examples/cases/chemistry/reactor_methane_air_gri30.toml

From an agent or a script the two are the tools `chemistry.reactor` and
`chemistry.equilibrium` ([tools.md](../tools.md)), with the `[reactor]`
table inline or a case file:

    target/release/foehn call chemistry.equilibrium --input examples/cases/tools/equilibrium_methane_air.json

**Bring your own mechanism.** A YAML mechanism file of the Cantera format
(D103) is read directly: `units`, the species of the first phase, NASA-7
thermo and Lennard-Jones transport records, elementary, three-body and
fall-off (Lindemann, Troe) reactions with efficiencies and `orders`. A
species the file does not define is taken from the built-in GRI-Mech 3.0
data, so a global mechanism needs only its reactions. PLOG, Chebyshev and
SRI rates and specific colliders are refused (CHM001), as is a reaction
that does not conserve its elements. If the integrator stops (CHM002),
raise `[reactor.integrator] max_steps` or loosen `rtol`.

**Mind the global mechanisms.** They are calibrated for flame speed and
heat release. Jones & Lindstedt ignites at once and Westbrook & Dryer
ends 277 K above its own equilibrium (its reverse CO step is not the
equilibrium constant): do not use them for ignition or for burnt-gas
temperatures. The images of the gallery:

    python3 -m tools.plot.reactor_traces output/img

[Gallery 289](../gallery/species.md#gas-chemistry).

<a id="reacting-flow-cells"></a>
## 298. Let the species react in the cells of a laminar flow

**Start from a species case.** A reacting flow is a transient laminar
species case ([recipe 278](#species-transport)) with the energy equation
on the variable density, whose `[species]` are exactly the species of a
mechanism, plus one table:

```toml
[energy]
density = "variable"

[species]
names = ["CH4", "O2", "CO", "CO2", "H2O", "H2", "AR", "N2"]   # the species of jones-lindstedt-4
diffusion = "lewis"
lewis = 1.0

[chemistry]
mechanism = "jones-lindstedt-4"    # or "gri30", "westbrook-dryer-2", "my_mech.yaml"
min_temperature = 400.0            # colder cells do not react

[chemistry.flame_speed]            # optional: the burning velocity of a premixed flame
fuel = "CH4"
inlet = "xmin"
range = [0.38, 0.48]               # optional check, m/s
```

For GRI-Mech 3.0 list all 53 species (copy `names` from
`flame_methane_air_gri30.toml`, N₂ last as the closure). Ignite the
mixture with the start fields: a hot zone of burnt gas, as in the cases,
where an expression sets `[energy] initial` and the mass fractions.

**Run it.**

    target/release/foehn flow examples/cases/flow/flame_methane_air_jl4.toml

The log ends with the reacting-flow summary, and the flame speed is a
verification line when `range` is given:

```
chemistry jones-lindstedt-4: flame speed 0.42969 m/s (fuel consumption, mean over 1.0000e-3 … 2.0000e-3 s), heat release 1.2833e-2 W
```

`output/<case>/chemistry.csv` has per time step the heat release, the
net production of every species (kg/s) and the steps of the stiff
integrator; the ledger has a `reaction` row in each species account.

**Choose the step and the cells.** Transport and chemistry are split at
each time step, to first order: the flame speed changes by several per
cent between 10 and 5 µs. Resolve the flame with at least 10 cells over
its thermal thickness (about 0.5 mm for methane and air at 1 atm, so
50 µm). For a detailed mechanism give the species their own Lewis
numbers; Lewis 1 for all slowed a methane flame by about 12 %.

**On a GPU.** `[run] backend = "cuda"` (a build with the `cuda` feature)
integrates the cells on the GPU with the same kernel body; check a GPU
with

    python3 gpu/ptx-kernels/build.py
    cargo run --release -p foehncraft-cuda --features cuda --example chemistry_gpu

which integrates 4096 cells of methane and air on the CPU threads and on
the GPU and fails if a single bit differs. Without a GPU of your own,
`tools/notebooks/sf2_chemistry_colab.ipynb` runs the same check on a free
Colab T4 (`python3 -m tools.bench.chemistry_cloud` on any GPU machine).

**If it stops.** CHM002: a cell did not reach the end of the time step;
raise `[chemistry.integrator] max_steps`, loosen `rtol` or shorten the
time step. CHM003: steady laminar runs and sprays are not supported
with chemistry, and a turbulence model needs an `interaction`
([recipe 351](#turbulent-flames)). The images of the gallery:

    target/release/foehn flow examples/cases/flow/flame_methane_air_gri30.toml --out output/gri
    target/release/foehn flow examples/cases/flow/flame_methane_air_jl4.toml --out output/jl4
    python3 -m tools.plot.flame_profiles output/img output/gri output/jl4

[Gallery 298](../gallery/species.md#reacting-flow-cells).

<a id="hydrogen-flames-h0"></a>
## hydrogen-flames-h0. Burn hydrogen or ammonia with mixture-averaged diffusion

**Take a hydrogen mechanism.** `konnov-h2` has the 11 species of
hydrogen and oxygen with N₂ and Ar; `konnov-nh3` has 35 species for
ammonia and its blends with hydrogen (both from the Lund NH₃ model,
CC BY 4.0). `[species] names` must be the mechanism's species, N₂ last
as the closure:

```toml
[species]
names = ["H2", "H", "O", "O2", "OH", "H2O", "HO2", "H2O2", "O3", "AR", "N2"]
diffusion = "mixture-averaged"   # each species its own rho D_km from kinetic theory
soret = true                     # thermal diffusion of H and H2 (optional)

[chemistry]
mechanism = "konnov-h2"          # or "konnov-nh3" for ammonia and NH3/H2 blends
min_temperature = 350.0
```

Mixture-averaged diffusion needs `[energy]` (the temperature of the
coefficients); `schmidt` and `lewis` keys are not used with it. Hydrogen
needs it: H₂ diffuses three times faster than heat and the H atom five
times, which constant Lewis numbers of a methane flame do not give.

**Run the flame.**

    target/release/foehn flow examples/cases/flow/flame_hydrogen_air_konnov.toml

```
chemistry konnov-h2: flame speed 2.09291 m/s (fuel consumption, mean over 5.0000e-4 … 1.0000e-3 s), heat release 2.1048e-3 W
```

Resolve the flame with 15 or more cells over its thermal thickness (0.3 mm
for stoichiometric hydrogen and air, so 20 µm cells) and keep the time
step near a CFL of 1 in the burnt gas (1 µs at 13 m/s); halving the step
raises the speed by 0.2 %. A lean flame needs a smaller step for the same
accuracy: the chemistry is split from the transport to first order in the
step, and at φ = 0.5 the speed rises from 0.429 to 0.452 and 0.464 m/s with
10, 5 and 2.5 µs. Keep the step below about a hundredth of the flame time
l_F/S_L and quote the step with the speed, or take
`[chemistry] splitting = "balanced"`, which removes the step from a steady
flame ([recipe balanced-splitting](#balanced-splitting)). The reported speed is the consumption speed:
it divides by the fuel that burns, the fresh fuel less what leaves
through the outlet, so a flame that leaves fuel in its burnt gas (rich, or
hydrogen near stoichiometry) is read right.

**Ignite ammonia in a reactor.**

    target/release/foehn chemistry reactor examples/cases/chemistry/reactor_ammonia_hydrogen_air_konnov.toml

13 of its reactions are pressure-dependent (PLOG); any YAML mechanism
with `type: pressure-dependent-Arrhenius` is now read as well. Chebyshev
rates and specific colliders are still refused (CHM001).

**If it stops.** SPE errors: `mixture-averaged` without `[energy]`, with
an evaporating spray (not yet), or with a species that has no
Lennard-Jones data; `soret = true` without `mixture-averaged`. The images
of the gallery:

    target/release/foehn flow examples/cases/flow/flame_hydrogen_air_konnov.toml --out output/h2
    target/release/foehn flow examples/cases/flow/flame_hydrogen_air_lean_konnov.toml --out output/h2lean
    python3 -m tools.plot.hydrogen_flames docs/figures/gallery output/h2/flame_hydrogen_air_konnov output/h2lean/flame_hydrogen_air_lean_konnov

---

<a id="balanced-splitting"></a>
## balanced-splitting. Make a laminar flame independent of the time step

**Switch it on.** In a laminar flame the chemistry of each cell is
integrated over the time step and handed to the flow as a source. By
default (`splitting = "lie"`) the reactor runs alone, which is first
order in the step: a lean hydrogen flame burns 9 % slow with 20 µs steps.
With balanced splitting the reactor also carries the rate at which the
transport changes the cell, and a steady flame balances transport and
reaction exactly, whatever the step:

```toml
[chemistry]
mechanism = "konnov-h2"
min_temperature = 350.0
splitting = "balanced"     # default "lie"
# passes = 2               # reactor passes of a step, 1 to 3
```

**Run the flame.**

    target/release/foehn flow examples/cases/flow/flame_hydrogen_air_phi04_konnov.toml

```
chemistry konnov-h2: flame speed 0.20433 m/s (fuel consumption, mean over 2.5000e-2 … 5.0000e-2 s), heat release 2.9651e-3 W
```

(20 µs steps). The same flame gives 0.2044 and 0.2043 m/s with 40 and
10 µs steps; `--set chemistry.splitting="lie"` gives 0.169, 0.187 and 0.196 m/s
with 40, 20 and 10 µs, 0.205 m/s extrapolated to a zero step. So choose
the step for the transport (a CFL near 1 in the burnt gas, a fraction of
the flame time l_F/S_L for a front that moves) and no longer for the
coupling: balanced splitting with 40 µs is within 0.5 % of that
zero-step speed, Lie with 10 µs is still 4.5 % slow.

**What to know.** Each step runs the reactors twice (`passes = 2`). The
first pass carries the transport of the step before,
c = (z^n − z^{n−1})/Δt − S, the change of the cell over that step less
its reaction source. That alone is exact only where the transport of a
cell stays the same from step to step, a front that stands still in the
mesh. So before the second outer iteration the reactors start again from
the states at the start of the step, now with the transport of the step
itself. A front that moves across the cells at 0.15 m/s then burns
within 0.7 % of the one that stands (Lie splitting: 1 %; a quarter of
the step: 0.04 %); with `passes = 1` and 40 µs steps it burns 3.7 %
slow where it recedes and 4.2 % fast where it advances. The second pass
costs the chemistry of a step once more, about a fifth of the run time
of the cellular flame, and a step takes at least two outer iterations.

The forced reactor starts from the mass fractions as the flow holds
them (the reactor alone starts from Y ≥ 0): a species that a step
overdrew is repaid by the reactions of the next. A cell whose forced
reactor does not reach the end of the step, or ends with a mass fraction
below −10⁻⁶ and below its start, takes the reactor alone in that pass;
the transport then took more of a radical than the cell holds and
makes. The run counts these cell steps
(`chemistry.reactor_fallbacks` in `flow.json`: how many, of how many;
the first ten steps of a run, its start-up, are left out), says so in a
note at its end and warns (CHM002) only above 10⁻⁴ of the cell steps; a
smaller time step removes them. The first step of a new run has no step
before it and takes the reactor alone in its first pass; the first step
after a restart takes c = −R(z^n) there, the transport that balances the
reactions of the restart state (a restarted run is not bitwise the run
without the restart; the planar flame stays within 0.1 % of it).
CPU threads only, laminar flames only (`interaction = "laminar"`), the
low-Mach density only (`density = "variable"`): CHM003 otherwise.

**Check it.**

    python3 tools/check/chemistry_splitting.py           # about 12 minutes after the build
    python3 tools/check/chemistry_splitting.py --full    # the step study and the picture of the gallery

---

<a id="hydrogen-cellular-flame-h1"></a>
## hydrogen-cellular-flame-h1. Let a lean hydrogen flame grow cells

**Seed the front.** A planar flame on a 2D mesh stays planar until
something disturbs it; give the start front a few waves in the expressions
of the start fields (fixed phases: every run the same). With
`[constants]` for the front position `xf`, the amplitude `a`, the width
`width` and the blend `d`:

```toml
[energy]
initial = "298 + 1102*0.5*(1 + tanh((x - xf - a*(0.6*sin(2*pi*(3*y/width + 0.07)) + 0.3*sin(2*pi*(5*y/width + 0.33)) + 0.2*sin(2*pi*(8*y/width + 0.64))))/d))"
```

and the same front in the `mass_fractions` of H₂, O₂ and H₂O
(`flame_hydrogen_cellular_konnov.toml`). `w` is a reserved name of the
expressions; call the width something else.

**Take its planar flame along.** Run the planar flame with the same
cells, time step and solver settings (`flame_hydrogen_air_phi04_konnov.toml`,
two minutes): the ratio of the two speeds is the gain of the instability,
and most errors of the numerics cancel in it.

**Make the sides periodic.** The channel is then one period of an endless
row of cells, and no wall or mirror plane holds the front:

```toml
[boundary.ymin]
type = "periodic"
partner = "ymax"

[boundary.ymax]
type = "periodic"
```

Between slip walls (mirror planes) the longest wave they allow, twice the
width, tilted the front across the channel after some 20 ms. A periodic
pair runs with the variable density, species and chemistry when nothing
drives it (no `mass_flow` or `pressure_gradient` on the pair; ENE006 otherwise).

**Run it.**

    target/release/foehn flow examples/cases/flow/flame_hydrogen_cellular_konnov.toml --set run.restart_every=100 --set run.threads=3

About two and a half hours on three cloud cores; `--restart latest`
continues an interrupted run (its `chemistry.csv` goes on; the flame speed
in its `flow.json` averages over the continued part only, as
`flame_speed_window` says, so take the speed of the whole run from
`chemistry.csv`, as the plot does). `fields_every = 100` writes the fields
for the pictures; the fourth argument picks the step of the field picture
(default the last written):

    python3 -m tools.plot.hydrogen_cellular docs/figures/gallery output/flame_hydrogen_cellular_konnov 0.2043 900

**Choose the numbers.** Cells: 6 or more over the thermal thickness of the
planar flame (0.1 mm for 0.67 mm here; the published direct simulations
use 10). Coupling: `[chemistry] splitting = "balanced"` with its two
reactor passes, so the time step is chosen for the flow and not for the
chemistry, also where bulges advance and troughs recede across the mesh
([recipe balanced-splitting](#balanced-splitting)). Time step: 20 µs here;
with 40 µs about 15 cells of every step overdrew a radical once the cells
were large (troughs that recede fast, pockets of fresh gas that pinch off)
and took the reactor alone, 8·10⁻⁴ of the cell steps, and the run warned
(CHM002); with 20 µs none did. The two steps burn within 0.3 % over 2 to
4 ms and 0.4 % over 12 to 26 ms; later the 40 µs run splits its large
cell at 34 ms and its mean over 12 to 40 ms ends 7 % lower, so compare
step sizes before the first split, not over a window with splits. Inflow: near the speed of the
cellular front (0.5 m/s here, 2.4 times the planar speed), or the front
runs into the inlet or out of the channel. Outer iterations: 8 per step
close the mass of each step to below 7·10⁻⁷ (5.4·10⁻⁶ in the first step
from the start fields: `[balance] tolerance_step = 1.5e-5`); 6 leave 10⁻⁵
and the run fails its mass check at the end. Length: 2000 steps, 40 ms,
about 12 flame times (thermal thickness over planar speed, 3.3 ms). The
speed swings between 2.3 and 3.1 times the planar one as cells split and
merge: average it over the second half or more (`average_from = 0.5` in
`[chemistry.flame_speed]`) and compare the two halves of that window (5 %
apart here) before you trust a gain to the per cent; the published runs
average over 50 flame times and more. Limiter: `[solver.scalar] limiter =
"mlp"` with `limiter_epsilon = 0`, the strictly bounded form; with the
default ε of 1 % of a field's range the reconstruction passes the tail of
water in the cold gas ahead of the front (range 0.1, so ε = 10⁻³), and
water dipped to −1.4·10⁻⁵ by 40 ms. Strictly bounded it stays at zero, at
the same cost and burning speed.

---

<a id="hydrogen-flamelet-tables-h2"></a>
## hydrogen-flamelet-tables-h2. Build a hydrogen flamelet table and run a flame with it

**Solve one flamelet first.** `foehn chemistry flamelet` solves a
one-dimensional flame from a `[flamelet]` file: `kind = "free"` (freely
propagating premixed), `"counterflow-premixed"` at a `strain_rate` or
`"counterflow-diffusion"` (fuel against oxidiser at a `strain_rate`). Diffusion is
mixture-averaged, with the thermal diffusion of H and H₂ (`soret = true`),
or `transport = "unity-lewis"`:

    target/release/foehn chemistry flamelet examples/cases/chemistry/flamelet_hydrogen_air_konnov.toml

It prints the speed, the peak temperature and the element drift and
writes the profile to `output/<case name>/flamelet.csv` (`--csv` another file); `[flamelet.check]` turns them into a pass or fail
(here 2.098 m/s within [2.00, 2.22], measured 2.11 ± 0.11 m/s).

**Build the table.** `foehn chemistry table` takes a `[table]` file and
writes `table.json` (the header: axes, names, the flamelets' numbers) and
`table.bin` (the values) to `output/<case name>/` (`--output` another header file):

```toml
[table]
mechanism = "konnov-h2"
kind = "premixed"                    # or "diffusion"
fuel = { H2 = 1.0 }
oxidiser = { O2 = 0.21, N2 = 0.79 }
progress_variable = { H2O = 1.0 }    # C = Y_H2O
equivalence_ratios = [0.4, 0.5, 0.6, 0.8, 1.0, 1.4, 2.0, 3.0]
# karlovitz = [0.3, 1.0, 3.0]        # a stretch axis (premixed)
mixture_fraction_segregation = [0.0, 0.01, 0.03, 0.1, 0.3, 1.0]
progress_segregation = [0.0, 0.1, 0.4, 1.0]

[table.check]
fgm_flame_speed = 0.03               # a flame of C alone, relative
```

A premixed table runs a freely propagating flamelet at every equivalence
ratio. A diffusion table (`kind = "diffusion"`, `strain_rates = [...]`)
runs counterflow flamelets from the first strain rate upwards, each started
from the last one scaled by the similarity of counterflow flames, and
bisects between the last burning and the first extinguished strain rate to
the extinction strain. The segregation axes (variance over its largest
value) give beta-PDF integrals for turbulent flows; leave them out for a
laminar table.

    target/release/foehn chemistry table examples/cases/chemistry/table_hydrogen_premixed_konnov.toml
    target/release/foehn chemistry table examples/cases/chemistry/table_hydrogen_nitrogen_konnov.toml

**Choose the Lewis number.** Premixed laminar flames: mixture-averaged
with Soret, so the table carries the preferential diffusion of lean
hydrogen. Turbulent diffusion flames: `transport = "unity-lewis"`, since
the flow mixes Z and the species alike. Mixture-averaged flamelets of the
DLR H3 fuel burn up to 420 K hotter than unity-Lewis ones; read in a flow
that mixes Z with unity Lewis number, they carried 60 % more heat out of
the jet than its fuel releases.

**Read it in a flow.** Two transported scalars and one key:

```toml
[scalars.mixture_fraction]
initial = 0.0116026
bounds = [0.0, 1.0]
[scalars.progress]
initial = "0.10366*0.5*(1 + tanh((x - 0.004)/0.0003))"
bounds = [0.0, 0.2]

[chemistry]
mechanism = "konnov-h2"              # the table's mechanism
interaction = "table"
table = "../../../output/table_hydrogen_premixed_konnov/table.json"
# mixture_fraction = "mixture_fraction"   # the scalars' names (defaults)
# progress = "progress"
relaxation = 0.2                     # steady runs: temperature and species
```

The diffusivities of Z (λ/c_p) and C (ρD_C) come from the table, the
`diffusivity` of the scalars is not used. Give every inlet a value of Z
and C (`[boundary.<name>.scalar.<name>]`). The species of the case are the
table's; the temperature is the table's, held in the energy rows, and the
first-law ledger books what holding it adds ("held cells"; a few per mille
on a good case). Start fields above the burnt bound of a cell's Z are put
on its burnt flamelet: `initial = 1.0` for the progress starts a diffusion
flame burning everywhere. With a turbulence model the segregations follow
from the algebraic balance of the variances (C_d = 2, the turbulent
Prandtl numbers of the scalars).

    target/release/foehn flow examples/cases/flow/flame_hydrogen_air_phi04_table.toml --out output/flame_table
    target/release/foehn flow examples/cases/flow/jet_flame_hydrogen_table.toml --out output/jet_table

**If the steady run diverges.** Lower `[chemistry] relaxation` (0.2 for the
jet) and `[solver.momentum] relaxation` (0.5). A closed outer boundary
(slip wall) far out converges better than an open one. Judge the run by
the axis temperature between two field writes and the heat ledger, not by
the residual of C alone, which stays near 10⁻² where cells at the edge of
the flame flip between iterations.

**Check it.** `python3 tools/check/hydrogen_tables.py` builds the tables,
runs both flames and judges the numbers (`--full` adds the stretched
table); the pictures:

    python3 -m tools.plot.hydrogen_tables docs/figures/gallery target/hydrogen-tables-check

[Gallery hydrogen-flamelet-tables-h2](../gallery/species.md#hydrogen-flamelet-tables-h2).

---

<a id="hydrogen-turbulent-jets-h3"></a>
## hydrogen-turbulent-jets-h3. Run a turbulent hydrogen jet flame with finite-rate chemistry

Use finite-rate chemistry with a turbulence–chemistry interaction where a
flamelet table does not hold: ignition and lift-off, slow chemistry (NO,
stage H4), mixtures a table does not span. Every species is transported
and every cell above `min_temperature` runs a reactor.

**Choose the closure.**

```toml
[chemistry]
mechanism = "konnov-h2"
interaction = "pasr"        # or "edc"
min_temperature = 600.0     # no reactor below (hydrogen-air does not ignite within the residence times)
relaxation = 0.2            # the reaction rates move a fifth of the way per iteration
update_every = 1            # renew the rates every iteration
[chemistry.integrator]
rtol = 1e-4                 # 1e-6 takes about five times the reactor steps
atol = 1e-10
[chemistry.pasr]
c_mix = 0.1                 # tau_mix = C_mix k/eps; default 0.5, which lets the DLR H3 jet go out (gallery)
# residence = "mixing"      # tau* = tau_mix (Li, Cuoci & Parente 2018); default "shorter" = min(tau_c, tau_mix)
# species = ["H2", "O2"]    # the species of the chemical time; default: all above 1e-3
```

For the eddy dissipation concept with constants of each cell:

```toml
[chemistry]
interaction = "edc"
[chemistry.edc]
constants = "local"         # C_tau and C_gamma from Da and Re_t of each cell (Parente et al. 2016)
```

The fields `chemical_time`, `mixing_time`, `residence_time` and
`reacting_fraction` (PaSR) show where the chemistry or the mixing sets
the rate.

**Run the DLR H3 jet.**

    target/release/foehn flow examples/cases/flow/jet_flame_hydrogen_pasr.toml --out output/jet_flame_hydrogen_pasr
    target/release/foehn flow examples/cases/flow/jet_flame_hydrogen_edc.toml --out output/jet_flame_hydrogen_edc
    target/release/foehn flow examples/cases/flow/jet_flame_hydrogen_edc.toml --out output/jet_flame_hydrogen_edc_local --set 'chemistry.edc.constants="local"' --set chemistry.relaxation=0.1

Each runs 3000 iterations, about an hour on two threads of a 4-core
cloud machine (the table jet of stage H2: 5 minutes). Each writes the axis and three radial lines
(`line_axis.csv`, `line_x10D.csv`, …) and its first law in the log
(`balance` lines and the final energy check).

**Run the lifted flame.**

    target/release/foehn flow examples/cases/flow/lifted_flame_hydrogen_cabra_pasr.toml --out output/lifted_flame_hydrogen_cabra_pasr

The lift-off height: the first axial position where the OH mass fraction
reaches 2·10⁻⁴ (the measured flame lifts about 10 jet diameters).

**Steady jets in slow coflows.** Two settings decide whether such a run
converges:

```toml
# k spans many decades between the shear layer and a slow coflow: solve it tightly
[solver.turbulence]
tolerance = 1e-6
max_iter = 200

# start from a spreading jet, not from the potential flow of the inlets
[initial]
velocity = ["0.2 + 34.8*exp(-(y/(0.004 + 0.09*x))^2)/(1 + 12*x)", 0.0, 0.0]
k = "6e-6 + 20*exp(-((y - 0.004)/(0.002 + 0.08*x))^2)/(1 + 30*x)"
epsilon = "4.8e-7 + 1e5*exp(-1.5*((y - 0.004)/(0.002 + 0.08*x))^2)/(1 + 30*x)^3"
```

Run `foehn flow`, not `foehn run`; a steady variable-density run cannot
restart, so give it its iterations in one go and look at it after 2000.

**Check it.**

    python3 tools/check/hydrogen_jets.py

It builds foehn, runs the tests of the closures, the cold jet into hot
air, the diffusion table and the five jet runs, judges each (burns its
fuel, axis below the equilibrium bound, hydrogen atoms, lift-off between
5 and 15 D) and draws the two pictures; about 4 hours on 4 cloud cores,
one PASS or FAIL line per step, ending in `ALL 13 STEPS PASSED`.

See the [gallery hydrogen-turbulent-jets-h3](../gallery/species.md#hydrogen-turbulent-jets-h3)
and [pitfalls](../pitfalls.md#jet-flames-coflow).

---

<a id="hydrogen-nitric-oxide-h4"></a>
## hydrogen-nitric-oxide-h4. NOx from a hydrogen burner with a flamelet table

**Build the table with nitrogen chemistry.** NO needs a mechanism that
carries the nitrogen routes: `konnov-nh3` (the Lund hydrogen–ammonia
mechanism, 35 species) has the thermal, N₂O and NNH routes; `konnov-h2`
has none. Name the slow species in the table:

```toml
[table]
mechanism = "konnov-nh3"
kind = "diffusion"
transport = "unity-lewis"
transported_species = ["NO"]    # adds production_NO and destruction_NO
# fuel, oxidiser, strain_rates, segregations: as in stage H2
```

    target/release/foehn chemistry table examples/cases/chemistry/table_hydrogen_nitrogen_nox_konnov.toml

Each flamelet point gets the production (the reactions that make NO) and
the destruction (those that use it) at its own state, in kg/m³/s,
integrated over the PDFs like the source of C.

**Carry NO in the flow.** A scalar for the mass fraction of NO, zero at
every inlet, and one key:

```toml
[scalars.nitric_oxide]
initial = 0.0
bounds = [0.0, 1.0]
turbulent_prandtl = 0.85

[chemistry]
mechanism = "konnov-nh3"
interaction = "table"
table = "../../../output/table_hydrogen_nitrogen_nox_konnov/table.json"
transported = { NO = "nitric_oxide" }

[boundary.xmin.scalar.nitric_oxide]
value = 0.0
```

The scalar's diffusivity is that of Z from the table; its `diffusivity`
is not used. The result has both: `nitric_oxide` is the carried NO,
`Y_NO` the NO read from the table at each cell.

    target/release/foehn flow examples/cases/flow/jet_flame_hydrogen_nox_table.toml --out output/jet_flame_hydrogen_nox_table

**Read the result.** Give NO in ppm by volume (Y_NO W/W_NO, with the
mixture's molar mass W; the closure species N₂ is not written, it is
1 − Σ Y) or as an emission index, the NO over the fuel through the outlet
(g NO per kg H₂); the image and the index:

    python3 -m tools.plot.hydrogen_nox output/img output

Expect the carried NO below the table's where the gas has only just burnt
and above it where hot gas lingers (the tip of a jet flame, a recirculation
zone): NO keeps growing as long as the gas stays hot. Judge the run by the
emission index between two field writes (`output.fields_at`), not by the
scalar's residual, which stalls with that of C where cells at the edge of
the flame flip between iterations; in the DLR H3 jet the index still moves
by 4 % between iterations 2500 and 3000.

**Not yet.** Fuel NO of ammonia (needs a non-adiabatic table), the routes
told apart, NO after a converged flow (D118); measured NO of the DLR
flames is not compared (their terms of use are not stated).

**Check it.** `python3 tools/check/hydrogen_nox.py` builds both tables,
runs the jet with konnov-h2 and with NO and judges the numbers.

[Gallery hydrogen-nitric-oxide-h4](../gallery/species.md#hydrogen-nitric-oxide-h4).

---

<a id="hydrogen-lean-premixed-h5"></a>
## hydrogen-lean-premixed-h5. Run a turbulent lean hydrogen flame with a stretched table and the leading-point flame speed

**Build a premixed table with a stretch axis.** Lean hydrogen burns
faster when stretched; the table needs flamelets at several Karlovitz
numbers Ka = a δ_L/S_L besides the unstretched ones:

```toml
[table]
mechanism = "konnov-h2"
kind = "premixed"
progress_variable = { H2O = 1.0 }
equivalence_ratios = [0.4, 0.5, 0.6, 0.8]
karlovitz = [0.3, 1.0, 3.0]    # premixed counterflow flamelets at these Ka
soret = true
```

    target/release/foehn chemistry table examples/cases/chemistry/table_hydrogen_stretched_konnov.toml

About 9 minutes on 4 cores. The JSON answer lists the consumption speed
of every flamelet: at φ = 0.5 it rises from 0.474 m/s unstretched to
0.517, 0.602 and 0.718 m/s at Ka 0.3, 1 and 3.

**Read the table at the stretch of the turbulence.** With a turbulence
model, one key gives every cell the Karlovitz number of its turbulence
(ITNFS, Meneveau & Poinsot 1991), at which the table is read for the
temperature, the species and the density:

```toml
[chemistry]
mechanism = "konnov-h2"
interaction = "table"
table = "../../../output/table_hydrogen_stretched_konnov/table.json"
karlovitz = "turbulent"          # or a number: the whole flow at one stretch
```

**Give C the turbulent flame speed.** A laminar flamelet's source of C,
read at the mean C of a RANS cell, does not know how fast the turbulent
brush moves. The closure of Zimont gives C the source ρ_u S_T |∇c̃| with
S_T = A u'^¾ S_L^½ α_u^−¼ l_t^¼; for lean hydrogen take as S_L the
leading-point speed, the fastest stretched flamelet at the cell's mixture:

```toml
[chemistry]
progress_source = "flame-speed"

[chemistry.turbulent_flame_speed]
laminar_speed = "leading-point"  # or "unstretched" (S_L of the Ka = 0 flamelet)
# a = 0.52                       # Zimont's constant
```

    target/release/foehn flow examples/cases/flow/slot_flame_hydrogen_lean_table.toml --out output/slot_flame_hydrogen_lean_table

About 6 minutes on 4 cores for 2000 iterations of the plane slot flame
(10 800 cells).

**Read the result.** The fields `turbulent_flame_speed` (S_T of the
closure, zero outside the brush), `karlovitz` and `heat_release_rate`
come with the others; the log's chemistry block gives the largest S_T and
S_T/S_L. Measure the flame by its mean front c̃ = 0.5: the global
consumption speed is the inflow velocity times the slot half-width over
the length of that front, and should come close to the closure's S_T on
it. The picture of the three source models:

    python3 -m tools.plot.hydrogen_premixed output/img output

where `output/` holds the three runs as named in the plot's header.

**Keep the flame anchored.** A premixed flame needs something that holds
it: here a coflow of the burnt gas of the same mixture beside the slot (a
pilot), so the flame front starts at the lip, as in a piloted burner.

**Not yet.** The heat loss of a flame near a cooled wall (a heat-loss
axis of the table), the cross-diffusion of H in the table (D433), a swirl
burner with measured fields; the leading-point speed is taken at the
cell's Z, not at the leading edge of a PDF of Z.

**Check it.** `python3 tools/check/hydrogen_premixed.py` builds the table,
runs the slot flame with the three source models and judges the speeds,
the first-law ledger and the elements.

[Gallery hydrogen-lean-premixed-h5](../gallery/species.md#hydrogen-lean-premixed-h5).

---

<a id="hydrogen-flashback-h7"></a>
## hydrogen-flashback-h7. Check a premixer for flashback

A premixed flame can run upstream into the premixer along a wall, where
the flow is slow. The criterion of Lewis & von Elbe (1943) says where:
the flame flashes back where the velocity gradient of the flow at the
wall, g_w, is below a critical gradient g_c = S_L/δ_p, the laminar
burning speed over the distance δ_p from the wall within which a flame
cannot burn. Hydrogen burns fast, so its g_c is high and its premixers
need fast flow at their walls.

**Get S_L and g_c of the mixture.** Solve the freely propagating flame of
the fresh mixture; the answer gives the burning speed, the thermal
diffusivity α = λ/(ρ c_p) of the fresh gas and g_c = S_L²/(Pe_p α) with
Pe_p = 10:

    target/release/foehn chemistry flamelet examples/cases/chemistry/flamelet_hydrogen_air_phi05_konnov.toml

      flame speed 0.473894 m/s
      fresh thermal diffusivity 31.864823 mm²/s
      flashback critical gradient (Pe_p 10) 704.776001 1/s

Pe_p = 10 gives the tube burner correlation Pe_flow = Pe_flame²/80 of the
flashback limits of many fuels (Pe = U D/α and S_L D/α; Kalantari &
McDonell 2017). Methane at φ 1 burns at 0.37 m/s and has g_c of a few
hundred 1/s; stoichiometric hydrogen at 2.1 m/s about ten thousand.

**Write the margin on the walls of the flow.** Add the derived field
`flashback` and the critical gradient to the case of the premixer (its
cold flow is enough: the criterion is read upstream of the flame):

```toml
[output]
derived = ["flashback"]

[output.flashback]
laminar_speed = 0.4739            # m/s, from the flamelet
thermal_diffusivity = 3.186e-5    # m²/s, from the flamelet
# penetration_peclet = 10.0       # Pe_p of the criterion
# critical_gradient = 705.0       # or g_c (1/s) directly, in place of the three
```

The wall blocks of every `fields*.vtkhdf` then carry
`wall_velocity_gradient` (g_w = |τ_w|/μ, the gradient of the flow at the
wall; under a wall function u_τ²/ν of the viscous sublayer) and
`flashback_margin` = g_w/g_c. Colour the walls by the margin: below 1 the
criterion expects flashback there. In a tube of diameter D with laminar
flow g_w = 8 U/D, in a plane channel of height H 6 U/H.

**Turbulent premixers.** The criterion was built on laminar burner
flames. In turbulent boundary layers flames flash back at higher wall
gradients (Fine 1957, NACA TN 3977, measured about three times the
laminar ones for hydrogen), and in swirl burners the core flow can carry the flame
upstream too (a vortex breakdown that the flame itself causes), which no wall
criterion sees. For a turbulent premixer give the critical gradient
directly, from measured flashback limits of a similar burner, and read
the margin as a screening value, not as a guarantee.

**See the flame do it.** `flashback_hydrogen_tube_konnov.toml` puts the
lean hydrogen flame (φ 0.5) into a cold tube of 4 mm with chemistry in
every cell; `--set constants.U=...` sets the bulk velocity:

    target/release/foehn flow examples/cases/flow/flashback_hydrogen_tube_konnov.toml --out output/flashback_hydrogen_tube_konnov_u035
    target/release/foehn flow examples/cases/flow/flashback_hydrogen_tube_konnov.toml --out output/flashback_hydrogen_tube_konnov_u070 --set constants.U=0.7
    target/release/foehn flow examples/cases/flow/flashback_hydrogen_tube_konnov.toml --out output/flashback_hydrogen_tube_konnov_u140 --set constants.U=1.4
    python3 -m tools.plot.hydrogen_flashback output/img output

(the plot reads the runs named `flashback_hydrogen_tube_konnov_u035`,
`_u070`, `_u140` below the folder given). About 40 minutes per run on
four cores (6 ms in steps of 10 µs).

**Check it.** `python3 tools/check/hydrogen_flashback.py` runs the field's
tests, the flamelet and the tube at three velocities and judges the wall
gradient against 8 U/D, the direction the flame moves and its elements.

[Gallery hydrogen-flashback-h7](../gallery/species.md#hydrogen-flashback-h7).

---

<a id="hydrogen-supersonic-h6"></a>
## hydrogen-supersonic-h6. Run a supersonic hydrogen reacting flow

The all-speed solver (step 33) carries species and finite-rate chemistry
on the compressible density (stage AS7) with RANS turbulence (stage AS8).
A supersonic reacting flow puts them together: shocks, mixing layers and
ignition by the hot stream.

**Write the mesh.** The combustor of Burrows & Kurkov (1973) from the
coordinates of the NASA NPARC Alliance Validation Archive: a slot of 4 mm
under a lip of 0.76 mm on the lower wall, a duct of 89 mm above it that
widens by 1.78° on the lower side, 356 mm long; the air duct ahead of the
lip so that the air arrives with its boundary layer.

    python3 examples/meshes/burrows_kurkov.py examples/meshes/burrows_kurkov.su2           # 13 992 cells
    python3 examples/meshes/burrows_kurkov.py output/bk_fine.su2 --scale 1.0             # 28 926 cells

**The keys that matter.**

```toml
[energy]
density = "compressible"      # the all-speed solver
turbulent_prandtl = 0.7

[compressible]
flux = "hybrid"               # upwind where the flow is fast, central where slow

[species]
properties = "mixture"        # the gas of the species, not of [materials]
diffusion = "lewis"
lewis = 1.0
turbulent_schmidt = 0.7

[chemistry]
mechanism = "konnov-h2"
interaction = "pasr"          # a steady RANS run with chemistry needs pasr or edc
min_temperature = 600.0
update_every = 10             # every cell is hot here: renew the rates every 10 iterations
[chemistry.pasr]
c_mix = 0.1                   # with the default 0.5 the mixing layer burns too slowly

[boundary.fuel]
type = "total-pressure-inlet" # a choked slot: give its plenum, not its exit
total_pressure = 192700.0     # Mach 1 at 1 atm and 254 K (gamma 1.414)
total_temperature = 306.6

[solver]
algorithm = "coupled"         # SIMPLEC took a thousand pressure iterations per outer iteration
```

Start the hydrogen layer along the whole lower wall (the `[initial]`
expressions take `if(y < 0.0042, …)`): hot air left under it burns at once
and its water stays in the slow boundary layer of the wall for thousands
of iterations.

A velocity inlet at Mach 1 is no boundary condition: with its pressure
from the cells (subsonic) the choked slot pumps itself up (to 146 bar
here, before the run diverged); with the pressure given as well
(supersonic) the slot is at Mach 0.999 and the run stops with CMP011.

**Run it.**

    target/release/foehn flow examples/cases/flow/supersonic_hydrogen_burrows_kurkov.toml --out output/supersonic_hydrogen_burrows_kurkov

3000 iterations, about 40 minutes on two threads. A steady all-speed run restarts: `--restart
output/<run>/restart.h5` continues it.

**Compare the exit.** `line_exit.csv` holds the state across the duct at
x = 35.6 cm; `tools/plot/supersonic_hydrogen.py` turns it into the
measured quantities (the total temperature, the Mach number and the mole
fractions of H₂ and H₂O) and draws them over the measurements of
`tools/data/burrows_kurkov.py`:

    python3 -m tools.plot.supersonic_hydrogen output/pictures output/supersonic_hydrogen_burrows_kurkov

**Check it.**

    python3 tools/check/supersonic_hydrogen.py

It builds foehn, writes the mesh and checks it against the one in the
repository, runs the combustor, judges it (hydrogen atoms and first law,
ignition inside the duct, the heights of the peaks of the total
temperature and of the water within 0.5 cm of the measured ones, the
peak total temperature within 15 % of the measured 2984 K) and
draws the two pictures; about 45 minutes, one PASS or FAIL line per
step, ending in `ALL 4 STEPS PASSED`.

See the [gallery hydrogen-supersonic-h6](../gallery/species.md#hydrogen-supersonic-h6).

---

<a id="hydrogen-swirl-burner-h5"></a>
## hydrogen-swirl-burner-h5. Run a swirl burner as an axisymmetric wedge

A swirl burner is axisymmetric in the mean: its swirler turns the air
about the axis, but the mean flow does not change with the angle. A wedge
of a few degrees, one cell thick in the angle, holds that mean flow at a
fraction of the cost of a 3D run (D469).

**The mesh.** Draw the (x, r) half plane of the burner as a 2D mesh in
the x–y plane (y is the radius, y = 0 the axis) and let the case revolve
it about the x axis:

```toml
[mesh]
file = "../../meshes/tud_swirl_burner.su2"   # a 2D file mesh, y >= 0
wedge = 5.0                                  # degrees, centred on z = 0
```

The two side planes are named `zmin` and `zmax` and take `type = "wedge"`.
`examples/meshes/tud_swirl_burner.py` writes the mesh of the TU Delft
burner (13 236 cells) with its boundaries named; adapt its block table to
another burner.

**The swirl.** Give the swirl at the swirler exit as a velocity with a
part along e_θ = (0, −z, y)/r. A constant vane angle φ₀ gives w = u_x tan φ₀:

```toml
[boundary.swirl]
type = "velocity-inlet"
velocity = [9.059, "-13.316*z/sqrt(y^2 + z^2)", "13.316*y/sqrt(y^2 + z^2)"]
```

A radial jet (the fuel holes of a tube wall as one slot of their area)
points along −e_r = −(0, y, z)/r. The wedge planes switch the swirl terms
on by themselves when the case has swirl (an inlet or a wall with an e_θ
part, a turning frame, or a start field with swirl): the turned image of
the cell for the gradients and the viscous stress, and the centrifugal and
Coriolis terms of the cells. A wedge without swirl runs as before.

**What to watch.**

- **Relaxation of the swirl.** The swirl has no pressure coupling: with
  momentum relaxation 0.8 a slow swirl (low Reynolds number) converges by
  a factor e only every 1500 iterations or so. The laminar verification
  cases use 0.98; a turbulent burner runs with 0.5.
- **The angle.** The turned image is exact for a rotation; the cell
  values it turns are those of the cell centre, so a wide wedge leaves an
  error of order θ² of the swirl (about 1e-3 of the swirl at 5°, which
  the swirling outflow shows on every mesh). Use 1° to 5°.
- **Turbulence.** k-ω SST and k-ε take the swirl's shear through the
  turned gradients. The curvature correction and the QCR of SST are
  refused in a wedge with swirl: they take the gradient of a tensor, which
  the wedge planes do not turn yet. Eddy-viscosity models mix a swirling
  jet too fast (see the gallery): read a steady RANS of a swirl burner as
  a first look, not as its flow field.
- **A static-pressure outlet** sets the face pressure; the cell next to
  it sits ½ ρ u_n² lower (the outlet convention, not the swirl).

**The TU Delft burner on hydrogen.** Build its table once (about 65
minutes on one core: 15 flamelets of konnov-nh3 with Soret; a flamelet
at Karlovitz 0.3 would take about 25 minutes of its own), then run the
wedge (3000 iterations, about 27 minutes on four threads):

    target/release/foehn chemistry table examples/cases/chemistry/table_hydrogen_swirl_burner_konnov.toml
    target/release/foehn flow examples/cases/flow/swirl_burner_hydrogen_tud.toml --out output/swirl_burner_hydrogen_tud
    python3 -m tools.plot.swirl_burner_hydrogen output/img output/swirl_burner_hydrogen_tud

The plot script compares the axial velocity with the mean PIV of the
measurement and writes the temperature, NO, axial and swirl velocity.
`tools.plot.swirl_burner_hydrogen.outlet_no` gives the NO of the outflow
dry at 15 % O₂, as the analyser reports it.

**Check it.** `python3 tools/check/hydrogen_swirl_burner.py` runs the
mesh test, the wedge without swirl and the three swirl verification cases
(rotating pipe, Taylor–Couette, swirling outflow), builds the table, runs
the burner and judges its net heat against the hydrogen that enters,
the hydrogen atoms through the exit and the exit temperature against the
flamelet; the PIV and the NO are shown, not judged. CI does not build
this table and skips the burner.

[Gallery hydrogen-swirl-burner-h5](../gallery/species.md#hydrogen-swirl-burner-h5).

---

<a id="flamelet-heat-loss-f1"></a>
## flamelet-heat-loss-f1. Cool a tabulated flame at its walls, and burn ammonia with hydrogen

A premixed flamelet table is adiabatic unless it has heat-loss levels.
Give it some when walls take heat from the burnt gas (liners, burner
plates, heat exchangers), when NO near cold walls matters, or when the
flame stands close to a cooled surface.

**The table.** Add the levels to `[table]`; the defaults fill them with
six burner-stabilised flamelets per equivalence ratio:

```toml
[table]
mechanism = "konnov-nh3"
kind = "premixed"
fuel = { NH3 = 0.6, H2 = 0.4 }
oxidiser = { O2 = 0.21, N2 = 0.79 }
fuel_temperature = 298.0
oxidiser_temperature = 298.0
progress_variable = { H2O = 1.0 }
equivalence_ratios = [0.8, 0.9, 1.0, 1.1, 1.2]
width = 0.03
transported_species = ["NO"]
heat_loss = [0.0, 0.1, 0.2, 0.35, 0.5, 0.7, 0.85, 1.0]
# burner_flux_ratios = [0.7, 0.45, 0.3, 0.2, 0.12, 0.07]   # the default
# floor_temperature = 298.0                               # default: the colder stream
```

Level η is the share of the sensible enthalpy above the floor that a
state has lost. Put η = 1 (the floor) below the coldest wall: a cell past
the last level is held there and counted in the log ("cells beyond the
last level"). The burner flamelets reach about η 0.3; past the coolest
one the composition freezes and the state cools on to the floor at
η = 1 with its sources faded to zero. More
levels near 0 resolve the burnt gas that loses a little heat; the table
grows by the number of levels. Each burner flamelet costs about as much
as a free one: the hydrogen table of the gallery takes 88 s, the
35-species ammonia blend 31 minutes on one core.

**The flow.** Carry the deficit as a scalar and name it in
`[chemistry]`:

```toml
[scalars.enthalpy_deficit]
diffusivity = 2.0e-5        # not used: the table's lambda/c_p
initial = 0.0
bounds = [-3.0e6, 1.0e5]

[boundary.xmin.scalar.enthalpy_deficit]
value = 0.0                 # every inlet: 0 (fresh or adiabatic burnt gas)

[chemistry]
mechanism = "konnov-nh3"
interaction = "table"
table = "../../../output/table_ammonia_hydrogen_heat_loss_konnov/table.json"
enthalpy_deficit = "enthalpy_deficit"
transported = { NO = "nitric_oxide" }
```

The walls of the energy equation (fixed temperature, heat flux, heat
transfer coefficient) give ψ their heat; adiabatic walls and symmetry
planes give nothing. Without `enthalpy_deficit` the same table is read at
η = 0, the adiabatic flame.

**What to watch.**

- **The first law.** The deficit leaving through the outlets is the heat
  the walls took, give or take the heat conducted across the inlets: ψ
  diffuses with λ/c_p while the ledger conducts the held temperature, and
  the held cells of the ledger show the same mismatch (a few per cent).
  `tools/check/flamelet_heat_loss.py` integrates ρuψ over the outlet.
- **Turbulent flames.** The turbulent flame speed closure takes S_L of
  the adiabatic flamelets; read the table's own source of C (the default)
  when the levels matter for the flame position.
- **Diffusion tables** take levels too, but only frozen and faded (no
  non-adiabatic counterflow flamelets yet).
- **Ammonia.** konnov-nh3 gives NH₃–air 7.4 cm/s (measured 6 to 7) and
  the 60/40 blend 28 cm/s (measured about 35): use the blend's table for
  NO trends, and keep its S_L in mind for a flame's position.

**Run it.**

    target/release/foehn chemistry flamelet examples/cases/chemistry/flamelet_ammonia_air_konnov.toml
    target/release/foehn chemistry table examples/cases/chemistry/table_hydrogen_heat_loss_konnov.toml
    target/release/foehn flow examples/cases/flow/slot_flame_hydrogen_cooled_wall.toml
    target/release/foehn chemistry table examples/cases/chemistry/table_ammonia_hydrogen_heat_loss_konnov.toml
    target/release/foehn flow examples/cases/flow/slot_flame_ammonia_hydrogen_cooled_wall.toml
    python3 -m tools.plot.flamelet_heat_loss output/img output/table_ammonia_hydrogen_heat_loss_konnov/table.json output/slot_flame_ammonia_hydrogen_cooled_wall

**Check it.** `python3 tools/check/flamelet_heat_loss.py` (about 60
minutes after the build) solves the two ammonia flamelets, builds both
tables and the hydrogen table without levels, compares its η = 0 level
bit for bit, runs both cooled flames and judges the first law, the held
heat and the cooling of the burnt gas.

[Gallery flamelet-heat-loss-f1](../gallery/species.md#flamelet-heat-loss-f1).

---

<a id="turbulent-flames"></a>
## 351. Model a turbulent flame with the eddy dissipation concept or model

**Start from a reacting case.** A turbulent flame is a reacting case
([recipe 298](#reacting-flow-cells)) with a turbulence model and one more
key in `[chemistry]`; it runs steady or transient:

```toml
[turbulence]
model = "k-epsilon"                # any RANS model; SST gives ε = β* k ω
[turbulence.constants]
c_epsilon1 = 1.60                  # the round-jet correction of Pope (1978)

[chemistry]
mechanism = "jones-lindstedt-4"    # or gri30, or a YAML file
interaction = "edc"                # eddy dissipation concept
min_temperature = 500.0            # colder cells do not react
relaxation = 0.5                   # steady: relax the rates between renewals
update_every = 1                   # steady: renew the rates every N iterations
```

With `edc` every hot cell gets its fine structures: the fraction
γ* = (2.1377 (ν ε/k²)^¼)² and the residence time τ* = 0.4083 (ν/ε)^½
(Magnussen 2005; `edc.version = "1981"` takes γ* = γ_λ³). The stiff
integrator burns the mean state of the cell over τ* to Y*, and the mean
rate is ρ κ (Y* − Y) with κ = γ*/(τ* (1 − γ*)). The constants are keys
(`edc.c_gamma`, `edc.c_tau`) and γ* is held at `edc.max_fine_fraction`
(0.75). With `interaction = "edm"` the eddy dissipation model of
Magnussen & Hjertager (1977) burns every reaction at the mixing rate
A ε/k min(reactants, B · products), A = 4, B = 0.5 (`edm.a`, `edm.b`),
capped by its Arrhenius rate (`edm.kinetic_limit`); it needs a mechanism
whose reactions run one way, such as `westbrook-dryer-2` (of a
reaction and its reverse, the pair takes the net rate; without the cap
the first one runs alone).

**Run it.**

    target/release/foehn flow examples/cases/flow/jet_flame_edc_jl4.toml --out output/jet_flame

The log ends with the reacting-flow summary and the fine structures:

```
chemistry jones-lindstedt-4 (edc): heat release … W
fine structures: … cells, … at the γ* guard, τ* … to … s
```

`chemistry.csv` has a row per renewal with the heat release, the net
production of every species, the failed cells and the range of τ*;
`fields.vtkhdf` has `heat_release_rate`, `fine_structure_fraction` and
`fine_structure_time` next to the mass fractions.

**Light it.** A steady flame needs a hot start: give `[energy] initial`
and the mass fractions as expressions with a layer of burnt gas where the
flame will sit (the case puts the pilot's products around r = 6.5 mm over
the first 0.3 m), and k and ε of a shear layer. Start fields at rest and
cold do not light.

**If it does not converge.** Lower `relaxation` (0.3), or renew the rates
less often (`update_every = 5`) when the chemistry dominates the cost (it
does with GRI-Mech 3.0). CHM004 warns when the fine-structure reactor
fails in some cells; raise `[chemistry.integrator] max_steps`. Judge the
run by the temperature on the axis and the heat release, not the residuals
alone.

**What to expect.** The standard constants overpredict the temperature of
jet flames with strong mixing (Flame D: several hundred kelvin at x/D = 15
in the literature, see the [gallery](../gallery/species.md#turbulent-flames));
local constants and partially stirred reactor variants are not in this
version. The images of the gallery:

    target/release/foehn flow examples/cases/flow/jet_flame_edc_jl4.toml --out output/jet_flame
    target/release/foehn flow examples/cases/flow/jet_flame_edm_wd2.toml --out output/jet_flame_edm
    python3 -m tools.plot.jet_flame_fields output/img output/jet_flame output/jet_flame_edm

[Gallery 351](../gallery/species.md#turbulent-flames).

---

<a id="fuel-surrogate"></a>
## 406d. Write a solid fuel as a gas and the gas at the surface of a bed

**What was measured, what is assumed.** A surrogate case keeps them apart; the report repeats both and marks every value taken from a default:

```toml
[fuel]
name = "generic refuse-derived fuel"
mechanism = "westbrook-dryer-oxy-h2"     # the species the gas is written in

[fuel.measured]
basis = "dry"                            # ultimate analysis, ash, volatiles
ultimate = { C = 50.0, H = 6.8, O = 29.4, N = 0.9, S = 0.3, Cl = 0.6 }   # mass %
ash = 12.0
moisture = 20.0                          # % of the fuel as received
volatile_matter = 77.0
heating_value = 21.0                     # MJ/kg
heating_value_kind = "lower"             # or "higher"
heating_value_basis = "dry"              # or "as-received"

[fuel.assumed]
# volatiles = ["CH4", "CO", "CO2", "H2", "H2O"]   # the default
ratios = { "CO/CO2" = 10.0 }             # one ratio per species beyond four
```

```sh
foehn fuel surrogate examples/cases/fuel/surrogate_generic_rdf.toml
```

The split closes C, H and O and the heating value exactly. A missing ratio is refused with the range it can take for this fuel; a heating value the species cannot carry is refused with the band and the species that would widen it (FUE001: with `gri30`, add C2H4 or C2H2 to `volatiles` and give its ratio). Sulphur and chlorine are not carried; the report says how much of the heating value they hold.

**The gas at the bed surface.** With `[bed]`, the tool also writes the stream that leaves a bubbling bed held at its temperature:

```toml
[bed]
boundary = "ymin"                        # the boundary in the flow case

[bed.measured]
fuel_mass_flow = 0.6                     # kg/s as received
temperature = 1123.15                    # K, the preset bed temperature
fluidising_mass_flow = 2.2               # kg/s
fluidising_temperature = 473.15          # K (air unless fluidising_mole_fractions)

[bed.assumed]
char_burnt = 1.0                         # share of the char burnt in the bed
char_to_co = 0.5                         # share of it burnt to CO
volatiles_burnt = 0.25                   # share of the volatiles burnt in the bed
```

```sh
foehn fuel surrogate examples/cases/fuel/surrogate_generic_rdf.toml --toml bed.toml
```

`bed.toml` is a `[boundary.ymin]` table of type `mass-flow-inlet` with the temperature and mass fractions; add the turbulence of the bed (`turbulence_intensity`, `turbulence_length_scale`) and paste it into the flow case. The report gives the heat the bed must give off to stay at its temperature (negative: it needs heat, and the tool says so). From Python: `fc.call("fuel.surrogate", case=..., toml=...)`; from an assistant: the MCP tool `fuel.surrogate`.

[Gallery 406d](../gallery/species.md#fuel-surrogate).

---

<a id="fuel-gas-mechanisms"></a>
## 406e. Compare global mechanisms with a detailed one over furnace conditions

```toml
[compare]
reference = "gri30"
mechanisms = ["jones-lindstedt-4", "jones-lindstedt-oxy", "westbrook-dryer-oxy-h2"]
end_time = 5.0
fuel = { CH4 = 0.332816, CO = 0.309615, CO2 = 0.030961, H2O = 0.297328, H2 = 0.022617, N2 = 0.006663 }
temperatures = [900.0, 1000.0, 1100.0, 1200.0, 1300.0, 1400.0]
oxygen = [0.02, 0.05, 0.10, 0.21]        # O2 of the oxidiser
equivalence_ratios = [0.5, 1.0, 2.0]
recirculation = [0.0, 0.2, 0.4]          # flue gas share of the diluent

[compare.check]                          # the bands of the step 35 page
equilibrium_temperature = 20.0           # K
burnout_factor = 1.5
burnout_min_temperature = 1100.0         # K
```

```sh
foehn chemistry compare examples/cases/chemistry/compare_fuel_gas_mechanisms.toml
python3 -m tools.plot.fuel_gas mechanisms output/img output/compare_fuel_gas_mechanisms/compare.csv
```

Every state is a constant-pressure adiabatic reactor of each mechanism. The fuel of the example is the gas of recipe 406d as mole fractions (`fuel_gas` in its JSON output). The CSV has one row per state and mechanism: equilibrium and end temperatures, the time of the CO peak, the CO burnout time from the peak to 95 %, the ignition delay (half of the temperature rise), and the differences and ratios against the reference. The run lists the states outside the bands and does not fail on them: it is a study, not a test. For the eddy dissipation model take a mechanism with one-way steps (`westbrook-dryer-oxy-h2`); the reversible ones (`jones-lindstedt-4`, `jones-lindstedt-oxy`) are for the eddy dissipation concept and the partially stirred reactor.

[Gallery 406e](../gallery/species.md#fuel-gas-mechanisms).

---

<a id="furnace-reacting"></a>
## 406g. Burn the gas of a solid fuel in a staged furnace

**The bed as an inlet.** Write the bed stream with recipe 406d and paste its fragment as the bed boundary, with the turbulence of the bed added:

```toml
[boundary.ymin]
type = "mass-flow-inlet"
mass_flow = 2.737998114
turbulence_intensity = 0.1
turbulence_length_scale = 0.3
[boundary.ymin.energy]
temperature = 1123.15
[boundary.ymin.species]
mass_fractions = { CH4 = 0.033851081867, CO = 0.077469959266, CO2 = 0.106600686739, H2 = 0.000289070236, H2O = 0.071484463318, N2 = 0.617933762003, O2 = 0.092370976570 }
```

With `[energy] density = "variable"`, a mass-flow inlet holds its mass flow whatever the temperature of the gas inside (since BFB-2c), so the air slots can be mass-flow inlets too.

**The gas phase.** The species are those of the mechanism. The eddy dissipation model needs one-way steps:

```toml
[species]
names = ["CH4", "O2", "CO", "CO2", "H2O", "H2", "AR", "N2"]

[chemistry]
mechanism = "westbrook-dryer-oxy-h2"
interaction = "edm"
min_temperature = 300.0   # let the cells of cold air jets take part (no on/off switching)
update_every = 1
relaxation = 0.1
```

Start from a burnt state (hot, with O2, CO2 and H2O, not uniform), and judge the run by the heat release over many iterations (`chemistry.csv`) and the exit values in `result.json`, not by one iteration: a steady run of a swinging plume does not settle to one state.

**Reference runs.** The same case with finite-rate chemistry, by overrides:

```sh
foehn flow examples/cases/flow/furnace_staged_reacting.toml --out output/furnace_edc \
  --set 'chemistry.interaction="edc"' --set 'chemistry.mechanism="jones-lindstedt-4"' \
  --set chemistry.update_every=5 --set chemistry.integrator.rtol=1e-4 --set chemistry.integrator.atol=1e-10
foehn flow examples/cases/flow/furnace_staged_reacting.toml --out output/furnace_pasr \
  --set 'chemistry.interaction="pasr"' --set chemistry.pasr.c_mix=0.1 --set 'chemistry.mechanism="jones-lindstedt-4"' \
  --set chemistry.update_every=5 --set chemistry.integrator.rtol=1e-4 --set chemistry.integrator.atol=1e-10
```

Set C_mix of the partially stirred reactor for the case (the default 0.5 blew out the H3 jet flame, [recipe hydrogen-turbulent-jets-h3](#hydrogen-turbulent-jets-h3)). Take `jones-lindstedt-4` there, not `jones-lindstedt-oxy`: the refitted hydrogen step is so fast that the cell reactors starting from H2 = 0 did not finish one iteration in six minutes. On 2 threads EDC took 35 minutes for 2000 iterations and PaSR 48 minutes for 1500 (`--set solver.max_iterations=1500`); both were steady after 1000 to 1200. Run PaSR with two values of C_mix at least: in this furnace 0.5 instead of 0.1 left 15 times the CO at the exit (it converged in 893 iterations, 15 minutes). Compare the runs by `chemistry.csv` (heat release, failed cells per update), the exit values of `result.json` and the plot of the three closures:

```sh
python3 -m tools.plot.fuel_gas models docs/figures/gallery EDM=output/furnace_edm EDC=output/furnace_edc PaSR=output/furnace_pasr
```

[Gallery 406g](../gallery/species.md#furnace-reacting).

---

<a id="fuel-particle"></a>
## 406k. Follow one solid fuel particle as it dries, releases its volatiles and burns its char

**The fuel, then the particle.** A particle case starts with the `[fuel]` table of a surrogate case (recipe 406d): per kilogram as received the particle holds the moisture as water, the volatile matter, the fixed carbon as char and the ash, and its volatiles leave as the surrogate gas. Then the particle and its kinetics:

```toml
[particle]
diameter = 1.0e-3            # m
density = 600.0              # kg/m3
temperature = 293.15         # K
emissivity = 0.9
burning_mode = 1.0           # 1 shrinking sphere, 0 constant diameter

[particle.drying]
model = "thermal"            # or "kinetic" (with rate) or "diffusion" (wet surface)

[particle.devolatilisation]
rate = { pre_exponential = 1.0e8, activation_energy = 125.0e3 }   # 1/s, J/mol

[particle.char]
oxidation = { pre_exponential = 3.0e-3, activation_energy = 100.0e3 }   # kg/(m2 s Pa)
# co_co2 = { pre_exponential = 2500.0, activation_energy = 51.8e3 }     # Arthur (1951), the default
# gasification_co2 = { ... }   gasification_h2o = { ... }                # off by default
```

These constants are generic; take the real fuel's from a TGA and a drop-tube or fluidized-bed test. A char particle or a dry fuel starts from its own fractions: `[particle.start] water, volatiles, char, ash` (summing to 1).

**The gas is frozen.** Temperature, mole fractions over the species of the mechanism, the speed relative to the particle and black surroundings (or `incident_radiation`):

```toml
[gas]
temperature = 1123.15
mole_fractions = { O2 = 0.05, H2O = 0.15, CO2 = 0.12, N2 = 0.68 }
slip = 0.5                   # m/s
radiation_temperature = 1173.15

[run]
end_time = 30.0
output_interval = 0.02       # the report's history and the events
```

```sh
foehn fuel particle examples/cases/fuel/particle_generic_rdf.toml --csv particle.csv
foehn --json fuel particle examples/cases/fuel/particle_generic_rdf.toml > particle.json
```

The summary gives the end of drying, 95 % and the end of the devolatilisation, the char burnout, the peak temperature, the gas released per kilogram of particle (O₂ taken is negative) and the closures of mass, elements and energy. Sulphur and chlorine leave as S and HCl that the mechanism does not carry; the notes say so.

**Parallel fractions for a TGA.** Fit the pseudo-components of a measured thermogravimetric curve, then check them with a prescribed ramp:

```toml
[[particle.devolatilisation.fractions]]
share = 0.30
pre_exponential = 1.0e7
activation_energy = 100.0e3
# ... up to six fractions, shares summing to 1

[run.temperature]
rate = 0.1666666666666667    # K/s (10 K/min)
hold = 1173.15               # K
```

**Competing routes.** Two routes of one fraction share the volatiles by their rates (Kobayashi et al. 1977); a route that forms char needs the products of the rest, as mass fractions over species of the mechanism, so that the report can close the elements:

```toml
[[particle.devolatilisation.routes]]
pre_exponential = 2.0e5
activation_energy = 104.6e3
char_yield = 0.7
products = { CO = 0.1, CO2 = 0.05, H2O = 0.1, CH4 = 0.05 }

[[particle.devolatilisation.routes]]          # no char: the surrogate gas
pre_exponential = 1.3e7
activation_energy = 167.0e3
```

The report gives each route's element difference and the heat of pyrolysis its products imply. Exact checks use `[gas.properties]` (fixed viscosity, conductivity, specific heat, density, `diffusivity = { O2 = ... }`; without a diffusivity the char sees no film resistance). From Python: `fc.call("fuel.particle", case=..., csv=...)`; from an assistant: the MCP tool `fuel.particle`. Check everything with `python3 tools/check/fuel_particle_bfb5.py`.

[Gallery 406k](../gallery/species.md#fuel-particle).

<a id="bed-reduced"></a>
## 406o. Hold a fluidized bed at its preset temperature and couple it to the freeboard

**The bed alone.** Take the surrogate case of recipe 406d, leave `volatiles_burnt` out of `[bed.assumed]` and add the routes the heat of the bed leaves by:

```toml
[bed.heat]
surface_area = 6.0                       # m², the bed surface
emissivity = 1.0                         # default: a bubbling bed is close to black
incident_radiation = 130000.0            # W/m² from the freeboard (a coupled run: the start value)
walls = { conductance = 600.0, temperature = 573.15 }   # UA (W/K) and the temperature behind
# tubes = { conductance = 2000.0, temperature = 573.15 } # immersed tubes
# other = 0.0                            # any other heat out (W)
```

```sh
foehn fuel bed examples/cases/fuel/bed_generic_rdf.toml
foehn fuel bed examples/cases/fuel/bed_generic_rdf.toml --incident 85700 --toml output/bed/fragment.toml
```

It prints the share of the volatiles burnt in the bed, its bound from the oxygen, the balance row by row and the closure. `limit = "too-hot"` means the char alone releases more than the routes take: burn less char in the bed (`char_burnt`), more of it to CO, or take more heat out. `limit = "oxygen"` means the air cannot burn enough: fluidise with more air or take less heat out.

**Coupled to the freeboard.** Write the fragment of the tool as the bed inlet of the flow case (add the turbulence of the bed), and point `[bed]` at the bed case:

```toml
[bed]
file = "../fuel/bed_generic_rdf.toml"   # relative to the flow case
boundary = "ymin"                       # the mass-flow inlet of the bed surface
every = 20                              # outer iterations between bed solves
tolerance = 1e-3                        # of the fuel heat input
relaxation = 0.5                        # of the share burnt in the bed

[radiation]
surroundings = { ymin = 1123.15 }       # the bed surface: a black opening at the bed temperature
```

The inlet's `mass_flow` and `[boundary.ymin.energy] temperature` must be those of the bed (the case is refused with the right numbers otherwise, FUE003); its composition is replaced as the bed solves, so the fragment's is only the start. Without `[radiation]` the bed does not depend on the flow and is solved once.

```sh
foehn flow examples/cases/flow/furnace_staged_bed_coupled.toml --out output/bed_coupled
```

Read `bed` in `result.json` (`converged`, `residual`, `volatiles_burnt`, `report.balance`, `report.radiation`) and `bed.csv`. The bed's ledger account (region `bed`) closes to the coupling residual, and its radiation row pairs with the freeboard's row of the bed boundary (pair 2902).

[Gallery 406o](../gallery/species.md#bed-reduced).

<a id="fuel-gas-refit"></a>
## 406u. Use our CO burnout fit, or fit a global mechanism to a detailed one

**Use it.** `fuel-gas-gri-refit` is a built-in mechanism with one-way steps over CH4, O2, CO, CO2, H2O, H2, N2 and AR, the species of `westbrook-dryer-oxy-h2`. A case or a fuel surrogate written for that mechanism runs with it unchanged:

```toml
[chemistry]
mechanism = "fuel-gas-gri-refit"
interaction = "edm"            # its steps are one-way, as the eddy dissipation model needs
```

```sh
foehn flow examples/cases/flow/furnace_staged_reacting.toml --set 'chemistry.mechanism="fuel-gas-gri-refit"' --set chemistry.relaxation=0.05 --out output/furnace_refit
```

**Check it on your gas.** It was fitted to the surrogate gas of recipe 406d (CH4 33 %, CO 31 %, H2O 30 %). For another fuel gas, put it into a copy of the comparison case and see how far the burnout holds:

```toml
[compare]
reference = "gri30"
mechanisms = ["westbrook-dryer-oxy-h2", "fuel-gas-gri-refit"]
end_time = 5.0
fuel = { CH4 = 0.332816, CO = 0.309615, CO2 = 0.030961, H2O = 0.297328, H2 = 0.022617, N2 = 0.006663 }
temperatures = [1150.0, 1250.0, 1350.0]
oxygen = [0.03, 0.08, 0.15]
equivalence_ratios = [0.7, 0.85, 1.4]
recirculation = [0.1, 0.3]
[compare.check]
equilibrium_temperature = 20.0
burnout_factor = 1.5
burnout_min_temperature = 1100.0
```

```sh
foehn chemistry compare examples/cases/chemistry/compare_fuel_gas_refit_holdout.toml
```

Judge the lean and stoichiometric states by the burnout ratio, and the rich ones by `end_temperature` minus `equilibrium_temperature` against the same distance of the reference: a rich burnout time measures a slow approach to a rich equilibrium and jumps between neighbouring states.

**Fit your own.** `tools/data/fuel_gas_refit.py` fits the CO oxidation (rate constant, activation energy, O2 and H2O orders) and, with `--shift`, a water-gas shift pair, to GRI-Mech 3.0 over the matrix of `compare_fuel_gas_mechanisms.toml`. It writes the reverse steps from K_c and calls `foehn chemistry compare` once per try (about 4 s on 2 threads; a few hundred tries):

```sh
python3 tools/data/fuel_gas_refit.py --foehn target/release/foehn --shift --h2o-order 0 --evaluations 200
python3 tools/data/fuel_gas_refit.py --foehn target/release/foehn --shift --h2o-order 0 --evaluations 0 \
    --start 7.1913 2.3221 0.9831 0 0.7603 9.3498 --write     # the numbers of the built-in mechanism
```

Edit `CASE` in the script to fit another fuel or matrix. Keep the reverse steps from K_c (the script does) and keep orders non-negative for species that can vanish: the kernel regularises orders below 1 so that the rate goes to zero with the concentration.

[Gallery 406u](../gallery/species.md#fuel-gas-refit).

---

<a id="real-gas-mixture"></a>
## 540. Give a species mixture a real-gas equation of state

**One key.** At several megapascals a heavy vapour is far from an ideal gas:
n-dodecane at 700 K and 6 MPa is twice as dense as p M/(R T) says. The
Peng-Robinson equation of state gives the mixture its density, its
enthalpy and its c_p:

```toml
[fluid]
material = "gas"                       # any ideal gas; the mixture replaces it
operating_pressure = 6.0e6

[energy]
density = "variable"

[species]
names = ["NC12H26", "N2"]
properties = "mixture"                 # the default with a variable density
equation_of_state = "peng-robinson"    # default "ideal-gas"
# k_ij = { "NC12H26-N2" = 0.205 }      # the default of this pair
```

- **Species**: N2, O2, CO2, H2O, AR and NC12H26 (n-dodecane), at most six.
- **The gas stays one phase.** The mixture takes the vapour root. Keep the
  streams above the critical mixing temperature (651 K for n-dodecane and
  nitrogen at 6 MPa), or bring the fuel in as a spray, whose surface then
  has the same equation of state
  (`[spray.evaporation] equilibrium = "peng-robinson"`).
- The low-Mach solver at a constant pressure level only: the all-speed form,
  chemistry, fog and volume sources are refused.
- Viscosity and conductivity stay those of the dilute gas mixture.
- The scalars cost about three times as much, a whole run about twice.
- **Start a dense jet as a steady run.** The sudden start in time of a jet
  16 times denser than the gas in front of it diverges within the outer
  iterations of a step, with the second-order transport of the species and
  the energy; smaller steps and relaxation do not cure it. If you need the
  start, take `[solver.scalar] scheme = "upwind"` and `[solver.energy]
  scheme = "upwind"` with `outer_iterations = 20`. A spray is not concerned:
  its vapour enters the gas gradually.

Compare with the ideal gas in one line, and check the feature in one command:

```bash
target/release/foehn flow examples/cases/flow/fuel_jet_supercritical.toml --set species.equation_of_state=ideal-gas
python3 tools/check/real_gas_mixture.py
```

See the [gallery entry](../gallery/species.md#real-gas-mixture).
<a id="reacting-afterburner"></a>
## 538. Burn fuel in a duct with a supersonic nozzle: an afterburner, a ramjet, a burner with a choked exit

**When.** Slow flow with a flame and a nozzle that chokes, in one steady
run ([gallery 538](../gallery/species.md#reacting-afterburner)).

**How.** Copy `examples/cases/flow/afterburner.toml`. What matters:

```toml
[energy]
density = "compressible"         # one solver from Mach 0.1 to the plume

[compressible]
flux = "hybrid"
blending_threshold = 0.001

[species]
names = ["CH4", "O2", "CO", "CO2", "H2O", "AR", "N2"]   # the balance gas last
properties = "mixture"

[chemistry]
mechanism = "westbrook-dryer-2"
interaction = "edm"
min_temperature = 800.0          # no reaction in the cold air outside
edm = { kinetic_limit = false }  # mixing alone sets the rate

[boundary.exhaust]
type = "total-pressure-inlet"    # the state behind the turbine

[boundary.fuel]
type = "mass-flow-inlet"         # fuel is metered, whatever the pressure
```

Mind:

- **Start hot.** The eddy dissipation model needs products to burn: start
  the pipe behind the flame holders with burnt gas (expressions of x in
  `[initial]`, `[energy] initial` and `[species] initial`), and the
  pressure and velocity with the rough course of the nozzle.
- **With or without the Arrhenius cap.** With it (the default) the
  two-step scheme goes out in the wakes at 1000 K, because its ignition is far
  too slow there. Without it the model cannot tell you whether a flame
  holds: that takes the partially stirred reactor and a detailed scheme.
- **The wakes.** Look at the fuel in the wake of the flame holder: far
  above the stoichiometric 5.5 % (in air) it is too rich and stays cold.
  Move the fuel sideways, not up.
- **Compare at the same air flow.** At a fixed pressure and throat the
  mass flow falls with 1/√T₀ and the thrust hardly changes when the flame
  is lit. Close the throat for the unlit run (`--throat` of the mesh
  script): area ratio ≈ √(T₀ unlit/T₀ lit), less the fuel.
- **A finer mesh does not start from this rough guess**: with 80 cells
  across the pipe the jet that opens broke down on its axis. Start it from the
  result of the coarser mesh ([recipe 403h](energy.md#start-from-coarse)).

**Check it.** `python3 -m tools.plot.afterburner --check LIT UNLIT` prints
mass flow, total temperature, thrust, the share of the heat released and
the balances of carbon and heat; `python3 tools/check/all_speed.py --only
afterburner` runs both cases and judges them.

[Gallery 538](../gallery/species.md#reacting-afterburner).
