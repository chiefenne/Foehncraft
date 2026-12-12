# Chemistry cases (`examples/cases/chemistry/`)

Part of the [Case catalogue](../cases.md): reactor case files of the gas-phase chemistry (steam furnace stage SF2) and the one-dimensional flamelets and flamelet tables of the hydrogen-first reacting flows (stage H2). Run with `foehn chemistry reactor <file>`, `foehn chemistry equilibrium <file>`, `foehn chemistry flamelet <file>` or `foehn chemistry table <file>`; each case checks its own result (`[reactor.check]`, `[flamelet.check]`, `[table.check]`) and exits with 2 when a band is not met.

## Contents

- [Reactor cases](#reactor-cases)
- [Reactor case-file keys](#reactor-case-file-keys)
- [Flamelet cases](#flamelet-cases)
- [Flamelet case-file keys](#flamelet-case-file-keys)
- [Table cases](#table-cases)
- [Table case-file keys](#table-case-file-keys)
- [Mechanism comparison cases](#compare-cases)
- [Fuel surrogate cases](#fuel-cases)
- [Fuel particle cases](#fuel-particle-cases)
- [Reduced bed cases](#bed-cases)

<a id="reactor-cases"></a>
## Reactor cases

| File | Mechanism | What it is | Discussed in |
|---|---|---|---|
| `chemistry/reactor_methane_air_gri30.toml` | GRI-Mech 3.0 (53 species, 325 reactions) | stoichiometric methane and air at 1 atm from 1400 K: ignition after 3.4 ms, end state 4·10⁻⁵ K and 4·10⁻⁹ (mole fraction) from the Gibbs equilibrium at 2697.7 K, element drift 2·10⁻¹³; 0.4 s | [gallery 289](../gallery/species.md#gas-chemistry), [recipe 289](../recipes/species.md#gas-chemistry) |
| `chemistry/reactor_methane_air_jl4.toml` | Jones & Lindstedt 1988 (4 steps) | the same mixture: ignition after 8 µs (a global mechanism has no induction chemistry), end state at the equilibrium of its eight species, 2816.9 K | [gallery 289](../gallery/species.md#gas-chemistry) |
| `chemistry/reactor_methane_air_wd2.toml` | Westbrook & Dryer 1981 (2 steps) | the same mixture: ends at 3164 K, 277 K above the equilibrium of its species, because its reverse CO step is an Arrhenius rate of its own and not the equilibrium constant (a flaw of the mechanism) | [gallery 289](../gallery/species.md#gas-chemistry) |
| `chemistry/reactor_hydrogen_air_konnov.toml` | konnov-h2, Lund NH₃ model (11 species, 39 reactions) | stoichiometric hydrogen and air at 1 atm from 1000 K: ignition after 0.207 ms (a regression band, no measurement), end state at the equilibrium at 2689.5 K, element drift 10⁻¹³ | [gallery hydrogen-flames-h0](../gallery/species.md#hydrogen-flames-h0) |
| `chemistry/reactor_ammonia_hydrogen_air_konnov.toml` | konnov-nh3, Lund NH₃ model (35 species, 346 reactions, 13 PLOG) | a stoichiometric blend of 60 % NH₃ and 40 % H₂ with air at 10 atm from 1400 K: ignition after 36 µs (regression band), end state at the equilibrium at 2842.9 K with its NO | [gallery hydrogen-flames-h0](../gallery/species.md#hydrogen-flames-h0), [recipe hydrogen-flames-h0](../recipes/species.md#hydrogen-flames-h0) |
| `chemistry/reactor_fuel_surrogate_gri30.toml` | GRI-Mech 3.0 | the gas surrogate of a generic refuse-derived fuel (gallery 406d) with air at φ = 0.8 and 850 °C (step 35, BFB-2b): ignition after 60 ms (regression band), end state 4·10⁻⁵ K from the equilibrium at 2447.7 K, element drift 10⁻¹³ | [gallery 406e](../gallery/species.md#fuel-gas-mechanisms) |

<a id="reactor-case-file-keys"></a>
## Reactor case-file keys

| Key | Type | Default | Meaning |
|---|---|---|---|
| `reactor.mechanism` | string | – | a built-in mechanism (`gri30`, `westbrook-dryer-2`, `jones-lindstedt-4`) or a YAML mechanism file (D103, the Cantera format), relative to the case file |
| `reactor.pressure` | Pa | 101325 | the constant pressure |
| `reactor.temperature` | K | – | the start temperature |
| `reactor.end_time` | s | – | the time to integrate |
| `reactor.mole_fractions` | table | – | the mixture by mole fractions (normalised; a species left out is 0) … |
| `reactor.mass_fractions` | table | – | … or by mass fractions … |
| `reactor.equivalence_ratio` | number | – | … or the fuel/oxidiser ratio over the stoichiometric one, with `fuel` and `oxidiser` (mole fractions) |
| `reactor.samples` | integer | 2000 | output times after the start |
| `reactor.spacing` | `linear`, `log` | `linear` | output times evenly in t, or evenly in log t from `end_time`/10⁶ |
| `reactor.integrator.rtol` | number | 1e-6 | relative tolerance of RODAS3 |
| `reactor.integrator.atol` | number | 1e-12 | absolute tolerance of the mass fractions |
| `reactor.integrator.atol_temperature` | K | 1e-6 | absolute tolerance of the temperature |
| `reactor.integrator.max_steps` | integer | 100000 | steps of one output interval before CHM002 |
| `reactor.check.temperature_difference` | K | – | the largest \|T_end − T_eq\| |
| `reactor.check.mole_fraction_difference` | number | – | the largest \|x_end − x_eq\| of any species |
| `reactor.check.equilibrium_temperature` | [K, K] | – | the range of the equilibrium temperature at the start enthalpy |
| `reactor.check.ignition_delay` | [s, s] | – | the range of the ignition delay (the time of the largest dT/dt) |
| `reactor.check.element_drift` | number | – | the largest relative change of an element mass |

<a id="flamelet-cases"></a>
## Flamelet cases

One-dimensional laminar flames, `foehn chemistry flamelet <file>` (stage H2); the profile goes to `output/<case name>/flamelet.csv`.

| File | Mechanism | What it is | Discussed in |
|---|---|---|---|
| `chemistry/flamelet_hydrogen_air_konnov.toml` | konnov-h2 | the freely propagating stoichiometric hydrogen–air flame at 298 K, 1 atm, mixture-averaged diffusion with Soret: 2.098 m/s (measured 2.11 ± 0.11 m/s; in the cells of the flow solver 2.093 m/s); band [2.00, 2.22] m/s, element drift below 10⁻⁶; seconds | [gallery hydrogen-flamelet-tables-h2](../gallery/species.md#hydrogen-flamelet-tables-h2), [recipe hydrogen-flamelet-tables-h2](../recipes/species.md#hydrogen-flamelet-tables-h2) |
| `chemistry/flamelet_hydrogen_air_phi04_konnov.toml` | konnov-h2 | the lean flame at φ = 0.4, the planar reference of the cellular flame: 0.2046 m/s (0.2044 m/s in the cells of the flow solver with balanced splitting) | [gallery hydrogen-flamelet-tables-h2](../gallery/species.md#hydrogen-flamelet-tables-h2) |
| `chemistry/flamelet_hydrogen_air_phi05_konnov.toml` | konnov-h2 | the lean flame at φ = 0.5 of the flashback tube (stage H7): 0.4739 m/s, thermal thickness 0.430 mm, the thermal diffusivity of the fresh gas 31.9 mm²/s and the critical velocity gradient of boundary layer flashback S_L²/(10 α) = 705 1/s; band [0.452, 0.500] m/s (the same flame in the cells of the flow solver, 0.476 m/s at a zero time step, within 5 %); seconds | [gallery hydrogen-flashback-h7](../gallery/species.md#hydrogen-flashback-h7), [recipe hydrogen-flashback-h7](../recipes/species.md#hydrogen-flashback-h7) |
| `chemistry/flamelet_ammonia_air_konnov.toml` | konnov-nh3 | the freely propagating stoichiometric ammonia–air flame at 298 K, 1 atm, mixture-averaged (stage F2): 7.38 cm/s against the measured 6 to 7 cm/s (band 5 to 8 cm/s); about a minute | [gallery flamelet-heat-loss-f1](../gallery/species.md#flamelet-heat-loss-f1) |
| `chemistry/flamelet_ammonia_hydrogen_air_konnov.toml` | konnov-nh3 | the stoichiometric flame of 60 % ammonia and 40 % hydrogen (by volume) in air (stage F2): 28.1 cm/s against about 35 cm/s measured (band ±20 %, at its lower edge); 41 s | [gallery flamelet-heat-loss-f1](../gallery/species.md#flamelet-heat-loss-f1) |

<a id="flamelet-case-file-keys"></a>
## Flamelet case-file keys

| Key | Type | Default | Meaning |
|---|---|---|---|
| `flamelet.mechanism` | string | – | a built-in mechanism or a YAML mechanism file |
| `flamelet.kind` | `free`, `counterflow-premixed`, `counterflow-diffusion` | `free` | a freely propagating premixed flame, a fresh mixture against its burnt products, or fuel against oxidiser |
| `flamelet.pressure` | Pa | 101325 | the pressure |
| `flamelet.fuel`, `flamelet.oxidiser` | table | – | the streams (mole fractions) |
| `flamelet.equivalence_ratio` | number | – | premixed flames: the fresh mixture |
| `flamelet.temperature` | K | – | premixed flames: the fresh mixture |
| `flamelet.fuel_temperature`, `flamelet.oxidiser_temperature` | K | – | diffusion flames: the streams |
| `flamelet.strain_rate` | 1/s | – | counterflow flames: the global strain rate |
| `flamelet.width` | m | 0.02 | the domain |
| `flamelet.speed_guess` | m/s | 0.5 | free flames: the first guess of the speed |
| `flamelet.transport` | `mixture-averaged`, `unity-lewis` | `mixture-averaged` | species diffusion |
| `flamelet.soret` | bool | false | thermal diffusion of H and H₂ (mixture-averaged only) |
| `flamelet.convection` | `central`, `upwind` | `central` | second order (solved upwind first, then central on the refined grid) or first order |
| `flamelet.grid.points`, `.slope`, `.curve`, `.ratio`, `.max_points` | | 24, 0.05, 0.1, 3, 800 | the first grid and its refinement |
| `flamelet.rtol` | number | 1e-5 | the relative tolerance of the Newton norm |
| `flamelet.check.flame_speed`, `.consumption_speed`, `.max_temperature` | [lo, hi] | – | bands of the result (m/s, m/s, K) |
| `flamelet.check.element_drift` | number | – | the largest relative element drift (premixed) |

<a id="table-cases"></a>
## Table cases

Flamelet tables, `foehn chemistry table <file>` (stage H2): the header goes to `output/<case name>/table.json`, the values next to it as `table.bin`; a flow reads them with `[chemistry] interaction = "table"`.

| File | Mechanism | What it is | Discussed in |
|---|---|---|---|
| `chemistry/table_hydrogen_premixed_konnov.toml` | konnov-h2 | a premixed hydrogen–air table (FGM) from 8 freely propagating flamelets, φ 0.4 to 3, mixture-averaged with Soret, C = Y_H2O: a flame of C alone with the table burns within 0.09 % of each flamelet (band 3 %); 33 s on 4 cores. Read by `flow/flame_hydrogen_air_phi04_table.toml` | [gallery hydrogen-flamelet-tables-h2](../gallery/species.md#hydrogen-flamelet-tables-h2), [recipe hydrogen-flamelet-tables-h2](../recipes/species.md#hydrogen-flamelet-tables-h2) |
| `chemistry/table_hydrogen_nitrogen_konnov.toml` | konnov-h2 | a diffusion table of the DLR H3 fuel (50 % H₂, 50 % N₂ by volume) against air from counterflow flamelets at strain rates from 10 1/s to extinction, unity Lewis number, beta PDFs over the segregations of Z and C: 1898 K at 10 1/s to 1290 K at 5750 1/s, extinguished at 6000 1/s; 15 s, 13 MB. Read by `flow/jet_flame_hydrogen_table.toml` | [gallery hydrogen-flamelet-tables-h2](../gallery/species.md#hydrogen-flamelet-tables-h2) |
| `chemistry/table_hydrogen_nitrogen_nox_konnov.toml` | konnov-nh3 | the diffusion table of the DLR H3 fuel with the hydrogen–ammonia mechanism (35 species, the thermal, N₂O and NNH routes of NO) and the production and destruction of NO of every flamelet point (`transported_species = ["NO"]`, stage H4): the same flamelets as konnov-h2 (1898.2 K at 10 1/s, extinguished between 5750 and 6000 1/s); 4 minutes on 4 cores. Read by `flow/jet_flame_hydrogen_nox_table.toml` | [gallery hydrogen-nitric-oxide-h4](../gallery/species.md#hydrogen-nitric-oxide-h4) |
| `chemistry/table_hydrogen_stretched_konnov.toml` | konnov-h2 | a lean premixed table with a stretch axis, φ 0.4 to 0.8 at Karlovitz numbers 0.3, 1 and 3: the consumption speed of φ 0.4 rises to about 1.1, 1.5 and 1.9 times S_L; about 8 minutes (CI skips it) | [gallery hydrogen-flamelet-tables-h2](../gallery/species.md#hydrogen-flamelet-tables-h2) |
| `chemistry/table_hydrogen_swirl_burner_konnov.toml` | konnov-nh3 | the premixed table of the TU Delft swirl burner on hydrogen (stage H5, D469): φ 0.4 to 1 with fresh gas at 293 K, Karlovitz 1 and 3, mixture-averaged with Soret, C = Y_H2O, the production and destruction of NO (`transported_species`); φ 0.62: S_L 0.847 m/s, 1874 K; about 65 minutes on one core (a flamelet at Ka 0.3 would take about 25 minutes of its own; CI skips it). Read by `flow/swirl_burner_hydrogen_tud.toml` | [gallery hydrogen-swirl-burner-h5](../gallery/species.md#hydrogen-swirl-burner-h5), [recipe hydrogen-swirl-burner-h5](../recipes/species.md#hydrogen-swirl-burner-h5) |
| `chemistry/table_hydrogen_heat_loss_konnov.toml` | konnov-h2 | a lean premixed hydrogen–air table, φ 0.4 to 0.6, with eight heat-loss levels η from 0 to 1 (stage F1): six burner-stabilised flamelets per φ at 0.7 to 0.07 of ρ_u S_L (φ 0.5: 1644 K adiabatic, 1248 K at the lowest flux), past them the composition frozen and the sources faded to zero at η = 1; the largest source of C at φ 0.5 falls from 188 (η 0) to 111, 58, 18, 4.8 kg/(m³ s) and to 0; 88 s on one core. Read by `flow/slot_flame_hydrogen_cooled_wall.toml` | [gallery flamelet-heat-loss-f1](../gallery/species.md#flamelet-heat-loss-f1), [recipe flamelet-heat-loss-f1](../recipes/species.md#flamelet-heat-loss-f1) |
| `chemistry/table_ammonia_hydrogen_heat_loss_konnov.toml` | konnov-nh3 | the premixed table of the 60/40 ammonia–hydrogen blend, φ 0.8 to 1.2, with the same heat-loss levels and the production and destruction of NO (stages F1, F2): S_L 0.186 to 0.302 m/s, fuel NO of the flamelets; 35 flamelets (five free, thirty burner-stabilised), a flame of C alone within 0.045 % of each free one; 31 minutes on one core (CI skips it). Read by `flow/slot_flame_ammonia_hydrogen_cooled_wall.toml` | [gallery flamelet-heat-loss-f1](../gallery/species.md#flamelet-heat-loss-f1), [recipe flamelet-heat-loss-f1](../recipes/species.md#flamelet-heat-loss-f1) |

<a id="table-case-file-keys"></a>
## Table case-file keys

| Key | Type | Default | Meaning |
|---|---|---|---|
| `table.mechanism` | string | – | a built-in mechanism or a YAML mechanism file |
| `table.kind` | `premixed`, `diffusion` | `premixed` | flamelet-generated manifold from freely propagating flamelets, or counterflow diffusion flamelets |
| `table.pressure` | Pa | 101325 | the pressure |
| `table.fuel`, `table.oxidiser` | table | – | the streams (mole fractions) |
| `table.fuel_temperature`, `table.oxidiser_temperature` | K | – | the streams |
| `table.progress_variable` | table | – | the weights of C = Σ w_k Y_k |
| `table.equivalence_ratios` | list | – | premixed: the flamelets |
| `table.strain_rates` | list, 1/s | – | diffusion: the flamelets, ascending; past the last burning one the extinction is bisected |
| `table.karlovitz` | list | [] | premixed: the stretch axis, Ka = a δ_L/S_L |
| `table.progress_points` | integer | 51 | points of the C axis |
| `table.mixture_fraction_points` | integer | 61 | diffusion: points of the Z axis |
| `table.end_points` | integer | 6 | premixed: points between the oxidiser and the leanest flamelet and between the richest one and the fuel |
| `table.mixture_fraction_segregation`, `table.progress_segregation` | list | [] | turbulent tables: the segregations (variance over its largest value) of the beta-PDF integrals |
| `table.width` | m | 0.02 | the flamelets' domain (diffusion: at the first strain rate, scaled by (a_first/a)^½) |
| `table.transport`, `table.soret`, `table.grid` | | as `[flamelet]` | the flamelets' transport and grid |
| `table.transported_species` | list | [] | species too slow to follow the flamelets (stage H4, `["NO"]`): the table also holds their production and destruction (kg/m³/s, `production_<name>`, `destruction_<name>`), each from the reactions that make and use the species at the flamelet's state, Favre-integrated over the PDFs like the source of C; a flow carries them by `[chemistry] transported` |
| `table.heat_loss` | list | [] | the heat-loss levels η of a non-adiabatic table (stage F1), from 0 (adiabatic) ascending to at most 1, at most 20: a state at level η has given up the share η of the sensible enthalpy of its adiabatic node above `floor_temperature`, h = h_ad − η (h_ad − h(Y_ad, T_floor)). Premixed tables take the states of burner-stabilised flamelets between the adiabatic flame and the coolest of them, linear in η at each progress; past the coolest one (diffusion tables: past the adiabatic node) the composition freezes, the enthalpy runs on to that of the frozen mixture at the floor temperature at η = 1, and the sources (ω̇_C, the heat release, the production and destruction of the transported species) fade linearly to zero at η = 1. A flow reads the levels with `[chemistry] enthalpy_deficit`. The table gets a sixth axis `heat_loss`; a table without it reads as η = [0] |
| `table.burner_flux_ratios` | list | 0.7, 0.45, 0.3, 0.2, 0.12, 0.07 | premixed with `heat_loss`: the mass fluxes of the burner-stabilised flamelets of each φ as fractions of ρ_u S_L of its free flame, descending in (0, 1), at most 12; the lower the flux, the closer the flame sits to the burner and the more heat it gives to it |
| `table.floor_temperature` | K | the colder stream | the temperature of a state at η = 1 |
| `table.check.fgm_flame_speed` | number | – | premixed: the largest relative difference of a flame of C alone from its flamelet |

<a id="compare-cases"></a>
## Mechanism comparison cases

Mechanisms against a detailed reference over a matrix of 0D reactors, `foehn chemistry compare <file>` (step 35, BFB-2b); one row per state and mechanism goes to `output/<case name>/compare.csv`.

| File | Mechanisms | What it is | Discussed in |
|---|---|---|---|
| `chemistry/compare_fuel_gas_mechanisms.toml` | gri30 (reference), jones-lindstedt-4, jones-lindstedt-oxy, westbrook-dryer-oxy-h2 | the gas surrogate of a generic refuse-derived fuel over 900–1400 K, 2–21 % O₂, φ 0.5–2 and 0–40 % flue gas (216 states, about 20 s): the equilibrium temperature within 20 K up to 5 % O₂ (92 K in air); the CO burnout within a factor 1.5 of GRI-Mech 3.0 in 9, 5 and 19 of 123 states (an open gap, reported) | [gallery 406e](../gallery/species.md#fuel-gas-mechanisms) |
| `chemistry/compare_fuel_gas_refit.toml` | gri30 (reference), westbrook-dryer-oxy-h2, fuel-gas-gri-refit | our own fit of the CO burnout (BFB-2d) over the 216 states of the fit: CO burnout within a factor 1.5 of GRI-Mech 3.0 in 55 of the 96 lean and stoichiometric states from 1100 K (westbrook-dryer-oxy-h2: 19), median ratio 1.15; rich end states within 12 K of GRI-Mech 3.0 (about 50 s on 4 cores) | [gallery 406u](../gallery/species.md#fuel-gas-refit) |
| `chemistry/compare_fuel_gas_refit_holdout.toml` | the same | the hold-out check between the fit points: 1150–1350 K, 3–15 % O₂, φ 0.7, 0.85 and 1.4, 10 and 30 % flue gas (54 states, about 15 s): 25 of 36 lean states within 1.5× (westbrook-dryer-oxy-h2: 6), median ratio 1.10 | [gallery 406u](../gallery/species.md#fuel-gas-refit) |

| Key | Type | Default | Meaning |
|---|---|---|---|
| `compare.reference` | string | – | the reference mechanism (built-in or a file) |
| `compare.mechanisms` | [string] | – | the mechanisms judged against it |
| `compare.pressure` | Pa | 101325 | the constant pressure |
| `compare.end_time` | s | – | the time of every reactor |
| `compare.fuel` | table | – | the fuel by mole fractions |
| `compare.temperatures` | [K] | – | the start temperatures |
| `compare.oxygen` | [number] | – | the O₂ mole fractions of the oxidiser |
| `compare.equivalence_ratios` | [number] | – | fuel over oxidiser against the stoichiometric ratio |
| `compare.recirculation` | [number] | [0] | the share of the oxidiser's diluent that is flue gas (the rest N₂) |
| `compare.flue_gas` | table | complete products with air at φ = 1 | the flue gas by mole fractions |
| `compare.samples` | integer | 400 | output times of each reactor, evenly in log t |
| `compare.check.equilibrium_temperature` | K | – | the band of \|T_eq − T_eq,ref\| |
| `compare.check.burnout_factor` | number | – | the band of the CO burnout time (from the CO peak) over the reference |
| `compare.check.burnout_min_temperature` | K | – | the burnout band from this start temperature on |

<a id="fuel-cases"></a>
## Fuel surrogate cases

A solid fuel written as an equivalent gas, `foehn fuel surrogate <file> [--toml FILE]` (step 35, BFB-2a, `examples/cases/fuel/`).

| File | What it is | Discussed in |
|---|---|---|
| `fuel/surrogate_generic_rdf.toml` | a generic refuse-derived fuel over the species of `westbrook-dryer-oxy-h2`: the volatiles closing C, H, O and the heating value exactly (16.31 MJ/kg as received), and the gas at the surface of a bubbling bed at 850 °C (0.6 kg/s of fuel, 2.2 kg/s of air: 2.738 kg/s carrying 6.87 MW, 0.39 MW to the bed) | [gallery 406d](../gallery/species.md#fuel-surrogate) |

| Key | Type | Default | Meaning |
|---|---|---|---|
| `fuel.name`, `fuel.mechanism` | string | – | the fuel's name and the mechanism whose species the gas is written in |
| `fuel.measured.basis` | `dry`, `as-received` | – | the basis of the ultimate analysis, ash and volatile matter |
| `fuel.measured.ultimate` | table | – | mass % of C, H, O, N, S, Cl |
| `fuel.measured.ash`, `moisture`, `volatile_matter`, `fixed_carbon` | mass % | fixed carbon by difference | the proximate analysis (moisture of the fuel as received) |
| `fuel.measured.heating_value` | MJ/kg | – | with `heating_value_kind` (`lower`, `higher`) and `heating_value_basis` |
| `fuel.assumed.volatiles` | [string] | CH4, CO, CO2, H2, H2O | the volatile species |
| `fuel.assumed.ratios` | table | – | molar ratios `"A/B"`, one per species beyond four |
| `bed.boundary` | string | `bed` | the boundary of the bed surface in the fragment |
| `bed.measured.fuel_mass_flow`, `temperature`, `fluidising_mass_flow`, `fluidising_temperature`, `fluidising_mole_fractions` | kg/s, K | air | the bed's operating point |
| `bed.assumed.char_burnt`, `char_to_co`, `volatiles_burnt`, `residue_specific_heat` | – | –, –, 0, 1000 J/(kg K) | what burns in the bed and the heat the ash takes |

<a id="fuel-particle-cases"></a>
## Fuel particle cases

One converting solid fuel particle in a frozen gas, `foehn fuel particle <file> [--csv FILE]` (step 35, BFB-5, `examples/cases/fuel/`): drying, devolatilisation and char conversion on the shared kernel `solid_fuel` (D462). The `[fuel]` table is that of the surrogate cases; the particle holds the fuel's moisture, volatile matter, fixed carbon (as char) and ash.

| File | What it is | Discussed in |
|---|---|---|
| `fuel/particle_generic_rdf.toml` | a 1 mm particle of the generic refuse-derived fuel fed at 20 °C into flue gas at 850 °C with 5 % O₂, walls at 900 °C: dry at 0.25 s, 95 % of the volatiles at 0.77 s, char burnout at 25 s; mass, elements and energy closed to 10⁻¹⁵ | [gallery 406k](../gallery/species.md#fuel-particle) |
| `fuel/particle_tga_three_components.toml` | a thermogravimetric ramp of the same fuel, 10 K/min in nitrogen, with three parallel pseudo-components (hemicellulose-, cellulose- and plastics-like; generic constants): DTG peaks near 290, 345 and 450 °C | [gallery 406k](../gallery/species.md#fuel-particle) |

| Key | Type | Default | Meaning |
|---|---|---|---|
| `particle.diameter`, `density`, `temperature` | m, kg/m³, K | – | the particle at the start |
| `particle.start.water`, `volatiles`, `char`, `ash` | mass fractions | the fuel as received | other start fractions (a dry fuel, a char particle), summing to 1 |
| `particle.emissivity` | – | 0.9 | grey emissivity of the surface |
| `particle.swelling` | – | 1 | diameter after / before the devolatilisation |
| `particle.burning_mode` | 0 … 1 | 1 | α of d ∝ (m/m₀)^(α/3) while the char burns: 0 constant diameter, 1 shrinking at constant density |
| `particle.specific_heat.water`, `volatiles`, `char`, `ash` | J/(kg K) | 4186, 1500, 1000, 1000 | specific heats of the constituents |
| `particle.drying.model` | `thermal`, `kinetic`, `diffusion` | `thermal` | heat-transfer limit at the evaporation temperature; first-order rate; mass transfer from a wet surface |
| `particle.drying.temperature`, `rate` | K, Arrhenius | boiling point at the gas pressure, – | the evaporation temperature; the rate of `kinetic` |
| `particle.devolatilisation.rate` | Arrhenius | – | one first-order step into the surrogate gas |
| `particle.devolatilisation.fractions` | [{share, pre_exponential, activation_energy}] | – | up to 6 parallel first-order fractions |
| `particle.devolatilisation.routes` | [{pre_exponential, activation_energy, char_yield, products}] | – | two competing routes (Kobayashi et al. 1977); a route that forms char needs its own `products` (mass fractions over species of the mechanism) |
| `particle.char.oxidation` | Arrhenius, kg/(m² s Pa) | – | apparent char oxidation per external surface and O₂ partial pressure |
| `particle.char.co_co2` | Arrhenius | 2500 exp(−51.8 kJ/mol/(R T)) | the molar ratio CO/CO₂ at the surface (Arthur 1951) |
| `particle.char.gasification_co2`, `gasification_h2o` | Arrhenius, kg/(m² s Pa) | off | char gasification by CO₂ and H₂O |
| `gas.temperature`, `pressure`, `mole_fractions` | K, Pa, table | –, 101 325, – | the frozen gas (species of the mechanism) |
| `gas.slip` | m/s | 0 | gas speed relative to the particle (Ranz–Marshall Nu and Sh) |
| `gas.radiation_temperature`, `incident_radiation` | K, W/m² | the gas temperature | black surroundings, or the incident radiation G |
| `gas.properties` | table | mixture at the film temperature | fixed viscosity, conductivity, specific heat, density and `diffusivity` of O2, CO2, H2O |
| `run.end_time`, `output_interval`, `tolerance`, `max_inner` | s, s, –, – | –, –, 0.02, 10000 | the run and the step control of the kernel |
| `run.temperature.rate`, `hold` | K/s, K | – | a prescribed temperature ramp (TGA), held from `hold` on |

<a id="bed-cases"></a>
## Reduced bed cases

The reduced fluidized bed at its preset temperature, `foehn fuel bed <file> [--incident W/m2] [--toml FILE]` (step 35, BFB-6a, D463, `examples/cases/fuel/`): the surrogate case format (section [Fuel surrogate cases](#fuel-cases)) with `[bed.heat]`; the share of the volatiles burnt in the bed is solved, not given. A flow case couples it to the freeboard with `[bed]` ([flow cases](flow.md), `furnace_staged_bed_coupled.toml`).

| File | What it is | Discussed in |
|---|---|---|
| `fuel/bed_generic_rdf.toml` | the bed of the generic refuse-derived fuel (0.6 kg/s, air 2.2 kg/s at 200 °C) held at 850 °C, 6 m² of black surface under 130 kW/m², walls of 600 W/K to 300 °C: 0.214 of the volatiles burnt in the bed (bound 0.661 from the oxygen), 26.7 % of the heating value released in it, the balance closed to 4·10⁻¹⁷ | [gallery 406o](../gallery/species.md#bed-reduced), [recipe 406o](../recipes/species.md#bed-reduced) |

| Key | Type | Default | Meaning |
|---|---|---|---|
| `bed.heat.surface_area` | m² | no radiation | the bed surface for its radiation exchange (a coupled bed checks it against its boundary) |
| `bed.heat.emissivity` | – | 1 | grey emissivity of the bed surface (alone; a coupled bed takes the freeboard's radiation) |
| `bed.heat.incident_radiation` | W/m² | 0 | radiation from the freeboard (alone; the start value of a coupled bed) |
| `bed.heat.tubes`, `walls` | {conductance W/K, temperature K} | none | heat out as UA (T_bed − T) |
| `bed.heat.other` | W | 0 | any other heat out |
| `bed.assumed.volatiles_burnt` | – | solved | ignored by the bed model (a note says so) |

