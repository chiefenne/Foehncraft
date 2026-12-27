# Species and reacting flows

Part of the [Example gallery](../gallery.md): mixtures of ideal gases whose species are carried by the flow, the first stage (SF1) of the [development path to an industrial steam furnace](../assessments/steam-furnace-development-path.md). Gas-phase chemistry (SF2) reacts in a reactor (SF2a) and in the cells of a laminar flow (SF2b); turbulent flames burn with the eddy dissipation concept or model (SF3).

| # | Example | Stage | Feature |
|---|---|---|---|
| 278 | [A methane jet in a coflow of air, and binary diffusion against the exact solution](#species-transport) | SF1 | `[species]`, `names`, `closure`, `initial`, `diffusion`, `schmidt`, `lewis`, `turbulent_schmidt`, `properties`, `[boundary.<name>.species]`, fields `Y_<species>` |
| 289 | [Methane ignites in a constant-pressure reactor and ends at its chemical equilibrium](#gas-chemistry) | SF2a | `foehn chemistry reactor`, `foehn chemistry equilibrium`, `[reactor]`, `mechanism` (`gri30`, `westbrook-dryer-2`, `jones-lindstedt-4`, YAML files), `[reactor.integrator]`, `[reactor.check]` |
| 298 | [A laminar methane–air flame burns at the measured speed with GRI-Mech 3.0](#reacting-flow-cells) | SF2b | `[chemistry]`, `mechanism`, `min_temperature`, `[chemistry.integrator]`, `[chemistry.flame_speed]`, `chemistry.csv`, `[run] backend = "cuda"` |
| hydrogen-flames-h0 | [Hydrogen–air flames at the measured speed: the Lund mechanisms, mixture-averaged diffusion and the thermal diffusion of hydrogen](#hydrogen-flames-h0) | H0 (D430–D432) | `mechanism = "konnov-h2"`, `"konnov-nh3"` (PLOG rates), `[species] diffusion = "mixture-averaged"`, `soret`, the consumption speed with the burnt-side fuel |
| balanced-splitting | [Balanced splitting: a laminar flame that does not depend on the time step](#balanced-splitting) | D438 | `[chemistry] splitting = "balanced"`, `tools/check/chemistry_splitting.py` |
| hydrogen-cellular-flame-h1 | [A lean hydrogen flame breaks into cells: the thermodiffusive instability with chemistry in every cell](#hydrogen-cellular-flame-h1) | H1 (D430, D433) | a seeded 2D front, `fields_every`, `heat_release_rate`, the planar reference of the same numerics, `splitting = "balanced"` |
| hydrogen-flamelet-tables-h2 | [Hydrogen flamelet tables: a lean flame in seconds and the DLR H3 jet flame with a diffusion table](#hydrogen-flamelet-tables-h2) | H2 (D360, D364, D365, D433) | `foehn chemistry flamelet`, `foehn chemistry table`, `[table]`, `[chemistry] interaction = "table"`, `table`, `mixture_fraction`, `progress` |
| hydrogen-nitric-oxide-h4 | [Nitric oxide of a hydrogen jet flame, carried by its own equation with the flamelets' production and destruction](#hydrogen-nitric-oxide-h4) | H4 (D435) | `[table] transported_species`, `[chemistry] transported`, mechanism `konnov-nh3` in a table |
| hydrogen-lean-premixed-h5 | [A turbulent lean hydrogen slot flame: the stretch of the cells and the leading-point flame speed](#hydrogen-lean-premixed-h5) | H5 (D433) | `[chemistry] karlovitz`, `progress_source = "flame-speed"`, `[chemistry.turbulent_flame_speed]`, fields `karlovitz`, `turbulent_flame_speed` |
| hydrogen-flashback-h7 | [Lean hydrogen flashes back along a cold wall: the critical gradient of Lewis and von Elbe against a flame with chemistry in every cell](#hydrogen-flashback-h7) | H7 (D436) | `[output] derived = ["flashback"]`, `[output.flashback]`, fields `wall_velocity_gradient`, `flashback_margin`, `foehn chemistry flamelet` (fresh-gas diffusivity, critical gradient) |
| hydrogen-supersonic-h6 | [Supersonic hydrogen: the combustor of Burrows and Kurkov](#hydrogen-supersonic-h6) | H6 (D437) | `algorithm = "coupled"` with `[chemistry] interaction = "pasr"`, `total-pressure-inlet` of the fuel, `tools/check/supersonic_hydrogen.py` |
| hydrogen-swirl-burner-h5 | [Swirl in an axisymmetric wedge: the TU Delft swirl burner on pure hydrogen](#hydrogen-swirl-burner-h5) | H5 (D469) | swirl in `type = "wedge"` planes, `[mesh] wedge` (a 2D file mesh revolved), analytic `taylor-couette` with `axis`, `swirling-outflow`, `tools/check/hydrogen_swirl_burner.py` |
| flamelet-heat-loss-f1 | [Flames beside cooled walls: flamelet tables with heat-loss levels, and ammonia with hydrogen](#flamelet-heat-loss-f1) | F1, F2 (D360, D364) | `[table] heat_loss`, `burner_flux_ratios`, `floor_temperature`, `[chemistry] enthalpy_deficit`, field `heat_loss_level`, mechanism `konnov-nh3` with ammonia, `tools/check/flamelet_heat_loss.py` |
| 351 | [A piloted turbulent jet flame with the eddy dissipation concept and model](#turbulent-flames) | SF3 | `[chemistry] interaction` (`edc`, `edm`), `[chemistry.edc]`, `[chemistry.edm]`, `update_every`, `relaxation`, fields `heat_release_rate`, `fine_structure_fraction`, `fine_structure_time` |
| 406d | [A solid fuel as a gas: the surrogate of a generic refuse-derived fuel and the gas at the bed surface](#fuel-surrogate) | BFB-2a (D464) | `foehn fuel surrogate`, tool `fuel.surrogate`, `[fuel.measured]`, `[fuel.assumed] volatiles`, `ratios`, `[bed.measured]`, `[bed.assumed]`, `--toml` (FUE001) |
| 406e | [Global mechanisms for the gas of a solid fuel against GRI-Mech 3.0](#fuel-gas-mechanisms) | BFB-2b (D461) | `foehn chemistry compare`, tool `chemistry.compare`, `[compare]`, `[compare.check]`; mechanisms `westbrook-dryer-oxy`, `jones-lindstedt-oxy`, `westbrook-dryer-oxy-h2` |
| 406g | [A staged furnace burns the gas of a solid fuel](#furnace-reacting) | BFB-2c | the bed stream as a `mass-flow-inlet` with variable density, `[chemistry] interaction = "edm"` (and `edc`, `pasr`) over the fuel surrogate |
| 406k | [One solid fuel particle dries, releases its volatiles and burns its char](#fuel-particle) | BFB-5 (D462) | `foehn fuel particle`, tool `fuel.particle`, kernel `solid_fuel`, `[particle]`, `[particle.drying]`, `[particle.devolatilisation]` (`rate`, `fractions`, `routes`), `[particle.char]`, `[gas]`, `[run.temperature]` (FUE002), `tools/check/fuel_particle_bfb5.py` |
| 406o | [A reduced fluidized bed holds its preset temperature under a radiating freeboard](#bed-reduced) | BFB-6a (D463) | `foehn fuel bed`, tool `fuel.bed`, `[bed.heat]` (`surface_area`, `emissivity`, `incident_radiation`, `tubes`, `walls`, `other`), `[bed]` of a flow case (`file`, `boundary`, `every`, `tolerance`, `relaxation`), `bed.csv`, `result.json` `bed` (FUE003 to FUE005), `tools/check/bed_reduced_bfb6.py` |
| 406t | [The reacting furnace radiates to its membrane walls](#furnace-radiation) | BFB-3 (D460) | `[radiation]` with `[radiation.gas] composition = "local"`, `emissivity`, `surroundings` of the bed and the openings, `conserve = true`, `radiation_walls.csv`, `tools/check/furnace_radiation.py` |
| 406u | [Our own fit of the CO burnout to GRI-Mech 3.0](#fuel-gas-refit) | BFB-2d (D461) | mechanism `fuel-gas-gri-refit`, `tools/data/fuel_gas_refit.py`, `compare_fuel_gas_refit.toml` and its hold-out, `tools/check/fuel_gas_refit.py` |
| 540 | [A jet of supercritical fuel is twice as dense and colder than both streams: the Peng-Robinson mixture](#real-gas-mixture) | Spray A SA5 (D317) | `[species] equation_of_state = "peng-robinson"`, `k_ij`, `tools/check/real_gas_mixture.py` |
| 538 | [A reacting afterburner: from Mach 0.2 in the flame to Mach 3 in the plume in one run](#reacting-afterburner) | step 33 | `[energy] density = "compressible"` with `[species]` and `[chemistry]`, `edm = { kinetic_limit = false }`, `far-field`, `examples/meshes/afterburner.py`, `tools/plot/afterburner.py` |

---

<a id="species-transport"></a>
## 278. A methane jet in a coflow of air, and binary diffusion against the exact solution

<img src="../figures/gallery/species_coaxial_jet.png" alt="Three panels of an axisymmetric methane jet 300 mm long, mirrored about its axis: the methane mass fraction falls from 1 at the nozzle of radius 5 mm to about 0.55 at the far end as the jet widens; the density of the mixture is 0.65 kg/m³ in the jet core and 1.17 kg/m³ in the air around it; the speed is 1 m/s in the jet core and 0.2 m/s in the coflow. Bottom: along the axis the methane mass fraction stays at 1 for the first 50 mm and then falls, oxygen and nitrogen rise, and the density rises from 0.65 to 0.82 kg/m³." width="1200" height="960">

`species_coaxial_jet.toml` blows pure methane from a nozzle of radius
5 mm at 1 m/s into a coflow of air at 0.2 m/s, both at 300 K and
1 atm (Re = 590, laminar), on an axisymmetric wedge of 2°. The mixture has
three species: CH₄ and O₂ are transported, N₂ is the closure species,
Y_N2 = 1 − Y_CH4 − Y_O2 in every cell. The jet is isothermal, yet its
density varies by a factor of 1.8: ρ = p₀ M/(R T) with the molar mass of
the local mixture, 1/M = Σ Y_i/M_i, through the low-Mach variable density
of stage 7c. c_p, λ and μ are those of the local mixture: NASA-7
polynomials and kinetic theory (Chapman–Enskog with the collision
integrals of Neufeld et al. 1972, the Wilke and the Mathur mixing rules),
with the 53 species of GRI-Mech 3.0. Diffusion: ρ D_i = μ/Sc, Sc = 0.7.
The run converges in 154 outer iterations (9 s on one core). The carbon,
hydrogen, oxygen and nitrogen accounts of the ledger close to 6.4·10⁻⁹ of
their inflow (the solver tolerance 10⁻⁸).

<img src="../figures/gallery/species_binary_diffusion.png" alt="Mass fraction of methane in a slab 1 m long: the start cosine from 0.9 to 0.1 (dotted), the exact solution after 50 s (black line) from 0.74 to 0.26, the computed values on it (green circles), and nitrogen as one minus methane (grey squares)." width="800" height="440">

`species_binary_diffusion.toml` checks the transport against an exact
solution: CH₄ in N₂ at rest in a closed slab, Y_CH4 = 0.5 + 0.4 cos(πx) at
the start, D = 10⁻³ m²/s. The mode decays as exp(−Dπ²t); after 50 s with
BDF2 on 100 cells the error is 9.5·10⁻⁶ (L2), 1.3·10⁻⁵ at worst. The
closure fraction is 1 − Y_CH4 exactly, and the accounts of both species
and of C, H and N close to 10⁻¹⁹ kg/s.

**How it is built.** Each transported species is a scalar field `Y_<name>`
of the generic transport equation (D116), solved with the density of the
flow in its time term and its convection, so the device kernels of the
scalars (CPU and GPU, one source) and their path on several ranks carry
it. The convection is bounded by the vertex limiter (MLP, D237); the mass
fractions are never clipped after a solve. Once per outer iteration the
mixture is evaluated per cell and face from the new mass fractions and
temperature (`foehncraft_kernels::species`, a cell-local body with a
fixed summation order): it gives the face diffusivities of the species,
c_p, λ and μ of the energy equation and the flow, and the molar mass of
the density. The ledger (D119) gets an account per species and per
chemical element: convected and diffused mass per boundary, and the
continuity defect Σ Y_P (∇·ṁ)_P V_P that the non-conservative form of the
equation carries, so each account closes to the solver tolerance.

**What this version does not do.** No chemistry and no heat release
(SF2, SF3), no enthalpy flux of the species diffusion Σ h_i J_i in the
energy equation (it matters with heat release; zero in an isothermal
mixture), no mixture-averaged or multicomponent diffusion with a
correction velocity (differential diffusion of hydrogen, SF2h): every
species has a Schmidt or a Lewis number. One fluid region: no solids,
porous regions or several fluids with species (SPE002). On ranks the variable density (7c) and the MLP limiter are
refused, so a species case runs there with a constant density. The mixture is
evaluated on the host from the device fields once per outer iteration
(the same round trip as the property refresh of the energy equation); a
device kernel of it follows with the chemistry (SF2). The MLP limiter
lets smooth extrema of ε = 1 % of the range pass, so a mass fraction may
leave [0, 1] by a few 10⁻⁶ (the jet: −5.9·10⁻⁷ and 1 + 3·10⁻⁶); a sum
above 1 + 10⁻⁴ is warned about (SPE003). The ledger takes the
linear-upwind reconstruction without the clip of `bounded = true`.

**What is checked.** The exact decay of binary diffusion (L2 error below
10⁻⁴); the element accounts of the jet (below 10⁻⁶ of the inflow) and the
jet density p₀ M_CH4/(R T); pure-gas viscosities of N₂, O₂, CH₄, Ar, H₂
and CO₂ at 300 K within 3 % of measured values and conductivities within
5 %; air as a mixture (M, c_p, μ, λ); the enthalpy of formation of CH₄; the
binary diffusion coefficient of CH₄–N₂; the species case (constant density, mixture
properties) on 1 to 4 ranks bitwise equal to one rank; the refusals SPE001.

Files: `fields.vtkhdf` (`Y_CH4`, `Y_O2`, `density`), `line_axis.csv`,
`line_x50mm.csv`, `result.json` (`balance.last.ledger`: `species …`,
`element …`). [Recipe 278](../recipes/species.md#species-transport),
cases in the [catalogue](../cases/flow.md#species), images by
`python3 -m tools.plot.species_fields`.

---

<a id="gas-chemistry"></a>
## 289. Methane ignites in a constant-pressure reactor and ends at its chemical equilibrium

<img src="../figures/gallery/chemistry_reactor_traces.png" alt="Left: temperature against time on a log axis from 0.1 µs to 100 ms for stoichiometric methane and air from 1400 K at 1 atm. The four-step mechanism of Jones and Lindstedt rises at once and levels at 2817 K, the two-step mechanism of Westbrook and Dryer jumps at 0.34 ms to 3164 K, above its dashed equilibrium line at 2887 K, and GRI-Mech 3.0 ignites at 3.4 ms and settles on its equilibrium at 2698 K. Right: mole fractions of GRI-Mech 3.0 on log axes: methane and oxygen fall at ignition, water and carbon dioxide rise to 0.15 and 0.05, the radicals OH, H and O grow by six decades before ignition, and nitric oxide forms after it." width="1200" height="480">

`reactor_methane_air_gri30.toml` puts stoichiometric methane and air at
1 atm and 1400 K into the constant-pressure adiabatic reactor, the
chemistry of one cell without transport. With GRI-Mech 3.0 (53 species,
325 reactions with three-body, Lindemann and Troe fall-off rates, read from
its YAML file) the radical pool builds up for 3.4 ms, the mixture
ignites, and the state relaxes to the chemical equilibrium: at 100 ms the
temperature is 4·10⁻⁵ K and every mole fraction within 4·10⁻⁹ of the
Gibbs equilibrium at the same enthalpy and pressure (2697.7 K), and the
element masses have drifted by 2·10⁻¹³. The run takes 2 811 steps of the
stiff integrator and 0.38 s on one core. The two global mechanisms show
what they are for and what not: the four-step scheme of Jones & Lindstedt
(1988) ignites after 8 µs (it has no induction chemistry) and ends at the
equilibrium of its eight species, 120 K above that of GRI-Mech 3.0 because
it has no radicals and no dissociation; the two-step scheme of Westbrook &
Dryer (1981) ends at 3164 K, 277 K above the equilibrium of its own
species, because its reverse CO step (their eq. 11) is an Arrhenius rate
of its own and not the equilibrium constant. Global mechanisms predict
heat release and flame speed after calibration, not ignition delays or
end states; SF3 uses them only with that warning.

<img src="../figures/gallery/chemistry_ignition_map.png" alt="Colour map of the reactor temperature over time (log axis, 1 µs to 100 ms) and start temperature (1100 to 1900 K) for GRI-Mech 3.0: blue to green before ignition, a sharp front to dark red and red after it; the white dashed ignition delay line runs from 64 µs at 1900 K to 94 ms at 1150 K. At 1100 and 1125 K there is no ignition within 100 ms." width="1000" height="560">

The same reactor from 1100 to 1900 K in steps of 10 K: the ignition delay
falls from 94 ms at 1150 K to 64 µs at 1900 K, three decades in 750 K,
with the burnt temperature at 100 ms rising from 2610 K (1150 K, just after
ignition) to 2870 K (1900 K). Below 1150 K the
mixture does not ignite within 100 ms.

The adiabatic flame temperature of stoichiometric methane and air from
298.15 K is 2224.9 K by Gibbs minimisation over the 53 species (2226 K in
Turns 2012, with the JANAF data), with CO 0.9 %, NO 0.19 % and OH 0.29 %
by mole: `foehn chemistry equilibrium` or
[`equilibrium_methane_air.json`](../cases/tools.md).

**How it is built.** The rates are the gas-phase slice of the chemistry
program D120: a mechanism is read once into flat arrays (reactions,
species terms, third-body efficiencies, SI rate constants) and the kernel
`foehncraft_kernels::chemistry` evaluates the rates of progress
(modified Arrhenius, three-body, Lindemann and Troe fall-off, reverse
rates from the equilibrium constants of the NASA-7 data) and their
**analytic Jacobian** with respect to the mass fractions and the
temperature, including the dependence of the density and the
concentrations on them; it agrees with central differences to 10⁻¹¹ for
GRI-Mech 3.0. The reactor is integrated by the L-stable Rosenbrock method
RODAS3 (order 3, Sandu et al. 1997) with an embedded error estimate and
step control; its linear systems are solved by an LU factorisation with
partial pivoting in a fixed column order, so the result depends only on
the bits of the state: the kernel is cell-local, allocation-free and the
same code for a CPU core and a GPU thread. Global orders below 1
(Westbrook & Dryer's −0.3 for methane) are regularised as
C (max(C, 0) + ε)^(a−1) with ε = 10⁻¹² of the total concentration, so the
rate and its derivative stay finite at C = 0. Reversible global reactions
take the reverse orders a′ − ν′ + ν″, which makes the ratio of the
two rates the equilibrium quotient. The equilibrium is the reduced Gibbs
iteration of Gordon & McBride (1994) with their damping, at fixed T and p
or, by a bracketed secant on h(T), at fixed h and p. The mechanism
importer reads the YAML format of D103 (units, phases, NASA-7 species,
elementary, three-body and fall-off reactions with efficiencies, orders);
species a file does not define come from the built-in GRI-Mech 3.0 data.

**What this version does not do.** No chemistry in the cells of a flow yet:
the source terms of the species and the heat release with the GPU and
rank paths come with SF2b, with the 1D laminar flame speed of methane and
air against measurements; turbulence–chemistry interaction is SF3.
Pressure-dependent Arrhenius (PLOG), Chebyshev and SRI fall-off rates and
specific colliders `(+N2)` are refused (CHM001). Only the elements H, C,
O, N and Ar. The ignition delay band of the GRI-Mech case is a regression
of this code, not a comparison with shock-tube measurements (a later
check).

**What is checked.** The analytic Jacobian against central differences
(GRI-Mech 3.0 at 900 and 1600 K, both global mechanisms); the third order
of RODAS3 and its error control on an exact exponential decay; the
detailed balance: every reversible reaction of GRI-Mech 3.0 has a net rate
below 10⁻⁶ of its forward rate at the Gibbs equilibrium (1500 and 2200 K);
the adiabatic flame temperature 2226 ± 10 K; the reactor end state at the
equilibrium and the element drift; the rate constants of the importer in
SI (GRI-Mech reactions 1 and 3; Jones & Lindstedt against the cm–mol table
of Si et al. 2020); refused unbalanced and unsupported reactions (CHM001).

Files: `output/<case>/reactor.csv` (time, temperature, mole fractions of
every species). [Recipe 289](../recipes/species.md#gas-chemistry), cases
in the [catalogue](../cases/chemistry.md), images by
`python3 -m tools.plot.reactor_traces`.

<a id="reacting-flow-cells"></a>
## 298. A laminar methane–air flame burns at the measured speed with GRI-Mech 3.0

<img src="../figures/gallery/flame_methane_air_structure.png" alt="Top: two colour strips along the tube from 2 mm before to 3 mm after the flame, the temperature rising from 300 K in blue through green and yellow to 2180 K in dark red, and the OH mass fraction rising sharply at the flame to 4.6 per mille and slowly falling behind it. Bottom left: methane and oxygen fall to zero within half a millimetre while water, carbon dioxide and carbon monoxide rise; CO peaks at 4.5 % at the flame and is oxidised behind it; the dashed temperature curve climbs from 300 K to 1800 K across the flame and on to 2160 K. Bottom right, log axis: HO2 and formaldehyde peak just before the flame, CH3 and HCO at it, OH, O and H rise to their burnt-gas levels after it, and nitric oxide grows slowly behind the flame." width="1016" height="577">

`flame_methane_air_gri30.toml` lets stoichiometric methane and air at
300 K and 1 atm flow at 0.3 m/s into a tube of one row of 50 µm cells
against a flame front placed in its middle. Each time step of 5 µs the
chemistry of every cell is integrated with GRI-Mech 3.0 (53 species, 325
reactions) over the step, and the changes of the mass fractions and the
heat they release become the sources of the species and energy equations;
the density follows the temperature and the mixture. The flame forms its
radical pool in about a millisecond, then settles: HO₂ and formaldehyde
peak on the cold side, CH₃ and HCO in the thin reaction zone, CO at
4.5 % by mass right behind it, and OH, O and H fall slowly towards their
equilibrium in the burnt gas while NO forms there by the thermal route.

<img src="../figures/gallery/flame_methane_air_speed.png" alt="Burning velocity against time from 0 to 6 ms. The GRI-Mech 3.0 curve rises from zero to 0.28 m/s at 1 ms and levels at 0.35 m/s from 4 ms on, just below the grey band of the measurement at 0.360 plus or minus 0.017 m/s. The curve of the four-step mechanism of Jones and Lindstedt drops from a start transient to 0.38 m/s and levels at 0.42 m/s, above the band." width="848" height="423">

The burning velocity is the fuel the reactions consume per unit area,
S_c = −ṁ_CH₄/(ρ_u Y_CH₄,u A), independent of where the flame sits in the
tube. Averaged over 3 to 6 ms it is **0.348 m/s**, 3 % below the measured
0.360 ± 0.017 m/s (the experimental target of stoichiometric methane and
air at 298 K and 1 atm compiled for FFCM-1 by Smith, Tao & Wang 2016 from
heat-flux and counterflow measurements), inside the scatter of the
measurements. The global four-step mechanism of Jones & Lindstedt (1988)
in the same tube burns at 0.420 m/s and reaches 2243 K (0.430 m/s and
2250 K with the temperature form of the energy equation, gallery 387e): such schemes are
calibrated for heat release and flame speed in their own transport
setting and miss the radicals (`flame_methane_air_jl4.toml`, 18 s).

**What the flame speed depends on.** The species diffuse with constant
Lewis numbers (Fick's law, ρ D_i = λ/(c_p Le_i)) taken from the methane
flames of Smooke & Giovangigli (1991): H with 0.18 and H₂ with 0.3
diffuse much faster than heat, and that carries radicals into the fresh
gas. On a coarser set-up (100 µm cells, 10 µs steps) the Lewis number 1
for every species gave 0.29 m/s after 8 ms, the species Lewis numbers
0.33 m/s. The splitting of transport and chemistry is first order: on
100 µm cells the speed at 4 ms was 0.264 m/s with 10 µs steps and
0.285 m/s with 5 µs steps, and the coarse cells let it wobble by a few
per cent each time the front crosses a cell; the case uses 50 µm cells
and 5 µs steps (1200 steps, about 10 minutes on 4 cores). Every element
is conserved to 3·10⁻¹³ of its inflow.

**How it is built.** `[chemistry]` adds one step to the transient loop:
at the first outer iteration of a time step the state (Y, T) of every cell
is integrated as a constant-pressure adiabatic reactor over Δt with the
RODAS3 kernel of SF2a (Lie splitting), cells below `min_temperature`
skipped. The species sources (Y* − Y)/Δt enter the species rows with ρV,
the heat −ρ Σ h_i(T)(Y* − Y)/Δt the energy rows, both held over the outer
iterations of the step. The cell body is one function for the CPU threads
and the GPU: with `[run] backend = "cuda"` the cells go in batches to the
PTX entry `chemistry_react`, one thread per cell, with the same
operations in the same order, so the GPU gives the bits of the CPU; the
data path of the entry is tested on the CPU, and
`cargo run --release -p foehncraft-cuda --features cuda --example chemistry_gpu`
compares the two on a GPU (or `tools/notebooks/sf2_chemistry_colab.ipynb`
on Colab). On a Tesla T4 both mechanisms gave the bits of the CPU for
4096 cells, at 14.5 ms (GRI-Mech 3.0) and 0.30 ms (Jones & Lindstedt)
per cell against 24.4 and 2.5 ms on the two Colab CPU cores. The ledger
books the net production of each species, and the summary gives the heat release and the flame speed.

**What this version does not do.** Transient laminar flows only: steady
runs, turbulence models (SF3) and sprays are refused (CHM003). No ranks
yet, because the variable density it needs is not on ranks. Fickian
diffusion with constant Lewis or Schmidt numbers: no mixture-averaged or
multicomponent diffusion and no thermal diffusion. First-order splitting,
no Strang splitting. The first-law balance closes to 10⁻⁷ (GRI-Mech 3.0)
and 10⁻⁵ (Jones & Lindstedt) over the run, with the energy equation in
the mixture's sensible enthalpy (gallery 387e). The GPU
is checked on one device, a Tesla T4: CPU and GPU give the same bits, but
with one thread per cell and a dense Jacobian GRI-Mech 3.0 is only 1.7×
faster than two CPU cores (Jones & Lindstedt 8.5×). The first steps after
the start fields are out of mass balance by up to 6·10⁻⁴ (BAL001 warning)
while the flow adjusts to the expansion, 10⁻⁷ later.

**What is checked.** The flame speed of GRI-Mech 3.0 within [0.33,
0.39] m/s and that of Jones & Lindstedt within [0.38, 0.48] m/s (the
cases fail outside); the data path of the PTX entry bitwise against the
cell body; the refusals of steady, turbulent and constant-density cases,
of species other than the mechanism's and of a broken flame-speed table;
damaged `[chemistry]` tables end in a coded error (broken-input corpus).

Files: `output/<case>/chemistry.csv` (heat release, net production of
each species, integrator steps per time step), `fields.vtkhdf` with every
`Y_<species>`. [Recipe 298](../recipes/species.md#reacting-flow-cells),
cases in the [catalogue](../cases/flow.md), images by
`python3 -m tools.plot.flame_profiles`.

---

<a id="hydrogen-flames-h0"></a>
## hydrogen-flames-h0. Hydrogen–air flames at the measured speed: the Lund mechanisms, mixture-averaged diffusion and the thermal diffusion of hydrogen

<img src="../figures/gallery/hydrogen_flame_structure.png" alt="The stoichiometric hydrogen-air flame: temperature and H-atom strips along the tube, main species and temperature, and the radicals on a log axis against the distance from the 1200 K point" width="800" height="453">

`flame_hydrogen_air_konnov.toml` is the tube of gallery 298 with
stoichiometric hydrogen and air (29.6 % H₂ by volume) at 298 K and 1 atm,
flowing in at 2 m/s against a flame front, on one row of 20 µm cells.
The chemistry is `konnov-h2`, the hydrogen–oxygen part of the detailed
NH₃ model of Lund University (Padhi & Konnov, CC BY 4.0: 11 species, 39
reactions), and the species diffuse with the **mixture-averaged** model
of the TRANSPORT package: each species its own ρ D_km from the binary
coefficients of kinetic theory, the gradient of the mean molar mass, a
correction velocity that makes the fluxes sum to zero, and the thermal
diffusion (Soret effect) that drives H₂ and H towards the heat. Hydrogen
leaves the fresh gas before the temperature rises (it diffuses three
times faster than heat), H atoms run 0.5 mm ahead of the flame into the
cold gas, and HO₂ and H₂O₂ peak on its cold side. Behind the flame the
gas is still recombining: 9 % of the hydrogen leaves the 2 mm of burnt
gas unburnt, at 2180 K, 200 K below the adiabatic 2384 K of the
equilibrium (where 4 % would be left).

<img src="../figures/gallery/hydrogen_flame_speed.png" alt="Burning velocity over time: the stoichiometric flame settles at 2.10 m/s inside the measured band 2.11 plus or minus 0.11 m/s; the lean flame at phi 0.5 settles at 0.45 m/s" width="800" height="354">

**Against the measurement.** The burning velocity settles after 0.15 ms
at **2.093 m/s** (2.098 m/s with 0.5 µs steps, 2.100 m/s with them on 10 µm cells), against
the measured 2.11 ± 0.11 m/s (the experimental target of stoichiometric
hydrogen and air at 298 K and 1 atm compiled for FFCM-2 at Stanford from
nine sets of measurements); the case fails outside [2.00, 2.22] m/s and
runs in 3 minutes. The first run read 1.91 m/s: the burning velocity was
the fuel the reactions consume divided by all the fuel that comes in,
and here 9 % of it leaves unburnt. The consumption speed of the textbook
divides by the fuel that burns, S_c = −ṁ_F/(ρ_u (Y_F,u − Y_F,b) A),
with Y_F,b the fuel in the gas that leaves through the outlet; for a flame
that translates steadily this is exact whatever the length of the burnt
gas, and for the methane flames of gallery 298 (no methane left) nothing
changes. The lean flame at φ = 0.5 (`flame_hydrogen_air_lean_konnov.toml`,
adiabatic 1645 K) settles after about 8 ms at **0.452 m/s** with 5 µs
steps; the published measurements at φ = 0.5 scatter too much (their
stretch corrections) to give it a band yet.

**The time step.** The chemistry of a cell is integrated over the step from
its old state and its change held as a source while the transport is solved
(Lie splitting, gallery 298), which is first order in the step. Near
stoichiometry this costs little: halving the 1 µs step raises the speed by
0.2 %. The lean flame is slower to react against its transport and feels
it: 0.429, 0.452 and 0.464 m/s with steps of 10, 5 and 2.5 µs, each halving
of the step halving the difference, so 0.475 m/s at a zero step (5 % above
the case). The planar flame of stage H1 at φ = 0.4 behaves the same (0.169,
0.187, 0.196 m/s with 40, 20, 10 µs). Balanced splitting
(`[chemistry] splitting = "balanced"`, [gallery balanced-splitting](#balanced-splitting))
removes the step from a steady flame: this lean flame then burns at
0.47329, 0.47337 and 0.47340 m/s with 20, 10 and 5 µs. The case keeps Lie splitting and its
5 µs steps, as built.

**The mechanisms.** `konnov-h2` and `konnov-nh3` (35 species, 346
reactions) are the Lund model converted from its CHEMKIN files to the
YAML of D103 by `tools/data/konnov_mechanisms.py`, with the citation,
the licence and the changes (excited species and He left out, no number
changed) in the head of each file. The ammonia set has 13 reactions whose
rate depends on the pressure in the PLOG form: ln k is linear in ln P
between the listed pressures, and the kernel now carries them with their
derivatives in the analytic Jacobian. A stoichiometric blend of 60 %
ammonia and 40 % hydrogen ignites from 1400 K at 10 atm after 36 µs and
ends 8·10⁻⁷ K from its equilibrium at 2843 K
(`reactor_ammonia_hydrogen_air_konnov.toml`); hydrogen and air from
1000 K at 1 atm after 0.21 ms, at 2689 K (`reactor_hydrogen_air_konnov.toml`).
The species of a reacting flow now take the thermo and transport data of
their mechanism, so the heat of the kinetics and the enthalpy of the
energy equation are the same numbers.

**How it is built.** The kernel computes per cell D_km = Σ_{j≠k} X_j
W_j/(W̄ Σ_{j≠k} X_j/D_kj) from the Chapman–Enskog coefficients (Ω(1,1)*
of Neufeld et al. 1972, each pair once) and, for H and H₂, the thermal
diffusion ratio Θ_k = Σ_j θ_kj X_k X_j of Chapman & Cowling with A*, B*,
C* from the recursion of the collision integrals; ρ D_km and Θ_k are
interpolated to the faces like the state (a boundary face whose state
differs from its cell's, an inlet, is evaluated on its own). This costs
half of the evaluation on every face of the first version on a 2D mesh
and moves the stoichiometric speed by 0.04 %. The flux is j_k = −ρ D_km (∇Y_k +
Y_k ∇ln W̄ + Θ_k (W_k/W̄) ∇ln T) − Y_k Σ_j j_j: the first part is the
implicit diffusion of the species equation (ρ D_km on the faces), the
rest a source of the last iterate, which the outer iterations of a time
step converge; its enthalpy is in the h-form of the energy equation.

**What is checked.** The flame speed against the measurement (above); for
two species the mixture-averaged coefficient gives back Fick's law
exactly; the H₂–N₂ binary coefficient within 10 % of Marrero & Mason
(1972); the thermal diffusion of H₂ in N₂ towards the heat; PLOG rates at
and between their pressures with their derivatives; the analytic
Jacobian of both mechanisms at 1 and 20 atm against differences; every
reversible reaction, PLOG included, at rest at the Gibbs equilibrium; the
adiabatic flame temperature of hydrogen and air within 25 K of 2400 K;
the reactors at their equilibrium with the elements conserved to 10⁻¹³.

**What this version does not do.** No measured ignition delays of
hydrogen or ammonia yet (the reactor bands are regressions of the code);
no band for a lean flame; the explicit parts of the diffusion are not on
the boundary faces; no polar corrections of the binary coefficients, no
Dufour effect, no multicomponent diffusion; not with evaporating sprays
(refused). The NO of ammonia and hydrogen flames is stage H4.

**After the all-speed species change (AS8c).** The merge of 2026-12-09
that brought the conservative storage of ρY and the face density of the
face composition to the low-Mach forms moved these flames slightly: the
stoichiometric flame from 2.097 to the 2.093 m/s quoted above, the lean
flame with 5 µs steps from 0.453 to 0.452 m/s. The numbers of this entry,
its step study included, are those after it (run again on 2026-12-10).

Files: `output/<case>/chemistry.csv`, `fields.vtkhdf` with every
`Y_<species>`. [Recipe hydrogen-flames-h0](../recipes/species.md#hydrogen-flames-h0),
cases in the [catalogue](../cases/flow.md), images by
`python3 -m tools.plot.hydrogen_flames`.

---

<a id="balanced-splitting"></a>
## balanced-splitting. Balanced splitting: a laminar flame that does not depend on the time step

<img src="../figures/gallery/chemistry_splitting_steps.png" alt="Burning velocity against the time step for two planar lean hydrogen flames: with Lie splitting the speed falls as the step grows, with balanced splitting it stays flat at the speed Lie reaches at a zero step" width="800" height="289">

In a laminar flame the chemistry of each cell is integrated over the time
step by the stiff reactor and handed to the flow as a source held over the
step. With the default, Lie splitting, the reactor runs alone from the
state at the start of the step: the flow then balances its transport
against the reactor's average over the step instead of the reaction rate
itself, an error of first order in the step that a lean hydrogen flame
feels strongly (it reacts slowly against fast diffusion). The planar flame
at φ = 0.4 of stage H1 (`flame_hydrogen_air_phi04_konnov.toml`, 0.1 mm
cells) burns at 0.169, 0.187 and 0.196 m/s with steps of 40, 20 and
10 µs, and the line through the two smaller steps reaches 0.205 m/s at a
zero step.

`[chemistry] splitting = "balanced"` (D438) gives the reactor of each cell
the rate at which the transport changes it, c, as a constant forcing, and
the flow takes the reactor's change less that transport, S = (z* − z^n)/Δt
− c. When the flame is steady the reactor starts where reaction and
transport balance and stays there, and the flow sees exactly the reaction
rate: the same flame burns at **0.2043 m/s** with 40, 20 and 10 µs
(0.20439, 0.20433 and 0.20431), 0.04 % over a factor of four in the step
and within 0.5 % of the 0.205 m/s that Lie reaches only at a zero step. The lean flame at φ =
0.5 of stage H0 (`flame_hydrogen_air_lean_konnov.toml`, 20 µm cells) burns
at **0.47329, 0.47337 and 0.47340 m/s** with 20, 10 and 5 µs (Lie: 0.429,
0.452 and 0.464 m/s with 10, 5 and 2.5 µs, 0.475 m/s at a zero step). The
H1 flames run with balanced splitting and 20 µs steps ([gallery
hydrogen-cellular-flame-h1](#hydrogen-cellular-flame-h1)); balanced
splitting also closes the element accounts of the planar flame better
(5·10⁻¹⁰ of the inflow against 4·10⁻⁹ with Lie at 40 µs).

**A front that moves across the mesh.** The transport of the step before,
c = (z^n − z^{n−1})/Δt − S, is the transport of this step only where the
front stands still in the mesh. With the inflow at 0.35 or 0.05 m/s in
place of 0.2 the planar flame moves across the cells at 0.15 m/s, and
with that forcing alone and 40 µs steps it burns 3.7 % slow where it
recedes and 4.2 % fast where it advances (the reactor spends the supply
of radicals of the step before). So each step takes a second reactor
pass (`passes = 2`, the default): before the second outer iteration the
reactors start again from the states at the start of the step, with the
transport of the step itself, the change of the first outer iteration
less the source it took. The moving flame then burns 0.6 % slow and
0.7 % fast, about what Lie splitting leaves against its own standing
flame (1.0 and 0.9 %): the time discretisation of a front that moves,
no longer the coupling; with a quarter of the step both stay within
0.04 %. A third pass does not bring it closer (0.8 and 0.9 %).

**How it is built.** The stiff kernel integrates dz/dt = R(z) + c for the
mass fractions and the temperature of a cell (the forcing adds to the
right-hand side of every stage of the Rosenbrock method; the Jacobian is
that of R); the flow keeps per cell the state at the start of the last
step and its source. This is the idea of balanced splitting (Speth,
Green, MacNamara & Strang 2013), the transport rate as a constant forcing
of the reactions as in the deferred-correction scheme of Nonaka et al.
(2012), whose repeated sweeps over a step are the model of the second
pass. The forced reactor starts from the mass fractions as the flow
holds them, not clipped at zero as for the reactor alone: a species that
a step overdrew is then repaid by the reverse rates within the next
step. The first step of a new run has no last step and runs the reactor
alone in its first pass; the first step after a restart takes the
transport that balances the reactions of the restart state, c = −R(z^n),
the balance of a steady flame; a step taken back and repeated keeps the
step before. A cell whose forced reactor fails, or ends with a mass
fraction below −10⁻⁶ and below its start (the constant forcing took more
of a species than the cell holds and makes), takes the reactor alone in
that pass; the run counts these cell steps in its report and warns above
10⁻⁴ of them (CHM002).

**What is checked.** A forced reactor A → B follows the exact solution
with a constant forcing, also from a start below zero, and stays where
the forcing balances the rate; without forcing it gives the bits of the
old reactor; the forcing of a step is the transport rate of the step
before, through repeated steps; a reactor that ends below zero is told
from a small undershoot and from a species that is being repaid;
the key is refused with a turbulence–chemistry interaction, with a
GPU backend and with the all-speed form (CHM003), `passes` outside 1 to 3
or with another splitting (CHM001); the planar flames above, judged by
`python3 tools/check/chemistry_splitting.py` (speeds within 1 % between
the steps, elements, no warnings, no mass fraction below −10⁻⁷; the
front that recedes and the front that advances within 1.5 % of the one
that stands; the planar flame continued from a restart at 12 ms stays
within 0.1 % of the run without one over the next 25 steps).

**What this version does not do.** Laminar flames only (since GPU plan G7
the forced reactor runs on the GPU too, [gallery 445](benchmarks.md#gpu-g7)), and the low-Mach density only (the
all-speed form reacts each cell at its own pressure without the forcing);
a restarted run is not bitwise the run without the restart (its first step
estimates the transport); the forcing is constant over the step, so a
front that moves fast still carries an error of the order of the change of
its transport over a step: in the cellular flame with 40 µs steps the
radicals ahead of a trough that recedes fast undershoot zero by up to 3 %
of their peak, and once the cells are large about 15 cells per step take
the reactor alone (8·10⁻⁴ of the cell steps, CHM002; with 20 µs steps the
undershoot stays below 0.4 % and no cell fell back in the steps counted,
so the cellular case of H1 runs with 20 µs); a model problem with stiff
transport and stiff chemistry decays more slowly than with Lie. The
methane flames of gallery 298 keep Lie splitting.

**After the all-speed species change (AS8c).** The conservative storage
of ρY and the face density of the face composition in the low-Mach forms
(merged 2026-12-09) moved the planar flame at φ = 0.4 from 0.2057 to
0.2044 m/s and the lean flame at φ = 0.5 from 0.4744 to 0.4734 m/s; the
numbers and the picture of this entry are those after it (run again on
2026-12-10). The planar flame at φ = 0.4 then took the strictly bounded
limiter of the cellular flame (`limiter_epsilon = 0`, [gallery
hydrogen-cellular-flame-h1](#hydrogen-cellular-flame-h1)): 0.2043 m/s,
0.02 % slower; the moving fronts and Lie's speeds kept their numbers.

Files: `output/<case>/chemistry.csv` as before. [Recipe
balanced-splitting](../recipes/species.md#balanced-splitting), the picture
by `python3 tools/check/chemistry_splitting.py --full`
(`tools/plot/chemistry_splitting.py`).

---

<a id="hydrogen-cellular-flame-h1"></a>
## hydrogen-cellular-flame-h1. A lean hydrogen flame breaks into cells: the thermodiffusive instability with chemistry in every cell

<img src="../figures/gallery/hydrogen_cellular_flame.png" alt="Temperature and heat release rate of the cellular lean hydrogen flame at 18 ms: the front has broken into cells; the bulges that reach into the fresh gas on the left burn hot, the troughs between them weakly" width="800" height="465">

`flame_hydrogen_cellular_konnov.toml` is a channel of 16 × 12 mm on 0.1 mm
cells (19 200) in which hydrogen and air at φ = 0.4 (14.4 % H₂ by volume,
298 K, 1 atm) flow in at 0.5 m/s against a flame front. The sides are a
periodic pair: the channel is one period of an endless row of cells. The
physics is that of stage H0, nothing new: `konnov-h2` in every cell,
mixture-averaged diffusion and the thermal diffusion of H and H₂, with
balanced splitting of transport and chemistry ([gallery
balanced-splitting](#balanced-splitting)) and 20 µs steps. The start front
carries three small sine waves (0.3 mm, fixed phases). In a lean hydrogen
flame the fuel diffuses about three times faster than heat (effective
Lewis number near 0.3): a bulge that reaches into the fresh gas gathers
more hydrogen than it loses heat, burns hotter and faster and grows; the
trough behind it starves. The three waves of the start front grow into
four cells of about 3 mm within 2 ms, and the whole front burns 2.7 times
as fast as the planar flame over 2 to 4 ms. The small cells then flatten
and merge (about 2.1 times over 4 to 12 ms) and regrow larger. From about
20 ms one cell fills the period: its tip leads into the fresh gas, its
trough, where the flanks of two neighbouring periods meet, reaches up to
10 mm deep into the burnt gas and burns weakly, and new small cells form
on the upper flank and are carried along it into the trough (32 to 40 ms).

<img src="../figures/gallery/hydrogen_cellular_growth.png" alt="The flame fronts of the cellular hydrogen flame every 4 ms over 40 ms, drawn at their times; below them the burning speed over the planar flame, about 2 to 3, and the front length over the channel width, 1.2 to 2.2" width="800" height="459">

**How fast it burns.** The planar flame of the same mixture, cells and
time step (`flame_hydrogen_air_phi04_konnov.toml`, one dimension) burns at
0.2043 m/s with a thermal thickness of 0.67 mm and ends at 1428 K, its
adiabatic temperature (1427 K at the Gibbs equilibrium); the published
simulations of this mixture use 0.20 m/s (code-to-code, D201: context, not
a band). Over 12 to 40 ms the cellular front consumes fuel at **0.556 m/s,
2.72 times the planar flame** (0.572 m/s over 20 to 40 ms); the speed
swings between 2.3 and 3.1 times as cells split and merge, and the front
is 1.5 to 2.2 times as long as the channel is wide. Behind the bulges the
burnt gas reaches 1580 K, 153 K above the adiabatic temperature: the
bulges gather more fuel than the mixture brings. With 40 µs steps the same
run follows the 20 µs run to 0.4 % over 12 to 26 ms (0.545 against
0.543 m/s); at 34 ms its large cell splits, which the 20 µs run has not
done by 40 ms, the front shortens from 2.1 to 1.4 channel widths, and the
mean over 12 to 40 ms falls to 0.516 m/s (7 % below): the step moves the
time of a split, and a 40 ms window does not average over many of them.

**What the coupling does.** With Lie splitting (the reactor alone over
the step, first order in it) the planar flame burns 17 % slow with 40 µs
steps (0.169 m/s) and the cellular one about as much: 0.355 against
0.427 m/s with balanced splitting over 4 to 12 ms, both with 40 µs. With
one reactor pass per step and a reactor start clipped at zero, the first
version of balanced splitting, the bulges, whose front advances across the
cells, burned too fast and the troughs, whose front recedes, too slow, and
atomic hydrogen stood below zero at up to half its peak in 400 to 2100
cells ahead of the troughs; two passes and the unclipped start remove both
([gallery balanced-splitting](#balanced-splitting)). With 40 µs steps,
once the cells are large (troughs that recede fast, pockets of fresh gas
that pinch off), about 15 cells of every step still overdrew a radical and
took the reactor alone (8·10⁻⁴ of the cell steps, CHM002), and atomic
hydrogen stood below −10⁻⁶ in up to 74 cells (2.7 % of its peak); with
20 µs none did, so the case runs with 20 µs. Over 2 to 4 ms, before the
first split, the two steps burn within 0.3 % (0.552 and 0.551 m/s; one
pass: 1.7 %).

**What is checked.** The elements of the planar flame close to 2·10⁻¹⁰ of
their inflow and its burnt gas ends at the adiabatic temperature. The
cellular front closes the element accounts of its last step to 5·10⁻⁸ of
the element flow and the mass of every step after the first to below
7·10⁻⁷; its forced reactors fell back to the reactor alone in none of the
37.8 million cell steps counted (all of the run but the first ten steps of
each of its three parts), and no species stood below −10⁻⁶ in any written
field: atomic hydrogen at most −5.5·10⁻⁷, 0.4 % of its peak, and water,
whose tail in the cold gas at the foot of the front dipped to −1.4·10⁻⁵
by 40 ms before the limiter of the species was made strictly bounded
(below), stays at zero. The cellular front burns faster than the planar
flame of the same numerics, the signature of the thermodiffusive
instability. `python3
tools/check/hydrogen_h1.py` runs the planar flame, a strip of the flame
shifted across the periodic pair, and the first 4 ms of the cellular one
(`--full`: the whole run and the two pictures).

**What this version does not do.** Two dimensions only (in three the cells
are smaller and the front burns faster again); 7 points over the thermal
thickness where the published direct simulations use 10, so the shortest
unstable waves are damped; a channel of 12 mm, about 18 thermal
thicknesses, where the published simulations use about 100 (62 mm, about
70 hours here on three cloud cores), so from about 20 ms the period holds
one cell and cuts the largest; 40 ms, about 12 flame times, where the
published runs average over 50 and more: the means over 12 to 26 and 26 to
40 ms differ by 5 %; the run was made on CPU threads (the GPU takes the
forcing since GPU plan G7); no measured band (the cell sizes and speeds of lean
hydrogen flames are published from simulations). The cellular Bunsen tip
and the rich–lean comparison of the plan are not built yet.

**After the all-speed species change (AS8c).** The merge of 2026-12-09
moved the planar flame from 0.2057 to 0.2044 m/s and the cellular front
over 12 to 40 ms from 0.557 to 0.556 m/s (2.71 to 2.72 times the planar
flame); the runs, numbers and pictures of this entry are those after it
(run again on 2026-12-10).

**The limiter of the species.** The vertex limiter of the convection
(`[solver.scalar] limiter = "mlp"`) lets smooth extrema pass within ε, by
default 1 % of a field's range over the domain, the value that keeps
steady runs converging. For water, whose range here is 0.1, that is
10⁻³, far above its tail in the cold gas ahead of the front: there the
reconstruction carried more water out of a cell than it held, and the
tail dipped below zero from 10 ms on, to −1.4·10⁻⁵ in 78 cells at 40 ms
(−3.3·10⁻⁵ with 40 µs steps). Both H1 cases now take `limiter_epsilon =
0`, the strictly bounded limiter: continued from the state at 40 ms the
dip is gone within 1 ms, at the same cost and the same burning speed to
10⁻⁵, and the whole run again burns at 0.556 m/s over 12 to 40 ms, 2.72
times the planar flame, which itself burns 0.02 % slower (0.2043 m/s).
The H0 flames keep the default (0.002 % on the stoichiometric flame).
The drift part of the mixture-averaged diffusion was suspected first; a
face value bounded by the cell it drains changed nothing.

Files: `output/<case>/chemistry.csv`, `fields_<step>.vtkhdf` every 100
steps (2 ms) with `temperature`, `heat_release_rate` and every
`Y_<species>`.
[Recipe hydrogen-cellular-flame-h1](../recipes/species.md#hydrogen-cellular-flame-h1),
cases in the [catalogue](../cases/flow.md), images by
`python3 -m tools.plot.hydrogen_cellular`.

---

<a id="hydrogen-flamelet-tables-h2"></a>
## hydrogen-flamelet-tables-h2. Hydrogen flamelet tables: a lean flame in seconds and the DLR H3 jet flame with a diffusion table

<img src="../figures/gallery/hydrogen_table_jet.png" alt="The DLR H3 hydrogen-nitrogen jet flame with a diffusion flamelet table, mirrored about the axis: temperature up to 1890 K around x/D 45, OH mass fraction in a thin sheet along the flame that widens at its tip, and the mixture fraction with the stoichiometric line closing on the axis at x/D 48" width="800" height="600">

A flamelet table moves the chemistry out of the flow: one-dimensional
flames are solved once, ahead of the run, and the flow transports only the
mixture fraction Z and a progress variable C and reads the rest from the
table. Stage H2 brings the three pieces of that path.

**Flamelets.** `foehn chemistry flamelet` (`[flamelet]`) solves a freely
propagating premixed flame, a premixed counterflow flame at a strain rate
or a counterflow diffusion flame, with mixture-averaged diffusion and the
thermal diffusion of H and H₂ or with unity Lewis number. The stoichiometric
hydrogen–air flame of `konnov-h2` burns at 2.098 m/s (measured
2.11 ± 0.11 m/s; the same flame in the cells of the flow solver 2.093 m/s,
[gallery hydrogen-flames-h0](#hydrogen-flames-h0)).

**Tables.** `foehn chemistry table` (`[table]`) builds a premixed table
(flamelet-generated manifold) from a list of equivalence ratios, or a
diffusion table from a list of strain rates, continued with the similarity
scaling of counterflow flames and bisected to extinction, with C = Y_H₂O
on an axis clustered at both ends, beta-PDF integrals over the
segregations of Z and of the progress, and a stretch axis for premixed
flamelets (Karlovitz numbers a δ_L/S_L of counterflow flamelets). The
values go to a dense `table.bin` next to its header `table.json`. A
premixed table checks itself: a flame of C alone, with the table's source
and diffusivity ρD_C, burns at the speed of its detailed flamelet within
**0.09 %** at every equivalence ratio from 0.4 to 3 (right below; 33 s for
the 8 flamelets on 4 cloud cores).

<img src="../figures/gallery/hydrogen_table_flamelets.png" alt="Left: the temperature of the unity-Lewis diffusion table over the mixture fraction along the normalised progress, peaking at the stoichiometric mixture fraction 0.304 with 1898 K for the burnt flamelet; right: the laminar burning speed of hydrogen-air over the equivalence ratio, the detailed flamelets and the flame of C alone on top of each other, rising from 0.20 m/s at phi 0.4 to 2.84 m/s at phi 2, the measured point at phi 1 on the curve" width="800" height="320">

**A lean flame in seconds.** `flame_hydrogen_air_phi04_table.toml` is the
planar lean flame at φ = 0.4 of stage H1 (0.1 mm cells, 20 µs steps) with
the premixed table in place of chemistry in every cell: it burns at
**0.2035 m/s against 0.2046 m/s of its flamelet (−0.6 %)** and 0.2044 m/s
of the flame with chemistry in every cell, in 5 s. The rows of C carry the
preferential diffusion of the lean flamelets through ρD_C. The temperature
of each cell is the table's (held rows of the energy equation); the
first-law ledger books what holding it adds, 4·10⁻⁴ of the heat release
over the run.

**The DLR H3 jet flame.** `jet_flame_hydrogen_table.toml` is the
turbulent jet flame of the DLR H3 burner (50 % H₂ and 50 % N₂ by volume
from an 8 mm tube at 34.8 m/s, Re 10 000, into a coflow of air) as a 2°
wedge, steady RANS with k-ε (C_ε1 = 1.60), the diffusion table with
beta PDFs read at the segregations of Z and C from the algebraic balance
of their variances. 3000 iterations take 5 minutes on 4 cloud cores; over
the last 500 the axis temperature moves by less than 4 K. The flame closes
on the axis at x/D 48 (the white line Z_st = 0.304 above); the axis peaks
at 1894 K at x/D 46. The enthalpy that leaves the wedge, 48.0 W, is the
heat its fuel releases, 47.4 W (98.7 % of the fuel's lower heating value),
and what the held table temperatures add, 0.45 W (0.9 %). The
measurements of the flame are not compared here (their terms of use are
not stated); stage H3 compares this table with finite-rate closures on the
same flame.

**Which Lewis number.** The flamelets of the jet's table diffuse every
species like heat (unity Lewis number), as the turbulent flow mixes Z. With
mixture-averaged diffusion and Soret the same flamelets burn up to 2317 K,
**420 K hotter** (the fast hydrogen gathers in the reaction zone, 270 K
above the adiabatic temperature of the stoichiometric mixture) and are
extinguished only at **1.7 times** the strain rate (9690 against
5750 1/s). Read in the jet, whose Z mixes with unity Lewis number, those
temperatures carried 78 W out of a flame whose fuel releases 48 W: the
held rows added 60 % of the heat. The lean premixed table keeps its
mixture-averaged flamelets, since there the flow carries the differential
diffusion through ρD_C of the same flamelets.

**What it does not do yet.** Unsteady igniting flamelets, a heat-loss
(enthalpy-deficit) axis and the cross-diffusion of the H radical in the
progress variable are not built; a flow reads the stretch axis at Ka = 0
unless `[chemistry] karlovitz` sets it (the Karlovitz number of the
cells came with stage H5, [hydrogen-lean-premixed-h5](#hydrogen-lean-premixed-h5));
tables run on one rank on the CPU. In the jet the scaled
residual of C stays near 3·10⁻² (a few cells at the base of the flame's
outer edge flip between iterations, by up to 70 K); the hydrogen atoms
close to 0.15 % of their inflow, since Z and each species are limited
separately.

[Recipe hydrogen-flamelet-tables-h2](../recipes/species.md#hydrogen-flamelet-tables-h2),
cases in the [catalogue](../cases/flow.md), images by
`python3 -m tools.plot.hydrogen_tables`, check
`python3 tools/check/hydrogen_tables.py`.

---

<a id="hydrogen-turbulent-jets-h3"></a>
## hydrogen-turbulent-jets-h3. Turbulent hydrogen jet flames with finite-rate chemistry: the partially stirred reactor, local EDC constants and a lifted flame

<img src="../figures/gallery/hydrogen_jet_closures.png" alt="The DLR H3 hydrogen jet flame: the temperature field with the eddy dissipation concept above the axis and the partially stirred reactor below, and the temperature along the axis and across the flame at x/D 20 with four closures; the finite-rate closures burn hotter than the flamelet table and stay below the 2026 K equilibrium of the fuel" width="800" height="547">

A flamelet table (stage H2) assumes that the chemistry is fast and the
flame thin. Where it is not, the flow carries every species and each cell
reacts with finite rates under a model of how turbulence mixes the
reacting gas: the turbulence–chemistry interaction. Stage H3 adds two of
them for hydrogen and compares them on one flame.

**The partially stirred reactor** (`[chemistry] interaction = "pasr"`).
A cell reacts in the fraction κ = τ_c/(τ_c + τ_mix) of its mass, the
fraction whose chemistry is slower than its mixing, over the residence
time τ* = min(τ_c, τ_mix): where the chemistry is fast the rate goes to the
mixing rate, where it is slow to the rate of the mean state.
τ_mix = C_mix k/ε (C_mix = 0.5, the inverse of C_d of the algebraic
scalar variance), τ_c the chemical time of the slowest active species,
Y/|dY/dt| (Ferrarotti et al. 2018). `residence = "mixing"` takes τ* =
τ_mix as Li, Cuoci & Parente (2018).

**Local EDC constants** (`[chemistry.edc] constants = "local"`). The
eddy dissipation concept with C_τ and C_γ from the Damköhler and turbulent
Reynolds numbers of each cell (the closed form of the Sandia Fuego theory
manual of Parente et al. 2016): C_τ = min(0.05774/√(Da (Re_t + 1)), 2.1377),
C_γ = 0.5 √(Da (Re_t + 1)) within [0.4082, 5]. Where turbulence is weak
and the chemistry slow, the fine structures grow and live longer than
with the standard constants.

**Two fixes of the energy of steady reacting mixtures.** Building the
stage showed that a steady run with finite-rate chemistry booked the
reaction heat of one iteration against the species of the next (now the
species are solved before the energy), and that the mixture energy left
out the enthalpy that turbulent diffusion carries with the species (the
h-form correction read the molecular diffusivities only). A cold
hydrogen–nitrogen jet into hot air without reactions
(`jet_hydrogen_hot_air_mixing.toml`) shows the second: every mixed cell
must lie on the mixing line of its two inflows; it now does within 9 K
(1.4 K on average), 40 K off before. With the fixes the EDC jet below
stays under the equilibrium temperature of its fuel (2111 K before, the
bound 2026 K). They move the methane jet flame of
[gallery 351](#turbulent-flames) too.

**The DLR H3 jet flame, four closures.** The flame of stage H2 (50 % H₂
and 50 % N₂ from an 8 mm tube at 34.8 m/s, Re 10 000, into slow air) with
one mesh (2° wedge, 150 × 55 cells), one turbulence model (k-ε, C_ε1 =
1.60) and konnov-h2 in every cell (11 species, unity Lewis number) above:
the table puts the axis peak at 1894 K at x/D 46, the eddy
dissipation concept at 1957 K at x/D 50, the partially stirred reactor
(C_mix 0.1) at 1935 K at x/D 50, the EDC with local constants at
1962 K at x/D 47 (its rates move by a tenth per iteration,
`chemistry.relaxation = 0.1`: with 0.2 its heat release swings and the
hydrogen atoms close only to 1.6 %). Each finite-rate run burns its
fuel inside the domain (the reaction heat of the first-law ledger within
0.3 % of the lower heating value of the hydrogen that enters, 48.0 W),
closes its hydrogen atoms to 0.4 % or better and stays below 2026 K, the hottest
equilibrium of the fuel with air. The finite-rate closures burn hotter
than the table, whose flamelets carry the strain of the jet: across the
flame at x/D 20 the table peaks at 1580 K, the partially stirred
reactor at 1730 K, the EDC at 1820 K and 1860 K (local constants);
the local constants also widen the flame on its air side, where the
turbulence is weak and their fine structures grow. Each run
takes 3000 iterations from a spreading jet; over the last 500 the EDC
axis moves by 10 K at most (33 K with the local constants).

**C_mix.** With the default C_mix 0.5 the partially stirred reactor
lets this flame go out. Where the chemistry is fast, its rate becomes the
mixing rate, (Y* − Y)/τ_mix = 2 (ε/k)(Y* − Y): half the rate of the eddy
dissipation model, too slow to hold the flame at the rim of the tube in a
steady run, and the heat release falls to nothing within 300 iterations
(with τ* = τ_mix as Li et al., within 100). The case takes C_mix 0.1; the
default stays 0.5 (D361; the maintainer's choice of 2026-12-10).

**The lifted flame of Cabra.** A cold jet of 25 % H₂ and 75 % N₂ at
107 m/s into the hot products of a lean hydrogen–air flame (1045 K) does
not burn at its nozzle: the jet entrains the hot coflow and the mixture
ignites by itself downstream, about 10 jet diameters from the nozzle
(Cabra et al. 2002). Its base is set by the chemistry of autoignition,
not by a flame that runs upstream, so a closure that only mixes cannot
lift it. Here the partially stirred reactor (default C_mix 0.5) lifts it: the
flame base, the first cell where the OH mass fraction reaches 2·10⁻⁴,
stands at 5.7 D from iteration 500 on (the same cell at 500, 1000, 1250
and 1500 iterations), about half the measured height (judged within 5 to
15 D); the jet ignites in its shear layer once it has taken up enough of
the hot coflow, and the flame closes on the axis near x/D 35 (axis peak
1508 K at x/D 40). Hydrogen atoms to 0.13 %, first law to 0.25 %. The
core of the fuel jet (131 m/s at 305 K) reaches Mach 0.37, above the 0.3
of the low-Mach form (ENE004); it leaves at the pressure of the coflow,
so its density holds.

<img src="../figures/gallery/hydrogen_lifted_flame.png" alt="The lifted hydrogen jet flame of Cabra et al. in a vitiated coflow with the partially stirred reactor, mirrored about the axis: temperature above, OH mass fraction below; the flame base stands at 5.7 jet diameters, the measured one at about 10" width="800" height="550">

**Settings that matter.** The coflow of the DLR H3 burner moves at
0.2 m/s, so k spans seven decades between the shear layer and the coflow:
the default relative tolerance of a steady turbulence solve (10⁻²) does
not solve the coflow's k at all, and it sinks to its positivity floor
(TURB002); `[solver.turbulence] tolerance = 1e-6` cures it. A steady jet
started from the potential flow of its inlets needs more than 4000
iterations to grow; the cases start from a spreading jet (`[initial]`
expressions). See [pitfalls](../pitfalls.md#jet-flames-coflow).

**What it does not do yet.** The measurements of both flames are not
compared (their terms of use are not stated): the jet compares closures
with each other and with the table, the lifted flame its lift-off height
alone. Transported PDF methods and conditional moment closure, unsteady
flamelets and LES come later. Reactors in every cell above 600 K cost:
each finite-rate jet takes about an hour on two threads of a 4-core
cloud machine (next to other runs), against 5 minutes with the table;
most of it goes to the reactors of the about 4000 hot cells (of 8250),
renewed every iteration.

[Recipe hydrogen-turbulent-jets-h3](../recipes/species.md#hydrogen-turbulent-jets-h3),
cases in the [catalogue](../cases/flow.md), images by
`python3 -m tools.plot.hydrogen_jets`, check
`python3 tools/check/hydrogen_jets.py`.

---

<a id="hydrogen-nitric-oxide-h4"></a>
## hydrogen-nitric-oxide-h4. Nitric oxide of a hydrogen jet flame, carried by its own equation with the flamelets' production and destruction

<img src="../figures/gallery/hydrogen_nox_jet.png" alt="The DLR H3 hydrogen-nitrogen jet flame mirrored about its axis, NO in ppm by volume: above the axis the NO carried by its own transport equation, rising along the flame to a red core of 33 ppm on the axis around x/D 50 and fading downstream; below the axis the NO read from the flamelet table, a similar but lower band up to 26 ppm; the white stoichiometric line closes on the axis at x/D 48. Below, the two along the axis with the temperature: the carried NO lags the table's up to x/D 40, passes it at the tip of the flame and falls below it again past x/D 80" width="1200" height="760">

A hydrogen flame has no carbon, so its NO comes from the nitrogen of the
air: the thermal (Zeldovich) route, the N₂O route and the NNH route.
These form NO far more slowly than the flame burns: in a steady flamelet
NO is still growing where the temperature has long reached its peak, and
a flamelet table that is read for NO gives the NO the gas would have if it
had stayed in that flamelet. Stage H4 carries NO by a transport equation
of its own instead (Ihme & Pitsch 2008, *Phys. Fluids* 20, 055110): the
table holds, at every point of every flamelet, the production ω⁺ and the
destruction ω⁻ of NO, each summed over the reactions that make and use it
at that state, integrated over the PDFs like the source of C. The flow
gives the scalar the production as it is and the destruction scaled by
the ratio of the carried to the table's NO, S = ω̃⁺/ρ̄ + (ω̃⁻/ρ̄) Y/Ỹ_table,
the destruction implicit in Y, with the diffusivity of Z.

**The table.** `table_hydrogen_nitrogen_nox_konnov.toml` is the diffusion
table of stage H2 with the hydrogen–ammonia mechanism of the Lund group
(konnov-nh3, 35 species with the nitrogen chemistry) and
`transported_species = ["NO"]`. The nitrogen chemistry leaves the
flamelets as they are: 1898.2 K at 10 1/s, as with konnov-h2, and
extinction between the same strain rates (5750 and 6000 1/s); 4 minutes
on 4 cloud cores.

**The jet.** `jet_flame_hydrogen_nox_table.toml` is the DLR H3 jet flame
of stage H2 with that table and `[chemistry] transported = { NO =
"nitric_oxide" }`. Its flame is that of konnov-h2 (axis peak 1894 K at
x/D 46 in both runs, heat release 47.8 against 47.4 W). The carried NO
lags the table's along the first half of the flame, where the gas has not
been hot long, passes it at the tip, where the slow, hot gas on the axis
has stayed longer than in any flamelet (33 ppm by volume at x/D 50
against 26 ppm read from the table), and falls below it again downstream,
where the table's leaner flamelets still hold more NO than the gas brought
from the flame. The emission index, the NO over the hydrogen that
crosses the end of the domain, is 0.66 g NO per kg H₂ after 3000
iterations (0.63 after 2500: cells at the base of the flame flip between
iterations by up to 80 K, as in the table jet of stage H2, and the NO they
make moves with them). The scalar stays non-negative to 3·10⁻⁴ of its peak
(a few cold cells at the rim, the undershoot of the convection scheme).

**What it does not do yet.** The measured NO of the DLR H3 flame is not
compared: the terms of use of the data are not stated. The routes are not
told apart (all reactions that make or use NO are in ω⁺ and ω⁻), there is
no fuel NO yet (an ammonia fuel needs a non-adiabatic table), no NO as a
step after a converged flow (D118) and no NO₂ or N₂O of their own; the
radiation that cools the far field of a real flame, and so its NO, is
left out, as in stage H2.

[Recipe hydrogen-nitric-oxide-h4](../recipes/species.md#hydrogen-nitric-oxide-h4),
cases in the [catalogue](../cases/flow.md), image by
`python3 -m tools.plot.hydrogen_nox`, check
`python3 tools/check/hydrogen_nox.py`.

---

<a id="hydrogen-lean-premixed-h5"></a>
## hydrogen-lean-premixed-h5. A turbulent lean hydrogen slot flame: the stretch of the cells and the leading-point flame speed

<img src="../figures/gallery/hydrogen_slot_flame.png" alt="Three panels of the plane turbulent hydrogen slot flame at phi 0.5, mirrored about its symmetry plane, 70 mm downstream of the slot. Top: the temperature, a dark cone of fresh gas at 298 K entering from the left between y = -5 and 5 mm inside yellow burnt gas at about 1650 K, with the mean flame front of three source models: the closure with the leading-point speed closes on the axis at 38 mm (white line), with the unstretched speed at 49 mm (dashed blue), the table's own source at 24 mm (dotted green). Middle: the turbulent flame speed of the closure in the flame brush, rising from about 0.3 m/s at the lip to 1.4 to 1.6 m/s along the outer edge of the brush and around the tip. Bottom: the Karlovitz number of the cells in the brush, below 0.12 everywhere, highest along the shear layer near the slot" width="800" height="1011">

A lean hydrogen flame burns faster when it is stretched: hydrogen
diffuses faster than heat (its Lewis number is below one), so a curved or
strained front gathers fuel and heats up where it bulges towards the fresh
gas. A turbulent lean hydrogen flame therefore runs well ahead of what the
speed of its planar flame predicts. Stage H5 brings three pieces for
turbulent premixed flames with a flamelet table:

- **the Karlovitz number of the cells** (`[chemistry] karlovitz =
  "turbulent"`): the stretch K_t = Γ_K ε/k of the turbulence of each cell
  by the intermittent turbulent net flame stretch model of Meneveau &
  Poinsot (1991, *Combust. Flame* 86:311), whose efficiency Γ_K lets only
  the eddies larger than about 0.4 δ_L strain the flame; the table of
  stage H2 with a stretch axis is read at Ka = K_t δ_L/S_L for the
  temperature, the species and the density;
- **the turbulent flame speed closure** (`progress_source =
  "flame-speed"`) of Zimont (2000, *Exp. Therm. Fluid Sci.* 21:179) for the
  source of C, ρ_u S_T |∇c̃| (C_b − C_u) with S_T = A u'^¾ S_L^½ α_u^−¼
  l_t^¼, A = 0.52;
- **the leading-point speed** (`laminar_speed = "leading-point"`): as the
  laminar speed of the closure the largest consumption speed of the
  stretched flamelets at the cell's mixture, S_L,max (Lipatnikov & Chomiak
  2005, *Prog. Energy Combust. Sci.* 31:1; Venkateswaran et al. 2011,
  *Combust. Flame* 158:1602): the thermodiffusive correction of D433.

**The table.** `table_hydrogen_stretched_konnov.toml` of stage H2: lean
flamelets at φ 0.4 to 0.8 at Ka 0 (freely propagating) and 0.3, 1 and 3
(premixed counterflow), mixture-averaged diffusion with Soret. At φ = 0.5
the consumption speed rises from S_L = 0.474 m/s to 0.517, 0.602 and
0.718 m/s; S_L,max = 0.718 m/s is 1.51 times S_L.

**The flame.** `slot_flame_hydrogen_lean_table.toml` is a plane slot
burner of 10 mm (the half of it, with a symmetry plane), fresh
hydrogen–air at φ = 0.5 entering at 10 m/s with 10 % turbulence of 1 mm
eddies, beside a lip of 0.5 mm a coflow of the burnt gas of the same
mixture at 2 m/s that holds the flame, steady RANS with k–ε, 240 × 45
cells, 2000 iterations. With the leading-point speed the mean front
c̃ = 0.5 closes on the axis 38 mm downstream of the slot; its length
gives a global consumption speed (inflow velocity times half-width over
front length) of 1.30 m/s, 5.7 % below the closure's own S_T along the
front (1.37 m/s on average). S_T reaches 1.58 m/s in the brush,
3.3 times S_L (2.2 times S_L,max). With the unstretched speed the
flame is longer (tip at 49 mm, 1.01 m/s): the leading-point flame
burns 1.28 times as fast, where the S_L^½ of the closure gives
√(0.718/0.474) = 1.231. With the table's own source of C (the flamelets'
laminar source at the mean C) the front closes at 24 mm; that run
does not settle into a steady state: its heat release keeps swinging
between 82 and 91 W over the last thousand iterations, also with the
chemistry relaxed four times more strongly (`relaxation = 0.05`).

The turbulence of this burner is weak for the flame: Ka of the cells
stays below 0.12 (u' ≈ 1 m/s, eddies of 1 mm against δ_L = 0.43 mm and
the strain efficiency of eddies that small), so the table is read close to
its unstretched flamelets; the leading-point speed, which takes the
fastest flamelet whatever the local stretch, is what makes the flame
faster. The ledger closes: the reaction heat 86.27 W against 85.80 W of
the inflowing hydrogen's heating value, the hydrogen atoms within 6·10⁻⁵
of their inflow. The closure's own heat line (the formation enthalpies of
the flamelets per unit of C it makes) is 3.2 % higher: a cell read at a
higher Karlovitz number burns up to the burnt bound of a stretched
flamelet, which holds more H₂O than complete burning of the fresh mixture
(2.6 % more at Ka 0.3 at this φ), and that C is trimmed back where the gas
flows on into cells read at less stretch.

**What it does not do yet.** A swirl burner with measured fields (the TU
Delft burner of the plan), a heat-loss axis of the table for flames near
cooled walls, the cross-diffusion of H in the progress variable (D433),
the leading-point speed at the leading edge of a PDF of Z (it is taken at
the cell's mean Z), unsteady RANS or LES of the flame brush; no measured
comparison of this flame (there is no measured counterpart, it is a model
demonstration). Tables run on one rank on the CPU.

[Recipe hydrogen-lean-premixed-h5](../recipes/species.md#hydrogen-lean-premixed-h5),
case in the [catalogue](../cases/flow.md), image by
`tools/plot/hydrogen_premixed.py`, check `python3 tools/check/hydrogen_premixed.py`.

---

<a id="hydrogen-flashback-h7"></a>
## hydrogen-flashback-h7. Lean hydrogen flashes back along a cold wall: the critical gradient of Lewis and von Elbe against a flame with chemistry in every cell

<img src="../figures/gallery/hydrogen_flashback_tube.png" alt="The lean hydrogen flame in the cold 4 mm tube at 1, 2, 4 and 6 ms, mirrored about the axis and coloured by temperature: at 0.35 m/s, the criterion's critical velocity, the flame curves into the flow and its edges near the wall lead it upstream from 5.4 to 3.3 mm; at 1.4 m/s the flow carries it downstream; below, the leading point over time for 0.35, 0.7 and 1.4 m/s, the 0.7 m/s flame standing still at 5.7 mm" width="761" height="749">

A premixed flame can run upstream into its premixer along a wall, where
the flow is slow. Stage H7 brings the classic criterion as a field of the
walls and a flame with chemistry in every cell that does it:

- **the derived field `flashback`** writes on every wall the velocity
  gradient of the flow at the wall, g_w = |τ_w|/μ (u_τ²/ν of the viscous
  sublayer under a wall function), and its margin g_w/g_c to the critical
  gradient of Lewis & von Elbe (1943, *J. Chem. Phys.* 11:75),
  g_c = S_L/δ_p = S_L²/(Pe_p α) with the penetration distance
  δ_p = Pe_p α/S_L and Pe_p = 10, the tube burner correlation
  Pe_flow = Pe_flame²/80 (Kalantari & McDonell 2017, *Prog. Energy
  Combust. Sci.* 61:249): below 1 the criterion expects flashback;
- **`foehn chemistry flamelet`** prints the thermal diffusivity of the
  fresh gas and g_c of a freely propagating flame. Lean hydrogen–air at
  φ = 0.5 (`flamelet_hydrogen_air_phi05_konnov.toml`): S_L = 0.474 m/s,
  α = 31.9 mm²/s, g_c = 705 1/s.

**The tube.** `flashback_hydrogen_tube_konnov.toml` puts this mixture
into a cold tube of 4 mm (wall at 298 K, a 2° wedge, 30 × 180 cells of
0.067 mm, 6.5 across the flame's thermal thickness of 0.43 mm) with the
parabolic profile of a developed laminar flow, chemistry in every cell
(konnov-h2, mixture-averaged diffusion with Soret, balanced splitting) and
a flat flame front at 6 mm to start. In this tube the wall gradient is
8 U/D, so the criterion's critical bulk velocity is U_c = g_c D/8 =
0.35 m/s. The derived field gives 8 U/D on the wall at the inflow within
0.03 %.

**What the flame does.** At the criterion's critical velocity the flame
does not stand still: within 2 ms it curves into the flow, its centre
falls behind and its edge 0.5 to 0.8 mm from the wall leads; the edge burns
at 1.5 to 1.8 times S_L against the fresh gas and reaches 1667 K, above
the adiabatic 1644 K, because hydrogen diffuses into the curved edge
faster than heat leaves it (Lewis number about 0.3). The whole flame runs
upstream at a steady 0.42 m/s. At four times the criterion's gradient
(1.4 m/s) it is carried downstream at 0.85 m/s. At twice the criterion's gradient
(0.7 m/s) the leading point stands still at 5.7 mm from 2 to 6 ms, within
one cell (0.07 mm): the critical velocity of the resolved flame is about
0.7 m/s, twice the criterion's. The criterion would
need Pe_p ≈ 5 in place of 10 to give this limit: a criterion built on
the planar speed S_L is not conservative for lean hydrogen. This is the
known trouble of the criterion with hydrogen; the literature finds Lewis
number and stretch effects at the flame's leading edge that S_L does not
carry (for example the FGM study of arXiv 2406.09727 with preferential
diffusion), and measured flashback limits of lean hydrogen in tubes are
graphical only in the sources we could read.

**Use it.** For a premixer: the cold flow with `derived = ["flashback"]`
and g_c from the flamelet, the walls coloured by the margin, and for lean
hydrogen a margin well above 1 (here the flame needed twice the
criterion's gradient). Turbulent boundary layers need higher gradients
still (Fine 1957, NACA TN 3977: about three times the laminar ones for
hydrogen): give the critical gradient directly there.

**What it does not do yet.** Turbulent flashback (LES, D436 later), the
measured flashback limits of a burner, a criterion with the flame's
stretch (the leading-point speed of stage H5 in place of S_L), heated
walls and the adverse pressure gradient ahead of a flame in a confined
duct; one mesh only (6.5 cells across the thermal thickness).

[Recipe hydrogen-flashback-h7](../recipes/species.md#hydrogen-flashback-h7),
cases in the catalogue ([flow](../cases/flow.md), [chemistry](../cases/chemistry.md)),
image by `tools/plot/hydrogen_flashback.py`, check
`python3 tools/check/hydrogen_flashback.py`.

---

<a id="hydrogen-supersonic-h6"></a>
## hydrogen-supersonic-h6. Supersonic hydrogen: the combustor of Burrows and Kurkov

<img src="../figures/gallery/supersonic_hydrogen_burrows_kurkov.png" alt="The supersonic hydrogen combustor of Burrows and Kurkov: temperature and OH mass fraction along the 35.6 cm duct; the hydrogen layer on the lower wall burns in its mixing layer with the hot Mach 2.44 air from the lip on" width="800" height="465">

Hydrogen enters a Mach 2.44 stream of hot vitiated air (1270 K) through a
slot of 4 mm parallel to the lower wall, at the speed of sound and 254 K.
No flame holder: the hot air heats the mixing layer until the hydrogen
ignites by itself (the measured onset lies near 18 cm behind the lip),
and the layer burns on to the exit. Burrows & Kurkov (1973, NASA TM X-2828) measured the total
temperature, the Mach number and the composition across the exit; the
NASA NPARC Alliance Validation Archive keeps the geometry, the inflow
states and the exit profiles (a work of the United States government).

The run puts together what step 33 and the hydrogen stages built: the
all-speed solver with the coupled algorithm and the hybrid flux, k-ω SST
with automatic wall treatment, konnov-h2 (11 species) on the compressible
density of the mixture, and the partially stirred reactor of stage H3 in
every cell (all are above 600 K) with C_mix 0.1, as the DLR H3 jet of
stage H3. The hydrogen comes from its plenum: a total-pressure inlet at
1.93 bar and 307 K that the slot chokes (a velocity inlet at Mach 1 is no
boundary condition: with its pressure from the cells the slot pumped
itself up to 146 bar). 13 992 cells, 3000 iterations, about 40 minutes on
two threads of a cloud machine; hydrogen atoms close to 0.1 %, the first
law to 5·10⁻⁴.

<img src="../figures/gallery/supersonic_hydrogen_exit.png" alt="Exit profiles of the Burrows and Kurkov combustor: total temperature, Mach number and the mole fractions of hydrogen and water across the duct, computed against the measurements" width="800" height="280">

**At the exit** (above): below 1.5 cm, in the hydrogen layer, the
computed total temperature, Mach number and mole fractions follow the
measurements. The hot layer lies where it was measured, its peak total
temperature at 1.8 cm (measured 1.9 cm), but it is 10 % cooler, 2684 K against 2984 K (judged within 15 %;
the first draft of the band, 10 %, was set before any run), and
its water peaks at 0.47 (measured 0.53 at 2.2 cm). Above it the
measured freestream reads 2390 to 2420 K and an H₂O mole fraction of
0.39, where the inflow state of the archive (1270 K at Mach 2.44) has a
total temperature of 2253 K with the thermo of konnov-h2 and 0.359: the inflow is taken as the archive gives it, not
fitted. **Ignition** comes too early: the first cell above 3500 °R
(1944 K, the criterion of the archive's study) lies 7.5 cm behind the
lip, where the measured onset is 18 cm and the archive's own computation
14 cm; OH forms from 1 cm on, in the wake of the lip, which holds the
flame. With the default C_mix 0.5 (a run of 2000 iterations) no cell
reaches 1944 K before the exit and the peak total temperature is 18 %
low.

**On a finer mesh** (28 926 cells, `--scale 1.0`, 3000 iterations, about
an hour on four threads) the numbers hold: ignition at 7.8 cm, the exit
peak total temperature 2697 K at 2.0 cm (−9.6 %), the water peak 0.47 at
1.8 cm. The 10 % shortfall is the model's, not the mesh's.

**What it does not do yet.** The ignition delay of the lip wake (the
reactor's mixing time sets it, not the chemistry alone); the finer mesh
is shown, not judged;
no compressibility corrections of the turbulence model; steady RANS
only, one rank on the CPU. The other cases of the plan
for stage H6, the supersonic lifted flame of Cheng et al. (1994) and a
hydrogen explosion in a closed vessel, come later.

[Recipe hydrogen-supersonic-h6](../recipes/species.md#hydrogen-supersonic-h6),
case in the [catalogue](../cases/flow.md), images by
`python3 -m tools.plot.supersonic_hydrogen`, check
`python3 tools/check/supersonic_hydrogen.py`.

---

<a id="hydrogen-swirl-burner-h5"></a>
## hydrogen-swirl-burner-h5. Swirl in an axisymmetric wedge: the TU Delft swirl burner on pure hydrogen

<img src="../figures/gallery/swirl_burner_hydrogen_flame.png" alt="The TU Delft swirl burner on hydrogen, a 5 degree wedge mirrored about the axis: the temperature with the computed flame and the flame zone of the measured OH-PLIF above the axis, the NO below" width="800" height="507">

Gas-turbine burners stabilise their flames with swirl. The mean flow of
such a burner is axisymmetric, so a wedge of a few degrees, one cell
thick in the angle, can hold it, if the wedge carries the swirl. Before
D469 it could not: its side planes are symmetry planes, whose mirror
image turns a swirl w = u·e_θ into a flow through the plane, so they held
it at zero like walls. Now the side planes take the image of the cell
turned by the wedge angle, u_g = M_n(M_P u_P), for the gradients and the
viscous stress (the hoop terms of the vector Laplacian, the shear ∂w/∂r
that makes turbulence), and the cells get the centrifugal and Coriolis
terms ρ w/r (w e_r − u_r e_θ); the planes carry no mass. A wedge without
swirl gives the same numbers as before, bit for bit. `[mesh] wedge`
revolves a 2D file mesh of the (x, r) half plane.

**Verification** against exact solutions (laminar, three nested meshes):

| Case | Flow | Wedge | Observed order |
|---|---|---|---|
| `rotating_pipe_wedge` | a pipe turning about its axis, the fluid in rigid rotation to the axis | 5° | 2.54, 2.51 |
| `taylor_couette_wedge` | Taylor–Couette flow between two cylinders, Re 50 (the analytic type takes any axis) | 1° | 2.52, 2.38 |
| `swirling_outflow_wedge` | swirl carried out of a cylinder by a radial flow, w = A/r + B r³ (analytic `swirling-outflow`) | 1° | 1.92, 1.99 |
| `pipe_wedge` | Hagen–Poiseuille flow, no swirl: unchanged | 0.5° | 2.07, 2.04 |

The swirling outflow needs the narrow wedge: the turned image takes the
cell-centre swirl to the plane, which leaves an error of order θ² (about
1e-3 of the swirl at 5°, the same on every mesh).

**The burner.** The TU Delft partially premixed swirl burner of the
4TU.ResearchData set of Link, de Domenico, Gangoli Rao and Eitelberg (CC
BY 4.0, doi 10.4121/7e680c48-7408-4e35-8880-10220814afd5.v1; geometry
and operating point of Link et al. 2025, *Int. J. Hydrogen Energy*,
doi 10.1016/j.ijhydene.2024.12.286) on pure hydrogen: an axial swirler
(swirl number 1.1) feeds a mixing tube of 24 mm, 20 % of the air comes
through an 8 mm port in the swirler's hub along the axis, the hydrogen
through four holes in the tube wall (one slot of their area in the
wedge); φ 0.62, 5.1 g/s of air, 11.1 kW on the lower heating value
(nominal 12 kW). The run (`swirl_burner_hydrogen_tud.toml`, a 5° wedge of
13 236 cells, steady RANS with k-ω SST, 3000 iterations, about 27 minutes
on four threads of a cloud machine) reads the premixed flamelet table of stage H5 (konnov-nh3, φ
0.4 to 1, Karlovitz 1 and 3, NO as a transported slow species) with the
turbulent flame speed closure and the leading-point speed. Its first law closes:
the net heat of the ledger, 152.8 W, is 1.2 % below the 154.7 W that the
hydrogen of the wedge carries on its lower heating value (judged within
5 %), the hydrogen atoms leave through the exit 0.7 % short of the inflow
(judged within 2 %), and the mixing-cup temperature of the exit, 1873 K,
is the burnt temperature of the φ 0.62 flamelet, 1874 K (judged within
1 %; the walls are adiabatic). The booked reaction heat, 191.5 W, is
larger: hydrogen diffuses into a stretched lean flame faster than heat
leaves it, so the burnt ends of the stretched flamelets hold more water
than complete combustion of their mixture gives, and the cells that the
table holds at those ends give the excess back (−38.7 W, 20 % of the
release). These three judged quantities were chosen after the first run
with this table; the first draft judged the booked release within 5 %
and the held heat below 5 %, which reads the water of the stretched
flamelets as a loss.

**The flame** (top picture, above the axis): it anchors at the lip of
the mixing tube, as the flame zone of the measurement (its OH-PLIF at half
the peak, folded about the axis) does. The measured flame is compact: it
ends 29 mm after the dump at r 20 mm and closes on the axis between 5 and
21 mm. The computed one opens wider and reaches further, to 43 mm and
r 27 mm, and closes on the axis only at 32 mm, because its axial jet has
stalled (below). The hottest gas, up to 2355 K, sits in the corner of
the chamber: the hydrogen enters at the tube wall and in the run stays
near it (at the dump the gas at the wall is rich, φ 1.8, the axis carries
air), so it reaches the outer recirculation at φ 0.85 to 1.5, where most
of the NO forms.

<img src="../figures/gallery/swirl_burner_hydrogen_piv.png" alt="Axial velocity of the swirl burner on the axis and across the chamber at 5, 10, 20 and 40 mm after the dump, computed against the mean PIV of the measurement" width="800" height="256">

**Against the PIV** (above; the mean PIV of case Sw11_AAI20_P12_H2_100,
both sides of the axis): the swirling jet leaves the tube on the right
radius and opens into the chamber as measured at 5 mm, but the run misses
the axis. The measurement has no inner recirculation zone: the axial air
holds 16 m/s on the axis at the dump and 10 m/s at 80 mm. In the run the
axial air jet loses its speed in the mixing tube already (17 m/s after
the hub, 12 m/s at the dump), and an inner recirculation zone opens
26 mm after the dump and reaches to 192 mm (−2.7 m/s at its strongest on
the axis). The dataset's cold PIV of the mixing tube
(helium in place of the hydrogen, 20 % axial air) shows why: there the
axial air keeps 15.2 to 16.5 m/s on the axis through the 41 mm of tube
it sees. The swirl that turns about the jet holds its turbulence down
(a rotation whose circulation grows outwards is stable); an
eddy-viscosity model does not know this and mixes the jet away. The RMS
of the computed axial velocity against the mean PIV over r ≤ 40 mm is
7.76 m/s (63 % of the bulk velocity 12.26 m/s; 5, 10, 20, 40 mm:
3.38, 6.50, 8.26, 10.92 m/s); the band of 30 % drafted before the first
run is missed, and the comparison is shown, not judged (the owner's
choice). The authors computed the mixing with
LES (Link et al. 2025, doi 10.1016/j.ijhydene.2025.05.070).

<img src="../figures/gallery/swirl_burner_hydrogen_flow.png" alt="Axial velocity of the swirl burner with the lines where it changes sign above the axis, the swirl velocity below" width="800" height="507">

**NO.** The analyser in the outlet read 6.28 ppm (dry, 15 % O₂). The run
gives 8.9 ppm at the exit, dry at 15 % O₂ (13.8 ppm wet, 9.1 % O₂
dry), from an adiabatic table: the chamber of the measurement loses heat
through its walls and its flame sits elsewhere, so this is no test of the
NO model (shown, not judged).

**What it does not do yet.** The curvature correction and the QCR of
SST in a wedge with swirl (refused: they take the gradient of a tensor
that the wedge planes do not turn yet); a Reynolds stress model or LES
for the swirling jet; the precessing vortex core and the thermoacoustics
of the burner (a steady axisymmetric run has neither); the heat loss of
the chamber walls; the discrete fuel jets (one slot of their area);
one mesh.

[Recipe hydrogen-swirl-burner-h5](../recipes/species.md#hydrogen-swirl-burner-h5),
cases in the catalogue ([flow](../cases/flow.md), [chemistry](../cases/chemistry.md)),
images by `python3 -m tools.plot.swirl_burner_hydrogen`, check
`python3 tools/check/hydrogen_swirl_burner.py`.

---

<a id="flamelet-heat-loss-f1"></a>
## flamelet-heat-loss-f1. Flames beside cooled walls: flamelet tables with heat-loss levels, and ammonia with hydrogen

<img src="../figures/gallery/slot_flame_ammonia_hydrogen_cooled.png" alt="A laminar slot flame of 60 % ammonia and 40 % hydrogen in air between two walls at 350 K, mirrored about its symmetry plane: the temperature falls from 2136 K in the burnt gas to the wall temperature in thin layers along both walls, the heat-loss level the cells read the table at rises towards the walls, and NO formed in the flame cools with the gas" width="800" height="1116">

A flamelet table holds the states of flames that lose no heat. Next to a
water-cooled liner the burnt gas does: it gives its heat to the wall, its
temperature falls, its reactions slow down and the NO it makes freezes.
Stage F1 gives the premixed tables a sixth axis, the heat-loss level η,
and the flows a transported enthalpy deficit ψ that tells each cell how
far down that axis it is. Stage F2 brings ammonia, the hydrogen carrier
that brings its own nitrogen into the flame, to the flamelets and tables.

**The levels.** At level η a state has given up the share η of the
sensible enthalpy of its adiabatic node above a floor temperature (the
colder stream by default): h = h_ad − η (h_ad − h(Y_ad, T_floor)). The
states between come from burner-stabilised flamelets (van Oijen & de
Goey 2000): flames anchored on a cooled burner at a fraction of their
free mass flux ρ_u S_L lose heat to it, the more the lower the flux.
Each equivalence ratio gets six of them, at 0.7, 0.45, 0.3, 0.2, 0.12 and
0.07 of its own ρ_u S_L (`burner_flux_ratios`). At each progress c they
sit at the level their own enthalpy gives, and the table is linear in η
between them; past the coolest one (about η 0.3) the composition
freezes, the enthalpy runs on to that of the frozen mixture at the floor
temperature at η = 1, and the sources fade linearly to zero there, where
a state is quenched. The first version kept the composition of every adiabatic
node at all levels and took the rates of the mechanism at the cooled
state: its hot radicals at low temperature made the source of C *rise*
with the loss, about 40 times the adiabatic peak at the wall temperature.
A table without `heat_loss` is the same as before; the η = 0 level of a
table with levels is the table without them, bit for bit, and a flow
reads both alike.

<img src="../figures/gallery/flamelet_heat_loss_levels.png" alt="Four panels of the premixed table of the stoichiometric ammonia-hydrogen blend: temperature, source of the progress variable and production of NO over the normalised progress, one line per heat-loss level; the temperature falls with each level, and the two sources fall from peaks of about 180 and 53 kg per cubic metre and second to almost nothing by level 0.35; the fourth panel shows the laminar speeds of the ammonia and blend flamelets against measurements" width="800" height="608">

**The deficit.** `[chemistry] enthalpy_deficit = "<scalar>"` carries ψ
(J/kg, ≤ 0) with the diffusivity λ/c_p. Its source is the heat that the
walls of the energy equation take from their cells: the walls' boundary
coefficients at the temperature the table holds, linearised in ψ through
dT/dψ = 1/c_p. A cell reads the table at the level whose enthalpy lies ψ
below the adiabatic one; h is linear in η between the levels, so the
inversion is exact. Field `heat_loss_level`; the chemistry line of the
log gives the heat of the walls and the range of the levels.

**The lean hydrogen flame beside a cooled wall**
(`slot_flame_hydrogen_cooled_wall.toml`, konnov-h2, φ 0.5, laminar
steady 2D, 9750 cells, 3000 iterations, about 5 minutes on four
threads): a 6 mm slot at 1.5 m/s with a pilot of its own burnt gas up to a
wall at 350 K, 30 mm long. The heat the table link gives ψ, −0.8799 W,
is the conduction of the ledger through the two cooled walls, 0.8797 W
(2e-4). The deficit leaving through the outlet, −0.7972 W, is the wall
heat plus the heat conducted in across the inlets (+0.098 W) within
+2.0 % (band 5 %): ψ diffuses with λ/c_p, the ledger conducts the held
temperature. The cells held by the table give −0.203 W (−5.0 % of the
reaction heat 4.04 W, shown): the lean hydrogen table of mixture-averaged
flamelets holds about −0.15 W with adiabatic walls already, since the
adiabatic enthalpy of its nodes varies with c (hydrogen diffuses ahead
of the heat) while the flow carries Z and C with one diffusivity. The burnt gas
at the outlet runs from 1641 K at the axis to 395 K at the wall.

**Ammonia.** The free flamelets of konnov-nh3 (mixture-averaged, 298 K,
1 atm, φ 1): ammonia–air burns at 7.38 cm/s against the measured 6 to
7 cm/s; 60 % ammonia with 40 % hydrogen (by volume) at 28.1 cm/s against
about 35 cm/s (Ichikawa et al., as gathered in the review of laminar
burning velocities of ammonia flames, *Energies* 18 (2025) 6000, CC BY):
at the lower edge of its band of ±20 %; with Soret 26.9 cm/s.
`table_ammonia_hydrogen_heat_loss_konnov.toml` builds the blend's table,
φ 0.8 to 1.2 with the same eight levels and the production and
destruction of NO (35 flamelets, 31 minutes on one core; a flame of C
alone with it burns within 0.045 % of each free flamelet).

**The blend beside a cooled wall** (top picture,
`slot_flame_ammonia_hydrogen_cooled_wall.toml`, φ 1 at 1 m/s, pilot at
2136 K, 3000 iterations, about 13 minutes on four threads): the cone
stands on the pilot's edge and closes at 10 mm, the burnt gas cools
along both walls to 411 K at the outlet (2102 K on the axis). The walls'
heat in ψ, −1.3653 W, is the ledger's wall conduction 1.3648 W (4e-4);
the deficit out, −1.2003 W, matches the walls plus the heat conducted in
across the inlets (+0.207 W) within +3.7 % (band 5 %); the held cells
give −0.074 W (−1.8 % of the reaction heat 4.12 W, shown). 194 cells of
fresh gas (c < 5·10⁻⁴, below 311 K) next to the lip read the last level:
there the levels span almost no enthalpy. NO: the stoichiometric blend
makes fuel NO, about 1 % by mass in its burnt gas (11 000 ppm dry at the
outlet, shown). Along the cooled walls the carried NO falls towards the
1.3·10⁻³ of the coolest burner flamelets: the table's destruction at the
cooled states is first order in NO, and those flames lost their heat
before they made their NO. Cooled burnt gas of a real liner would keep
more of it; NO near cold walls needs flamelets that cool after they
burn (a gap below).

**What it does not do yet.** The turbulent flame speed closure ignores
the levels (it takes S_L of the adiabatic flamelets); radiation and the
interfaces of conjugate heat transfer do not feed ψ yet, only walls of
the energy equation; diffusion tables get only the frozen, faded levels
(no non-adiabatic counterflow flamelets); no unsteady flamelets, no
cross-diffusion of H; one mesh, laminar flames only, and the steady
slot flames do not settle below their residual targets (LIM003).

[Recipe flamelet-heat-loss-f1](../recipes/species.md#flamelet-heat-loss-f1),
cases in the catalogue ([flow](../cases/flow.md), [chemistry](../cases/chemistry.md)),
images by `python3 -m tools.plot.flamelet_heat_loss`, check
`python3 tools/check/flamelet_heat_loss.py`.

---

<a id="turbulent-flames"></a>
## 351. A piloted turbulent jet flame with the eddy dissipation concept and model

<img src="../figures/gallery/jet_flame_edc_fields.png" alt="Three panels of an axisymmetric jet flame from x/D 0 to 60, mirrored about its axis. Top, temperature: two thin hot layers start at the pilot lips at r/D about 0.6 and 1.3, widen downstream into a red band above 2200 K at r/D 1.3 to 2, close over the cold fuel core near x/D 40 and fill the whole jet with gas above 2200 K from x/D 50. Middle, CO mass fraction: a yellow core inside the flame, up to 0.15 on the axis around x/D 40, zero in the air outside. Bottom, heat release rate on a log scale: brightest at the pilot lips (about 2500 MW/m³), then a band 10 to 300 MW/m³ along the flame sheet that reaches the axis near x/D 55." width="1200" height="900">

`jet_flame_edc_jl4.toml` is a piloted methane jet flame with the geometry
and inlets of Sandia Flame D (Barlow & Frank 1998): a jet of 7.2 mm
diameter of 25 % methane and 75 % air by volume at 294 K and 49.6 m/s
(Re 22 400), a pilot annulus out to 18.2 mm of burnt lean gas at 1880 K
and 11.4 m/s, and air at 0.9 m/s around it. The run is steady RANS on a
2° wedge of 120 × 54 cells over 0.5 m (69 D), standard k–ε with
C_ε1 = 1.60 (the round-jet correction of Pope 1978), and the eddy
dissipation concept with the four-step mechanism of Jones & Lindstedt
(1988). In every cell above 500 K the fine structures, the fraction
γ* = (2.1377 (ν ε/k²)^¼)² of the mass in which the turbulence dissipates
(Magnussen 2005), burn over their residence time τ* = 0.4083 (ν/ε)^½ as a
constant-pressure reactor with the stiff integrator of SF2 (the same cell
body as the laminar flames and the GPU entry), and the mean rate is
ρ κ (Y* − Y) with κ = γ*/(τ* (1 − γ*)). The flame anchors at the pilot
lips, where the heat release is highest, runs as a thin sheet outside the
fuel core, closes over the cold core near x/D 40 and peaks at **2401 K on the
axis at x/D 63** (2289 K before the energy equation of the mixture was
conservative in h_s, gallery 387e); CO reaches 15 % by mass in the rich core, where the fine
structures turn methane into CO and H₂ faster than the oxygen can follow.

<img src="../figures/gallery/jet_flame_edc_profiles.png" alt="Left: along the axis the temperature of the eddy dissipation concept rises slowly from 294 K to 700 K at x/D 30, steeply to 1500 K at x/D 40 and on to its peak of 2401 K at x/D 63; the dotted curve of the eddy dissipation model leaves it from x/D 20, rises steeply from x/D 33 to 1900 K at x/D 40 and peaks at 2483 K at x/D 63. Methane and oxygen fall to zero between x/D 30 and 40, CO peaks at 0.15 at x/D 39, water and CO2 rise behind it. Right: radial temperature at x/D 15, 30 and 45; the concept peaks at 2241, 2255 and 2283 K at r/D 1.35, 1.7 and 1.8, the model at 2236, 2260 and 2304 K slightly closer to the axis, and at x/D 45 the model is 2126 K on the axis against 1744 K." width="1200" height="480">

**Against the measurements.** The temperature of the reaction zone is the
known weakness of the standard concept in this flame: with the same
constants Saini et al. (2021, arXiv 2103.01450) found the peak in the
shear layer about 500 K above the Raman measurements at x/D = 15 and
450 K above at x/D = 30, and 150 K below at x/D = 45. The run behaves
the same way: its shear-layer peaks of 2241 K at x/D = 15 and 2255 K at
x/D = 30 are near the adiabatic temperature of the jet fuel, which the
measured flame does not reach there (finite-rate effects and local
extinction near the nozzle). The TNF data of the flame (Sandia, scalar
data archive) are not part of this repository yet, so the run is not
compared point by point: **this case is a demonstration**, not a
validation, and the bands of the comparison are a gap. The
`jet_flame_edm_wd2.toml` case burns the same flame with the eddy
dissipation model and the two-step mechanism of Westbrook & Dryer
(1981): each reaction at the mixing rate A ε/k (A = 4, B = 0.5, Magnussen
& Hjertager 1977), capped by its Arrhenius rate; the CO oxidation and
the CO₂ dissociation of that mechanism are a pair whose net rate the
mixing caps. It peaks at 2483 K on the axis at x/D 63 and 2236 K in the
shear layer at x/D 15: above the equilibrium flame temperature, because
two global steps that end in CO₂ and water do not dissociate. Its heat
release in the domain is 92.6 W, that of the concept 93.2 W (94 and
95 % of the lower heating value of the fuel that flows in before
gallery 387e). Limiting the two steps of the
pair each on its own let the fast dissociation undo the mixing-limited
oxidation: the first run kept 11 % CO in the flame, and a transient
start released heat with the wrong sign.

**How it is built.** `interaction = "edc"` adds the fine structures to
the cell body of SF2b: the integrator takes a residence time per cell
(a new per-cell array of the kernel and its PTX entry). In a transient run
each step takes the exact increment of dY/dt = κ (Y* − Y) over Δt,
(1 − e^(−κΔt))(Y* − Y), one factor per cell, so every element is
conserved. In a steady run the rates are renewed every `update_every`
outer iterations; the rate at the current state and its implicit part
are relaxed (`relaxation`), the sinks go on the diagonal of the species
rows, and the heat release is linear in the species, q = A + Σ B_j Y_j,
taken with the mass fractions of each refresh of the energy. That last
point matters: a heat release held from the state of the renewal heats
the cell by the factor (a_P + ρVκ)/a_P more than the implicit rows
convert, and the first runs climbed above 4000 K. Relaxing the source
κY* instead of the rate pulled cells back towards older fine structures
and gave negative heat release in 14 % of the flame while it formed.

**What the runs report.** 3655 cells react, τ* runs from 7.4 µs to
0.87 ms, γ* is held at its guard of 0.75 in 456 cells (the lips of the
pilot). The elements close to 3·10⁻⁵ of their inflow. The concept runs
1500 iterations in about 15 minutes on 4 cores; its residuals level at
about 3·10⁻⁵ from iteration 1200, while the axis temperature and the
heat release of iterations 1450, 1600, 1900 and 2500 (three runs) agree to
1 K and 10⁻⁴, so the case stops at 1500 and does not require the
residual tolerance. The eddy dissipation model runs with `relaxation =
0.2`; its residuals swing about 2·10⁻⁴ from iteration 1500 on, and the
temperatures of iterations 2000 and 3000 agree to 3 K, the heat release
to 2·10⁻³, so it stops at 2000 iterations (2.5 minutes). Transient runs of
both, 30 steps of 2 µs on a coarser mesh, run and stay bounded; with
Westbrook & Dryer the hot pilot gas first dissociates towards the
balance of that mechanism's own kinetics (its 0D reactor from the pilot
state at 1880 K loses 25 K in 1 ms), which shows as a negative heat
release in the first steps.

**What this version does not do.** No partially stirred reactor, no
local constants of the concept (Parente et al. 2016) and no flamelet
tables: the follow-ups for the temperature of this flame. No OH in the
images: the four-step mechanism has none, and the run with GRI-Mech 3.0
has not been made. The inlet of the jet is a uniform 49.6 m/s, not the
fully developed pipe profile of the experiment. No bluff-body flame yet.
No radiation (the measured flame loses a few per cent of its heat by
radiation). The first-law balance closes to 1.3·10⁻⁴ (concept) and
0.23 % (model) with the energy equation in the mixture's sensible
enthalpy (gallery 387e); with the temperature form alone
(`mixture_enthalpy = false`) the model missed 5.7 %, and the flames ran
110 to 170 K cooler on the axis. Not on ranks (the variable density is not on ranks yet).

**What is checked.** The fine-structure formulas and the eddy dissipation
rates (mass conserved, mixing-limited) by unit tests; the kernel's
per-cell residence time bitwise against the cell body; the refusals of
an interaction without a turbulence model, a turbulence model without an
interaction, the eddy dissipation model with reversible reactions and
bad constants (CHM001, CHM003). Both flames run in the long CI set.

Files: `output/<case>/chemistry.csv` (heat release, net production of
each species, failed cells, cells at the guard and the range of τ* per
renewal), `fields.vtkhdf` with `heat_release_rate`,
`fine_structure_fraction`, `fine_structure_time` and every
`Y_<species>`. [Recipe 351](../recipes/species.md#turbulent-flames),
cases in the [catalogue](../cases/flow.md), images by
`python3 -m tools.plot.jet_flame_fields`.

---

<a id="fuel-surrogate"></a>
## 406d. A solid fuel as a gas: the surrogate of a generic refuse-derived fuel and the gas at the bed surface

<img src="../figures/gallery/fuel_surrogate_generic_rdf.png" alt="Three panels. Left: one kilogram of a generic refuse-derived fuel as received, stacked: 0.200 moisture, 0.096 ash, volatiles as 0.206 CH4, 0.335 CO, 0.053 CO2 and a little H2 and H2O, 0.088 char, and a thin band of sulphur, chlorine and nitrogen that the gas does not carry. Middle: the lower heating value of 16.31 MJ/kg split into 13.89 MJ/kg in the volatiles, 2.88 in the char, 0.02 in the sulphur and minus 0.49 for the moisture, recovered exactly; the species can carry 16.14 to 16.68 MJ/kg of this fuel. Right: the mole fractions of the gas stream at the bed surface, 2.738 kg/s at 850 degrees Celsius: N2 0.607, H2O 0.109, O2 0.079, CO 0.076, CO2 0.067, CH4 0.058, H2 0.004." width="800" height="283">

A solid fuel enters a gas-phase model as an equivalent gas (step 35, [BFB-2a](../requirements/step35-solid-fuels-fluidized-beds.md), D464). `foehn fuel surrogate` reads what was measured and what is assumed, apart:
* **Measured (`[fuel.measured]`):** the ultimate analysis (C, H, O, N, S, Cl), ash, moisture, volatile matter, and the heating value, dry or as received, lower or higher.
* **Assumed (`[fuel.assumed]`):** the volatile species (default CH4, CO, CO2, H2, H2O) and one molar ratio for each species beyond four; the char is the fixed carbon as pure carbon, the fuel nitrogen leaves as N2.

The split solves the C, H and O balances and the energy balance Σ n h°_f = h_volatiles together (Thunman et al. 2001): the formation enthalpy of the fuel follows from its lower heating value, so the gas carries exactly the heating value that was measured. Sulphur and chlorine (as HCl) are not carried and are reported with their share of the heating value.

| Generic refuse-derived fuel (dry: C 50, H 6.8, O 29.4, N 0.9, S 0.3, Cl 0.6, ash 12 %; moisture 20 %, volatiles 77 %; LHV 21.0 MJ/kg dry) | Result |
|---|---|
| lower heating value as received | 16.3115 MJ/kg, recovered exactly |
| elements C, H, O | closed to 2·10⁻¹⁶ |
| volatiles (CO/CO2 = 10, the assumed ratio) | CH4 0.206, CO 0.335, CO2 0.053, H2 0.0018, H2O 0.0066 kg/kg |
| the range CO/CO2 may take for this fuel | 7.8 to 19 (outside it a species turns negative) |
| heating values the five species can carry | 20.8 to 21.4 MJ/kg dry (20.5 to 22.9 with C2H4 of `gri30`) |

The band in the last row is a finding, not a defect: with CH4 the only hydrocarbon, the elements of this fuel fix the heating value within 3 %. The correlation of Channiwala & Parikh (2002) gives 20.7 MJ/kg for this analysis, just outside, and the tool refuses it with the band and the species that would widen it (FUE001). The example therefore takes 21.0 MJ/kg.

With `[bed]` the tool also writes the gas at the surface of a bubbling bed at its preset temperature (D463), as a `mass-flow-inlet` fragment for the flow case (`--toml`): the fluidising air less the oxygen that the char (all of it, half to CO) and a quarter of the volatiles took in the bed, plus the volatiles, the moisture and the char's CO and CO2. For 0.6 kg/s of fuel and 2.2 kg/s of air at 200 °C into a bed at 850 °C: 2.738 kg/s of gas (bed air ratio 0.68) that carries 6.87 MW of the 9.79 MW of the fuel, and the bed must give off 0.39 MW to its tubes or walls to stay at 850 °C. Every stream closes its elements to round-off.

Limitations:
* **One char, pure carbon:** no char hydrogen or oxygen, no tar.
* **No sulphur and chlorine chemistry:** they are reported, not carried.
* **The bed is a balance, not a model:** what burns in the bed is assumed (`char_burnt`, `char_to_co`, `volatiles_burnt`); BFB-6a computes it.

```sh
target/release/foehn fuel surrogate examples/cases/fuel/surrogate_generic_rdf.toml --toml output/fuel/bed.toml
target/release/foehn fuel surrogate examples/cases/fuel/surrogate_generic_rdf.toml --json > output/fuel/surrogate.json
python3 -m tools.plot.fuel_gas surrogate docs/figures/gallery output/fuel/surrogate.json
python3 tools/check/fuel_gas_bfb2.py
```

[Recipe 406d](../recipes/species.md#fuel-surrogate) · [↑ back to top](#species-and-reacting-flows)

---

<a id="fuel-gas-mechanisms"></a>
## 406e. Global mechanisms for the gas of a solid fuel against GRI-Mech 3.0

<img src="../figures/gallery/fuel_gas_mechanisms.png" alt="Three panels over the start temperature of a constant-pressure reactor of the fuel surrogate gas. Left: the ignition delay (half the temperature rise) at 5 percent oxygen falls from 4.4 s at 900 K to 0.01 s at 1400 K with GRI-Mech 3.0; Westbrook-Dryer oxy with hydrogen ignites 10 to 30 times sooner, Jones-Lindstedt about 100 times, Jones-Lindstedt oxy with its fast hydrogen step 400 to 2300 times. Middle: the CO burnout time from the CO peak over that of GRI-Mech 3.0 on a log axis with the band of a factor 1.5 shaded: Westbrook-Dryer oxy with hydrogen stays near the band at 5 percent oxygen and phi 1, and is 2 to 6 times too slow in lean air; both Jones-Lindstedt schemes are 3 to 50 times too fast. Right: the equilibrium temperature of the global species minus that of GRI-Mech 3.0 over the oxygen of the oxidiser: within 5 K at 2 and 5 percent, up to 25 K at 10 percent and 15 to 92 K in air, rising with the start temperature." width="800" height="263">

The gas of a solid fuel burns over global mechanisms in a furnace model (D461). Which one, and how far can it be trusted? `foehn chemistry compare` runs a set of mechanisms against a detailed reference over a matrix of 0D constant-pressure reactors (step 35, [BFB-2b](../requirements/step35-solid-fuels-fluidized-beds.md)). Here the fuel is the surrogate gas of gallery 406d. The matrix spans the conditions of a staged furnace:
* start temperatures 900 to 1400 K;
* 2 to 21 % O2 in the oxidiser;
* equivalence ratios 0.5, 1 and 2;
* 0 to 40 % flue gas recirculation in the oxidiser.

That is 216 states × 4 mechanisms in 22 s on 4 cores. Each mechanism is judged against GRI-Mech 3.0 by its equilibrium temperature and by its CO burnout time, measured from the CO peak to 95 % burnout. The ignition delay is reported and not judged, since global schemes do not hold it.

New built-in mechanisms, the refits of Andersen et al. (2009) for diluted, CO2- and H2O-rich gas (numbers as reproduced in Galletti et al. 2013):
* **`westbrook-dryer-oxy`:** the CO oxidation with [H2O]^0.5 and a CO2 dissociation, consistent with K_c to 10 %.
* **`jones-lindstedt-oxy`:** a refitted hydrogen step. As printed, its forward and reverse rates sit 152, 29 and 12 times off K_c at 1000, 1500 and 2000 K, and a reactor overshot its own equilibrium temperature by up to 170 K. The forward step stays as printed and the reverse rate comes from K_c (maintainer's decision, 2026-12-10).
* **`westbrook-dryer-oxy-h2`:** the first with the hydrogen step of the second, all steps one-way, so the eddy dissipation model can burn a fuel gas with H2 (the reverse with 87.9 instead of 97.9 kcal/mol holds K_c within 5 %).

| Over the 216 states | Jones–Lindstedt | Jones–Lindstedt oxy | Westbrook–Dryer oxy + H2 |
|---|---|---|---|
| T_eq − T_eq,GRI, up to 5 % O2 | ≤ 3.7 K | ≤ 3.7 K | ≤ 3.7 K |
| T_eq − T_eq,GRI, 10 % O2 / air | ≤ 24.5 K / ≤ 92 K | same | same |
| CO burnout within a factor 1.5 (T₀ ≥ 1100 K) | 9 of 123 | 5 of 123 | 19 of 123 |
| CO burnout ratio, φ = 1, 5 % O2 (median) | 0.03 | 0.02 | 0.55 |
| CO burnout ratio, φ = 0.5, air (median) | 0.20 | 0.20 | 4.2 |

**Read the table with care.** The equilibrium band holds where a furnace burns (diluted, below 10 % O2). In air the global species cannot dissociate, so they end up to 92 K hot. The burnout band fails for all three: the two Jones–Lindstedt schemes burn CO 3 to 50 times faster than GRI-Mech 3.0, while Westbrook–Dryer oxy is near the band at φ = 1 and 4 to 6 times too slow lean. Westbrook–Dryer also cannot reach the rich equilibrium (no reforming, no shift): at φ = 2 it ends up to 134 K above it with CH4 left. In a furnace model with the eddy dissipation model the mixing caps these rates, which is why the schemes are used at all; the gap stays open and is reported, not hidden.

The surrogate gas in GRI-Mech 3.0 alone (`reactor_fuel_surrogate_gri30.toml`, air at φ = 0.8 and 850 °C) ignites after 60 ms and ends at its equilibrium, 2447.7 K, within 4·10⁻⁵ K, with the elements to 10⁻¹³: the step 35 acceptance of the adiabatic surrogate.

Limitations:
* **0D only:** no flame, no strain.
* **Ignition not judged:** the global schemes ignite 10 to 2300 times sooner than GRI-Mech 3.0 (5 % O2, φ = 1).
* **Our own refit:** `fuel-gas-gri-refit` fits the burnout to GRI-Mech 3.0 over this matrix ([gallery 406u](#fuel-gas-refit)).

```sh
target/release/foehn chemistry compare examples/cases/chemistry/compare_fuel_gas_mechanisms.toml
target/release/foehn chemistry reactor examples/cases/chemistry/reactor_fuel_surrogate_gri30.toml
python3 -m tools.plot.fuel_gas mechanisms docs/figures/gallery output/compare_fuel_gas_mechanisms/compare.csv
```

[Recipe 406e](../recipes/species.md#fuel-gas-mechanisms) · [↑ back to top](#species-and-reacting-flows)

---

<a id="furnace-reacting"></a>
## 406g. A staged furnace burns the gas of a solid fuel

<img src="../figures/gallery/furnace_staged_reacting.png" alt="Five maps of the furnace freeboard 6 m wide and 20 m high with the eddy dissipation model. Temperature: the bed gas heating from 850 to about 1400 degrees Celsius below 2.5 m as it burns, a hot central plume above 1600 degrees from the secondary air at 3 m to the top, cool pockets of air beside the walls between 3 and 8 m; a white line marks 850 degrees. O2: about 0.09 in the bed gas, 0.23 in the air beside the walls, none in the core of the plume up to 13 m, about 0.07 above. CO: 0.077 in the bed gas below the secondary air, a narrow core of CO in the plume that burns out by 13 m, almost none above. Heat release on a scale of 0 to 0.5 MW per cubic metre: an even 0.1 MW per cubic metre in the bed gas below the secondary air, thin sheets where the air jets meet the bed gas, and the plume edges up to 13 m. Time above 850 degrees: 0 to 2 s below 8 m, rising to 4 s at the top beside the walls and 3 s in the plume." width="800" height="493">

The freeboard of [gallery furnace-age-bfb1](scalars.md#furnace-age-bfb1) now burns the gas of a solid fuel instead of a prescribed heat release (step 35, [BFB-2c](../requirements/step35-solid-fuels-fluidized-beds.md)). It is a generic 2D slice, 6 m wide, 20 m high and 1 m deep, with no plant modelled:
* **Bed:** its surface releases the bed stream of gallery 406d, written by `foehn fuel surrogate --toml`: 2.738 kg/s at the preset bed temperature of 850 °C, carrying CH4, CO, H2, the moisture, the CO and CO2 of the char and the oxygen the bed left over, 6.87 MW of heating value.
* **Fuel:** 0.6 kg/s of a generic refuse-derived fuel, 9.79 MW per metre of depth.
* **Staged air:** at 200 °C, secondary at 3 m (2 × 0.8 kg/s) and tertiary at 8 m (2 × 0.5 kg/s); with the fluidising air, 1.48 times the stoichiometric air.
* **Reacting flows:** the eddy dissipation model over the one-way steps of `westbrook-dryer-oxy-h2` (gallery 406e), each capped by its kinetics; the eddy dissipation concept and the partially stirred reactor with finite-rate chemistry as references (below).
* **Walls:** membrane walls at 300 °C. No radiation yet, so the walls take heat by convection only and the gas stays far hotter than in a boiler.

| Furnace exit (EDM, 3000 iterations, about four minutes) | Value |
|---|---|
| heat release | 6.89 MW; the bed gas carries 6.87 MW of heating value |
| heat release over the last 2000 iterations | mean steady to 0.1 %, swinging ±2 % between iterations |
| mass flows of the inlets | as given, to round-off |
| first-law balance | 0.2 % of the largest term |
| temperature (mass-weighted) | 1512 °C (no radiation) |
| CO, O2 (mass fractions) | 1.1·10⁻⁴, 0.069 |
| mean age; time above 850 °C | 6.0 s; 4.0 s |

**Three closures, one furnace.** The same case with finite-rate chemistry in every cell, as references for the eddy dissipation model (D461): the eddy dissipation concept (EDC) and the partially stirred reactor (PaSR) with C_mix = 0.1, the value that held the H3 jet flame, and with the default 0.5, all over `jones-lindstedt-4` (the refit `jones-lindstedt-oxy` made the cell reactors stall: one iteration took more than six minutes). They are overrides of the same case file (recipe 406g), run in the cloud on 2 threads each.

<img src="../figures/gallery/furnace_reacting_models.png" alt="Eight maps and one line chart. Temperature and heat release of the furnace with the eddy dissipation model, the eddy dissipation concept and the partially stirred reactor with C_mix 0.1 and 0.5. The first three temperature fields look alike, with the hot plume from the secondary air at 3 m to the top and cool air pockets beside the walls below 8 m; with C_mix 0.5 the bed gas stays below 1100 degrees Celsius up to the secondary air and the plume is cooler. Below the secondary air the eddy dissipation model releases an even 0.1 MW per cubic metre over the whole bed gas, EDC and PaSR with C_mix 0.1 release 0.2 to 0.3 MW per cubic metre in the first metre above the bed, PaSR with C_mix 0.5 almost nothing; its plume releases heat up to 15 m. The chart of the share of the heat released below each height: EDM, EDC and PaSR 0.1 close together, 33 to 38 percent below the secondary air and 6.89 to 6.93 MW in all; PaSR 0.5 17 percent and 6.73 MW." width="800" height="280">

| | EDM, `westbrook-dryer-oxy-h2` | EDC | PaSR, C_mix 0.1 | PaSR, C_mix 0.5 |
|---|---|---|---|---|
| iterations; run time | 3000; 4 min on 4 threads | 2000; 35 min on 2 threads | 1500; 48 min on 2 threads | 893 (converged to 10⁻⁶); 15 min on 2 threads |
| heat release, mean of the last 500 iterations | 6.89 MW (±2 % between iterations) | 6.925 MW (±0.1 %) | 6.934 MW (±0.3 %) | 6.729 MW (±0.1 %) |
| first-law balance | 0.19 % | 0.015 % | 0.026 % | 0.002 % |
| exit temperature (mass-weighted) | 1511 °C | 1520 °C | 1521 °C | 1498 °C |
| exit CO, O2 (mass fractions) | 1.1·10⁻⁴, 0.069 | 1.0·10⁻⁴, 0.068 | 1.1·10⁻⁴, 0.068 | 1.6·10⁻³, 0.070 |
| heat released below the secondary air (2.9 m) | 33 % | 38 % | 35 % | 17 % |
| CH4 at 0.5 m and 2.5 m (bed gas 0.034) | 0.030, 0.020 | 0.020, 0.005 | 0.022, 0.006 | 0.030, 0.020 |
| mean temperature at 2.5 m | 1371 °C | 1441 °C | 1398 °C | 1105 °C |
| mean age; time above 850 °C | 6.04 s; 4.01 s | 5.96 s; 3.91 s | 5.97 s; 3.94 s | 6.23 s; 4.19 s |
| reactor failures per update (of 3840 cells, CHM004) | none | 6 | 21 | 2.5 |

EDC and PaSR run over `jones-lindstedt-4`.

**Read it with care.** EDM, EDC and PaSR with C_mix 0.1 agree where a furnace is judged: the exit temperature within 10 K, the exit CO within 10 %, the heat release within 0.7 %, the time above 850 °C within 0.1 s. They differ in the bed gas below the secondary air, which is premixed (9 % O2 at 850 °C). The eddy dissipation model burns it at the rate the assumed bed turbulence (10 % intensity, 0.3 m) mixes it, as if fuel and oxygen still had to meet: an even 0.1 MW/m³ over the whole 2.5 m, with 60 % of the CH4 left at 2.5 m. The finite-rate closures burn it by its kinetics: most of the CH4 turns to CO within the first metre and a half, and the gas is 30 to 70 K hotter at 2.5 m. This is the known flaw of the eddy dissipation model for premixed gas; here it moves only 2 to 5 % of the heat release above the secondary air, because the bed gas holds only about half the oxygen its fuel needs, so at most half of its heat can be released before the air jets. The finite-rate references are not free of doubt either: their reactors fail in up to 21 of 3840 cells per chemistry update (CHM004; those cells keep their last rates), and the result depends on the scheme (`jones-lindstedt-4` burns CO 3 to 50 times faster than GRI-Mech 3.0, gallery 406e).

**C_mix decides the burnout.** With the default C_mix = 0.5 the partially stirred reactor does not go out, as the H3 jet flame did, but every cell mixes five times more slowly: the bed gas burns more slowly than under the eddy dissipation model (17 % of the heat below the secondary air, 1105 °C at 2.5 m), the plume releases heat up to 15 m, and the exit keeps 15 times the CO (1.6·10⁻³) with 2 % of the heating value unreleased. The constant of the closure moves the predicted CO at the exit more than the choice between the closures does, and there is no measurement here to set it. C_mix 0.1 stays the case's reference (it held the H3 jet flame); a furnace with measured CO is needed to choose (D468).

Above the secondary air, the jets of 5 m/s reach about a metre into the furnace, so CO survives in the core of the plume up to 13 m with all three closures. A 3D furnace with discrete nozzles would break this plume up.

**Two fixes this case needed.**
* **Mass-flow inlets with variable density:** the solver set a mass-flow inlet's velocity from the density of the start state. Air at 200 °C entering a furnace started at 850 °C took 2.4 times its mass flow. The inlet now follows the density of its own temperature and composition at every refresh.
* **Reaction threshold:** with `min_temperature = 500` the cells at the edge of the cold jets switched their sources on and off between iterations, the heat release swung by ±4 % and the first law stayed open by 4 %. From 300 K, with `relaxation = 0.1`, the swing is ±2 % about a steady mean.

Limitations:
* **2D slice:** opposed slots, no discrete nozzles.
* **No radiation:** the walls take heat by convection only; [gallery 406t](#furnace-radiation) adds radiation.
* **Preset bed:** what burns in the bed is assumed (gallery 406d); BFB-6a computes it.
* **Bed turbulence assumed:** the inlet's turbulence intensity and length scale are a modelling choice that the result depends on.
* **Steady RANS of a swinging plume:** judge the means, not one iteration.
* **References with a global scheme:** EDC and PaSR run over `jones-lindstedt-4`, not GRI-Mech 3.0, and are not part of the check (35 and 48 minutes).
* **Not on ranks:** chemistry does not run on ranks yet.

```sh
target/release/foehn fuel surrogate examples/cases/fuel/surrogate_generic_rdf.toml --toml output/fuel/bed.toml
target/release/foehn flow examples/cases/flow/furnace_staged_reacting.toml --out output/furnace_edm
python3 -m tools.plot.fuel_gas furnace docs/figures/gallery output/furnace_edm
python3 tools/check/fuel_gas_bfb2.py
# the references (overrides of recipe 406g), then the comparison
python3 -m tools.plot.fuel_gas models docs/figures/gallery EDM=output/furnace_edm EDC=output/furnace_edc PaSR=output/furnace_pasr
```

[Recipe 406g](../recipes/species.md#furnace-reacting) · [↑ back to top](#species-and-reacting-flows)

<a id="fuel-particle"></a>
## 406k. One solid fuel particle dries, releases its volatiles and burns its char

<img src="../figures/gallery/fuel_particle_history.png" alt="Three panels over time, linear to 1 s and logarithmic after. Left: the temperature of a 1 mm particle of a generic refuse-derived fuel fed at 20 degrees Celsius into flue gas at 850 degrees: it holds 100 degrees while it dries until 0.25 s, heats through the release of its volatiles (95 % at 0.77 s) and then burns its char about 37 K above the gas until the burnout at 25 s. Middle: what the particle holds per kilogram at the start, stacked: water 0.20 gone at 0.25 s, volatiles 0.62 gone by 1 s, char 0.09 burning slowly until 25 s, ash 0.10 left. Right: the gas given off per kilogram of particle: water 0.21, CH4 0.21, CO rising to 0.52 as the char burns, CO2 0.08, and oxygen taken, minus 0.13." width="800" height="251">

One particle of a solid fuel in a frozen gas (step 35, [BFB-5](../requirements/step35-solid-fuels-fluidized-beds.md), D462): the first use of the kernel `solid_fuel` that the bed model (BFB-6) and the fuel parcels (BFB-7) will call. It is `no_std` with fixed-size arrays and no allocation, one call per particle and step, so the same source can run on a GPU (D467). The particle holds liquid water, up to six volatile fractions, char (carbon) and ash; `foehn fuel particle` builds it from the `[fuel]` of the surrogate tool (gallery 406d) per kilogram as received:
* **Drying:** `thermal`, at the heat-transfer limit on a plateau at the boiling point (default); `kinetic`, a first-order rate; `diffusion`, mass transfer from a wet surface below the boiling point.
* **Devolatilisation:** one step, parallel first-order fractions (pseudo-components of a TGA, below), or two competing routes with their own char yield and products (Kobayashi et al. 1977), each integrated exactly as exp(−∫k dt) along the temperature of the step. The volatiles leave as the surrogate gas, so the particle at 25 °C holds exactly the formation enthalpy of the fuel and its elements close.
* **Char:** oxidation by O₂ with the kinetic and the film resistance in series (Field's form, per external surface and O₂ partial pressure), the CO/CO₂ ratio at the surface of Arthur (1951); gasification by CO₂ and H₂O if given; the diameter from constant (burning mode 0) to shrinking at constant density (1).
* **Heat:** Ranz–Marshall convection and grey radiation to the surroundings. Enthalpies are absolute, so the heats of drying, pyrolysis and the char reactions follow from those of the gas species and are booked once (D92).

| A 1 mm particle of the generic RDF (20 % moisture, 77 % volatiles dry) in flue gas at 850 °C, 5 % O₂, walls at 900 °C | Result |
|---|---|
| dry; 95 % of the volatiles; char burnout | 0.25 s; 0.77 s; 25.0 s |
| peak temperature | 887 °C, 37 K above the gas, while the char burns |
| gas per kg of particle | H₂O 0.21, CH₄ 0.21, CO 0.52, CO₂ 0.08, O₂ −0.13; S and HCl not carried by the mechanism (noted) |
| mass, elements, energy closed to | 3·10⁻¹⁶, 1·10⁻¹⁵, 2·10⁻¹⁵ (band 10⁻¹⁰) |
| formation enthalpy of the particle at 25 °C against the fuel's | exact |

The kinetic constants are generic assumptions in the range of the open literature for biomass and waste fuels, not a fit to any fuel: measure them (TGA, drop tube) before a design depends on them.

<img src="../figures/gallery/fuel_particle_map.png" alt="Two colour maps over the particle diameter from 0.2 to 6 mm (logarithmic) and the gas temperature from 700 to 1100 degrees Celsius. Left: the time to burn out, from about 1 s for small particles in hot gas to about 600 s for 6 mm particles at 700 degrees, with contours at 3, 10, 30, 100 and 300 s. Right: how much hotter than the gas the particle gets, from about 15 K for small particles in cool gas to about 65 K for large particles in hot gas, with contours every 10 K." width="800" height="294">

The same particle over 99 sizes and gas temperatures (walls 50 K above the gas, under a second per run): small particles burn their char in the kinetic regime close to the gas temperature, large ones are limited by the oxygen that diffuses to them and run hotter. A 1 mm fine burns out in about 25 s at 850 °C, a 5 mm piece takes several minutes.

<img src="../figures/gallery/fuel_particle_tga.png" alt="Two panels over the temperature of a thermogravimetric run at 10 K per minute in nitrogen. Left: the sample mass falls from 1 to 0.8 when the moisture flashes off at 100 degrees Celsius, then in two steps between 200 and 480 degrees to the char and ash residue of 0.18; the volatiles left fall from 1 to 0. Right: the rate of release in percent of the volatiles per minute: the tool's total, a shaded area with a shoulder near 290 and peaks near 342 and 452 degrees, and the three pseudo-components from quadrature, hemicellulose-like (share 0.30) peaking at 4.5 %/min near 290 degrees, cellulose-like (0.45) at 11 %/min near 342 degrees and plastics-like (0.25) at 5.5 %/min near 452 degrees." width="800" height="293">

`particle_tga_three_components.toml` runs a thermogravimetric ramp with a prescribed temperature: three parallel first-order pseudo-components, a lumped form for the hemicellulose, cellulose and plastics of a waste fuel (generic constants). Fit their shares and rates to a measured TGA of the real fuel; the tool then takes them into the furnace models unchanged.

**Checked against exact solutions.** Eleven tests of the kernel and ten cases through the CLI (`tools/check/fuel_particle_bfb5.py`, bands of the step 35 page set before the code):

| Case | Exact solution | Error | Band |
|---|---|---|---|
| inert particle heating | T_g − (T_g − T₀) e^(−t/τ) | 6·10⁻¹⁰ | 10⁻⁶ |
| drying plateau | heat taken = h A (T_g − T_e) t; latent heat 2.269 MJ/kg | 3·10⁻¹⁴; +0.57 % of the steam tables | 10⁻⁶; 1 % |
| drying time | m_w L/(h A (T_g − T_e)) | 3·10⁻¹⁴ | 1 % |
| isothermal devolatilisation | V₀ e^(−kt) to e^(−7) | 3·10⁻⁹ | 10⁻⁸ |
| TGA ramp, three fractions | quadrature of ∫k(T(t)) dt | 8·10⁻¹¹ of V₀ | 10⁻⁵ |
| char, kinetic limit, constant diameter; shrinking | m₀/(π d₀² r); 3 m₀/(π d₀² r) | 1·10⁻¹⁴; 6·10⁻¹⁴ | 0.5 % |
| char, diffusion limit | d² law with the kinetic resistance in series | 2.5·10⁻⁵ of d₀; burnout 5·10⁻⁴ | 1 % |
| competing routes | char = V₀ Y₁ k₁/(k₁ + k₂) | 2·10⁻¹⁶ | 10⁻¹⁰ |
| convection–radiation balance | h (T_g − T) + ε σ (T_r⁴ − T⁴) = 0 | 1·10⁻¹⁰ | 0.5 % |

Found and fixed on the way: the end of the drying and the burnout fell on the output grid instead of inside the interval (now extrapolated from the two outputs before, exact on the drying plateau and for the char in the kinetic limit), and a char that ran out a hair after the end of an internal step lost its last rest to rounding, which delayed the burnout of a shrinking particle by one step (0.25 %).

Limitations:
* **Thermally thin:** one temperature per particle, no gradients inside (Biot number below about 0.1). RDF pieces of several centimetres in a bed need the thermally thick model (Ström & Thunman 2013), not built.
* **No Stefan flow:** the outflow of volatiles and steam does not thin the boundary layer (no blowing correction of the heat and mass transfer).
* **One char of pure carbon:** no char hydrogen and oxygen, no tar, no fragmentation; S and HCl are not carried by the global mechanisms.
* **Frozen gas, one particle:** the gas does not feel the particle; the bed (BFB-6a) and the fuel parcels (BFB-7) couple it.

```sh
target/release/foehn fuel particle examples/cases/fuel/particle_generic_rdf.toml --csv output/fuel/particle.csv
target/release/foehn --json fuel particle examples/cases/fuel/particle_generic_rdf.toml > output/fuel/particle.json
target/release/foehn --json fuel particle examples/cases/fuel/particle_tga_three_components.toml > output/fuel/tga.json
python3 -m tools.plot.fuel_particle history docs/figures/gallery output/fuel/particle.json
python3 -m tools.plot.fuel_particle tga docs/figures/gallery output/fuel/tga.json
python3 -m tools.plot.fuel_particle map docs/figures/gallery target/release/foehn examples/cases/fuel/particle_generic_rdf.toml
python3 tools/check/fuel_particle_bfb5.py
```

[Recipe 406k](../recipes/species.md#fuel-particle) · [↑ back to top](#species-and-reacting-flows)

<a id="bed-reduced"></a>
## 406o. A reduced fluidized bed holds its preset temperature under a radiating freeboard

<img src="../figures/gallery/bed_reduced_balance.png" alt="Two panels. Left: bars of the energy balance of a generic fluidized bed held at 850 degrees Celsius, in megawatts into the bed, for the bed alone with 130 kilowatts per square metre of declared radiation and for the bed coupled to the furnace: the fuel minus 3.6 (its formation enthalpy is negative), the air plus 0.39, the gas out plus 3.4 alone and plus 3.6 coupled, the ash minus 0.05, the radiation plus 0.24 alone and minus 0.03 coupled, the walls minus 0.33; each set sums to zero. Right: the share of the volatiles burnt in the bed falls in a straight line from 0.31 at no incident radiation to zero near 430 kilowatts per square metre, where a shaded band marks the bed as too hot; the share of the heating value released in the bed runs parallel above it; a dotted line at 0.66 marks the upper bound the oxygen of the air sets; an orange point marks the coupled furnace at 86 kilowatts per square metre and a share of 0.246." width="800" height="369">

The bed of a bubbling fluidized bed furnace as a reduced model (step 35, Level 3A, [BFB-6a](../requirements/step35-solid-fuels-fluidized-beds.md), D463): the freeboard by CFD, the bed by a 0D well-stirred model **at its preset temperature**, the practice of the published industrial method (the bed temperature is what the plant measures and controls). The bed converts its fuel as the surrogate does (gallery 406d): the moisture and the volatiles leave as gas, the declared share of the char burns in the bed to CO and CO₂, the ash leaves at the bed temperature. What is not declared is the share of the combustible volatiles that burns in the bed and its splash zone: the bed solves it so that its energy balance closes,

  fuel + fluidising gas − gas out − ash = radiation to the freeboard + tubes + walls + other,

with all enthalpies absolute (formation included). At a fixed temperature every flow is linear in the moles of the gas and the moles are affine in the share, so the solve is exact: the gas leaves at the preset temperature to the last bit and the balance closes to round-off. The share is bounded by the oxygen of the fluidising gas; a bed that cannot hold its temperature is reported as **too hot** (the char alone releases more than the routes take: the share is 0 and the report gives the surplus) or **oxygen-limited** (the share is at its bound and the report gives the shortfall), FUE004.

| The generic bed: RDF 0.6 kg/s (LHV 16.3 MJ/kg as received), air 2.2 kg/s at 200 °C, 6 m² at 850 °C, walls 600 W/K to 300 °C | Result |
|---|---|
| alone, 130 kW/m² declared: volatiles burnt in the bed; heating value released in it | 0.214 of at most 0.661; 26.7 % |
| balance, elements, surrogate heat against the routes | 4·10⁻¹⁷, 1·10⁻¹⁶, 3·10⁻¹⁷ of the 9.79 MW fuel heat (band 10⁻¹⁰) |
| d(share)/d(incident radiation) against −ε A/(dQ_bed/df) over 0 to 200 kW/m² | to 10⁻¹⁵ (band 10⁻⁹): 0.072 less per 100 kW/m² |
| 1 MW/m² incident; tubes of 10 kW/K in the bed | too hot by 3.44 MW; oxygen-limited at 0.661 |

<img src="../figures/gallery/bed_coupled_furnace.png" alt="Four panels. Three colour maps of the generic staged furnace 6 metres wide and 20 metres high on the reduced bed: the temperature, about 850 degrees Celsius over the bed, a hot plume above 1500 degrees rising from the secondary air at 3 metres to about 14 metres and leaning to the left, cold air jets at 3 and 8 metres; the CO mass fraction, near 0.08 between the bed and the secondary air and burnt out above 12 metres; the O2 mass fraction, low in the plume and up to 0.2 in the air jets. Right: the share of the volatiles burnt in the bed at each bed solve every 20 iterations, the share that closes the bed and the relaxed share on the inlet, jumping from 0.214 to 0.26 at the first solves and settling between 0.243 and 0.247; the coupling residual on a logarithmic axis between one millionth and about one thousandth of the fuel heat input." width="800" height="454">

`furnace_staged_bed_coupled.toml` stands the radiating furnace of gallery 406t on this bed (`[bed] file = "../fuel/bed_generic_rdf.toml"`). In 406t the bed burnt an assumed quarter of its volatiles and was a black opening at 850 °C. Here, every 20 outer iterations, the bed reads what the Monte Carlo radiation computes on its boundary (the emission of the black opening and the running mean of the power it absorbs, at the scale the ledger books), solves its balance and puts the composition of the relaxed share on the bed inlet; mass flow and temperature of the inlet stay. The run converges when the bed would be out of balance by less than `tolerance` of the fuel heat input with the radiation of the freeboard now.

| Coupled furnace, EDM over `westbrook-dryer-oxy-h2`, local WSGG, 4000 iterations | Result |
|---|---|
| run | 5 min 20 s on 4 threads, 200 bed solves |
| volatiles burnt in the bed; heating value released in it | 0.246 (406t assumed 0.25); 29.4 % |
| radiation of the bed surface | emits 0.541 MW, absorbs 0.514 MW (86 kW/m² incident): 27 kW net to the freeboard |
| coupling residual; bed account closure | 3.6·10⁻⁵ of the fuel heat (tolerance 10⁻³); 348 W, the same number |
| bed radiation row against the freeboard's `thermal radiation` row of the bed boundary (pair 2902) | 2·10⁻¹¹ W |
| first law of the freeboard | 4.8·10⁻⁴ (the EDM swing) |

The bed books its own thermal account (region `bed`) next to the freeboard's: fuel, air, gas out, ash, walls, tubes and the radiation it exchanges, the last one an exchange pair with the freeboard. `result.json` `bed` carries the bed report at the end (its balance at the applied share, the radiation, the bounds) and every solve; `bed.csv` has one row per solve.

Limitations:
* **Preset temperature only.** The computed bed temperature (the second closure of D463: the bed temperature from the same balance with the shares declared) is next; with it a bed that is too hot or oxygen-limited finds its own temperature.
* **One well-stirred zone.** No bubble and emulsion phases, no elutriation of char fines (BFB-6b); all fed char burns in the bed or leaves as bottom ash at the declared share; the particle kernel (BFB-5) sets only the char inventory of a steady bed, which this mode does not need.
* **Steady, one rank, one fluid.** Transient beds, regions, ranks, multiphase and the all-speed form are refused (FUE003). The bed surface is one mass-flow inlet with a uniform composition.
* **Generic numbers.** Fuel, bed and furnace are generic (D457); plant data stay internal (D468).

```sh
target/release/foehn fuel bed examples/cases/fuel/bed_generic_rdf.toml
target/release/foehn fuel bed examples/cases/fuel/bed_generic_rdf.toml --incident 85700 --toml output/bed/fragment.toml
target/release/foehn flow examples/cases/flow/furnace_staged_bed_coupled.toml --out output/bed_coupled
python3 -m tools.plot.bed_reduced docs/figures/gallery target/release/foehn examples/cases/fuel/bed_generic_rdf.toml output/bed_coupled
python3 tools/check/bed_reduced_bfb6.py
```

[Recipe 406o](../recipes/species.md#bed-reduced) · [↑ back to top](#species-and-reacting-flows)

---

<a id="furnace-radiation"></a>
## 406t. The reacting furnace radiates to its membrane walls

<img src="../figures/gallery/furnace_reacting_radiation.png" alt="Four maps of the furnace freeboard 6 m wide and 20 m high and one line chart. Temperature without radiation: a plume above 1600 degrees Celsius from the secondary air at 3 m to the top, about 1500 degrees at the exit. Temperature with radiation: the same plume cooler and leaning to the right, the upper furnace at 900 to 1200 degrees, the white 850 degree line reaching up to 10 m beside the walls. Heat release with radiation on a scale of 0 to 0.5 MW per cubic metre: the bed gas below the secondary air, sheets where the air jets meet it, the plume edges up to 13 m. The H2O plus CO2 mole fraction the gas radiates by: 0.3 in the bed gas and the plume, near zero in the air beside the walls below 8 m. The chart: the net radiation into each membrane wall, 80 to 97 kW per square metre beside the bed gas, 50 to 65 below the tertiary air and 60 to 90 above, the right wall higher; convection below 10 kW per square metre, close to the convection without radiation." width="800" height="456">

The furnace of [gallery 406g](#furnace-reacting) with thermal radiation (step 35, [BFB-3](../requirements/step35-solid-fuels-fluidized-beds.md)): the first case of Foehncraft that joins reacting flows and radiation. It is the same generic 2D slice (6 m wide, 20 m high, 1 m deep, no plant modelled), with:
* **Gas:** Monte Carlo radiation on the flow's own mesh (BFB-3a), the weighted sum of grey gases of Bordbar et al. (2014) from the H₂O and CO₂ of every cell (BFB-3c, gallery 406s), 200 000 bundles every 10 iterations.
* **Walls:** membrane walls at 300 °C with emissivity 0.8; their radiation leaves the domain through the ledger row `thermal radiation` of each wall.
* **Openings:** the bed surface is black at the bed temperature of 850 °C, the air slots at 200 °C, the exit at 500 °C (what lies behind it).
* **Coupling:** `conserve = true` (below).

| Furnace (EDM, 4000 iterations, five minutes on 2 threads) | without radiation | with radiation |
|---|---|---|
| heat release, mean of the last 1000 iterations | 6.894 MW (±0.12) | 6.893 MW (±0.15) |
| exit temperature (mass-weighted) | 1511 °C | 1072 °C, 439 K cooler |
| heat into the membrane walls | 0.21 MW, convection | 2.80 MW = 41 % of the heat release: 2.67 MW radiation (95 %), 0.13 MW convection |
| radiation out of the exit; into the air slots | | 0.44 MW; 0.07 MW |
| radiation from the bed surface into the gas, net | | 0.03 MW |
| exit CO, O₂ (mass fractions) | 1.1·10⁻⁴, 0.069 | 1.2·10⁻⁴, 0.068 |
| mean age; time above 850 °C | 6.0 s; 4.0 s | 7.4 s; 5.0 s |
| first-law balance (last iteration) | 0.19 % | 0.7 % (the swing of one iteration) |
| radiation the gas gives off minus what the surfaces take, mean over the iterations | | 0.18 % of 3.19 MW (band 0.5 %) |

The gas gives up 2.7 MW to the walls instead of 0.2 MW, so it leaves 439 K cooler; the cooler gas is denser and stays longer (7.4 s), and longer above 850 °C (5.0 s against 4.0 s). The wall flux is highest beside the hot bed gas (80 to 97 kW/m²), falls in front of the cool air pockets between the secondary and the tertiary air, and rises again beside the plume. Convection hardly changes: the walls stay at 300 °C and the gas beside them is cool air in both runs. The heat release and the burnout do not change: what radiates away is heat already released.

**A coupling that conserves energy.** The absorbed powers of the radiation calls are a running mean (the noise of one call falls with the window), while the emission follows the temperatures of every iteration, linearised about those of the last call. In a run whose temperatures do not move this closes. The eddy dissipation model swings the heat release by ±2 % with a period of 10 to 20 iterations, and the gas emission swings with it. Averaged over the iterations the gas then gave off 0.9 % more than the gas and the surfaces took, and with the eddy dissipation concept, whose heat release drifts slowly (below), 4.4 %. A call at every second iteration did not change this (1.1 %). The new key `[radiation] conserve = true` scales the mean absorbed powers by one factor before every energy solve, so that at the temperatures of the last solve they add up to the emission; what is left is the change of the emission over one iteration, which averages out: 0.18 % over the run, against the band of 0.5 % set before the run. The factor stayed within 1 ± 0.009 (`scale`, `scale_spread` in `result.json`). The key is off by default; without it the coupling computes exactly what it did before.

**The plume tips.** Between the two opposed rows of air jets the plume can lean to either side. The noise of the bundles tips it after about 1500 iterations (here to the right: the right wall takes 1.47 MW of radiation, the left 1.19 MW). Two runs with different bundles tipped to opposite sides with the same totals within 0.3 %, and the case without radiation tips too when it starts lopsided. Judge the totals, or both walls together, not one side.

**With the eddy dissipation concept.** The same case with EDC over `jones-lindstedt-4` (overrides of recipe 406g, 2 threads). Before `conserve` (2000 iterations, 24 minutes) it gave a cooler exit, 910 °C, with 2.47 MW of radiation into the walls, and its heat release oscillated by ±0.25 MW over about 175 iterations, which the run without radiation did not do (±0.1 %). With `conserve = true` (3000 iterations, 52 minutes) what the gas gives off and what the surfaces take agree to 0.40 % over the first 2000 iterations and to 0.15 % over all 3000 (band 0.5 %). The heat release at the renewals of the fine structures settles at 6.95 MW (standard deviation 0.015 MW over the last 500 iterations). The 910 °C was energy that the unconserved coupling lost: after 2000 iterations the exit is at 1051 °C with 2.99 MW of radiation into the walls, close to the eddy dissipation model (1072 °C, 2.67 MW).

The EDC run is still not steady, and these are its open points. Its exit temperature wanders between 1010 and 1068 °C over about 1000 iterations; at iteration 3000 it is 1010 °C with 2.76 MW into the walls. The fine-structure reactor fails in more and more cells (25 to 76 of 3840 per renewal; those cells keep their rates). At the last iteration the energy equation takes 6.55 MW from the reactions against the 6.93 MW of the last renewal. The rates of a renewal act linearly in the mass fractions, which move between renewals; after 2000 iterations the two still agreed to 0.3 %, and the cause of the larger gap is not yet found. It is a reference, not part of the check.

Limitations:
* **2D slice:** opposed slots, no discrete nozzles; the bistable plume is partly a product of the slice.
* **Grey walls, no soot, no particles:** ash and fuel particles would add to the radiation of the gas (BFB-7).
* **Preset bed:** the bed surface is a black opening at a preset temperature (BFB-6a computes the bed).
* **Not compared with a furnace:** no measured wall fluxes or exit temperature (D468).
* **Steady RANS of a swinging plume:** judge the means over the iterations, not one iteration.
* **Not on ranks:** chemistry and radiation do not run on ranks yet.

```sh
target/release/foehn flow examples/cases/flow/furnace_staged_reacting.toml --set output.wall_csv=true --out output/furnace_edm
target/release/foehn flow examples/cases/flow/furnace_staged_reacting_radiation.toml --out output/furnace_radiation
python3 -m tools.plot.furnace_radiation docs/figures/gallery output/furnace_edm output/furnace_radiation
python3 tools/check/furnace_radiation.py
```

[Recipe 406t](../recipes/radiation.md#furnace-radiation) · [↑ back to top](#species-and-reacting-flows)


---

<a id="fuel-gas-refit"></a>
## 406u. Our own fit of the CO burnout to GRI-Mech 3.0

<img src="../figures/gallery/fuel_gas_refit.png" alt="Three panels. Left and middle: the CO burnout time of the global mechanisms over that of GRI-Mech 3.0 on log axes from 0.2 ms to 1 s, with the factor-1.5 band shaded green. On the fit matrix (left) the hollow red diamonds of Westbrook-Dryer oxy with hydrogen lie mostly above the band, up to ten times too slow, 19 of 96 in it; the filled points of fuel-gas-gri-refit, coloured by start temperature from 1100 to 1400 K, gather along the diagonal, 55 of 96 in the band, with a few blue 1100 K points below it. On the hold-out matrix (middle) the diamonds lie two to six times above the diagonal, 6 of 36 in the band; the refit points follow it, 25 of 36 in the band. Right: for rich mixtures, the temperature at 5 s minus the mechanism's own equilibrium temperature over the oxygen of the oxidiser from 2 to 21 percent: GRI-Mech 3.0 and the refit stay within 12 K of zero, Westbrook-Dryer oxy with hydrogen ends up to 103 K above it at 2 and 5 percent oxygen." width="800" height="261">

None of the published global schemes held the CO burnout of GRI-Mech 3.0 within a factor 1.5 ([gallery 406e](#fuel-gas-mechanisms)). The closest, `westbrook-dryer-oxy-h2`, burnt CO 2.5 times too slowly in the median and up to 11 times too slowly in lean gas. `fuel-gas-gri-refit` is our own fit of the same kind of scheme to GRI-Mech 3.0 in 0D (step 35, [BFB-2d](../requirements/step35-solid-fuels-fluidized-beds.md)). All its steps are one-way, so the eddy dissipation model can burn it:

| Step | Rate (cm, mol, s, cal/mol) | Source |
|---|---|---|
| CH₄ + 1.5 O₂ ⇒ CO + 2 H₂O | 1.59·10¹³ e^(−47 800/RT) [CH₄]^0.7 [O₂]^0.8 | Westbrook & Dryer (1981), as in `westbrook-dryer-oxy-h2` |
| CO + 0.5 O₂ ⇒ CO₂ | **1.98·10¹⁰ e^(−4 614/RT) [CO] [O₂]^0.98** | fitted (Andersen et al. 2009: 3.98·10⁸ e^(−10 000/RT) [CO] [O₂]^0.25 [H₂O]^0.5) |
| CO₂ ⇒ CO + 0.5 O₂ | k_f/K_c, [CO₂] [O₂]^0.48 | K_c of the GRI-Mech 3.0 thermo, a modified Arrhenius law within 0.4 % from 1000 to 2500 K |
| H₂ + 0.5 O₂ ⇒ H₂O and its reverse | as in `westbrook-dryer-oxy-h2` | Andersen et al. (2009) |
| CO + H₂O ⇒ CO₂ + H₂ | **8.94·10⁸ e^(−18 580/RT) [CO] [H₂O]** | fitted |
| CO₂ + H₂ ⇒ CO + H₂O | k_s/K_c | K_c as above |
| CH₄ + H₂O ⇒ CO + 3 H₂ | 3.00·10¹¹ e^(−30 000/RT) [CH₄] [H₂O] | Jones & Lindstedt (1988), as in `jones-lindstedt-4` |

**How it was fitted.** `tools/data/fuel_gas_refit.py` searches (Nelder–Mead) for five numbers: the rate constant, the activation energy and the O₂ order of the CO oxidation, and the rate constant and activation energy of the shift. Each try is one `foehn chemistry compare` run over the 216 start states of gallery 406e, about 4 s; GRI-Mech 3.0 runs only once. The fit minimises the mean square of ln(t_b/t_b,GRI), with t_b the CO burnout time from the CO peak to 95 %, over the 96 lean and stoichiometric states from 1100 K where GRI-Mech 3.0 burns its CO out. For the rich states it fits how far the temperature at 5 s is from equilibrium, against GRI-Mech 3.0; 20 K weighs like a factor 1.5. The burnout time of a rich state is not fitted: there it measures the slow approach to a rich equilibrium, and GRI-Mech 3.0's own values jump by factors up to 10⁴ between neighbouring states. Three findings shaped the scheme:
* **O₂ to the first power.** With O₂^0.25, lean gas with O₂ to spare burns out no faster than stoichiometric gas. GRI-Mech 3.0 burns lean gas out 5 to 10 times faster.
* **No H₂O order.** The search found H₂O^−0.15. The kernel regularises orders below 1 so that a rate vanishes at zero concentration, so a negative order would stop the step in dry gas. Holding the order at 0 cost nothing.
* **Shift and reforming steps.** Without them rich gas ends up to 105 K away from its equilibrium at 5 s (CH₄ left, no H₂). With them it ends within 12 K of where GRI-Mech 3.0 stands. The fitted shift is slow (about 0.5 s at 1500 K in 15 % H₂O), so it hardly touches the lean burnout.

| Against GRI-Mech 3.0 | `westbrook-dryer-oxy-h2` | `fuel-gas-gri-refit` |
|---|---|---|
| fit matrix: CO burnout within 1.5×, of 96 lean and stoichiometric states from 1100 K | 19 | **55** |
| median ratio t_b/t_b,GRI (range) | 2.49 (0.18 to 10.9) | 1.15 (0.13 to 3.45) |
| hold-out: within 1.5×, of 36 lean states between the fit points (1150 to 1350 K, 3 to 15 % O₂, φ 0.7 and 0.85) | 6 | **25** |
| hold-out median ratio (range) | 2.31 (0.70 to 5.9) | 1.10 (0.37 to 2.9) |
| rich end state at 5 s against GRI-Mech 3.0 (48 fit and 18 hold-out states from 1100 K) | up to 91 K off | within 12 K |
| equilibrium temperature up to 5 % O₂ | within 3.7 K | within 3.7 K (same species) |
| staged furnace with the EDM (gallery 406g): heat release; exit temperature; exit CO | 6.89 MW; 1511 °C; 1.1·10⁻⁴ | 6.89 MW; 1516 °C; 2.0·10⁻⁴ (chemistry relaxation 0.05) |

**Read the table with care.** The band holds in 55 of 96 fit states and 25 of 36 hold-out states, not in all. It holds best at φ = 1 (35 of 48) and in air. Lean gas with 2 to 5 % O₂ still burns out 1.3 to 3.4 times too slowly, and at 1100 K some states burn out 3 to 8 times too fast (there GRI-Mech 3.0 is short of radicals). One global step cannot follow the radical pool of a detailed mechanism everywhere: the fit narrows the gap, and the misses are reported. The burnout time is measured from the CO peak. For the global scheme that peak sits at the start (the fuel gas holds 31 % CO); for GRI-Mech 3.0 it comes after ignition. The global scheme still ignites at once (the ignition delay is not judged).

**In the furnace.** The staged furnace of gallery 406g burns the same 6.89 MW with the refit, leaves the exit 5 K hotter and with twice the CO (2.0·10⁻⁴ against 1.1·10⁻⁴, both far below 10⁻³): the EDM caps the steps by the mixing, so the faster lean burnout shows only where the gas is already mixed. The refit made the iterations swing more. With the case's chemistry relaxation of 0.1 the heat release swung by ±4.6 % and the first law at the last iteration was open by 2 %; with 0.05 it swings by ±2.5 % (6.894 MW mean, standard deviation 0.068 MW over the last 1000 iterations) and the first law closes to 0.03 %. The check runs it with `--set chemistry.relaxation=0.05`; the case file is unchanged.

Limitations:
* **0D only:** no flame, no strain, no mixing. In a furnace with the EDM the mixing caps the rates.
* **One fuel gas:** fitted to the surrogate of gallery 406d. Another fuel gas (other CH₄, CO and H₂ shares, drier) needs its own check with `chemistry.compare`, or its own fit with the script.
* **1 atm, starts at 900 to 1400 K:** outside the matrix it is an extrapolation.
* **A fit, not a published scheme:** its sources are GRI-Mech 3.0 and the script. It is not checked against measurements; flow-reactor CO data would be the next check.

```sh
python3 tools/check/fuel_gas_refit.py
target/release/foehn chemistry compare examples/cases/chemistry/compare_fuel_gas_refit.toml
target/release/foehn chemistry compare examples/cases/chemistry/compare_fuel_gas_refit_holdout.toml
python3 -m tools.plot.fuel_gas refit docs/figures/gallery output/compare_fuel_gas_refit/compare.csv output/compare_fuel_gas_refit_holdout/compare.csv
```

[Recipe 406u](../recipes/species.md#fuel-gas-refit) · [↑ back to top](#species-and-reacting-flows)

<a id="real-gas-mixture"></a>
## 540. A jet of supercritical fuel is twice as dense and colder than both streams: the Peng-Robinson mixture

<img src="../figures/gallery/fuel_jet_supercritical.png" alt="Two rows of jet fields, 40 mm long: above with the ideal gas, below with the Peng-Robinson equation of state. Left, the density: the ideal jet leaves the slot at 176 kg/m³ and thins out within 20 mm, the real-gas jet leaves at 351 kg/m³ and keeps a dense core over 30 mm. Middle, the temperature: the ideal jet lies between 700 and 900 K and spreads to a half-width of 6 mm, the real-gas jet is narrower and cools to 683 K, below the 700 K of the fuel. Right, the temperature of every cell over the n-dodecane mass fraction: both clouds of cells lie on the black mixing line of their equation of state; the real-gas line dips below 700 K near a mass fraction of 0.87." width="1600" height="520">

`fuel_jet_supercritical.toml`: n-dodecane at 700 K leaves a slot of 1 mm
into nitrogen at 900 K and 6 MPa that moves along at 5 m/s. The fuel is
above its critical point (658 K, 1.82 MPa) and the mixture is one phase
everywhere. Both runs feed the same fuel mass flow of 4 kg/s per metre of
slot; one takes density, enthalpy and c_p from the ideal gas, the other
from the Peng-Robinson equation of state (`equation_of_state =
"peng-robinson"`), the one the droplet surface of a spray already uses.

| | Ideal gas | Peng-Robinson |
|---|---|---|
| fuel density at the slot | 176 kg/m³ | 351 kg/m³ |
| slot velocity at the same mass flow | 22.8 m/s | 11.4 m/s |
| the axis falls below 95 % fuel at | 17 mm | 33 mm |
| half-width of the fuel mass fraction at the exit (40 mm) | 3.3 mm | 2.4 mm |
| coldest cell | 700 K | 683 K |
| cells against the exact mixing line | mean 0.06 K, 99 % within 0.6 K | mean 0.14 K, 99 % within 1.1 K |

**Why the mixture is colder than both streams.** A real dense vapour
attracts itself: its enthalpy lies below that of the ideal gas. Mixed with
nitrogen the molecules part, and that takes heat from the mixture. The line
on the right is the exact adiabatic mixing line of the two streams, computed
on its own from the same equation. The cells land on it because the turbulence
mixes mass and heat alike here (Sc_t = Pr_t = 0.85). A few cells in the
first 2 mm at the lip of the slot lie off the line, by up to 12 K (24 K with
the ideal gas), where a single cell spans the whole jump.

**The check that decides** is the box test of the same feature: liquid
n-dodecane at 363 K evaporates in nitrogen at 900 K and ends on the mixing
line within 1.4 K, the density within 0.4 %.

Limitations:
* **No measured jet yet.** This page shows that the solver solves the
  equation of state it is given. The Spray A case against measurements
  comes next.
* **The sudden start in time is not covered.** A jet 16 times denser than
  the gas in front of it diverges within the outer iterations of a time step
  with second-order species and energy transport; upwind converges. This
  case is steady.
* **One phase:** no split into liquid and vapour inside the gas; viscosity
  and conductivity are those of the dilute gas.
* The real-gas run took 3.5 minutes on two cores, the ideal one 1.3 minutes
  on four.

```sh
python3 tools/check/real_gas_mixture.py --long
```

[Recipe 540](../recipes/species.md#real-gas-mixture) · [↑ back to top](#species-and-reacting-flows)
---

<a id="reacting-afterburner"></a>
## 538. A reacting afterburner: from Mach 0.2 in the flame to Mach 3 in the plume in one run

<img src="../figures/gallery/afterburner_lit.png" alt="The engine with its afterburner lit. Above the axis the temperature: green exhaust gas at 1000 K, two flames behind two rings that join into a dark red core of 2200 K, and a yellow plume with hot cells behind the nozzle. Below the axis the Mach number: dark in the pipe, bright in the plume with its shock cells." width="800" height="313">

<img src="../figures/gallery/afterburner_pipe.png" alt="The jet pipe and nozzle in three maps, lit above the axis and unlit below: the temperature with two flames between the flame holders and the nozzle, the fuel as two streaks that fade towards the nozzle, and the oxygen that the flames use up, with a cold layer of unburnt gas left along the wall." width="800" height="849">

**All parts of the all-speed solver together (step 33).** An afterburner
burns fuel in the exhaust gas behind the turbine, which still has 17 %
oxygen, and lets the hotter gas leave through a wider nozzle. The case has
slow flow with mixing and reactions, a throat, and an under-expanded jet
in a stream of Mach 0.8, so it needs one solver for all speeds, species
with c_p(T), heat release, turbulence, and a [far field](energy.md#far-field).

Exhaust gas at 3.1 bar and 1000 K enters a round pipe of 0.8 m diameter.
Methane (2.4 kg/s) leaves two thin rings, passes two V-shaped flame
holders and burns in and behind their wakes; the reactions are limited by
the mixing of the turbulence (eddy dissipation model with the two steps of
Westbrook & Dryer). The outside is the air at 11 km. The second run is the
same engine with the afterburner off and its nozzle closed, as a real one
does, so that the same air flows through.

| | lit | unlit |
|---|---|---|
| radius of the throat | 280 mm | 227.5 mm |
| air (with the fuel) | 59.8 (62.2) kg/s | 59.7 kg/s |
| mean total temperature at the nozzle exit | 1973 K | 999 K |
| gross thrust | 88.9 kN | 60.3 kN |
| outer iterations to 10⁻⁶ (18 770 cells) | 1068 | 635 |

The flame adds 48 % to the thrust, from 4.0 % of fuel in the air. A nozzle
at a fixed pressure ratio gives a thrust per kilogram of gas that grows
with the square root of its temperature: 1.41 expected from the two
temperatures, 1.42 in the runs.

<img src="../figures/gallery/afterburner_axis.png" alt="Three curves along the pipe: the mean total temperature rises from 1000 to 1970 K behind the flame holders and stays at 1000 K unlit; the mean Mach number rises from 0.2 to 1.8 lit and 1.9 unlit; the released share of the fuel's heat climbs to 76 % at the nozzle exit." width="800" height="257">

**What closes.** The first law of the whole run closes to 7·10⁻⁵ of its
energy flows. Read from the cells of one cross-section at the nozzle exit, the carbon
is 0.7 % above that of fuel and exhaust gas and the heat of the gas 2.1 % above
that of the reactions (from the fuel and CO left). 76 % of the fuel's heat is released in the
pipe; 21 % of the fuel leaves unburnt in the rich streaks, and 7 % of its
carbon as CO. On 9 265, 18 770 and 36 162 cells the thrust is 88.6, 88.9
and 89.1 kN, the temperature 2007, 1973 and 1955 K, the released share 76 %.
The plume never comes fully to rest: 630 iterations past the
stopping point the thrust is the same within 0.1 %, the exit temperature 1977 to 1984 K.

**What it is not.** No validation: no public measurement has this
geometry, and the efficiency depends on the mixing model. The walls
have no friction and no cooling, the plume burns no more fuel below 800 K, and
soot and radiation are missing.

**Two lessons on the way.** Fuel rings straight ahead of the flame holders
make the wakes too rich and the flame goes out. And without its Arrhenius
cap the eddy dissipation model also ran the reverse step of the CO
oxidation: it took the CO₂ of the lean exhaust gas apart and cooled it by
200 K. It now runs the first reaction of a pair only.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/afterburner.toml
target/release/foehn flow examples/cases/flow/afterburner_unlit.toml
python3 -m tools.plot.afterburner --check output/afterburner output/afterburner_unlit
pip install matplotlib h5py
python3 -m tools.plot.afterburner docs/figures/gallery output/afterburner output/afterburner_unlit
```

[Recipe 538](../recipes/species.md#reacting-afterburner) · [↑ back to top](#species-and-reacting-flows)
