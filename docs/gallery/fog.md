# Fog in the gas

Part of the [Example gallery](../gallery.md): droplets that nucleate
and grow in a supersaturated gas, carried by the moments of their size
distribution (QMOM; fog track, `[fog]`, [keys](../cases/flow-keys.md#fog)).

| # | Example | Stage | Feature |
|---|---|---|---|
| 390d | [Fog where warm humid gas mixes with cold air](#fog-mixing) | C2, C4 | `[fog]` in a turbulent flow with the variable density: homogeneous nucleation (Girshick-Chiu, factor 1) on the mixing line of two unsaturated streams, QMOM moments, fog liquid as the species H2O(L), `fog.csv`, the realisable start set of the fog step, BDF1 |
| 407x | [Fog on condensation nuclei](#fog-nuclei) | C5, C6 | `[[fog.nuclei]]`: soluble nuclei activated after κ-Köhler theory, droplets that grow with the water activity of their nucleus, the liquid carried once, nodes that shrink below their critical size fall back, the fog fields first order in time |
| 407y | [Fog nucleating in the fluctuations of turbulent mixing](#fog-turbulence) | C7 | `[fog.turbulence]`: the mixture fraction of two streams and its variance (algebraic or transported), nucleation, the activation of nuclei and the growth of the droplets averaged over a presumed β-PDF, the state of each point on the mixing line through the cell mean |
| 407z | [Fog that absorbs and scatters thermal radiation](#fog-optics) | C9 | `[fog.optics]`: a Lorenz-Mie table of liquid water (Hale & Querry), Planck-mean absorption and scattering of the droplets from the QMOM nodes, Henyey-Greenstein scattering in the Monte Carlo radiation, the droplets added to every grey gas, the derived field `fog-optics` (visible extinction, visibility, liquid content, Sauter diameter), the tool `radiation.mie` |
| 450 | [Wet steam and humid air condensing in a supersonic nozzle](#fog-compressible) | C10 | `[fog]` in the all-speed form: the local pressure in each cell's fog step, the latent heat in the total energy, droplets that grow after the droplet-temperature law (Young/Gyarmathy in pure steam, Stefan flow through air), Kantrowitz's non-isothermal nucleation rate, the condensation shock against the measured onset of the ITSM/Barschdorff nozzle |
| 504 | [Fog droplets that merge, settle and deposit on the walls](#fog-drift) | C8 | `[fog.coagulation]`: Brownian, turbulent and gravitational merging on the quadrature nodes; `[fog.drift]`: every droplet size falls at its own speed and deposits on the walls, from a turbulent flow after Wood (1981); fog that enters with an inlet (`fog.boundary`); `fog_deposition.csv`, ledger rows for the liquid on the walls |
| 523 | [Fog of another vapour, and fog in a gas that still reacts](#fog-vapours) | C11 | `[fog]` with `[chemistry]`: reactions and condensation in one time step; `fog.vapour` with the liquids of n-heptane, n-dodecane, iso-octane, methanol and ammonia, `[fog.liquid_properties]` for any other; the derived field `fog-saturation`; a hydrogen exhaust on the exact mixing line of Schmidt and Appleman, n-heptane in a supersonic nozzle against measured nucleation |
| C12NUM | [The plumes of two cooling towers against photographs](#fog-towers) | C12 | `[fog]` in the open air: droplets that leave a tower grow and evaporate in the measured sounding of the day; `energy.pressure_work = "hydrostatic"`, the cooling of rising air by g/c_p; the visible plumes of Lünen (1972) and Gardanne (1975) against photographs, nothing fitted |

---

<a id="fog-mixing"></a>
## 390d. Fog where warm humid gas mixes with cold air

<img src="../figures/gallery/fog_humid_plume.png" alt="A round jet of humid air at 90 °C entering cold air at −5 °C from the left, mirrored about its axis, four field panels and a history. Temperature: the hot red core cools to yellow and green within 0.35 m. Saturation ratio: a thin bright band of 2 to 4 along the cold outer edge of the plume from the nozzle lip, near 1 where fog has formed. Fog liquid: up to about 12 g per kg of gas in the mixing layer that starts at the nozzle lip and further downstream over the whole jet, none in the hot core. Mean fog droplet diameter: about 3 µm at the nozzle, 8 to 14 µm (orange and yellow) further on. History: the vapour turned into fog rises to about 0.5 mg/s in the 2° wedge, the number of droplets jumps to about 4·10⁶ in the first steps." width="1200" height="1300">

<img src="../figures/gallery/fog_quench_duct.png" alt="An exhaust duct of 1 m by 0.2 m with hot humid exhaust entering from the left and cold air entering upwards through a slot in the lower wall at the inlet, four field panels and a history. Temperature: the cold air bends into the exhaust and forms a cool region of 20 to 40 °C along the lower wall. Saturation ratio: up to about 4 in the first centimetres of the mixing layer at the slot, near 1 inside the fog. Fog liquid: a dense fog of up to about 14 g per kg of gas fills the recirculating region behind the slot and leaves along the lower wall. Mean fog droplet diameter: about 5 µm (yellow) in the dense fog, 2 to 3 µm (purple) at its upper edge. History: the vapour turned into fog settles at about 430 mg/s, the number of droplets at about 2·10⁹." width="1200" height="1100">

Neither stream is saturated, but their mixtures are: the saturation
pressure of water falls steeply with the temperature, so the straight
mixing line of a warm humid gas and cold air bends above the saturation
curve. On the mixing line of humid air at 90 °C (Y_H2O = 0.40, about
75 % relative humidity) and air at −5 °C the saturation ratio reaches
about 8 at a seventh of warm gas, enough for homogeneous nucleation at the
plain rate of classical theory with the Girshick-Chiu correction
(`factor = 1`). This is the fog of a cooling tower plume, a dryer exhaust
or breath on a cold day.

`fog_humid_plume.toml` blows the humid air at 4 m/s out of a round nozzle
of 10 mm radius into a coflow of cold air (axisymmetric wedge, SST k-ω,
variable density of the mixture). `fog_quench_duct.toml` lets the cold air
at 4 m/s into a duct of 1 m by 0.2 m with the exhaust at 2 m/s, through a
slot in the lower wall at the inlet, as when an exhaust is diluted with
outside air. The fog liquid is the species H2O(L) of the gas, its size
spread the four moments of two quadrature nodes (`fog_m0` … `fog_m3`),
and the latent heat warms the gas where the fog forms.

**What the runs show.** The fog forms in the mixing layers: in the plume
it starts at the nozzle lip and fills the head of the jet; in the duct it
fills the recirculating region behind the slot. Inside the fog the gas
falls back to a saturation ratio near 1 (the fog takes the excess), while
newly mixed gas at its cold edge is supersaturated up to about 4:
nucleation is a threshold process, and it only just starts there. The
first burst makes the droplets, and they then hold the saturation of their
cells below the threshold, so few more follow: about 2·10⁴ droplets per
cm³ of 4 to 13 µm in the plume, 1.4·10⁵ per cm³ of about 5 µm in the duct.
That is ten to a hundred times the number of a fog on the nuclei of real
air ([407x](#fog-nuclei)). Until entry 504 this page showed 10¹² and more
droplets per cm³ of 0.1 µm: the fog step had made up to 200 times too many
in a burst, more with a larger time step.

**What is checked.** The water and energy of the fog are booked like a
reaction (`fog.csv`, the row `reaction heat release` of the first law),
and the moments stay a realisable set in every fog step (the nearest
realisable set at the start, node radii between 0.1 nm and 50 µm, the
sinks implicit). The cases use BDF1: BDF2 is not positivity preserving
and undershoots the moments at the sharp edge of a nucleation front by up
to a tenth of the fog.

**What this version does not do.** No coagulation, no slip or settling
of the fog droplets. A spray condenser (cold spray in steam-rich air)
reaches only S ≈ 2 in the cell mean, too little for homogeneous
nucleation: its fog needs the nuclei. *(C3: large drops can be handed over
to spray parcels, `fog.handover_radius`. C5: the liquid is carried once,
so liquid and μ₃ no longer drift apart. C6: condensation nuclei, [407x](#fog-nuclei).
C8: merging, settling and deposition, [504](#fog-drift).)*

```bash
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/fog_humid_plume.toml --out output/fog_humid_plume
target/release/foehn flow examples/cases/flow/fog_quench_duct.toml --out output/fog_quench_duct
pip install matplotlib h5py numpy
python3 -m tools.plot.fog_fields docs/figures/gallery output/fog_humid_plume output/fog_quench_duct
```

Recipe: [390d](../recipes/fog.md#fog-mixing). Cases:
[case catalogue](../cases/flow.md).

---

<a id="fog-nuclei"></a>
## 407x. Fog on condensation nuclei

<img src="../figures/gallery/fog_nuclei_plume.png" alt="Exhaust at 40 °C entering air at 0 °C from the left, mirrored about its axis, five field panels and a history. Temperature: the red core cools through yellow and green to cyan downstream. Saturation ratio: a yellow band of about 1.9 along the mixing layer, green near 1.5 downstream. Fog liquid: dark near the nozzle, purple in the mixing layer, rising to about 0.4 g per kg at the outlet. Droplets per cubic centimetre: a yellow cone of about 1000 from 30 mm on, grey 500 downstream. Mean droplet diameter: purple 2 µm at the edge of the cone, orange and yellow 6 to 10 µm downstream. History: about 3·10⁴ nuclei activated per second from the first steps, the vapour turned into fog rising to 0.02 mg/s." width="1200" height="1550">

Real fog does not wait for homogeneous nucleation. Air holds 10⁸ to 10¹⁰
particles per kg (salt, sulphate, soot, dust), and the soluble ones take
water up long before saturation: at a supersaturation of a few tenths of a
per cent they pass the maximum of their Köhler curve and grow freely. The
plume of `fog_nuclei_plume.toml` shows the difference. Exhaust at 40 °C
and 95 % relative humidity mixes into air at 0 °C and 90 %: their mixing
line peaks at a saturation ratio of about 1.9, where the classical rate is
zero (homogeneous nucleation needs about 4 to 8, [390d](#fog-mixing)), so
without nuclei the plume stays clear. With 2·10⁹ soluble nuclei per kg in
the exhaust and 3·10⁸ in the air (`[[fog.nuclei]]`, median dry radius 40
nm, spread 1.8, κ = 0.6 as ammonium sulphate) the nuclei activate in the
mixing layer from about 30 mm on and grow to droplets of 2 to 10 µm, about
10³ per cm³: the numbers and sizes of real fog, against the 10⁴ to 10⁵ per
cm³ of homogeneous fog in the hotter plume and duct of 390d.

**What the run shows.** The saturation ratio stays high in this small
jet: 10³ droplets per cm³ of a few micrometres take the excess vapour in
about a second (1/(4π D N r)), longer than the gas stays in the 0.4 m of
the domain, so the fog keeps growing downstream (up to 0.4 g of liquid per
kg of gas at the outlet) while the gas remains supersaturated. Every
nucleus that enters the mixing layer is activated, the jet's in the core
from about 100 mm on, where its own humidity has mixed with the cold air.

**What is checked.** A closed box at S = 1.0185 activates 99.8 % of its
1.1·10⁵ nuclei in the first step, as the log-normal above the activation
radius of about 9 nm says, and grows them to droplets of about 3 µm with
the books of mass and energy to 10⁻¹¹, with BDF1 and with BDF2 (the fog
fields are first order in time, so the burst is not carried on as a
trend). The kernel's critical point of κ-Köhler theory is the maximum of
its equilibrium curve, Fletcher's factor meets its limits (no particle, a
non-wetting and a flat surface), wetting insoluble particles activate at
their Kelvin size.

**What this version does not do.** The activation of the nuclei and the
nucleation see the cell mean of the saturation here; `[fog.turbulence]`
averages them over the fluctuations of the mixing layer
([407y](#fog-turbulence)). Merging, settling and wall deposition are off
unless asked for ([504](#fog-drift)); no nuclei are scavenged by droplets. μ₃ counts the whole droplet, core included
(at most about 10⁻³ of a newly activated droplet).

```bash
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/fog_nuclei_plume.toml --out output/fog_nuclei_plume
pip install matplotlib h5py numpy
python3 -m tools.plot.fog_nuclei docs/figures/gallery output/fog_nuclei_plume
```

Recipe: [407x](../recipes/fog.md#fog-nuclei). Cases:
[case catalogue](../cases/flow.md).

<a id="fog-turbulence"></a>
## 407y. Fog nucleating in the fluctuations of turbulent mixing

<img src="../figures/gallery/fog_pdf_plume.png" alt="The humid jet of 390d at 90 °C entering air at −5 °C from the left, mirrored about its axis: the upper half of each panel is the run at the cell mean, the lower half the run over a β-PDF of the mixture fraction. Segregation of the mixture fraction: near 1 (yellow) in a thin layer at the nozzle lip, below 0.1 (dark purple) everywhere else, with white contours of the mixture fraction 0.05, 0.14, 0.3 and 0.6. Nucleation rate: white in the upper half (the cell mean hardly nucleates), a line of single orange to purple cells up to 10¹³ per cm³ and second along the cold outer edge of the plume in the lower half. Fog liquid: up to about 12 g per kg with the cell mean and 13 over the PDF, smooth in both. Droplets per cubic centimetre: grey 10⁴ to 10⁵ with the cell mean, yellow 10⁶ to 10⁸ over the PDF. Mean droplet diameter: yellow and orange 4 to 13 µm with the cell mean, purple 0.4 to 1.3 µm over the PDF. History: after the first burst the cell mean nucleates about 4·10⁵ droplets per second, the β-PDF run about 10¹⁰; the vapour turned into fog rises to about 0.5 mg/s in both." width="1200" height="1750">

Nucleation is a threshold: the classical rate rises like exp(−c/ln²S), from
nothing at a saturation ratio of 3 to 10¹⁸ per cm³ and second at 8. A cell
of a turbulent mixing layer is not one gas but a mixture of pockets of
the two streams, and the RANS cell mean averages them before the rate is
taken. `fog_pdf_plume.toml` is the plume of [390d](#fog-mixing) with
`[fog.turbulence] model = "beta-pdf"`: the fog carries the mixture
fraction ξ of the nozzle gas and its algebraic variance, and each cell
averages the nucleation rate over a presumed β-PDF of ξ (32 points), the
state at each ξ on the mixing line through the cell mean. The PDF decides
how many droplets form; they grow and evaporate at the cell mean.

**What the run shows.** With the cell mean the plume nucleates 4·10⁶
droplets (in the 2° wedge) in a burst in its first steps and then only
about 4·10⁵ per second: its first fog keeps every cell below S ≈ 4, where
the rate is all but zero, and 9·10⁵ droplets of 4 to 13 µm (10⁴ to 10⁵ per
cm³) fill the plume at 0.6 s. Over the PDF the cold edge of the mixing
layer keeps nucleating to the end, 6·10⁹ droplets per second at 0.6 s:
there a few per cent of jet gas (ξ = 0.002 to 0.03, −5 to 10 °C) leaves
the cell mean barely supersaturated (S ≈ 1.01 to 2), where the rate at the
cell mean is zero, while its pockets near the peak of the mixing line (S ≈
8 at a seventh of jet gas) nucleate up to 10¹³ per cm³ and second. The fog
then holds 3·10⁸ droplets, about 300 times as many, of 0.4 to 1.3 µm (10⁶
to 10⁸ per cm³), with nearly the same liquid (0.191 against 0.173 mg in
the wedge). At the nozzle lip the gas is unmixed (segregation near 1, the
PDF two peaks at the streams), and the PDF keeps it from nucleating as its
mean state would. The first law closes to 1.8·10⁻⁵ in both runs, no cell
is hotter than the jet, no cell runs out of sub-steps, and the run takes
7.6 minutes against 5.4 with the cell mean (one core).

**How the closure was chosen.** Growth averaged over the PDF as well, with
the droplets the same at every ξ (the uncorrelated closure of presumed-PDF
models of precipitation), was built first and failed: a few cold pockets
of high S drove the condensation of the whole cell, whose latent heat then
warmed every point instead of the pockets. A closed cell at ξ = 0.35
condensed 27 g/kg in one step of 1 ms and ended 56 K above its saturation
temperature; the plume had a patch near the nozzle 36 K hotter than the
jet itself, with 44 g of liquid per kg. With growth at the cell mean the
same closed cell settles at saturation within 3 K of the cell mean's
temperature, with more than a hundred times the droplets. The droplets of
the pockets join the fog at 1.05 times the critical radius of the cell
mean, a/ln S̄, and only while that is below 0.1 µm (S̄ above about 1.01):
nearer saturation it diverges, and so did the water of each new droplet,
which shrank the sub-steps without end in the cold edge (the capped cell
steps fell from 28 747 to 1 820; with the fog step of [504](#fog-drift)
there are none).

**What is checked.** The incomplete β-function meets its closed forms to
10⁻¹³, the quadrature keeps the mass and the mean exactly and 95 % of the
variance, and a peak of width 0.02 is integrated within 5 % with 32 bins.
The points of a cell on the mixing line are the adiabatic mixtures of the
streams (1·10⁻⁶ K, vapour to 10⁻¹²). On the warm flank of the mixing line
the PDF nucleates more than 10³ times the cell mean, at the peak of the
rate less. A turbulent duct of hot humid and cold air makes fog over the
PDF with the algebraic and the transported variance and closes the first
law to 2·10⁻⁴.

**What this version does not do.** The droplets grow at the cell mean, not
in their pockets (no moments conditioned on ξ), and a fogged cell near
saturation nucleates no more. Two streams only, the conditional states on
the mixing line through the cell mean, RANS only. No measured fog in
turbulent mixing compared yet. At any one time only a line of single cells
at the cold edge nucleates, on the threshold where the cell mean passes
saturation, so the number of droplets there varies along the edge.

```bash
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/fog_humid_plume.toml --out output/fog_humid_plume
target/release/foehn flow examples/cases/flow/fog_pdf_plume.toml --out output/fog_pdf_plume
pip install matplotlib h5py numpy
python3 -m tools.plot.fog_turbulence_pdf docs/figures/gallery output/fog_humid_plume output/fog_pdf_plume
```

Recipe: [407y](../recipes/fog.md#fog-turbulence). Cases:
[case catalogue](../cases/flow.md).

<a id="fog-optics"></a>
## 407z. Fog that absorbs and scatters thermal radiation

<img src="../figures/gallery/fog_optics_duct.png" alt="The exhaust duct of 390d, 1 m by 0.2 m, with hot humid exhaust entering from the left, cold air rising through a slot in the floor at the inlet and a ceiling at 200 °C, five field panels and a profile. Fog liquid: up to about 14 g per cubic metre in a cream-coloured dome behind the slot that reaches 0.15 m high, a layer of fog follows along the floor to the outlet. Sauter diameter of the droplets: 5 µm (yellow and orange) in the dome and the layer, 2 to 3 µm (purple) at their upper edge. Visibility in green light: about half a metre (dark blue) in the dense fog, yellow (100 m, clear) above. Droplet absorption coefficient: up to about 2 per metre in the dense fog. Temperature: 10 to 45 °C (blue) in the fog, 90 °C (orange) in the exhaust, red near the hot ceiling. Profile: the radiation the floor absorbs along x, 1600 to 2000 W/m² with the fog in the radiation against 1800 to 2300 W/m² with the fog transparent." width="1200" height="1500">

<img src="../figures/gallery/fog_optics_mie.png" alt="Four plots of the Mie table of liquid water against the droplet radius from 1 nm to 100 µm. Planck-mean efficiencies at 300, 600 and 1200 K: the absorption efficiency rises in proportion to the radius below 1 µm and levels off near 1 above 10 µm, the scattering efficiency rises with the fourth power of the radius and peaks at about 2 near 3 µm. Asymmetry factor: zero below 0.1 µm, rising to 0.8 near 2 µm and to 0.95 at 100 µm, earlier for hotter radiation. Extinction efficiency in green light: zero below 0.05 µm, a peak of 3.9 at 0.55 µm, ripples and then 2 for large droplets. Absorption per gram of liquid: flat at 0.10 to 0.15 square metres per gram below 1 µm, falling as one over the radius above 10 µm." width="1200" height="850">

Fog droplets are small spheres of water, and water is nearly black in the
thermal infrared: from 3 µm upwards its imaginary refractive index is 0.01
to 0.4. A cloud of droplets therefore takes part in the radiation of hot
walls, flue gas and exhaust like a gas, and its extinction of visible light
decides how far one sees through it. `[fog.optics]` gives the fog both:
the efficiencies of the droplets from Lorenz-Mie theory (Bohren & Huffman's
series, the refractive index of liquid water of Hale & Querry 1973) are
tabulated once over radius and temperature (81 radii from 1 nm to 100 µm,
47 temperatures, Planck means over 300 wavelengths from 0.2 to 200 µm), and
each cell sums them over the QMOM nodes of its fog. The Monte Carlo
radiation learned to scatter for it: a bundle draws an optical depth, the
cells use it up at the scattering coefficient, and at the event the bundle
turns by the Henyey-Greenstein phase function with the droplets'
asymmetry factor.

`fog_optics_duct.toml` is the quench duct of [390d](#fog-mixing) on 100 by
32 cells under a ceiling at 200 °C (emissivity 0.9), with an insulated
floor (0.9) and the gas itself transparent, so that only the droplets take
part. A radiation call every 5 energy solves, 40 000 bundles, 0.4 s.

**What the run shows.** The fog behind the slot holds up to 14 g of water
per m³ in droplets of 2 to 5.5 µm (Sauter diameter; the median 5 µm), an
absorption coefficient of up to 2.1 per metre and a visible extinction of
up to 8.9 per metre: one sees 44 cm into it. Droplets of this size absorb
about 0.15 m² per gram of water and scatter thermal radiation nearly as
strongly, mostly forward (scattering coefficient up to 1.4 per metre,
asymmetry factor 0.62). The fog takes 44 W (per 0.1 m of depth) of the
radiation and shields the floor below it: the floor absorbs 79 W against
102 W with the fog transparent (`--set fog.optics.radiation=false`), 22 %
less, under the dense fog 1650 against 2250 W/m². The cold fog draws more
from the ceiling (170 against 152 W), and the insulated floor settles 12 K
cooler (92 against 104 °C). The ledger of the bundles closes, the first
law of the run closes to 1.8·10⁻⁵ in both runs, no cell runs out of
sub-steps, and the run takes 4.5 minutes on one core, the radiation 98
against 71 s of it.

**Why the liquid decides the number.** In the first build the droplets
came from the moments alone, and in the cells of the fog front the moments
had drifted far from the conserved liquid (one cell carried 710 g/m³ in μ₃
against 3.5 g/m³ of H2O(L), the drift C5 found). The fog came out nearly
black (κ up to 107 per metre, 6 m² per gram), and the radiation it
absorbed re-evaporated so much fog that the capped cell steps rose from
748 to 39 318. The optics now take the sizes from the moments and the
number from the liquid ρY_L, which the fog step conserves; κ then stayed
below 2 per metre and the capped cell steps fell to 560 (with the fog step
of [504](#fog-drift) to none).

**What is checked.** The Mie series meets an independent implementation
(miepython) to 10⁻⁶ from x = 1 to 100, also for absorbing spheres, the
Rayleigh limit, energy (Q_ext = Q_sca + Q_abs) and the large-sphere limit
Q_ext → 2. The scattering Monte Carlo meets the exact solution of a plane
slab between black walls with isotropic scattering (integral equation with
exact E-function layer integrals) in seven cases from a purely scattering
slab of optical thickness 4 to an emitting, absorbing and scattering gas,
within three standard deviations; forward scattering (g = 0.8) transmits
within 8 % of the scaled isotropic slab. Scattering is bitwise the same on
1 to 4 ranks, and with no particles the calls are bitwise the old ones. A
monodisperse fog of 10⁸ droplets of 5 µm per m³ gives the expected Sauter
diameter, a green Q_ext near 2 and a liquid-scaled cloud.

**What this version does not do.** Grey droplets: the Planck mean at the
cell temperature, not a spectral cloud per gray gas or band, and the
Henyey-Greenstein phase function, not the Mie phase function. Water only; the
droplets of `[spray]` parcels do not yet radiate. No measured fog
visibility or transmission compared yet.

```bash
cargo build --profile ci -p foehncraft-cli
target/ci/foehn flow examples/cases/flow/fog_optics_duct.toml --out output/fog_optics_duct
target/ci/foehn flow examples/cases/flow/fog_optics_duct.toml --out output/fog_optics_duct_off --set fog.optics.radiation=false
echo '{"output":"output/water_mie.json"}' | target/ci/foehn call radiation.mie --input -
pip install matplotlib h5py numpy
python3 -m tools.plot.fog_optics docs/figures/gallery output/fog_optics_duct output/fog_optics_duct_off output/water_mie.json
```

Recipe: [407z](../recipes/fog.md#fog-optics). Cases:
[case catalogue](../cases/flow.md).

---

<a id="fog-compressible"></a>
## 450. Wet steam and humid air condensing in a supersonic nozzle

<img src="../figures/gallery/fog_steam_nozzle.png" alt="The ITSM nozzle after Barschdorff, 550 mm long with a 60 mm throat at x = 0, mirrored about its axis, four field panels and two axis plots. Frozen Mach number: blue at the inlet, green at the throat, up to about 2.1 (dark red) near the walls at x = 0.2 m, where a curved normal shock drops it to about 0.5 (blue). Subcooling: below zero (blue, superheated) upstream, rising through the throat to a dark red band of about 35 K at x = 25 to 40 mm, then back near zero (cream) in the wet steam, and blue again behind the shock. Wetness: zero up to 40 mm, then rising through purple to about 7 % (cream) just ahead of the shock, a few tenths of a per cent behind it. Sauter diameter: 0.09 to 0.16 µm (teal to green) from 45 mm to the shock. Axis pressure: with condensation it leaves the frozen curve at about 35 mm, rises to 0.44 p0 at 55 mm and stays above the frozen curve; a dotted line marks the measured first droplets at 45 mm. Axis droplets: the number rises from 10¹³ at 22 mm to about 8·10¹⁵ per m³ at 40 mm, below the shaded measured band near 10¹⁷; the Sauter diameter grows from 0.09 to 0.15 µm against a measured 0.07 µm." width="1200" height="1700">

<img src="../figures/gallery/fog_humid_air_nozzle.png" alt="A slender plane nozzle of humid air, 0.3 m long with a 4 mm throat at x = 0.15 m, mirrored and stretched five times in height, four field panels and an axis plot. Temperature: 24 °C (dark red) at the inlet, falling through the throat to −25 °C (dark blue) just behind it, then 0 to −10 °C (cyan to green) in the condensing pocket and about 3 °C (yellow-green) at the outlet. Saturation ratio: 0.7 at the inlet, up to about 13 (light green) behind the throat, then near 1 in the pocket. Fog liquid: zero up to 0.155 m, up to 8 g per kg of gas (cream) at 0.17 to 0.19 m, ending at 0.21 m. Sauter diameter: 0.06 to 0.1 µm (orange to yellow) between 0.16 and 0.21 m. Axis plot: p/p0 falls from 1 to 0.53 at the throat; with condensation it rises to 0.54 at 0.165 m while the frozen flow falls to 0.48 at 0.17 m; both recover to 0.76 at the outlet; the liquid peaks at 8 g/kg at 0.18 m." width="1200" height="1400">

Steam that expands fast does not condense when it crosses the saturation
line. In the divergent part of a supersonic nozzle it stays dry until it is
some 30 to 40 K colder than the saturation temperature of its pressure,
then nucleates in a burst of 10¹⁶ to 10¹⁷ droplets per m³ within a few
centimetres, and the latent heat of the growing droplets lifts the pressure
and the temperature: the condensation shock. The same happens in steam
turbines (where the wetness erodes the last blades), in the nozzles of
humid-air wind tunnels and in gas-dynamic separators. Stage C10 puts the
fog of C1-C9 into the all-speed form (`[energy] density =
"compressible"`): each cell's fog step takes its own pressure, the latent
heat goes into the total energy, and the droplets grow after the
droplet-temperature law, which holds at the large supersaturations of a
nozzle where Mason's linearisation grows them too fast (in pure steam the
droplet sits at the saturation temperature of the vapour over its curved
surface and grows by conduction, Young 1982 with Gyarmathy's Knudsen
correction; in humid air the vapour reaches it by Stefan flow through the
air). In pure steam the classical rate takes Kantrowitz's non-isothermal
correction (a factor of about 60 lower).

`fog_steam_nozzle_barschdorff.toml` is the circular-arc nozzle of the ITSM
rig of the University of Stuttgart, built after Barschdorff (1971) and
published open access with its measurements (Int. J. Turbomach. Propuls.
Power 8 (2023) 40): 550 mm long, throat 60 mm, wall arcs of 584 mm radius,
steam at 783.9 mbar and 107.4 °C. The upper half on 160 × 10 cells, slip
walls, steam an ideal gas (its compressibility factor differs from 1 by
under 1 % here). The run starts at rest, the outlet back pressure ramps
from 0.98 to 0.57 p0 in 1.5 ms (as a tunnel starts; a supersonic nozzle
marched from rest at its design back pressure blows up at the outlet
corner), and a normal shock settles at x ≈ 0.2 m behind the condensation
zone. 1000 steps of 4 µs, 12 outer iterations each, about 13 minutes on two cores.

**What the steam run shows.** The steam stays dry through the throat and
supercools to 35 K below its saturation temperature; the first droplets
appear on the axis at 40 mm behind the throat (wetness above 0.1 %;
measured: 45 mm). The burst gives about 8·10¹⁵ droplets per m³ within 15
mm, their latent heat lifts the axis pressure by up to 0.085 p0 over the
frozen run (`--set fog.nucleation=none`) and brings the steam back to
saturation, and the wetness grows to 4 % at 100 mm and about 7 % ahead of
the shock. At 100 mm the run has 5.8·10¹⁵ droplets per m³ of d32 0.136 µm,
against about 10¹⁷ and 0.07 µm measured: the classical rate with
Kantrowitz's correction nucleates too few, which the growth then turns
into larger droplets, with the right onset and the right liquid. The fog
step capped none of its cells in the last step, every run check passes,
and the first law of the last step closes to 7·10⁻⁷.

`fog_humid_air_nozzle.toml` is the slender plane nozzle of
`nozzle_plane.toml` (throat 4 mm, 120 × 8 cells) with humid air from rest
at 98.9 kPa, 297 K and 68 % relative humidity; the back pressure ramps to
0.76 p0. The picture is the start of the nozzle at 2.25 ms: the supersonic
pocket behind the throat still grows (later, at about 2.45 ms, the shock
that ends it stops converging, with and without fog: open). Even so the
air, cooled to −24 °C at S ≈ 13, nucleates 11 mm behind the throat (the
self-consistent rate), the droplets take up to 8 of the 12.9 g of vapour
per kg, and the latent heat lifts the pressure by 0.06 p0 over the frozen
flow and turns its dip into a plateau. Where the flow slows down again the
droplets evaporate.

**What is checked.** The inverse saturation temperature returns the
temperature of the Wagner-Pruss saturation pressure to 10⁻⁷ K (and 373.12 K
at one atmosphere). In pure steam the droplet law
grows at the saturation temperature by conduction (the Kelvin and Knudsen
terms as published); with air at small supersaturation it meets Mason's law
within 5 % (the 3.6 % left is the Stefan flow Mason neglects); Kantrowitz
lowers the steam rate by its factor. A closed box of steam at 330 K and
0.52 bar (S ≈ 3) in the all-speed form condenses back to the Kelvin
equilibrium of its droplets with the first law of its last step closed to 10⁻⁶, and the all-speed form refuses the
parcel handover of the fog.

**What this version does not do.** Steam is an ideal gas with constant
properties of the species data: fine below about 1 bar, not for the wet
steam of turbine stages at 10 to 100 bar (real-gas steam, IAPWS-IF97 in
the all-speed form, is a later step). The number of droplets comes out
about 17 times below the measured 10¹⁷ per m³ and the droplets twice too
large (until entry 504, 6 times and 30 %, with an error of the fog step on
the side of more droplets): the classical rate with Kantrowitz is known to
fall short by one to two orders at these pressures, and no tuning factor
is applied. Slip walls (no boundary layers), 2D. No Moses-Stein data yet
(their nozzle 252 needs the measured pressures). Sprays and the fog
handover to parcels do not run in the all-speed form.

```bash
cargo build --profile ci -p foehncraft-cli
target/ci/foehn flow examples/cases/flow/fog_steam_nozzle_barschdorff.toml --out output/fog_steam_nozzle
target/ci/foehn flow examples/cases/flow/fog_steam_nozzle_barschdorff.toml --out output/fog_steam_nozzle_dry --set fog.nucleation=none
target/ci/foehn flow examples/cases/flow/fog_humid_air_nozzle.toml --out output/fog_humid_air_nozzle
target/ci/foehn flow examples/cases/flow/fog_humid_air_nozzle.toml --out output/fog_humid_air_nozzle_dry --set fog.nucleation=none
pip install matplotlib h5py numpy
python3 -m tools.plot.fog_nozzles docs/figures/gallery output/fog_steam_nozzle output/fog_steam_nozzle_dry output/fog_humid_air_nozzle output/fog_humid_air_nozzle_dry
```

Recipe: [450](../recipes/fog.md#fog-compressible). Cases:
[case catalogue](../cases/flow.md).

---

<a id="fog-drift"></a>
## 504. Fog droplets that merge, settle and deposit on the walls

<img src="../figures/gallery/fog_settling_chamber.png" alt="A settling chamber of 4 m by 1 m, five field panels and a chart. Gas speed: a jet of 0.8 m/s along the ceiling from the inlet slot at the top left to the outlet slot at the top right, a slow return flow of about 0.2 m/s along the floor. Fog liquid: 5 g per kg of gas in the jet, 4.5 in most of the chamber, a clear layer that grows along the ceiling. Sauter mean diameter: about 27.5 µm at the inlet, down to 15 µm in the thin fog below the ceiling, up to 29 µm in the bottom left corner. Droplets per cm³: about 1000 at the inlet, 900 in the chamber, 400 below the ceiling. Droplets lost by merging: up to about 1 per cm³ and second along the edge of the jet. Water on the floor after 60 s: 8 to 10 g per m² over the first 2.5 m, about 5 near the outlet." width="1100" height="1550">

<img src="../figures/gallery/fog_deposition.png" alt="Two charts. Left: deposition velocity V⁺ over the relaxation time τ⁺ on logarithmic axes; six points of Foehncraft from τ⁺ = 1.3 to 110 lie on Wood's curve, which rises with the square of τ⁺ to a plateau of 0.13; the two points on the plateau lie slightly below it. Right: the number of droplets in a closed box over 60 s falls from 44 000 to 8 700; the points of Foehncraft lie on the line of Smoluchowski's equation." width="1320" height="528">

Fog does not stay in the air for ever. Its droplets fall, the large ones
first; they meet and merge into larger ones, which fall faster; and the
eddies of a turbulent flow throw them onto the walls. Without this a
simulated fog follows the gas and never gets thinner. `[fog.drift]` and
`[fog.coagulation]` add the three ([keys and physics](../cases/flow-keys.md#fog-drift)).

`fog_settling_chamber.toml` blows air at 20 °C with 5 g/kg of coarse fog
(median radius 8 µm, spread 1.6) through a chamber of 4 m by 1 m. After 60 s, three
times the volume of the chamber, the floor takes 63 mg/s
(the case is 0.1 m deep), which is 53 % of the fog that enters. Two textbook limits frame it: a
chamber mixed over its height would hold back 47 % of this fog, one without any
mixing 60 %. The ceiling clears, and the fog that is left there is
the finest. Merging is slow at 1000 droplets per cm³: it takes about one
droplet in a thousand per second.

`fog_settling_box.toml`, `fog_merging_box.toml` and
`fog_deposition_pipe.toml` are the checks behind it.

**What is checked.**

- *Settling*: in still, saturated air droplets of 10 µm radius bring
  ρ Y_l V A per second to the floor, to 1 %; the other walls get nothing, and the
  first law closes to 10⁻⁹.
- *Merging*: the number of droplets in a closed box falls to a fifth and
  stays within 0.5 % of Smoluchowski's equation solved on 60 size classes;
  the liquid stays. The kernels meet the exact solutions for a constant
  and a shear kernel and the self-preserving decay constant 2.147 of
  Friedlander and Wang (1966).
- *Deposition*: in a turbulent pipe (12.7 mm, Re = 50 000, the one of Liu
  and Agarwal, 1974) six droplet sizes deposit at Wood's velocity within 6 % while
  the droplets follow the eddies in part (τ⁺ up to 7) and 9 to 16 % below
  it for larger ones. Wood's law is built into the wall treatment, so this
  checks the way from the wall cell to the mean of the pipe; the measurements
  behind the law scatter by a factor of 2 to 3.

**Found on the way.** The first picture of the chamber had a sharp stair
in the droplet size: where the transport had limited the moments and the
liquid of a cell apart, the fog step reset the third moment alone, the set
broke and fell back to droplets of one size, and everything downstream stayed so.
Half as much fog reached the floor. Now all radii are scaled together,
which keeps the number, the liquid and the spread, in every fog case.

A second look at the fog step then compared it with an integration that
follows every group of droplets on its own through a burst of nucleation.
It had made far too many droplets, up to 200 times, and more with a larger
time step: nothing limited its first sub-step, newborn droplets did not
grow until the next one, and the latent heat was missing in the step
limit, so warm fog swung about saturation. Now the droplet sizes move
along the radius and the gas answers within the sub-step: the number is
within 40 % of the reference, the liquid within 2 % and the temperature
within 0.1 K, in one step of 1 ms as in fifty. The pictures and numbers of
[390d](#fog-mixing), [407y](#fog-turbulence), [407z](#fog-optics) and
[450](#fog-compressible) are from the corrected step: fewer and larger
droplets, fields without speckle, and no cell that runs out of sub-steps.

**What this version does not do.** No impaction in bends or on obstacles
(away from the walls the droplets have no inertia of their own), no
thermophoresis, smooth walls only, no merging with the parcels of a
spray. Turbulent merging and deposition need a RANS model with wall
functions. The drift does not run in the all-speed form or on several
ranks. No measured settling chamber is compared yet.

```bash
cargo build --profile ci -p foehncraft-cli
target/ci/foehn flow examples/cases/flow/fog_settling_chamber.toml --out output/fog_settling_chamber
target/ci/foehn flow examples/cases/flow/fog_merging_box.toml --out output/fog_merging_box
for r in 0.4 0.7 1 1.5 2.5 4; do
  target/ci/foehn flow examples/cases/flow/fog_deposition_pipe.toml --out output/fog_pipe_$r \
    --set fog.initial.median_radius=${r}e-6 --set fog.boundary.xmin.median_radius=${r}e-6
done
pip install matplotlib h5py numpy
python3 -m tools.plot.fog_coagulation docs/figures/gallery output/fog_settling_chamber output/fog_merging_box output/fog_pipe_*
```

Recipe: [504](../recipes/fog.md#fog-drift). Cases:
[case catalogue](../cases/flow.md).

---

<a id="fog-vapours"></a>
## 523. Fog of another vapour, and fog in a gas that still reacts

<img src="../figures/gallery/fog_hydrogen_exhaust.png" alt="The exhaust of a hydrogen burner blown from the left into air at −35 °C, mirrored about its axis, four field panels. Temperature: a narrow hot core above 400 °C for the first 5 cm cools through yellow, green and cyan within 0.4 m. Heat release, the first 0.3 m enlarged: an oval of reacting gas of 100 MW per m³ at the nozzle that ends at x = 0.1 m. Saturation ratio: 0.8 in the outside air, zero in the hot core, and a thin bright shell of up to 1.8 around the plume that widens downstream. Fog liquid: none near the nozzle, two bright bands in that shell that grow to 0.16 g per kg at the end." width="1200" height="1100">

<img src="../figures/gallery/fog_mixing_line.png" alt="Two charts of the vapour pressure of the water over the temperature. Left, air at −35 °C: the cells of the plume lie on a straight line from the outside air to the warm exhaust; between −34 and −7 °C the line runs above the blue saturation curve, the shaded supersaturated region. Right, air at −20 °C: the same line lies below the saturation curve everywhere." width="1300" height="560">

<img src="../figures/gallery/fog_heptane_nozzle.png" alt="A Laval nozzle of 0.1 m, mirrored about its axis, four field panels and two charts. Temperature: from red (298 K) at the inlet through yellow at the throat to dark blue (167 K) 22 mm behind it, then a warmer light blue band of 190 K where the vapour condenses, and dark blue again towards the outlet. Saturation ratio: from 0.05 at the inlet to nearly 10⁴ at 22 mm, about 10 behind it. Droplets per cm³: none up to 10 mm, then a steep rise to 2·10¹². Fog liquid: none up to 25 mm, 36 g per kg from 40 mm on. Chart of the temperature on the axis: with fog it turns up at 167 K, close to the measured 165 K, without condensation it falls on to 119 K. Chart of the droplets on the axis: a plateau of 1.6 to 2.5·10¹² per cm³, the measured point at 70 mm lies at 0.8·10¹²." width="1200" height="1500">

Until now fog was water, in a gas that does not react. Two cases show the
two new things: `[fog]` runs together with `[chemistry]`, and any vapour
can condense ([keys and physics](../cases/flow-keys.md#fog-vapours)).

**The white plume of a hydrogen exhaust.** Burning a kilogram of hydrogen
makes nine kilograms of water, so in cold weather a hydrogen engine or
burner trails a white plume. `fog_hydrogen_exhaust.toml` blows the gas of a
lean burner (equivalence ratio 0.3, 60 % burnt, 515 °C) at 30 m/s out of a
nozzle of 5 mm radius into air at −35 °C and 80 % relative humidity. The
rest of the hydrogen burns in the first 10 cm. The hot core is far too warm
for fog; the plume has to mix with some hundred times its mass of cold air
first. The fog therefore forms in a thin shell around the plume, on the 10¹⁰
particles per kg of the outside air: 14 000 droplets per cm³ of 3 µm,
0.2 g of water per m³.

*Checked against exact mixing.* If heat and water spread alike, every
mixture of exhaust and air lies on one straight line in the chart of vapour
pressure over temperature, whatever the flow does. Schmidt (1941) and
Appleman (1953) used it for the condensation trails of aircraft. Without
particles nothing holds the saturation down, and the run can be read against
the line:

| Air, 80 % humidity | Highest saturation ratio, exact line | Run (behind 0.1 m) | Fog |
|---|---|---|---|
| −35 °C | 1.830 | 1.826 | yes |
| −20 °C | 0.848 | 0.847 | none |

The line puts the limit at −24.8 °C. In the first centimetres, where a
cell can lie between gas at 600 °C and air at −35 °C, single cells reach 2.0.

**n-Heptane in a supersonic nozzle.** Wyslouzil's group measures how fast
vapours nucleate in small Laval nozzles, with a pressure probe for the state
of the gas and X-ray scattering for the droplets. `fog_heptane_nozzle.toml`
rebuilds one of their runs: argon with 1.46 % n-heptane at 30 °C and 30 kPa.
The vapour starts at a twentieth of its saturation pressure. 22 mm behind the
throat the gas has cooled by 135 K and the vapour is 7 500 times
supersaturated. The burst of nucleation lasts 13 µs; some 40 µs later all the
vapour is in droplets of 17 nm, and their latent heat has warmed the gas by 23
K.

| n-Heptane, 440 Pa at the inlet | Measured (Ogunronbi et al. 2018) | Run |
|---|---|---|
| Temperature at the peak of the nucleation | 165.1 K | 167.2 K |
| Vapour pressure there | 83.6 Pa | 84.7 Pa |
| Nucleation rate there | 1.9·10¹⁷ cm⁻³ s⁻¹ | 2.2·10¹⁷ cm⁻³ s⁻¹ |
| Droplets 7 cm behind the throat | 7.9·10¹¹ cm⁻³ | 1.6·10¹² cm⁻³ |

Nothing is fitted: the vapour pressure and the surface tension are those of
the NIST tables, continued below the melting point (183 K), and the rate is
the self-consistent one (`fog.factor = 1`). The plain classical rate would be
five to eight decades too low. The paper gives the opening angle of the
nozzle but not its throat, inlet or side walls; those are assumed (see the
head of the case), and the walls have no boundary layer. So read the
agreement as "the right temperature and the right decade", not closer.

**Limits.** One vapour at a time; the droplets stay liquid (real ones would
freeze in a plume at −35 °C); the exhaust is checked against mixing theory,
not against a measured plume.

**Cases:** [`examples/cases/flow/fog_hydrogen_exhaust.toml`](../../examples/cases/flow/fog_hydrogen_exhaust.toml)
(about 6 minutes on 4 cores),
[`examples/cases/flow/fog_heptane_nozzle.toml`](../../examples/cases/flow/fog_heptane_nozzle.toml)
(about 8 minutes, mesh by
[`examples/meshes/arc_nozzle.py`](../../examples/meshes/arc_nozzle.py)).
Everything at once: `python3 tools/check/fog_vapours.py`.
**Picture:** `tools/plot/fog_vapours.py`. Recipe:
[523](../recipes/fog.md#fog-vapours). Decision D551.

<a id="fog-towers"></a>
## C12NUM. The plumes of two cooling towers against photographs

<img src="../figures/gallery/fog_towers.png" alt="Side views of two cooling towers in a wind from the left, four panels. Lünen, fog liquid along the line of sight: a white and light blue plume bends out of the grey tower, rises to 188 m and dissolves at 174 m downwind; the orange dashed outline of the photographs starts lower and reaches 226 m. Lünen, temperature above the air: a red core at the tower turns yellow, green and blue within 200 m. Gardanne, fog liquid: a longer plume whose upper edge follows the orange points of the photograph up to 200 m downwind and lies below them further on; a thin rest of fog reaches the edge of the picture at 880 m. Gardanne, temperature: the warm core ends after about 400 m." width="800" height="526">

<img src="../figures/gallery/fog_towers_visible.png" alt="Two charts over the liquid from which on a plume counts as visible, 0.01 to 1 g/kg. End of the plume: Lünen falls slowly from 197 m to 70 m, below the observed 226 m; Gardanne stays at 880 m up to 0.12 g/kg, then drops steeply and crosses the observed 330 m at 0.32 g/kg. Top of the plume: Lünen falls from 195 to 162 m around the observed 174 m, Gardanne from 453 to 214 m around the observed 327 m." width="800" height="305">

A cooling tower breathes out saturated air at 20 to 25 °C. In the cold air
outside it makes the same fog as the plumes above, a thousand times larger,
and it stays visible until enough dry air has mixed in to take up the
droplets. How far that is, is a question neighbours and planners ask.
Two towers were photographed while balloons measured the temperature, the
humidity and the wind over the height (Policastro and Wastag, EPRI CS-1683,
1981):

- **Lünen**, 30 November 1972: 109 m high, 25 °C, 4.4 m/s, in a strong wind
  (7.6 m/s at the rim) and rather dry air of 54 to 64 % humidity;
- **Gardanne**, 9 December 1975: 120 m high, 14 K above the air, 2.8 m/s, in
  a light wind and humid air of 83 to 93 %.

| | Lünen, photographs | Lünen, run | Gardanne, photograph | Gardanne, run |
|---|---|---|---|---|
| Upper edge 30 m downwind (Gardanne: 42 m) | 139 m | 164 m | 180 m | 198 m |
| Upper edge 100 m downwind (Gardanne: 145 m) | 158 m | 185 m | 229 m | 238 m |
| Upper edge 150 m downwind (Gardanne: 230 m) | 167 m | 188 m | 289 m | 260 m |
| Upper edge, mean and r.m.s. difference | | +22 m, 23 m | | 0 m, 28 m |
| End of the visible plume | 226 m | 174 m | about 330 m | beyond 880 m |

Nothing is fitted. The rise comes out to about 25 m, the length only
roughly. At Lünen the wind is almost twice as fast as the air that leaves
the tower; on the photographs the plume is drawn down into the wake of the
tower and starts below the rim, in the run it rises more steeply and
dissolves earlier. At Gardanne the outside air is close to saturation: from
300 m on the plume holds 0.1 to 0.4 g/kg over hundreds of metres, so a
little less liquid, or a little drier air, ends it much sooner. Counted from
0.3 g/kg instead of 0.1 it ends at 344 m. The photograph is one moment of a
plume in gusts, the run a mean.

**What rising air does.** A plume that climbs 100 m expands and cools by
1 K, also without mixing. The solver now has this work of the pressure
(`energy.pressure_work = "hydrostatic"`, D570). It meets g/c_p in a shaft
of 1000 m: 9.7 K. At Lünen the plume
without it is visible to 152 m instead of 174 m: the warmer plume keeps its
droplets for a shorter time.

**What leaves the tower decides.** Without droplets in the exit air the
plume of Lünen has to make its fog on the particles of the air, and is
visible to 70 m only.

**What was assumed.** The report has no measured liquid at the exit for
these two days, so the cases take values from the same report (1.7 g/kg, the
winter mean of the Neurath tower, and the authors' estimate of 2.9 g/kg),
in droplets of 2 µm median radius. The air above the ground has the
turbulence of a neutral wind over open country. The tower is a closed body:
the air it draws in at its foot is not in the model. A plume counts as
visible from 0.1 g of liquid per kg of air; the second picture shows how
much that choice matters: little at Lünen, a great deal at Gardanne.

**Limits.** One pressure for density and saturation: at 200 m over the rim
the real one is 2.4 % lower. The turbulence model has no production by
buoyancy. The mesh is not the reason for the differences: with 285 296
cells instead of 110 760 the plume of Lünen is visible to 178 m instead of
174 m, and its upper edge stays 22 m too high. The observed outlines are read off printed figures, to about
5 m (Lünen) and 15 m (Gardanne); at Gardanne only points on the edge were
measured.

**Cases:** [`examples/cases/flow/fog_tower_luenen.toml`](../../examples/cases/flow/fog_tower_luenen.toml)
and [`examples/cases/flow/fog_tower_gardanne.toml`](../../examples/cases/flow/fog_tower_gardanne.toml),
meshes by [`examples/meshes/cooling_tower.py`](../../examples/meshes/cooling_tower.py)
(not committed). Everything at once: `python3 tools/check/fog_towers.py`.
**Picture:** `tools/plot/fog_towers.py`. Recipe:
[C12NUM](../recipes/fog.md#fog-towers). Decision D570.
