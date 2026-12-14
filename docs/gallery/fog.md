# Fog in the gas

Part of the [Example gallery](../gallery.md): water droplets that nucleate
and grow in a supersaturated gas, carried by the moments of their size
distribution (QMOM; fog track, `[fog]`, [keys](../cases/flow-keys.md#fog)).

| # | Example | Stage | Feature |
|---|---|---|---|
| 390d | [Fog where warm humid gas mixes with cold air](#fog-mixing) | C2, C4 | `[fog]` in a turbulent flow with the variable density: homogeneous nucleation (Girshick-Chiu, factor 1) on the mixing line of two unsaturated streams, QMOM moments, fog liquid as the species H2O(L), `fog.csv`, the realisable start set of the fog step, BDF1 |
| 407x | [Fog on condensation nuclei](#fog-nuclei) | C5, C6 | `[[fog.nuclei]]`: soluble nuclei activated after κ-Köhler theory, droplets that grow with the water activity of their nucleus, the liquid carried once, nodes that shrink below their critical size fall back, the fog fields first order in time |
| 407y | [Fog nucleating in the fluctuations of turbulent mixing](#fog-turbulence) | C7 | `[fog.turbulence]`: the mixture fraction of two streams and its variance (algebraic or transported), nucleation, the activation of nuclei and the growth of the droplets averaged over a presumed β-PDF, the state of each point on the mixing line through the cell mean |
| 407z | [Fog that absorbs and scatters thermal radiation](#fog-optics) | C9 | `[fog.optics]`: a Lorenz-Mie table of liquid water (Hale & Querry), Planck-mean absorption and scattering of the droplets from the QMOM nodes, Henyey-Greenstein scattering in the Monte Carlo radiation, the droplets added to every grey gas, the derived field `fog-optics` (visible extinction, visibility, liquid content, Sauter diameter), the tool `radiation.mie` |

---

<a id="fog-mixing"></a>
## 390d. Fog where warm humid gas mixes with cold air

<img src="../figures/gallery/fog_humid_plume.png" alt="A round jet of humid air at 90 °C entering cold air at −5 °C from the left, mirrored about its axis, four field panels and a history. Temperature: the hot red core cools to cyan and green within 0.3 m. Saturation ratio: up to about 5 inside the jet behind 0.15 m, near 1 where fog has formed. Fog liquid: up to about 13 g per kg of gas in the mixing layer that starts at the nozzle lip and in the head of the jet, none in the hot core. Mean fog droplet diameter: about 1 to 3 µm in the first fog near the nozzle, about 0.1 µm further on. History: the vapour turned into fog rises to about 0.6 mg/s in the 2° wedge, the number of droplets jumps to about 10¹² in the first steps." width="1200" height="1300">

<img src="../figures/gallery/fog_quench_duct.png" alt="An exhaust duct of 1 m by 0.2 m with hot humid exhaust entering from the left and cold air entering upwards through a slot in the lower wall at the inlet, four field panels and a history. Temperature: the cold air bends into the exhaust and forms a cool region of 20 to 40 °C along the lower wall. Saturation ratio: up to about 5 near the slot and in the newly mixed gas further on, near 1 inside the fog. Fog liquid: a dense fog of up to about 13 g per kg of gas fills the recirculating region behind the slot, a thin fog trails along the mixing layer. Mean fog droplet diameter: about 0.1 to 0.6 µm. History: the vapour turned into fog per second varies about 200 mg/s, the number of droplets reaches about 10¹⁵." width="1200" height="1100">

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
newly mixed gas a little further on is supersaturated up to about 5
before the droplets appear: nucleation is a threshold process. The first
droplets, near the nozzle, grow to 1 to 3 µm; where nucleation is strong,
many droplets share the vapour and stay near 0.1 µm. Homogeneous
nucleation gives about 10¹⁸ to 10¹⁹ droplets per m³, far more and far
smaller than the 10⁹ to 10¹¹ per m³ of fogs on atmospheric nuclei: the
condensation nuclei of real air (heterogeneous nucleation) are not
modelled yet.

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
so liquid and μ₃ no longer drift apart. C6: condensation nuclei, [407x](#fog-nuclei).)*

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
water up long before saturation: at a supersaturation of a few tenths of
a per cent they pass the maximum of their Köhler curve and grow freely.
The plume of `fog_nuclei_plume.toml` shows the difference. Exhaust at
40 °C and 95 % relative humidity mixes into air at 0 °C and 90 %: their
mixing line peaks at a saturation ratio of about 1.9, where the classical
rate is zero (homogeneous nucleation needs about 4 to 8, [390d](#fog-mixing)),
so without nuclei the plume stays clear. With 2·10⁹ soluble nuclei per kg
in the exhaust and 3·10⁸ in the air (`[[fog.nuclei]]`, median dry radius
40 nm, spread 1.8, κ = 0.6 as ammonium sulphate) the nuclei activate in
the mixing layer from about 30 mm on and grow to droplets of 2 to 10 µm,
about 10³ per cm³: the numbers and sizes of real fog, instead of the 10¹²
to 10¹³ per cm³ of 0.1 µm of homogeneous fog.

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
([407y](#fog-turbulence)). No coagulation, settling or wall deposition (C8), no
nuclei scavenged by droplets. μ₃ counts the whole droplet, core included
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

<img src="../figures/gallery/fog_pdf_plume.png" alt="The humid jet of 390d at 90 °C entering air at −5 °C from the left, mirrored about its axis: the upper half of each panel is the run at the cell mean, the lower half the run over a β-PDF of the mixture fraction. Segregation of the mixture fraction: near 1 (yellow) in a thin layer at the nozzle lip, below 0.1 (dark purple) everywhere else, with white contours of the mixture fraction 0.05, 0.14, 0.3 and 0.6. Nucleation rate: white in the upper half (the cell mean nucleates nowhere), a dashed band of orange and yellow cells up to 10¹⁵ per cm³ and second along the cold outer edge of the plume in the lower half. Fog liquid: up to about 12 g per kg in both halves, smooth with the cell mean, mottled and lower (6 to 9 g per kg) in the core of the β-PDF run. Droplets per cubic centimetre: grey 10⁴ to 10⁶ with the cell mean, yellow 10⁸ to 10¹⁰ over the PDF. Mean droplet diameter: yellow and orange 1 to 5 µm with the cell mean, purple and pink 0.04 to 0.7 µm over the PDF. History: the cell mean nucleates in a burst in the first steps and then hardly again, the β-PDF run keeps nucleating 10¹⁰ to 10¹⁴ droplets per second to the end; the vapour turned into fog scatters about 0.5 mg/s in both." width="1200" height="1750">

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

**What the run shows.** With the cell mean the plume nucleates 7.6·10⁸
droplets (in the 2° wedge) in a burst in its first 20 ms and then hardly
again: its first fog keeps every cell below S ≈ 4, short of the rates that
nucleate, and 1.3·10⁸ droplets of 1 to 5 µm (10⁴ to 10⁶ per cm³) fill the
plume at 0.6 s. Over the PDF the cold edge of the mixing layer keeps
nucleating to the end, 10¹⁴ droplets per second at 0.6 s: there a few per
cent of jet gas (ξ = 0.002 to 0.03, −5 to 10 °C) leaves the cell mean
barely supersaturated (S ≈ 1.01 to 2), where the rate at the cell mean is
zero, while its pockets near the peak of the mixing line (S ≈ 8 at a
seventh of jet gas) nucleate up to 10¹⁵ per cm³ and second. The fog then
holds 1.7·10¹² droplets, about 10⁴ times as many, of 0.04 to 0.7 µm
(10⁸ to 10¹⁰ per cm³), the numbers of homogeneous fog, with the same
liquid (0.183 against 0.189 mg in the wedge). At the nozzle lip the gas is
unmixed (segregation near 1, the PDF two peaks at the streams), and the
PDF keeps it from nucleating as its mean state would. The first law
closes to 1.2·10⁻⁵ in both runs, no cell is hotter than the jet, and the
run takes 5.5 minutes against 4.6 with the cell mean.

**How the closure was chosen.** Growth averaged over the PDF as well, with
the droplets the same at every ξ (the uncorrelated closure of
presumed-PDF models of precipitation), was built first and failed: a few
cold pockets of high S drove the condensation of the whole cell, whose
latent heat then warmed every point instead of the pockets. A closed cell
at ξ = 0.35 condensed 27 g/kg in one step of 1 ms and ended 56 K above its
saturation temperature; the plume had a patch near the nozzle 36 K hotter
than the jet itself, with 44 g of liquid per kg. With growth at the cell
mean the same closed cell settles at saturation within 3 K of the cell
mean's temperature, with more than a hundred times the droplets. The
droplets of the pockets join the fog at 1.05 times the critical radius of
the cell mean, a/ln S̄, and only while that is below 0.1 µm (S̄ above about
1.01): nearer saturation it diverges, and so did the water of each new
droplet, which shrank the sub-steps without end in the cold edge (the
capped cell steps fell from 28 747 to 1 820, the cell mean's run has 829).

**What is checked.** The incomplete β-function meets its closed forms to
10⁻¹³, the quadrature keeps the mass and the mean exactly and 95 % of the
variance, and a peak of width 0.02 is integrated within 5 % with 32 bins.
The points of a cell on the mixing line are the adiabatic mixtures of the
streams (1·10⁻⁶ K, vapour to 10⁻¹²). On the warm flank of the mixing line
the PDF nucleates more than 10³ times the cell mean, at the peak of the
rate less. A turbulent duct of hot humid and cold air makes fog over the
PDF with the algebraic and the transported variance and closes the first
law to 2·10⁻⁴.

**What this version does not do.** The droplets grow at the cell mean,
not in their pockets (no moments conditioned on ξ), and a fogged cell
near saturation nucleates no more. Two streams only, the conditional
states on the mixing line through the cell mean, RANS only. No measured
fog in turbulent mixing compared yet. The dense fog of the PDF run
mottles the core of the plume from cell to cell (S 0.99 to 1.3, the fog
liquid of neighbours 0.66 g/kg apart against 0.12 with the cell mean):
10¹⁵ droplets per m³ relax in microseconds, and the fog's sources of a
1 ms step lag the transport (the first-order split of C5), not the PDF.
The plume of 390d itself no longer makes the 10¹² droplets its entry
describes: since C5 the cell-mean run keeps its burst of 10⁸.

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

<img src="../figures/gallery/fog_optics_duct.png" alt="The exhaust duct of 390d, 1 m by 0.2 m, with hot humid exhaust entering from the left, cold air rising through a slot in the floor at the inlet and a ceiling at 200 °C, five field panels and a profile. Fog liquid: up to about 12 g per cubic metre in a cream-coloured dome behind the slot that reaches 0.15 m high and ends at 0.55 m, a thinner pink fog trails along the floor to the outlet. Sauter diameter of the droplets: 0.1 to 0.3 µm, smallest (purple) in the young fog near the slot, yellow at the outlet. Visibility in green light: 10 to 20 cm (dark blue) in the dense fog, about 1 m (grey) in the thin fog, yellow (100 m, clear) above. Droplet absorption coefficient: up to about 2 per metre in the dense fog. Temperature: 15 to 30 °C (blue) in the fog, 90 °C (yellow) in the exhaust, red near the hot ceiling. Profile: the radiation the floor absorbs along x, about 1600 W/m² under the dense fog with the fog in the radiation against 1800 to 2300 W/m² with the fog transparent, the two curves meet beyond 0.8 m." width="1200" height="1500">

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

**What the run shows.** The fog behind the slot holds up to 12.5 g of
water per m³ in droplets of 0.1 to 0.3 µm (Sauter diameter; the median
0.18 µm), an absorption coefficient of up to 1.8 per metre and a visible
extinction of up to 22 per metre: one sees 17 cm into it. Droplets that
small absorb about 0.15 m² per gram of water and hardly scatter thermal
radiation (scattering coefficient below 10⁻³ per metre, asymmetry factor
near 0); in visible light they scatter strongly (the peak of Q_ext at
0.55 µm). The fog takes 31 W (per 0.1 m of depth) of the ceiling's
radiation and shields the floor below it: the floor absorbs 93 W against
107 W with the fog transparent (`--set fog.optics.radiation=false`), 12 %
less, under the dense fog 1600 against 2200 W/m². The cold fog draws more
from the ceiling (169 against 156 W), and the insulated floor settles 7 K
cooler (91 against 98 °C). The ledger of the bundles closes, the first law
of the run closes to 2.3·10⁻⁴ in both runs, and the run takes 1 minute 33 seconds, the
radiation 28 against 16 s of it.

**Why the liquid decides the number.** In the first build the droplets
came from the moments alone, and in the cells of the fog front the moments
had drifted far from the conserved liquid (one cell carried 710 g/m³ in
μ₃ against 3.5 g/m³ of H2O(L), the drift C5 found). The fog came out
nearly black (κ up to 107 per metre, 6 m² per gram), and the radiation it
absorbed re-evaporated so much fog that the capped cell steps rose from
748 to 39 318. The optics now take the sizes from the moments and the
number from the liquid ρY_L, which the fog step conserves; κ then stays
below 2 per metre and the capped cell steps fall to 560.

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
Henyey-Greenstein phase function, not the Mie phase function. Scattering
runs on the CPU threads only (a GPU device refuses it). Water only; the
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
