# Fog in the gas

Part of the [Example gallery](../gallery.md): water droplets that nucleate
and grow in a supersaturated gas, carried by the moments of their size
distribution (QMOM; fog track, `[fog]`, [keys](../cases/flow-keys.md#fog)).

| # | Example | Stage | Feature |
|---|---|---|---|
| 390d | [Fog where warm humid gas mixes with cold air](#fog-mixing) | C2, C4 | `[fog]` in a turbulent flow with the variable density: homogeneous nucleation (Girshick-Chiu, factor 1) on the mixing line of two unsaturated streams, QMOM moments, fog liquid as the species H2O(L), `fog.csv`, the realisable start set of the fog step, BDF1 |
| 407x | [Fog on condensation nuclei](#fog-nuclei) | C5, C6 | `[[fog.nuclei]]`: soluble nuclei activated after κ-Köhler theory, droplets that grow with the water activity of their nucleus, the liquid carried once, nodes that shrink below their critical size fall back, the fog fields first order in time |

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
nucleation see the cell mean of the saturation, not its fluctuations in
the turbulent mixing layer (fog track C7, a presumed β-PDF over the
mixture fraction). No coagulation, settling or wall deposition (C8), no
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
