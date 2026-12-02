# Fog in the gas

Part of the [Example gallery](../gallery.md): water droplets that nucleate
and grow in a supersaturated gas, carried by the moments of their size
distribution (QMOM; fog track, `[fog]`, [keys](../cases/flow-keys.md#fog)).

| # | Example | Stage | Feature |
|---|---|---|---|
| 390c | [Fog where warm humid gas mixes with cold air](#fog-mixing) | C2, C4 | `[fog]` in a turbulent flow with the variable density: homogeneous nucleation (Girshick-Chiu, factor 1) on the mixing line of two unsaturated streams, QMOM moments, fog liquid as the species H2O(L), `fog.csv`, the realisable start set of the fog step, BDF1 |

---

<a id="fog-mixing"></a>
## 390c. Fog where warm humid gas mixes with cold air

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

**What this version does not do.** No condensation nuclei (heterogeneous
nucleation), no coagulation, no slip or settling of the fog droplets, no
handover of large drops to spray parcels (fog track C3). The fog liquid
and μ₃ are transported apart and can drift by a few per cent; at the thin
edge of a fog a cell can keep liquid while its moments say "no droplets"
(white in the size panel). A spray condenser (cold spray in steam-rich
air) reaches only S ≈ 2 in the cell mean, too little for homogeneous
nucleation: its fog needs the nuclei.

```bash
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/fog_humid_plume.toml --out output/fog_humid_plume
target/release/foehn flow examples/cases/flow/fog_quench_duct.toml --out output/fog_quench_duct
pip install matplotlib h5py numpy
python3 -m tools.plot.fog_fields docs/figures/gallery output/fog_humid_plume output/fog_quench_duct
```

Recipe: [390c](../recipes/fog.md#fog-mixing). Cases:
[case catalogue](../cases/flow.md).
