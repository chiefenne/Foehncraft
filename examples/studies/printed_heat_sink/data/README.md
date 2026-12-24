# A printed heat sink in an air duct: measured thermal resistance and air speed

`park2025_measured.csv` holds the measurements of two heat sinks of printed
AlSi10Mg, 20 x 20 mm with fins 7 mm tall on a base 2 mm thick, in an air
duct 7 mm high and 20 mm wide: an array of rectangular pins (eight rows of
six pins 2.3 x 1 mm, the "conventional" sink of the source) and a sink
whose fin plan came out of a two-dimensional topology optimisation. Source:

J. Park, H. Yu, K. M. Bang, W. Kim, H. Jin, *Additive-manufactured
topology-optimized heat sinks for enhancing thermoelectric generator
conversion efficiency*, engrXiv preprint 4142 (2025),
https://doi.org/10.31224/4142, licence CC BY 4.0; published in Energy
(2025), https://doi.org/10.1016/j.energy.2025.135127.

The source gives its measurements as charts only. The values here were
read from the charts of the preprint, rendered at 400 dpi: figure 8c (the
thermal resistance, experiment) and figure 7a (the average air speed,
experiment). The axes were calibrated on their tick marks; one pixel is
0.011 K/W and 0.008 m/s, and the centre of a marker is found to about one
pixel. The charts carry error bars, the text states no uncertainty.

| Column | Content |
|---|---|
| `pressure_drop_Pa` | static pressure drop across the test section, set by the blower (Pa) |
| `R_th_pins_K_W` | thermal resistance of the pin array (K/W) |
| `R_th_optimised_K_W` | thermal resistance of the optimised sink (K/W) |
| `V_avg_pins_m_s`, `V_avg_optimised_m_s` | average air speed in the duct before the sink, as the source derives it (m/s) |

How the source measured (its section 3):

- The thermal resistance is R_th = (T_sink − T_amb)/Q_sink. T_sink is a
  thermocouple on the side of the thermoelectric generator that carries
  the sink, so it holds the layer of thermal grease between the two;
  T_amb = 20 °C; Q_sink is the heater power less the loss through the
  insulating block and the electric power, 7 to 10 W. The hot side of the
  generator is held at 150 °C.
- The air is drawn by a blower through a duct 500 mm long before the sink
  and 250 mm behind it.
- The air speed is not measured as a flow rate. A pitot tube before the
  test section gives the largest speed V_max, and the source converts it
  with a power-law profile of exponent 1/7 in both directions of the duct:
  V_avg = 0.850 V_max. That profile belongs to a turbulent flow. For the
  developed laminar flow that the source assumes in its 7 x 20 mm duct,
  the mean is 0.532 of the largest speed (the series solution of the
  rectangular duct), so the true mean speed lies between 0.63 of the
  published one (developed) and 1.18 of it (a flat profile). The duct
  Reynolds numbers are 800 to 3 300 and the duct is 48 hydraulic diameters
  long, so the profile is between the two. This remark is ours, not the
  source's. Compare the thermal resistance over the pressure drop, which
  does not need the speed. In the runs of gallery 511 the mean speed of
  the pin array at the measured pressure drops is within 5 % of the
  published one, that of the optimised sink 15 to 25 % above it.
- The text of the source gives the gain of the optimised sink at 12 Pa as
  33.5 %, the label in its chart as 32.7 %; the values read here give
  33.4 %.

The plan of the optimised fins is in
`examples/meshes/printed_heat_sink_layout.json`, traced from figure 4a of
the same preprint (the 0.5 level of the published design field); the mesh
script `examples/meshes/printed_heat_sink.py` builds both sinks. The cases
are `examples/cases/flow/cht_printed_heat_sink_pins.toml` and
`cht_printed_heat_sink_optimised.toml`; `compare.py` in the folder above
sets runs of them against this table.
