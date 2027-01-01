- **Flow laws of pastes (D676, step 41).** `[materials.<name>.rheology]` has
  Casson's law (`model = "casson"`, `yield_stress`, `plastic_viscosity`), and
  `cross` takes the viscosity at high shear rates, `infinite_shear`; both also
  for a phase of `[vof]` and for particles. `[analytic] type = "law-slit"` is
  the exact slit profile of any law. Herschel-Bulkley, Casson, Cross and
  Carreau-Yasuda lie on it at second order, and a dab of thermal paste pressed
  from 0.4 to 0.2 mm takes the force of a thin layer with a yield stress
  within 2.2 %. New check `tools/check/paste.py`, cases `paste_slit.toml`,
  `paste_press.toml` and `paste_under_oil.toml`, gallery and recipe 676. The
  paste sticks to the walls: wall slip is the next step.
