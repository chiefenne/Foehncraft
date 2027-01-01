- **Temperature of the particles (D674, step 42 stage PO4).** `[energy]`
  gives every particle a temperature: conduction, walls with a temperature, a
  heat flux or a heat transfer coefficient, air and heat radiation at the
  free surface, and the heat of the friction. A flow law follows it, so hot
  honey stiffens on a cold plate. `sph.csv` has the lowest, mean and highest
  temperature and the heat flows, the particle files the field
  `temperature`. New check `tools/check/sph_heat.py`, cases
  `rotating_cylinders_hot.toml` and `honey_on_cold_plate.toml`, gallery and
  recipe 674. On the CPU, with constant density.
