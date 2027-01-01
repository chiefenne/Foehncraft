- **Nozzles for the particle solver (D666, step 42 stage PO2).** `[[nozzle]]`
  in a particle case pours a liquid: a round opening or a slot, single or in
  a row, a ring or a grid, with a flow over time, at rest or moving on a
  path. The mass is exact to a layer of particles, and `sph.csv` and the
  result tell what was poured, what was asked for and what left the domain.
  New check `tools/check/sph_nozzles.py`, cases `falling_jet.toml` and
  `pour_row_on_plate.toml`, gallery and recipe 666. The same nozzles run on
  the GPU kernels, which so far have run on CPU threads only. This is the
  first stage of pouring concrete, honey and other thick liquids.
