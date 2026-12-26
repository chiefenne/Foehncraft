- **Dense sprays: the liquid takes its room from the gas, and the exchange
  spreads over a sphere (Spray A, SA4 part 2, D316).** `[spray.coupling]
  spreading_radius` averages the gas a parcel sees and spreads its momentum,
  heat and vapour over the cells within a fixed radius, so the coupling does
  not follow the cell size; `liquid_volume = "displaces-gas"` solves the gas
  equations for the gas share of each cell. New case `spray_a_dense.toml`
  with both and with drop collisions, one check command
  (`tools/check/spray_dense.py`).
- **Fixed: the gas stayed too hot with the Peng-Robinson droplet surface.**
  With `[spray.evaporation] equilibrium = "peng-robinson"` the gas booked the
  enthalpy of its vapour with the latent heat of the surface at the gas
  temperature, zero above the critical mixing temperature (651 K at 6 MPa).
  A box where all of the fuel evaporates ended at 847.5 K, now at 828.4 K as
  with Raoult's law. Runs with that surface change: cooler gas, slower
  evaporation, longer liquid lengths.
- **Fixed: a mass source in a gas at rest was reported as a divergence**
  when nothing flows in the first step (the continuity residual overflowed).
