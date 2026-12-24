# Measured flow of injector nozzles (step 36, stage CV4)

- `winklhofer_throttle_u.csv`: mass flow of the throttle U of Winklhofer,
  Kull, Kelz and Morozov (2001) against the pressure drop, 100 bar
  upstream. Only measured points are kept, not the simulations of the paper
  whose figure they were read from.
- `ecn_nozzles.csv`: mass flow of the ECN nozzle Spray C 210037 (Payri et
  al. 2016) and the coefficients of Spray A 210675 on the ECN page.

The head of each file gives the source. The measured shapes of the ECN
holes (STL, wire frame) are not here: their page states no licence to pass
them on. `examples/meshes/injector_nozzle.py --profile` reads the wire frame
file you download there.
