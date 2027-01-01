- **Nozzles inside the mesh of the volume of fluid (D678, step 42 stage
  PO5).** `[[vof.nozzle]]` pours a liquid out of round or slot nozzles that
  stand in the mesh, in any direction and also on a path; the poured volume
  is the integral of the flow on any mesh (`vof.csv`: `poured`,
  `in_nozzles`). Pour files use it, so the volume of fluid takes tilted and
  moving nozzles at different heights. New check `tools/check/vof_nozzles.py`,
  cases `vof_thick_sheet.toml`, `vof_moving_slot.toml` and
  `vof_thick_drop.toml`, gallery and recipe 678. With `[vof] full_stress`
  the air beside a thick liquid no longer speeds itself up on cut cells: the
  transposed stress of a face takes its gradients weighted by the densities.
