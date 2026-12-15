- **A body moved by the flow (relief valve stage RV2, L52; MS1 and MS3 in
  part).** The body of RV1 (seat, stop, spring law, impacts) goes into a
  flow case: `[[bodies]] boundary` names its wall, `[mesh_motion] body`
  lets it move the mesh. The pressure and shear of the gas on its faces
  drive it, coupled explicitly (the force of the step before; a body
  lighter than the fluid it moves is refused, MOV010, and warned about,
  MOV011). The mesh follows by morphing with a rigid zone (`morphing =
  "harmonic"`, `"distance"` or `"idw"`, `rigid`), compared on the blowdown
  mesh at the stop; walls hold their nodes, symmetry planes let them slide.
  `[[mesh_motion.seal]]` makes interior faces walls while the body sits on
  its seat (no flux, the cells across left out of each other's
  least-squares gradients, exact for linear fields). New
  `body_<name>.csv`, the body's summary in `result.json`, its events in
  the log, its state in the restart file (a run continues bit for bit).
  Case `flow/relief_valve_cold_blowdown.toml`: a 1.8 bar box vents through
  a relief plate that lifts 27 mm, reseats at 28.8 ms and simmers at its
  set pressure, inside the band of an own 0D model
  (`tools/plot/relief_valve_0d.py`); a demonstration, not validated.
  Gallery and recipe 419, check `tools/check/relief_valve_flow.py`. One
  body that translates, one rank, the CPU.
- **Lint findings of the newest Rust fixed** in tests of the radiation and
  particle crates (needless range loops).
