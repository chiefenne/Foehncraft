- **Thick liquids as particles slide along walls (D687, step 42).**
  `[wall.slip] friction = β` lets the liquid slide along a wall against the
  stress τ = β s, on walls that stand, move or turn. Viscosity and friction
  are one implicit step; `sph.csv` has the wetted area, the slip speed, the
  friction and its heat for every wall. New check `tools/check/sph_slip.py`,
  cases `rotating_cylinders_slip.toml` and `paste_slides_down.toml`, gallery
  and recipe 687. On the CPU so far; new diagnostic `SPH008`.
