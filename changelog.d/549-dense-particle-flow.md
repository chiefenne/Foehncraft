- **Dense particle flow: fluid beds (MP-PIC; sugar drying, variant B).**
  `[spray.dense]` lets the parcels of a spray fill a good part of the room:
  the gas flows through what they leave, with the drag (Gidaspow, Wen-Yu,
  Beetstra, Ergun) and the heat and vapour transfer (Gunn) of a crowd; a
  particle stress keeps them below close packing and collisions damp their
  velocities. `[[spray.fill]]` lays a bed in at the start. New cases
  `spray_fluidisation.toml` (pressure drop of a bed of glass beads) and
  `spray_sugar_fluid_bed.toml` (a sugar fluid bed dryer-cooler), one check
  command (`tools/check/sugar_fluid_bed.py`).
- **Fixed: `t_mean_k` in `spray.csv` of wet solids** divided their enthalpy
  by the specific heat of the liquid (98 K for sugar at 330 K); it is now
  the mean temperature of the parcels.
