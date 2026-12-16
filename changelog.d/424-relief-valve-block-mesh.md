- **The relief valve on a block grid (relief valve block-mesh plan,
  stages BV2 and BV3).** `[mesh.block]` builds the 2D block grid of
  KoflCraft's shared crate `block-smoother` (template `valve-section`:
  a container section with a relief plate on a roof vent, 20 blocks,
  graded conforming cells of 0.5 mm at the four gap corners), extruded
  into one layer. With `[mesh_motion] grid = "block"` the grid follows
  the plate with one topology for the whole run, without remeshing: the
  transfinite interpolation every step and the variational smoother
  (Garanzha et al. 2021) every `smooth_lift` of lift (default 0.5 mm), or
  at once when a cell corner gets poor; with `slide` (default) the roof
  top, the vent's side walls and the plate's underside slide, and the
  walls keep their physical velocity. Restart files carry the smoothed
  grid; a restart goes on bit for bit. Cases
  `flow/relief_valve_block_blowdown.toml` and
  `flow/hydrogen_container_relief_valve_block.toml`, check
  `tools/check/relief_valve_block_mesh.py`.
- **Fix: a closed seal with the Gauss pressure gradient.** The
  cell-quality remediation switches the pressure gradient to Gauss on
  skewed faces; its weights still saw the pressure across a closed relief
  valve seal and drove a jet of Mach 1.2 along the closed gap. The Gauss
  gradient now leaves the seal faces out as the least squares do, and
  `MOV010` no longer refuses the Gauss gradient with a seal.
- **Relief valve gap mesh and log columns (relief valve plan).** Flow: new `[[mesh_motion.pin]]` key (box of nodes that never move) for the morphing of a body in a flow; the container relief valve case pins its vent plane and uses a six-cell gap with graded layers and `rigid = 0`.
  Flow: `[log] columns` takes `mass_imbalance` (net mass flow out of a cell) and `k` with `min.` and `max.` (value and cell). The VTKHDF result files carry the 3-component array `velocity` next to `velocity_x`, `_y`, `_z` and `speed`, so ParaView shows the vector and its magnitude.
- **Fix: the training-data export with the velocity vector.** The field
  list of a VTKHDF file (`post.dataset`, start-from fields, corrections)
  skips arrays of several components per cell, such as the new
  3-component `velocity`; their `_x`, `_y`, `_z` arrays stay.
