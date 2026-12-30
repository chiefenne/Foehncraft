- **Hexahedra can be split again.** `[mesh.refine]` and `[immersed.refine]`,
  removed in 2.4.4, are back as they were in 2.4.3, and the example cases
  that use them with them. `keep_height` of `[mesh.refine]` stays removed; a
  case file that holds it is refused with a hint. To leave the cells on a
  wall whole for wall functions, name the wall in `keep` with a distance that
  covers as many cells as `levels`
  ([recipe 557](docs/recipes/meshes.md#refine-by-result)): with split wall
  cells the steady run of the quick start junction did not converge. The
  quick start does so in its step 12 and has new numbers there. Against its
  reference mesh the split block meshes come no closer than the blocks
  themselves; the page says what is open. The two ways of 2.4.4 stay: a
  new KoflCraft mesh from a finished run (quick start, step 11) and a box
  mesh that is fine at the body from the start
  ([recipe 656](docs/recipes/immersed.md#graded-box), case
  `immersed_graded_cylinder_re20.toml`).
