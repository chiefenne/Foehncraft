- **Hexahedral meshes refined where a finished run asks for it**
  (`[mesh.refine]`, first step of L14). The cells with the largest pressure
  gradient, turbulent kinetic energy or any other field of a result file are
  halved, several quantities together within one share of the volume; wall
  cells can keep their height and with it y⁺
  ([gallery 557](docs/gallery/meshes.md#refine-by-result)). The
  [quick start](docs/quickstart.md#8-split-the-hexahedra) has a new step
  with it on the block mesh of the T-junction.
