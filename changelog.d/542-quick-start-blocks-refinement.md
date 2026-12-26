- **Quick start: a mesh of blocks and local refinement**
  ([docs/quickstart.md](docs/quickstart.md)). The heated T-junction on an
  automatic mesh of 27 blocks, and on meshes refined where the pressure
  gradient or the turbulence intensity of a finished run is largest
  (`examples/quickstart/refine.py`). `judge.py` compares them all with a
  reference mesh: refinement halves the temperature error near the branch,
  only the mesh that is finer everywhere also helps further downstream.
