- **Faster multigrid setup on the host, the same bits (stage A0 of the
  GPU multigrid setup plan).** The hierarchies of the aggregation and the
  reduction multigrid are built in parallel where 2.2.0 built them row by
  row: the eigenvalue estimate of the smoother with exact dot products, the
  strength, prolongator and coarse matrices as flat rows, the SELL-C-σ copy
  of each level. Every hierarchy, and so every result, is bit for bit that
  of 2.2.0 (a unit test builds three hierarchies both ways and compares
  them; the cavity, cylinder and heat pipe runs compare equal in every
  output file). On 4 CPU threads the setup of a run takes 1.42 times less
  time on the cavity of 970 k polyhedra, 2.10 times less on the cylinder
  and 1.27 times less on the laptop heat pipe. The setup now uses the
  run's own threads (`--threads`); before, it used every core. The GPU
  backends copy the matrix from the device once per setup instead of
  twice. Check: `python3 tools/check/multigrid_setup_speed.py` (`--gpu`
  on a machine with an NVIDIA GPU). Gallery 416, recipe 416, D498.
