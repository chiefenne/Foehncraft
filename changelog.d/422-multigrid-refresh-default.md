- **Multigrid value refresh is the default; restarts continue bit for bit
  with it (D498 stage A).** `[solver] multigrid_refresh` now defaults to
  `"values"`: a setup of a matrix with the same pattern keeps the
  structure of the last full setup and refreshes the values; `"full"`
  gives the results of 2.2. On an RTX 2080 the laptop heat pipe to
  convergence runs 32 % faster per cell (multigrid setup 159 → 85 s, the
  same 405 outer iterations), the cylinder 16 % and the cavity 5 %. A
  refresh now depends only on the last full setup and the new matrix, so
  restart files (datasets `multigrid_seeds`, `multigrid_<device>_<slot>_*`),
  session snapshots and adjoint checkpoints keep each slot's settings and
  full-setup matrix, and a restart continues bit for bit, on one rank or
  on ranks (a restart mapped to another cell order rebuilds the
  structure). Check: `python3 tools/check/multigrid_value_refresh.py`, which
  now also restarts a conjugate case and the cylinder. Gallery 418, recipe
  418, D498.
