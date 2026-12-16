- **The multigrid value refresh runs as GPU kernels; the matrix stays on
  the device (D498 stage B).** The refresh of `[solver] multigrid_refresh
  = "values"` (the default) is now 18 single-source kernel entries in
  `foehncraft_kernels::amg_refresh` (row gathers on the known product
  patterns, Gershgorin bound, power iterations with fixed block sums), run
  by the CPU on the host and by CUDA and HIP on the GPU. A GPU executor
  uploads each slot's refresh plan once, gathers the fine values from the
  assembled matrix and fills the stored hierarchy in place; only the
  coarsest inverse is formed on the host. The refresh on the device gives
  the bits of the same refresh on the host; against 2.2 with `values` the
  λ_max estimates now sum in blocks instead of exactly, so runs differ at
  rounding (`full` still gives the results of 2.2). The run report counts
  the refreshes made on the device. Check:
  `python3 tools/check/gpu_multigrid_refresh.py` (`--gpu` on an NVIDIA
  GPU). Gallery 423, recipe 423, D498.
