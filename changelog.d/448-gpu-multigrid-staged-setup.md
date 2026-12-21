- **The multigrid full setup runs on the GPU in the kept-structure form
  (D498 stage C).** On `--backend cuda` or `hip` the host finds the
  structure of each level (strong connections, greedy aggregates or the
  C/F split, symbolic patterns of P, R and R A P) and the device computes
  its values with the refresh entries of stage B; a refresh that drifts
  on a coarse level keeps the levels above it and rebuilds only the ones
  below (partial rebuild), and restart files keep the partial rebuilds.
  Hierarchies equal the host setup up to rounding; the CPU keeps the bits
  of main. The GPU setup timer now waits for the queue, and the run
  report and `flow.json` give the setup seconds per equation.
  `FOEHNCRAFT_MULTIGRID_SETUP_ON_HOST=1` restores stage B setups. Check:
  `python3 tools/check/gpu_multigrid_staged.py` (`--gpu` on an NVIDIA
  GPU). Gallery 448, recipe 448, D498.
