- **The host loops of the heat pipe on the device (D498 stage D).** The
  sink of the wicks and the comparison of the coupled solver's matrices
  with those of their multigrid hierarchies run as kernels, the interfaces
  between regions and the phase change copy only their own cells and
  faces, the loops left on the host use all threads, and the nearest wick
  surface is found by a k-d tree. The laptop heat pipe copies 67 instead
  of 151 MB per iteration, and 20 iterations take 41 instead of 60 s on 4
  CPU threads (15 s of it the search at the start); results bit for bit
  the same. The gain on a GPU is not measured yet. Check:
  `python3 tools/check/gpu_heat_pipe_loops.py` (`--gpu` on an NVIDIA GPU).
  Gallery 464, recipe 464, D498.
