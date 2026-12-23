- **Coupled radiation measured on a GPU.** On an RTX 2080 nine meshes give the
  same bits as the bundles on the CPU threads; the radiation calls are 2.6 to
  3.3x faster on 256 000 cells and mostly slower below 10 000 cells, where
  `[radiation] device = "cpu"` is the better choice.
