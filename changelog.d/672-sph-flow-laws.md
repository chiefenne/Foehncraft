- **Flow laws for the particle solver (D672, step 42 stage PO3).**
  `[fluid.rheology]` gives the particles the laws of the finite volumes:
  power law, Cross, Carreau-Yasuda, and Herschel-Bulkley with a yield stress,
  as pastes and concrete have. `sph.viscous = "implicit"`, the default with a
  law, keeps the time step free of the viscosity. The particle files have
  the fields `viscosity` and `shear_rate`. New check
  `tools/check/sph_flow_laws.py`, cases `rotating_cylinders_paste.toml` and
  `paste_heap.toml`, gallery and recipe 672. On the CPU so far; not for
  particles inside a finite-volume flow.
