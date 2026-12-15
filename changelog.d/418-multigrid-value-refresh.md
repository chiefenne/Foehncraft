- **Multigrid setup: keep the structure, refresh the values (stage A of
  the GPU multigrid setup plan).** With `[solver] multigrid_refresh =
  "values"` a multigrid setup of a matrix with the same pattern keeps the
  strong connections, the aggregates or the C/F splitting and the patterns
  of every product of the last full setup, and recomputes only the values
  (prolongator, restriction, Galerkin products on known patterns, λ_max
  from warm-started power iterations, the coarsest inverse). A full setup
  follows a new pattern, a drift of the strong connections beyond 5 % or a
  failed coarsest level. The default `"full"` gives bit for bit what 2.2.0
  gives. On 4 CPU threads the setup of a run takes 1.42 times less time on
  the cavity of 970 k polyhedra, 1.82 times less on the cylinder and 1.48
  times less on the laptop heat pipe, whose energy setups are now booked
  in the "Multigrid setup" row (before: "Passive scalars"); the report
  says how many setups were refreshes. Run to convergence, the heat pipe
  needs the same 405 outer iterations and gives the same thermal
  resistance with its setup 1.6 times shorter, but the coupled solver's
  pressure needs about 16 % more CG iterations with the kept aggregates,
  so on 4 CPU threads the whole run is about even (−5 % and +11 % in two
  pairs of runs); the GPU run decides the default. With `values`
  results agree with a full setup to the solver tolerance, and a restart
  does not continue bit for bit. Check: `python3 tools/check/multigrid_value_refresh.py`
  (`--gpu`, which now, like `multigrid_setup_speed.py`, names the GPU
  that CUDA_VISIBLE_DEVICES selects). Gallery 418, recipe 418, D498.
