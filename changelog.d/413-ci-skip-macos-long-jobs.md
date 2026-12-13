- **Changed: CI skips the long-running macOS jobs (#413).** The macOS test
  halves, the macOS MPI job and the macOS debug-assertion job no longer run in
  the PR gate, on main or in the full tier; their last runs hit GitHub's 6 h
  job limit while compiling (the xtask dev tool is also left out of the test
  build). The macOS quick cases still run. Linux and Windows are unchanged,
  and the Linux test shards cap cargo at two build jobs with a swap file.
