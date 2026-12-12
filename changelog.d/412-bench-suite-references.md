- **Fixed: `foehn bench suite` failed on every fresh install (#411).** The
  reference table `benchmarks/references.json` was missing; it is now in the
  repository (0.1M, 0.4M and 1.6M cells, all four cases) and built into the
  program, so an installed `foehn` needs no source tree. A run without a
  reference gets the new status `no_reference`: it is timed and not ranked, it
  is no failed check, and the larger sizes still run; its result file no
  longer carries its own check value as the reference. A table named with
  `--references` that is missing or cannot be read is an error, and a mismatch
  now says by how much.
