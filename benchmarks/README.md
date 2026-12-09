# Benchmark results

One `bench.json` per run goes into `benchmarks/results/` (format
`foehncraft.bench-result`, version 1, defined in
`crates/foehncraft-bench/src/result.rs`). The results table in
`docs/benchmarks/` is generated from these files; send yours in by pull
request. A file holds hardware, operating system, code version, case, size and
metrics. The `submitter` field is optional; nothing personal is recorded
beyond what you write there. Runs whose check value did not match are marked
`invalid` and are not ranked; sizes that did not fit in memory are recorded as
`out_of_memory`.

## Running the suite

```
foehn bench suite --record-reference      # on the reference machine, once
foehn bench suite --submitter "your name" # everywhere else (name optional)
```

Cases: `channel` (steady k-omega SST channel, 3D box), `cavity` (transient
lid-driven cavity, 3D box), `cht-pipes` (conjugate heat transfer in two
concentric pipes, periodic wedge module) and `cht-pipes-radiation` (the same
with Monte Carlo radiation across the air gap; the time difference is the cost
of radiation), on 0.1M, 0.4M, 1.6M, 6.4M, 25M and 100M cells
(`--sizes`), with 100 iterations or 20 time steps (`--iterations`). A case
stops at the first size whose estimated memory exceeds 85 % of the installed
memory (`--memory-gib`; `--gpu-memory-gib` with `--backend cuda`) and is
recorded as `out_of_memory`. The check is the total kinetic energy (for `cht-pipes` the norm
of the first-law terms of the domain, for `cht-pipes-radiation` the radiation
term alone) after the
fixed count against `benchmarks/references.json` (relative tolerance 1e-6,
`--tolerance`); a run with no reference, or a mismatch, is not ranked. One
`bench-<case>-<cells>.json` per run is written to `output/bench-suite/`; copy
the files into `benchmarks/results/` and open a pull request.

The same function is the tool `bench.suite` (also in `foehn mcp`).

## What the rays cost

To see how the number of Monte Carlo rays (bundles) slows the calculation, run
the pipes without radiation and with a sweep of the ray count on the same mesh:

```
foehn bench suite --cases cht-pipes,cht-pipes-radiation --sizes 100000 \
  --bundles 100000,1000000,10000000
```

Each radiation file records `bundles` and `radiation_interval`; the generated
table has a section "Radiation cost" with the overhead per iteration against
the run without radiation and the microseconds per bundle.

## The results table

`python -m tools.bench.results_table` rebuilds
[`docs/benchmarks/results.md`](../docs/benchmarks/results.md) from
`benchmarks/results/*.json` (`--check` fails when the page is stale,
`--validate FILE...` checks files only). Only `ok` runs are ranked.
