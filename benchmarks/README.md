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

Status: format only (benchmark suite step B1). The `foehn bench suite` command
that writes these files follows in B2.
