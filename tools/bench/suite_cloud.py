#!/usr/bin/env python3
"""The benchmark suite on a cloud GPU (Google Colab, Kaggle, any Linux
machine with an NVIDIA GPU of compute capability 7.0 or newer and its
driver). Run from the repository root:

    python3 -m tools.bench.suite_cloud [--quick] [--submitter NAME]

Installs Rust if needed, builds the PTX kernels for the GPU found and the CLI
with the `cuda` feature, then runs `foehn bench suite` three times:

1. CPU, 0.1M and 0.4M cells, 10 iterations, recording the check values
   (references of this machine only);
2. GPU on the same sizes against those references: the GPU must reproduce the
   CPU kinetic energy within the tolerance (this is the check of the
   tolerance 1e-6 on a GPU);
3. GPU on the ladder 0.1M to 100M cells (stops at the memory of the GPU),
   10 iterations, all four suite cases, recording its own references;
4. GPU radiation ray sweep: the concentric pipes without radiation and with
   100000, 1M and 10M rays per call (the "Radiation cost" table).

The reports are `output/bench-colab/` (one bench.json per run) and the table
printed at the end. Takes about 20 to 30 minutes on a free Colab T4.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

from tools.bench import cloud
from tools.bench.results_table import load, render

OUT = cloud.ROOT / "output" / "bench-colab"


def gpu_info() -> tuple[str, float]:
    q = subprocess.run(
        ["nvidia-smi", "--query-gpu=name,memory.total", "--format=csv,noheader,nounits"],
        capture_output=True, text=True, check=True,
    ).stdout.splitlines()[0]
    name, mib = [x.strip() for x in q.split(",")]
    return name, float(mib) / 1024.0


def memory_type(name: str) -> str | None:
    """Memory type of well-known NVIDIA data-centre GPUs (not detectable)."""
    for key, kind in (("H200", "HBM3e"), ("H100", "HBM3"), ("A100", "HBM2e"),
                      ("V100", "HBM2"), ("T4", "GDDR6"), ("L4", "GDDR6"),
                      ("A10", "GDDR6")):
        if key in name:
            return kind
    return None


def suite(*args: str) -> int:
    return cloud.sh([str(cloud.FOEHN), "bench", "suite", *args], check=False)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="ladder up to 6.4M cells only")
    ap.add_argument("--submitter", default=None)
    ap.add_argument("--memory-gib", type=float, default=None,
                    help="host memory limit of the ladder (default 85 %% of the installed memory; "
                         "the estimate is about twice the measured peak)")
    a = ap.parse_args()
    cc = cloud.gpu()
    name, gib = gpu_info()
    cloud.rust()
    cloud.cuda_paths()
    cloud.kernels(cc)
    cloud.cli("cuda")
    mem_type = memory_type(name)
    extra = ["--submitter", a.submitter] if a.submitter else []
    if a.memory_gib:
        extra += ["--memory-gib", str(a.memory_gib)]
    gextra = ["--gpu-name", name, "--gpu-memory-gib", f"{gib:.1f}"] + (["--gpu-memory-type", mem_type] if mem_type else [])
    small = ["--sizes", "100000,400000", "--iterations", "10"]
    ladder = ["--iterations", "10"]
    if a.quick:
        ladder += ["--sizes", "100000,400000,1600000,6400000"]
    status = 0
    print("== 1. CPU reference (this machine)", flush=True)
    status |= suite(*small, "--backend", "cpu", "--record-reference",
                    "--references", str(OUT / "ref_cpu.json"), "--out", str(OUT / "cpu"), *extra)
    print("== 2. GPU against the CPU references", flush=True)
    status |= suite(*small, "--backend", "cuda", "--references", str(OUT / "ref_cpu.json"),
                    "--out", str(OUT / "gpu-check"), *gextra, *extra)
    print("== 3. GPU size ladder", flush=True)
    status |= suite(*ladder, "--backend", "cuda", "--record-reference",
                    "--references", str(OUT / "ref_gpu.json"), "--out", str(OUT / "gpu-ladder"),
                    *gextra, *extra)
    print("== 4. Radiation ray sweep on the GPU", flush=True)
    status |= suite("--cases", "cht-pipes,cht-pipes-radiation", "--sizes", "100000",
                    "--iterations", "10", "--bundles", "100000,1000000,10000000",
                    "--backend", "cuda", "--record-reference",
                    "--references", str(OUT / "ref_rays.json"), "--out", str(OUT / "gpu-rays"),
                    *gextra, *extra)
    runs, errors = load(OUT.glob("*/bench-*.json"))
    print("\n== Results (copy everything below into the project thread)\n")
    print("\n".join(errors))
    page = render(runs)
    (OUT / "results.md").write_text(page)
    print(page)
    print("GPU check against CPU: " + ("passed" if status == 0 else "FAILED or runs failed: see above"))
    return 1 if status else 0


if __name__ == "__main__":
    sys.exit(main())
