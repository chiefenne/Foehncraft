"""Builds docs/benchmarks/results.md from benchmarks/results/*.json.

    python -m tools.bench.results_table            # write the page
    python -m tools.bench.results_table --check    # fail if the page is stale
    python -m tools.bench.results_table --validate FILE...   # check files only

One file per run (format `foehncraft.bench-result`, version 1; see
benchmarks/README.md). Only `ok` runs are ranked; `out_of_memory` runs are
listed as the size limit of a machine; `invalid`, `no_reference` and
`failed` runs are counted but not shown. The rules mirror crates/foehncraft-bench/src/result.rs.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "benchmarks" / "results"
PAGE = ROOT / "docs" / "benchmarks" / "results.md"
STATUSES = {"ok", "invalid", "no_reference", "out_of_memory", "failed"}


def validate(r: dict) -> str | None:
    """Returns a message when the file breaks the format, else None."""
    try:
        if r["format"] != "foehncraft.bench-result" or r["format_version"] != 1:
            return "not a foehncraft.bench-result of version 1"
        d = r["date_utc"]
        if len(d) != 10 or d[4] != "-" or d[7] != "-":
            return "date_utc must be YYYY-MM-DD"
        for k in ("version", "commit"):
            if not str(r["code"][k]).strip():
                return f"code.{k} is empty"
        for k in ("platform", "cpu"):
            if not str(r["hardware"][k]).strip():
                return f"hardware.{k} is empty"
        c = r["case"]
        if not str(c["id"]).strip() or c["backend"] not in ("cpu", "gpu"):
            return "case.id empty or case.backend not cpu/gpu"
        if c["backend"] == "gpu" and not r["hardware"].get("gpu"):
            return "a gpu run needs hardware.gpu"
        if min(c["cells"], c["threads"], c.get("ranks", 1)) <= 0:
            return "cells, threads and ranks must be positive"
        m = r["metrics"]
        if m["status"] not in STATUSES:
            return "unknown status"
        if m["status"] in ("ok", "invalid", "no_reference"):
            t = m.get("seconds_per_iteration")
            if not isinstance(t, (int, float)) or t <= 0:
                return "seconds_per_iteration must be positive"
            if m.get("check_value") is None:
                return "a timed run needs check_value"
            if (m["status"] == "no_reference") != (m.get("check_reference") is None):
                return "check_reference is required for ok and invalid runs and absent for no_reference"
    except (KeyError, TypeError) as e:
        return f"missing or wrong field: {e}"
    return None


def load(paths) -> tuple[list[dict], list[str]]:
    runs, errors = [], []
    for p in sorted(paths):
        try:
            r = json.loads(Path(p).read_text())
        except (OSError, ValueError) as e:
            errors.append(f"{p}: {e}")
            continue
        msg = validate(r)
        if msg:
            errors.append(f"{p}: {msg}")
        else:
            r["_file"] = Path(p).name
            runs.append(r)
    return runs, errors


def machine(r: dict) -> str:
    h = r["hardware"]
    s = f"{h['cpu']} ({h['platform']}"
    if h.get("cpu_cores"):
        s += f", {h['cpu_cores']} threads"
    s += ")"
    if r["case"]["backend"] == "gpu":
        g = h.get("gpu", "")
        if h.get("gpu_memory_gib"):
            g += f" {h['gpu_memory_gib']:g} GiB"
        if h.get("gpu_memory_type"):
            g += f" {h['gpu_memory_type']}"
        s += f" + {g}"
    return s


def radiation_cost(ok: list[dict]) -> list[str]:
    """Rows of the radiation cost: each radiation run against the run without
    radiation (same machine, backend, threads, cells and iterations)."""
    base = {}
    for r in ok:
        if r["case"]["id"] == "cht-concentric-pipes":
            c = r["case"]
            base[(machine(r), c["backend"], c["threads"], c["cells"], c["iterations"])] = (
                r["metrics"]["seconds_per_iteration"]
            )
    rows = []
    for r in ok:
        c = r["case"]
        if c["id"] != "cht-concentric-pipes-radiation" or not c.get("bundles"):
            continue
        t0 = base.get((machine(r), c["backend"], c["threads"], c["cells"], c["iterations"]))
        if t0 is None:
            continue
        t = r["metrics"]["seconds_per_iteration"]
        over = t - t0
        interval = c.get("radiation_interval") or 1
        us = over * interval / c["bundles"] * 1e6
        rows.append(
            (machine(r), c["backend"], c["cells"], c["bundles"],
             f"| {machine(r)} | {c['backend']} | {c['cells']:,} | {c['bundles']:,} | "
             f"{t0:.3g} | {t:.3g} | {over:.3g} | {100 * over / t0:.0f} % | {us:.3g} |")
        )
    if not rows:
        return []
    rows.sort(key=lambda x: x[:4])
    return [
        "## Radiation cost (concentric pipes)",
        "",
        "The pipes run with radiation against the run without it on the same "
        "mesh. Overhead = time per iteration with radiation minus without; "
        "µs per bundle = overhead × radiation interval / bundles (one radiation "
        "call every `interval` iterations).",
        "",
        "| Machine | Backend | Cells | Bundles per call | s/it without | s/it with | "
        "Overhead s/it | Overhead | µs per bundle |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|",
        *[x[-1] for x in rows],
        "",
    ]


def num(x, fmt="{:.3g}") -> str:
    return "–" if x is None else fmt.format(x)


def render(runs: list[dict]) -> str:
    out = [
        "# Benchmark results",
        "",
        "Generated by `python -m tools.bench.results_table` from "
        "[`benchmarks/results/`](../../benchmarks/results). Do not edit by hand; "
        "to add your machine, run `foehn bench suite` and send the `bench-*.json` "
        "files by pull request (see [`benchmarks/README.md`](../../benchmarks/README.md)). "
        "Only runs whose check value matched the reference are ranked.",
        "",
    ]
    ok = [r for r in runs if r["metrics"]["status"] == "ok"]
    bad = len(runs) - len(ok) - sum(
        r["metrics"]["status"] == "out_of_memory" for r in runs
    )
    if not runs:
        out += ["No results yet.", ""]
        return "\n".join(out)
    out += [f"{len(ok)} ranked runs, {bad} runs not ranked (invalid, no reference or failed).", ""]
    for case in sorted({r["case"]["id"] for r in runs}):
        out += [f"## {case}", ""]
        out += [
            "| Machine | Backend | Threads × ranks | Cells | s/iteration | "
            "Mcell-it/s | Peak GiB | Version | Date |",
            "|---|---|---|---:|---:|---:|---:|---|---|",
        ]
        rows = [r for r in ok if r["case"]["id"] == case]
        rows.sort(
            key=lambda r: (
                machine(r),
                r["case"]["threads"],
                r["case"]["cells"],
                r["date_utc"],
            )
        )
        for r in rows:
            c, m = r["case"], r["metrics"]
            mem = m.get("peak_memory_gib")
            if mem is None:
                mem = m.get("memory_estimate_gib")
                memtxt = "–" if mem is None else f"~{mem:.2g}"
            else:
                memtxt = f"{mem:.2g}"
            who = f" ({r['submitter']})" if r.get("submitter") else ""
            out.append(
                f"| {machine(r)}{who} | {c['backend']} | {c['threads']} × "
                f"{c.get('ranks', 1)} | {c['cells']:,} | "
                f"{num(m['seconds_per_iteration'])} | "
                f"{num(m.get('mcell_iterations_per_s'))} | {memtxt} | "
                f"{r['code']['version']} | {r['date_utc']} |"
            )
        lim = [r for r in runs if r["case"]["id"] == case
               and r["metrics"]["status"] == "out_of_memory"]
        if lim:
            out += ["", "Size limit (did not fit in memory):", ""]
            for r in sorted(lim, key=lambda r: (machine(r), r["case"]["cells"])):
                out.append(
                    f"- {machine(r)}: {r['case']['cells']:,} cells "
                    f"({r['metrics'].get('note', 'out of memory')})"
                )
        out.append("")
    out += radiation_cost(ok)
    return "\n".join(out)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--validate", nargs="+", metavar="FILE")
    a = ap.parse_args()
    if a.validate:
        _, errors = load(a.validate)
        print("\n".join(errors) or "all files valid")
        return 1 if errors else 0
    runs, errors = load(RESULTS.glob("*.json"))
    if errors:
        print("\n".join(errors), file=sys.stderr)
        return 1
    text = render(runs)
    if a.check:
        if not PAGE.exists() or PAGE.read_text() != text:
            print(f"{PAGE.relative_to(ROOT)} is stale: run python -m tools.bench.results_table", file=sys.stderr)
            return 1
        return 0
    PAGE.write_text(text)
    print(f"wrote {PAGE.relative_to(ROOT)} ({len(runs)} runs)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
