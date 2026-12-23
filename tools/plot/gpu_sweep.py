"""The GPU parity and profile sweep (GPU plan G0): how much of each model goes
through the host, and what the GPU gains.

    pip install matplotlib
    python3 -m tools.plot.gpu_sweep OUT_DIR target/gpu-sweep/sweep_summary.json
    python3 -m tools.plot.gpu_sweep OUT_DIR sweep_table.md   # the table the check prints
    python3 -m tools.plot.gpu_sweep OUT_DIR after.json --before before.md

The summary is written by `python3 tools/check/gpu_sweep.py` (on a machine
with an NVIDIA GPU, or with --cpu-only anywhere). Draws OUT_DIR/gpu_sweep.png:
left, per model, the whole cell fields (one value per cell) copied between
the device and the host per iteration or step, coloured by the source file
that moves the most (the same on CPU and GPU); right, from a GPU run only,
the speed-up of the GPU over the CPU per model (log, red below 1), with
the share of the GPU run spent in the copies. With --before, draws
OUT_DIR/gpu_sweep_before_after.png instead: the fields copied per iteration
of every model that changed by more than 5 %, before and after a change
(the counts are the same on every device, so a CPU dry run serves).
"""

import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter

PALETTE = ["#1f77b4", "#d62728", "#2ca02c", "#ff7f0e", "#9467bd", "#8c564b", "#e377c2",
           "#17becf", "#bcbd22", "#7f7f7f"]


def read(path):
    """The summary JSON of the check, or the table it prints (a pasted terminal output)."""
    with open(path) as f:
        text = f.read()
    if path.endswith(".json"):
        return json.loads(text)
    gpu, rows = "GPU", []
    for line in text.splitlines():
        if line.startswith("# GPU sweep ("):
            gpu = line[len("# GPU sweep ("):].rsplit(", backend", 1)[0]
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) != 10 or not cells[2].isdigit():
            continue
        diff = cells[6].split(" ")[0]
        rows.append({"model": cells[0], "case": cells[1], "cells": int(cells[2]), "ns_cpu": int(cells[3]),
                     "ns_gpu": int(cells[4]), "speed_up": float(cells[5].rstrip("x")),
                     "difference": float(diff), "limit": None if "printed" in cells[6] else 1.0,
                     "transfer_share": float(cells[7].rstrip(" %")) / 100.0,
                     "fields_per_iteration": float(cells[8]), "top_file": cells[9]})
    backend = "cpu" if gpu.startswith("none") else "cuda"
    return {"backend": backend, "gpu": gpu, "rows": rows}


def before_after(out, before, after):
    """Fields copied per iteration before and after, for the models that changed."""
    # (a case at another size is another row: the key is the case with its cells)
    def key(r):
        return r["case"], r.get("cells")
    old = {key(r): r for r in before["rows"]}
    rows = [(old[key(r)], r) for r in after["rows"]
            if key(r) in old
            and abs(r["fields_per_iteration"] - old[key(r)]["fields_per_iteration"])
            > 0.05 * max(old[key(r)]["fields_per_iteration"], 1e-9)]
    if not rows:
        sys.exit("no model changed by more than 5 %")
    rows.sort(key=lambda p: p[0]["fields_per_iteration"])
    fig, ax = plt.subplots(figsize=(7.4, 0.36 * len(rows) + 1.4))
    y = list(range(len(rows)))
    h = 0.4
    ax.barh([i + h / 2 for i in y], [max(b["fields_per_iteration"], 1e-3) for b, _ in rows], h,
            color="#9e9e9e", label="before")
    ax.barh([i - h / 2 for i in y], [max(a["fields_per_iteration"], 1e-3) for _, a in rows], h,
            color="#1f77b4", label="after")
    for i, (b, a) in zip(y, rows):
        ax.text(max(a["fields_per_iteration"], 1e-3) * 1.02, i - h / 2,
                f"{b['fields_per_iteration']:.1f} -> {a['fields_per_iteration']:.1f}", va="center", fontsize=6)
    ax.set_yticks(y)
    ax.set_yticklabels([a["model"] for _, a in rows], fontsize=7)
    # values within one decade: bars from zero, so their lengths compare; else a log axis
    values = [max(r["fields_per_iteration"], 1e-3) for pair in rows for r in pair]
    if max(values) < 10 * min(values):
        ax.set_xlim(0, 1.15 * max(values))
        ax.set_xlabel("cell fields copied device <-> host per iteration or step")
    else:
        ax.set_xscale("log")
        ax.set_xlabel("cell fields copied device <-> host per iteration or step (log)")
    ax.set_title("Host copies before and after", fontsize=10)
    ax.grid(axis="x", alpha=0.3)
    ax.legend(fontsize=7, loc="lower right")
    fig.tight_layout()
    os.makedirs(out, exist_ok=True)
    target = os.path.join(out, "gpu_sweep_before_after.png")
    fig.savefig(target, dpi=110)
    print(target)


def main():
    if "--before" in sys.argv:
        i = sys.argv.index("--before")
        before = read(sys.argv[i + 1])
        del sys.argv[i:i + 2]
        if len(sys.argv) != 3:
            sys.exit(__doc__)
        return before_after(sys.argv[1], before, read(sys.argv[2]))
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    out, path = sys.argv[1], sys.argv[2]
    data = read(path)
    rows = [r for r in data["rows"] if not r["model"].startswith("size:")]
    sizes = [r for r in data["rows"] if r["model"].startswith("size:")]
    gpu_run = data["backend"] != "cpu"
    rows.sort(key=lambda r: r["fields_per_iteration"])
    for r in rows:
        r["top_file"] = r["top_file"].split(":")[0]
    tops = sorted({r["top_file"] for r in rows}, key=lambda t: -sum(
        r["fields_per_iteration"] for r in rows if r["top_file"] == t))
    colour = {t: PALETTE[i % len(PALETTE)] for i, t in enumerate(tops)}

    panels = 2 if gpu_run else 1
    fig, axes = plt.subplots(1, panels, figsize=(6.2 * panels, 0.26 * len(rows) + 1.6), squeeze=False)
    ax = axes[0][0]
    y = range(len(rows))
    ax.barh(list(y), [max(r["fields_per_iteration"], 1e-3) for r in rows],
            color=[colour[r["top_file"]] for r in rows])
    ax.set_yticks(list(y))
    ax.set_yticklabels([f"{r['model']} ({r['cells']:,} cells)" for r in rows], fontsize=7)
    ax.set_xscale("log")
    ax.set_xlabel("cell fields copied device <-> host per iteration (log)")
    ax.set_title("Where a GPU run goes through the host", fontsize=10)
    ax.grid(axis="x", alpha=0.3)
    handles = [plt.Rectangle((0, 0), 1, 1, color=colour[t]) for t in tops[:8]]
    ax.legend(handles, tops[:8], fontsize=7, loc="lower right", title="largest file", title_fontsize=7)

    if gpu_run:
        bx = axes[0][1]
        shown = rows + sizes
        y2 = range(len(shown))
        speed = [max(r["speed_up"], 1e-2) for r in shown]
        bx.barh(list(y2), speed, color=["#2ca02c" if v >= 1 else "#d62728" for v in speed])
        for i, r in zip(y2, shown):
            bx.text(speed[i] * 1.05, i, f"{100 * r['transfer_share']:.0f} % copies", va="center", fontsize=6)
        bx.axvline(1.0, color="black", lw=0.8)
        bx.set_xscale("log")
        bx.set_xlim(right=1.7 * max(speed))
        bx.xaxis.set_major_locator(LogLocator(subs=(1.0, 2.0, 5.0)))
        bx.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        bx.xaxis.set_minor_formatter(NullFormatter())
        bx.set_yticks(list(y2))
        bx.set_yticklabels([r["model"] for r in shown], fontsize=7)
        bx.set_xlabel("speed-up: CPU time / GPU time per cell and iteration (log)")
        bx.set_title(f"GPU against CPU ({data.get('gpu', 'GPU')})", fontsize=10)
        bx.grid(axis="x", alpha=0.3)

    fig.tight_layout()
    os.makedirs(out, exist_ok=True)
    target = os.path.join(out, "gpu_sweep.png")
    fig.savefig(target, dpi=110)
    print(target)


if __name__ == "__main__":
    main()
