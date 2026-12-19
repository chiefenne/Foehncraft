"""The GPU parity and profile sweep (GPU plan G0): how much of each model goes
through the host, and what the GPU gains.

    pip install matplotlib
    python3 -m tools.plot.gpu_sweep OUT_DIR target/gpu-sweep/sweep_summary.json

The summary is written by `python3 tools/check/gpu_sweep.py` (on a machine
with an NVIDIA GPU, or with --cpu-only anywhere). Draws OUT_DIR/gpu_sweep.png:
left, per model, the whole cell fields (one value per cell) copied between
the device and the host per iteration or step, coloured by the source file
that moves the most (the same on CPU and GPU); right, from a GPU run only,
the speed-up of the GPU over the CPU per model, the bar split by the share
of the GPU run spent in the copies.
"""

import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

PALETTE = ["#1f77b4", "#d62728", "#2ca02c", "#ff7f0e", "#9467bd", "#8c564b", "#e377c2",
           "#17becf", "#bcbd22", "#7f7f7f"]


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    out, path = sys.argv[1], sys.argv[2]
    with open(path) as f:
        data = json.load(f)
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
        speed = [r["speed_up"] for r in shown]
        copy = [r["speed_up"] * r["transfer_share"] for r in shown]
        bx.barh(list(y2), speed, color="#2ca02c", label="speed-up of the GPU run")
        bx.barh(list(y2), copy, color="#ff7f0e", label="part spent in copies")
        bx.axvline(1.0, color="black", lw=0.8)
        bx.set_yticks(list(y2))
        bx.set_yticklabels([r["model"] for r in shown], fontsize=7)
        bx.set_xlabel("CPU time / GPU time per cell and iteration")
        bx.set_title(f"GPU against CPU ({data.get('gpu', 'GPU')})", fontsize=10)
        bx.grid(axis="x", alpha=0.3)
        bx.legend(fontsize=7, loc="lower right")

    fig.tight_layout()
    os.makedirs(out, exist_ok=True)
    target = os.path.join(out, "gpu_sweep.png")
    fig.savefig(target, dpi=110)
    print(target)


if __name__ == "__main__":
    main()
