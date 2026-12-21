"""Coupled radiation on the device (GPU plan G5): what a radiation call costs
with the bundles on the CPU threads and on the device.

    pip install matplotlib
    python3 -m tools.plot.gpu_radiation OUT_DIR target/gpu-radiation/radiation_summary.json

The summary is written by `python3 tools/check/gpu_radiation.py` (on a machine
with an NVIDIA GPU, or with --cpu-only anywhere: then the "device" is the data
path of the GPU on the CPU threads). Draws OUT_DIR/gpu_radiation_calls.png:
per case two bars, the microseconds of the radiation calls per bundle with
the bundles on the threads (grey) and on the device, the device bar split
into the device part (the launches with their copies, blue) and the host part
(the emitters, the bundle records, the sums; orange), and the megabytes
copied per call beside it.
"""

import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    out, path = sys.argv[1], sys.argv[2]
    with open(path) as f:
        summary = json.load(f)
    rows = [r for r in summary["rows"] if r["bundles"] > 0]
    if not rows:
        sys.exit(f"{path}: no rows")
    os.makedirs(out, exist_ok=True)
    gpu = summary["backend"] != "cpu"
    names = [r["model"] + "\n" + f"{r['cells']:,}".replace(",", " ") + " cells" for r in rows]
    per = [1e6 / r["bundles"] for r in rows]
    threads = [r["seconds_threads"] * p for r, p in zip(rows, per)]
    device = [r["device_seconds"] * p for r, p in zip(rows, per)]
    host = [max(r["seconds_device"] - r["device_seconds"], 0.0) * p for r, p in zip(rows, per)]

    fig, ax = plt.subplots(figsize=(10, 0.62 * len(rows) + 1.6), dpi=100)
    y = range(len(rows))
    h = 0.36
    ax.barh([i - h / 2 for i in y], threads, h, color="#8c8c8c", label="bundles on the CPU threads")
    ax.barh([i + h / 2 for i in y], device, h, color="#1f77b4",
            label="on the device: launches with their copies")
    ax.barh([i + h / 2 for i in y], host, h, left=device, color="#ff7f0e",
            label="on the device: host part of the calls")
    top = max(max(threads), max(d + s for d, s in zip(device, host)))
    for i, r in enumerate(rows):
        total = device[i] + host[i]
        speed = threads[i] / total if total > 0 else 0.0
        ax.text(total + 0.012 * top, i + h / 2,
                f"{speed:.2f}x, {r['mb_up_per_call']:.0f} MB up, {r['mb_down_per_call']:.0f} MB down per call",
                va="center", fontsize=8)
    ax.set_yticks(list(y))
    ax.set_yticklabels(names, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlim(0, 1.45 * top)
    ax.set_xlabel("time of the radiation calls per bundle (µs)")
    where = summary["gpu"] if gpu else "dry run: the device data path on the CPU threads"
    ax.set_title(f"Coupled radiation, bundles on the threads and on the device ({where})", fontsize=10)
    ax.legend(loc="lower right", fontsize=8, frameon=False)
    ax.grid(axis="x", color="#dddddd", linewidth=0.6)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    target = os.path.join(out, "gpu_radiation_calls.png")
    fig.savefig(target)
    print(target)


if __name__ == "__main__":
    main()
