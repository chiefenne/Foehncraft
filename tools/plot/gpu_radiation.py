"""Coupled radiation on the device (GPU plan G5): what a radiation call costs
with the bundles on the CPU threads and on the device.

    pip install matplotlib
    python3 -m tools.plot.gpu_radiation OUT_DIR target/gpu-radiation/radiation_summary.json

The summary is written by `python3 tools/check/gpu_radiation.py` (on a machine
with an NVIDIA GPU, or with --cpu-only anywhere: then the "device" is the data
path of the GPU on the CPU threads). Draws OUT_DIR/gpu_radiation_calls.png:
per case the microseconds of the radiation calls per bundle with the bundles
on the threads (grey) and on the device, the device bar split into the device
part (the launches with their copies, blue) and the host part (the emitters,
the sums; orange), and the megabytes copied per call beside it. Where the
summary holds the run with the bundles emitted on the host
(FOEHN_HOST_EMISSION=1, what a device did before it emitted them itself), a
bar in lighter colours between the two shows it.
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

    emitted_on_host = all("seconds_host_emission" in r for r in rows)
    fig, ax = plt.subplots(figsize=(10, (0.8 if emitted_on_host else 0.62) * len(rows) + 1.6), dpi=100)
    y = range(len(rows))
    h = 0.26 if emitted_on_host else 0.36
    at_threads = [i - h for i in y] if emitted_on_host else [i - h / 2 for i in y]
    at_device = [i + h for i in y] if emitted_on_host else [i + h / 2 for i in y]
    ax.barh(at_threads, threads, h, color="#8c8c8c", label="bundles on the CPU threads")
    top = max(max(threads), max(d + s for d, s in zip(device, host)))
    if emitted_on_host:
        device0 = [r["device_seconds_host_emission"] * p for r, p in zip(rows, per)]
        host0 = [max(r["seconds_host_emission"] - r["device_seconds_host_emission"], 0.0) * p
                 for r, p in zip(rows, per)]
        ax.barh(list(y), device0, h, color="#9ecae1",
                label="on the device, bundles emitted on the host: launches with their copies")
        ax.barh(list(y), host0, h, left=device0, color="#fdd0a2", label="the same: host part of the calls")
        top = max(top, max(d + s for d, s in zip(device0, host0)))
        for i, r in enumerate(rows):
            ax.text(device0[i] + host0[i] + 0.012 * top, i,
                    f"{r['mb_up_per_call_host_emission']:.0f} MB up per call", va="center", fontsize=8,
                    color="#555555")
    ax.barh(at_device, device, h, color="#1f77b4", label="on the device: launches with their copies")
    ax.barh(at_device, host, h, left=device, color="#ff7f0e", label="on the device: host part of the calls")
    for i, r in enumerate(rows):
        total = device[i] + host[i]
        speed = threads[i] / total if total > 0 else 0.0
        ax.text(total + 0.012 * top, at_device[i],
                f"{speed:.2f}x, {r['mb_up_per_call']:.1f} MB up, {r['mb_down_per_call']:.0f} MB down per call",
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
