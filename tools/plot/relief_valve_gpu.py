"""The relief valve on a GPU (relief valve stage RV2g, hybrid): the lift of
the plate on the CPU and on the GPU, and where the time of a run goes.

    pip install matplotlib
    python3 -m tools.plot.relief_valve_gpu OUT_DIR target/motion-gpu-check/valve_summary.json

The summary is written by `python3 tools/check/motion_gpu.py` (on a machine
with an NVIDIA GPU). Draws OUT_DIR/relief_valve_gpu.png: left the lift
against time of the two blowdowns, the CPU run as a line, the GPU run as
markers on it; right, per case and backend, the seconds of the run split
into the mesh motion (the body, the morphing or the smoother, the geometry
and the rebuild of the solver: the host part) and the rest (the flow, on
the device in the GPU run).
"""

import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

LABEL = {
    "relief_valve_cold_blowdown": "cold blowdown (morphing)",
    "relief_valve_block_blowdown": "blowdown (block grid)",
    "hydrogen_container_relief_valve_block": "hydrogen container",
}
COLOUR = {"relief_valve_cold_blowdown": "#1f77b4", "relief_valve_block_blowdown": "#d62728"}
MOTION, FLOW = "#ff7f0e", "#2ca02c"


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    out, path = sys.argv[1], sys.argv[2]
    with open(path) as f:
        data = json.load(f)
    side, cases = data["backend"], data["cases"]
    gpu = data.get("gpu", side)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10, 4.0), gridspec_kw={"width_ratios": [1.1, 1]})
    for case, colour in COLOUR.items():
        if case not in cases:
            continue
        c, g = cases[case]["cpu"], cases[case][side]
        ax.plot([1e3 * t for t in c["time"]], [1e3 * x for x in c["lift"]], color=colour, lw=2,
                label=f"{LABEL[case]}, CPU")
        ax.plot([1e3 * t for t in g["time"]], [1e3 * x for x in g["lift"]], "o", color=colour, ms=4,
                mfc="white", label=f"{LABEL[case]}, GPU")
    ax.set_xlabel("time (ms)")
    ax.set_ylabel("lift of the plate (mm)")
    ax.set_title("The plate lifts the same on CPU and GPU", fontsize=10)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7, loc="upper left")

    names, motion, flow = [], [], []
    for case in LABEL:
        if case not in cases:
            continue
        for be, tag in (("cpu", "CPU"), (side, "GPU")):
            r = cases[case][be]
            names.append(f"{LABEL[case]}\n{tag}")
            motion.append(r["motion_seconds"])
            flow.append(max(r["seconds"] - r["motion_seconds"], 0.0))
    y = range(len(names))
    bx.barh(y, motion, color=MOTION, label="mesh motion and rebuild (host)")
    bx.barh(y, flow, left=motion, color=FLOW, label="flow (device in the GPU run)")
    bx.set_yticks(list(y), names, fontsize=7)
    bx.invert_yaxis()
    bx.set_xlabel("seconds of the run")
    bx.set_title(f"Where the time goes ({gpu})", fontsize=10)
    bx.legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=2, frameon=False)
    bx.grid(axis="x", alpha=0.3)
    fig.tight_layout()
    os.makedirs(out, exist_ok=True)
    target = os.path.join(out, "relief_valve_gpu.png")
    fig.savefig(target, dpi=110)
    print(target)


if __name__ == "__main__":
    main()
