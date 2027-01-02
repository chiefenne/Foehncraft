"""The second stage of the vane study: every vane free, and the designs in time.

vane_each_fields.png: the speed of named designs at the end of their runs in
time, and below each the flow through the entry plane of the porous layer.
vane_each_search.png: the quick runs of both stages in the plane of the two
targets, with arrows from the quick value of a design to its value in time,
and the unevenness of these designs against time.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.vane_each OUT_DIR STUDY_DIR NAME=LABEL [NAME=LABEL ...]

with STUDY_DIR the output of `examples/studies/vane_row/study.py` and NAME a
design run there with `drawn` and then with `time`; the first four are drawn
as fields.
"""
import csv
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.plot.colormaps import register
from tools.plot.vane_row import TARGETS, fields, front, need

COLOURS = ["#555555", "#2e9a5a", "#d0582f", "#8a3fb0", "#2f6fd0", "#b08a1e", "#1f9aa8", "#b3261e"]


def good(path):
    if path.suffix == ".jsonl":
        rows = [json.loads(line) for line in need(path).read_text().splitlines()]
    else:
        rows = json.loads(need(path).read_text())
    return np.array([(d["unevenness"], d["loss"]) for d in rows if "failed" not in d])


def history(path):
    """Time and unevenness of every time step of a run."""
    lines = [line for line in need(path).read_text().splitlines() if not line.startswith("#")]
    rows = list(csv.DictReader(lines, skipinitialspace=True))
    keys = [k for k in rows[0] if k.endswith("_v")]
    v = np.array([[-float(r[k]) for k in keys] for r in rows])
    mean = v.mean(axis=1, keepdims=True)
    return np.array([float(r["time"]) for r in rows]), np.sqrt(((v / mean - 1) ** 2).mean(axis=1))


def search(out, study, named):
    fig, (left, right) = plt.subplots(1, 2, figsize=(15, 5.8), constrained_layout=True)
    row, each = good(study / "runs.jsonl"), good(study / "runs_each.jsonl")
    left.plot(*row.T, "o", color="#9a9a9a", ms=4.5, alpha=0.6, mew=0, label="quick runs, row")
    left.plot(*each.T, "^", color="#2f6fd0", ms=6, alpha=0.7, mew=0, label="quick runs, every vane free")
    for points, colour in ((row, "#9a9a9a"), (each, "#2f6fd0")):
        f = front(map(tuple, points))
        left.step(f[:, 0], f[:, 1], where="post", color=colour, lw=1.4)
    for (name, label), colour in zip(named, COLOURS):
        quick = json.loads(need(study / f"{name}.json").read_text())
        late = json.loads(need(study / f"{name}-time.json").read_text())
        a, b = ((m["unevenness"], m["loss"]) for m in (quick, late))
        left.annotate("", b, a, arrowprops={"arrowstyle": "-|>", "color": colour, "lw": 1.6})
        left.plot(*b, "*", color=colour, ms=15, mec="black", mew=0.6)
        t, u = history(study / name / "time/probes.csv")
        right.plot(t, u, color=colour, lw=1.8, label=label)
    left.plot([], [], "*", color="white", ms=13, mec="black", label="the same design in time")
    left.set(xlabel=TARGETS["unevenness"][1], ylabel=TARGETS["loss"][1])
    right.set(xlabel="time (s)", ylabel=TARGETS["unevenness"][1], ylim=(0, None), xlim=(0, None))
    for ax in (left, right):
        ax.grid(alpha=0.3)
    left.legend(frameon=False)
    right.legend(frameon=False, ncols=2, loc="lower right", fontsize=9)
    fig.savefig(out / "vane_each_search.png", dpi=110)


def main():
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    register()
    out, study = Path(sys.argv[1]), Path(sys.argv[2])
    named = [tuple(a.partition("=")[::2]) for a in sys.argv[3:]]
    fields(out / "vane_each_fields.png", study, named[:4], "time", "-time")
    search(out, study, named)


if __name__ == "__main__":
    main()
