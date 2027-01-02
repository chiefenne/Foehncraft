"""The vane study (gallery 698): a row of five vanes in a duct that turns by
90 degrees, searched for even flow and for low loss.

vane_row_fields.png: the speed of named designs side by side, and below each
the flow through the entry plane of the porous layer.
vane_row_search.png: the best value of both targets against the flow runs
spent, for the three strategies, and every design in the plane of the two
targets with the trade-off curve; the stars are the named designs on the mesh
of the searches.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.vane_row OUT_DIR STUDY_DIR NAME=LABEL [NAME=LABEL ...]

with STUDY_DIR the output of `examples/studies/vane_row/study.py` and NAME a
design run there with `drawn` or `fine` (`NAME.json` and `NAME/flow`).
"""
import json
import sys
from pathlib import Path

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.colormaps import RAINBOW, register

PLANE = -0.6333
STRATEGIES = {
    "sampling": ("Sobol sampling", "#7a7a7a", "o"),
    "genetic": ("genetic (NSGA-II)", "#2f6fd0", "s"),
    "bayesian": ("Bayesian (kriging)", "#d0582f", "D"),
}
TARGETS = {"unevenness": ("even", "unevenness of the flow (-)"), "loss": ("loss", "loss of total pressure (Pa)")}


def need(path):
    if not path.exists():
        sys.exit(f"{path} is missing; the folder has: {', '.join(sorted(p.name for p in path.parent.glob('*')))}")
    return path


def polygons(path):
    """The cells as polygons (the faces of the patch `front`) and their fields."""
    with h5py.File(path, "r") as f:
        g, cells = f["VTKHDF/front"], f["VTKHDF/internal/CellData"]
        if "velocity" not in cells:
            sys.exit(f"{path}: no field `velocity`; the file has: {', '.join(sorted(cells))}")
        points = g["Points"][:, :2]
        faces = np.split(g["Polygons/Connectivity"][:], g["Polygons/Offsets"][1:-1])
        return [points[i] for i in faces], cells["velocity"][:][g["CellData/OwnerCell"][:]]


def fields(out, study, named, run="flow", end=""):
    """The picture of named designs: fields of the folder `run`, numbers of `NAME<end>.json`."""
    fig, axes = plt.subplots(
        2, len(named), figsize=(4.1 * len(named), 9.4), squeeze=False,
        gridspec_kw={"height_ratios": [3.2, 1]}, constrained_layout=True,
    )
    for (name, label), top, low in zip(named, *axes):
        m = json.loads(need(study / f"{name}{end}.json").read_text())
        polys, velocity = polygons(need(study / name / run / "fields.vtkhdf"))
        speed = np.hypot(velocity[:, 0], velocity[:, 1])
        c = PolyCollection(polys, array=speed, cmap=RAINBOW, edgecolors="face", linewidths=0.2, rasterized=True)
        c.set_clim(0, 20)
        top.add_collection(c)
        top.plot([0.4, 0.8], [PLANE, PLANE], "--", color="white", lw=1.6)
        top.set(xlim=(0.18, 0.82), ylim=(-0.91, 0.11), aspect="equal")
        top.set_axis_off()
        top.set_title(f"{label}\nunevenness {m['unevenness']:.2f}, loss {m['loss']:.0f} Pa", fontsize=12)
        share = np.array(m["share"])
        x = (np.arange(len(share)) + 0.5) / len(share)
        low.axhline(1, color="#2e9a5a", lw=1.5)
        low.fill_between(x, 0, share, where=share >= 0, color="#2f6fd0", alpha=0.35, interpolate=True)
        low.fill_between(x, 0, share, where=share <= 0, color="#b3261e", alpha=0.35, interpolate=True)
        low.plot(x, share, color="#1b3f7a", lw=1.8)
        low.set(xlim=(0, 1), ylim=(-1.2, 4.2), xlabel="across the exit run, left to right (-)")
        low.grid(alpha=0.3)
    axes[1][0].set_ylabel("flow / even flow (-)")
    fig.colorbar(c, ax=axes[0].tolist(), shrink=0.75, label="speed (m/s)", pad=0.01)
    fig.savefig(out, dpi=110)


def best_so_far(designs, key):
    """(flow runs spent, best value) after every run."""
    runs, best, n, low = [], [], 0, np.inf
    for d in designs:
        if "no_run" in d:
            continue
        n += 1
        if "failed" not in d:
            low = min(low, d[key])
        runs.append(n)
        best.append(low)
    return runs, best


def front(points):
    """The designs no other one beats in both targets, by the first target."""
    out, low = [], np.inf
    for p in sorted(points):
        if p[1] < low:
            out.append(p)
            low = p[1]
    return np.array(out)


def search(out, study, named):
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.2), constrained_layout=True)
    every = []
    for s, (label, colour, mark) in STRATEGIES.items():
        for ax, (key, (target, _)) in zip(axes, TARGETS.items()):
            file = study / f"{s}-{'both' if s == 'sampling' else target}.json"
            runs, best = best_so_far(json.loads(need(file).read_text()), key)
            ax.step(runs, best, where="post", color=colour, lw=2.4, label=label)
            ax.plot(runs[-1], best[-1], mark, color=colour, ms=7)
            if s != "sampling":
                both = json.loads(need(study / f"{s}-both.json").read_text())
                ax.step(*best_so_far(both, key), where="post", color=colour, lw=1.6, ls=(0, (4, 2)), label="  for both targets at once")
        pts = [
            (d["unevenness"], d["loss"])
            for f in sorted(study.glob(f"{s}-*.json"))
            for d in json.loads(f.read_text())
            if "failed" not in d
        ]
        every += pts
        axes[2].plot(*np.array(pts).T, mark, color=colour, ms=4.5, alpha=0.55, mew=0, label=label)
    wide = [d for f in sorted(study.glob("wide-*.json")) for d in json.loads(f.read_text()) if "failed" not in d]
    if wide:
        pts = [(d["unevenness"], d["loss"]) for d in wide]
        every += pts
        axes[2].plot(*np.array(pts).T, "^", color="#8a3fb0", ms=6, alpha=0.7, mew=0, label="Bayesian, wider turn")
    for ax, (key, (_, name)) in zip(axes, TARGETS.items()):
        ax.set(xlabel="flow runs spent", ylabel=f"best {name} so far")
        ax.grid(alpha=0.3)
        ax.legend(frameon=False)
    f = front(every)
    axes[2].step(f[:, 0], f[:, 1], where="post", color="black", lw=1.6, label="trade-off curve")
    for name, label in named:
        m = json.loads(need(study / f"{name.removesuffix('-fine')}.json").read_text())
        axes[2].plot(m["unevenness"], m["loss"], "*", color="#2e9a5a", ms=15, mec="black", mew=0.7)
        axes[2].annotate(label, (m["unevenness"], m["loss"]), xytext=(-8, -14), ha="right", textcoords="offset points", fontsize=10)
    axes[2].set(xlabel=TARGETS["unevenness"][1], ylabel=TARGETS["loss"][1])
    axes[2].grid(alpha=0.3)
    axes[2].legend(frameon=False)
    fig.savefig(out / "vane_row_search.png", dpi=110)


def main():
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    register()
    out, study = Path(sys.argv[1]), Path(sys.argv[2])
    named = [tuple(a.partition("=")[::2]) for a in sys.argv[3:]]
    fields(out / "vane_row_fields.png", study, named)
    search(out, study, named)


if __name__ == "__main__":
    main()
