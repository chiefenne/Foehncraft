"""The wedge at Mach 2 on three ranks: the all-speed compressible form on
several ranks (step 33, stage AS4d, gallery and recipe 397l).

wedge_ranks.png: left, the Mach number of the run on three ranks with the
cuts between the ranks as white lines and the exact oblique shock as a
dashed line: the shock crosses the cut between two ranks without a kink. Middle, the
pressure across the flow at x = 1.4 m on one rank, on three ranks and
exact. Right, the residuals of the outer iterations on one rank and on
three: the curves lie on top of each other because the runs are bitwise
equal.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.wedge_ranks OUT_DIR ONE_RANK THREE_RANKS

with the output directories of

    F=examples/cases/flow/ranks_run_wedge_mach2.toml
    target/release/foehn flow $F --ranks 1 --out output/one
    target/release/foehn flow $F --out output/three

run from the folder the cases were run from (the runs name their mesh
relative to it).
"""

import csv
import math
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection, PolyCollection

from tools.plot import wedge_exact as ex
from tools.plot.colormaps import RAINBOW
from tools.plot.mesh_motion_ranks import cuts
from tools.plot.nozzle_shock import field
from tools.plot.turbulence_fields import read

BLUE, ORANGE = "#1f5fbf", "#f08c00"


def residuals(run):
    """The columns of residuals.csv of a steady run."""
    with open(os.path.join(run, "residuals.csv"), encoding="utf-8") as f:
        rows = list(csv.reader(line for line in f if not line.startswith("#")))
    head, body = rows[0], rows[1:]
    return {k: np.array([float(r[i]) for r in body]) for i, k in enumerate(head)}


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    out, one, three = sys.argv[1:4]
    ranks_file = os.path.join(three, "ranks.vtkhdf")
    if not os.path.isfile(ranks_file):
        sys.exit(f"{three} has no ranks.vtkhdf: is it the run on several ranks?")
    s = ex.setup(three)
    xc, theta, top = s["corner"]
    beta, p2, _, m2 = ex.oblique_shock(s["mach"], theta, s["g"])
    quads, d = field(three, ["mach"])
    quads = quads[:, :, :2]
    rank = read(ranks_file)[2]["rank"]
    count = int(rank.max()) + 1

    fig = plt.figure(figsize=(16.0, 5.0), constrained_layout=True)
    gs = fig.add_gridspec(1, 3, width_ratios=[1.45, 0.8, 1.0])

    ax = fig.add_subplot(gs[0])
    pc = PolyCollection(quads, array=d["mach"], cmap=RAINBOW, edgecolors="face", linewidths=0.6)
    ax.add_collection(pc)
    ax.add_collection(LineCollection(cuts(quads, rank), colors="w", linewidths=2.2))
    length = quads[:, :, 0].max()
    reach = min(length - xc, top / math.tan(beta))
    ax.plot([xc, xc + reach], [0.0, reach * math.tan(beta)], color="k", linewidth=1.0, linestyle="--")
    ax.set_xlim(0.0, length)
    ax.set_ylim(0.0, top)
    ax.set_aspect("equal")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    fig.colorbar(pc, ax=ax, label="Mach number", pad=0.01)
    ax.set_title(f"Mach number on {count} ranks; white: the cuts between the ranks, dashed: the exact shock",
                 fontsize=10)

    ax = fig.add_subplot(gs[1])
    pts = ex.read_line(os.path.join(three, "line_across.csv"))
    ys = np.linspace(pts[0]["y"], pts[-1]["y"], 1201)
    exact = [ex.state(pts[0]["x"] - xc, y, s["mach"], theta, s["g"])[0] for y in ys]
    ax.plot(exact, ys, color="k", linewidth=1.0, label="exact")
    for run, label, style in [
        (one, "1 rank", dict(color=BLUE, linewidth=3.2)),
        (three, f"{count} ranks", dict(color=ORANGE, linewidth=0, marker="o", markersize=2.6)),
    ]:
        pts = ex.read_line(os.path.join(run, "line_across.csv"))
        ax.plot([(q["p"] + s["p_op"]) / s["p1"] for q in pts], [q["y"] for q in pts], label=label, **style)
    ax.set_xlabel("pressure / pressure of the inflow")
    ax.set_ylabel("y (m)")
    ax.set_title("the pressure across the flow at x = 1.4 m", fontsize=10)
    ax.grid(True, linewidth=0.4, alpha=0.5)
    ax.legend(frameon=False, loc="upper right", fontsize=9)

    ax = fig.add_subplot(gs[2])
    lines = [("continuity", BLUE), ("momentum_x", "#2ca02c"), ("energy", "#d62728")]
    for run, wide in [(one, True), (three, False)]:
        r = residuals(run)
        for name, colour in lines:
            label = f"{name.replace('_', ' ')}, 1 rank" if wide else None
            if wide:
                ax.semilogy(r["iteration"], r[name], color=colour, linewidth=3.4, alpha=0.55, label=label)
            else:
                ax.semilogy(r["iteration"], r[name], color="k", linewidth=0.9)
    ax.plot([], [], color="k", linewidth=0.9, label=f"the same on {count} ranks")
    ax.set_xlabel("outer iteration")
    ax.set_ylabel("scaled residual")
    ax.set_title(f"residuals on 1 rank and on {count}: bitwise equal", fontsize=10)
    ax.grid(True, linewidth=0.4, alpha=0.5)
    ax.legend(frameon=False, fontsize=8.5, loc="upper right")

    fig.suptitle(
        f"Air at Mach {s['mach']:.0f} meets a wedge of {math.degrees(theta):.0f}° on {count} ranks: "
        f"the oblique shock at {math.degrees(beta):.1f}° with {p2:.4f} times the pressure and Mach {m2:.4f} "
        "behind it, every output file byte for byte that of one rank",
        fontsize=11,
    )
    os.makedirs(out, exist_ok=True)
    path = os.path.join(out, "wedge_ranks.png")
    fig.savefig(path, dpi=100)
    plt.close(fig)
    print(path)


if __name__ == "__main__":
    main()
