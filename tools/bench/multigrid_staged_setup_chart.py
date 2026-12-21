"""The chart of gallery 448: where the time of one full multigrid setup
goes, the host setup of stage B against the staged setup of stage C
(D498), for the pressure of the cavity of 970 k polyhedra.

    python3 tools/bench/multigrid_staged_setup_chart.py [OUT.svg]

The staged setup ran by the host loops (the same code that the GPU runs
as kernels) with timers per level, profile `ci`, on a shared cloud machine
(Intel Xeon, 4 virtual cores), 2026-12-21. On a GPU the values move to the
device; the structure, the uploads of the patterns and the rest (the check
of the fine matrix, the coarsest inverse, the copy into the cycle's
hierarchy) stay on the host. Rerun with your timers and put yours here.
"""

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# seconds of the first full setup of the cavity's pressure hierarchy
HOST_SETUP = 2.30
STAGED = (  # (part, seconds, colour, on the GPU)
    ("structure (host)", 0.87 + 0.08 + 0.01, "#e0802a", "host"),
    ("pattern uploads", 0.22 + 0.02, "#d6b13a", "host"),
    ("values (device on a GPU)", 0.57 + 0.07 + 0.01, "#257de0", "device"),
    ("fine check, coarsest inverse, copy", 0.59, "#9c9c9c", "host"),
)


def main(out="docs/figures/gallery/multigrid_staged_setup.svg"):
    plt.rcParams.update({"font.size": 11, "svg.fonttype": "none", "font.family": "DejaVu Sans"})
    fig, ax = plt.subplots(figsize=(7.2, 3.0), dpi=100)
    h = 0.5
    ax.barh(1, HOST_SETUP, h, color="#666666")
    ax.text(HOST_SETUP + 0.04, 1, f"{HOST_SETUP:.2f} s, all on the host", va="center", color="#191919", fontsize=10)
    left = 0.0
    for name, s, colour, _ in STAGED:
        ax.barh(0, s, h, left=left, color=colour, label=f"{name}: {s:.2f} s")
        left += s
    host = sum(s for _, s, _, where in STAGED if where == "host")
    ax.text(left + 0.04, 0, f"{left:.2f} s, {host:.2f} s on the host", va="center", color="#191919", fontsize=10)
    ax.set_yticks([0, 1])
    ax.set_yticklabels(["staged setup\n(stage C)", "host setup\n(stage B)"], color="#191919")
    ax.set_xlabel("one full setup of the cavity pressure, 970 k rows, s (4 threads)", color="#666666")
    ax.set_xlim(0, 3.6)
    ax.set_ylim(-0.9, 1.5)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color("#bbbbbb")
    ax.tick_params(axis="y", length=0)
    ax.tick_params(axis="x", colors="#666666")
    ax.grid(axis="x", color="#e6e6e6", linewidth=0.8)
    ax.set_axisbelow(True)
    ax.legend(loc="lower right", frameon=False, fontsize=9, ncol=2, bbox_to_anchor=(1.0, -0.02))
    ax.set_title("Full multigrid setup: what stays on the host", loc="left", color="#191919", fontsize=12)
    fig.tight_layout()
    fig.savefig(out)
    print(out)


if __name__ == "__main__":
    main(*sys.argv[1:2])
