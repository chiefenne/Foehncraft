"""The chart of gallery 418: seconds of multigrid setup in a whole run,
`[solver] multigrid_refresh = "full"` (the default) against `"values"`
(stage A of the GPU multigrid setup plan, D498), on the CPU with 4 threads.

    python3 tools/bench/multigrid_refresh_chart.py [OUT.svg]

The numbers are the "Multigrid setup" rows of the run reports (profile
`ci`) on a shared cloud machine (Intel Xeon, 4 virtual cores),
2026-12-15; the heat pipe row holds the setups of its energy equation too.
Rerun `tools/check/multigrid_value_refresh.py` and put yours here.
"""

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

CASES = ("Cavity, 970 k polyhedra\nSIMPLEC, 30 iterations",
         "Cylinder Re 100, 98 k cells\nPISO, 200 steps",
         "Laptop heat pipe, 127 k cells\ncoupled, 60 iterations")
OLD = (5.84, 2.29, 25.59)
NEW = (4.11, 1.26, 17.25)


def main(out="docs/figures/gallery/multigrid_refresh_a.svg"):
    plt.rcParams.update({"font.size": 11, "svg.fonttype": "none", "font.family": "DejaVu Sans"})
    fig, ax = plt.subplots(figsize=(7.2, 3.6), dpi=100)
    h = 0.36
    for i, (a, b) in enumerate(zip(OLD, NEW)):
        y = len(CASES) - 1 - i
        ax.barh(y + h / 2 + 0.01, a, h, color="#9c9c9c", label="full (default)" if i == 0 else None)
        ax.barh(y - h / 2 - 0.01, b, h, color="#257de0", label="values (stage A)" if i == 0 else None)
        ax.text(a + 0.3, y + h / 2, f"{a:.2f} s", va="center", color="#191919", fontsize=10)
        ax.text(b + 0.3, y - h / 2, f"{b:.2f} s  ({a / b:.2f}x)", va="center", color="#191919", fontsize=10)
    ax.set_yticks(range(len(CASES)))
    ax.set_yticklabels(CASES[::-1], color="#191919")
    ax.set_xlabel("multigrid setup in the run, s (CPU, 4 threads)", color="#666666")
    ax.set_xlim(0, 33)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color("#bbbbbb")
    ax.tick_params(axis="y", length=0)
    ax.tick_params(axis="x", colors="#666666")
    ax.grid(axis="x", color="#e6e6e6", linewidth=0.8)
    ax.set_axisbelow(True)
    ax.legend(loc="center right", frameon=False)
    ax.set_title("Keep the structure, refresh the values: stage A", loc="left", color="#191919", fontsize=12)
    fig.tight_layout()
    fig.savefig(out)
    print(out)


if __name__ == "__main__":
    main(*sys.argv[1:2])
