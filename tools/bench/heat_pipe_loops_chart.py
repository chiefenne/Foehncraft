"""The chart of gallery 464: what the outer iterations of the laptop heat
pipe copy between the device and the host, and how long their host loops
take, before and after stage D of the GPU multigrid setup plan (D498).

    python3 tools/bench/heat_pipe_loops_chart.py [OUT.svg]

Copies: `timings.host_transfers` of flow.json, 20 iterations of
`examples/applications/laptop_heat_pipe/case.toml` (127,712 cells) on the
CPU, whose book counts the same copies as a GPU run. Times: throwaway
timers around the loops of the same runs, 4 threads of a shared cloud
machine (Intel Xeon, 4 virtual cores), 2026-12-22. No GPU run is in this
chart. Rerun and put your numbers here.
"""

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# (source file, MB per iteration before, after)
COPIES = (
    ("cht.rs", 38.98, 10.99),
    ("scalar.rs", 35.46, 27.58),
    ("conduction.rs", 23.02, 8.26),
    ("porous.rs", 21.46, 0.0),
    ("coupled.rs", 20.43, 9.09),
    ("simplec.rs", 9.11, 9.11),
    ("phase.rs", 2.71, 1.66),
)
# (loop, ms per iteration before, after)
LOOPS = (
    ("energy properties", 65.0, 40.0),
    ("phase change, wick", 33.0, 15.0),
    ("momentum matrix check", 32.0, 12.0),
    ("interface temperatures", 30.0, 12.0),
    ("pressure matrix check", 9.0, 4.7),
    ("sink of the wicks", 6.6, 1.6),
)
BEFORE, AFTER = "#b4b2ab", "#2a78d6"
INK, MUTED = "#191919", "#666666"


def panel(ax, rows, title, unit):
    h = 0.34
    top = max(b for _, b, _ in rows)
    for i, (_, before, after) in enumerate(rows):
        for y, v, colour in ((i - h / 2 - 0.02, before, BEFORE), (i + h / 2 + 0.02, after, AFTER)):
            ax.barh(y, v, h, color=colour)
            text = f"{v:.0f}" if v >= 10 or v == 0 else f"{v:.1f}"
            ax.text(v + 0.015 * top, y, text, va="center", color=INK, fontsize=9)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([name for name, _, _ in rows], color=INK)
    ax.invert_yaxis()
    ax.set_xlim(0, 1.12 * top)
    ax.set_title(title, loc="left", color=INK, fontsize=11)
    ax.set_xlabel(unit, color=MUTED)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color("#bbbbbb")
    ax.tick_params(axis="y", length=0)
    ax.tick_params(axis="x", colors=MUTED)
    ax.grid(axis="x", color="#e6e6e6", linewidth=0.8)
    ax.set_axisbelow(True)


def main(out="docs/figures/gallery/heat_pipe_loops_on_device.svg"):
    plt.rcParams.update({"font.size": 10, "svg.fonttype": "none", "font.family": "DejaVu Sans"})
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.0, 4.4), dpi=100)
    before, after = (sum(r[k] for r in COPIES) for k in (1, 2))
    panel(left, COPIES, f"Copies: {before:.0f} to {after:.0f} MB per iteration", "MB per iteration, by source file")
    panel(right, LOOPS, "Host loops on 4 CPU threads", "ms per iteration")
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in (BEFORE, AFTER)]
    fig.legend(handles, ["before (main)", "after (stage D)"], loc="upper right", frameon=False, ncol=2)
    fig.suptitle("Laptop heat pipe, 128 k cells", x=0.012, ha="left", color=INK, fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(out)
    print(out)


if __name__ == "__main__":
    main(*sys.argv[1:2])
