"""The burning speed of planar flames against the time step, with Lie and
with balanced splitting of transport and chemistry (`[chemistry]
splitting`): the picture of the gallery entry on balanced splitting.

    python3 -m tools.plot.chemistry_splitting OUT_DIR "TITLE=RUNS" ["TITLE=RUNS" ...]

The text after the last "=" is the folder RUNS. Each RUNS folder holds finished runs of one flame case in its subfolders
named `lie_<step>us` or `balanced_<step>us` (their `--out` folders, with
`flow.json` and `case.resolved.toml`; other subfolders, such as the
restarted run or the moving fronts of tools/check/chemistry_splitting.py,
are left out); each gives one panel, titled TITLE. The splitting and the time step of a run
come from its resolved case, the speed from `flow.json`. The Lie speeds
are extrapolated to a zero step along the line through the two smallest
steps (first order in the step). Writes chemistry_splitting_steps.png into
OUT_DIR. Needs `pip install matplotlib`.
"""

import json
import os
import re
import sys
import tomllib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

COLOURS = {"lie": "#d35400", "balanced": "#1f4e9c"}
LABELS = {"lie": "Lie (reactor alone)", "balanced": "balanced (reactor with the transport rate)"}


def runs(root):
    """{splitting: [(dt, speed), ...]} of the runs below `root`, sorted by dt."""
    found = {}
    for name in sorted(os.listdir(root)):
        if not re.fullmatch(r"(lie|balanced)_[0-9.]+us", name):
            continue
        folder = os.path.join(root, name)
        case = os.path.join(folder, "case.resolved.toml")
        result = os.path.join(folder, "flow.json")
        if not (os.path.isfile(case) and os.path.isfile(result)):
            continue
        with open(case, "rb") as f:
            resolved = tomllib.load(f)
        with open(result) as f:
            speed = json.load(f)["solves"][0]["chemistry"]["flame_speed"]
        split = resolved["chemistry"].get("splitting", "lie")
        found.setdefault(split, []).append((resolved["time"]["time_step"], speed))
    if not found:
        raise SystemExit(f"no finished runs below {root} (folders with flow.json and case.resolved.toml)")
    return {k: sorted(v) for k, v in found.items()}


def panel(ax, title, data):
    top = max(dt for v in data.values() for dt, _ in v) * 1e6
    for split in ("lie", "balanced"):
        if split not in data:
            continue
        dt = [d * 1e6 for d, _ in data[split]]
        s = [v for _, v in data[split]]
        ax.plot(dt, s, "o-", color=COLOURS[split], lw=2.0, ms=7, label=LABELS[split])
        for x, y in zip(dt, s):
            ax.annotate(f"{y:.4f}", (x, y), textcoords="offset points", xytext=(-40, -15) if split == "lie" else (-14, 9),
                        fontsize=8, color=COLOURS[split])
        if split == "lie" and len(s) >= 2:
            zero = s[0] - (s[1] - s[0]) * dt[0] / (dt[1] - dt[0])
            ax.plot([0.0, dt[0]], [zero, s[0]], ":", color=COLOURS[split], lw=1.6)
            ax.plot([0.0], [zero], "D", color=COLOURS[split], ms=6, mfc="white",
                    label=f"Lie extrapolated to a zero step ({zero:.3f} m/s)")
    ax.set_xlim(-0.06 * top, 1.08 * top)
    ax.margins(y=0.14)
    ax.set_xlabel("time step (µs)")
    ax.set_ylabel("burning velocity (m/s)")
    ax.set_title(title, fontsize=10)
    ax.grid(alpha=0.3)
    ax.legend(loc="best", fontsize=8, frameon=True, framealpha=0.9, edgecolor="none")


def main(argv):
    if len(argv) < 2 or any("=" not in a for a in argv[1:]):
        print(__doc__)
        return 2
    out = argv[0]
    os.makedirs(out, exist_ok=True)
    groups = [a.rsplit("=", 1) for a in argv[1:]]
    fig, axes = plt.subplots(1, len(groups), figsize=(6.0 * len(groups), 4.4), squeeze=False)
    for ax, (title, root) in zip(axes[0], groups):
        data = runs(root)
        panel(ax, title, data)
        for split, v in data.items():
            print(f"{title}: {split} " + ", ".join(f"{s:.4f} m/s at {d * 1e6:g} us" for d, s in v))
    fig.tight_layout()
    path = os.path.join(out, "chemistry_splitting_steps.png")
    fig.savefig(path, dpi=100, bbox_inches="tight")
    print(path)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
