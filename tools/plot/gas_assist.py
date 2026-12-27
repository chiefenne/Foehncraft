"""Melting and solidification, stage P8: gas assisted moulding.

gas_assist.png: a finger of gas in a round channel at four times, and the
skin it leaves in flat and round channels against the published ones.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.gas_assist OUT.png WORK

WORK is target/gas-assist-check of `python3 tools/check/gas_assist.py`.
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.check.gas_assist import RUNS, VISCOSITY, finger, published, section


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    out, work = sys.argv[1], Path(sys.argv[2])
    files = sorted((work / "tube_2").glob("fields_0*.vtkhdf"))
    pick = files[-4:]
    fig = plt.figure(figsize=(14.0, 9.0), constrained_layout=True)
    top, bottom = fig.subfigures(2, 1, height_ratios=(1.25, 1.0))
    axes = top.subplots(len(pick), 1, sharex=True)
    for ax, path in zip(axes, pick):
        x, y, a = section(path)
        both = 1e3 * np.append(-y[::-1], y)
        whole = np.concatenate([a[:, ::-1], a], axis=1)
        ax.contourf(1e3 * x, both, whole.T, levels=[-0.1, 0.5, 1.1], colors=["#cfe8f7", "#e0701a"])
        ax.set_aspect("equal")
        ax.set_ylabel("mm")
        ax.text(9.8, 0.0, f"{RUNS['tube_2'][3] * int(path.stem[-6:]) * 1e3:.0f} ms", ha="right", va="center", color="white", weight="bold")
    axes[0].set_title("Gas (blue) runs through the melt of a round channel, cut along the axis", loc="left")
    axes[-1].set_xlabel("mm")
    panels = bottom.subplots(1, 2)
    ca = np.linspace(0.05, 6.0, 300)
    for ax, channel, title, name in (
        (panels[0], "slit", "Flat channel", "Halpern & Gaver 1994"),
        (panels[1], "tube", "Round channel", "Taylor 1961 (curve through his points)"),
    ):
        want = 100 * published(channel, ca)
        ax.plot(ca, want, color="black", lw=1.4, label=name)
        ax.fill_between(ca, 0.9 * want, 1.1 * want, color="0.88", label="limit, 10 %")
        found = [(VISCOSITY * u / RUNS[n][2], 100 * s) for n in RUNS if RUNS[n][0] == channel
                 for u, s in [finger(work / n, channel)]]
        ax.plot(*zip(*found), "o", color="#e0701a", ms=9, label="computed")
        ax.set_xlabel("capillary number of the tip")
        ax.set_ylabel("melt left behind (% of the section)")
        ax.set_ylim(0, 75)
        ax.set_title(title, loc="left")
        ax.grid(alpha=0.3)
        ax.legend(loc="lower right")
    fig.savefig(out, dpi=100)


if __name__ == "__main__":
    main()
