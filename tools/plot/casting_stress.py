"""Melting and solidification, stage R3: the stress and the shape that a
continuous casting keeps.

casting_stress.png: the stress left in a round billet against the measured
one, and a sheet ingot whose faces come in, with the measured distance.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.casting_stress OUT.png WORK

WORK is target/casting-stress-check of `python3 tools/check/casting_stress.py`.
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

from tools.check.casting_stress import BILLET, PULL, last, over_radius, pull_in

COLOURS = {"radial": "#7a7a7a", "hoop": "#e0701a", "axial": "#1f6f9f"}
WORDS = {"radial": "across", "hoop": "around", "axial": "along"}


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    out, work = sys.argv[1], Path(sys.argv[2])
    fig = plt.figure(figsize=(14.0, 5.4), constrained_layout=True)
    disc, curve, side = fig.subplots(1, 3, width_ratios=(1.05, 1.2, 1.2))

    points, _, _, _, s = last(work / "billet")
    flat = np.abs(points[:, 2]) < 1e-7
    x, y = 1e3 * points[flat, 0], 1e3 * points[flat, 1]
    along = s["stress_zz"][flat] / 1e6
    lim = 10 * np.ceil(np.abs(along).max() / 10)
    for a, b in ((1, 1), (-1, 1), (-1, -1), (1, -1)):
        tri = mtri.Triangulation(a * x, b * y)
        shown = disc.tricontourf(tri, along, levels=np.linspace(-lim, lim, 33), cmap="RdBu_r")
    disc.set_aspect("equal")
    disc.set_xlabel("mm")
    disc.set_title("Stress along a cold billet", loc="left")
    fig.colorbar(shown, ax=disc, orientation="horizontal", label="MPa (red: pulled, blue: pressed)", shrink=0.8,
                 ticks=np.linspace(-lim, lim, 9))

    r, stress = over_radius(work / "billet")
    for k, c in COLOURS.items():
        curve.plot(r, stress[k], color=c, lw=1.8, label=WORDS[k])
        curve.plot(*zip(*BILLET[k]), "o", color=c, ms=5)
    curve.axhline(0, color="black", lw=0.7)
    curve.set_xlabel("radius (mm)")
    curve.set_ylabel("stress (MPa)")
    curve.set_title("Computed (lines), measured (dots)", loc="left")
    curve.legend()

    for (speed, measured), c in zip(PULL.items(), ("#1f6f9f", "#e0701a"), strict=True):
        h, u = pull_in(work / f"ingot_{speed}")
        side.plot(1e3 * h, u, color=c, lw=1.8, label=f"{speed} mm/min")
        side.axhline(measured, color=c, ls="--", lw=1.2)
    side.set_xlabel("height in the piece of ingot (mm)")
    side.set_ylabel("each face comes in by (mm)")
    side.set_ylim(0)
    side.set_title("Sheet ingot (dashed: measured)", loc="left")
    side.legend()
    for ax in (curve, side):
        ax.grid(alpha=0.3)
    fig.savefig(out, dpi=100)


if __name__ == "__main__":
    main()
