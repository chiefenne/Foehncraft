"""Cavitation nuclei as parcels (step 36, stage CV7; gallery and recipe of
the CV7 pull request).

    pip install matplotlib h5py numpy
    python3 -m tools.plot.nuclei inception OUT.png RUN
    python3 -m tools.plot.nuclei hybrid OUT.png HYBRID_RUN [VAPOUR_RUN]

`inception`: the pressure in the slot orifice with the paths of the nuclei
of `[nuclei] paths`, coloured by their diameter, and the share of each
size that cavitated against the threshold of Blake.
`hybrid`: the vapour of the two-fluid model with the bubble parcels on top
of it, mirrored below the axis the run without parcels, and the vapour
volume of both over time.
"""

import csv
import glob
import json
import os
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import LogNorm

from tools.plot.colormaps import RAINBOW
from tools.plot.nozzle import quads

WINDOW = (-1.0, 5.0, 1.1)  # mm: from, to, height


def table(path):
    """The columns of a CSV file of a run as arrays."""
    with open(path) as f:
        rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}


def field(ax, run, name, sign, limits, cmap, scale=1.0):
    """A cell field in the window, above (sign 1) or below the axis."""
    cells, (v,) = quads(os.path.join(run, "fields.vtkhdf"), [name])
    cells = cells * 1e3
    x0, x1, h = WINDOW
    keep = (cells[:, :, 0].max(axis=1) > x0) & (cells[:, :, 0].min(axis=1) < x1) & (cells[:, :, 1].min(axis=1) < h)
    m = PolyCollection(cells[keep] * np.array([1.0, sign]), array=v[keep] * scale, cmap=cmap, edgecolors="face", linewidths=0.2)
    m.set_clim(*limits)
    ax.add_collection(m)
    return m


def frame(ax, low):
    x0, x1, h = WINDOW
    ax.set_facecolor("#555555")
    ax.set_xlim(x0, x1)
    ax.set_ylim(low, h)
    ax.set_aspect("equal")
    ax.set_xlabel("distance from the plate (mm)")
    ax.set_ylabel("y (mm)")


def parcels(run):
    """Points (mm) and diameters (µm) of the last parcel file."""
    path = max(glob.glob(os.path.join(run, "nuclei", "parcels_*.vtkhdf")))
    with h5py.File(path, "r") as f:
        g = f["VTKHDF"]
        return g["Points"][...] * 1e3, g["PointData/diameter"][...] * 1e6


def inception(out, run):
    """Paths of the nuclei and the share of each size that cavitated."""
    t = table(os.path.join(run, "nuclei_paths.csv"))
    with open(os.path.join(run, "result.json")) as f:
        sizes = json.load(f)["solves"][0]["nuclei"]["sizes"]
    fig = plt.figure(figsize=(11.5, 7.6), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.0])
    ax = fig.add_subplot(gs[0, :])
    m = field(ax, run, "pressure", 1.0, (-20.0, 40.0), "Greys", 1e-3)
    fig.colorbar(m, ax=ax, pad=0.01, label="pressure (kPa)", shrink=0.8)
    norm = LogNorm(2.0, 500.0)
    order = np.lexsort((t["time"], t["id"]))
    x, y, d, i = (t[k][order] for k in ("x", "y", "diameter", "id"))
    pts = np.column_stack([x, y]) * 1e3
    seg = np.stack([pts[:-1], pts[1:]], axis=1)
    same = i[:-1] == i[1:]
    lines = LineCollection(seg[same], array=d[:-1][same] * 1e6, cmap=RAINBOW, norm=norm, linewidths=1.1)
    ax.add_collection(lines)
    fig.colorbar(lines, ax=ax, pad=0.01, label="bubble diameter (µm)", shrink=0.8)
    frame(ax, 0.0)
    ax.set_title("Paths of the nuclei through the slot orifice, coloured by the diameter of the bubble", fontsize=11)
    a, b = fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])
    dia = [1e6 * s["diameter"] for s in sizes]
    a.semilogx(dia, [100.0 * s["activated"] / max(s["released"], 1.0) for s in sizes], "o-", color="#d62728")
    a.set_ylabel("share that cavitated (%)")
    a.set_ylim(bottom=0.0)
    a.set_title("Large nuclei cavitate, small ones pass", fontsize=11)
    b.semilogx(dia, [1e-3 * s["critical_pressure"] for s in sizes], "s-", color="#1f77b4", label="threshold of Blake")
    low = 1e-3 * t["pressure"].min()
    b.axhline(low, color="#d62728", ls="--", label=f"lowest pressure on a path, {low:.0f} kPa")
    b.set_ylabel("critical pressure (kPa)")
    b.set_title("The pressure a nucleus needs to grow without limit", fontsize=11)
    b.legend(fontsize=9)
    for v in (a, b):
        v.set_xlabel("diameter of the nucleus at 1 atm (µm)")
        v.set_xticks([2, 5, 10, 20, 40], ["2", "5", "10", "20", "40"])
        v.minorticks_off()
        v.grid(alpha=0.3)
    fig.savefig(out, dpi=110)
    plt.close(fig)
    print(f"wrote {out}")


def hybrid(out, run, other=None):
    """Vapour and parcels of the hybrid, and the vapour volume over time."""
    fig, (ax, b) = plt.subplots(2, 1, figsize=(11.0, 8.6), height_ratios=[1.5 if other else 1.0, 1.0], constrained_layout=True)
    m = field(ax, run, "vapour_fraction", 1.0, (0.0, 1.0), RAINBOW)
    if other:
        field(ax, other, "vapour_fraction", -1.0, (0.0, 1.0), RAINBOW)
        ax.axhline(0.0, color="white", lw=0.8)
    fig.colorbar(m, ax=ax, pad=0.01, label="vapour fraction", shrink=0.8)
    x, d = parcels(run)
    ax.scatter(x[:, 0], x[:, 1], s=np.clip(d / 4.0, 1.0, 80.0), facecolors="white", edgecolors="black", linewidths=0.4, zorder=3)
    frame(ax, -WINDOW[2] if other else 0.0)
    ax.set_title(
        "Bubble parcels (circles) and the vapour they became" + ("; below the axis the vapour model alone" if other else ""),
        fontsize=11,
    )
    c = table(os.path.join(run, "cavitation.csv"))
    n = table(os.path.join(run, "nuclei.csv"))
    b.plot(c["time"] * 1e3, c["vapour_volume"] * 1e9, color="#d62728", label="hybrid: vapour")
    b.plot(n["time"] * 1e3, n["volume"] * 1e9, "--", color="#d62728", label="hybrid: bubble parcels")
    if other:
        e = table(os.path.join(other, "cavitation.csv"))
        b.plot(e["time"] * 1e3, e["vapour_volume"] * 1e9, color="#1f77b4", label="vapour model alone")
    b.set_xlabel("time (ms)")
    b.set_ylabel("volume (mm³)")
    b.set_ylim(bottom=0.0)
    b.grid(alpha=0.3)
    b.legend(fontsize=9)
    fig.savefig(out, dpi=110)
    plt.close(fig)
    print(f"wrote {out}")


def main():
    a = sys.argv[1:]
    if len(a) == 3 and a[0] == "inception":
        inception(a[1], a[2])
    elif len(a) in (3, 4) and a[0] == "hybrid":
        hybrid(*a[1:])
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
