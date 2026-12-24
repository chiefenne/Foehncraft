"""Finned tubes in a heated gap: the pictures of the baselines (stage F0 of
the topology plan) from the runs of examples/studies/finned_tube_gap.py.

finned_tube_gap_fields.png: the temperature and the speed of the bare tube,
the straight and the branched fins at 1 m/s at the end of the runs.
finned_tube_gap_baselines.png: the share of the heat that reaches the
coolant and the temperature of the plate against the speed, with radiation
at bright and dark fins, and the conductance against the pressure drop.
finned_tube_gap_row.png: the temperature in a row of four units with an
inlet and an outlet, and the share of every unit against the periodic one.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.finned_tube_gap OUT_DIR STUDY_DIR [ROW_RUN]
"""
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import h5py  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402

from tools.plot.colormaps import RAINBOW  # noqa: E402
from tools.plot.vtkhdf import internal  # noqa: E402

DESIGNS = {
    "bare": ("bare tube", "#7f8c8d", "o"),
    "straight": ("11 straight fins", "#2471a3", "s"),
    "branched": ("7 branched fins", "#c0392b", "^"),
}
SOLID_EDGE = "#111111"


def section(path):
    """The faces of the cells on the front plane (triangles and quadrilaterals
    of the prisms and hexahedra of one layer) in mm, and the cell data."""
    with h5py.File(path, "r") as f:
        g = internal(f)
        points = np.asarray(g["Points"][:])
        cells = np.split(np.asarray(g["Connectivity"][:]), np.asarray(g["Offsets"][:])[1:-1])
        names = list(g["CellData"].keys())
        data = {k: np.asarray(g["CellData"][k][:]) for k in names}
    z0 = points[:, 2].min()
    front = points[:, 2] < z0 + 1e-6
    polygons = []
    for c in cells:
        p = points[c[front[c]]][:, :2] * 1e3
        centre = p.mean(axis=0)
        polygons.append(p[np.argsort(np.arctan2(*(p - centre).T[::-1]))])
    return polygons, data


def wanted(data, name):
    if name not in data:
        sys.exit(f"no field {name!r}; the file has: {', '.join(sorted(data))}")
    return data[name]


def paint(ax, polygons, values, lo, hi):
    pc = PolyCollection(polygons, array=values, cmap=RAINBOW, edgecolors="face", linewidths=0.4)
    pc.set_clim(lo, hi)
    ax.add_collection(pc)
    ax.set_aspect("equal")
    ax.autoscale_view()
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    return pc


def outlines(ax, polygons, zone, lw):
    """The edges between two zones."""
    seen = {}
    for p, z in zip(polygons, zone):
        q = np.round(p, 4)
        for a, b in zip(q, np.roll(q, -1, axis=0)):
            key = tuple(sorted((tuple(a), tuple(b))))
            seen.setdefault(key, set()).add(int(z))
    lines = [k for k, z in seen.items() if len(z) > 1]
    ax.add_collection(matplotlib.collections.LineCollection(lines, colors=SOLID_EDGE, linewidths=lw))


def speed_of(data):
    v = wanted(data, "velocity")
    return np.linalg.norm(v, axis=1)


def fields(study, results, png):
    fig, axes = plt.subplots(3, 2, figsize=(13.5, 11.4), constrained_layout=True)
    runs = {d: section(study / f"{d}-1" / "fields.vtkhdf") for d in DESIGNS}
    top_speed = max(np.percentile(speed_of(d), 99.8) for _, d in runs.values())
    for row, (d, (label, _, _)) in zip(axes, DESIGNS.items()):
        polygons, data = runs[d]
        zone = wanted(data, "zone")
        t = paint(row[0], polygons, wanted(data, "temperature"), 300.0, 350.0)
        v = np.where(zone == zone_of_air(polygons, zone), speed_of(data), np.nan)
        s = paint(row[1], polygons, v, 0.0, top_speed)
        r = results[f"{d}-1"]
        for ax in row:
            outlines(ax, polygons, zone, 0.7)
        row[0].set_title(f"{label}: {100 * r['share']:.0f} % of the heat to the coolant, "
                         f"plate at {r['T_plate'] - 273.15:.0f} °C", fontsize=11)
        row[1].set_title(f"{label}: pressure drop {r['dp']:.2g} Pa per unit", fontsize=11)
    fig.colorbar(t, ax=axes[:, 0], orientation="horizontal", shrink=0.7, pad=0.01, label="temperature (K)", extend="max")
    fig.colorbar(s, ax=axes[:, 1], orientation="horizontal", shrink=0.7, pad=0.01, label="speed (m/s)", extend="max")
    fig.suptitle("Air at 1 m/s from left to right through a gap between a heated glass plate (top) and an insulated wall", fontsize=12)
    fig.savefig(png, dpi=100)
    plt.close(fig)


def zone_of_air(polygons, zone):
    """The zone with the largest area."""
    area = np.array([0.5 * abs(np.dot(p[:, 0], np.roll(p[:, 1], 1)) - np.dot(p[:, 1], np.roll(p[:, 0], 1))) for p in polygons])
    return max(set(zone.tolist()), key=lambda z: area[zone == z].sum())


def charts(results, png):
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(15.0, 4.9), constrained_layout=True)
    for d, (label, colour, mark) in DESIGNS.items():
        u = [x for x in (0.1, 1.0, 2.0) if f"{d}-{x:g}" in results]
        r = [results[f"{d}-{x:g}"] for x in u]
        a.errorbar(u, [100 * x["share"] for x in r], [200 * x["share_error"] for x in r], color=colour, marker=mark, label=label)
        b.plot(u, [x["T_plate"] - 273.15 for x in r], color=colour, marker=mark)
        c.plot([x["dp"] for x in r], [x["U"] for x in r], color=colour, marker=mark)
        for x, y in zip(u, r):
            if d != "branched":
                c.annotate(f"{x:g} m/s", (y["dp"], y["U"]), textcoords="offset points",
                           xytext=(-8, 8), ha="right", fontsize=8, color=colour)
        for kind, fill in (("bright", "white"), ("dark", "black")):
            w = [x for x in (0.1, 1.0) if f"{d}-{x:g}-{kind}" in results]
            q = [results[f"{d}-{x:g}-{kind}"] for x in w]
            for ax, y in ((a, [100 * x["share"] for x in q]), (b, [x["T_plate"] - 273.15 for x in q])):
                ax.plot(w, y, ls="none", marker=mark, ms=9, mfc=fill, mec=colour, mew=1.6)
    a.plot([], [], "o", ms=9, mfc="white", mec="k", label="with radiation, bare aluminium (ε 0.1)")
    a.plot([], [], "o", ms=9, mfc="black", mec="k", label="with radiation, dark coating (ε 0.9)")
    a.legend(fontsize=8)
    for ax in (a, b):
        ax.set_xscale("log")
        ax.set_xticks([0.1, 1.0, 2.0], ["0.1", "1", "2"])
        ax.minorticks_off()
        ax.set_xlabel("mean speed in the free gap (m/s)")
    a.set_ylabel("heat taken up by the coolant (% of 800 W/m²)")
    b.set_ylabel("plate, side of the gap (°C)")
    c.set_xscale("log")
    c.set_xlabel("pressure drop of one unit (Pa)")
    c.set_ylabel("conductance plate to coolant (W/(m² K))")
    for ax in (a, b, c):
        ax.grid(alpha=0.3)
        ax.set_ylim(bottom=0)
    fig.savefig(png, dpi=100)
    plt.close(fig)


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    out, study = Path(sys.argv[1]), Path(sys.argv[2])
    results = json.loads((study / "results.json").read_text(encoding="utf-8"))
    fields(study, results, out / "finned_tube_gap_fields.png")
    charts(results, out / "finned_tube_gap_baselines.png")


if __name__ == "__main__":
    main()
