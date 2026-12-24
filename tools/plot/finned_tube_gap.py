"""Finned tubes in a heated gap: the pictures of the baselines (stage F0 of
the topology plan) from the runs of examples/studies/finned_tube_gap.py.

finned_tube_gap_fields.png: the temperature and the speed of the bare tube,
the straight and the branched fins at 1 m/s at the end of the runs.
finned_tube_gap_baselines.png: the share of the heat that reaches the
coolant and the temperature of the plate against the speed, with radiation
at bright and dark fins, and the conductance against the pressure drop.
finned_tube_gap_row.png: the temperature in a row of twelve units with an
inlet and an outlet, and the share of every unit against the periodic one.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.finned_tube_gap OUT_DIR STUDY_DIR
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
    c.set_xlim(8e-4, 120.0)
    c.set_ylim(top=30.0)
    fig.savefig(png, dpi=100)
    plt.close(fig)


def warm_up(study, unit):
    """The number of units over which the air of a row warms up (e-fold): the
    heat the flow carries per kelvin over the heat the tube takes per kelvin
    of the bulk temperature above the coolant, both of the periodic unit."""
    polygons, data = section(study / "branched-1-coarse" / "fields.vtkhdf")
    zone = wanted(data, "zone")
    air = zone == zone_of_air(polygons, zone)
    area = np.array([0.5 * abs(np.dot(p[:, 0], np.roll(p[:, 1], 1)) - np.dot(p[:, 1], np.roll(p[:, 0], 1)))
                     for p in polygons])
    flux = (area * wanted(data, "velocity")[:, 0])[air]
    bulk = np.sum(flux * wanted(data, "temperature")[air]) / flux.sum()
    return 8.825e-4 * 1006.0 * (bulk - 300.0) / (unit["share"] * 800.0 * 0.160 * 0.010)


def row(study, results, png):
    fig, axes = plt.subplots(3, 2, figsize=(14.0, 6.0), height_ratios=[1, 1, 2.6], width_ratios=[60, 1],
                             constrained_layout=True)
    polygons, data = section(study / "row12-1" / "fields.vtkhdf")
    zone = wanted(data, "zone")
    centre = np.array([p[:, 0].mean() for p in polygons])
    # half of the row in each strip: inlet and units 1 to 6, units 7 to 12
    for ax, first in zip(axes[:2, 0], (0.0, 1120.0)):
        part = (centre > first) & (centre < first + 1120.0)
        shown = [p for p, k in zip(polygons, part) if k]
        t = paint(ax, shown, wanted(data, "temperature")[part], 300.0, 340.0)
        outlines(ax, shown, zone[part], 0.5)
        ax.set_xlim(first, first + 1120.0)
    grid = axes[0, 0].get_subplotspec().get_gridspec()
    for ax in axes[:, 1]:
        ax.remove()
    fig.colorbar(t, cax=fig.add_subplot(grid[:2, 1]), label="T (K)", extend="max")
    axes[0, 0].set_title("Twelve units in a row, ambient air enters at 1 m/s: units 1 to 6", fontsize=11)
    axes[1, 0].set_title("units 7 to 12", fontsize=11)
    c, r, unit = axes[2, 0], results["row12-1"], results["branched-1-coarse"]
    n = np.arange(1, len(r["units"]) + 1)
    share = 100 * np.array(r["units"])
    c.bar(n, share, 0.62, color=DESIGNS["branched"][1], alpha=0.85)
    for i, y in zip(n, share):
        inside = y > 8.0
        c.text(i, 2.0 if inside else y + 0.8, f"{y:.0f} %" if y > 1 else f"{y:.1f} %", ha="center",
               color="white" if inside else "black", fontsize=11)
    c.axhline(100 * unit["share"], color="k", ls="--", lw=1.2, label="periodic unit, same mesh")
    length = warm_up(study, unit)
    c.plot(n, 100 * unit["share"] * (1 - np.exp(-(n + 0.5) / length)), "k:", lw=1.6,
           label=f"estimate from the periodic unit: the air warms up over {length:.0f} units")
    c.set_xticks(n, [f"unit {i}" for i in n])
    c.set_xlim(0.4, len(n) + 0.6)
    c.set_ylabel("heat to the coolant\n(% of the plate above)")
    c.set_ylim(0, 110 * unit["share"])
    c.legend(loc="center left", fontsize=10)
    c.grid(axis="y", alpha=0.3)
    fig.savefig(png, dpi=100)
    plt.close(fig)
    print(f"the air of the row warms up over {length:.1f} units")


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    out, study = Path(sys.argv[1]), Path(sys.argv[2])
    results = json.loads((study / "results.json").read_text(encoding="utf-8"))
    fields(study, results, out / "finned_tube_gap_fields.png")
    charts(results, out / "finned_tube_gap_baselines.png")
    row(study, results, out / "finned_tube_gap_row.png")


if __name__ == "__main__":
    main()
