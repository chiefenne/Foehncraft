"""The Mach disk of an under-expanded round jet against the measured law
(step 33, stage AS9, check V10).

round_jet_fields.png: the Mach number (above the axis) and the temperature
(below it) of every given run, with the sonic line and the measured
position of the Mach disk.

round_jet_disk.png: the Mach number along the axis of every run, and the
computed positions of the Mach disk against the measured law.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.round_jet OUT_DIR RUN [RUN ...]

with output directories of examples/cases/flow/underexpanded_round_jet.toml
(`--set boundary.nozzle_inlet.total_pressure=...` for other ratios).

`python3 -m tools.plot.round_jet --disk RUN` prints the position of the
disk only; it needs no package.

The measured law is that of Ashkenas & Sherman (1966), x/D = 0.67
sqrt(p0/pa), from their experiments at p0/pa of 15 and more; Crist,
Sherman & Glass (1966) give sqrt(p0/pa / 2.4) = 0.645 sqrt(p0/pa), 3.7 %
shorter. The disk is where the Mach number on the axis falls through 1.
"""

import csv
import math
import os
import sys
import tomllib

#: the exit diameter of the nozzle (m)
EXIT = 0.01

#: the measured law x/D = ASHKENAS_SHERMAN sqrt(p0/pa)
ASHKENAS_SHERMAN = 0.67


def law(ratio):
    """The measured distance of the Mach disk from the exit over the exit diameter."""
    return ASHKENAS_SHERMAN * math.sqrt(ratio)


def conditions(run):
    """p0/pa and the specific gas constant and γ of a run."""
    with open(os.path.join(run, "case.resolved.toml"), "rb") as f:
        case = tomllib.load(f)
    gas = case["materials"]["gas"]
    r = 8.314462618 / gas["molar_mass"]
    cp = gas["specific_heat"]
    p_op = case["fluid"]["operating_pressure"]
    total = case["boundary"]["nozzle_inlet"]["total_pressure"]
    # the resolved case keeps the pressures relative to the operating one
    if case["fluid"].get("pressure_values") == "gauge":
        total += p_op
    return total / p_op, r, cp / (cp - r)


def axis(run):
    """(x/D, Mach) along the axis of a run."""
    _, r, gamma = conditions(run)
    with open(os.path.join(run, "line_axis.csv"), encoding="utf-8") as f:
        rows = csv.DictReader(line for line in f if not line.startswith("#"))
        points = [
            (float(q["x"]) / EXIT, math.hypot(float(q["u"]), float(q["v"])) / math.sqrt(gamma * r * float(q["temperature"])))
            for q in rows
        ]
    return points


def disk(run):
    """The Mach disk of a run: its place x/D, the largest Mach number ahead of it, p0/pa and the measured place."""
    points = axis(run)
    ratio, _, _ = conditions(run)
    peak = max(range(len(points)), key=lambda i: points[i][1])
    place = math.nan
    for (x0, m0), (x1, m1) in zip(points[peak:], points[peak + 1:]):
        if m0 >= 1.0 > m1:
            place = x0 + (m0 - 1.0) / (m0 - m1) * (x1 - x0)
            break
    return {"x": place, "mach_ahead": points[peak][1], "ratio": ratio, "measured": law(ratio)}


def describe(run):
    d = disk(run)
    return (
        f"p0/pa {d['ratio']:.2f}: Mach disk at x/D {d['x']:.3f}, measured {d['measured']:.3f} "
        f"({100 * (d['x'] / d['measured'] - 1):+.1f} %), Mach {d['mach_ahead']:.2f} ahead of it"
    )


def main():
    if len(sys.argv) >= 3 and sys.argv[1] == "--disk":
        for run in sys.argv[2:]:
            print(describe(run))
        return
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    import h5py
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.tri as mtri
    import numpy as np
    from matplotlib.collections import PolyCollection

    from tools.plot.colormaps import RAINBOW
    from tools.plot.vtkhdf import internal

    out, runs = sys.argv[1], sys.argv[2:]
    disks = [disk(run) for run in runs]
    x_range, r_max = (-0.6, 6.0), 1.75

    def read(path):
        """The faces of the cells on one plane of the wedge (n, 4, 2), in (x, radius), and the fields."""
        with h5py.File(path, "r") as f:
            g = internal(f)
            points, nodes, offsets = g["Points"][:], g["Connectivity"][:], g["Offsets"][:]
            data = {k: g["CellData"][k][:] for k in g["CellData"]}
        quads = np.empty((len(offsets) - 1, 4, 2))
        for i, (a, b) in enumerate(zip(offsets[:-1], offsets[1:])):
            p = points[nodes[a:b]]
            # four nodes of a hexahedron, two of a prism on the axis and two on the plane
            p = p[np.argsort(p[:, 2], kind="stable")[:4]]
            p = np.column_stack([p[:, 0], np.hypot(p[:, 1], p[:, 2])])
            c = p - p.mean(axis=0)
            quads[i] = p[np.argsort(np.arctan2(c[:, 1], c[:, 0]))]
        return quads, data

    def half(ax, quads, values, side, norm, cmap):
        q = quads / EXIT
        c = q.mean(axis=1)
        keep = (c[:, 0] > x_range[0] - 0.2) & (c[:, 0] < x_range[1] + 0.2) & (c[:, 1] < r_max + 0.2)
        q = q[keep].copy()
        q[:, :, 1] *= side
        pc = PolyCollection(q, array=values[keep], cmap=cmap, norm=norm, edgecolors="face", linewidths=0.3, antialiased=False)
        ax.add_collection(pc)
        return pc, c[keep], keep

    fig, axes = plt.subplots(len(runs), 1, figsize=(9.6, 3.7 * len(runs) + 0.4), sharex=True, constrained_layout=True, squeeze=False)
    mach_norm = matplotlib.colors.Normalize(0.0, 5.0)
    heat_norm = matplotlib.colors.Normalize(50.0, 300.0)
    for ax, run, d in zip(axes[:, 0], runs, disks):
        path = os.path.join(run, "fields.vtkhdf")
        quads, data = read(path)
        for name in ("mach", "temperature"):
            if name not in data:
                sys.exit(f"{path} has no field {name!r}; it has: {', '.join(sorted(data))}")
        top, c, keep = half(ax, quads, data["mach"], 1.0, mach_norm, RAINBOW)
        low, _, _ = half(ax, quads, data["temperature"], -1.0, heat_norm, "inferno")
        tri = mtri.Triangulation(c[:, 0], c[:, 1])
        xy = c[tri.triangles]
        tri.set_mask(np.ptp(xy[:, :, 0], axis=1) + np.ptp(xy[:, :, 1], axis=1) > 0.4)
        ax.tricontour(tri, data["mach"][keep], levels=[1.0], colors="white", linewidths=0.9)
        ax.plot([d["measured"]] * 2, [0.0, r_max], color="black", linewidth=1.2, linestyle="--")
        ax.text(d["measured"] + 0.05, r_max - 0.08, "measured Mach disk", va="top", fontsize=9, color="white")
        ax.set_xlim(*x_range)
        ax.set_ylim(-r_max, r_max)
        ax.set_aspect("equal")
        ax.set_ylabel("r/D")
        ax.set_title(f"p₀/pₐ = {d['ratio']:.0f}: Mach number above the axis, temperature below it", loc="left", fontsize=10)
    axes[-1, 0].set_xlabel("x/D")
    fig.colorbar(top, ax=axes[:, 0], label="Mach number (white line: 1)", pad=0.01, shrink=0.9)
    fig.colorbar(low, ax=axes[:, 0], label="temperature (K)", pad=0.01, shrink=0.9)
    path = os.path.join(out, "round_jet_fields.png")
    fig.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(fig)
    print(path)

    fig, (left, right) = plt.subplots(1, 2, figsize=(9.6, 3.9), constrained_layout=True)
    colours = plt.get_cmap("viridis")(np.linspace(0.1, 0.8, len(runs)))
    for run, d, colour in zip(runs, disks, colours):
        points = axis(run)
        left.plot([p[0] for p in points], [p[1] for p in points], color=colour, label=f"p₀/pₐ = {d['ratio']:.0f}")
        left.axvline(d["measured"], color=colour, linestyle="--", linewidth=0.9)
        right.plot(d["ratio"], d["x"], "o", color=colour, markersize=8)
    left.set_xlim(0.0, 6.0)
    left.set_ylim(bottom=0.0)
    left.set_xlabel("x/D")
    left.set_ylabel("Mach number on the axis")
    left.legend(frameon=False, title="dashed: measured disk")
    ratios = np.linspace(5.0, 1.15 * max(d["ratio"] for d in disks), 100)
    right.plot(ratios, ASHKENAS_SHERMAN * np.sqrt(ratios), color="black", label="Ashkenas & Sherman 1966: 0.67 √(p₀/pₐ)")
    right.plot(ratios, np.sqrt(ratios / 2.4), color="black", linestyle=":", label="Crist, Sherman & Glass 1966: √(p₀/pₐ/2.4)")
    right.plot([], [], "o", color="grey", label="computed")
    right.set_xlabel("p₀/pₐ")
    right.set_ylabel("Mach disk x/D")
    right.legend(frameon=False, fontsize=8.5)
    path = os.path.join(out, "round_jet_disk.png")
    fig.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(fig)
    print(path)


if __name__ == "__main__":
    main()
