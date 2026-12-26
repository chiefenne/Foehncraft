"""A moulded ABS strip against a measurement (step 41, stages P3 and R2).

The temperature, the pressure and the density in the strip in the packing
stage (the height drawn 40 times too large), the pressure at two places
over the cycle and the residual stress over the thickness against
Zoetelief, Douven & Ingen Housz, Polym. Eng. Sci. 36 (1996) 1886.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.moulding_measured FILE.png CYCLE SLAB ELASTIC

with the result folders that `python3 tools/check/moulding_measured.py`
makes: the flow run, and the stress march with and without relaxation.
"""

import json
import os
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.check.moulding_measured import AIR, P2, P3, STRESS, pressures, stress

AT = 5.0  # s, the time of the fields


def lattice(folder, time):
    """The corner lines and the cell fields of the run at `time`, sorted
    along the strip and across it."""
    with open(os.path.join(folder, "series.json"), encoding="utf-8") as f:
        entries = json.load(f)["entries"]
    entry = min(entries, key=lambda e: abs(e["time"] - time))
    with h5py.File(os.path.join(folder, entry["files"]["fields"])) as f:
        g = f["VTKHDF/internal"] if "VTKHDF/internal" in f else f["VTKHDF"]
        points = g["Points"][()]
        cells = g["Connectivity"][()].reshape(-1, 8)
        data = {k: g["CellData"][k][()] for k in ("temperature", "pressure", "melt_density")}
    centre = points[cells].mean(axis=1)
    order = np.lexsort((np.round(centre[:, 1], 9), np.round(centre[:, 0], 9)))
    x, y = (np.unique(np.round(points[:, i], 9)) for i in (0, 1))
    shape = (len(x) - 1, len(y) - 1)
    return entry["time"], x, y, {k: v[order].reshape(shape) for k, v in data.items()}


def main():
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    out, cycle, slab, elastic = sys.argv[1:]
    time, x, y, d = lattice(cycle, AT)
    fig = plt.figure(figsize=(12.0, 10.5), constrained_layout=True)
    grid = fig.add_gridspec(4, 2, height_ratios=[1, 1, 1, 3.4])
    for i, (values, name, colours) in enumerate((
        (d["temperature"], "temperature (K)", "inferno"),
        ((d["pressure"] - AIR) / 1e6, "pressure (MPa)", "viridis"),
        (d["melt_density"], "density (kg/m³)", "cividis"),
    )):  # fmt: skip
        ax = fig.add_subplot(grid[i, :])
        m = ax.pcolormesh(x * 1e3, y * 1e3, values.T, cmap=colours, shading="flat")
        fig.colorbar(m, ax=ax, pad=0.01, label=name)
        ax.set_ylabel("height (mm)")
        for place, label in ((50, "P2"), (255, "P3")):
            ax.plot([place], [1.25], "o", ms=5, mfc="white", mec="black")
            ax.annotate(label, (place, 1.25), (5, 5), textcoords="offset points", color="white", fontweight="bold")
        if i == 0:
            ax.set_title(f"ABS strip of 300 mm, {time:.0f} s after the start (the gate is on the left)", loc="left")
    ax.set_xlabel("place along the strip (mm)")
    ax = fig.add_subplot(grid[3, 0])
    t, p2, p3 = pressures(cycle)
    for name, p, measured, colour in (("P2, 50 mm", p2, P2, "tab:red"), ("P3, 255 mm", p3, P3, "tab:blue")):
        ax.plot(t, p, color=colour, label=f"{name}: computed")
        ax.plot(*zip(*measured, strict=True), "o", color=colour, mfc="none", label=f"{name}: measured")
    ax.set(xlabel="time (s)", ylabel="pressure (MPa)", xlim=(0, 20), ylim=(-2, 55))
    ax.set_title("Pressure in the cavity", loc="left")
    ax.legend()
    ax.grid(alpha=0.3)
    ax = fig.add_subplot(grid[3, 1])
    for folder, name, style in ((slab, "computed, with relaxation", "-"), (elastic, "computed, elastic", "--")):
        z, s = stress(folder)
        ax.plot(z, s, style, color="tab:green", label=name)
    ax.plot(*zip(*STRESS, strict=True), "ko", mfc="none", label="measured (removal of layers)")
    ax.axhline(0, color="grey", lw=0.8)
    ax.set(xlabel="place over half the thickness", ylabel="stress along the strip (MPa)")
    ax.set_title("Stress left in the cold part, half way along", loc="left")
    ax.legend()
    ax.grid(alpha=0.3)
    fig.savefig(out, dpi=110)


if __name__ == "__main__":
    main()
