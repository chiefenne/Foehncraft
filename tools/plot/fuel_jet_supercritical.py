"""A jet of n-dodecane above its critical point into hot nitrogen at 6 MPa
with the Peng-Robinson mixture and with the ideal gas (Spray A, SA5, D317;
gallery and recipe of the SA5 pull request).

fuel_jet_supercritical.png: the density (left) and the temperature (right)
of the two steady runs with the same fuel mass flow, mirrored at
the symmetry plane of the jet; right, the temperature of every cell over its
fuel mass fraction against the adiabatic mixing line of the two streams
with the same equation of state.

    pip install matplotlib h5py numpy
    target/release/foehn flow examples/cases/flow/fuel_jet_supercritical.toml --out output/jet_real
    target/release/foehn flow examples/cases/flow/fuel_jet_supercritical.toml --set species.equation_of_state=ideal-gas --out output/jet_ideal
    cargo run --release -p foehncraft-particles --example spray_a_mixing_line -- output/spray_a_mixing_line
    python3 -m tools.plot.fuel_jet_supercritical OUT_DIR output/jet_ideal output/jet_real output/spray_a_mixing_line/jet_line.csv
"""
import csv
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402

from tools.plot.colormaps import RAINBOW  # noqa: E402
from tools.plot.spray_a_distortion import FUEL, plane  # noqa: E402

RUNS = ["ideal gas", "Peng-Robinson"]
# the mixing line of each run in jet_line.csv
LINES = ["ideal", "frozen"]
COLOURS = ["tab:blue", "crimson"]
# field, label, colour limits
FIELDS = [("density", "density (kg/m³)", None), ("temperature", "temperature (K)", (680.0, 900.0))]
XMAX, YMAX = 40.0, 6.0


def draw(ax, quads, values, limits):
    for sign in (1.0, -1.0):
        q = quads.copy() * 1000.0
        q[:, :, 1] *= sign
        pc = PolyCollection(q, array=values, cmap=RAINBOW, edgecolors="face", linewidths=0.1)
        pc.set_clim(*limits)
        ax.add_collection(pc)
    ax.set_xlim(0.0, XMAX)
    ax.set_ylim(-YMAX, YMAX)
    ax.set_aspect("equal")
    return pc


def mixing(ax, runs, path):
    with open(path, encoding="utf-8") as f:
        table = list(csv.DictReader(f))
    for (_, data), name, line, colour in zip(runs, RUNS, LINES, COLOURS):
        ax.scatter(data[FUEL], data["temperature"], s=3, color=colour, alpha=0.35, lw=0)
        pts = [(float(r["Z"]), float(r["T"])) for r in table if r["model"] == line]
        ax.plot(*zip(*pts), color="black", lw=1.0)
        ax.plot([], [], marker="o", ls="none", color=colour, ms=4, label=f"cells, {name}")
    ax.plot([], [], color="black", lw=1.0, label="mixing line of the equation of state")
    ax.set_xlabel("n-dodecane mass fraction")
    ax.set_ylabel("temperature (K)")
    ax.set_title("every cell against the mixing line", fontsize=10)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)


def main(out, dirs, line):
    runs = [plane(os.path.join(d, "fields.vtkhdf")) for d in dirs]
    fig = plt.figure(figsize=(16.0, 5.2), layout="constrained")
    left, right = fig.subfigures(1, 2, width_ratios=[2.9, 1.0])
    axes = left.subplots(2, 2, sharex=True, sharey=True)
    for col, (name, label, limits) in enumerate(FIELDS):
        for _, data in runs:
            if name not in data:
                raise SystemExit(f"no cell field `{name}`; there are {', '.join(sorted(data))}")
        lim = limits or (min(d[name].min() for _, d in runs), max(d[name].max() for _, d in runs))
        for row, (quads, data) in enumerate(runs):
            ax = axes[row, col]
            pc = draw(ax, quads, data[name], lim)
            end = f"up to {data[name].max():.0f} kg/m³" if col == 0 else f"down to {data[name].min():.0f} K"
            ax.set_title(f"{RUNS[row]}, {end}", fontsize=10)
            if col == 0:
                ax.set_ylabel("y (mm)")
            if row == 1:
                ax.set_xlabel("x (mm)")
        left.colorbar(pc, ax=axes[:, col], label=label, location="bottom", shrink=0.7)
    mixing(right.subplots(), runs, line)
    path = os.path.join(out, "fuel_jet_supercritical.png")
    fig.savefig(path, dpi=100)
    print(path)


if __name__ == "__main__":
    if len(sys.argv) != 5:
        raise SystemExit(__doc__)
    os.makedirs(sys.argv[1], exist_ok=True)
    main(sys.argv[1], sys.argv[2:4], sys.argv[4])
