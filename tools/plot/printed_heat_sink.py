"""The printed heat sinks of Park et al. (2025) in their air duct (stage V1
of the topology plan): the air speed and the temperature in the plane
half way up the fins, the pin array above the topology-optimised sink.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.printed_heat_sink OUT.png PINS_RUN OPTIMISED_RUN

PINS_RUN and OPTIMISED_RUN are the output folders of
`examples/cases/flow/cht_printed_heat_sink_pins.toml` and
`cht_printed_heat_sink_optimised.toml`. A mesh holds one strip of 2.5 mm
between two symmetry planes (half a strip for the pin row); the picture
mirrors it to three strips. The cells that the plane z = 3.5 mm cuts are
drawn with their value, the metal in grey on the left and with its
temperature on the right.
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import h5py
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.colormaps import RAINBOW, SECOND

MM = 1000.0
HEIGHT = 3.5e-3  # the cut, half way up the fins (m)
SHOWN = 7.5  # mm across: three strips of the sink
X_RANGE = (-3.0, 26.0)  # mm; the sink is 0 to 20 mm


def cut(run: Path):
    """The plan polygons (mm) of the cells that the plane cuts, and their
    speed, temperature and whether they are metal. The mesh is swept along
    z, so the nodes of a cell with the smaller z are its plan. A run on
    several threads writes its cells in pieces, each with its own points
    and with copies of its neighbours' cells (ghosts), which are left out."""
    with h5py.File(run / "fields.vtkhdf", "r") as f:
        block = f["VTKHDF/internal"]
        points = block["Points"][:]
        offsets = block["Offsets"][:]
        nodes = block["Connectivity"][:]
        speed = block["CellData/speed"][:]
        temperature = block["CellData/temperature"][:]
        zone = block["CellData/zone"][:]
        ghost = block["CellData/vtkGhostType"][:] if "vtkGhostType" in block["CellData"] else np.zeros(len(zone))
        pieces = list(zip(block["NumberOfPoints"][:], block["NumberOfCells"][:], block["NumberOfConnectivityIds"][:]))
        names = dict(n.decode().strip().split("=")[::-1] for n in block["FieldData/zone_names"][:])
    air = int(names["air"])
    polygons, picked = [], []
    first_point = first_cell = first_node = first_offset = 0
    for n_points, n_cells, n_nodes in pieces:
        xyz = points[first_point : first_point + n_points]
        z = xyz[:, 2]
        starts = offsets[first_offset : first_offset + n_cells + 1]
        ids_all = nodes[first_node : first_node + n_nodes]
        low = np.minimum.reduceat(z[ids_all], starts[:-1])
        high = np.maximum.reduceat(z[ids_all], starts[:-1])
        own = ghost[first_cell : first_cell + n_cells] == 0
        for cell in np.nonzero((low < HEIGHT) & (high >= HEIGHT) & own)[0]:
            ids = ids_all[starts[cell] : starts[cell + 1]]
            ids = ids[z[ids] < 0.5 * (low[cell] + high[cell])]
            xy = xyz[ids, :2] * MM
            centre = xy.mean(axis=0)
            order = np.argsort(np.arctan2(xy[:, 1] - centre[1], xy[:, 0] - centre[0]))
            polygons.append(xy[order])
            picked.append(first_cell + cell)
        first_point += n_points
        first_cell += n_cells
        first_node += n_nodes
        first_offset += n_cells + 1
    picked = np.array(picked)
    return polygons, speed[picked], temperature[picked], zone[picked] != air


def copies(polygons):
    """How often the mesh fits into the picture, and its width (mm)."""
    width = max(p[:, 1].max() for p in polygons)
    return round(SHOWN / width), width


def mirrored(polygons):
    """The mesh and its mirror images, side by side across the picture."""
    count, width = copies(polygons)
    out = []
    for k in range(count):
        for p in polygons:
            q = p.copy()
            q[:, 1] = k * width + (q[:, 1] if k % 2 == 0 else width - q[:, 1])
            out.append(q)
    return out


def panel(ax, fig, polygons, values, cmap, limits, label, metal=None):
    count, _ = copies(polygons)
    values = np.tile(values, count)
    shown = PolyCollection(mirrored(polygons), array=values, cmap=cmap, edgecolors="face", linewidths=0.2)
    shown.set_clim(*limits)
    ax.add_collection(shown)
    if metal is not None:
        grey = [p for p, m in zip(mirrored(polygons), np.tile(metal, count)) if m]
        ax.add_collection(PolyCollection(grey, facecolors="#b8b8b8", edgecolors="#b8b8b8", linewidths=0.2))
    ax.set_xlim(*X_RANGE)
    ax.set_ylim(0.0, SHOWN)
    ax.set_aspect("equal")
    ax.set_ylabel("y (mm)")
    fig.colorbar(shown, ax=ax, label=label, shrink=0.9, pad=0.02)


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    out, runs = Path(sys.argv[1]), [Path(p) for p in sys.argv[2:4]]
    cuts = [cut(run) for run in runs]
    top_speed = max(c[1].max() for c in cuts)
    span = (min(c[2].min() for c in cuts), max(c[2].max() for c in cuts))
    fig, axes = plt.subplots(2, 2, figsize=(15.5, 5.6), constrained_layout=True)
    titles = ("Pin array (the reference)", "Topology-optimised fins")
    for row, (polygons, speed, temperature, metal) in enumerate(cuts):
        panel(axes[row, 0], fig, polygons, speed, RAINBOW, (0.0, top_speed), "air speed (m/s)", metal)
        panel(axes[row, 1], fig, polygons, temperature, SECOND, span, "temperature (K)")
        axes[row, 0].set_title(f"{titles[row]}: air speed half way up the fins, air from the left")
        axes[row, 1].set_title(f"{titles[row]}: temperature of air and metal")
    for ax in axes[1]:
        ax.set_xlabel("x (mm)")
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=120)


if __name__ == "__main__":
    main()
