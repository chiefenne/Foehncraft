"""A steady case on a fine mesh started from a run on a coarser one
(step 33, stage AS9b, `[initial.from]`): the under-expanded jet of the
check case, its converged plume on 31 284 cells handed to 171 400 cells by
the conservative overlap transfer and run on.

start_from_mach.png: the Mach number of the old run (the end of the run on
the coarse mesh), on the new mesh in its first outer iteration (the fields
as they were handed over) and at the end of the run on the new mesh, with
the sonic line.

start_from_temperature.png: the temperature at the end of the run on the
new mesh, with the edge of the hot plume (the line where the total
temperature is half way between that of the air and that of the nozzle).

    pip install matplotlib h5py numpy
    python3 -m tools.plot.start_from OUT_DIR OLD_FIELDS NEW_RUN

OLD_FIELDS is the `fields.vtkhdf` of the old run, NEW_RUN the output
directory of the run with `[initial.from]` and `[output] fields_at = [1]`.
If a field is missing the script lists those the file has.
"""

import glob
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from tools.plot.jet_start import T0_INLET, T_AIR, panel, total_temperature


def cells(path):
    """The number of cells of a fields file without the ghost cells of its
    pieces (for the titles)."""
    import h5py

    with h5py.File(path, "r") as f:
        g = f["VTKHDF/internal"]
        if "vtkGhostType" in g["CellData"]:
            return int((g["CellData/vtkGhostType"][:] == 0).sum())
        return int(g["NumberOfCells"][:].sum())


def count(n):
    """1 234 567: thousands separated by a space."""
    return f"{n:,}".replace(",", " ")


def main():
    out, old, run = sys.argv[1:4]
    first = sorted(glob.glob(os.path.join(run, "fields_0*.vtkhdf")))
    end = os.path.join(run, "fields.vtkhdf")
    for path in [old, end] + first[:1]:
        if not os.path.isfile(path):
            sys.exit(f"{path} is missing")
    if not first:
        sys.exit(f"{run} has no fields_NNNNNN.vtkhdf: run the case with [output] fields_at = [1]")
    n_old, n_new = cells(old), cells(end)
    it = int(os.path.basename(first[0])[7:13])
    stages = [
        (f"the old run on {count(n_old)} cells", old),
        (f"handed over to {count(n_new)} cells (outer iteration {it})", first[0]),
        (f"{count(n_new)} cells, end of the run", end),
    ]
    sonic = lambda d: (d["mach"], 1.0, "white")
    fig, axes = plt.subplots(3, 1, figsize=(9.4, 10.2), sharex=True, constrained_layout=True)
    norm = matplotlib.colors.Normalize(0.0, 3.0)
    pcs = [panel(ax, path, "mach", norm, sonic, title) for ax, (title, path) in zip(axes, stages)]
    axes[-1].set_xlabel("x (m)")
    fig.colorbar(pcs[0], ax=axes, label="Mach number", pad=0.01, shrink=0.9)
    fig.suptitle("Under-expanded jet started from a run on a coarser mesh (white: Mach 1)", fontsize=10)
    path = os.path.join(out, "start_from_mach.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(path)

    fig, ax = plt.subplots(1, 1, figsize=(9.4, 3.9), constrained_layout=True)
    edge = lambda d: (total_temperature(d), 0.5 * (T0_INLET + T_AIR), "black")
    pc = panel(ax, end, "temperature", matplotlib.colors.Normalize(150.0, 1750.0), edge, stages[-1][0])
    ax.set_xlabel("x (m)")
    fig.colorbar(pc, ax=ax, label="temperature (K)", pad=0.01)
    fig.suptitle("Temperature of the plume (black: total temperature half way to that of the nozzle)", fontsize=10)
    path = os.path.join(out, "start_from_temperature.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(path)


if __name__ == "__main__":
    main()
