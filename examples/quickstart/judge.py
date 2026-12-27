"""Measures several runs of the quick start against the one on the finest
mesh (docs/quickstart.md).

    pip install numpy scipy h5py
    python3 judge.py run_reference run_coarse run_block run_p run_ti run_fine

The first run is the reference. The temperature is compared at the same
points inside the pipe on every mesh, up to 3 diameters behind the branch
and from there to 8 diameters.
"""
import csv
import sys

import numpy as np
from scipy.spatial import cKDTree

from refine import read

DIAMETER, WALL = 0.05, 0.0025  # m; the points keep 2.5 mm from the wall


def points():
    r = DIAMETER / 2 - WALL
    across = np.arange(-r, r + 1e-9, 0.0015)
    x, y, z = np.meshgrid(across[across < 0], np.arange(-0.02, 8 * DIAMETER, 0.004), across, indexing="ij")
    inside = x**2 + z**2 < r**2
    return np.c_[x[inside], y[inside], z[inside]]


def temperature(run, at):
    """The temperature at the points: the nearest 8 cells, the closer the more."""
    centres, data, *_ = read(run)
    distance, near = cKDTree(centres).query(at, 8)
    weight = 1 / (distance**2 + 1e-10)
    return len(centres), (data["temperature"][near] * weight).sum(1) / weight.sum(1)


def pressure_drop(run):
    with open(f"{run}/monitors.csv") as f:
        last = list(csv.reader(line for line in f if not line.startswith("#")))[-1]
    return float(last[2]) - 101325


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    at = points()
    near = at[:, 1] < 3 * DIAMETER
    print(f"{'run':<16}{'cells':>9}{'mean error to 3 D':>20}{'3 D to 8 D':>13}{'pressure drop':>16}")
    for i, run in enumerate(sys.argv[1:]):
        cells, t = temperature(run, at)
        if i == 0:
            reference, first, behind = t, "reference", ""
        else:
            error = np.abs(t - reference)
            first, behind = f"{error[near].mean():.1f} K", f"{error[~near].mean():.1f} K"
        print(f"{run:<16}{cells:>9}{first:>20}{behind:>13}{pressure_drop(run):>13.0f} Pa")


if __name__ == "__main__":
    main()
