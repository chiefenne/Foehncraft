"""The Rayleigh-Taylor instability of a periodic layer (volume of fluid, L3;
gallery and recipe of the pull request with the VOF restart and the periodic
pairs).

vof_rayleigh_taylor.png: the volume fraction of the heavy fluid (left) and
the vorticity (right) at four times of one run. The left and the right side
of each picture are a periodic pair.

    pip install matplotlib h5py numpy
    target/release/foehn flow examples/cases/flow/vof_rayleigh_taylor.toml --out output/vof_rayleigh_taylor
    python3 -m tools.plot.vof_rayleigh_taylor OUT_DIR output/vof_rayleigh_taylor
"""

import glob
import os
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.plot.colormaps import RAINBOW
from tools.plot.turbulence_fields import read

STEPS = (600, 900, 1200, 1400)


def field(d, name):
    if name in d:
        return d[name]
    have = ", ".join(sorted(d))
    raise SystemExit(f"the fields file has no cell field `{name}`; it has {have}")


def lattice(quads, values):
    """The cell values of a generated 2D box as an array (rows from below)."""
    x, y = quads[:, :, 0].mean(axis=1), quads[:, :, 1].mean(axis=1)
    _, i = np.unique(x.round(9), return_inverse=True)
    _, j = np.unique(y.round(9), return_inverse=True)
    a = np.full((j.max() + 1, i.max() + 1) + values.shape[1:], np.nan)
    a[j, i] = values
    return a


def vorticity(u, h):
    """dv/dx - du/dy by central differences, across the periodic pair in x."""
    dv_dx = (np.roll(u[:, :, 1], -1, axis=1) - np.roll(u[:, :, 1], 1, axis=1)) / (2.0 * h)
    return dv_dx - np.gradient(u[:, :, 0], h, axis=0)


def plot(out, run):
    fig, axes = plt.subplots(len(STEPS), 2, figsize=(13.0, 13.2), constrained_layout=True, sharex=True, sharey=True)
    have = sorted(glob.glob(os.path.join(run, "fields_*.vtkhdf")))
    for row, step in zip(axes, STEPS, strict=True):
        path = os.path.join(run, f"fields_{step:06}.vtkhdf")
        if path not in have:
            raise SystemExit(f"{run} has no {os.path.basename(path)}; it has {', '.join(map(os.path.basename, have))}")
        quads, _, d = read(path)
        with h5py.File(path, "r") as f:
            time = float(f.attrs["time"]) if "time" in f.attrs else float("nan")
        box = [quads[:, :, 0].min(), quads[:, :, 0].max(), quads[:, :, 1].min(), quads[:, :, 1].max()]
        alpha = lattice(quads, field(d, "volume_fraction"))
        omega = vorticity(lattice(quads, field(d, "velocity")), np.ptp(quads[0][:, 0]))
        a = row[0].imshow(alpha, origin="lower", extent=box, cmap=RAINBOW, vmin=0.0, vmax=1.0)
        w = row[1].imshow(omega, origin="lower", extent=box, cmap=RAINBOW, vmin=-20.0, vmax=20.0)
        row[0].set_title(f"t = {time:.2f} s", fontsize=11)
        row[1].set_title(f"t = {time:.2f} s", fontsize=11)
        row[0].set_ylabel("y (m)")
    for ax in axes[-1]:
        ax.set_xlabel("x (m)")
    fig.colorbar(a, ax=axes[:, 0], location="bottom", label="volume fraction of the heavy fluid", shrink=0.8, pad=0.01)
    fig.colorbar(w, ax=axes[:, 1], location="bottom", label="vorticity (1/s)", shrink=0.8, pad=0.01, extend="both")
    fig.suptitle("Rayleigh-Taylor instability, density ratio 3, left and right sides periodic", fontsize=13)
    fig.savefig(os.path.join(out, "vof_rayleigh_taylor.png"), dpi=100)
    plt.close(fig)


def main():
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    os.makedirs(sys.argv[1], exist_ok=True)
    plot(sys.argv[1], sys.argv[2])


if __name__ == "__main__":
    main()
