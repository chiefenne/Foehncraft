"""Pictures of particle runs (step 40, L56; gallery 471).

    pip install matplotlib h5py numpy
    python3 -m tools.plot.sph column OUT.png RUN     water column against Martin & Moyce
    python3 -m tools.plot.sph drum OUT.png RUN       three bars in a drum of oil
    python3 -m tools.plot.sph fine OUT.png RUN       the drum with fine particles at the bars
    python3 -m tools.plot.sph cylinders OUT.png RUN  velocity against the exact profile
    python3 -m tools.plot.sph block OUT.png RUN      the 3D water column on a block

RUN is the output folder of `sph.run`.
"""
import csv
import json
import os
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.plot.colormaps import RAINBOW
from tools.plot.vof_dam_break import MEASURED_T, MEASURED_Z

DPI = 110


def frames(run):
    """Times and paths of the particle files, from series.json."""
    with open(os.path.join(run, "series.json"), encoding="utf-8") as f:
        entries = json.load(f)["entries"]
    return [(e["time"], os.path.join(run, e["files"]["particles"])) for e in entries]


def nearest(run, time):
    return min(frames(run), key=lambda f: abs(f[0] - time))


def read(path, *names):
    """Positions, the mask of the liquid, and the named point fields."""
    with h5py.File(path, "r") as f:
        root = f["VTKHDF"]
        data = root["PointData"]
        for n in names:
            if n not in data:
                raise SystemExit(f"{path} has no field `{n}`; it has {', '.join(sorted(data))}")
        return (root["Points"][:], data["kind"][:] == 0, *[data[n][:] for n in names])


def table(run):
    with open(os.path.join(run, "sph.csv"), encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}


def column(out, run):
    """The collapsing water column: pressure at four times, and the front."""
    fig = plt.figure(figsize=(11, 7.4))
    grid = fig.add_gridspec(4, 2, width_ratios=[1.45, 1], hspace=0.5, wspace=0.2)
    left = []
    for k, t in enumerate((0.1, 0.2, 0.4, 0.6)):
        a = fig.add_subplot(grid[k, 0])
        time, path = nearest(run, t)
        x, liquid, p = read(path, "pressure")
        m = a.scatter(x[liquid, 0], x[liquid, 1], c=p[liquid], s=1.6, lw=0, cmap=RAINBOW, vmin=0, vmax=800)
        a.set(xlim=(0, 0.6), ylim=(0, 0.17), aspect="equal", title=f"t = {time:.2f} s")
        a.tick_params(labelsize=8)
        left.append(a)
    fig.colorbar(m, ax=left, label="pressure (Pa)", orientation="horizontal", fraction=0.03, pad=0.07)
    a = fig.add_subplot(grid[:, 1])
    d = table(run)
    width = 0.05715
    a.plot(d["time"] * np.sqrt(2 * 9.81 / width), d["x_max"] / width, "-", color="#1f6fd0", label="particles")
    a.plot(MEASURED_T, MEASURED_Z, "ko", mfc="white", label="Martin & Moyce 1952 (measured)")
    a.set(xlim=(0, 5.2), ylim=(1, 8), xlabel="T = t √(2g/a)", ylabel="front Z = z/a")
    a.grid(alpha=0.3)
    a.legend()
    fig.savefig(out, dpi=DPI, bbox_inches="tight")


def drum(out, run):
    """Three bars in a drum: speed of the oil at six times."""
    fig, axes = plt.subplots(2, 3, figsize=(12, 8.2), layout="constrained")
    for a, t in zip(axes.flat, (0.0, 0.1, 0.2, 0.4, 0.65, 1.0), strict=True):
        time, path = nearest(run, t)
        x, liquid, v = read(path, "velocity")
        wall = ~liquid
        a.scatter(x[wall, 0], x[wall, 1], s=2.5, lw=0, c="0.55")
        speed = np.linalg.norm(v[liquid], axis=1)
        m = a.scatter(x[liquid, 0], x[liquid, 1], c=speed, s=3.6, lw=0, cmap=RAINBOW, vmin=0, vmax=1)
        a.set(aspect="equal", title=f"t = {time:.2f} s")
        a.axis("off")
    fig.colorbar(m, ax=axes, label="speed of the oil (m/s)", fraction=0.025)
    fig.savefig(out, dpi=DPI)


def fine(out, run):
    """The drum with fine particles at the bars: their size and speed."""
    fig, axes = plt.subplots(2, 3, figsize=(12, 8.2), layout="constrained")
    points = 72 * 3.75 / 0.21  # of the paper per metre
    for k, t in enumerate((0.1, 0.45, 0.9)):
        time, path = nearest(run, t)
        x, liquid, v, volume = read(path, "velocity", "volume")
        size = np.sqrt(volume)
        speed = np.linalg.norm(v, axis=1)
        for a, c, cmap, top in ((axes[0, k], size * 1e3, RAINBOW + "_r", 2.4), (axes[1, k], speed, RAINBOW, 1.0)):
            a.scatter(x[~liquid, 0], x[~liquid, 1], s=(size[~liquid] * points) ** 2, lw=0, c="0.6")
            m = a.scatter(x[liquid, 0], x[liquid, 1], c=c[liquid], s=(size[liquid] * points) ** 2, lw=0,
                          cmap=cmap, vmin=0.8 if top > 1 else 0, vmax=top)
            a.set(aspect="equal", xlim=(-0.105, 0.105), ylim=(-0.105, 0.105))
            a.axis("off")
            if k == 2:
                fig.colorbar(m, ax=axes[0 if top > 1 else 1], fraction=0.025,
                             label="size of the particles (mm)" if top > 1 else "speed of the oil (m/s)")
        axes[0, k].set_title(f"t = {time:.2f} s")
    fig.savefig(out, dpi=DPI)


def cylinders(out, run):
    """Circular Couette flow: the speed, the profile and the torque."""
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(14, 4.3), layout="constrained")
    x, liquid, v = read(frames(run)[-1][1], "velocity")
    x, v = x[liquid], v[liquid]
    speed = np.linalg.norm(v, axis=1)
    m = a.scatter(x[:, 0], x[:, 1], c=speed, s=6, lw=0, cmap=RAINBOW)
    a.set(aspect="equal")
    a.axis("off")
    fig.colorbar(m, ax=a, label="speed (m/s)")
    r = np.hypot(x[:, 0], x[:, 1])
    u = (x[:, 0] * v[:, 1] - x[:, 1] * v[:, 0]) / r
    b.plot(r * 1e3, u, ".", ms=2, color="#1f6fd0", label="particles")
    q = np.linspace(0.05, 0.1, 100)
    b.plot(q * 1e3, 10 * 0.0025 / 0.75 * (1 / q - q / 0.01), "k-", label="exact")
    b.set(xlabel="radius (mm)", ylabel="tangential velocity (m/s)")
    b.legend()
    d = table(run)
    exact = 4 * np.pi * 0.01 * 0.0025 * 10 / 0.0075
    c.plot(d["time"], d["outer_tz"], color="#1f6fd0", label="outer")
    c.plot(d["time"], -d["inner_tz"], color="#d9480f", label="inner")
    c.axhline(exact, color="k", lw=1, label="exact, steady")
    c.set(ylim=(0, 0.8), xlabel="time (s)", ylabel="torque (N m per metre)")
    c.legend()
    fig.savefig(out, dpi=DPI)


def block(out, run):
    """The 3D column on a block: four times, coloured by the speed."""
    fig = plt.figure(figsize=(13, 8.6))
    for k, t in enumerate((0.3, 0.5, 0.8, 1.2)):
        a = fig.add_subplot(2, 2, k + 1, projection="3d", computed_zorder=False)
        time, path = nearest(run, t)
        x, liquid, v = read(path, "velocity")
        lo, hi = np.array([0.6635, 0.2985, 0.0]), np.array([0.8245, 0.7015, 0.161])
        a.bar3d(*lo, *(hi - lo), color="0.6", shade=True, zorder=1)
        x, v = x[liquid], v[liquid]
        speed = np.linalg.norm(v, axis=1)
        m = a.scatter(x[:, 0], x[:, 1], x[:, 2], c=speed, s=2.2, lw=0, cmap=RAINBOW, vmin=0, vmax=4,
                      depthshade=False, zorder=2)
        a.set(xlim=(0, 3.22), ylim=(0, 1), zlim=(0, 1), title=f"t = {time:.2f} s")
        a.set_box_aspect((3.22, 1, 1), zoom=0.97)
        a.view_init(24, -118)
        a.set_axis_off()
    fig.subplots_adjust(0, 0, 0.93, 0.96, 0, 0.02)
    fig.colorbar(m, cax=fig.add_axes([0.94, 0.25, 0.012, 0.5]), label="speed (m/s)")
    fig.savefig(out, dpi=DPI)


if __name__ == "__main__":
    pictures = {"column": column, "drum": drum, "fine": fine, "cylinders": cylinders, "block": block}
    if len(sys.argv) != 4 or sys.argv[1] not in pictures:
        raise SystemExit(__doc__)
    pictures[sys.argv[1]](sys.argv[2], sys.argv[3])
