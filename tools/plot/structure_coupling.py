"""Elastic structures in a flow (stage MS6, gallery and recipe 529).

structure_coupling_reed.png: the speed of the water around the reed of
fsi_reed_valve.toml while it opens, on its stop, and while it closes.

structure_coupling_flag.png: the speed and the pressure around the
elastic flag of Turek and Hron (FSI1), with the bend drawn 20 times.

structure_coupling_histories.png: the elastic bottom of a liquid layer
against its exact motion, and the lift of the reed with the pressure at the
inlet and the forces of the seat and the stop.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.structure_coupling OUT_DIR BEAM FLAG REED

with the output directories of the three cases
examples/cases/flow/fsi_liquid_beam.toml, fsi_flag.toml and
fsi_reed_valve.toml. If a field is missing the script lists those the file
has.
"""

import csv
import glob
import math
import os
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.colormaps import RAINBOW
from tools.plot.turbulence_fields import read

GREY, BLUE, RED, GREEN = "#8a8a8a", "#1f5fa8", "#c0392b", "#2e8b57"
MM = 1e3


def table(path):
    lines = [ln for ln in open(path, encoding="utf-8") if not ln.startswith("#")]
    return list(csv.DictReader(lines))


def column(rows, name):
    if name not in rows[0]:
        sys.exit(f"no column {name!r}; there are: {', '.join(rows[0])}")
    return np.array([float(r[name]) for r in rows])


def field(d, name, path):
    if name not in d:
        sys.exit(f"{path} has no field {name!r}; it has: {', '.join(sorted(d))}")
    return d[name]


def exact_beam(t, liquid=1000.0, depth=0.5):
    """The exact displacement of the end of the elastic bottom: modes
    cos(n pi x) of the strip of liquid_beam.toml (E 1 GPa, 10 mm, 1000 kg/m3)
    with the added mass rho tanh(k H)/k of the liquid of depth H whose top
    is at a constant pressure, under loads of 6 N/m of opposite sign."""
    u = np.zeros_like(t)
    for n in (1, 3, 5, 7):
        k = n * math.pi
        stiffness = 1e9 * 0.01**3 / 12 * k**4
        mass = 1000.0 * 0.01 + liquid * math.tanh(k * depth) / k
        load = 4 * 6.0 / k * math.sin(k / 2)
        u += load / stiffness * (1 - np.cos(math.sqrt(stiffness / mass) * t))
    return u


def cells(ax, quads, v, norm, window, scale=1.0):
    c = quads.mean(axis=1)
    (xa, xb), (ya, yb) = window
    dx, dy = 0.05 * (xb - xa), 0.05 * (yb - ya)
    keep = (c[:, 0] > xa - dx) & (c[:, 0] < xb + dx) & (c[:, 1] > ya - dy) & (c[:, 1] < yb + dy)
    # no antialiasing: the seams of thin cells would show as lines
    pc = PolyCollection(quads[keep] * scale, array=v[keep], cmap=RAINBOW, norm=norm, edgecolors="face",
                        linewidths=0.2, antialiased=False)
    ax.add_collection(pc)
    ax.set_xlim(xa * scale, xb * scale)
    ax.set_ylim(ya * scale, yb * scale)
    ax.set_aspect("equal")
    return pc


def moved_fields(run):
    """The field files of a run by step, the last state left out."""
    found = {}
    for path in glob.glob(os.path.join(run, "fields_*.vtkhdf")):
        m = re.fullmatch(r"fields_(\d+)\.vtkhdf", os.path.basename(path))
        if m:
            found[int(m.group(1))] = path
    if not found:
        sys.exit(f"{run} has no fields_<step>.vtkhdf: run the case with its [output] fields_times")
    return dict(sorted(found.items()))


def reed_picture(out, run):
    rows = table(os.path.join(run, "structure_reed.csv"))
    steps, times, lift = column(rows, "step"), column(rows, "time"), column(rows, "uy_tip")
    files = moved_fields(run)
    data = {n: read(p) for n, p in files.items()}
    window = ((0.014, 0.040), (-0.0028, 0.0062))
    top = 0.0
    for n, p in files.items():
        quads, _, d = data[n]
        top = max(top, float(np.percentile(field(d, "speed", p), 99.8)))
    norm = matplotlib.colors.Normalize(0.0, top)
    n_rows = (len(files) + 1) // 2
    fig, axes = plt.subplots(n_rows, 2, figsize=(11.0, 2.15 * n_rows + 0.7), sharex=True, sharey=True,
                             constrained_layout=True, squeeze=False)
    for ax in axes.flat[len(files):]:
        ax.set_axis_off()
    for ax, (n, p) in zip(axes.flat, files.items()):
        quads, _, d = data[n]
        # the plate and the reed show through as the grey ground
        ax.set_facecolor("#b4b4b4")
        pc = cells(ax, quads, d["speed"], norm, window, MM)
        i = int(np.argmin(np.abs(steps - n)))
        ax.set_title(f"{times[i] * 1e3:.0f} ms, tip lifted {lift[i] * MM:.2f} mm", loc="left", fontsize=9)
    for ax in axes[-1]:
        ax.set_xlabel("x (mm)")
    for ax in axes[:, 0]:
        ax.set_ylabel("y (mm)")
    fig.colorbar(pc, ax=axes, label="speed (m/s)", pad=0.01, shrink=0.9, extend="max")
    fig.suptitle("A steel reed over a port in water: the flow bends it open and lets it close", fontsize=10)
    path = os.path.join(out, "structure_coupling_reed.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(path)


def flag_picture(out, run):
    path = os.path.join(run, "fields.vtkhdf")
    quads, _, d = read(path)
    rows = table(os.path.join(run, "structure_flag.csv"))
    lift = float(rows[-1]["uy_A"]) if "uy_A" in rows[-1] else float("nan")
    fig, axes = plt.subplots(2, 1, figsize=(9.0, 6.7), sharex=True, constrained_layout=True)
    window = ((0.0, 1.1), (0.0, 0.41))
    for ax, name, label in zip(axes, ("speed", "pressure"), ("speed (m/s)", "gauge pressure (Pa)")):
        v = field(d, name, path)
        norm = matplotlib.colors.Normalize(float(np.min(v)), float(np.max(v)))
        ax.set_facecolor("#b4b4b4")
        pc = cells(ax, quads, v, norm, window)
        x = np.linspace(0.25, 0.6, 60)
        s = (x - 0.25) / 0.35
        bend = 0.2 + 20 * lift * (3 * s**2 - s**3) / 2
        ax.plot(x, bend, color="k", lw=1.2, ls="--")
        ax.set_ylabel("y (m)")
        fig.colorbar(pc, ax=ax, label=label, pad=0.01)
    axes[0].text(0.62, 0.222, "bend of the flag, 20 times", fontsize=8, va="bottom")
    axes[-1].set_xlabel("x (m)")
    fig.suptitle("Elastic flag behind a cylinder (Turek and Hron, FSI1): its tip rises "
                 f"{lift * MM:.3f} mm", fontsize=10)
    path = os.path.join(out, "structure_coupling_flag.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(path)


def histories(out, beam, reed):
    fig, axes = plt.subplots(1, 3, figsize=(12.6, 3.7), constrained_layout=True)
    ax = axes[0]
    rows = table(os.path.join(beam, "structure_strip.csv"))
    t, u = column(rows, "time"), column(rows, "uy_end")
    fine = np.linspace(0, t[-1], 800)
    ax.plot(fine, exact_beam(fine) * MM, color="0.25", lw=1.4, label="exact, with the liquid")
    ax.plot(t[::6], u[::6] * MM, "o", ms=4, color=RED, label="coupled run")
    ax.plot(fine, exact_beam(fine, liquid=0.0) * MM, color=BLUE, lw=0.6, alpha=0.6, label="exact, without the liquid")
    ax.set_xlabel("time (s)")
    ax.set_ylabel("displacement of the end (mm)")
    ax.set_title("Elastic bottom of a liquid layer", fontsize=9, loc="left")
    ax.set_ylim(top=2.7)
    ax.legend(fontsize=7, loc="upper right")
    rows = table(os.path.join(reed, "structure_reed.csv"))
    t = column(rows, "time") * 1e3
    ax = axes[1]
    ax.plot(t, column(rows, "uy_tip") * MM, color=BLUE, lw=1.5, label="tip")
    ax.plot(t, column(rows, "uy_port") * MM, color=GREEN, lw=1.2, label="over the port")
    ax.axhline(1.0, color="0.4", lw=0.8, ls=":")
    ax.text(0, 1.0, " stop", fontsize=8, va="bottom", color="0.3")
    ax.axhline(-0.1, color="0.4", lw=0.8, ls=":")
    ax.text(0, -0.1, " seat", fontsize=8, va="top", color="0.3")
    ax.set_ylim(-0.25, 1.15)
    ax.set_xlabel("time (ms)")
    ax.set_ylabel("lift (mm)")
    ax.set_title("Lift of the reed", fontsize=9, loc="left")
    ax.legend(fontsize=8, loc="center right")
    ax = axes[2]
    ax.plot(t, column(rows, "force_y"), color=BLUE, lw=1.4, label="flow")
    ax.plot(t, -column(rows, "contact_stop"), color=RED, lw=1.1, label="stop")
    ax.plot(t, column(rows, "contact_seat"), color=GREEN, lw=1.1, label="seat")
    ax.set_xlabel("time (ms)")
    ax.set_ylabel("force on the reed (N per m)")
    ax.set_title("Forces on the reed, upwards positive", fontsize=9, loc="left")
    ax.legend(fontsize=8)
    path = os.path.join(out, "structure_coupling_histories.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(path)


def main():
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    out, beam, flag, reed = sys.argv[1:]
    os.makedirs(out, exist_ok=True)
    reed_picture(out, reed)
    flag_picture(out, flag)
    histories(out, beam, reed)


if __name__ == "__main__":
    main()
