"""A blow-down through an opening valve and a compression through layer
events with the all-speed form (gallery and recipe @@PR2@@).

engine_blowdown_mach.png: the gas of a flat engine after its valve has
opened at 5 bar, at four crank angles: the Mach number, with the sonic line in
white, and beside it the temperature. Valve and piston in grey.

engine_blowdown_curves.png: the pressure of the cylinder over the crank
angle against the isentrope of the gas that is left in it; the flow through
the valve against the ideal choked flow through the open gap; the pressure
of a closed cylinder that changes its mesh five times against the isentrope
of its volume; what every event changes of the mass and the total energy.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.engine_blowdown OUT_DIR FINE BLOWDOWN LAYERS

with the output directories of the runs of the check command
`python3 tools/check/engine_blowdown.py`, which runs all of this and draws
the pictures into target/engine-blowdown-check/pictures. FINE needs the
frames of `SHOTS` of that command (`engine.fields_angles`).
"""
import csv
import os
import sys

import matplotlib
import matplotlib.colors

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.check.engine_blowdown import GAMMA, OPENS, SHOTS, choked, gap_area, layer_pressure, table
from tools.plot.colormaps import RAINBOW
from tools.plot.engine_motion_bundle import field, plane, read

GREY = "0.62"


def columns(path):
    return {k: np.array(v) for k, v in table(path).items()}


def frame(run, angle):
    """The field file of a run at the crank angle `angle`."""
    t = columns(os.path.join(run, "engine.csv"))
    k = int(np.argmin(np.abs(t["crank_angle"] - angle)))
    path = os.path.join(run, f"fields_{int(t['step'][k]):06d}.vtkhdf")
    if not os.path.isfile(path):
        have = ", ".join(sorted(f for f in os.listdir(run) if f.startswith("fields")))
        sys.exit(f"{path}: no such frame (run the case with the engine.fields_angles of this script); "
                 f"the folder holds: {have or 'no frames'}")
    return path


def nodal(quads, value):
    """The corners of the cells and at each the mean of its cells (for the
    sonic line)."""
    corner, at = np.unique(np.round(quads.reshape(-1, 2), 6), axis=0, return_inverse=True)
    at = at.reshape(-1)
    n = np.bincount(at)
    return corner, np.bincount(at, weights=np.repeat(value, 4)) / n, at.reshape(-1, 4)


def view(ax, quads, value, title, limits, sonic=False):
    ax.set_facecolor(GREY)
    pc = PolyCollection(quads, array=value, cmap=RAINBOW, norm=matplotlib.colors.Normalize(*limits),
                        edgecolors="face", linewidths=0.2)
    ax.add_collection(pc)
    if sonic and value.max() > 1.0:
        xy, v, quad = nodal(quads, value)
        # (two triangles per cell)
        tri = np.concatenate([quad[:, [0, 1, 2]], quad[:, [0, 2, 3]]])
        ax.tricontour(xy[:, 0], xy[:, 1], tri, v, levels=[1.0], colors="white", linewidths=1.0)
    ax.set_xlim(quads[:, :, 0].min() - 2, quads[:, :, 0].max() + 2)
    # (below, the gas of the cylinder is nearly at rest)
    ax.set_ylim(-24, quads[:, :, 1].max() + 2)
    ax.set_aspect("equal")
    ax.set_title(title, fontsize=10)
    ax.tick_params(labelsize=8)
    ax.set_xlabel("x (mm)", fontsize=8)
    ax.set_ylabel("z (mm), head at z = 0", fontsize=8)
    return pc


def fields(out, run):
    rows = (len(SHOTS) + 1) // 2
    fig, axes = plt.subplots(rows, 4, figsize=(15.0, 3.2 * rows + 0.8), constrained_layout=True)
    shots = []
    for angle in SHOTS:
        path = frame(run, angle)
        pts, cells, cell, _ = read(path)
        quads, owner, _ = plane(pts, cells, 1, pts[:, 1].min(), [0, 2])
        shots.append((angle, quads * 1000.0, field(cell, "mach", path)[owner], field(cell, "temperature", path)[owner]))
    mach = max(s[2].max() for s in shots)
    low, high = min(s[3].min() for s in shots), max(s[3].max() for s in shots)
    for k, (angle, quads, m, t) in enumerate(shots):
        title = f"{angle:.0f}°, {angle - OPENS:.0f}° after the opening"
        a = view(axes[k // 2, 2 * (k % 2)], quads, m, f"{title}: Mach {m.max():.2f}", (0.0, mach), sonic=True)
        b = view(axes[k // 2, 2 * (k % 2) + 1], quads, t, title, (low, high))
    for col, pc, label in ((0, a, "Mach number (white line: 1)"), (1, b, "temperature (K)")):
        bar = fig.colorbar(pc, ax=axes[:, 2 * col : 2 * col + 2], shrink=0.6, pad=0.01, location="bottom")
        bar.set_label(label, fontsize=9)
        bar.ax.tick_params(labelsize=8)
    save(fig, out, "engine_blowdown_mach.png")


def events_of(run):
    with open(os.path.join(run, "events.csv")) as f:
        rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
    return rows


def curves(out, run, layers):
    fig, axes = plt.subplots(2, 2, figsize=(13.6, 9.0), constrained_layout=True)
    t = columns(os.path.join(run, "engine.csv"))
    a, p, rho = t["crank_angle"], t["pressure"], t["mass"] / t["volume"]
    after = a > OPENS + 0.05
    ax = axes[0, 0]
    ax.axvspan(a[0], OPENS, color="0.9", zorder=0)
    exact = p[after][0] * (rho[after] / rho[after][0]) ** GAMMA
    ax.plot(a[after], exact / 1e5, color="#ffa94d", lw=5.0, label="isentrope of the density of the gas left")
    ax.plot(a, p / 1e5, color="#1f5fbf", lw=1.6, label="cylinder")
    ax.set_ylabel("pressure (bar)")
    ax.set_title(f"The cylinder empties: {p[after][0] / 1e5:.2f} to {p[-1] / 1e5:.2f} bar, "
                 f"{100.0 * np.abs(p[after] / exact - 1.0).max():.2f} % off the isentrope", fontsize=10)
    ax.legend(fontsize=9)

    ax = axes[0, 1]
    ax.axvspan(a[0], OPENS, color="0.9", zorder=0)
    # the slope of the mass over one degree
    n = max(1, int(round(0.5 / (a[1] - a[0]))))
    mid = np.arange(n, len(a) - n)
    mid = mid[a[mid - n] > OPENS + 0.05]
    flow = -(t["mass"][mid + n] - t["mass"][mid - n]) / (t["time"][mid + n] - t["time"][mid - n])
    ideal = np.array([choked(p[i], t["temperature"][i]) * gap_area(a[i]) for i in mid])
    ax.plot(a[mid], ideal * 1e3, color="#ffa94d", lw=2.0, ls="--", label="ideal choked flow through the open gap")
    ax.plot(a[mid], flow * 1e3, color="#1f5fbf", lw=1.6, label="flow out of the cylinder")
    ax.set_ylabel("mass flow (g/s)")
    c = flow / ideal
    ax.set_title(f"The flow through the valve: {c.min():.2f} to {c.max():.2f} of the ideal choked one", fontsize=10)
    ax.legend(fontsize=9)

    ax = axes[1, 0]
    events = events_of(layers)
    angle, pressure, exact = layer_pressure(layers)
    ax.plot(angle, exact / 1e5, color="#ffa94d", lw=5.0, label="isentrope of the volume")
    ax.plot(angle, pressure / 1e5, color="#1f5fbf", lw=1.6, label="closed cylinder")
    for k, e in enumerate(events):
        # (the angles of the file are those of the cycle)
        x = angle[int(e["step"])]
        ax.axvline(x, color="0.55", lw=0.8, ls=":", label="change of the mesh" if k == 0 else None)
        ax.text(x + 2, 8.0, f"{e['cells_to']} cells", rotation=90, fontsize=8, va="center", color="0.35")
    ax.set_yscale("log")
    ax.set_ylabel("pressure (bar)")
    ax.set_title(f"A closed cylinder through five changes of the mesh: at most "
                 f"{100.0 * np.abs(pressure / exact - 1.0).max():.2f} % off the isentrope", fontsize=10)
    ax.legend(fontsize=9, loc="lower center")

    ax = axes[1, 1]
    x = np.arange(len(events))
    for shift, name, colour, label in ((-0.2, "mass", "#2b8a3e", "mass"),
                                       (0.2, "total_energy", "#1f5fbf", "total energy")):
        change = [abs(float(e[f"{name}_after"]) / float(e[f"{name}_before"]) - 1.0) for e in events]
        ax.bar(x + shift, np.maximum(change, 1e-17), width=0.36, color=colour, label=label)
    ax.axhline(np.finfo(float).eps, color="black", lw=1.0, ls="--", label="round-off of a double")
    ax.set_yscale("log")
    ax.set_ylim(1e-17, 1e-12)
    ax.set_xticks(x, [f"{float(angle[int(e['step'])]):.0f}°" for e in events])
    ax.set_ylabel("relative change at the event")
    ax.set_title("No event changes the mass or the total energy", fontsize=10)
    ax.legend(fontsize=9)
    for ax in (axes[0, 0], axes[0, 1], axes[1, 0]):
        ax.set_xlabel("crank angle (degrees)" + ("; grey: valve closed" if ax is not axes[1, 0] else ""))
        ax.set_xlim(left=a[0] if ax is not axes[1, 0] else angle[0])
    axes[1, 1].set_xlabel("crank angle of the event")
    for ax in axes.flat:
        ax.grid(alpha=0.3)
    save(fig, out, "engine_blowdown_curves.png")


def save(fig, out, name):
    path = os.path.join(out, name)
    fig.savefig(path, dpi=110)
    plt.close(fig)
    print(f"wrote {path}")


def main():
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    out, fine, run, layers = sys.argv[1:]
    os.makedirs(out, exist_ok=True)
    fields(out, fine)
    curves(out, run, layers)


if __name__ == "__main__":
    main()
