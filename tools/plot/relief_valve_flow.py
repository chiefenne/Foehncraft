"""The cold blowdown of a box through a relief valve whose plate the flow
moves (relief valve stage RV2, gallery and recipe 419): the box at 1.8 bar,
the plate on a linear spring with a preload, the mesh morphed with the
plate, the seal closed while the plate sits on its seat.

relief_valve_flow_speed.png: the speed of the gas around the valve at
4 ms (the plate lifting), 12 ms (near the largest lift) and 30 ms (back
near the seat), the plate and the roof drawn in grey.

relief_valve_flow_pressure.png: the gauge pressure across the valve at
12 ms: the gas of the box expands through the curtain under the plate.

relief_valve_flow_history.png: the lift of the plate, the pressure in the
box with the band of the own 0D model driven by the lift of the run
(discharge coefficient 0.6 to 1.0), and the forces of the flow and the
spring on the plate.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.relief_valve_flow OUT_DIR RUN

with the output directory of

    target/release/foehn flow examples/cases/flow/relief_valve_cold_blowdown.toml --out RUN

(the case writes the fields at 4, 12 and 30 ms by `[output] fields_times`).
If a field is missing the script lists those the file has.
"""

import csv
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.patches import Rectangle

from tools.plot import relief_valve_0d
from tools.plot.colormaps import RAINBOW
from tools.plot.turbulence_fields import read

DT = 2e-5
P_OUT = 101325.0
#: the plate in the mesh file (seated): x range and y range (m)
PLATE_X, PLATE_Y = (0.5, 1.1), (0.851, 0.871)
#: the roof of the box on both sides of the vent
ROOF = [((0.0, 0.6), (0.8, 0.85)), ((1.0, 1.6), (0.8, 0.85))]
TIMES = (0.004, 0.012, 0.03)
GREY = "#9a9a9a"


def table(path):
    lines = [ln for ln in open(path, encoding="utf-8") if not ln.startswith("#")]
    return list(csv.DictReader(lines))


def column(rows, name):
    return np.array([float(r[name]) for r in rows])


def field(d, name, path):
    if name not in d:
        sys.exit(f"{path} has no field {name!r}; it has: {', '.join(sorted(d))}")
    return d[name]


def fields_at(run, t):
    path = os.path.join(run, f"fields_{round(t / DT):06d}.vtkhdf")
    if not os.path.isfile(path):
        sys.exit(f"{path} is missing: run the case with its [output] fields_times")
    return path


def solids(ax, lift):
    for (x0, x1), (y0, y1) in ROOF:
        ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, color=GREY, zorder=3))
    (x0, x1), (y0, y1) = PLATE_X, PLATE_Y
    ax.add_patch(Rectangle((x0, y0 + lift), x1 - x0, y1 - y0, color=GREY, zorder=3))


def panel(ax, path, name, norm, window, transform=None):
    quads, _, d = read(path)
    v = field(d, name, path)
    if transform is not None:
        v = transform(v)
    c = quads.mean(axis=1)
    (xa, xb), (ya, yb) = window
    keep = (c[:, 0] > xa - 0.05) & (c[:, 0] < xb + 0.05) & (c[:, 1] > ya - 0.05) & (c[:, 1] < yb + 0.05)
    # no antialiasing: the seams of thin cells would show as lines
    pc = PolyCollection(quads[keep], array=v[keep], cmap=RAINBOW, norm=norm, edgecolors="face",
                        linewidths=0.3, antialiased=False)
    ax.add_collection(pc)
    ax.set_xlim(xa, xb)
    ax.set_ylim(ya, yb)
    ax.set_aspect("equal")
    return pc, v[keep]


def lift_at(body, t):
    return float(np.interp(t, column(body, "time"), column(body, "lift")))


def main():
    out, run = sys.argv[1:3]
    os.makedirs(out, exist_ok=True)
    body = table(os.path.join(run, "body_relief_plate.csv"))
    probes = table(os.path.join(run, "probes.csv"))

    # 1: the speed around the valve
    window = ((0.25, 1.35), (0.74, 1.0))
    fig, axes = plt.subplots(3, 1, figsize=(8.6, 6.8), sharex=True, constrained_layout=True)
    top = 0.0
    for t in TIMES:
        _, d = read(fields_at(run, t))[1:]
        top = max(top, float(np.max(d["speed"])))
    norm = matplotlib.colors.Normalize(0.0, top)
    for ax, t in zip(axes, TIMES):
        lift = lift_at(body, t)
        pc, _ = panel(ax, fields_at(run, t), "speed", norm, window)
        solids(ax, lift)
        ax.set_title(f"{t * 1e3:.0f} ms, lift {lift * 1e3:.1f} mm", loc="left", fontsize=9)
        ax.set_ylabel("y (m)")
    axes[-1].set_xlabel("x (m)")
    fig.colorbar(pc, ax=axes, label="speed (m/s)", pad=0.01, shrink=0.9)
    fig.suptitle("Relief plate moved by the flow: speed of the gas around the valve", fontsize=10)
    path = os.path.join(out, "relief_valve_flow_speed.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(path)

    # 2: the pressure across the valve
    t = TIMES[1]
    fig, ax = plt.subplots(1, 1, figsize=(8.6, 3.6), constrained_layout=True)
    gauge = lambda p: (p - P_OUT) / 1e3
    quads, _, d = read(fields_at(run, t))
    g = gauge(field(d, "pressure", fields_at(run, t)))
    norm = matplotlib.colors.Normalize(float(np.min(g)), float(np.max(g)))
    pc, _ = panel(ax, fields_at(run, t), "pressure", norm, ((0.3, 1.3), (0.74, 1.0)), gauge)
    solids(ax, lift_at(body, t))
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    fig.colorbar(pc, ax=ax, label="gauge pressure (kPa)", pad=0.01, shrink=0.8)
    ax.set_title(f"Gauge pressure at {t * 1e3:.0f} ms, lift {lift_at(body, t) * 1e3:.1f} mm: the gas of the box "
                 "expands through the curtain under the plate", fontsize=10)
    path = os.path.join(out, "relief_valve_flow_pressure.png")
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(path)

    # 3: histories with the 0D model
    lift_rows = [(float(r["time"]), float(r["lift"]), r["sealed"] == "1") for r in body]
    end = lift_rows[-1][0]
    band = {cd: relief_valve_0d.run(cd=cd, end=end, dt=2e-6, table=lift_rows)["rows"] for cd in (0.6, 0.8, 1.0)}
    free = relief_valve_0d.run(cd=0.8, end=end, dt=2e-6)["rows"]
    tb, lb = column(body, "time") * 1e3, column(body, "lift") * 1e3
    fig, axes = plt.subplots(3, 1, figsize=(8.0, 8.4), sharex=True, constrained_layout=True)
    ax = axes[0]
    ax.plot(tb, lb, color="#1f5fa8", lw=1.6, label="flow run")
    ax.plot([r[0] * 1e3 for r in free], [r[2] * 1e3 for r in free], color="#c0392b", lw=1.0, ls="--",
            label="own 0D model, plate free (Cd 0.8)")
    ax.axhline(40.0, color="0.4", lw=0.8, ls=":")
    ax.text(0.0, 40.0, " stop", ha="left", va="bottom", fontsize=8, color="0.3")
    ax.set_ylabel("lift (mm)")
    ax.legend(fontsize=8, loc="upper right")
    ax = axes[1]
    tp, pp = column(probes, "time") * 1e3, column(probes, "box_p") / 1e5
    lo = [r[1] / 1e5 for r in band[0.6]]
    hi = [r[1] / 1e5 for r in band[1.0]]
    tt = [r[0] * 1e3 for r in band[0.6]]
    ax.fill_between(tt, lo, hi[: len(lo)], color="#f2b880", alpha=0.6, lw=0,
                    label="own 0D model with the lift of the run, Cd 0.6 to 1.0")
    ax.plot(tp, pp, color="#1f5fa8", lw=1.4, label="flow run, probe in the box")
    ax.set_ylabel("box pressure (bar)")
    ax.legend(fontsize=8, loc="upper right")
    ax = axes[2]
    ax.plot(tb, column(body, "flow_force") / 1e3, color="#1f5fa8", lw=1.4, label="flow on the plate")
    ax.plot(tb, column(body, "spring_force") / 1e3, color="#2e8b57", lw=1.2, label="spring")
    ax.set_ylabel("force (kN per m)")
    ax.set_xlabel("time (ms)")
    ax.legend(fontsize=8, loc="upper right")
    fig.suptitle("Relief plate moved by the flow: lift, box pressure and forces", fontsize=10)
    path = os.path.join(out, "relief_valve_flow_history.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(path)


if __name__ == "__main__":
    main()
