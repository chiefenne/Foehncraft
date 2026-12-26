"""Valves that close, engine stage EN2 (gallery and recipe 593).

engine_valve_cycle.png: one cycle of a flat engine with one plate valve
beside the middle of the head. Left: the gas at four crank angles, with the
valve and the piston in grey: in the compression and at the top dead centre
with the valve closed, coloured by the temperature, and in the exhaust and
the intake stroke, coloured by the speed. Right, top: the pressure of the
cylinder over the crank angle against the isentrope of its volume. Right,
bottom: the mass of the gas in the domain, for the case and for the same
valve whose gap stays open at its smallest lift.

engine_valve_channel.png: the same valve in a channel with a pressure
difference from end to end. Top: the speed at four angles. Bottom: the
flow out of the channel over the angle, with the closed valve in grey, and
its size on a logarithmic axis for the closed valve and for the gap that
stays open, with the film flow through that gap.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.engine_valve_closure OUT_DIR CYCLE CYCLE_LEAKING CYCLE_FINE \\
        CHANNEL CHANNEL_LEAKING CHANNEL_FINE

with the output directories of the runs of the check command
`python3 tools/check/engine_valve_closure.py`, which runs all of this and
draws the pictures into target/engine-valve-check/pictures. The runs on the
finer bundles need the frames of `CYCLE_SHOTS` and `CHANNEL_SHOTS` of that
command (`output.fields_times`).
"""
import csv
import json
import os
import sys

import matplotlib
import matplotlib.colors

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.check.engine_valve_closure import (
    CHANNEL_RATE,
    CHANNEL_SHOTS,
    CHANNEL_START,
    CLOSES,
    CYCLE_RATE,
    CYCLE_SHOTS,
    CYCLE_START,
    OPENS,
)
from tools.plot.colormaps import RAINBOW
from tools.plot.engine_motion_bundle import GAMMA, P0, field, history, plane, read

GREY = "0.62"


def frame(run, theta, start, rate):
    """The frame of a run at the crank angle `theta`."""
    h = history(run)
    k = int(np.argmin(np.abs(start + rate * h["time"] - theta)))
    path = os.path.join(run, f"fields_{int(h['step'][k]):06d}.vtkhdf")
    if not os.path.isfile(path):
        if k == len(h["time"]) - 1:
            return os.path.join(run, "fields.vtkhdf")
        have = ", ".join(sorted(f for f in os.listdir(run) if f.startswith("fields")))
        sys.exit(f"{path}: no such frame (run the case with the output.fields_times of this script); "
                 f"the folder holds: {have or 'no frames'}")
    return path


def view(ax, path, title, low, of="velocity", limits=None):
    """The speed or a scalar of the gas in the plane of the slab, z upwards (mm)."""
    pts, cells, cell, _ = read(path)
    quads, owner, _ = plane(pts, cells, 1, pts[:, 1].min(), [0, 2])
    value = field(cell, of, path)
    if value.ndim > 1:
        value = np.linalg.norm(value, axis=1)
    limits = limits or (0.0, value.max())
    q = quads * 1000.0
    ax.set_facecolor(GREY)
    pc = PolyCollection(q, array=value[owner], cmap=RAINBOW,
                        norm=matplotlib.colors.Normalize(*limits), edgecolors="face", linewidths=0.2)
    ax.add_collection(pc)
    ax.set_xlim(q[:, :, 0].min() - 2, q[:, :, 0].max() + 2)
    ax.set_ylim(low, q[:, :, 1].max() + 2)
    ax.set_aspect("equal")
    ax.set_title(title, fontsize=10)
    ax.tick_params(labelsize=8)
    return pc


def monitors(run):
    with open(os.path.join(run, "monitors.csv")) as f:
        rows = list(csv.reader(line for line in f if not line.startswith("#")))
    return {k: np.array([float(r[i]) for r in rows[1:]]) for i, k in enumerate(rows[0])}


def events_of(run):
    with open(os.path.join(run, "flow.json")) as f:
        return json.load(f)["solves"][0]["transient"]["mesh_motion"].get("events", [])


def shade(ax):
    ax.axvspan(CLOSES, OPENS, color="0.9", zorder=0)


def cycle(out, run, leaking, fine):
    fig = plt.figure(figsize=(13.6, 9.0), constrained_layout=True)
    outer = fig.add_gridspec(1, 2, width_ratios=[1.0, 0.85])
    left, right = outer[0].subgridspec(2, 2), outer[1].subgridspec(2, 1)
    for k, (theta, what) in enumerate(CYCLE_SHOTS):
        ax = fig.add_subplot(left[k // 2, k % 2])
        path = frame(fine, theta, CYCLE_START, CYCLE_RATE)
        closed = CLOSES < theta < OPENS
        of = {"of": "temperature", "limits": (300.0, 660.0)} if closed else {}
        pc = view(ax, path, f"{theta:.0f}°: {what}", -108, **of)
        bar = fig.colorbar(pc, ax=ax, shrink=0.9, pad=0.02)
        bar.set_label("temperature (K)" if closed else "speed (m/s)", fontsize=8)
        bar.ax.tick_params(labelsize=8)
        ax.set_xlabel("x (mm)", fontsize=8)
        ax.set_ylabel("z (mm), head at z = 0", fontsize=8)
    h = history(run)
    theta = CYCLE_START + CYCLE_RATE * h["time"]
    close = events_of(run)[0]
    start = next(r for r in close["regions_after"] if r["closed"])
    volume = start["volume"] + h["volume"] - np.interp(close["time"], h["time"], h["volume"])
    closed = (theta > CLOSES + 0.5) & (theta < OPENS + 0.5)
    ax = fig.add_subplot(right[0])
    shade(ax)
    exact = P0 * (start["volume"] / volume[closed]) ** GAMMA
    ax.plot(theta[closed], exact / 1e5, color="#ffa94d", lw=5.0, label="isentrope of the volume of the cylinder")
    ax.plot(theta, h["p0_cylinder"] / 1e5, color="#1f5fbf", lw=1.6, label="cylinder")
    ax.plot(theta, h["p0_port"] / 1e5, color="#2b8a3e", lw=1.4, ls="--", label="port")
    ax.set_ylabel("thermodynamic pressure p₀ (bar)")
    worst = np.abs(h["p0_cylinder"][closed] / exact - 1.0).max()
    ax.set_title(f"The closed cylinder has a pressure of its own: {h['p0_cylinder'].max() / 1e5:.1f} bar at 360°,\n"
                 f"never more than {100.0 * worst:.3f} % off the isentrope", fontsize=10)
    ax.legend(fontsize=9, loc="upper right")
    ax = fig.add_subplot(right[1])
    shade(ax)
    hl = history(leaking)
    ax.plot(CYCLE_START + CYCLE_RATE * hl["time"], hl["mass"] * 1e6, color="#d9480f", lw=1.6,
            label="the gap stays open at the smallest lift, 0.5 mm")
    ax.plot(theta, h["mass"] * 1e6, color="#1f5fbf", lw=1.8, label="the valve closes")
    ax.set_ylim(0.0, 150.0)
    ax.set_ylabel("gas in port and cylinder (mg)")
    ax.set_xlabel("crank angle (degrees); grey: valve closed")
    ax.set_title("The mass stays in the cylinder while the valve is closed", fontsize=10)
    ax.legend(fontsize=9, loc="upper right")
    for ax in fig.axes:
        if ax.get_ylabel().startswith(("thermo", "gas in")):
            ax.set_xlim(180.0, 900.0)
            ax.set_xticks(range(180, 901, 90))
            ax.grid(True, alpha=0.3)
    save(fig, out, "engine_valve_cycle.png")


def channel(out, run, leaking, fine):
    fig = plt.figure(figsize=(13.6, 8.6), constrained_layout=True)
    outer = fig.add_gridspec(2, 1, height_ratios=[1.25, 1.0])
    top, low = outer[0].subgridspec(1, 4), outer[1].subgridspec(1, 2)
    for k, (theta, what) in enumerate(CHANNEL_SHOTS):
        ax = fig.add_subplot(top[k])
        pc = view(ax, frame(fine, theta, CHANNEL_START, CHANNEL_RATE), f"{theta:.0f}°: {what}", -104)
        bar = fig.colorbar(pc, ax=ax, shrink=0.8, pad=0.02, location="bottom")
        bar.set_label("speed (m/s)", fontsize=8)
        bar.ax.tick_params(labelsize=8)
        if k == 0:
            ax.set_ylabel("z (mm), seat at z = 0", fontsize=8)
    m, ml = monitors(run), monitors(leaking)
    theta = CHANNEL_START + CHANNEL_RATE * m["time"]
    ax = fig.add_subplot(low[0])
    shade(ax)
    ax.plot(theta, m["outflow"] * 1e6, color="#1f5fbf", lw=1.8, label="out of the channel")
    ax.plot(theta, -m["inflow"] * 1e6, color="#ffa94d", lw=1.4, ls="--", label="into the port")
    ax.set_ylabel("mass flow (mg/s)")
    ax.set_title("The valve stops the flow and starts it again", fontsize=10)
    ax.legend(fontsize=9, loc="upper center")
    ax = fig.add_subplot(low[1])
    shade(ax)
    floor = 1e-23
    ax.semilogy(theta, np.maximum(np.abs(ml["outflow"]), floor), color="#d9480f", lw=1.5,
                label="the gap stays open at 0.5 mm")
    ax.semilogy(theta, np.maximum(np.abs(m["outflow"]), floor), color="#1f5fbf", lw=1.5, label="the valve closes")
    ax.set_ylabel("|mass flow| (kg/s)")
    ax.set_title("A closed valve does not leak: what is left is round-off", fontsize=10)
    ax.legend(fontsize=9, loc="center right")
    for ax in fig.axes:
        if "mass flow" in ax.get_ylabel():
            ax.set_xlim(0.0, 720.0)
            ax.set_xticks(range(0, 721, 90))
            ax.set_xlabel("crank angle (degrees); grey: valve closed")
            ax.grid(True, alpha=0.3)
    save(fig, out, "engine_valve_channel.png")


def save(fig, out, name):
    path = os.path.join(out, name)
    fig.savefig(path, dpi=110)
    plt.close(fig)
    print(f"wrote {path}")


def main():
    if len(sys.argv) != 8:
        sys.exit(__doc__)
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    cycle(out, *sys.argv[2:5])
    channel(out, *sys.argv[5:8])


if __name__ == "__main__":
    main()
