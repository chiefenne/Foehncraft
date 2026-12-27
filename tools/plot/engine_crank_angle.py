"""The cycles of an engine over the crank angle, engine stage EN3.

engine_crank_tumble.png: the gas of a flat engine in the intake stroke, in
the compression and at the top dead centre, averaged at the same crank angle
over the cycles after the first. Top: the speed of the mean flow, with
arrows. Bottom: the root mean square change of the velocity from cycle to
cycle. Valve and piston in grey.

engine_crank_cycles.png: the numbers of the cylinder per cycle: the
pressure, the tumble ratio, and the kinetic energy of the gas over the crank
angle, and the pressure over the volume on logarithmic axes.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.engine_crank_angle OUT_DIR RUN

with the output directory of the run for the pictures of the check command
`python3 tools/check/engine_crank_angle.py`, which runs all of this and
draws the pictures into target/engine-crank-check/pictures. RUN needs
`engine.csv`, `engine_report.json` and the phase averages that `foehn engine
report RUN` writes.
"""
import json
import os
import sys

import matplotlib
import matplotlib.colors

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.check.engine_valve_closure import CLOSES, OPENS, table
from tools.plot.colormaps import RAINBOW
from tools.plot.engine_motion_bundle import GAMMA, field, plane, read

GREY = "0.62"
CYCLE = 720.0
# what the views show
NAMES = {90.0: "intake stroke", 270.0: "compression", 360.0: "top dead centre"}


def report_of(run):
    path = os.path.join(run, "engine_report.json")
    if not os.path.isfile(path):
        sys.exit(f"{path}: not there; write it with `foehn engine report {run}`")
    with open(path) as f:
        return json.load(f)


def vectors(cell, path, suffix=""):
    """A velocity of a phase average, its x and z components."""
    return np.column_stack([field(cell, f"velocity_{k}{suffix}", path) for k in "xz"])


def view(ax, quads, value, title, limits):
    ax.set_facecolor(GREY)
    pc = PolyCollection(quads, array=value, cmap=RAINBOW, norm=matplotlib.colors.Normalize(*limits),
                        edgecolors="face", linewidths=0.2)
    ax.add_collection(pc)
    ax.set_xlim(quads[:, :, 0].min() - 2, quads[:, :, 0].max() + 2)
    ax.set_ylim(-70, quads[:, :, 1].max() + 2)
    ax.set_aspect("equal")
    ax.set_title(title, fontsize=10)
    ax.tick_params(labelsize=8)
    ax.set_xlabel("x (mm)", fontsize=8)
    ax.set_ylabel("z (mm), head at z = 0", fontsize=8)
    return pc


def arrows(ax, quads, velocity, spacing=5.0):
    """One arrow of the direction of the flow per square of `spacing` mm."""
    centre = quads.mean(axis=1)
    _, first = np.unique(np.floor(centre / spacing).astype(int), axis=0, return_index=True)
    speed = np.linalg.norm(velocity, axis=1)
    keep = first[speed[first] > 0.03 * speed.max()]
    d = velocity[keep] / speed[keep][:, None]
    ax.quiver(centre[keep, 0], centre[keep, 1], d[:, 0], d[:, 1], color="black", scale=26, width=0.0035,
              headwidth=4.0, pivot="mid", alpha=0.75)


def tumble(out, run, report):
    means = sorted(report["phase_means"], key=lambda m: m["angle"] % CYCLE)
    if not means:
        sys.exit(f"{run}: no phase averages in the report; it has the notes {report['notes']}")
    fig, axes = plt.subplots(2, len(means), figsize=(4.5 * len(means), 8.2), constrained_layout=True, squeeze=False)
    for k, m in enumerate(means):
        path = os.path.join(run, m["mean"])
        pts, cells, cell, _ = read(path)
        quads, owner, _ = plane(pts, cells, 1, pts[:, 1].min(), [0, 2])
        quads = quads * 1000.0
        angle = m["angle"] % CYCLE
        u, rms = vectors(cell, path)[owner], vectors(cell, path, "_rms")[owner]
        for ax, value, title, label in (
            (axes[0, k], np.linalg.norm(u, axis=1), f"{angle:.0f}°: {NAMES.get(angle, '')}, mean of {len(m['files'])} cycles",
             "speed of the mean flow (m/s)"),
            (axes[1, k], np.linalg.norm(rms, axis=1), f"{angle:.0f}°: change from cycle to cycle",
             "rms change of the velocity (m/s)"),
        ):
            pc = view(ax, quads, value, title, (0.0, value.max()))
            bar = fig.colorbar(pc, ax=ax, shrink=0.85, pad=0.02, location="bottom")
            bar.set_label(label, fontsize=8)
            bar.ax.tick_params(labelsize=8)
        arrows(axes[0, k], quads, u)
    save(fig, out, "engine_crank_tumble.png")


def cycles(out, run, report):
    t = {k: np.array(v) for k, v in table(os.path.join(run, "engine.csv")).items()}
    fig, axes = plt.subplots(2, 2, figsize=(13.6, 9.0), constrained_layout=True)
    colours = ["#adb5bd", "#1f5fbf", "#2b8a3e", "#e8590c", "#9c36b5", "#0b7285"]
    start = report["from"]
    for k, c in enumerate(report["cycles"]):
        on = (t["crank_angle"] >= c["from"] - 1e-6) & (t["crank_angle"] <= c["to"] + 1e-6)
        x = t["crank_angle"][on] - (c["from"] - start)
        style = {"color": colours[k % len(colours)], "lw": 1.6, "label": f"cycle {c['cycle']}"}
        axes[0, 0].plot(x, t["pressure"][on] / 1e5, **style)
        axes[0, 1].loglog(t["volume"][on] * 1e6, t["pressure"][on] / 1e5, **style)
        axes[1, 0].plot(x, t["tumble_ratio"][on], **style)
        axes[1, 1].semilogy(x, t["kinetic_energy"][on] * 1e6, **style)
    period = max(report["closed_periods"], key=lambda c: c["peak_pressure"])
    closed = (t["crank_angle"] > period["from"]) & (t["crank_angle"] <= period["to"])
    v, p = t["volume"][closed], t["pressure"][closed]
    axes[0, 1].plot(v * 1e6, p[0] / 1e5 * (v[0] / v) ** GAMMA, color="black", lw=1.0, ls="--",
                    label=f"isentrope, exponent {GAMMA:.3f}")
    q = {s["quantity"]: s for s in report["statistics"]["quantities"]}["tumble_at_tdc"]
    axes[0, 0].set_ylabel("pressure of the cylinder (bar)")
    axes[0, 0].set_title(f"Peak pressure {period['peak_pressure'] / 1e5:.2f} bar at {period['peak_angle'] % CYCLE:.0f}°", fontsize=10)
    axes[0, 1].set_xlabel("volume of the cylinder (cm³)")
    axes[0, 1].set_ylabel("pressure of the cylinder (bar)")
    n = period["compression_exponent"]
    axes[0, 1].set_title(f"The closed cylinder follows the isentrope: fitted exponent {n:.4f}", fontsize=10)
    axes[1, 0].set_ylabel("tumble ratio")
    spread = "" if q["deviation"] is None else f", deviation {q['deviation']:.3f}"
    axes[1, 0].set_title(f"Tumble ratio at the top dead centre: mean {q['mean']:+.3f}{spread}", fontsize=10)
    axes[1, 1].set_ylabel("kinetic energy of the gas (µJ)")
    axes[1, 1].set_title("The intake drives the flow, the compression keeps part of it", fontsize=10)
    axes[1, 1].set_ylim(bottom=0.1)
    for ax in (axes[0, 0], axes[1, 0], axes[1, 1]):
        ax.axvspan(CLOSES, OPENS, color="0.9", zorder=0)
        ax.set_xlim(start, start + CYCLE)
        ax.set_xticks(np.arange(start, start + CYCLE + 1, 90.0))
        ax.set_xlabel("crank angle in the cycle (degrees); grey: valve closed")
    for ax in axes.flat:
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=9)
    save(fig, out, "engine_crank_cycles.png")


def save(fig, out, name):
    path = os.path.join(out, name)
    fig.savefig(path, dpi=110)
    plt.close(fig)
    print(f"wrote {path}")


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    out, run = sys.argv[1:]
    os.makedirs(out, exist_ok=True)
    report = report_of(run)
    tumble(out, run, report)
    cycles(out, run, report)


if __name__ == "__main__":
    main()
