"""The hand-over between epoch meshes of engine stage EN1 (gallery and recipe engine-epoch-handover).

engine_handover_events.png: a piston compresses a closed gas volume with a
warm core (30 K above the 300 K around it) by ten and lets it expand again,
and the run changes its mesh at five events of the motion bundle. Left: the
mid-plane at four crank angles, coloured by the temperature of the gas over
that of the gas around the core (the compression heats both by the same
factor), with the mesh lines and the piston in grey: at the event at 248.04
degrees on the mesh the run leaves, two steps later on the mesh it entered,
at the top dead centre, and after the event at 71.71 degrees of the
expansion on the finer mesh again. Right,
top: the thermodynamic pressure against the isentrope over the crank angle
for the case file with its five events and for the same chamber on one
mesh. Right, bottom: what each event changed of the mass, of p₀ and of the
kinetic energy of the gas.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.engine_epoch_handover OUT_DIR RUN_FINE RUN_EVENTS RUN_ONE_MESH

with the output directories of (the check command
`python3 tools/check/engine_epoch_handover.py` runs all of this and draws
the picture into target/engine-handover-check/pictures)

    target/release/foehn motion example output/handover/bundle_fine --cells 24,16,16 --layers 8,14,24 \\
        --keep 4 --period 360
    target/release/foehn flow examples/cases/flow/engine_piston_layer_events.toml --out output/handover/fine \\
        --set 'mesh_motion.bundle="'$PWD'/output/handover/bundle_fine"' \\
        --set 'energy.initial="300 + 30*exp(-((x-0.055)^2 + (y-0.043)^2 + (z-0.043)^2)/(2*0.014^2))"' \\
        --set 'output.fields_times=[0.009449861111111109,0.0097,0.025,0.03496027777777778,0.0352]'
    target/release/foehn flow examples/cases/flow/engine_piston_layer_events.toml --out output/handover/events
    target/release/foehn motion example output/handover/bundle_one --cells 12,6,6 --period 360
    target/release/foehn flow examples/cases/flow/engine_piston_layer_events.toml --out output/handover/one \\
        --set 'mesh_motion.bundle="'$PWD'/output/handover/bundle_one"'
"""
import glob
import json
import os
import sys

import matplotlib
import matplotlib.colors
import matplotlib.ticker

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.patches import Rectangle

from tools.plot.colormaps import RAINBOW
from tools.plot.engine_motion_bundle import BORE, GAMMA, H0, P0, SPEED, START, V0, field, history, plane, read

# the frames of the run on the finer mesh: step, what the panel says
SHOTS = [
    (38, "at the event, on the mesh the run leaves"),
    (40, "two steps later, on the next mesh"),
    (102, "top dead centre"),
    (143, "expansion, back on a finer mesh"),
]


def events_of(run):
    path = os.path.join(run, "flow.json")
    with open(path) as f:
        motion = json.load(f)["solves"][0]["transient"]["mesh_motion"]
    return motion.get("events", [])


def frames(ax_of, fig, run):
    h = history(run)
    time = {int(s): t for s, t in zip(h["step"], h["time"])}
    norm = matplotlib.colors.Normalize(vmin=1.0, vmax=1.1)
    pc = None
    for k, (step, what) in enumerate(SHOTS):
        path = os.path.join(run, f"fields_{step:06d}.vtkhdf")
        if not os.path.isfile(path):
            have = ", ".join(os.path.basename(f) for f in sorted(glob.glob(os.path.join(run, "fields_0*.vtkhdf"))))
            sys.exit(f"{path}: no such frame (run the case with the output.fields_times of this script); "
                     f"the folder holds: {have or 'no frames'}")
        pts, cells, cell, _ = read(path)
        temp = field(cell, "temperature", path)
        z = np.unique(np.round(pts[:, 2], 12))
        quads, owner, _ = plane(pts, cells, 2, z[len(z) // 2], [0, 1])
        layers = len(np.unique(np.round(pts[:, 0], 12))) - 1
        theta = START + 6.0 * SPEED * time[step]
        ax = ax_of(k)
        q = quads * 1000.0
        around = temp.min()
        pc = PolyCollection(q, array=temp[owner] / around, cmap=RAINBOW, norm=norm, edgecolors="k", linewidths=0.3)
        ax.add_collection(pc)
        xp = q[:, :, 0].max()
        ax.add_patch(Rectangle((xp, 0.0), 14.0, BORE * 1000.0, facecolor="0.55", edgecolor="k", lw=0.8))
        ax.text(xp + 7.0, BORE * 500.0, "piston", rotation=90, ha="center", va="center", color="w", fontsize=9)
        ax.plot([0, H0 * 1000 + 14], [0, 0], color="k", lw=1.6)
        ax.plot([0, H0 * 1000 + 14], [BORE * 1000] * 2, color="k", lw=1.6)
        ax.plot([0, 0], [0, BORE * 1000], color="k", lw=1.6)
        ax.set_xlim(-3, H0 * 1000 + 16)
        ax.set_ylim(-4, BORE * 1000 + 4)
        ax.set_aspect("equal")
        if k >= 2:
            ax.set_xlabel("x (mm), head at x = 0")
        if k % 2 == 0:
            ax.set_ylabel("y (mm)")
        ax.set_title(f"{theta:.2f}°: {what}\n{layers} layers, {len(temp)} cells, "
                     f"core {100.0 * (temp.max() / around - 1.0):.1f} % above {around:.0f} K", fontsize=9.5)
    fig.colorbar(pc, ax=[ax_of(k) for k in range(4)], shrink=0.6, location="bottom",
                 label="temperature of the gas over that of the gas around the core, T / T_min",
                 ticks=[1.0, 1.02, 1.04, 1.06, 1.08, 1.1])


def pressure(ax, with_events, one_mesh):
    events = events_of(with_events)
    for run, colour, width, label in [(one_mesh, "0.6", 4.0, "one mesh"),
                                      (with_events, "#1f5fbf", 1.4, f"{len(events)} events")]:
        h = history(run)
        theta = START + 6.0 * SPEED * h["time"]
        off = 100.0 * (h["p0"] / (P0 * (V0 / h["volume"]) ** GAMMA) - 1.0)
        k = np.argmin(np.abs(theta - 360.0))
        ax.plot(theta, off, color=colour, lw=width, label=f"{label}: {off[k]:+.3f} % at 360°, {off[-1]:+.4f} % at 540°")
    low, high = ax.get_ylim()
    ax.set_ylim(low - 0.4 * (high - low), high)  # room for the legend below the curves
    angles = [START + 6.0 * SPEED * e["time"] for e in events]
    for theta in angles:
        ax.axvline(theta, color="#d9480f", lw=0.9, ls="--")
    top = ax.secondary_xaxis("top")
    top.set_xticks(angles, [f"{e['cells_from']}→{e['cells_to']}" for e in events], fontsize=8, color="#d9480f")
    top.tick_params(length=0, pad=2)
    ax.set_xlim(180.0, 540.0)
    ax.set_xticks([180, 270, 360, 450, 540])
    ax.set_xlabel("crank angle (degrees); 360° is the top dead centre")
    ax.set_ylabel("p₀ / p₀,isentrope − 1 (%)")
    ax.set_title("closed volume, compression by ten: p₀ against the isentrope\n(dashed: the events, with the cells before → after)",
                 fontsize=10)
    ax.legend(fontsize=9, loc="lower center")
    ax.grid(True, alpha=0.3)


def changes(ax, with_events):
    events = events_of(with_events)
    if not events:
        sys.exit(f"{with_events}: the run passed no event (flow.json has no rows under mesh_motion.events)")
    floor = 1e-17
    x = np.arange(len(events))
    rows = [("mass", "mass", "#1f5fbf"), ("p0", "p₀", "#2b8a3e"), ("kinetic_energy", "kinetic energy", "#d9480f")]
    for i, (key, label, colour) in enumerate(rows):
        change = np.array([abs(e[key][1] / e[key][0] - 1.0) for e in events])
        ax.bar(x + 0.27 * (i - 1), np.maximum(change, floor), width=0.25, color=colour, label=label, bottom=floor / 10)
        for xi, c in zip(x, change):
            text = short(c)
            ax.text(xi + 0.27 * (i - 1), max(c, floor) * 1.6, text, ha="center", va="bottom", fontsize=7, rotation=90)
    ax.set_yscale("log")
    ax.set_ylim(floor / 10, 1e3)
    ax.axhline(2.2e-16, color="0.3", lw=0.9, ls=":", label="round-off of a number (2·10⁻¹⁶)")
    ax.set_xticks(x, [f"{START + 6.0 * SPEED * e['time']:.1f}°\n{e['cells_from']} → {e['cells_to']}" for e in events],
                  fontsize=8.5)
    ax.set_xlabel("event: crank angle, cells before → after")
    ax.set_ylabel("|after / before − 1|")
    ax.set_title("what an event changes in the domain", fontsize=10)
    ax.legend(fontsize=9, loc="upper left", ncol=2)
    ax.grid(True, axis="y", alpha=0.3)


def short(value):
    """A small number as `3·10⁻³`; `0` for an exact zero."""
    if value == 0.0:
        return "0"
    mantissa, exponent = f"{value:.0e}".split("e")
    raised = str(abs(int(exponent))).translate(str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{mantissa}·10{'⁻' if int(exponent) < 0 else ''}{raised}"


def main():
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    out, fine, with_events, one_mesh = sys.argv[1:5]
    os.makedirs(out, exist_ok=True)
    fig = plt.figure(figsize=(13.6, 8.8), constrained_layout=True)
    outer = fig.add_gridspec(1, 2, width_ratios=[1.0, 0.9])
    left = outer[0].subgridspec(2, 2)
    right = outer[1].subgridspec(2, 1)
    axes = [fig.add_subplot(left[k // 2, k % 2]) for k in range(4)]
    frames(lambda k: axes[k], fig, fine)
    pressure(fig.add_subplot(right[0]), with_events, one_mesh)
    changes(fig.add_subplot(right[1]), with_events)
    path = os.path.join(out, "engine_handover_events.png")
    fig.savefig(path, dpi=110)
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
