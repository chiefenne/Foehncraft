"""A lean hydrogen deflagration vented by a spring relief plate (relief
valve plan, stages RV4 and RV5, gallery and recipe of the deflagration).

    pip install matplotlib h5py numpy pillow
    python3 -m tools.plot.relief_valve_deflagration box OUT_DIR BOX_RUN
    python3 -m tools.plot.relief_valve_deflagration valve OUT_DIR VALVE_RUN

with the output directories of

    target/release/foehn flow examples/cases/flow/hydrogen_deflagration_closed_box.toml --out BOX_RUN
    target/release/foehn flow examples/cases/flow/hydrogen_container_relief_valve.toml --out VALVE_RUN

`box` draws hydrogen_deflagration_box.png: the temperature of the closed
box at three times and the pressure rise to the exact complete
combustion pressure (`tools/plot/deflagration_vessel_exact.py`).

`valve` draws relief_valve_deflagration_fields.png (temperature, gauge
pressure, water and Mach number at one time), relief_valve_deflagration_
frames.png (the temperature at four times), relief_valve_deflagration_
history.png (container pressure, plate lift, forces, vented mass flow)
and relief_valve_deflagration.gif (the animation: temperature with the
plate lift inset). If a field is missing the script lists those the file
has.
"""

import csv
import json
import os
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.patches import Rectangle

from tools.plot.colormaps import RAINBOW
from tools.plot.turbulence_fields import read

P_OUT = 101325.0
GREY = "#9a9a9a"
#: the container's roof on both sides of the vent and the plate (seated)
ROOF = [((0.0, 2.5), (2.4, 2.5)), ((3.5, 6.0), (2.4, 2.5))]
PLATE_X, PLATE_Y = (2.3, 3.7), (2.503, 2.533)


def table(path):
    lines = [ln for ln in open(path, encoding="utf-8") if not ln.startswith("#")]
    return list(csv.DictReader(lines))


def column(rows, name):
    return np.array([float(r[name]) for r in rows])


def field(d, name, path):
    if name not in d:
        sys.exit(f"{path} has no field {name!r}; it has: {', '.join(sorted(d))}")
    return d[name]


def snapshots(run):
    """(time, path) of the field files of a run, from its series.json."""
    out = []
    path = os.path.join(run, "series.json")
    if os.path.isfile(path):
        for e in json.load(open(path))["entries"]:
            name = e.get("files", {}).get("fields", "")
            p = os.path.join(run, name)
            if re.search(r"fields_\d+\.vtkhdf$", name) and os.path.isfile(p):
                out.append((float(e["time"]), p))
    if not out:
        sys.exit(f"{run}: no fields_<step>.vtkhdf in series.json; run the case with its [output] fields_every")
    return sorted(out)


def nearest(snaps, t):
    return min(snaps, key=lambda s: abs(s[0] - t))


def draw(ax, path, name, norm, cmap=RAINBOW, transform=None, window=None):
    quads, _, d = read(path)
    v = field(d, name, path)
    if transform is not None:
        v = transform(v)
    keep = np.ones(len(v), bool)
    if window is not None:
        c = quads.mean(axis=1)
        (xa, xb), (ya, yb) = window
        keep = (c[:, 0] > xa - 0.1) & (c[:, 0] < xb + 0.1) & (c[:, 1] > ya - 0.1) & (c[:, 1] < yb + 0.1)
    pc = PolyCollection(quads[keep], array=v[keep], cmap=cmap, norm=norm, edgecolors="face",
                        linewidths=0.3, antialiased=False)
    ax.add_collection(pc)
    ax.set_aspect("equal")
    if window is not None:
        ax.set_xlim(*window[0])
        ax.set_ylim(*window[1])
    else:
        ax.autoscale_view()
    return pc


def solids(ax, lift):
    for (x0, x1), (y0, y1) in ROOF:
        ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, color=GREY, zorder=3))
    (x0, x1), (y0, y1) = PLATE_X, PLATE_Y
    ax.add_patch(Rectangle((x0, y0 + lift), x1 - x0, y1 - y0, color="#505050", zorder=3))


def box(out, run):
    from tools.plot import deflagration_vessel_exact as ex
    import tomllib

    snaps = snapshots(run)
    times = (0.02, 0.035, 0.05)
    case = tomllib.load(open(os.path.join(run, "case.resolved.toml"), "rb"))
    _, p_exact, _ = ex.end_state(ex.start_cells(case))
    fig = plt.figure(figsize=(12.0, 4.4), constrained_layout=True)
    gs = fig.add_gridspec(1, 4, width_ratios=[1, 1, 1, 1.3])
    norm = matplotlib.colors.Normalize(300.0, 2800.0)
    for i, t in enumerate(times):
        ax = fig.add_subplot(gs[i])
        tt, path = nearest(snaps, t)
        pc = draw(ax, path, "temperature", norm, cmap="inferno")
        ax.set_title(f"{tt * 1e3:.0f} ms", fontsize=9)
        ax.set_xticks([0, 0.5, 1.0])
        ax.set_yticks([0, 0.5, 1.0] if i == 0 else [])
    fig.colorbar(pc, ax=fig.axes, location="left", label="temperature (K)", shrink=0.8)
    ax = fig.add_subplot(gs[3])
    pr = table(os.path.join(run, "probes.csv"))
    ax.plot(column(pr, "time") * 1e3, column(pr, "centre_p") / 1e5, color="#1f5fa8", lw=1.5,
            label="box (probe in the centre)")
    ax.plot(column(pr, "time") * 1e3, column(pr, "far_p") / 1e5, color="#e67e22", lw=1.0, ls=":",
            label="box (probe in the far corner)")
    ax.axhline(p_exact / 1e5, color="#c0392b", ls="--", lw=1.0,
               label=f"exact end, complete combustion: {p_exact / 1e5:.3f} bar")
    ax.set_xlabel("time (ms)")
    ax.set_ylabel("pressure (bar)")
    ax.legend(fontsize=8, loc="center right")
    fig.suptitle("Lean hydrogen (20 vol%) burns in a closed 1 m box: flame-speed closure on 2 cm cells",
                 fontsize=10)
    path = os.path.join(out, "hydrogen_deflagration_box.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(path)


def valve(out, run):
    snaps = snapshots(run)
    body = table(os.path.join(run, "body_relief_plate.csv"))
    tb, lb = column(body, "time"), column(body, "lift")

    def lift(t):
        return float(np.interp(t, tb, lb))

    window = ((0.0, 6.0), (0.0, 5.5))
    tnorm = matplotlib.colors.Normalize(280.0, 2600.0)
    # the time of the largest lift
    t_peak = float(tb[int(np.argmax(lb))])
    tt, path = nearest(snaps, t_peak)

    # 1: four fields at the largest lift
    quads, _, d = read(path)
    g = (field(d, "pressure", path) - P_OUT) / 1e3
    panels = [
        ("temperature", tnorm, "inferno", None, "temperature (K)"),
        ("pressure", matplotlib.colors.Normalize(float(g.min()), float(g.max())), RAINBOW,
         lambda p: (p - P_OUT) / 1e3, "gauge pressure (kPa)"),
        ("Y_H2O", matplotlib.colors.Normalize(0.0, 0.16), "viridis", None, "water mass fraction (-)"),
        ("mach", matplotlib.colors.Normalize(0.0, float(field(d, "mach", path).max())), RAINBOW, None,
         "Mach number (-)"),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(11.0, 10.0), constrained_layout=True)
    for ax, (name, norm, cmap, tr, label) in zip(axes.flat, panels):
        pc = draw(ax, path, name, norm, cmap=cmap, transform=tr, window=window)
        solids(ax, lift(tt))
        fig.colorbar(pc, ax=ax, label=label, shrink=0.8, pad=0.01)
        ax.set_title(label.split(" (")[0], fontsize=9, loc="left")
    fig.suptitle(f"Vented hydrogen deflagration at {tt * 1e3:.0f} ms, plate lift {lift(tt) * 1e3:.0f} mm",
                 fontsize=10)
    p = os.path.join(out, "relief_valve_deflagration_fields.png")
    fig.savefig(p, dpi=130)
    plt.close(fig)
    print(p)

    # 2: the temperature at four times
    picks = [nearest(snaps, f * snaps[-1][0]) for f in (0.3, 0.42, 0.6, 1.0)]
    fig, axes = plt.subplots(1, 4, figsize=(15.0, 4.6), constrained_layout=True)
    for ax, (t, path) in zip(axes, picks):
        pc = draw(ax, path, "temperature", tnorm, cmap="inferno", window=window)
        solids(ax, lift(t))
        ax.set_title(f"{t * 1e3:.0f} ms, lift {lift(t) * 1e3:.0f} mm", fontsize=9)
        ax.set_xticks([0, 2, 4, 6])
    fig.colorbar(pc, ax=axes, label="temperature (K)", shrink=0.8, pad=0.01)
    p = os.path.join(out, "relief_valve_deflagration_frames.png")
    fig.savefig(p, dpi=130)
    plt.close(fig)
    print(p)

    # 3: histories
    pr = table(os.path.join(run, "probes.csv"))
    fig, axes = plt.subplots(3, 1, figsize=(8.0, 8.4), sharex=True, constrained_layout=True)
    ax = axes[0]
    ax.plot(column(pr, "time") * 1e3, (column(pr, "container_p") - P_OUT) / 1e3, color="#1f5fa8", lw=1.5)
    ax.set_ylabel("container overpressure (kPa)")
    ax = axes[1]
    ax.plot(tb * 1e3, lb * 1e3, color="#1f5fa8", lw=1.5)
    ax.set_ylabel("plate lift (mm)")
    ax = axes[2]
    ax.plot(tb * 1e3, column(body, "flow_force") / 1e3, color="#1f5fa8", lw=1.4, label="flow on the plate")
    ax.plot(tb * 1e3, column(body, "spring_force") / 1e3, color="#2e8b57", lw=1.2, label="spring")
    ax.set_ylabel("force (kN per m)")
    ax.set_xlabel("time (ms)")
    ax.legend(fontsize=8)
    fig.suptitle("Vented hydrogen deflagration: container pressure, plate lift and forces", fontsize=10)
    p = os.path.join(out, "relief_valve_deflagration_history.png")
    fig.savefig(p, dpi=150)
    plt.close(fig)
    print(p)

    # 4: the animation
    from PIL import Image

    frames = []
    for t, path in snaps[::max(1, len(snaps) // 60)]:
        fig = plt.figure(figsize=(6.4, 6.4), dpi=80)
        ax = fig.add_axes([0.02, 0.02, 0.96, 0.9])
        draw(ax, path, "temperature", tnorm, cmap="inferno", window=window)
        solids(ax, lift(t))
        ax.set_axis_off()
        ax.set_title(f"t = {t * 1e3:5.1f} ms", fontsize=10)
        inset = fig.add_axes([0.66, 0.66, 0.3, 0.22])
        inset.plot(tb * 1e3, lb * 1e3, color="0.7", lw=0.8)
        k = tb <= t
        inset.plot(tb[k] * 1e3, lb[k] * 1e3, color="#1f5fa8", lw=1.2)
        inset.set_title("plate lift (mm)", fontsize=7)
        inset.tick_params(labelsize=6)
        fig.canvas.draw()
        frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[:, :, :3]))
        plt.close(fig)
    p = os.path.join(out, "relief_valve_deflagration.gif")
    frames[0].save(p, save_all=True, append_images=frames[1:], duration=120, loop=0)
    print(p)


def main():
    if len(sys.argv) != 4 or sys.argv[1] not in ("box", "valve"):
        sys.exit(__doc__)
    what, out, run = sys.argv[1:]
    os.makedirs(out, exist_ok=True)
    {"box": box, "valve": valve}[what](out, run)


if __name__ == "__main__":
    main()
