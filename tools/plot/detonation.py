"""Shocks and detonations of the explicit path (relief valve plan, stages
RV6 and RV7): the detonation tube, the container and the container with
cargo.

    pip install matplotlib h5py numpy pillow
    python3 -m tools.plot.detonation tube OUT_DIR TUBE_RUN
    python3 -m tools.plot.detonation container OUT_DIR CONTAINER_RUN
    python3 -m tools.plot.detonation ddt OUT_DIR DDT_RUN

with the output directories of

    target/release/foehn flow examples/cases/flow/detonation_tube.toml --out TUBE_RUN
    target/release/foehn flow examples/cases/flow/hydrogen_container_detonation.toml --out CONTAINER_RUN
    target/release/foehn flow examples/cases/flow/hydrogen_container_ddt.toml --out DDT_RUN

`tube` draws detonation_tube.png: the pressure and the temperature along
the tube at several times and the path of the front against the
Chapman-Jouguet speed. `container` draws container_detonation_fields.png
(pressure, temperature, Mach number and the highest pressure each place
saw), container_detonation_history.png (pressure at two places, plate lift
and force) and container_detonation.gif. `ddt` draws the same for the flame
that turns into a detonation between stacks of cargo: container_ddt_fields.png,
container_ddt_history.png and container_ddt.gif. If a field is missing the script
lists those the file has.
"""

import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.colors import LogNorm, Normalize
from matplotlib.patches import Rectangle

from tools.plot.colormaps import RAINBOW
from tools.plot.relief_valve_deflagration import column, field, nearest, snapshots, table

GREY = "#9a9a9a"
BLUE, GREEN, RED = "#1f5fa8", "#2e8b57", "#c0392b"


def quads_of(path):
    """The xy polygons and the cell fields of a one-layer hexahedral mesh."""
    import h5py

    from tools.plot.turbulence_fields import internal

    with h5py.File(path, "r") as f:
        g = internal(f)
        pts = g["Points"][:]
        cells = g["Connectivity"][:].reshape(-1, 8)
        data = {k: g["CellData"][k][:] for k in g["CellData"]}
    xyz = pts[cells]
    z = xyz[:, :, 2]
    low = np.argsort(z, axis=1, kind="stable")[:, :4]
    q = np.take_along_axis(xyz[:, :, :2], low[:, :, None], axis=1)
    m = q.mean(axis=1, keepdims=True)
    turn = np.argsort(np.arctan2(q[:, :, 1] - m[:, :, 1], q[:, :, 0] - m[:, :, 0]), axis=1)
    return np.take_along_axis(q, turn[:, :, None], axis=1), data


def solve(run):
    return json.load(open(os.path.join(run, "flow.json")))["solves"][0]


def front(run):
    """(x, t) of the self-ignition of each cell of a tube, sorted by x."""
    q, d = quads_of(snapshots(run)[-1][1])
    x, t = q.mean(axis=1)[:, 0], field(d, "ignition_time", run)
    k = np.argsort(x)
    x, t = x[k], t[k]
    return x[t > 0], t[t > 0]


def front_speed(run, lower, upper):
    """The speed of the front between two places (m/s): a straight line
    through the ignition times of its cells."""
    x, t = front(run)
    k = (x > lower) & (x < upper)
    return np.polyfit(t[k], x[k], 1)[0]


def tube(out, run):
    cj = solve(run)["explicit"]["chapman_jouguet"]
    fig, axes = plt.subplots(1, 3, figsize=(13.0, 4.2), constrained_layout=True)
    snaps = snapshots(run)
    colours = plt.get_cmap("viridis")(np.linspace(0.0, 0.88, len(snaps) - 1))
    for (t, path), c in zip(snaps[1:], colours):
        q, d = quads_of(path)
        x = q.mean(axis=1)[:, 0]
        k = np.argsort(x)
        for ax, name, f in ((axes[0], "pressure", 1e-5), (axes[1], "temperature", 1.0)):
            ax.plot(x[k], field(d, name, path)[k] * f, color=c, lw=1.2, label=f"{t * 1e3:.1f} ms")
    axes[0].axhline(cj["pressure"] / 1e5, color=RED, lw=1.0, ls="--", label="Chapman-Jouguet")
    axes[1].axhline(cj["temperature"], color=RED, lw=1.0, ls="--")
    axes[0].set_ylabel("pressure (bar)")
    axes[1].set_ylabel("temperature (K)")
    axes[0].legend(fontsize=8, ncol=3, loc="upper left")
    for ax in axes[:2]:
        ax.set_xlabel("x (m)")
    x, t = front(run)
    speed = front_speed(run, 1.0, 1.9)
    ax = axes[2]
    ax.plot(x, t * 1e3, color=BLUE, lw=2.0, label=f"front, {speed:.0f} m/s from 1.0 m to 1.9 m")
    i = np.searchsorted(x, 1.0)
    ax.plot(x, (t[i] + (x - x[i]) / cj["speed"]) * 1e3, color=RED, lw=1.0, ls="--",
            label=f"Chapman-Jouguet, {cj['speed']:.0f} m/s")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("time of ignition (ms)")
    ax.legend(fontsize=8)
    fig.suptitle("A detonation in stoichiometric hydrogen-air, 298 K, 1 atm", fontsize=11)
    p = os.path.join(out, "detonation_tube.png")
    fig.savefig(p, dpi=150)
    plt.close(fig)
    print(p)


def cargo(ax):
    """The stacks of hydrogen_container_ddt.toml."""
    for x0, top in ((1.0, 1.5), (2.2, 1.1), (3.4, 1.7), (4.6, 1.3)):
        ax.add_patch(Rectangle((x0, 0.0), 0.6, top, facecolor="#8a6d4b", edgecolor="#4a3a28", lw=0.8, zorder=3))


def show(ax, path, name, norm, cmap, lift, f=1.0, window=((0.0, 6.0), (0.0, 4.0))):
    q, d = quads_of(path)
    v = field(d, name, path) * f
    c = q.mean(axis=1)
    k = c[:, 1] < window[1][1] + 0.2
    pc = PolyCollection(q[k], array=v[k], cmap=cmap, norm=norm, edgecolors="face", linewidths=0.2,
                        antialiased=False)
    ax.add_collection(pc)
    for x0, x1 in ((0.0, 2.5), (3.5, 6.0)):
        ax.add_patch(Rectangle((x0, 2.4), x1 - x0, 0.1, color=GREY, zorder=3))
    ax.add_patch(Rectangle((2.3, 2.52 + lift), 1.4, 0.03, color="#303030", zorder=3))
    ax.set_aspect("equal")
    ax.set_xlim(*window[0])
    ax.set_ylim(*window[1])
    return pc


def container(out, run):
    body = table(os.path.join(run, "body_relief_plate.csv"))
    probes = table(os.path.join(run, "probes.csv"))
    tb, lb = column(body, "time"), column(body, "lift")

    def lift(t):
        return float(np.interp(t, tb, lb))

    snaps = snapshots(run)
    pressure = LogNorm(0.8, 40.0)
    # the wave below the plate, and near the far wall
    fig, axes = plt.subplots(2, 2, figsize=(12.0, 8.4), constrained_layout=True)
    for ax, (t, name, norm, cmap, label, f) in zip(axes.flat, (
        (1.4e-3, "pressure", pressure, RAINBOW, "pressure (bar)", 1e-5),
        (1.4e-3, "temperature", Normalize(300, 3200), "inferno", "temperature (K)", 1.0),
        (3.4e-3, "pressure", pressure, RAINBOW, "pressure (bar)", 1e-5),
        (1.0, "peak_pressure", LogNorm(1.0, 60.0), RAINBOW, "highest pressure of the run (bar)", 1e-5),
    )):
        at, path = nearest(snaps, t)
        pc = show(ax, path, name, norm, cmap, lift(at), f)
        fig.colorbar(pc, ax=ax, shrink=0.75, label=label)
        ax.set_title(f"t = {at * 1e3:.1f} ms", fontsize=10)
    fig.suptitle("Detonation of 30 vol% hydrogen in air in a container with a relief plate", fontsize=12)
    p = os.path.join(out, "container_detonation_fields.png")
    fig.savefig(p, dpi=130)
    plt.close(fig)
    print(p)

    fig, axes = plt.subplots(3, 1, figsize=(8.0, 8.0), sharex=True, constrained_layout=True)
    tp = column(probes, "time") * 1e3
    axes[0].plot(tp, column(probes, "far_wall_p") / 1e5, color=RED, lw=1.2, label="far wall")
    axes[0].plot(tp, column(probes, "below_plate_p") / 1e5, color=BLUE, lw=1.2, label="below the plate")
    axes[0].set_ylabel("pressure (bar)")
    axes[0].legend(fontsize=8)
    axes[1].plot(tb * 1e3, column(body, "flow_force") / 1e6, color=BLUE, lw=1.2, label="flow on the plate")
    axes[1].plot(tb * 1e3, column(body, "spring_force") / 1e6, color=GREEN, lw=1.2, label="spring")
    axes[1].set_ylabel("force (MN per m)")
    axes[1].legend(fontsize=8)
    axes[2].plot(tb * 1e3, lb * 1e3, color=BLUE, lw=1.5)
    axes[2].set_ylabel("plate lift (mm)")
    axes[2].set_xlabel("time (ms)")
    fig.suptitle("The wave is through before the plate has opened", fontsize=11)
    p = os.path.join(out, "container_detonation_history.png")
    fig.savefig(p, dpi=150)
    plt.close(fig)
    print(p)

    from PIL import Image

    frames = []
    for t, path in snaps[: 1 + int(np.searchsorted([s[0] for s in snaps], 0.0081))]:
        fig = plt.figure(figsize=(6.4, 4.7), dpi=100)
        ax = fig.add_axes([0.02, 0.02, 0.96, 0.9])
        show(ax, path, "pressure", pressure, RAINBOW, lift(t), 1e-5)
        ax.set_axis_off()
        ax.set_title(f"pressure, t = {t * 1e3:4.1f} ms, plate lift {lift(t) * 1e3:5.1f} mm", fontsize=10)
        fig.canvas.draw()
        frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[:, :, :3]))
        plt.close(fig)
    p = os.path.join(out, "container_detonation.gif")
    frames[0].save(p, save_all=True, append_images=frames[1:], duration=130, loop=0)
    print(p)


def last_front(run, y=2.0, lower=5.1, upper=5.8):
    """The speed (m/s) of the self-ignition along the row of cells at height
    `y` in the last metre before the far wall, and the times it passes
    `lower` and `upper`."""
    q, d = quads_of(snapshots(run)[-1][1])
    c, t = q.mean(axis=1), field(d, "ignition_time", run)
    row = np.unique(np.abs(c[:, 1] - y).round(6))[0]
    k = (np.abs(np.abs(c[:, 1] - y) - row) < 1e-5) & (c[:, 0] > lower) & (c[:, 0] < upper) & (t > 0) & (c[:, 1] <= y)
    a, b = np.polyfit(t[k], c[k, 0], 1)
    return a, (lower - b) / a, (upper - b) / a


def ddt(out, run):
    body = table(os.path.join(run, "body_relief_plate.csv"))
    probes = table(os.path.join(run, "probes.csv"))
    tb, lb = column(body, "time"), column(body, "lift")

    def lift(t):
        return float(np.interp(t, tb, lb))

    snaps = [s for s in snapshots(run) if s[0] <= 0.03001]
    pressure, heat = LogNorm(0.8, 60.0), Normalize(300, 3200)
    fig, axes = plt.subplots(3, 2, figsize=(12.0, 12.4), constrained_layout=True)
    for ax, (t, name, norm, cmap, label, f) in zip(axes.flat, (
        (23.0e-3, "temperature", heat, "inferno", "temperature (K)", 1.0),
        (25.0e-3, "temperature", heat, "inferno", "temperature (K)", 1.0),
        (26.2e-3, "temperature", heat, "inferno", "temperature (K)", 1.0),
        (26.2e-3, "pressure", pressure, RAINBOW, "pressure (bar)", 1e-5),
        (26.6e-3, "pressure", pressure, RAINBOW, "pressure (bar)", 1e-5),
        (30.0e-3, "peak_pressure", LogNorm(1.0, 100.0), RAINBOW, "highest pressure of the run (bar)", 1e-5),
    )):
        at, path = nearest(snaps, t)
        pc = show(ax, path, name, norm, cmap, lift(at), f)
        cargo(ax)
        fig.colorbar(pc, ax=ax, shrink=0.75, label=label)
        ax.set_title(f"t = {at * 1e3:.1f} ms, plate lift {lift(at) * 1e3:.0f} mm", fontsize=10)
    fig.suptitle("A flame between stacks of cargo turns into a detonation", fontsize=12)
    p = os.path.join(out, "container_ddt_fields.png")
    fig.savefig(p, dpi=130)
    plt.close(fig)
    print(p)

    speed, start, _ = last_front(run)
    fig, axes = plt.subplots(2, 1, figsize=(8.0, 5.8), sharex=True, constrained_layout=True)
    tp = column(probes, "time") * 1e3
    axes[0].semilogy(tp, column(probes, "far_wall_p") / 1e5, color=RED, lw=1.2, label="far wall")
    axes[0].semilogy(tp, column(probes, "below_plate_p") / 1e5, color=BLUE, lw=1.2, label="below the plate")
    axes[0].set_ylabel("pressure (bar)")
    axes[1].plot(tb * 1e3, lb * 1e3, color=BLUE, lw=1.5)
    axes[1].set_ylabel("plate lift (mm)")
    axes[1].set_xlabel("time (ms)")
    for ax in axes:
        ax.axvline(start * 1e3, color="0.4", lw=1.0, ls=":", label=f"detonation in the last metre, {speed:.0f} m/s")
        ax.set_xlim(15.0, 30.0)
    axes[0].legend(fontsize=8, loc="upper left")
    p = os.path.join(out, "container_ddt_history.png")
    fig.savefig(p, dpi=150)
    plt.close(fig)
    print(p)

    from PIL import Image

    frames = []
    for i, (t, path) in enumerate(snaps):
        if t < 0.0219 and i % 5:
            continue
        fig = plt.figure(figsize=(6.4, 8.8), dpi=80)
        for k, (name, norm, cmap, f, label) in enumerate((
            ("temperature", heat, "inferno", 1.0, "temperature"),
            ("pressure", pressure, RAINBOW, 1e-5, "pressure"),
        )):
            ax = fig.add_axes([0.02, 0.5 - 0.49 * k, 0.96, 0.45])
            show(ax, path, name, norm, cmap, lift(t), f)
            cargo(ax)
            ax.set_axis_off()
            ax.set_title(f"{label}, t = {t * 1e3:4.1f} ms, plate lift {lift(t) * 1e3:5.1f} mm", fontsize=10)
        fig.canvas.draw()
        frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[:, :, :3]))
        plt.close(fig)
    p = os.path.join(out, "container_ddt.gif")
    frames[0].save(p, save_all=True, append_images=frames[1:], duration=130, loop=0)
    print(p)


def main():
    if len(sys.argv) != 4 or sys.argv[1] not in ("tube", "container", "ddt"):
        sys.exit(__doc__)
    what, out, run = sys.argv[1:]
    os.makedirs(out, exist_ok=True)
    {"tube": tube, "container": container, "ddt": ddt}[what](out, run)


if __name__ == "__main__":
    main()
