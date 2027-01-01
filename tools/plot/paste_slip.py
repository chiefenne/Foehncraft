"""Pastes that slide along walls (gallery entry %PR%).

paste_slip_press.png: a dab of paste pressed flat, in the left half between
plates it sticks to, in the right half between plates it slides on, coloured
by the speed outwards over its mean; and the force of both presses.
paste_slip_slit.png: a paste that slides through a slit by three friction
laws, the laws, and the errors over the cell size.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.paste_slip OUT_DIR WORK

WORK is target/paste-slip-check of `python3 tools/check/paste_slip.py`.
"""
import sys
from pathlib import Path

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.check import paste as P
from tools.check.paste_slip import LAWS, PASTE_FRICTION, paste_force
from tools.plot.rheology import errors, fields, need

STEP, TALL = 5e-4, 10.0  # s; the height is drawn ten times as large
COLOURS = {"root": "#c0392b", "linear": "#2471a3", "square": "#1e8449"}
NAMES = {"root": "index 0.5", "linear": "index 1 (Navier)", "square": "index 2"}
# the slit of the case: height (m), pressure gradient (Pa/m), the paste
SLIT, GRADIENT, K, N = 1e-3, 5e5, 40.0, 0.5


def dab(path, t):
    """Radius and height (mm) and the speed outwards over its mean, by rows;
    nothing where there is air."""
    with h5py.File(path) as f:
        g = f["VTKHDF"]["internal"]
        data = g["CellData"]
        a = need({k: data[k][:] for k in data}, "volume_fraction", str(path))
        v = need({k: data[k][:] for k in data}, "velocity", str(path))[:, 1]
        p, n, o = (g[k][:] for k in ("Points", "Connectivity", "Offsets"))
    c = np.add.reduceat(p[n], o[:-1], axis=0) / np.diff(o)[:, None]
    u = np.where(a > 0.5, v / (P.SPEED * c[:, 1] / (2 * P.gap(t))), np.nan)
    order = np.lexsort((np.round(c[:, 0], 8), np.round(c[:, 1], 6)))
    nx = int(np.argmax(np.diff(c[order, 0]) < 0)) + 1
    r, x, u = (q[order].reshape(-1, nx) for q in (1e3 * c[:, 1], 1e3 * c[:, 0], u))
    return r.mean(axis=1), x.mean(axis=0), u


def press(out, work):
    steps = sorted(int(p.stem[-6:]) for p in (work / "paste_slides").glob("fields_0*.vtkhdf"))
    steps = [s for s in steps if s > 0]
    fig = plt.figure(figsize=(14.0, 9.0), constrained_layout=True)
    top, bottom = fig.subfigures(2, 1, height_ratios=(1.4, 1.0))
    axes = top.subplots(len(steps), 1, sharex=True, sharey=True)
    shown = None
    for ax, s in zip(axes, steps):
        t = STEP * s
        for name, side in (("paste_sticks", -1), ("paste_slides", 1)):
            r, x, u = dab(work / name / f"fields_{s:06d}.vtkhdf", t)
            shown = ax.pcolormesh(side * r, TALL * x, u.T, shading="nearest", cmap="turbo", vmin=0.0, vmax=1.6)
        h = 1e3 * P.gap(t)
        ax.fill_between([-17, 17], TALL * h, TALL * 0.5, color="0.55")
        ax.fill_between([-17, 17], -0.8, 0, color="0.55")
        ax.axvline(0, color="white", lw=1.5)
        ax.set_ylim(-0.8, TALL * 0.5)
        ax.set_xlim(-17, 17)
        ax.set_yticks([])
        ax.set_facecolor("#e8f1f6")
        ax.text(16.7, TALL * 0.45, f"{t:.3f} s, {h:.2f} mm", ha="right", va="center", color="white", weight="bold")
    axes[0].set_title("left: the paste sticks to both plates", loc="left")
    axes[0].set_title("right: it slides on them (height drawn 10 times)", loc="right")
    axes[-1].set_xlabel("radius (mm)")
    top.colorbar(shown, ax=axes, label="speed outwards / its mean over the gap")
    ax = bottom.subplots(1, 1)
    t = np.linspace(0, P.END, 60)
    for name, exact, colour, label in (
        ("paste_sticks", P.force, "#2471a3", "sticks"),
        ("paste_slides", lambda v: paste_force(v, PASTE_FRICTION), "#e0701a", "slides"),
    ):
        ax.plot(t, [exact(v) for v in t], color=colour, lw=1.4, label=f"{label}, thin layer")
        some = P.pressed(work / name)[1::4]
        ax.plot([v[0] for v in some], [v[1] for v in some], "o", color=colour, label=f"{label}, computed (means of ten steps)")
    ax.set_xlabel("time (s)")
    ax.set_ylabel("force of the press (N)")
    ax.grid(alpha=0.3)
    ax.legend(loc="upper left")
    fig.savefig(out / "paste_slip_press.png", dpi=100)
    plt.close(fig)


def exact(y):
    """Velocity (m/s) of the power-law paste that sticks."""
    half = SLIT / 2
    e = 1 + 1 / N
    return (GRADIENT / K) ** (1 / N) / e * (half**e - np.abs(y - half) ** e)


def slit(out, work):
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.8), constrained_layout=True)
    wall = GRADIENT * SLIT / 2
    line = np.linspace(0, SLIT, 401)
    axes[0].plot(1e3 * exact(line), 1e3 * line, "k--", lw=1.2, label="sticks")
    for i, (name, (k, m)) in enumerate(LAWS.items()):
        colour = COLOURS[name]
        _, data, centre = fields(str(work / f"slit_{name}"))
        x, y = centre[:, 0], centre[:, 1]
        keep = np.abs(x - 1.0 - 0.1 * (i - 1)) < 0.012
        slip = (wall / k) ** (1 / m)
        if i == 1:
            axes[0].plot(1e3 * (exact(line) + slip), 1e3 * line, color="0.3", lw=1.2, label="slides, exact")
        axes[0].plot(1e3 * need(data, "velocity_x", str(work))[keep], y[keep], "osD"[i], ms=4, mfc="none", color=colour,
                     label=NAMES[name])
        s = np.linspace(0, 6e-3, 200)
        axes[1].plot(1e3 * s, k * s**m, color=colour, lw=1.6, label=NAMES[name])
        h, flow, _ = errors(str(work / f"slit_{name}"))
        h = h[: len(flow)] / SLIT
        axes[2].loglog(h, flow, "osD"[i] + "-", color=colour, mfc="none", label=NAMES[name])
    axes[1].plot([3.0], [wall], "ko", ms=6)
    axes[1].annotate("the stress of this slit", (3.0, wall), (3.3, 130), arrowprops={"arrowstyle": "-", "lw": 0.7})
    axes[1].set_ylim(0, 600)
    ref = np.array([h.min(), h.max()])
    axes[2].loglog(ref, 2e-4 * (ref / ref[0]) ** 2, "k--", lw=0.8, label="second order")
    for ax, label, up, title in zip(
        axes,
        ("velocity (mm/s)", "speed against the wall (mm/s)", "cell size / height"),
        ("y (mm)", "friction of the wall (Pa)", "L2 error of the velocity"),
        ("cells on the exact profile", "three friction laws", "error over the cell size"),
    ):
        ax.set_xlabel(label)
        ax.set_ylabel(up)
        ax.set_title(title, loc="left", fontsize=11)
        ax.grid(True, which="major", lw=0.3, alpha=0.5)
        ax.legend(fontsize=9)
    fig.savefig(out / "paste_slip_slit.png", dpi=100)
    plt.close(fig)


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    out, work = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    press(out, work)
    slit(out, work)


if __name__ == "__main__":
    main()
