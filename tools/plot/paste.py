"""Flow laws of pastes (gallery entry 676).

paste_press.png: a dab of paste with a yield stress that is pressed flat, its
viscosity at four times, and the force of the press against that of a thin
layer.
paste_slit.png: four laws in a slit against their exact profiles, the
viscosity across the slit and the errors over the cell size.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.paste OUT_DIR WORK

WORK is target/paste-check of `python3 tools/check/paste.py`.
"""
import sys
from pathlib import Path

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm

from tools.check.paste import END, LAWS, force, gap, pressed
from tools.plot.rheology import errors, fields, need

STEP, TALL = 5e-4, 10.0  # s; the height is drawn ten times as large
NAMES = {
    "herschel_bulkley": ("Herschel-Bulkley", "#c0392b"),
    "casson": ("Casson", "#e08a1e"),
    "cross": ("Cross", "#2471a3"),
    "carreau_yasuda": ("Carreau-Yasuda", "#1e8449"),
}
# the slit of the case: height (m) and pressure gradient (Pa/m)
SLIT, GRADIENT = 1e-3, 5e5


def viscosity(name, rate):
    """The law written down a second time, without its smoothing."""
    k = LAWS[name]
    if name == "herschel_bulkley":
        return k["yield_stress"] / rate + k["consistency"] * rate ** (k["index"] - 1)
    if name == "casson":
        return (np.sqrt(k["plastic_viscosity"]) + np.sqrt(k["yield_stress"] / rate)) ** 2
    span = k["zero_shear"] - k["infinite_shear"]
    if name == "cross":
        return k["infinite_shear"] + span / (1 + (k["zero_shear"] * rate / k["critical_stress"]) ** (1 - k["index"]))
    a = k["transition"]
    return k["infinite_shear"] + span * (1 + (k["time"] * rate) ** a) ** ((k["index"] - 1) / a)


def exact(name, y):
    """Velocity (m/s) across the slit: the slope that belongs to the stress at
    each place, summed up from the wall."""
    s = np.linspace(0, SLIT / 2, 4001)
    rate = np.logspace(-9, 6, 20001)
    slope = np.interp(GRADIENT * s, viscosity(name, rate) * rate, rate, left=0.0)
    steps = 0.5 * (slope[1:] + slope[:-1]) * np.diff(s)
    u = np.append(np.cumsum(steps[::-1])[::-1], 0.0)
    return np.interp(np.abs(y - SLIT / 2), s, u)


def dab(path):
    """Radius and height (mm), viscosity and share of paste, by rows."""
    with h5py.File(path) as f:
        g = f["VTKHDF"]["internal"]
        a, eta, p, n, o = (
            g[k][:]
            for k in ("CellData/volume_fraction", "CellData/viscosity", "Points", "Connectivity", "Offsets")
        )
    c = np.add.reduceat(p[n], o[:-1], axis=0) / np.diff(o)[:, None]
    order = np.lexsort((np.round(c[:, 0], 8), np.round(c[:, 1], 6)))
    nx = int(np.argmax(np.diff(c[order, 0]) < 0)) + 1
    return [v[order].reshape(-1, nx) for v in (1e3 * c[:, 1], 1e3 * c[:, 0], eta, a)]


def press(out, work):
    files = [p for p in sorted((work / "press").glob("fields_0*.vtkhdf")) if int(p.stem[-6:]) > 0]
    fig = plt.figure(figsize=(14.0, 9.0), constrained_layout=True)
    top, bottom = fig.subfigures(2, 1, height_ratios=(1.4, 1.0))
    axes = top.subplots(len(files), 1, sharex=True, sharey=True)
    shown = None
    for ax, path in zip(axes, files):
        r, x, eta, a = dab(path)
        t = STEP * int(path.stem[-6:])
        # the other half of the cut is the mirror image
        r, x = r.mean(axis=1), x.mean(axis=0)
        r = np.append(-r[::-1], r)
        eta = np.where(a > 0.5, eta, np.nan)
        shown = ax.pcolormesh(r, TALL * x, np.vstack((eta[::-1], eta)).T, shading="nearest", cmap="plasma",
                              norm=LogNorm(3, 600))
        h = 1e3 * gap(t)
        ax.fill_between([-17, 17], TALL * h, TALL * 0.5, color="0.55")
        ax.fill_between([-17, 17], -0.8, 0, color="0.55")
        ax.set_ylim(-0.8, TALL * 0.5)
        ax.set_xlim(-17, 17)
        ax.set_yticks([])
        ax.set_facecolor("#e8f1f6")
        ax.text(16.7, TALL * 0.45, f"{t:.3f} s, {h:.2f} mm", ha="right", va="center", color="white", weight="bold")
    axes[0].set_title("A dab of paste between chip and heat sink (cut through the middle, height drawn 10 times)", loc="left")
    axes[-1].set_xlabel("radius (mm)")
    top.colorbar(shown, ax=axes, label="viscosity (Pa s)")
    ax = bottom.subplots(1, 1)
    t = np.linspace(0, END, 100)
    ax.plot(t, [force(v) for v in t], color="black", lw=1.4, label="thin layer with a yield stress")
    some = pressed(work / "press")[1::4]
    ax.plot([v[0] for v in some], [v[1] for v in some], "o", color="#e0701a", label="computed, means of ten time steps")
    ax.set_xlabel("time (s)")
    ax.set_ylabel("force of the press (N)")
    ax.grid(alpha=0.3)
    ax.legend(loc="upper left")
    fig.savefig(out / "paste_press.png", dpi=100)
    plt.close(fig)


def slit(out, work):
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.8), constrained_layout=True)
    line = np.linspace(0, SLIT, 801)
    for name, (title, colour) in NAMES.items():
        _, data, centre = fields(str(work / f"show_{name}"))
        x = centre[:, 0]  # mm
        keep = np.abs(x - 1.0) < 0.016
        keep = keep if keep.any() else np.abs(x - 1.0) < 0.04
        y = centre[keep, 1]
        axes[0].plot(1e3 * exact(name, line), 1e3 * line, color=colour, lw=1.4)
        axes[0].plot(1e3 * need(data, "velocity_x", str(work))[keep], y, "o", ms=3.4, mfc="none", color=colour, label=title)
        by = np.argsort(y)
        axes[1].semilogx(need(data, "viscosity", str(work))[keep][by], y[by], "o-", ms=3, lw=1, color=colour, label=title)
        h, flow, _ = errors(str(work / name))
        h = h[: len(flow)] / SLIT
        axes[2].loglog(h, flow, "o-", color=colour, label=title)
    ref = np.array([h.min(), h.max()])
    axes[2].loglog(ref, 6.5e-4 * (ref / ref[0]) ** 2, "k--", lw=0.8, label="second order")
    for ax, label, title in zip(
        axes,
        ("velocity (mm/s)", "viscosity (Pa s)", "cell size / height"),
        ("cells on the exact profiles", "viscosity across the slit", "error over the cell size"),
    ):
        ax.set_xlabel(label)
        ax.set_title(title, loc="left", fontsize=11)
        ax.grid(True, which="major", lw=0.3, alpha=0.5)
    for ax in axes[:2]:
        ax.set_ylabel("y (mm)")
    axes[2].set_ylabel("L2 error of the velocity")
    axes[2].legend(fontsize=9)
    fig.savefig(out / "paste_slit.png", dpi=100)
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
