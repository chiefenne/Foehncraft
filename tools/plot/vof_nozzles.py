"""Pictures of nozzles inside the mesh of a volume of fluid (step 42, PO5).

    python3 -m tools.plot.vof_nozzles sheet OUT.png RUN     a falling sheet: speed, pressure, and both against theory
    python3 -m tools.plot.vof_nozzles layer OUT.png RUN     the layer that a moving slot lays, at four times

RUN is the output folder of examples/cases/flow/vof_thick_sheet.toml or
vof_moving_slot.toml. Needs `pip install h5py numpy matplotlib`.
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.check import vof_nozzles as check
from tools.plot.colormaps import RAINBOW

DPI = 110


def shown(ax, xs, ys, a, field, low, high):
    """`field` where there is liquid, and the edge of the liquid."""
    im = ax.pcolormesh(1e3 * xs, 1e3 * ys, np.ma.masked_where(a < 0.5, field), cmap=RAINBOW, vmin=low, vmax=high, shading="nearest")
    ax.contour(1e3 * xs, 1e3 * ys, a, [0.5], colors="k", linewidths=0.8)
    ax.set_aspect("equal")
    return im


def tube(ax, x, y, width, cell):
    """The walls of a tube that ends at (x, y), in mm."""
    for side in (-1, 1):
        inner = x + side * width / 2
        ax.add_patch(plt.Rectangle((min(inner, inner + side * cell), y), cell, 6 * cell, color="#6b7480", lw=0))


def sheet(out, run):
    t, xs, ys, a, v = check.fields(run)
    (p,) = check.fields(run, -1, ("pressure",))[4:]
    p = p - 101325.0
    down, width = -ys, a.sum(1) * (xs[1] - xs[0])
    speed = -(a * v).sum(1) / np.maximum(a.sum(1), 1e-9)
    rows = [j for j in np.argsort(down) if check.SLOT < down[j] < 0.98 * check.FALL]
    z = np.linspace(down[rows[0]], check.FALL, 80)
    exact = check.falling_sheet(speed[rows[0]], check.FALL - z[0], z - z[0])
    slope = np.gradient(exact, z)

    fig, ax = plt.subplots(1, 4, figsize=(13.5, 5.4), dpi=DPI, width_ratios=(1, 1, 1.15, 1.15), layout="constrained")
    cell = 1e3 * (xs[1] - xs[0])
    for i, (field, label, low, high) in enumerate(((-v, "speed downwards (m/s)", 0, 0.75), (p, "pressure above that of the air (Pa)", -160, 0))):
        im = shown(ax[i], xs, ys, a, field, low, high)
        tube(ax[i], 0, 0, 1e3 * check.SLOT, 1.5 * cell)
        ax[i].set(xlim=(-14, 14), ylim=(-50, 12), xlabel="mm", ylabel="height (mm)" if i == 0 else "")
        fig.colorbar(im, ax=ax[i], label=label, shrink=0.9)
    middle = np.argsort(abs(xs))[:2]
    ax[2].plot(1e3 * down[rows], speed[rows], "o", ms=4, mfc="none", color="#1f6fd0", label="computed")
    ax[2].plot(1e3 * z, exact, "k-", lw=1.3, label="slender sheet, exact")
    ax[2].plot(1e3 * z, np.sqrt(speed[rows[0]] ** 2 + 2 * check.GRAVITY * (z - z[0])), "k:", lw=1, label="free fall")
    ax[2].set(xlabel="below the slot (mm)", ylabel="speed (m/s)", ylim=(0.3, 0.9))
    ax[3].plot(1e3 * down[rows], p[rows][:, middle].mean(1), "o", ms=4, mfc="none", color="#d1351f", label="computed, in the middle")
    ax[3].plot(1e3 * z, -2 * check.VISCOUS * slope, "k-", lw=1.3, label="slender sheet, exact")
    ax[3].set(xlabel="below the slot (mm)", ylabel="pressure above that of the air (Pa)", ylim=(-150, 10))
    for x in ax[2:]:
        x.grid(alpha=0.3)
        x.legend(frameon=False, fontsize=9)
    fig.savefig(out)
    print(f"{out}: {t:.2f} s, sheet {1e3 * width[rows[0]]:.1f} to {1e3 * width[rows[-1]]:.1f} mm wide")


def layer(out, run):
    last = check.times(run) - 1
    chosen = [round(last * s) for s in (0.25, 0.45, 0.75, 1)]
    fig, ax = plt.subplots(len(chosen), 1, figsize=(12, 7.6), dpi=DPI, sharex=True, layout="constrained")
    for x, k in zip(ax, chosen, strict=True):
        t, xs, ys, a, u, v = check.fields(run, k, ("velocity_x", "velocity_y"))
        im = shown(x, xs, ys, a, np.hypot(u, v), 0, 0.15)
        tube(x, 1e3 * 0.1 * t, 10, 6, 1.5)
        x.axhline(1e3 * check.LAYER, color="k", ls="--", lw=0.9)
        x.axhspan(-2, 0, color="#aab2bb")
        x.set(ylim=(-2, 22), xlim=(0, 140), ylabel="mm", title=f"t = {t:.1f} s")
    ax[-1].set_xlabel("mm")
    fig.colorbar(im, ax=ax, label="speed (m/s)", shrink=0.7)
    fig.savefig(out)
    print(out)


if __name__ == "__main__":
    if len(sys.argv) != 4 or sys.argv[1] not in ("sheet", "layer"):
        raise SystemExit(__doc__)
    {"sheet": sheet, "layer": layer}[sys.argv[1]](sys.argv[2], Path(sys.argv[3]))
