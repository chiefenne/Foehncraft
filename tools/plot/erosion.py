"""Cavitation erosion (step 36, stage CV6): the flow in the erosion rig and
where the vapour collapses.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.erosion fields OUT.png RUN "TITLE" [FILE.vtkhdf]
    python3 -m tools.plot.erosion damage OUT.png RUN
    python3 -m tools.plot.erosion wall OUT.png LABEL=RUN...

`fields`: the speed of the liquid, the pressure and the vapour fraction in
the gap at one time (default: the end of the run).
`damage`: the collapse energy per volume in the gap, and the plate seen
from above, coloured by the energy per area it received.
`wall`: the energy along the radius of the plate and of the upper wall
against the eroded places of the experiment (the chart of
examples/studies/radial_nozzle/compare.py).
"""

import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402
from matplotlib.colors import LogNorm  # noqa: E402

from tools.plot.colormaps import RAINBOW  # noqa: E402
from tools.plot.nozzle import quads  # noqa: E402
from tools.plot.two_fluid import study  # noqa: E402

RADII = (0.0, 40.0)  # mm shown
HEIGHT = 6.0  # mm above the plate shown


def gap(path, names):
    """The cells near the plate as quadrilaterals (radius, height in mm)."""
    cells, values = quads(path, names)
    cells = cells[:, :, ::-1] * 1e3
    cells[:, :, 1] = np.abs(cells[:, :, 1])
    keep = (cells[:, :, 0].min(axis=1) < RADII[1]) & (cells[:, :, 1].min(axis=1) < HEIGHT)
    return cells[keep], [v[keep] for v in values]


def panel(fig, ax, cells, f, label, norm=None, limits=(None, None)):
    m = PolyCollection(cells, array=f, cmap=RAINBOW, edgecolors="face", linewidths=0.2, norm=norm)
    if norm is None:
        m.set_clim(*limits)
    ax.add_collection(m)
    ax.set_facecolor("#555555")
    ax.set_xlim(*RADII)
    ax.set_ylim(0.0, HEIGHT)
    ax.set_aspect("equal")
    ax.set_ylabel("height (mm)")
    fig.colorbar(m, ax=ax, pad=0.01, label=label)


def fields(out, run, title, name="fields.vtkhdf"):
    cells, (u, v, w, p, a) = gap(
        os.path.join(run, name), ["velocity_x", "velocity_y", "velocity_z", "pressure", "vapour_fraction"]
    )
    fig, axes = plt.subplots(3, 1, figsize=(11.0, 7.2), sharex=True, constrained_layout=True)
    panel(fig, axes[0], cells, np.sqrt(u**2 + v**2 + w**2), "liquid speed (m/s)", limits=(0.0, None))
    panel(fig, axes[1], cells, p / 1e5, "pressure (bar)", limits=(0.0, np.percentile(p, 99.5) / 1e5))
    panel(fig, axes[2], cells, a, "vapour fraction", limits=(0.0, 1.0))
    axes[-1].set_xlabel("radius (mm)")
    axes[0].set_title(title, fontsize=11)
    fig.savefig(out, dpi=110)
    plt.close(fig)
    print(f"wrote {out}")


def damage(out, run):
    rc = study("radial_compare", "studies/radial_nozzle", "compare.py")
    cells, (e,) = gap(os.path.join(run, "fields.vtkhdf"), ["collapse_energy"])
    fig = plt.figure(figsize=(11.0, 8.2), constrained_layout=True)
    top, below = fig.add_gridspec(2, 1, height_ratios=[1.0, 2.7])
    ax = fig.add_subplot(top)
    high = float(np.nanmax(e))
    panel(fig, ax, cells, np.maximum(e, 1e-4 * high), "collapse energy (J/m³)", norm=LogNorm(1e-4 * high, high))
    ax.set_xlabel("radius (mm)")
    ax.set_title("Where the vapour in the gap collapses", fontsize=11)
    ax = fig.add_subplot(below)
    rows = rc.wall(run, "plate")
    r, f = np.array([q[0] for q in rows]), np.array(rc.smooth(rows, 1, 0.25))
    n = 700
    s = np.linspace(-RADII[1], RADII[1], n)
    x, y = np.meshgrid(1.5 * s, s)
    d = np.hypot(x, y)
    seen = np.where(d < 1.5 * RADII[1], np.interp(d, r, f), np.nan)
    im = ax.imshow(seen, extent=(x.min(), x.max(), y.min(), y.max()), origin="lower", cmap=RAINBOW, aspect="equal")
    turn = np.linspace(0.0, 2.0 * np.pi, 400)
    for i, b in enumerate(rc.PLATE[:2]):
        ax.plot(b * np.cos(turn), b * np.sin(turn), "--", color="white", lw=1.6,
                label=f"eroded in the experiment, {rc.PLATE[0]:.0f} to {rc.PLATE[1]:.0f} mm" if i == 0 else None)
    ax.set_xlim(x.min(), x.max())
    ax.set_ylim(y.min(), y.max())
    ax.set_xlabel("mm")
    ax.set_ylabel("mm")
    ax.set_title("The plate from above: collapse energy it received", fontsize=11)
    ax.legend(loc="upper right", fontsize=9, facecolor="#444444", labelcolor="white")
    fig.colorbar(im, ax=ax, pad=0.01, label="energy per area (J/m²)")
    fig.savefig(out, dpi=110)
    plt.close(fig)
    print(f"wrote {out}")


def main():
    a = sys.argv[1:]
    if len(a) in (4, 5) and a[0] == "fields":
        fields(*a[1:])
    elif len(a) == 3 and a[0] == "damage":
        damage(a[1], a[2])
    elif len(a) >= 3 and a[0] == "wall":
        study("radial_compare", "studies/radial_nozzle", "compare.py").chart(a[1], [x.split("=", 1) for x in a[2:]])
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
