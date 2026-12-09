"""A shock in air hits a cylinder of hydrogen (step 33, stage AS7, gallery).

hydrogen_bubble_shock.png: the cylinder at three times, drawn whole with
the computed half mirrored at its axis: above the axis the share of the
volume that is hydrogen (its mole fraction), below it the pressure.

hydrogen_bubble_schlieren.png: at the end of the run, above the axis the
density (the hydrogen 14 times lighter than the air, the air compressed
by the shocks), below it a numerical schlieren picture, |∇ρ| on a
logarithmic grey scale: the interface and every wave.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.hydrogen_bubble OUT_DIR RUN

with the output directory of

    target/release/foehn flow examples/cases/flow/hydrogen_bubble_shock.toml --out output/h2_bubble

The run writes its fields at 0.1 and 0.2 ms (`fields_times`) and at its
end, 0.3 ms.
"""

import glob
import os
import sys

import matplotlib
import tomllib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.colormaps import RAINBOW, SECOND
from tools.plot.turbulence_fields import read

#: molar masses (kg/mol) of the species of the case, the closure N2 last
MOLAR = {"H2": 2.01588e-3, "O2": 31.9988e-3, "N2": 28.0134e-3}


def snapshots(run):
    """(time in s, path) of the fields of a run: the times of its
    `fields_times`, then its end."""
    with open(os.path.join(run, "case.resolved.toml"), "rb") as f:
        case = tomllib.load(f)
    dt = case["time"]["time_step"]
    end = case["time"]["end_time"]
    out = []
    for path in sorted(glob.glob(os.path.join(run, "fields_0*.vtkhdf"))):
        step = int(os.path.basename(path)[len("fields_") : -len(".vtkhdf")])
        out.append((step * dt, path))
    out.append((end, os.path.join(run, "fields.vtkhdf")))
    return out


def fields(path, names):
    quads, _, d = read(path)
    for n in names:
        if n not in d:
            sys.exit(f"{path} has no field `{n}`; it has: {', '.join(sorted(d))}")
    return quads, d


def hydrogen_share(d):
    """The mole fraction of hydrogen: its share of the volume."""
    y_h2 = np.clip(d["Y_H2"], 0.0, 1.0)
    y_o2 = np.clip(d["Y_O2"], 0.0, 1.0)
    y_n2 = np.clip(1.0 - y_h2 - y_o2, 0.0, 1.0)
    n = y_h2 / MOLAR["H2"], y_o2 / MOLAR["O2"], y_n2 / MOLAR["N2"]
    return n[0] / (n[0] + n[1] + n[2])


def grid(quads, values):
    """The cell values of a uniform mesh of rectangles as a 2-D array
    [row (y), column (x)] and the cell sizes."""
    c = quads.mean(axis=1)
    xs = np.unique(np.round(c[:, 0], 12))
    ys = np.unique(np.round(c[:, 1], 12))
    order = np.lexsort((c[:, 0], c[:, 1]))
    out = [v[order].reshape(len(ys), len(xs)) for v in values]
    return out, xs[1] - xs[0], ys[1] - ys[0]


def density_gradient(quads, d):
    """|∇ρ| per cell, from central differences on the uniform mesh
    (one-sided at the edges)."""
    (rho,), dx, dy = grid(quads, [d["density"]])
    drdy, drdx = np.gradient(rho, dy, dx)
    c = quads.mean(axis=1)
    order = np.lexsort((c[:, 0], c[:, 1]))
    back = np.empty_like(order)
    back[order] = np.arange(len(order))
    return np.hypot(drdx, drdy).ravel()[back]


def panel(ax, quads, upper, lower, upper_style, lower_style):
    """The computed half above the axis with one field, its mirror image
    below with another; lengths in mm."""
    q = quads * 1000.0
    m = q * np.array([1.0, -1.0])
    out = []
    for poly, v, style in ((q, upper, upper_style), (m, lower, lower_style)):
        pc = PolyCollection(poly, array=v, edgecolors="face", linewidths=0.15, **style)
        ax.add_collection(pc)
        out.append(pc)
    ax.set_xlim(q[:, :, 0].min(), q[:, :, 0].max())
    h = q[:, :, 1].max()
    ax.set_ylim(-h, h)
    ax.set_aspect("equal")
    ax.axhline(0.0, color="white", linewidth=0.6)
    return out


def shock_picture(out, run):
    snaps = snapshots(run)
    fig, axes = plt.subplots(
        len(snaps),
        1,
        figsize=(9.0, 3.0 * len(snaps) + 0.8),
        sharex=True,
        constrained_layout=True,
    )
    p_max = 0.0
    data = []
    for t, path in snaps:
        quads, d = fields(path, ["Y_H2", "Y_O2", "pressure"])
        data.append((t, quads, hydrogen_share(d), d["pressure"] / 1000.0))
        p_max = max(p_max, float(d["pressure"].max()) / 1000.0)
    for ax, (t, quads, share, p) in zip(axes, data):
        top, bottom = panel(
            ax,
            quads,
            share,
            p,
            {"cmap": RAINBOW, "norm": matplotlib.colors.Normalize(0.0, 1.0)},
            {
                "cmap": SECOND,
                "norm": matplotlib.colors.Normalize(
                    100.0, np.ceil(p_max / 10.0) * 10.0
                ),
            },
        )
        ax.set_ylabel("y (mm)")
        ax.text(
            0.995,
            0.96,
            f"t = {1000.0 * t:.1f} ms",
            transform=ax.transAxes,
            ha="right",
            va="top",
            color="white",
            fontsize=10,
        )
    axes[-1].set_xlabel("x (mm)")
    fig.colorbar(
        top,
        ax=axes,
        label="hydrogen, share of the volume (above the axis)",
        pad=0.01,
        shrink=0.9,
    )
    fig.colorbar(
        bottom, ax=axes, label="pressure (kPa, below the axis)", pad=0.01, shrink=0.9
    )
    fig.suptitle(
        "A shock of Mach 1.22 in air hits a cylinder of hydrogen: all-speed form, species mixture, hybrid shock flux",
        fontsize=11,
    )
    path = os.path.join(out, "hydrogen_bubble_shock.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def schlieren_picture(out, run):
    _, path = snapshots(run)[-1]
    quads, d = fields(path, ["density"])
    g = np.log10(np.maximum(density_gradient(quads, d), 1e-3))
    fig, ax = plt.subplots(1, 1, figsize=(9.0, 3.7), constrained_layout=True)
    top, bottom = panel(
        ax,
        quads,
        d["density"],
        g,
        {"cmap": RAINBOW},
        {
            "cmap": "Greys",
            "norm": matplotlib.colors.Normalize(
                np.percentile(g, 40.0), np.percentile(g, 99.7)
            ),
        },
    )
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    fig.colorbar(top, ax=ax, label="density (kg/m³, above the axis)", pad=0.01)
    fig.colorbar(bottom, ax=ax, label="log₁₀ |∇ρ| (kg/m⁴, below)", pad=0.01)
    ax.set_title(
        "0.3 ms: the density, and a numerical schlieren picture of the interface and the waves",
        fontsize=10,
    )
    path = os.path.join(out, "hydrogen_bubble_schlieren.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    out, run = sys.argv[1:]
    os.makedirs(out, exist_ok=True)
    for p in (shock_picture(out, run), schlieren_picture(out, run)):
        print(p)


if __name__ == "__main__":
    main()
