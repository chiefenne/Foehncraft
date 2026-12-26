"""Sugar in a fluid bed dryer-cooler and the fluidisation curve of a bed of
glass beads (sugar drying variant B, `[spray.dense]`; gallery and recipe
`sugar-fluid-bed`).

sugar_fluid_bed.png: solids share, gas temperature and the crystals
coloured by their moisture at the end of the run.
sugar_fluid_bed_profile.png: moisture and temperature of the crystals and
the air above the bed along the bed, over the last frames.
fluidisation_curve.png (with a third argument): the pressure drop of a bed
of glass beads against the gas velocity, with Ergun and the weight of the
bed, and the solids share at three velocities.

    pip install matplotlib h5py numpy
    target/release/foehn flow examples/cases/flow/spray_sugar_fluid_bed.toml --out output/sugar_fluid_bed
    python3 -m tools.plot.sugar_fluid_bed OUT_DIR output/sugar_fluid_bed [CURVE_DIR]

CURVE_DIR holds one run of `spray_fluidisation.toml` per velocity in the
folders u0.05, u0.10 ... (tools/check/sugar_fluid_bed.py makes them).
"""
import csv
import glob
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.colormaps import RAINBOW
from tools.plot.spray_evaporation import field
from tools.plot.sugar_flash_dryer import parcel_fields
from tools.plot.turbulence_fields import read

DARK = "#20242c"
NAMES = ["moisture", "temperature", "solid_mass", "droplets"]


def fields(ax, quads, values, label, title, **colours):
    pc = PolyCollection(quads, array=values, edgecolors="face", linewidths=0.1, **colours)
    ax.add_collection(pc)
    ax.figure.colorbar(pc, ax=ax, label=label, pad=0.01)
    ax.set_title(title, fontsize=10, loc="left")
    ax.set_xlim(quads[..., 0].min(), quads[..., 0].max())
    ax.set_ylim(quads[..., 1].min(), quads[..., 1].max())
    ax.set_aspect("equal")
    ax.set_ylabel("height (m)")
    return pc


def at_nodes(quads, values):
    """Cell values averaged to the corners of the cells, for a smooth picture."""
    points, node = np.unique(quads.reshape(-1, 2).round(7), axis=0, return_inverse=True)
    node = node.reshape(-1, 4)
    total, count = np.zeros(len(points)), np.zeros(len(points))
    np.add.at(total, node, values[:, None])
    np.add.at(count, node, 1.0)
    return points, node, total / count


def smooth(ax, quads, values, label, title, clim):
    points, node, v = at_nodes(quads, values)
    triangles = np.concatenate([node[:, [0, 1, 2]], node[:, [0, 2, 3]]])
    mesh = ax.tripcolor(points[:, 0], points[:, 1], triangles, v, shading="gouraud", cmap=RAINBOW,
                        vmin=clim[0], vmax=clim[1])
    ax.figure.colorbar(mesh, ax=ax, label=label, pad=0.01)
    ax.set_title(title, fontsize=10, loc="left")
    ax.set_xlim(quads[..., 0].min(), quads[..., 0].max())
    ax.set_ylim(quads[..., 1].min(), quads[..., 1].max())
    ax.set_aspect("equal")
    ax.set_ylabel("height (m)")


def overview(out, run):
    quads, _, d = read(os.path.join(run, "fields.vtkhdf"))
    q = np.array(quads, dtype=float)
    x, p, _ = parcel_fields(sorted(glob.glob(os.path.join(run, "spray", "parcels_*.vtkhdf")))[-1], NAMES)
    fig, axes = plt.subplots(3, 1, figsize=(10.5, 11.5), constrained_layout=True)
    smooth(axes[0], q, field(d, "solid_volume_fraction"), "solids share",
           "solids share of the bed (cell values averaged to the nodes)", (0.0, 0.65))
    fields(axes[1], q, field(d, "temperature") - 273.15, "gas temperature (°C)", "gas temperature",
           cmap=RAINBOW)
    axes[2].add_collection(PolyCollection(q, facecolors=DARK, edgecolors="none"))
    order = np.argsort(p["moisture"])
    s = axes[2].scatter(x[order, 0], x[order, 1], c=100.0 * p["moisture"][order], s=5.0, cmap="turbo",
                        vmin=0.0, vmax=0.3, edgecolors="none")
    fig.colorbar(s, ax=axes[2], label="crystal moisture (%, wet basis)", pad=0.01)
    axes[2].set_title("crystals by their moisture", fontsize=10, loc="left")
    axes[2].set_xlim(q[..., 0].min(), q[..., 0].max())
    axes[2].set_ylim(q[..., 1].min(), q[..., 1].max())
    axes[2].set_aspect("equal")
    axes[2].set_ylabel("height (m)")
    axes[2].set_xlabel("length (m)   hot air enters below the first half, cold air below the second")
    fig.savefig(os.path.join(out, "sugar_fluid_bed.png"), dpi=125)
    plt.close(fig)


def profile(out, run, frames=4):
    files = sorted(glob.glob(os.path.join(run, "spray", "parcels_*.vtkhdf")))[-frames:]
    parts = [parcel_fields(f, NAMES)[:2] for f in files]
    x = np.concatenate([a[:, 0] for a, _ in parts])
    p = {n: np.concatenate([b[n] for _, b in parts]) for n in NAMES}
    m = p["solid_mass"] * p["droplets"]
    edge = np.linspace(0.0, 0.8, 17)
    k = np.digitize(x, edge) - 1
    mid = 0.5 * (edge[1:] + edge[:-1])

    def mean(v):
        return np.array([np.average(v[k == i], weights=m[k == i]) if np.any(k == i) else np.nan for i in range(len(mid))])

    fig, ax = plt.subplots(figsize=(8.5, 4.2), constrained_layout=True)
    a = ax.plot(mid, 100.0 * mean(p["moisture"]), "o-", color="#1f6fb4", label="crystal moisture")
    ax.set_ylabel("moisture (%, wet basis)")
    ax.set_ylim(bottom=0.0)
    ax.set_xlabel("length (m)")
    right = ax.twinx()
    b = right.plot(mid, mean(p["temperature"]) - 273.15, "s-", color="#d1495b", label="crystal temperature")
    right.set_ylabel("temperature (°C)")
    # (a span that does not make a slope of a difference of one kelvin)
    right.set_ylim(40.0, 70.0)
    ax.axvline(0.4, color="0.6", lw=1.0, ls="--")
    ax.legend(handles=a + b, loc="upper right", frameon=False)
    fig.savefig(os.path.join(out, "sugar_fluid_bed_profile.png"), dpi=125)
    plt.close(fig)


# the bed of spray_fluidisation.toml
D, RHO_P, RHO, MU, AREA, SOLIDS = 5e-4, 2500.0, 1.2004, 1.8e-5, 5e-4, 4.125e-5


def ergun(phi, u):
    e = 1.0 - phi
    return 150.0 * phi**2 / e**3 * MU * u / D**2 + 1.75 * phi / e**3 * RHO * u**2 / D


def drop(run, share=0.5):
    """Mean pressure drop of the bed over the last part of the run (Pa)."""
    with open(os.path.join(run, "spray.csv"), encoding="utf-8") as f:
        r = list(csv.DictReader(line for line in f if not line.startswith("#")))
    f = np.array([-float(x["gas_force_y"]) for x in r])
    return f[int((1.0 - share) * len(f)):].mean() / AREA


def curve(out, folder):
    runs = {float(os.path.basename(p)[1:]): p for p in glob.glob(os.path.join(folder, "u[0-9]*")) if os.path.isdir(p)}
    u = np.array(sorted(runs))
    fig, axes = plt.subplots(1, 4, figsize=(12.0, 4.6), constrained_layout=True, width_ratios=[3.0, 1, 1, 1])
    v = np.linspace(0.0, u.max() * 1.05, 200)
    phi, weight = 0.626, SOLIDS * (RHO_P - RHO) * 9.81 / AREA
    line = ergun(phi, v) * SOLIDS / AREA / phi
    axes[0].plot(v, np.where(line < 1.15 * weight, line, np.nan), "-", color="0.45", label="Ergun, share 0.626")
    axes[0].axhline(weight, color="0.45", ls="--", label="weight of the bed")
    axes[0].plot(u, [drop(runs[x]) for x in u], "o", color="#d1495b", ms=8, label="computed")
    axes[0].set_xlabel("superficial gas velocity (m/s)")
    axes[0].set_ylabel("pressure drop of the bed (Pa)")
    axes[0].set_ylim(0.0, 1.25 * weight)
    axes[0].legend(frameon=False, loc="lower right")
    for ax, x in zip(axes[1:], [u[1], u[-2], u[-1]]):
        quads, _, d = read(os.path.join(runs[x], "fields.vtkhdf"))
        q = np.array(quads, dtype=float)
        pc = PolyCollection(q, array=field(d, "solid_volume_fraction"), cmap=RAINBOW, clim=(0.0, 0.65),
                            edgecolors="face", linewidths=0.1)
        ax.add_collection(pc)
        ax.set_xlim(0.0, 0.05)
        ax.set_ylim(0.0, 0.3)
        ax.set_aspect("equal")
        ax.set_title(f"{x:g} m/s", fontsize=10)
        ax.set_xticks([0.0, 0.05])
    fig.colorbar(pc, ax=axes[1:], label="solids share", shrink=0.8)
    fig.savefig(os.path.join(out, "fluidisation_curve.png"), dpi=125)
    plt.close(fig)


def main():
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    out, run = sys.argv[1:3]
    os.makedirs(out, exist_ok=True)
    overview(out, run)
    profile(out, run)
    if len(sys.argv) > 3:
        curve(out, sys.argv[3])


if __name__ == "__main__":
    main()
