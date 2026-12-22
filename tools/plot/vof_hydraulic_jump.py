"""A hydraulic jump (volume of fluid with the k-omega SST model).

vof_hydraulic_jump.png: the speed of the water and the turbulent kinetic
energy at the end, and the mean depth of the water along the channel against
the depth of the momentum balance (Belanger 1828).

    pip install matplotlib h5py numpy
    target/release/foehn flow examples/cases/flow/vof_hydraulic_jump.toml --out output/vof_hydraulic_jump
    python3 -m tools.plot.vof_hydraulic_jump OUT_DIR output/vof_hydraulic_jump
"""

import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.colormaps import RAINBOW
from tools.plot.vof_wave_maker import quads, surface

GATE, SPEED = 0.05, 2.8
WEIR, WEIR_END, WEIR_TOP = 2.5, 2.54, 0.08
MEAN_FROM = 4.0  # s


def belanger(y1):
    """The depth behind a jump of the sheet y1 with the speed of the gate."""
    froude = SPEED / np.sqrt(9.81 * y1)
    return 0.5 * y1 * (np.sqrt(1.0 + 8.0 * froude**2) - 1.0), froude


def water(axis, poly, alpha, value, top, label, fig):
    norm = plt.Normalize(0.0, top)
    cmap = plt.get_cmap(RAINBOW)
    a = alpha[:, None]
    mixed = a * cmap(norm(value))[:, :3] + (1.0 - a) * 0.96
    axis.add_collection(PolyCollection(poly, facecolors=mixed, edgecolors="face", linewidths=0.2))
    axis.fill([WEIR, WEIR_END, WEIR_END, WEIR], [0.0, 0.0, WEIR_TOP, WEIR_TOP], color="0.35")
    axis.fill([-0.04, 0.0, 0.0, -0.04], [GATE, GATE, 0.5, 0.5], color="0.35")
    axis.set_xlim(-0.04, 3.0)
    axis.set_ylim(0.0, 0.42)
    axis.set_ylabel("y (m)")
    fig.colorbar(plt.cm.ScalarMappable(norm, cmap), ax=axis, label=label, extend="max", pad=0.01)


def main():
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    out, run = sys.argv[1:]
    os.makedirs(out, exist_ok=True)
    depths = []
    for name in sorted(f for f in os.listdir(run) if f.startswith("fields_") and f.endswith(".vtkhdf")):
        poly, data, time = quads(os.path.join(run, name))
        if time >= MEAN_FROM:
            x, h = surface(poly, data["volume_fraction"])
            depths.append(h)
    if not depths:
        raise SystemExit(f"{run} has no fields after {MEAN_FROM} s")
    if "k" not in data:
        raise SystemExit(f"{run} has no cell field `k`; it has {', '.join(sorted(data))}")
    h = np.mean(depths, axis=0)
    toe = int(np.argmax(h > 1.5 * GATE))
    behind = h[(x > WEIR - 0.5) & (x < WEIR - 0.2)].mean()
    exact, froude = belanger(GATE)
    print(f"{len(depths)} times after {MEAN_FROM} s; toe of the jump at x = {x[toe]:.2f} m, Froude number {froude:.2f}")
    print(f"depth {behind:.4f} m behind the jump; Belanger {exact:.4f} m ({100 * (behind / exact - 1):+.1f} %)")

    fig, axes = plt.subplots(3, 1, figsize=(13.0, 9.5), constrained_layout=True)
    alpha = data["volume_fraction"]
    water(axes[0], poly, alpha, np.linalg.norm(data["velocity"], axis=1), 3.0, "speed (m/s)", fig)
    axes[0].set_title(f"Speed of the water at t = {time:.1f} s")
    water(axes[1], poly, alpha, data["k"], 0.4, "k (m²/s²)", fig)
    axes[1].set_title("Turbulent kinetic energy")
    # (the surface over the weir: its top plus the water on it)
    foot = np.where((x > WEIR) & (x < WEIR_END), WEIR_TOP, 0.0)
    depths = [d + foot for d in depths]
    h = h + foot
    axes[2].fill_between(x, np.min(depths, axis=0), np.max(depths, axis=0), color="tab:blue", alpha=0.25, label="range")
    axes[2].plot(x, h, color="tab:blue", lw=2.0, label=f"mean over {MEAN_FROM:g} to {time:g} s")
    axes[2].plot([x[toe], WEIR], [exact, exact], "k--", label=f"Bélanger, {exact:.3f} m")
    axes[2].set_xlim(-0.04, 3.0)
    axes[2].set_ylim(0.0, 0.42)
    axes[2].set_xlabel("x (m)")
    axes[2].set_ylabel("height of the surface (m)")
    axes[2].grid(alpha=0.3)
    axes[2].legend(loc="upper left")
    fig.savefig(os.path.join(out, "vof_hydraulic_jump.png"), dpi=100)
    plt.close(fig)


if __name__ == "__main__":
    main()
