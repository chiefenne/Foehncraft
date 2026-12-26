"""The stress, the shrinkage and the bow of a moulded strip (step 41,
stage R2).

moulding_stress.png: the strip of the moulding cycle, its frozen-in
pressure and its stress along the strip at 20 °C, and the strip moulded
between a cold and a warm wall with its bow drawn 20 times too large.
moulding_stress_profiles.png: across the thickness half way along the
strip the frozen-in pressure, the temperature the layers set at and the
stress, and the line of the bowed strip against that of its layers.

    pip install matplotlib numpy
    python3 -m tools.plot.moulding_stress OUT_DIR STRIP WARPED [RELAXING]

STRIP, WARPED and RELAXING are result folders of structure.run on
moulded_strip.toml, moulded_strip_warped.toml and moulded_strip.toml with
a `relaxation_time` (python3 tools/check/moulding_stress.py makes all
three).
"""

import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.check.moulding_stress import (
    EXPANSION,
    HEIGHT,
    POISSON,
    ROOM,
    YOUNG,
    layers,
)

LARGER = 20.0


def panel(ax, x, y, values, label, cmap, shift=None, limits=None):
    xx, yy = np.meshgrid(x * 1e3, y * 1e3, indexing="ij")
    if shift is not None:
        xx, yy = xx + LARGER * shift[0] * 1e3, yy + LARGER * shift[1] * 1e3
    vmin, vmax = limits or (np.nanmin(values), np.nanmax(values))
    m = ax.pcolormesh(
        xx, yy, values, shading="gouraud", cmap=cmap, vmin=vmin, vmax=vmax
    )
    ax.set_ylabel("y in mm")
    ax.set_title(label, fontsize=10, loc="left")
    plt.colorbar(m, ax=ax, pad=0.01, fraction=0.05)
    return m


def fields(out, strip, warped):
    x, y, f = layers(strip)
    _, _, g = layers(warped)
    top = (
        max(np.nanmax(np.abs(f["stress_xx"])), np.nanmax(np.abs(g["stress_xx"]))) / 1e6
    )
    fig, ax = plt.subplots(3, 1, figsize=(10, 6.4), sharex=True)
    panel(
        ax[0],
        x,
        y,
        f["frozen_pressure"] / 1e5,
        "frozen-in pressure in bar: what the melt pressed with when the layer set",
        "viridis",
    )
    panel(
        ax[1],
        x,
        y,
        f["stress_xx"] / 1e6,
        "free strip at 20 °C: stress along the strip in MPa",
        "RdBu_r",
        limits=(-top, top),
    )
    panel(
        ax[2], x, y, g["stress_xx"] / 1e6,
        f"upper wall 30 K warmer: the same, the bow drawn {LARGER:.0f} times too large", "RdBu_r",
        shift=(g["ux"] * 0.0, g["uy"] - g["uy"][0, len(y) // 2]), limits=(-top, top),
    )  # fmt: skip
    ax[2].set_xlabel("x in mm (the gate is at the left)")
    ax[2].set_ylim(-4.2, 2.6)
    fig.tight_layout()
    path = os.path.join(out, "moulding_stress.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def profiles(out, strip, warped, relaxing):
    runs = [
        ("cycle with its mould", strip, "C0"),
        ("upper wall 30 K warmer", warped, "C3"),
    ]
    if relaxing:
        runs.insert(1, ("the same with a relaxation time", relaxing, "C2"))
    fig, ax = plt.subplots(1, 4, figsize=(13, 3.8))
    for name, folder, colour in runs:
        x, y, f = layers(folder)
        half = len(x) // 2
        style = {"color": colour, "marker": "o", "ms": 3}
        if folder != relaxing:
            ax[0].plot(f["frozen_pressure"][half] / 1e5, y * 1e3, **style)
            ax[1].plot(f["set_temperature"][half] - 273.15, y * 1e3, **style)
        ax[2].plot(f["stress_xx"][half] / 1e6, y * 1e3, label=name, **style)
    for a, label in zip(
        ax[:3],
        ("frozen-in pressure in bar", "set at, in °C", "stress along the strip in MPa"),
        strict=True,
    ):
        a.set_xlabel(label)
        a.set_ylabel("y in mm")
        a.grid(alpha=0.3)
    ax[2].axvline(0.0, color="0.5", lw=0.8)
    ax[2].legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, 1.3))
    x, y, f = layers(warped)
    centre = len(y) // 2
    line = f["uy"][:, centre]
    line = line - (line[0] + (line[-1] - line[0]) * x / x[-1])
    ax[3].plot(x * 1e3, line * 1e6, "C3o", ms=3, label="computed")
    # the line of a beam with the curvature of its layers at every x
    free = (1.0 - 2.0 * POISSON) * f["frozen_pressure"] / YOUNG + EXPANSION * (
        ROOM - f["set_temperature"]
    )
    area = getattr(np, "trapezoid", None) or np.trapz
    curve = -12.0 / HEIGHT**3 * area(free * (y - 0.5 * HEIGHT), y, axis=1)
    step = x[1] - x[0]
    slope = np.concatenate(([0.0], np.cumsum(0.5 * (curve[1:] + curve[:-1]) * step)))
    beam = np.concatenate(([0.0], np.cumsum(0.5 * (slope[1:] + slope[:-1]) * step)))
    beam = beam - beam[-1] * x / x[-1]
    ax[3].plot(
        x * 1e3, beam * 1e6, "k-", lw=1,
        label="a beam with the curvature\n12/h³ ∫ ε (y − h/2) dy of its layers",
    )  # fmt: skip
    ax[3].set_xlabel("x in mm")
    ax[3].set_ylabel("off the line through the ends, in µm")
    ax[3].grid(alpha=0.3)
    ax[3].legend(fontsize=7, loc="upper center")
    ax[3].set_ylim(top=60.0)
    ax[3].set_title("upper wall 30 K warmer: the bow", fontsize=9)
    fig.tight_layout()
    path = os.path.join(out, "moulding_stress_profiles.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def main():
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    out, strip, warped = sys.argv[1:4]
    relaxing = sys.argv[4] if len(sys.argv) > 4 else None
    os.makedirs(out, exist_ok=True)
    print(fields(out, strip, warped))
    print(profiles(out, strip, warped, relaxing))


if __name__ == "__main__":
    main()
