"""Melting and solidification, stage M4: melt pools below a laser beam.

melt_pool.png: a laser track on nickel alloy 625 from above and in its middle
plane, the size of three pools against the measurement, and the flow that a
surface tension drives against its exact profile.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.melt_pool OUT.png WORK

WORK is target/melt-pool-check of `python3 tools/check/melt_pool.py`.
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.check.melt_pool import SOLIDUS, TRACKS, cells, layer, pool


def block(folder, field):
    """The axes (µm) and the values of a field on the block of cells."""
    c, v = cells(folder, field)
    axes = [np.unique(np.round(c[:, i], 9)) for i in range(3)]
    out = np.empty([len(a) for a in axes])
    out[tuple(np.searchsorted(a, np.round(c[:, i], 9)) for i, a in enumerate(axes))] = v
    return [1e6 * a for a in axes], out


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    out, work = sys.argv[1], Path(sys.argv[2])
    track = work / "track_B"
    (x, y, z), t = block(track, "temperature")
    u, v, w = (block(track, f"velocity_{a}")[1] for a in "xyz")
    fig = plt.figure(figsize=(14.0, 9.6), constrained_layout=True)
    top, bottom = fig.subfigures(2, 1, height_ratios=(1.25, 1.0))
    above, middle = top.subplots(2, 1, sharex=True, height_ratios=(1.7, 1.0))
    levels = np.linspace(300.0, t.max(), 40)

    def draw(ax, s, a, name):
        pc = ax.contourf(x, s, a.T, levels=levels, cmap="inferno")
        ax.contour(x, s, a.T, levels=[SOLIDUS], colors="white", linewidths=1.6)
        ax.set_aspect("equal")
        ax.set_title(name, loc="left")
        return pc

    both = np.append(-y[::-1], y)
    pc = draw(above, both, np.concatenate([t[:, ::-1, -1], t[:, :, -1]], axis=1),
              "Temperature of the surface, the beam runs to the right (white: the pool)")
    side = np.concatenate([-v[:, ::-1, -1], v[:, :, -1]], axis=1)
    along = np.concatenate([u[:, ::-1, -1], u[:, :, -1]], axis=1)
    on = np.concatenate([t[:, ::-1, -1], t[:, :, -1]], axis=1) > SOLIDUS
    gx, gy = np.meshgrid(x, both, indexing="ij")
    pick = np.zeros_like(on)
    pick[::3, ::2] = True
    pick &= on
    above.quiver(gx[pick], gy[pick], along[pick], side[pick], color="cyan", width=0.0012, scale=40)
    above.set_ylabel("µm")
    draw(middle, z, t[:, 0, :], "The middle plane")
    gx, gz = np.meshgrid(x, z, indexing="ij")
    pick = np.zeros_like(gx, dtype=bool)
    pick[::3, ::2] = True
    pick &= t[:, 0, :] > SOLIDUS
    middle.quiver(gx[pick], gz[pick], u[:, 0][pick], w[:, 0][pick], color="cyan", width=0.0012, scale=40)
    middle.set_ylim(-120, 0)
    middle.set_xlabel("µm")
    middle.set_ylabel("µm")
    above.set_ylim(-120, 120)
    above.set_xlim(300, 1050)
    top.colorbar(pc, ax=[above, middle], label="K", pad=0.01, ticks=np.arange(500, t.max(), 500))

    left, right = bottom.subplots(1, 2, width_ratios=(1.5, 1.0))
    found = {n: pool(work / f"track_{n}") for n in TRACKS}
    words = ("length", "width", "depth")
    for k, word in enumerate(words):
        at = np.arange(len(TRACKS)) + 4.0 * k
        left.bar(at - 0.2, [TRACKS[n][2][k] for n in TRACKS], 0.38, color="0.55",
                 label="measured (NIST)" if k == 0 else None)
        left.bar(at + 0.2, [found[n][k] for n in TRACKS], 0.38, color="tab:orange", label="computed" if k == 0 else None)
    left.set_xticks([i + 4.0 * k for k in range(3) for i in range(3)],
                    [f"{n}\n{word}" if n == "B" else n for word in words for n in TRACKS])
    left.set_ylabel("µm")
    left.set_title("Three tracks: size of the pool", loc="left")
    h, speed, _ = layer(work / "layer")
    line = np.linspace(0, 1, 100)
    right.plot(5 * (3 * line**2 - 2 * line), line, color="black", lw=1.4, label="exact")
    right.plot(1e3 * speed, 1e3 * h, "o", color="tab:orange", label="computed")
    right.set_xlabel("speed (mm/s)")
    right.set_ylabel("height (mm)")
    right.set_title("A layer that its surface tension drives", loc="left")
    right.grid(alpha=0.3)
    for ax in (left, right):
        ax.legend()
    fig.savefig(out, dpi=100)


if __name__ == "__main__":
    main()
