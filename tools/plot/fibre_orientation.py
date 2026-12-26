"""The orientation of short fibres (step 41, stage P6).

fibre_orientation.png: a flow that spreads behind a narrow gate, coloured
by the share of the fibres across the flow, with the main direction of the
fibres as short lines; below a mould that fills, coloured by the share
along the flow.
fibre_orientation_shear.png: fibres in a uniform shear flow, the field of
the share along the flow and its course along three streamlines against
the law of Folgar and Tucker.

    pip install matplotlib numpy h5py
    python3 -m tools.plot.fibre_orientation OUT_DIR SHEAR SPREADING FILLING

SHEAR, SPREADING and FILLING are result folders of fibres_shear_flow.toml,
fibres_diverging_flow.toml and mould_filling_fibres.toml
(python3 tools/check/fibre_orientation.py makes all three).
"""

import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection

from tools.check.fibre_orientation import LENGTH, RATE, U0, cells, sheared


def lattice(centre, values):
    """The values on the lattice of a generated mesh: x, y and the array."""
    x, y = np.unique(np.round(centre[:, 0], 9)), np.unique(np.round(centre[:, 1], 9))
    i = np.searchsorted(x, np.round(centre[:, 0], 9))
    j = np.searchsorted(y, np.round(centre[:, 1], 9))
    out = np.full((len(y), len(x)), np.nan)
    out[j, i] = values
    return x, y, out


def spreading_and_filling(out, spreading, filling):
    fig, ax = plt.subplots(
        2, 1, figsize=(10, 8.2), gridspec_kw={"height_ratios": [4.2, 1]}
    )
    centre, f = cells(spreading)
    x, y, across = lattice(centre, f["fibre_yy"])
    m = ax[0].pcolormesh(
        x * 1e3, y * 1e3, across, cmap="viridis", vmin=0.0, vmax=1.0, shading="nearest"
    )
    plt.colorbar(
        m, ax=ax[0], pad=0.01, label="share of the fibres across the flow, fibre_yy"
    )
    # the main direction in the plane, every sixth cell
    _, _, axx = lattice(centre, f["fibre_xx"])
    _, _, axy = lattice(centre, f["fibre_xy"])
    lines = []
    for j in range(3, len(y), 6):
        for i in range(3, len(x), 6):
            t = np.array([[axx[j, i], axy[j, i]], [axy[j, i], across[j, i]]])
            values, vectors = np.linalg.eigh(t)
            d = vectors[:, 1] * 0.0013 * values[1]
            lines.append(
                [
                    (1e3 * (x[i] - d[0]), 1e3 * (y[j] - d[1])),
                    (1e3 * (x[i] + d[0]), 1e3 * (y[j] + d[1])),
                ]
            )
    ax[0].add_collection(LineCollection(lines, colors="white", linewidths=1.1))
    ax[0].plot([0, 0], [16, 24], color="red", lw=4, solid_capstyle="butt")
    ax[0].annotate("gate", (0.6, 20), color="white", va="center", fontsize=9)
    ax[0].set_aspect("equal")
    ax[0].set_xlabel("x in mm")
    ax[0].set_ylabel("y in mm")
    ax[0].set_title(
        "plan view of a flat cavity: the stream spreads behind the gate (lines: main direction of the fibres)",
        fontsize=10,
        loc="left",
    )
    centre, f = cells(filling)
    x, y, along = lattice(
        centre, np.where(f["volume_fraction"] > 0.5, f["fibre_xx"], np.nan)
    )
    m = ax[1].pcolormesh(
        x * 1e3,
        y * 1e3,
        along,
        cmap="plasma",
        vmin=1.0 / 3.0,
        vmax=1.0,
        shading="nearest",
    )
    plt.colorbar(m, ax=ax[1], pad=0.01, label="share along the flow,\nfibre_xx")
    ax[1].set_facecolor("0.85")
    ax[1].set_xlabel("x in mm")
    ax[1].set_ylabel("y in mm")
    ax[1].set_title(
        "section of a slit 2 mm thick that fills from the left (grey: air)",
        fontsize=10,
        loc="left",
    )
    fig.tight_layout()
    path = os.path.join(out, "fibre_orientation.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def shear(out, folder):
    centre, f = cells(folder)
    x, y, along = lattice(centre, f["fibre_xx"])
    _, _, tilt = lattice(centre, f["fibre_xy"])
    fig, ax = plt.subplots(
        1, 2, figsize=(12, 3.6), gridspec_kw={"width_ratios": [1.25, 1]}
    )
    m = ax[0].pcolormesh(
        x * 1e3,
        y * 1e3,
        along,
        cmap="plasma",
        vmin=1.0 / 3.0,
        vmax=1.0,
        shading="nearest",
    )
    plt.colorbar(m, ax=ax[0], pad=0.01, label="share along the flow, fibre_xx")
    ax[0].set_xlabel("x in mm")
    ax[0].set_ylabel("y in mm")
    ax[0].set_title(
        "u = 0.05 + 10 y m/s: the slow fibres at the bottom are sheared longest",
        fontsize=9,
        loc="left",
    )
    for row, colour in ((1, "C0"), (9, "C2"), (18, "C3")):
        speed = U0 + RATE * y[row]
        strains = list(RATE * np.linspace(0.0, LENGTH, 81)[1:] / speed)
        law = sheared(strains, steps=800)
        ax[1].plot(
            np.linspace(0.0, LENGTH, 81)[1:] * 1e3,
            [a[0, 0] for a in law],
            color=colour,
            lw=1,
        )
        ax[1].plot(
            np.linspace(0.0, LENGTH, 81)[1:] * 1e3,
            [a[0, 1] for a in law],
            color=colour,
            lw=1,
            ls="--",
        )
        ax[1].plot(
            x[::4] * 1e3,
            along[row, ::4],
            "o",
            color=colour,
            ms=3.5,
            label=f"y = {y[row] * 1e3:.2f} mm",
        )
        ax[1].plot(x[::4] * 1e3, tilt[row, ::4], "s", color=colour, ms=3, mfc="none")
    ax[1].set_xlabel("x in mm")
    ax[1].set_ylabel("fibre_xx (full), fibre_xy (dashed, open)")
    ax[1].set_title(
        "lines: the law of Folgar and Tucker along the streamline",
        fontsize=9,
        loc="left",
    )
    ax[1].grid(alpha=0.3)
    ax[1].legend(fontsize=8)
    fig.tight_layout()
    path = os.path.join(out, "fibre_orientation_shear.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def main():
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    out, sheared_run, spreading, filling = sys.argv[1:5]
    os.makedirs(out, exist_ok=True)
    print(spreading_and_filling(out, spreading, filling))
    print(shear(out, sheared_run))


if __name__ == "__main__":
    main()
