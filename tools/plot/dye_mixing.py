"""The dye mixing example (gallery entry of the standard deviation monitor):
the dye in the cavity at four times and, below, how unmixed it is over time,
read from `monitors.csv`.

    pip install matplotlib numpy h5py
    target/release/foehn flow examples/cases/flow/cavity_dye_mixing.toml --out output/dye_mixing
    python3 -m tools.plot.dye_mixing output/dye_mixing docs/figures/gallery/cavity_dye_mixing.png
"""

import sys
from pathlib import Path

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.plot.monitors_chart import read

LIMIT = 5.0  # per cent: "mixed"


def fields(path: Path):
    """The dye on the square grid of the example, row by row from below."""
    with h5py.File(path) as f:
        g = f["VTKHDF/internal"]
        if "dye" not in g["CellData"]:
            sys.exit(f"no field dye in {path}; fields: {', '.join(g['CellData'])}")
        dye = g["CellData/dye"][:]
        points = g["Points"][:]
        offsets = g["Offsets"][:]
        corners = g["Connectivity"][:]
    # hexahedra: the mean of the corners is the centre
    owner = np.repeat(np.arange(dye.size), np.diff(offsets)[: dye.size])
    centre = np.stack(
        [
            np.bincount(owner, points[corners[: owner.size], k]) / np.bincount(owner)
            for k in (0, 1)
        ],
        axis=1,
    )
    order = np.lexsort((centre[:, 0].round(6), centre[:, 1].round(6)))
    n = int(round(dye.size**0.5))
    return dye[order].reshape(n, n)


def main(run: str, out: str) -> None:
    run = Path(run)
    _, names, data = read(run / "monitors.csv")
    t = data[:, names.index("time")]
    unmixed = data[:, names.index("unmixed")]
    files = sorted(run.glob("fields_*.vtkhdf"), key=lambda p: int(p.stem.split("_")[1]))
    fig = plt.figure(figsize=(12, 5.6), dpi=100)
    grid = fig.add_gridspec(2, len(files) + 1, height_ratios=[1.05, 1], hspace=0.2, wspace=0.08)
    n = fields(files[0]).shape[0]
    start = np.tile((np.arange(n) < n / 2).astype(float), (n, 1))
    pictures = [(0.0, start)]
    for p in files:
        step = int(p.stem.split("_")[1])
        row = np.argmin(np.abs(data[:, names.index("step")] - step))
        pictures.append((t[row], fields(p)))
    for k, (time, dye) in enumerate(pictures):
        ax = fig.add_subplot(grid[0, k])
        image = ax.imshow(dye, origin="lower", extent=(0, 1, 0, 1), cmap="Spectral_r", vmin=0, vmax=1)
        left = unmixed[np.argmin(np.abs(t - time))] if k else 100.0
        ax.set_title(f"{time:.0f} s: {left:.0f} % unmixed", fontsize=11)
        ax.set_xticks([])
        ax.set_yticks([])
    fig.colorbar(image, ax=fig.axes, fraction=0.012, pad=0.01, label="dye")
    ax = fig.add_subplot(grid[1, :])
    ax.semilogy(t, unmixed, color="#7b2cbf", lw=2.2)
    ax.axhline(LIMIT, color="#30343f", ls="--", lw=1.2)
    above = np.nonzero(unmixed >= LIMIT)[0]
    if above.size and above[-1] + 1 < t.size:
        mixed = t[above[-1] + 1]
        ax.axvline(mixed, color="#d1495b", lw=1.4)
        ax.text(mixed, 60, f" mixed after {mixed:.0f} s", color="#d1495b")
    ax.text(0.5, LIMIT * 1.08, f"{LIMIT:.0f} %", fontsize=9)
    ax.set_xlabel("time [s]")
    ax.set_ylabel("standard deviation / mean [%]")
    ax.set_xlim(0, t[-1])
    ax.grid(alpha=0.3, which="both")
    fig.savefig(out, bbox_inches="tight")
    print(f"wrote {out}; unmixed at the end {unmixed[-1]:.2f} %")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
