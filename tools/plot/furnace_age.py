"""The generic staged furnace freeboard of step 35, Level 1 (BFB-1):
furnace_staged_freeboard_age.png, four fields side by side (temperature,
speed, mean age of the gas, its time above 850 °C) and the share of the
staged air.

    pip install matplotlib h5py numpy
    target/release/foehn flow examples/cases/flow/furnace_staged_freeboard_age.toml --out output/furnace_age
    python3 -m tools.plot.furnace_age OUT_DIR output/furnace_age
"""

import os
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.plot.colormaps import RAINBOW


def plane(path):
    """Cell centres (x, y) and the cell fields of a plane mesh, in the original cell order."""
    with h5py.File(path, "r") as f:
        g = f["VTKHDF/internal"] if "internal" in f["VTKHDF"] else f["VTKHDF"]
        pts = g["Points"][:]
        conn = g["Connectivity"][:]
        offs = g["Offsets"][:]
        data = {k: g["CellData"][k][:] for k in g["CellData"]}
    c = np.add.reduceat(pts[conn], offs[:-1], axis=0) / np.diff(offs)[:, None]
    order = np.argsort(data["OriginalCellIds"]) if "OriginalCellIds" in data else np.arange(len(c))
    return c[order, 0], c[order, 1], {k: v[order] for k, v in data.items()}


def need(d, name, path):
    if name not in d:
        raise SystemExit(f"{path} has no cell field `{name}`; it has {', '.join(sorted(d))}")
    return d[name]


def grid(x, y, v):
    xs, ys = np.unique(np.round(x, 9)), np.unique(np.round(y, 9))
    out = np.full((len(ys), len(xs)), np.nan)
    out[np.searchsorted(ys, np.round(y, 9)), np.searchsorted(xs, np.round(x, 9))] = v
    return xs, ys, out


def furnace(out_dir, run):
    path = os.path.join(run, "fields.vtkhdf")
    x, y, d = plane(path)
    panels = (
        ("temperature", need(d, "temperature", path) - 273.15, "temperature (°C)", None),
        ("speed", need(d, "speed", path), "speed (m/s)", (0.0, 12.0)),
        ("mean age", need(d, "age", path), "mean age of the gas (s)", None),
        ("above 850 °C", need(d, "exposure", path), "time above 850 °C (s)", None),
        ("staged air", need(d, "air", path), "share of staged air", (0.0, 1.0)),
    )
    fig, axes = plt.subplots(1, len(panels), figsize=(14.0, 8.2))
    for ax, (title, v, label, lim) in zip(axes, panels):
        xs, ys, V = grid(x, y, v)
        lo, hi = lim if lim else (np.nanmin(V), np.nanmax(V))
        m = ax.pcolormesh(xs, ys, V, cmap=RAINBOW, vmin=lo, vmax=hi, shading="nearest")
        if title == "temperature":
            ax.contour(xs, ys, V, levels=[850.0], colors="white", linewidths=1.2)
        ax.set_aspect("equal")
        ax.set_title(title, fontsize=10)
        ax.set_xticks([0, 3, 6])
        fig.colorbar(m, ax=ax, orientation="horizontal", pad=0.06, fraction=0.04, label=label)
    axes[0].set_ylabel("height above the bed (m)")
    fig.suptitle(
        "generic staged furnace freeboard, 6 x 20 m: bed gas at 850 °C, secondary and tertiary air, "
        "10 MW/m prescribed heat release (white line: 850 °C)",
        fontsize=10,
    )
    out = os.path.join(out_dir, "furnace_staged_freeboard_age.png")
    fig.savefig(out, dpi=110, bbox_inches="tight")
    print(f"wrote {out}")


def main():
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    os.makedirs(sys.argv[1], exist_ok=True)
    furnace(sys.argv[1], sys.argv[2])


if __name__ == "__main__":
    main()
