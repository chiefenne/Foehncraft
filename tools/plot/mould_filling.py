"""Mould filling, stage P2 (gallery entry 544).

mould_filling_slit.png: a hot melt fills a cold slit, the speed with the
front, the temperature and the viscosity with the frozen layers.
mould_filling_check.png: the pressure along the slit against the exact
gradient of the power law, and the front against the mean speed.
mould_filling_pin.png: the fill time in the middle plane of a thin cavity
with a core pin (only with a PIN directory).

    pip install matplotlib h5py numpy
    python3 -m tools.plot.mould_filling OUT_DIR COLD SLIT [PIN]

with the output directories of

    target/release/foehn flow examples/cases/flow/mould_filling_cold_slit.toml --out COLD
    target/release/foehn flow examples/cases/flow/mould_filling_slit.toml --out SLIT
    target/release/foehn flow examples/cases/flow/mould_filling_pin.toml --out PIN
"""

import itertools
import os
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.colors import LogNorm

from tools.plot.melting import case

AIR = "#e9edf1"
STEEL = "#8d96a0"


def layer(run, name="fields.vtkhdf"):
    """The cells of the lowest layer in z as polygons (mm), their data and
    their centres (mm)."""
    path = os.path.join(run, name)
    if not os.path.isfile(path):
        sys.exit(f"no {name} in {run}")
    with h5py.File(path) as f:
        g = f["VTKHDF/internal"]
        points = g["Points"][:]
        start, node = g["Offsets"][:], g["Connectivity"][:]
        data = {k: v[:] for k, v in g["CellData"].items()}
    low = points[:, 2].min()
    cells, keep = [], []
    for i, (a, b) in enumerate(itertools.pairwise(start)):
        p = points[node[a:b]]
        if p[:, 2].min() > low + 1e-9:
            continue
        p = np.unique(p[p[:, 2] <= low + 1e-9][:, :2], axis=0)
        c = p.mean(axis=0)
        cells.append(p[np.argsort(np.arctan2(p[:, 1] - c[1], p[:, 0] - c[0]))] * 1e3)
        keep.append(i)
    keep = np.array(keep)
    data = {k: np.asarray(v)[keep] for k, v in data.items() if len(v) == len(start) - 1}
    return cells, data, np.array([c.mean(axis=0) for c in cells])


def need(data, name, run):
    if name not in data:
        sys.exit(f"no field `{name}` in {run}; it has: {', '.join(sorted(data))}")
    return np.asarray(data[name])


def table(run, name):
    with open(os.path.join(run, name), encoding="utf-8") as f:
        rows = [r for r in f if not r.startswith("#")]
    head = rows[0].strip().split(",")
    values = np.array([[float(v) for v in r.strip().split(",")] for r in rows[1:]])
    return {h: values[:, i] for i, h in enumerate(head)}


def cold(out, run):
    cells, data, _ = layer(run)
    setup = case(run)
    upper = setup["mesh"]["generate"]["upper"]
    melt = need(data, "volume_fraction", run) >= 0.5
    speed = need(data, "speed", run)
    rows = [
        ("speed", speed, "viridis", "speed (m/s)", False),
        (
            "temperature",
            need(data, "temperature", run) - 273.15,
            "inferno",
            "temperature (°C)",
            False,
        ),
        ("viscosity", need(data, "viscosity", run), "magma", "viscosity (Pa s)", True),
    ]
    fig, axes = plt.subplots(len(rows), 1, figsize=(14.0, 5.6), constrained_layout=True)
    shown = [c for c, m in zip(cells, melt) if m]
    for ax, (title, values, colours, label, log) in zip(axes, rows):
        v = values[melt]
        pc = PolyCollection(
            shown, array=v, cmap=colours, edgecolors="face", linewidths=0.15
        )
        if log:
            pc.set_norm(LogNorm(vmin=v.min(), vmax=v.max()))
        else:
            pc.set_clim(v.min() if title == "temperature" else 0.0, v.max())
        ax.add_collection(pc)
        ax.set_facecolor(AIR)
        ax.set_xlim(0.0, upper[0] * 1e3)
        ax.set_ylim(0.0, upper[1] * 1e3)
        ax.set_aspect(2.0)
        ax.set_ylabel("y (mm)")
        ax.set_title(title, loc="left", fontsize=11)
        fig.colorbar(pc, ax=ax, label=label, pad=0.01, fraction=0.03)
    axes[-1].set_xlabel(
        "x (mm), the melt comes from the left; the air ahead of the front is light grey"
    )
    fig.savefig(os.path.join(out, "mould_filling_slit.png"), dpi=58)
    plt.close(fig)


def check(out, run):
    _, data, centre = layer(run)
    setup = case(run)
    law = setup["vof"]["phase"][0]["rheology"]
    speed = setup["boundary"]["xmin"]["velocity"][0]
    height = setup["mesh"]["generate"]["upper"][1]
    k, n = law["consistency"], law["index"]
    gradient = k * ((2 * n + 1) / n * speed) ** n / (height / 2) ** (n + 1)
    p = need(data, "pressure", run)
    xs = np.unique(np.round(centre[:, 0], 6))
    mean = np.array([p[np.abs(centre[:, 0] - x) < 1e-6].mean() for x in xs])
    front = table(run, "vof.csv")
    fig, (a, b) = plt.subplots(1, 2, figsize=(14.0, 4.6), constrained_layout=True)
    a.plot(
        xs, mean / 1e5, color="#c0392b", lw=2.2, label="computed, mean over the height"
    )
    end = front["x_max"][-1] * 1e3
    line = np.array([0.0, end])
    at = int(np.argmin(np.abs(xs - 0.5 * end)))
    a.plot(
        line,
        (mean[at] + gradient * (xs[at] - line) * 1e-3) / 1e5 + 0.6,
        "k--",
        lw=1.2,
        label="exact gradient (moved up by 0.6 bar to be seen)",
    )
    a.axvline(end, color="#888888", lw=0.8)
    a.text(end, 0.55 * mean.max() / 1e5, " front", color="#555555")
    a.set_xlabel("x (mm)")
    a.set_ylabel("pressure (bar)")
    a.set_title("pressure along the slit", loc="left", fontsize=11)
    a.legend(frameon=False)
    b.plot(
        front["time"],
        front["x_max"] * 1e3,
        color="#1f77b4",
        lw=2.2,
        label="front (last cell with melt)",
    )
    start = setup["vof"]["region"][0]["upper"][0]
    b.plot(
        front["time"],
        (start + speed * front["time"]) * 1e3,
        "k--",
        lw=1.2,
        label="mean speed of the inlet",
    )
    b.set_xlabel("time (s)")
    b.set_ylabel("front (mm)")
    b.set_title("the front", loc="left", fontsize=11)
    b.legend(frameon=False)
    fig.savefig(os.path.join(out, "mould_filling_check.png"), dpi=58)
    plt.close(fig)


def pin(out, run):
    cells, data, _ = layer(run)
    setup = case(run)
    upper = setup["mesh"]["generate"]["upper"]
    t = need(data, "fill_time", run)
    filled = t >= 0.0
    fig, ax = plt.subplots(figsize=(14.0, 6.9), constrained_layout=True)
    pc = PolyCollection(
        [c for c, m in zip(cells, filled) if m],
        array=t[filled],
        cmap="turbo",
        edgecolors="face",
        linewidths=0.15,
    )
    ax.add_collection(pc)
    centre = np.array([c.mean(axis=0) for c in cells])
    ax.tricontour(
        centre[filled, 0],
        centre[filled, 1],
        t[filled],
        levels=14,
        colors="k",
        linewidths=0.6,
        alpha=0.55,
    )
    ax.set_facecolor(AIR)
    body = setup["immersed"]["body"][0]
    ax.add_patch(
        plt.Circle(
            (body["centre"][0] * 1e3, body["centre"][1] * 1e3),
            body["radius"] * 1e3 + 0.3,
            color=STEEL,
            zorder=5,
        )
    )
    ax.text(
        body["centre"][0] * 1e3,
        body["centre"][1] * 1e3,
        "pin",
        ha="center",
        va="center",
        color="white",
        zorder=6,
    )
    ax.set_xlim(0.0, upper[0] * 1e3)
    ax.set_ylim(0.0, upper[1] * 1e3)
    ax.set_aspect("equal")
    ax.set_xlabel("x (mm), the melt comes from the left")
    ax.set_ylabel("y (mm)")
    ax.set_title(
        "fill time in the middle plane: each line is the front at one time",
        loc="left",
        fontsize=11,
    )
    fig.colorbar(pc, ax=ax, label="fill time (s)", pad=0.01, fraction=0.03, shrink=0.8)
    fig.savefig(os.path.join(out, "mould_filling_pin.png"), dpi=58)
    plt.close(fig)


def main():
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    cold(out, sys.argv[2])
    check(out, sys.argv[3])
    if len(sys.argv) > 4:
        pin(out, sys.argv[4])


if __name__ == "__main__":
    main()
