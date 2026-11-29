"""Draws the pictures of the spray-cooler chat (README, docs/agents.md, gallery 316).

Two pictures from the run w3.55-fine2 of the session (3.55 g/s of water on
the mesh refined once, 300 x 40 cells):

- ``spray_cooler_hero.png``: top, the air temperature in the whole duct as
  filled contours, height stretched, with the droplet streams; bottom, the
  start of the sprays magnified at true scale, the temperature with its
  contour lines and the droplets as dots, size and colour by diameter.
- ``spray_cooler_chat.png``: the water vapour in the duct, the temperature
  across the outlet and what the assistant read from each run (the
  mass-flow mean outlet temperature against the water flow, from
  examples/cases/tools/mcp/spray_cooler/results.csv).

    python3 tools/plot/spray_cooler.py RUNS_DIR OUT_DIR

RUNS_DIR holds the run folder w3.55-fine2 (output/agent/spray_cooler after
a replay of the journal). The droplets of the close-up are the stream paths
sampled at equal steps of residence time, each stream from its own start
phase: every dot stands for a droplet of that stream, not for a parcel of a
transient run.
"""

import csv
import sys
from pathlib import Path

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from tools.plot.colormaps import RAINBOW, SECOND  # noqa: E402

FIELDS = ("temperature", "Y_H2O")
ZOOM = (0.09, 0.25)  # x range of the close-up (m)
ZOOMY = (0.130, 0.170)  # y range of the close-up (m): the upper nozzle


def cells(path):
    """Cell centres (x, y) and the cell fields of a 2D hex run."""
    with h5py.File(path, "r") as f:
        g = f["VTKHDF/internal"]
        pts = g["Points"][:]
        con = g["Connectivity"][:].reshape(-1, 8)
        c = pts[con].mean(axis=1)
        have = list(g["CellData"].keys())
        missing = [k for k in FIELDS if k not in have]
        if missing:
            sys.exit(f"{path}: no field {', '.join(missing)}; the fields are: {', '.join(sorted(have))}")
        data = {k: g["CellData"][k][:] for k in FIELDS}
    return c[:, 0], c[:, 1], data


def grid(x, y, v, lx=3.0, ly=0.2):
    """The cell values on their structured grid, padded to the walls, inlet and outlet."""
    xs, ys = np.unique(np.round(x, 9)), np.unique(np.round(y, 9))
    ix = np.searchsorted(xs, np.round(x, 9))
    iy = np.searchsorted(ys, np.round(y, 9))
    a = np.full((len(ys), len(xs)), np.nan)
    a[iy, ix] = v
    a = np.pad(a, 1, mode="edge")
    return np.concatenate([[0.0], xs, [lx]]), np.concatenate([[0.0], ys, [ly]]), a


def streams(path):
    with h5py.File(path, "r") as f:
        g = f["VTKHDF"]
        p = g["Points"][:]
        pd = g["PointData"]
        return p, {k: pd[k][:] for k in ("diameter", "residence_time", "stream_id")}


def droplets(p, s, step=2.0e-3, seed=7):
    """Droplet positions along each stream path, one every `step` seconds of residence time."""
    rng = np.random.default_rng(seed)
    out_x, out_y, out_d = [], [], []
    ids = s["stream_id"]
    for i in np.unique(ids):
        k = np.flatnonzero(ids == i)
        t = s["residence_time"][k]
        o = np.argsort(t)
        k, t = k[o], t[o]
        if len(k) < 2:
            continue
        ts = np.arange(rng.uniform(0, step), t[-1], step)
        out_x.append(np.interp(ts, t, p[k, 0]))
        out_y.append(np.interp(ts, t, p[k, 1]))
        out_d.append(np.interp(ts, t, s["diameter"][k]))
    return np.concatenate(out_x), np.concatenate(out_y), np.concatenate(out_d)


def hero(x, y, d, p, s, out):
    t = d["temperature"] - 273.15
    xs, ys, tg = grid(x, y, t)
    levels = np.linspace(100, 300, 41)
    fig = plt.figure(figsize=(12, 7.6), dpi=150)
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.1], width_ratios=[1, 0.018], hspace=0.32, wspace=0.03)

    ax = fig.add_subplot(gs[0, 0])
    m = ax.contourf(xs, ys, tg, levels=levels, cmap=RAINBOW, extend="both")
    ax.contour(xs, ys, tg, levels=levels[::4], colors="k", linewidths=0.25, alpha=0.35)
    ids = s["stream_id"]
    for i in np.unique(ids)[::3]:
        k = np.flatnonzero(ids == i)
        k = k[np.argsort(s["residence_time"][k])]
        ax.plot(p[k, 0], p[k, 1], color="white", lw=0.35, alpha=0.45)
    ax.add_patch(Rectangle((ZOOM[0], ZOOMY[0]), ZOOM[1] - ZOOM[0], ZOOMY[1] - ZOOMY[0], fill=False, ec="white", lw=1.4))
    ax.set_xlim(0, 3.0)
    ax.set_ylim(0, 0.2)
    ax.set_title("Air at 300 °C, 5 m/s, cooled by 3.55 g/s of water from three nozzles (height stretched)", fontsize=11)
    ax.set_ylabel("y (m)")
    ax.set_xlabel("x (m)", labelpad=1)

    bx = fig.add_subplot(gs[1, 0])
    bx.contourf(xs, ys, tg, levels=levels, cmap=RAINBOW, extend="both")
    bx.contour(xs, ys, tg, levels=levels[::2], colors="k", linewidths=0.35, alpha=0.4)
    dx, dy, dd = droplets(p, s)
    inside = (dx > ZOOM[0]) & (dx < ZOOM[1]) & (dy > ZOOMY[0]) & (dy < ZOOMY[1])
    dx, dy, dd = dx[inside], dy[inside], dd[inside] * 1e6
    o = np.argsort(dd)
    bx.scatter(dx[o], dy[o], s=4 + 0.12 * dd[o] ** 2, c="white", edgecolors="#202020", linewidths=0.25, alpha=0.95)
    bx.set_xlim(*ZOOM)
    bx.set_ylim(*ZOOMY)
    bx.set_aspect("equal")
    bx.set_title("The start of the upper spray, magnified (white box above): every white dot a droplet, larger dots are larger droplets", fontsize=11)
    bx.set_xlabel("x (m)")
    bx.set_ylabel("y (m)")

    cax = fig.add_subplot(gs[:, 1])
    fig.colorbar(m, cax=cax, label="air temperature (°C)", ticks=range(100, 301, 25))
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)


def chat(x, y, d, out):
    fig = plt.figure(figsize=(12, 6.2), dpi=150)
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.45], hspace=0.5, wspace=0.25)

    ax = fig.add_subplot(gs[0, :])
    xs, ys, w = grid(x, y, d["Y_H2O"])
    m = ax.contourf(xs, ys, w, levels=np.linspace(0, 0.1, 41), cmap=SECOND, extend="max")
    ax.contour(xs, ys, w, levels=np.linspace(0, 0.1, 11), colors="w", linewidths=0.3, alpha=0.35)
    ax.set_xlim(0, 3.0)
    ax.set_ylim(0, 0.2)
    ax.set_title("Water vapour mass fraction (height stretched)")
    ax.set_xlabel("x (m)", labelpad=1)
    ax.set_ylabel("y (m)")
    fig.colorbar(m, ax=ax, label="Y_H2O (-)", pad=0.01, ticks=np.linspace(0, 0.1, 6))

    ax = fig.add_subplot(gs[1, 0])
    last = np.isclose(x, x.max())
    order = np.argsort(y[last])
    ax.plot(d["temperature"][last][order] - 273.15, y[last][order], color="#1f6fb4")
    ax.axvline(150, color="#c0392b", ls="--", lw=1)
    ax.set_xlabel("temperature at the outlet (°C)")
    ax.set_ylabel("y (m)")
    ax.set_title("Across the outlet: cool core, hot layers at the walls")
    ax.grid(alpha=0.3)

    ax = fig.add_subplot(gs[1, 1])
    rows = [r for r in csv.DictReader(open(ROOT / "examples/cases/tools/mcp/spray_cooler/results.csv")) if r["run"] in ("w3.0", "w3.5", "w3.55")]
    q = [float(r["water_g_s"]) for r in rows]
    tc = [float(r["outlet_mass_mean_C"]) for r in rows]
    ax.plot(q, tc, "o-", color="#1f6fb4")
    for a, b, off in zip(q, tc, [(8, -12), (8, 6), (8, -12)]):
        ax.annotate(f"{a:.2f} g/s: {b:.1f} °C", (a, b), textcoords="offset points", xytext=off, fontsize=8, ha="left")
    ax.set_xlim(2.95, 3.75)
    ax.axhline(150, color="#c0392b", ls="--", lw=1)
    ax.text(2.97, 150.6, "target 150 °C", color="#c0392b", fontsize=8)
    ax.set_xlabel("water flow (g/s per 0.1 m of duct depth)")
    ax.set_ylabel("outlet, mass-flow mean (°C)")
    ax.set_ylim(145, 174)
    ax.set_title("What the assistant read from each run")
    ax.grid(alpha=0.3)
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)


def main(runs, out_dir):
    run = Path(runs) / "w3.55-fine2"
    x, y, d = cells(run / "fields.vtkhdf")
    p, s = streams(run / "spray" / "streams.vtkhdf")
    out = Path(out_dir)
    hero(x, y, d, p, s, out / "spray_cooler_hero.png")
    chat(x, y, d, out / "spray_cooler_chat.png")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
