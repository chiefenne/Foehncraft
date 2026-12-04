"""Sugar flash dryer: wet sugar crystals dried in a pneumatic riser (sugar
drying variant A, wet solid parcels; gallery and recipe `sugar-flash-dryer`).

sugar_flash_dryer.png, four panels over the riser (8 m high, 0.3 m wide,
drawn five times wider than it is):

1. air temperature with the crystals as dots coloured by their moisture;
2. relative humidity of the air (computed here from Y_H2O, T and p0 as
   `[output] derived = ["humidity"]` does);
3. the crystals coloured by their stickiness T − T_g − ΔT_sticky (red:
   sticky film, blue: glassy or dry);
4. along the height: the mean moisture of the crystals (wet basis), their
   mean temperature, the air temperature on the axis, and the share of the
   film's sugar that is still dissolved (amorphous or solution).

    pip install matplotlib h5py numpy
    target/release/foehn flow examples/cases/flow/spray_sugar_flash_dryer.toml --out output/sugar_flash_dryer
    python3 -m tools.plot.sugar_flash_dryer OUT_DIR output/sugar_flash_dryer
"""
import glob
import json
import os
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.colors import LogNorm

from tools.plot.colormaps import RAINBOW
from tools.plot.spray_condensation import humidity
from tools.plot.spray_evaporation import field
from tools.plot.turbulence_fields import read

STRETCH = 5.0
HEIGHT = 8.0
WIDTH = 0.3


def parcel_fields(path, names):
    """Points, the named point fields and the attributes of a parcel file;
    lists the fields there are when one is missing."""
    with h5py.File(path, "r") as f:
        g = f["VTKHDF"]
        pd = g["PointData"]
        missing = [n for n in names if n not in pd]
        if missing:
            have = ", ".join(sorted(pd))
            raise SystemExit(
                f"{path} has no point field {', '.join(missing)}; it has {have} "
                "(was the case run with [spray.wet_solid]?)"
            )
        return g["Points"][:], {n: pd[n][:] for n in names}, dict(f.attrs)


def stretched(quads):
    q = np.array(quads, dtype=float)
    q[..., 0] *= STRETCH
    return q


def panel(ax, title):
    ax.set_xlim(0.0, WIDTH * STRETCH)
    ax.set_ylim(0.0, HEIGHT)
    ax.set_aspect("equal")
    ax.set_xticks([0.0, WIDTH * STRETCH])
    ax.set_xticklabels(["0", f"{WIDTH:g} m"])
    ax.set_title(title, fontsize=10)


def plot(out, run):
    quads, _, d = read(os.path.join(run, "fields.vtkhdf"))
    q = stretched(quads)
    temp = field(d, "temperature")
    rh, _ = humidity(field(d, "Y_H2O"), field(d, "Y_O2"), temp)
    files = sorted(glob.glob(os.path.join(run, "spray", "parcels_*.vtkhdf")))
    if not files:
        raise SystemExit(f"no parcel files in {os.path.join(run, 'spray')}")
    names = ["moisture", "temperature", "stickiness", "film_solids", "core_mass", "droplets"]
    xp, pf, attrs = parcel_fields(files[-1], names)
    xs = xp[:, 0] * STRETCH
    fig = plt.figure(figsize=(15.0, 9.0), constrained_layout=True)
    gs = fig.add_gridspec(1, 5, width_ratios=[1.0, 1.0, 1.0, 1.0, 1.5])

    ax = fig.add_subplot(gs[0, 0])
    pc = PolyCollection(q, array=temp - 273.15, cmap=RAINBOW, edgecolors="face", linewidths=0.1)
    ax.add_collection(pc)
    fig.colorbar(pc, ax=ax, label="air temperature (°C)", shrink=0.6, pad=0.02)
    ax.set_ylabel("height (m)")
    panel(ax, "air temperature")

    ax = fig.add_subplot(gs[0, 1])
    pc = PolyCollection(q, array=rh * 100.0, cmap=RAINBOW, edgecolors="face", linewidths=0.1)
    ax.add_collection(pc)
    fig.colorbar(pc, ax=ax, label="relative humidity of the air (%)", shrink=0.6, pad=0.02)
    panel(ax, "relative humidity")

    ax = fig.add_subplot(gs[0, 2])
    ax.add_collection(PolyCollection(q, facecolors="#20242c", edgecolors="none"))
    sc = ax.scatter(
        xs, xp[:, 1], c=np.clip(pf["moisture"] * 100.0, 0.02, 1.0), s=4.0, cmap="viridis",
        norm=LogNorm(vmin=0.02, vmax=1.0), edgecolors="none",
    )
    fig.colorbar(sc, ax=ax, label="crystal moisture (%, wet basis)", shrink=0.6, pad=0.02)
    panel(ax, "crystals by moisture")

    ax = fig.add_subplot(gs[0, 3])
    ax.add_collection(PolyCollection(q, facecolors="#20242c", edgecolors="none"))
    st = np.clip(pf["stickiness"], -80.0, 80.0)
    sc = ax.scatter(xs, xp[:, 1], c=st, s=4.0, cmap="coolwarm", vmin=-80.0, vmax=80.0, edgecolors="none")
    fig.colorbar(sc, ax=ax, label="T − T_g − ΔT_sticky (K)", shrink=0.6, pad=0.02)
    panel(ax, "crystals by stickiness\n(red: sticky film)")

    ax = fig.add_subplot(gs[0, 4])
    bins = np.linspace(0.0, HEIGHT, 33)
    mid = 0.5 * (bins[1:] + bins[:-1])
    m = pf["droplets"] * pf["core_mass"]
    k = np.digitize(xp[:, 1], bins) - 1
    def mean(v):
        out = np.full(len(mid), np.nan)
        for j in range(len(mid)):
            sel = k == j
            if m[sel].sum() > 0:
                out[j] = (v[sel] * m[sel]).sum() / m[sel].sum()
        return out
    ax.plot(mean(pf["moisture"]) * 100.0, mid, "o-", color="#1f6fd1", label="crystal moisture (%)")
    ax.set_xlabel("crystal moisture (%, wet basis)")
    ax.set_ylim(0.0, HEIGHT)
    ax.set_xlim(left=0.0)
    ax2 = ax.twiny()
    ax2.plot(mean(pf["temperature"]) - 273.15, mid, "^-", color="#d14f1f", label="crystal temperature")
    # the air on the axis of the riser
    cx = np.array([np.mean(np.array(c)[:, 0]) for c in quads])
    cy = np.array([np.mean(np.array(c)[:, 1]) for c in quads])
    # the column of cells next to the axis (the first of two at equal
    # distance)
    dist = np.abs(cx - 0.5 * WIDTH)
    near = cx[dist <= dist.min() + 1e-9].min()
    axis = np.abs(cx - near) < 1e-9
    o = np.argsort(cy[axis])
    ax2.plot(temp[axis][o] - 273.15, cy[axis][o], "-", color="#e8a31f", label="air on the axis")
    ax2.set_xlabel("temperature (°C)")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="center right", fontsize=8)
    ax.grid(alpha=0.3)
    ax.set_title("along the riser (mass means of the crystals)", fontsize=10)
    res = os.path.join(run, "result.json")
    note = ""
    if os.path.exists(res):
        with open(res) as f:
            r = json.load(f)
        wet = []
        for sv in r.get("solves") or [r]:
            wet += (sv.get("spray") or {}).get("wet_solids") or []
        top = [w for w in wet if w["boundary"] == "ymax"]
        if top:
            w = top[0]
            note = (
                f"; product at the top: {w['moisture'] * 100:.3f} % moisture, "
                f"{w['temperature_k'] - 273.15:.1f} °C, {w['sticky_fraction'] * 100:.0f} % sticky"
            )
    fig.suptitle(
        f"Wet sugar (1 %, 60 °C) in a flash dryer with air at 100 °C, t = {attrs['time']:.2f} s, "
        f"{len(xp)} parcels{note}",
        fontsize=11,
    )
    fig.savefig(out, dpi=90)
    print(f"wrote {out}")


def main():
    out, run = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    plot(os.path.join(out, "sugar_flash_dryer.png"), run)


if __name__ == "__main__":
    main()
