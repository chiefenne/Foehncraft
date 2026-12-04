"""Sugar spray dryer: droplets of sucrose solution dried in a co-current
tower (sugar drying variant A, solution droplets; gallery and recipe
`sugar-spray-dryer`).

sugar_spray_dryer.png, five panels over the tower (5 m high, 1.2 m wide):

1. air temperature;
2. relative humidity of the air (computed here from Y_H2O, T and p0 as
   `[output] derived = ["humidity"]` does);
3. the particles coloured by their moisture (dry basis, log scale);
4. the particles coloured by their stickiness T − T_g − ΔT_sticky (red:
   sticky, blue: glassy), the wall deposits of result.json written along
   the walls;
5. along the height: the mass means of the particles' moisture, their
   temperature and their diameter over the droplet's D/D0 (the shell).

    pip install matplotlib h5py numpy
    target/release/foehn flow examples/cases/flow/spray_sugar_spray_dryer.toml --out output/sugar_spray_dryer
    python3 -m tools.plot.sugar_spray_dryer OUT_DIR output/sugar_spray_dryer
"""
import glob
import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.colors import LogNorm

from tools.plot.colormaps import RAINBOW
from tools.plot.spray_condensation import humidity
from tools.plot.spray_evaporation import field
from tools.plot.sugar_flash_dryer import parcel_fields
from tools.plot.turbulence_fields import read

HEIGHT = 5.0
WIDTH = 1.2


def panel(ax, title):
    ax.set_xlim(0.0, WIDTH)
    ax.set_ylim(0.0, HEIGHT)
    ax.set_aspect("equal")
    ax.set_xticks([0.0, WIDTH])
    ax.set_xticklabels(["0", f"{WIDTH:g} m"])
    ax.set_title(title, fontsize=10)


def wet_solids(run):
    """The wet solids per boundary of result.json (empty without one)."""
    res = os.path.join(run, "result.json")
    if not os.path.exists(res):
        return []
    with open(res) as f:
        r = json.load(f)
    wet = []
    for sv in r.get("solves") or [r]:
        wet += (sv.get("spray") or {}).get("wet_solids") or []
    return wet


def plot(out, run):
    quads, _, d = read(os.path.join(run, "fields.vtkhdf"))
    q = np.array(quads, dtype=float)
    temp = field(d, "temperature")
    rh, _ = humidity(field(d, "Y_H2O"), field(d, "Y_O2"), temp)
    files = sorted(glob.glob(os.path.join(run, "spray", "parcels_*.vtkhdf")))
    if not files:
        raise SystemExit(f"no parcel files in {os.path.join(run, 'spray')}")
    names = ["moisture_dry_basis", "temperature", "stickiness", "shrinkage", "solid_mass", "droplets"]
    xp, pf, attrs = parcel_fields(files[-1], names)
    fig = plt.figure(figsize=(15.0, 8.6), constrained_layout=True)
    gs = fig.add_gridspec(1, 5, width_ratios=[1.0, 1.0, 1.0, 1.0, 1.25])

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
    x = np.clip(pf["moisture_dry_basis"], 1e-3, 3.0)
    sc = ax.scatter(
        xp[:, 0], xp[:, 1], c=x, s=3.0, cmap="viridis", norm=LogNorm(vmin=1e-3, vmax=3.0),
        edgecolors="none",
    )
    fig.colorbar(sc, ax=ax, label="particle moisture X (kg/kg dry)", shrink=0.6, pad=0.02)
    panel(ax, "particles by moisture")

    ax = fig.add_subplot(gs[0, 3])
    ax.add_collection(PolyCollection(q, facecolors="#20242c", edgecolors="none"))
    st = np.clip(pf["stickiness"], -80.0, 80.0)
    sc = ax.scatter(xp[:, 0], xp[:, 1], c=st, s=3.0, cmap="coolwarm", vmin=-80.0, vmax=80.0, edgecolors="none")
    fig.colorbar(sc, ax=ax, label="T − T_g − ΔT_sticky (K)", shrink=0.6, pad=0.02)
    wet = {w["boundary"]: w for w in wet_solids(run)}
    total = sum(w.get("deposited_kg", 0.0) for w in wet.values())
    for name, (xt, yt, rot) in {
        "xmin": (0.03, 2.5, 90),
        "xmax": (WIDTH - 0.03, 2.5, 90),
    }.items():
        w = wet.get(name)
        if w and w.get("deposited_kg", 0.0) > 0.0:
            ax.text(
                xt, yt, f"deposit {w['deposited_kg'] * 1e6:.1f} mg", rotation=rot, ha="center", va="center",
                color="white", fontsize=8,
            )
    panel(ax, "particles by stickiness\n(red: sticky, stays at a wall)")

    ax = fig.add_subplot(gs[0, 4])
    bins = np.linspace(0.0, HEIGHT, 26)
    mid = 0.5 * (bins[1:] + bins[:-1])
    m = pf["droplets"] * pf["solid_mass"]
    k = np.digitize(xp[:, 1], bins) - 1

    def mean(v):
        out = np.full(len(mid), np.nan)
        for j in range(len(mid)):
            sel = k == j
            if m[sel].sum() > 0:
                out[j] = (v[sel] * m[sel]).sum() / m[sel].sum()
        return out

    ax.plot(mean(pf["moisture_dry_basis"]), mid, "o-", color="#1f6fd1", label="moisture X (kg/kg dry)")
    ax.plot(mean(pf["shrinkage"]), mid, "s-", color="#2e9e4f", label="diameter D/D₀")
    ax.set_xscale("log")
    ax.set_xlim(1e-3, 3.0)
    ax.set_xlabel("moisture X, D/D₀")
    ax.set_ylim(0.0, HEIGHT)
    ax2 = ax.twiny()
    ax2.plot(mean(pf["temperature"]) - 273.15, mid, "^-", color="#d14f1f", label="particle temperature (°C)")
    ax2.set_xlabel("temperature (°C)")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="lower left", fontsize=8)
    ax.grid(alpha=0.3)
    ax.set_title("along the tower\n(mass means of the particles)", fontsize=10)

    note = ""
    floor = wet.get("ymin")
    if floor:
        note = (
            f"; product at the floor: X {floor['moisture'] / max(1.0 - floor['moisture'], 1e-12):.3f}, "
            f"{floor['temperature_k'] - 273.15:.0f} °C, {floor['sticky_fraction'] * 100:.0f} % sticky"
        )
    if total > 0.0:
        note += f"; wall deposits {total * 1e6:.1f} mg"
    fig.suptitle(
        f"30 % sucrose solution in a spray dryer with air at 160 °C, t = {attrs['time']:.2f} s, "
        f"{len(xp)} parcels{note}",
        fontsize=11,
    )
    fig.savefig(out, dpi=90)
    print(f"wrote {out}")


def main():
    out, run = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    plot(os.path.join(out, "sugar_spray_dryer.png"), run)


if __name__ == "__main__":
    main()
