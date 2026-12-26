"""A turbulence model per fluid region (D194, stage MF-C).

cht_laminar_gas_turbulent_water.png: laminar air in a 2 mm gap beside
turbulent water. From the top: the temperature, the eddy viscosity ratio
with the gap laminar and with the k-ω SST model everywhere, and the bulk
temperature of the air along the gap for both runs against the laminar
thermal entry problem (Graetz) of the gap.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.cht_region_models OUT_DIR RUN RUN_SST

with the output directories of

    target/release/foehn flow examples/cases/flow/cht_laminar_gas_turbulent_water.toml --out output/region_models
    target/release/foehn flow examples/cases/flow/cht_laminar_gas_turbulent_water.toml \
        --set 'regions.gas.turbulence="k-omega-sst"' --out output/region_models_sst
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.cht_two_fluids import bulk
from tools.plot.turbulence_fields import read

L, GAP, TOP, STRETCH = 0.5, 0.002, 0.003, 14.0
HEIGHT = 0.008
T_AIR, T_WATER = 350.0, 300.0
# air of the material database at 325 K and 1 atm
RHO, CP, K, U = 1.0866, 1007.0, 0.02819, 6.75


def graetz(n=400, points=400):
    """Bulk temperature of the laminar gap along x from the thermal entry
    problem: u(y) ρ c_p ∂T/∂x = k ∂²T/∂y² with the parabolic profile, one side
    insulated, the other behind the plate against the water at 300 K
    (exact along x in the eigenvectors of the wall-normal operator on `n`
    cells)."""
    dy = GAP / n
    y = (np.arange(n) + 0.5) * dy
    u = 6.0 * U * (y / GAP) * (1.0 - y / GAP)
    a = K / dy
    off = np.full(n - 1, a)
    main = np.zeros(n)
    main[:-1] -= off
    main[1:] -= off
    main[-1] -= 1.0 / (0.5 * dy / K + (TOP - GAP) / 15.0)
    c = RHO * CP * u * dy
    root = np.sqrt(c)
    sym = np.diag(main / c) + np.diag(off / (root[1:] * root[:-1]), 1) + np.diag(off / (root[1:] * root[:-1]), -1)
    rate, vec = np.linalg.eigh(sym)
    start = vec.T @ (root * (T_AIR - T_WATER))
    x = np.linspace(0.0, L, points)
    bulk_t = (np.exp(np.outer(x, rate)) * start) @ (vec.T @ root) / c.sum()
    return x, T_WATER + bulk_t


def field(ax, quads, values, cmap, clim, label, norm=None):
    q = [[(x, STRETCH * y) for x, y in c] for c in quads]
    pc = PolyCollection(q, array=values, cmap=cmap, norm=norm, edgecolors="face", linewidths=0.2)
    if norm is None:
        pc.set_clim(*clim)
    ax.add_collection(pc)
    ax.set_xlim(0.0, L)
    ax.set_ylim(0.0, STRETCH * HEIGHT)
    for y in (GAP, TOP):
        ax.axhline(STRETCH * y, color="w", lw=0.8, ls="--")
    ax.set_yticks([STRETCH * v for v in (0.0, GAP, TOP, HEIGHT)])
    ax.set_yticklabels(["0", "2", "3", "8"])
    ax.set_ylabel(f"y (mm, ×{STRETCH:g})")
    plt.colorbar(pc, ax=ax, label=label, pad=0.01)


def ratio(d):
    """ν_t/ν per cell, 0 in the plate."""
    if "viscosity_ratio" not in d:
        sys.exit("no field viscosity_ratio; the file has " + ", ".join(sorted(d)))
    return np.nan_to_num(d["viscosity_ratio"])


def nusselt(x, t):
    """Nu on 2h from the slope of the bulk temperature against the stream
    of the water at 300 K, the plate's conduction taken out."""
    h = -np.gradient(t, x) * RHO * U * GAP * CP / (t - T_WATER)
    return 1.0 / (1.0 / h - (TOP - GAP) / 15.0) * 2.0 * GAP / K


def main():
    out = sys.argv[1]
    runs = [read(os.path.join(r, "fields.vtkhdf")) for r in sys.argv[2:4]]
    fig, axs = plt.subplots(4, 1, figsize=(11.0, 11.5), constrained_layout=True,
                            height_ratios=[1.0, 1.0, 1.0, 1.3])
    quads, _, d = runs[0]
    field(axs[0], quads, d["temperature"], "inferno", (T_WATER, T_AIR), "temperature (K)")
    axs[0].text(0.008, STRETCH * 0.5 * GAP, "air →", color="k", va="center")
    axs[0].text(0.49, STRETCH * 0.0055, "← water", color="w", va="center", ha="right")
    axs[0].text(0.25, STRETCH * 0.0025, "steel", color="w", va="center", ha="center", fontsize=8)
    names = ["the gap laminar", "k-ω SST everywhere"]
    top = max(ratio(f).max() for _, _, f in runs)
    for ax, (q, _, f), n in zip(axs[1:3], runs, names):
        field(ax, q, ratio(f), "turbo", (0.0, top), r"$\nu_t\,/\,\nu$")
        ax.text(0.008, STRETCH * 0.0072, n, color="w", va="center", fontsize=11)
    ax = axs[3]
    xg, tg = graetz()
    for (q, _, f), n, c in zip(runs, names, ["#1b9e77", "#d95f02"]):
        x, t = bulk(q, f, 0.0, GAP)
        ax.plot(x, t, "o", ms=3, color=c, label=f"air, {n}")
        worst = np.abs(t - np.interp(x, xg, tg)).max()
        print(f"{n}: {t[-1]:.2f} K in the last column (laminar entry problem {np.interp(x[-1], xg, tg):.2f} K, "
              f"largest difference {worst:.2f} K), Nu over the last fifth {nusselt(x, t)[-20:-1].mean():.3f}")
    ax.plot(xg, tg, "k-", lw=1.0, label="air, laminar thermal entry problem (Graetz)")
    ax.set_xlim(0.0, L)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("bulk temperature (K)")
    ax.grid(alpha=0.3)
    ax.legend(loc="upper right", fontsize=10)
    fig.savefig(os.path.join(out, "cht_laminar_gas_turbulent_water.png"), dpi=90)


if __name__ == "__main__":
    main()
