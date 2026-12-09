"""Humid air dried by a cold water spray (spray condensation; gallery and
recipe `spray-condensation`).

spray_condensation.png: top, the relative humidity of the air in the duct
(computed here from Y_H2O, T and p0 as `[output] derived = ["humidity"]`
does) with the droplets as dots sized and coloured by their diameter at the
end of the run; bottom left, the mass-flow mean air temperature and humidity
ratio along the duct; bottom right, over time, the water vapour that
condenses on the droplets per second (the ledger pair, negative vapour to
the gas) and the Sauter mean diameter of the droplets in the flow.

    pip install matplotlib h5py numpy
    target/release/foehn flow examples/cases/flow/spray_condensation.toml --out output/spray_condensation
    python3 -m tools.plot.spray_condensation OUT_DIR output/spray_condensation
"""
import glob
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.colormaps import RAINBOW
from tools.plot.spray_evaporation import column, field, parcels
from tools.plot.turbulence_fields import read

P0 = 101_325.0
M_V = 0.018_015_268
# molar mass of the air without the vapour: O2 and N2 of the case
M_O2, M_N2 = 0.031_998, 0.028_014



def _comment_lines(path):
    """The `#` lines at the top of a CSV table of the solver (D425: a TOML
    block of any length; before: two lines)."""
    n = 0
    with open(path, encoding="utf-8") as f:
        for line in f:
            if not line.startswith("#"):
                break
            n += 1
    return n

def p_sat(t):
    """Saturation pressure of water (Pa), IAPWS-95 auxiliary equation."""
    tc, pc = 647.096, 22.064e6
    a = [-7.85951783, 1.84408259, -11.7866497, 22.6807411, -15.9618719, 1.80122502]
    th = 1.0 - t / tc
    s = a[0] * th + a[1] * th**1.5 + a[2] * th**3 + a[3] * th**3.5 + a[4] * th**4 + a[5] * th**7.5
    return pc * np.exp(tc / t * s)


def humidity(y_v, y_o2, t):
    y_n2 = np.clip(1.0 - y_v - y_o2, 0.0, 1.0)
    nv, ng = y_v / M_V, y_o2 / M_O2 + y_n2 / M_N2
    p_v = P0 * nv / (nv + ng)
    return p_v / p_sat(t), y_v / (1.0 - y_v)


def plot(out, run):
    quads, _, d = read(os.path.join(run, "fields.vtkhdf"))
    y = field(d, "Y_H2O")
    yo = field(d, "Y_O2")
    temp = field(d, "temperature")
    ux = field(d, "velocity_x")
    rh, x_h = humidity(y, yo, temp)
    last = sorted(glob.glob(os.path.join(run, "spray", "parcels_*.vtkhdf")))[-1]
    xp, dp, attrs = parcels(last)
    csv = np.genfromtxt(os.path.join(run, "spray.csv"), delimiter=",", names=True, comments=None, skip_header=_comment_lines(os.path.join(run, "spray.csv")))
    fig = plt.figure(figsize=(12.0, 7.4), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, height_ratios=[0.9, 1.0])
    ax = fig.add_subplot(gs[0, :])
    pc = PolyCollection(quads, array=rh * 100.0, cmap=RAINBOW, edgecolors="face", linewidths=0.2)
    ax.add_collection(pc)
    fig.colorbar(pc, ax=ax, label="relative humidity of the air (%)", shrink=1.0, pad=0.01)
    sc = ax.scatter(
        xp[:, 0], xp[:, 1], c=dp * 1e6, s=4.0 + (dp * 1e6) ** 2 / 120.0, cmap="Greys", vmin=0.0, vmax=150.0,
        edgecolors="white", linewidths=0.3, zorder=3,
    )
    fig.colorbar(sc, ax=ax, label="droplet diameter (µm)", shrink=1.0, pad=0.01)
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 0.2)
    ax.set_aspect("equal")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    ax.set_title(
        f"Humid air at 45 °C dried by 5 °C water droplets, t = {attrs['time']:.2f} s ({len(xp)} parcels)",
        fontsize=11,
    )
    centre = quads.mean(axis=1)
    xs = np.round(centre[:, 0], 9)
    cols = np.unique(xs)
    tm = np.array([np.sum(ux[xs == c] * temp[xs == c]) / np.sum(ux[xs == c]) for c in cols])
    xm = np.array([np.sum(ux[xs == c] * x_h[xs == c]) / np.sum(ux[xs == c]) for c in cols])
    a = fig.add_subplot(gs[1, 0])
    a.plot(cols, tm - 273.15, color="tab:red", lw=2.0)
    a.axvline(0.1, color="k", ls=":", lw=1.0)
    a.text(0.105, tm.min() - 273.15, "nozzle", fontsize=9, va="bottom")
    a.set_xlabel("x (m)")
    a.set_ylabel("mean air temperature (°C)", color="tab:red")
    a.grid(alpha=0.3)
    a2 = a.twinx()
    a2.plot(cols, xm * 1000.0, color="tab:blue", lw=2.0)
    a2.set_ylabel("mean humidity ratio (g water / kg air)", color="tab:blue")
    a.set_title("Mass-flow means along the duct", fontsize=10)
    b = fig.add_subplot(gs[1, 1])
    t = column(csv, "time")
    b.plot(t, -column(csv, "gas_vapour_kg_s") * 1000.0, color="tab:blue", lw=1.8, label="vapour condensed")
    b.set_xlabel("time (s)")
    b.set_ylabel("condensation rate (g/s)")
    b.grid(alpha=0.3)
    b.legend(fontsize=9, loc="lower right")
    b2 = b.twinx()
    b2.plot(t, column(csv, "d32_m") * 1e6, color="tab:gray", lw=1.5)
    b2.set_ylabel("Sauter mean diameter in the flow (µm)", color="tab:gray")
    b.set_title("Vapour the droplets take from the air (ledger pair)", fontsize=10)
    fig.savefig(os.path.join(out, "spray_condensation.png"), dpi=100)
    plt.close(fig)


def main():
    out, run = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    plot(out, run)


if __name__ == "__main__":
    main()
