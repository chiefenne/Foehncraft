"""Moist porous matrices, the sugar drying baseline (variant 0 of the
drying assessment; gallery and recipe of the porous regions).

porous_sugar_silo.png: a conditioning silo of white sugar, conditioned air
from below for 48 h: the moisture of the crystals as fields at three times,
and moisture, sugar temperature and relative humidity of the air on the
axis at every saved time.
porous_sugar_batch_bed.png: a batch of wet sugar dried by hot air: the
drying curve (mean, lowest and highest moisture), the drying rate against
the moisture (the Krischer plot) and the moisture along the layer.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.porous_moisture_fields OUT_DIR SILO_RUN [BATCH_RUN]

with the output directories of

    target/release/foehn flow examples/cases/flow/porous_sugar_silo.toml --out output/sugar_silo
    target/release/foehn flow examples/cases/flow/porous_sugar_batch_bed.toml --out output/sugar_batch
"""
import glob
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.colors import LogNorm

from tools.plot.colormaps import RAINBOW
from tools.plot.turbulence_fields import read

M_W, M_AIR = 0.018015268, 0.028965
P = 101325.0


def need(d, name, path):
    if name not in d:
        sys.exit(f"{path}: no field `{name}`; the file has: {', '.join(sorted(d))}")
    return d[name]


def p_sat(t):
    """Saturation pressure of water (Pa), Wagner and Pruss (1993)."""
    tc, pc = 647.096, 22.064e6
    a = [-7.85951783, 1.84408259, -11.7866497, 22.6807411, -15.9618719, 1.80122502]
    th = 1.0 - t / tc
    s = (a[0] * th + a[1] * th**1.5 + a[2] * th**3 + a[3] * th**3.5 + a[4] * th**4
         + a[5] * th**7.5)
    return pc * np.exp(tc / t * s)


def relative_humidity(y, t):
    x = y / M_W / (y / M_W + (1.0 - y) / M_AIR)
    return x * P / p_sat(t)


def fields_in_order(run):
    steps = sorted((p for p in glob.glob(os.path.join(run, "fields_*.vtkhdf"))
                    if os.path.basename(p)[7:-7].isdigit()),
                   key=lambda p: int(os.path.basename(p)[7:-7]))
    return steps + [os.path.join(run, "fields.vtkhdf")]


def read_csv(path):
    """A history file of the run: the header line after the # preamble."""
    with open(path) as f:
        lines = [ln for ln in f if not ln.startswith("#") and ln.strip()]
    head = lines[0].strip().split(",")
    data = np.array([[float(v) for v in ln.strip().split(",")] for ln in lines[1:]])
    return {h: data[:, i] for i, h in enumerate(head)}


def axis_profile(path, x0, field):
    quads, _, d = read(path)
    c = quads.mean(axis=1)
    sel = np.abs(c[:, 0] - x0) < 0.5 * np.min(np.diff(np.unique(c[:, 0])) if len(np.unique(c[:, 0])) > 1 else [1.0])
    o = np.argsort(c[sel, 1])
    return c[sel, 1][o], need(d, field, path)[sel][o]


def silo_figure(out, run, times_h=(0.5, 1.0, 2.0, 12.0, 24.0, 48.0)):
    paths = fields_in_order(run)
    fig = plt.figure(figsize=(13.0, 6.8), constrained_layout=True)
    gs = fig.add_gridspec(1, 7, width_ratios=[0.5, 0.5, 0.5, 0.06, 1.3, 1.3, 1.3])
    cmap = matplotlib.colormaps[RAINBOW].copy()
    cmap.set_bad("0.85")
    pc = None
    for i, k in enumerate([0, 3, 5]):
        quads, _, d = read(paths[k])
        x = need(d, "matrix_moisture", paths[k]) * 100.0
        ax = fig.add_subplot(gs[0, i])
        pc = PolyCollection(quads, array=x, cmap=cmap, edgecolors="face", linewidths=0.2,
                            norm=LogNorm(0.004, 0.06))
        ax.add_collection(pc)
        ax.set_xlim(0.0, 0.5)
        ax.set_ylim(0.0, 6.0)
        ax.set_aspect("equal")
        ax.set_xticks([0.0, 0.5])
        ax.set_title(f"{times_h[k]:g} h", fontsize=10)
        if i == 0:
            ax.set_ylabel("height (m)")
        else:
            ax.set_yticklabels([])
    cb = fig.colorbar(pc, cax=fig.add_subplot(gs[0, 3]), label="moisture of the sugar (%)")
    cb.minorticks_off()
    cb.set_ticks([0.005, 0.01, 0.02, 0.05])
    cb.set_ticklabels(["0.005", "0.01", "0.02", "0.05"])
    colors = plt.cm.viridis(np.linspace(0.0, 0.9, len(paths)))
    axm, axt, axr = (fig.add_subplot(gs[0, 4 + j]) for j in range(3))
    for path, t, col in zip(paths, times_h, colors):
        y, x = axis_profile(path, 0.25, "matrix_moisture")
        _, ts = axis_profile(path, 0.25, "matrix_temperature")
        _, yv = axis_profile(path, 0.25, "Y_H2O")
        _, tg = axis_profile(path, 0.25, "temperature")
        axm.plot(x * 100.0, y, color=col, lw=1.4, label=f"{t:g} h")
        axt.plot(ts - 273.15, y, color=col, lw=1.4)
        axr.plot(100.0 * relative_humidity(yv, tg), y, color=col, lw=1.4)
    axm.set_xlabel("moisture of the sugar (%)")
    axm.set_ylabel("height (m)")
    axm.legend(fontsize=8)
    axt.set_xlabel("sugar temperature (°C)")
    axr.set_xlabel("relative humidity of the air (%)")
    for a in (axm, axt, axr):
        a.set_ylim(0.0, 6.0)
    fig.suptitle("Conditioning silo: air at 20 °C and 60 % RH up through sugar at 40 °C with "
                 "0.05 % moisture (sucrose film), 0.02 m/s", fontsize=12)
    fig.savefig(os.path.join(out, "porous_sugar_silo.png"), dpi=110)
    plt.close(fig)


def batch_figure(out, run, region="layer", times_s=(20.0, 45.0, 70.0)):
    h = read_csv(os.path.join(run, "moisture.csv"))
    t = h["time"]
    xm = h[f"{region}_moisture"] * 100.0
    lo = h[f"{region}_moisture_min"] * 100.0
    hi = h[f"{region}_moisture_max"] * 100.0
    vap = h[f"{region}_vapour"]
    dry = 0.6 * 1588.0 * 0.1 * 0.2 * 0.01
    fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(13.0, 4.6), constrained_layout=True)
    a1.fill_between(t, lo, hi, color="#90cdf4", alpha=0.6, label="lowest to highest")
    a1.plot(t, xm, color="#2b6cb0", lw=1.8, label="mean")
    a1.set_xlim(0.0, 150.0)
    a1.set_xlabel("time (s)")
    a1.set_ylabel("moisture of the sugar (%)")
    a1.legend(fontsize=8.5)
    a1.set_title("drying curve", fontsize=10)
    rate = vap / dry * 1e3  # g water per kg sugar and s
    a2.plot(xm, rate, color="#c53030", lw=1.8)
    a2.set_xlabel("mean moisture (%)")
    a2.set_ylabel("drying rate (g/(kg s))")
    a2.invert_xaxis()
    a2.set_title("drying rate: constant period, falling period", fontsize=10)
    paths = fields_in_order(run)
    colors = ["#2b6cb0", "#d69e2e", "#c53030"]
    for path, tt, col in zip(paths, times_s, colors):
        y, x = axis_profile(path, 0.025, "matrix_moisture")
        bed = (y > 0.1) & (y < 0.3)
        a3.plot(x[bed] * 100.0, y[bed] * 100.0, color=col, lw=1.6, label=f"{tt:g} s")
    a3.set_xlabel("moisture of the sugar (%)")
    a3.set_ylabel("height in the layer (cm)")
    a3.legend(fontsize=8.5)
    a3.set_title("drying front", fontsize=10)
    fig.suptitle("A batch of wet sugar (1 %, 50 °C, 0.2 m) dried by air at 80 °C, 0.3 m/s",
                 fontsize=12)
    fig.savefig(os.path.join(out, "porous_sugar_batch_bed.png"), dpi=110)
    plt.close(fig)


def main():
    out, silo = sys.argv[1:3]
    os.makedirs(out, exist_ok=True)
    silo_figure(out, silo)
    if len(sys.argv) > 3:
        batch_figure(out, sys.argv[3])


if __name__ == "__main__":
    main()
