"""The laminar premixed hydrogen-air flames of stage H0 (gallery and recipe
of the hydrogen chemistry base: the Lund mechanisms, mixture-averaged
diffusion with the thermal diffusion of H and H2).

hydrogen_flame_structure.png: the stoichiometric flame (konnov-h2) at the
end of its run: the temperature and the H-atom mass fraction along the
tube as colour strips, then the temperature and the main species, and the
radicals on a log axis, against the distance from the flame (where the
temperature is 1200 K).
hydrogen_flame_speed.png: the burning velocity from the fuel consumption
over time, with the fuel left in the burnt gas taken off (the consumption
speed), for the stoichiometric flame with the measured value of
stoichiometric hydrogen and air at 298 K and 1 atm, and for the lean
flame at phi = 0.5.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.hydrogen_flames OUT_DIR STOICH_RUN LEAN_RUN

with the output directories of

    target/release/foehn flow examples/cases/flow/flame_hydrogen_air_konnov.toml --out output/h2
    target/release/foehn flow examples/cases/flow/flame_hydrogen_air_lean_konnov.toml --out output/h2lean
"""
import os
import sys
from itertools import pairwise

import matplotlib

matplotlib.use("Agg")
import h5py
import matplotlib.pyplot as plt
import numpy as np

from tools.plot.colormaps import RAINBOW

# measured burning velocity of stoichiometric H2-air, 298 K, 1 atm: the
# value and uncertainty of the experimental target fls_H2_1_5 compiled for
# FFCM-2 (Stanford; 29.59 % H2, 14.79 % O2, 55.62 % N2)
MEASURED = (2.1117, 0.1099)

# the fresh mixtures of the two cases: Y_H2, Y_O2 (N2 the rest), inlet
# temperature, tube section (m^2)
STOICH = (0.02853, 0.2264, 298.0, 4.0e-10)
LEAN = (0.014460, 0.22955, 298.0, 4.0e-10)

W = {"H2": 2.01588e-3, "O2": 31.9988e-3, "N2": 28.0134e-3}


def fields(run):
    """Cell centres along x and the cell data, sorted by x."""
    with h5py.File(os.path.join(run, "fields.vtkhdf"), "r") as f:
        v = f["VTKHDF"]
        g = v["internal"] if "internal" in v else v
        pts = g["Points"][:]
        conn = g["Connectivity"][:]
        off = g["Offsets"][:]
        data = {k: g["CellData"][k][:] for k in g["CellData"]}
    x = np.array([pts[conn[a:b], 0].mean() for a, b in pairwise(off)])
    o = np.argsort(x)
    return x[o], {k: v[o] for k, v in data.items() if v.ndim == 1}


def speed(run, mix):
    """Time and consumption speed S_c = -m_F/(rho_u (Y_F,u - Y_F,b) A) of
    every step, Y_F,b the fuel fraction of the last cell at the end."""
    y_f, y_o, t_u, area = mix
    with open(os.path.join(run, "chemistry.csv")) as f:
        rows = [l for l in f if not l.startswith("#")]
    head = rows[0].strip().split(",")
    v = np.array([[float(s) for s in l.split(",")] for l in rows[1:]])
    t = v[:, head.index("time")]
    m = -v[:, head.index("production_H2")]
    w = 1.0 / (y_f / W["H2"] + y_o / W["O2"] + (1 - y_f - y_o) / W["N2"])
    rho = 101325.0 * w / (8.314462618 * t_u)
    _, d = fields(run)
    y_b = max(float(d["Y_H2"][-1]), 0.0)
    return t, m / (rho * (y_f - y_b) * area), y_b


def strips(fig, gs, s, d, xlim):
    for row, (key, label, scale, fmt) in enumerate(
        [("temperature", "T (K)", 1.0, "{:.0f}"), ("Y_H", "Y_H (‰)", 1e3, "{:.2f}")]
    ):
        a = fig.add_subplot(gs[row, :])
        v = d[key] * scale
        a.pcolormesh(s, [0, 1], np.vstack([v, v]), cmap=RAINBOW, shading="nearest")
        a.set_xlim(*xlim)
        a.set_yticks([])
        a.set_xticks([])
        a.text(
            xlim[0] + 0.03, 0.5, f"{label}: {fmt.format(max(v.min(), 0.0))} to {fmt.format(v.max())}",
            va="center", color="white", fontsize=9,
        )


def structure(out, run):
    x, d = fields(run)
    t = d["temperature"]
    x0 = np.interp(1200.0, t, x)
    s = (x - x0) * 1e3
    xlim = (-1.0, 1.5)
    fig = plt.figure(figsize=(12.0, 6.6))
    gs = fig.add_gridspec(4, 2, height_ratios=[0.32, 0.32, 0.12, 3.0], hspace=0.08, wspace=0.42)
    strips(fig, gs, s, d, xlim)
    a = fig.add_subplot(gs[3, 0])
    b = a.twinx()
    for k, c in [("H2", "#17a2b8"), ("O2", "#2e8b57"), ("H2O", "#d9661f")]:
        a.plot(s, d[f"Y_{k}"], color=c, lw=1.8, label=k)
    b.plot(s, t, color="black", lw=2.2, ls="--", label="T")
    a.set_xlim(*xlim)
    a.set_xlabel("distance from the 1200 K point (mm)")
    a.set_ylabel("mass fraction")
    b.set_ylabel("temperature (K)")
    a.legend(loc="center left", fontsize=8, frameon=False)
    b.legend(loc="center right", fontsize=8, frameon=False)
    a.set_title("konnov-h2: temperature and main species", fontsize=10)
    a = fig.add_subplot(gs[3, 1])
    for k, c in [("OH", "#d62728"), ("H", "#1f77b4"), ("O", "#2ca02c"),
                 ("HO2", "#ff7f0e"), ("H2O2", "#9467bd"), ("O3", "#8c564b")]:
        a.semilogy(s, np.maximum(d[f"Y_{k}"], 1e-14), color=c, lw=1.6, label=k)
    a.set_xlim(*xlim)
    a.set_ylim(1e-9, 3e-2)
    a.set_xlabel("distance from the 1200 K point (mm)")
    a.set_ylabel("mass fraction")
    a.legend(loc="lower right", fontsize=8, ncol=2, frameon=False)
    a.set_title("radicals: H and HO2 run ahead into the fresh gas", fontsize=10)
    p = os.path.join(out, "hydrogen_flame_structure.png")
    fig.savefig(p, dpi=100, bbox_inches="tight")
    print(p)


def history(out, stoich, lean):
    fig, (a, b) = plt.subplots(1, 2, figsize=(12.0, 4.6))
    m, sd = MEASURED
    a.axhspan(m - sd, m + sd, color="#999999", alpha=0.3, lw=0)
    a.axhline(m, color="#555555", lw=1.2, ls="--", label=f"measured {m:.2f} ± {sd:.2f} m/s")
    t, v, yb = speed(stoich, STOICH)
    a.plot(t * 1e3, v, color="#c0392b", lw=1.8,
           label=f"phi = 1.0, consumption speed (Y_H2 burnt {yb:.4f})")
    a.set_xlabel("time (ms)")
    a.set_ylabel("burning velocity (m/s)")
    a.set_ylim(0.0, 2.6)
    a.legend(loc="lower right", fontsize=9, frameon=False)
    a.set_title("stoichiometric hydrogen and air", fontsize=10)
    t, v, _ = speed(lean, LEAN)
    b.plot(t * 1e3, v, color="#1f4e9c", lw=1.8, label="phi = 0.5")
    b.set_xlabel("time (ms)")
    b.set_ylabel("burning velocity (m/s)")
    b.set_ylim(0.0, 1.0)
    b.legend(loc="lower right", fontsize=9, frameon=False)
    b.set_title("lean hydrogen and air", fontsize=10)
    p = os.path.join(out, "hydrogen_flame_speed.png")
    fig.savefig(p, dpi=100, bbox_inches="tight")
    print(p)


def main(argv):
    if len(argv) != 3:
        print(__doc__)
        return 2
    out, stoich, lean = argv
    os.makedirs(out, exist_ok=True)
    structure(out, stoich)
    history(out, stoich, lean)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
