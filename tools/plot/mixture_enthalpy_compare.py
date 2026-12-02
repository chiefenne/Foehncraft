"""The energy equation of a mixture in h_s(T, Y) against the temperature
form alone (gallery and recipe 387e): the temperature of the piloted jet
flame with the eddy dissipation model along the axis and across the jet
at x/D = 15, 30 and 45, from two runs of jet_flame_edm_wd2.toml.

    pip install matplotlib
    python3 -m tools.plot.mixture_enthalpy_compare OUT_DIR H_RUN T_RUN [NAME]

with the output directories of

    target/release/foehn flow examples/cases/flow/jet_flame_edm_wd2.toml --out output/jet_flame_edm
    target/release/foehn flow examples/cases/flow/jet_flame_edm_wd2.toml --out output/jet_flame_edm_t --set energy.mixture_enthalpy=false

The figure is NAME (default mixture_enthalpy_jet_flame.png). Each run's
first-law imbalance (balance.csv, last row) is in the legend. A second
figure, mixture_enthalpy_jet_flame_fields.png, shows the temperature
field of both runs (h_s form above the axis, temperature form below) and
their difference.
"""
import csv
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

from tools.plot.colormaps import RAINBOW
from tools.plot.species_fields import cells

D = 0.0072
LINES = [("x15D", "x/D = 15", "#2f6fd0"), ("x30D", "x/D = 30", "#2e9a5a"), ("x45D", "x/D = 45", "#d0452f")]


def line(run, name):
    path = os.path.join(run, f"line_{name}.csv")
    if not os.path.exists(path):
        sys.exit(f"{path} is missing: run the case with its [output] lines")
    rows = list(csv.DictReader(l for l in open(path) if not l.startswith("#")))
    if "temperature" not in rows[0]:
        sys.exit(f"{path} has no `temperature`; it has: {', '.join(rows[0])}")
    return rows


def imbalance(run):
    rows = [l for l in open(os.path.join(run, "balance.csv")) if not l.startswith("#")]
    head = rows[0].strip().split(",")
    last = rows[-1].strip().split(",")
    return float(last[head.index("first_law_relative")])


def field_figure(out, h_run, t_run):
    xh, rh, dh = cells(h_run)
    xt, rt, dt = cells(t_run)
    for k, d in (("h_s run", dh), ("T run", dt)):
        if "temperature" not in d:
            sys.exit(f"the {k} has no `temperature` field; it has: {', '.join(d)}")
    keep = xh < 0.45
    x, r = xh[keep] / D, rh[keep] / D
    th, tt = dh["temperature"][keep], dt["temperature"][keep]
    X = np.concatenate([x, x])
    R = np.concatenate([r, -r])
    tri = mtri.Triangulation(X, R)
    xy = np.c_[X, R][tri.triangles]
    tri.set_mask(np.ptp(xy, axis=1).max(axis=1) > 3.0)
    fig, (a, b) = plt.subplots(2, 1, figsize=(12.0, 6.4), constrained_layout=True)
    tc = a.tripcolor(tri, np.concatenate([th, tt]), shading="gouraud", cmap=RAINBOW)
    fig.colorbar(tc, ax=a, label="temperature (K)", shrink=0.9, pad=0.01)
    a.set_title("temperature: h_s(T, Y) form above the axis, temperature form alone below", fontsize=11)
    dv = th - tt
    lim = max(abs(dv.min()), abs(dv.max()))
    tc = b.tripcolor(tri, np.concatenate([dv, dv]), shading="gouraud", cmap="RdBu_r", vmin=-lim, vmax=lim)
    fig.colorbar(tc, ax=b, label="T(h_s form) − T(T form) (K)", shrink=0.9, pad=0.01)
    b.set_title("difference, mirrored", fontsize=11)
    for ax in (a, b):
        ax.set_xlim(0.0, 62.0)
        ax.set_ylim(-6.0, 6.0)
        ax.set_aspect("equal")
        ax.set_ylabel("r/D")
    b.set_xlabel("x/D (D = 7.2 mm)")
    path = os.path.join(out, "mixture_enthalpy_jet_flame_fields.png")
    fig.savefig(path, dpi=100)
    plt.close(fig)
    print(path)


def main():
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    out, h_run, t_run = sys.argv[1:4]
    name = sys.argv[4] if len(sys.argv) > 4 else "mixture_enthalpy_jet_flame.png"
    fig, (ax, ar) = plt.subplots(1, 2, figsize=(12, 4.8))
    lab = {
        h_run: f"h_s(T, Y) form (imbalance {100 * imbalance(h_run):.2f} %)",
        t_run: f"temperature form alone ({100 * imbalance(t_run):.2f} %)",
    }
    for run, ls in ((h_run, "-"), (t_run, "--")):
        rows = line(run, "axis")
        x = [float(r["x"]) / D for r in rows]
        t = [float(r["temperature"]) for r in rows]
        ax.plot(x, t, ls, color="#c2410c" if ls == "-" else "#555555", lw=2, label=lab[run])
        i = max(range(len(t)), key=t.__getitem__)
        ax.annotate(f"{t[i]:.0f} K", (x[i], t[i]), textcoords="offset points", xytext=(-40, 6 if ls == "-" else -16))
        for key, txt, col in LINES:
            rr = line(run, key)
            r = [float(v["y"]) / D for v in rr]
            tt = [float(v["temperature"]) for v in rr]
            ar.plot(r, tt, ls, color=col, lw=2, label=txt if ls == "-" else None)
    ax.set_xlabel("x/D")
    ax.set_ylabel("temperature (K)")
    ax.set_title("along the axis")
    ax.legend(loc="upper left", fontsize=9)
    ar.set_xlabel("r/D")
    ar.set_title("across the jet (solid: h_s form, dashed: T form)")
    ar.legend(fontsize=9)
    for a in (ax, ar):
        a.grid(alpha=0.3)
    fig.tight_layout()
    os.makedirs(out, exist_ok=True)
    fig.savefig(os.path.join(out, name), dpi=110)
    print(os.path.join(out, name))
    field_figure(out, h_run, t_run)


if __name__ == "__main__":
    main()
