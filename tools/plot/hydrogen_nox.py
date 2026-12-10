"""Nitric oxide of the DLR H3 hydrogen jet flame (stage H4: gallery and
recipe of the NO transport equation with a flamelet table).

hydrogen_nox_jet.png: the steady RANS flame with the konnov-nh3 diffusion
table, mirrored about the axis: above the axis the NO carried by its own
transport equation (production and destruction from the table, Ihme &
Pitsch 2008), below it the NO read straight from the table (the
flamelets' steady value), both in ppm by volume (wet), with the
stoichiometric line of the mixture fraction; below, the two along the
axis with the temperature.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.hydrogen_nox OUT_DIR WORK

where WORK holds the run folder jet_flame_hydrogen_nox_table/ (`foehn flow
examples/cases/flow/jet_flame_hydrogen_nox_table.toml --out
WORK/jet_flame_hydrogen_nox_table`), as tools/check/hydrogen_nox.py leaves
it in target/hydrogen-nox-check.
"""
import os
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

from tools.plot.colormaps import RAINBOW
from tools.plot.species_fields import cells, line

D_H3 = 0.008  # the fuel tube of the DLR H3 burner (m)
Z_ST = 0.304  # the stoichiometric mixture fraction of the DLR H3 fuel with air
Y_H2_FUEL = 0.06713  # the hydrogen mass fraction of the DLR H3 fuel
ATOMIC = {"H": 1.00794, "N": 14.0067, "O": 15.9994, "AR": 39.948}
W_NO = ATOMIC["N"] + ATOMIC["O"]


def molar_mass(species):
    """The molar mass (g/mol) of a species name of the mechanism (a
    leading lower-case isomer mark such as the t of tHNNH is no element)."""
    if species.upper() == "AR":
        return ATOMIC["AR"]
    formula = re.sub("^[a-z]+", "", species)
    w = 0.0
    for el, n in re.findall("([A-Z])([0-9]*)", formula):
        w += ATOMIC[el] * (int(n) if n else 1)
    return w


def mixture_molar_mass(data, closure="N2"):
    """W of every cell (g/mol) from its mass fractions; the closure species
    (the last of the case's list, N2) is not written: it is 1 − Σ Y."""
    fractions = {k[2:]: v for k, v in data.items() if k.startswith("Y_") and v.ndim == 1}
    if closure not in fractions:
        fractions[closure] = np.clip(1.0 - sum(fractions.values()), 0.0, 1.0)
    inv = sum(v / molar_mass(k) for k, v in fractions.items())
    return 1.0 / inv


def ppm(y_no, w_mix):
    """Mole fraction of NO in ppm from its mass fraction."""
    return 1e6 * y_no * w_mix / W_NO


def emission_index(run):
    """EI_NO (g NO per kg H2) through the last column of cells: the NO
    flux over the hydrogen flux, the hydrogen from the mixture fraction
    (which carries the fuel), both weighted by the radius."""
    x, r, d = cells(run)
    last = x >= x.max() - 1e-9
    w = d["density"][last] * d["velocity_x"][last] * r[last]
    no = np.sum(w * d["nitric_oxide"][last])
    h2 = np.sum(w * d["mixture_fraction"][last]) * Y_H2_FUEL
    return 1e3 * no / h2


def nox_jet(out, work):
    run = os.path.join(work, "jet_flame_hydrogen_nox_table")
    x, r, d = cells(run)
    w = mixture_molar_mass(d)
    carried = ppm(d["nitric_oxide"], w)
    direct = ppm(d["Y_NO"], w)
    keep = x < 100.0 * D_H3
    X = np.concatenate([x[keep], x[keep]]) / D_H3
    R = np.concatenate([r[keep], -r[keep]]) / D_H3
    V = np.concatenate([carried[keep], direct[keep]])
    Z = np.concatenate([d["mixture_fraction"][keep]] * 2)
    tri = mtri.Triangulation(X, R)
    xy = np.c_[X, R][tri.triangles]
    span = np.ptp(xy, axis=1).max(axis=1)
    tri.set_mask(span > 4.0)
    ei = emission_index(run)
    fig = plt.figure(figsize=(12.0, 7.6), constrained_layout=True)
    gs = fig.add_gridspec(2, 1, height_ratios=[1.25, 1.0])
    ax = fig.add_subplot(gs[0])
    top = float(np.percentile(V, 99.9))
    tc = ax.tripcolor(tri, np.clip(V, 0.0, None), shading="gouraud", cmap=RAINBOW, vmin=0.0, vmax=top)
    ax.tricontour(tri, Z, levels=[Z_ST], colors="w", linewidths=1.0)
    fig.colorbar(tc, ax=ax, label="NO (ppm by volume, wet)", shrink=0.9, pad=0.01)
    ax.axhline(0.0, color="k", lw=0.6)
    ax.text(2.0, 9.0, "NO carried by its own equation", color="w", fontsize=10)
    ax.text(2.0, -10.5, "NO read from the table (flamelets)", color="w", fontsize=10)
    ax.set_xlim(0.0, 100.0)
    ax.set_ylim(-12.0, 12.0)
    ax.set_aspect("equal")
    ax.set_ylabel("r/D")
    ax.set_title(
        "DLR H3 jet flame (50 % H2, 50 % N2, Re 10 000), steady RANS with the konnov-nh3 diffusion table: "
        f"EI_NO {ei:.2f} g/kg H2",
        fontsize=11,
    )
    bx = fig.add_subplot(gs[1])
    a = line(run, "axis")
    wa = mixture_molar_mass(a)
    bx.plot(a["x"] / D_H3, ppm(a["nitric_oxide"], wa), color="#1f4e9c", lw=2.0, label="NO, transported")
    bx.plot(a["x"] / D_H3, ppm(a["Y_NO"], wa), color="#d62728", lw=1.6, ls="--", label="NO, read from the table")
    bx.set_xlabel("x/D on the axis (D = 8 mm)")
    bx.set_ylabel("NO (ppm)")
    bx.set_xlim(0.0, 100.0)
    bx.grid(alpha=0.3)
    cx = bx.twinx()
    cx.plot(a["x"] / D_H3, a["temperature"], color="#ff9f1c", lw=1.4, label="temperature")
    cx.set_ylabel("temperature (K)")
    cx.set_ylim(250.0, 2200.0)
    lines = bx.get_legend_handles_labels()
    more = cx.get_legend_handles_labels()
    bx.legend(lines[0] + more[0], lines[1] + more[1], fontsize=9, loc="upper left")
    path = os.path.join(out, "hydrogen_nox_jet.png")
    fig.savefig(path, dpi=100)
    plt.close(fig)
    print(path)


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(2)
    out, work = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    nox_jet(out, work)


if __name__ == "__main__":
    main()
