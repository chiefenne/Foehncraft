"""Flamelet tables with heat-loss levels (stages F1, F2; gallery and
recipe flamelet-heat-loss-f1).

flamelet_heat_loss_levels.png: the premixed table of the stoichiometric
ammonia-hydrogen blend (60/40 by volume) at its heat-loss levels: the
temperature, the source of the progress variable and the production of NO
over the normalised progress c, one line per level eta (the states of
burner-stabilised flamelets, past the coolest one frozen with the sources
faded to zero at eta = 1), and the laminar
speeds of the ammonia flamelets against the measured ones.
slot_flame_ammonia_hydrogen_cooled.png: the laminar slot flame of the
blend beside the water-cooled wall, mirrored about its symmetry plane:
temperature, heat-loss level and NO.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.flamelet_heat_loss OUT_DIR TABLE_JSON SLOT_RUN [FLAMELETS_JSON]

with TABLE_JSON the header of
examples/cases/chemistry/table_ammonia_hydrogen_heat_loss_konnov.toml's
table, SLOT_RUN the output folder of
examples/cases/flow/slot_flame_ammonia_hydrogen_cooled_wall.toml and
FLAMELETS_JSON (optional) a JSON file {"ammonia": S_L, "blend": S_L} of
the two ammonia flamelets (m/s), as tools/check/flamelet_heat_loss.py
writes it. A field the run does not hold is listed with the fields it
has.
"""
import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

from tools.plot.colormaps import RAINBOW
from tools.plot.species_fields import cells

#: Measured laminar speeds at phi 1, 298 K, 1 atm (m/s): ammonia-air 6 to
#: 7 cm/s and the 40 % hydrogen blend about 35 cm/s, as gathered in the
#: review of laminar burning velocities of ammonia flames, Energies 18
#: (2025) 6000 (CC BY).
MEASURED = {"ammonia": (0.06, 0.07), "blend": (0.35, 0.35)}
#: The molar mass of NO and of the burnt blend (for ppm), kg/mol.
W_NO = 0.030006


def table(path):
    """Header, axes and the values as an array [Z][Sz][c][Sc][Ka][eta][var]."""
    h = json.load(open(path))
    shape = [len(a["values"]) for a in h["axes"]] + [len(h["variables"])]
    data = np.fromfile(os.path.join(os.path.dirname(path), h["data"]), dtype="<f8").reshape(shape)
    return h, data


def levels_picture(out, table_json, speeds):
    h, d = table(table_json)
    var = h["variables"]
    z = np.array(h["axes"][0]["values"])
    c = np.array(h["axes"][2]["values"])
    eta = np.array(h["axes"][5]["values"])
    # the stoichiometric flamelet's Z
    iz = int(np.argmin(np.abs(z - h["stoichiometric_mixture_fraction"])))
    s = d[iz, 0, :, 0, 0, :, :]
    fig, axes = plt.subplots(2, 2, figsize=(10.0, 7.6), constrained_layout=True)
    colors = plt.get_cmap(RAINBOW)(np.linspace(0.0, 1.0, len(eta)))
    panels = [
        (axes[0, 0], "temperature", 1.0, "T (K)", "temperature"),
        (axes[0, 1], "progress_source", 1.0, "ω̇_C (kg/(m³ s))", "source of C = Y_H2O"),
        (axes[1, 0], "production_NO", 1.0, "ω̇⁺_NO (kg/(m³ s))", "production of NO"),
    ]
    for ax, name, scale, label, title in panels:
        if name not in var:
            raise SystemExit(f"the table has no `{name}`; it has: {', '.join(var)}")
        v = var.index(name)
        for ie, e in enumerate(eta):
            ax.plot(c, s[:, ie, v] * scale, color=colors[ie], lw=1.8, label=f"η = {e:g}")
        ax.set_xlabel("normalised progress c (-)")
        ax.set_ylabel(label)
        ax.set_title(title, fontsize=11)
        ax.grid(alpha=0.3)
    axes[0, 0].legend(fontsize=8, ncol=2, loc="upper left")
    ax = axes[1, 1]
    names = [("ammonia", "NH₃–air"), ("blend", "60 % NH₃, 40 % H₂")]
    for i, (k, lab) in enumerate(names):
        lo, hi = MEASURED[k]
        ax.errorbar(i - 0.12, 0.5 * (lo + hi) * 100, yerr=[[0.5 * (hi - lo) * 100 + (0 if hi > lo else 0)]],
                    fmt="s", color="0.25", ms=8, capsize=5, label="measured" if i == 0 else None)
        if speeds and k in speeds:
            ax.plot(i + 0.12, speeds[k] * 100, "o", color="#ff6d00", ms=9, label="konnov-nh3 flamelet" if i == 0 else None)
    ax.set_xticks([0, 1], [n[1] for n in names])
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylabel("laminar speed at φ = 1 (cm/s)")
    ax.set_title("laminar speeds, 298 K, 1 atm", fontsize=11)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=9, loc="upper left")
    fig.suptitle(
        "Premixed table of the stoichiometric ammonia–hydrogen blend at its heat-loss levels\n"
        "levels η from burner-stabilised flamelets; past the coolest one the sources fade to zero at η = 1",
        fontsize=12,
    )
    path = os.path.join(out, "flamelet_heat_loss_levels.png")
    fig.savefig(path, dpi=110)
    plt.close(fig)
    return path


def mirrored(run):
    x, y, d = cells(run)
    X = np.concatenate([x, x]) * 1000.0
    Y = np.concatenate([y, -y]) * 1000.0
    tri = mtri.Triangulation(X, Y)
    xy = np.c_[X, Y][tri.triangles]
    tri.set_mask(np.ptp(xy, axis=1).max(axis=1) > 1.5)
    return tri, {k: np.concatenate([v, v]) for k, v in d.items() if v.ndim == 1}


def slot_picture(out, run):
    tri, d = mirrored(run)
    need = ["temperature", "heat_loss_level", "nitric_oxide", "progress"]
    missing = [k for k in need if k not in d]
    if missing:
        raise SystemExit(f"the run has no {', '.join(missing)}; it has: {', '.join(sorted(d))}")
    # NO in ppm by volume of the local mixture: X = Y W/W_NO with W from ρ
    # = p W/(R T)
    w_mix = d["density"] * 8.314462618 * d["temperature"] / 101325.0
    no_ppm = d["nitric_oxide"] * w_mix / W_NO * 1e6
    # the level means nothing in the fresh gas (its levels span no
    # enthalpy): shown only where the gas has begun to burn
    c = d["progress"] / d["progress"].max()
    eta = np.where(c > 0.05, d["heat_loss_level"], np.nan)
    fig, axes = plt.subplots(3, 1, figsize=(8.6, 12.0), constrained_layout=True)
    panels = [
        (d["temperature"], "inferno", "T (K)", "temperature"),
        (eta, RAINBOW, "η (-)", "heat-loss level the cells read the table at (grey: fresh gas, c < 0.05)"),
        (no_ppm, RAINBOW, "NO (ppm)", "NO, carried by its own equation (fuel NO of the ammonia)"),
    ]
    for ax, (v, cmap, label, title) in zip(axes, panels):
        t = tri
        if np.isnan(v).any():
            t = mtri.Triangulation(tri.x, tri.y, tri.triangles, mask=tri.mask | np.isnan(v)[tri.triangles].any(axis=1))
            v = np.nan_to_num(v)
            ax.set_facecolor("0.75")
        cf = ax.tricontourf(t, v, 41, cmap=cmap)
        fig.colorbar(cf, ax=ax, label=label, shrink=0.92, pad=0.01)
        ax.tricontour(tri, d["progress"] / d["progress"].max(), [0.5], colors=["white"], linewidths=1.2)
        ax.set_title(title, fontsize=11)
        ax.set_aspect("equal")
        ax.set_xlim(0.0, 30.0)
        ax.set_ylim(-8.0, 8.0)
        ax.set_ylabel("y (mm)")
        # the burner and the cooled walls
        ax.plot([0, 0], [-3.0, 3.0], color="#40c4ff", lw=4, solid_capstyle="butt")
        for sgn in (1, -1):
            ax.plot([0, 0], sorted([sgn * 3.0, sgn * 3.5]), color="0.6", lw=4, solid_capstyle="butt")
            ax.plot([0, 0], sorted([sgn * 3.5, sgn * 8.0]), color="#ffab40", lw=4, solid_capstyle="butt")
            ax.plot([0, 30], [sgn * 8.0, sgn * 8.0], color="#2979ff", lw=5)
    axes[-1].set_xlabel("x (mm)")
    fig.suptitle(
        "Laminar slot flame of 60 % NH₃ and 40 % H₂ in air, φ = 1, beside walls at 350 K\n"
        "premixed flamelet table with heat-loss levels; white: c = 0.5",
        fontsize=12,
    )
    path = os.path.join(out, "slot_flame_ammonia_hydrogen_cooled.png")
    fig.savefig(path, dpi=110)
    plt.close(fig)
    return path


def main():
    if len(sys.argv) not in (4, 5):
        print(__doc__)
        sys.exit(2)
    out, table_json, run = sys.argv[1:4]
    speeds = json.load(open(sys.argv[4])) if len(sys.argv) == 5 else None
    os.makedirs(out, exist_ok=True)
    print(levels_picture(out, table_json, speeds))
    print(slot_picture(out, run))


if __name__ == "__main__":
    main()
