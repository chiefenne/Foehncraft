"""The hydrogen flamelet tables of stage H2 (gallery and recipe of the
flamelet tables).

hydrogen_table_flamelets.png: left, the diffusion table of the DLR H3 fuel
(50 % H2, 50 % N2 against air): the temperature over the mixture fraction
along the normalised progress c, from the burnt flamelet of 10 1/s (c = 1)
through those of higher strain up to extinction to the mixing line
(c = 0); right, the premixed table: the laminar burning speed of
hydrogen-air over the equivalence ratio, of the detailed flamelets and of
the flame of the progress variable alone with the table (the check of the
table), with the measured stoichiometric band.
hydrogen_table_jet.png: the turbulent DLR H3 jet flame with the diffusion
table, steady RANS, mirrored about the axis: temperature, OH mass fraction
and the mixture fraction with its stoichiometric line.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.hydrogen_tables OUT_DIR WORK

where WORK holds the folders table_hydrogen_nitrogen_konnov/,
table_hydrogen_premixed_konnov/ (the tables, `foehn chemistry table ...
--output WORK/<name>/table.json`) and jet_flame_hydrogen_table/ (the run,
`foehn flow examples/cases/flow/jet_flame_hydrogen_table.toml --out
WORK/jet_flame_hydrogen_table`), as tools/check/hydrogen_tables.py leaves
them in target/hydrogen-tables-check.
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

D = 0.008  # the fuel tube of the DLR H3 burner (m)


def load(folder):
    """The header and the values of a table: values as an array with the
    axes and the variables as its dimensions."""
    with open(os.path.join(folder, "table.json")) as f:
        head = json.load(f)
    shape = [len(a["values"]) for a in head["axes"]] + [len(head["variables"])]
    data = np.fromfile(os.path.join(folder, head["data"]), dtype="<f8").reshape(shape)
    return head, data


def flamelets(out, work):
    head, data = load(os.path.join(work, "table_hydrogen_nitrogen_konnov"))
    z = np.array(head["axes"][0]["values"])
    t = head["variables"].index("temperature")
    zst = head["stoichiometric_mixture_fraction"]
    rows = sorted(head["flamelets"], key=lambda f: f["strain_rate"])
    c = np.array(head["axes"][2]["values"])
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12.0, 4.8), constrained_layout=True)
    # the table along its progress axis: c = 0 is the mixing line, c = 1
    # the burnt flamelet of the lowest strain rate; the flamelets of higher
    # strain up to extinction fill the c between
    cmap = plt.get_cmap(RAINBOW)
    levels = [1.0, 0.9, 0.8, 0.6, 0.4, 0.2]
    for k, lev in enumerate(levels):
        i = int(np.argmin(np.abs(c - lev)))
        ax.plot(z, data[:, 0, i, 0, 0, t], color=cmap(1.0 - k / len(levels)), lw=1.8, label=f"c = {c[i]:.2f}")
    ax.plot(z, data[:, 0, 0, 0, 0, t], color="0.4", lw=1.2, ls="--", label="c = 0, mixing")
    ax.axvline(zst, color="0.3", lw=0.8, ls=":")
    ax.text(zst + 0.01, 320.0, f"Z_st = {zst:.3f}", fontsize=9)
    ax.set_xlabel("mixture fraction Z")
    ax.set_ylabel("temperature (K)")
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(250.0, 2100.0)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="upper right", title="normalised progress", title_fontsize=8)
    ax.set_title(
        f"Diffusion table, 50 % H2 + 50 % N2 against air: {len(rows)} flamelets, "
        f"{rows[0]['strain_rate']:.0f} to {rows[-1]['strain_rate']:.0f} 1/s (extinction)",
        fontsize=11,
    )
    ph, _ = load(os.path.join(work, "table_hydrogen_premixed_konnov"))
    rows = sorted(ph["flamelets"], key=lambda f: f["equivalence_ratio"])
    phi = [f["equivalence_ratio"] for f in rows]
    bx.plot(phi, [f["speed"] for f in rows], "o-", color="tab:red", lw=2, label="detailed flamelets (konnov-h2)")
    bx.plot(phi, [f["fgm_speed"] for f in rows], "x", color="tab:blue", ms=9, mew=2, label="flame of C alone with the table")
    bx.errorbar([1.0], [2.11], yerr=[0.11], fmt="s", color="0.2", capsize=4, label="measured at phi 1 (2.11 +- 0.11 m/s)")
    bx.set_xlabel("equivalence ratio phi")
    bx.set_ylabel("laminar burning speed (m/s)")
    bx.set_xlim(0.0, 3.2)
    bx.set_ylim(0.0, 3.2)
    bx.grid(alpha=0.3)
    bx.legend(fontsize=8, loc="lower right")
    worst = max(abs(f["fgm_speed"] / f["speed"] - 1.0) for f in rows)
    bx.set_title(f"Premixed table (FGM), hydrogen-air, 298 K: check within {100 * worst:.2f} %", fontsize=11)
    path = os.path.join(out, "hydrogen_table_flamelets.png")
    fig.savefig(path, dpi=100)
    plt.close(fig)
    print(path)


def jet(out, work):
    run = os.path.join(work, "jet_flame_hydrogen_table")
    head, _ = load(os.path.join(work, "table_hydrogen_nitrogen_konnov"))
    zst = head["stoichiometric_mixture_fraction"]
    x, r, d = cells(run)
    keep = x < 70.0 * D
    x, r = x[keep], r[keep]
    d = {k: v[keep] for k, v in d.items() if v.ndim == 1}
    X = np.concatenate([x, x]) / D
    R = np.concatenate([r, -r]) / D
    tri = mtri.Triangulation(X, R)
    xy = np.c_[X, R][tri.triangles]
    span = np.ptp(xy, axis=1).max(axis=1)
    tri.set_mask(span > 3.0)
    fig = plt.figure(figsize=(12.0, 9.0), constrained_layout=True)
    gs = fig.add_gridspec(3, 1)
    panels = [
        ("temperature", 1.0, RAINBOW, "temperature (K)"),
        ("Y_OH", 1e3, "inferno", "OH mass fraction (1e-3)"),
        ("mixture_fraction", 1.0, "viridis", "mixture fraction Z (-)"),
    ]
    for i, (k, s, cmap, label) in enumerate(panels):
        ax = fig.add_subplot(gs[i])
        v = np.clip(np.concatenate([d[k], d[k]]) * s, 0.0, None)
        tc = ax.tripcolor(tri, v, shading="gouraud", cmap=cmap)
        fig.colorbar(tc, ax=ax, label=label, shrink=0.9, pad=0.01)
        if k == "mixture_fraction":
            ax.tricontour(tri, v, levels=[zst], colors="w", linewidths=1.2)
        ax.set_xlim(0.0, 70.0)
        ax.set_ylim(-8.0, 8.0)
        ax.set_aspect("equal")
        ax.set_ylabel("r/D")
        if i == 2:
            ax.set_xlabel(f"x/D (D = 8 mm); white: Z_st = {zst:.3f}")
        if i == 0:
            ax.set_title(
                "DLR H3 jet flame (50 % H2 + 50 % N2, 34.8 m/s, Re 10 000), steady RANS, k-epsilon, "
                "diffusion flamelet table with beta PDFs; mirrored about the axis",
                fontsize=11,
            )
    path = os.path.join(out, "hydrogen_table_jet.png")
    fig.savefig(path, dpi=100)
    plt.close(fig)
    print(path)


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(2)
    out, work = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    flamelets(out, work)
    jet(out, work)


if __name__ == "__main__":
    main()
