"""The turbulent hydrogen jet flames of stage H3 (gallery and recipe of the
partially stirred reactor and the local EDC constants).

hydrogen_jet_closures.png: the DLR H3 jet flame (50 % H2, 50 % N2 into
air) with four closures of the turbulence-chemistry interaction on one
mesh and one turbulence model: the unity-Lewis flamelet table of stage
H2, the eddy dissipation concept with the standard and with the local
constants, and the partially stirred reactor; left the temperature along
the axis, right across the flame at x/D = 20.
hydrogen_lifted_flame.png: the lifted hydrogen flame of Cabra et al. in a
vitiated coflow with the partially stirred reactor, mirrored about the
axis: temperature and OH mass fraction, the computed lift-off height (the
first axial position where Y_OH reaches 2e-4) and the measured one
(about 10 jet diameters).

    pip install matplotlib h5py numpy
    python3 -m tools.plot.hydrogen_jets OUT_DIR WORK

where WORK holds the run folders jet_flame_hydrogen_table/,
jet_flame_hydrogen_edc/, jet_flame_hydrogen_edc_local/,
jet_flame_hydrogen_pasr/ and lifted_flame_hydrogen_cabra_pasr/ (`foehn flow
examples/cases/flow/<case>.toml --out WORK/<case>`; the local constants
with `--set chemistry.edc.constants="local" --set chemistry.relaxation=0.1`), as
tools/check/hydrogen_jets.py leaves them in target/hydrogen-jets-check. A
missing run is left out of the first picture.
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

from tools.plot.colormaps import RAINBOW
from tools.plot.species_fields import cells, line

D_H3 = 0.008  # the fuel tube of the DLR H3 burner (m)
D_CABRA = 0.00457  # the fuel tube of the Cabra burner (m)
OH_LIFT = 2e-4  # the OH mass fraction that marks the flame base
LIFT_MEASURED = 10.0  # the lift-off height of Cabra et al., in jet diameters
T_EQUILIBRIUM = 2026.0  # the hottest equilibrium of the DLR H3 fuel with air (phi 1)

CLOSURES = [
    ("jet_flame_hydrogen_table", "flamelet table (H2)", "#1f4e9c", "-"),
    ("jet_flame_hydrogen_edc", "EDC, standard constants", "#d62728", "-"),
    ("jet_flame_hydrogen_edc_local", "EDC, local constants", "#ff9f1c", "--"),
    ("jet_flame_hydrogen_pasr", "PaSR, C_mix 0.1", "#2ca02c", "-"),
]


def lift_off(run, d):
    """The lift-off height in jet diameters: the smallest x of a cell whose
    OH mass fraction reaches OH_LIFT (inf without one)."""
    x, _, data = cells(run)
    hot = data["Y_OH"] >= OH_LIFT
    return float(x[hot].min()) / d if hot.any() else float("inf")


def per_cell(s, v):
    """A line samples the value of the cell around each point: one value
    per cell, at the middle of its points."""
    runs = np.flatnonzero(np.r_[True, np.diff(v) != 0.0, True])
    pairs = list(zip(runs[:-1], runs[1:]))
    return np.array([s[a:b].mean() for a, b in pairs]), np.array([v[a:b].mean() for a, b in pairs])


def closures(out, work):
    fig = plt.figure(figsize=(12.0, 8.2), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.15])
    # the temperature field: EDC above the axis, PaSR below
    fx = fig.add_subplot(gs[0, :])
    halves = [("jet_flame_hydrogen_edc", 1.0, "EDC"), ("jet_flame_hydrogen_pasr", -1.0, "PaSR")]
    image = None
    for folder, side, name in halves:
        run = os.path.join(work, folder)
        if not os.path.isfile(os.path.join(run, "fields.vtkhdf")):
            continue
        x, r, d = cells(run)
        keep = (x < 82.0 * D_H3) & (r < 9.0 * D_H3)
        tri = mtri.Triangulation(x[keep] / D_H3, side * r[keep] / D_H3)
        xy = np.c_[tri.x, tri.y][tri.triangles]
        tri.set_mask(np.ptp(xy, axis=1).max(axis=1) > 6.0)
        image = fx.tripcolor(tri, d["temperature"][keep], cmap=RAINBOW, vmin=300.0, vmax=2000.0,
                             shading="gouraud", rasterized=True)
        fx.text(1.0, side * 7.0, name, color="w", fontsize=11, va="center")
    if image is not None:
        fig.colorbar(image, ax=fx, label="temperature (K)", shrink=0.9, pad=0.01)
    fx.axhline(0.0, color="w", lw=0.8)
    fx.set_xlim(0.0, 80.0)
    fx.set_ylim(-8.0, 8.0)
    fx.set_aspect("equal")
    fx.set_xlabel("x/D (D = 8 mm)")
    fx.set_ylabel("r/D")
    fx.set_title("DLR H3 jet flame, steady k-epsilon, konnov-h2 in every cell: EDC (above), PaSR (below)",
                 fontsize=11)
    ax = fig.add_subplot(gs[1, 0])
    bx = fig.add_subplot(gs[1, 1])
    for folder, label, color, ls in CLOSURES:
        run = os.path.join(work, folder)
        if not os.path.isfile(os.path.join(run, "line_axis.csv")):
            continue
        a = line(run, "axis")
        s, v = per_cell(a["x"], a["temperature"])
        ax.plot(s / D_H3, v, color=color, ls=ls, lw=1.8, label=label)
        r = line(run, "x20D")
        s, v = per_cell(r["y"], r["temperature"])
        bx.plot(s / D_H3, v, color=color, ls=ls, lw=1.8, label=label)
    for z in (ax, bx):
        z.axhline(T_EQUILIBRIUM, color="0.4", lw=1.0, ls=":")
        z.set_ylim(250.0, 2200.0)
        z.grid(alpha=0.3)
    ax.text(2.0, T_EQUILIBRIUM + 30.0, "equilibrium of the fuel at phi 1 (2026 K)", fontsize=8, color="0.3")
    ax.set_xlabel("x/D")
    ax.set_ylabel("temperature on the axis (K)")
    ax.set_xlim(0.0, 100.0)
    ax.legend(fontsize=9, loc="center right")
    ax.set_title("along the axis: four closures, one mesh", fontsize=11)
    bx.set_xlabel("r/D at x/D = 20")
    bx.set_ylabel("temperature (K)")
    bx.set_xlim(0.0, 5.0)
    bx.set_title("across the flame at x/D = 20", fontsize=11)
    path = os.path.join(out, "hydrogen_jet_closures.png")
    fig.savefig(path, dpi=100)
    plt.close(fig)
    print(path)


def lifted(out, work):
    run = os.path.join(work, "lifted_flame_hydrogen_cabra_pasr")
    h = lift_off(run, D_CABRA)
    x, r, d = cells(run)
    keep = x < 47.0 * D_CABRA
    x, r = x[keep], r[keep]
    d = {k: v[keep] for k, v in d.items() if v.ndim == 1}
    X = np.concatenate([x, x]) / D_CABRA
    R = np.concatenate([r, -r]) / D_CABRA
    tri = mtri.Triangulation(X, R)
    xy = np.c_[X, R][tri.triangles]
    span = np.ptp(xy, axis=1).max(axis=1)
    tri.set_mask(span > 3.0)
    fig = plt.figure(figsize=(9.6, 6.6), constrained_layout=True)
    gs = fig.add_gridspec(2, 1)
    panels = [
        ("temperature", 1.0, RAINBOW, "temperature (K)"),
        ("Y_OH", 1e3, "inferno", "OH mass fraction (1e-3)"),
    ]
    for i, (k, s, cmap, label) in enumerate(panels):
        ax = fig.add_subplot(gs[i])
        v = np.clip(np.concatenate([d[k], d[k]]) * s, 0.0, None)
        tc = ax.tripcolor(tri, v, shading="gouraud", cmap=cmap)
        fig.colorbar(tc, ax=ax, label=label, shrink=0.9, pad=0.01)
        ax.axvline(h, color="w", lw=1.4, ls="-")
        ax.axvline(LIFT_MEASURED, color="w", lw=1.2, ls="--")
        ax.set_xlim(0.0, 45.0)
        ax.set_ylim(-8.0, 8.0)
        ax.set_aspect("equal")
        ax.set_ylabel("r/D")
        if i == 0:
            ax.set_title(
                "Lifted H2/N2 jet flame in a vitiated coflow (Cabra et al.: 25 % H2, 107 m/s into 1045 K), "
                f"PaSR\nlift-off {h:.1f} D (solid line, Y_OH = 2e-4), measured about 10 D (dashed)",
                fontsize=11,
            )
        else:
            ax.set_xlabel("x/D (D = 4.57 mm)")
    path = os.path.join(out, "hydrogen_lifted_flame.png")
    fig.savefig(path, dpi=100)
    plt.close(fig)
    print(path)


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(2)
    out, work = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    closures(out, work)
    if os.path.isfile(os.path.join(work, "lifted_flame_hydrogen_cabra_pasr", "fields.vtkhdf")):
        lifted(out, work)


if __name__ == "__main__":
    main()
