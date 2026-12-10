"""The turbulent lean hydrogen slot flame of stage H5 (gallery and recipe
of the turbulent premixed models of flamelet tables).

hydrogen_slot_flame.png: the plane slot flame at phi 0.5 in a coflow of
its own burnt gas, mirrored about its symmetry plane, with the turbulent
flame speed closure (Zimont) and the leading-point laminar speed: the
temperature with the mean flame front (c = 0.5) of the three source
models of the progress variable (closure with the leading-point speed,
closure with the unstretched speed, the table's own source), the
turbulent flame speed S_T of the closure, and the Karlovitz number of the
turbulence at which the cells read the table.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.hydrogen_premixed OUT_DIR WORK

where WORK holds the run folders slot_flame_hydrogen_lean_table/
(leading point), slot_flame_hydrogen_lean_table_unstretched/ and
slot_flame_hydrogen_lean_table_source/ (`foehn flow
examples/cases/flow/slot_flame_hydrogen_lean_table.toml --out WORK/<run>`
with `--set chemistry.turbulent_flame_speed.laminar_speed=unstretched`
and `--set chemistry.progress_source=table --set
chemistry.turbulent_flame_speed.laminar_speed=unstretched`), as
tools/check/hydrogen_premixed.py leaves them in
target/hydrogen-premixed-check. A missing variant is left out.
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

from tools.plot.colormaps import RAINBOW
from tools.plot.species_fields import cells

#: The burnt progress variable C_b = Y_H2O of the case's mixture (phi 0.5).
C_BURNT = 0.1292

RUNS = [
    ("slot_flame_hydrogen_lean_table", "closure, leading-point S_L", "white", "-"),
    ("slot_flame_hydrogen_lean_table_unstretched", "closure, unstretched S_L", "#00e5ff", "--"),
    ("slot_flame_hydrogen_lean_table_source", "table's own source of C", "#b0ff57", ":"),
]
XMAX = 70.0  # mm shown


def mirrored(run):
    """Cell centroids in mm mirrored about y = 0, and the cell data twice."""
    x, y, d = cells(run)
    X = np.concatenate([x, x]) * 1000.0
    Y = np.concatenate([y, -y]) * 1000.0
    tri = mtri.Triangulation(X, Y)
    xy = np.c_[X, Y][tri.triangles]
    tri.set_mask(np.ptp(xy, axis=1).max(axis=1) > 4.0)
    return tri, {k: np.concatenate([v, v]) for k, v in d.items() if v.ndim == 1}


def slot(out, work):
    base = os.path.join(work, RUNS[0][0])
    tri, d = mirrored(base)
    fig, axes = plt.subplots(3, 1, figsize=(7.6, 9.6), constrained_layout=True)
    panels = [
        ("temperature", "inferno", "T (K)", "temperature and the mean flame front c = 0.5 of three source models"),
        ("turbulent_flame_speed", RAINBOW, "S_T (m/s)", "S_T of the closure in the brush (fresh gas dark, burnt light grey)"),
        ("karlovitz", "viridis", "Ka (-)", "Karlovitz number Γ_K (ε/k) δ_L/S_L in the brush"),
    ]
    # the flame brush, 0.02 < c < 0.98: S_T and Ka matter there only
    c = d["progress"] / C_BURNT
    out_of_brush = ((c < 0.02) | (c > 0.98))[tri.triangles].all(axis=1)
    brush = mtri.Triangulation(tri.x, tri.y, tri.triangles, mask=tri.mask | out_of_brush)
    for ax, (k, cmap, label, title) in zip(axes, panels):
        v = d[k]
        t = tri if k == "temperature" else brush
        shown = v[np.unique(t.get_masked_triangles())]
        levels = np.linspace(shown.min(), shown.max(), 41)
        if k != "temperature":
            # fresh and burnt gas outside the brush in grey
            ax.tricontourf(tri, c, [-1.0, 0.02, 0.98, 2.0], colors=["0.62", "none", "0.85"])
        cf = ax.tricontourf(t, v, levels, cmap=cmap)
        fig.colorbar(cf, ax=ax, label=label, shrink=0.9, pad=0.01)
        ax.set_title(title, fontsize=11)
        ax.set_xlim(0.0, XMAX)
        ax.set_ylim(-14.0, 14.0)
        ax.set_aspect("equal")
        ax.set_ylabel("y (mm)")
        # the burner: the slot and its lips
        ax.plot([0, 0], [-5.0, 5.0], color="#40c4ff", lw=4, solid_capstyle="butt")
        ax.plot([0, 0], [5.0, 5.5], color="0.6", lw=4, solid_capstyle="butt")
        ax.plot([0, 0], [-5.5, -5.0], color="0.6", lw=4, solid_capstyle="butt")
    axes[-1].set_xlabel("x (mm)")
    ax = axes[0]
    handles = []
    for name, lab, color, style in RUNS:
        run = os.path.join(work, name)
        if not os.path.isfile(os.path.join(run, "fields.vtkhdf")):
            continue
        t, dd = mirrored(run)
        c = dd["progress"] / C_BURNT
        cs = ax.tricontour(t, c, [0.5], colors=[color], linestyles=[style], linewidths=2.0)
        handles.append(plt.Line2D([], [], color=color, ls=style, lw=2.0, label=lab))
    ax.legend(handles=handles, loc="upper right", fontsize=9, framealpha=0.85)
    fig.suptitle(
        "Turbulent lean hydrogen slot flame, φ = 0.5, 10 m/s, 10 % turbulence\n"
        "premixed flamelet table, Zimont's turbulent flame speed",
        fontsize=12,
    )
    path = os.path.join(out, "hydrogen_slot_flame.png")
    fig.savefig(path, dpi=110)
    plt.close(fig)
    return path


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(2)
    out, work = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    print(slot(out, work))


if __name__ == "__main__":
    main()
