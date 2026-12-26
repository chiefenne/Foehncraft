"""The adjoint of a laminar 90 degree bend (L17 stage A1).

adjoint_bend_fields.png: the speed with streamlines, the adjoint speed (how
strongly a force on the fluid at a point moves the pressure drop) and the
resistance sensitivity (what an obstacle at a point does to the pressure
drop: red raises it, blue lowers it).
adjoint_bend_walls.png: what blowing (+) or suction (-) through each wall
does to the pressure drop, along the duct, and the convergence of the
adjoint solves.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.adjoint_bend OUT_DIR RUN_DIR

with the output directory of

    target/release/foehn adjoint examples/cases/flow/adjoint_bend.toml --out RUN_DIR
"""
import json
import sys
from pathlib import Path

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.colormaps import RAINBOW
from tools.plot.turbulence_fields import read

R_INNER, R_OUTER = 0.3, 1.3
WINDOW = (-2.0, 1.42, -1.42, 4.2)


def need(data, name, path):
    if name not in data:
        sys.exit(f"{path}: no field `{name}`; the file has: {', '.join(sorted(data))}")
    return data[name]


def walls(path, names):
    """Centroids and fields of the faces of the boundaries inner and outer."""
    out = {}
    with h5py.File(path, "r") as f:
        root = f["VTKHDF"]
        for wall in ("inner", "outer"):
            g = root[wall]
            pts = g["Points"][:]
            conn, off = (g["Polygons"][k][:] for k in ("Connectivity", "Offsets"))
            faces = np.split(conn, off[1:-1])
            x = np.array([pts[i].mean(axis=0) for i in faces])
            out[wall] = (x, {n: need(g["CellData"], n, path)[:] for n in names})
    return out


def along(x):
    """Distance along the centreline from the start of the bend, and the
    unit normal out of the duct (outer wall) of points on a wall."""
    r = R_INNER + 0.5
    angle = np.arctan2(x[:, 1], x[:, 0])
    turn = np.clip(angle + 0.5 * np.pi, 0.0, 0.5 * np.pi)
    s = turn * r
    s = np.where(x[:, 0] < 0.0, x[:, 0], s)
    s = np.where(x[:, 1] > 0.0, 0.5 * np.pi * r + x[:, 1], s)
    n = np.stack([np.sin(turn), -np.cos(turn)], axis=1)
    return s, n


def field_panel(ax, fig, quads, v, cmap, label, title, lim):
    pc = PolyCollection(quads, array=v, cmap=cmap, edgecolors="face", linewidths=0.1)
    pc.set_clim(*lim)
    ax.add_collection(pc)
    ax.set_xlim(WINDOW[0], WINDOW[1])
    ax.set_ylim(WINDOW[2], WINDOW[3])
    ax.set_aspect("equal")
    ax.set_xlabel("x/H")
    ax.set_title(title, fontsize=10)
    fig.colorbar(pc, ax=ax, label=label, fraction=0.05, pad=0.03)


def fields(out, path, report):
    quads, _, data = read(path)
    q = "static_drop_"
    speed = need(data, "speed", path)
    influence = np.hypot(need(data, f"{q}adjoint_velocity_x", path),
                         need(data, f"{q}adjoint_velocity_y", path))
    resistance = need(data, f"{q}resistance_sensitivity", path)
    m = quads.mean(axis=1)
    seen = m[:, 1] < WINDOW[3]
    fig, axes = plt.subplots(1, 3, figsize=(14, 6.6), sharey=True, constrained_layout=True)
    field_panel(axes[0], fig, quads, speed, RAINBOW, "|u| / U", "Flow: speed and streamlines",
                (0.0, speed.max()))
    tri = mtri.Triangulation(m[:, 0], m[:, 1])
    gx, gy = np.meshgrid(np.linspace(-2, 1.3, 170), np.linspace(-1.3, 4.2, 280))
    r = np.hypot(gx, gy)
    duct = np.where(gy > 0, (gx > R_INNER) & (gx < R_OUTER),
                    np.where(gx < 0, (gy < -R_INNER) & (gy > -R_OUTER), (r > R_INNER) & (r < R_OUTER)))
    u, v = (np.where(duct, mtri.LinearTriInterpolator(tri, need(data, f"velocity_{c}", path))(gx, gy)
                     .filled(np.nan), np.nan) for c in "xy")
    axes[0].streamplot(gx, gy, u, v, color="white", linewidth=0.6, density=1.6, arrowsize=0.7)
    field_panel(axes[1], fig, quads, influence, RAINBOW, "|∂J/∂F| (Pa/N)",
                "Adjoint speed: influence of a force", (0.0, np.percentile(influence[seen], 99.5)))
    top = np.percentile(np.abs(resistance[seen]), 99.0)
    field_panel(axes[2], fig, quads, resistance, "RdBu_r", "∂J/∂(σV)",
                "What an obstacle does to the pressure drop", (-top, top))
    axes[0].set_ylabel("y/H")
    o = report["objectives"][0]
    fig.suptitle(f"Laminar 90° bend, Re 400, {report['cells']} cells: pressure drop "
                 f"J = {o['value']:.4f} Pa and its adjoint", fontsize=11)
    fig.savefig(out, dpi=130, facecolor="white")
    print(out)


def lines(out, path, report):
    names = [f"static_drop_boundary_velocity_sensitivity_{c}" for c in "xy"]
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.2), constrained_layout=True)
    ax = axes[0]
    for wall, colour in (("inner", "#d9541e"), ("outer", "#1f5fa8")):
        x, v = walls(path, names)[wall]
        s, n = along(x)
        # n points out of the duct on the outer wall, into it on the inner
        # one: blowing is into the duct on both
        inward = n if wall == "inner" else -n
        g = v[names[0]] * inward[:, 0] + v[names[1]] * inward[:, 1]
        k = np.argsort(s)
        ax.plot(s[k], g[k], color=colour, label=f"{wall} wall")
    turn = 0.5 * np.pi * (R_INNER + 0.5)
    ax.axvspan(0.0, turn, color="0.92", zorder=0)
    ax.text(0.5 * turn, 0.06, "bend", ha="center", va="bottom", fontsize=9,
            transform=ax.get_xaxis_transform())
    ax.axhline(0.0, color="0.5", lw=0.8)
    ax.set_xlim(-2.0, 7.0)
    ax.set_xlabel("distance along the centreline s/H")
    ax.set_ylabel("∂J/∂v per wall area (Pa s/m³)")
    ax.set_title("Pressure drop by blowing through the walls", fontsize=10)
    ax.legend(fontsize=9)
    ax.grid(alpha=0.3)
    ax = axes[1]
    for o, colour in zip(report["objectives"], ("#d9541e", "#1f5fa8", "#2f8f4e")):
        ax.semilogy(o["residuals"], color=colour, label=f"{o['objective']}, {o['iterations']} iterations")
    ax.set_xlabel("iteration of the linear solver")
    ax.set_ylabel("relative residual")
    ax.set_title("Convergence of the adjoint equations", fontsize=10)
    ax.legend(fontsize=9)
    ax.grid(alpha=0.3)
    fig.savefig(out, dpi=130, facecolor="white")
    print(out)


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    out, run = Path(sys.argv[1]), Path(sys.argv[2])
    report = json.loads((run / "adjoint.json").read_text())
    out.mkdir(parents=True, exist_ok=True)
    fields(out / "adjoint_bend_fields.png", run / "adjoint.vtkhdf", report)
    lines(out / "adjoint_bend_walls.png", run / "adjoint.vtkhdf", report)


if __name__ == "__main__":
    main()
