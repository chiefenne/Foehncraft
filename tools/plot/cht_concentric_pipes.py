"""Two concentric pipes with an air gap, one periodic module (gallery entry 379).

cht_concentric_pipes_periodic.png: left, a cut-away view of a length of
the pipe-in-pipe exchanger with the computed temperature revolved about
the axis (the case is an axisymmetric wedge, nothing varies along the
axis but the small linear trend of the two fluids); right, the temperature
and the axial velocity along the radius, the six layers shaded, with the
heat flow per metre against the series of the developed laminar
resistances.

    pip install matplotlib numpy
    python3 -m tools.plot.cht_concentric_pipes OUT_DIR PNG

with the output directory of

    target/release/foehn flow examples/cases/flow/cht_concentric_pipes_periodic.toml --out output/concentric
"""
import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.plot.colormaps import RAINBOW

LAYERS = [
    (0.0, 10.0, "hot water", "#ffffff"),
    (10.0, 11.0, "steel", "#b9bec4"),
    (11.0, 15.0, "air gap", "#eef3f7"),
    (15.0, 16.0, "steel", "#b9bec4"),
    (16.0, 24.0, "cold oil", "#ffffff"),
    (24.0, 26.0, "insulation", "#f3e9d6"),
]
EXACT = 28.73  # W/m, the series of the case file's header


def radial(out):
    with open(os.path.join(out, "line_radial.csv")) as f:
        rows = [l.strip().split(",") for l in f if not l.startswith("#")]
    head, data = rows[0], np.array(rows[1:], dtype=float)
    col = {k: data[:, i] for i, k in enumerate(head)}
    return col["y"] * 1e3, col["u"], col["temperature"]


def heat_per_metre(out, name="interface-gap-inner_tube"):
    r = json.load(open(os.path.join(out, "result.json")))
    sc = next(s for s in r["solves"][0]["scalars"] if s["name"] == "temperature")
    b = next(b for b in sc["boundaries"] if b["boundary"] == name)
    return abs(b["heat_flow"]) * 360.0 / 5.0 / 0.02


def cutaway(ax, r, t, norm, cmap):
    """The temperature T(r) on the faces of a pipe length with a quarter cut away."""
    length = 60.0
    # the quarter towards the viewer is cut away
    th0, th1 = np.radians(200.0), np.radians(470.0)
    rr = np.linspace(0.0, r.max(), 140)
    tt = np.interp(rr, r, t)
    x = np.array([0.0, length])
    ax.computed_zorder = False
    th = np.linspace(th0, th1, 120)
    # the outside of the insulation
    TH, X = np.meshgrid(th, np.linspace(0.0, length, 2))
    Ro = r.max()
    C = cmap(norm(np.full(TH.shape, tt[-1])))
    ax.plot_surface(X, Ro * np.cos(TH), Ro * np.sin(TH), facecolors=C, shade=True, linewidth=0,
                    antialiased=False)
    # the two cut planes
    for th in (th0, th1):
        R, X = np.meshgrid(rr, x)
        Y, Z = R * np.cos(th), R * np.sin(th)
        C = cmap(norm(np.tile(tt, (2, 1))))
        ax.plot_surface(X, Y, Z, facecolors=C, shade=False, linewidth=0, antialiased=False, rstride=1, cstride=1)
    # the end face towards the viewer
    th = np.linspace(th0, th1, 120)
    R, TH = np.meshgrid(rr, th)
    C = cmap(norm(np.tile(tt, (len(th), 1))))
    ax.plot_surface(np.full_like(R, length), R * np.cos(TH), R * np.sin(TH), facecolors=C, shade=False,
                    linewidth=0, antialiased=False, rstride=1, cstride=1)
    # the layer edges on the cut planes and the end face
    for r0, r1, *_ in LAYERS:
        for rad in (r1,):
            arc = np.linspace(th0, th1, 200)
            ax.plot(np.full_like(arc, length), rad * np.cos(arc), rad * np.sin(arc), color="#333333", lw=0.5)
            for a in (th0, th1):
                ax.plot([0, length], [rad * np.cos(a)] * 2, [rad * np.sin(a)] * 2, color="#333333", lw=0.5)
    ax.set_box_aspect((length, 2 * Ro, 2 * Ro))
    ax.view_init(elev=22, azim=-58)
    ax.set_axis_off()


def main():
    out, png = sys.argv[1], sys.argv[2]
    r, u, t = radial(out)
    q = heat_per_metre(out)
    cmap = matplotlib.colormaps[RAINBOW]
    norm = matplotlib.colors.Normalize(vmin=t.min(), vmax=t.max())
    fig = plt.figure(figsize=(12.0, 5.2))
    ax3 = fig.add_axes([0.0, 0.12, 0.5, 0.82], projection="3d")
    cutaway(ax3, r, t, norm, cmap)
    cax = fig.add_axes([0.1, 0.1, 0.3, 0.03])
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal")
    cb.set_label("temperature (K)")
    ax3.set_title("Hot water inside, cold oil outside, an air gap between the pipes", fontsize=10)

    ax = fig.add_axes([0.57, 0.13, 0.36, 0.76])
    for r0, r1, name, colour in LAYERS:
        ax.axvspan(r0, r1, color=colour, zorder=0)
        ax.text(0.5 * (r0 + r1), 363.5, name, ha="center", va="top", fontsize=7.5, rotation=90 if r1 - r0 < 3 else 0)
    ax.plot(r, t, color="#c0392b", lw=2.0, label="temperature")
    ax.set_xlim(0.0, r.max())
    ax.set_ylim(295.0, 365.0)
    ax.set_xlabel("radius (mm)")
    ax.set_ylabel("temperature (K)", color="#c0392b")
    ax2 = ax.twinx()
    ax2.plot(r, u * 100.0, color="#2471a3", lw=1.6, ls="--", label="axial velocity")
    ax2.set_ylim(0.0, 12.0)
    ax2.set_ylabel("axial velocity (cm/s)", color="#2471a3")
    ax.set_title(f"q' = {q:.2f} W/m through the layers (series of the developed\n"
                 f"laminar resistances: {EXACT:.2f} W/m)", fontsize=9.5)
    for a in (ax, ax2):
        a.spines["top"].set_visible(False)
    fig.savefig(png, dpi=110)
    print(png, f"q' = {q:.4f} W/m")


if __name__ == "__main__":
    main()
