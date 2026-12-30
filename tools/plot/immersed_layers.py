"""Boundary-fitted layers on immersed bodies, L13 stage 3 (gallery and recipe
entry `immersed-layers`).

    target/release/foehn flow examples/cases/flow/immersed_layered_airfoil.toml --out AIR
    python3 -m tools.plot.immersed_layers airfoil OUT_DIR AIR

immersed_layers_airfoil.png: the NACA 0012 at 10°: the speed around it, the
cells at the nose and at the sharp trailing edge, and the pressure on its
upper side against the wind tunnel.

    for c in layered_plate_keps cut_plate_keps cut_plate_fitted layered_plate_sst layered_plate_sst_fitted
    target/release/foehn flow examples/cases/flow/immersed_$c.toml --out output/$c
    python3 -m tools.plot.immersed_layers plate OUT_DIR output/layered_plate_keps output/cut_plate_keps \\
        output/cut_plate_fitted output/layered_plate_sst output/layered_plate_sst_fitted

immersed_layers_plate.png: the plate tilted by 2°: the cells of the cut and of
the layers, and the skin friction of every wall face.

    target/release/foehn flow examples/cases/flow/immersed_cut_cylinder_re20.toml --out CUT
    target/release/foehn flow examples/cases/flow/immersed_layered_cylinder_re20.toml --out LAY
    python3 -m tools.plot.immersed_layers cylinder OUT_DIR CUT LAY

immersed_layers_cylinder.png: the cells and the speed at the Re 20 cylinder,
cut and in layers, and the wall shear stress around it.

    C=examples/cases/flow/immersed_layered_airfoil_y_plus.toml
    target/release/foehn flow $C --out RE1 --set fluid.viscosity=1e-6
    target/release/foehn flow $C --out RE3 --set fluid.viscosity=3.333333e-7
    target/release/foehn flow $C --out RE6
    python3 -m tools.plot.immersed_layers y_plus OUT_DIR RE1 RE3 RE6

immersed_layers_y_plus.png: one case file with `y_plus = 1` at three Reynolds
numbers: the layers it got, and y⁺ along the airfoil.

    pip install matplotlib h5py numpy
"""
import math
import os
import sys

import numpy as np

from tools.plot.immersed_cut_plate import (
    ANGLE,
    Y0,
    read_section,
    read_wall,
    wall_cf,
    white,
)

#: Pressure coefficient of the upper side of the NACA 0012 at 10°, Re = 2.88e6:
#: Gregory & O'Reilly (1970), ARC R&M 3726, as digitised for the NASA
#: Turbulence Modeling Resource (x/c, c_p).
GREGORY = np.array([
    (0.0, -3.664), (0.0022, -5.044), (0.0087, -5.241), (0.0131, -4.671), (0.0175, -4.321),
    (0.0480, -2.743), (0.0742, -2.261), (0.0983, -1.954), (0.1245, -1.735), (0.1463, -1.559),
    (0.1769, -1.361), (0.2882, -1.008), (0.3210, -0.942), (0.3843, -0.787), (0.4476, -0.654),
    (0.5153, -0.543), (0.5764, -0.433), (0.6376, -0.344), (0.7009, -0.255), (0.7664, -0.166),
    (0.8319, -0.099), (0.8930, -0.010), (0.9585, 0.079), (1.0, 0.124)])
BLUE, RED, SAND, GREY = "#30638e", "#d1495b", "#edae49", "0.35"


def section(path):
    polys, cells, data = read_section(os.path.join(path, "fields.vtkhdf"))
    lo = np.array([q.min(axis=0) for q in polys])
    hi = np.array([q.max(axis=0) for q in polys])
    return polys, cells, data, lo, hi


def field(ax, sec, values, box, clim, lines, cmap=None):
    """The cells of a section inside `box` (x0, x1, y0, y1), coloured."""
    from matplotlib.collections import PolyCollection

    from tools.plot.colormaps import RAINBOW
    polys, cells, _, lo, hi = sec
    x0, x1, y0, y1 = box
    keep = np.flatnonzero((hi[:, 0] > x0) & (lo[:, 0] < x1) & (hi[:, 1] > y0) & (lo[:, 1] < y1))
    v = values[cells[keep]]
    edge = {"edgecolors": (0, 0, 0, 0.6), "linewidths": lines} if lines else \
        {"edgecolors": "face", "linewidths": 0.2}
    pc = PolyCollection([polys[i] for i in keep], array=v, cmap=cmap or RAINBOW, **edge)
    pc.set_clim(*clim)
    ax.add_collection(pc)
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    return pc


def naca():
    x = 0.5 * (1.0 - np.cos(np.linspace(0.0, math.pi, 400)))
    y = 0.594689181 * (0.298222773 * np.sqrt(x) - 0.127125232 * x - 0.357907906 * x**2
                       + 0.291984971 * x**3 - 0.105174606 * x**4)
    return np.concatenate([x, x[::-1]]), np.concatenate([y, -y[::-1]])


def airfoil(out, run):
    import matplotlib.pyplot as plt
    sec = section(run)
    speed = sec[2]["speed"]
    fig = plt.figure(figsize=(15.0, 9.4), constrained_layout=True)
    gs = fig.add_gridspec(2, 3, height_ratios=[1.15, 1.0])
    ax = fig.add_subplot(gs[0, :2])
    pc = field(ax, sec, speed, (-0.35, 1.45, -0.36, 0.5), (0.0, 2.0), 0.0)
    ax.fill(*naca(), color=GREY)
    ax.set_aspect("equal")
    ax.set_xlabel("x / c")
    ax.set_ylabel("y / c")
    ax.set_title("NACA 0012 at 10°, Re = 6·10⁶, k-ω SST resolved to the wall: speed / U∞", fontsize=12)
    fig.colorbar(pc, ax=ax, shrink=0.85, pad=0.01)

    # the pressure on the airfoil
    ax = fig.add_subplot(gs[0, 2])
    d = read_wall(os.path.join(run, "wall_airfoil.csv"))
    cp = 2.0 * d["pressure"]
    up = d["y"] >= 0.0
    for side, c, name in ((up, RED, "upper side"), (~up, BLUE, "lower side")):
        o = np.argsort(d["x"][side])
        ax.plot(d["x"][side][o], cp[side][o], "-", color=c, lw=1.8, label=name)
    ax.plot(GREGORY[:, 0], GREGORY[:, 1], "ko", mfc="none", ms=5,
            label="upper side, wind tunnel\n(Gregory & O'Reilly 1970)")
    ax.set_xlim(-0.03, 1.03)
    ax.set_ylim(1.2, -6.0)
    ax.set_xlabel("x / c")
    ax.set_ylabel("pressure coefficient")
    ax.set_title("pressure on the airfoil", fontsize=12)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=9)

    # the cells
    views = [((-0.012, 0.040, -0.026, 0.026), (0.0, 2.2), 0.35,
              "nose: 2 mm background cells, cut\n6 mm away, 31 layers in between"),
             ((0.9835, 1.0215, -0.019, 0.019), (0.0, 1.0), 0.35,
              "sharp trailing edge: the layers\nfan out around it"),
             ((0.99985, 1.00018, -0.000165, 0.000165), (0.0, 0.25), 0.5,
              "the edge a hundred times closer:\nthe first cells are 4 µm high")]
    for i, (box, clim, lw, title) in enumerate(views):
        ax = fig.add_subplot(gs[1, i])
        pc = field(ax, sec, speed, box, clim, lw)
        ax.fill(*naca(), color=GREY)
        ax.set_aspect("equal")
        ax.set_title(title, fontsize=12)
        ax.set_xticks([])
        ax.set_yticks([])
        fig.colorbar(pc, ax=ax, shrink=0.85, pad=0.01)
    save(fig, out, "immersed_layers_airfoil.png")


def plate(out, lay, cut, fit, low, low_fit):
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(15.0, 9.4), constrained_layout=True)
    gs = fig.add_gridspec(2, 2)
    box = (0.90, 1.0, 0.048, 0.078)
    for i, (run, title) in enumerate(((cut, "cut at the wall: wall cells of every height"),
                                      (lay, "six layers from 1 mm up, cut 9 mm away"))):
        ax = fig.add_subplot(gs[0, i])
        sec = section(run)
        pc = field(ax, sec, sec[2]["speed"], box, (0.4, 1.0), 0.5)
        xs = np.array(box[:2])
        ax.fill_between(xs, box[2], Y0 + xs * math.tan(ANGLE), color=GREY, zorder=3)
        ax.set_xlabel("x (m)")
        ax.set_ylabel("y (m), stretched")
        ax.set_title(title, fontsize=12)
        fig.colorbar(pc, ax=ax, shrink=0.9, pad=0.01, label="speed / U∞")
    s = np.linspace(0.02, 1.2, 300)
    panels = (("wall functions (k-ε), first cell 1 mm: y⁺ about 100",
               (cut, True, ".", SAND, "cut at the wall"), (fit, False, "-", BLUE, "mesh along the wall"),
               (lay, True, ".", RED, "layers on the box mesh")),
              ("resolved (SST), first cell 5 µm: y⁺ about 0.5",
               (low_fit, False, "-", BLUE, "mesh along the wall"),
               (low, True, ".", RED, "layers on the box mesh")))
    for i, (title, *runs) in enumerate(panels):
        ax = fig.add_subplot(gs[1, i])
        ax.plot(s, 1e3 * white(s), "k--", lw=1.2, label="White (2006), turbulent from the edge")
        for run, tilted, style, color, name in runs:
            f = "wall_plate.csv" if tilted else "wall_ymin.csv"
            x, cf, _ = wall_cf(os.path.join(run, f), tilted)
            ax.plot(x, 1e3 * cf, style, color=color, ms=4.5, lw=2.0, label=name)
        ax.set_xlim(0.0, 1.2)
        ax.set_ylim(1.5, 6.0)
        ax.set_xlabel("distance from the leading edge (m)")
        ax.set_ylabel("skin friction c_f × 10³, every wall face")
        ax.set_title(title, fontsize=12)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=9)
    save(fig, out, "immersed_layers_plate.png")
    for name, run, tilted in (("cut", cut, True), ("layers", lay, True), ("fitted", fit, False),
                              ("low-Re layers", low, True), ("low-Re fitted", low_fit, False)):
        x, cf, yp = wall_cf(os.path.join(run, "wall_plate.csv" if tilted else "wall_ymin.csv"), tilted)
        row = []
        for a, b in ((0.05, 0.2), (0.2, 0.4), (0.4, 0.6), (0.6, 0.8), (0.8, 1.0), (1.0, 1.15)):
            m = (x >= a) & (x < b)
            r = cf[m] / white(x[m])
            row.append(f"{100 * (r.mean() - 1):+5.1f} ± {100 * r.std():4.1f}")
        print(f"{name:14s} c_f - White (%): " + "  ".join(row) + f"   y+ {yp.min():.2f}..{yp.max():.1f}")


def cylinder(out, cut, lay):
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(15.0, 5.0), constrained_layout=True)
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.0, 1.1])
    t = np.linspace(0.0, 2.0 * math.pi, 300)
    shear = []
    for i, (run, title) in enumerate(((cut, "cut at the wall"), (lay, "layers, cut away from the wall"))):
        ax = fig.add_subplot(gs[i])
        sec = section(run)
        pc = field(ax, sec, sec[2]["speed"], (0.13, 0.28, 0.125, 0.275), (0.0, 0.4), 0.4)
        ax.fill(0.2 + 0.05 * np.cos(t), 0.2 + 0.05 * np.sin(t), color=GREY)
        ax.set_aspect("equal")
        ax.set_xlabel("x (m)")
        ax.set_ylabel("y (m)")
        ax.set_title(title, fontsize=12)
        fig.colorbar(pc, ax=ax, shrink=0.85, pad=0.01, label="speed (m/s)")
        d = read_wall(os.path.join(run, "wall_cylinder.csv"))
        a = np.arctan2(d["y"] - 0.2, 0.2 - d["x"])
        # along the wall from the front over the top
        shear.append((np.degrees(a), d["tau_x"] * np.sin(a) + d["tau_y"] * np.cos(a)))
    ax = fig.add_subplot(gs[2])
    for (a, v), style, c, name in zip(shear, (".", "-"), (SAND, RED), ("cut at the wall", "layers")):
        o = np.argsort(a)
        ax.plot(a[o], 1e3 * v[o], style, color=c, ms=6, lw=2.0, label=name)
    ax.set_xlim(-180, 180)
    ax.set_xticks([-180, -90, 0, 90, 180])
    ax.set_xlabel("angle from the front of the cylinder (°)")
    ax.set_ylabel("wall shear stress (mPa)")
    ax.set_title("wall shear stress of every wall face", fontsize=12)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=9)
    save(fig, out, "immersed_layers_cylinder.png")


def y_plus(out, *runs):
    import matplotlib.pyplot as plt
    names = ("Re = 10⁶", "Re = 3·10⁶", "Re = 6·10⁶")
    colors = (SAND, RED, BLUE)
    fig = plt.figure(figsize=(15.0, 9.6), constrained_layout=True)
    gs = fig.add_gridspec(2, 3, height_ratios=[1.25, 1.0])
    low = fig.add_subplot(gs[1, :])
    for i, (run, name, color) in enumerate(zip(runs, names, colors)):
        sec = section(run)
        ax = fig.add_subplot(gs[0, i])
        pc = field(ax, sec, sec[2]["speed"], (0.690, 0.712, 0.0325, 0.0545), (0.0, 1.15), 0.4)
        ax.fill(*naca(), color=GREY)
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])
        d = read_wall(os.path.join(run, "wall_airfoil.csv"))
        first = first_height(run)
        ax.set_title(f"{name}: first layer {1e6 * first:.1f} µm", fontsize=13)
        up = d["y"] >= 0.0
        for side, style in ((up, "-"), (~up, "--")):
            o = np.argsort(d["x"][side])
            low.plot(d["x"][side][o], d["y_plus"][side][o], style, color=color, lw=1.6,
                     label=f"{name}, {'upper' if style == '-' else 'lower'} side")
    fig.colorbar(pc, ax=ax, shrink=0.85, pad=0.01, label="speed / U∞")
    low.axhline(1.0, color="k", lw=1.0, ls=":")
    low.text(1.0, 1.03, "asked for: 95 % of the surface below this line", ha="right", fontsize=11)
    low.set_xlim(-0.01, 1.01)
    low.set_ylim(0.0, 3.2)
    low.set_xlabel("x / c")
    low.set_ylabel("y⁺ of the first cell")
    low.set_title("y⁺ along the airfoil at the end of the run", fontsize=13)
    low.grid(True, alpha=0.3)
    low.legend(fontsize=10, ncol=3)
    save(fig, out, "immersed_layers_y_plus.png")


def first_height(run):
    """The height of the first layer a run was made with (m)."""
    for line in open(os.path.join(run, "case.resolved.toml"), encoding="utf-8"):
        if line.startswith("first_height"):
            return float(line.split("=")[1])
    raise SystemExit(f"{run}: no first_height in case.resolved.toml")


def save(fig, out, name):
    path = os.path.join(out, name)
    fig.savefig(path, dpi=100)
    print(path)


def main(argv):
    runs = {"airfoil": (airfoil, 1), "plate": (plate, 5), "cylinder": (cylinder, 2),
            "y_plus": (y_plus, 3)}
    if len(argv) < 2 or argv[1] not in runs or len(argv) != 3 + runs[argv[1]][1]:
        sys.exit(__doc__)
    import matplotlib

    matplotlib.use("Agg")
    runs[argv[1]][0](*argv[2:])


if __name__ == "__main__":
    main(sys.argv)
