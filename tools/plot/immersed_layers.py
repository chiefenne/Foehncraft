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

    C=examples/cases/flow/immersed_layered_contact_transient.toml
    sed '/^solid_/d' $C > water.toml
    sed -e 's/"layered"/"cut"/' -e '/^\\[immersed.layers\\]/,/^$/d' $C > cut.toml
    target/release/foehn flow $C --out BOTH
    target/release/foehn flow water.toml --out WATER
    target/release/foehn flow cut.toml --out CUT
    python3 -m tools.plot.immersed_layers contact OUT_DIR BOTH WATER CUT

immersed_layers_contact.png: hot plastic in contact with cold water: the
temperature of the cells at the wall with and without layers, and the heat
flow through the wall over time.

    C=examples/cases/flow
    sed -e 's/"layered"/"cut"/' -e '/^\\[immersed.layers\\]/,/^$/d' \\
        $C/immersed_layered_heat_sink_cht.toml > $C/sink_cut.toml
    target/release/foehn flow $C/immersed_layered_heat_sink_cht.toml --out LAY
    target/release/foehn flow $C/sink_cut.toml --out CUT
    python3 -m tools.plot.immersed_layers heat_sink OUT_DIR LAY CUT

immersed_layers_heat_sink.png: a plate-fin heat sink in the wind: the cells and
the speed between its fins, cut and in layers, and the temperature and the
speed in a plane through all fins.

    pip install matplotlib h5py numpy
"""
import csv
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
erf = np.vectorize(math.erf)


def section(path):
    polys, cells, data = read_section(os.path.join(path, "fields.vtkhdf"))
    lo = np.array([q.min(axis=0) for q in polys])
    hi = np.array([q.max(axis=0) for q in polys])
    return polys, cells, data, lo, hi


def cut_section(path, origin, u, v, names):
    """The cells of a 3D run cut by the plane through `origin` with the axes
    `u` and `v`: polygons in plane coordinates, the cell of each and the cell
    data. Every face of a cell gives the segment in which it meets the plane,
    and the segments of a cell are chained into closed loops."""
    import h5py
    u, v = np.asarray(u, float), np.asarray(v, float)
    n = np.cross(u, v)
    with h5py.File(os.path.join(path, "fields.vtkhdf"), "r") as f:
        g = f["VTKHDF"]["internal"]
        data = {k: g["CellData"][k][:] for k in names}
        a = {k: g[k][:] for k in g if isinstance(g[k], h5py.Dataset)}
        ghost = g["CellData"]["vtkGhostType"][:] if "vtkGhostType" in g["CellData"] else None
    # faces of a hexahedron and of a wedge in VTK's order of the nodes
    hexa = np.array([[0, 4, 7, 3], [1, 2, 6, 5], [0, 1, 5, 4], [3, 7, 6, 2], [0, 3, 2, 1], [4, 5, 6, 7]])
    wedge = [[0, 1, 2], [3, 5, 4], [0, 3, 4, 1], [1, 4, 5, 2], [2, 5, 3, 0]]
    polys, cells = [], []
    at = dict.fromkeys(("Points", "Types", "Offsets", "Connectivity", "FaceOffsets", "FaceConnectivity",
                        "PolyhedronToFaces"), 0)

    def block(name, k, ends=0):
        part = a[name][at[name]:at[name] + k + ends]
        at[name] += k + ends
        return part

    for b, k in enumerate(a["NumberOfCells"]):
        first = at["Types"]
        poff = a["PolyhedronOffsets"][at["Offsets"]:at["Offsets"] + k + 1]
        off, types = block("Offsets", k, 1), block("Types", k)
        pts = block("Points", a["NumberOfPoints"][b])
        conn = block("Connectivity", a["NumberOfConnectivityIds"][b])
        foff = block("FaceOffsets", a["NumberOfFaces"][b], 1)
        fconn = block("FaceConnectivity", a["NumberOfFaceConnectivityIds"][b])
        p2f = block("PolyhedronToFaces", a["NumberOfPolyhedronToFaceIds"][b])
        r = pts - origin
        # a node on the plane counts as above it
        s = r @ n
        s[np.abs(s) < 1e-12] = 1e-12
        q = np.column_stack([r @ u, r @ v])
        above = s > 0.0
        lo = np.minimum.reduceat(above[conn], off[:-1])
        hi = np.maximum.reduceat(above[conn], off[:-1])
        for c in np.flatnonzero(lo != hi):
            if ghost is not None and ghost[first + c]:
                continue
            if types[c] == 42:
                rings = [fconn[foff[j]:foff[j + 1]] for j in p2f[poff[c]:poff[c + 1]]]
            elif types[c] == 12:
                rings = conn[off[c]:off[c + 1]][hexa]
            elif types[c] == 13:
                nodes = conn[off[c]:off[c + 1]]
                rings = [nodes[i] for i in wedge]
            else:
                raise SystemExit(f"cell type {types[c]} is not drawn")
            link = {}
            for ring in rings:
                m = np.roll(ring, -1)
                cross = np.flatnonzero(above[ring] != above[m])
                if len(cross) == 0:
                    continue
                keys = [(min(ring[i], m[i]), max(ring[i], m[i])) for i in cross]
                for i in range(0, len(keys), 2):
                    link.setdefault(keys[i], []).append(keys[i + 1])
                    link.setdefault(keys[i + 1], []).append(keys[i])
            left = set(link)
            while left:
                start = here = left.pop()
                loop = [start]
                while True:
                    nxt = [w for w in link[here] if w in left]
                    if not nxt:
                        break
                    here = nxt[0]
                    left.discard(here)
                    loop.append(here)
                e = np.array(loop)
                w = s[e[:, 0]] / (s[e[:, 0]] - s[e[:, 1]])
                polys.append(q[e[:, 0]] + w[:, None] * (q[e[:, 1]] - q[e[:, 0]]))
                cells.append(first + c)
    lo = np.array([p.min(axis=0) for p in polys])
    hi = np.array([p.max(axis=0) for p in polys])
    return polys, np.array(cells), data, lo, hi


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


def centroids(polys, cells):
    """The centroid of every cell of a section (a merged cell has several
    polygons) and the cell it belongs to."""
    own, back = np.unique(cells, return_inverse=True)
    area, first = np.zeros(len(own)), np.zeros((len(own), 2))
    for q, i in zip(polys, back):
        r = q - q[0]
        s = np.roll(r, -1, axis=0)
        c = 0.5 * (r[:, 0] * s[:, 1] - s[:, 0] * r[:, 1])
        area[i] += abs(c.sum())
        first[i] += np.sign(c.sum()) * (q[0] * c.sum() + ((r + s) * c[:, None]).sum(axis=0) / 3.0)
    return first / area[:, None], own


def heat_sink(out, lay, cut):
    import matplotlib.pyplot as plt
    turn = math.radians(20.0)
    along = np.array([math.cos(turn), math.sin(turn), 0.0])
    across = np.array([-math.sin(turn), math.cos(turn), 0.0])
    up = np.array([0.0, 0.0, 1.0])
    fig = plt.figure(figsize=(15.0, 11.4), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 0.95])

    def frame(ax, title):
        ax.set_aspect("equal")
        ax.set_title(title, fontsize=13)
        ax.set_xticks([])
        ax.set_yticks([])

    def metal(sec):
        return sec[2]["zone"] == sec[2]["zone"].max()

    # the air between the fins, seen along them
    middle = 0.004 * along
    for i, (run, name) in enumerate(((cut, "cut at the wall"), (lay, "layers on the fins"))):
        ax = fig.add_subplot(gs[0, i])
        sec = cut_section(run, middle, across, up, ["speed", "zone"])
        pc = field(ax, sec, np.where(metal(sec), np.nan, sec[2]["speed"]), (-0.0155, 0.0015, 0.0, 0.0215), (0.0, 4.0), 0.4)
        frame(ax, f"{name}: speed between the fins")
        ax.set_facecolor(GREY)
    fig.colorbar(pc, ax=ax, shrink=0.85, pad=0.01, label="speed (m/s)")

    sec = cut_section(lay, np.array([0.0, 0.0, 0.0101]), [1.0, 0.0, 0.0], [0.0, 1.0, 0.0],
                      ["speed", "temperature", "zone"])
    air = np.where(metal(sec), np.nan, 1.0)
    for i, (values, top, more, title, label) in enumerate((
            (sec[2]["temperature"] - 300.0, 25.0, "max", "temperature in a plane 10 mm above the floor",
             "temperature above the wind (K)"),
            (sec[2]["speed"] * air, 4.5, "neither", "speed in the same plane", "speed (m/s)"))):
        ax = fig.add_subplot(gs[1, i])
        pc = field(ax, sec, values, (-0.03, 0.06, -0.03, 0.03), (0.0, top), 0)
        pc.set_linewidth(0.6)
        ax.set_facecolor(GREY)
        frame(ax, title)
        fig.colorbar(pc, ax=ax, shrink=0.8, pad=0.01, extend=more, label=label)
    save(fig, out, "immersed_layers_heat_sink.png")


def contact(out, both, water, cut):
    import matplotlib.pyplot as plt

    # the case file: normal of the wall, start time, diffusion lengths, effusivities
    n = np.array([0.9063077870366499, 0.42261826174069944])
    t0, a1, a2 = 5.0, 2.0 * math.sqrt(1e-7), 2.0 * math.sqrt(1.5e-7)
    e1, e2 = math.sqrt(0.2 * 2e6), math.sqrt(0.6 * 4e6)
    wall = (e1 * 400.0 + e2 * 300.0) / (e1 + e2)
    end = 15.0

    def exact(s, t):
        return np.where(s < 0.0, wall - (400.0 - wall) * erf(s / (a1 * math.sqrt(t + t0))),
                        wall + (300.0 - wall) * erf(s / (a2 * math.sqrt(t + t0))))

    fig, axes = plt.subplots(2, 2, figsize=(12.6, 11.6), constrained_layout=True)
    box = (0.036, 0.064, 0.036, 0.064)
    secs = {}
    for ax, run, title in ((axes[0, 0], cut, "cut at the wall"),
                           (axes[0, 1], both, "layers on both sides of the wall")):
        sec = secs[run] = section(run)
        pc = field(ax, sec, sec[2]["temperature"], box, (300.0, 400.0), 0.5)
        ends = np.array([0.05, 0.05]) + np.outer([-0.03, 0.03], [-n[1], n[0]])
        ax.plot(ends[:, 0], ends[:, 1], "-", color="k", lw=2.0)
        ax.set_aspect("equal")
        ax.set_title(title, fontsize=12)
        ax.set_xticks(np.arange(0.04, 0.0601, 0.01), ["40", "50", "60"])
        ax.set_yticks(np.arange(0.04, 0.0601, 0.01), ["40", "50", "60"])
        ax.set_xlabel("x (mm)")
        ax.set_ylabel("y (mm)")
    fig.colorbar(pc, ax=axes[0, :], shrink=0.85, pad=0.01, label="temperature (K)")
    secs[water] = section(water)

    ax = axes[1, 0]
    s = np.linspace(-0.012, 0.012, 600)
    ax.plot(1e3 * s, exact(s, end), "-", color="k", lw=1.6, label="exact")
    for run, c, m, name in ((cut, RED, "o", "cut at the wall"), (both, BLUE, "s", "layers on both sides")):
        polys, cells, data, lo, hi = secs[run]
        x, own = centroids(polys, cells)
        d = (x - 0.05) @ n
        far = np.abs((x - 0.05) @ np.array([-n[1], n[0]]))
        keep = (np.abs(d) < 0.012) & (far < 0.02)
        ax.plot(1e3 * d[keep], data["temperature"][own[keep]], m, color=c, ms=5 if m == "o" else 3.5,
                mfc="none", label=name)
    ax.set_xlabel("distance from the wall (mm): plastic left, water right")
    ax.set_ylabel("temperature (K)")
    ax.set_title("cells within 12 mm of the wall, 15 s after the start", fontsize=12)
    ax.legend(fontsize=10)
    ax.grid(True, alpha=0.3)

    ax = axes[1, 1]
    area = 0.1 / n[0] * 0.004
    for run, c, name in ((cut, RED, "cut at the wall"), (water, SAND, "layers in the water only"),
                         (both, BLUE, "layers on both sides")):
        with open(os.path.join(run, "heat.csv"), encoding="utf-8") as f:
            rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
        t = np.array([float(r["time"]) for r in rows])
        q = np.array([float(r["interface-block_heat"]) for r in rows])
        true = e1 * e2 / (e1 + e2) * 100.0 / np.sqrt(math.pi * (t + t0)) * area
        ax.plot(t, 100.0 * (q / true - 1.0), "-", color=c, lw=2.0, label=name)
    ax.axhline(0.0, color="k", lw=1.0)
    ax.set_xlim(0.0, end)
    ax.set_xlabel("time (s)")
    ax.set_ylabel("heat flow through the wall: off the exact one (%)")
    ax.set_title("the same 4 mm background cells", fontsize=12)
    ax.legend(fontsize=10, loc="lower right")
    ax.grid(True, alpha=0.3)
    save(fig, out, "immersed_layers_contact.png")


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
            "y_plus": (y_plus, 3), "contact": (contact, 3),
            "heat_sink": (heat_sink, 2)}
    if len(argv) < 2 or argv[1] not in runs or len(argv) != 3 + runs[argv[1]][1]:
        sys.exit(__doc__)
    import matplotlib

    matplotlib.use("Agg")
    runs[argv[1]][0](*argv[2:])


if __name__ == "__main__":
    main(sys.argv)
