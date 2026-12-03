"""Hero image of the box furnace of the radiation gallery: a cutaway of the
chamber with the gas temperature of the flame, the net radiative flux into
the walls and the cooled tubes, and the paths of traced bundles, all from
one call of the Monte Carlo radiation solver.

    pip install gmsh meshio pyvista matplotlib
    python3 examples/meshes/furnace.py --out output/furnace.msh
    cargo run --release -p foehncraft-radiation --example furnace -- \\
        output/furnace.msh output/furnace 8000000 120
    python3 examples/applications/radiation_furnace/hero.py \\
        output/furnace.msh output/furnace hero.png

The furnace is symmetric about its mid-depth plane (y = 1 m), where the
flame burns. The half towards the viewer is taken off down to that plane,
which shows the gas temperature; behind the tube bank the plane is cut away
in a step and the far half of the chamber shows its side wall. The walls,
floor and tubes carry the net radiative flux into them, smoothed over
patches of about 0.25 m (Monte Carlo noise per face). In front of the plane
run the traced bundle paths of the near half, cyan from the gas, magenta
from the walls, fading as the gas absorbs their energy.

The gas temperature and absorption are prescribed (the flame of
crates/foehncraft-radiation/examples/furnace.rs); the radiation (fluxes,
paths) is the solver's.
"""
import csv
import os
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import meshio
import numpy as np
import pyvista as pv

BG = "#0b1220"
LENGTH, DEPTH, HEIGHT = 4.0, 2.0, 2.5
MID = DEPTH / 2
STEP = 2.7  # x where the mid plane is cut away to show the far half
TUBE_R, TUBE_Z = 0.08, 2.1
BURNER_Z, BURNER_R = 0.9, 0.25
OUTLET = (0.6, 1.4, 1.75, 2.35)  # y0, y1, z0, z1 in the back wall
TUBE_X = [0.9 + 0.4 * i for i in range(7)]
GAS, WALL = "#2ee6ff", "#ff4fd8"
NPATHS = 45  # paths drawn of those traced


def rows(path):
    with open(path, newline="") as f:
        r = list(csv.DictReader(f))
    if not r:
        sys.exit(f"{path} is empty")
    return r


def col(r, key, cast=float):
    if key not in r[0]:
        sys.exit(f"no column {key!r}; the columns are {list(r[0])}")
    return np.array([cast(x[key]) for x in r])


def smooth(points, values, weights, sigma):
    """Weighted Gaussian mean of values at the points (Monte Carlo noise)."""
    out = np.empty(len(points))
    for a in range(0, len(points), 2000):
        d2 = ((points[a : a + 2000, None, :] - points[None, :, :]) ** 2).sum(-1)
        k = np.exp(-0.5 * d2 / sigma**2) * weights[None, :]
        out[a : a + 2000] = (k * values[None, :]).sum(1) / k.sum(1)
    return out


def main(argv):
    if len(argv) < 4:
        sys.exit(__doc__)
    msh, run, out = argv[1:4]
    size = (3200, 1800)

    m = meshio.read(msh)
    tets = np.vstack([c.data for c in m.cells if c.type == "tetra"])
    grid = pv.UnstructuredGrid({pv.CellType.TETRA: tets}, m.points)
    cells = rows(os.path.join(run, "cells.csv"))
    cx = np.column_stack([col(cells, k) for k in "xyz"])
    idx = grid.find_closest_cell(cx)
    t = np.full(grid.n_cells, np.nan)
    t[idx] = col(cells, "temperature")
    if np.isnan(t).any():
        sys.exit("cells.csv does not cover the mesh: other mesh than the run?")
    grid.cell_data["T"] = t - 273.15
    gp = grid.cell_data_to_point_data()

    # the walls: the boundary faces with the smoothed net flux into them
    walls = rows(os.path.join(run, "walls.csv"))
    wx = np.column_stack([col(walls, k) for k in "xyz"])
    area = col(walls, "area")
    net = col(walls, "net") * 1e-3  # kW/m2
    kind = col(walls, "boundary", str)
    surf = grid.extract_surface(algorithm="dataset_surface")
    sc = surf.cell_centers().points
    # nearest wall row of each surface face (same faces, other order)
    near = np.empty(len(sc), int)
    for a in range(0, len(sc), 2000):
        near[a : a + 2000] = ((sc[a : a + 2000, None, :] - wx[None, :, :]) ** 2).sum(-1).argmin(1)
    q = np.empty(len(wx))
    for k in np.unique(kind):  # smoothed within each patch only
        s = kind == k
        q[s] = smooth(wx[s], net[s], area[s], 0.12)
    surf.cell_data["q"] = q[near]
    surf.cell_data["kind"] = np.array([{"tubes": 1, "outlet": 2, "burner": 3}.get(k, 0) for k in kind[near]])
    c = sc
    on = lambda cond: surf.extract_cells(np.nonzero(cond)[0]).extract_surface(algorithm="dataset_surface")
    k = surf.cell_data["kind"]
    eps = 1e-6
    box = k != 1
    tubes = on(k == 1)
    # floor and the front/back walls of the near half, the far side wall and
    # far floor/end walls behind the step
    floor = on(box & (c[:, 2] < eps))
    front = on(box & (c[:, 0] < eps))
    far = on(box & (c[:, 1] > DEPTH - eps))
    qlim = (0.0, float(np.percentile(q[kind == "tubes"], 99.0)))

    pl = pv.Plotter(off_screen=True, window_size=size)
    pl.set_background(BG, top="#1c2a44")
    sm = dict(smooth_shading=False, specular=0.2, show_scalar_bar=False)
    for w in (floor, front, far):
        pl.add_mesh(w, scalars="q", cmap="viridis", clim=qlim, **sm)
    pl.add_mesh(tubes, scalars="q", cmap="viridis", clim=qlim, smooth_shading=True, specular=0.5, show_scalar_bar=False)
    # the edges of the chamber, so the open sides read
    pl.add_mesh(pv.Box((0, LENGTH, 0, DEPTH, 0, HEIGHT)).extract_feature_edges(), color="#6f86a6", line_width=1.5, opacity=0.6)

    # the mid plane with the gas temperature, cut away behind the tubes
    plane = gp.slice(normal="y", origin=(0, MID - 1e-4, 0))
    plane = plane.clip(normal="x", origin=(STEP, 0, 0))
    tr = (800.0, float(np.nanmax(t)) - 273.15)
    pl.add_mesh(plane, scalars="T", cmap="inferno", clim=tr, show_scalar_bar=False, lighting=False)
    # the step: the far half of the plane drawn as a thin glowing edge
    pl.add_mesh(pv.Line((STEP, MID, 0), (STEP, MID, HEIGHT)), color="#ffb347", line_width=3)
    # the burner disc (its near half, in front of the plane) and the flue
    # gas opening in the back wall, drawn as outlines
    ang = np.linspace(0.5 * np.pi, 1.5 * np.pi, 60)
    ring = np.column_stack([np.full_like(ang, 0.01), MID + BURNER_R * np.cos(ang), BURNER_Z + BURNER_R * np.sin(ang)])
    pl.add_mesh(pv.lines_from_points(ring).tube(radius=0.014), color="#ffd27a", lighting=False)
    y0, y1, z0, z1 = OUTLET
    pl.add_mesh(pv.lines_from_points(np.array([(LENGTH, y0, z0), (LENGTH, y1, z0), (LENGTH, y1, z1), (LENGTH, y0, z1), (LENGTH, y0, z0)])).tube(radius=0.008), color="#ffd27a", lighting=False)

    # the paths of the near half (segments clipped at the mid plane)
    paths = {}
    for r in rows(os.path.join(run, "paths.csv")):
        p = paths.setdefault(int(r["path"]), {"src": r["source"], "x": [], "f": []})
        p["x"].append((float(r["x"]), float(r["y"]), float(r["z"])))
        p["f"].append(float(r["fraction"]))
    levels = {(s, b): [] for s in ("gas", "wall") for b in range(4)}
    keep = sorted(paths)[:: max(1, len(paths) // NPATHS)]
    for p in (paths[i] for i in keep):
        x, f = np.array(p["x"]), np.array(p["f"])
        src = "gas" if p["src"] == "gas" else "wall"
        for i in range(len(x) - 1):
            a, b = x[i], x[i + 1]
            if np.linalg.norm(b - a) < 1e-9:
                continue
            ya, yb = a[1] - MID, b[1] - MID
            if ya >= 0 and yb >= 0:
                continue
            if ya * yb < 0:  # clip at the plane
                s = ya / (ya - yb)
                cut = a + s * (b - a)
                a, b = (a, cut) if ya < 0 else (cut, b)
            lvl = min(3, int(f[i] * 4))
            levels[(src, lvl)].append((a, b))
    for (src, lvl), segs in levels.items():
        if not segs:
            continue
        pts = np.array([q_ for s in segs for q_ in s])
        lines = np.hstack([[2, 2 * i, 2 * i + 1] for i in range(len(segs))])
        poly = pv.PolyData(pts, lines=lines)
        pl.add_mesh(poly.tube(radius=0.004 + 0.0025 * lvl), color=GAS if src == "gas" else WALL, opacity=0.3 + 0.22 * lvl, lighting=False)

    pl.enable_anti_aliasing("ssaa")
    pl.remove_all_lights()
    for pos, inten in (((8, -6, 7), 0.9), ((-3, -3, 5), 0.45), ((2, 1, 9), 0.4)):
        pl.add_light(pv.Light(position=pos, focal_point=(2, 1, 1), intensity=inten, light_type="scene light"))
    pl.camera.position = (8.3, -5.5, 4.4)
    pl.camera.focal_point = (1.85, 1.0, 0.9)
    pl.camera.up = (0.0, 0.0, 1.0)
    pl.camera.view_angle = 30.0
    raw = out.replace(".png", "_raw.png")
    img = pl.screenshot(raw, return_img=True)

    def at(x, y, z):
        r = pl.renderer
        r.SetWorldPoint(x, y, z, 1.0)
        r.WorldToDisplay()
        d = r.GetDisplayPoint()
        return d[0] / size[0], d[1] / size[1]

    marks = {
        "burner": (at(0.01, MID - BURNER_R, BURNER_Z), (-0.07, 0.06)),
        "flue gas opening": (at(LENGTH, 1.4, 2.35), (0.06, 0.1)),
        "flame": (at(1.2, MID, 1.25), (-0.1, -0.28)),
        "cooled tubes": (at(TUBE_X[5], 0.1, TUBE_Z + TUBE_R), (0.04, 0.12)),
        "refractory wall": (at(3.5, DEPTH, 1.0), (0.1, 0.06)),
        "floor": (at(3.4, 0.3, 0.0), (0.12, -0.04)),
    }
    pl.close()

    fig = plt.figure(figsize=(16, 9), dpi=200, facecolor=BG)
    ax = fig.add_axes((0, 0, 1, 1))
    ax.imshow(img, extent=(0, 1, 0, 1), aspect="auto")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    for name, (xy, d) in marks.items():
        ax.annotate(name, xy=xy, xytext=(xy[0] + d[0], xy[1] + d[1]), color="white", fontsize=15, fontweight="bold", ha="center", va="center", arrowprops=dict(arrowstyle="-", color="white", lw=1.1, shrinkA=6, shrinkB=2))
    tube_kw = float((area * net)[kind == "tubes"].sum())
    tube_area = float(area[kind == "tubes"].sum())
    ax.text(0.03, 0.94, "Radiation in a furnace", color="white", fontsize=30, fontweight="bold", va="center")
    ax.text(0.03, 0.895, f"Monte Carlo bundles from the flame and the walls: the cooled tubes take up {tube_kw:.0f} kW ({tube_kw / tube_area:.0f} kW/m²)", color="#b9c7d8", fontsize=15, va="center")
    ax.text(0.03, 0.86, "paths: from the gas", color=GAS, fontsize=13, va="center")
    ax.text(0.155, 0.86, "from the walls", color=WALL, fontsize=13, va="center")
    ax.text(0.235, 0.86, "· fading as the gas absorbs", color="#8fa3b8", fontsize=13, va="center")
    bars = (("gas temperature (°C)", "inferno", tr), ("net radiative flux into walls and tubes (kW/m²)", "viridis", qlim))
    for i, (label, cmap, lim) in enumerate(bars):
        cax = fig.add_axes((0.2 + 0.36 * i, 0.075, 0.24, 0.016))
        cb_ = fig.colorbar(matplotlib.cm.ScalarMappable(matplotlib.colors.Normalize(*lim), cmap), cax=cax, orientation="horizontal")
        cb_.set_label(label, color="white", fontsize=11, labelpad=4)
        cb_.ax.xaxis.set_tick_params(color="white", labelcolor="white", labelsize=10)
        cb_.locator = matplotlib.ticker.MaxNLocator(6)
        cb_.update_ticks()
        cb_.outline.set_edgecolor("#b9c7d8")
    ax.text(0.985, 0.94, "Foehncraft · near half cut away at the flame plane", color="#8fa3b8", fontsize=11, ha="right", va="center")
    fig.savefig(out, dpi=200, facecolor=BG)
    os.remove(raw)
    print(out)


if __name__ == "__main__":
    main(sys.argv)
