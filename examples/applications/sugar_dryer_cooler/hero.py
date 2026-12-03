"""Hero image of the sugar fluid bed dryer-cooler: a cutaway of the trough
with the moisture and the temperature of the crystals in the bed and the
hot and cool air through it, all from one run.

    pip install pyvista h5py matplotlib
    python3 examples/applications/sugar_dryer_cooler/hero.py output/sugar_dryer_cooler hero.png [--time 45]

The half model is mirrored to the whole trough. The half as meshed
(towards the viewer) shows the bed of the dryer with the moisture of the
crystals; the mirrored far half shows the temperature of the crystals on the middle plane and on
the bed surface, and the air in stream lines coloured by its temperature.
The crystals on the bed surface are drawn far larger than they are
(0.6 mm), coloured by the moisture of the bed beneath them.

The stream lines start in the air chambers; the layers of graded
resistance on both sides of the bed are drawn as part of the bed.
"""
import argparse
import json
import os
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv

NEEDED = ("velocity_x", "velocity_y", "velocity_z", "temperature", "matrix_temperature", "matrix_moisture", "zone")
BG = "#0b1220"
# wet = a mid blue, not black: the bed and the crystals stay readable
WET = matplotlib.colors.LinearSegmentedColormap.from_list("wet", matplotlib.colormaps["YlGnBu"](np.linspace(0.0, 0.78, 256)))
AIR = "RdYlBu_r"
STEEL = "#3a4a5e"


def pick(run, time):
    """The written state nearest to `time` (series.json); default: the last."""
    with open(os.path.join(run, "series.json")) as f:
        entries = [e for e in json.load(f)["entries"] if "fields" in e.get("files", {})]
    if not entries:
        sys.exit(f"{run}/series.json lists no fields file")
    e = entries[-1] if time is None else min(entries, key=lambda e: abs(float(e["time"]) - time))
    return os.path.join(run, e["files"]["fields"]), float(e["time"])


def read(path):
    with h5py.File(path, "r") as f:
        g = f["VTKHDF/internal"]
        have = sorted(g["CellData"].keys())
        miss = [n for n in NEEDED if n not in g["CellData"]]
        if miss:
            sys.exit(f"{path} has no {miss}; it has {have}")
        pts = g["Points"][:]
        conn, off, types = g["Connectivity"][:], g["Offsets"][:], g["Types"][:]
        data = {n: g["CellData"][n][:] for n in NEEDED}
        ghost = g["CellData"]["vtkGhostType"][:] if "vtkGhostType" in g["CellData"] else np.zeros(len(types), np.uint8)
        names = [n.decode().strip() for n in g["FieldData/zone_names"][:]]
        pieces = list(zip(g["NumberOfPoints"][:], g["NumberOfCells"][:], g["NumberOfConnectivityIds"][:]))
    cells, p0, k0, o0 = [], 0, 0, 0
    for npts, ncell, nconn in pieces:
        o = off[o0 : o0 + ncell + 1]
        k = conn[k0 : k0 + nconn] + p0
        n = np.diff(o)
        part = np.empty(nconn + ncell, dtype=np.int64)
        pos = o[:-1] + np.arange(ncell)
        part[pos] = n
        mask = np.ones(len(part), bool)
        mask[pos] = False
        part[mask] = k
        cells.append(part)
        p0, k0, o0 = p0 + npts, k0 + nconn, o0 + ncell + 1
    grid = pv.UnstructuredGrid(np.concatenate(cells), types, pts)
    for k, v in data.items():
        grid.cell_data[k] = v
    grid.cell_data["U"] = np.column_stack([data["velocity_x"], data["velocity_y"], data["velocity_z"]])
    if len(pieces) > 1:
        grid = grid.extract_cells(np.nonzero(ghost == 0)[0]).clean(tolerance=1e-9)
    return grid, {n.split("=", 1)[1]: int(n.split("=", 1)[0]) for n in names}


def mirror(mesh):
    m = mesh.copy()
    m.points[:, 2] *= -1.0
    for store in (m.cell_data, m.point_data):
        if "U" in store:
            v = np.array(store["U"])
            v[:, 2] *= -1.0
            store["U"] = v
    return m


def select(mesh, keep):
    return mesh.extract_cells(np.nonzero(keep)[0])


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("run")
    ap.add_argument("out")
    ap.add_argument("--time", type=float, default=None, help="the written state nearest to this time (s); default: the last")
    a = ap.parse_args()
    size = (3200, 1800)
    path, t_shown = pick(a.run, a.time)
    grid, zone = read(path)
    z = grid.cell_data["zone"]
    grid.cell_data["Tair"] = grid.cell_data["temperature"] - 273.15
    b = grid.bounds
    L, W, H = b[1], b[5], b[3]
    bed_ids = [zone["bed"]]
    bed = select(grid, np.isin(z, bed_ids))
    bed.cell_data["X"] = bed.cell_data["matrix_moisture"] * 100.0  # %
    bed.cell_data["Ts"] = bed.cell_data["matrix_temperature"] - 273.15
    air = select(grid, ~np.isin(z, bed_ids))
    bb = bed.bounds
    y0, y1 = bb[2], bb[3]

    pl = pv.Plotter(off_screen=True, window_size=size)
    pl.set_background(BG, top="#1c2a44")
    smooth = dict(smooth_shading=False, specular=0.25, specular_power=14, show_scalar_bar=False)

    xr = (0.0, float(np.percentile(bed.cell_data["X"], 99.5)))
    tr = (20.0, 80.0)
    # the far half: sugar temperature on the bed (its middle plane shows
    # where the near half is cut away over the cooler)
    far = mirror(bed).extract_surface(algorithm="dataset_surface")
    pl.add_mesh(far, scalars="Ts", cmap="inferno", clim=tr, **smooth)
    # the near half: the bed of the dryer with the moisture
    xcut = 0.90
    c = bed.cell_centers().points
    near = select(bed, c[:, 0] < xcut).extract_surface(algorithm="dataset_surface")
    pl.add_mesh(near, scalars="X", cmap=WET, clim=xr, **smooth)

    # the trough: back wall, ends, floor, partitions (far half only), and
    # the outline of the whole box
    pl.add_mesh(pv.Box((0, L, 0, H, -W - 0.01, -W)), color=STEEL, specular=0.3)
    for xe in (-0.01, L):
        pl.add_mesh(pv.Box((xe, xe + 0.01, 0, H, -W, 0)), color=STEEL, specular=0.3, opacity=0.55)
    pl.add_mesh(pv.Box((0.88, 0.92, 0, y0 - 0.03, -W, 0)), color="#506278", specular=0.3)
    pl.add_mesh(pv.Box((0.88, 0.92, 0.40, H, -W, 0)), color="#506278", specular=0.3, opacity=0.8)
    outline = pv.Box((0, L, 0, H, -W, W)).extract_feature_edges()
    pl.add_mesh(outline, color="#8fa3b8", line_width=2.0)
    # distributor plate
    pl.add_mesh(pv.Box((0, L, y0 - 0.032, y0 - 0.03, -W, W)), color="#9fb2c6", opacity=0.35)
    # fan boxes under the chambers and the two exhaust stacks
    for (xa, xb), col in (((0.15, 0.73), "#e0502e"), ((1.05, 1.45), "#3a8ee0")):
        pl.add_mesh(pv.Box((xa, xb, -0.10, -0.005, -0.22, 0.22)), color=STEEL, specular=0.4)
        for xa_ in np.linspace(xa + 0.08, xb - 0.08, 3):
            pl.add_mesh(pv.Arrow((xa_, -0.10, 0.25), (0, 1, 0), scale=0.16, tip_length=0.35, tip_radius=0.12, shaft_radius=0.045), color=col, specular=0.4)
    for xa, xb in ((0.30, 0.60), (1.10, 1.40)):
        pl.add_mesh(pv.Box((xa, xb, H, H + 0.16, -0.12, 0.12)), color=STEEL, specular=0.3, opacity=0.9)

    # the air: stream lines from the floors of the two chambers (far half)
    rng = np.random.default_rng(11)
    seeds = []
    for xa, xb, n in ((0.04, 0.84, 70), (0.96, 1.56, 55)):
        seeds.append(np.column_stack([rng.uniform(xa, xb, n), rng.uniform(0.02, 0.08, n), rng.uniform(0.03, W - 0.03, n)]))
    full = grid.cell_data_to_point_data()
    sl = full.streamlines_from_source(pv.PolyData(np.vstack(seeds)), vectors="U", integration_direction="forward", max_length=6.0, initial_step_length=0.2, step_unit="cl", max_step_length=0.5, terminal_speed=1e-5, max_steps=20000)
    if sl.n_points:
        # only the pieces in the free air are drawn; in the bed they would
        # hide it
        below = sl.clip(normal=(0, 1, 0), origin=(0, y0 - 0.03, 0), invert=True)
        above = sl.clip(normal=(0, -1, 0), origin=(0, y1 + 0.03, 0), invert=True)
        # far half: chambers and hoods; near half: the chambers only (in
        # front of the bed they would hide it)
        for part, both in ((below, True), (above, False)):
            if part.n_points:
                part = part.extract_surface(algorithm="dataset_surface")
                part.point_data["Tair"] = part.point_data["temperature"] - 273.15
                for m in ((mirror(part), part) if both else (mirror(part),)):
                    pl.add_mesh(m.tube(radius=0.0035), scalars="Tair", cmap=AIR, clim=tr, smooth_shading=True, specular=0.5, show_scalar_bar=False)

    # the crystals: on the surface of the near half of the dryer bed
    top = near.extract_cells(np.nonzero(near.cell_normals[:, 1] > 0.9)[0])
    tc = top.cell_centers().points
    n = 420
    i = rng.integers(0, len(tc), n)
    pts = tc[i] + np.column_stack([rng.uniform(-0.01, 0.01, n), np.full(n, 0.004), rng.uniform(-0.01, 0.01, n)])
    keep = (pts[:, 2] > 0.02) & (pts[:, 0] > 0.02) & (pts[:, 0] < xcut - 0.02)
    pts, i = pts[keep], i[keep]
    cr = pv.PolyData(pts)
    cr.point_data["X"] = top.cell_data["X"][i]
    rot = rng.normal(size=(len(pts), 3))
    cr.point_data["dir"] = rot / np.linalg.norm(rot, axis=1, keepdims=True)
    glyph = cr.glyph(orient="dir", scale=False, factor=0.011, geom=pv.Box((-0.5, 0.5, -0.35, 0.35, -0.3, 0.3)))
    pl.add_mesh(glyph, scalars="X", cmap=WET, clim=xr, specular=0.7, specular_power=30, show_scalar_bar=False)

    pl.enable_anti_aliasing("ssaa")
    pl.remove_all_lights()
    for pos, inten in (((-1.5, 2.5, 2.5), 0.95), ((3.0, 1.8, -1.0), 0.5), ((0.8, 3.0, 0.0), 0.45)):
        pl.add_light(pv.Light(position=pos, focal_point=(0.8, 0.3, 0.0), intensity=inten, light_type="scene light"))
    pl.camera.position = (-0.75, 1.75, 2.95)
    pl.camera.focal_point = (0.82, 0.30, -0.05)
    pl.camera.up = (0.0, 1.0, 0.0)
    pl.camera.view_angle = 27.0
    raw = a.out.replace(".png", "_raw.png")
    img = pl.screenshot(raw, return_img=True)

    def at(x, y, zz):
        r = pl.renderer
        r.SetWorldPoint(x, y, zz, 1.0)
        r.WorldToDisplay()
        d = r.GetDisplayPoint()
        return d[0] / size[0], d[1] / size[1]

    marks = {
        "hot air 80 °C": (at(0.2, -0.05, 0.25), (-0.09, -0.05)),
        "cool air 20 °C": (at(1.4, -0.05, 0.25), (0.09, -0.04)),
        "wet sugar crystals": (at(0.25, y1 + 0.01, 0.2), (-0.08, 0.14)),
        "drying front": (at(0.6, 0.5 * (y0 + y1), W), (0.0, -0.17)),
        "dryer": (at(0.44, H, 0.0), (0.0, 0.12)),
        "cooler": (at(1.25, H, 0.0), (0.0, 0.12)),
        "sugar cools": (at(1.3, 0.5 * (y0 + y1), 0.0), (0.09, 0.07)),
        "moist exhaust air": (at(0.33, H + 0.1, 0.12), (-0.14, 0.0)),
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
    ax.text(0.03, 0.94, "Fluid bed dryer-cooler for sugar", color="white", fontsize=30, fontweight="bold", va="center")
    ax.text(0.03, 0.895, f"wet crystals (1 % moisture, 50 °C) in hot and cool air, {t_shown:.0f} s after the start", color="#b9c7d8", fontsize=15, va="center")
    bars = (
        ("moisture of the sugar (%)", WET, xr),
        ("temperature of the sugar (°C)", "inferno", tr),
        ("air temperature (°C)", AIR, tr),
    )
    for k, (label, cmap, lim) in enumerate(bars):
        cax = fig.add_axes((0.06 + 0.31 * k, 0.075, 0.24, 0.016))
        cb_ = fig.colorbar(matplotlib.cm.ScalarMappable(matplotlib.colors.Normalize(*lim), cmap), cax=cax, orientation="horizontal")
        cb_.set_label(label, color="white", fontsize=11, labelpad=4)
        cb_.ax.xaxis.set_tick_params(color="white", labelcolor="white", labelsize=10)
        cb_.locator = matplotlib.ticker.MaxNLocator(5)
        cb_.update_ticks()
        cb_.outline.set_edgecolor("#b9c7d8")
    ax.text(0.985, 0.94, "Foehncraft · crystals drawn enlarged", color="#8fa3b8", fontsize=11, ha="right", va="center")
    fig.savefig(a.out, dpi=200, facecolor=BG)
    os.remove(raw)
    print(a.out)


if __name__ == "__main__":
    main()
