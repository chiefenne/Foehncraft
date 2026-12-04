"""Hero image of the shell and tube heat exchanger: a stepped cutaway with
the hot air on the shell side, the water in the tubes and the steel, all
from one conjugate heat transfer run.

    pip install pyvista h5py matplotlib
    python3 examples/applications/shell_tube_hx/hero.py output/hx_counterflow/fields.vtkhdf hero.png

The housing is opened from above between the tube sheets. In the front
part (towards the water outlet chamber) everything is cut on the mid plane:
the section shows the air temperature around the tubes, the tube walls and
the water inside them. In the rear part the tubes and baffles stand whole,
and stream lines show how the air winds around the baffles. The front end
chamber is cut open too, so the water that leaves the tubes is seen.

Zones (`zone` cell data): 0 housing, 1 water (tube side), 2 air (shell
side), 3 tubesheets, 4 tubes, 5 baffles. Lengths in mm, the axis is y,
z is up. Headless boxes: run under `xvfb-run -a`.
"""
import os
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv

BG = "#0b1220"
HOUSING, WATER, AIR, SHEETS, TUBES, BAFFLES = range(6)
STEEL = (HOUSING, SHEETS, TUBES, BAFFLES)
NEEDED = ("velocity_x", "velocity_y", "velocity_z", "temperature", "zone")
Y_STEP = 150.0  # where the flat section ends and the whole tubes begin (the middle baffle)
Y_OPEN = (-3.0, 292.0)  # the housing is open from above between these


def read(path):
    with h5py.File(path, "r") as f:
        g = f["VTKHDF/internal"]
        miss = [n for n in NEEDED if n not in g["CellData"]]
        if miss:
            sys.exit(f"{path} has no {miss}; it has {sorted(g['CellData'].keys())}")
        if len(g["NumberOfCells"][:]) > 1:
            sys.exit("a run on one partition is expected (the HX runs are threaded, not MPI)")
        pts = g["Points"][:] * 1000.0  # mm
        conn, off, types = g["Connectivity"][:], g["Offsets"][:], g["Types"][:]
        data = {n: g["CellData"][n][:] for n in NEEDED}
    n = np.diff(off)
    cells = np.insert(conn, off[:-1], n)
    grid = pv.UnstructuredGrid(cells, types, pts)
    grid.cell_data["T"] = data["temperature"] - 273.15
    grid.cell_data["zone"] = data["zone"]
    grid.cell_data["U"] = np.column_stack([data["velocity_x"], data["velocity_y"], data["velocity_z"]])
    return grid


def zones(grid, *ids):
    return grid.extract_cells(np.nonzero(np.isin(grid.cell_data["zone"], ids))[0])


def keep(mesh, test):
    c = mesh.cell_centers().points
    return mesh.extract_cells(np.nonzero(test(c))[0])


def main(argv):
    if len(argv) < 3:
        sys.exit(__doc__)
    src, out = argv[1], argv[2]
    size = (3200, 1800)
    grid = read(src)
    air, water, steel = zones(grid, AIR), zones(grid, WATER), zones(grid, *STEEL)

    ta = air.cell_data["T"]
    tw = water.cell_data["T"]
    ts = steel.cell_data["T"]
    alim = (float(np.percentile(ta, 1.0)), float(ta.max()))
    wlim = tuple(float(v) for v in np.percentile(tw, (2.0, 99.5)))
    slim = tuple(float(v) for v in np.percentile(ts, (1.0, 99.5)))
    # the air that leaves: the cells in the outlet nozzle (x > 75 mm)
    ca = air.cell_centers().points
    t_out = float(np.average(ta[ca[:, 0] > 75.0], weights=air.compute_cell_sizes(length=False, area=False)["Volume"][ca[:, 0] > 75.0]))

    Z_IN = float(ca[ca[:, 0] < -85.0, 2].mean())  # the axis of the air inlet nozzle

    def clipped(m, q):
        """The part of m where the point scalar q(points) <= 0, cut smoothly
        through the cells (a cut along whole tets would be ragged)."""
        m = m.cell_data_to_point_data()
        m.point_data["q"] = q(m.points)
        return m.clip_scalar("q", value=0.0, invert=True).extract_surface(algorithm="dataset_surface")

    def front_cut(p):  # the front part (y < Y_STEP) cut on the mid plane
        return np.minimum(np.minimum(p[:, 2], Y_STEP - p[:, 1]), p[:, 1] - Y_OPEN[0])

    def housing_cut(p):  # open from above between the tube sheets, the nozzles kept
        return np.minimum(np.minimum(p[:, 2], 54.0 - np.abs(p[:, 0])), np.minimum(p[:, 1] - Y_OPEN[0], Y_OPEN[1] - p[:, 1]))

    pl = pv.Plotter(off_screen=True, window_size=size)
    pl.set_background(BG, top="#1c2a44")
    smooth = dict(smooth_shading=True, split_sharp_edges=True, specular=0.35, specular_power=18, show_scalar_bar=False)

    # steel: housing opened; tube sheets, tubes and baffles cut in the front part
    hous = zones(grid, HOUSING)
    hc = hous.cell_centers().points
    inlet = (hc[:, 0] < -51.0) & (hc[:, 1] < Y_STEP)  # the air inlet nozzle, cut on its axis
    pl.add_mesh(clipped(hous.extract_cells(np.nonzero(~inlet)[0]), housing_cut), scalars="T", cmap="bone", clim=slim, **smooth)
    pl.add_mesh(clipped(hous.extract_cells(np.nonzero(inlet)[0]), lambda p: p[:, 2] - Z_IN), scalars="T", cmap="bone", clim=slim, **smooth)
    pl.add_mesh(clipped(zones(grid, SHEETS, TUBES, BAFFLES), front_cut), scalars="T", cmap="bone", clim=slim, **smooth)
    # water: in the tubes of the front part and in the front chamber, both cut
    pl.add_mesh(clipped(water, lambda p: np.where(p[:, 1] < Y_STEP, p[:, 2], 1.0)), scalars="T", cmap="GnBu_r", clim=wlim, **smooth)
    # air: the section of the front part
    pl.add_mesh(clipped(air, lambda p: np.where(p[:, 1] < Y_STEP, np.where(p[:, 0] < -51.0, p[:, 2] - Z_IN, p[:, 2]), 1.0)), scalars="T", cmap="plasma", clim=alim, **smooth)

    # air stream lines in the rear part: seeds spread through its upper half,
    # traced both ways (a trace from the inlet alone stops at the first
    # narrow gap between tube and baffle)
    ap = air.cell_data_to_point_data()
    rng = np.random.default_rng(11)
    cand = ca[(ca[:, 1] > Y_STEP + 5.0) & (ca[:, 1] < 292.0) & (ca[:, 2] > 5.0)]
    seeds = pv.PolyData(cand[rng.choice(len(cand), 200, replace=False)])
    sl = ap.streamlines_from_source(seeds, vectors="U", integration_direction="both", max_length=600.0, initial_step_length=0.3, max_step_length=1.5, terminal_speed=1e-3, max_steps=20000, interpolator_type="cell")
    sl = sl.extract_points(np.nonzero((sl.points[:, 1] > Y_STEP) & (sl.points[:, 2] > 0.5))[0], adjacent_cells=False, include_cells=True).extract_surface(algorithm="dataset_surface")
    pl.add_mesh(sl.tube(radius=0.75), scalars="T", cmap="plasma", clim=alim, smooth_shading=True, specular=0.5, show_scalar_bar=False)

    pl.enable_anti_aliasing("ssaa")
    pl.remove_all_lights()
    for pos, inten in (((-300, -200, 420), 0.95), ((350, 500, 200), 0.5), ((0, 150, 600), 0.4)):
        pl.add_light(pv.Light(position=pos, focal_point=(0, 150, 0), intensity=inten, light_type="scene light"))
    pl.camera.position = (-430.0, -230.0, 360.0)
    pl.camera.focal_point = (8.0, 150.0, 18.0)
    pl.camera.up = (0.0, 0.0, 1.0)
    pl.camera.view_angle = 31.0
    raw = out.replace(".png", "_raw.png")
    img = pl.screenshot(raw, return_img=True)

    def at(x, y, z):
        rr = pl.renderer
        rr.SetWorldPoint(x, y, z, 1.0)
        rr.WorldToDisplay()
        d = rr.GetDisplayPoint()
        return d[0] / size[0], d[1] / size[1]

    n_in = ca[ca[:, 0] < -85.0].mean(axis=0)
    n_out = ca[ca[:, 0] > 85.0].mean(axis=0)
    def near(mesh, x, y, top=False):
        """A cell centre of mesh on the section (or on top, for whole parts) close to x, y."""
        c = mesh.cell_centers().points
        c = c[(c[:, 2] > c[:, 2].max() - 3.0)] if top else c[(c[:, 2] > -2.5) & (c[:, 2] < 0.0)]
        return c[np.argmin((c[:, 0] - x) ** 2 + (c[:, 1] - y) ** 2)]

    pa, pw = near(air, -30.0, 125.0), near(water, -10.0, 95.0)
    pt = near(keep(zones(grid, TUBES), lambda c: c[:, 1] > 240.0), 0.0, 262.0, top=True)
    marks = {
        "hot air in, 300 °C": (at(-92.0, n_in[1], Z_IN), (-0.24, -0.04)),
        f"air out, {t_out:.0f} °C": (at(100.0, n_out[1], n_out[2] + 12.0), (0.0, 0.22)),
        "water in, 20 °C": (at(-10.0, 335.0, 100.0), (-0.16, 0.0)),
        "water out": (at(-12.0, -30.0, 100.0), (0.05, 0.1)),
        "water in the tubes": (at(pw[0], pw[1], 0.0), (-0.24, -0.06)),
        "air around the tubes": (at(pa[0], pa[1], 0.0), (-0.22, 0.07)),
        "air winds round the baffles": (at(-20.0, 200.0, 35.0), (-0.12, 0.17)),
        "steel tubes and baffles": (at(pt[0], pt[1], pt[2] + 2.0), (0.25, 0.1)),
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
    ax.text(0.03, 0.94, "Shell and tube heat exchanger", color="white", fontsize=30, fontweight="bold", va="center")
    ax.text(0.03, 0.895, f"Hot air around the tubes, water inside them, steel between: one conjugate heat transfer run cools the air from 300 °C to {t_out:.0f} °C", color="#b9c7d8", fontsize=15, va="center")
    bars = (
        ("air temperature (°C)", "plasma", alim),
        ("steel temperature (°C)", "bone", slim),
        ("water temperature (°C)", "GnBu_r", wlim),
    )
    for i, (label, cmap, lim) in enumerate(bars):
        cax = fig.add_axes((0.12 + 0.27 * i, 0.075, 0.21, 0.016))
        cb = fig.colorbar(matplotlib.cm.ScalarMappable(matplotlib.colors.Normalize(*lim), cmap), cax=cax, orientation="horizontal")
        cb.set_label(label, color="white", fontsize=11, labelpad=4)
        cb.ax.xaxis.set_tick_params(color="white", labelcolor="white", labelsize=10)
        cb.locator = matplotlib.ticker.MaxNLocator(5)
        cb.update_ticks()
        cb.outline.set_edgecolor("#b9c7d8")
    ax.text(0.985, 0.94, "Foehncraft · k-ω SST, coupled solver, 478k cells", color="#8fa3b8", fontsize=11, ha="right", va="center")
    fig.savefig(out, dpi=200, facecolor=BG)
    os.remove(raw)
    print(out)


if __name__ == "__main__":
    main(sys.argv)
