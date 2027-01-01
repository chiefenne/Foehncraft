"""Pictures of a pour that `pour.run` solved with particles and as a volume of fluid (step 42, PO1).

    python3 -m tools.plot.pour views OUT.png RUN [T,T,T]   the liquid at some times, a row for each solver
    python3 -m tools.plot.pour report OUT.png RUN          radius, height, mass and load over time (pour.csv)

RUN is the output folder of `pour.run` or `pour.report`: `pour.json` and the
folders `particles` and `vof`. Needs `pip install h5py numpy matplotlib`,
`views` also pyvista (on a machine without a screen with OSMesa or EGL:
`apt install libosmesa6`).
"""

import json
import os
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.plot.colormaps import RAINBOW
from tools.plot.vtkhdf import internal

DPI = 110
NAMES = {"particles": "particles", "vof": "volume of fluid"}
COLOURS = {"particles": "#d1351f", "vof": "#1f6fd0"}


def files(run, solver):
    """Times and paths of the fields of a run, from series.json."""
    key = "particles" if solver == "particles" else "fields"
    folder = os.path.join(run, solver)
    with open(os.path.join(folder, "series.json"), encoding="utf-8") as f:
        entries = json.load(f)["entries"]
    return [(e["time"], os.path.join(folder, e["files"][key])) for e in entries]


def take(group, path, *names):
    for n in names:
        if n not in group:
            raise SystemExit(f"{path} has no field `{n}`; it has {', '.join(sorted(group))}")
    return [group[n][:] for n in names]


def particles(path):
    """The particles of the liquid and whether a nozzle holds them; the
    particles of the surface they fall onto; the spacing."""
    with h5py.File(path, "r") as f:
        root = f["VTKHDF"]
        kind, nozzle, volume = take(root["PointData"], path, "kind", "nozzle", "volume")
        x = root["Points"][:].astype(float)
    liquid = kind == 0
    return x[liquid], nozzle[liquid] > 0, x[~liquid], float(volume[liquid].max()) ** (1 / 3)


def cells(path):
    """The mesh of hexahedra with the share of liquid at its nodes."""
    import pyvista as pv

    with h5py.File(path, "r") as f:
        g = internal(f)
        points, nodes = g["Points"][:], g["Connectivity"][:].reshape(-1, 8).astype(np.int64)
        (share,) = take(g["CellData"], path, "volume_fraction")
    n = len(nodes)
    grid = pv.UnstructuredGrid(np.c_[np.full(n, 8), nodes].ravel(), np.full(n, pv.CellType.HEXAHEDRON), points)
    grid.cell_data["volume_fraction"] = share
    return grid.cell_data_to_point_data()


def scene(solver, path, top, plate):
    """One picture of the liquid on its plate."""
    import pyvista as pv

    p = pv.Plotter(off_screen=True, window_size=(900, 560), lighting="three lights")
    lo, hi = plate
    p.add_mesh(pv.Box((lo[0], hi[0], lo[1], hi[1], -0.004, 0.0)), color="#aab2bb", ambient=0.2)
    look = {"scalars": "height", "cmap": RAINBOW, "clim": (0, 1e3 * top), "show_scalar_bar": False, "smooth_shading": True, "specular": 0.35}
    if solver == "particles":
        x, held, _, spacing = particles(path)
        ball = pv.Sphere(radius=0.62 * spacing, theta_resolution=14, phi_resolution=10)
        for some, colour in ((x[~held], None), (x[held], "#5b636b")):
            if len(some):
                c = pv.PolyData(some)
                c["height"] = 1e3 * some[:, 2]
                b = c.glyph(geom=ball, scale=False, orient=False)
                p.add_mesh(b, **(look if colour is None else {"color": colour, "smooth_shading": True}))
    else:
        # closed where the liquid meets the plate and the lid of the mesh
        s = cells(path).clip_scalar("volume_fraction", value=0.5, invert=False).extract_surface(algorithm="dataset_surface")
        if s.n_points:
            s["height"] = 1e3 * s.points[:, 2]
            p.add_mesh(s, split_sharp_edges=True, feature_angle=50, **look)
    mid = 0.5 * (lo + hi)
    size = float(max(hi - lo))
    p.camera_position = [(mid[0] - 0.55 * size, mid[1] - 1.35 * size, 0.95 * size), (mid[0], mid[1], 0.12 * size), (0, 0, 1)]
    p.camera.view_angle = 29
    p.set_background("white")
    p.enable_anti_aliasing("ssaa")
    im = p.screenshot(return_img=True)
    p.close()
    return im


def views(out, run, times=""):
    """The liquid at some times, a row for each solver."""
    solvers = [s for s in NAMES if os.path.isfile(os.path.join(run, s, "series.json"))]
    last = files(run, solvers[0])[-1][0]
    times = [float(t) for t in times.split(",")] if times else [0.3 * last, 0.6 * last, last]
    rows = read(run)
    # what the colours span: the height of the pool, not of the stream
    top = 1.15 * max(r["height"] for s in solvers for r in rows[s])
    # both solvers on the same plate: as large as the walls of the particles
    # or as the mesh, whichever is there
    if "particles" in solvers:
        wall = particles(files(run, "particles")[0][1])[2]
        plate = wall.min(axis=0)[:2], wall.max(axis=0)[:2]
    else:
        b = cells(files(run, "vof")[0][1]).bounds
        plate = np.array([b[0], b[2]]), np.array([b[1], b[3]])
    fig, axes = plt.subplots(len(solvers), len(times), figsize=(4.4 * len(times), 2.9 * len(solvers) + 0.7), squeeze=False)
    fig.subplots_adjust(left=0.03, right=0.995, top=0.95, bottom=0.16 if len(solvers) > 1 else 0.24, wspace=0.01, hspace=0.06)
    for i, s in enumerate(solvers):
        for k, t in enumerate(times):
            time, path = min(files(run, s), key=lambda f, t=t: abs(f[0] - t))
            a = axes[i][k]
            a.imshow(scene(s, path, top, plate))
            a.set(xticks=[], yticks=[])
            for side in a.spines.values():
                side.set_visible(False)
            if i == 0:
                a.set_title(f"t = {time:.2f} s")
            if k == 0:
                a.set_ylabel(NAMES[s], fontsize=12)
    m = plt.cm.ScalarMappable(plt.Normalize(0, 1e3 * top), RAINBOW)
    fig.colorbar(m, cax=fig.add_axes([0.3, 0.085, 0.4, 0.022]), orientation="horizontal", extend="max", label="height over the plate (mm)")
    fig.savefig(out, dpi=DPI)


def read(run):
    with open(os.path.join(run, "pour.json"), encoding="utf-8") as f:
        return {r["solver"]: r["rows"] for r in json.load(f)["runs"]}


def report(out, run):
    """The numbers of the report over time, both solvers in each panel."""
    runs = read(run)
    fig, ax = plt.subplots(1, 4, figsize=(15, 3.7), constrained_layout=True)
    for s, rows in runs.items():
        t = [r["time"] for r in rows]
        look = {"color": COLOURS[s], "marker": "o", "ms": 3.5, "lw": 1.4, "label": NAMES[s]}
        ax[0].plot(t, [1e3 * r["radius"] for r in rows], **look)
        ax[1].plot(t, [1e3 * r["height"] for r in rows], **look)
        ax[2].plot(t, [1e3 * r["poured"] for r in rows], **look)
        ax[3].plot(t, [r["load"] for r in rows], **look)
    rows = next(iter(runs.values()))
    t = [r["time"] for r in rows]
    ax[2].plot(t, [1e3 * r["asked"] for r in rows], "k--", lw=1, label="asked for")
    ax[3].plot(t, [9.81 * r["asked"] for r in rows], "k--", lw=1, label="weight of what was asked for")
    for a, label in zip(ax, ("radius of the covered area (mm)", "greatest height (mm)", "poured (g)", "load on the surface (N)")):
        a.set(xlabel="time (s)", title=label, ylim=(0, None))
        a.grid(alpha=0.3)
        a.legend(fontsize=8)
    fig.savefig(out, dpi=DPI)


def main(argv):
    if len(argv) < 4 or argv[1] not in ("views", "report"):
        raise SystemExit(__doc__)
    {"views": views, "report": report}[argv[1]](*argv[2:])
    print(f"wrote {argv[2]}")


if __name__ == "__main__":
    main(sys.argv)
