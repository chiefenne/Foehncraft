"""Pictures of the pours that are held against exact results, and of the pour over a surface (step 42, PO6).

    python3 -m tools.plot.pour_spread pools OUT.png HONEY PASTE      the two pools with their exact lines
    python3 -m tools.plot.pour_spread surface OUT.png RUN [T,T,T]    honey on the STL surface, a row for each solver

HONEY, PASTE and RUN are output folders of `pour.run`. Needs `pip install
h5py numpy matplotlib`, `surface` also pyvista (see tools/plot/pour.py).
"""

import os
import sys
import tomllib

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.check.pour_spread import G, HONEY, PASTE, fed_pool, half, huppert, pool_at_rest
from tools.plot.colormaps import RAINBOW
from tools.plot.pour import COLOURS, DPI, NAMES, files, particles, read, take
from tools.plot.vtkhdf import internal


def near(run, solver, t):
    return min(files(run, solver), key=lambda f: abs(f[0] - t))


def speeds(path):
    """Place and speed (mm/s) of the free particles."""
    with h5py.File(path, "r") as f:
        root = f["VTKHDF"]
        kind, nozzle, v = take(root["PointData"], path, "kind", "nozzle", "velocity")
        x = root["Points"][:].astype(float)
    free = (kind == 0) & (nozzle == 0)
    return x[free], 1e3 * np.linalg.norm(v[free], axis=1)


def field(path):
    """Centres, share of liquid and speed (mm/s) of the cells."""
    with h5py.File(path, "r") as f:
        g = internal(f)
        points, nodes, at = g["Points"][:].astype(float), g["Connectivity"][:], g["Offsets"][:]
        share, v = take(g["CellData"], path, "volume_fraction", "velocity")
    count = np.diff(at)
    centre = np.add.reduceat(points[nodes], at[:-1]) / count[:, None]
    return centre, share, 1e3 * np.linalg.norm(v, axis=1)


def grid(centre, *values):
    """Cells of a box as arrays over its lines of x and y (mm)."""
    x, y = (np.unique(np.round(centre[:, d], 7)) for d in (0, 1))
    i, j = (np.searchsorted(line, np.round(centre[:, d], 7)) for d, line in ((0, x), (1, y)))
    out = []
    for v in values:
        a = np.zeros((len(y), len(x)))
        a[j, i] = v
        out.append(a)
    return 1e3 * x, 1e3 * y, out


def pool(ax, run, t, line, most, wide, high):
    """Particles on the left, volume of fluid on the right, the exact line over both."""
    _, path = near(run, "particles", t)
    x, v = speeds(path)
    left = x[:, 0] < 0
    size = (72 * ax.get_position().width * ax.figure.get_figwidth() / (2 * wide)) ** 2
    ax.scatter(1e3 * x[left, 0], 1e3 * x[left, 1], c=v[left], cmap=RAINBOW, vmin=0, vmax=most, s=max(1.3 * size, 7.0), lw=0, rasterized=True)
    time, path = near(run, "vof", t)
    gx, gy, (share, speed) = grid(*field(path))
    liquid = np.ma.masked_where((share < 0.5) | (gx[None, :] < 0), speed)
    picture = ax.pcolormesh(gx, gy, liquid, cmap=RAINBOW, vmin=0, vmax=most, shading="nearest", rasterized=True)
    px = np.linspace(-wide, wide, 1201)
    ax.plot(px, line(np.abs(px) / 1e3) * 1e3, "k-", lw=1.3)
    ax.axvline(0, color="0.6", lw=0.6)
    ax.set(xlim=(-wide, wide), ylim=(0, high), ylabel="height (mm)")
    ax.text(0.01, 0.93, f"{time:.0f} s", transform=ax.transAxes, va="top", fontsize=11, fontweight="bold")
    return picture


def pools(out, honey, paste):
    """Both pools with their exact lines, and their edges over time."""
    density, viscosity, q, _ = HONEY
    nu, eta = viscosity / density, huppert()
    y, f = (np.array(v)[::-1] for v in fed_pool())
    y, f = np.append(y, 1.0), np.append(f, 0.0)

    def edge(t):
        return eta * (G * q**3 / (3 * nu)) ** 0.2 * t**0.8

    def thin(t):
        # h = eta^(2/3) (3 nu q^2 / g)^(1/5) t^(1/5) f(x / x_N)
        scale = eta ** (2 / 3) * (3 * nu * q**2 / G) ** 0.2 * t**0.2
        return lambda x: scale * np.interp(x / edge(t), y, f, right=np.nan)

    heavy, stress = PASTE
    end = read(paste)["vof"][-1]
    b = stress / (heavy * G)
    wide = pool_at_rest(end["asked"] / heavy / 2)[0]

    def rest(x):
        return np.where(x < wide, np.sqrt(2 * b * np.maximum(wide - x, 0)) + np.pi / 2 * b, 0)

    fig = plt.figure(figsize=(13.2, 7.6))
    places = [[0.055, 0.80, 0.56, 0.145], [0.055, 0.60, 0.56, 0.145], [0.055, 0.28, 0.56, 0.145], [0.055, 0.08, 0.56, 0.145]]
    ax = [fig.add_axes(p) for p in places]
    for a, t in zip(ax[:2], (7.0, 15.0)):
        picture = pool(a, honey, t, thin(t), 30.0, 145.0, 16.0)
    fig.colorbar(picture, cax=fig.add_axes([0.63, 0.60, 0.01, 0.345]), label="speed (mm/s)", extend="max")
    ax[0].set_title("honey, 5 Pa s, fed at a constant rate (black: Huppert 1982)", fontsize=11)
    for a, t in zip(ax[2:], (2.0, end["time"])):
        picture = pool(a, paste, t, rest if t > 3 else (lambda x: np.full_like(x, np.nan)), 60.0, 75.0, 20.0)
    fig.colorbar(picture, cax=fig.add_axes([0.63, 0.08, 0.01, 0.345]), label="speed (mm/s)", extend="max")
    ax[2].set_title("cement paste, yield stress 15.3 Pa (black: shape at rest, Liu et al. 2016)", fontsize=11)
    for a in (ax[1], ax[3]):
        a.set_xlabel("particles      |      volume of fluid        (mm)")
    for a in (ax[0], ax[2]):
        a.tick_params(labelbottom=False)
    for place, run, title in (([0.745, 0.60, 0.245, 0.345], honey, "edge of the honey (mm)"), ([0.745, 0.08, 0.245, 0.345], paste, "edge of the paste (mm)")):
        a = fig.add_axes(place)
        for s, rows in read(run).items():
            a.plot([r["time"] for r in rows], [1e3 * half(r) for r in rows], color=COLOURS[s], marker="o", ms=3, lw=1.2, label=NAMES[s])
        if run == honey:
            t = np.linspace(0, 15, 200)
            a.plot(t, 1e3 * edge(t), "k-", lw=1.2, label="exact")
        else:
            a.axhline(1e3 * wide, color="k", lw=1.2, label="theory, at rest")
        a.set(title=title, xlabel="time (s)", ylim=(0, None), xlim=(0, None))
        a.grid(alpha=0.3)
        a.legend(fontsize=8, loc="lower right")
    fig.savefig(out, dpi=DPI)


def liquid(path, spacing):
    """The surface of the liquid of a mesh that is cut along a body.

    The share of liquid goes onto a box of cells; a cell inside the body
    takes that of the nearest one above, so that the surface goes on below
    the body, which hides it."""
    import pyvista as pv

    centre, share, _ = field(path)
    with h5py.File(path, "r") as f:
        points = internal(f)["Points"][:].astype(float)
    lo, hi = points.min(axis=0), points.max(axis=0)
    n = np.round((hi - lo) / spacing).astype(int)
    at = np.clip(((centre - lo) / spacing).astype(int), 0, n - 1)
    a = np.full(n, np.nan)
    a[tuple(at.T)] = share
    for k in range(n[2] - 2, -1, -1):
        gap = np.isnan(a[:, :, k])
        a[:, :, k][gap] = a[:, :, k + 1][gap]
    box = pv.ImageData(dimensions=n, spacing=(spacing,) * 3, origin=lo + 0.5 * spacing)
    box["share"] = np.nan_to_num(a).ravel(order="F")
    return box.contour([0.5], scalars="share")


def scene(solver, path, body, spacing, top):
    """Honey on the surface, coloured by its height."""
    import pyvista as pv

    p = pv.Plotter(off_screen=True, window_size=(900, 560), lighting="three lights")
    p.add_mesh(body, color="#aab2bb", ambient=0.15, smooth_shading=True, split_sharp_edges=True)
    look = {"scalars": "height", "cmap": RAINBOW, "clim": (0, 1e3 * top), "show_scalar_bar": False, "smooth_shading": True, "specular": 0.35}
    if solver == "particles":
        x, held, _, size = particles(path)
        ball = pv.Sphere(radius=0.62 * size, theta_resolution=14, phi_resolution=10)
        for some, colour in ((x[~held], None), (x[held], "#5b636b")):
            if len(some):
                c = pv.PolyData(some)
                c["height"] = 1e3 * some[:, 2]
                p.add_mesh(c.glyph(geom=ball, scale=False, orient=False), **(look if colour is None else {"color": colour, "smooth_shading": True}))
    else:
        s = liquid(path, spacing)
        if s.n_points:
            s["height"] = 1e3 * s.points[:, 2]
            p.add_mesh(s, **look)
    b = np.array(body.bounds).reshape(3, 2)
    mid, size = b.mean(axis=1), float((b[:, 1] - b[:, 0]).max())
    p.camera_position = [(mid[0] - 0.45 * size, mid[1] - 1.35 * size, 0.95 * size), (mid[0], mid[1], 0.06 * size), (0, 0, 1)]
    p.camera.view_angle = 29
    p.set_background("white")
    p.enable_anti_aliasing("ssaa")
    im = p.screenshot(return_img=True)
    p.close()
    return im


def surface(out, run, times=""):
    """The liquid on the surface at some times, a row for each solver."""
    import pyvista as pv

    with open(os.path.join(run, "vof.toml"), "rb") as f:
        case = tomllib.load(f)
    part = case["immersed"]["body"][0]
    body = pv.read(part["file"]).scale(part.get("scale", 1.0))
    box = case["mesh"]["generate"]
    spacing = (box["upper"][0] - box["lower"][0]) / box["cells"][0]
    solvers = [s for s in NAMES if os.path.isfile(os.path.join(run, s, "series.json"))]
    last = files(run, solvers[0])[-1][0]
    times = [float(t) for t in times.split(",")] if times else [0.3 * last, 0.6 * last, last]
    top = 0.03
    fig, axes = plt.subplots(len(solvers), len(times), figsize=(4.4 * len(times), 2.9 * len(solvers) + 0.7), squeeze=False)
    fig.subplots_adjust(left=0.03, right=0.995, top=0.95, bottom=0.16, wspace=0.01, hspace=0.06)
    for i, s in enumerate(solvers):
        for k, t in enumerate(times):
            time, path = near(run, s, t)
            a = axes[i][k]
            a.imshow(scene(s, path, body, spacing, top))
            a.set(xticks=[], yticks=[])
            for side in a.spines.values():
                side.set_visible(False)
            if i == 0:
                a.set_title(f"t = {time:.2f} s")
            if k == 0:
                a.set_ylabel(NAMES[s], fontsize=12)
    m = plt.cm.ScalarMappable(plt.Normalize(0, 1e3 * top), RAINBOW)
    fig.colorbar(m, cax=fig.add_axes([0.3, 0.085, 0.4, 0.022]), orientation="horizontal", extend="max", label="height (mm)")
    fig.savefig(out, dpi=DPI)


def main(argv):
    if len(argv) < 4 or argv[1] not in ("pools", "surface"):
        raise SystemExit(__doc__)
    {"pools": pools, "surface": surface}[argv[1]](*argv[2:])
    print(f"wrote {argv[2]}")


if __name__ == "__main__":
    main(sys.argv)
