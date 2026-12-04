"""Hero image of the stirred tank: a cutaway of the vessel with the vortices
that the three hydrofoil blades shed, the pressure on the impeller and the
flow in a vertical section, all from one steady run in the frame of the
rotor (`[[mrf]]`).

    pip install pyvista h5py matplotlib gmsh scipy
    python3 examples/applications/stirred_tank/mesh.py --level 1
    target/release/foehn flow examples/applications/stirred_tank/case.toml --out output/stirred_tank
    python3 examples/applications/stirred_tank/hero.py output/stirred_tank \\
        examples/applications/stirred_tank/tank_L1.msh hero.png

A wedge of 120 deg is taken out of the vessel towards the viewer. Its left
face shows the turbulent kinetic energy, its right face the speed (the two
faces of the same cut, each another quantity). At the height of the impeller
the faces leave a window into the whole tank, floored by a horizontal
section of the speed just below the impeller. The vortex structures are
iso-surfaces of the Q criterion (Q > 0: rotation beats strain) at
Q = 0.25 Omega^2, taken on a regular 4 mm grid around the impeller,
smoothed over one spacing and kept 6 mm off the walls; they show the tip
vortex that each blade sheds. The walls come from the mesh file (its
physical surfaces), the fields from `fields.vtkhdf`.

Three blades and three baffles: no four-fold pattern (CONTRIBUTING.md).
"""
import os
import sys
from pathlib import Path

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv
from scipy.ndimage import gaussian_filter

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "python"))
from foehncraft.vtkhdf import internal  # noqa: E402

BG = "#0b1220"
NEEDED = ("velocity_x", "velocity_y", "velocity_z", "pressure", "turbulent_kinetic_energy", "turbulence_wall_distance")
RPM = 90.0
OMEGA = RPM * 2.0 * np.pi / 60.0
Z_IMP, R_IMP = 1.0 / 3.0, 0.2
# the tank is turned about its axis for the picture so that one blade points
# into the opening and two baffles stand at the back (mesh.py: blades at 0,
# 120, 240 deg, baffles half a pitch further)
ROT = np.radians(-45.0)
# the opening: a wedge of 120 deg towards the viewer, between these angles
A1, A2 = np.radians(-150.0), np.radians(-30.0)
Z_WIN = (0.13, 0.50)  # the window at the impeller: floor and top
QLEVEL = 0.25  # the vortex surfaces, in Omega^2


def turn(xyz):
    c, s = np.cos(ROT), np.sin(ROT)
    out = np.array(xyz, dtype=float)
    out[:, 0], out[:, 1] = c * xyz[:, 0] - s * xyz[:, 1], s * xyz[:, 0] + c * xyz[:, 1]
    return out


def ccw(a):
    """The normal of the plane through the axis at angle a, towards larger angles."""
    return (-np.sin(a), np.cos(a), 0.0)


def open_wedge(mesh):
    """The mesh without the wedge between A1 and A2."""
    a = mesh.clip(normal=ccw(A2), origin=(0, 0, 0), invert=False)
    b = mesh.clip(normal=ccw(A2), origin=(0, 0, 0), invert=True).clip(normal=ccw(A1), origin=(0, 0, 0), invert=True)
    return a.merge(b) if a.n_points and b.n_points else (a if a.n_points else b)


def face(pgrid, a):
    """The half plane through the axis at angle a: one face of the opening."""
    sec = pgrid.slice(normal=ccw(a), origin=(0, 0, 0))
    return sec.clip(normal=(np.cos(a), np.sin(a), 0.0), origin=(0, 0, 0), invert=False)


def read(run):
    with h5py.File(os.path.join(run, "fields.vtkhdf"), "r") as f:
        g = internal(f)
        cd = g["CellData"]
        have = sorted(cd.keys())
        names = {n: n for n in NEEDED}
        if "turbulent_kinetic_energy" not in cd and "k" in cd:
            names["turbulent_kinetic_energy"] = "k"
        miss = [n for n, m in names.items() if m not in cd]
        if miss:
            sys.exit(f"fields.vtkhdf has no {miss}; it has {have}")
        pts = g["Points"][:]
        conn, off, types = g["Connectivity"][:], g["Offsets"][:], g["Types"][:]
        data = {n: np.asarray(cd[m][:]) for n, m in names.items()}
    n = np.diff(off)
    cells = np.empty(len(conn) + len(n), dtype=np.int64)
    pos = off[:-1] + np.arange(len(n))
    cells[pos] = n
    mask = np.ones(len(cells), bool)
    mask[pos] = False
    cells[mask] = conn
    grid = pv.UnstructuredGrid(cells, types, turn(pts))
    u = turn(np.column_stack([data["velocity_x"], data["velocity_y"], data["velocity_z"]]))
    grid.cell_data["U"] = u
    grid.cell_data["p"] = data["pressure"]
    grid.cell_data["k"] = data["turbulent_kinetic_energy"]
    grid.cell_data["wall"] = data["turbulence_wall_distance"]
    return grid


def walls(msh):
    """The triangles of each physical surface of the mesh file."""
    import gmsh

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.open(msh)
    tags, coords, _ = gmsh.model.mesh.getNodes()
    xyz_all = np.zeros((int(tags.max()) + 1, 3))
    xyz_all[tags.astype(np.int64)] = np.asarray(coords).reshape(-1, 3)
    out = {}
    for dim, tag in gmsh.model.getPhysicalGroups(2):
        name = gmsh.model.getPhysicalName(dim, tag)
        tris = []
        for e in gmsh.model.getEntitiesForPhysicalGroup(dim, tag):
            t, _, nodes = gmsh.model.mesh.getElements(dim, e)
            for tt, nn in zip(t, nodes):
                if tt == 2:
                    tris.append(np.asarray(nn, dtype=np.int64).reshape(-1, 3))
        if not tris:
            continue
        tri = np.vstack(tris)
        uniq, inv = np.unique(tri, return_inverse=True)
        xyz = turn(xyz_all[uniq])
        faces = np.column_stack([np.full(len(tri), 3), inv.reshape(-1, 3)]).ravel()
        out[name] = pv.PolyData(xyz, faces).clean()
    gmsh.finalize()
    return out


def main(argv):
    if len(argv) < 4:
        sys.exit(__doc__)
    run, msh, out = argv[1], argv[2], argv[3]
    size = (3200, 1800)
    grid = read(run)
    surf = walls(msh)
    have = sorted(surf)
    for need in ("impeller", "vessel", "baffles"):
        if need not in surf:
            sys.exit(f"{msh} has no physical surface {need!r}; it has {have}")
    pgrid = grid.cell_data_to_point_data()

    pl = pv.Plotter(off_screen=True, window_size=size)
    pl.set_background(BG, top="#1c2a44")
    smooth = dict(smooth_shading=True, specular=0.35, specular_power=18, show_scalar_bar=False)

    # the vessel and the parts on its wall, with the opening, dark steel
    vessel = open_wedge(surf["vessel"]).extract_surface(algorithm="dataset_surface")
    pl.add_mesh(vessel, color="#3b4a60", smooth_shading=True, specular=0.25)
    rim = vessel.extract_feature_edges(boundary_edges=True, feature_edges=False, manifold_edges=False, non_manifold_edges=False)
    pl.add_mesh(rim, color="#9fb3c8", line_width=3)
    for name in ("baffles", "feed_pipe"):
        if name in surf:
            pl.add_mesh(open_wedge(surf[name]), color="#8a97a8", smooth_shading=True, specular=0.6, specular_power=30)
    for name in ("sparger", "shaft"):
        if name in surf:
            pl.add_mesh(surf[name], color="#8a97a8", smooth_shading=True, specular=0.6, specular_power=30)

    # the two faces of the opening, speed on the right and turbulent kinetic
    # energy on the left, with a window at the impeller (Z_WIN) that looks
    # into the whole tank, floored by a horizontal section of the speed below
    # the impeller (the jet that the blades pump down)
    def windowed(sec):
        up = sec.clip(normal=(0, 0, 1), origin=(0, 0, Z_WIN[1]), invert=False)
        down = sec.clip(normal=(0, 0, 1), origin=(0, 0, Z_WIN[0]), invert=True)
        return up.merge(down)

    right = windowed(face(pgrid, A2))
    left = windowed(face(pgrid, A1))
    floor = pgrid.slice(normal=(0, 0, 1), origin=(0, 0, Z_WIN[0]))
    for m in (right, floor):
        m.point_data["speed"] = np.linalg.norm(m.point_data["U"], axis=1)
    tip = OMEGA * R_IMP
    slim = (0.0, 0.45 * tip)
    klim = (0.0, float(np.percentile(left.point_data["k"], 99.0)))
    flat = dict(show_scalar_bar=False, ambient=0.35, diffuse=0.7)
    pl.add_mesh(right, scalars="speed", cmap="turbo", clim=slim, **flat)
    pl.add_mesh(floor, scalars="speed", cmap="turbo", clim=slim, **flat)
    pl.add_mesh(left, scalars="k", cmap="magma", clim=klim, **flat)

    # the impeller coloured by the pressure on it
    imp = surf["impeller"].sample(pgrid, snap_to_closest_point=True)
    ip = np.asarray(imp.point_data["p"])
    plim = tuple(float(v) for v in np.percentile(ip, (2.0, 98.0)))
    pl.add_mesh(imp, scalars="p", cmap="coolwarm", clim=plim, **smooth)

    # the vortices: Q of the velocity on a regular grid around the impeller
    # (4 mm, smoothed over one spacing), away from the walls where the shear
    # of the boundary layers gives Q of its own; level Q = 0.25 Omega^2
    h, lo, n = 0.004, np.array([-0.34, -0.34, 0.12]), np.array([171, 171, 121])
    box = pv.ImageData(dimensions=tuple(int(v) for v in n), spacing=(h, h, h), origin=tuple(lo)).sample(pgrid)
    der = box.compute_derivative(scalars="U", qcriterion=True)
    q = gaussian_filter(np.asarray(der.point_data["qcriterion"]).reshape(n[::-1]), 1.0).ravel()
    q[(box.point_data["vtkValidPointMask"] == 0) | (box.point_data["wall"] < 0.006)] = -1.0
    der.point_data["Q"] = q
    der.point_data["speed"] = np.linalg.norm(der.point_data["U"], axis=1)
    iso = der.contour([QLEVEL * OMEGA**2], scalars="Q").connectivity("all")
    big = [r for r in np.unique(iso.point_data["RegionId"]) if np.count_nonzero(iso.point_data["RegionId"] == r) > 400]
    iso = iso.extract_points(np.isin(iso.point_data["RegionId"], big), adjacent_cells=False).extract_surface(algorithm="dataset_surface")
    vlim = (0.1, 0.7)
    pl.add_mesh(iso, scalars="speed", cmap="cool", clim=vlim, **smooth)

    pl.enable_anti_aliasing("ssaa")
    pl.remove_all_lights()
    for pos, inten in (((-2.0, -3.0, 3.0), 0.95), ((3.0, -1.5, 2.0), 0.5), ((0.0, -2.0, -1.0), 0.35)):
        pl.add_light(pv.Light(position=pos, focal_point=(0.0, 0.0, 0.4), intensity=inten, light_type="scene light"))
    pl.camera.position = (-1.15, -2.45, 1.62)
    pl.camera.focal_point = (-0.21, 0.09, 0.50)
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

    def polar(r, deg, z):
        a = np.radians(deg)
        return at(r * np.cos(a), r * np.sin(a), z)

    # the tip vortex of the blade in the opening, where it trails behind the
    # blade (the impeller turns anticlockwise seen from above)
    a = np.radians(-80.0)
    near = iso.points[np.argmin(np.linalg.norm(iso.points - (0.19 * np.cos(a), 0.19 * np.sin(a), 0.29), axis=1))]
    marks = {
        "three-blade hydrofoil\nimpeller, 90 rpm": (polar(0.15, -45.0, Z_IMP + 0.01), (0.17, -0.02)),
        "tip vortices\n(Q criterion)": (at(*near), (-0.2, -0.05)),
        "baffle": (polar(0.44, 15.0, 0.93), (0.1, 0.05)),
        "sparger ring": (polar(0.13, -100.0, 0.17), (-0.18, -0.08)),
        "speed": (polar(0.36, -30.0, 0.70), (0.17, 0.04)),
        "turbulent kinetic energy": (polar(0.36, -150.0, 0.70), (-0.17, 0.04)),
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
    ax.text(0.03, 0.94, "Baffled stirred tank", color="white", fontsize=30, fontweight="bold", va="center")
    ax.text(0.03, 0.895, f"T = 1 m, water, three-blade hydrofoil at {RPM:.0f} rpm, Re = 2.4·10⁵, k-ω SST, moving reference frame", color="#b9c7d8", fontsize=15, va="center")
    bars = (
        ("speed (m/s)", "turbo", slim),
        ("turbulent kinetic energy (m²/s²)", "magma", klim),
        ("pressure on the impeller (Pa)", "coolwarm", plim),
        ("speed in the vortices (m/s)", "cool", vlim),
    )
    for i, (label, cmap, lim) in enumerate(bars):
        cax = fig.add_axes((0.045 + 0.235 * i, 0.075, 0.19, 0.016))
        cb_ = fig.colorbar(matplotlib.cm.ScalarMappable(matplotlib.colors.Normalize(*lim), cmap), cax=cax, orientation="horizontal")
        cb_.set_label(label, color="white", fontsize=11, labelpad=4)
        cb_.ax.xaxis.set_tick_params(color="white", labelcolor="white", labelsize=10)
        cb_.locator = matplotlib.ticker.MaxNLocator(5)
        cb_.update_ticks()
        cb_.outline.set_edgecolor("#b9c7d8")
    ax.text(0.985, 0.94, "Foehncraft", color="#8fa3b8", fontsize=11, ha="right", va="center")
    fig.savefig(out, dpi=200, facecolor=BG)
    os.remove(raw)
    print(out)


if __name__ == "__main__":
    main(sys.argv)
