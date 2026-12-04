"""Hero image of the laptop heat pipe: a cutaway of the pipe with the wall
temperature, the liquid in the wick, the phase change at the wick surface
and the vapour stream, all from one run.

    pip install pyvista h5py matplotlib
    python3 examples/applications/laptop_heat_pipe/hero.py output/laptop_heat_pipe hero.png
    python3 examples/applications/laptop_heat_pipe/hero.py output/laptop_heat_pipe hot_end.png --view hot-end

The half model is mirrored to the whole pipe. The upper half is taken off
between the closed ends. The half towards the viewer shows the wick with
the liquid pressure and the return flow, the other half the wick surface
with the mass flux of evaporation (red) and condensation (blue); above
both run the stream lines of the vapour. The section is drawn 4 times
larger than the length (a pipe 180 mm long and 2.5 mm thick is a line
otherwise).

The mass flux at the wick surface is rho_v u_n of the vapour cell at the
surface (the run writes no field of its own for it).
"""
import json
import os
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv

S = 4.0  # the section against the length
NEEDED = ("velocity_x", "velocity_y", "velocity_z", "pressure", "density", "temperature", "zone")
BG = "#0b1220"


def read(run):
    with h5py.File(os.path.join(run, "fields.vtkhdf"), "r") as f:
        g = f["VTKHDF/internal"]
        have = sorted(g["CellData"].keys())
        miss = [n for n in NEEDED if n not in g["CellData"]]
        if miss:
            sys.exit(f"fields.vtkhdf has no {miss}; it has {have}")
        pts = g["Points"][:] * 1000.0  # mm
        conn, off, types = g["Connectivity"][:], g["Offsets"][:], g["Types"][:]
        data = {n: g["CellData"][n][:] for n in NEEDED}
        ghost = g["CellData"]["vtkGhostType"][:] if "vtkGhostType" in g["CellData"] else np.zeros(len(types), np.uint8)
        names = [n.decode().strip() for n in g["FieldData/zone_names"][:]]
        pieces = list(zip(g["NumberOfPoints"][:], g["NumberOfCells"][:], g["NumberOfConnectivityIds"][:]))
    # the pieces of a run on several partitions: each has its own points,
    # offsets (one more than cells) and connectivity
    cells, p0, c0, k0, o0 = [], 0, 0, 0, 0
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
        p0, c0, k0, o0 = p0 + npts, c0 + ncell, k0 + nconn, o0 + ncell + 1
    grid = pv.UnstructuredGrid(np.concatenate(cells), types, pts)
    for k, v in data.items():
        grid.cell_data[k] = v
    grid.cell_data["U"] = np.column_stack([data["velocity_x"], data["velocity_y"], data["velocity_z"]])
    if len(pieces) > 1:  # without the ghost cells, the pieces joined at their shared points
        grid = grid.extract_cells(np.nonzero(ghost == 0)[0]).clean(tolerance=1e-9)
    # "0=wall", "1=powder", ...
    return grid, {n.split("=", 1)[1]: int(n.split("=", 1)[0]) for n in names}


def stretch(mesh, mirror=False):
    m = mesh.copy()
    m.points[:, 1] *= S
    m.points[:, 2] *= -S if mirror else S
    for name in ("U",):
        for store in (m.cell_data, m.point_data):
            if name in store:
                v = np.array(store[name])
                v[:, 1] *= S
                v[:, 2] *= -S if mirror else S
                store[name] = v
    return m


def lower(mesh, x0, x1, ymid):
    """The cells of the lower half between x0 and x1, the whole section outside."""
    c = mesh.cell_centers().points
    keep = (c[:, 1] < ymid) | (c[:, 0] < x0) | (c[:, 0] > x1)
    return mesh.extract_cells(np.nonzero(keep)[0])


def main(argv):
    if len(argv) < 3:
        sys.exit(__doc__)
    run, out = argv[1], argv[2]
    views = ("pipe", "hot-end")
    view = argv[argv.index("--view") + 1] if "--view" in argv[:-1] else "pipe"
    if view not in views:
        sys.exit(f"--view {view}: one of {views}")
    close = view == "hot-end"  # the pipe cut open across, just before the CPU
    size = (3200, 1800)
    grid, zone = read(run)
    with open(os.path.join(run, "flow.json")) as f:
        ph = json.load(f)["solves"][-1]["phase_change"][0]
    z = grid.cell_data["zone"]
    b = grid.bounds
    length, ymid = b[1], 0.5 * (b[2] + b[3])
    wall = grid.extract_cells(np.nonzero(z == zone["wall"])[0])
    wick = grid.extract_cells(np.nonzero((z == zone["powder"]) | (z == zone["screen"]))[0])
    screen = grid.extract_cells(np.nonzero(z == zone["screen"])[0])
    core = grid.extract_cells(np.nonzero(z == zone["core"])[0])

    # the wick surface: the faces of the core that are not on the symmetry
    # plane, with the mass flux of the vapour cell behind each face
    surf = core.extract_surface(pass_cellid=True, algorithm="dataset_surface").compute_normals(cell_normals=True, point_normals=False, auto_orient_normals=True)
    fc = surf.cell_centers().points
    owner = surf.cell_data["vtkOriginalCellIds"]
    u = core.cell_data["U"][owner]
    flux = -core.cell_data["density"][owner] * np.einsum("ij,ij->i", u, surf.cell_data["Normals"])
    surf.cell_data["flux"] = flux * 1000.0  # g/(m2 s)
    surf = surf.extract_cells(np.nonzero(fc[:, 2] > 1e-6)[0]).extract_surface(algorithm="dataset_surface")
    # a hair into the core, off the wick it lies on
    surf = surf.compute_normals(cell_normals=False, point_normals=True, auto_orient_normals=True)
    surf.points -= 0.02 * surf.point_data["Normals"]
    # evaporation is concentrated, condensation spread out: a scale of its
    # own on each side of zero
    fl = surf.cell_data["flux"]
    fnorm = matplotlib.colors.TwoSlopeNorm(0.0, float(np.percentile(fl, 0.5)), float(np.percentile(fl, 99.5)))
    surf.cell_data["rgb"] = (matplotlib.colormaps["RdBu_r"](fnorm(fl))[:, :3] * 255).astype(np.uint8)

    pl = pv.Plotter(off_screen=True, window_size=size)
    pl.set_background(BG, top="#1c2a44")
    t = grid.cell_data["temperature"] - 273.15
    grid.cell_data["T"] = t
    wall.cell_data["T"] = wall.cell_data["temperature"] - 273.15
    tr = tuple(float(v) for v in np.percentile(wall.cell_data["T"], (1.0, 99.5)))
    x0, x1 = 5.0, length - 5.0
    open_at = 8.0
    band = (78.0, 92.0)  # a ring of the whole section in the adiabatic part

    def cut(mesh):
        c = mesh.cell_centers().points
        keep = (c[:, 1] < ymid) | (c[:, 0] < x0) | (c[:, 0] > x1) | ((c[:, 0] > band[0]) & (c[:, 0] < band[1]))
        if close:  # a collar of the whole section at the cut, the lower half behind it
            keep = (c[:, 0] > open_at) & ((c[:, 1] < ymid) | (c[:, 0] < open_at + 3.0))
        return mesh.extract_cells(np.nonzero(keep)[0])

    smooth = dict(smooth_shading=True, split_sharp_edges=True, specular=0.35, specular_power=18, show_scalar_bar=False)
    for mirror in (False, True):
        w = stretch(cut(wall), mirror).extract_surface(algorithm="dataset_surface")
        pl.add_mesh(w, scalars="T", cmap="inferno", clim=tr, **smooth)
    # behind (the half as meshed): the wick surface with the mass flux
    back = stretch(cut(surf), True)
    wk = stretch(cut(wick), True).extract_surface(algorithm="dataset_surface")
    pr = wick.cell_data["pressure"]
    plim = (float(pr.min()), float(pr.max()))
    # in front (the mirrored half): the wick with the liquid pressure
    front = stretch(cut(wick)).extract_surface(algorithm="dataset_surface")
    pl.add_mesh(front, scalars="pressure", cmap="viridis", clim=plim, **smooth)
    pl.add_mesh(wk, color="#3a4a5e", opacity=1.0, smooth_shading=True)
    pl.add_mesh(back, scalars="rgb", rgb=True, lighting=False)

    if close:  # the layers at the cut: their outlines
        powder = grid.extract_cells(np.nonzero(z == zone["powder"])[0])
        for part in (powder, screen):
            for mirror in (False, True):
                edges = stretch(cut(part), mirror).extract_surface(algorithm="dataset_surface").extract_feature_edges(boundary_edges=False, non_manifold_edges=False, feature_angle=50.0, manifold_edges=False)
                near = edges.extract_cells(np.nonzero(edges.cell_centers().points[:, 0] < open_at + 0.5)[0])
                pl.add_mesh(near, color="white", line_width=4.0, lighting=False)

    # the return flow of the liquid: arrows of one length on the screen
    sc = screen.cell_centers()
    sc.point_data["U"] = screen.cell_data["U"]
    p = sc.points
    low = (p[:, 1] < ymid) & (p[:, 0] > x0 + 2) & (p[:, 0] < x1 - 2) & ((p[:, 0] < band[0] - 1) | (p[:, 0] > band[1] + 1))
    if close:
        low = (p[:, 1] < ymid) & (p[:, 0] > open_at + 5.0) & (p[:, 0] < 75.0)
    low &= p[:, 2] < 3.6  # the flat floor, its upper cells
    low &= p[:, 1] > 0.5 * (p[low, 1].min() + p[low, 1].max())
    idx = np.nonzero(low)[0]
    xs = np.round(p[idx, 0] / (4.0 if close else 6.0))
    zs = np.round(p[idx, 2] / 1.0)
    _, first = np.unique(np.column_stack([xs, zs]), axis=0, return_index=True)
    arrows = pv.PolyData(p[idx[first]])
    arrows.point_data["U"] = sc.point_data["U"][idx[first]]
    arrows = stretch(arrows)
    v = np.array(arrows.point_data["U"])
    v[:, 1] = 0.0
    arrows.point_data["dir"] = v / np.maximum(np.linalg.norm(v, axis=1, keepdims=True), 1e-30)
    arrows.points[:, 1] = arrows.points[:, 1].max() + 0.55
    glyph = arrows.glyph(orient="dir", scale=False, factor=3.6, geom=pv.Arrow(tip_length=0.42, tip_radius=0.17, shaft_radius=0.06))
    pl.add_mesh(glyph, color="white", specular=0.4)

    # the vapour: stream lines from seeds over the two hot spots
    cp = core.cell_data_to_point_data()
    cb = core.bounds
    rng = np.random.default_rng(7)
    lines = []
    for mirror in (False, True):
        seeds = []
        for a, e, n in ((10.0, 25.0, 9), (35.0, 50.0, 13)):
            seeds.append(np.column_stack([rng.uniform(a, e, n), rng.uniform(cb[2] + 0.06, cb[2] + 0.5, n), rng.uniform(0.15, cb[5] - 0.15, n)]))
        sl = cp.streamlines_from_source(pv.PolyData(np.vstack(seeds)), vectors="U", integration_direction="forward", max_length=4000.0, initial_step_length=0.2, max_step_length=0.5, terminal_speed=1e-4, max_steps=20000)
        if sl.n_points:
            sl["speed"] = np.linalg.norm(sl["U"], axis=1)
            lines.append(stretch(sl, mirror))
    vmax = max(float(l["speed"].max()) for l in lines)
    for l in lines:
        pl.add_mesh(l.tube(radius=0.13), scalars="speed", cmap="plasma", clim=(0.0, vmax), show_scalar_bar=False, smooth_shading=True, specular=0.5)

    # what heats and what cools: the chips below the hot spots, the fins
    yb, hw = b[2] * S, 3.75 * S
    for a, e, col in ((10.0, 25.0, "#ff5a36"), (35.0, 50.0, "#ff8a1f")):
        pl.add_mesh(pv.Box((a, e, yb - 3.2, yb - 0.15, -hw - 6, hw + 6)), color=col, emissive=True)
        pl.add_mesh(pv.Box((a - 4, e + 4, yb - 4.6, yb - 3.2, -hw - 11, hw + 11)), color="#2b3b4e", specular=0.3)
    for xf in np.arange(111.0, 180.0, 3.4):
        pl.add_mesh(pv.Box((xf, xf + 1.1, yb - 13.0, yb - 0.15, -hw - 4, hw + 4)), color="#8fa3b8", specular=0.6, opacity=0.9)

    pl.enable_anti_aliasing("ssaa")
    pl.remove_all_lights()
    for pos, inten in (((-80, 160, 160), 0.95), ((260, 120, -80), 0.5), ((90, 200, 0), 0.45)):
        pl.add_light(pv.Light(position=pos, focal_point=(90, 0, 0), intensity=inten, light_type="scene light"))
    pl.camera.position = (-78.0, 118.0, 112.0)
    pl.camera.focal_point = (78.0, -14.0, -2.0)
    if close:
        pl.camera.position = (-34.0, 34.0, 46.0)
        pl.camera.focal_point = (24.0, -3.0, -3.0)
    pl.camera.up = (0.0, 1.0, 0.0)
    pl.camera.view_angle = 30.0
    raw = out.replace(".png", "_raw.png")
    img = pl.screenshot(raw, return_img=True)

    def at(x, y, zz):
        r = pl.renderer
        r.SetWorldPoint(x, y, zz, 1.0)
        r.WorldToDisplay()
        d = r.GetDisplayPoint()
        return d[0] / size[0], d[1] / size[1]

    ytop = b[3] * S
    marks = {
        "copper wall": (at(85.0, ytop, hw * 0.3), (0.0, 0.16)),
        "CPU 15 W": (at(17.5, yb - 1.6, hw + 6), (-0.02, -0.12)),
        "GPU 25 W": (at(42.5, yb - 1.6, hw + 6), (0.03, -0.13)),
        "wick: liquid returns": (at(66.0, yb + 0.6 * S, 2.4 * S), (0.05, -0.22)),
        "evaporation": (at(42.0, yb + 0.72 * S, -2.6 * S), (-0.04, 0.2)),
        "condensation": (at(150.0, yb + 0.72 * S, -2.6 * S), (0.02, 0.15)),
        "vapour": (at(110.0, ymid * S, 0.0), (0.02, 0.2)),
        "fin stack": (at(165.0, yb - 8.0, hw + 4), (0.02, -0.16)),
    }
    if close:
        xc = open_at + 0.02
        marks = {
            "copper wall": (at(xc, 0.125 * S, 2.0 * S), (-0.16, -0.12)),
            "sintered powder": (at(xc, 0.4 * S, 1.2 * S), (-0.2, -0.02)),
            "screen": (at(xc, 0.625 * S, 0.4 * S), (-0.2, 0.08)),
            "vapour core": (at(xc, ymid * S, -1.5 * S), (-0.12, 0.22)),
            "CPU 15 W": (at(17.5, yb - 1.6, hw + 6), (-0.08, -0.1)),
            "GPU 25 W": (at(42.5, yb - 1.6, hw + 6), (0.06, -0.14)),
            "liquid returns": (at(34.0, yb + 0.72 * S, 2.6 * S), (0.03, -0.3)),
            "evaporation": (at(42.0, yb + 0.72 * S, -2.6 * S), (0.03, 0.15)),
            "vapour": (at(30.0, ymid * S + 0.6, -1.0 * S), (-0.03, 0.1)),
        }
    pl.close()

    fig = plt.figure(figsize=(16, 9), dpi=200, facecolor=BG)
    ax = fig.add_axes((0, 0, 1, 1))
    ax.imshow(img, extent=(0, 1, 0, 1), aspect="auto")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    # in the close view the labels lie on the picture: a dark plate behind them
    box = dict(boxstyle="round,pad=0.25", fc=BG, ec="none", alpha=0.7) if close else None
    for name, (xy, d) in marks.items():
        ax.annotate(name, xy=xy, xytext=(xy[0] + d[0], xy[1] + d[1]), color="white", fontsize=15, fontweight="bold", ha="center", va="center", bbox=box, arrowprops=dict(arrowstyle="-", color="white", lw=1.1, shrinkA=6, shrinkB=2))
    ax.text(0.03, 0.94, "Heat pipe, the hot end" if close else "Flattened heat pipe", color="white", fontsize=30, fontweight="bold", va="center")
    ax.text(
        0.03,
        0.895,
        (
            f"Evaporation over the chips, liquid return in the wick · {ph['saturation_temperature'] - 273.15:.0f} °C, {ph['saturation_pressure'] / 1000:.1f} kPa"
            if close
            else f"40 W from two chips, carried by evaporation and condensation at {ph['saturation_temperature'] - 273.15:.0f} °C and {ph['saturation_pressure'] / 1000:.1f} kPa"
        ),
        color="#b9c7d8",
        fontsize=15,
        va="center",
    )
    bars = (
        ("wall temperature (°C)", "inferno", tr),
        ("liquid pressure in the wick (Pa)", "viridis", (plim[0] - plim[1], 0.0)),
        ("mass flux at the wick surface (g/(m² s))", "RdBu_r", fnorm),
        ("vapour speed (m/s)", "plasma", (0.0, vmax)),
    )
    for i, (label, cmap, lim) in enumerate(bars):
        cax = fig.add_axes((0.045 + 0.235 * i, 0.075, 0.19, 0.016))
        cb_ = fig.colorbar(matplotlib.cm.ScalarMappable(lim if isinstance(lim, matplotlib.colors.Normalize) else matplotlib.colors.Normalize(*lim), cmap), cax=cax, orientation="horizontal")
        cb_.set_label(label, color="white", fontsize=11, labelpad=4)
        cb_.ax.xaxis.set_tick_params(color="white", labelcolor="white", labelsize=10)
        if not isinstance(lim, matplotlib.colors.Normalize):
            cb_.locator = matplotlib.ticker.MaxNLocator(5)
            cb_.update_ticks()
        cb_.outline.set_edgecolor("#b9c7d8")
    if close:
        ax.add_patch(plt.Rectangle((0, 0), 1, 0.125, color=BG, alpha=0.72, lw=0))
        ax.text(0.03, 0.858, "Foehncraft · section drawn 4× against the length", color="#8fa3b8", fontsize=11, va="center")
    else:
        ax.text(0.985, 0.94, "Foehncraft · section drawn 4× against the length", color="#8fa3b8", fontsize=11, ha="right", va="center")
    fig.savefig(out, dpi=200, facecolor=BG)
    os.remove(raw)
    print(out)


if __name__ == "__main__":
    main(sys.argv)
