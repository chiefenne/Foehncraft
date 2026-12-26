"""The loaded container in three dimensions with its relief plate and the
coil springs (relief valve plan, stage RV8).

    pip install pyvista h5py numpy pillow matplotlib
    target/release/foehn flow examples/cases/flow/hydrogen_container_3d.toml --out FLOW_RUN
    target/release/foehn call structure.coilcurve --input examples/cases/tools/relief_valve_coil.json
    python3 -m tools.plot.container_3d FLOW_RUN output/relief_valve_coil OUT_DIR

FLOW_RUN is the output directory of the flow case (its `fields_<step>.vtkhdf`,
body and probe tables), the second argument the one of the spring: the wire
is drawn in the shape the beam elements have at the lift of the plate.
Writes container_3d.png (the flame and the pressure at four times),
container_3d_springs.png (the plate and its springs, closed and open),
container_3d_history.png and container_3d.gif. `--at MS` draws one picture
of that time, OUT_DIR/container_3d_at.png, and nothing else.
"""

import os
import re
import sys

import numpy as np

from tools.plot.detonation import column, field, snapshots, table

HALF = 1.2  # m, half the width; the plane z = 0 is the middle of the container
STACKS = ((1.0, 1.6, 1.52, 0.16), (2.2, 2.8, 1.12, 0.0), (3.4, 4.0, 1.72, 0.0), (4.6, 5.2, 1.32, 0.24))
VENT = (2.52, 3.48, 0.48)
PLATE = (2.32, 3.68, 0.68, 2.52, 2.56)
SPRINGS = [(3.0 + a, b) for a in (-0.42, 0.42) for b in (-0.42, 0.42)]
FREE, INSTALLED = 0.42, 0.20  # m, of relief_valve_coil.toml


def read(path):
    """The mesh and the fields of a snapshot of the half, mirrored to the
    whole, with the fields at the nodes."""
    import h5py
    import pyvista as pv

    from tools.plot.turbulence_fields import internal

    with h5py.File(path, "r") as f:
        g = internal(f)
        points = g["Points"][:]
        cells = g["Connectivity"][:].reshape(-1, 8).astype(np.int64)
        data = {k: g["CellData"][k][:] for k in g["CellData"]}
    n = len(cells)
    grid = pv.UnstructuredGrid(np.c_[np.full(n, 8), cells].ravel(), np.full(n, pv.CellType.HEXAHEDRON), points)
    for name, f in (("temperature", 1.0), ("pressure", 1e-5), ("peak_pressure", 1e-5)):
        grid.cell_data[name] = field(data, name, path) * f
    return grid


def whole(mesh):
    """A surface of the half and its mirror image."""
    return mesh.merge(mesh.reflect((0, 0, 1), point=(0, 0, 0))) if mesh.n_points else mesh


def wire(shapes, lift):
    """The four springs at a lift of the plate, their large ends on the frame."""
    import pyvista as pv

    d, r = np.asarray(shapes["deflections"]), shapes["half_height"]
    x = min(INSTALLED + lift, d[-1])
    k = int(np.clip(np.searchsorted(d, x), 1, len(d) - 1))
    w = (x - d[k - 1]) / (d[k] - d[k - 1])
    p = (1.0 - w) * np.asarray(shapes["shapes"][k - 1]) + w * np.asarray(shapes["shapes"][k])
    free = np.asarray(shapes["shapes"][0])
    frame = PLATE[4] + FREE - INSTALLED + 2.0 * r
    out = []
    for cx, cz in SPRINGS:
        q = np.c_[cx + p[:, 0], frame - r - p[:, 2], cz + p[:, 1]]
        line = pv.lines_from_points(q)
        line["moved"] = 1e3 * np.linalg.norm(p - free, axis=1)
        out.append(line.tube(radius=r, n_sides=20))
    return out, frame


def box(x0, x1, y0, y1, z0, z1):
    import pyvista as pv

    return pv.Box((x0, x1, y0, y1, z0, z1))


def scene(p, grid, shapes, lift, clip="turbo", close=False):
    """Draws the container, the plate, the springs and the burning gas."""
    import pyvista as pv

    steel = {"color": "#9aa3ad", "specular": 0.4, "smooth_shading": False}
    # the container: floor, the walls at the back, the roof cut open round the vent
    p.add_mesh(box(-0.05, 6.05, -0.05, 0.0, -HALF, HALF), color="#6b7178")
    for b in (box(0, 6, 0, 2.4, -HALF - 0.03, -HALF), box(6.0, 6.03, 0, 2.4, -HALF, HALF), box(-0.03, 0.0, 0, 2.4, -HALF, HALF)):
        p.add_mesh(b, color="#7d95ad", opacity=0.22)
    x0, x1, zv = VENT
    for b in (box(0, x0, 2.4, 2.5, -HALF, HALF), box(x1, 6, 2.4, 2.5, -HALF, HALF), box(x0, x1, 2.4, 2.5, zv, HALF), box(x0, x1, 2.4, 2.5, -HALF, -zv)):
        p.add_mesh(b, color="#8fa3b8", opacity=0.30)
    for b in (box(0, 6, 0, 2.5, -HALF, HALF),):
        p.add_mesh(b.extract_feature_edges(30), color="#dfe6ee", line_width=2.0)
    # the cargo
    for a, b, h, z in STACKS:
        for s in (1, -1) if z > 0 else (0,):
            q = box(a, b, 0, h, *(sorted((s * z, s * HALF)) if s else (-HALF, HALF)))
            p.add_mesh(q, color="#a07a4c", ambient=0.25)
            p.add_mesh(q.extract_feature_edges(30), color="#4d381f", line_width=1.5)
    # the plate and its frame
    a, b, zp, y0, y1 = PLATE
    p.add_mesh(box(a, b, y0 + lift, y1 + lift, -zp, zp), color="#c9ced4", specular=0.6)
    p.add_mesh(box(a, b, y0 + lift, y1 + lift, -zp, zp).extract_feature_edges(30), color="#30363c", line_width=1.5)
    coils, frame = wire(shapes, lift)
    for c in coils:
        p.add_mesh(c, scalars="moved", cmap="turbo", clim=(0, 300), show_scalar_bar=False, smooth_shading=True, specular=0.5)
    for _, z in SPRINGS[:2]:
        p.add_mesh(box(2.08, 3.92, frame, frame + 0.06, z - 0.09, z + 0.09), **steel)
        for x in (2.08, 3.84):
            p.add_mesh(box(x, x + 0.08, 2.5, frame, z - 0.04, z + 0.04), **steel)
    # the gas: the surface of the burning gas coloured by its pressure, and
    # the front of the pressure wave
    if grid is not None:
        nodes = grid.cell_data_to_point_data()
        hot = whole(nodes.contour([1500.0], scalars="temperature"))
        if hot.n_points:
            p.add_mesh(hot, scalars="pressure", cmap=clip, clim=(0.9, 50.0), log_scale=True, show_scalar_bar=False,
                       smooth_shading=True, opacity=1.0 if not close else 0.55, specular=0.25)
        shock = whole(nodes.contour([1.25], scalars="pressure"))
        if shock.n_points:
            p.add_mesh(shock, color="#9fd8ff", opacity=0.16, smooth_shading=True)
    p.set_background("#10151c", top="#33404f")
    return pv


# the times of the four pictures (s); none: about the first self-ignition
TIMES = ()
CAMERA = [(0.6, 5.0, 9.0), (3.05, 1.45, 0.0), (0, 1, 0)]
NEAR = [(1.7, 3.35, 3.6), (3.0, 2.62, 0.0), (0, 1, 0)]


def picture(grid, shapes, lift, size=(1500, 940), camera=CAMERA, close=False):
    import pyvista as pv

    p = pv.Plotter(off_screen=True, window_size=size, lighting="three lights")
    scene(p, grid, shapes, lift, close=close)
    p.camera_position = camera
    p.camera.view_angle = 30
    p.enable_anti_aliasing("ssaa")
    im = p.screenshot(return_img=True)
    p.close()
    return im


def load(run, spring):
    import json

    body = table(os.path.join(run, "body_relief_plate.csv"))
    tb, lb = column(body, "time"), column(body, "lift")
    with open(os.path.join(spring, "spring_shapes.json")) as f:
        shapes = json.load(f)
    return snapshots(run), shapes, lambda t: float(np.interp(t, tb, lb))


def colourbar(fig, box_, label="pressure at the surface of the burning gas (bar)"):
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    from matplotlib.ticker import FixedLocator, NullLocator, ScalarFormatter

    ax = fig.add_axes(box_)
    bar = fig.colorbar(plt.cm.ScalarMappable(LogNorm(0.9, 50.0), "turbo"), cax=ax, orientation="horizontal", label=label)
    bar.ax.xaxis.set_major_locator(FixedLocator([1, 2, 5, 10, 20, 50]))
    bar.ax.xaxis.set_minor_locator(NullLocator())
    bar.ax.xaxis.set_major_formatter(ScalarFormatter())


def first_ignition(run):
    """The time of the first self-ignition (s), from the log of the run."""
    with open(os.path.join(run, "flow.log")) as f:
        m = re.search(r"t = (\S+) s: the first self-ignition", f.read())
    return float(m.group(1)) if m else None


def fields_picture(run, snaps, shapes, lift, out, times):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig = plt.figure(figsize=(15.0, 10.3))
    for k, want in enumerate(times):
        t, path = min(snaps, key=lambda s: abs(s[0] - want))
        ax = fig.add_axes([0.003 + 0.499 * (k % 2), 0.525 - 0.447 * (k // 2), 0.495, 0.442])
        ax.imshow(picture(read(path), shapes, lift(t)), aspect="auto")
        ax.text(0.02, 0.95, f"{t * 1e3:.1f} ms, plate lift {lift(t) * 1e3:.0f} mm", transform=ax.transAxes, color="white", fontsize=14, va="top")
        ax.set_axis_off()
    colourbar(fig, [0.3, 0.052, 0.4, 0.013])
    p = os.path.join(out, "container_3d.png")
    fig.savefig(p, dpi=110)
    plt.close(fig)
    print(p)


def springs_picture(snaps, shapes, lift, out, times):
    import matplotlib.pyplot as plt

    fig = plt.figure(figsize=(15.0, 5.3))
    for k, want in enumerate(times):
        t, path = min(snaps, key=lambda s: abs(s[0] - want))
        ax = fig.add_axes([0.003 + 0.499 * k, 0.12, 0.495, 0.875])
        ax.imshow(picture(read(path), shapes, lift(t), camera=NEAR, close=True), aspect="auto")
        ax.text(0.02, 0.95, f"{t * 1e3:.1f} ms, plate lift {lift(t) * 1e3:.0f} mm", transform=ax.transAxes, color="white", fontsize=14, va="top")
        ax.set_axis_off()
    colourbar(fig, [0.3, 0.09, 0.4, 0.02])
    p = os.path.join(out, "container_3d_springs.png")
    fig.savefig(p, dpi=110)
    plt.close(fig)
    print(p)


def history_picture(run, out):
    import matplotlib.pyplot as plt

    body = table(os.path.join(run, "body_relief_plate.csv"))
    probes = table(os.path.join(run, "probes.csv"))
    fig, axes = plt.subplots(3, 1, figsize=(8.0, 7.8), sharex=True, constrained_layout=True)
    t, tb = column(probes, "time") * 1e3, column(body, "time") * 1e3
    axes[0].semilogy(t, column(probes, "far_wall_p") / 1e5, color="#c0392b", lw=1.2, label="far wall")
    axes[0].semilogy(t, column(probes, "below_plate_p") / 1e5, color="#1f5fa8", lw=1.2, label="below the plate")
    axes[0].set_ylabel("pressure (bar)")
    axes[0].legend(fontsize=9)
    axes[1].plot(tb, 2e-3 * column(body, "spring_force"), color="#1f5fa8", lw=1.5, label="four coil springs")
    axes[1].set_ylabel("spring force (kN)")
    axes[1].legend(fontsize=9)
    axes[2].plot(tb, 1e3 * column(body, "lift"), color="#1f5fa8", lw=1.5)
    axes[2].set_ylabel("plate lift (mm)")
    axes[2].set_xlabel("time (ms)")
    axes[2].set_xlim(0.0, tb[-1])
    p = os.path.join(out, "container_3d_history.png")
    fig.savefig(p, dpi=150)
    plt.close(fig)
    print(p)


def animation(snaps, shapes, lift, out, slow):
    """Every snapshot from `slow` on, every fifth before."""
    from PIL import Image, ImageDraw, ImageFont

    font = ImageFont.load_default(size=20)
    frames = []
    for i, (t, path) in enumerate(snaps):
        if t < slow and i % 5:
            continue
        im = Image.fromarray(picture(read(path), shapes, lift(t), size=(1280, 800))).resize((640, 400), Image.LANCZOS)
        ImageDraw.Draw(im).text((12, 8), f"{t * 1e3:4.1f} ms   plate lift {lift(t) * 1e3:3.0f} mm", fill="white", font=font)
        frames.append(im.quantize(256, dither=Image.Dither.NONE))
    p = os.path.join(out, "container_3d.gif")
    frames[0].save(p, save_all=True, append_images=frames[1:], duration=120, loop=0)
    print(p)


def main():
    args = [a for a in sys.argv[1:] if not re.fullmatch(r"--at|[\d.]+", a)]
    if len(args) != 3:
        sys.exit(__doc__)
    run, spring, out = args
    os.makedirs(out, exist_ok=True)
    snaps, shapes, lift = load(run, spring)
    if "--at" in sys.argv:
        from PIL import Image

        want = 1e-3 * float(sys.argv[sys.argv.index("--at") + 1])
        t, path = min(snaps, key=lambda s: abs(s[0] - want))
        Image.fromarray(picture(read(path), shapes, lift(t))).save(os.path.join(out, "container_3d_at.png"))
        print(f"t = {t * 1e3:.2f} ms, lift {lift(t) * 1e3:.1f} mm")
        return
    start = first_ignition(run) or 0.85 * snaps[-1][0]
    fields_picture(run, snaps, shapes, lift, out, TIMES or (start - 1.7e-3, start + 0.7e-3, start + 1.3e-3, start + 1.9e-3))
    springs_picture(snaps, shapes, lift, out, (start - 3.7e-3, start + 3.3e-3))
    history_picture(run, out)
    animation(snaps, shapes, lift, out, start - 3e-3)


if __name__ == "__main__":
    main()
