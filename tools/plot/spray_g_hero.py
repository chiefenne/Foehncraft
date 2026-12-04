"""Hero image of the Spray G injector: the 8 plumes of the G1 sector run
(spray_g_g1.toml with the injector device of spray_g_device_injectors.toml)
in 3D, cut open along the plane of plumes 1 and 5.

    pip install pyvista h5py matplotlib
    target/release/foehn flow examples/cases/flow/spray_g_g1.toml \
        --set spray.include=spray_g_device_injectors.toml --set time.end_time=8e-4 \
        --set output.fields_interval=1e-4 --set spray.write_every=100 \
        --out output/spray_g_hero --threads 8
    python3 -m tools.plot.spray_g_hero OUT_DIR output/spray_g_hero spray_g_hero.png --time 0.8

The sector holds one eighth of the injector; every parcel is mirrored about
its plume plane and turned by k·45° into the 8 plumes (as in
`spray_g_metrics.full_injector`). The scene is cut along the plane of
plumes 1 and 5: the plumes on the far side are taken off, plumes 1 and 5
are cut in half, and the plane shows the gas of the plume plane of the run
(the cells on `zmin`), on the side of plume 1 the fuel vapour, on the side
of plume 5 the gas temperature (the cooling by evaporation). The drops are
spheres coloured and sized by their diameter (the size drawn larger than
true, with a floor so that the small drops stay visible): the blobs of the
hole break up into drops of a few µm within millimetres (KH-ACT). The
injector tip is the standard gasoline tip of assets/injectors/, placed by
the device (spray/devices.vtu of the run). The injector axis points down.
"""
import argparse
import glob
import os
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pyvista as pv  # noqa: E402

from tools.plot.spray_g_g1 import VAPOUR, cells, nearest, parcel_files, parcels, plume_plane, step_of, times  # noqa: E402
from tools.plot.spray_g_metrics import PLUMES, SECTOR  # noqa: E402

BG = "#0b1220"
TURN = 0.5 * np.radians(SECTOR)  # the plume plane φ = −SECTOR/2 onto φ = 0


def view_frame(xyz):
    """Case frame (m, axis x) to the view frame (mm): plume 1 in the plane
    z = 0 on +y, the injector axis x unchanged."""
    c, s = np.cos(TURN), np.sin(TURN)
    y, z = xyz[:, 1], xyz[:, 2]
    return np.column_stack([xyz[:, 0], c * y - s * z, s * y + c * z]) * 1e3


def full_injector(x):
    """The parcels of the sector (view frame, mm) as the 8 plumes; returns
    the points and the index of the parcel each copy comes from."""
    r = np.hypot(x[:, 1], x[:, 2])
    phi = np.arctan2(x[:, 2], x[:, 1])
    pts, src = [], []
    for sign in (1.0, -1.0):
        for k in range(PLUMES):
            a = sign * phi + k * 2.0 * np.pi / PLUMES
            pts.append(np.column_stack([x[:, 0], r * np.cos(a), r * np.sin(a)]))
            src.append(np.arange(len(x)))
    return np.concatenate(pts), np.concatenate(src)


def field_files(run):
    files = glob.glob(os.path.join(run, "fields_*.vtkhdf")) or glob.glob(os.path.join(run, "fields", "*.vtkhdf"))
    if not files and os.path.exists(os.path.join(run, "fields.vtkhdf")):
        files = [os.path.join(run, "fields.vtkhdf")]
    if not files:
        sys.exit(f"{run} has no field files (fields_*.vtkhdf)")
    return sorted(files, key=lambda p: step_of(p) if p[-8:-7].isdigit() else 10**9)


def plane(field_path):
    """The plume plane (x, r in mm, as quads) with the vapour and the gas
    temperature of the cells on it."""
    _, xyz, d = cells(field_path)
    quads, keep = plume_plane(xyz)
    for name in (VAPOUR, f"Y_{VAPOUR}", f"mass_fraction_{VAPOUR}"):
        if name in d:
            y = d[name][keep]
            break
    else:
        sys.exit(f"{field_path} has no field of {VAPOUR}; it has {', '.join(sorted(d))}")
    if "temperature" not in d:
        sys.exit(f"{field_path} has no field `temperature`; it has {', '.join(sorted(d))}")
    return np.asarray(quads), y, d["temperature"][keep]


def half_plane(quads, sign):
    """The (x, r) quads as a surface in the plane z = 0, on +y (sign 1) or −y."""
    n = len(quads)
    pts = np.zeros((4 * n, 3))
    pts[:, 0] = quads[:, :, 0].ravel()
    pts[:, 1] = sign * quads[:, :, 1].ravel()
    faces = np.column_stack([np.full(n, 4), np.arange(4 * n).reshape(n, 4)]).ravel()
    return pv.PolyData(pts, faces)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run")
    ap.add_argument("out")
    ap.add_argument("--time", type=float, default=0.8, help="ms (the nearest parcel and field file)")
    ap.add_argument("--glyph-scale", type=float, default=3.0, help="drawn size of a drop against its diameter")
    ap.add_argument("--min-size", type=float, default=0.035, help="mm, the smallest drawn drop")
    ap.add_argument("--max-size", type=float, default=0.25, help="mm, the largest drawn drop")
    ap.add_argument("--max-drops", type=int, default=150000, help="drawn drops at most (a random subset above)")
    ap.add_argument("--size", default="3200x1800")
    a = ap.parse_args(sys.argv[2:] if sys.argv[1:2] == ["OUT_DIR"] else sys.argv[1:])
    size = tuple(int(v) for v in a.size.split("x"))
    run = a.run

    pfile = nearest(parcel_files(run), a.time)
    xp, dp, _, tp = parcels(pfile)
    tmap = times(run)
    ffiles = field_files(run)
    ffile = min(ffiles, key=lambda p: abs(tmap.get(step_of(p), 1e9) - tp)) if len(ffiles) > 1 else ffiles[0]
    tf = tmap.get(step_of(ffile), tp)
    print(f"parcels {pfile} ({tp * 1e3:.3f} ms), field {ffile} ({tf * 1e3:.3f} ms)")

    # the drops of the 8 plumes in front of the cut (z ≥ 0)
    pts, src = full_injector(view_frame(xp))
    front = pts[:, 2] >= 0.0
    pts, src = pts[front], src[front]
    if len(pts) > a.max_drops:
        pick = np.random.default_rng(3).choice(len(pts), a.max_drops, replace=False)
        pts, src = pts[pick], src[pick]
    dum = dp[src] * 1e6
    drops = pv.PolyData(pts)
    drops["d"] = dum
    drops["r"] = np.clip(dp[src] * 1e3 * a.glyph_scale, a.min_size, a.max_size)
    dlim = (0.0, float(np.percentile(dum, 99.0)))
    glyphs = drops.glyph(scale="r", orient=False, factor=1.0, geom=pv.Sphere(radius=1.0, theta_resolution=8, phi_resolution=6))

    quads, yv, tg = plane(ffile)
    # the plane around the spray only
    reach = max(float(pts[:, 0].max()), 8.0)
    xmax, rmax = 1.15 * reach, 0.8 * reach
    inside = (quads[:, :, 0].min(axis=1) < xmax) & (quads[:, :, 1].min(axis=1) < rmax)
    quads, yv, tg = quads[inside], yv[inside], tg[inside]
    up = half_plane(quads, 1.0)  # plume 1: vapour
    up.cell_data["Y"] = yv * 100.0
    dn = half_plane(quads, -1.0)  # plume 5: gas temperature
    dn.cell_data["T"] = tg - 273.15
    ylim = (0.0, float(np.percentile(yv, 99.9) * 100.0))
    tlim = (float(np.percentile(tg, 0.2) - 273.15), float(np.max(tg) - 273.15))

    pl = pv.Plotter(off_screen=True, window_size=size)
    pl.set_background(BG, top="#1c2a44")
    flat = dict(show_scalar_bar=False, lighting=False)
    up, dn = up.clean(tolerance=1e-6).cell_data_to_point_data(), dn.clean(tolerance=1e-6).cell_data_to_point_data()
    pl.add_mesh(up, scalars="Y", cmap="magma", clim=ylim, **flat)
    pl.add_mesh(dn, scalars="T", cmap="Blues", clim=tlim, **flat)
    for half in (up, dn):
        pl.add_mesh(half.extract_feature_edges(boundary_edges=True, feature_edges=False, manifold_edges=False, non_manifold_edges=False), color="#5b6f8a", line_width=2, lighting=False)
    pl.add_mesh(glyphs, scalars="d", cmap="turbo", clim=dlim, show_scalar_bar=False, smooth_shading=True, specular=0.5, specular_power=20)

    # the injector tip, as the run placed it
    dev = pv.read(os.path.join(run, "spray", "devices.vtu"))
    dev.points = view_frame(np.asarray(dev.points))
    body = dev.extract_surface(algorithm="dataset_surface")
    pl.add_mesh(body, color="#b8c4d2", metallic=0.6, roughness=0.35, pbr=True, smooth_shading=True, split_sharp_edges=True)
    # the injector body above the tip, cut along the plane like the rest
    b = body.bounds
    rbody = max(b[3], b[5])
    shaft = pv.Cylinder(center=(b[0] - 2.5, 0, 0), direction=(1, 0, 0), radius=rbody, height=5.0, resolution=96, capping=True).clip("z", invert=False)
    pl.add_mesh(shaft, color="#8f9bab", metallic=0.6, roughness=0.4, pbr=True, smooth_shading=True)

    pl.enable_anti_aliasing("ssaa")
    pl.remove_all_lights()
    for pos, inten in (((-40, 30, 120), 0.9), ((60, -80, 90), 0.5), ((-60, 0, -10), 0.3)):
        pl.add_light(pv.Light(position=pos, focal_point=(20, 0, 0), intensity=inten, light_type="scene light"))
    pl.camera.up = (-1.0, 0.0, 0.0)  # the injector axis points down
    L = reach
    focal = np.array([0.55 * L, -0.3 * L, 0.05 * L])
    pl.camera.focal_point = tuple(focal)
    pl.camera.position = tuple(focal + L * np.array([-1.5, 1.7, 3.35]))
    pl.camera.view_angle = 30.0
    raw = a.out.replace(".png", "_raw.png")
    img = pl.screenshot(raw, return_img=True)

    def at(x, y, z):
        r = pl.renderer
        r.SetWorldPoint(x, y, z, 1.0)
        r.WorldToDisplay()
        p = r.GetDisplayPoint()
        return p[0] / size[0], p[1] / size[1]

    # where to point: along plume 3 (φ = 90°, toward the viewer)
    th = np.radians(33.0)

    def plume(phi_deg, s):
        ph = np.radians(phi_deg)
        return s * np.cos(th), s * np.sin(th) * np.cos(ph), s * np.sin(th) * np.sin(ph)

    c = 1.0 / np.cos(th)
    pu, pd_ = up.points, dn.points
    band = (pu[:, 0] > 0.45 * L) & (pu[:, 0] < 0.7 * L)
    vap = pu[band][np.argmax(up["Y"][band])]
    band = (pd_[:, 0] > 0.35 * L) & (pd_[:, 0] < 0.6 * L)
    cool = pd_[band][np.argmin(dn["T"][band])]
    marks = {
        "injector": (at(b[0] + 2.0, -rbody, 0.0), (0.12, 0.0)),
        "hole exit: liquid blobs": (at(*plume(90.0, 1.5)), (-0.2, -0.03)),
        "breakup into drops": (at(*plume(135.0, 0.3 * L * c)), (-0.17, -0.02)),
        "fuel vapour": (at(*vap), (0.14, 0.04)),
        "evaporative cooling": (at(*cool), (-0.16, 0.0)),
        "plume 1, cut open": (at(*plume(0.0, 0.8 * L * c)), (0.12, 0.0)),
        "large drops at the plume head": (at(*plume(45.0, 0.95 * L * c)), (0.2, -0.02)),
    }
    pl.close()

    fig = plt.figure(figsize=(16, 9), dpi=size[0] / 16, facecolor=BG)
    ax = fig.add_axes((0, 0, 1, 1))
    ax.imshow(img, extent=(0, 1, 0, 1), aspect="auto")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    for name, (xy, dd) in marks.items():
        ax.annotate(name, xy=xy, xytext=(xy[0] + dd[0], xy[1] + dd[1]), color="white", fontsize=15, fontweight="bold", ha="center", va="center", arrowprops=dict(arrowstyle="-", color="white", lw=1.1, shrinkA=6, shrinkB=2))
    ax.text(0.03, 0.94, "Gasoline direct injection: ECN Spray G", color="white", fontsize=30, fontweight="bold", va="center")
    ax.text(0.03, 0.87, f"iso-octane at 200 bar into nitrogen at 300 °C and 6 bar,\n{tp * 1e3:.1f} ms after the start of injection, 8 holes", color="#b9c7d8", fontsize=15, va="center")
    bars = (
        ("drop diameter (µm)", "turbo", dlim),
        ("fuel vapour (mass %)", "magma", ylim),
        ("gas temperature (°C)", "Blues", tlim),
    )
    for i, (label, cmap, lim) in enumerate(bars):
        cax = fig.add_axes((0.06 + 0.31 * i, 0.075, 0.24, 0.016))
        cb = fig.colorbar(matplotlib.cm.ScalarMappable(matplotlib.colors.Normalize(*lim), cmap), cax=cax, orientation="horizontal")
        cb.set_label(label, color="white", fontsize=11, labelpad=4)
        cb.ax.xaxis.set_tick_params(color="white", labelcolor="white", labelsize=10)
        cb.locator = matplotlib.ticker.MaxNLocator(5)
        cb.update_ticks()
        cb.outline.set_edgecolor("#b9c7d8")
    ax.text(0.985, 0.94, "Foehncraft · drops drawn larger than true", color="#8fa3b8", fontsize=11, ha="right", va="center")
    fig.savefig(a.out, dpi=size[0] / 16, facecolor=BG)
    os.remove(raw)
    print(a.out)


if __name__ == "__main__":
    main()
