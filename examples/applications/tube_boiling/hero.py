"""Hero image of subcooled boiling in a heated tube, drawn like a technical
illustration: a glass tube with the steam bubbles, the liquid velocity on
the plane through the axis and the liquid temperature on sections across,
all from one run of the two-fluid model with wall boiling.

    pip install pyvista h5py matplotlib
    foehn flow examples/cases/flow/boiling_pipe_bartolomei_b7.toml --out output/boiling_pipe/b7
    python3 examples/applications/tube_boiling/hero.py output/boiling_pipe/b7 hero.png

The run is an axisymmetric wedge; the image turns it about the axis to the
whole tube. The tube is vertical with the flow upward; it is drawn lying,
the flow from left to right. The golden arrows on the axis are as long as
the liquid is fast there; the blue stream tubes follow the liquid velocity
of the run. The grey pipes at the ends are drawn for the look only.

The radius is drawn S times larger than the length (a tube of 12 mm and
1.5 m is a line otherwise), the bubbles SB times. The bubbles are not
tracked by the two-fluid model: they are drawn in the upper quarter
towards the viewer where the run has steam, so many that they fill the
void fraction of their place, each of the local bubble diameter of the
run (field `bubble_diameter`).
"""
import os
import tomllib
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv

S = 20.0  # the radius against the length
SB = 14.0  # the bubbles against their size
NEEDED = ("vof_alpha", "liquid_temperature", "bubble_diameter", "velocity_x", "velocity_y")
INK = "#16202c"
GOLD = "#d9a521"
EDGE = "#2f55d4"
NTH = 96  # cells around


def read(run):
    """x (mm), r (mm) of the cell centres and the fields, on the (x, r) grid."""
    path = run if run.endswith(".vtkhdf") else os.path.join(run, "fields.vtkhdf")
    with h5py.File(path, "r") as f:
        g = f["VTKHDF/internal"] if "internal" in f["VTKHDF"] else f["VTKHDF"]
        have = sorted(g["CellData"].keys())
        names = {}
        for n in NEEDED:
            alt = [k for k in have if k == n or (n == "vof_alpha" and k == "volume_fraction")]
            if not alt:
                sys.exit(f"fields.vtkhdf has no {n}; it has {have}")
            names[n] = alt[0]
        pts = g["Points"][:] * 1000.0
        conn, off = g["Connectivity"][:], g["Offsets"][:]
        data = {n: g["CellData"][names[n]][:] for n in NEEDED}
    cen = np.array([pts[conn[off[i] : off[i + 1]]].mean(axis=0) for i in range(len(off) - 1)])
    x = cen[:, 0]
    r = np.hypot(cen[:, 1], cen[:, 2])
    xs = np.unique(np.round(x, 6))
    rs = np.unique(np.round(r, 4))
    ix = np.searchsorted(xs, np.round(x, 6))
    ir = np.searchsorted(rs, np.round(r, 4))
    grid = {}
    for k, v in data.items():
        a = np.full((len(xs), len(rs)), np.nan)
        a[ix, ir] = v
        grid[k] = a
    return xs, rs, grid


def t_sat_if97(p):
    """Saturation temperature (K) at p (Pa), IAPWS-IF97 region 4."""
    n = [0.11670521452767e4, -0.72421316703206e6, -0.17073846940092e2, 0.12020824702470e5, -0.32325550322333e7, 0.14915108613530e2, -0.48232657361591e4, 0.40511340542057e6, -0.23855557567849, 0.65017534844798e3]
    b = (p / 1e6) ** 0.25
    e = b * b + n[2] * b + n[5]
    f = n[0] * b * b + n[3] * b + n[6]
    g = n[1] * b * b + n[4] * b + n[7]
    d = 2 * g / (-f - np.sqrt(f * f - 4 * e * g))
    return (n[9] + d - np.sqrt((n[9] + d) ** 2 - 4 * (n[8] + n[9] * d))) / 2


def trace(xs, rs, u, v, x, r, xend, rmax, alpha=None):
    """A path line of the field (u, v) on the (x, r) grid (mm, m/s), from
    (x, r) until xend, the radius drawn S times larger; stops where
    alpha (if given) falls under 1e-3."""
    pts = []
    for _ in range(20000):
        i = np.clip(np.searchsorted(xs, x) - 1, 0, len(xs) - 2)
        j = np.clip(np.searchsorted(rs, r) - 1, 0, len(rs) - 2)
        tx = np.clip((x - xs[i]) / (xs[i + 1] - xs[i]), 0.0, 1.0)
        tr = np.clip((r - rs[j]) / (rs[j + 1] - rs[j]), 0.0, 1.0)

        def at(a):
            return (1 - tx) * ((1 - tr) * a[i, j] + tr * a[i, j + 1]) + tx * ((1 - tr) * a[i + 1, j] + tr * a[i + 1, j + 1])

        ux, ur = at(u), at(v)
        if alpha is not None and at(alpha) < 1e-3 and pts:
            break
        pts.append((x, r, np.hypot(ux, ur)))
        if x >= xend:
            break
        # steps of 2 mm along the drawn path
        sp = np.hypot(ux, ur * S)
        h = 2.0 / max(sp, 1e-9)
        x += h * ux
        r = float(np.clip(r + h * ur, 0.02 * rmax, 0.97 * rmax))
    return np.array(pts)


def edges(c, lo, hi):
    e = np.empty(len(c) + 1)
    e[1:-1] = 0.5 * (c[1:] + c[:-1])
    e[0], e[-1] = lo, hi
    return e


def main(argv):
    if len(argv) < 3:
        sys.exit(__doc__)
    run, out = argv[1], argv[2]
    size = (3200, 1800)
    xs, rs, f = read(run)
    rd = os.path.dirname(run) if run.endswith(".vtkhdf") else run
    with open(os.path.join(rd, "case.resolved.toml"), "rb") as fh:
        bo = tomllib.load(fh)["two_fluid"]["boiling"]
    p_mpa = bo["pressure"] / 1e6
    t_in = next(iter(bo["inflow_temperature"].values())) - 273.15
    q = next(iter(bo["heat_flux"].values()))
    t_sat = float(t_sat_if97(bo["pressure"])) - 273.15
    L = float(xs[-1] + 0.5 * (xs[-1] - xs[-2]))
    R = float(rs[-1] + 0.5 * (rs[-1] - rs[-2]))
    xe, re = edges(xs, 0.0, L), edges(rs, 0.0, R)
    alpha = np.clip(f["vof_alpha"], 0.0, 1.0)
    tl = f["liquid_temperature"] - 273.15
    dmm = f["bubble_diameter"] * 1000.0
    speed = np.hypot(f["velocity_x"], f["velocity_y"])
    Rs = R * S
    rw = Rs + 0.06 * Rs  # the outer radius of the glass

    pl = pv.Plotter(off_screen=True, window_size=size)
    pl.set_background("white")
    pl.enable_depth_peeling(12)

    # the plane through the axis: the liquid speed, both halves
    vlim = (0.0, float(np.nanpercentile(speed, 99.5)))
    for sign in (+1.0, -1.0):
        X, Rr = np.meshgrid(xe, re * S, indexing="ij")
        sg = pv.StructuredGrid(X, sign * Rr, np.zeros_like(X))
        sg.cell_data["v"] = speed.ravel(order="F")
        pl.add_mesh(sg, scalars="v", cmap="viridis", clim=vlim, show_scalar_bar=False, lighting=False)

    # sections across: the liquid temperature, like the plates of a bundle
    tlim = (float(np.nanmin(tl)), float(np.nanpercentile(tl, 99.0)))
    stations = np.linspace(0.0, L, 6)
    for xx in stations:
        i = int(np.clip(np.searchsorted(xs, xx), 0, len(xs) - 1))
        disc = pv.Disc(center=(xx, 0, 0), inner=0.0, outer=Rs, normal=(1, 0, 0), r_res=24, c_res=NTH)
        disc.point_data["T"] = np.interp(np.hypot(disc.points[:, 1], disc.points[:, 2]) / S, rs, tl[i])
        pl.add_mesh(disc, scalars="T", cmap="turbo", clim=tlim, show_scalar_bar=False, lighting=False)
        ring = pv.Disc(center=(xx, 0, 0), inner=Rs, outer=rw, normal=(1, 0, 0), c_res=NTH)
        pl.add_mesh(ring, color=EDGE, lighting=False)

    # the glass tube
    th = np.linspace(0.0, 2.0 * np.pi, NTH + 1)
    X, T = np.meshgrid(np.linspace(0.0, L, 200), th, indexing="ij")
    glass = pv.StructuredGrid(X, rw * np.cos(T), rw * np.sin(T)).extract_surface(algorithm="dataset_surface")
    pl.add_mesh(glass, color="#9fd8f5", opacity=0.22, smooth_shading=True, specular=0.9, specular_power=50, silhouette=dict(color=EDGE, line_width=5.0))

    # the bubbles: in the upper quarter towards the viewer, so many that
    # they fill the void fraction of their place
    rng = np.random.default_rng(11)
    centres, radii = [], []
    for i in range(len(xs)):
        xa, xb = xe[i], xe[i + 1]
        for j in range(len(rs)):
            a = alpha[i, j]
            if not a > 1e-3:
                continue
            rad = 0.5 * dmm[i, j] * SB
            vol = (xb - xa) * 0.25 * np.pi * (re[j + 1] ** 2 - re[j] ** 2) * S * S
            k = rng.poisson(a * vol / (4.0 / 3.0 * np.pi * rad**3))
            if k == 0:
                continue
            px = rng.uniform(xa, xb, k)
            rr = np.minimum(np.sqrt(rng.uniform(re[j] ** 2, re[j + 1] ** 2, k)) * S, Rs - rad)
            th_ = rng.uniform(0.0, 0.5 * np.pi, k)
            centres.append(np.column_stack([px, np.maximum(rr * np.cos(th_), 0.3 * rad), np.maximum(rr * np.sin(th_), 0.3 * rad)]))
            radii.append(np.full(k, rad))
    nb = 0
    if centres:
        pts = pv.PolyData(np.vstack(centres))
        pts["radius"] = np.concatenate(radii)
        nb = pts.n_points
        glyph = pts.glyph(scale="radius", factor=2.0, orient=False, geom=pv.Sphere(radius=0.5, theta_resolution=16, phi_resolution=12))
        pl.add_mesh(glyph, color="#eef9ff", ambient=0.35, diffuse=0.75, specular=1.0, specular_power=60, smooth_shading=True)

    # the flow: golden arrows in the lower half before the plane, as long
    # as the liquid is fast on the axis; larger ones in and out
    def arrow(start, direction, length, width):
        return pv.Arrow(start=start, direction=direction, scale=length, tip_length=min(0.45, 2.6 * width / length), tip_radius=1.3 * width / length, shaft_radius=0.55 * width / length, tip_resolution=40, shaft_resolution=40)

    gold = dict(color=GOLD, ambient=0.45, diffuse=0.7, specular=0.4, silhouette=dict(color="#6b4e00", line_width=2.5))
    umax = float(np.nanmax(speed[:, 0]))
    for a0, a1 in zip(stations[:-1], stations[1:]):
        xm = 0.5 * (a0 + a1)
        i = int(np.searchsorted(xs, xm))
        length = 0.8 * (a1 - a0) * (0.35 + 0.65 * speed[i, 0] / umax)
        pl.add_mesh(arrow((xm - 0.5 * length, -0.45 * Rs, 0.5 * Rs), (1, 0, 0), length, 0.16 * Rs), **gold)
    # the water: stream tubes of the liquid velocity in the lower quarter
    # towards the viewer, from the inlet to the outlet
    ul, vl = f["velocity_x"], f["velocity_y"]
    for r0, angs in ((0.86, (0.57, 0.68, 0.8, 0.93)), (0.28, (0.62, 0.9))):
        for ang in angs:
            path = trace(xs, rs, ul, vl, 1.0, r0 * R, L - 1.0, R)
            if len(path) < 3:
                continue
            rr = path[:, 1] * S
            P = np.column_stack([path[:, 0], rr * np.cos(ang * np.pi), rr * np.sin(ang * np.pi)])
            pl.add_mesh(pv.lines_from_points(P).tube(radius=0.035 * Rs, n_sides=16), color="#1f8fe8", smooth_shading=True, ambient=0.4, specular=0.7, specular_power=30)

    # the pipes that bring the water and take the mixture away
    big = 0.55 * Rs
    stub = 0.1 * L
    steel = dict(color="#8d949c", smooth_shading=True, ambient=0.3, specular=0.6, specular_power=30, silhouette=dict(color="#2b3138", line_width=3.0))
    for xa in (-stub, L):
        pl.add_mesh(pv.Cylinder(center=(xa + 0.5 * stub, 0, 0), direction=(1, 0, 0), radius=0.62 * rw, height=stub, resolution=NTH, capping=True), **steel)
        xf = 0.0 if xa < 0 else L
        pl.add_mesh(pv.Cylinder(center=(xf + (-0.012 if xa < 0 else 0.012) * L, 0, 0), direction=(1, 0, 0), radius=1.12 * rw, height=0.024 * L, resolution=NTH, capping=True), **steel)
    pl.add_mesh(arrow((-stub - 0.19 * L, 0, 0), (1, 0, 0), 0.16 * L, big), **gold)
    pl.add_mesh(arrow((L + stub + 0.03 * L, 0, 0), (1, 0, 0), 0.16 * L, big), **gold)
    # the heat into the wall
    red = dict(color="#e2452a", ambient=0.5, diffuse=0.7, silhouette=dict(color="#7a1608", line_width=2.0))
    for xx in 0.5 * (stations[:-1] + stations[1:]):
        for ang in (0.72 * np.pi, -0.3 * np.pi):
            d = np.array([0.0, np.cos(ang), np.sin(ang)])
            pl.add_mesh(arrow(np.array([xx, 0, 0]) + d * (rw + 0.75 * Rs), -d, 0.65 * Rs, 0.13 * Rs), **red)

    pl.enable_anti_aliasing("ssaa")
    pl.remove_all_lights()
    cx = 0.5 * L
    for pos, inten in (((cx - 600, 900, 1400), 0.9), ((cx + 900, 300, -300), 0.4), ((cx, 900, 200), 0.4), ((cx + 300, -900, 1500), 0.35)):
        pl.add_light(pv.Light(position=pos, focal_point=(cx, 0, 0), intensity=inten, light_type="scene light"))
    cam = [float(v) for v in os.environ.get("HERO_CAM", "-1000,650,2200,-0.22,33.5").split(",")]
    pl.camera.position = (cx + cam[0], cam[1], cam[2])
    pl.camera.focal_point = (cx, -20.0, 0.0)
    pl.camera.up = (-cam[3], 1.0, 0.0)
    pl.camera.view_angle = cam[4]
    raw = out.replace(".png", "_raw.png")
    img = pl.screenshot(raw, return_img=True)

    def at(x, y, zz):
        r = pl.renderer
        r.SetWorldPoint(x, y, zz, 1.0)
        r.WorldToDisplay()
        d = r.GetDisplayPoint()
        return d[0] / size[0], d[1] / size[1]

    w = rs * np.diff(re)
    void_out = float(np.nansum(alpha[-1] * w) / np.sum(w))
    xon = xs[next(i for i in range(len(xs)) if np.nanmax(alpha[i]) > 0.01)]
    marks = {
        "Water in": (at(-stub - 0.11 * L, 0.5 * big, 0), (-0.01, 0.13)),
        "Steam and water out": (at(L + stub + 0.1 * L, 0.5 * big, 0), (-0.04, 0.13)),
        "Heated tube wall, drawn as glass": (at(0.12 * L, rw, 0), (-0.05, 0.17)),
        f"Heat, {q / 1e6:.2f} MW/m²": (at(0.5 * (stations[2] + stations[3]), -0.75 * rw - 0.5 * Rs, 0.8 * rw), (0.06, -0.13)),
        "Liquid temperature": (at(stations[2], -0.3 * Rs, 0.6 * Rs), (-0.03, -0.24)),
        "Liquid speed": (at(0.5 * (stations[3] + stations[4]) + 0.06 * L, -0.8 * Rs, 0.0), (0.1, -0.2)),
        "First bubbles at the wall": (at(xon + 0.06 * L, 0.9 * Rs, 0.3 * Rs), (-0.04, 0.2)),
        "Water stream tubes": (at(0.13 * L, 0.86 * Rs * np.cos(0.8 * np.pi), 0.86 * Rs * np.sin(0.8 * np.pi)), (-0.03, -0.2)),
        "Steam bubbles": (at(0.9 * L, 0.6 * Rs, 0.5 * Rs), (-0.07, 0.2)),
    }
    pl.close()

    fig = plt.figure(figsize=(16, 9), dpi=200, facecolor="white")
    ax = fig.add_axes((0, 0, 1, 1))
    ax.imshow(img, extent=(0, 1, 0, 1), aspect="auto")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    for name, (xy, d) in marks.items():
        ax.annotate(name, xy=xy, xytext=(xy[0] + d[0], xy[1] + d[1]), color=INK, fontsize=17, fontweight="bold", ha="center", va="center", arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.6, shrinkA=8, shrinkB=1, mutation_scale=16))
    ax.text(0.03, 0.94, "Boiling in a heated tube", color=INK, fontsize=30, fontweight="bold", va="center")
    ax.text(
        0.03,
        0.895,
        f"Water at {p_mpa:.1f} MPa enters at {t_in:.0f} °C, boils at {t_sat:.0f} °C and leaves with {100 * void_out:.0f} % steam by volume",
        color="#44566b",
        fontsize=15,
        va="center",
    )
    bars = (("liquid speed (m/s)", "viridis", vlim), ("liquid temperature (°C)", "turbo", tlim))
    for i, (label, cmap, lim) in enumerate(bars):
        cax = fig.add_axes((0.045 + 0.235 * i, 0.075, 0.19, 0.016))
        cb_ = fig.colorbar(matplotlib.cm.ScalarMappable(matplotlib.colors.Normalize(*lim), cmap), cax=cax, orientation="horizontal")
        cb_.set_label(label, color=INK, fontsize=11, labelpad=4)
        cb_.ax.xaxis.set_tick_params(color=INK, labelcolor=INK, labelsize=10)
        cb_.locator = matplotlib.ticker.MaxNLocator(5)
        cb_.update_ticks()
        cb_.outline.set_edgecolor(INK)
    ax.text(0.985, 0.075, f"Foehncraft · two-fluid model with wall boiling · vertical tube drawn lying, radius {S:.0f}×, bubbles {SB:.0f}×", color="#6a7a8c", fontsize=11, ha="right", va="center")
    fig.savefig(out, dpi=200, facecolor="white")
    os.remove(raw)
    print(out, nb, void_out, xon)


if __name__ == "__main__":
    main(sys.argv)
