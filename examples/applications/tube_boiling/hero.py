"""Hero image of subcooled boiling in a heated tube: a cutaway of the tube
with the void fraction, the steam bubbles, the liquid temperature and the
heated wall, all from one run of the two-fluid model with wall boiling.

    pip install pyvista h5py matplotlib
    foehn flow examples/cases/flow/boiling_pipe_bartolomei_b7.toml --out output/boiling_pipe/b7
    python3 examples/applications/tube_boiling/hero.py output/boiling_pipe/b7 hero.png

Water (cyan) and steam (white) path lines follow the liquid and the gas
velocity of the run in the (x, r) plane, drawn on the cut.

The run is an axisymmetric wedge; the image turns it about the axis to the
whole tube. The upper half is taken off over most of the length. On the
cut, the half towards the viewer shows the void fraction with the steam
bubbles, the half behind it the liquid temperature. The tube is vertical
with the flow upward; it is drawn lying, the flow from left to right.

The radius is drawn S times larger than the length (a tube of 12 mm and
1.5 m is a line otherwise), and so are the bubbles. The bubbles are not
tracked by the two-fluid model: they are drawn where the run has steam,
so many on the cut that they cover the void fraction of their place, each
of the local bubble diameter of the run (field `bubble_diameter`).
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
OPA = 0.55  # the void half of the cut, the bubbles below seen through it
NEEDED = ("vof_alpha", "liquid_temperature", "vapour_temperature", "bubble_diameter", "velocity_x", "velocity_y", "gas_velocity_x", "gas_velocity_y")
BG = "#0b1220"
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
    rw = R + 1.0  # the outer radius of the wall (mm, drawn)
    x0, x1 = 120.0, L - 60.0  # the cut-open length
    band = (700.0, 760.0)  # a ring of the whole tube

    pl = pv.Plotter(off_screen=True, window_size=size)
    pl.set_background(BG, top="#1c2a44")

    # the cut: a plane y = 0 over the half towards the viewer (z > 0, void)
    # and behind (z < 0, liquid temperature)
    def cut_plane(field, sign, lo, hi):
        X, Rr = np.meshgrid(xe, re * S, indexing="ij")
        pts = np.column_stack([X.ravel(), np.zeros(X.size), sign * Rr.ravel()])
        sg = pv.StructuredGrid()
        sg.points = pts
        sg.dimensions = (len(re), len(xe), 1)
        sg.cell_data["v"] = field.ravel()
        c = sg.cell_centers().points[:, 0]
        pieces = [sg.extract_cells(np.nonzero(((c > x0) & (c < band[0])) | ((c > band[1]) & (c < x1)))[0])]
        return pieces

    a_cmap = matplotlib.colors.LinearSegmentedColormap.from_list("void", ["#0a3d7a", "#1f78c8", "#5fc3e4", "#c8f0ff", "#ffffff"])
    alim = (0.0, float(np.nanpercentile(alpha, 99.5)))
    tlim = (float(np.nanmin(tl)), float(np.nanpercentile(tl, 99.0)))
    for p in cut_plane(alpha, +1.0, *alim):
        pl.add_mesh(p, scalars="v", cmap=a_cmap, clim=alim, show_scalar_bar=False, lighting=True, ambient=0.35, opacity=OPA)
    for p in cut_plane(tl, -1.0, *tlim):
        pl.add_mesh(p, scalars="v", cmap="inferno", clim=tlim, show_scalar_bar=False, lighting=True, ambient=0.35)

    # the tube wall: a shell of steel, whole outside the cut, the lower half
    # in it; inside and outside surface, and its faces on the cut
    th = np.linspace(0.0, 2.0 * np.pi, NTH + 1)
    xw = np.linspace(0.0, L, 400)

    def shell(rad, a0, a1, xa, xb, inside):
        t = np.linspace(a0, a1, max(4, int(NTH * (a1 - a0) / (2 * np.pi)) + 1))
        xx = np.linspace(xa, xb, max(2, int((xb - xa) / 4.0)))
        X, T = np.meshgrid(xx, t, indexing="ij")
        sg = pv.StructuredGrid(X, rad * S * np.sin(T) if False else rad * S * np.cos(T), rad * S * np.sin(T))
        # y = r cos, z = r sin: the lower half is cos < 0
        sg = pv.StructuredGrid(X, rad * S * np.cos(T), rad * S * np.sin(T))
        return sg.extract_surface()

    steel = dict(color="#9aa7b6", metallic=0.0, specular=0.6, specular_power=30, smooth_shading=True)
    inner = dict(color="#5d6875", specular=0.3, smooth_shading=True)
    lower = (0.5 * np.pi, 1.5 * np.pi)
    full = (0.0, 2.0 * np.pi)
    segs = [(0.0, x0, full), (x0, band[0], lower), (band[0], band[1], full), (band[1], x1, lower), (x1, L, full)]
    for xa, xb, (a0, a1) in segs:
        pl.add_mesh(shell(rw / S * 1.0 / 1.0 if False else rw, a0, a1, xa, xb, False), **steel)
        if (a0, a1) == lower:
            pl.add_mesh(shell(R, a0, a1, xa, xb, True), **inner)
            # the faces of the wall on the cut
            for zs in (+1.0, -1.0):
                pl.add_mesh(pv.Box((xa, xb, -0.05, 0.05, min(zs * R * S, zs * rw * S), max(zs * R * S, zs * rw * S))), color="#c3ccd6", specular=0.4)
        # the ends of each piece: rings
    for xx in (x0, band[0], band[1], x1):
        ring = pv.Disc(center=(xx, 0, 0), inner=R * S, outer=rw * S, normal=(1, 0, 0), c_res=NTH)
        pl.add_mesh(ring, color="#c3ccd6")
    # the bubbles: in the quarter of the tube under the void half of the
    # cut (seen through it), so many that they fill the void fraction of
    # their place, each of the local bubble diameter of the run
    rng = np.random.default_rng(11)
    centres, radii, dia = [], [], []
    for i in range(len(xs)):
        xa, xb = xe[i], xe[i + 1]
        if not ((x0 < xa and xb < band[0]) or (band[1] < xa and xb < x1)):
            continue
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
            rr = np.sqrt(rng.uniform(re[j] ** 2, re[j + 1] ** 2, k)) * S
            rr = np.minimum(rr, R * S - rad)
            th_ = rng.uniform(0.5 * np.pi, np.pi, k)
            py = np.minimum(rr * np.cos(th_), -0.3 * rad)
            pz = np.maximum(rr * np.sin(th_), 0.3 * rad)
            centres.append(np.column_stack([px, py, pz]))
            radii.append(np.full(k, rad))
            dia.append(np.full(k, dmm[i, j]))
    nb = 0
    if centres:
        c = np.vstack(centres)
        pts = pv.PolyData(c)
        pts["radius"] = np.concatenate(radii)
        pts["d"] = np.concatenate(dia)
        nb = len(c)
        glyph = pts.glyph(scale="radius", factor=2.0, orient=False, geom=pv.Sphere(radius=0.5, theta_resolution=14, phi_resolution=10))
        pl.add_mesh(glyph, color="#f2fbff", ambient=0.45, diffuse=0.7, specular=0.9, specular_power=40, smooth_shading=True)

    # the flow: path lines of the water on the temperature half, of the
    # steam on the void half, just above the cut, with heads that show the way
    def ribbon(path, sign, color, rad, every):
        if len(path) < 3:
            return
        P = np.column_stack([path[:, 0], np.full(len(path), 1.2), sign * path[:, 1] * S])
        line = pv.lines_from_points(P)
        pl.add_mesh(line.tube(radius=rad, n_sides=16), color=color, smooth_shading=True, specular=0.6, ambient=0.4)
        seg = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))])
        for d0 in np.arange(every * 0.6, seg[-1] - 10.0, every):
            k = int(np.searchsorted(seg, d0))
            k = min(max(k, 1), len(P) - 2)
            dirv = P[k + 1] - P[k - 1]
            pl.add_mesh(pv.Cone(center=P[k], direction=dirv, height=5.0 * rad, radius=2.2 * rad, resolution=16), color=color, ambient=0.35, specular=0.5)

    ul, vl = f["velocity_x"], f["velocity_y"]
    ug, vg = f["gas_velocity_x"], f["gas_velocity_y"]
    for rr in (0.2, 0.5, 0.8):
        ribbon(trace(xs, rs, ul, vl, x0 + 1.0, rr * R, x1, R), -1.0, "#3fd0ff", 3.2, 150.0)
    xon = xs[next(i for i in range(len(xs)) if np.nanmax(alpha[i]) > 0.01)]
    j9 = int(np.searchsorted(rs, 0.9 * R))
    i5 = next(i for i in range(len(xs)) if alpha[i, j9] > 0.05)
    for xa in np.linspace(xs[i5], x1 - 250.0, 4):
        ribbon(trace(xs, rs, ug, vg, xa, 0.9 * R, x1, R), +1.0, "#ffffff", 2.6, 140.0)

    # the heat: arrows into the wall along the heated length, on the side
    # towards the viewer
    for xx in np.arange(170.0, L - 20.0, 110.0):
        for ang in (0.7 * np.pi,):
            d = np.array([0.0, np.cos(ang), np.sin(ang)])
            d = d * np.array([1.0, 1.0, -1.0]) if False else d
            d[2] = abs(d[2])
            start = np.array([xx, 0, 0]) + d * (rw * S + 3.3 * S)
            pl.add_mesh(pv.Arrow(start=start, direction=-d, scale=2.9 * S, tip_length=0.35, tip_radius=0.16, shaft_radius=0.06), color="#ff6a2a", ambient=0.6, specular=0.3)

    pl.enable_anti_aliasing("ssaa")
    pl.remove_all_lights()
    cx = 0.55 * L
    for pos, inten in (((cx - 600, 900, 1400), 0.9), ((cx + 900, 300, -300), 0.45), ((cx, 900, 200), 0.45), ((cx + 300, -900, 1500), 0.35)):
        pl.add_light(pv.Light(position=pos, focal_point=(cx, 0, 0), intensity=inten, light_type="scene light"))
    cam = [float(v) for v in os.environ.get("HERO_CAM", "-150,800,1900,0,-0.42,30").split(",")]
    pl.camera.position = (cx + cam[0], cam[1], cam[2])
    pl.camera.focal_point = (cx + cam[3], cam[4] * 0 - 10.0, 0.0)
    pl.camera.up = (-cam[4], 1.0, 0.0)
    pl.camera.view_angle = cam[5]
    raw = out.replace(".png", "_raw.png")
    img = pl.screenshot(raw, return_img=True)

    def at(x, y, zz):
        r = pl.renderer
        r.SetWorldPoint(x, y, zz, 1.0)
        r.WorldToDisplay()
        d = r.GetDisplayPoint()
        return d[0] / size[0], d[1] / size[1]

    xb_ = xs[next(i for i in range(len(xs)) if np.nanmax(alpha[i]) > 0.01)]
    yl = -rw * S
    marks = {
        f"heated wall, {q / 1e6:.2f} MW/m²": (at(0.62 * L, -0.75 * rw * S, 0.66 * rw * S), (0.04, -0.16)),
        "water in": (at(0.0, 0.0, 0.0), (-0.02, 0.12)),
        "steam and water out": (at(L, 0.0, 0.0), (0.03, 0.12)),
        "subcooled core": (at(0.3 * L, 0.01, -0.3 * R * S), (-0.04, 0.16)),
        "water": (at(0.6 * L, 1.2, -0.5 * R * S), (-0.03, 0.14)),
        "steam": (at(0.8 * L, 1.2, 0.55 * R * S), (0.06, -0.22)),
        "first bubbles at the wall": (at(xb_, -0.2 * R * S, 0.93 * R * S), (-0.2, 0.17)),
        "steam bubbles": (at(0.9 * L, -0.4 * R * S, 0.6 * R * S), (0.07, -0.2)),
        f"saturation, {t_sat:.0f} °C": (at(0.88 * L, 0.01, -0.4 * R * S), (-0.06, 0.12)),
    }
    pl.close()
    fig = plt.figure(figsize=(16, 9), dpi=200, facecolor=BG)
    ax = fig.add_axes((0, 0, 1, 1))
    ax.imshow(img, extent=(0, 1, 0, 1), aspect="auto")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    # the outlet void, averaged over the section (weights r)
    w = rs * np.diff(re)
    void_out = float(np.nansum(alpha[-1] * w) / np.sum(w))
    first = next(i for i in range(len(xs)) if np.nanmax(alpha[i]) > 0.01)
    for name, (xy, d) in marks.items():
        ax.annotate(name, xy=xy, xytext=(xy[0] + d[0], xy[1] + d[1]), color="white", fontsize=15, fontweight="bold", ha="center", va="center", arrowprops=dict(arrowstyle="-", color="white", lw=1.1, shrinkA=6, shrinkB=2))
    ax.text(0.03, 0.94, "Boiling in a heated tube", color="white", fontsize=30, fontweight="bold", va="center")
    ax.text(
        0.03,
        0.895,
        f"Water at {p_mpa:.1f} MPa enters at {t_in:.0f} °C and leaves with {100 * void_out:.0f} % steam: two-fluid model with wall boiling",
        color="#b9c7d8",
        fontsize=15,
        va="center",
    )
    bars = (
        ("steam volume fraction", a_cmap, alim),
        ("liquid temperature (°C)", "inferno", tlim),
    )
    for i, (label, cmap, lim) in enumerate(bars):
        cax = fig.add_axes((0.045 + 0.235 * i, 0.075, 0.19, 0.016))
        cb_ = fig.colorbar(matplotlib.cm.ScalarMappable(matplotlib.colors.Normalize(*lim), cmap), cax=cax, orientation="horizontal")
        cb_.set_label(label, color="white", fontsize=11, labelpad=4)
        cb_.ax.xaxis.set_tick_params(color="white", labelcolor="white", labelsize=10)
        cb_.locator = matplotlib.ticker.MaxNLocator(5)
        cb_.update_ticks()
        cb_.outline.set_edgecolor("#b9c7d8")
    ax.text(0.985, 0.94, f"Foehncraft · radius drawn {S:.0f}×, bubbles {SB:.0f}× their size", color="#8fa3b8", fontsize=11, ha="right", va="center")
    ax.text(0.985, 0.075, "vertical tube, flow upward, drawn lying", color="#8fa3b8", fontsize=11, ha="right", va="center")
    fig.savefig(out, dpi=200, facecolor=BG)
    os.remove(raw)
    print(out, nb, void_out, xs[first])


if __name__ == "__main__":
    main(sys.argv)
