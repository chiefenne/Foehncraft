"""The motion bundle of engine stage EN0 (gallery and recipe engine-motion-bundle).

engine_bundle_piston.png: the closed chamber of
examples/cases/flow/engine_piston_bundle.toml, moved by the bundle
examples/bundles/piston_box. Left: the mid-plane of the mesh at 180, 270,
315 and 360 degrees of crank angle, coloured by the density of the gas,
with the piston drawn in grey. Right, top: p₀ against the volume over the
revolution on the isentrope. Right, bottom: the difference of p₀ to the
isentrope over the crank angle for three time steps.
engine_piston_layers.png: the same run at 270 degrees against the exact
even compression. Left: the mid-plane coloured by the gas speed towards
the head. Middle: the velocity of every cell layer against u = (x/H) dH/dt.
Right: the pressure against the exact parabola of a gas column that the
piston accelerates. Both with the values of the solver before the wall rows
of the pressure gradient took the acceleration of the piston (recorded
2026-12-04).
engine_bundle_replay.png: the solver's replay of a bundle of the mesher
(KoflCraft's valve in a pipe). Top: the meridional half plane of the mesh
at the smallest and the largest lift, coloured by the weight of the nodes.
Bottom left: the lift and the domain volume over the crank angle. Bottom
right: what the solver finds against the certificate of the mesher, and
the closure of the space conservation law.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.engine_motion_bundle OUT_DIR RUN RUN_HALF RUN_QUARTER [REPLAY_DIR BUNDLE_DIR]

with the output directories of

    target/release/foehn flow examples/cases/flow/engine_piston_bundle.toml --out output/engine/dt1 \\
        --set 'output.fields_times=[0.0125,0.01875,0.025]'
    target/release/foehn flow examples/cases/flow/engine_piston_bundle.toml --out output/engine/dt2 \\
        --set time.time_step=1.25e-4
    target/release/foehn flow examples/cases/flow/engine_piston_bundle.toml --out output/engine/dt4 \\
        --set time.time_step=6.25e-5
    target/release/foehn motion replay BUNDLE_DIR --out output/engine/replay --frames 4 --check-host

The last two arguments are optional: without them only the first picture
is drawn.
"""
import csv
import glob
import json
import os
import sys

import matplotlib
import matplotlib.colors
import matplotlib.ticker

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.patches import Rectangle

from tools.plot.colormaps import RAINBOW

R_GAS = 8.314462618 / 0.0289647
CP = 1005.0
GAMMA = CP / (CP - R_GAS)
P0 = 101_325.0
BORE = 0.086
STROKE = 0.086
H0 = STROKE * 10.0 / 9.0  # head to piston at the bottom dead centre, compression 10
V0 = BORE * BORE * H0
SPEED = 1200.0  # rev/min
START = 180.0

# the six faces of a VTK hexahedron
HEX_FACES = np.array([[0, 1, 2, 3], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]])


def history(run):
    with open(os.path.join(run, "history.csv")) as f:
        rows = [r for r in csv.reader(line for line in f if not line.startswith("#"))]
    head, body = rows[0], rows[1:]
    return {k: np.array([float(r[i]) for r in body]) for i, k in enumerate(head)}


def field(data, name, path):
    """The array `name`, or an error that lists what the file holds."""
    if name not in data:
        sys.exit(f"{path}: no field `{name}`; the file holds: {', '.join(sorted(data))}")
    return data[name]


def read(path):
    """Points, hexahedra, cell fields and point fields of a VTKHDF file."""
    import h5py

    with h5py.File(path, "r") as f:
        g = f["VTKHDF/internal"]
        pts = g["Points"][:]
        conn = g["Connectivity"][:]
        off = g["Offsets"][:]
        if not np.all(np.diff(off) == 8):
            sys.exit(f"{path}: this picture needs a mesh of hexahedra")
        cells = conn.reshape(-1, 8)
        cell = {k: g["CellData"][k][:] for k in g["CellData"]}
        point = {k: g["PointData"][k][:] for k in g["PointData"]}
    return pts, cells, cell, point


def plane(pts, cells, axis, value, keep, tol=1e-9):
    """The faces of the hexahedra that lie in the plane x[axis] = value.

    Returns the quadrilaterals in the two coordinates `keep`, the cell of
    each (the one on the side of larger x[axis]) and the nodes of each.
    """
    quads, owner, nodes = [], [], []
    centre = pts[cells].mean(axis=1)
    for f in HEX_FACES:
        n = cells[:, f]
        on = np.all(np.abs(pts[n][:, :, axis] - value) < tol, axis=1) & (centre[:, axis] > value)
        quads.append(pts[n[on]][:, :, keep])
        owner.append(np.nonzero(on)[0])
        nodes.append(n[on])
    quads, owner, nodes = np.concatenate(quads), np.concatenate(owner), np.concatenate(nodes)
    if len(quads) == 0:
        sys.exit(f"no faces of the mesh lie in the plane x[{axis}] = {value}")
    return quads, owner, nodes


def piston(out, run, half, quarter):
    fig = plt.figure(figsize=(13.4, 8.6), constrained_layout=True)
    outer = fig.add_gridspec(1, 2, width_ratios=[1.0, 0.92])
    left = outer[0].subgridspec(2, 2)
    gs = outer[1].subgridspec(2, 1)
    # the mesh at four crank angles, coloured by the density of the gas
    files = sorted(glob.glob(os.path.join(run, "fields_0*.vtkhdf")))
    if len(files) < 3:
        sys.exit(f"{run}: run the case with --set 'output.fields_times=[0.0125,0.01875,0.025]'")
    dt = history(run)["dt"][0]
    # (the fields at the end of the run are those of the bottom dead centre)
    shots = [(os.path.join(run, "fields.vtkhdf"), START)]
    shots += [(f, START + 6.0 * SPEED * dt * int(os.path.basename(f)[7:13])) for f in files[:3]]
    norm = matplotlib.colors.LogNorm(vmin=1.0, vmax=12.5)
    pc = None
    for k, (path, theta) in enumerate(shots):
        pts, cells, cell, _ = read(path)
        rho = field(cell, "density", path)
        z = np.unique(np.round(pts[:, 2], 12))
        quads, owner, _ = plane(pts, cells, 2, z[len(z) // 2], [0, 1])
        ax = fig.add_subplot(left[k // 2, k % 2])
        q = quads * 1000.0
        pc = PolyCollection(q, array=rho[owner], cmap=RAINBOW, norm=norm, edgecolors="k", linewidths=0.35)
        ax.add_collection(pc)
        xp = q[:, :, 0].max()
        ax.add_patch(Rectangle((xp, 0.0), 14.0, BORE * 1000.0, facecolor="0.55", edgecolor="k", lw=0.8))
        ax.text(xp + 7.0, BORE * 500.0, "piston", rotation=90, ha="center", va="center", color="w", fontsize=9)
        ax.plot([0, H0 * 1000 + 14], [0, 0], color="k", lw=1.6)
        ax.plot([0, H0 * 1000 + 14], [BORE * 1000] * 2, color="k", lw=1.6)
        ax.plot([0, 0], [0, BORE * 1000], color="k", lw=1.6)
        ax.set_xlim(-3, H0 * 1000 + 16)
        ax.set_ylim(-4, BORE * 1000 + 4)
        ax.set_aspect("equal")
        if k >= 2:
            ax.set_xlabel("x (mm), head at x = 0")
        if k % 2 == 0:
            ax.set_ylabel("y (mm)")
        ax.set_title(f"{theta:.0f}°: piston at {xp:.1f} mm, ρ = {rho.mean():.2f} kg/m³", fontsize=10)
    cb = fig.colorbar(pc, ax=fig.axes[:4], label="density of the gas (kg/m³)", shrink=0.6,
                      location="bottom", ticks=[1, 2, 3, 5, 8, 12])
    cb.ax.set_xticklabels(["1", "2", "3", "5", "8", "12"])
    cb.ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    # p₀ against the volume
    ax = fig.add_subplot(gs[0])
    v = np.linspace(V0 / 10, V0, 300)
    ax.plot(v / V0, P0 * (V0 / v) ** GAMMA / 1e3, color="0.6", lw=4, label="isentrope p₀V^γ = const")
    h = history(run)
    vv = np.concatenate([[V0], h["volume"]])
    pp = np.concatenate([[P0], h["p0"]])
    ax.plot(vv / V0, pp / 1e3, "-", color="#1f5fbf", lw=1.2, marker="o", ms=2.4,
            label="run, bundle `piston_box`, Δt = 0.25 ms")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks([0.1, 0.2, 0.5, 1.0], ["1/10", "1/5", "1/2", "1"])
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_yticks([100, 200, 500, 1000, 2500], ["100", "200", "500", "1000", "2500"])
    ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel("V / V₀")
    ax.set_ylabel("p₀ (kPa)")
    ax.set_title("p₀ over one revolution (1200 rev/min, compression 10)")
    ax.legend(loc="upper right", fontsize=9)
    ax.grid(True, which="both", alpha=0.3)
    # the difference to the isentrope for three time steps
    ax = fig.add_subplot(gs[1])
    for r, col in [(run, "#1f5fbf"), (half, "#2b8a3e"), (quarter, "#d9480f")]:
        h = history(r)
        theta = START + 6.0 * SPEED * h["time"]
        err = h["p0"] / (P0 * (V0 / h["volume"]) ** GAMMA) - 1.0
        k = np.argmin(np.abs(theta - 360.0))
        ax.plot(theta, 100.0 * err, color=col, lw=1.4,
                label=f"Δt = {h['dt'][0] * 1e3:.4g} ms: {100.0 * err[k]:+.4f} % at 360°")
    ax.axvline(360.0, color="0.5", lw=0.8, ls="--")
    ax.set_xlim(180.0, 540.0)
    ax.set_xticks([180, 270, 360, 450, 540])
    ax.set_xlabel("crank angle (degrees); 360° is the top dead centre")
    ax.set_ylabel("p₀ / p₀,isentrope − 1 (%)")
    ax.set_title("the difference falls by four with half the time step")
    ax.legend(fontsize=9, loc="lower right")
    ax.grid(True, alpha=0.3)
    path = os.path.join(out, "engine_bundle_piston.png")
    fig.savefig(path, dpi=110)
    print(f"wrote {path}")


# The cell layers at 270 degrees of the run with Δt = 0.25 ms before the
# wall rows of the pressure gradient took the acceleration of the piston
# (recorded 2026-12-04 at commit 7fb8554): velocity (m/s) and pressure
# difference to the layer at the head (Pa).
BEFORE_U = [-0.22522, -0.67566, -1.12610, -1.57653, -2.02697, -2.47741, -2.92785, -3.37830, -3.82877,
            -4.27119, -4.93483, -2.71941]
BEFORE_P = [0.0, 0.16187, 0.48560, 0.97121, 1.61868, 2.42802, 3.39922, 4.53230, 5.82733, 7.28596, 8.82652,
            11.59356]
CRANK = 0.043
ROD = 0.148


def height(theta):
    """Head to piston (m) at the crank angle `theta` (radians, 0 = top dead centre)."""
    s = CRANK * (1.0 - np.cos(theta)) + ROD - np.sqrt(ROD**2 - (CRANK * np.sin(theta)) ** 2)
    return H0 - (STROKE - s)


def layers(out, run):
    files = sorted(glob.glob(os.path.join(run, "fields_0*.vtkhdf")))
    if not files:
        sys.exit(f"{run}: run the case with --set 'output.fields_times=[0.0125,0.01875,0.025]'")
    path = files[0]
    dt = history(run)["dt"][0]
    theta = START + 6.0 * SPEED * dt * int(os.path.basename(path)[7:13])
    if abs(theta - 270.0) > 1e-6:
        sys.exit(f"{path}: the first field file is at {theta} degrees, not at 270")
    pts, cells, cell, _ = read(path)
    ux = field(cell, "velocity_x", path)
    p = field(cell, "pressure", path)
    rho = field(cell, "density", path).mean()
    xc = pts[cells].mean(axis=1)[:, 0]
    h_now = pts[:, 0].max()
    # dH/dt and d²H/dt² of the crank-slider
    th, e, om = np.radians(theta), 1e-4, np.radians(6.0 * SPEED)
    hd = (height(th + e) - height(th - e)) / (2 * e) * om
    hdd = (height(th + e) - 2 * height(th) + height(th - e)) / e**2 * om**2
    xl = np.unique(np.round(xc, 9))
    um = np.array([ux[np.abs(xc - x) < 1e-8].mean() for x in xl])
    pm = np.array([p[np.abs(xc - x) < 1e-8].mean() for x in xl])
    if len(xl) != len(BEFORE_U):
        sys.exit(f"{path}: {len(xl)} cell layers; the recorded values are for {len(BEFORE_U)}")
    fig = plt.figure(figsize=(14.2, 4.9), constrained_layout=True)
    gs = fig.add_gridspec(1, 3, width_ratios=[1.05, 1.0, 1.0])
    # the mid-plane, coloured by the speed towards the head
    ax = fig.add_subplot(gs[0])
    z = np.unique(np.round(pts[:, 2], 12))
    quads, owner, _ = plane(pts, cells, 2, z[len(z) // 2], [0, 1])
    q = quads * 1000.0
    pc = PolyCollection(q, array=-ux[owner], cmap=RAINBOW, edgecolors="k", linewidths=0.35)
    pc.set_clim(0.0, -hd)
    ax.add_collection(pc)
    xp = q[:, :, 0].max()
    ax.add_patch(Rectangle((xp, 0.0), 14.0, BORE * 1000.0, facecolor="0.55", edgecolor="k", lw=0.8))
    ax.text(xp + 7.0, BORE * 500.0, f"piston, {-hd:.2f} m/s", rotation=90, ha="center", va="center",
            color="w", fontsize=9)
    ax.plot([0, xp + 14], [0, 0], color="k", lw=1.6)
    ax.plot([0, xp + 14], [BORE * 1000] * 2, color="k", lw=1.6)
    ax.plot([0, 0], [0, BORE * 1000], color="k", lw=1.6)
    ax.set_xlim(-3, xp + 16)
    ax.set_ylim(-4, BORE * 1000 + 4)
    ax.set_aspect("equal")
    ax.set_xlabel("x (mm), head at x = 0")
    ax.set_ylabel("y (mm)")
    ax.set_title(f"{theta:.0f}°: gas speed towards the head", fontsize=10)
    fig.colorbar(pc, ax=ax, label="−u_x (m/s)", shrink=0.8, location="bottom")
    # the velocity of the layers
    ax = fig.add_subplot(gs[1])
    xx = np.linspace(0.0, 1.0, 50)
    ax.plot(xx, -xx * hd, color="0.6", lw=4, label="exact, u = (x/H) dH/dt")
    ax.plot(xl / h_now, -np.array(BEFORE_U), "s", mfc="none", color="#d9480f", ms=7,
            label=f"before: layer at the piston {BEFORE_U[-1] / (xl[-1] / h_now * hd):.3f} of exact")
    ax.plot(xl / h_now, -um, "o", color="#1f5fbf", ms=4.5,
            label=f"now: {um[-1] / (xl[-1] / h_now * hd):.4f} of exact")
    ax.set_xlabel("x / H (cell centres of the 12 layers)")
    ax.set_ylabel("−u_x (m/s)")
    ax.set_title("velocity of the cell layers", fontsize=10)
    ax.legend(fontsize=9, loc="upper left")
    ax.grid(True, alpha=0.3)
    # the pressure of the accelerated gas column
    ax = fig.add_subplot(gs[2])
    xf = np.linspace(xl[0], h_now, 80)
    ax.plot(xf / h_now, -rho * hdd * (xf**2 - xl[0] ** 2) / (2 * h_now), color="0.6", lw=4,
            label="exact, ∂p/∂x = −ρ (x/H) d²H/dt²")
    ax.plot(xl / h_now, BEFORE_P, "s", mfc="none", color="#d9480f", ms=7, label="before")
    ax.plot(xl / h_now, pm - pm[0], "o", color="#1f5fbf", ms=4.5, label="now")
    ax.set_xlabel("x / H")
    ax.set_ylabel("p − p at the head layer (Pa)")
    ax.set_title(f"pressure, piston acceleration {hdd:.0f} m/s²".replace("-", "−"), fontsize=10)
    ax.legend(fontsize=9, loc="upper left")
    ax.grid(True, alpha=0.3)
    path = os.path.join(out, "engine_piston_layers.png")
    fig.savefig(path, dpi=110)
    print(f"wrote {path}")


def replay(out, rdir, bundle):
    with open(os.path.join(rdir, "replay.json")) as f:
        rep = json.load(f)
    with open(os.path.join(bundle, "motion.json")) as f:
        index = json.load(f)
    rows = [r for r in rep["rows"] if r["epoch"] == 0]
    theta = np.array([r["theta"] for r in rows])
    s = np.array([r["s"][0] for r in rows])
    body = rep["bodies"][0]
    frames = [f for f in rep["frames"] if f["epoch"] == 0]
    if not frames:
        sys.exit(f"{rdir}: replay with --frames 4 for the pictures of the mesh")
    lift = [s[np.argmin(np.abs(theta - f["theta"]))] for f in frames]
    lo, hi = frames[int(np.argmin(lift))], frames[int(np.argmax(lift))]

    fig = plt.figure(figsize=(13.0, 7.2), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, height_ratios=[0.55, 1.0])
    lims = None
    for k, fr in enumerate([lo, hi]):
        path = os.path.join(rdir, fr["file"])
        pts, cells, _, point = read(path)
        w = field(point, f"weight_{body}", path)
        # the half plane z = 0, y ≥ 0 through the axis of the valve
        quads, _, nodes = plane(pts, cells, 2, 0.0, [0, 1], tol=1e-9)
        up = quads[:, :, 1].min(axis=1) > -1e-9
        q = quads[up] * 1000.0
        ax = fig.add_subplot(gs[0, k])
        pc = PolyCollection(q, array=w[nodes[up]].mean(axis=1), cmap=RAINBOW, edgecolors="k",
                            linewidths=0.3, clim=(0.0, 1.0))
        ax.add_collection(pc)
        if lims is None:
            lims = (q[:, :, 0].min(), q[:, :, 0].max(), q[:, :, 1].max())
        ax.set_xlim(lims[0] - 1, lims[1] + 1)
        ax.set_ylim(-1.5, lims[2] + 1.5)
        ax.axhline(0.0, color="0.3", lw=0.8, ls="-.")
        ax.set_aspect("equal")
        ax.set_xlabel("x (mm), along the axis of the valve")
        ax.set_ylabel("radius (mm)")
        i = int(np.argmin(np.abs(theta - fr["theta"])))
        ax.set_title(f"crank angle {fr['theta']:.0f}°, lift {s[i] * 1000:.2f} mm: weight of the nodes")
        if k == 1:
            fig.colorbar(pc, ax=ax, label=f"weight w of the body `{body}`", shrink=0.8)
    # lift and volume
    ax = fig.add_subplot(gs[1, 0])
    vol = np.array([r["domain_volume"] for r in rows])
    ax.plot(theta, s * 1000.0, color="#1f5fbf", lw=1.6, label=f"s of `{body}` (mm)")
    ax.set_xlabel("crank angle (degrees)")
    ax.set_ylabel("lift s (mm)", color="#1f5fbf")
    ax2 = ax.twinx()
    ax2.plot(theta, (vol - vol[0]) * 1e9, color="#d9480f", lw=1.4, ls="--")
    ax2.set_ylabel("V − V(first angle) (mm³)", color="#d9480f")
    ax.set_title(f"the replayed cycle: {len(rows)} angles, {rep['epochs'][0]['cells']} cells")
    ax.grid(True, alpha=0.3)
    # the solver against the certificate of the mesher
    ax = fig.add_subplot(gs[1, 1])
    cert = index["certificate"]["epochs"][0]
    ct = np.array(cert["theta"])
    floor = 1e-17

    def at(name):
        return np.array([rows[int(np.argmin(np.abs(theta - t)))][name] for t in ct])

    for name, lab, rel in [
        ("domain_volume", "domain volume (relative)", True),
        ("min_volume_ratio", "smallest volume ratio", False),
        ("max_non_orthogonality_deg", "largest non-orthogonality (degrees)", False),
        ("max_aspect_ratio", "largest aspect ratio (relative)", True),
    ]:
        want = np.array(cert[name], dtype=float)
        d = np.abs(at(name) - want)
        if rel:
            d = d / np.abs(want)
        ax.semilogy(ct, np.maximum(d, floor), lw=1.0, marker=".", ms=3, label=lab)
    ax.semilogy(theta, np.maximum([r["closure"] for r in rows], floor), color="k", lw=1.0,
                label="space conservation, worst cell")
    ax.axhline(1e-12, color="0.5", lw=0.8, ls="--")
    ax.text(ct[0] + 2, 1.6e-13, "above the dashed line a check fails (volume, conservation law)", fontsize=8, color="0.3")
    ax.set_ylim(floor, 1e-9)
    ax.set_xlabel("crank angle (degrees)")
    ax.set_ylabel("|solver − mesher|")
    ax.set_title("the solver's replay against the mesher's certificate")
    ax.legend(fontsize=8, loc="upper right", ncol=2)
    ax.grid(True, which="both", alpha=0.3)
    path = os.path.join(out, "engine_bundle_replay.png")
    fig.savefig(path, dpi=110)
    print(f"wrote {path}")


def main():
    if len(sys.argv) not in (5, 7):
        sys.exit(__doc__)
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    piston(out, *sys.argv[2:5])
    layers(out, sys.argv[2])
    if len(sys.argv) == 7:
        replay(out, *sys.argv[5:7])


if __name__ == "__main__":
    main()
