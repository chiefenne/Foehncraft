"""Fog that nucleates where warm humid gas mixes with cold air (fog track
C4; gallery and recipe `fog-mixing`).

fog_humid_plume.png: the warm humid jet into cold air on its axisymmetric
wedge, mirrored about the axis: temperature, saturation ratio of the
vapour, fog liquid (H2O(L) mass fraction) and mean fog droplet diameter
d10 from the QMOM moments, and over time the vapour that turns into fog
and the number of fog droplets (fog.csv).
fog_quench_duct.png: the same for the exhaust duct with cold air let in
through a slot in the lower wall.

    pip install matplotlib h5py numpy
    target/release/foehn flow examples/cases/flow/fog_humid_plume.toml --out output/fog_humid_plume
    target/release/foehn flow examples/cases/flow/fog_quench_duct.toml --out output/fog_quench_duct
    python3 -m tools.plot.fog_fields OUT_DIR output/fog_humid_plume output/fog_quench_duct
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import h5py
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

from tools.plot.colormaps import RAINBOW

#: scales of the transported moments: phi_k = mu_k / rho * 1e-12 * 1e6**k
NUMBER_SCALE, RADIUS_SCALE = 1e-12, 1e6


def cells(run):
    """Cell centroids and the cell data of a run (2D or wedge). A run on
    several threads writes one block per part, each with its own points and
    offsets and with copies of its neighbours' cells, which are left out."""
    with h5py.File(os.path.join(run, "fields.vtkhdf"), "r") as f:
        g = f["VTKHDF/internal"]
        pts, conn, off = g["Points"][:], g["Connectivity"][:], g["Offsets"][:]
        data = {k: g["CellData"][k][:] for k in g["CellData"]}
        blocks = zip(g["NumberOfPoints"][:], g["NumberOfConnectivityIds"][:], g["NumberOfCells"][:])
        cen, p0, c0, o0 = [], 0, 0, 0
        for points, ids, count in blocks:
            p, c, o = pts[p0 : p0 + points], conn[c0 : c0 + ids], off[o0 : o0 + count + 1]
            cen += [p[c[a:b]].mean(axis=0) for a, b in zip(o[:-1], o[1:])]
            p0, c0, o0 = p0 + points, c0 + ids, o0 + count + 1
    cen = np.array(cen).reshape(-1, 3)
    if "vtkGhostType" in data:
        own = data["vtkGhostType"] == 0
        cen, data = cen[own], {k: v[own] for k, v in data.items()}
    return cen, data


def field(d, name):
    if name in d:
        return d[name]
    raise SystemExit(f"fields.vtkhdf has no cell field `{name}`; it has {', '.join(sorted(d))}")


def history(run):
    path = os.path.join(run, "fog.csv")
    rows = [l for l in open(path) if not l.startswith("#")]
    head = rows[0].strip().split(",")
    vals = np.array([[float(v) for v in l.split(",")] for l in rows[1:]])
    return {h: vals[:, i] for i, h in enumerate(head)}


def col(h, c):
    if c not in h:
        raise SystemExit(f"fog.csv has no column `{c}`; it has {', '.join(h)}")
    return h[c]


def fog_fields(d):
    """Temperature (°C), saturation ratio, fog liquid (g/kg), d10 (nm)."""
    t = field(d, "temperature") - 273.15
    s = field(d, "saturation_ratio")
    yl = field(d, "Y_H2O_L") * 1000.0
    m0, m1 = field(d, "fog_m0"), field(d, "fog_m1")
    # d10 = 2 mu_1/mu_0: the scales give micrometres; in nm; only where
    # there is fog (at least 0.01 g/kg and a positive pair of moments; the
    # transported moments of a thin fog edge need not be a realisable set)
    ok = (yl > 0.01) & (m0 > 0.0) & (m1 > 0.0)
    d10 = np.where(ok, 2.0 * m1 / np.where(ok, m0, 1.0) * 1000.0, np.nan)
    return [
        (t, RAINBOW, "temperature (°C)", None),
        (s, "viridis", "saturation ratio of the vapour (-)", (0.0, None)),
        (yl, "magma", "fog liquid H2O(L) (g per kg gas)", (0.0, None)),
        (d10, "plasma", "mean fog droplet diameter d10 (nm)", "log"),
    ]


def panel(fig, ax, tri, v, cmap, label, lim):
    """One field; `lim` "log": a log scale over the 1st to 99th percentile
    of the fog cells, white where there is no fog (NaN)."""
    if lim == "log":
        fin = v[np.isfinite(v)]
        lo, hi = (np.percentile(fin, [1, 99]) if fin.size else (1.0, 10.0))
        cm = plt.get_cmap(cmap).copy()
        cm.set_bad("white")
        # a triangle with a corner without fog is left white
        tri.set_mask(np.isnan(v[tri.triangles]).any(axis=1) | (tri.mask if tri.mask is not None else False))
        tc = ax.tripcolor(tri, np.where(np.isfinite(v), np.clip(v, lo, hi), lo), shading="gouraud",
                          cmap=cm, norm=matplotlib.colors.LogNorm(vmin=lo, vmax=hi))
        fig.colorbar(tc, ax=ax, label=label, shrink=0.95, pad=0.01)
        ax.set_aspect("equal")
        return
    lo, hi = (lim or (None, None))
    tc = ax.tripcolor(tri, v, shading="gouraud", cmap=cmap, vmin=lo, vmax=hi)
    fig.colorbar(tc, ax=ax, label=label, shrink=0.95, pad=0.01)
    ax.set_aspect("equal")


def history_panel(fig, ax, run):
    h = history(run)
    t = col(h, "time")
    ax.plot(t, col(h, "condensed_kg_s") * 1e6, color="tab:blue", lw=1.8)
    ax.set_xlabel("time (s)")
    ax.set_ylabel("vapour turned into fog (mg/s)", color="tab:blue")
    ax.grid(alpha=0.3)
    a2 = ax.twinx()
    a2.semilogy(t, np.maximum(col(h, "number"), 1.0), color="tab:orange", lw=1.5)
    a2.set_ylabel("fog droplets in the domain (-)", color="tab:orange")


def plume(out, run):
    cen, d = cells(run)
    x = cen[:, 0]
    r = np.hypot(cen[:, 1], cen[:, 2])
    X = np.concatenate([x, x]) * 1000.0
    R = np.concatenate([r, -r]) * 1000.0
    tri = mtri.Triangulation(X, R)
    xy = np.c_[X, R][tri.triangles]
    tri.set_mask(np.ptp(xy, axis=1).max(axis=1) > 25.0)
    fig = plt.figure(figsize=(12.0, 13.0), constrained_layout=True)
    gs = fig.add_gridspec(5, 1, height_ratios=[1, 1, 1, 1, 0.9])
    for i, (v, cmap, label, lim) in enumerate(fog_fields(d)):
        ax = fig.add_subplot(gs[i])
        t = mtri.Triangulation(tri.x, tri.y, tri.triangles, mask=tri.mask)
        panel(fig, ax, t, np.concatenate([v, v]), cmap, label, lim)
        ax.set_xlim(0.0, X.max())
        ax.set_ylim(-50.0, 50.0)
        ax.set_ylabel("r (mm)")
        ax.plot([0, 0], [-10, 10], color="tab:red", lw=5, solid_capstyle="butt")
        if i == 0:
            ax.set_title("Humid air at 90 °C into cold air at −5 °C: fog where the two mix", fontsize=11)
        if i == 3:
            ax.set_xlabel("x (mm)")
    history_panel(fig, fig.add_subplot(gs[4]), run)
    fig.savefig(os.path.join(out, "fog_humid_plume.png"), dpi=100)
    plt.close(fig)


def duct(out, run):
    cen, d = cells(run)
    tri = mtri.Triangulation(cen[:, 0], cen[:, 1])
    fig = plt.figure(figsize=(12.0, 11.0), constrained_layout=True)
    gs = fig.add_gridspec(5, 1, height_ratios=[1, 1, 1, 1, 1.1])
    for i, (v, cmap, label, lim) in enumerate(fog_fields(d)):
        ax = fig.add_subplot(gs[i])
        t = mtri.Triangulation(tri.x, tri.y, tri.triangles)
        panel(fig, ax, t, v, cmap, label, lim)
        ax.set_xlim(0.0, 1.0)
        ax.set_ylim(0.0, 0.2)
        ax.set_ylabel("y (m)")
        ax.plot([0.0, 0.05], [0.0, 0.0], color="tab:cyan", lw=5, solid_capstyle="butt")
        if i == 0:
            ax.set_title("Exhaust at 90 °C diluted with outside air at −5 °C: fog behind the cold-air slot", fontsize=11)
        if i == 3:
            ax.set_xlabel("x (m)")
    history_panel(fig, fig.add_subplot(gs[4]), run)
    fig.savefig(os.path.join(out, "fog_quench_duct.png"), dpi=100)
    plt.close(fig)


def main():
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    plume(out, sys.argv[2])
    if len(sys.argv) > 3:
        duct(out, sys.argv[3])


if __name__ == "__main__":
    main()
