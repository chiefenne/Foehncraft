"""Injector nozzles with cavitation (step 36, stage CV4; gallery and
recipe of the CV4 pull request).

    pip install matplotlib h5py numpy
    python3 -m tools.plot.nozzle fields OUT.png RUN "TITLE" [FROM TO HEIGHT]
    python3 -m tools.plot.nozzle throttle OUT.png RUN...
    python3 -m tools.plot.nozzle spray OUT.png HANDOVER_RUN NOMINAL_RUN

`fields`: the speed of the liquid, the static pressure and the vapour
fraction at the end of a nozzle run, the half above the axis mirrored, for
x from FROM to TO and up to HEIGHT from the axis (µm; default: the hole).
`throttle`: the mass flow of the Winklhofer runs against the measured one,
and the coefficients of the hand-over file over the pressure drop.
`spray`: the spray that takes the nozzle file above the axis and the one
with the nominal hole below it, with their penetration and drop size.
"""

import json
import os
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402

from tools.plot.colormaps import RAINBOW  # noqa: E402
from tools.plot.two_fluid import study  # noqa: E402
from tools.plot.vtkhdf import internal  # noqa: E402


def quads(path, names):
    """The cells of a one-cell-deep mesh as quadrilaterals (x, distance
    from the axis) and the named cell fields."""
    with h5py.File(path, "r") as f:
        g = internal(f)
        pts, conn, offs = g["Points"][...], g["Connectivity"][...], g["Offsets"][...]
        missing = [n for n in names if n not in g["CellData"]]
        if missing:
            raise SystemExit(f"{path}: no cell field {missing[0]}; available: {', '.join(sorted(g['CellData']))}")
        vals = [np.asarray(g["CellData"][n][...], dtype=float) for n in names]
    # a plane channel is a slab between two z, a wedge turns about the x axis
    wedge = len(np.unique(np.round(pts[:, 2], 9))) > 2
    r = np.hypot(pts[:, 1], pts[:, 2]) if wedge else pts[:, 1]
    flat = np.column_stack([pts[:, 0], r])
    out = np.empty((len(offs) - 1, 4, 2))
    for c in range(len(offs) - 1):
        p = flat[conn[offs[c] : offs[c + 1]]]
        mid = p.mean(axis=0)
        # the two layers fall together: four corners, sorted about the middle
        _, first = np.unique(np.round(p, 10), axis=0, return_index=True)
        q = p[first]
        if len(q) != 4:
            raise SystemExit(f"{path}: cell {c} has {len(q)} corners in the plane, not 4")
        a = np.arctan2(q[:, 1] - mid[1], q[:, 0] - mid[0])
        out[c] = q[np.argsort(a)]
    return out, vals


def fields(out, run, title, window=None):
    """Speed, pressure and vapour fraction of a nozzle run."""
    cells, (u, v, w, p, a) = quads(
        os.path.join(run, "fields.vtkhdf"),
        ["velocity_x", "velocity_y", "velocity_z", "pressure", "vapour_fraction"],
    )
    hole = json.load(open(os.path.join(run, "nozzle.json")))["nozzles"][0]
    x0, x1, h = window or (-150.0, 1300.0, 260.0)
    cells = cells * 1e6
    keep = (cells[:, :, 0].max(axis=1) > x0) & (cells[:, :, 0].min(axis=1) < x1) & (cells[:, :, 1].min(axis=1) < h)
    cells = cells[keep]
    both = np.concatenate([cells, cells * np.array([1.0, -1.0])])
    height = 1.0 + 9.5 * 2.0 * h / (x1 - x0)
    fig, axes = plt.subplots(3, 1, figsize=(11.0, 3.0 * height), sharex=True, constrained_layout=True)
    for ax, (f, label, limits) in zip(
        axes,
        [
            (np.sqrt(u**2 + v**2 + w**2)[keep], "liquid speed (m/s)", (0.0, None)),
            (p[keep] / 1e5, "pressure (bar)", (0.0, None)),
            (a[keep], "vapour fraction", (0.0, 1.0)),
        ],
    ):
        m = PolyCollection(both, array=np.concatenate([f, f]), cmap=RAINBOW, edgecolors="face", linewidths=0.2)
        m.set_clim(limits[0], limits[1] if limits[1] is not None else float(np.nanmax(f)))
        ax.add_collection(m)
        ax.set_facecolor("#555555")
        ax.set_xlim(x0, x1)
        ax.set_ylim(-h, h)
        ax.set_aspect("equal")
        ax.set_ylabel("y (µm)")
        fig.colorbar(m, ax=ax, pad=0.01, label=label)
    axes[-1].set_xlabel("distance from the inlet of the hole (µm)")
    axes[0].set_title(
        f"{title}\nC_d {hole['discharge_coefficient']:.3f}, C_v {hole['velocity_coefficient']:.3f}, "
        f"C_a {hole['area_contraction']:.3f}, exit velocity {hole['exit_velocity']:.0f} m/s",
        fontsize=11,
    )
    fig.savefig(out, dpi=110)
    plt.close(fig)
    print(f"wrote {out}")


def throttle(out, runs):
    """Mass flow and coefficients of the throttle over the pressure drop."""
    nc = study("nozzle_compare", "studies/injector_nozzles", "compare.py")
    dp, flow = nc.throttle_points()
    rows = nc.throttle(runs)
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.5, 4.6), constrained_layout=True)
    x = [r[0] for r in rows]
    a.plot(dp, flow, "o", color="black", mfc="white", label="measured (Winklhofer et al. 2001)")
    a.plot(x, [r[1] for r in rows], "-s", color="#d62728", label="Foehncraft")
    a.set_ylabel("mass flow (g/s)")
    a.set_title("Mass flow of the throttle", fontsize=11)
    for key, name, colour in [
        ("discharge_coefficient", "C_d", "#d62728"),
        ("velocity_coefficient", "C_v", "#1f77b4"),
        ("area_contraction", "C_a", "#2ca02c"),
        ("vapour_fraction", "vapour fraction at the exit", "#9467bd"),
    ]:
        b.plot(x, [r[3][key] for r in rows], "-o", color=colour, label=name)
    b.set_ylim(0.0, 1.05)
    b.set_title("What the hand-over file holds", fontsize=11)
    for ax in (a, b):
        ax.set_xlabel("pressure drop (bar), 100 bar upstream")
        ax.grid(alpha=0.3)
    a.legend(fontsize=9)
    b.legend(fontsize=9, loc="center left")
    fig.savefig(out, dpi=110)
    plt.close(fig)
    print(f"wrote {out}")


def spray(out, handover, nominal):
    """The spray of the nozzle file against the one of the nominal hole."""
    from matplotlib.colors import LogNorm

    from tools.plot import spray_breakup as sb

    fig = plt.figure(figsize=(12.0, 7.6), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, height_ratios=[0.95, 1.0])
    ax = fig.add_subplot(gs[0, :])
    speeds, halves, dots, series = [], [], [], []
    for run, sign in ((handover, 1.0), (nominal, -1.0)):
        q, d = sb.plane(os.path.join(run, "fields.vtkhdf"))
        speeds.append(np.sqrt(sum(sb.field(d, f"velocity_{c}") ** 2 for c in "xyz")))
        halves.append(q * np.array([1.0, sign]) * 1e3)
        x, dp, n, t_end = sb.parcels(run)
        dots.append((x[:, 0] * 1e3, sign * np.abs(x[:, 1]) * 1e3, dp * 1e6))
        series.append((sb.csv(run), x, dp, n))
    pc = PolyCollection(np.concatenate(halves), array=np.concatenate(speeds), cmap=RAINBOW, edgecolors="face", linewidths=0.2)
    pc.set_clim(0.0, np.percentile(np.concatenate(speeds), 99.8))
    ax.add_collection(pc)
    fig.colorbar(pc, ax=ax, label="gas speed (m/s)", pad=0.01)
    px, py, pd = (np.concatenate(v) for v in zip(*dots))
    order = np.argsort(pd)[::-1]
    sc = ax.scatter(px[order], py[order], c=pd[order], s=0.5 + pd[order] / 10.0, cmap="Greys",
                    norm=LogNorm(vmin=1.0, vmax=200.0), edgecolors="none", alpha=0.9, zorder=3)
    fig.colorbar(sc, ax=ax, label="drop diameter (µm)", pad=0.01)
    reach = 1.15 * max(float(np.nanmax(c["holefarthest_m"])) for c, *_ in series) * 1e3
    ax.axhline(0.0, color="white", lw=0.8)
    ax.set_xlim(0.0, reach)
    ax.set_ylim(-10.0, 10.0)
    ax.set_aspect("equal")
    ax.set_xlabel("distance from the nozzle (mm)")
    ax.set_ylabel("y (mm)")
    ax.set_title(f"t = {t_end * 1e3:.2f} ms; above: hole of the nozzle run, below: nominal hole", fontsize=11)
    a, b = fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])
    edges = np.arange(0.0, reach + 2.0, 2.0) * 1e-3
    for (c, x, dp, n), name, colour, style in zip(
        series, ("nozzle file", "nominal hole"), ("#d62728", "#1f77b4"), ("-", "--")
    ):
        a.plot(c["time"] * 1e3, c["holepenetration_m"] * 1e3, style, color=colour, label=name)
        b.plot(0.5e3 * (edges[1:] + edges[:-1]), sb.smd_along(x[:, 0], dp, n, edges), style, color=colour, label=name)
    a.set_xlabel("time after the start of injection (ms)")
    a.set_ylabel("liquid penetration, 97 % (mm)")
    b.set_xlabel("distance from the nozzle (mm)")
    b.set_ylabel("Sauter mean diameter (µm)")
    for v in (a, b):
        v.set_ylim(bottom=0.0)
        v.grid(alpha=0.3)
        v.legend(fontsize=9)
    fig.savefig(out, dpi=100)
    plt.close(fig)
    print(f"wrote {out}")


def main():
    a = sys.argv[1:]
    if len(a) in (4, 7) and a[0] == "fields":
        fields(a[1], a[2], a[3], tuple(float(v) for v in a[4:]) or None)
    elif len(a) >= 3 and a[0] == "throttle":
        throttle(a[1], a[2:])
    elif len(a) == 4 and a[0] == "spray":
        spray(a[1], a[2], a[3])
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
