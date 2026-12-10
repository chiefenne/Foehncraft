"""The cellular lean hydrogen-air flame of stage H1 (gallery and recipe of
the laminar hydrogen flames): phi = 0.4 in two dimensions, chemistry in
every cell (konnov-h2), mixture-averaged diffusion with the thermal
diffusion of H and H2.

hydrogen_cellular_flame.png: a field of the run (the last one, or the
written field of FIELD_STEP): the temperature and the heat release rate.
The bulges that reach into the fresh gas burn hot and fast; the troughs
between them burn weakly or not at all.
hydrogen_cellular_growth.png: the flame front (the 900 K line) of every
written field, drawn at its time and to scale, and below it over the same
time axis the burning speed of the whole front over the speed of the
planar flame of the same cells and time step, and the length of the front
over the width of the channel. With periodic sides the front and its
length go on across the pair.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.hydrogen_cellular OUT_DIR CELLULAR_RUN [PLANAR_SPEED [FIELD_STEP]]

with the output directory of

    target/release/foehn flow examples/cases/flow/flame_hydrogen_cellular_konnov.toml --out output/h2cells

and the burning speed of the planar flame at phi = 0.4 with the same cells
and time step (`flame_hydrogen_air_phi04_konnov`, default 0.2044 m/s).
"""
import glob
import os
import re
import sys
from itertools import pairwise

import matplotlib

matplotlib.use("Agg")
import h5py
import matplotlib.pyplot as plt
import numpy as np

from tools.plot.colormaps import RAINBOW, SECOND

# the fresh mixture: Y_H2, Y_O2 (N2 the rest), temperature (K), pressure (Pa)
FRESH = (0.011603, 0.23022, 298.0, 101325.0)
W = {"H2": 2.01588e-3, "O2": 31.9988e-3, "N2": 28.0134e-3}
FRONT = 900.0  # K: the line drawn as the flame front
STEP = 2.0e-5  # s: the time step of the case, for field files without a time


def grid(path):
    """Cell data of a structured 2D field file as (ny, nx) arrays, with the
    cell centres in mm."""
    with h5py.File(path, "r") as f:
        v = f["VTKHDF"]
        g = v["internal"] if "internal" in v else v
        pts = g["Points"][:]
        conn = g["Connectivity"][:]
        off = g["Offsets"][:]
        data = {k: g["CellData"][k][:] for k in g["CellData"] if g["CellData"][k].ndim == 1}
    c = np.array([pts[conn[a:b], :2].mean(axis=0) for a, b in pairwise(off)])
    x, y = c[:, 0], c[:, 1]
    nx = len(np.unique(np.round(x, 9)))
    ny = len(x) // nx
    o = np.lexsort((x, y))
    shape = (ny, nx)
    out = {k: v[o].reshape(shape) for k, v in data.items()}
    return 1e3 * x[o].reshape(shape), 1e3 * y[o].reshape(shape), out


def snapshots(run):
    """The written fields in step order: (step, path)."""
    found = []
    for p in glob.glob(os.path.join(run, "fields_*.vtkhdf")):
        m = re.search(r"fields_(\d+)\.vtkhdf$", p)
        if m:
            found.append((int(m.group(1)), p))
    return sorted(found)


def time_of(path):
    """The simulated time of a field file (s): the `time` attribute of the
    file, else the VTKHDF time value, else the step in its name times the
    time step of the case."""
    with h5py.File(path, "r") as f:
        if "time" in f.attrs:
            return float(f.attrs["time"])
        v = f["VTKHDF"]
        for g in (v, v.get("internal")):
            if g is not None and "FieldData" in g:
                for key in ("TimeValue", "time", "Time"):
                    if key in g["FieldData"]:
                        return float(np.ravel(g["FieldData"][key][:])[0])
    m = re.search(r"fields_(\d+)\.vtkhdf$", path)
    return int(m.group(1)) * STEP if m else float("nan")


def periodic(run):
    """Whether the sides of the run are a periodic pair (its resolved case
    file says so): the front then also crosses the pair."""
    try:
        with open(os.path.join(run, "case.resolved.toml")) as f:
            return 'type = "periodic"' in f.read()
    except OSError:
        return False


def wrapped(x, y, t):
    """The fields with the first row of cells once more beyond the last one:
    the neighbours across a periodic pair in y."""
    width = y[-1, 0] + y[0, 0]
    return np.vstack([x, x[:1]]), np.vstack([y, y[:1] + width]), np.vstack([t, t[:1]])


def front_length(x, y, t):
    """Length (mm) of the FRONT isotherm."""
    fig = plt.figure()
    cs = plt.contour(x, y, t, levels=[FRONT])
    total = 0.0
    for seg in cs.allsegs[0]:
        if len(seg) > 1:
            total += float(np.sum(np.hypot(*np.diff(seg, axis=0).T)))
    plt.close(fig)
    return total


def speed(run, width, depth, y_burnt):
    """Time and consumption speed S_c = -m_F/(rho_u (Y_F,u - Y_F,b) A) of
    every step."""
    y_f, y_o, t_u, p = FRESH
    with open(os.path.join(run, "chemistry.csv")) as f:
        rows = [l for l in f if not l.startswith("#")]
    head = rows[0].strip().split(",")
    i = head.index("time")
    kept = []
    for line in rows[1:]:
        r = [float(s) for s in line.split(",")]
        # a run continued from a restart file repeats the steps after it:
        # its rows replace those of the first run
        while kept and kept[-1][i] >= r[i]:
            kept.pop()
        kept.append(r)
    v = np.array(kept)
    t = v[:, i]
    m = -v[:, head.index("production_H2")]
    w = 1.0 / (y_f / W["H2"] + y_o / W["O2"] + (1 - y_f - y_o) / W["N2"])
    rho = p * w / (8.314462618 * t_u)
    return t, m / (rho * (y_f - y_burnt) * width * depth)


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    out, run = sys.argv[1], sys.argv[2]
    planar = float(sys.argv[3]) if len(sys.argv) > 3 else 0.2044
    os.makedirs(out, exist_ok=True)
    snaps = snapshots(run)
    last = os.path.join(run, "fields.vtkhdf")
    if not os.path.isfile(last) and snaps:
        last = snaps[-1][1]  # a run that is still going: its last written field
    y_burnt = max(float(np.mean(grid(last)[2]["Y_H2"][:, -1])), 0.0)
    if len(sys.argv) > 4:
        written = dict(snaps)
        if int(sys.argv[4]) not in written:
            sys.exit(f"no field of step {sys.argv[4]}; written: " + ", ".join(str(n) for n, _ in snaps))
        last = written[int(sys.argv[4])]
    x, y, d = grid(last)
    if "temperature" not in d:
        sys.exit("no temperature in the fields; available: " + ", ".join(sorted(d)))
    width = float(y.max() + y.min())  # mm: the cell centres are symmetric
    dx = float(x[0, 1] - x[0, 0])
    depth = 7.5e-5
    with h5py.File(last, "r") as f:
        g = f["VTKHDF"]
        g = g["internal"] if "internal" in g else g
        pz = g["Points"][:, 2]
        depth = float(pz.max() - pz.min())

    # where the front is: show the reacting part of the channel
    t = d["temperature"]
    xs = x[0]
    hot = np.where((t > 400.0).any(axis=0) & (t < 1250.0).any(axis=0))[0]
    lo = max(xs[hot.min()] - 2.0, xs[0] - dx / 2) if hot.size else xs[0]
    hi = min(xs[hot.max()] + 2.0, xs[-1] + dx / 2) if hot.size else xs[-1]
    ext = [x.min() - dx / 2, x.max() + dx / 2, y.min() - dx / 2, y.max() + dx / 2]

    ts, sc = speed(run, width * 1e-3, depth, y_burnt)
    t_show = time_of(last)
    if not np.isfinite(t_show):
        t_show = float(ts[-1]) if len(ts) else 0.0

    # 1. the hero: temperature and heat release rate
    span = hi - lo
    fig, axes = plt.subplots(1, 2, figsize=(1.4 + 2 * 5.4 * span / (ext[3] - ext[2]), 7.2), constrained_layout=True)
    panels = [
        ("temperature", "temperature (K)", RAINBOW, 1.0),
        ("heat_release_rate", "heat release rate (GW/m³)", SECOND, 1e-9),
    ]
    for ax, (key, label, cmap, scale) in zip(axes, panels, strict=True):
        if key not in d:
            sys.exit(f"no {key} in the fields; available: " + ", ".join(sorted(d)))
        im = ax.imshow(d[key] * scale, origin="lower", extent=ext, cmap=cmap, aspect="equal", interpolation="bilinear")
        ax.set_xlim(lo, hi)
        ax.set_ylabel("y (mm)")
        fig.colorbar(im, ax=ax, label=label, orientation="horizontal", shrink=0.9, pad=0.02)
        ax.set_xlabel("x (mm), fresh gas from the left")
    fig.suptitle("Cellular lean hydrogen-air flame, φ = 0.4, 298 K, 1 atm,\nt = %.0f ms: chemistry in every cell" % (1e3 * t_show))
    fig.savefig(os.path.join(out, "hydrogen_cellular_flame.png"), dpi=150)
    plt.close(fig)

    # 2. the growth: the fronts at their times, speed and length
    cmap = plt.get_cmap(RAINBOW)
    dt = ts[0] if len(ts) else 0.0
    t_end = snaps[-1][0] * dt if snaps else 1.0
    # at most about eleven fronts, the last one among them, so that large
    # cells do not overlap their neighbours
    stride = max(1, -(-len(snaps) // 11))
    drawn = {step for step, _ in snaps[::-1][::stride]}
    every = (snaps[1][0] - snaps[0][0]) * dt * stride if len(snaps) > 1 else t_end
    t_lo, t_hi = -0.6e3 * every, 1e3 * t_end + 1.1e3 * every
    # the upper panel as high as leaves about 3.2 mm of its scale between
    # two fronts (many fronts: a lower panel, a smaller scale)
    top = min(2.6, max(1.4, width * 10.6 * 1e3 * every / (t_hi - t_lo) / 3.2))
    fig, (a1, a2) = plt.subplots(
        2, 1, figsize=(11.5, top + 4.0), sharex=True, constrained_layout=True, gridspec_kw={"height_ratios": [top, 3.0]}
    )
    a2.plot(1e3 * ts, sc / planar, color=cmap(0.85), lw=1.6, label="burning speed / planar flame")
    a2.axhline(1.0, color="0.6", lw=0.8)
    a2.set_xlim(t_lo, t_hi)
    a2.set_xlabel("time (ms)")
    a2.set_ylabel("ratio (-)")
    a1.set_ylim(0.0, width)
    a1.set_ylabel("y (mm)")
    # each front is drawn at its time with its shape to scale: the layout
    # gives the size of the panel, and with it the milliseconds of the time
    # axis that are as long as a millimetre of y
    fig.canvas.draw()
    box = a1.get_window_extent()
    ms_per_mm = (t_hi - t_lo) / box.width * box.height / width
    around = periodic(run)
    lengths = []
    for step, path in snaps:
        xx, yy, dd = grid(path)
        tt = dd["temperature"]
        if around:
            xx, yy, tt = wrapped(xx, yy, tt)
        lengths.append((step * dt, front_length(xx, yy, tt) / width))
        if step not in drawn:
            continue
        probe = plt.figure()
        lines = plt.contour(xx, yy, tt, levels=[FRONT]).allsegs[0]
        plt.close(probe)
        if not lines:
            continue
        mean = float(np.mean(np.concatenate([seg[:, 0] for seg in lines])))
        for seg in lines:
            a1.plot(1e3 * step * dt + (seg[:, 0] - mean) * ms_per_mm, seg[:, 1], color=cmap(step * dt / t_end), lw=1.3)
    a1.plot([t_lo + 0.35 * ms_per_mm, t_lo + 1.35 * ms_per_mm], [0.06 * width] * 2, color="0.2", lw=2.0)
    a1.text(t_lo + 0.85 * ms_per_mm, 0.10 * width, "1 mm", ha="center", va="bottom", fontsize=8)
    a1.set_title(
        f"the flame front ({FRONT:.0f} K) every {1e3 * every:.0f} ms, drawn at its time and to scale; fresh gas on the left of each front"
    )
    if lengths:
        lt = np.array(lengths)
        a2.plot(1e3 * lt[:, 0], lt[:, 1], "o-", color=cmap(0.15), ms=4, lw=1.3, label="front length / channel width")
    late = sc[ts > 1e-3] / planar if np.any(ts > 1e-3) else sc / planar
    a2.set_ylim(0.0, max(3.0, 1.25 * float(np.max(late)), 1.25 * max((l for _, l in lengths), default=1.0)))
    a2.set_title(f"planar flame of the same cells and step: {planar:.3f} m/s", fontsize=10)
    a2.legend(loc="upper right")
    fig.savefig(os.path.join(out, "hydrogen_cellular_growth.png"), dpi=150)
    plt.close(fig)
    n = max(1, len(ts) // 2)
    print(
        f"burning speed {np.mean(sc[n:]):.4f} m/s over the second half ({np.mean(sc[n:]) / planar:.2f} of the planar), "
        f"front length {lengths[-1][1] if lengths else float('nan'):.2f} of the width, burnt-side H2 {y_burnt:.2e}"
    )


if __name__ == "__main__":
    main()
