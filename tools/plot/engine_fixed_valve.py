"""The flow around a fixed open valve in a cylinder with a moving piston
against measured velocity profiles (gallery and recipe @@PR3@@).

engine_fixed_valve_speed.png: the speed in a plane through the axis at four
crank angles of the last cycle.

engine_fixed_valve_profiles.png: the mean axial velocity and its fluctuation
over the radius, 10, 20 and 30 mm below the head at 36 and 144 degrees, over
the mean speed of the piston, against the measurement.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.engine_fixed_valve OUT_DIR RUN [OTHER ...]

with the output directories of runs of
examples/cases/flow/engine_fixed_valve.toml, the finest mesh first. The
profiles are averages around the axis and over all cycles but the first.

The measurement: laser-Doppler anemometry of Morse, Whitelaw & Yianneskis (J.
Fluids Eng. 101 (1979) 208), read off figures 8 and 9 of Verzicco,
Mohd-Yusof, Orlandi & Haworth, Center for Turbulence Research, Proc. Summer
Program 1998, p. 171; the reading is good to about 0.3 mm and 0.1 of the mean
piston speed.
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import h5py
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.check.engine_valve_closure import table
from tools.plot.colormaps import RAINBOW

PISTON_SPEED = 0.4
BORE = 0.075
CYCLE = 360.0
SHOTS = [36.0, 90.0, 144.0, 270.0]
# (crank angle, mm below the head, quantity): (radius in mm, value over the
# mean piston speed), the velocity positive away from the head
MEASURED = {
    (36, 10, "mean"): [(0.8, -0.94), (3.9, -1.11), (9.9, -1.1), (13.8, -1.69), (17, -0.91), (18.9, 0.02),
        (19.5, 1.45), (19.9, 2.57), (20.6, 3.71), (21.2, 6.07), (22.6, 8.71), (23.6, 8.47), (24.9, 5.5),
        (27.8, 0.86), (28, -0.57), (32.1, -0.54), (34.3, -0.2), (35.9, -0.22)],
    (36, 10, "rms"): [(0.3, 0.33), (4.5, 0.4), (9.6, 0.49), (14.4, 0.74), (16.8, 0.95), (18.5, 1.63), (19.2,
        1.87), (19.5, 2.62), (20.8, 2.9), (22.9, 2.67), (24.3, 2.29), (25.3, 2.22), (27.2, 1.69), (29.9,
        0.84), (32.4, 0.54), (34.7, 0.5), (36.5, 0.62)],
    (36, 20, "mean"): [(0.6, -0.52), (4.7, -0.75), (10.5, -0.65), (14.8, -0.73), (17.4, 0.4), (18.4, 1.71),
        (19.5, 2.5), (23.6, 4.58), (24.4, 3.7), (27.2, 2.29), (30, 0.6), (32.6, 0.2), (34.6, -0.35), (36.4,
        -0.12)],
    (36, 20, "rms"): [(0, 0.5), (5.6, 0.66), (10.5, 0.89), (14.7, 1.28), (17.8, 1.73), (18.5, 2.23), (19.5,
        2.65), (21.7, 2.68), (25.2, 2.81), (27.3, 2.28), (29.8, 1.75), (32.6, 1.14), (35.4, 0.95), (36.9,
        0.73)],
    (36, 30, "mean"): [(0, 1.05), (4.9, 1.01), (10.1, 1.02), (14.8, 0.79), (17.3, 1.03), (22.2, 1.23),
        (26.7, 1), (29.7, 0.97), (32.2, 1.07), (34.4, 0.98)],
    (36, 30, "rms"): [(0, 0.45), (4.6, 0.27), (9.7, 0.44), (14, 0.48), (17.3, 0.36), (20.2, 0.47), (22.1,
        0.25), (25.2, 0.36), (27.6, 0.23), (29.5, 0.41), (32.3, 0.2), (34.7, 0.07)],
    (144, 10, "mean"): [(0, -3.9), (5.1, -3.58), (10.5, -3.48), (14.8, -2.54), (19.8, -0.73), (22.7, 1.07),
        (25.3, 4.29), (27.6, 6.97), (30.2, 5.6), (32, 3.54), (33.8, 0.93), (35.4, -1.46)],
    (144, 10, "rms"): [(0, 1.5), (4.2, 1.56), (9.5, 1.69), (14, 1.51), (17.1, 1.5), (19.5, 1.87), (22.8,
        2.33), (24.9, 4.42), (27, 3.28), (29.6, 2.38), (31.1, 2.21), (32.3, 2.45), (33.7, 2.53), (34.6,
        1.65), (36.4, 1.87)],
    (144, 20, "mean"): [(0, -6.5), (5.1, -6.35), (10.3, -6.29), (15.1, -6.18), (20.3, -5.08), (22.8, -3.37),
        (25.3, -0.62), (27.5, 2.13), (29.7, 5.01), (32.7, 6.42), (35.2, 7.35), (35.4, 7.01), (35.9, 6.8)],
    (144, 20, "rms"): [(0, 1.45), (4.1, 1.43), (9.4, 1.44), (14.2, 1.46), (19.5, 1.69), (22, 1.98), (24.4,
        2.34), (27.5, 2.22), (30.2, 1.79), (32.5, 2.31), (34.9, 2.2), (36.8, 1.94)],
    (144, 30, "mean"): [(0, -7), (4.7, -7.12), (9.8, -7.1), (14.9, -7.71), (17.4, -7.36), (19.4, -6.89),
        (22.1, -5.68), (24.4, -2.39), (27, 4.14), (29.9, 7.88), (32, 9.01), (34.5, 9.65), (35.5, 9.43)],
    (144, 30, "rms"): [(0, 1.2), (4, 1.17), (9.3, 1.08), (14.2, 1.14), (17.2, 1.12), (19.7, 1.51), (22.8,
        1.97), (24.6, 3.49), (27.5, 2.75), (29.3, 1.55), (32.1, 1.53), (35.4, 1.51), (36.7, 2.14)],
}

def frames(run, angle):
    """The field files of a run at `angle` of every cycle: (cycle from 1,
    path)."""
    t = {k: np.array(v) for k, v in table(os.path.join(run, "engine.csv")).items()}
    found = []
    for f in sorted(os.listdir(run)):
        if f.startswith("fields_") and f.endswith(".vtkhdf"):
            i = np.flatnonzero(t["step"] == int(f[7:13]))
            if len(i):
                a = float(t["crank_angle"][i[0]])
                if abs((a - angle + 180.0) % CYCLE - 180.0) < 1e-6:
                    found.append((int(a // CYCLE) + 1, os.path.join(run, f)))
    if not found:
        sys.exit(f"{run}: no field file at {angle} degrees (engine.fields_angles); the folder holds: "
                 + (", ".join(sorted(f for f in os.listdir(run) if f.startswith("fields_"))) or "none"))
    return found


def cells(path):
    """Points, connectivity (eight nodes per cell) and velocity."""
    with h5py.File(path) as f:
        root = f["VTKHDF"]
        g = root["internal"] if "internal" in root else root
        o = g["Offsets"][:]
        assert (np.diff(o) == 8).all(), f"{path}: not only hexahedra"
        return g["Points"][:], g["Connectivity"][:].reshape(-1, 8), g["CellData/velocity"][:]


def at_depth(path, depth):
    """The axial velocity away from the head on the plane `depth` below it,
    per column of cells: radius, cross-section, value (linear between the two
    layers beside the plane)."""
    p, c, u = cells(path)
    x = p[c].mean(1)
    inside = x[:, 2] < 0.0
    x, u = x[inside], -u[inside, 2]
    z = np.unique(np.round(-x[:, 2], 7))
    k = int(np.clip(np.searchsorted(z, depth), 1, len(z) - 1))
    w = (depth - z[k - 1]) / (z[k] - z[k - 1])
    out = []
    for layer in (k - 1, k):
        m = np.isclose(-x[:, 2], z[layer], atol=2e-7)
        order = np.lexsort((np.round(x[m, 1], 7), np.round(x[m, 0], 7)))
        out.append((x[m][order, :2], u[m][order]))
    (xy, a), (other, b) = out
    assert np.allclose(xy, other, atol=1e-6), f"{path}: the layers have different columns"
    return np.hypot(*xy.T), (1.0 - w) * a + w * b


def profile(run, angle, depth):
    """Mean and fluctuation over the radius: averages around the axis and over
    the cycles after the first."""
    used = [f for n, f in frames(run, angle) if n > 1] or [f for _, f in frames(run, angle)]
    got = [at_depth(f, 1e-3 * depth) for f in used]
    r = np.concatenate([g[0] for g in got])
    v = np.concatenate([g[1] for g in got]) / PISTON_SPEED
    # one bin per ring of cells, about a millimetre each in the core
    rings = np.unique(np.round(got[0][0], 6), return_counts=True)
    many = rings[0][rings[1] >= 0.9 * rings[1].max()]
    edge = np.concatenate([np.linspace(0.0, many[0] - 1e-5, 7),
                           0.5 * (many[1:] + many[:-1]), [1.0]])
    at = np.digitize(r, edge) - 1
    rows = []
    for k in range(len(edge) - 1):
        m = at == k
        if m.any():
            rows.append((1e3 * r[m].mean(), v[m].mean(), v[m].std()))
    return np.array(rows).T


def distance(run, angle, depth, quantity):
    """Root mean square distance of the run from the measured points and the
    largest measured value, both over the mean piston speed."""
    r, mean, rms = profile(run, angle, depth)
    m = np.array(MEASURED[(angle, depth, quantity)])
    y = np.interp(m[:, 0], r, mean if quantity == "mean" else rms)
    return float(np.sqrt(np.mean((y - m[:, 1]) ** 2))), float(np.abs(m[:, 1]).max())


def profiles(out, runs):
    fig, axes = plt.subplots(3, 4, figsize=(15.0, 9.6), constrained_layout=True, sharex=True)
    for col, (angle, q) in enumerate([(36, "mean"), (36, "rms"), (144, "mean"), (144, "rms")]):
        for row, depth in enumerate((10, 20, 30)):
            ax = axes[row, col]
            m = np.array(MEASURED[(angle, depth, q)])
            ax.plot(m[:, 0], m[:, 1], "o", color="black", mfc="none", ms=6, label="measured")
            for run, colour in zip(runs, ["#1f5fbf", "#2b8a3e", "#9c36b5"]):
                r, mean, rms = profile(run, angle, depth)
                ax.plot(r, mean if q == "mean" else rms, color=colour, lw=1.8, label=os.path.basename(run))
            ax.axhline(0.0, color="0.6", lw=0.7)
            ax.grid(alpha=0.3)
            ax.set_xlim(0, 37.5)
            ax.set_title(f"{angle}°, {depth} mm below the head: {'mean' if q == 'mean' else 'fluctuation'}", fontsize=10)
            if col in (0, 2):
                ax.set_ylabel("axial velocity / mean piston speed", fontsize=8)
            if row == 2:
                ax.set_xlabel("radius (mm)")
    axes[0, 0].legend(fontsize=9)
    save(fig, out, "engine_fixed_valve_profiles.png")


def section(path):
    """The cells on both sides of the plane y = 0 as quadrilaterals in (x, z)
    and their speed."""
    p, c, u = cells(path)
    x = p[c]
    speed = np.linalg.norm(u, axis=1)
    quads, value = [], []
    # a cell is drawn where the plane cuts it: the mean of its corners on the
    # near and the far side of the plane, which lie a cell apart
    y0, y1 = x[:, :, 1].min(1), x[:, :, 1].max(1)
    hit = (y0 <= 1e-9) & (y1 > 1e-9)
    for q, s in zip(x[hit], speed[hit]):
        low, high = q[:4], q[4:]
        ends = []
        for ring in (low, high):
            cut = []
            for i in range(4):
                a, b = ring[i], ring[(i + 1) % 4]
                if (a[1] <= 1e-9) != (b[1] <= 1e-9):
                    t = (1e-9 - a[1]) / (b[1] - a[1])
                    cut.append((a + t * (b - a))[[0, 2]])
            if len(cut) == 2:
                ends.append(sorted(cut, key=lambda v: v[0]))
        if len(ends) == 2:
            quads.append([ends[0][0], ends[0][1], ends[1][1], ends[1][0]])
            value.append(s)
    return np.array(quads) * 1e3, np.array(value)


def speeds(out, run):
    fig, axes = plt.subplots(1, 4, figsize=(15.0, 6.6), constrained_layout=True, sharey=True)
    for ax, angle in zip(axes, SHOTS):
        quads, value = section(frames(run, angle)[-1][1])
        ax.set_facecolor("0.62")
        pc = PolyCollection(quads, array=value / PISTON_SPEED, cmap=RAINBOW, edgecolors="face", linewidths=0.2)
        pc.set_clim(0.0, 12.0)
        ax.add_collection(pc)
        ax.set_xlim(-39, 39)
        ax.set_ylim(-92, 64)
        ax.set_aspect("equal")
        ax.set_title(f"{angle:.0f}°: {'the piston draws air in' if angle < 180 else 'the piston pushes it out'}", fontsize=10)
        ax.set_xlabel("x (mm)", fontsize=9)
    axes[0].set_ylabel("z (mm), head at z = 0", fontsize=9)
    bar = fig.colorbar(pc, ax=axes, shrink=0.7, pad=0.01, extend="max")
    bar.set_label("speed / mean piston speed", fontsize=9)
    save(fig, out, "engine_fixed_valve_speed.png")


def save(fig, out, name):
    path = os.path.join(out, name)
    fig.savefig(path, dpi=110)
    plt.close(fig)
    print(f"wrote {path}")


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    out, *runs = sys.argv[1:]
    os.makedirs(out, exist_ok=True)
    for run in runs:
        for (angle, depth, q) in MEASURED:
            off, top = distance(run, angle, depth, q)
            print(f"{run}: {angle:3} deg, {depth} mm, {q:4}: {off:.2f} off the measurement (largest value {top:.1f})")
    speeds(out, runs[0])
    profiles(out, runs)


if __name__ == "__main__":
    main()
