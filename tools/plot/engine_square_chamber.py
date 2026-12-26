"""The tumbling vortex of a square compression machine against the vortex
centres measured there (gallery and recipe @@PR3@@).

engine_square_chamber_tumble.png: the speed in the middle plane with the
streamlines while the piston draws the gas in through the flat channel and
while it compresses it; the vortex centre of the run (cross) and the measured
one (circle).

engine_square_chamber_path.png: the path of the vortex centre against the
measured one on every mesh, the tumble ratio and the kinetic energy over the
crank angle.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.engine_square_chamber OUT_DIR RUN [COARSE ...]

with the output directories of runs of
examples/cases/flow/engine_square_chamber.toml, the finest mesh first.

The fields are averaged over the cycles of a run but the first, as the
measured ones are over many cycles. The centre is the point about which the
gas turns (the velocity is zero), which is how the measured ones were read off
the published velocity fields (Borée, Maurel & Bazile, Phys. Fluids 14 (2002)
2543, case UFR 4-13 of the ERCOFTAC knowledge base), good to about 3 mm. The
distance is also given for the extremum of Γ1, the mean sine of the angle
between the velocity and the ray from the point, over a disc of 20 mm
(Graftieaux, Michard & Grosjean, Meas. Sci. Technol. 12 (2001) 1422), which
the crossing jet does not shift.
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.check.engine_valve_closure import table
from tools.plot.colormaps import RAINBOW
from tools.plot.hexahedra import hexahedra

SIDE = 0.1
CYCLE = 720.0
DISC = 0.02
# distance of the piston from the head, vortex centre (from the head, from
# the lower wall), all in mm
INTAKE = {30: (9, 22), 40: (20, 39), 60: (29, 55), 80: (39, 65), 100: (50, 37)}
COMPRESSION = {80: (39, 55), 60: (28, 45), 40: (18, 41), 30: (12, 43), 25: (12, 47)}


def columns(path):
    return {k: np.array(v) for k, v in table(path).items()}


def plane(path):
    """Centres (x, y) and velocity (u, v) of the cells of the chamber in the
    middle plane, the mean of the two slices beside it."""
    p, c, u = hexahedra(path)
    x = p[c].mean(1)
    x[:, :2] = np.round(x[:, :2], 7)
    z = np.unique(np.round(x[:, 2], 6))
    off = np.abs(z - 0.5 * SIDE)
    both = []
    for a in z[off < off.min() + 1e-6]:
        m = np.isclose(x[:, 2], a, atol=1e-6) & (x[:, 0] > 0.0)
        order = np.lexsort((x[m, 1], x[m, 0]))
        both.append((x[m][order, :2], u[m][order, :2]))
    xs, ys = np.unique(both[0][0][:, 0]), np.unique(both[0][0][:, 1])
    v = np.mean([b[1] for b in both], axis=0)
    return xs, ys, v.reshape(len(xs), len(ys), 2)


def widths(centres, length):
    """The widths of a row of cells from its centres."""
    w, edge = [], 0.0
    for c in centres:
        w.append(2.0 * (c - edge))
        edge += w[-1]
    assert abs(edge - length) < 0.05 * length, f"the cells end at {edge}, not at {length}"
    return np.array(w)


def vortex(xs, ys, v, length):
    """The centre of the vortex and the value of Γ1 there."""
    area = np.outer(widths(xs, length), widths(ys, SIDE)).ravel()
    x, y = (a.ravel() for a in np.meshgrid(xs, ys, indexing="ij"))
    u = v.reshape(-1, 2)
    n = u / np.maximum(np.linalg.norm(u, axis=1), 1e-12)[:, None]

    def gamma(a, b):
        dx, dy = x - a[:, None], y - b[:, None]
        r = np.hypot(dx, dy)
        w = area * (r < DISC) * (r > 1e-5)
        return (w * (dx * n[:, 1] - dy * n[:, 0]) / np.maximum(r, 1e-5)).sum(1) / np.maximum(w.sum(1), 1e-30)

    at, half = np.array([0.5 * length, 0.5 * SIDE]), np.array([0.5 * length, 0.5 * SIDE]) - 0.004
    for _ in range(3):
        a, b = (g.ravel() for g in np.meshgrid(at[0] + half[0] * np.linspace(-1, 1, 25),
                                               at[1] + half[1] * np.linspace(-1, 1, 25)))
        g = gamma(a, b)
        k = int(np.argmax(np.abs(g)))
        at, half = np.array([a[k], b[k]]), half / 10.0
    return at, float(g[k])


def turning_point(xs, ys, v, near):
    """The point about which the gas turns: where the velocity (linear
    between the cells) is lowest within 30 mm of the vortex."""
    gx, gy = np.linspace(xs[0], xs[-1], 300), np.linspace(ys[0], ys[-1], 300)
    speed = 0.0
    for d in range(2):
        along = np.array([np.interp(gx, xs, v[:, j, d]) for j in range(len(ys))])
        speed = speed + np.array([np.interp(gy, ys, along[:, i]) for i in range(300)]) ** 2
    far = np.hypot(gx[:, None] - near[0], gy[None, :] - near[1]) > 0.03
    i, j = np.unravel_index(np.argmin(np.where(far, np.inf, speed)), speed.shape)
    return np.array([gx[i], gy[j]])


def cycles_of(run):
    """The rows of `engine.csv` of every complete intake and compression, the
    angles counted from the top. The first one starts from gas at rest and is
    left out when there are more."""
    t = columns(os.path.join(run, "engine.csv"))
    parts = []
    for n in range(int((t["crank_angle"][-1] - 359.0) // CYCLE) + 1):
        inside = (t["crank_angle"] >= n * CYCLE) & (t["crank_angle"] <= n * CYCLE + 360.0 + 1e-6)
        part = {k: v[inside] for k, v in t.items()}
        part["crank_angle"] = part["crank_angle"] - n * CYCLE
        parts.append(part)
    if not parts:
        sys.exit(f"{run}: the run ends at {t['crank_angle'][-1]:.0f} degrees, before its first compression")
    return parts[1:] or parts


def shots(run):
    """The field files of a run at the measured positions of the piston, one
    per cycle."""
    parts = cycles_of(run)
    files = {int(f[7:13]): f for f in os.listdir(run) if f.startswith("fields_")}
    found = []
    for sign, stroke in ((1, INTAKE), (-1, COMPRESSION)):
        for mm, centre in stroke.items():
            paths = []
            for t in parts:
                x = t["volume"] / SIDE**2 * 1e3
                side = t["crank_angle"] <= 180.0 if sign > 0 else t["crank_angle"] > 180.0
                # (the volume of the open cylinder is that behind the seal)
                k = int(np.argmin(np.where(side, np.abs(x - mm), 1e9)))
                near = min(files, key=lambda s: abs(s - int(t["step"][k])), default=None)
                if near is None or abs(near - int(t["step"][k])) > 4:
                    sys.exit(f"{run}: no field file with the piston at {mm} mm (engine.fields_angles); "
                             f"the folder holds: {', '.join(sorted(files.values())) or 'none'}")
                j = int(np.argmin(np.abs(t["step"] - near)))
                paths.append(os.path.join(run, files[near]))
            found.append((sign, mm, centre, float(t["crank_angle"][j]), float(x[j]) * 1e-3, paths))
    return found


def averaged(paths):
    """The middle plane averaged over the cycles, as the measurement is."""
    planes = [plane(f) for f in paths]
    return planes[0][0], planes[0][1], np.mean([v for _, _, v in planes], axis=0)


def path_of(run):
    """Per measured position: sign of the piston speed, position, measured
    centre, angle, turning point in the field averaged over the cycles (mm),
    its distance (mm), Γ1, distance of the extremum of Γ1 (mm), spread of
    the turning points of the single cycles (mm)."""
    rows = []
    for sign, mm, centre, angle, length, paths in shots(run):
        xs, ys, v = averaged(paths)
        peak, g = vortex(xs, ys, v, length)
        at = turning_point(xs, ys, v, peak) * 1e3
        single = []
        for f in paths:
            one = plane(f)
            single.append(turning_point(*one, vortex(*one, length)[0]) * 1e3)
        single = np.array(single)
        spread = float(np.sqrt(((single - single.mean(0)) ** 2).sum(1).mean()))
        rows.append((sign, mm, centre, angle, at, float(np.hypot(*(at - centre))), g,
                     float(np.hypot(*(peak * 1e3 - centre))), spread))
    return rows


def fields(out, run):
    keep = [(1, 40), (1, 60), (1, 80), (1, 100), (-1, 80), (-1, 60), (-1, 40), (-1, 25)]
    frames = {(s[0], s[1]): s for s in shots(run)}
    fig, axes = plt.subplots(2, 4, figsize=(15.0, 7.6), constrained_layout=True)
    top = 5.0
    for ax, key in zip(axes.flat, keep):
        sign, _, centre, angle, length, paths = frames[key]
        xs, ys, v = averaged(paths)
        speed = np.linalg.norm(v, axis=2)
        edge = lambda w: np.concatenate([[0.0], np.cumsum(w)]) * 1e3
        pc = ax.pcolormesh(edge(widths(xs, length)), edge(widths(ys, SIDE)), speed.T, cmap=RAINBOW, vmin=0.0, vmax=top)
        gx, gy = np.linspace(xs[0], xs[-1], 60), np.linspace(ys[0], ys[-1], 60)
        grid = []
        for d in range(2):
            along = np.array([np.interp(gx, xs, v[:, j, d]) for j in range(len(ys))])
            grid.append(np.array([np.interp(gy, ys, along[:, i]) for i in range(60)]).T)
        ax.streamplot(gx * 1e3, gy * 1e3, *grid, color="white", linewidth=0.6, density=0.9, arrowsize=0.7)
        at = turning_point(xs, ys, v, vortex(xs, ys, v, length)[0])
        ax.plot(*(at * 1e3), "x", color="black", ms=11, mew=2.5, label="this run")
        ax.plot(*centre, "o", color="black", mfc="none", ms=12, mew=2.0, label="measured")
        ax.axvspan(length * 1e3, 104, color="0.62")
        ax.set_xlim(0, 104)
        ax.set_ylim(0, 100)
        ax.set_aspect("equal")
        ax.set_title(f"{angle:.0f}°: {'intake' if sign > 0 and angle < 179 else 'piston at the bottom' if sign > 0 else 'compression'}, "
                     f"piston at {length * 1e3:.0f} mm", fontsize=10)
        ax.tick_params(labelsize=8)
    axes[0, 0].legend(fontsize=9, loc="upper right")
    for ax in axes[1]:
        ax.set_xlabel("distance from the head (mm)", fontsize=9)
    for ax in axes[:, 0]:
        ax.set_ylabel("height (mm)", fontsize=9)
    bar = fig.colorbar(pc, ax=axes, shrink=0.8, pad=0.01, extend="max")
    bar.set_label("speed in the middle plane (m/s)", fontsize=9)
    save(fig, out, "engine_square_chamber_tumble.png")


def curves(out, runs):
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.8), constrained_layout=True)
    colours = ["#1f5fbf", "#2b8a3e", "#9c36b5"]
    for ax, sign, name in ((axes[0], 1, "intake"), (axes[1], -1, "compression")):
        part = INTAKE if sign > 0 else COMPRESSION
        m = np.array(list(part.values()), float)
        ax.errorbar(m[:, 0], m[:, 1], xerr=3, yerr=3, fmt="o", color="black", mfc="none", ms=8, capsize=2,
                    label="measured (read off, ± 3 mm)")
        for run, colour in zip(runs, colours):
            rows = [r for r in path_of(run) if r[0] == sign]
            at = np.array([r[4] for r in rows])
            ax.plot(at[:, 0], at[:, 1], "x-", color=colour, lw=1.0, ms=8, mew=2,
                    label=f"{cells(run)} cells: {np.mean([r[5] for r in rows]):.0f} mm off on average")
        for (mm, c) in part.items():
            ax.annotate(f"{mm}", c, textcoords="offset points", xytext=(9, 6), fontsize=8)
        ax.set_xlim(0, 65)
        ax.set_ylim(0, 100)
        ax.set_xlabel("vortex centre, distance from the head (mm)")
        ax.set_ylabel("vortex centre, height (mm)")
        ax.set_title(f"Vortex centre, {name}; numbers: piston from the head (mm)", fontsize=10)
        ax.legend(fontsize=8, loc="upper left")
        ax.grid(alpha=0.3)
    ax, right = axes[2], axes[2].twinx()
    for run, colour in zip(runs, colours):
        t = cycles_of(run)[-1]
        ax.plot(t["crank_angle"], np.abs(t["tumble_ratio"]), color=colour, lw=1.6, label=f"tumble ratio, {cells(run)} cells")
        right.plot(t["crank_angle"], t["kinetic_energy"] * 1e3, color=colour, lw=1.2, ls="--")
    ax.set_xlabel("crank angle (degrees)")
    ax.set_ylabel("tumble ratio (solid)")
    right.set_ylabel("kinetic energy (mJ, dashed)")
    ax.set_title("The vortex breaks down near the top", fontsize=10)
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    save(fig, out, "engine_square_chamber_path.png")


def cells(run):
    """The largest number of cells of a run."""
    return max(len(hexahedra(os.path.join(run, f))[1]) for f in os.listdir(run) if f.startswith("fields_"))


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
        print(f"{run}: average over {len(cycles_of(run))} cycles")
        for sign, mm, centre, angle, at, off, g, other, spread in path_of(run):
            print(f"{run}: {'intake' if sign > 0 else 'compression':11} piston {mm:3} mm ({angle:6.1f} deg): "
                  f"centre ({at[0]:4.1f}, {at[1]:4.1f}) mm, measured {centre}, {off:4.1f} mm off "
                  f"({other:4.1f} by G1, {abs(g):.2f}), single cycles spread {spread:.1f} mm")
    fields(out, runs[0])
    curves(out, runs)


if __name__ == "__main__":
    main()
