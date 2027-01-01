"""Pictures of particle runs (step 40, L56; gallery 471, 499).

    pip install matplotlib h5py numpy
    python3 -m tools.plot.sph column OUT.png RUN     water column against Martin & Moyce
    python3 -m tools.plot.sph drum OUT.png RUN       three bars in a drum of oil
    python3 -m tools.plot.sph fine OUT.png RUN       the drum with fine particles at the bars
    python3 -m tools.plot.sph cylinders OUT.png RUN  velocity against the exact profile
    python3 -m tools.plot.sph block OUT.png RUN      the 3D water column on a block
    python3 -m tools.plot.sph gear OUT.png RUN       a gear in an oil bath, and its torque
    python3 -m tools.plot.sph rig OUT.png RUN        the gear in the measured rig: the oil, the teeth close up, the torque
    python3 -m tools.plot.sph sizes OUT.png FOLDER   the torques of the runs of tools/check/sph_gear.py against the fit
    python3 -m tools.plot.sph fzg OUT.png RUN        a wheel or a pair of gears in the second measured rig: the oil,
                                                     the teeth close up, the loss torque against the measured one
    python3 -m tools.plot.sph disc OUT.png RUN [RE]  a disc in a housing: swirl, flow along the walls, torque
                                                     (RE = omega a2/nu draws the measured torque)
    python3 -m tools.plot.sph torques OUT.png DIR    the disc torques of tools/check/sph_disc.py (DIR: target/sph-disc)
    python3 -m tools.plot.sph pool OUT.png RUN       a drop falls into a pool, particles in a flow
    python3 -m tools.plot.sph sloshing OUT.png RUN   the first sloshing mode against the exact one
    python3 -m tools.plot.sph layers OUT.png RUN     two fluids at rest: the pressure against the exact one
    python3 -m tools.plot.sph wave OUT.png RUN [FLOW]  sloshing of two fluids as particles against the exact mode
                                                     (FLOW: the run of sph_sloshing.toml, drawn beside it)
    python3 -m tools.plot.sph heavy OUT.png RUN [ALONE] [BEFORE]  sloshing under a heavy gas over a reference density: the
                                                     pressures that the particles carry and the height of the wave
                                                     (ALONE: the run from a lattice start, BEFORE: without the density)
    python3 -m tools.plot.sph shaken OUT.png RUN LATTICE [BEFORE]  the particles of a shaken start and of a lattice start
                                                     at the surface between two fluids, and what the wave keeps of
                                                     its height from one turning point to the next
    python3 -m tools.plot.sph air OUT.png RUN [OIL]  the gear in oil and air (OIL: the run without air, for its torque)
    python3 -m tools.plot.sph swing OUT.png RUN [RUN3D]  a drop swings by its surface tension, against the exact period
    python3 -m tools.plot.sph wetting OUT.png ANGLE=RUN...  drops on a wall against the cap of their contact angle
                                                     (2D and 3D runs, each with the angle of its case in degrees)
    python3 -m tools.plot.sph contact OUT.png ANGLE=RUN...  water and air as particles: the drops on a wall (first row)
                                                     and the menisci in a channel (second row) of
                                                     tools/check/sph_gas_surface.py, three of each
    python3 -m tools.plot.sph jet OUT.png RUN        a jet from a round nozzle against free fall
    python3 -m tools.plot.sph pour OUT.png RUN       nozzles that pour onto a plate along their path, four times
    python3 -m tools.plot.sph heap OUT.png RUN       a block of paste that slumps, and its shape at rest against the exact one
    python3 -m tools.plot.sph laws OUT.png FOLDER    oil, a thinning liquid and a paste between cylinders against the exact
                                                     speeds (FOLDER: the runs of tools/check/sph_flow_laws.py)
    python3 -m tools.plot.sph slip OUT.png FOLDER    thick oil that slides along two cylinders, three frictions, against the
                                                     exact speeds (FOLDER: the runs of tools/check/sph_slip.py)
    python3 -m tools.plot.sph slide OUT.png FOLDER   a block of paste slides down a slope, or stays (the same FOLDER)
    python3 -m tools.plot.sph warm OUT.png RUN       thick oil that its friction heats between two cylinders: the temperatures
                                                     and the speeds against the exact ones (tools/check/sph_heat.py)
    python3 -m tools.plot.sph honey OUT.png RUN [HOT]  hot honey on a cold plate: temperature and viscosity, three times
                                                     (HOT: the run with a plate as hot as the honey, for its width)
    python3 -m tools.plot.sph search OUT.png RUN [BEFORE]  the gear with particles of several sizes: the bins that the
                                                     search for the neighbours of a particle looks into, and the
                                                     seconds of the steps (BEFORE: the run of an older foehn)
    python3 -m tools.plot.sph loads OUT.png RUN [WALL]  what a wall feels: the pressure at its wet faces, its torque
                                                     (or force) in push, suction and friction, its wetted share
    python3 -m tools.plot.sph spaces OUT.png RUN     the empty spaces of a run: the liquid beside closed ones, and the
                                                     volumes of the open and the closed regions
    python3 -m tools.plot.sph budget OUT.png RUN [KEPT]  the angular momentum budget of the liquid (KEPT: the same case
                                                     with forms that keep the angular momentum, for the rest)

RUN is the output folder of `sph.run`; of `foehn flow` for `pool` and
`sloshing`. FOLDER holds the runs of the check (target/sph-gear).
"""
import csv
import json
import os
import re
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.plot.colormaps import RAINBOW
from tools.plot.vof_dam_break import MEASURED_T, MEASURED_Z

DPI = 110


def frames(run):
    """Times and paths of the particle files, from series.json."""
    with open(os.path.join(run, "series.json"), encoding="utf-8") as f:
        entries = json.load(f)["entries"]
    return [(e["time"], os.path.join(run, e["files"]["particles"])) for e in entries]


def nearest(run, time):
    return min(frames(run), key=lambda f: abs(f[0] - time))


def read(path, *names):
    """Positions, the mask of the liquid, and the named point fields."""
    with h5py.File(path, "r") as f:
        root = f["VTKHDF"]
        data = root["PointData"]
        for n in names:
            if n not in data:
                raise SystemExit(f"{path} has no field `{n}`; it has {', '.join(sorted(data))}")
        return (root["Points"][:], data["kind"][:] == 0, *[data[n][:] for n in names])


def phases(path):
    """Positions, the fluid particles and, of them, those of the liquid of
    `[fluid]` and those of the fluids of `[fluids]` (the gas)."""
    with h5py.File(path, "r") as f:
        root = f["VTKHDF"]
        data = root["PointData"]
        x, fluid = root["Points"][:], data["kind"][:] == 0
        which = data["fluid"][:] if "fluid" in data else np.zeros(len(x), dtype=int)
    return x, fluid, fluid & (which == 0), fluid & (which != 0)


def strays(x, spacing):
    """Of the particles of a liquid, those with fewer than four others of it
    within two and a half spacings: single ones that left it."""
    near = np.zeros(len(x), dtype=int)
    for a in range(0, len(x), 512):
        d = x[a:a + 512, None, :] - x[None, :, :]
        near[a:a + 512] = ((d * d).sum(axis=2) < (2.5 * spacing) ** 2).sum(axis=1) - 1
    return near < 4


def table(run):
    with open(os.path.join(run, "sph.csv"), encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}


def column(out, run):
    """The collapsing water column: pressure at four times, and the front."""
    fig = plt.figure(figsize=(11, 7.4))
    grid = fig.add_gridspec(4, 2, width_ratios=[1.45, 1], hspace=0.5, wspace=0.2)
    left = []
    for k, t in enumerate((0.1, 0.2, 0.4, 0.6)):
        a = fig.add_subplot(grid[k, 0])
        time, path = nearest(run, t)
        x, liquid, p = read(path, "pressure")
        m = a.scatter(x[liquid, 0], x[liquid, 1], c=p[liquid], s=1.6, lw=0, cmap=RAINBOW, vmin=0, vmax=800)
        a.set(xlim=(0, 0.6), ylim=(0, 0.17), aspect="equal", title=f"t = {time:.2f} s")
        a.tick_params(labelsize=8)
        left.append(a)
    fig.colorbar(m, ax=left, label="pressure (Pa)", orientation="horizontal", fraction=0.03, pad=0.07)
    a = fig.add_subplot(grid[:, 1])
    d = table(run)
    width = 0.05715
    a.plot(d["time"] * np.sqrt(2 * 9.81 / width), d["x_max"] / width, "-", color="#1f6fd0", label="particles")
    a.plot(MEASURED_T, MEASURED_Z, "ko", mfc="white", label="Martin & Moyce 1952 (measured)")
    a.set(xlim=(0, 5.2), ylim=(1, 8), xlabel="T = t √(2g/a)", ylabel="front Z = z/a")
    a.grid(alpha=0.3)
    a.legend()
    fig.savefig(out, dpi=DPI, bbox_inches="tight")


def drum(out, run):
    """Three bars in a drum: speed of the oil at six times."""
    fig, axes = plt.subplots(2, 3, figsize=(12, 8.2), layout="constrained")
    for a, t in zip(axes.flat, (0.0, 0.1, 0.2, 0.4, 0.65, 1.0), strict=True):
        time, path = nearest(run, t)
        x, liquid, v = read(path, "velocity")
        wall = ~liquid
        a.scatter(x[wall, 0], x[wall, 1], s=2.5, lw=0, c="0.55")
        speed = np.linalg.norm(v[liquid], axis=1)
        m = a.scatter(x[liquid, 0], x[liquid, 1], c=speed, s=3.6, lw=0, cmap=RAINBOW, vmin=0, vmax=1)
        a.set(aspect="equal", title=f"t = {time:.2f} s")
        a.axis("off")
    fig.colorbar(m, ax=axes, label="speed of the oil (m/s)", fraction=0.025)
    fig.savefig(out, dpi=DPI)


def fine(out, run):
    """The drum with fine particles at the bars: their size and speed."""
    fig, axes = plt.subplots(2, 3, figsize=(12, 8.2), layout="constrained")
    points = 72 * 3.75 / 0.21  # of the paper per metre
    for k, t in enumerate((0.1, 0.45, 0.9)):
        time, path = nearest(run, t)
        x, liquid, v, volume = read(path, "velocity", "volume")
        size = np.sqrt(volume)
        speed = np.linalg.norm(v, axis=1)
        for a, c, cmap, top in ((axes[0, k], size * 1e3, RAINBOW + "_r", 2.4), (axes[1, k], speed, RAINBOW, 1.0)):
            a.scatter(x[~liquid, 0], x[~liquid, 1], s=(size[~liquid] * points) ** 2, lw=0, c="0.6")
            m = a.scatter(x[liquid, 0], x[liquid, 1], c=c[liquid], s=(size[liquid] * points) ** 2, lw=0,
                          cmap=cmap, vmin=0.8 if top > 1 else 0, vmax=top)
            a.set(aspect="equal", xlim=(-0.105, 0.105), ylim=(-0.105, 0.105))
            a.axis("off")
            if k == 2:
                fig.colorbar(m, ax=axes[0 if top > 1 else 1], fraction=0.025,
                             label="size of the particles (mm)" if top > 1 else "speed of the oil (m/s)")
        axes[0, k].set_title(f"t = {time:.2f} s")
    fig.savefig(out, dpi=DPI)


def cylinders(out, run):
    """Circular Couette flow: the speed, the profile and the torque."""
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(14, 4.3), layout="constrained")
    x, liquid, v = read(frames(run)[-1][1], "velocity")
    x, v = x[liquid], v[liquid]
    speed = np.linalg.norm(v, axis=1)
    m = a.scatter(x[:, 0], x[:, 1], c=speed, s=6, lw=0, cmap=RAINBOW)
    a.set(aspect="equal")
    a.axis("off")
    fig.colorbar(m, ax=a, label="speed (m/s)")
    r = np.hypot(x[:, 0], x[:, 1])
    u = (x[:, 0] * v[:, 1] - x[:, 1] * v[:, 0]) / r
    b.plot(r * 1e3, u, ".", ms=2, color="#1f6fd0", label="particles")
    q = np.linspace(0.05, 0.1, 100)
    b.plot(q * 1e3, 10 * 0.0025 / 0.75 * (1 / q - q / 0.01), "k-", label="exact")
    b.set(xlabel="radius (mm)", ylabel="tangential velocity (m/s)")
    b.legend()
    d = table(run)
    exact = 4 * np.pi * 0.01 * 0.0025 * 10 / 0.0075
    c.plot(d["time"], d["outer_tz"], color="#1f6fd0", label="outer")
    c.plot(d["time"], -d["inner_tz"], color="#d9480f", label="inner")
    c.axhline(exact, color="k", lw=1, label="exact, steady")
    c.set(ylim=(0, 0.8), xlabel="time (s)", ylabel="torque (N m per metre)")
    c.legend()
    fig.savefig(out, dpi=DPI)


def block(out, run):
    """The 3D column on a block: four times, coloured by the speed."""
    fig = plt.figure(figsize=(13, 8.6))
    for k, t in enumerate((0.3, 0.5, 0.8, 1.2)):
        a = fig.add_subplot(2, 2, k + 1, projection="3d", computed_zorder=False)
        time, path = nearest(run, t)
        x, liquid, v = read(path, "velocity")
        lo, hi = np.array([0.6635, 0.2985, 0.0]), np.array([0.8245, 0.7015, 0.161])
        a.bar3d(*lo, *(hi - lo), color="0.6", shade=True, zorder=1)
        x, v = x[liquid], v[liquid]
        speed = np.linalg.norm(v, axis=1)
        m = a.scatter(x[:, 0], x[:, 1], x[:, 2], c=speed, s=2.2, lw=0, cmap=RAINBOW, vmin=0, vmax=4,
                      depthshade=False, zorder=2)
        a.set(xlim=(0, 3.22), ylim=(0, 1), zlim=(0, 1), title=f"t = {time:.2f} s")
        a.set_box_aspect((3.22, 1, 1), zoom=0.97)
        a.view_init(24, -118)
        a.set_axis_off()
    fig.subplots_adjust(0, 0, 0.93, 0.96, 0, 0.02)
    fig.colorbar(m, cax=fig.add_axes([0.94, 0.25, 0.012, 0.5]), label="speed (m/s)")
    fig.savefig(out, dpi=DPI)


def gear(out, run):
    """A gear in an oil bath: the oil in the middle of its width, and the torque."""
    fig = plt.figure(figsize=(12.5, 8), layout="constrained")
    grid = fig.add_gridspec(2, 3, height_ratios=[1, 0.6])
    axes = []
    for k, t in enumerate((0.03, 0.072, 0.126)):
        a = fig.add_subplot(grid[0, k])
        time, path = nearest(run, t)
        x, liquid, v, volume = read(path, "velocity", "volume")
        size = np.cbrt(volume)
        cut = np.abs(x[:, 2]) < 0.5 * size
        points = 72 * 3.9 / 0.26  # of the paper per metre
        wall = cut & ~liquid
        a.scatter(x[wall, 0], x[wall, 1], s=(size[wall] * points) ** 2, lw=0, c="0.6")
        oil = cut & liquid
        speed = np.linalg.norm(v[oil], axis=1)
        m = a.scatter(x[oil, 0], x[oil, 1], c=speed, s=(size[oil] * points) ** 2, lw=0, cmap=RAINBOW, vmin=0, vmax=8)
        a.set(aspect="equal", xlim=(-0.13, 0.13), ylim=(-0.11, 0.11), title=f"t = {time * 1e3:.0f} ms")
        a.axis("off")
        axes.append(a)
    fig.colorbar(m, ax=axes, label="speed of the oil (m/s)", orientation="horizontal", fraction=0.04)
    a = fig.add_subplot(grid[1, :])
    d = table(run)
    turns = np.where(d["time"] < 0.03, d["time"] ** 2 / 0.06, d["time"] - 0.015) / 0.06
    a.plot(turns, -d["gear_tz"], color="#1f6fd0", lw=1, label="particles")
    a.axhline(0.41, color="k", lw=1, label="fit of measured torques, Changenet & Velex 2007")
    a.set(xlabel="turns", ylabel="torque on the gear (N m)", ylim=(0, 0.7), xlim=(0, None))
    a.grid(alpha=0.3)
    a.legend()
    fig.savefig(out, dpi=90)


def disc(out, run, reynolds=None):
    """A disc in a housing: the swirl of the liquid, its flow along the walls, the torques."""
    a, gap = 0.1, 0.025
    d = table(run)
    files = frames(run)
    x, liquid, v, volume, pressure = read(files[-1][1], "velocity", "volume", "pressure")
    r = np.hypot(x[:, 0], x[:, 1])
    swirl = (x[:, 0] * v[:, 1] - x[:, 1] * v[:, 0]) / np.maximum(r, 1e-9)
    # the rate of the disc, from the speed of its particles
    turning = ~liquid & (np.abs(swirl) > 0)
    omega = np.median(swirl[turning] / r[turning])
    rim = omega * a
    dx = np.cbrt(np.median(volume[liquid]))
    # means over the second half of the run in rings, a particle wide and high
    nr, nz = round(a / dx), round(gap / dx)
    sums = np.zeros((2, nz, nr))
    for _, path in files[len(files) // 2 :]:
        q, wet, u = read(path, "velocity")
        q, u = q[wet], u[wet]
        rr = np.maximum(np.hypot(q[:, 0], q[:, 1]), 1e-9)
        i, j = np.clip((q[:, 2] / dx).astype(int), 0, nz - 1), np.clip((rr / dx).astype(int), 0, nr - 1)
        around = (q[:, 0] * u[:, 1] - q[:, 1] * u[:, 0]) / rr
        np.add.at(sums[0], (i, j), 1.0)
        np.add.at(sums[1], (i, j), around / (omega * rr))
    ratio = sums[1] / np.maximum(sums[0], 1)

    fig = plt.figure(figsize=(12.5, 8.8), layout="constrained")
    grid = fig.add_gridspec(3, 2, height_ratios=[1, 1, 1.1])
    box = dict(aspect="equal", xlim=(-0.002, 0.113), ylim=(-0.011, gap + 0.011))

    def walls(ax):
        ax.add_patch(plt.Rectangle((-0.002, -0.011), 0.115, 0.011, color="0.4", lw=0))
        ax.add_patch(plt.Rectangle((-0.002, gap), 0.115, 0.011, color="0.78", lw=0))
        ax.add_patch(plt.Rectangle((a, 0), 0.013, gap, color="0.78", lw=0))
        ax.text(0.05, -0.0055, "disc, turning", ha="center", va="center", color="w", fontsize=9)
        ax.text(0.05, gap + 0.0055, "lid and shroud of the housing, standing", ha="center", va="center", fontsize=9)
        ax.set(**box)
        ax.axis("off")
        return ax.inset_axes([0.175, -0.17, 0.65, 0.075])   # the place of the colour bar

    # the particles of the last file, turned into one plane through the axis
    panels = (
        (0, swirl[liquid], 0.0, 0.5 * rim, RAINBOW, "speed around the axis (m/s)", "the particles at the end, all in one plane through the axis"),
        (1, pressure[liquid] / 1e3, None, None, "viridis", "pressure (kPa)", None),
    )
    late = []
    for row, value, low, high, colours, label, title in panels:
        ax = fig.add_subplot(grid[row, 0])
        bar = walls(ax)
        norm = plt.Normalize(np.percentile(value, 3) if low is None else low, np.percentile(value, 97) if high is None else high)
        fig.colorbar(plt.cm.ScalarMappable(norm, colours), cax=bar, label=label, orientation="horizontal")
        if title:
            ax.set_title(title, fontsize=10)
        late.append((ax, value, norm, colours))
    ax = fig.add_subplot(grid[0, 1])
    bar = walls(ax)
    m = ax.imshow(ratio, origin="lower", extent=(0, nr * dx, 0, nz * dx), cmap=RAINBOW, vmin=0.2, vmax=0.6, interpolation="nearest")
    ax.set_title("mean over the second half of the run", fontsize=10)
    fig.colorbar(m, cax=bar, label="turning rate of the liquid over that of the disc", orientation="horizontal")
    ax = fig.add_subplot(grid[1, 1])
    rc = (np.arange(nr) + 0.5) * dx / a
    for k in range(nz):
        shade = plt.cm.copper(k / max(nz - 1, 1))
        label = "next to the disc" if k == 0 else "next to the lid" if k == nz - 1 else None
        ax.plot(rc, ratio[k], "o-", ms=3, lw=1.2, color=shade, label=label)
    ax.set(xlabel="radius over that of the disc", ylabel="turning rate over that of the disc", xlim=(0, 1), ylim=(0, 1))
    ax.set_title("the same, row by row of the particles", fontsize=10)
    ax.grid(alpha=0.3)
    ax.legend(loc="upper left", fontsize=9)
    fig.canvas.draw()
    order = np.random.default_rng(1).permutation(int(liquid.sum()))
    for ax, value, norm, colours in late:
        points = ax.get_window_extent().width * 72 / fig.dpi / 0.115
        ax.scatter(r[liquid][order], x[liquid, 2][order], c=value[order], s=(dx * points) ** 2, lw=0, cmap=colours, norm=norm)

    ax = fig.add_subplot(grid[2, :])
    unit = 0.25 * 1000.0 * omega**2 * a**5
    turns = d["time"] * omega / (2 * np.pi)
    smooth = lambda y: np.convolve(y, np.ones(9) / 9, mode="same")
    ax.plot(turns[4:-4], smooth(-d["rotor_tz"] / unit)[4:-4], color="#1f6fd0", lw=1.4, label="torque on the disc")
    ax.plot(turns[4:-4], smooth(d["housing_tz"] / unit)[4:-4], color="#d9541e", lw=1.4, label="torque on the housing")
    if reynolds:
        reynolds = float(reynolds)
        g = (gap / a) ** 0.1
        fit = max(3.70 * g / reynolds**0.5, 0.102 * g / reynolds**0.2)
        ax.axhline(fit, color="k", lw=1, label=f"measured, Daily & Nece 1960 (Re = 10$^{{{np.log10(reynolds):.0f}}}$), and 10 % around it")
        ax.axhspan(0.9 * fit, 1.1 * fit, color="k", alpha=0.07, lw=0)
    ax.set(xlabel="turns of the disc", ylabel="moment coefficient $C_m$ of two sides", xlim=(0, turns[-1]), ylim=(0, None))
    ax.grid(alpha=0.3)
    ax.legend(loc="lower right")
    fig.savefig(out, dpi=DPI)


def torques(out, work):
    """The disc torques of tools/check/sph_disc.py against the exact and the measured ones."""
    with open(os.path.join(work, "torques.json"), encoding="utf-8") as f:
        runs = json.load(f)
    fig, ax = plt.subplots(figsize=(8.6, 5.6), layout="constrained")
    re = np.logspace(3.7, 6.3, 100)
    g = 0.25**0.1
    ax.loglog(re, 2 * np.pi * 0.6159 / np.sqrt(re), "-", color="#2a9d3c", lw=1.2, label="exact, laminar, liquid at rest (von Kármán 1921)")
    ax.loglog(re, 2 * np.pi * 0.687 * 0.7632 / np.sqrt(re), "--", color="#2a9d3c", lw=1.2, label="exact, laminar, liquid at 0.313 of the disc")
    ax.loglog(re, 3.70 * g / np.sqrt(re), "k-", lw=1.2, label="measured in a housing, laminar (Daily & Nece 1960)")
    ax.loglog(re, 0.102 * g / re**0.2, "k--", lw=1.2, label="measured in a housing, turbulent")
    # the labels of the two runs at Re = 1e5 lie on both sides of their points
    places = iter(((10, 4, "left"), (12, 14, "left"), (-12, -26, "right"), (-10, 16, "right")))
    for name, n in runs.items():
        exact = n["kind"] == "exact"
        ax.loglog(n["reynolds"], n["reference"], "s", ms=11, mfc="none", mec="#2a9d3c" if exact else "k", mew=1.2)
        ax.loglog(n["reynolds"], n["disc"], "o", ms=7, color="#1f6fd0")
        dx, dy, side = next(places, (10, 4, "left"))
        ax.annotate(f"{name}\n{100 * (n['disc'] / n['reference'] - 1):+.1f} %", (n["reynolds"], n["disc"]), textcoords="offset points", xytext=(dx, dy), ha=side, fontsize=8.5)
    count = next(iter(runs.values())).get("particles", 16)
    ax.plot([], [], "o", ms=7, color="#1f6fd0", label=f"particles, {count} on the radius")
    ax.plot([], [], "s", ms=11, mfc="none", mec="0.3", mew=1.2, label="what each run is compared with")
    ax.set(xlabel=r"Re = $\omega a^2/\nu$", ylabel="moment coefficient $C_m$ of two sides", xlim=(5e3, 2e6), ylim=(3e-3, 7e-2))
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=8.5, loc="lower left")
    fig.savefig(out, dpi=DPI)


def cells(run, step, *names):
    """Centres of the cells of a flow run, and the named cell fields."""
    with h5py.File(os.path.join(run, f"fields_{step:06d}.vtkhdf"), "r") as f:
        part = f["VTKHDF"]["internal"]
        x = part["Points"][:][part["Connectivity"][:].reshape(-1, 8)].mean(axis=1)
        return (x, *[part["CellData"][n][:] for n in names])


def pool(out, run):
    """A drop falls into a pool: air, water on the mesh and particles."""
    fig, axes = plt.subplots(2, 3, figsize=(11.5, 13), layout="constrained")
    for a, step in zip(axes.flat, (200, 280, 340, 460, 600, 700), strict=True):
        x, alpha, u = cells(run, step, "volume_fraction", "velocity")
        speed = np.linalg.norm(u, axis=1)
        columns = np.unique(x[:, 0].round(6)).size
        order = np.lexsort((x[:, 0], x[:, 1]))
        box = (0, 0.6, 0, 1.0)
        air = a.imshow(speed[order].reshape(-1, columns), origin="lower", extent=box, cmap="Greys", vmin=0, vmax=10,
                       interpolation="bilinear")
        below = np.where((alpha > 0.5) & (x[:, 1] < 0.12), speed, np.nan)
        a.imshow(below[order].reshape(-1, columns), origin="lower", extent=box, cmap=RAINBOW, vmin=0, vmax=2.5)
        q, liquid, v = read(os.path.join(run, "sph", f"particles_{step:06d}.vtkhdf"), "velocity")
        inside = liquid & (q[:, 1] > 0.12)
        m = a.scatter(q[inside, 0], q[inside, 1], c=np.linalg.norm(v[inside], axis=1), s=2.6, lw=0, cmap=RAINBOW,
                      vmin=0, vmax=2.5)
        for y in (0.12, 0.8):
            a.axhline(y, color="k", lw=0.8, ls="--")
        a.set(xlim=(0, 0.6), ylim=(0, 0.85), xticks=[], yticks=[], title=f"t = {step * 1e-3:.2f} s")
    fig.colorbar(m, ax=axes[0], label="speed of the water (m/s)", fraction=0.03)
    fig.colorbar(air, ax=axes[1], label="speed of the air (m/s)", fraction=0.03)
    fig.savefig(out, dpi=80)


def sloshing(out, run):
    """The sloshing water at a quarter and at half a period, and its mode."""
    fig = plt.figure(figsize=(12, 6.4), layout="constrained")
    grid = fig.add_gridspec(2, 2, width_ratios=[1, 1.25])
    for k, step in enumerate((360, 540)):
        a = fig.add_subplot(grid[k, 0])
        q, liquid, v = read(os.path.join(run, "sph", f"particles_{step:06d}.vtkhdf"), "velocity")
        m = a.scatter(q[liquid, 0], q[liquid, 1], c=np.linalg.norm(v[liquid], axis=1), s=3, lw=0, cmap=RAINBOW,
                      vmin=0, vmax=0.12)
        a.set(xlim=(0, 1), ylim=(0, 0.62), aspect="equal", title=f"t = {step * 2e-3:.2f} s")
        fig.colorbar(m, ax=a, label="speed (m/s)")
    time, height = [], []
    for step in range(0, 1501, 20):
        path = os.path.join(run, "sph", f"particles_{step:06d}.vtkhdf")
        if not os.path.exists(path):
            continue
        q, liquid = read(path)
        time.append(step * 2e-3)
        # a surface 0.5 + h cos(pi x) moves the centre of mass by -4 h / pi^2
        height.append(1e3 * np.pi**2 / 4 * (0.5 - q[liquid, 0].mean()))
    a = fig.add_subplot(grid[:, 1])
    light, heavy, k = 200.0, 1000.0, np.pi
    w = np.sqrt(9.81 * k * (heavy - light) / ((heavy + light) / np.tanh(k / 2)))
    t = np.linspace(0, 3, 300)
    a.plot(t, 30 * np.cos(w * t), "k-", lw=1, label="linear theory, no friction")
    a.plot(time, height, "o-", ms=3, lw=1, color="#1f6fd0", label="particles in the flow")
    a.set(xlabel="time (s)", ylabel="height of the first mode, from the centre of mass (mm)", xlim=(0, 3))
    a.grid(alpha=0.3)
    a.legend(loc="lower right")
    fig.savefig(out, dpi=DPI)


def speed_of(run):
    """The speed of the gear (rpm) from the name of the case, 1000 without one."""
    with open(os.path.join(run, "result.json"), encoding="utf-8") as f:
        name = json.load(f)["case"]
    found = re.search(r"(\d+)rpm", name)
    return int(found.group(1)) if found else 1000


def rig(out, run):
    """The gear in the rig of Changenet & Velex: the oil at the end of the
    run, the teeth in the oil close up, and the torque against the fit."""
    from tools.check.sph_gear import fit

    rpm = speed_of(run)
    tip = rpm * np.pi / 30 * 0.0825
    fig = plt.figure(figsize=(12.5, 9.4), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=[1, 0.5], width_ratios=[1, 1])
    time, path = frames(run)[-1]
    x, liquid, v, volume = read(path, "velocity", "volume")
    size = np.cbrt(volume)
    cut = np.abs(x[:, 2]) < 0.5 * size
    axes = []
    for k, (lo, hi, name) in enumerate((
        ((-0.204, -0.144), (0.204, 0.144), f"the housing, t = {time:.2f} s"),
        ((-0.048, -0.1), (0.048, -0.0322), "the teeth in the oil"),
    )):
        a = fig.add_subplot(grid[0, k])
        points = 72 * 5.6 / (hi[0] - lo[0])  # of the paper per metre
        here = cut & np.all((x[:, :2] > np.array(lo) - 0.004) & (x[:, :2] < np.array(hi) + 0.004), axis=1)
        wall = here & ~liquid
        a.scatter(x[wall, 0], x[wall, 1], s=(size[wall] * points) ** 2, lw=0, c="0.6")
        oil = here & liquid
        m = a.scatter(x[oil, 0], x[oil, 1], c=np.linalg.norm(v[oil], axis=1), s=(size[oil] * points) ** 2, lw=0,
                      cmap=RAINBOW, vmin=0, vmax=round(tip))
        a.set(aspect="equal", xlim=(lo[0], hi[0]), ylim=(lo[1], hi[1]), title=name)
        a.axis("off")
        axes.append(a)
    fig.colorbar(m, ax=axes, label="speed of the oil (m/s)", orientation="horizontal", fraction=0.04)
    a = fig.add_subplot(grid[1, :])
    d = table(run)
    a.plot(d["time"], -d["gear_tz"], color="#1f6fd0", lw=1, label=f"particles, {rpm} rpm")
    a.axhline(fit(rpm), color="k", lw=1, label="fit of measured torques, Changenet & Velex 2008")
    a.set(xlabel="time (s)", ylabel="torque on the gear (N m)", ylim=(0, 2.5 * fit(rpm)), xlim=(0, None))
    a.grid(alpha=0.3)
    a.legend()
    fig.savefig(out, dpi=90)


def fzg(out, run):
    """A wheel or a pair of gears in the second measured rig (the no-load
    loss rig of the FZG, H. Liu 2025): the oil at the end of the run, the
    teeth close up, and the loss torque against the measured one."""
    from tools.check.sph_gear_fzg import AVERAGED, MEASURED, PITCH_WHEEL, RATIO, RUN_UP

    with open(os.path.join(run, "result.json"), encoding="utf-8") as f:
        found = re.search(r"(\d+)ms", json.load(f)["case"])
    speed = int(found.group(1)) if found else 10
    d = table(run)
    what = "pair" if "pinion_tz" in d else "wheel"
    fig = plt.figure(figsize=(12.5, 9.4), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=[1, 0.5], width_ratios=[1.25, 1])
    time, path = frames(run)[-1]
    x, liquid, v, volume = read(path, "velocity", "volume")
    size = np.cbrt(volume)
    # one layer of particles beside the middle plane (the layers of a gear lie on both sides of it)
    cut = (x[:, 2] > -1e-9) & (x[:, 2] < size)
    close = ((-0.0915 - 0.034, -0.03), (-0.0915 + 0.07, 0.03), "the mesh of the two gears") if what == "pair" else ((-0.045, -0.09), (0.045, -0.03), "the teeth in the oil")
    # the colours end where the fastest hundredth of the oil begins, at a round number
    fast = float(np.percentile(np.linalg.norm(v[liquid & cut], axis=1), 99)) if np.any(liquid & cut) else 1.0
    top_speed = min(max(float(np.ceil(fast)), 1.0), float(speed))
    axes = []
    for k, (lo, hi, name) in enumerate((((-0.188, -0.098), (0.0965, 0.098), f"the housing, {speed} m/s at the pitch circle, t = {time:.2f} s"), close)):
        a = fig.add_subplot(grid[0, k])
        points = 72 * (6.6 if k == 0 else 5.3) / (hi[0] - lo[0])  # of the paper per metre
        here = cut & np.all((x[:, :2] > np.array(lo) - 0.004) & (x[:, :2] < np.array(hi) + 0.004), axis=1)
        wall = here & ~liquid
        a.scatter(x[wall, 0], x[wall, 1], s=(size[wall] * points) ** 2, lw=0, c="0.6")
        oil = here & liquid
        m = a.scatter(x[oil, 0], x[oil, 1], c=np.linalg.norm(v[oil], axis=1), s=(size[oil] * points) ** 2, lw=0,
                      cmap=RAINBOW, vmin=0, vmax=top_speed)
        a.set(aspect="equal", xlim=(lo[0], hi[0]), ylim=(lo[1], hi[1]), title=name)
        a.axis("off")
        axes.append(a)
    fig.colorbar(m, ax=axes, label="speed of the oil (m/s)", orientation="horizontal", fraction=0.04, extend="max" if top_speed < speed else "neither")
    a = fig.add_subplot(grid[1, :])
    loss = -d["gear_tz"] + (RATIO * d["pinion_tz"] if what == "pair" else 0.0)
    # the mean over a turn of the wheel at full speed, so that the teeth do not show
    n = max(round(np.pi * PITCH_WHEEL / speed / np.median(np.diff(d["time"]))), 1)
    n = min(n, len(loss))  # a run shorter than a turn
    a.plot(d["time"], loss, color="#9cc3ee", lw=0.6, label="particles")
    a.plot(d["time"][n - 1:], np.convolve(loss, np.ones(n) / n, mode="valid"), color="#1f6fd0", lw=1.6, label="particles, mean over a turn of the wheel")
    ramp = speed / RUN_UP
    measured = MEASURED[what].get(speed)
    if measured is not None:
        a.plot([ramp, ramp + AVERAGED], [measured, measured], color="k", lw=1.6, label="measured churning torque (H. Liu 2025)")
        a.fill_between([ramp, ramp + AVERAGED], measured - 0.1, measured + 0.1, color="k", alpha=0.08, lw=0, label="accuracy of the torque sensor, 0.1 N m")
    a.axvline(ramp, color="0.4", lw=0.8, ls="--")
    late = loss[d["time"] > 0.5 * ramp]
    top = max(0.3, 1.6 * ((measured or 0) + 0.1), 1.3 * float(np.percentile(late, 98)) if len(late) else 0)
    a.text(ramp, top * 0.97, " full speed", va="top", fontsize=9, color="0.3")
    a.set(xlabel="time (s)", ylabel="loss torque at the shaft of the wheel (N m)", ylim=(-0.1 * top, top), xlim=(0, None))
    a.grid(alpha=0.3)
    a.legend(loc="upper left", ncols=2)
    fig.savefig(out, dpi=90)


def sizes(out, folder):
    """The torque of every finished run of the check over the time, one panel
    for each speed, with the fit of the measured torques and its band."""
    from tools.check.sph_gear import BAND, fit

    runs = {}
    for name in sorted(os.listdir(folder)):
        found = re.fullmatch(r"[a-z-]+-([0-9.]+)mm-(\d+)rpm", name)
        if found and os.path.exists(os.path.join(folder, name, "sph.csv")):
            runs.setdefault(int(found.group(2)), []).append((float(found.group(1)), os.path.join(folder, name)))
    if not runs:
        raise SystemExit(f"{folder} holds no run of tools/check/sph_gear.py")
    fig, axes = plt.subplots(1, len(runs), figsize=(6.2 * len(runs), 4.6), layout="constrained", squeeze=False)
    colours = {2.0: "#e0a020", 1.0: "#1f6fd0", 0.5: "#c02040"}
    for a, (rpm, of) in zip(axes[0], sorted(runs.items())):
        f = fit(rpm)
        a.axhspan((1 - BAND) * f, (1 + BAND) * f, color="0.85", label=f"fit of measured torques, within {100 * BAND:.0f} %")
        a.axhline(f, color="k", lw=1)
        for size, run in sorted(of, reverse=True):
            d = table(run)
            # the mean over a turn, so that the teeth do not show
            n = max(int(round(60 / rpm / np.median(np.diff(d["time"])))), 1)
            mean = np.convolve(-d["gear_tz"], np.ones(n) / n, mode="valid")
            a.plot(d["time"][n - 1:], mean, lw=1.3, color=colours.get(size), label=f"particles of {size:g} mm at the teeth")
        a.set(xlabel="time (s)", ylabel="torque on the gear, mean over a turn (N m)", title=f"{rpm} rpm", ylim=(0, 2 * f), xlim=(0, None))
        a.grid(alpha=0.3)
        a.legend()
    fig.savefig(out, dpi=DPI)


def fluid_of(path):
    """Positions, the mask of the fluids (without the walls), the number of
    the fluid of every particle and the density of every fluid by its number
    (the least one, which is that without pressure in a run at rest)."""
    x, liquid, fluid, density = read(path, "fluid", "density")
    return x, liquid, fluid, [float(density[liquid & (fluid == k)].min()) for k in range(int(fluid[liquid].max()) + 1)]


def layers(out, run):
    """Two fluids at rest in a closed tank: the pressure of the particles at
    the end of the run, and over the height against the hydrostatic one."""
    time, path = frames(run)[-1]
    x, liquid, fluid, rho = fluid_of(path)
    _, _, p, v = read(path, "pressure", "velocity")
    top = x[liquid, 1].max() + 0.5 * (x[liquid, 1].max() - x[liquid, 1].min()) / np.sqrt(liquid.sum())
    # the surface between the two: the heavy one below
    level = 0.5 * (x[liquid & (fluid == 0), 1].max() + x[liquid & (fluid == 1), 1].min())
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.5, 5.4), layout="constrained", width_ratios=[1, 0.9])
    m = a.scatter(x[liquid, 0], x[liquid, 1], c=p[liquid], s=9, lw=0, cmap=RAINBOW)
    a.axhline(level, color="k", lw=0.8, ls="--")
    a.set(aspect="equal", xlabel="x (m)", ylabel="y (m)", title=f"pressure of the particles, t = {time:.1f} s")
    fig.colorbar(m, ax=a, label="pressure (Pa)")
    y = np.linspace(0, top, 200)
    exact = 9.81 * np.where(y > level, rho[1] * (top - y), rho[1] * (top - level) + rho[0] * (level - y))
    for k, (colour, name) in enumerate((("#1f6fd0", f"particles of {rho[0]:.0f} kg/m³"), ("#e07020", f"particles of {rho[1]:.3g} kg/m³"))):
        of = liquid & (fluid == k)
        b.plot(p[of], x[of, 1], ".", ms=3, color=colour, label=name)
    b.plot(exact, y, "k-", lw=1, label="hydrostatic")
    b.axhline(level, color="k", lw=0.8, ls="--")
    speed = np.linalg.norm(v[liquid], axis=1).max()
    b.set(xlabel="pressure (Pa)", ylabel="y (m)", ylim=(0, top), title=f"largest speed {1e3 * speed:.0f} mm/s")
    b.grid(alpha=0.3)
    b.legend()
    fig.savefig(out, dpi=DPI)


def first_mode(run):
    """Times (s) and heights (mm) of the first mode of the water in a tank 1 m
    wide, from the centre of mass of the first fluid: a surface
    0.5 + h cos(pi x) moves it by -4 h / pi^2. Of a run of `sph.run`, or of
    the particles of a flow run (2 ms a step)."""
    if os.path.exists(os.path.join(run, "series.json")):
        files = frames(run)
    else:
        files = [(step * 2e-3, os.path.join(run, "sph", f"particles_{step:06d}.vtkhdf")) for step in range(0, 1501, 20)]
    time, height = [], []
    for t, path in files:
        if not os.path.exists(path):
            continue
        with h5py.File(path, "r") as f:
            data = f["VTKHDF/PointData"]
            water = data["kind"][:] == 0
            if "fluid" in data:
                water &= data["fluid"][:] == 0
            time.append(t)
            height.append(1e3 * np.pi**2 / 4 * (0.5 - f["VTKHDF/Points"][:][water, 0].mean()))
    return np.array(time), np.array(height)


def wave(out, run, flow=""):
    """Water sloshes under a gas, both as particles: the two fluids at a
    quarter and at half a period, and the height of the first mode against
    the linear theory of two fluids (and the particles in a flow of `flow`)."""
    files = frames(run)
    x, liquid, fluid, rho = fluid_of(files[0][1])
    k = np.pi
    w = np.sqrt(9.81 * k * (rho[0] - rho[1]) / ((rho[0] + rho[1]) / np.tanh(k / 2)))
    period = 2 * np.pi / w
    fig = plt.figure(figsize=(12, 6.4), layout="constrained")
    grid = fig.add_gridspec(2, 2, width_ratios=[1, 1.25])
    for n, part in enumerate((0.25, 0.5)):
        a = fig.add_subplot(grid[n, 0])
        t, path = min(files, key=lambda f: abs(f[0] - part * period))
        x, liquid, fluid, _ = fluid_of(path)
        _, _, v = read(path, "velocity")
        m = a.scatter(x[liquid, 0], x[liquid, 1], c=np.linalg.norm(v[liquid], axis=1), s=3, lw=0, cmap=RAINBOW, vmin=0, vmax=0.12)
        # the surface between the two fluids: the highest water of every strip
        water = liquid & (fluid == 0)
        strip = np.minimum((x[water, 0] / 0.02).astype(int), 49)
        top = np.array([x[water, 1][strip == s].max() for s in range(50)])
        a.plot(0.02 * (np.arange(50) + 0.5), top + 0.005, "k-", lw=1)
        a.set(xlim=(0, 1), ylim=(0, 1), aspect="equal", title=f"t = {t:.2f} s, gas of {rho[1]:.3g} kg/m³ above the line")
        fig.colorbar(m, ax=a, label="speed (m/s)")
    a = fig.add_subplot(grid[:, 1])
    time, height = first_mode(run)
    t = np.linspace(0, time[-1], 400)
    a.plot(t, height[0] * np.cos(w * t), "k-", lw=1, label=f"linear theory, no friction (period {period:.3f} s)")
    if flow:
        a.plot(*first_mode(flow), "s-", ms=3, lw=1, color="#e0a020", label="water as particles, gas as finite volumes")
    a.plot(time, height, "o-", ms=3, lw=1, color="#1f6fd0", label="water and gas as particles")
    top = 1.1 * abs(height[0])
    a.set(xlabel="time (s)", ylabel="height of the first mode, from the centre of mass (mm)", xlim=(0, time[-1]),
          ylim=(-top, 1.45 * top))
    a.grid(alpha=0.3)
    a.legend(loc="upper right")
    fig.savefig(out, dpi=DPI)


def reference_of(run):
    """The reference density (kg/m³) of a run of `sph.run`, from the head of
    its restart file; 0 without one."""
    path = os.path.join(run, "restart.sph")
    if not os.path.exists(path):
        return 0.0
    with open(path, "rb") as f:
        f.readline()
        return float(json.loads(f.readline()).get("reference", 0.0))


def heavy(out, run, alone="", before=""):
    """Water sloshes under a heavy gas over a reference density: the pressure
    that the particles carry at half a period, without the reference density
    (`before`) and with it, and the height of the first mode of the runs
    against the linear theory of two fluids (`alone`: the reference density
    from a lattice start)."""
    files = frames(run)
    x, liquid, fluid, rho = fluid_of(files[0][1])
    k = np.pi
    light = round(rho[1])
    w = np.sqrt(9.81 * k * (rho[0] - light) / ((rho[0] + light) / np.tanh(k / 2)))
    period = 2 * np.pi / w
    fig = plt.figure(figsize=(12, 6.6), layout="constrained")
    grid = fig.add_gridspec(2, 2, width_ratios=[1, 1.25])
    panels = [(before, "without a reference density")] if before else []
    panels.append((run, f"over the reference density of {reference_of(run):.0f} kg/m³"))
    for n, (folder, name) in enumerate(panels):
        a = fig.add_subplot(grid[n if before else slice(None), 0])
        t, path = min(frames(folder), key=lambda f: abs(f[0] - 0.5 * period))
        x, liquid, fluid, _ = fluid_of(path)
        _, _, p = read(path, "pressure")
        # the files hold the whole pressure: the particles carry it less the
        # weight of the reference below the top of the tank
        top = x[liquid, 1].max() + 0.5 / np.sqrt(liquid.sum())
        carried = p - reference_of(folder) * 9.81 * (top - x[:, 1])
        m = a.scatter(x[liquid, 0], x[liquid, 1], c=carried[liquid], s=3, lw=0, cmap=RAINBOW, vmin=0, vmax=6000)
        water = liquid & (fluid == 0)
        strip = np.minimum((x[water, 0] / 0.02).astype(int), 49)
        level = np.array([x[water, 1][strip == s].max() for s in range(50)])
        a.plot(0.02 * (np.arange(50) + 0.5), level + 0.005, "k-", lw=1)
        # the gas of the two rows of particles above the water
        gas = liquid & (fluid == 1)
        near = gas & (x[:, 1] < np.interp(x[:, 0], 0.02 * (np.arange(50) + 0.5), level) + 0.03)
        a.set(xlim=(0, 1), ylim=(0, 1), aspect="equal", title=f"{name}:\nthe gas lies on the water with {carried[near].mean():.0f} Pa (t = {t:.2f} s)")
        a.title.set_fontsize(10)
        fig.colorbar(m, ax=a, label="pressure the particles carry (Pa)")
    a = fig.add_subplot(grid[:, 1])
    time, height = first_mode(run)
    t = np.linspace(0, time[-1], 400)
    a.plot(t, height[0] * np.cos(w * t), "k-", lw=1, label=f"linear theory, no friction (period {period:.3f} s)")

    def kept(time, height):
        return 100 * height[np.abs(time - period) < 0.25 * period].max() / height[0]

    if before:
        tb, hb = first_mode(before)
        a.plot(tb, hb, "s-", ms=3, lw=1, color="0.55", label=f"without a reference density: keeps {kept(tb, hb):.0f} %")
    if alone:
        ta, ha = first_mode(alone)
        a.plot(ta, ha, "^-", ms=3, lw=1, color="#e0a020", label=f"reference density, lattice start: {kept(ta, ha):.0f} %")
    a.plot(time, height, "o-", ms=3, lw=1.2, color="#1f6fd0", label=f"reference density, shaken start: {kept(time, height):.0f} %")
    a.plot([0.8 * period, 1.2 * period], [0.85 * height[0]] * 2, "-", color="#c0392b", lw=1.5, label="85 % of the height of the start, after one period")
    top = 1.1 * abs(height[0])
    a.set(xlabel="time (s)", ylabel="height of the first mode, from the centre of mass (mm)", xlim=(0, time[-1]),
          ylim=(-top, 1.75 * top), title=f"water under a gas of {light:.0f} kg/m³")
    a.grid(alpha=0.3)
    a.legend(loc="upper right")
    fig.savefig(out, dpi=DPI)


def turning_points(run):
    """The heights of the first mode at its turning points over that of the
    start, the start first."""
    _, h = first_mode(run)
    peaks = [abs(h[i]) for i in range(1, len(h) - 1) if abs(h[i]) > abs(h[i - 1]) and abs(h[i]) >= abs(h[i + 1])]
    return np.array([abs(h[0]), *peaks]) / abs(h[0])


def shaken(out, run, lattice, before=""):
    """The particles of two fluids at the surface between them at a lattice
    start and at a shaken start, and what the wave keeps of its height from
    one turning point to the next (`before`: the lattice start without a
    reference density)."""
    fig = plt.figure(figsize=(11.5, 7.2), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=[1, 1.15])
    box = (0.38, 0.62, 0.44, 0.56)
    for n, (folder, name) in enumerate(((lattice, 'start = "lattice"'), (run, 'start = "shaken"'))):
        a = fig.add_subplot(grid[0, n])
        x, liquid, fluid, _ = fluid_of(frames(folder)[0][1])
        of = liquid & (x[:, 0] > box[0] - 0.01) & (x[:, 0] < box[1] + 0.01) & (x[:, 1] > box[2] - 0.01) & (x[:, 1] < box[3] + 0.01)
        a.scatter(x[of, 0], x[of, 1], c=np.where(fluid[of] == 0, "#1f6fd0", "#e07020"), s=42, lw=0)
        a.set(xlim=box[:2], ylim=box[2:], aspect="equal", xlabel="x (m)", ylabel="y (m)", title=f"{name}: water (blue) under the gas at the start")
    a = fig.add_subplot(grid[1, :])
    rows = [(run, "o-", "#1f6fd0", "reference density, shaken start"), (lattice, "^-", "#e0a020", "reference density, lattice start")]
    if before:
        rows.append((before, "s-", "0.55", "no reference density, lattice start"))
    for folder, mark, colour, name in rows:
        kept = turning_points(folder)
        a.semilogy(0.5 * np.arange(len(kept)), kept, mark, color=colour, ms=6, lw=1.2,
                   label=f"{name}: {100 * (1 - kept[1]):.0f} % lost in the first half period, {100 * (1 - (kept[-1] / kept[1]) ** (1 / (len(kept) - 2))):.1f} % in each later one")
    a.axhline(0.85, color="#c0392b", lw=1.2)
    a.text(0.02, 0.855, "85 %", color="#c0392b", va="bottom")
    a.set(xlabel="periods of the wave", ylabel="height at the turning points over that of the start", xlim=(0, 2.05), ylim=(0.58, 1.02))
    ticks = [0.6, 0.7, 0.8, 0.9, 1.0]
    a.set_yticks(ticks, [f"{t:.1f}" for t in ticks], minor=False)
    a.set_yticks([], minor=True)
    a.grid(alpha=0.3)
    a.legend(loc="lower left")
    fig.savefig(out, dpi=DPI)


def air(out, run, oil=""):
    """The gear in oil and air, both as particles: the speed of the two in
    the middle of the width at the end of the run, the two fluids at the
    teeth that enter the oil, and the torque (with that of the run `oil`
    without air)."""
    rpm = speed_of(run)
    tip = rpm * np.pi / 30 * 0.0825
    fig = plt.figure(figsize=(12.5, 9.4), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=[1, 0.5], width_ratios=[1, 1])
    time, path = frames(run)[-1]
    x, liquid, v, volume, fluid = read(path, "velocity", "volume", "fluid")
    size = np.cbrt(volume)
    cut = np.abs(x[:, 2]) < 0.5 * size

    def panel(k, lo, hi, name):
        a = fig.add_subplot(grid[0, k])
        points = 72 * 5.6 / (hi[0] - lo[0])  # of the paper per metre
        here = cut & np.all((x[:, :2] > np.array(lo) - 0.004) & (x[:, :2] < np.array(hi) + 0.004), axis=1)
        wall = here & ~liquid
        a.scatter(x[wall, 0], x[wall, 1], s=(size[wall] * points) ** 2, lw=0, c="0.6")
        a.set(aspect="equal", xlim=(lo[0], hi[0]), ylim=(lo[1], hi[1]), title=name)
        a.axis("off")
        return a, here & liquid, points

    a, both, points = panel(0, (-0.204, -0.144), (0.204, 0.144), f"oil (with a rim) and air, t = {time * 1e3:.0f} ms")
    # (the oil with a dark rim, so that it stands out from the air)
    for k, rim in ((1, 0.0), (0, 0.5)):
        one = both & (fluid == k)
        m = a.scatter(x[one, 0], x[one, 1], c=np.linalg.norm(v[one], axis=1), s=(size[one] * points) ** 2, lw=rim,
                      edgecolors="0.1", cmap=RAINBOW, vmin=0, vmax=round(tip))
    fig.colorbar(m, ax=a, label="speed (m/s)", orientation="horizontal", fraction=0.04)
    a, both, points = panel(1, (-0.110, -0.070), (-0.042, -0.022), "the teeth enter the oil")
    for k, (colour, name) in enumerate((("#c9821b", "oil"), ("#6db7ea", "air"))):
        one = both & (fluid == k)
        a.scatter(x[one, 0], x[one, 1], s=(size[one] * points) ** 2, lw=0, c=colour, label=name)
    a.legend(loc="lower left", markerscale=0.6, ncols=2)
    a = fig.add_subplot(grid[1, :])
    d = table(run)
    a.plot(d["time"], -d["gear_tz"], color="#1f6fd0", lw=1, label="oil and air as particles")
    if oil:
        d = table(oil)
        a.plot(d["time"], -d["gear_tz"], color="#d1495b", lw=1, label="oil alone")
    a.set(xlabel="time (s)", ylabel="torque on the gear (N m)", ylim=(0, 0.7), xlim=(0, None))
    a.grid(alpha=0.3)
    a.legend()
    fig.savefig(out, dpi=90)


def swing_of(run):
    """Times (s) and the shape of a drop that swings along x: the mean of x²
    minus that of y² (in 3D: of y² and z²) over all particles, about their
    centre (m²); and the dimension, the radius of the drop at rest, its
    density and the particles."""
    time, shape = [], []
    for t, path in frames(run):
        volume, density = read(path, "volume", "density")[2:]
        x, _, liquid, _ = phases(path)
        x = x[liquid] - x[liquid].mean(axis=0)
        q = (x * x).mean(axis=0)
        dim = 3 if np.ptp(x[:, 2]) > 0 else 2
        time.append(t)
        shape.append(q[0] - (q[1] if dim == 2 else 0.5 * (q[1] + q[2])))
    whole = volume[liquid].sum()
    radius = np.sqrt(whole / np.pi) if dim == 2 else np.cbrt(0.75 * whole / np.pi)
    return np.array(time), np.array(shape), dim, radius, float(np.median(density[liquid])), int(liquid.sum())


def swing_fit(time, shape, period, periods=2.0):
    """A swing that dies out, fitted to the first `periods` exact periods:
    its period (s), its damping (1/s), the fitted curve as a function of the
    time, and its misfit over the amplitude. Least squares over the
    frequency and the damping, linear in the rest."""
    part = time <= periods * period + 1e-12
    if time[-1] < 0.98 * periods * period or part.sum() < 16:
        raise ValueError(f"the run ends at {time[-1]:g} s with {part.sum()} frames: it needs {periods:g} periods of {period:g} s and 16 frames")
    t, a, w0 = time[part], shape[part], 2 * np.pi / period

    def rest(w, b):
        e = np.exp(-b * t)
        m = np.stack([e * np.cos(w * t), e * np.sin(w * t), np.ones_like(t)], axis=1)
        c = np.linalg.lstsq(m, a, rcond=None)[0]
        return float(np.sum((m @ c - a) ** 2)), c

    ws, bs = w0 * np.linspace(0.8, 1.25, 91), np.linspace(0.0, 60.0, 31)
    best = (np.inf, w0, 0.0)
    for _ in range(4):
        best = min([best] + [(rest(w, b)[0], w, b) for w in ws for b in bs])
        dw, db = ws[1] - ws[0], bs[1] - bs[0]
        ws = best[1] + dw * np.linspace(-1, 1, 21)
        bs = np.unique(np.maximum(best[2] + db * np.linspace(-1, 1, 21), 0.0))
    square, w, b = best
    c = rest(w, b)[1]

    def curve(s):
        return np.exp(-b * s) * (c[0] * np.cos(w * s) + c[1] * np.sin(w * s)) + c[2]

    return 2 * np.pi / w, b, curve, float(np.sqrt(square / len(t)) / np.hypot(c[0], c[1]))


def swing_period(dim, tension, density, radius):
    """Exact period (s) of the small swing of a drop between long and high
    (Rayleigh 1879): w² = 6 s/(r R³) of a disc, 8 s/(r R³) of a ball."""
    return 2 * np.pi / np.sqrt((6 if dim == 2 else 8) * tension / (density * radius**3))


def tension_of(run):
    """The surface tension (N/m) of a run: from the case file `RUN.toml`
    beside its folder (tools/check/sph_tension.py writes it there), else the
    0.072 of the example cases."""
    path = str(run).rstrip("/\\") + ".toml"
    if os.path.exists(path):
        with open(path, encoding="utf-8") as f:
            found = re.search(r"(?m)^surface_tension\s*=\s*(\S+)", f.read())
        if found:
            return float(found.group(1))
    return 0.072


def round_fit(points, start=None):
    """The circle or ball through points, by least squares of the distances
    from `start` (centre and radius; else from their mean): centre and
    radius."""
    c = points.mean(axis=0) if start is None else start[0]
    r = np.linalg.norm(points - c, axis=1).mean() if start is None else start[1]
    for _ in range(50):
        d = points - c
        length = np.linalg.norm(d, axis=1)
        step = np.linalg.lstsq(np.hstack([-d / length[:, None], -np.ones((len(d), 1))]), r - length, rcond=None)[0]
        c, r = c + step[:-1], r + step[-1]
        if np.abs(step).max() < 1e-12 * r:
            break
    return c, r


def cap_of(path):
    """A drop on a flat wall below it: the angle (degrees) at which its
    free surface meets the wall, from the circle or ball through the
    particles of the surface more than two spacings above the wall; with
    the radius and the centre of that circle, the height of the wall, the
    mean pressure well inside, the spacing, and the number of particles."""
    volume, surface, p = read(path, "volume", "surface", "pressure")[2:]
    x, fluid, liquid, gas = phases(path)
    dim = 3 if np.ptp(x[liquid, 2]) > 0 else 2
    up = dim - 1
    dx = float(np.median(volume[liquid]) ** (1 / dim))
    one = np.flatnonzero(liquid)
    lost = 0
    if gas.any():
        # (in a gas the drop may shed single particles)
        single = strays(x[one, :dim], dx)
        lost, one = int(single.sum()), one[~single]
    # the face of the wall under the drop
    centre = x[one, :dim].mean(axis=0)
    wide = np.abs(x[one, 0] - centre[0]).max()
    below = ~fluid & (np.abs(x[:, 0] - centre[0]) < wide) & (x[:, up] < centre[up])
    wall = x[below, up].max() + 0.5 * dx
    x, surface, p = x[one, :dim], surface[one], p[one]
    outer = (surface != 0) & (x[:, up] > wall + 2 * dx)
    if outer.sum() < 4 * dim:
        raise ValueError(f"{outer.sum()} particles of the surface above the wall")
    c, r = round_fit(x[outer])
    # (the surface is half a spacing beyond its particles)
    r += 0.5 * dx
    # (three spacings from the surface and from the wall)
    inner = (np.linalg.norm(x - c, axis=1) < r - 3 * dx) & (x[:, up] > wall + 3 * dx)
    return {
        "angle": float(np.degrees(np.arccos(np.clip((wall - c[up]) / r, -1, 1)))),
        "radius": r,
        "centre": c,
        "wall": wall,
        "pressure": float(p[inner].mean()) if inner.any() else float("nan"),
        "spacing": dx,
        "particles": int(liquid.sum()),
        "strays": lost,
        "dim": dim,
    }


def jump_of(path, half):
    """A liquid with a flat or curved surface under a gas in a channel of
    half width `half` about x = 0, 2D: the pressure of the gas less that of
    the liquid (Pa), each away from the surface and from the walls."""
    volume, p = read(path, "volume", "pressure")[2:]
    x, _, liquid, gas = phases(path)
    dx = float(np.sqrt(np.median(volume[liquid])))
    level = volume[liquid].sum() / (2 * half) + x[liquid, 1].min() - 0.5 * dx
    inside = np.abs(x[:, 0]) < half - 4 * dx
    low = liquid & inside & (x[:, 1] < level - 0.5 * half) & (x[:, 1] > 4 * dx)
    high = gas & inside & (x[:, 1] > level + 0.5 * half) & (x[:, 1] < x[gas, 1].max() - 4 * dx)
    return float(p[high].mean() - p[low].mean())


def meniscus_of(path, half):
    """The surface of a liquid between two walls at x = ±`half` (2D): the
    circle through the top of the liquid in every column of one spacing,
    away from the walls, and the angle (degrees, through the liquid) at which
    a circle of that radius meets the walls; with the points, the centre,
    the radius and the single particles that left the liquid."""
    volume = read(path, "volume")[2]
    x, _, liquid, _ = phases(path)
    dx = float(np.sqrt(np.median(volume[liquid])))
    x = x[liquid, :2]
    single = strays(x, dx)
    x = x[~single]
    edges = np.arange(-half, half + 0.5 * dx, dx)
    top = []
    for a, b in zip(edges[:-1], edges[1:]):
        column = x[(x[:, 0] >= a) & (x[:, 0] < b), 1]
        if len(column) and abs(0.5 * (a + b)) < half - 1.5 * dx:
            top.append((0.5 * (a + b), column.max() + 0.5 * dx))
    top = np.array(top)
    # (first the circle of the algebraic fit, which needs no start)
    m = np.stack([2 * top[:, 0], 2 * top[:, 1], np.ones(len(top))], axis=1)
    a, b, c = np.linalg.lstsq(m, (top * top).sum(axis=1), rcond=None)[0]
    centre, radius = round_fit(top, (np.array([a, b]), np.sqrt(max(c + a * a + b * b, 0.0))))
    cos = min(half / abs(radius), 1.0)
    angle = np.degrees(np.arccos(cos))
    return {
        "angle": float(angle if centre[1] > top[:, 1].mean() else 180 - angle),
        "points": top,
        "centre": centre,
        "radius": float(abs(radius)),
        "spacing": dx,
        "particles": int(liquid.sum()),
        "strays": int(single.sum()),
    }


def cap_radius(dim, angle, size):
    """Radius of the circle (ball) whose part above a wall, which it meets
    at `angle` degrees, has the area (volume) `size`."""
    a = np.radians(angle)
    if dim == 2:
        return np.sqrt(size / (a - np.sin(a) * np.cos(a)))
    return np.cbrt(3 * size / (np.pi * (2 - 3 * np.cos(a) + np.cos(a) ** 3)))


def swing(out, run, ball=""):
    """A drop swings by its surface tension: the pressure in it when it is
    longest, round again and highest, and its shape over the time against
    the exact period (and that of the ball of the run `ball`)."""
    time, shape, dim, radius, density, count = swing_of(run)
    tension = tension_of(run)
    exact = swing_period(dim, tension, density, radius)
    period, damping, curve, _ = swing_fit(time, shape, exact)
    fig = plt.figure(figsize=(12.5, 7.6), layout="constrained")
    grid = fig.add_gridspec(2, 3, height_ratios=[1, 0.8])
    files = frames(run)
    for k, part in enumerate((0.25, 0.5, 0.75)):
        a = fig.add_subplot(grid[0, k])
        t, path = min(files, key=lambda f: abs(f[0] - part * period))
        p, v = read(path, "pressure", "velocity")[2:]
        x, _, liquid, gas = phases(path)
        points = 72 * 3.4 / (2.6 * radius)
        dx = np.sqrt(np.pi * radius**2 / count)
        # (a gas around the drop, as particles: pale)
        a.scatter(x[gas, 0] * 1e3, x[gas, 1] * 1e3, c="#dbe9f6", s=(dx * points) ** 2, lw=0)
        m = a.scatter(x[liquid, 0] * 1e3, x[liquid, 1] * 1e3, c=p[liquid], s=(dx * points) ** 2, lw=0, cmap=RAINBOW,
                      vmin=0.5 * tension / radius, vmax=1.5 * tension / radius)
        # the circle of the drop at rest
        turn = np.linspace(0, 2 * np.pi, 200)
        a.plot(1e3 * radius * np.cos(turn), 1e3 * radius * np.sin(turn), "k--", lw=0.7)
        speed = np.linalg.norm(v[liquid], axis=1).max()
        name = ("longest", "round again", "highest")[k]
        a.set(aspect="equal", xlim=(-1.3e3 * radius, 1.3e3 * radius), ylim=(-1.3e3 * radius, 1.3e3 * radius),
              title=f"t = {t * 1e3:.1f} ms: {name} (fastest particle {1e3 * speed:.0f} mm/s)", xlabel="x (mm)", ylabel="y (mm)")
        if k == 2:
            fig.colorbar(m, ax=a, label="pressure (Pa)")
    a = fig.add_subplot(grid[1, :])
    scale = np.abs(curve(time) - curve(time).mean()).max()
    fine = np.linspace(0, min(time[-1], 2 * exact), 600)
    a.plot(time * 1e3, (shape - curve(time).mean()) / scale, "o", ms=3, color="#1f6fd0",
           label=f"disc of {count:,} particles: period {period * 1e3:.2f} ms ({100 * (period / exact - 1):+.1f} %), damping {damping:.1f} /s")
    a.plot(fine * 1e3, (curve(fine) - curve(time).mean()) / scale, "-", lw=0.8, color="#1f6fd0")
    for n in range(1, int(time[-1] / exact) + 1):
        a.axvline(n * exact * 1e3, color="k", lw=0.8, ls=":")
    a.plot([], [], "k:", lw=0.8, label=f"whole exact periods of the disc, {exact * 1e3:.2f} ms; the lines: fits over two periods")
    if ball:
        time, shape, dim, radius, density, count = swing_of(ball)
        exact = swing_period(dim, tension_of(ball), density, radius)
        period, damping, curve, _ = swing_fit(time, shape, exact)
        scale = np.abs(curve(time) - curve(time).mean()).max()
        a.plot(time * 1e3, (shape - curve(time).mean()) / scale, "s", ms=3, color="#e07020",
               label=f"ball of {count:,} particles: period {period * 1e3:.2f} ms ({100 * (period / exact - 1):+.1f} %, exact {exact * 1e3:.2f} ms)")
        fine = np.linspace(0, min(time[-1], 2 * exact), 600)
        a.plot(fine * 1e3, (curve(fine) - curve(time).mean()) / scale, "-", lw=0.8, color="#e07020")
    a.set(xlabel="time (ms)", ylabel="how long the drop is (of its first swing)", xlim=(0, None), ylim=(-1.3, 1.9))
    a.grid(alpha=0.3)
    a.legend(loc="upper right")
    fig.savefig(out, dpi=DPI)


def wetting(out, *runs):
    """Drops on a wall at rest, each given as ANGLE=RUN with the contact
    angle of its case (degrees): the pressure of the particles (3D: in the
    slice through the middle) and the cap that meets the wall at that
    angle. One scale of the pressure for all: the smaller the radius of the
    cap, the higher the pressure in the drop."""
    drops = []
    for given in runs:
        want, _, run = given.partition("=")
        if not run:
            raise SystemExit(f"`{given}`: give every run as ANGLE=RUN, for example 120=output/sph_drop_on_wall")
        time, path = frames(run)[-1]
        cap = cap_of(path)
        radius = cap_radius(cap["dim"], float(want), cap["particles"] * cap["spacing"] ** cap["dim"])
        drops.append((float(want), run, time, path, cap, radius, (cap["dim"] - 1) * tension_of(run) / radius))
    top = 1.15 * max(d[6] for d in drops)
    fig, axes = plt.subplots(1, len(drops), figsize=(4.4 * len(drops), 3.5), layout="constrained", squeeze=False)
    for a, (want, run, time, path, cap, radius, inside) in zip(axes[0], drops):
        x, liquid, p = read(path, "pressure")
        dim, dx, up = cap["dim"], cap["spacing"], cap["dim"] - 1
        cut = np.abs(x[:, 1] - cap["centre"][1]) < 0.5 * dx if dim == 3 else np.ones(len(x), dtype=bool)
        wide = 2.2e-3
        points = 72 * 4.0 / (2 * wide)
        if dim == 2:
            wall = ~liquid & (x[:, up] > cap["wall"] - 4 * dx)
            a.scatter(x[wall, 0] * 1e3, (x[wall, up] - cap["wall"]) * 1e3, s=(dx * points) ** 2, lw=0, c="0.6")
        else:
            a.axhspan(-0.2, 0, color="0.6", lw=0)
        one = cut & liquid
        m = a.scatter(x[one, 0] * 1e3, (x[one, up] - cap["wall"]) * 1e3, c=p[one], s=(dx * points) ** 2, lw=0, cmap=RAINBOW,
                      vmin=0, vmax=top)
        # the exact cap, about the centre of the drop
        turn = np.radians(np.linspace(-want, want, 200))
        a.plot((cap["centre"][0] + radius * np.sin(turn)) * 1e3, radius * (np.cos(turn) - np.cos(np.radians(want))) * 1e3, "k-", lw=1)
        a.set(aspect="equal", xlim=(-wide * 1e3, wide * 1e3), ylim=(-0.2, 1.75), xlabel="x (mm)",
              title=f"{want:.0f}° asked: {cap['angle']:.1f}°, {cap['pressure']:.0f} Pa (exact {inside:.0f})")
        a.text(0.02, 0.95, f"{'3D, slice' if dim == 3 else '2D'}, {time * 1e3:.0f} ms", transform=a.transAxes, va="top")
    axes[0][0].set_ylabel("height above the wall (mm)")
    fig.colorbar(m, ax=axes[0], label="pressure (Pa)", fraction=0.025, pad=0.01)
    fig.savefig(out, dpi=DPI)


def contact(out, *runs):
    """Water and air as particles at walls, each run given as ANGLE=RUN with
    the contact angle of its case (degrees): three drops on a wall, then
    three menisci in a channel. The water with its pressure, the air pale,
    the walls grey; the circle through the surface of the last particle
    file, with its angle."""
    given = []
    for one in runs:
        want, _, run = one.partition("=")
        if not run:
            raise SystemExit(f"`{one}`: give every run as ANGLE=RUN, for example 60=output/sph_meniscus_in_tube")
        given.append((float(want), run))
    if len(given) != 6:
        raise SystemExit("give three drops on a wall and three menisci")
    fig, axes = plt.subplots(2, 3, figsize=(12.6, 10.4), layout="constrained", gridspec_kw={"height_ratios": [1, 1.75]})
    for a, (want, run) in zip(axes.flat, given):
        time, path = frames(run)[-1]
        p = read(path, "pressure")[2]
        x, fluid, water, gas = phases(path)
        tube = a.get_subplotspec().rowspan.start == 1
        if tube:
            shape = meniscus_of(path, 1.0e-3)
            dx, lim, low, high = shape["spacing"], (-1.12e-3, 1.12e-3), -0.12e-3, 3.12e-3
        else:
            shape = cap_of(path)
            dx, lim, low, high = shape["spacing"], (-2.1e-3, 2.1e-3), -0.2e-3, 2.0e-3
        points = 72 * (3.3 if tube else 3.9) / (lim[1] - lim[0])
        size = (dx * points) ** 2
        a.scatter(x[~fluid, 0] * 1e3, x[~fluid, 1] * 1e3, s=size, lw=0, c="0.62")
        a.scatter(x[gas, 0] * 1e3, x[gas, 1] * 1e3, s=size, lw=0, c="#dbe9f6")
        # (the pressure of the water about that of the air)
        over = p[water] - np.median(p[gas])
        top = 140.0 if not tube else 70.0
        m = a.scatter(x[water, 0] * 1e3, x[water, 1] * 1e3, c=over, s=size, lw=0, cmap=RAINBOW, vmin=-top, vmax=top)
        c, r = shape["centre"], shape["radius"]
        turn = np.linspace(0, 2 * np.pi, 600)
        cx, cy = c[0] + r * np.cos(turn), c[1] + r * np.sin(turn)
        if tube:
            # the part of the circle in the channel, on the side of the surface
            part = (np.abs(cx) <= 1.0e-3) & (np.sign(cy - c[1]) == np.sign(shape["points"][:, 1].mean() - c[1]))
        else:
            part = cy >= shape["wall"]
        order = np.argsort(cx[part]) if tube else np.arange(part.sum())
        a.plot(cx[part][order] * 1e3, cy[part][order] * 1e3, "k" + ("-" if tube else "."), lw=1, ms=0.8)
        a.set(aspect="equal", xlim=(lim[0] * 1e3, lim[1] * 1e3), ylim=(low * 1e3, high * 1e3), xlabel="x (mm)",
              title=f"{want:.0f}° asked: {shape['angle']:.0f}° at {time * 1e3:.0f} ms")
        if a.get_subplotspec().colspan.stop == 3:
            fig.colorbar(m, ax=axes[1 if tube else 0], label="water over air (Pa)", fraction=0.02, pad=0.01)
    axes[0][0].set_ylabel("drop on a wall: y (mm)")
    axes[1][0].set_ylabel("channel of 2 mm: y (mm)")
    fig.savefig(out, dpi=DPI)


def jet(out, run):
    """A jet falls out of a round nozzle of 10 mm with 0.5 m/s: the slice
    through its middle at the end of the run with the free jet, and the mean
    speed and the width along the fall over the second half of the run
    (√2 times the median distance from the axis is the radius of a full
    circle; single drops beside the jet do not change it)."""
    u0, r0 = 0.5, 5.0e-3
    files = frames(run)
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(11.5, 6.2), layout="constrained", width_ratios=[0.8, 1, 1])
    time, path = files[-1]
    x, liquid, v, nozzle = read(path, "velocity", "nozzle")
    cut = liquid & (np.abs(x[:, 1]) < 0.5e-3)
    z = np.linspace(0, 0.1, 200)
    u = np.sqrt(u0**2 + 2 * 9.81 * z)
    size = (72 * 5.3 / 0.112 * 1e-3) ** 2
    held = cut & (nozzle > 0)
    a.scatter(x[held, 0] * 1e3, x[held, 2] * 1e3, s=size, lw=0, c="0.6")
    free = cut & (nozzle == 0)
    m = a.scatter(x[free, 0] * 1e3, x[free, 2] * 1e3, s=size, lw=0, c=-v[free, 2], cmap=RAINBOW, vmin=0.5, vmax=1.5)
    for side in (-1, 1):
        a.plot(side * 1e3 * r0 * np.sqrt(u0 / u), -1e3 * z, "k-", lw=1)
    a.set(aspect="equal", xlim=(-12, 12), ylim=(-101, 8), xlabel="x (mm)", ylabel="height (mm)", title=f"slice, {time * 1e3:.0f} ms")
    fig.colorbar(m, ax=a, label="speed (m/s)", location="right", fraction=0.05)
    edges = np.arange(0, 0.1001, 0.005)
    mid = 0.5 * (edges[1:] + edges[:-1])
    speed, n = np.zeros(len(mid)), np.zeros(len(mid))
    square = [[] for _ in mid]
    for t, f in files:
        if t < 0.5 * files[-1][0]:
            continue
        x, liquid, v, nozzle = read(f, "velocity", "nozzle")
        free = liquid & (nozzle == 0)
        k = np.digitize(-x[free, 2], edges) - 1
        good = (k >= 0) & (k < len(mid))
        speed += np.bincount(k[good], -v[free, 2][good], len(mid))
        r2 = (x[free, :2] ** 2).sum(axis=1)
        for i, one in enumerate(square):
            one.append(r2[k == i])
        n += np.bincount(k[good], minlength=len(mid))
    b.plot(1e3 * z, u, "k-", lw=1, label="free fall")
    b.plot(1e3 * mid, speed / n, "o", color="#d1351f", ms=5, label="particles")
    b.set(xlabel="way down (mm)", ylabel="speed (m/s)", ylim=(0, None))
    c.plot(1e3 * z, 2e3 * r0 * np.sqrt(u0 / u), "k-", lw=1, label="free jet")
    c.plot(1e3 * mid, 2e3 * np.sqrt([2 * np.median(np.concatenate(s)) for s in square]), "o", color="#1f6fd0", ms=5, label="particles")
    c.set(xlabel="way down (mm)", ylabel="diameter (mm)", ylim=(0, None))
    for s in (b, c):
        s.grid(alpha=0.3)
        s.legend()
    fig.savefig(out, dpi=DPI)


def pour(out, run):
    """Nozzles that pour onto a plate along a path: four times, the liquid
    coloured by its height over the plate."""
    times = (0.4, 0.9, 1.5, frames(run)[-1][0])
    fig = plt.figure(figsize=(13, 7.2))
    for k, t in enumerate(times):
        a = fig.add_axes([0.46 * (k % 2) - 0.02, 0.49 - 0.49 * (k // 2), 0.5, 0.47], projection="3d", computed_zorder=False)
        time, path = nearest(run, t)
        x, liquid, nozzle = read(path, "nozzle")
        lo, hi = x[~liquid].min(axis=0), x[~liquid].max(axis=0)
        a.plot_surface(*np.meshgrid([lo[0], hi[0]], [lo[1], hi[1]]), np.zeros((2, 2)), color="0.8", shade=False, zorder=1)
        s = x[liquid]
        far = np.argsort(s @ np.array([0.45, -0.75, 0.5]))
        held = nozzle[liquid][far] > 0
        s = s[far]
        shade = plt.get_cmap(RAINBOW)(np.clip(s[:, 2] / 0.012, 0, 1))
        shade[held] = (0.35, 0.35, 0.35, 1)
        a.scatter(s[:, 0], s[:, 1], s[:, 2], c=shade, s=7, lw=0, depthshade=False, zorder=2)
        a.set(xlim=(lo[0], hi[0]), ylim=(lo[1], hi[1]), zlim=(0, 0.05), title=f"t = {time:.1f} s")
        a.set_box_aspect((hi[0] - lo[0], hi[1] - lo[1], 0.05), zoom=1.5)
        a.view_init(32, -62)
        a.set_axis_off()
        for part in a.collections:
            part.set_clip_on(False)  # the picture is wider than the axes
    m = plt.cm.ScalarMappable(plt.Normalize(0, 12), RAINBOW)
    fig.colorbar(m, cax=fig.add_axes([0.94, 0.25, 0.012, 0.5]), extend="max", label="height over the plate (mm)")
    fig.savefig(out, dpi=DPI)


def heap(out, run):
    """A block of paste slumps on a plate: three times, coloured by the shear
    rate, and the half width over the time."""
    from matplotlib.colors import LogNorm

    from tools.check.sph_flow_laws import heap_of

    half, high = heap_of(0.005, 20.0, 2000.0)
    rest = 20.0 / (2000.0 * 9.81)
    fig = plt.figure(figsize=(12, 8.2))
    grid = fig.add_gridspec(4, 1, height_ratios=[1, 1, 1, 1.5], hspace=0.42, left=0.07, right=0.88, top=0.96, bottom=0.07)
    for k, t in enumerate((0.0, 0.1, frames(run)[-1][0])):
        a = fig.add_subplot(grid[k])
        time, path = nearest(run, t)
        x, liquid, rate = read(path, "shear_rate")
        x, rate = 1e3 * x[liquid], rate[liquid]
        m = a.scatter(x[:, 0], x[:, 1], c=np.maximum(rate, 1e-3), s=13, lw=0, cmap=RAINBOW, norm=LogNorm(1e-3, 100))
        a.axhspan(-6, 0, color="0.75")
        if k == 2:
            q = np.linspace(-half, half, 801)
            h = np.sqrt(2 * rest * (half - abs(q))) + np.pi * rest / 2
            a.plot(1e3 * np.concatenate([[q[0]], q, [q[-1]]]), 1e3 * np.concatenate([[0], h, [0]]), "k-", lw=1.4, label="exact shape at rest")
            a.legend(loc="upper right", fontsize=9)
        a.set(xlim=(-200, 200), ylim=(-6, 53), aspect="equal", ylabel="mm", title=f"t = {time:.1f} s")
    fig.colorbar(m, cax=fig.add_axes([0.9, 0.44, 0.012, 0.5]), extend="both", label="shear rate (1/s)")
    a = fig.add_subplot(grid[3])
    d = table(run)
    a.plot(d["time"], 1e3 * (d["x_max"] - d["x_min"]) / 2 + 1.25, color="#1f6fd0", lw=2, label="half width, particles")
    a.axhline(1e3 * half, color="k", lw=1.2, label="exact half width at rest")
    a.set(xlabel="time (s)", ylabel="mm", xlim=(0, d["time"][-1]), ylim=(0, 200))
    a.grid(alpha=0.3)
    a.legend(loc="lower right")
    fig.savefig(out, dpi=DPI)


def laws(out, folder):
    """Three liquids between a standing and a turning cylinder: the speed of
    the paste, and the speeds of all against the exact ones."""
    from tools.check.sph_flow_laws import OIL, PASTE, SHEAR, THIN, exact

    fig, (a, b) = plt.subplots(1, 2, figsize=(12.5, 5), layout="constrained", width_ratios=[1, 1.15])
    for name, colour, text in ((OIL, "#1f6fd0", "oil"), (THIN, "#2b8a3e", "power law, n = 0.5"), (PASTE, "#d9480f", "paste with a yield stress")):
        run = os.path.join(folder, name.replace(", ", "-").replace(" ", "-"))
        x, liquid, v = read(frames(run)[-1][1], "velocity")
        x, v = x[liquid], v[liquid]
        torque, q, u = exact(SHEAR[name])
        r = np.hypot(x[:, 0], x[:, 1])
        b.plot(1e3 * r, (x[:, 0] * v[:, 1] - x[:, 1] * v[:, 0]) / r, ".", ms=2.5, color=colour)
        b.plot([], [], "o", ms=5, color=colour, label=text)
        b.plot(1e3 * q, u, "k-", lw=1.2, label="exact" if name == PASTE else None)
        if name == PASTE:
            m = a.scatter(1e3 * x[:, 0], 1e3 * x[:, 1], c=np.linalg.norm(v, axis=1), s=6, lw=0, cmap=RAINBOW)
            edge = 1e3 * np.sqrt(torque / (2 * np.pi * 15.0))
            a.add_patch(plt.Circle((0, 0), edge, fill=False, ec="k", ls="--", lw=1.4))
            b.axvline(edge, color="k", ls="--", lw=1)
            b.text(edge - 0.6, 0.3, "from here on\nthe paste stands", fontsize=9, ha="right")
    a.set(aspect="equal", title="paste: the speed, dashed where it stands")
    a.axis("off")
    fig.colorbar(m, ax=a, label="speed (m/s)")
    b.set(xlabel="radius (mm)", ylabel="speed around the axis (m/s)", xlim=(50, 100), ylim=(-0.01, 0.52))
    b.grid(alpha=0.3)
    b.legend()
    fig.savefig(out, dpi=DPI)


def slip(out, folder):
    """Oil between a standing and a turning cylinder that slides along both:
    its speed for three slip lengths, and all against the exact ones."""
    from tools.check.sph_slip import exact

    fig, axes = plt.subplots(1, 4, figsize=(15.5, 4.3), layout="constrained", width_ratios=[1, 1, 1, 1.5])
    b = axes[3]
    q = np.linspace(0.05, 0.1, 101)
    for a, name, length, colour in zip(axes, ("a tenth", "one gap", "ten gaps"), (0.1, 1.0, 10.0), ("#d9480f", "#2b8a3e", "#1f6fd0")):
        x, liquid, v = read(frames(os.path.join(folder, name.replace(" ", "-")))[-1][1], "velocity")
        x, v = x[liquid], v[liquid]
        r = np.hypot(x[:, 0], x[:, 1])
        m = a.scatter(1e3 * x[:, 0], 1e3 * x[:, 1], c=np.linalg.norm(v, axis=1), s=7, lw=0, cmap=RAINBOW, vmin=0, vmax=0.5)
        a.add_patch(plt.Circle((0, 0), 50, fc="0.75", ec="k"))
        a.add_patch(plt.Circle((0, 0), 101.5, fill=False, ec="k", lw=1.2))
        a.text(0, 0, "turns at\n10 rad/s", ha="center", va="center", fontsize=9)
        text = {0.1: "a tenth of the gap", 1.0: "one gap", 10.0: "ten gaps"}[length]
        a.set(aspect="equal", title=f"slip length: {text}")
        a.axis("off")
        b.plot(1e3 * r, (x[:, 0] * v[:, 1] - x[:, 1] * v[:, 0]) / r, ".", ms=2.5, color=colour)
        b.plot([], [], "o", ms=5, color=colour, label=text)
        s, _, slid = exact(length)
        b.plot(1e3 * q, s / 0.1**2 * (2 * slid / 0.1 - 1) * q + s / q, "k-", lw=1.2, label="exact" if length == 10.0 else None)
    s = exact(0.0)[0]
    b.plot(1e3 * q, s / q - s / 0.1**2 * q, "k--", lw=1, label="without slip, exact")
    fig.colorbar(m, ax=axes[:3], label="speed (m/s)", shrink=0.85)
    b.set(xlabel="radius (mm)", ylabel="speed around the axis (m/s)", xlim=(50, 100), ylim=(-0.01, 0.52))
    b.grid(alpha=0.3)
    b.legend(fontsize=9)
    fig.savefig(out, dpi=DPI)


def slide(out, folder):
    """A block of stiff paste on a slope of 30 degrees with and without slip,
    coloured by where its particles were at the start, and its speed."""
    turn = np.radians(30)

    def down(x, y):
        return x * np.cos(turn) + y * np.sin(turn), y * np.cos(turn) - x * np.sin(turn)

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6), layout="constrained", width_ratios=[1.25, 1.25, 1])
    for a, name, text in zip(axes, ("block", "block-that-stays"), ("slides against a friction", "without slip: stays")):
        run = os.path.join(folder, name)
        files = frames(run)
        x0, liquid0, id0 = read(files[0][1], "particle_id")
        x, liquid, ids = read(files[-1][1], "particle_id")
        start = dict(zip(id0[liquid0], x0[liquid0][:, 0]))
        colour = [1e3 * start[i] for i in ids[liquid]]
        a.fill(*down(np.array([-15, 185, 185, -15]), np.array([0, 0, -8, -8])), color="0.75")
        a.plot(*down(np.array([0, 0, 80, 80]), np.array([0, 20, 20, 0])), "k--", lw=1.2, label="at the start")
        q = 1e3 * x[liquid]
        m = a.scatter(*down(q[:, 0], q[:, 1]), c=colour, s=15, lw=0, cmap=RAINBOW, vmin=0, vmax=80)
        a.set(aspect="equal", title=f"{text}, {files[-1][0]:.1f} s")
        a.axis("off")
        a.legend(loc="upper right", fontsize=9)
    fig.colorbar(m, ax=axes[:2], label="place along the block at the start (mm)", shrink=0.8)
    a = axes[2]
    d = table(os.path.join(folder, "block"))
    a.plot(d["time"][1:], d["slope_slip_speed"][1:], color="#1f6fd0", lw=2.2, label="speed along the wall, particles")
    a.plot(d["time"], 0.2 * (1 - np.exp(-d["time"] * 490.5 / 20.0)), "k-", lw=1.2, label="exact")
    a.axhline(0.2, color="k", ls="--", lw=1)
    a.text(0.395, 0.203, "weight = friction", ha="right", fontsize=9)
    a.set(xlabel="time (s)", ylabel="m/s", xlim=(0, d["time"][-1]), ylim=(0, 0.23))
    a.grid(alpha=0.3)
    a.legend(loc="lower right")
    fig.savefig(out, dpi=DPI)


def warm(out, run):
    """Thick oil between two cylinders, heated by its friction: a ring of the
    temperatures, and temperatures and speeds against the exact ones."""
    from tools.check.sph_heat import COLD, exact

    fig, (a, b, c) = plt.subplots(1, 3, figsize=(14.5, 4.6), layout="constrained", width_ratios=[1.15, 1, 1])
    path = frames(run)[-1][1]
    x, liquid, v = read(path, "velocity")
    t = read(path, "temperature")[2][liquid] - COLD
    x, v = x[liquid], v[liquid]
    _, q, warmth, speed = exact()
    m = a.scatter(1e3 * x[:, 0], 1e3 * x[:, 1], c=t, s=5, lw=0, cmap=RAINBOW)
    a.set(aspect="equal", title="how much warmer than the cylinders")
    a.axis("off")
    fig.colorbar(m, ax=a, label="K")
    r = np.hypot(x[:, 0], x[:, 1])
    u = (x[:, 0] * v[:, 1] - x[:, 1] * v[:, 0]) / r
    for axes, y, line, text in ((b, t, warmth - COLD, "temperature over 300 K (K)"), (c, u, speed, "speed around the axis (m/s)")):
        axes.plot(1e3 * r, y, ".", ms=2.5, color="#d9480f")
        axes.plot([], [], "o", ms=5, color="#d9480f", label="particles")
        axes.plot(1e3 * q, line, "k-", lw=1.4, label="exact")
        axes.set(xlabel="radius (mm)", ylabel=text, xlim=(50, 100))
        axes.grid(alpha=0.3)
    plain = 10.0 * (1 / q**2 - 100.0) / (400.0 - 100.0) * q
    c.plot(1e3 * q, plain, "--", color="0.45", lw=1.2, label="without the heat")
    b.legend()
    c.legend()
    fig.savefig(out, dpi=DPI)


def honey(out, run, hot=""):
    """Hot honey runs onto a cold plate: temperature and viscosity at three
    times, and the width of the pool over the time."""
    from matplotlib.colors import LogNorm

    end, last = frames(run)[-1]
    x, liquid, _ = read(last, "temperature")
    wide = 1.1e3 * np.abs(x[liquid, 0]).max()
    fig = plt.figure(figsize=(13.5, 8))
    grid = fig.add_gridspec(4, 2, height_ratios=[1, 1, 1, 1.3], hspace=0.45, wspace=0.16, left=0.06, right=0.98, top=0.95, bottom=0.06)
    for k, when in enumerate((1.0, 4.0, end)):
        time, path = nearest(run, when)
        x, liquid, t = read(path, "temperature")
        mu = read(path, "viscosity")[2][liquid]
        x, t = 1e3 * x[liquid], t[liquid] - 273.15
        for n, (c, norm) in enumerate(((t, plt.Normalize(5, 40)), (mu, LogNorm(3, 160)))):
            a = fig.add_subplot(grid[k, n])
            m = a.scatter(x[:, 0], x[:, 1], c=c, s=4, lw=0, cmap=RAINBOW + "_r" * n, norm=norm)
            a.axhspan(-1, 0, color="0.75")
            a.set(xlim=(-wide, wide), ylim=(-1, 10), aspect="equal", title=f"t = {time:.1f} s")
            if n:
                a.set_yticklabels([])
            else:
                a.set_ylabel("mm")
            fig.colorbar(m, ax=a, label=("temperature (°C)", "viscosity (Pa s)")[n], fraction=0.025, pad=0.02)
    a = fig.add_subplot(grid[3, :])
    for folder, colour, text in ((run, "#1f6fd0", "plate at 5 °C"), (hot, "#d9480f", "plate at 40 °C, as warm as the honey")):
        if folder:
            d = table(folder)
            a.plot(d["time"], 1e3 * (d["x_max"] - d["x_min"]), color=colour, lw=2, label=text)
    a.set(xlabel="time (s)", ylabel="width of the pool (mm)", xlim=(0, end), ylim=(0, None))
    a.grid(alpha=0.3)
    a.legend(loc="lower right")
    fig.savefig(out, dpi=DPI)


def seconds_of(run):
    """The summary of a run and the seconds of its steps by their parts."""
    with open(os.path.join(run, "result.json"), encoding="utf-8") as f:
        s = json.load(f)["summary"]
    t = s["seconds"]
    return s, {"lists": t["lists"], "rest": t["pairs"] + t["update"]}


def search(out, run, before=""):
    """The search for the neighbour lists of particles of several sizes
    (step 40, stage S10), on the gear in its oil bath: the particles at the
    teeth by their size; the search cells around one fine particle with their
    bins, those that the search still looks into and those whose particles it
    compares; and the seconds of the steps, with those of the run `before`
    of an older foehn. The cells are drawn as the solver lays them out for
    the default smoothing length of 1.3 spacings."""
    from matplotlib.patches import Circle, Patch, Rectangle

    time, path = frames(run)[-1]
    x, liquid, volume = read(path, "volume")
    size = np.cbrt(volume)
    h = 1.3 * size
    fine, coarse = h.min(), h.max()
    skin = 0.4 * fine
    cell = 2 * coarse + skin
    div = int(np.clip(cell / (2.4 * fine), 1, 4))
    bin_ = cell / div
    origin = x.min(axis=0) - 0.01 * cell
    # a fine particle of the oil under the teeth, in the middle of the gear
    want = np.array([0.02, -0.0835, 0.0])
    oil = np.flatnonzero(liquid & (size < 1.2 * size.min()))
    i = oil[np.argmin(np.linalg.norm(x[oil] - want, axis=1))]
    own = np.floor((x[i] - origin) / cell).astype(int)
    reach = h[i] + skin
    # the largest particle of every bin of the 27 cells
    idx = np.floor((x - origin) / bin_).astype(int) - (own - 1) * div
    near = np.all((idx >= 0) & (idx < 3 * div), axis=1)
    most = np.zeros((3 * div,) * 3)
    np.maximum.at(most, tuple(idx[near].T), h[near])
    low = origin + (own - 1) * cell
    edges = [low[d] + bin_ * np.arange(3 * div) for d in range(3)]
    off = [np.maximum(np.maximum(edges[d] - x[i, d], x[i, d] - edges[d] - bin_), 0.0) for d in range(3)]
    far = np.sqrt(off[0][:, None, None] ** 2 + off[1][None, :, None] ** 2 + off[2][None, None, :] ** 2)
    widest = most.max()
    tested = (off[0][:, None, None] < reach + widest) & (off[1][None, :, None] < reach + widest) & (off[2][None, None, :] < reach + widest)
    compared = tested & (most > 0) & (far < reach + most)
    layer = int(np.floor((x[i, 2] - low[2]) / bin_))

    fig = plt.figure(figsize=(12.5, 8.6), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=[1, 0.42], width_ratios=[1.25, 1])
    cut = np.abs(x[:, 2] - x[i, 2]) < 0.5 * size
    panels = (
        (grid[0, 0], (-0.03, -0.1), (0.045, -0.048), f"the teeth in the oil, t = {time * 1e3:.0f} ms: particles by their size"),
        (grid[0, 1], tuple(low[:2]), tuple(low[:2] + 3 * cell), f"the 27 search cells of one particle, each cut into {div}³ bins"),
    )
    axes = []
    for k, (place, lo, hi, name) in enumerate(panels):
        a = fig.add_subplot(place)
        width = (5.8 if k == 0 else 4.6) * 72 / (hi[0] - lo[0])  # points per metre
        here = cut & np.all((x[:, :2] > np.array(lo) - 0.004) & (x[:, :2] < np.array(hi) + 0.004), axis=1)
        wall = here & ~liquid
        a.scatter(x[wall, 0], x[wall, 1], s=(size[wall] * width) ** 2, lw=0, c="0.72")
        wet = here & liquid
        m = a.scatter(x[wet, 0], x[wet, 1], c=size[wet] * 1e3, s=(size[wet] * width) ** 2, lw=0, cmap=RAINBOW + "_r",
                      vmin=1e3 * size.min(), vmax=1e3 * size.max())
        a.set(aspect="equal", xlim=(lo[0], hi[0]), ylim=(lo[1], hi[1]), title=name)
        a.set_xticks([])
        a.set_yticks([])
        axes.append(a)
    a = axes[0]
    a.add_patch(Rectangle(low[:2], 3 * cell, 3 * cell, fill=False, ec="k", lw=1.2))
    a = axes[1]
    for cx in range(3 * div):
        for cy in range(3 * div):
            corner = (edges[0][cx], edges[1][cy])
            if compared[cx, cy, layer]:
                a.add_patch(Rectangle(corner, bin_, bin_, fc="none", ec="k", lw=1.6, zorder=4))
            elif not tested[cx, cy, layer]:
                a.add_patch(Rectangle(corner, bin_, bin_, fc="white", ec="0.6", lw=0.4, alpha=0.72, zorder=3))
            else:
                a.add_patch(Rectangle(corner, bin_, bin_, fc="none", ec="0.35", lw=0.6, ls=":", zorder=3))
    for c in range(4):
        a.axvline(low[0] + c * cell, color="k", lw=1.1, zorder=5)
        a.axhline(low[1] + c * cell, color="k", lw=1.1, zorder=5)
    a.add_patch(Circle(x[i, :2], reach + fine, fill=False, ec="k", lw=1.2, ls="--", zorder=6))
    a.plot(*x[i, :2], "k+", ms=12, mew=2, zorder=7)
    n = (3 * div) ** 3
    a.legend(handles=[
        Patch(fc="none", ec="k", lw=1.6, label=f"bins whose particles are compared: {int(compared.sum())} of {n}"),
        Patch(fc="none", ec="0.35", ls=":", label=f"bins still tested: {int(tested.sum())} of {n}"),
        Patch(fc="white", ec="0.6", alpha=0.72, label=f"bins left out now: {n - int(tested.sum())} of {n}"),
    ], loc="lower left", fontsize=8, framealpha=0.92).set_zorder(9)
    fig.colorbar(m, ax=axes, label="size of the particles (mm)", orientation="horizontal", fraction=0.035, pad=0.02)

    a = fig.add_subplot(grid[1, :])
    rows = [("now", *seconds_of(run))] + ([("before", *seconds_of(before))] if before else [])
    for k, (name, s, t) in enumerate(rows):
        a.barh(k, t["lists"], color="#d95f02", label="neighbour lists" if k == 0 else None)
        a.barh(k, t["rest"], left=t["lists"], color="#1f6fd0", label="pair sums and the rest of the steps" if k == 0 else None)
        total = t["lists"] + t["rest"]
        a.text(total, k, f"  {total:.1f} s, lists {t['lists']:.1f} s", va="center")
    a.set_yticks(range(len(rows)), [r[0] for r in rows])
    s = rows[0][1]
    a.set(xlabel=f"seconds of {s['steps']} steps with {s['particles'] + s['wall_particles']:,} particles ({s['device']})",
          xlim=(0, 1.3 * max(t["lists"] + t["rest"] for _, _, t in rows)), ylim=(-0.6, len(rows) - 0.4))
    a.legend(loc="lower right")
    a.grid(axis="x", alpha=0.3)
    fig.savefig(out, dpi=DPI)


def rows_of(run, name):
    path = os.path.join(run, name)
    if not os.path.exists(path):
        raise SystemExit(f"{run} has no {name}: the run had `[output] loads = false` or is older than the outputs of D612")
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f))


SHARES = (("push", "#d62728"), ("suction", "#1f6fd0"), ("friction", "#2ca02c"), ("surface", "#9467bd"))


def loads(out, run, wall=""):
    """What a wall feels: the pressure at its wet faces, its load in shares and its wetted share."""
    rows = rows_of(run, "sph_loads.csv")
    walls = list(dict.fromkeys(r["wall"] for r in rows))
    if wall and wall not in walls:
        raise SystemExit(f"{run} has no wall `{wall}`; it has {', '.join(walls)}")
    late = [r for r in rows if float(r["time"]) > 0.5 * float(rows[-1]["time"])]

    def size(w, axis):
        return sum(abs(float(r[f"{k}_{axis}"])) for r in late if r["wall"] == w for k, _ in SHARES)

    # the wall with faces that lead and trail and the largest load, and the largest component of its load
    moving = [w for w in walls if any(r["wall"] == w and r["face"] == "leading" for r in rows)] or walls
    wall = wall or max(moving, key=lambda w: max(size(w, a) for a in ("tx", "ty", "tz")))
    torque = max(("tx", "ty", "tz"), key=lambda a: size(wall, a))
    force = max(("fx", "fy", "fz"), key=lambda a: size(wall, a))
    axis = torque if size(wall, torque) > 0 else force
    unit = "N m" if axis[0] == "t" else "N"
    mine = [r for r in rows if r["wall"] == wall]
    times = np.array(sorted({float(r["time"]) for r in mine}))
    index = {t: k for k, t in enumerate(times)}
    groups = list(dict.fromkeys((r["part"], r["face"]) for r in mine))

    fig = plt.figure(figsize=(12.5, 7.6), layout="constrained")
    grid = fig.add_gridspec(2, 2, width_ratios=[1, 1.15], height_ratios=[1.5, 1])
    a = fig.add_subplot(grid[:, 0])
    time, path = frames(run)[-1]
    x, liquid, p, wet, at_wall = read(path, "pressure", "wetted", "wall_pressure")
    top = float(np.percentile(np.abs(np.concatenate([p[liquid], at_wall[wet > 0]])), 99)) or 1.0
    dry = ~liquid & (wet == 0)
    a.scatter(x[dry, 0], x[dry, 1], s=2.2, lw=0, c="0.78")
    m = a.scatter(x[liquid, 0], x[liquid, 1], c=p[liquid], s=3.0, lw=0, cmap=RAINBOW, vmin=-0.25 * top, vmax=top)
    wetted = ~liquid & (wet > 0)
    a.scatter(x[wetted, 0], x[wetted, 1], c=at_wall[wetted], s=9, lw=0.3, ec="k", cmap=RAINBOW, vmin=-0.25 * top, vmax=top)
    a.set(aspect="equal", title=f"t = {time:.2f} s: pressure of the liquid and at the wet faces of the walls\n(black rims: wet wall particles, grey: dry)")
    a.axis("off")
    fig.colorbar(m, ax=a, label="pressure (Pa)", orientation="horizontal", fraction=0.04, pad=0.02)

    a = fig.add_subplot(grid[0, 1])
    styles = {"leading": ("-", "lead"), "trailing": ("--", "trail"), "sliding": (":", "slide"), "still": ("-", "stand")}
    series = {}
    for r in mine:
        for kind, _ in SHARES:
            y = series.setdefault((kind, r["face"]), np.zeros(len(times)))
            y[index[float(r["time"])]] += float(r[f"{kind}_{axis}"])
    largest = max(np.abs(y).max() for y in series.values())
    for kind, colour in SHARES:
        for face, (line, verb) in styles.items():
            y = series.get((kind, face))
            # (the shares that matter: above a thousandth of the largest)
            if y is not None and np.abs(y).max() > 1e-3 * largest:
                a.plot(times, y, line, color=colour, lw=1.3, label=f"{kind}, faces that {verb}")
    a.plot(times, sum(series.values()), "-", color="k", lw=0.8, alpha=0.6, label="sum: the load of sph.csv")
    a.axhline(0, color="0.5", lw=0.6)
    a.set(ylabel=f"{'torque about the pivot' if axis[0] == 't' else 'force'} {axis[1]} of wall `{wall}` ({unit}{'/m' if np.ptp(x[:, 2]) == 0 else ''})",
          title=f"what the wall `{wall}` feels, in shares")
    a.grid(alpha=0.3)
    a.legend(fontsize=7.5, ncols=2)

    a = fig.add_subplot(grid[1, 1])
    for part, face in groups:
        y = np.full(len(times), np.nan)
        for r in mine:
            if (r["part"], r["face"]) == (part, face) and float(r["area"]) > 0:
                y[index[float(r["time"])]] = float(r["wetted"])
        a.plot(times, y, lw=1.2, label=f"{part}, {face}")
    a.set(xlabel="time (s)", ylabel="wetted share of the area", ylim=(-0.03, 1.03))
    a.grid(alpha=0.3)
    a.legend(fontsize=7.5, ncols=2)
    fig.savefig(out, dpi=DPI)


def spaces(out, run):
    """The empty spaces: the liquid beside closed regions at three times, and the volumes."""
    gaps = rows_of(run, "sph_gaps.csv")
    d = {k: np.array([float(r[k]) for r in gaps]) for k in gaps[0]}
    files = frames(run)
    # the start, the last time with the largest closed volume after it, and the end
    late = max(files[1:-1] or files, key=lambda f: float(np.interp(f[0], d["time"], d["closed_volume"])) + 1e-9 * f[0])
    chosen = [files[0], late if late not in (files[0], files[-1]) else files[len(files) // 2], files[-1]]
    fig = plt.figure(figsize=(12.5, 6.4), layout="constrained")
    grid = fig.add_gridspec(2, 3, height_ratios=[1, 1.15])
    axes = []
    top = None
    for k, (time, path) in enumerate(chosen):
        a = fig.add_subplot(grid[0, k])
        x, liquid, p, region = read(path, "pressure", "region")
        top = top or float(np.percentile(p[liquid], 99)) or 1.0
        wall = ~liquid
        a.scatter(x[wall, 0], x[wall, 1], s=1.2, lw=0, c="0.72")
        m = a.scatter(x[liquid, 0], x[liquid, 1], c=p[liquid], s=2.4, lw=0, cmap=RAINBOW, vmin=0, vmax=top)
        closed = liquid & (region == 2)
        a.scatter(x[closed, 0], x[closed, 1], s=5, lw=0, c="#e600e6")
        row = int(np.argmin(np.abs(d["time"] - time)))
        a.set(aspect="equal", title=f"t = {time:.2f} s: {int(d['open_regions'][row])} open, {int(d['closed_regions'][row])} closed")
        a.axis("off")
        axes.append(a)
    fig.colorbar(m, ax=axes, label="pressure (Pa); magenta: liquid beside an empty space that is closed off from the air", orientation="horizontal", fraction=0.05, pad=0.03)
    flat = "m²" if np.ptp(x[:, 2]) == 0 else "m³"
    a = fig.add_subplot(grid[1, :2])
    a.plot(d["time"], d["open_volume"], "-", color="#1f6fd0", label="open to the air")
    a.plot(d["time"], d["closed_volume"], "-", color="#e600e6", label="closed off from the air")
    a.plot(d["time"], d["occupied_volume"], "-", color="#2ca02c", label="space the liquid takes up")
    a.plot(d["time"], d["liquid_volume"], "k--", lw=0.9, label="volume of the liquid")
    a.set(xlabel="time (s)", ylabel=f"volume ({flat})", title=f"the empty spaces on cells of {1e3 * d['cell'][0]:g} mm")
    a.grid(alpha=0.3)
    a.legend(fontsize=8)
    a = fig.add_subplot(grid[1, 2])
    a.step(d["time"], d["closed_regions"], where="post", color="#e600e6")
    a.set(xlabel="time (s)", ylabel="closed regions", title="how many closed regions")
    a.grid(alpha=0.3)
    fig.savefig(out, dpi=DPI)


def budget(out, run, kept=""):
    """The angular momentum budget of the liquid: its terms, and what is left over."""
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.8), layout="constrained")
    runs = [(run, "the forms of the case", "#d62728")] + ([(kept, "forms that keep the angular momentum", "#1f6fd0")] if kept else [])
    scale = None
    for k, (folder, name, colour) in enumerate(runs):
        rows = [r for r in rows_of(folder, "sph_budget.csv") if r["rest"]]
        d = {key: np.array([float(r[key]) for r in rows]) for key in rows[0]}
        if k == 0:
            a = axes[0]
            a.plot(d["time"], d["rate"], "-", color="k", lw=1.4, label="rate of the angular momentum")
            a.plot(d["time"], d["walls"], "--", color="#1f6fd0", lw=1.2, label="torque of the walls on the liquid")
            if np.abs(d["weight"]).max() > 0:
                a.plot(d["time"], d["weight"], "-.", color="#2ca02c", lw=1.2, label="torque of the weight")
            a.plot(d["time"], d["rest"], "-", color="#d62728", lw=1.2, label="rest: what no wall and no weight gave")
            a.set(xlabel="time (s)", ylabel="torque about the axis (N m, per metre in 2D)", title="angular momentum budget of the liquid")
            a.grid(alpha=0.3)
            a.legend(fontsize=8)
            # the largest torque that the walls pass on
            loads_ = rows_of(folder, "sph_loads.csv")
            by = {}
            for r in loads_:
                to = by.setdefault((r["step"], r["wall"]), [0.0, 0.0, 0.0])
                for n, ax in enumerate(("tx", "ty", "tz")):
                    to[n] += sum(float(r[f"{kind}_{ax}"]) for kind, _ in SHARES)
            scale = max(max(abs(v) for v in t) for t in by.values()) or 1.0
        axes[1].semilogy(d["time"], np.maximum(np.abs(d["rest"]) / scale, 1e-16), "-", color=colour, lw=1.2, label=name)
    a = axes[1]
    a.axhline(0.01, color="0.4", lw=0.8, ls=":")
    a.set(xlabel="time (s)", ylabel="rest over the largest torque on a wall", title="what is left over")
    a.grid(alpha=0.3, which="both")
    a.legend(fontsize=8)
    fig.savefig(out, dpi=DPI)


if __name__ == "__main__":
    pictures = {"loads": loads, "spaces": spaces, "budget": budget, "column": column, "drum": drum, "fine": fine, "cylinders": cylinders, "block": block,
                "gear": gear, "rig": rig, "sizes": sizes, "fzg": fzg, "disc": disc, "torques": torques, "pool": pool,
                "sloshing": sloshing, "layers": layers, "wave": wave, "air": air, "swing": swing, "wetting": wetting,
                "jet": jet, "pour": pour, "heap": heap, "laws": laws, "slip": slip, "slide": slide, "warm": warm, "honey": honey, "search": search, "heavy": heavy, "shaken": shaken, "contact": contact}
    if len(sys.argv) < 4 or sys.argv[1] not in pictures:
        raise SystemExit(__doc__)
    most = {"disc": 5, "wave": 5, "honey": 5, "air": 5, "swing": 5, "search": 5, "shaken": 6, "heavy": 6, "loads": 5, "budget": 5}.get(sys.argv[1], 4)
    if len(sys.argv) > most and sys.argv[1] not in ("wetting", "contact") or sys.argv[1] == "shaken" and len(sys.argv) < 5:
        raise SystemExit(__doc__)
    pictures[sys.argv[1]](*sys.argv[2:])
