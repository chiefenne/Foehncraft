"""Bubbly pipe flow of the two-fluid model (L3 stage MP3; gallery and recipe
of the MP3 pull request).

pipe: two_fluid_pipe.png, the gas fraction α_g along the pipe for j_G =
0.1 and 0.4 m/s (axis to wall, mirrored to show the whole pipe, the
radius stretched), and the radial profiles at L/D = 35 against the
measurements of Wang et al. (1987).

    pip install matplotlib h5py numpy
    target/release/foehn flow examples/cases/flow/bubbly_pipe_wang_jg01.toml --out output/bubbly_pipe/jg01
    target/release/foehn flow examples/cases/flow/bubbly_pipe_wang_jg04.toml --out output/bubbly_pipe/jg04
    python3 -m tools.plot.two_fluid pipe OUT_DIR output/bubbly_pipe

phases: two_fluid_<run>.png (stage MP5), the fraction of each of two
dispersed phases along the pipe and their radial profiles at L/D = 35, with
the total and the measurements of Wang et al. (1987, 3 mm bubbles at j_G =
0.4 m/s) for reference. The lift of Tomiyama et al. pushes bubbles below
about 5.8 mm to the wall and larger ones to the core.

    target/release/foehn flow examples/cases/flow/bubbly_pipe_two_sizes.toml --out output/bubbly_pipe/two_sizes
    python3 -m tools.plot.two_fluid phases OUT_DIR output/bubbly_pipe/two_sizes "small=3 mm bubbles" "large=7 mm bubbles"
    target/release/foehn flow examples/cases/flow/bubbly_pipe_air_steam.toml --out output/bubbly_pipe/air_steam
    python3 -m tools.plot.two_fluid phases OUT_DIR output/bubbly_pipe/air_steam "air=air bubbles, 3 mm" "steam=steam bubbles, 7 mm"

boiling: boiling_pipe.png (stage MP4), the void fraction and the liquid
temperature along the heated Bartolomei tube of one case (axis to wall,
mirrored, the radius stretched) and the cross-section averaged void over
the equilibrium quality of every case run, against Bartolomei et al.
(1982).

    target/release/foehn flow examples/cases/flow/boiling_pipe_bartolomei_b12.toml --out output/boiling_pipe/b12
    (likewise b5, b7, b11, b13)
    python3 -m tools.plot.two_fluid boiling OUT_DIR output/boiling_pipe b12

settling: two_fluid_settling.png (stage MP5e), the oil fraction and the
share of the water as the continuous phase in the oil and water settling
box after 10 s, the oil fraction of the same box without the blending and
the oil fraction on the centre line of both runs.

    target/release/foehn flow examples/cases/flow/two_fluid_oil_water_settling.toml --out output/two_fluid_settling/blended
    (the same case without its [two_fluid.blending] table, --out output/two_fluid_settling/plain)
    python3 -m tools.plot.two_fluid settling OUT_DIR output/two_fluid_settling/blended output/two_fluid_settling/plain

blended: two_fluid_<run>.png (stage MP5e), the water, air and steam
pipe with virtual mass and the blending: the steam fraction and the
water's weight as the continuous phase at the end of the run, and the
largest steam fraction and the volume of water drops over time.

    target/release/foehn flow examples/cases/flow/bubbly_pipe_air_steam_blended.toml --out output/bubbly_pipe/air_steam_blended
    python3 -m tools.plot.two_fluid blended OUT_DIR output/bubbly_pipe/air_steam_blended

layers: two_fluid_layers.png (D555), the speed of the mixture in the oil
and water settling box after 30 s with the pressure force of the faces
and of the cells on one logarithmic scale, and its largest value over
time.

    target/release/foehn flow examples/cases/flow/two_fluid_oil_water_layers.toml --out output/two_fluid_layers/settling
    target/release/foehn flow examples/cases/flow/two_fluid_oil_water_layers.toml --out output/two_fluid_layers/settling_cell --set two_fluid.pressure_force=cell
    python3 -m tools.plot.two_fluid layers OUT_DIR output/two_fluid_layers/settling output/two_fluid_layers/settling_cell

sloshing: two_fluid_sloshing.png (D555), the speed of the mixture and the
water surface of air over water in a closed box at four times of the
first swing, and the tilt of the surface over time against linear theory.

    target/release/foehn flow examples/cases/flow/two_fluid_sloshing_layers.toml --out output/two_fluid_layers/sloshing
    python3 -m tools.plot.two_fluid sloshing OUT_DIR output/two_fluid_layers/sloshing

turbulence: two_fluid_turbulence.png and two_fluid_turbulence_fields.png
(stage MP5b), the Wang et al. pipes with the turbulence of the phases
(the sources of Ma et al. 2017 in the water's k and ω, an own k and ω for
the air) against the same pipes without it: the void along the pipe and
the profiles at L/D = 35 against the measurements, then the water's k,
the bubbles' source of turbulence and the air's k of the run at j_G =
0.4 m/s with the profiles of k at L/D = 35.

    target/release/foehn flow examples/cases/flow/bubbly_pipe_wang_jg01.toml --out output/bubbly_pipe/jg01
    target/release/foehn flow examples/cases/flow/bubbly_pipe_wang_jg04.toml --out output/bubbly_pipe/jg04
    target/release/foehn flow examples/cases/flow/bubbly_pipe_wang_jg01_bit.toml --out output/bubbly_pipe/jg01_bit
    target/release/foehn flow examples/cases/flow/bubbly_pipe_wang_jg04_bit.toml --out output/bubbly_pipe/jg04_bit
    python3 -m tools.plot.two_fluid turbulence OUT_DIR output/bubbly_pipe
swirl: two_fluid_false_swirl.png, the velocity of the steam around the axis
of the air and steam pipe, before and after the fix of the faces of closed
planes (BEFORE from a build of the commit before it).

    python3 -m tools.plot.two_fluid swirl OUT_DIR BEFORE output/bubbly_pipe/air_steam
energy: two_fluid_energy.png and two_fluid_flashing.png (stage MP5c). The
first: the gas fraction, the air density and the gas volume flux along the
5 m expanding column (height to the right, the width stretched), and the
profiles of the gas volume flux and mass flux over the height against the
ideal gas law. The second: the heat exchange of air at 350 K in water at
300 K against the exact decay, and the flashing of superheated water at
10 bar to its saturation temperature with the steam made and the heat
balance.

    target/release/foehn flow examples/cases/flow/two_fluid_expanding_column.toml --out output/two_fluid_energy/column
    target/release/foehn flow examples/cases/flow/two_fluid_heat_relaxation.toml --out output/two_fluid_energy/relaxation
    target/release/foehn flow examples/cases/flow/two_fluid_flashing_box.toml --out output/two_fluid_energy/flashing
    python3 -m tools.plot.two_fluid energy OUT_DIR output/two_fluid_energy
cavitation: two_fluid_cavitation.png and two_fluid_cavitation_box.png
(step 36, stage CV1). The first: the vapour fraction, the pressure above
the vapour pressure and the liquid speed around the cavitating slot, and
the pressure along the symmetry line at both outlet pressures. The
second: the bubble diameter of the box opened below the vapour pressure
against the growth of Rayleigh and Plesset, and the vapour and bubbles in
the box.

    target/release/foehn flow examples/cases/flow/two_fluid_cavitation_box.toml --out output/two_fluid_cavitation/box
    target/release/foehn flow examples/cases/flow/two_fluid_cavitation_orifice.toml --out output/two_fluid_cavitation/orifice
    target/release/foehn flow examples/cases/flow/two_fluid_cavitation_orifice.toml --out output/two_fluid_cavitation/orifice_8kpa --set boundary.xmax.pressure=8000.0 --set initial.pressure=8000.0 --set time.steps=2000
    python3 -m tools.plot.two_fluid cavitation OUT_DIR output/two_fluid_cavitation
venturi: two_fluid_venturi.png and two_fluid_venturi_profiles.png (step
36, stage CV2). The first: the time-mean and the last vapour fraction, the
pressure above the vapour pressure and the liquid speed in the throat and
the diverging cone of the Delft venturi (mirrored about the axis). The
second: the time-mean void profiles at the six stations against the X-ray
measurements of Jahangir et al. (2019), from
examples/studies/venturi_delft/compare.py.

    target/release/foehn flow examples/cases/flow/two_fluid_cavitation_venturi.toml --out output/two_fluid_cavitation/venturi
    python3 -m tools.plot.two_fluid venturi OUT_DIR output/two_fluid_cavitation/venturi [FROM_SECONDS [SIGMA]]

ogive: two_fluid_hord_ogive.png and two_fluid_hord_ogive_wall.png (step
36, stage CV2b). Liquid nitrogen at 83 K on Hord's quarter-caliber ogive
(run 312D): the time-mean vapour fraction and liquid temperature, the
pressure above the vapour pressure and the speed around the nose and the
cavity, then the wall pressure and temperature against the measurement,
from examples/studies/hord_ogive/compare.py.

    python3 examples/meshes/hord_ogive.py examples/meshes/hord_ogive.su2
    target/release/foehn flow examples/cases/flow/two_fluid_cavitation_hord_ogive.toml --out output/two_fluid_cavitation/ogive
    python3 -m tools.plot.two_fluid ogive OUT_DIR output/two_fluid_cavitation/ogive [FROM_SECONDS] [RUN]

RUN is the measured run (312D by default; 312B, 312C in nitrogen, 349B in
parahydrogen with examples/cases/flow/two_fluid_cavitation_hord_ogive_hydrogen.toml).

With SIGMA 0.4 (the bubbly shock, CV2b: the outlet at 39808 Pa) the
pictures are two_fluid_venturi_s040.png and _s040_profiles.png, over the
cone to 90 mm with the stations of that data set.

(RUN may be several folders separated by commas: a run and its
continuations from restart.h5.)
"""
import csv
import glob
import os
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.plot.colormaps import RAINBOW

RADIUS = 0.028575
DIAMETER = 2.0 * RADIUS
DATA = os.path.join(
    os.path.dirname(__file__), "..", "..", "examples", "studies", "bubbly_pipe", "data", "wang1987_void.csv"
)
RUNS = (("jg01", 0.1), ("jg04", 0.4))


def cells(path):
    """Cell centres (x, r) and the cell fields, in the original cell order."""
    with h5py.File(path, "r") as f:
        g = f["VTKHDF/internal"] if "internal" in f["VTKHDF"] else f["VTKHDF"]
        pts = g["Points"][:]
        conn = g["Connectivity"][:]
        offs = g["Offsets"][:]
        data = {k: g["CellData"][k][:] for k in g["CellData"]}
    # hexahedra and the prisms at the axis of the wedge
    n = np.diff(offs)
    c = np.add.reduceat(pts[conn], offs[:-1], axis=0) / n[:, None]
    order = np.argsort(data["OriginalCellIds"]) if "OriginalCellIds" in data else np.arange(len(c))
    r = np.hypot(c[:, 1], c[:, 2])
    return c[order, 0], r[order], {k: v[order] for k, v in data.items()}


def need(d, name, path):
    if name not in d:
        have = ", ".join(sorted(d))
        raise SystemExit(f"{path} has no cell field `{name}`; it has {have}")
    return d[name]


def line(path):
    with open(path) as f:
        rows = [r for r in f if not r.startswith("#")]
    rd = list(csv.DictReader(rows))
    if not rd or "alpha_gas" not in rd[0]:
        have = ", ".join(rd[0].keys()) if rd else "nothing"
        raise SystemExit(f"{path} has no column `alpha_gas`; it has {have}")
    return np.array([float(r["y"]) for r in rd]), np.array([float(r["alpha_gas"]) for r in rd])


def measured():
    out = {}
    with open(DATA) as f:
        rows = [r for r in f if not r.startswith("#")]
    for r in csv.DictReader(rows):
        out.setdefault(float(r["jg"]), []).append((float(r["r_over_R"]), float(r["alpha"])))
    return out


def pipe(out_dir, base):
    data = measured()
    fig = plt.figure(figsize=(14.0, 6.8))
    gs = fig.add_gridspec(2, 2, width_ratios=[2.3, 1.0], hspace=0.35, wspace=0.18)
    colours = {0.1: "#1f6fb4", 0.4: "#d1495b"}
    axp = fig.add_subplot(gs[:, 1])
    for row, (key, jg) in enumerate(RUNS):
        run = os.path.join(base, key)
        fpath = os.path.join(run, "fields.vtkhdf")
        x, r, d = cells(fpath)
        a = need(d, "volume_fraction", fpath)
        xs, rs = np.unique(np.round(x, 9)), np.unique(np.round(r, 9))
        nx, nr = len(xs), len(rs)
        A = a.reshape(nr, nx)
        ax = fig.add_subplot(gs[row, 0])
        # mirrored about the axis: the whole pipe, the radius stretched
        rr = np.concatenate([-rs[::-1], rs]) / RADIUS
        AA = np.concatenate([A[::-1], A])
        vmax = max(0.05, float(np.quantile(a, 0.995)))
        m = ax.pcolormesh(xs / DIAMETER, rr, AA, cmap=RAINBOW, vmin=0.0, vmax=vmax, shading="nearest")
        ax.axvline(35.0, color="white", lw=1.0, ls="--")
        ax.set_ylabel("r/R")
        ax.set_title(f"gas fraction, $j_G$ = {jg} m/s, $j_L$ = 1.08 m/s (radius stretched)", fontsize=10)
        if row == 1:
            ax.set_xlabel("x/D (flow upwards, gas enters uniform at x = 0)")
        fig.colorbar(m, ax=ax, pad=0.01, label="α_g")
        lp = os.path.join(run, "line_ld35.csv")
        y, al = line(lp)
        axp.plot(y / RADIUS, al, color=colours[jg], lw=2.2, label=f"Foehncraft, $j_G$ = {jg} m/s")
        px, py = zip(*data[jg])
        axp.plot(px, py, "o", color=colours[jg], mfc="white", mew=1.6, label=f"Wang et al. 1987, $j_G$ = {jg} m/s")
    axp.set_xlim(0.0, 1.0)
    axp.set_ylim(bottom=0.0)
    axp.set_xlabel("r/R")
    axp.set_ylabel("void fraction α_g at L/D = 35")
    axp.grid(alpha=0.3)
    axp.legend(fontsize=8, frameon=False, loc="upper left")
    out = os.path.join(out_dir, "two_fluid_pipe.png")
    fig.savefig(out, dpi=110, bbox_inches="tight")
    print(f"wrote {out}")


def phases(out_dir, run, groups):
    data = measured()
    fpath = os.path.join(run, "fields.vtkhdf")
    x, r, d = cells(fpath)
    xs, rs = np.unique(np.round(x, 9)), np.unique(np.round(r, 9))
    nx, nr = len(xs), len(rs)
    rr = np.concatenate([-rs[::-1], rs]) / RADIUS
    fig = plt.figure(figsize=(14.0, 6.8))
    gs = fig.add_gridspec(2, 2, width_ratios=[2.3, 1.0], hspace=0.35, wspace=0.18)
    colours = dict(zip((k for k, _ in groups), ("#1f6fb4", "#d1495b")))
    for row, (key, label) in enumerate(groups):
        a = need(d, f"alpha_{key}", fpath)
        A = a.reshape(nr, nx)
        ax = fig.add_subplot(gs[row, 0])
        AA = np.concatenate([A[::-1], A])
        m = ax.pcolormesh(xs / DIAMETER, rr, AA, cmap=RAINBOW, vmin=0.0, vmax=float(np.quantile(a, 0.995)), shading="nearest")
        ax.axvline(35.0, color="white", lw=1.0, ls="--")
        ax.set_ylabel("r/R")
        ax.set_title(f"gas fraction of the {label} (radius stretched)", fontsize=10)
        if row == 1:
            ax.set_xlabel("x/D (flow upwards, gas enters uniform at x = 0)")
        fig.colorbar(m, ax=ax, pad=0.01, label=f"α ({key})")
    axp = fig.add_subplot(gs[:, 1])
    path = os.path.join(run, "line_ld35.csv")
    with open(path) as f:
        rd = list(csv.DictReader(r_ for r_ in f if not r_.startswith("#")))
    y = np.array([float(q["y"]) for q in rd]) / RADIUS
    for key, label in groups:
        axp.plot(y, [float(q[f"alpha_{key}"]) for q in rd], color=colours[key], lw=2.2, label=label)
    axp.plot(y, [float(q["alpha_gas"]) for q in rd], color="black", lw=2.2, label="total")
    px, py = zip(*data[0.4])
    axp.plot(px, py, "o", color="black", mfc="white", mew=1.6, label="Wang et al. 1987, 3 mm, total")
    axp.set_xlim(0.0, 1.0)
    axp.set_ylim(bottom=0.0)
    axp.set_xlabel("r/R")
    axp.set_ylabel("void fraction at L/D = 35")
    axp.grid(alpha=0.3)
    axp.legend(fontsize=8, frameon=False, loc="upper left")
    out = os.path.join(out_dir, f"two_fluid_{os.path.basename(os.path.normpath(run))}.png")
    fig.savefig(out, dpi=110, bbox_inches="tight")
    print(f"wrote {out}")


def swirl(out_dir, before, after):
    fig, axes = plt.subplots(2, 2, figsize=(14.0, 6.2), layout="constrained")
    names = (("steam_velocity_z", "steam velocity around the axis (mm/s)", 1e3, "RdBu_r"),
             ("alpha_steam", "steam fraction", 1.0, RAINBOW))
    for col, (name, label, scale, cmap) in enumerate(names):
        maps = []
        for run in (before, after):
            fpath = os.path.join(run, "fields.vtkhdf")
            x, r, d = cells(fpath)
            xs, rs = np.unique(np.round(x, 9)), np.unique(np.round(r, 9))
            maps.append(need(d, name, fpath).reshape(len(rs), len(xs)) * scale)
        top = float(np.quantile(np.abs(maps[0]), 0.995))
        for row, (v, title) in enumerate(zip(maps, ("before", "after"))):
            ax = axes[row][col]
            m = ax.pcolormesh(xs / DIAMETER, rs / RADIUS, v, cmap=cmap, shading="nearest",
                              vmin=-top if col == 0 else 0.0, vmax=top)
            ax.set_title(f"{title}: {label}, largest {np.abs(v).max():.2g}", fontsize=10)
            ax.set_ylabel("r/R (stretched)")
        axes[1][col].set_xlabel("x/D (flow upwards, gas enters uniform at x = 0)")
        fig.colorbar(m, ax=axes[:, col], pad=0.01)
    out = os.path.join(out_dir, "two_fluid_false_swirl.png")
    fig.savefig(out, dpi=100)
    print(f"wrote {out}")


def boiling(out_dir, base, show):
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "examples", "studies", "boiling_pipe"))
    import compare

    radius = 0.006
    fpath = os.path.join(base, show, "fields.vtkhdf")
    x, r, d = cells(fpath)
    xs, rs = np.unique(np.round(x, 9)), np.unique(np.round(r, 9))
    nx, nr = len(xs), len(rs)
    rr = np.concatenate([-rs[::-1], rs]) / radius
    fig = plt.figure(figsize=(14.0, 6.4))
    gs = fig.add_gridspec(2, 2, width_ratios=[2.3, 1.0], hspace=0.38, wspace=0.18)
    p = compare.CASES[show]
    t_sat = p[4]
    for row, (name, label, cmap) in enumerate(
        (
            ("volume_fraction", "vapour fraction α_g", RAINBOW),
            ("liquid_temperature", "liquid temperature − T_sat (K)", RAINBOW),
        )
    ):
        v = need(d, name, fpath)
        V = v.reshape(nr, nx)
        if name == "liquid_temperature":
            V = V - t_sat
            kw = dict(vmin=float(V.min()), vmax=float(V.max()))
        else:
            kw = dict(vmin=0.0, vmax=max(0.05, float(np.quantile(v, 0.995))))
        ax = fig.add_subplot(gs[row, 0])
        m = ax.pcolormesh(xs, rr, np.concatenate([V[::-1], V]), cmap=cmap, shading="nearest", **kw)
        ax.set_ylabel("r/R")
        ax.set_title(
            f"{show.upper()}: {label}; {p[0] / 1e6:.2f} MPa, G {p[1]:.0f} kg/(m² s), q {p[2] / 1e6:.2f} MW/m² "
            "(radius stretched)",
            fontsize=10,
        )
        if row == 1:
            ax.set_xlabel("x (m), water flows upwards, heated wall at r/R = ±1")
        fig.colorbar(m, ax=ax, pad=0.01)
    axv = fig.add_subplot(gs[:, 1])
    data = compare.read_data()
    colours = ["#d62728", "#1f77b4", "#2ca02c", "#9467bd", "#ff7f0e", "#17becf"]
    for col, case in zip(colours, compare.CASES):
        run = os.path.join(base, case, "fields.vtkhdf")
        if not os.path.exists(run):
            continue
        st = compare.averaged(run)
        xe = [compare.quality(case, xv) for xv, _ in st]
        al = [av for _, av in st]
        axv.plot(xe, al, color=col, lw=2.0, label=f"Foehncraft {case.upper()}")
        pts = data.get(case, [])
        axv.plot([q for q, _ in pts], [a for _, a in pts], "o", color=col, mfc="white", mew=1.4, ms=4.5,
                 label=f"Bartolomei {case.upper()}")
    axv.set_xlim(-0.2, 0.1)
    axv.set_ylim(-0.02, 0.65)
    axv.set_xlabel("equilibrium quality $x_e$")
    axv.set_ylabel("cross-section averaged void fraction")
    axv.grid(alpha=0.3)
    axv.legend(fontsize=7.5, frameon=False, loc="upper left", ncol=2)
    out = os.path.join(out_dir, "boiling_pipe.png")
    fig.savefig(out, dpi=110, bbox_inches="tight")
    print(f"wrote {out}")


def plane(path):
    """Cell centres (x, y) and the cell fields of a run on a plane mesh, in the original cell order."""
    with h5py.File(path, "r") as f:
        g = f["VTKHDF/internal"] if "internal" in f["VTKHDF"] else f["VTKHDF"]
        pts = g["Points"][:]
        conn = g["Connectivity"][:]
        offs = g["Offsets"][:]
        data = {k: g["CellData"][k][:] for k in g["CellData"]}
    c = np.add.reduceat(pts[conn], offs[:-1], axis=0) / np.diff(offs)[:, None]
    order = np.argsort(data["OriginalCellIds"]) if "OriginalCellIds" in data else np.arange(len(c))
    return c[order, 0], c[order, 1], {k: v[order] for k, v in data.items()}


def grid(x, y, v):
    """The cell values of a structured plane mesh as an array (rows along y)."""
    xs, ys = np.unique(np.round(x, 9)), np.unique(np.round(y, 9))
    out = np.full((len(ys), len(xs)), np.nan)
    out[np.searchsorted(ys, np.round(y, 9)), np.searchsorted(xs, np.round(x, 9))] = v
    return xs, ys, out


def settling(out_dir, blended, plain):
    fig = plt.figure(figsize=(12.0, 7.0))
    gs = fig.add_gridspec(1, 4, width_ratios=[1.0, 1.0, 1.0, 1.6], wspace=0.3)
    fb = os.path.join(blended, "fields.vtkhdf")
    fp = os.path.join(plain, "fields.vtkhdf")
    x, y, d = plane(fb)
    xp, yp, dp = plane(fp)
    panels = (
        (x, y, need(d, "volume_fraction", fb), "oil fraction,\nblended", "α oil", RAINBOW),
        (x, y, need(d, "liquid_continuous_share", fb), "water as the\ncontinuous phase", "share of water", RAINBOW),
        (xp, yp, need(dp, "volume_fraction", fp), "oil fraction,\nnot blended", "α oil", RAINBOW),
    )
    for i, (px, py, v, title, label, cmap) in enumerate(panels):
        ax = fig.add_subplot(gs[0, i])
        xs, ys, V = grid(px, py, v)
        m = ax.pcolormesh(1e3 * xs, 1e3 * ys, V, cmap=cmap, vmin=0.0, vmax=1.0, shading="nearest")
        ax.set_aspect("equal")
        ax.set_title(title, fontsize=10)
        if i == 0:
            ax.set_ylabel("height (mm)")
        fig.colorbar(m, ax=ax, orientation="horizontal", pad=0.1, fraction=0.05, label=label)
    axp = fig.add_subplot(gs[0, 3])
    for run, colour, name in ((blended, "#1f6fb4", "blended"), (plain, "#d1495b", "not blended")):
        h, a = line(os.path.join(run, "line_centre.csv"))
        axp.plot(a, 1e3 * h, color=colour, lw=2.2, label=name)
    axp.axhline(50.0, color="black", lw=1.0, ls="--", label="half the height")
    axp.set_xlim(0.0, 1.0)
    axp.set_ylim(0.0, 100.0)
    axp.set_xlabel("oil fraction on the centre line")
    axp.set_ylabel("height (mm)")
    axp.grid(alpha=0.3)
    axp.legend(fontsize=8, frameon=False, loc="lower right")
    fig.suptitle("oil and water separating in a closed box (40 x 100 mm), 10 s after a 50/50 mix", fontsize=11)
    out = os.path.join(out_dir, "two_fluid_settling.png")
    fig.savefig(out, dpi=110, bbox_inches="tight")
    print(f"wrote {out}")


def mixture(path):
    """Cell centres, the dispersed fraction and the mixture velocity α u_gas + (1 − α) u of a run."""
    x, y, d = plane(path)
    a = need(d, "volume_fraction", path)
    u, v = (
        (1.0 - a) * need(d, "velocity_" + c, path) + a * need(d, "gas_velocity_" + c, path) for c in "xy"
    )
    return x, y, a, u, v


def snapshots(run, dt):
    """(time, file) of the field files of a run, in time order."""
    files = sorted(glob.glob(os.path.join(run, "fields_[0-9]*.vtkhdf")))
    if not files:
        raise SystemExit(f"{run} holds no fields_NNNNNN.vtkhdf: set [output] fields_every")
    return [(dt * int(os.path.basename(f)[7:-7]), f) for f in files]


def layers(out_dir, face, cell):
    fig = plt.figure(figsize=(12.0, 6.4))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.0, 1.9], wspace=0.3)
    norm = matplotlib.colors.LogNorm(1e-5, 1e-1)
    runs = ((face, "force of the faces", "#1f6fb4"), (cell, "force of the cells", "#d1495b"))
    axp = fig.add_subplot(gs[0, 2])
    for i, (run, name, colour) in enumerate(runs):
        ax = fig.add_subplot(gs[0, i])
        history = []
        for t, f in snapshots(run, 1e-2):
            x, y, a, u, v = mixture(f)
            history.append((t, np.hypot(u, v).max()))
        xs, ys, S = grid(x, y, np.hypot(u, v))
        A, U, V = (grid(x, y, q)[2] for q in (a, u, v))
        m = ax.pcolormesh(1e3 * xs, 1e3 * ys, np.maximum(S, 1e-5), cmap=RAINBOW, norm=norm, shading="nearest")
        ax.contour(1e3 * xs, 1e3 * ys, A, levels=[0.5], colors="black", linewidths=1.6)
        n = np.maximum(S, 1e-12)
        ax.quiver(1e3 * xs, 1e3 * ys, U / n, V / n, color="white", scale=22, width=0.005)
        ax.set_aspect("equal")
        ax.set_title(f"{name}\nafter {t:.0f} s", fontsize=10)
        if i == 0:
            ax.set_ylabel("height (mm)")
        fig.colorbar(m, ax=ax, orientation="horizontal", pad=0.09, fraction=0.05, label="speed (m/s)")
        axp.semilogy(*zip(*history), color=colour, lw=2.4, label=name)
    axp.set_xlabel("time (s)")
    axp.set_ylabel("largest speed in the box (m/s)")
    axp.set_xlim(0.0, history[-1][0])
    axp.grid(alpha=0.3, which="both")
    axp.legend(frameon=False)
    fig.suptitle("oil on water in a closed box (40 x 100 mm): what still moves once the layers have formed", fontsize=12)
    path = os.path.join(out_dir, "two_fluid_layers.png")
    fig.savefig(path, dpi=130, bbox_inches="tight")
    print(path)


def surface_tilt(run, dt=1e-3, length=0.2, height=0.1):
    """Times and the first cosine of the water surface (m) of the sloshing box."""
    t, tilt = [], []
    for time, f in snapshots(run, dt):
        x, y, d = plane(f)
        water = 1.0 - need(d, "volume_fraction", f)
        t.append(time)
        tilt.append(2.0 * height * np.mean(water * np.cos(np.pi * x / length)))
    return np.array(t), np.array(tilt)


def swing_period(length=0.2, depth=0.05, heavy=998.2, light=1.2, g=9.81):
    """The period of the first standing wave of two layers of one depth between a floor and a lid."""
    k = np.pi / length
    return 2.0 * np.pi / np.sqrt(g * k * (heavy - light) * np.tanh(k * depth) / (heavy + light))


def sloshing(out_dir, run):
    period = swing_period()
    files = snapshots(run, 1e-3)
    fig = plt.figure(figsize=(12.0, 8.4))
    gs = fig.add_gridspec(3, 6, height_ratios=[1.0, 1.0, 1.15], hspace=0.42, wspace=0.35)
    places = (gs[0, 0:3], gs[0, 3:6], gs[1, 0:3], gs[1, 3:6])
    axes = []
    for part, place in zip((0.125, 0.25, 0.625, 0.75), places):
        time, f = min(files, key=lambda q: abs(q[0] - part * period))
        x, y, a, u, v = mixture(f)
        xs, ys, S = grid(x, y, np.hypot(u, v))
        A, U, V = (grid(x, y, q)[2] for q in (a, u, v))
        ax = fig.add_subplot(place)
        axes.append(ax)
        m = ax.pcolormesh(1e3 * xs, 1e3 * ys, S, cmap=RAINBOW, vmin=0.0, vmax=0.1, shading="gouraud")
        ax.contour(1e3 * xs, 1e3 * ys, A, levels=[0.5], colors="white", linewidths=2.2)
        s = (slice(2, None, 5), slice(2, None, 6))
        ax.quiver(1e3 * xs[s[1]], 1e3 * ys[s[0]], U[s], V[s], color="black", scale=1.4, width=0.003)
        ax.set_aspect("equal")
        ax.set_title(f"{time:.2f} s", fontsize=10)
        ax.set_xlabel("width (mm)", fontsize=8)
        ax.set_ylabel("height (mm)", fontsize=8)
    fig.colorbar(m, ax=axes, fraction=0.03, pad=0.02, label="speed of the mixture (m/s)")
    axp = fig.add_subplot(gs[2, :])
    t, tilt = surface_tilt(run)
    axp.plot(t, 4.0 * np.cos(2.0 * np.pi * t / period), color="black", lw=1.4, ls="--",
             label=f"linear theory without friction, {period:.3f} s per swing")
    axp.plot(t, 1e3 * tilt, color="#1f6fb4", lw=2.6, label="two-fluid model, force of the faces")
    axp.axhline(0.0, color="grey", lw=0.8)
    axp.set_xlabel("time (s)")
    axp.set_ylabel("tilt of the surface (mm)")
    axp.set_xlim(0.0, t[-1])
    axp.grid(alpha=0.3)
    axp.legend(frameon=False, fontsize=9, loc="upper center")
    fig.suptitle("air over water sloshing in a closed box (200 x 100 mm), white: the water surface", fontsize=12, y=0.94)
    path = os.path.join(out_dir, "two_fluid_sloshing.png")
    fig.savefig(path, dpi=130, bbox_inches="tight")
    print(path)


def blended(out_dir, run):
    """The pipe with the blending (stage MP5e): the steam fraction and the
    liquid's weight as the continuous phase at the end of the run, and the
    largest steam fraction and the volume of water drops over time."""
    fpath = os.path.join(run, "fields.vtkhdf")
    x, r, d = cells(fpath)
    xs, rs = np.unique(np.round(x, 9)), np.unique(np.round(r, 9))
    nx, nr = len(xs), len(rs)
    rr = np.concatenate([-rs[::-1], rs]) / RADIUS
    fig = plt.figure(figsize=(14.0, 6.8))
    gs = fig.add_gridspec(2, 2, width_ratios=[2.3, 1.0], hspace=0.35, wspace=0.22)
    maps = (
        ("alpha_steam", "steam fraction (7 mm bubbles; radius stretched)", "α (steam)"),
        ("liquid_continuous_share", "water as the continuous phase (1: bubbly, 0: water drops in steam)", "share of water"),
    )
    for row, (key, title, label) in enumerate(maps):
        a = need(d, key, fpath)
        A = a.reshape(nr, nx)
        ax = fig.add_subplot(gs[row, 0])
        AA = np.concatenate([A[::-1], A])
        m = ax.pcolormesh(xs / DIAMETER, rr, AA, cmap=RAINBOW, vmin=0.0, vmax=1.0, shading="nearest")
        ax.set_ylabel("r/R")
        ax.set_title(title, fontsize=10)
        if row == 1:
            ax.set_xlabel("x/D (flow upwards, gas enters uniform at x = 0)")
        fig.colorbar(m, ax=ax, pad=0.01, label=label)
    path = os.path.join(run, "two_fluid.csv")
    with open(path) as f:
        rd = list(csv.DictReader(r_ for r_ in f if not r_.startswith("#")))
    for key in ("alpha_max_steam", "liquid_dispersed_volume"):
        if key not in rd[0]:
            raise SystemExit(f"{path} has no column `{key}`; it has {', '.join(rd[0].keys())}")
    t = np.array([float(q["time"]) for q in rd])
    axt = fig.add_subplot(gs[0, 1])
    axt.plot(t, [float(q["alpha_max_steam"]) for q in rd], color="#d1495b", lw=2.0)
    axt.axvline(0.77, color="black", lw=1.0, ls="--")
    axt.text(0.8, 0.08, "without the blending\nthe run stopped here", fontsize=8)
    axt.set_ylim(0.0, 1.0)
    axt.set_ylabel("largest steam fraction")
    axt.grid(alpha=0.3)
    axv = fig.add_subplot(gs[1, 1], sharex=axt)
    axv.plot(t, [1e6 * float(q["liquid_dispersed_volume"]) for q in rd], color="#1f6fb4", lw=2.0)
    axv.axvline(0.77, color="black", lw=1.0, ls="--")
    axv.set_ylim(bottom=0.0)
    axv.set_xlabel("time (s)")
    axv.set_ylabel("volume where the water is drops (cm³)")
    axv.grid(alpha=0.3)
    out = os.path.join(out_dir, f"two_fluid_{os.path.basename(os.path.normpath(run))}.png")
    fig.savefig(out, dpi=110, bbox_inches="tight")
    print(f"wrote {out}")


def columns(path, names):
    """The columns `names` of a line file (the available ones listed when one is missing)."""
    with open(path) as f:
        rows = [r for r in f if not r.startswith("#")]
    rd = list(csv.DictReader(rows))
    have = list(rd[0].keys()) if rd else []
    for n in names:
        if n not in have:
            raise SystemExit(f"{path} has no column `{n}`; it has {', '.join(have)}")
    return {n: np.array([float(r[n]) for r in rd]) for n in names}


def pipe_map(ax, fig, x, r, v, label, title, vmax=None, cmap=RAINBOW):
    """A field along the pipe, mirrored about the axis, the radius stretched."""
    xs, rs = np.unique(np.round(x, 9)), np.unique(np.round(r, 9))
    V = v.reshape(len(rs), len(xs))
    rr = np.concatenate([-rs[::-1], rs]) / RADIUS
    VV = np.concatenate([V[::-1], V])
    vmax = vmax if vmax is not None else float(np.quantile(v, 0.995))
    m = ax.pcolormesh(xs / DIAMETER, rr, VV, cmap=cmap, vmin=0.0, vmax=vmax, shading="nearest")
    ax.axvline(35.0, color="white", lw=1.0, ls="--")
    ax.set_ylabel("r/R")
    ax.set_title(title, fontsize=10)
    fig.colorbar(m, ax=ax, pad=0.01, label=label)


def turbulence(out_dir, base):
    data = measured()
    colours = {0.1: "#1f6fb4", 0.4: "#d1495b"}
    # 1. the void with and without the turbulence of the phases
    fig = plt.figure(figsize=(14.0, 6.8))
    gs = fig.add_gridspec(2, 2, width_ratios=[2.3, 1.0], hspace=0.35, wspace=0.18)
    axp = fig.add_subplot(gs[:, 1])
    for row, (key, jg) in enumerate(RUNS):
        run = os.path.join(base, key + "_bit")
        fpath = os.path.join(run, "fields.vtkhdf")
        x, r, d = cells(fpath)
        a = need(d, "volume_fraction", fpath)
        ax = fig.add_subplot(gs[row, 0])
        pipe_map(
            ax, fig, x, r, a, "α_g",
            f"gas fraction with the bubble-induced turbulence, $j_G$ = {jg} m/s (radius stretched)",
            vmax=max(0.05, float(np.quantile(a, 0.995))),
        )
        if row == 1:
            ax.set_xlabel("x/D (flow upwards, gas enters uniform at x = 0)")
        y, al = line(os.path.join(run, "line_ld35.csv"))
        axp.plot(y / RADIUS, al, color=colours[jg], lw=2.2, label=f"MP5b, $j_G$ = {jg} m/s")
        plain = os.path.join(base, key, "line_ld35.csv")
        if os.path.exists(plain):
            y0, a0 = line(plain)
            axp.plot(y0 / RADIUS, a0, color=colours[jg], lw=1.2, ls="--", label=f"before (Sato only), $j_G$ = {jg} m/s")
        px, py = zip(*data[jg])
        axp.plot(px, py, "o", color=colours[jg], mfc="white", mew=1.6, label=f"Wang et al. 1987, $j_G$ = {jg} m/s")
    axp.set_xlim(0.0, 1.0)
    axp.set_ylim(bottom=0.0)
    axp.set_xlabel("r/R")
    axp.set_ylabel("void fraction α_g at L/D = 35")
    axp.grid(alpha=0.3)
    axp.legend(fontsize=8, frameon=False, loc="upper left")
    out = os.path.join(out_dir, "two_fluid_turbulence.png")
    fig.savefig(out, dpi=110, bbox_inches="tight")
    print(f"wrote {out}")
    plt.close(fig)
    # 2. the turbulence of the phases at j_G = 0.4 m/s
    run = os.path.join(base, "jg04_bit")
    fpath = os.path.join(run, "fields.vtkhdf")
    x, r, d = cells(fpath)
    kl = need(d, "k", fpath)
    src = need(d, "bubble_turbulence_source", fpath)
    kg = need(d, "k_air", fpath)
    fig = plt.figure(figsize=(14.0, 9.0))
    gs = fig.add_gridspec(3, 2, width_ratios=[2.3, 1.0], hspace=0.45, wspace=0.18)
    vk = float(np.quantile(np.concatenate([kl, kg]), 0.995))
    pipe_map(fig.add_subplot(gs[0, 0]), fig, x, r, kl, "k (m²/s²)", "water: turbulent kinetic energy k, $j_G$ = 0.4 m/s", vmax=float(np.quantile(kl, 0.995)))
    pipe_map(fig.add_subplot(gs[1, 0]), fig, x, r, src / 1e3, "S_k (kW/m³)", "bubbles: source of the water's turbulence S_k (Ma et al. 2017)")
    ax = fig.add_subplot(gs[2, 0])
    pipe_map(ax, fig, x, r, kg, "k (m²/s²)", "air: its own turbulent kinetic energy", vmax=vk)
    ax.set_xlabel("x/D (flow upwards)")
    axk = fig.add_subplot(gs[:, 1])
    c = columns(os.path.join(run, "line_ld35.csv"), ["y", "k", "k_air"])
    axk.plot(c["y"] / RADIUS, c["k"], color="#1f6fb4", lw=2.2, label="water, MP5b")
    plain = os.path.join(base, "jg04", "line_ld35.csv")
    if os.path.exists(plain):
        c0 = columns(plain, ["y", "k"])
        axk.plot(c0["y"] / RADIUS, c0["k"], color="#1f6fb4", lw=1.2, ls="--", label="water, before (Sato only)")
    axk.plot(c["y"] / RADIUS, c["k_air"], color="#e8871e", lw=2.2, label="air, own k (MP5b)")
    axk.set_xlim(0.0, 1.0)
    axk.set_ylim(bottom=0.0)
    axk.set_xlabel("r/R")
    axk.set_ylabel("k (m²/s²) at L/D = 35, $j_G$ = 0.4 m/s")
    axk.grid(alpha=0.3)
    axk.legend(fontsize=8, frameon=False, loc="upper left")
    out = os.path.join(out_dir, "two_fluid_turbulence_fields.png")
    fig.savefig(out, dpi=110, bbox_inches="tight")
    print(f"wrote {out}")


def table(path):
    """The columns of a run table (comment lines skipped), as arrays."""
    with open(path) as f:
        rows = [r for r in f if not r.startswith("#")]
    rd = list(csv.DictReader(rows))
    return {k: np.array([float(r[k]) for r in rd]) for k in rd[0]}


def need_col(t, name, path):
    if name not in t:
        raise SystemExit(f"{path} has no column `{name}`; it has {', '.join(sorted(t))}")
    return t[name]


def energy(out_dir, base):
    r_air = 8.314462618 / 0.028965
    # 1. the expanding column
    path = os.path.join(base, "column", "fields.vtkhdf")
    with h5py.File(path, "r") as f:
        g = f["VTKHDF/internal"]
        pts, conn, offs = g["Points"][:], g["Connectivity"][:], g["Offsets"][:]
        d = {k: g["CellData"][k][:] for k in g["CellData"]}
    c = np.add.reduceat(pts[conn], offs[:-1], axis=0) / np.diff(offs)[:, None]
    a = need(d, "volume_fraction", path)
    rho = need(d, "air_density", path)
    vg = need(d, "gas_velocity_y", path)
    xs, ys = np.unique(np.round(c[:, 0], 9)), np.unique(np.round(c[:, 1], 9))
    ix = np.searchsorted(xs, np.round(c[:, 0], 9))
    iy = np.searchsorted(ys, np.round(c[:, 1], 9))

    def grid(v):
        out = np.zeros((len(xs), len(ys)))
        out[ix, iy] = v
        return out

    fig = plt.figure(figsize=(14.0, 6.4))
    gs = fig.add_gridspec(3, 2, width_ratios=[2.2, 1.0], hspace=0.55, wspace=0.2)
    width = np.linspace(-1.0, 1.0, len(xs))
    for k, (v, label, title) in enumerate(
        [
            (a, "gas fraction", "gas fraction: 0.05 at the inlet, 0.097 at the top"),
            (rho, "air density (kg/m³)", "air density p/(R T): 1.11 at the bottom, 0.58 at the top"),
            (a * vg, "gas volume flux (m/s)", "gas volume flux α v_g: grows as 1/p"),
        ]
    ):
        ax = fig.add_subplot(gs[k, 0])
        m = ax.pcolormesh(ys, width, grid(v), cmap=RAINBOW, shading="nearest")
        ax.set_yticks([])
        ax.set_title(title, fontsize=10)
        fig.colorbar(m, ax=ax, pad=0.01, label=label)
        if k == 2:
            ax.set_xlabel("height (m)")
    ax = fig.add_subplot(gs[:, 1])
    sel = ix == 0
    order = np.argsort(c[sel, 1])
    y = c[sel, 1][order]
    j = (a * vg)[sel][order]
    m = (a * vg * rho)[sel][order]
    p = rho[sel][order] * r_air * 300.0
    ax.plot(y, j / j[0], color="#1f6fb4", lw=2.0, label="gas volume flux / bottom")
    ax.plot(y, p[0] / p, color="black", ls="--", lw=1.2, label="ideal gas p_bottom/p (300 K)")
    ax.plot(y, m / m[0], color="#d1495b", lw=2.0, label="gas mass flux / bottom")
    ax.set_xlabel("height (m)")
    ax.set_ylabel("ratio to the bottom cell")
    ax.set_ylim(0.9, 2.0)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=9, loc="upper left")
    ax.set_title("after 30 s: mass flux kept to 1 %", fontsize=10)
    out = os.path.join(out_dir, "two_fluid_energy.png")
    fig.savefig(out, dpi=110, bbox_inches="tight")
    print(f"wrote {out}")
    # 2. the relaxation and the flashing box
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.0, 4.6))
    path = os.path.join(base, "relaxation", "two_fluid.csv")
    t = table(path)
    time = need_col(t, "time", path)
    tl = need_col(t, "liquid_temperature_max", path)
    tg = need_col(t, "temperature_air_max", path)
    ai = 6.0 * 0.1 / 2e-3
    hl, hg = 2.0 * 0.6 / 2e-3 * ai, 2.0 * 0.026 / 2e-3 * ai
    h = hl * hg / (hl + hg)
    cl, cg = 0.9 * 998.2 * 4180.0, 0.1 * 1.2 * 1005.0
    lam = h * (1.0 / cl + 1.0 / cg)
    tt = np.linspace(0.0, time[-1], 200)
    ax1.plot(np.concatenate([[0.0], time]), np.concatenate([[50.0], tg - tl]), "o", ms=3.5,
             color="#1f6fb4", label="T_air − T_water, run")
    ax1.plot(tt, 50.0 * np.exp(-lam * tt), color="black", lw=1.2, label="exact 50 K exp(−λt)")
    ax1.set_xlabel("time (s)")
    ax1.set_ylabel("temperature difference (K)")
    ax1.set_title(f"air bubbles 2 mm in water: λ = {lam:.1f} 1/s", fontsize=10)
    ax1.grid(alpha=0.3)
    ax1.legend(fontsize=9)
    path = os.path.join(base, "flashing", "two_fluid.csv")
    t = table(path)
    time = need_col(t, "time", path)
    tl = need_col(t, "liquid_temperature_max", path)
    ts = 453.0356
    ax2.plot(time, tl - ts, color="#d1495b", lw=2.0, label="water T − T_sat")
    ax2.plot(time, need_col(t, "temperature_steam_max", path) - ts, color="#1f6fb4", lw=1.5,
             label="steam T − T_sat")
    ax2.axhline(0.0, color="black", lw=0.8, ls="--")
    ax2.set_xlabel("time (s)")
    ax2.set_ylabel("temperature − T_sat(10 bar) (K)")
    ax2.set_title("superheated water flashes to T_sat = 453.036 K", fontsize=10)
    ax2.grid(alpha=0.3)
    ax2.legend(fontsize=9)
    v = need_col(t, "volume", path) + need_col(t, "volume_out", path)
    made = (v - 0.01 * 1e-7) * 5.145 / 1e-7
    ax3.plot(time, made, color="#2a9d8f", lw=2.0, label="steam made (kg/m³)")
    ax3.axhline(0.948, color="black", lw=1.0, ls="--", label="c_p,l ΔT/h_fg of all the water (part leaves the box)")
    ax3.set_xlabel("time (s)")
    ax3.set_ylabel("steam made (kg per m³ of box)")
    e = need_col(t, "heat_imbalance_relative", path)
    ax3.set_title(f"heat balance closed to {abs(e[-1]):.1e}", fontsize=10)
    ax3.grid(alpha=0.3)
    ax3.legend(fontsize=9, loc="lower right")
    fig.tight_layout()
    out = os.path.join(out_dir, "two_fluid_flashing.png")
    fig.savefig(out, dpi=110, bbox_inches="tight")
    print(f"wrote {out}")


def last_cells(path, names):
    """Cell centres and the named cell fields of the last output of a run."""
    with h5py.File(path, "r") as f:
        g = f["VTKHDF/internal"] if "internal" in f["VTKHDF"] else f["VTKHDF"]
        n_cells = int(g["NumberOfCells"][-1])
        n_points = int(g["NumberOfPoints"][-1])
        n_conn = int(g["NumberOfConnectivityIds"][-1])
        pts = g["Points"][-n_points:]
        conn = g["Connectivity"][-n_conn:]
        offs = g["Offsets"][-(n_cells + 1):]
        d = {}
        for name in names:
            if name not in g["CellData"]:
                raise SystemExit(f"{path} has no cell field `{name}`; it has {', '.join(sorted(g['CellData']))}")
            d[name] = g["CellData"][name][-n_cells:]
    c = np.add.reduceat(pts[conn], offs[:-1], axis=0) / np.diff(offs)[:, None]
    return c, d


def axis_line(path):
    t = table(path)
    return need_col(t, "x", path), need_col(t, "p", path)


def cavitation(out_dir, base):
    p_v = 2339.0
    # 1. the slot orifice
    path = os.path.join(base, "orifice", "fields.vtkhdf")
    c, d = last_cells(path, ["vapour_fraction", "pressure_above_vapour", "velocity_x", "velocity_y"])
    sel = (c[:, 0] > -1.5e-3) & (c[:, 0] < 8e-3)
    x, y = c[sel, 0] * 1e3, c[sel, 1] * 1e3
    fig = plt.figure(figsize=(14.0, 7.4))
    gs = fig.add_gridspec(3, 2, width_ratios=[2.0, 1.0], hspace=0.5, wspace=0.18)
    speed = np.hypot(d["velocity_x"], d["velocity_y"])
    for k, (v, label, title, vmin, vmax) in enumerate(
        [
            (d["vapour_fraction"], "vapour fraction", "vapour at the edge of the slot and in a cloud shed downstream", 0.0, None),
            (d["pressure_above_vapour"] / 1e3, "p − p_v (kPa)", "pressure above the vapour pressure 2339 Pa", None, None),
            (speed, "liquid speed (m/s)", "the jet contracts behind the sharp edge", 0.0, None),
        ]
    ):
        ax = fig.add_subplot(gs[k, 0])
        m = ax.tripcolor(x, y, v[sel], cmap=RAINBOW, shading="gouraud", vmin=vmin, vmax=vmax)
        ax.fill_between([0.0, 2.0], 0.5, 2.0, color="#555555", zorder=3)
        ax.set_aspect("equal")
        ax.set_xlim(-1.5, 8.0)
        ax.set_ylim(0.0, 2.0)
        ax.set_ylabel("y (mm)")
        ax.set_title(title, fontsize=10)
        fig.colorbar(m, ax=ax, pad=0.01, label=label)
        if k == 2:
            ax.set_xlabel("x (mm), the plate from 0 to 2 mm")
    ax = fig.add_subplot(gs[:, 1])
    for run, p2, colour, when in (
        ("orifice", 12000.0, "#1f6fb4", "3 ms"),
        ("orifice_8kpa", 8000.0, "#d1495b", "4 ms"),
    ):
        lp = os.path.join(base, run, "line_axis.csv")
        if not os.path.exists(lp):
            continue
        xl, pl = axis_line(lp)
        pl = pl + p2  # the line has p − p_op; the outlet sets p_op
        ax.plot(xl * 1e3, pl / 1e3, color=colour, lw=2.0, label=f"outlet {p2 / 1e3:.0f} kPa, at {when}")
    ax.axhline(p_v / 1e3, color="black", ls="--", lw=1.0, label="vapour pressure 2.34 kPa")
    ax.axvspan(0.0, 2.0, color="#cccccc", alpha=0.5, label="slot")
    ax.set_xlabel("x (mm) on the symmetry line")
    ax.set_ylabel("absolute pressure (kPa)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=9, loc="upper right")
    ax.set_title("the upstream pressure does not see the outlet", fontsize=10)
    out = os.path.join(out_dir, "two_fluid_cavitation.png")
    fig.savefig(out, dpi=110, bbox_inches="tight")
    print(f"wrote {out}")
    # 2. the box opened below the vapour pressure
    path = os.path.join(base, "box", "cavitation.csv")
    t = table(path)
    time = need_col(t, "time", path)
    dm = need_col(t, "bubble_diameter_max", path)
    u = (2.0 * (p_v - 1000.0) / (3.0 * 998.2)) ** 0.5
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.6))
    start = time - 1e-5  # the size at the start of each step
    tt = np.linspace(0.0, start[-1], 200)
    ax1.plot(start[::4] * 1e3, dm[::4] * 1e3, "o", ms=4, color="#1f6fb4", label="run, bubble diameter")
    ax1.plot(tt * 1e3, (2.0 / 3.0 * 1e-5 + 2.0 * u * tt) * 1e3, color="black", lw=1.2,
             label=f"Rayleigh–Plesset, 2Ṙ = {2 * u:.3f} m/s")
    ax1.set_xlabel("time (ms)")
    ax1.set_ylabel("bubble diameter (mm)")
    worst = np.max(np.abs(dm[1:] / (2.0 / 3.0 * 1e-5 + 2.0 * u * start[1:]) - 1.0))
    ax1.set_title(f"nuclei of 10 µm at 1000 Pa grow on the line to {worst:.1e}", fontsize=10)
    ax1.grid(alpha=0.3)
    ax1.legend(fontsize=9)
    vol = 5e-4 * 5e-4 * 5e-5
    ax2.plot(time * 1e3, need_col(t, "vapour_volume", path) / vol, color="#2a9d8f", lw=2.0,
             label="vapour fraction of the box")
    ax2.set_xlabel("time (ms)")
    ax2.set_ylabel("vapour fraction")
    ax2.grid(alpha=0.3)
    ax3 = ax2.twinx()
    nb = need_col(t, "bubbles", path)
    ax3.plot(time * 1e3, nb / nb[0], color="#e76f51", lw=1.5, label="bubbles in the box, of those at the start")
    ax3.set_ylabel("bubbles in the box, of those at the start")
    h1, l1 = ax2.get_legend_handles_labels()
    h2, l2 = ax3.get_legend_handles_labels()
    ax2.legend(h1 + h2, l1 + l2, fontsize=9, loc="center left")
    ax2.set_title("the vapour pushes water and bubbles out of the top", fontsize=10)
    fig.tight_layout()
    out = os.path.join(out_dir, "two_fluid_cavitation_box.png")
    fig.savefig(out, dpi=110, bbox_inches="tight")
    print(f"wrote {out}")



def venturi_study():
    """The comparison of examples/studies/venturi_delft (its functions)."""
    import importlib.util

    path = os.path.join(os.path.dirname(__file__), "..", "..", "examples", "studies", "venturi_delft", "compare.py")
    spec = importlib.util.spec_from_file_location("venturi_compare", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


VENTURI_STATIONS = {
    1.0: (0.0675, 0.1432, 0.2187, 0.2939, 0.3697, 0.4454),
    0.4: (0.0864, 0.2480, 0.4090, 0.5719, 0.7348, 0.8977),
}


def venturi(out_dir, run, start, sigma=1.0):
    """The venturi maps and profiles; sigma 0.40 (the bubbly shock) writes
    two_fluid_venturi_s040*.png over the longer cone of its stations."""
    vs = venturi_study()
    stations = VENTURI_STATIONS[min(VENTURI_STATIONS, key=lambda s: abs(s - sigma))]
    x_end = 65.0 if sigma > 0.7 else 90.0
    tag = "" if sigma > 0.7 else f"_s{round(100 * sigma):03d}"
    x, r, mean, (t0, t1, n) = vs.mean_field(run, start)
    folder = str(vs.runs_of(run)[-1])  # several folders: a run and its continuations
    last = sorted(f for f in os.listdir(folder) if f.startswith("fields_") and f.endswith(".vtkhdf"))[-1]
    c, d = last_cells(os.path.join(folder, last), ["vapour_fraction", "pressure_above_vapour", "velocity_x", "velocity_y"])
    ids = None
    with h5py.File(os.path.join(folder, last), "r") as f:
        g = f["VTKHDF/internal"] if "internal" in f["VTKHDF"] else f["VTKHDF"]
        if "OriginalCellIds" in g["CellData"]:
            n_cells = int(g["NumberOfCells"][-1])
            ids = np.asarray(g["CellData"]["OriginalCellIds"][-n_cells:])
    if ids is not None:  # the cell order of the mean
        order = np.argsort(ids)
        c = c[order]
        d = {k: np.asarray(v)[order] for k, v in d.items()}
    xl, rl = c[:, 0], np.hypot(c[:, 1], c[:, 2])
    sel = (xl > -0.012) & (xl < x_end / 1e3)
    speed = np.hypot(d["velocity_x"], d["velocity_y"])
    fig, axes = plt.subplots(4, 1, figsize=(12.0, 10.4) if sigma > 0.7 else (13.0, 9.2), sharex=True)
    for ax, (v, label, title, vmin, vmax) in zip(
        axes,
        [
            (mean, "vapour fraction", f"time-mean vapour fraction ({n} fields, {1e3 * t0:.1f} to {1e3 * t1:.1f} ms)", 0.0, 1.0),
            (np.asarray(d["vapour_fraction"]), "vapour fraction", f"vapour fraction at {1e3 * t1:.1f} ms", 0.0, 1.0),
            (np.asarray(d["pressure_above_vapour"]) / 1e3, "p − p_v (kPa)", "pressure above the vapour pressure 2339 Pa", -2.0, 95.0),
            (speed, "liquid speed (m/s)", f"liquid speed: the jet of the throat, {13.5 if sigma > 0.7 else 13.7} m/s", 0.0, 16.0),
        ],
    ):
        xs, rs, vv = xl[sel] * 1e3, rl[sel] * 1e3, v[sel]
        m = ax.tripcolor(np.concatenate([xs, xs]), np.concatenate([rs, -rs]), np.concatenate([vv, vv]),
                         cmap=RAINBOW, shading="gouraud", vmin=vmin, vmax=vmax)
        xw = np.linspace(-12.0, x_end, 200)
        rw = np.where(xw < 0.0, 50.0 / 6.0 - np.tan(np.radians(18.0)) * xw, 50.0 / 6.0 + np.sin(np.radians(8.0)) * xw)
        for sgn in (1.0, -1.0):
            ax.fill_between(xw, sgn * rw, sgn * 26.0, color="#555555", zorder=3)
        for xs_ in stations:
            ax.axvline(xs_ * 93.0, color="white", lw=0.6, ls=":", zorder=4)
        ax.set_aspect("equal")
        ax.set_xlim(-12.0, x_end)
        ax.set_ylim(-18.0, 18.0) if sigma > 0.7 else ax.set_ylim(-22.0, 22.0)
        ax.set_ylabel("r (mm)")
        ax.set_title(title, fontsize=10)
        fig.colorbar(m, ax=ax, pad=0.01, label=label)
    axes[-1].set_xlabel("x (mm) from the throat; dotted: the stations of the X-ray profiles")
    fig.tight_layout()
    out = os.path.join(out_dir, f"two_fluid_venturi{tag}.png")
    fig.savefig(out, dpi=110, bbox_inches="tight")
    print(f"wrote {out}")
    out = os.path.join(out_dir, f"two_fluid_venturi{tag}_profiles.png")
    sys.argv = ["compare.py", run, "--sigma", str(sigma), "--from", str(start), "--chart", out]
    vs.main()

def study(name, folder, file):
    """A script of examples/ (its functions), loaded by path."""
    import importlib.util

    path = os.path.join(os.path.dirname(__file__), "..", "..", "examples", folder, file)
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def ogive(out_dir, run, start, which="312D"):
    """Hord's ogive in liquid nitrogen or parahydrogen: maps around the
    nose and the cavity (mirrored about the axis) and the wall pressure and
    temperature against the measured run `which` (312B, 312C, 312D, 349B),
    from examples/studies/hord_ogive/compare.py. Run 312D keeps the names
    two_fluid_hord_ogive.png and _wall.png, the others add the run."""
    hc = study("hord_compare", "studies/hord_ogive", "compare.py")
    hm = study("hord_mesh", "meshes", "hord_ogive.py")
    files = hc.field_files(run, start)
    names = ["vapour_fraction", "liquid_temperature", "pressure_above_vapour", "velocity_x", "velocity_y", "velocity_z"]
    acc = None
    for _, path in files:
        x, r, vals = hc.cells(path, names)
        acc = np.asarray(vals[:2]) if acc is None else acc + np.asarray(vals[:2])
    mean_alpha, mean_t = acc / len(files)
    last = vals
    t0, t1 = files[0][0], files[-1][0]
    data, _ = hc.read_data(which)
    t_inflow = float(data[0]["T0_K"])
    v_inflow = float(data[0]["V0_m_s"])
    liquid = "parahydrogen" if t_inflow < 40.0 else "nitrogen"
    tag = "" if which == "312D" else f"_{which.lower()}"
    speed = np.sqrt(last[3] ** 2 + last[4] ** 2 + last[5] ** 2)
    sel = (x > -4e-3) & (x < 40e-3) & (r < 9e-3)
    xs, rs = x[sel] * 1e3, r[sel] * 1e3
    xb = np.linspace(0.0, 40.0, 400)
    rb = np.array([hm.body(v / 1e3) for v in xb]) * 1e3
    fig, axes = plt.subplots(4, 1, figsize=(11.0, 10.0), sharex=True)
    for ax, (v, label, title, vmin, vmax) in zip(
        axes,
        [
            (mean_alpha[sel], "vapour fraction", f"time-mean vapour fraction ({len(files)} fields, {1e3 * t0:.2f} to {1e3 * t1:.2f} ms)", 0.0, 1.0),
            (mean_t[sel] - t_inflow, "T_l − T₀ (K)", f"time-mean liquid temperature below the inflow's {t_inflow:.2f} K: the vapour takes its latent heat", None, 0.0),
            (last[2][sel] / 1e3, "p − p_v (kPa)", f"pressure above the vapour pressure of the local liquid at {1e3 * t1:.2f} ms", -20.0, None),
            (speed[sel], "liquid speed (m/s)", f"liquid speed at {1e3 * t1:.2f} ms ({v_inflow:.1f} m/s at the inlet)", 0.0, None),
        ],
    ):
        m = ax.tripcolor(np.concatenate([xs, xs]), np.concatenate([rs, -rs]), np.concatenate([v, v]),
                         cmap=RAINBOW, shading="gouraud", vmin=vmin, vmax=vmax)
        for sgn in (1.0, -1.0):
            ax.fill_between(np.concatenate([[0.0], xb]), 0.0, sgn * np.concatenate([[0.0], rb]), color="#555555", zorder=3)
        ax.set_aspect("equal")
        ax.set_xlim(-4.0, 40.0)
        ax.set_ylim(-9.0, 9.0)
        ax.set_ylabel("r (mm)")
        ax.set_title(title, fontsize=10)
        fig.colorbar(m, ax=ax, pad=0.01, label=label)
    axes[-1].set_xlabel(f"x (mm) from the nose of the 9.07 mm ogive, liquid {liquid}, run {which}")
    fig.tight_layout()
    out = os.path.join(out_dir, f"two_fluid_hord_ogive{tag}.png")
    fig.savefig(out, dpi=110, bbox_inches="tight")
    print(f"wrote {out}")
    out = os.path.join(out_dir, f"two_fluid_hord_ogive{tag}_wall.png")
    sys.argv = ["compare.py", run, "--run", which, "--from", str(start), "--chart", out]
    hc.main()


def main():
    if len(sys.argv) >= 4 and sys.argv[1] == "ogive":
        os.makedirs(sys.argv[2], exist_ok=True)
        ogive(
            sys.argv[2],
            sys.argv[3],
            float(sys.argv[4]) if len(sys.argv) > 4 else 0.005,
            sys.argv[5] if len(sys.argv) > 5 else "312D",
        )
    elif len(sys.argv) >= 5 and sys.argv[1] == "swirl":
        os.makedirs(sys.argv[2], exist_ok=True)
        swirl(*sys.argv[2:5])
    elif len(sys.argv) >= 4 and sys.argv[1] == "pipe":
        os.makedirs(sys.argv[2], exist_ok=True)
        pipe(sys.argv[2], sys.argv[3])
    elif len(sys.argv) >= 6 and sys.argv[1] == "phases":
        os.makedirs(sys.argv[2], exist_ok=True)
        phases(sys.argv[2], sys.argv[3], [a.split("=", 1) for a in sys.argv[4:]])
    elif len(sys.argv) >= 4 and sys.argv[1] == "turbulence":
        os.makedirs(sys.argv[2], exist_ok=True)
        turbulence(sys.argv[2], sys.argv[3])
    elif len(sys.argv) >= 4 and sys.argv[1] == "energy":
        os.makedirs(sys.argv[2], exist_ok=True)
        energy(sys.argv[2], sys.argv[3])
    elif len(sys.argv) >= 4 and sys.argv[1] == "cavitation":
        os.makedirs(sys.argv[2], exist_ok=True)
        cavitation(sys.argv[2], sys.argv[3])
    elif len(sys.argv) >= 4 and sys.argv[1] == "venturi":
        os.makedirs(sys.argv[2], exist_ok=True)
        venturi(sys.argv[2], sys.argv[3], float(sys.argv[4]) if len(sys.argv) > 4 else 0.01,
                float(sys.argv[5]) if len(sys.argv) > 5 else 1.0)
    elif len(sys.argv) >= 4 and sys.argv[1] == "blended":
        os.makedirs(sys.argv[2], exist_ok=True)
        blended(sys.argv[2], sys.argv[3])
    elif len(sys.argv) >= 5 and sys.argv[1] == "settling":
        os.makedirs(sys.argv[2], exist_ok=True)
        settling(sys.argv[2], sys.argv[3], sys.argv[4])
    elif len(sys.argv) >= 5 and sys.argv[1] == "layers":
        os.makedirs(sys.argv[2], exist_ok=True)
        layers(sys.argv[2], sys.argv[3], sys.argv[4])
    elif len(sys.argv) >= 4 and sys.argv[1] == "sloshing":
        os.makedirs(sys.argv[2], exist_ok=True)
        sloshing(sys.argv[2], sys.argv[3])
    elif len(sys.argv) >= 5 and sys.argv[1] == "boiling":
        os.makedirs(sys.argv[2], exist_ok=True)
        boiling(sys.argv[2], sys.argv[3], sys.argv[4])
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
