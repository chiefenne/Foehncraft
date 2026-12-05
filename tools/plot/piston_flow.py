"""Three piston flows of the all-speed compressible form on a deforming
mesh against their exact solutions (step 33, stage AS4, check V7).

piston_waves.png: pressure and temperature of the piston pushed into the
gas and pressure and velocity of the piston pulled away, over the place
and the time (the left edge of each map is the path of the piston), with
the exact path of the shock and the first and the last sound wave of the
exact expansion as lines.

piston_profiles.png: pressure, velocity and temperature along the tube at
the end of both runs against the exact solutions.

piston_cycle.png: the closed cylinder: the pressure over the volume
against the isentrope, the error of p V^gamma over the time, and the work
of the piston against the change of the total energy of the gas, step by
step.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.piston_flow OUT_DIR SHOCK EXPANSION CYCLE

with the output directories of

    target/release/foehn flow examples/cases/flow/compressible_piston_shock.toml --out output/piston_shock
    target/release/foehn flow examples/cases/flow/compressible_piston_expansion.toml --out output/piston_expansion
    target/release/foehn flow examples/cases/flow/compressible_piston_adiabatic.toml --out output/piston_cycle
"""

import glob
import math
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.plot import piston_exact as ex
from tools.plot.colormaps import RAINBOW
from tools.plot.turbulence_fields import read

RED, BLUE = "#d62728", "#1f77b4"


def snapshots(run, s, names):
    """The cells of the snapshots `fields_<step>.vtkhdf` of a run of a
    tube, sorted along the tube: the times, the places of the cell centres
    (one row per time) and the named fields (the pressure absolute). The
    first row is the start of the run."""
    paths = sorted(glob.glob(os.path.join(run, "fields_*.vtkhdf")))
    if not paths:
        sys.exit(f"{run} has no snapshots `fields_<step>.vtkhdf`: run the case file as it is (`fields_every`)")
    times, places, fields = [], [], {n: [] for n in names}
    for path in paths:
        quads, _, d = read(path)
        for n in names:
            if n not in d:
                sys.exit(f"{path} has no field `{n}`; it has: {', '.join(sorted(d))}")
        x = quads[:, :, 0].mean(axis=1)
        order = np.argsort(x)
        times.append(int(os.path.basename(path)[7:-7]) * s["dt"])
        places.append(x[order])
        for n in names:
            v = d[n][order]
            fields[n].append(v + (s["p_op"] if n == "pressure" and v.min() < 0.0 else 0.0))
    # the start: the mesh of the case file (the tube from 0 to its length), the gas at rest
    cells = len(places[0])
    length = places[-1][-1] + 0.5 * (places[-1][-1] - places[-1][-2])
    start = {"pressure": s["p1"], "temperature": s["t1"], "velocity_x": 0.0}
    times.insert(0, 0.0)
    places.insert(0, (np.arange(cells) + 0.5) * length / cells)
    for n in names:
        fields[n].insert(0, np.full(cells, start[n]))
    return np.array(times), np.array(places), {n: np.array(v) for n, v in fields.items()}


def wave_map(fig, ax, times, places, values, label):
    t = np.repeat(times[:, None] * 1000.0, places.shape[1], axis=1)
    pc = ax.pcolormesh(places, t, values, cmap=RAINBOW, shading="gouraud", rasterized=True)
    fig.colorbar(pc, ax=ax, label=label, pad=0.01)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("time (ms)")
    ax.set_ylim(0.0, times[-1] * 1000.0)


def waves_picture(out, shock, expansion):
    fig, axes = plt.subplots(2, 2, figsize=(14.0, 9.4), constrained_layout=True)
    # the piston pushed in
    s = ex.setup(shock)
    e = ex.piston_shock(s["constants"]["speed"], s["p1"], s["t1"], s["g"], s["r_gas"])
    times, places, d = snapshots(shock, s, ["pressure", "temperature"])
    wave_map(fig, axes[0][0], times, places, d["pressure"] / s["p1"], "pressure / pressure at the start")
    wave_map(fig, axes[0][1], times, places, d["temperature"], "temperature (K)")
    for ax in axes[0]:
        ax.plot([0.0, e["speed"] * times[-1]], [0.0, times[-1] * 1000.0], color="k", linewidth=0.9, linestyle="--")
        ax.set_xlim(0.0, places[0][-1] + 0.5 * (places[0][1] - places[0][0]))
        ax.set_facecolor("0.85")
    axes[0][0].set_title(
        f"piston pushed in at {s['constants']['speed']:.0f} m/s: a shock of Mach {e['mach']:.2f} "
        "(dashed: its exact path)",
        fontsize=11,
    )
    axes[0][1].set_title("the temperature; the warm streak at the piston is the start-up error", fontsize=11)
    # the piston pulled away
    s = ex.setup(expansion)
    c = s["constants"]
    a1 = math.sqrt(s["g"] * s["r_gas"] * s["t1"])
    times, places, d = snapshots(expansion, s, ["pressure", "velocity_x"])
    wave_map(fig, axes[1][0], times, places, d["pressure"] / s["p1"], "pressure / pressure at the start")
    wave_map(fig, axes[1][1], times, places, d["velocity_x"], "velocity (m/s)")
    end = times[-1]
    x_ramp, u_ramp = ex.piston_path(c["ramp"], c["speed"], c["ramp"])
    last = u_ramp + a1 + 0.5 * (s["g"] - 1.0) * u_ramp
    for ax in axes[1]:
        ax.plot([0.0, a1 * end], [0.0, end * 1000.0], color="k", linewidth=0.9, linestyle="--")
        ax.plot(
            [x_ramp, x_ramp + last * (end - c["ramp"])], [c["ramp"] * 1000.0, end * 1000.0], color="k", linewidth=0.9,
            linestyle="--",
        )
        ax.set_xlim(places[-1][0] - 0.5 * (places[-1][1] - places[-1][0]), places[0][-1])
        ax.set_facecolor("0.85")
    axes[1][0].set_title(
        f"piston pulled away at {c['speed']:.0f} m/s: an expansion fan (dashed: its first and last exact wave)",
        fontsize=11,
    )
    axes[1][1].set_title("the velocity of the gas; it follows the piston behind the fan", fontsize=11)
    fig.suptitle(
        "A piston in a tube of gas at rest, the all-speed form on a mesh that moves with the piston "
        "(grey: where the piston has been)",
        fontsize=12,
    )
    fig.savefig(os.path.join(out, "piston_waves.png"), dpi=100)
    plt.close(fig)


def profiles_picture(out, shock, expansion):
    fig, axes = plt.subplots(2, 3, figsize=(14.0, 7.6), constrained_layout=True)
    labels = ["pressure (kPa)", "velocity (m/s)", "temperature (K)"]
    scale = [1.0e-3, 1.0, 1.0]
    # the shock: three plateaus
    s = ex.setup(shock)
    speed = s["constants"]["speed"]
    e = ex.piston_shock(speed, s["p1"], s["t1"], s["g"], s["r_gas"])
    pts = ex.line(shock, s)
    xp, xs = speed * s["end"], e["speed"] * s["end"]
    exact = [(e["p"], s["p1"]), (speed, 0.0), (e["t"], s["t1"])]
    for i, ax in enumerate(axes[0]):
        ax.plot(
            [xp, xs, xs, pts[-1][0]], [v * scale[i] for v in (exact[i][0], exact[i][0], exact[i][1], exact[i][1])],
            color="k", linewidth=1.0, label="exact",
        )
        ax.plot(
            [q[0] for q in pts], [q[[2, 1, 3][i]] * scale[i] for q in pts], "o", color=BLUE, markersize=2.2,
            label="run, 400 cells",
        )
    axes[0][0].set_title(f"piston pushed in at {speed:.0f} m/s, after {s['end'] * 1000.0:.1f} ms", fontsize=11)
    # the expansion: the simple wave
    s = ex.setup(expansion)
    c = s["constants"]
    pts = ex.line(expansion, s)
    xs_ = np.linspace(pts[0][0], pts[-1][0], 1201)
    wave = [ex.simple_wave(x, s["end"], c["speed"], c["ramp"], s["p1"], s["t1"], s["g"], s["r_gas"]) for x in xs_]
    for i, ax in enumerate(axes[1]):
        k = [1, 0, 2][i]
        ax.plot(xs_, [w[k] * scale[i] for w in wave], color="k", linewidth=1.0, label="exact")
        ax.plot(
            [q[0] for q in pts], [q[[2, 1, 3][i]] * scale[i] for q in pts], "o", color=RED, markersize=2.2,
            label="run, 400 cells",
        )
    axes[1][0].set_title(f"piston pulled away at {c['speed']:.0f} m/s, after {s['end'] * 1000.0:.1f} ms", fontsize=11)
    for row in axes:
        for ax, label in zip(row, labels):
            ax.set_xlabel("x (m)")
            ax.set_ylabel(label)
            ax.grid(True, linewidth=0.4, alpha=0.5)
        row[0].legend(frameon=False)
    fig.savefig(os.path.join(out, "piston_profiles.png"), dpi=100)
    plt.close(fig)


def cycle_picture(out, run):
    s = ex.setup(run)
    steps = ex.cycle(run, s)
    c = ex.compare_cycle(run, s)
    balance = ex.read_table(os.path.join(run, "balance.csv"))
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.8), constrained_layout=True)
    ax = axes[0]
    ratios = np.linspace(1.0, s["constants"]["compression"], 200)
    ax.plot(1.0 / ratios, [ex.isentrope(r, s["p1"], s["t1"], s["g"])[0] / 1000.0 for r in ratios], color="k",
            linewidth=1.0, label=f"isentrope, p V^γ = const, γ = {s['g']:.4f}")
    half = len(steps) // 2
    ax.plot([1.0 / q[1] for q in steps[:half]], [q[2] / 1000.0 for q in steps[:half]], "o", color=RED, markersize=3.0,
            label="run, piston moves in")
    ax.plot([1.0 / q[1] for q in steps[half:]], [q[2] / 1000.0 for q in steps[half:]], "o", color=BLUE, markersize=3.0,
            markerfacecolor="none", label="run, piston moves out")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks([0.25, 0.5, 1.0], ["1/4", "1/2", "1"])
    ax.set_yticks([100, 200, 400, 700], ["100", "200", "400", "700"])
    ax.minorticks_off()
    ax.set_xlabel("volume / volume at the start")
    ax.set_ylabel("pressure (kPa)")
    ax.set_title(f"top dead centre: {c['top_state'][0] / 1000.0:.2f} kPa, exact {c['exact'][0] / 1000.0:.2f} kPa",
                 fontsize=11)
    ax.grid(True, which="both", linewidth=0.4, alpha=0.5)
    ax.legend(frameon=False, loc="upper right")

    ax = axes[1]
    over = [q[2] / ex.isentrope(q[1], s["p1"], s["t1"], s["g"])[0] - 1.0 for q in steps]
    ax.plot([q[0] for q in steps], [1.0e4 * v for v in over], color=RED, linewidth=1.2)
    ax.axhline(0.0, color="k", linewidth=0.6)
    ax.set_xlabel("time (s)")
    ax.set_ylabel("p V^γ / (p V^γ at the start) − 1   (10⁻⁴)")
    ax.set_title(f"distance from the isentrope, {len(steps)} time steps", fontsize=11)
    ax.grid(True, linewidth=0.4, alpha=0.5)

    ax = axes[2]
    t = [r["time"] for r in balance]
    ax.plot(t, [1000.0 * r["E_work"] for r in balance], color=RED, linewidth=2.4, alpha=0.55,
            label="work on the moving wall")
    ax.plot(t, [1000.0 * r["dE_dt"] for r in balance], color="k", linewidth=0.9, linestyle="--",
            label="change of the total energy of the gas")
    ax.set_xlabel("time (s)")
    ax.set_ylabel("power (mW)")
    worst = max(abs(r["first_law_relative"]) for r in balance)
    ax.set_title(f"first law of every time step: closed to {worst:.0e} of its parts", fontsize=11)
    ax.grid(True, linewidth=0.4, alpha=0.5)
    ax.legend(frameon=False, loc="lower left")
    fig.suptitle(
        f"A closed cylinder compressed to 1/{s['constants']['compression']:.0f} of its volume and released, "
        "the all-speed form on a deforming mesh",
        fontsize=12,
    )
    fig.savefig(os.path.join(out, "piston_cycle.png"), dpi=100)
    plt.close(fig)


def main():
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    out, shock, expansion, cycle = sys.argv[1:5]
    os.makedirs(out, exist_ok=True)
    waves_picture(out, shock, expansion)
    profiles_picture(out, shock, expansion)
    cycle_picture(out, cycle)


if __name__ == "__main__":
    main()
