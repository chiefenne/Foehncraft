"""Packing and holding, stage P3 (gallery entry of the pull request).

mould_packing_cycle.png: the pressure in the cavity at the gate, in the
middle and at the end over a cycle of filling, holding and letting go, the
weight of the part, and the shrinkage that is still to come at the end.
mould_packing_weight.png: the weight of the part over the time for every
HOLD directory given (one per holding pressure).
melt_pressure_diffusion.png: the pressure that spreads through a
compressible melt between two walls against the exact law.
mould_packing_gate.png (with `--gate`): the cavity pressure behind a gate
that freezes, and the weight of the part for every GATE directory given
(one per time at which the gate pressure lets go).

    pip install matplotlib h5py numpy
    python3 -m tools.plot.mould_packing OUT_DIR DIFFUSION CYCLE [HOLD ...] [--gate GATE [GATE ...]]

with the output directories of

    target/release/foehn flow examples/cases/flow/melt_pressure_diffusion.toml --out DIFFUSION
    target/release/foehn flow examples/cases/flow/mould_packing_slit.toml --out CYCLE

and HOLD the same case at other holding pressures; GATE the outputs of
mould_packing_gate.toml, the case itself first. DIFFUSION may be `-`.
"""

import os
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.melting import case
from tools.plot.mould_filling import AIR, layer, need, table

COLOURS = ("#c0392b", "#e08a1e", "#2f6fb0")


def spreading(times, length, diffusivity, pressure, ramp, at, cells=400, dt=1.0e-5):
    """The exact pressure above the start (Pa) of ∂p/∂t = D ∂²p/∂x² on
    0..length with p(0, t) = pressure · min(t/ramp, 1) and a wall at the far
    end, at the places `at` (m) and the times `times` (s, rising): implicit
    steps of `dt` on `cells` cells, far finer than any run it is held
    against."""
    dx = length / cells
    x = (np.arange(cells) + 0.5) * dx
    r = diffusivity * dt / dx**2
    a = np.zeros((cells, cells))
    i = np.arange(cells)
    a[i, i] = 1.0 + 2.0 * r
    a[i[1:], i[1:] - 1] = -r
    a[i[:-1], i[:-1] + 1] = -r
    a[0, 0] = 1.0 + 3.0 * r
    a[-1, -1] = 1.0 + r
    inverse = np.linalg.inv(a)
    p, t, out = np.zeros(cells), 0.0, []
    for goal in times:
        while t < goal - 0.5 * dt:
            t += dt
            b = p.copy()
            b[0] += 2.0 * r * pressure * min(t / ramp, 1.0)
            p = inverse @ b
        out.append(np.interp(at, x, p))
    return np.array(out)


def diffusivity(setup):
    """D = H² / (12 η κ) of the slit of a case with a Newtonian melt."""
    phase = setup["vof"]["phase"][0]
    height = setup["mesh"]["generate"]["upper"][1]
    return height**2 / (
        12.0 * phase["rheology"]["consistency"] * phase["pvt"]["compressibility"]
    )


def gate(setup):
    """Pressure above the air and ramp time of a gate `A + P*min(t/R, 1)`."""
    text = setup["boundary"]["xmin"]["pressure"]
    m = re.search(r"\+\s*([0-9.e+-]+)\*min\(t/([0-9.e+-]+),\s*1\)", text)
    if not m:
        sys.exit(f"the gate pressure `{text}` is no ramp to a level")
    return float(m.group(1)), float(m.group(2))


def probes(setup):
    return [(p["name"], p["point"][0]) for p in setup["output"]["probes"]]


def diffusion(out, run):
    setup = case(run)
    length = setup["mesh"]["generate"]["upper"][0]
    air = setup["fluid"]["operating_pressure"]
    level, ramp = gate(setup)
    d = diffusivity(setup)
    trace = table(run, "probes.csv")
    time = trace["time"]
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(14.0, 5.6), constrained_layout=True
    )
    names = probes(setup)
    every = max(1, len(time) // 200)
    exact = spreading(
        time[::every], length, d, level, ramp, np.array([x for _, x in names])
    )
    for (name, x), colour, column in zip(names, COLOURS, exact.T, strict=False):
        left.plot(time[::every], column / 1e5, color=colour, lw=1.2)
        left.plot(
            time[:: 4 * every],
            (trace[f"{name}_p"][:: 4 * every] - air) / 1e5,
            "o",
            color=colour,
            ms=4.5,
            mfc="none",
            label=f"{1e3 * x:.0f} mm from the gate",
        )
    left.plot(
        time, level * np.minimum(time / ramp, 1.0) / 1e5, color="0.5", lw=0.9, ls="--"
    )
    left.set_xlabel("time (s)")
    left.set_ylabel("pressure above the air (bar)")
    left.legend(frameon=False, loc="lower right")
    left.set_title("circles: the run; lines: the exact law; dashed: the gate")
    stored = sorted(
        f for f in os.listdir(run) if re.fullmatch(r"fields_\d+\.vtkhdf", f)
    )
    step = setup["time"]["time_step"]
    for name, colour in zip(stored, COLOURS, strict=False):
        t = int(re.search(r"\d+", name).group()) * step
        _, data, centre = layer(run, name)
        p = need(data, "pressure", run) - air
        rows = np.unique(np.round(centre[:, 1], 6))
        row = np.abs(centre[:, 1] - rows[len(rows) // 2]) < 1e-6
        order = np.argsort(centre[row, 0])
        x = centre[row, 0][order]
        fine = np.linspace(0.0, 1e3 * length, 200)
        right.plot(
            fine,
            spreading([t], length, d, level, ramp, 1e-3 * fine)[0] / 1e5,
            color=colour,
            lw=1.2,
        )
        right.plot(
            x[::3],
            p[row][order][::3] / 1e5,
            "o",
            color=colour,
            ms=4.5,
            mfc="none",
            label=f"{t:.2f} s",
        )
    right.set_xlabel("distance from the gate (mm)")
    right.set_ylabel("pressure above the air (bar)")
    right.legend(frameon=False)
    right.set_title(f"D = H² / (12 η κ) = {d:.2e} m²/s")
    for ax in (left, right):
        ax.grid(alpha=0.25)
    fig.savefig(os.path.join(out, "melt_pressure_diffusion.png"), dpi=58)
    plt.close(fig)


def cycle(out, run):
    setup = case(run)
    upper = setup["mesh"]["generate"]["upper"]
    air = setup["fluid"]["operating_pressure"]
    trace, vof = table(run, "probes.csv"), table(run, "vof.csv")
    cells, data, _ = layer(run)
    shrink = 100.0 * need(data, "volumetric_shrinkage", run)
    melt = need(data, "volume_fraction", run) >= 0.5
    fig, (top, middle, bottom) = plt.subplots(
        3,
        1,
        figsize=(14.0, 10.5),
        constrained_layout=True,
        height_ratios=[2.2, 1.3, 0.8],
    )
    for (name, x), colour in zip(probes(setup), COLOURS, strict=False):
        top.plot(
            trace["time"],
            (trace[f"{name}_p"] - air) / 1e5,
            color=colour,
            lw=1.6,
            label=f"{name}, {1e3 * x:.0f} mm from the gate",
        )
    top.set_ylabel("pressure above the air (bar)")
    top.legend(frameon=False, loc="upper right")
    top.set_title("pressure in the cavity: fill, hold, let go")
    middle.plot(vof["time"], 1e6 * vof["pvt_mass"], color="0.15", lw=1.6)
    middle.set_ylabel("weight of the part (mg)")
    middle.set_xlabel("time (s)")
    for ax in (top, middle):
        ax.grid(alpha=0.25)
        ax.set_xlim(0.0, trace["time"][-1])
    pc = PolyCollection(
        [c for c, m in zip(cells, melt, strict=True) if m],
        array=shrink[melt],
        cmap="viridis",
        edgecolors="face",
        linewidths=0.15,
    )
    bottom.add_collection(pc)
    bottom.set_facecolor(AIR)
    bottom.set_xlim(0.0, 1e3 * upper[0])
    bottom.set_ylim(0.0, 1e3 * upper[1])
    bottom.set_aspect(3.0)
    bottom.set_xlabel("x (mm)")
    bottom.set_ylabel("y (mm)")
    bottom.set_title("shrinkage still to come at the end, height drawn three times")
    fig.colorbar(pc, ax=bottom, label="% of the volume", pad=0.01, fraction=0.03)
    fig.savefig(os.path.join(out, "mould_packing_cycle.png"), dpi=58)
    plt.close(fig)


def held(setup):
    """The holding pressure of a case above the air (bar): the sum of the
    first two steps of its gate."""
    text = setup["boundary"]["xmin"]["pressure"]
    steps = [float(v) for v in re.findall(r"[+]\s*([0-9.]+e[0-9]+)\*min", text)]
    return sum(steps[:2]) / 1e5


def weight(out, runs):
    fig, ax = plt.subplots(figsize=(14.0, 5.2), constrained_layout=True)
    runs = sorted(runs, key=lambda r: held(case(r)))
    shades = plt.get_cmap("plasma")(np.linspace(0.1, 0.8, len(runs)))
    for run, shade in zip(runs, shades, strict=True):
        vof = table(run, "vof.csv")
        ax.plot(
            vof["time"],
            1e6 * vof["pvt_mass"],
            color=shade,
            lw=1.6,
            label=f"held at {held(case(run)):.0f} bar",
        )
    ax.set_xlabel("time (s)")
    ax.set_ylabel("weight of the part (mg)")
    ax.set_xlim(0.0, None)
    lowest = min(table(r, "vof.csv")["pvt_mass"][-1] for r in runs)
    highest = max(table(r, "vof.csv")["pvt_mass"].max() for r in runs)
    ax.set_ylim(1e6 * lowest * 0.97, 1e6 * highest * 1.004)
    ax.grid(alpha=0.25)
    ax.legend(frameon=False, loc="lower right")
    fig.savefig(os.path.join(out, "mould_packing_weight.png"), dpi=58)
    plt.close(fig)


def let_go(setup):
    """The time at which the gate pressure of a case lets go (s): the start
    of its last step."""
    text = setup["boundary"]["xmin"]["pressure"]
    return float(re.findall(r"\(t - ([0-9.]+)\)", text)[-1])


def gate_freeze(out, runs):
    setup = case(runs[0])
    air = setup["fluid"]["operating_pressure"]
    trace, vof = table(runs[0], "probes.csv"), table(runs[0], "vof.csv")
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(14.0, 5.6), constrained_layout=True
    )
    for (name, x), colour in zip(probes(setup), COLOURS, strict=False):
        left.plot(
            trace["time"],
            (trace[f"{name}_p"] - air) / 1e5,
            color=colour,
            lw=1.6,
            label=f"{1e3 * x:.0f} mm from the inlet",
        )
    text = setup["boundary"]["xmin"]["pressure"]
    machine = [
        eval(text, {"__builtins__": {}, "min": min, "max": max, "t": t}) - air
        for t in trace["time"]
    ]
    left.plot(
        trace["time"],
        np.array(machine) / 1e5,
        color="0.5",
        lw=0.9,
        ls="--",
        label="in front of the gate",
    )
    left.set_xlabel("time (s)")
    left.set_ylabel("pressure above the air (bar)")
    left.set_xlim(0.0, trace["time"][-1])
    left.legend(frameon=False, loc="center right")
    left.set_title("cavity pressure behind a gate that freezes")
    ordered = sorted(runs, key=lambda r: let_go(case(r)))
    shades = plt.get_cmap("plasma")(np.linspace(0.1, 0.85, len(ordered)))
    for run, shade in zip(ordered, shades, strict=True):
        v = table(run, "vof.csv")
        right.plot(
            v["time"],
            1e6 * v["pvt_mass"],
            color=shade,
            lw=1.6,
            label=f"let go at {let_go(case(run)):g} s",
        )
    lowest = min(table(r, "vof.csv")["pvt_mass"][-1] for r in runs)
    right.set_ylim(1e6 * lowest * 0.985, 1e6 * vof["pvt_mass"].max() * 1.004)
    right.set_xlim(0.0, vof["time"][-1])
    right.set_xlabel("time (s)")
    right.set_ylabel("weight of the part (mg)")
    right.legend(frameon=False, loc="lower right")
    right.set_title("weight of the part by the holding time")
    for ax in (left, right):
        ax.grid(alpha=0.25)
    fig.savefig(os.path.join(out, "mould_packing_gate.png"), dpi=58)
    plt.close(fig)


def main():
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    args = sys.argv[1:]
    gates = []
    if "--gate" in args:
        k = args.index("--gate")
        args, gates = args[:k], args[k + 1 :]
    out = args[0]
    os.makedirs(out, exist_ok=True)
    if args[1] != "-":
        diffusion(out, args[1])
    cycle(out, args[2])
    weight(out, args[2:])
    if gates:
        gate_freeze(out, gates)


if __name__ == "__main__":
    main()
