"""The mould with its coolant over whole cycles, stage P5 (gallery entry of
the pull request).

mould_checks.png: the steel of a steady wall against the line of its
resistances, and the heat account of a closed mould over time.
mould_cycle.png: the part between its mould halves at the end of the last
cycle (the temperature of the part and of the steel), the temperature of
the cavity wall over all cycles, and the heat account of every cycle.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.mould_cycle OUT_DIR STEADY BOX CYCLE [CYCLE ...]

with the output directories of

    target/release/foehn flow examples/cases/flow/mould_wall_steady.toml --out STEADY
    target/release/foehn flow examples/cases/flow/mould_cooled_box.toml --out BOX
    target/release/foehn flow examples/cases/flow/mould_cycle_slit.toml --out CYCLE

and every further CYCLE started from the one before (`--set
mould.start_from=...`). STEADY and BOX may be `-`.
"""

import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.melting import case
from tools.plot.mould_filling import AIR, STEEL, layer, need, table

COLOURS = ("#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e")


def walls(run):
    """The steel behind the walls at the end of a run: per wall the face
    centres (m) and the layer temperatures (K), from the cavity to the
    coolant."""
    path = os.path.join(run, "mould_walls.csv")
    if not os.path.isfile(path):
        sys.exit(f"no mould_walls.csv in {run}")
    out = {}
    with open(path, encoding="utf-8") as f:
        for row in f:
            if row.startswith("#") or not row.strip():
                continue
            name, _, *values = row.strip().split(",")
            values = [float(v) for v in values]
            centre, layers = out.setdefault(name, ([], []))
            centre.append(values[:3])
            layers.append(values[3:])
    return {k: (np.array(c), np.array(t)) for k, (c, t) in out.items()}


def account(run):
    """The heat account of a run (J): what came in (through the gate and
    with the melt of the start), where it went, and what is missing."""
    t = table(run, "mould.csv")
    first = (
        t["part_heat"][0]
        + t["mould_heat"][0]
        + t["shrinkage_heat"][0]
        - t["gate_heat"][0]
    )
    came = t["gate_heat"][-1] + first
    went = {
        "to the mould": t["mould_heat"][-1],
        "left in the part": t["part_heat"][-1],
        "with the volume given up": t["shrinkage_heat"][-1],
    }
    return came, went, came - sum(went.values())


def checks(out, steady, box):
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(14.0, 5.6), constrained_layout=True
    )
    if steady:
        setup = case(steady)
        m = setup["mould"]
        (name,) = m["walls"]
        _, layers = walls(steady)[name]
        n = layers.shape[1]
        dx = m["thickness"] / n
        depth = (np.arange(n) + 0.5) * dx
        hot = setup["boundary"]["ymax"]["energy"]["temperature"]
        gap = setup["mesh"]["generate"]["upper"][1]
        k_melt = setup["vof"]["phase"][0]["conductivity"]
        film = 1.0 / m["coolant_coefficient"]
        q = (hot - m["coolant_temperature"]) / (
            gap / k_melt + m["thickness"] / m["conductivity"] + film
        )
        x = np.array([0.0, m["thickness"]])
        exact = m["coolant_temperature"] + q * (
            film + (m["thickness"] - x) / m["conductivity"]
        )
        left.plot(
            1e3 * x,
            exact - 273.15,
            color="0.3",
            lw=1.4,
            label="exact: the resistances in a row",
        )
        left.plot(
            1e3 * depth,
            layers.mean(axis=0) - 273.15,
            "o",
            color=COLOURS[1],
            ms=6,
            label="the layers of the steel",
        )
        left.axhline(
            m["coolant_temperature"] - 273.15, color=COLOURS[0], lw=1.0, ls="--"
        )
        left.annotate(
            "coolant",
            (1e3 * m["thickness"], m["coolant_temperature"] - 273.15),
            textcoords="offset points",
            xytext=(-6, 6),
            ha="right",
            color=COLOURS[0],
        )
        left.set_xlabel("depth in the steel from the cavity wall (mm)")
        left.set_ylabel("temperature (°C)")
        left.set_title(f"steady wall: {q / 1e3:.2f} kW/m² through melt, steel and film")
        left.grid(alpha=0.25)
        left.legend(frameon=False)
    else:
        left.set_axis_off()
    if box:
        t = table(box, "mould.csv")
        time = t["time"]
        right.stackplot(
            time,
            t["part_heat"],
            t["mould_stored"],
            t["coolant_heat"],
            labels=("in the part", "held by the steel", "taken by the coolant"),
            colors=(COLOURS[1], STEEL, COLOURS[0]),
            alpha=0.85,
        )
        total = t["part_heat"] + t["mould_stored"] + t["coolant_heat"]
        right.plot(time, total, color="k", lw=1.0, ls="--", label="sum")
        right.set_xlim(time[0], time[-1])
        right.set_xlabel("time (s)")
        right.set_ylabel("heat above the coolant temperature (J)")
        right.set_title(
            f"closed mould: the sum stays within {np.ptp(total) / total[0]:.0e} of itself"
        )
        right.grid(alpha=0.25)
        right.legend(frameon=False, loc="center right")
    else:
        right.set_axis_off()
    fig.savefig(os.path.join(out, "mould_checks.png"), dpi=58)
    plt.close(fig)


def plates(ax, run, setup, norm, cmap):
    """Draws the steel behind the walls of `run` that lie along x, coloured
    by its temperature (an end wall has its plate too; it is left out of
    the picture)."""
    m = setup["mould"]
    upper = setup["mesh"]["generate"]["upper"]
    polygons, values = [], []
    for name, (centre, layers) in walls(run).items():
        if name.startswith("x"):
            continue
        n = layers.shape[1]
        dx = m["thickness"] / n
        # the axis along the wall and the direction into the steel
        along = 0
        sign = -1.0 if name.endswith("min") else 1.0
        base = 0.0 if name.endswith("min") else upper[1 - along]
        s = np.sort(centre[:, along])
        half = 0.5 * (s[1] - s[0]) if len(s) > 1 else 0.5 * upper[along]
        for c, row in zip(centre, layers, strict=True):
            for j, temp in enumerate(row):
                a, b = c[along] - half, c[along] + half
                d0, d1 = base + sign * j * dx, base + sign * (j + 1) * dx
                polygons.append(1e3 * np.array([(a, d0), (b, d0), (b, d1), (a, d1)]))
                values.append(temp - 273.15)
    pc = PolyCollection(
        polygons,
        array=np.array(values),
        cmap=cmap,
        norm=norm,
        edgecolors="face",
        linewidths=0.2,
    )
    ax.add_collection(pc)
    return pc


def cycle(out, runs):
    last = runs[-1]
    setup = case(last)
    m = setup["mould"]
    upper = setup["mesh"]["generate"]["upper"]
    thick = 1e3 * m["thickness"]
    fig, (top, middle, bottom) = plt.subplots(
        3,
        1,
        figsize=(14.0, 13.5),
        constrained_layout=True,
        height_ratios=[1.5, 1.0, 1.0],
    )
    # the part and its steel at the end of the last cycle
    cells, data, _ = layer(last)
    melt = need(data, "volume_fraction", last) >= 0.5
    temp = need(data, "temperature", last) - 273.15
    steel = walls(last)
    lo = m["coolant_temperature"] - 273.15
    hi = max(t.max() for k, (_, t) in steel.items() if not k.startswith("x")) - 273.15
    sp = plates(top, last, setup, plt.Normalize(lo, hi), "cividis")
    pc = PolyCollection(
        [c for c, k in zip(cells, melt, strict=True) if k],
        array=temp[melt],
        cmap="inferno",
        edgecolors="face",
        linewidths=0.15,
    )
    top.add_collection(pc)
    top.set_facecolor(AIR)
    top.set_xlim(0.0, 1e3 * upper[0])
    top.set_ylim(-thick, 1e3 * upper[1] + thick)
    top.set_aspect("equal")
    top.set_xlabel("x (mm)")
    top.set_ylabel("y (mm)")
    end = table(last, "mould.csv")["time"][-1]
    top.set_title(
        f"cycle {len(runs)} at {end:.0f} s, when the mould opens: the part between "
        f"{thick:.0f} mm of steel on each side, coolant behind the steel"
    )
    fig.colorbar(pc, ax=top, label="part (°C)", pad=0.01, fraction=0.025)
    fig.colorbar(sp, ax=top, label="steel (°C)", pad=0.01, fraction=0.025)
    # the cavity wall over all cycles
    pause = 0.0
    start, wall_names = 0.0, m["walls"]
    name = "ymin" if "ymin" in wall_names else wall_names[0]
    peaks = []
    for k, run in enumerate(runs):
        t = table(run, "mould.csv")
        pause = case(run)["mould"].get("open_time", 0.0) if k else 0.0
        start += pause
        middle.plot(
            start + t["time"],
            t[f"{name}_surface_T"] - 273.15,
            color=COLOURS[1],
            lw=1.5,
            label="cavity wall (first layer of the steel, mean of the wall)"
            if k == 0
            else None,
        )
        if k:
            middle.axvspan(start - pause, start, color="0.9", lw=0)
        peaks.append(
            (t[f"{name}_surface_T"].max() - 273.15, t[f"{name}_surface_T"][-1] - 273.15)
        )
        start += t["time"][-1]
    middle.axhline(lo, color=COLOURS[0], lw=1.0, ls="--", label="coolant")
    middle.set_xlim(0.0, start)
    middle.set_xlabel("time over all cycles (s); grey: the mould is open")
    middle.set_ylabel("temperature (°C)")
    middle.set_title(
        "the mould warms up to its periodic state: hottest wall per cycle "
        + ", ".join(f"{p:.1f}" for p, _ in peaks)
        + " °C"
    )
    middle.grid(alpha=0.25)
    middle.legend(frameon=False, loc="lower right")
    # the account of every cycle
    width, labels = 0.16, None
    for k, run in enumerate(runs):
        came, went, missing = account(run)
        t = table(run, "mould.csv")
        bars = {
            "came in with the melt": came,
            **went,
            "to the coolant (with the pause before)": t["coolant_heat"][-1],
        }
        labels = list(bars)
        for i, (_, value) in enumerate(bars.items()):
            bottom.bar(k + 1 + (i - 2) * width, value, width, color=COLOURS[i])
        bottom.annotate(
            f"missing {100.0 * missing / came:+.1f} %",
            (k + 1, came),
            textcoords="offset points",
            xytext=(0, 4),
            ha="center",
            fontsize=9,
        )
    for i, text in enumerate(labels or []):
        bottom.bar(0, 0, color=COLOURS[i], label=text)
    bottom.set_xlim(0.4, len(runs) + 0.6)
    bottom.set_xticks(range(1, len(runs) + 1))
    bottom.set_xlabel("cycle")
    bottom.set_ylabel("heat above the coolant temperature (J)")
    bottom.set_title(
        "the heat of every cycle: in the periodic state the coolant takes what the mould gets"
    )
    bottom.set_ylim(0.0, 1.5 * max(account(run)[0] for run in runs))
    bottom.grid(alpha=0.25, axis="y")
    bottom.legend(frameon=False, ncol=3, loc="upper center")
    fig.savefig(os.path.join(out, "mould_cycle.png"), dpi=58)
    plt.close(fig)


def main():
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    out, steady, box, *runs = sys.argv[1:]
    os.makedirs(out, exist_ok=True)
    plt.rcParams.update({"font.size": 12})
    steady, box = (None if x == "-" else x for x in (steady, box))
    if steady or box:
        checks(out, steady, box)
    cycle(out, runs)
    print(f"pictures in {out}")


if __name__ == "__main__":
    main()
