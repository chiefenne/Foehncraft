"""Where a cavitating flow erodes the plate of the LEGI rig (step 36, stage
CV6): the erosion indicators of `two_fluid_cavitation_erosion.toml` against
the places where the experiment found damage.

    foehn flow examples/cases/flow/two_fluid_cavitation_erosion.toml --out OUT
    python3 examples/studies/radial_nozzle/compare.py OUT [OUT2 ...] [--chart FILE]

Reads `erosion_plate.csv`, `erosion_upper.csv`, `erosion.csv` and
`cavitation.csv` of each run and prints for the plate and the upper wall
the radius of the largest collapse energy, the radii between which it is
above half of that, the radii that hold the middle 80 % of the energy
outside r = 11 mm, the share of the collapse energy that reached the
walls, and the strongest frequencies of the vapour volume.

Published (rig of LEGI Grenoble, inlet 31 m/s, 10.1 bar at the outlet,
cavitation number 0.9): the plate erodes between radii of 19 and 32 mm,
deepest at about 22 mm; the upper wall between 17 and 27 mm and next to the
inlet edge up to 11 mm (Franc, Riondet, Karimi & Chahine 2011, J. Fluids
Eng. 133, 121301, as quoted by Arabnejad, Svennberg & Bensow 2021, Wear
464-465, 203529).
"""

import math
import sys
from pathlib import Path

PLATE = (19.0, 32.0, 22.0)  # mm: from, to, deepest
UPPER = (17.0, 27.0)
EDGE = (8.0, 11.0)  # mm: also eroded on the upper wall, next to the inlet edge


def table(path):
    lines = [x for x in Path(path).read_text().splitlines() if x and x[0] != "#"]
    rows = [[float(v) for v in x.split(",")] for x in lines[1:]]
    return {n: [r[i] for r in rows] for i, n in enumerate(lines[0].split(","))}


def wall(run, name):
    """(r in mm, energy in J/m2, aggressiveness in W/m2, area) by radius."""
    t = table(Path(run) / f"erosion_{name}.csv")
    return sorted(zip([1e3 * math.hypot(y, z) for y, z in zip(t["y"], t["z"])], t["energy"], t["aggressiveness"], t["area"]))


def smooth(rows, column, width=0.5):
    """The area mean over `width` mm about each face: the cells of the
    mesh are finer than any pit pattern."""
    out = []
    for r, *_ in rows:
        near = [q for q in rows if abs(q[0] - r) <= width]
        out.append(sum(q[column] * q[3] for q in near) / sum(q[3] for q in near))
    return out


def places(run, name):
    """Radii (mm) of the peak, of half of it, and of the middle 80 %."""
    rows = [r for r in wall(run, name) if r[0] > EDGE[1]]
    e = smooth(rows, 1)
    top = max(range(len(rows)), key=lambda i: e[i])
    lo = hi = top
    while lo > 0 and e[lo - 1] > 0.5 * e[top]:
        lo -= 1
    while hi < len(rows) - 1 and e[hi + 1] > 0.5 * e[top]:
        hi += 1
    total, acc, middle = sum(r[1] * r[3] for r in rows), 0.0, []
    for r in rows:
        acc += r[1] * r[3]
        if len(middle) < 1 and acc >= 0.1 * total:
            middle.append(r[0])
        if len(middle) == 1 and acc >= 0.9 * total:
            middle.append(r[0])
    return {"peak": rows[top][0], "half": (rows[lo][0], rows[hi][0]), "middle": tuple(middle), "energy": e[top]}


def frequencies(run, start, count=3):
    """The strongest frequencies (Hz) of the vapour volume after `start` (s)."""
    import numpy as np

    t = table(Path(run) / "cavitation.csv")
    x = np.array([(a, v) for a, v in zip(t["time"], t["vapour_volume"]) if a >= start])
    if len(x) < 64:
        return []
    grid = np.linspace(x[0, 0], x[-1, 0], len(x))
    v = np.interp(grid, x[:, 0], x[:, 1])
    v = (v - v.mean()) * np.hanning(len(v))
    a = np.abs(np.fft.rfft(v, 4 * len(v)))
    f = np.fft.rfftfreq(4 * len(v), grid[1] - grid[0])
    tops = [i for i in range(1, len(a) - 1) if a[i] > a[i - 1] and a[i] >= a[i + 1] and f[i] > 1.0 / (grid[-1] - grid[0])]
    return [round(float(f[i])) for i in sorted(tops, key=lambda i: -a[i])[:count]]


def chart(path, runs):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 1, figsize=(9.5, 7.0), sharex=True, constrained_layout=True)
    for ax, name, band in zip(axes, ("plate", "upper"), (PLATE, UPPER)):
        ax.axvspan(band[0], band[1], color="#bbbbbb", alpha=0.5, label=f"eroded in the experiment, {band[0]:.0f} to {band[1]:.0f} mm")
        if name == "upper":
            ax.axvspan(*EDGE, color="#bbbbbb", alpha=0.5)
        if len(band) > 2:
            ax.axvline(band[2], color="black", ls="--", lw=1.2, label=f"deepest in the experiment, about {band[2]:.0f} mm")
        for (label, run), colour in zip(runs, ("#d62728", "#1f77b4", "#2ca02c", "#9467bd")):
            rows = [r for r in wall(run, name) if r[0] > EDGE[0]]
            e = smooth(rows, 1)
            g = smooth(rows, 2)
            ax.plot([r[0] for r in rows], [v / max(e) for v in e], color=colour, lw=2, label=f"{label}, energy")
            ax.plot([r[0] for r in rows], [v / max(g) for v in g], color=colour, lw=1.4, ls=":", label=f"{label}, aggressiveness")
        ax.set_ylabel("share of the largest value")
        ax.set_title({"plate": "Plate", "upper": "Upper wall"}[name], fontsize=11)
        ax.set_xlim(EDGE[0], 50)
        ax.set_ylim(0, 1.08)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=9)
    axes[-1].set_xlabel("radius (mm)")
    fig.savefig(path, dpi=110)
    print(f"wrote {path}")


def main():
    args = sys.argv[1:]
    to = args[args.index("--chart") + 1] if "--chart" in args else None
    runs = [a for i, a in enumerate(args) if a != "--chart" and (i == 0 or args[i - 1] != "--chart")]
    runs = [a.split("=", 1) if "=" in a else (Path(a).name, a) for a in runs]
    print(f"measured: plate {PLATE[0]:.0f} to {PLATE[1]:.0f} mm, deepest about {PLATE[2]:.0f} mm; upper wall {UPPER[0]:.0f} to {UPPER[1]:.0f} mm")
    for label, run in runs:
        t = table(Path(run) / "erosion.csv")
        last = {k: v[-1] for k, v in t.items()}
        for name in ("plate", "upper"):
            p = places(run, name)
            print(
                f"{label}, {name}: largest at {p['peak']:.1f} mm ({p['energy']:.3g} J/m2), above half of it "
                f"{p['half'][0]:.1f} to {p['half'][1]:.1f} mm, middle 80 % {p['middle'][0]:.1f} to {p['middle'][1]:.1f} mm"
            )
            rows = [q for q in wall(run, name) if q[0] > EDGE[1]]
            g = smooth(rows, 2)
            print(f"{label}, {name}: aggressiveness largest at {rows[g.index(max(g))][0]:.1f} mm ({max(g):.3g} W/m2)")
        begin = next(a for a, e in zip(t["time"], t["collapse_energy"]) if e > 0.0)
        print(
            f"{label}: {last['wall_energy'] / last['released_energy']:.3f} of the energy sent off reached the walls; "
            f"held {last['held_energy'] / last['collapse_energy']:.3f}, taken back {last['returned_energy'] / last['collapse_energy']:.3f}; "
            f"vapour volume at {frequencies(run, begin)} Hz"
        )
    if to:
        chart(to, runs)


if __name__ == "__main__":
    main()
