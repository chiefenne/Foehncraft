"""Melting and solidification, stage M1: castings.

casting_boss.png: a boss that its feeder cannot reach, and the same casting
with a thicker plate: the temperature, the solidification time, the pools of
melt over time, the criterion of Niyama.
casting_front.png: the two fronts of an alloy against the exact solution, and
the freezing paths of aluminium with 4.5 % copper.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.casting OUT_DIR THIN_RUN THICK_RUN FRONT_RUN

with the output directories of

    F="target/release/foehn flow examples/cases/flow"
    $F/casting_boss_mould.toml --out output/boss
    $F/casting_boss_mould.toml --out output/boss_thick \\
        --set 'regions.mould.zones=["bottom", "left", "over_plate", "over_boss", "right"]'
    $F/casting_eutectic_front.toml --out output/front
"""
import math
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.melting import case, frame, table

AT = 100  # the step of the temperature pictures
TIME = "solidification_time"
MELT = "#fff1c9"


def metal(quads, setup):
    """Which cells belong to the casting."""
    centre = np.array([np.mean(q, axis=0) for q in quads])
    inside = np.ones(len(quads), dtype=bool)
    solid = setup["regions"]["mould"]["zones"] + setup["regions"]["sleeve"]["zones"]
    for b in (b for b in setup["mesh"]["generate"]["zones"] if b["name"] in solid):
        lo, hi = b["lower"], b["upper"]
        inside &= ~np.all([(centre[:, i] > lo[i]) & (centre[:, i] < hi[i]) for i in (0, 1)], axis=0)
    return inside


def panel(ax, quads, values, colours, limits, title):
    pc = PolyCollection([np.asarray(q) * 1e3 for q in quads], array=values, cmap=colours,
                        edgecolors="face", linewidths=0.2)
    pc.set_clim(*limits)
    ax.add_collection(pc)
    ax.set_facecolor("#9aa3ad")
    ax.set_aspect("equal")
    ax.set_xlim(0, 200)
    ax.set_ylim(0, 120)
    ax.set_title(title, loc="left", fontsize=11)
    ax.set_ylabel("y (mm)")
    return pc


def boss(out, runs):
    fig, axes = plt.subplots(3, 2, figsize=(14.0, 13.0), constrained_layout=True)
    names = ("plate of 10 mm", "plate of 34 mm")
    dt = case(runs[0])["time"]["time_step"]
    ends = []
    for run in runs:
        quads, _, d = frame(run, round(case(run)["time"]["end_time"] / dt))
        inside = metal(quads, case(run))
        ends.append((quads, d, inside))
    latest = max(np.array(d[TIME])[i].max() for _, d, i in ends)
    for column, (run, name, (quads, d, inside)) in enumerate(zip(runs, names, ends)):
        q, _, early = frame(run, AT)
        a = panel(axes[0, column], q, np.array(early["temperature"]), "inferno", (450, 950),
                  f"{name}: temperature after {AT * dt:.0f} s")
        ax = axes[1, column]
        left = inside & (np.array(d[TIME]) < 0)
        ax.add_collection(PolyCollection([np.asarray(c) * 1e3 for c, w in zip(quads, left) if w], facecolor=MELT,
                                         edgecolor=MELT))
        t = np.ma.masked_less(np.ma.masked_array(np.array(d[TIME]), ~inside), 0)
        b = panel(axes[1, column], quads, t, "turbo", (0, latest), f"{name}: time at which it froze (pale: still freezing)")
        for ax in axes[:2, column]:
            ax.set_xlabel("x (mm)")
        c = table(os.path.join(run, "casting.csv"))
        axes[2, 0].step(c["time"], c["fluid_pools"], where="post", lw=2, label=name)
    fig.colorbar(a, ax=axes[0, :], label="temperature (K)", shrink=0.8)
    fig.colorbar(b, ax=axes[1, :], label="solidification time (s)", shrink=0.8)
    axes[2, 0].set_ylabel("pools of melt that do not touch")
    axes[2, 0].set_yticks([0, 1, 2])
    axes[2, 0].set_xlabel("time (s)")
    axes[2, 0].grid(alpha=0.3)
    axes[2, 0].legend()
    quads, d, inside = ends[0]
    n = np.array(d["niyama"]) * 1e-3 / 60**0.5
    c = panel(axes[2, 1], quads, np.ma.masked_array(n, ~inside | (n < 0)), "viridis", (0, np.percentile(n[inside & (n > 0)], 95)),
              "plate of 10 mm: criterion of Niyama (dark: pores)")
    axes[2, 1].set_xlabel("x (mm)")
    fig.colorbar(c, ax=axes[2, :], label="G/√(cooling rate) (√(K min)/mm)", shrink=0.8)
    fig.savefig(os.path.join(out, "casting_boss.png"), dpi=100)
    plt.close(fig)


def front(out, run):
    k = {n: v for n, v in case(run)["constants"].items() if not isinstance(v, str)}
    alpha = 150.0 / (2550.0 * 1050.0)
    am = 150.0 / (2550.0 * (1050.0 + 3.9e5 * 0.9 / (k["Tl"] - k["Te"])))
    t = case(run)["time"]["end_time"]
    s, m = (2 * math.sqrt(v * t) for v in (alpha, am))
    a, b = (2 * k[n] * math.sqrt(t) for n in "ab")
    erf = math.erf

    def exact(x):
        if x < a:
            return k["Tw"] + (k["Te"] - k["Tw"]) * erf(x / s) / erf(a / s)
        if x < b:
            return k["Te"] + (k["Tl"] - k["Te"]) * (erf(x / m) - erf(a / m)) / (erf(b / m) - erf(a / m))
        return k["T0"] - (k["T0"] - k["Tl"]) * math.erfc(x / s) / math.erfc(b / s)

    fig, (left, right) = plt.subplots(1, 2, figsize=(14.0, 4.8), constrained_layout=True)
    p = table(os.path.join(run, "line_profile.csv"))
    x = np.linspace(0, 0.08, 400)
    left.plot(x * 1e3, [exact(v) for v in x], color="black", lw=1.4, label="exact (Tien & Geiger)")
    keep = p["x"] < 0.08
    left.plot(p["x"][keep][::4] * 1e3, p["temperature"][keep][::4], "o", ms=4, color="tab:red", label="cells")
    left.axvspan(0, a * 1e3, color="tab:blue", alpha=0.14, label="solid")
    left.axvspan(a * 1e3, b * 1e3, color="tab:orange", alpha=0.16, label="mush")
    left.set_xlabel("x (mm)")
    left.set_ylabel("temperature (K)")
    left.set_title(f"An alloy {t:.0f} s after the wall went cold")
    left.legend()
    tm, tl, te, part = 933.5, 919.0, 821.4, 0.17
    temps = np.linspace(te, tl, 300)
    scheil = ((tm - temps) / (tm - tl)) ** (-1 / (1 - part))
    lever = np.clip(1 - (tl - temps) / ((1 - part) * (tm - temps)), 0, 1)
    right.plot(temps, (temps - te) / (tl - te), color="grey", ls="--", label='path = "linear"')
    right.plot(temps, lever, color="tab:green", lw=2, label='path = "lever"')
    right.plot(temps, scheil, color="tab:purple", lw=2, label='path = "scheil"')
    right.plot([te, te], [0, scheil[0]], color="tab:purple", lw=2)
    right.annotate(f"{100 * scheil[0]:.0f} % freezes as eutectic", (te, scheil[0] / 2), (te + 8, 0.25),
                   arrowprops={"arrowstyle": "->"})
    right.set_xlabel("temperature (K)")
    right.set_ylabel("liquid fraction")
    right.set_title("Aluminium with 4.5 % copper")
    right.legend()
    for ax in (left, right):
        ax.grid(alpha=0.3)
    fig.savefig(os.path.join(out, "casting_front.png"), dpi=100)
    plt.close(fig)


def main():
    if len(sys.argv) != 5 or "-h" in sys.argv:
        sys.exit(__doc__)
    boss(sys.argv[1], sys.argv[2:4])
    front(sys.argv[1], sys.argv[4])


if __name__ == "__main__":
    main()
