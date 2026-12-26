"""A triple-glazed window in winter: two closed gas gaps and the outdoor air
(D194, stage MF-B, check V7.34).

cht_triple_glazing.png: the temperature, the vertical velocity in the gaps
and the temperature profile across the window at three heights.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.cht_triple_glazing OUT_DIR RUN
    python3 -m tools.plot.cht_triple_glazing --check RUN

with the output directory of

    target/release/foehn flow examples/cases/flow/cht_triple_glazing.toml --out output/triple_glazing
"""
import json
import os
import sys

import numpy as np

from tools.plot.turbulence_fields import read

H, DEPTH = 0.5, 0.001
STRETCH = 5.0
G, R = 9.81, 8.314462618
# x of the faces of the layers (m)
X = [0.0, 0.004, 0.018, 0.022, 0.032, 0.036, 0.076]
PANE = 1.0  # W/(m K)
# name, left and right face, M (kg/mol), μ (Pa s), c_p (J/(kg K)), k (W/(m K))
GAPS = [
    ("argon", X[1], X[2], 0.039948, 2.164e-5, 519.0, 0.01684),
    ("krypton", X[3], X[4], 0.083798, 2.4e-5, 245.0, 0.0090),
]
FILL_P, FILL_T = 101325.0, 293.15


def grid(quads, values):
    """Cell values on the (y, x) grid of the mesh with its cell centres."""
    c = quads.mean(axis=1)
    order = np.lexsort((c[:, 0], c[:, 1].round(9)))
    nx = np.unique(c[:, 0].round(9)).size
    c = c[order].reshape(-1, nx, 2)
    return c[0, :, 0], c[:, 0, 1], values[order].reshape(-1, nx)


def face_temperature(x, t, face, k_left, k_right):
    """Mean temperature of the face at `face` from the cells beside it."""
    i = np.searchsorted(x, face)
    a, b = k_left / (face - x[i - 1]), k_right / (x[i] - face)
    return ((a * t[:, i - 1] + b * t[:, i]) / (a + b)).mean()


def gaps(run):
    """Per gap: p₀ of the solver and from the mass and the temperatures of
    the cells, the Nusselt number and the one of the conduction regime."""
    quads, _, d = read(os.path.join(run, "fields.vtkhdf"))
    with open(os.path.join(run, "flow.json"), encoding="utf-8") as f:
        solve = json.load(f)["solves"][-1]
    parts = {p["regions"]: p for p in solve["density"]["closed_parts"]}
    walls = {b["boundary"]: b["heat_flow"] for b in solve["scalars"][0]["boundaries"] if "heat_flow" in b}
    q = walls["xmin"] / (H * DEPTH)
    x, _, t = grid(quads, d["temperature"])
    span = np.ptp(quads[:, :, 0], axis=1) * np.ptp(quads[:, :, 1], axis=1) * DEPTH
    cx = quads[:, :, 0].mean(axis=1)
    rows = []
    for name, left, right, m, mu, cp, k in GAPS:
        inside = (cx > left) & (cx < right)
        mass = FILL_P * m / (R * FILL_T) * span[inside].sum()
        p0 = mass * R / (m * (span[inside] / d["temperature"][inside]).sum())
        warm = face_temperature(x, t, left, PANE, k)
        cold = face_temperature(x, t, right, k, PANE)
        mean, gap = 0.5 * (warm + cold), right - left
        rho = parts[name]["p0"] * m / (R * mean)
        ra = G * (warm - cold) / mean * gap**3 * rho**2 * cp / (mu * k)
        rows.append({
            "name": name, "p0": parts[name]["p0"], "p0_mass": p0, "warm": warm, "cold": cold, "ra": ra,
            "nu": q * gap / (k * (warm - cold)), "nu_theory": 1.0 + ra / (720.0 * H / gap),
        })
    return rows, walls, q


def out_of_band(rows, walls):
    """The names of the numbers that are out of their bands."""
    wrong = []
    if abs(walls["interface-panes"] / walls["xmin"] - 1.0) > 1e-3:
        wrong.append("ledger")
    for g in rows:
        if abs(g["p0"] / g["p0_mass"] - 1.0) > 1e-5:
            wrong.append(f"p0 of {g['name']}")
        if abs(g["nu"] / g["nu_theory"] - 1.0) > 0.03:
            wrong.append(f"Nu of {g['name']}")
    return wrong


def check(run):
    """Prints the numbers of the example; returns what is out of its band."""
    rows, walls, q = gaps(run)
    print(f"heat through the window {q:.2f} W/m² (without radiation), U = {q / 30.0:.3f} W/(m² K)")
    balance = walls["interface-panes"] / walls["xmin"] - 1.0
    print(f"into the air against out of the room {balance:+.2e}")
    for g in rows:
        print(f"{g['name']}: p0 {g['p0']:.1f} Pa ({(g['p0'] - FILL_P) / 100.0:+.1f} mbar), from mass and temperatures "
              f"{g['p0_mass']:.1f} Pa; {g['warm'] - 273.15:.2f} to {g['cold'] - 273.15:.2f} °C, Ra {g['ra']:.0f}, "
              f"Nu {g['nu']:.3f}, conduction regime {g['nu_theory']:.3f}")
    return out_of_band(rows, walls)


def image(out, run):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection

    rows, _, _ = gaps(run)
    quads, _, d = read(os.path.join(run, "fields.vtkhdf"))
    q = quads * np.array([STRETCH * 1000.0, 1000.0])
    zone = quads[:, :, 0].mean(axis=1)
    solid = np.zeros(zone.size, bool)
    for a, b in ((X[0], X[1]), (X[2], X[3]), (X[4], X[5])):
        solid |= (zone > a) & (zone < b)
    fig, axs = plt.subplots(1, 3, figsize=(13.0, 7.2), constrained_layout=True, width_ratios=[1.0, 1.0, 1.25])
    t = d["temperature"] - 273.15
    v = np.ma.masked_where(solid, d["velocity_y"] * 1000.0)
    for ax, values, cmap, kw, label in (
        (axs[0], t, "turbo", {"clim": (-10.0, 20.0)}, "temperature (°C)"),
        (axs[1], v, "RdBu_r", {"clim": (-60.0, 60.0)}, "vertical velocity (mm/s; outdoor air 2000)"),
    ):
        pc = PolyCollection(q, array=values, cmap=cmap, edgecolors="face", linewidths=0.2, **kw)
        pc.cmap.set_bad("0.55")
        ax.add_collection(pc)
        ax.set_xlim(0.0, STRETCH * 1000.0 * X[-1])
        ax.set_ylim(0.0, 1000.0 * H)
        ax.set_xticks([STRETCH * 1000.0 * x for x in X])
        ax.set_xticklabels([f"{1000.0 * x:g}" for x in X], fontsize=8)
        ax.set_xlabel(f"x (mm, ×{STRETCH:g})")
        ax.set_ylabel("y (mm)")
        plt.colorbar(pc, ax=ax, label=label, pad=0.02, extend="max" if values is v else "neither")
    for a, b, text in ((X[1], X[2], "argon"), (X[3], X[4], "krypton"), (X[5], X[6], "outdoor air, turbulent")):
        axs[1].text(STRETCH * 500.0 * (a + b), 250.0, text, rotation=90, ha="center", va="center", fontsize=10,
                    bbox={"fc": "w", "ec": "none", "alpha": 0.7, "pad": 2.0})
    ax = axs[2]
    x, y, tg = grid(quads, t)
    for h, c in ((0.05, "#1b9e77"), (0.25, "#d95f02"), (0.45, "#7570b3")):
        ax.plot(1000.0 * x, tg[np.abs(y - h).argmin()], color=c, lw=1.8, label=f"y = {1000.0 * h:g} mm")
    for a, b in ((X[0], X[1]), (X[2], X[3]), (X[4], X[5])):
        ax.axvspan(1000.0 * a, 1000.0 * b, color="0.8", lw=0)
    for g, (_, a, b, *_rest) in zip(rows, GAPS):
        ax.text(500.0 * (a + b), -13.2, f"{g['name']}\n{g['p0'] / 100.0:.0f} mbar", ha="center", va="center", fontsize=9)
    ax.text(56.0, -13.2, "outdoor air\n1013 mbar", ha="center", va="center", fontsize=9)
    ax.set_xlim(0.0, 1000.0 * X[-1])
    ax.set_ylim(-15.0, 20.0)
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("temperature (°C)")
    ax.grid(alpha=0.3)
    ax.legend(loc="upper right")
    fig.savefig(os.path.join(out, "cht_triple_glazing.png"), dpi=90)


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    if sys.argv[1] == "--check":
        wrong = check(sys.argv[2])
        sys.exit("out of its band: " + ", ".join(wrong) if wrong else 0)
    image(*sys.argv[1:])


if __name__ == "__main__":
    main()
