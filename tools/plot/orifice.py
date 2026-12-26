"""A sharp-edged orifice against the exact slot and the measured hole (step 33,
stage AS9, check V17).

orifice_fields.png: the Mach number of the round orifice, one picture per run.
orifice_coefficient.png: the flow coefficient over the pressure ratio, the
slot with its exact solution and the round orifice with the measurements.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.orifice OUT_DIR RUN [RUN ...] [--slot RUN ...]
    python3 -m tools.plot.orifice --numbers RUN [RUN ...]
    python3 -m tools.plot.orifice --exact RATIO [RATIO ...]

with output directories of examples/cases/flow/sharp_edged_orifice.toml and
sharp_edged_slot.toml. RATIO is the total pressure over the pressure outside.

The flow coefficient is the mass flow over that of a flow without losses
through the whole open area, at Mach 1 from a ratio of 1.893 on.

Slot: a plane jet out of an endless vessel, the solution of S. A. Chaplygin
(1902, NACA TM 1063) in the plane of speed and direction, up to Mach 1 on
the edge of the jet. Hole: the fit of E. E. Callaghan & D. T. Bowden, NACA TN
1947 (1949) to their measurements on round holes of 0.375 to 0.625 inch in
a plate of 1/16 inch, ratios 1.15 to 3.2, Reynolds numbers up to 7e5; their
flow meter was accurate to 2 %.
"""

import argparse
import math
import os

from tools.plot.poppet_valve import absolute, conditions, panel, save, table

GAMMA = 1.4
RADIUS, HALF_HEIGHT = 7.9375e-3, 5.0e-3  # m, examples/meshes/orifice.py


def mach_of(ratio, gamma=GAMMA):
    """The Mach number of a flow without losses to the outside, at most 1."""
    return min(1.0, math.sqrt(2.0 / (gamma - 1.0) * (ratio ** ((gamma - 1.0) / gamma) - 1.0)))


def slot(ratio, gamma=GAMMA, terms=80, steps=6000):
    """Chaplygin's contraction coefficient of a plane jet out of a slot in the wall of an endless vessel.

    With tau = (speed over the largest speed)^2 the stream function is the sum over n of
    psi_n(tau) sin(2 n theta), and x_n = tau psi_n' / (n psi_n) follows the Riccati equation integrated here
    from x_n = 1 at rest. The width of the slot over that of the jet is
    1 + (8/pi) sum (-1)^(n+1) n x_n(tau_1) / (4 n^2 - 1), 1 + 2/pi for a liquid."""
    import numpy as np

    if ratio > (0.5 * (gamma + 1.0)) ** (gamma / (gamma - 1.0)) * (1.0 + 1e-3):
        raise ValueError("Chaplygin's solution ends where the edge of the jet reaches Mach 1")
    b = 1.0 / (gamma - 1.0)
    n = np.arange(1, terms + 1.0)
    end = math.log(1.0 - ratio ** (-(gamma - 1.0) / gamma))

    def slope(s, x):
        t = math.exp(s)
        return n * ((1.0 - (2.0 * b + 1.0) * t) / (1.0 - t) - x * x) - b * x * t / (1.0 - t)

    x, s, h = np.ones(terms), end - 12.0, 12.0 / steps
    for _ in range(steps):
        k1 = slope(s, x)
        k2 = slope(s + 0.5 * h, x + 0.5 * h * k1)
        k3 = slope(s + 0.5 * h, x + 0.5 * h * k2)
        x, s = x + h / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + slope(s + h, x + h * k3)), s + h
    partial = np.cumsum((-1.0) ** (n + 1.0) * n * x / (4.0 * n * n - 1.0))[-24:]
    while len(partial) > 1:  # the mean of neighbouring sums of an alternating series
        partial = 0.5 * (partial[1:] + partial[:-1])
    return 1.0 / (1.0 + 8.0 / math.pi * float(partial[0]))


def hole(ratio, reynolds):
    """Measured flow coefficient of a round hole (equations on page 6 of NACA TN 1947)."""
    theta = 0.151 * ratio + 0.44 if ratio < 2.09 else 0.060 * ratio + 0.636
    return theta * (0.948 + 4.83 / (reynolds * 1e-4 + 53.8))


def coefficient(run):
    """A run: pressure ratio, flow coefficient, Reynolds number of the jet, the reference and what it is."""
    case, r, gamma = conditions(run)
    inlet = case["boundary"]["inlet"]
    p0, t0 = absolute(case, inlet["total_pressure"]), inlet["total_temperature"]
    ratio = p0 / absolute(case, case["boundary"]["outlet"]["pressure"])
    mach = mach_of(ratio, gamma)
    fan = 1.0 + 0.5 * (gamma - 1.0) * mach**2
    flux = p0 * math.sqrt(gamma / (r * t0)) * mach * fan ** (-0.5 * (gamma + 1.0) / (gamma - 1.0))
    round_hole = "wedge" in case["mesh"]
    area = (
        math.pi * RADIUS**2 * case["mesh"]["wedge"] / 360.0
        if round_hole
        else HALF_HEIGHT * case["mesh"]["thickness"]
    )
    flow = {row["boundary"]: float(row["mass_flow"]) for row in table(os.path.join(run, "boundaries.csv"))}
    t = t0 / fan
    viscosity = 1.716e-5 * (t / 273.15) ** 1.5 * (273.15 + 110.4) / (t + 110.4)
    reynolds = flux * 2.0 * (RADIUS if round_hole else HALF_HEIGHT) / viscosity
    return {
        "ratio": ratio,
        "computed": -flow["inlet"] / area / flux,
        "reynolds": reynolds,
        "round": round_hole,
        "reference": hole(ratio, reynolds) if round_hole else slot(ratio, gamma),
    }


def describe(run):
    v = coefficient(run)
    kind, source = ("round hole", "measured") if v["round"] else ("slot", "exact")
    return (
        f"{kind}, pressure ratio {v['ratio']:.3f}: flow coefficient {v['computed']:.4f}, {source} "
        f"{v['reference']:.4f} ({100 * (v['computed'] / v['reference'] - 1):+.1f} %)"
    )


def read(path):
    """The faces of the cells on one plane of the wedge (n, 4, 2) in (x, radius), millimetres, and the fields."""
    import h5py
    import numpy as np

    from tools.plot.vtkhdf import internal

    with h5py.File(path, "r") as f:
        g = internal(f)
        points, nodes, offsets = g["Points"][:], g["Connectivity"][:], g["Offsets"][:]
        data = {k: g["CellData"][k][:] for k in g["CellData"]}
    if "mach" not in data:
        raise SystemExit(f"{path} has no field 'mach'; it has: {', '.join(sorted(data))}")
    size, quads = np.diff(offsets), np.empty((len(offsets) - 1, 4, 2))
    for corners in np.unique(size):  # a hexahedron, or a prism with two nodes on the axis
        cells = np.flatnonzero(size == corners)
        p = points[nodes[offsets[cells][:, None] + np.arange(corners)]]
        r = np.hypot(p[:, :, 1], p[:, :, 2])
        key = np.where(r < 1e-9, -np.inf, p[:, :, 2])
        four = np.argsort(key, axis=1, kind="stable")[:, :4]
        quads[cells] = np.stack([np.take_along_axis(a, four, axis=1) for a in (p[:, :, 0], r)], axis=2)
    c = quads - quads.mean(axis=1, keepdims=True)
    order = np.argsort(np.arctan2(c[:, :, 1], c[:, :, 0]), axis=1)
    return np.take_along_axis(quads, order[:, :, None], axis=1) * 1e3, data


def draw_fields(out, runs):
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize

    from tools.plot.colormaps import RAINBOW

    box = (-14.0, 60.0, 0.0, 20.0)
    runs = sorted(runs, key=lambda run: coefficient(run)["ratio"])
    fig, axes = plt.subplots(len(runs), 1, figsize=(9.5, 3.0 * len(runs) + 0.6), squeeze=False, constrained_layout=True)
    for ax, run in zip(axes[:, 0], runs):
        v = coefficient(run)
        quads, data = read(os.path.join(run, "fields.vtkhdf"))
        drawn = panel(ax, quads, data["mach"], Normalize(0.0, 2.0), RAINBOW, box)
        ax.set_title(f"pressure ratio {v['ratio']:.1f}: flow coefficient {v['computed']:.3f}", loc="left", fontsize=10)
        ax.set_ylabel("radius (mm)")
    axes[-1, 0].set_xlabel("x (mm)")
    fig.colorbar(drawn, ax=axes[:, 0], label="Mach number", location="bottom", shrink=0.6, pad=0.02, extend="max")
    save(fig, out, "orifice_fields.png")


def draw_curve(out, runs, slots):
    import matplotlib.pyplot as plt
    import numpy as np

    fig, ax = plt.subplots(figsize=(7.6, 4.4), constrained_layout=True)
    found = sorted((coefficient(run) for run in runs), key=lambda v: v["ratio"])
    plane = sorted((coefficient(run) for run in slots), key=lambda v: v["ratio"])
    ratios = np.linspace(1.15, 3.2, 83)
    if found:
        # the Reynolds number at 1 atm outside, 294 K and 15.9 mm, between the runs
        re = np.interp(ratios, [v["ratio"] for v in found], [v["reynolds"] for v in found])
        middle = np.array([hole(p, q) for p, q in zip(ratios, re)])
        ax.fill_between(ratios, 0.98 * middle, 1.02 * middle, color="0.85", label="round hole, measured (±2 %)")
        ax.plot(ratios, middle, color="0.35", linewidth=1.2)
        ax.plot([v["ratio"] for v in found], [v["computed"] for v in found], "s", color="tab:red", label="round hole, computed")
    if plane:
        exact = np.linspace(1.02, 1.8929, 30)
        ax.plot(exact, [slot(float(p)) for p in exact], color="tab:blue", label="slot, exact")
        ax.plot([v["ratio"] for v in plane], [v["computed"] for v in plane], "o", color="tab:blue", label="slot, computed")
    ax.axvline(1.893, color="0.5", linestyle=":", linewidth=1.0)
    ax.text(1.91, 0.61, "Mach 1", fontsize=8.5, color="0.4")
    ax.set(xlabel="total pressure over the pressure outside", ylabel="flow coefficient", ylim=(0.6, 0.86))
    ax.legend(frameon=False, loc="lower right")
    save(fig, out, "orifice_coefficient.png")


def main():
    parser = argparse.ArgumentParser(description="Sharp-edged orifice against the exact slot and measurements.")
    parser.add_argument("--numbers", action="store_true")
    parser.add_argument("--exact", type=float, nargs="+", metavar="RATIO")
    parser.add_argument("--slot", nargs="*", default=[], metavar="RUN")
    parser.add_argument("paths", nargs="*")
    a = parser.parse_args()
    if a.exact:
        for ratio in a.exact:
            print(f"pressure ratio {ratio}: contraction coefficient of the slot {slot(ratio):.5f}")
    elif a.numbers:
        for run in [*a.paths, *a.slot]:
            print(describe(run))
    elif len(a.paths) >= 2:
        os.makedirs(a.paths[0], exist_ok=True)
        import matplotlib

        matplotlib.use("Agg")
        draw_fields(a.paths[0], a.paths[1:])
        draw_curve(a.paths[0], a.paths[1:], a.slot)
    else:
        parser.error("an output folder and runs, or --numbers, or --exact")


if __name__ == "__main__":
    main()
