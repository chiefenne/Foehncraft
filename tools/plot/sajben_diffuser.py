"""The transonic diffuser of Bogar, Sajben & Kroutil (1983) with the
all-speed form and k-ω SST (step 33, stage AS8, check V4).

sajben_diffuser_mach.png: the Mach number of the weak-shock case (exit
pressure 0.82 of the total pressure, above) and of the strong-shock case
(0.72, below), with the sonic line.

sajben_diffuser_turbulence.png: the ratio of the eddy viscosity to the
molecular one of both cases on a logarithmic scale, with the line u = 0
where the flow along the walls turns back.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.sajben_diffuser OUT_DIR WEAK_RUN STRONG_RUN

with the output directories of

    target/release/foehn flow examples/cases/flow/sajben_diffuser.toml --out output/sajben_weak
    target/release/foehn flow examples/cases/flow/sajben_diffuser.toml --out output/sajben_strong --set boundary.outlet.pressure=97216.0

`python3 -m tools.plot.sajben_diffuser --shock RUN` prints the normal
shock on the line `core` (y = h*/2): its place, the Mach number ahead of
it, the total pressure ahead of it against that of the inlet and the
total pressure behind it against the exact ratio of a normal shock at
that Mach number. No measured values are drawn or compared here (A10 of
the step page).
"""

import math
import os
import sys

import matplotlib
import tomllib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.colormaps import RAINBOW
from tools.plot.turbulence_fields import read

#: the throat height h* (m), 1.7322 in
THROAT = 1.7322 * 0.0254


def gas(run):
    """γ, R/M, the total pressure and temperature of the inlet and the
    operating pressure of a run."""
    with open(os.path.join(run, "case.resolved.toml"), "rb") as f:
        case = tomllib.load(f)
    (mat,) = case["materials"].values()
    r = 8.314462618 / mat["molar_mass"]
    cp = mat["specific_heat"]
    inlet = case["boundary"]["inlet"]
    p_op = case["fluid"]["operating_pressure"]
    # the resolved case keeps the pressures relative to the operating one
    gauge = case["fluid"].get("pressure_values") == "gauge"
    return {
        "gamma": cp / (cp - r),
        "r": r,
        "p0": inlet["total_pressure"] + (p_op if gauge else 0.0),
        "t0": inlet["total_temperature"],
        "p_op": p_op,
    }


def core(run, name="core"):
    """x, the Mach number and the total pressure along a line output."""
    g = gas(run)
    path = os.path.join(run, f"line_{name}.csv")
    header, rows = None, []
    with open(path, encoding="utf-8") as f:
        for line in f:
            if line.startswith("#"):
                continue
            cells = line.strip().split(",")
            if header is None:
                header = cells
                continue
            rows.append(dict(zip(header, map(float, cells))))
    gm = g["gamma"]
    out = []
    for q in rows:
        speed = math.sqrt(q["u"] ** 2 + q["v"] ** 2 + q["w"] ** 2)
        mach = speed / math.sqrt(gm * g["r"] * q["temperature"])
        p = q["p"] + g["p_op"]
        p0 = p * (1.0 + 0.5 * (gm - 1.0) * mach * mach) ** (gm / (gm - 1.0))
        out.append((q["x"], mach, p0))
    return out


def normal_shock_total_pressure(mach, gm):
    """p0₂/p0₁ across a normal shock at the Mach number `mach`."""
    m2 = mach * mach
    a = ((gm + 1.0) * m2 / ((gm - 1.0) * m2 + 2.0)) ** (gm / (gm - 1.0))
    b = ((gm + 1.0) / (2.0 * gm * m2 - (gm - 1.0))) ** (1.0 / (gm - 1.0))
    return a * b


def shock(run, name="core", behind=0.005, ahead=0.25):
    """The normal shock on the line `name`: the steepest fall of the Mach
    number behind the throat; ahead of it the largest Mach number within
    `ahead` throat heights before the fall, and its total pressure (a dip
    of the Mach number a few 10⁻⁴ deep just ahead of the smeared shock
    must not stop the search inside it); behind it the total pressure
    `behind` metres downstream of the end of the fall."""
    g = gas(run)
    pts = core(run, name)
    xs = [p[0] for p in pts]
    ms = [p[1] for p in pts]
    p0s = [p[2] for p in pts]
    drops = [(ms[i] - ms[i + 1], i) for i in range(len(pts) - 1) if xs[i] > 0.0]
    _, i = max(drops)
    # the extent of the fall: down to where the Mach number stops falling
    a = i
    while a > 0 and ms[a - 1] > ms[a]:
        a -= 1
    window = [k for k in range(a + 1) if xs[k] >= xs[i] - ahead * THROAT]
    if window:
        a = max(window, key=lambda k: ms[k])
    b = i + 1
    while b < len(pts) - 1 and ms[b + 1] < ms[b]:
        b += 1
    j = next(k for k in range(b, len(pts)) if xs[k] >= xs[b] + behind)
    m1 = ms[a]
    exact = normal_shock_total_pressure(m1, g["gamma"])
    return {
        "x": 0.5 * (xs[i] + xs[i + 1]) / THROAT,
        "mach_ahead": m1,
        "mach_behind": ms[b],
        "total_ahead": p0s[a] / g["p0"],
        "total_ratio": p0s[j] / p0s[a],
        "total_ratio_exact": exact,
    }


def picture(path, runs, field, label, norm, title, contour):
    fig, axes = plt.subplots(len(runs), 1, figsize=(11.0, 1.45 * len(runs) + 0.8), sharex=True, constrained_layout=True)
    pcs = []
    for ax, (name, run) in zip(axes, runs):
        quads, _, d = read(os.path.join(run, "fields.vtkhdf"))
        q = quads / THROAT
        v = field(d)
        # no antialiasing: the seams between thousands of thin cells would
        # otherwise show as a pattern of lines
        pc = PolyCollection(q, array=v, cmap=RAINBOW, norm=norm, edgecolors="face", linewidths=0.3, antialiased=False)
        ax.add_collection(pc)
        pcs.append(pc)
        c = quads.mean(axis=1) / THROAT
        tri = mtri.Triangulation(c[:, 0], c[:, 1])
        # drop the triangles that span the outside of the curved wall
        xy = c[tri.triangles]
        span = np.max(np.abs(xy[:, :, 0] - xy[:, :, 0].mean(axis=1, keepdims=True)), axis=1)
        tri.set_mask(span > 0.15)
        cv, level, colour = contour(d)
        ax.tricontour(tri, cv, levels=[level], colors=colour, linewidths=0.9)
        ax.set_xlim(q[:, :, 0].min(), q[:, :, 0].max())
        ax.set_ylim(0.0, q[:, :, 1].max())
        ax.set_aspect("equal")
        ax.set_ylabel("y/h*")
        ax.set_title(name, loc="left", fontsize=9)
    axes[-1].set_xlabel("x/h*")
    fig.colorbar(pcs[0], ax=axes, label=label, pad=0.01, shrink=0.9)
    fig.suptitle(title, fontsize=11)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def main():
    if sys.argv[1:2] == ["--shock"]:
        for run in sys.argv[2:]:
            s = shock(run)
            print(
                f"{run}: normal shock at x/h* = {s['x']:.3f}, Mach {s['mach_ahead']:.4f} ahead and "
                f"{s['mach_behind']:.4f} behind; total pressure ahead {s['total_ahead']:.5f} of the inlet, "
                f"behind/ahead {s['total_ratio']:.5f} (normal shock {s['total_ratio_exact']:.5f})"
            )
        return
    out, weak, strong = sys.argv[1:4]
    runs = [("weak shock: exit pressure 0.82 $p_0$", weak), ("strong shock: exit pressure 0.72 $p_0$", strong)]
    print(
        picture(
            os.path.join(out, "sajben_diffuser_mach.png"),
            runs,
            lambda d: d["mach"],
            "Mach number",
            matplotlib.colors.Normalize(0.0, 1.4),
            "Transonic diffuser of Bogar, Sajben & Kroutil: all-speed form, k-ω SST, hybrid shock flux (white: the sonic line)",
            lambda d: (d["mach"], 1.0, "white"),
        )
    )
    print(
        picture(
            os.path.join(out, "sajben_diffuser_turbulence.png"),
            runs,
            lambda d: np.log10(np.maximum(d["nu_t"] * d["density"] / viscosity(d), 1e-2)),
            r"$\log_{10}\,\mu_t/\mu$",
            matplotlib.colors.Normalize(-1.0, 3.5),
            "The eddy viscosity of the same runs (black: u = 0, where the flow turns back)",
            lambda d: (d["velocity_x"], 0.0, "black"),
        )
    )


def viscosity(d):
    """μ(T) of Sutherland's law for air (the case's material)."""
    t = d["temperature"]
    return 1.716e-5 * (t / 273.15) ** 1.5 * (273.15 + 110.4) / (t + 110.4)


if __name__ == "__main__":
    main()
