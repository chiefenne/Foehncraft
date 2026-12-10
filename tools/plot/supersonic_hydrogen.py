"""The supersonic hydrogen reacting flow of Burrows & Kurkov (stage H6,
gallery and recipe of supersonic hydrogen).

supersonic_hydrogen_burrows_kurkov.png: the temperature and the mass
fraction of OH in the combustor (the hydrogen enters at the lower left
under the lip and burns in the mixing layer with the hot vitiated air).
supersonic_hydrogen_exit.png: the total temperature, the Mach number and
the mole fractions of H2 and H2O across the exit (x = 35.6 cm) against
the measured profiles of Burrows & Kurkov (1973) from the NASA NPARC
Alliance Validation Archive (tools/data/burrows_kurkov.py).

    pip install matplotlib h5py numpy pyyaml
    python3 -m tools.plot.supersonic_hydrogen OUT_DIR RUN

RUN is the output folder of `foehn flow
examples/cases/flow/supersonic_hydrogen_burrows_kurkov.toml --out RUN`.
"""
import os
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

from tools.data.burrows_kurkov import PROFILES
from tools.plot.colormaps import RAINBOW

R = 8.314462618
MECHANISM = os.path.join(
    os.path.dirname(__file__), "..", "..", "crates", "foehncraft-flow", "data", "mechanisms", "konnov-h2.yaml"
)
WEIGHTS = {"H": 1.00794, "O": 15.9994, "N": 14.0067, "AR": 39.948, "Ar": 39.948}
# the lower wall at the exit plane (m): the zero of the measured heights
WALL_EXIT = -0.4346457 * 0.0254


def species_data():
    """NASA-7 coefficients, temperature ranges and molar masses (kg/mol)
    of the species of konnov-h2."""
    import yaml  # noqa: PLC0415

    with open(MECHANISM) as f:
        doc = yaml.safe_load(f)
    out = {}
    for s in doc["species"]:
        w = sum(WEIGHTS[e] * n for e, n in s["composition"].items()) * 1e-3
        th = s["thermo"]
        out[s["name"]] = (th["temperature-ranges"], th["data"], w)
    return out


def nasa(sp, t):
    """cp/R and h/(R T) of one species at the temperatures t."""
    ranges, coefficients, _ = sp
    t = np.asarray(t, dtype=float)
    a = np.array(coefficients[0])[None, :].repeat(len(t), axis=0)
    for mid, upper in zip(ranges[1:-1], coefficients[1:]):
        a = np.where(t[:, None] < mid, a, np.array(upper)[None, :])
    cp = a[:, 0] + a[:, 1] * t + a[:, 2] * t**2 + a[:, 3] * t**3 + a[:, 4] * t**4
    h = a[:, 0] + a[:, 1] * t / 2 + a[:, 2] * t**2 / 3 + a[:, 3] * t**3 / 4 + a[:, 4] * t**4 / 5 + a[:, 5] / t
    return cp, h


def read_line(path):
    """The columns of a line output of foehn."""
    with open(path) as f:
        rows = [r for r in f if not r.startswith("#")]
    head = rows[0].strip().split(",")
    data = np.array([[float(v) for v in r.split(",")] for r in rows[1:]])
    return {k: data[:, i] for i, k in enumerate(head)}


def exit_profiles(run, data=None):
    """Height above the lower wall (cm), total temperature (K), Mach
    number and mole fractions of H2 and H2O along the exit line."""
    data = data or species_data()
    c = read_line(os.path.join(run, "line_exit.csv"))
    t = c["temperature"]
    names = [k for k in data if f"Y_{k}" in c]
    y = {k: c[f"Y_{k}"] for k in names}
    closure = [k for k in data if k not in y]
    y[closure[0]] = 1.0 - sum(y.values())
    w = {k: data[k][2] for k in y}
    inv_w = sum(y[k] / w[k] for k in y)
    r_mix = R * inv_w
    cp = sum(y[k] * nasa(data[k], t)[0] * R / w[k] for k in y)
    speed = np.hypot(c["u"], c["v"])
    mach = speed / np.sqrt(cp / (cp - r_mix) * r_mix * t)

    def enthalpy(temp):
        return sum(y[k] * nasa(data[k], temp)[1] * R * temp / w[k] for k in y)

    h0 = enthalpy(t) + 0.5 * speed**2
    t0 = t + 0.5 * speed**2 / cp
    for _ in range(30):
        cp0 = sum(y[k] * nasa(data[k], t0)[0] * R / w[k] for k in y)
        t0 = t0 - (enthalpy(t0) - h0) / cp0
    x = {k: (y[k] / w[k]) / inv_w for k in y}
    height = (c["y"] - WALL_EXIT) * 100.0
    # the line takes the value of the cell around each point: one value per
    # cell, placed at the middle of the points that fall in it
    runs = np.flatnonzero(np.r_[True, np.diff(t) != 0.0, True])
    mid = [(a, b) for a, b in zip(runs[:-1], runs[1:])]
    pick = lambda v: np.array([v[a:b].mean() for a, b in mid])  # noqa: E731
    return pick(height), pick(t0), pick(mach), pick(x["H2"]), pick(x["H2O"])


def cells(run, fields):
    with h5py.File(os.path.join(run, "fields.vtkhdf"), "r") as f:
        g = f["VTKHDF/internal"]
        pts = g["Points"][:]
        conn = g["Connectivity"][:]
        off = g["Offsets"][:]
        out = {k: g["CellData"][k][:] for k in fields}
    cen = np.add.reduceat(pts[conn], off[:-1], axis=0) / np.diff(off)[:, None]
    return cen[:, 0], cen[:, 1], out


def fields_picture(out, run):
    x, y, f = cells(run, ["temperature", "Y_OH"])
    keep = x > -0.02
    tri = mtri.Triangulation(x[keep] * 100, y[keep] * 100)
    xs, ys = tri.x[tri.triangles].mean(axis=1), tri.y[tri.triangles].mean(axis=1)
    # leave out the triangles across the lip and outside the diverging wall
    drop = (xs < 0) & (ys > 0.38) & (ys < 0.49)
    drop |= ys < -xs * 0.4346457 / 14.0158 - 0.02
    tri.set_mask(drop)
    fig, axes = plt.subplots(2, 1, figsize=(11, 6.4), constrained_layout=True)
    for ax, (key, label, scale) in zip(
        axes, [("temperature", "temperature (K)", 1.0), ("Y_OH", "mass fraction of OH (%)", 100.0)]
    ):
        v = f[key][keep] * scale
        im = ax.tripcolor(tri, v, cmap=RAINBOW, shading="gouraud", rasterized=True)
        ax.set_aspect("equal")
        ax.set_xlim(-2.0, 35.6)
        ax.set_ylim(-1.2, 9.5)
        ax.set_ylabel("y (cm)")
        fig.colorbar(im, ax=ax, label=label, shrink=0.85, pad=0.01)
    axes[1].set_xlabel("x (cm) from the end of the lip")
    axes[0].set_title(
        "Supersonic hydrogen (Burrows & Kurkov): H$_2$ at Mach 1 into vitiated air at Mach 2.44, konnov-h2, k-ω SST, PaSR",
        fontsize=10,
    )
    path = os.path.join(out, "supersonic_hydrogen_burrows_kurkov.png")
    fig.savefig(path, dpi=110)
    plt.close(fig)
    return path


def exit_picture(out, run):
    height, t0, mach, xh2, xh2o = exit_profiles(run)
    fig, axes = plt.subplots(1, 4, figsize=(12, 4.2), sharey=True, constrained_layout=True)
    panels = [
        ("total_temperature", t0, "total temperature (K)", "#d62728"),
        ("mach", mach, "Mach number", "#1f77b4"),
        ("X_H2", xh2, "mole fraction H$_2$", "#2ca02c"),
        ("X_H2O", xh2o, "mole fraction H$_2$O", "#9467bd"),
    ]
    for ax, (key, v, label, colour) in zip(axes, panels):
        ax.plot(v, height, color=colour, lw=2, label="foehn")
        m = np.array(PROFILES[key])
        ax.plot(m[:, 1], m[:, 0], "o", mfc="none", color="k", ms=5, label="measured")
        ax.set_xlabel(label)
        ax.grid(alpha=0.3)
    axes[0].set_ylabel("height above the lower wall (cm)")
    axes[0].set_ylim(0, 5)
    axes[0].legend(loc="upper left", fontsize=8)
    fig.suptitle("Exit of the combustor (x = 35.6 cm): computed against Burrows & Kurkov (1973)", fontsize=10)
    path = os.path.join(out, "supersonic_hydrogen_exit.png")
    fig.savefig(path, dpi=110)
    plt.close(fig)
    return path


def main(out, run):
    os.makedirs(out, exist_ok=True)
    for path in (fields_picture(out, run), exit_picture(out, run)):
        print(path)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
