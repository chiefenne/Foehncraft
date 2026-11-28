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
"""
import csv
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


def main():
    if len(sys.argv) >= 4 and sys.argv[1] == "pipe":
        os.makedirs(sys.argv[2], exist_ok=True)
        pipe(sys.argv[2], sys.argv[3])
    elif len(sys.argv) >= 6 and sys.argv[1] == "phases":
        os.makedirs(sys.argv[2], exist_ok=True)
        phases(sys.argv[2], sys.argv[3], [a.split("=", 1) for a in sys.argv[4:]])
    elif len(sys.argv) >= 5 and sys.argv[1] == "boiling":
        os.makedirs(sys.argv[2], exist_ok=True)
        boiling(sys.argv[2], sys.argv[3], sys.argv[4])
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
