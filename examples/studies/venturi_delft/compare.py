"""Partial cavitation in the Delft venturi (step 36, stage CV2, check V5):
the time-averaged void fraction of the two-fluid model in the diverging
cone against the X-ray measurements of Jahangir et al. (2019).

    foehn flow examples/cases/flow/two_fluid_cavitation_venturi.toml --out OUT
    python3 examples/studies/venturi_delft/compare.py OUT [--sigma 1.0] [--from 0.01] [--chart FILE] [--json FILE]

OUT may name several run folders separated by commas, a run and its
continuations from `restart.h5` (`--restart`), in the order of time; where
two hold a field of the same time, the later folder's counts.

Reads the fields OUT/fields_NNNNNN.vtkhdf written after the time `--from`
(s, default 10 ms: the inlet is ramped up over 5 ms), averages the vapour
fraction over them and samples the mean on the radial lines of the six
stations x/L of the measurement (L = 93 mm from the throat) of the
cavitation number `--sigma` (1.0 or 0.40) in
examples/studies/venturi_delft/data/jahangir2019_void.csv. Prints per
station the cross-section mean of the void fraction, ∫ α 2r dr / R(x)²,
and the peak of the run and of the measurement, then the length of the
sheet (the last station whose mean void is above 0.02). `--chart FILE`
writes the profiles against r/R(x) (PNG or SVG by the suffix); `--json
FILE` the numbers.

Needs numpy, h5py and matplotlib (pip install numpy h5py matplotlib).
"""

from __future__ import annotations

import csv
import json
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "data" / "jahangir2019_void.csv"
L_DIV = 0.093  # m, the length of the diverging cone of the paper
R_THROAT = 0.05 / 6.0  # m
HALF_ANGLE = math.radians(8.0)


def radius(x: float) -> float:
    """The wall radius of the diverging cone at x (m) from the throat."""
    return R_THROAT + math.sin(HALF_ANGLE) * x


def read_data(sigma: float) -> dict[float, list[tuple[float, float]]]:
    """The measured profiles of one cavitation number: {x/L: [(r in m, alpha)]}."""
    out: dict[float, list[tuple[float, float]]] = {}
    with DATA.open() as f:
        rows = [r for r in f if not r.startswith("#")]
    for r in csv.DictReader(rows):
        if abs(float(r["sigma"]) - sigma) < 1e-6:
            out.setdefault(float(r["x_over_L"]), []).append((1e-3 * float(r["r_mm"]), float(r["alpha"])))
    if not out:
        sys.exit(f"{DATA}: no profiles for sigma = {sigma} (there are 1.0 and 0.40)")
    return out


def times(run: Path) -> dict[int, float]:
    """The simulated time of each step of the run (from run.jsonl; a run
    continued from a restart with another time step counts on from it)."""
    out = {}
    path = run / "run.jsonl"
    if path.exists():
        for line in path.read_text().splitlines():
            if '"type":"step"' in line:
                rec = json.loads(line)
                out[int(rec["step"])] = float(rec["time"])
    if not out:
        import tomllib

        dt = float(tomllib.loads((run / "case.resolved.toml").read_text())["time"]["time_step"])
        return {n: n * dt for n in range(1_000_000)}
    return out


def cells(path: Path, name: str):
    """Cell centres (x, r) and one cell field of a field file."""
    import h5py
    import numpy as np

    with h5py.File(path, "r") as f:
        g = f["VTKHDF/internal"] if "internal" in f["VTKHDF"] else f["VTKHDF"]
        n_cells = int(g["NumberOfCells"][-1])
        n_points = int(g["NumberOfPoints"][-1])
        n_conn = int(g["NumberOfConnectivityIds"][-1])
        if name not in g["CellData"]:
            avail = ", ".join(sorted(g["CellData"]))
            sys.exit(f"{path}: no cell field {name} (a run with [two_fluid.cavitation]?); available: {avail}")
        pts = g["Points"][-n_points:]
        conn = g["Connectivity"][-n_conn:]
        offs = g["Offsets"][-(n_cells + 1) :]
        v = np.asarray(g["CellData"][name][-n_cells:], dtype=float)
        ids = np.asarray(g["CellData"]["OriginalCellIds"][-n_cells:]) if "OriginalCellIds" in g["CellData"] else None
    c = np.add.reduceat(pts[conn], offs[:-1], axis=0) / np.diff(offs)[:, None]
    if ids is not None:  # the original cell order, the same in every file
        order = np.argsort(ids)
        c, v = c[order], v[order]
    return c[:, 0], np.hypot(c[:, 1], c[:, 2]), v


def runs_of(arg) -> list[Path]:
    """The run folders of an argument: one path, or several separated by commas."""
    if isinstance(arg, Path):
        return [arg]
    return [Path(a) for a in str(arg).split(",") if a]


def mean_field(run, start: float):
    """Cell centres and the vapour fraction averaged over the fields written
    after `start` (one run folder, or several: see runs_of)."""
    by_time = {}
    for folder in runs_of(run):
        clock = times(folder)
        for p in sorted(folder.glob("fields_*.vtkhdf")):
            m = re.fullmatch(r"fields_(\d+)\.vtkhdf", p.name)
            t = clock.get(int(m.group(1))) if m else None
            if t is not None and t >= start - 1e-9:
                by_time[round(t, 9)] = (t, p)
    files = [by_time[k] for k in sorted(by_time)]
    if not files:
        sys.exit(f"{run}: no fields_NNNNNN.vtkhdf after t = {start} s (written with [output] fields_interval)")
    total = None
    for _, p in files:
        x, r, v = cells(p, "vapour_fraction")
        total = v if total is None else total + v
    return x, r, total / len(files), (files[0][0], files[-1][0], len(files))


def sample(x, r, v, xs: float, rs):
    """The field on the radial line at xs, on the structured mesh of the
    venturi: in each column of cells linear in r/R(x) between the cell
    centres (the nearest value beyond them), then linear in x between the
    two columns on either side of xs."""
    import numpy as np

    near = np.flatnonzero(np.abs(x - xs) < 0.01)
    order = near[np.argsort(x[near])]
    cuts = np.flatnonzero(np.diff(x[order]) > 2e-5) + 1  # columns are 0.4 mm apart or more
    columns = []
    for c in np.split(order, cuts):
        xc = float(x[c].mean())
        eta = r[c] / radius(xc)
        k = np.argsort(eta)
        columns.append((xc, eta[k], v[c][k]))
    xcs = np.array([c[0] for c in columns])
    j = int(np.clip(np.searchsorted(xcs, xs), 1, len(columns) - 1))
    (xa, ea, va), (xb, eb, vb) = columns[j - 1], columns[j]
    w = float(np.clip((xs - xa) / (xb - xa), 0.0, 1.0))
    eta_s = rs / radius(xs)
    return (1.0 - w) * np.interp(eta_s, ea, va) + w * np.interp(eta_s, eb, vb)


def area_mean(r, a) -> float:
    """∫ α 2r dr / r_end² by the trapezoidal rule."""
    num = sum(0.5 * (a[i] * r[i] + a[i + 1] * r[i + 1]) * (r[i + 1] - r[i]) for i in range(len(r) - 1))
    return 2.0 * num / r[-1] ** 2


def main() -> None:
    import numpy as np

    args = sys.argv[1:]
    if not args or args[0].startswith("-"):
        sys.exit(__doc__)
    run = args[0]
    sigma = float(args[args.index("--sigma") + 1]) if "--sigma" in args else 1.0
    start = float(args[args.index("--from") + 1]) if "--from" in args else 0.01
    chart = Path(args[args.index("--chart") + 1]) if "--chart" in args else None
    out_json = Path(args[args.index("--json") + 1]) if "--json" in args else None
    data = read_data(sigma)
    x, r, v, (t0, t1, n) = mean_field(run, start)
    print(f"sigma = {sigma}: the vapour fraction averaged over {n} fields from {1e3 * t0:.1f} to {1e3 * t1:.1f} ms")
    print(f"{'x/L':>7} {'mean run':>9} {'mean meas':>9} {'peak run':>9} {'peak meas':>9}")
    rows = []
    for xl in sorted(data):
        xs = xl * L_DIV
        rw = radius(xs)
        rm = np.array([p[0] for p in data[xl]])
        am = np.array([p[1] for p in data[xl]])
        rs = np.linspace(0.0, rw, 121)
        ar = sample(x, r, v, xs, rs)
        row = {
            "x_over_L": xl,
            "mean_run": area_mean(rs, ar),
            "mean_measured": area_mean(np.append(rm, rw), np.append(am, am[-1])),
            "peak_run": float(ar.max()),
            "peak_measured": float(am.max()),
            "r_over_R": (rs / rw).tolist(),
            "alpha_run": ar.tolist(),
        }
        rows.append(row)
        print(f"{xl:7.4f} {row['mean_run']:9.4f} {row['mean_measured']:9.4f} {row['peak_run']:9.3f} {row['peak_measured']:9.3f}")

    def sheet(key: str) -> float:
        inside = [w["x_over_L"] for w in rows if w[key] > 0.02]
        return max(inside) if inside else 0.0

    print(f"sheet (mean void above 0.02) to x/L = {sheet('mean_run'):.3f} in the run, {sheet('mean_measured'):.3f} measured")
    if out_json:
        out_json.write_text(
            json.dumps(
                {"sigma": sigma, "fields": n, "from": t0, "to": t1, "stations": rows,
                 "sheet_run": sheet("mean_run"), "sheet_measured": sheet("mean_measured")},
                indent=1,
            )
        )
    if chart:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(2, 3, figsize=(12.0, 6.6), sharex=True, sharey=True)
        colours = plt.cm.viridis(np.linspace(0.05, 0.85, len(rows)))
        for ax, row, colour in zip(axes.flat, rows, colours):
            xl = row["x_over_L"]
            rw = radius(xl * L_DIV)
            ax.plot([p[0] / rw for p in data[xl]], [p[1] for p in data[xl]], ".", ms=3, color="#444444",
                    label="X-ray CT (Jahangir et al. 2019)")
            ax.plot(row["r_over_R"], row["alpha_run"], color=colour, lw=2.4, label="two-fluid model, time mean")
            ax.set_title(f"x/L = {xl:.3f}:  mean {row['mean_run']:.3f} (run), {row['mean_measured']:.3f} (meas.)",
                         fontsize=9)
            ax.grid(alpha=0.3)
            ax.set_xlim(0.0, 1.0)
            ax.set_ylim(-0.05, 1.0)
        for ax in axes[1]:
            ax.set_xlabel("r / R(x)")
        for ax in axes[:, 0]:
            ax.set_ylabel("void fraction")
        axes[0, 0].legend(fontsize=8, loc="upper left")
        fig.suptitle(f"Delft venturi, σ = {sigma}: time-averaged void fraction in the diverging cone", fontsize=11)
        fig.tight_layout()
        fig.savefig(chart, dpi=110, bbox_inches="tight")
        print(f"wrote {chart}")


if __name__ == "__main__":
    main()
