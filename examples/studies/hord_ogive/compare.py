"""Cavitation in liquid nitrogen and hydrogen on Hord's ogive (step 36,
stages CV2b and CV3, check V13): the time-averaged wall pressure and
temperature of the two-fluid model against runs 312B, 312C, 312D
(nitrogen) and 349B (hydrogen) of Hord (1973).

    foehn flow examples/cases/flow/two_fluid_cavitation_hord_ogive.toml --out OUT
    python3 examples/studies/hord_ogive/compare.py OUT [--run 312D] [--from 0.005] [--chart FILE] [--json FILE]
    foehn flow examples/cases/flow/two_fluid_cavitation_hord_ogive_hydrogen.toml --out OUT
    python3 examples/studies/hord_ogive/compare.py OUT --run 349B --from 0.00185

OUT may name several run folders separated by commas, a run and its
continuations from `restart.h5`, in the order of time; where two hold a
field of the same time, the later folder's counts.

Reads the fields OUT/fields_NNNNNN.vtkhdf written after the time `--from`
(s, default 5 ms: the inlet is ramped up over 3 ms and the cavity grows
for about 2 ms after it) and averages, in the
cells of the first row on the body, the pressure, the liquid temperature
and the vapour fraction. Prints the inlet pressure of the run (the probe
`inlet`, averaged over the same time) and its cavitation number, then at
each of the five stations of figure 3.10 of the report the wall pressure
and temperature of the run and of the measurement, and the cavity length
(the distance from the nose to where the mean vapour fraction of the wall
row falls below 0.1). `--chart FILE` draws both along the body (PNG or SVG
by the suffix); `--json FILE` writes the numbers.

Needs numpy, h5py and matplotlib (pip install numpy h5py matplotlib).
"""

from __future__ import annotations

import csv
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
# the measured runs and the density (kg/m³) of the liquid of their case:
# nitrogen at 83 K, parahydrogen at 21.33 K (NIST WebBook)
DATA = {
    HERE / "data" / "hord1973_ogive_nitrogen.csv": 779.75,
    HERE / "data" / "hord1973_ogive_parahydrogen.csv": 69.578,
}
INCH = 0.0254
D = 0.357 * INCH
RB = 0.5 * D
RN = 0.25 * D


def read_data(run: str) -> tuple[list[dict], float]:
    """The five stations of a measured run and the liquid density of its
    case."""
    runs = []
    for path, rho in DATA.items():
        table = list(csv.DictReader(path.open()))
        rows = [r for r in table if r["run"] == run]
        if rows:
            return rows, rho
        runs += sorted({r["run"] for r in table})
    sys.exit(f"no run {run} in the data; the runs are {', '.join(runs)}")


def times(run: Path) -> dict[int, float]:
    """The simulated time of each step of the run (from series.json, which
    a continuation into the same folder extends, and run.jsonl)."""
    out = {}
    series = run / "series.json"
    if series.exists():
        for entry in json.loads(series.read_text()).get("entries", []):
            out[int(entry["step"])] = float(entry["time"])
    path = run / "run.jsonl"
    if path.exists():
        for line in path.read_text().splitlines():
            if '"type":"step"' in line:
                rec = json.loads(line)
                out[int(rec["step"])] = float(rec["time"])
    return out


def runs_of(arg: str) -> list[Path]:
    return [Path(a) for a in str(arg).split(",") if a]


def cells(path: Path, names: list[str]):
    """Cell centres (x, r) and the named cell fields of a field file."""
    import h5py
    import numpy as np

    with h5py.File(path, "r") as f:
        g = f["VTKHDF/internal"] if "internal" in f["VTKHDF"] else f["VTKHDF"]
        n_cells = int(g["NumberOfCells"][-1])
        n_points = int(g["NumberOfPoints"][-1])
        n_conn = int(g["NumberOfConnectivityIds"][-1])
        for name in names:
            if name not in g["CellData"]:
                avail = ", ".join(sorted(g["CellData"]))
                sys.exit(f"{path}: no cell field {name}; available: {avail}")
        pts = g["Points"][-n_points:]
        conn = g["Connectivity"][-n_conn:]
        offs = g["Offsets"][-(n_cells + 1) :]
        vals = [np.asarray(g["CellData"][n][-n_cells:], dtype=float) for n in names]
        ids = (
            np.asarray(g["CellData"]["OriginalCellIds"][-n_cells:])
            if "OriginalCellIds" in g["CellData"]
            else None
        )
    c = np.add.reduceat(pts[conn], offs[:-1], axis=0) / np.diff(offs)[:, None]
    if ids is not None:
        order = np.argsort(ids)
        c = c[order]
        vals = [v[order] for v in vals]
    return c[:, 0], np.hypot(c[:, 1], c[:, 2]), vals


def field_files(run: str, start: float) -> list[tuple[float, Path]]:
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
    return files


def wall_means(run: str, start: float):
    """x of the wall row on the cylinder and the means of absolute pressure,
    liquid temperature, vapour fraction and the run's vapour pressure."""
    import numpy as np

    names = ["pressure", "pressure_above_vapour", "liquid_temperature", "vapour_fraction"]
    files = field_files(run, start)
    acc = None
    for _, p in files:
        x, r, (pg, pav, tl, a) = cells(p, names)
        row = (x > RN) & (r > RB) & (r < RB + 0.05e-3)
        k = np.flatnonzero(row)
        k = k[np.argsort(x[k])]
        now = np.vstack([pg[k], pav[k], tl[k], a[k]])
        acc = now if acc is None else acc + now
    m = acc / len(files)
    return x[k], m, (files[0][0], files[-1][0], len(files))


def probe_mean(run: str, name: str, start: float) -> float | None:
    vals = []
    for folder in runs_of(run):
        path = folder / "probes.csv"
        if not path.exists():
            continue
        lines = [ln for ln in path.read_text().splitlines() if ln and not ln.startswith("#")]
        if not lines:
            continue
        cols = lines[0].split(",")
        if f"{name}_p" not in cols:
            sys.exit(f"{path}: no probe column {name}_p; the columns are {', '.join(cols)}")
        j = cols.index(f"{name}_p")
        it = cols.index("time")
        lines = lines[1:]
        for ln in lines:
            v = ln.split(",")
            if float(v[it]) >= start:
                vals.append(float(v[j]))
    return sum(vals) / len(vals) if vals else None


def main() -> None:
    import numpy as np

    args = sys.argv[1:]
    if not args or args[0].startswith("-"):
        sys.exit(__doc__)

    def opt(name, default):
        return args[args.index(name) + 1] if name in args else default

    run = args[0]
    start = float(opt("--from", 0.005))
    which = opt("--run", "312D")
    data, rho_l = read_data(which)
    v0 = float(data[0]["V0_m_s"])
    p0 = float(data[0]["P0_N_cm2"]) * 1e4
    pv = float(data[0]["PV_N_cm2"]) * 1e4
    x, m, (t0, t1, n) = wall_means(run, start)
    p_abs, pav, tl, a = m
    p_v_run = p_abs - pav
    p_in = probe_mean(run, "inlet", start)
    print(f"run {which}: fields {t0 * 1e3:.2f} to {t1 * 1e3:.2f} ms ({n})")
    if p_in is not None:
        k_run = (p_in - pv) / (0.5 * rho_l * v0**2)
        print(
            f"inlet pressure {p_in / 1e3:.1f} kPa (measured P0 {p0 / 1e3:.1f}), "
            f"K {k_run:.3f} (measured {float(data[0]['K']):.2f})"
        )
    else:
        k_run = None
    below = np.flatnonzero(a < 0.1)
    length = float(x[below[0]]) if len(below) else float(x[-1])
    print(f"cavity length {length * 100:.2f} cm (measured {float(data[0]['cavity_cm']):.2f})")
    print("station   x_p mm  p run kPa  p meas kPa   x_T mm  T run K  T meas K")
    out = []
    for r in data:
        xp = float(r["x_p_in"]) * INCH
        xt = float(r["x_t_in"]) * INCH
        pr = float(np.interp(xp, x, p_abs))
        tr = float(np.interp(xt, x, tl))
        pm = float(r["P_N_cm2"]) * 1e4
        tm = float(r["T_K"])
        out.append(
            {"station": int(r["station"]), "x_p": xp, "p_run": pr, "p_measured": pm, "x_t": xt, "t_run": tr, "t_measured": tm}
        )
        print(
            f"{r['station']:>7}  {xp * 1e3:7.2f}  {pr / 1e3:9.1f}  {pm / 1e3:10.1f}  {xt * 1e3:7.2f}  {tr:7.2f}  {tm:8.2f}"
        )
    chart = opt("--chart", None)
    if chart:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8.0, 6.4), sharex=True)
        xm = x * 1e3
        keep = xm < 45.0
        ax1.plot(xm[keep], p_abs[keep] / 1e3, color="#1f6fb4", lw=2.0, label="two-fluid model, wall pressure")
        ax1.plot(xm[keep], p_v_run[keep] / 1e3, color="#1f6fb4", lw=1.2, ls="--", label="model, vapour pressure of the wall liquid")
        ax1.plot([o["x_p"] * 1e3 for o in out], [o["p_measured"] / 1e3 for o in out], "o", color="#d1495b", ms=7, label="Hord 1973, wall pressure")
        ax1.plot(
            [float(r["x_t_in"]) * INCH * 1e3 for r in data],
            [float(r["PT_N_cm2"]) * 10 for r in data],
            "s",
            mfc="none",
            color="#d1495b",
            ms=7,
            label="Hord 1973, vapour pressure at the wall temperature",
        )
        ax1.axhline(pv / 1e3, color="0.5", lw=0.8, ls=":")
        ax1.text(43.5, pv / 1e3 + 2, "vapour pressure at T0", ha="right", va="bottom", fontsize=8, color="0.4")
        ax1.set_ylabel("pressure (kPa)")
        ax1.legend(fontsize=8, loc="upper left")
        ax1.grid(alpha=0.3)
        ax2.plot(xm[keep], tl[keep], color="#2a9d8f", lw=2.0, label="two-fluid model, wall liquid")
        ax2.plot([o["x_t"] * 1e3 for o in out], [o["t_measured"] for o in out], "o", color="#d1495b", ms=7, label="Hord 1973, wall thermocouples")
        ax2.axhline(float(data[0]["T0_K"]), color="0.5", lw=0.8, ls=":")
        ax2.set_xlabel("distance from the nose (mm)")
        ax2.set_ylabel("temperature (K)")
        ax2.legend(fontsize=8, loc="lower right")
        ax2.grid(alpha=0.3)
        liquid = "Liquid parahydrogen" if float(data[0]["T0_K"]) < 40.0 else "Liquid nitrogen"
        fig.suptitle(f"{liquid} on the 0.357-inch ogive, run {which}")
        fig.tight_layout()
        Path(chart).parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(chart, dpi=100)
        print(f"chart: {chart}")
    js = opt("--json", None)
    if js:
        Path(js).write_text(
            json.dumps(
                {"run": which, "inlet_pressure": p_in, "cavitation_number": k_run, "cavity_length": length, "stations": out},
                indent=1,
            )
        )


if __name__ == "__main__":
    main()
