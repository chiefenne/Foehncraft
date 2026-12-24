"""A printed heat sink in an air duct against its measurement (stage V1 of
the topology plan, D532): the thermal resistance of the pin array and of
the topology-optimised sink of Park et al. (2025) over the pressure drop.

    python3 examples/meshes/printed_heat_sink.py pins
    python3 examples/meshes/printed_heat_sink.py optimised
    foehn flow examples/cases/flow/cht_printed_heat_sink_pins.toml --out P1
    foehn flow examples/cases/flow/cht_printed_heat_sink_optimised.toml --out O1
    python3 examples/studies/printed_heat_sink/compare.py --pins P1,P2,... --optimised O1,O2,... [--chart FILE] [--json FILE]

Each of P1, P2, ... and O1, O2, ... is the output folder of one run of the
case at one inlet speed (`--set boundary.inlet.max_velocity=...`, 1.5 times
the mean speed). From each run the script takes

- the pressure drop: the monitor `pressure_drop`, averaged over the last
  third of the iterations, and half of its swing there (a steady run of
  the pin array on a fine mesh does not settle: the wakes of the pins
  swing);
- the thermal resistance of the whole sink, (T_sink − T_air)/Q_sink, with
  T_sink the mean temperature of the heated underside of the base
  (`flow.json`) and Q_sink its heat flux times the 20 x 20 mm of the sink
  (the mesh holds a strip of it between symmetry planes);
- the mean air speed of the inlet.

The runs of a sink give its curve of thermal resistance over pressure
drop (straight pieces in the logarithms of both). The script reads that
curve at the measured pressure drops inside the range of the runs and
prints, next to the measured values of `data/park2025_measured.csv`, the
thermal resistance of both sinks, the gain of the optimised sink,
1 − R_optimised/R_pins, and the air speed. `--chart FILE` draws the three
(PNG or SVG by the suffix); `--json FILE` writes the numbers.

The published air speed is a pitot reading converted with a turbulent
profile (data/README.md); the true mean speed lies between 0.63 and 1.18
of it, which the chart shows as a band.

Needs Python 3.11 or later; the chart needs matplotlib (pip install matplotlib).
"""

from __future__ import annotations

import csv
import json
import math
import sys
import tomllib
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "data" / "park2025_measured.csv"
SINK_AREA = 0.02 * 0.02  # m²: the heated underside of the whole sink
# the true mean speed as a fraction of the published one: a developed
# laminar profile in the 7 x 20 mm duct, and a flat one (data/README.md)
SPEED_BAND = (0.532 / 0.850, 1.0 / 0.850)


def measured() -> list[dict]:
    return [{k: float(v) for k, v in row.items()} for row in csv.DictReader(DATA.open())]


def read_run(folder: Path) -> dict:
    """Pressure drop, thermal resistance and mean speed of one run."""
    missing = [n for n in ("flow.json", "case.resolved.toml", "monitors.csv") if not (folder / n).is_file()]
    if missing:
        sys.exit(f"{folder}: no {', '.join(missing)}; is this the output folder of a finished run?")
    solve = json.loads((folder / "flow.json").read_text())["solves"][0]
    temperature = next(s for s in solve["scalars"] if s["name"] == "temperature")
    base = next(b for b in temperature["boundaries"] if b["boundary"] == "base_bottom")
    case = tomllib.loads((folder / "case.resolved.toml").read_text())
    inlet = case["boundary"]["inlet"]
    ambient = inlet["energy"]["temperature"]
    with (folder / "monitors.csv").open() as f:
        rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
    drops = [float(r["pressure_drop"]) for r in rows]
    tail = drops[-max(1, len(drops) // 3) :]
    return {
        "folder": str(folder),
        # mean speed: a parabola between floor and lid, or a flat profile
        "speed": inlet["max_velocity"] / 1.5 if "max_velocity" in inlet else inlet["normal_velocity"],
        "pressure_drop": sum(tail) / len(tail),
        "swing": 0.5 * (max(tail) - min(tail)),
        "resistance": (base["mean"] - ambient) / (SINK_AREA * base["flux"]),
        "heat_balance": abs(temperature["energy"]["relative"]),
        "iterations": solve["iterations"],
        "converged": bool(solve["converged"]),
    }


def curve(runs: list[dict], key: str, drop: float) -> float | None:
    """`key` of the runs at a pressure drop: straight pieces in the
    logarithms, None outside the range of the runs (2 % of slack)."""
    points = sorted((r["pressure_drop"], r[key]) for r in runs)
    if not points or not points[0][0] / 1.02 <= drop <= points[-1][0] * 1.02:
        return None
    if len(points) == 1:
        return points[0][1]
    for (p0, v0), (p1, v1) in zip(points, points[1:]):
        if drop <= p1 or (p1, v1) == points[-1]:
            t = math.log(drop / p0) / math.log(p1 / p0)
            return math.exp(math.log(v0) + t * math.log(v1 / v0))
    return None


def compare(pins: list[dict], optimised: list[dict]) -> list[dict]:
    """One row per measured pressure drop that the runs of both sinks span."""
    rows = []
    for m in measured():
        drop = m["pressure_drop_Pa"]
        r_pins = curve(pins, "resistance", drop)
        r_opt = curve(optimised, "resistance", drop)
        if r_pins is None and r_opt is None:
            continue
        row = {
            "pressure_drop": drop,
            "measured": {
                "pins": m["R_th_pins_K_W"],
                "optimised": m["R_th_optimised_K_W"],
                "gain": 1.0 - m["R_th_optimised_K_W"] / m["R_th_pins_K_W"],
                "speed_pins": m["V_avg_pins_m_s"],
                "speed_optimised": m["V_avg_optimised_m_s"],
            },
            "computed": {
                "pins": r_pins,
                "optimised": r_opt,
                "gain": None if r_pins is None or r_opt is None else 1.0 - r_opt / r_pins,
                "speed_pins": curve(pins, "speed", drop),
                "speed_optimised": curve(optimised, "speed", drop),
            },
        }
        rows.append(row)
    return rows


def percent(computed: float | None, reference: float) -> str:
    return "      " if computed is None else f"{100.0 * (computed / reference - 1.0):+5.1f}%"


def number(value: float | None, form: str) -> str:
    return " " * len(format(0.0, form)) if value is None else format(value, form)


def report(pins: list[dict], optimised: list[dict], rows: list[dict]) -> None:
    for name, runs in (("pin array", pins), ("optimised sink", optimised)):
        print(f"runs of the {name}:")
        for r in sorted(runs, key=lambda r: r["speed"]):
            state = "converged" if r["converged"] else f"not settled, swing ±{r['swing']:.2f} Pa"
            print(
                f"  {r['speed']:5.2f} m/s  {r['pressure_drop']:6.2f} Pa  {r['resistance']:6.3f} K/W"
                f"  ({r['iterations']} iterations, {state})"
            )
    print("thermal resistance (K/W) at the measured pressure drops, computed against measured:")
    print("   Pa   pins: meas.  comp.   diff   optimised: meas.  comp.   diff   gain: meas.  comp.")
    for row in rows:
        m, c = row["measured"], row["computed"]
        gain = "     " if c["gain"] is None else f"{100.0 * c['gain']:5.1f}"
        print(
            f"  {row['pressure_drop']:3.0f}        {m['pins']:6.3f} {number(c['pins'], '6.3f')} {percent(c['pins'], m['pins'])}"
            f"             {m['optimised']:6.3f} {number(c['optimised'], '6.3f')} {percent(c['optimised'], m['optimised'])}"
            f"        {100.0 * m['gain']:5.1f}% {gain}%"
        )
    print("mean air speed (m/s) at the measured pressure drops; published = pitot reading times 0.850:")
    print("   Pa   pins: publ.  comp.  ratio   optimised: publ.  comp.  ratio")
    for row in rows:
        m, c = row["measured"], row["computed"]
        ratio = [
            "     " if c[k] is None else f"{c[k] / m[k]:5.2f}" for k in ("speed_pins", "speed_optimised")
        ]
        print(
            f"  {row['pressure_drop']:3.0f}        {m['speed_pins']:6.3f} {number(c['speed_pins'], '6.3f')}  {ratio[0]}"
            f"             {m['speed_optimised']:6.3f} {number(c['speed_optimised'], '6.3f')}  {ratio[1]}"
        )


def chart(pins: list[dict], optimised: list[dict], rows: list[dict], path: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    table = measured()
    drops = [m["pressure_drop_Pa"] for m in table]
    colours = {"pins": "#d95f02", "optimised": "#1b9e77"}
    names = {"pins": "pin array", "optimised": "optimised sink"}
    runs = {"pins": sorted(pins, key=lambda r: r["pressure_drop"]), "optimised": sorted(optimised, key=lambda r: r["pressure_drop"])}

    def line(ax, key, value, **style):
        """The runs as markers and their curve between them (straight in the logarithms)."""
        lo, hi = runs[key][0]["pressure_drop"], runs[key][-1]["pressure_drop"]
        xs = [lo * (hi / lo) ** (i / 80) for i in range(81)]
        ax.plot(xs, [curve(runs[key], value, x) for x in xs], "-", color=colours[key], lw=1.6)
        ax.plot([r["pressure_drop"] for r in runs[key]], [r[value] for r in runs[key]], "s", color=colours[key], ms=5, **style)

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6), constrained_layout=True)
    ax = axes[0]
    for key in ("pins", "optimised"):
        ax.plot(drops, [m[f"R_th_{key}_K_W"] for m in table], "o", color=colours[key], mfc="none", ms=7, label=f"{names[key]}, measured")
        line(ax, key, "resistance", label=f"{names[key]}, Foehncraft")
    ax.set_xlabel("pressure drop (Pa)")
    ax.set_ylabel("thermal resistance of the sink (K/W)")
    ax.set_title("Thermal resistance over pressure drop")
    ax.legend(fontsize=9)
    ax.grid(alpha=0.3)
    ax = axes[1]
    ax.plot(drops, [100.0 * (1.0 - m["R_th_optimised_K_W"] / m["R_th_pins_K_W"]) for m in table], "o", color="k", mfc="none", ms=7, label="measured")
    both = [row for row in rows if row["computed"]["gain"] is not None]
    ax.plot([row["pressure_drop"] for row in both], [100.0 * row["computed"]["gain"] for row in both], "-s", color="#7570b3", ms=5, lw=1.6, label="Foehncraft")
    ax.set_ylim(0.0, 50.0)
    ax.set_xlabel("pressure drop (Pa)")
    ax.set_ylabel("gain of the optimised sink, 1 − R_optimised/R_pins (%)")
    ax.set_title("What the optimisation gained")
    ax.legend(fontsize=9)
    ax.grid(alpha=0.3)
    ax = axes[2]
    for key in ("pins", "optimised"):
        speeds = [m[f"V_avg_{key}_m_s"] for m in table]
        ax.fill_between(drops, [SPEED_BAND[0] * v for v in speeds], [SPEED_BAND[1] * v for v in speeds], color=colours[key], alpha=0.15, lw=0)
        ax.plot(drops, speeds, "o", color=colours[key], mfc="none", ms=7, label=f"{names[key]}, published (pitot × 0.85)")
        line(ax, key, "speed", label=f"{names[key]}, Foehncraft")
    ax.set_xlabel("pressure drop (Pa)")
    ax.set_ylabel("mean air speed in the duct (m/s)")
    ax.set_title("Air speed: bands from a developed to a flat duct profile")
    ax.legend(fontsize=8, loc="upper left")
    ax.grid(alpha=0.3)
    fig.savefig(path, dpi=120)


def folders(text: str) -> list[Path]:
    return [Path(p) for p in text.split(",") if p]


def main() -> int:
    args = sys.argv[1:]
    if "--pins" not in args and "--optimised" not in args:
        sys.exit(__doc__)
    option = lambda name: args[args.index(name) + 1] if name in args else ""
    pins = [read_run(p) for p in folders(option("--pins"))]
    optimised = [read_run(p) for p in folders(option("--optimised"))]
    rows = compare(pins, optimised)
    report(pins, optimised, rows)
    if "--chart" in args:
        chart(pins, optimised, rows, Path(option("--chart")))
    if "--json" in args:
        Path(option("--json")).write_text(json.dumps({"pins": pins, "optimised": optimised, "rows": rows}, indent=1) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
