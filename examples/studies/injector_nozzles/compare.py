"""The nozzles of stage CV4 (step 36) against their measurements.

    python3 examples/studies/injector_nozzles/compare.py throttle RUN... [--chart OUT.png]
    python3 examples/studies/injector_nozzles/compare.py 210037 RUN
    python3 examples/studies/injector_nozzles/compare.py 210675 RUN

`throttle` (check V10): the mass flow of the throttle U of Winklhofer et
al. (2001) against the pressure drop, one run per pressure of
examples/cases/flow/two_fluid_cavitation_winklhofer.toml; `210037` (V11,
ECN Spray C) and `210675` (V12, ECN Spray A): one run each. The numbers of
a run come from its `nozzle.json`, the measured ones and their sources
from `data/`. Prints a line per run; with `--chart` draws the throttle.
"""

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def table(name):
    """The rows of a file of `data/` as dictionaries; empty cells are None."""
    lines = [x for x in (HERE / "data" / name).read_text().splitlines() if x and not x.startswith("#")]
    head = lines[0].split(",")
    return [dict(zip(head, x.split(","))) for x in lines[1:]]


def hole(run, name=None):
    """The record of a hole in the `nozzle.json` of a run."""
    holes = json.loads((Path(run) / "nozzle.json").read_text())["nozzles"]
    return next(h for h in holes if name in (None, h["name"]))


def throttle_points():
    """The measured pressure drops (bar) and mass flows (g/s)."""
    rows = table("winklhofer_throttle_u.csv")
    return [float(r["pressure_drop_bar"]) for r in rows], [float(r["mass_flow_g_s"]) for r in rows]


def at(x, xs, ys):
    """Linear interpolation between the measured points."""
    if not xs[0] <= x <= xs[-1]:
        return None
    for i in range(len(xs) - 1):
        if x <= xs[i + 1]:
            f = (x - xs[i]) / (xs[i + 1] - xs[i])
            return ys[i] + f * (ys[i + 1] - ys[i])
    return ys[-1]


def throttle(runs, chart=None):
    """Prints and returns [(pressure drop, mass flow, measured, record)]."""
    dp, flow = throttle_points()
    out = []
    for r in sorted((hole(r) for r in runs), key=lambda h: h["upstream_pressure"] - h["downstream_pressure"]):
        d = (r["upstream_pressure"] - r["downstream_pressure"]) / 1e5
        m = 1e3 * r["mass_flow"]
        ref = at(d, dp, flow)
        diff = "" if ref is None else f", measured {ref:.3f} g/s ({100.0 * (m / ref - 1.0):+.1f} %)"
        print(
            f"pressure drop {d:6.2f} bar: {m:.3f} g/s{diff}; C_d {r['discharge_coefficient']:.3f}, "
            f"C_v {r['velocity_coefficient']:.3f}, C_a {r['area_contraction']:.3f}, "
            f"vapour at the exit {r['vapour_fraction']:.3f}"
        )
        out.append((d, m, ref, r))
    if chart:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(7.5, 4.8))
        ax.plot(dp, flow, "o", color="black", mfc="white", label="measured (Winklhofer et al. 2001)")
        ax.plot([o[0] for o in out], [o[1] for o in out], "-s", color="#d62728", label="Foehncraft, two-fluid cavitation")
        ax.set_xlabel("pressure drop (bar), 100 bar upstream")
        ax.set_ylabel("mass flow (g/s)")
        ax.grid(alpha=0.3)
        ax.legend(loc="lower right")
        fig.tight_layout()
        fig.savefig(chart, dpi=130)
        print(f"wrote {chart}")
    return out


def ecn(which, run):
    """Prints and returns (record, measured row) of an ECN nozzle."""
    r = hole(run)
    ref = next(x for x in table("ecn_nozzles.csv") if x["nozzle"] == which)
    print(f"ECN {which}: vapour at the exit {r['vapour_fraction']:.4f}, exit velocity {r['exit_velocity']:.1f} m/s")
    for key, name, scale in [
        ("mass_flow", "mass flow (g/s)", 1e3),
        ("discharge_coefficient", "C_d", 1.0),
        ("velocity_coefficient", "C_v", 1.0),
        ("area_contraction", "C_a", 1.0),
    ]:
        v = r[key] * scale
        m = ref["mass_flow_g_s" if key == "mass_flow" else key]
        print(f"  {name:16s} {v:8.3f}" + (f"   measured {float(m):.3f} ({100.0 * (v / float(m) - 1.0):+.1f} %)" if m else ""))
    return r, ref


def main():
    args = sys.argv[1:]
    chart = None
    if "--chart" in args:
        i = args.index("--chart")
        chart = args[i + 1]
        del args[i : i + 2]
    if len(args) < 2:
        raise SystemExit(__doc__)
    if args[0] == "throttle":
        throttle(args[1:], chart)
    else:
        ecn(args[0], args[1])


if __name__ == "__main__":
    main()
