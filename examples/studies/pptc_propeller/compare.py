"""The Potsdam propeller against the measurements of SVA Potsdam (step 36,
CV5): thrust and torque coefficients with and without cavitation.

    python3 examples/studies/pptc_propeller/compare.py STEADY CAVITATION [--from SECONDS] [--out CHART.png]

STEADY and CAVITATION are the output folders of steady.toml and
cavitation.toml. The cavitating run is averaged from `--from` (default: the
last third) to its end. K_T = T/(rho n^2 D^4) and 10 K_Q = 10 Q/(rho n^2
D^5) of the five blades without the hub.

Measured: U. Barkmann, H.-J. Heinke, L. Luebke, "Potsdam Propeller Test
Case (PPTC), Test Case Description", Second International Symposium on
Marine Propulsors (smp'11), Hamburg 2011, case 2.3.1 (K_T = 0.387 without
cavitation), and the cavitation tests of report 3753 of SVA Potsdam (2011),
Data courtesy of SVA Potsdam, https://www.sva-potsdam.de.
"""

import argparse
import csv
import json
import os

import tomllib

BLADES, DIAMETER = 5, 0.25
KT_MEASURED = 0.387  # without cavitation, J = 1.019 (case 2.3.1)
# report 3753, J corrected for the tunnel 0.9947: sigma_n, K_T, 10 K_Q
TUNNEL = [(5.08, 0.3805, 0.9762), (2.07, 0.3735, 0.9698)]


def rows(folder, name):
    with open(os.path.join(folder, name)) as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


def coefficients(folder, start=None):
    with open(os.path.join(folder, "case.resolved.toml"), "rb") as f:
        case = tomllib.load(f)
    rho, n = case["fluid"]["density"], abs(case["constants"]["spin"]) / 6.283185307179586
    if start is None:  # a steady run: the table of the boundaries at its end
        blade = next(r for r in rows(folder, "boundaries.csv") if r["boundary"] == "blade")
        force, torque = [float(blade["force_x"])], [float(blade["torque"])]
    else:
        table = rows(folder, "forces.csv")
        table = [r for r in table if float(r["time"]) >= start] or table[-1:]
        force, torque = ([float(r[k]) for r in table] for k in ("blade_fx", "blade_torque"))
    a, b = BLADES / (rho * n**2 * DIAMETER**4), 10 * BLADES / (rho * n**2 * DIAMETER**5)
    return {
        "KT": a * abs(sum(force) / len(force)),
        "10KQ": b * abs(sum(torque) / len(torque)),
        "KT spread": a * (max(force) - min(force)),
    }



def compare(steady, cavitation, start=None):
    """The coefficients of both runs and their change next to the measured one."""
    dry = coefficients(steady)
    vapour = rows(cavitation, "cavitation.csv")
    end = float(vapour[-1]["time"])
    start = start if start is not None else end * 2 / 3
    wet = coefficients(cavitation, start)
    late = [float(r["vapour_volume"]) for r in vapour if float(r["time"]) >= start]
    return {
        "KT without cavitation": round(dry["KT"], 4),
        "KT measured": KT_MEASURED,
        "10KQ without cavitation": round(dry["10KQ"], 4),
        "KT with cavitation": round(wet["KT"], 4),
        "10KQ with cavitation": round(wet["10KQ"], 4),
        "KT spread in the average": round(wet["KT spread"], 4),
        "change of KT": round(wet["KT"] / dry["KT"] - 1, 4),
        "change of KT measured": round(TUNNEL[1][1] / TUNNEL[0][1] - 1, 4),
        "change of KQ": round(wet["10KQ"] / dry["10KQ"] - 1, 4),
        "change of KQ measured": round(TUNNEL[1][2] / TUNNEL[0][2] - 1, 4),
        "vapour per blade (cm3)": round(1e6 * sum(late) / len(late), 3),
        "averaged from (s)": start,
        "to (s)": end,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("steady")
    p.add_argument("cavitation")
    p.add_argument("--from", dest="start", type=float)
    p.add_argument("--out")
    a = p.parse_args()
    result = compare(a.steady, a.cavitation, a.start)
    dry, vapour = coefficients(a.steady), rows(a.cavitation, "cavitation.csv")
    if a.out:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        t = [1e3 * float(r["time"]) for r in vapour]
        force = rows(a.cavitation, "forces.csv")
        with open(os.path.join(a.cavitation, "case.resolved.toml"), "rb") as f:
            case = tomllib.load(f)
        turns = case["constants"]["spin"] / 6.283185307179586
        scale = BLADES / (case["fluid"]["density"] * turns**2 * DIAMETER**4)
        fig, (up, low) = plt.subplots(2, 1, figsize=(9, 6), sharex=True, constrained_layout=True)
        up.plot(t, [1e6 * float(r["vapour_volume"]) for r in vapour], color="#1f6fb4")
        up.set_ylabel("vapour per blade (cm³)")
        low.plot([1e3 * float(r["time"]) for r in force], [scale * abs(float(r["blade_fx"])) for r in force], color="#c0392b")
        low.axhline(dry["KT"], color="0.4", ls="--", lw=1)
        low.annotate("without cavitation", (t[-1], dry["KT"]), ha="right", va="bottom", fontsize=9)
        low.set(xlabel="time (ms)", ylabel="thrust coefficient K_T", ylim=(0.3, 0.45))
        fig.savefig(a.out, dpi=130)
        result["image"] = a.out
    print(json.dumps(result))


if __name__ == "__main__":
    main()
