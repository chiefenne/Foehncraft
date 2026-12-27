"""One command that checks the all-speed form across the events of a motion
bundle: layer events and a blow-down through an opening valve (step 32,
section 4e) on this machine.

    python3 tools/check/engine_blowdown.py

It builds foehn, runs the tests of the feature, runs a closed cylinder
through five changes of its mesh and a cylinder at 5 bar whose valve opens,
each once on the mesh of the repository and the blow-down once more on a
finer one, and draws the pictures of the gallery entry. It prints one line
per step: PASS or FAIL and the numbers that matter. The whole output of a
step is kept in target/engine-blowdown-check/NN-step.log, runs and pictures
below the same folder. The exit status is 0 only when every step passed. It
writes only below target/.

Needs Python 3 and cargo; the pictures also need `pip install matplotlib
h5py numpy`. `--profile ci` takes the build profile of the CI in place of
the release build; `--only WORDS` runs the build and then only the steps
whose name contains one of the words (separated by commas).

The numbers are judged against exact results: an event changes neither the
mass nor the total energy, a closed adiabatic gas and the gas left in a
cylinder that empties follow the isentrope, and a choked gap passes less
than the ideal choked flow.
"""

import csv
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from tools.check import engine_epoch_handover as steps
from tools.check.engine_epoch_handover import GAMMA, REPO, TARGET, all_of, built, flow_result, shown, step, tests
from tools.check.engine_valve_closure import bundle_written, table

WORK = TARGET / "engine-blowdown-check"
steps.WORK = WORK
BLOWDOWN = "examples/cases/flow/engine_valve_blowdown.toml"
LAYERS = "examples/cases/flow/engine_piston_layer_events.toml"
R_GAS = 8.314462618 / 0.0289647
P_OP = 101_325.0
OPENS, CLOSES = 540.0, 200.0
FINE = {"cell": 0.0015, "gap_cells": 4, "chamber_cells": 32}
# the views of the pictures (tools/plot/engine_blowdown.py)
SHOTS = [545.0, 560.0, 580.0, 600.0]


def gap_area(angle):
    """The open area of the example valve (m²): two gaps of its lift by the
    depth of the slab (foehncraft_flow::valve_example)."""
    lift_min, lift, depth = 0.0005, 0.008, 0.01
    open_for = CLOSES + 720.0 - OPENS
    s = math.sin(math.pi * (angle - OPENS) / open_for) ** 2
    return 2.0 * depth * (lift_min + (lift - lift_min) * s)


def choked(p, t):
    """The ideal choked mass flux of a gas at rest at `p`, `t` (kg/(m² s))."""
    g = GAMMA
    return p * math.sqrt(g / (R_GAS * t)) * (2.0 / (g + 1.0)) ** (0.5 * (g + 1.0) / (g - 1.0))


def layers_case(to):
    """The case of the layer events with the all-speed form."""
    text = (REPO / LAYERS).read_text()
    old = 'density = "variable"\nthermodynamic_pressure = "closed-volume"'
    assert text.count(old) == 1, LAYERS
    text = text.replace(old, 'density = "compressible"')
    text = text.replace("../../bundles", (REPO / "examples/bundles").as_posix())
    text += '\n[[output.probes]]\nname = "gas"\npoint = [0.002, 0.043, 0.043]\n'
    Path(to).write_text(text)
    return str(to)


def layer_pressure(run):
    """Crank angle and pressure of the closed cylinder, and the isentrope of
    its volume."""
    import numpy as np

    h, q = table(Path(run) / "history.csv"), table(Path(run) / "probes.csv")
    v = dict(zip(h["step"], zip(h["crank_angle"], h["volume"])))
    v0 = max(h["volume"][0], h["volume"][-1])
    angle, volume = np.array([v.get(s, (180.0, v0)) for s in q["step"]]).T
    return angle, P_OP + np.array(q["gas_p"]), P_OP * (v0 / volume) ** GAMMA


def events(run):
    with open(Path(run) / "events.csv") as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


def kept(run):
    """The largest relative change of mass and total energy at an event."""
    worst = {"mass": 0.0, "total_energy": 0.0}
    for e in events(run):
        for k in worst:
            worst[k] = max(worst[k], abs(float(e[f"{k}_after"]) / float(e[f"{k}_before"]) - 1.0))
    return worst["mass"], worst["total_energy"]


def layers(out_dir):
    def judge(status, out, err):
        flow_result(out_dir, status, err)
        mass, energy = kept(out_dir)
        angle, p, exact = layer_pressure(out_dir)
        off = max(abs(a / b - 1.0) for a, b in zip(p, exact))
        n = len(events(out_dir))
        ok, missed = all_of([
            ("five events", n == 5),
            ("mass", mass < 1e-13),
            ("total energy", energy < 1e-13),
            ("isentrope", off < 5e-3),
            ("back at the start pressure", abs(p[-1] / P_OP - 1.0) < 5e-4),
        ])
        return ok, (f"{n} events, mass to {mass:.0e}, total energy to {energy:.0e}, {max(p) / 1e5:.2f} bar at the top, "
                    f"at most {100.0 * off:.2f} % off the isentrope{missed}")

    return judge


def blowdown(out_dir):
    def judge(status, out, err):
        flow_result(out_dir, status, err)
        mass, energy = kept(out_dir)
        t = table(Path(out_dir) / "engine.csv")
        rows = [i for i, a in enumerate(t["crank_angle"]) if a > OPENS + 0.05]
        p, a = t["pressure"], t["crank_angle"]
        rho = [m / v for m, v in zip(t["mass"], t["volume"])]
        s = rows[0]
        off = max(abs(p[i] / (p[s] * (rho[i] / rho[s]) ** GAMMA) - 1.0) for i in rows)
        n = max(1, round(0.5 / (a[1] - a[0])))
        ratio = [
            -(t["mass"][i + n] - t["mass"][i - n]) / (t["time"][i + n] - t["time"][i - n])
            / (choked(p[i], t["temperature"][i]) * gap_area(a[i]))
            for i in rows[n:-n]
        ]
        ok, missed = all_of([
            ("mass at the opening", mass < 1e-13),
            ("total energy at the opening", energy < 1e-13),
            ("the cylinder empties", p[-1] < 0.45 * p[s]),
            ("isentrope", off < 6e-3),
            ("choked flow", 0.6 < min(ratio) and max(ratio) < 1.0),
        ])
        return ok, (f"opening: mass to {mass:.0e}, total energy to {energy:.0e}; {p[s] / 1e5:.2f} to {p[-1] / 1e5:.2f} bar, "
                    f"at most {100.0 * off:.2f} % off the isentrope; flow {min(ratio):.2f} to {max(ratio):.2f} of the "
                    f"ideal choked one{missed}")

    return judge


def main():
    profile = "release"
    if "--profile" in sys.argv:
        profile = sys.argv[sys.argv.index("--profile") + 1]
    if "--only" in sys.argv:
        steps.only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    foehn = str(TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    WORK.mkdir(parents=True, exist_ok=True)
    print(f"All-speed form across events check (step 32, section 4e). Logs and results: {shown(WORK)}/. "
          "About 25 minutes after the build.\n")
    unit = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--lib", "--"]
    flow = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--test", "flow", "--"]

    def out(name):
        return str(WORK / name)

    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("unit tests of the hand-over", unit + ["handover::"], tests(6))
        step("tests of a gas across events",
             flow + ["engine_bundle::with_meshes::a_uniform_stream_of_gas", "all_speed_form", "blows_down"], tests(4))
        step("closed cylinder, five changes of the mesh",
             [foehn, "flow", layers_case(WORK / "layers.toml"), "--out", out("layers")], layers(out("layers")))
        step("blow-down through the valve", [foehn, "flow", BLOWDOWN, "--out", out("blowdown")],
             blowdown(out("blowdown")))
        step("bundle for the pictures", [foehn, "motion", "example", out("fine_bundle"), "--json", "--valve",
                                         json.dumps(FINE)], bundle_written, fresh=["fine_bundle"])
        step("blow-down on a finer mesh",
             [foehn, "flow", BLOWDOWN, "--out", out("fine"), "--set", f'mesh_motion.bundle="{WORK / "fine_bundle"}"',
              "--set", "time.time_step=6.944444444444445e-6", "--set", "solver.outer_tolerance=3e-7",
              "--set", "solver.outer_iterations=60", "--set", f"engine.fields_angles={SHOTS}"],
             blowdown(out("fine")), needs=["fine_bundle"])
        runs = ["fine", "blowdown", "layers"]
        step("pictures", [sys.executable, "-m", "tools.plot.engine_blowdown", out("pictures")] + [out(r) for r in runs],
             steps.pictures(["engine_blowdown_mach.png", "engine_blowdown_curves.png"]), needs=runs)
    failed = [name for name, passed, _ in steps.results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(steps.results)} STEPS FAILED: " + ", ".join(failed))
        sys.exit(1)
    print(f"ALL {len(steps.results)} STEPS PASSED" + (" (only the chosen steps)" if steps.only else ""))


if __name__ == "__main__":
    main()
