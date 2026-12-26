"""One command that checks the rotating zones of the two-fluid model
(step 36, stage CV5, first part) on this machine.

    python3 tools/check/two_fluid_rotating_zone.py

It builds foehn, runs the tests of the feature and the case of the turning
box, whose bubbles drift to the axis with a speed known exactly, one line
per step: PASS or FAIL and the numbers that matter. The whole output of a
step is kept in target/two-fluid-rotating-zone-check/NN-step.log. The last
line says whether every step passed; the exit status is 0 only then. It
writes only below target/.

Needs Python 3 and cargo. `--profile ci` takes the build profile of the CI
in place of the release build. `--only WORDS` runs the build and then only
the steps whose name contains one of the words (separated by commas).
"""

import math
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from tools.check import two_fluid_cavitation as base  # noqa: E402
from tools.check.two_fluid_cavitation import built, step, table, tests  # noqa: E402

base.WORK = base.TARGET / "two-fluid-rotating-zone-check"
WORK = base.WORK
OMEGA = 20.0  # rad/s
RHO_L, RHO_G, MU_L, D = 998.2, 1.2, 1.0e-3, 2.0e-4  # of the case


def drift(radius):
    """The speed at which the drag of a small bubble (Ishii & Zuber
    1979) holds (rho_l - rho_g) Omega^2 r."""
    pull = (RHO_L - RHO_G) * OMEGA**2 * radius * math.pi * D**3 / 6.0
    w = 0.01
    for _ in range(200):
        re = RHO_L * w * D / MU_L
        drag = 3.0 * math.pi * MU_L * D * (1.0 + 0.1 * re**0.75)
        w = 0.5 * (w + pull / drag)
    return w


def turning_box(status, stdout, err):
    base.ran(status, err)
    head, rows = table(WORK / "box/line_ray.csv")
    x, y, u, v, ug, vg = (head.index(n) for n in ("x", "y", "u", "v", "u_gas", "v_gas"))
    water = air = 0.0
    n = 0
    for r in rows:
        radius = math.hypot(r[x], r[y])
        if not 0.012 < radius < 0.03:
            continue
        ex, ey = r[x] / radius, r[y] / radius
        water = max(water, abs((r[v] * ex - r[u] * ey) / (OMEGA * radius) - 1.0))
        inward = -((r[ug] - r[u]) * ex + (r[vg] - r[v]) * ey)
        air = max(air, abs(inward / drift(radius) - 1.0))
        n += 1
    note = f"water within {100 * water:.2f} % of solid-body rotation, drift of the bubbles within {100 * air:.1f} % of the exact speed"
    return n >= 3 and water < 2e-3 and air < 0.02, note


def main():
    profile = "release"
    if "--profile" in sys.argv:
        profile = sys.argv[sys.argv.index("--profile") + 1]
    if "--only" in sys.argv:
        base.only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    if WORK.exists() and not base.only:
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True, exist_ok=True)
    print(f"Two-fluid rotating zone check (step 36, CV5). Logs and results: {base.shown(WORK)}/. A minute after the build.\n")
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("tests of the rotating zone",
             ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--test", "flow2", "--", "rotating_zone"], tests(2))
        step("tests of a turned sector",
             ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--test", "flow2", "--", "turning_sector", "a_turned_sector"], tests(2))
        step("bubbles in a turning box",
             [str(base.TARGET / profile / "foehn"), "flow", "examples/cases/flow/two_fluid_turning_box.toml", "--out", str(WORK / "box")],
             turning_box, fresh=["box"])
    failed = [name for name, passed, _ in base.results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(base.results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(base.results)} STEPS PASSED" + (" (only the chosen steps)" if base.only else ""))


if __name__ == "__main__":
    main()
