"""One command that checks boundary layer flashback (reacting flows, stage
H7): the derived field `flashback` (the velocity gradient of the flow at
the wall and its margin to the critical gradient of Lewis and von Elbe),
the critical gradient of a lean hydrogen-air flame from the flamelet
solver, and a lean hydrogen flame in a cold tube with chemistry in every
cell at three bulk velocities: at the critical velocity of the criterion
and at two and four times it.

    python3 tools/check/hydrogen_flashback.py        # about 2 hours after the build

It builds foehn, runs the tests of the derived field (exact on the Couette
flow of every cell type; the keys), solves the freely propagating flame at
phi 0.5 (S_L, the diffusivity of the fresh gas, g_c = S_L^2/(Pe_p alpha)),
runs the tube three times and draws the pictures of the gallery entry. It
prints one line per step: PASS or FAIL and the numbers that matter. The
whole output of a step is kept in target/hydrogen-flashback-check/NN-step.log,
the runs below the same folder. The last line says whether every step
passed; the exit status is 0 only then. It writes only below target/.

Needs Python 3, cargo and `pip install matplotlib h5py numpy` (the flame
positions are read from the fields). `--profile ci` takes the build
profile of the CI in place of the release build. `--only WORDS` runs the
build and then only the steps whose name contains one of the words
(separated by commas; the critical velocity needs the three tube runs).

Judged, never against stored results: the derived field gives the wall
gradient 8 U/D of the parabolic inflow of the tube within 2 % (+0.03 %
when built) and the margin g_w/g_c from it; each tube run keeps its
hydrogen atoms (1e-4 of the inflow) and has no failed reactor; at the
criterion's critical velocity (margin 1) the lean flame runs upstream
along the wall: hydrogen diffuses faster than heat (Lewis number about
0.3), so the curved, stretched leading edge near the wall burns faster
than the planar S_L the criterion is built on; at four times the
criterion's gradient it is carried downstream, and the speed of its
leading point rises with the velocity. The critical velocity where the
leading point stands still, interpolated between the runs, and the
Peclet number Pe_p that the criterion would need to give it are shown,
not judged: Pe_p = 10 is a fit to the scatter of tube burner data of
many fuels, and there is no measured flashback limit of this mixture
in this tube to judge against.
"""

import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "hydrogen-flashback-check"
CASES = "examples/cases"
FLAMELET = "flamelet_hydrogen_air_phi05_konnov"
TUBE = "flashback_hydrogen_tube_konnov"

results = []
only = []  # with --only: words, one of which the name of a step must contain
FOEHN = ""

# the tube (examples/cases/flow/flashback_hydrogen_tube_konnov.toml):
# diameter 4 mm, 12 mm long, 10 us steps, fields every 1 ms of the 6 ms
D = 0.004
LENGTH = 0.012
# the bulk velocities of the three runs (m/s): margins 8 U/D/g_c of about
# 1, 2 and 4 with g_c = 705 1/s of the flamelet at phi 0.5
VELOCITIES = (0.35, 0.70, 1.40)
# the time step of the case (s): with 20 us the forced reactors of the
# cells the front crosses near the cold wall fell back to the reactor alone
# in 1.6e-4 (0.7 m/s) and 1.6e-3 (1.4 m/s) of the cell steps (CHM002)
DT = 1.0e-5
# the leading point of the flame: the most upstream cell hotter than the
# middle of the fresh (298 K) and burnt (1644 K) temperatures
T_MID = 971.0
# the wall gradient of the derived field against 8 U/D at the inflow
GRADIENT = 0.02
# the hydrogen atoms that leave or stay against those that enter
ELEMENTS = 1e-4
# a leading point that moves less than this over the judged part of a run
# (the second half) counts as standing still (m/s)
STILL = 0.01
# expected warnings: none
EXPECTED = ()


def shown(path):
    """A path for a message: relative to the repository where it is inside."""
    try:
        return Path(path).relative_to(REPO)
    except ValueError:
        return path


def run(command, cwd=REPO):
    """Exit status, stdout, stderr and seconds of a command."""
    start = time.time()
    done = subprocess.run(command, cwd=cwd, capture_output=True, text=True, check=False)
    return done.returncode, done.stdout, done.stderr, time.time() - start


def step(name, command, judge, cwd=REPO):
    """Run a command, let `judge(status, stdout, stderr)` say (passed, note), print one line."""
    if only and results and not any(word in name.lower() for word in only):
        return True
    number = len(results) + 1
    print(f"  ...  {name}", end="\r", flush=True)
    status, out, err, seconds = run(command, cwd) if command else (0, "", "", 0.0)
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text("$ " + " ".join(command or ["(no command)"]) + f"\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except ImportError as problem:
        passed, note = False, f"a Python module is missing ({problem.name}): pip install matplotlib h5py numpy"
    except (KeyError, IndexError, TypeError, ValueError, ArithmeticError, OSError, AttributeError) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {shown(log)}"
    print(f"{mark}  {name:<34} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def built(status, out, err):
    if status == 0:
        return True, "foehn built"
    errors = [line.strip() for line in (err + out).splitlines() if "error" in line.lower()]
    return False, "the build failed" + (f": {errors[0][:120]}" if errors else "")


def tests(least):
    def judge(status, out, err):
        passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
        failed = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
        ok = status == 0 and failed == 0 and passed >= least
        return ok, f"{passed} passed, {failed} failed" + ("" if passed >= least else f" (expected at least {least})")

    return judge


def envelope(out):
    """The result of a tool's JSON envelope."""
    data = json.loads(out)
    return data.get("result", data)


FLAME = {}


def flamelet(status, out, err):
    r = envelope(out)
    s_l, a = r["flame_speed"], r["fresh_thermal_diffusivity"]
    g_c = r["flashback_gradient"]
    FLAME.update(speed=s_l, diffusivity=a, gradient=g_c)
    checks = [
        ("exit status", status == 0),
        ("check of the case", not r.get("failures")),
        # the printed gradient is the criterion of the derived field
        ("g_c = S_L^2/(10 alpha)", abs(g_c - s_l * s_l / (10.0 * a)) <= 1e-9 * g_c),
    ]
    missed = [n for n, ok in checks if not ok]
    note = (
        f"S_L {s_l:.4f} m/s, alpha {a * 1e6:.2f} mm2/s, g_c {g_c:.0f} 1/s, "
        f"critical bulk velocity g_c D/8 {g_c * D / 8:.3f} m/s"
    )
    if missed:
        note += "; OUT: " + ", ".join(missed)
    return not missed, note


def critical_of_case():
    """The critical gradient of `[output.flashback]` of the tube case."""
    import tomllib

    with open(REPO / CASES / "flow" / f"{TUBE}.toml", "rb") as f:
        fb = tomllib.load(f)["output"]["flashback"]
    return fb["laminar_speed"] ** 2 / (fb.get("penetration_peclet", 10.0) * fb["thermal_diffusivity"])


def centroids(group):
    import numpy as np

    pts = group["Points"][:]
    conn = group["Connectivity"][:]
    off = group["Offsets"][:]
    return np.array([pts[conn[off[i] : off[i + 1]]].mean(0) for i in range(len(off) - 1)])


def internal(h):
    g = h["VTKHDF"]
    return g if "Points" in g else g["internal"]


def leading_points(folder, dt=2.0e-5):
    """(t, x of the leading point) of every fields file of a tube run; x is
    the tube length once no cell is hotter than T_MID."""
    import h5py
    import numpy as np

    out = []
    for f in sorted(folder.glob("fields_*.vtkhdf")):
        n = int(f.stem.split("_")[1])
        with h5py.File(f) as h:
            g = internal(h)
            t = g["CellData"]["temperature"][:]
            x = centroids(g)[:, 0]
        hot = t > T_MID
        out.append((n * dt, float(x[hot].min()) if hot.any() else LENGTH))
    return out


def lead_speed(points):
    """The speed of the leading point (m/s, negative upstream): a straight
    line through the second half of the run, before the flame leaves."""
    import numpy as np

    inside = [(t, x) for t, x in points if x < LENGTH - 1e-4]
    half = points[-1][0] / 2
    late = [(t, x) for t, x in inside if t >= half] or inside[-3:]
    if len(late) < 2:
        return float("nan")
    t, x = np.array(late).T
    return float(np.polyfit(t, x, 1)[0])


def wall_gradient(folder, u_bulk):
    """The derived wall gradient and margin at the wall face nearest x = 1 mm
    of the first fields file (the cold parabolic inflow)."""
    import h5py
    import numpy as np

    first = sorted(folder.glob("fields_*.vtkhdf"))[0]
    with h5py.File(first) as h:
        # the boundary block of the wall `ymax` (polygons)
        wall = h["VTKHDF"]["ymax"]
        pts = wall["Points"][:]
        conn = wall["Polygons"]["Connectivity"][:]
        off = wall["Polygons"]["Offsets"][:]
        x = np.array([pts[conn[off[i] : off[i + 1]]][:, 0].mean() for i in range(len(off) - 1)])
        gw = wall["CellData"]["wall_velocity_gradient"][:]
        margin = wall["CellData"]["flashback_margin"][:]
    i = int(np.argmin(np.abs(x - 1.0e-3)))
    return gw[i], margin[i], 8.0 * u_bulk / D


def elements(folder):
    """The hydrogen imbalance over its inflow from the run's log."""
    log = (folder / "flow.log").read_text(errors="replace")
    m = re.findall(r"element H\s+inflow ([0-9.eE+-]+) kg/s, imbalance ([0-9.eE+-]+) kg/s", log)
    return abs(float(m[-1][1])) / float(m[-1][0]) if m else float("inf")


def problems_of(result):
    found = [str(p)[:120] for p in result["failures"] + result["warnings"]]
    return [p for p in found if not any(c in p for c in EXPECTED)]


RUNS = {}


def tube(name, u_bulk, expect, dt):
    """The judge of a tube run; `expect` is "upstream", "downstream" or None."""

    def judge(status, out, err):
        folder = WORK / name
        result = json.loads((folder / "flow.json").read_text())
        problems = problems_of(result)
        points = leading_points(folder, dt)
        speed = lead_speed(points)
        h = elements(folder)
        gw, margin, exact = wall_gradient(folder, u_bulk)
        g_c = critical_of_case()
        RUNS[u_bulk] = (speed, points)
        checks = [
            ("exit status", status == 0),
            ("failures or warnings", not problems),
            (f"hydrogen atoms within {ELEMENTS:g}", h <= ELEMENTS),
            (f"wall gradient within {GRADIENT:.0%} of 8U/D", abs(gw / exact - 1) <= GRADIENT),
            ("margin = g_w/g_c", abs(margin - gw / g_c) <= 1e-9 * margin),
        ]
        if expect == "upstream":
            checks.append(("flame runs upstream", speed < -STILL))
        elif expect == "downstream":
            checks.append(("flame carried downstream", speed > STILL or points[-1][1] >= LENGTH - 1e-4))
        missed = [n for n, ok in checks if not ok]
        start, end = points[0][1], points[-1][1]
        note = (
            f"margin {margin:.2f} (g_w {gw:.0f} 1/s, 8U/D {exact:.0f}), leading point "
            f"{start * 1e3:.1f} -> {end * 1e3:.1f} mm, {speed:+.3f} m/s, H atoms {h:.1e}"
        )
        if missed:
            note += "; OUT: " + ", ".join(missed) + (f" ({problems[0]})" if problems else "")
        return not missed, note

    return judge


def critical(status, out, err):
    """The critical velocity where the leading point stands still."""
    us = sorted(RUNS)
    speeds = [RUNS[u][0] for u in us]
    # the leading point moves downstream faster (upstream slower) as U rises
    rising = all(b > a for a, b in zip(speeds, speeds[1:]))
    u_c = None
    for (u0, s0), (u1, s1) in zip(zip(us, speeds), zip(us[1:], speeds[1:])):
        if s0 <= 0.0 <= s1:
            u_c = u0 + (u1 - u0) * (0.0 - s0) / (s1 - s0)
            break
    checks = [("three runs", len(us) == 3), ("lead speed rises with U", rising), ("bracketed", u_c is not None)]
    missed = [n for n, ok in checks if not ok]
    note = "lead speeds " + ", ".join(f"{s:+.3f}" for s in speeds) + " m/s at U " + ", ".join(f"{u:g}" for u in us)
    if u_c is not None and FLAME:
        g = 8.0 * u_c / D
        pe = FLAME["speed"] ** 2 / (g * FLAME["diffusivity"])
        note += f"; U_c {u_c:.3f} m/s (g {g:.0f} 1/s, criterion {FLAME['gradient']:.0f}): Pe_p {pe:.1f} (criterion 10)"
    if missed:
        note += "; OUT: " + ", ".join(missed)
    return not missed, note


def pictures(names):
    def judge(status, out, err):
        if status != 0:
            return False, "the plot script failed: " + (err.strip().splitlines() or ["no output"])[-1][:100]
        missing = [n for n in names if not (WORK / "pictures" / n).is_file()]
        if missing:
            return False, "not written: " + ", ".join(missing)
        return True, ", ".join(names) + f" in {shown(WORK / 'pictures')}"

    return judge


def finish():
    failed = [name for name, passed, _ in results if not passed]
    print()
    for name, passed, log in results:
        if not passed:
            lines = log.read_text(errors="replace").strip().splitlines()
            print(f"--- last lines of {shown(log)}")
            print("\n".join(line[:200] for line in lines[-15:]))
            print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        print("Send these lines; the whole logs are the files named above.")
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))


def main():
    global FOEHN
    profile = "release"
    known = {"--profile": 1, "--only": 1}
    words = sys.argv[1:]
    while words:
        if words[0] not in known or len(words) <= known[words[0]]:
            print(__doc__)
            sys.exit(0 if words[0] in ("-h", "--help") else 2)
        words = words[1 + known[words[0]] :]
    if "--profile" in sys.argv:
        profile = sys.argv[sys.argv.index("--profile") + 1]
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    FOEHN = str(TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    if WORK.exists() and not only:
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True, exist_ok=True)
    print(
        "Boundary layer flashback check (reacting flows, stage H7). "
        f"Logs and results: {shown(WORK)}/. About 2 hours after the build (three tube runs of about 40 minutes).\n"
    )
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step(
            "tests: flashback field and keys",
            ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--test", "flow", "--", "derived::couette", "derived::checks_of_the_derived"],
            tests(2),
        )
        step(
            "flamelet phi 0.5, critical gradient",
            [FOEHN, "--json", "chemistry", "flamelet", f"{CASES}/chemistry/{FLAMELET}.toml", "--csv", str(WORK / FLAMELET / "flamelet.csv")],
            flamelet,
        )
        for u, expect in zip(VELOCITIES, ("upstream", None, "downstream")):
            name = f"{TUBE}_u{round(u * 100):03d}"
            step(
                f"tube, U {u:g} m/s",
                [FOEHN, "flow", f"{CASES}/flow/{TUBE}.toml", "--out", str(WORK / name), "--set", f"constants.U={u}"],
                tube(name, u, expect, DT),
            )
        step("critical velocity", None, critical)
        step(
            "pictures",
            [sys.executable, "-m", "tools.plot.hydrogen_flashback", str(WORK / "pictures"), str(WORK)],
            pictures(["hydrogen_flashback_tube.png"]),
        )
    finish()


if __name__ == "__main__":
    main()
