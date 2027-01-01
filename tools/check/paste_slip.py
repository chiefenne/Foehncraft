"""One command that checks the slip of pastes along walls (step 41, D%PR%) on
this machine.

    python3 tools/check/paste_slip.py

It builds foehn, runs the tests of the wall slip, lets a paste slide through a
slit by three friction laws against the exact profile, turns a cylinder in a
liquid that slides on it against the exact torque, presses a dab that slides
on both plates against its exact force, compares a paste with a yield stress
that sticks with one that slides, and draws the pictures of the gallery entry.
One line per step: PASS or FAIL and the numbers that matter. The whole output
of a step is kept in target/paste-slip-check/NN-step.log, the results below
the same folder. The last line says whether every step passed; the exit status
is 0 only then. It writes only below target/. About 20 minutes, most of them
for the four runs of the press.

Needs Python 3, cargo and `pip install numpy`; the pictures need h5py and
matplotlib. `--profile ci` takes the build profile of the CI in place of the
release build. `--only WORDS` runs the build and then only the steps whose
name contains one of the words (separated by commas).

The numbers are judged against exact solutions, never against stored ones.
"""

import json
import math
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from tools.check import paste as P
from tools.check import two_fluid_numerics_base as frame
from tools.check.compression import rows
from tools.check.rheology import second_order

CASES = "examples/cases/flow/"
# the friction laws of the slit, k (Pa (s/m)^m) and m: 3 mm/s at 250 Pa
LAWS = {"root": (4564.0, 0.5), "linear": (8.3333e4, 1.0), "square": (2.7778e7, 2.0)}
# the press: viscosity (Pa s), friction of the plates (Pa s/m) for a slip
# length of 0.1 and 1 mm, and the friction on the paste with a yield stress
MU = 100.0
FRICTION = {"0.1": 1.0e6, "1": 1.0e5}
PASTE_FRICTION = 1.0e5
# the bands, set before the runs: the mean over the stroke, and single means
# of ten steps (that of paste.py)
MEAN, SINGLE, VOLUME = 0.03, P.FORCE, 1e-6
# the cylinders: viscosity, radii, depth, speed, friction
CYLINDER = (5e-4, 0.05, 0.10, 0.01, 10.0, 0.1)
TORQUE = 0.02


def press_force(t, friction):
    """Force (N) on a disc of a Newtonian liquid that slides on both plates:
    the flow along the gap and the stretching of the layer."""
    h, r, b = P.gap(t), P.radius(t), MU / friction
    slip = (b / 2) / (h / 12 + b / 2)
    along = math.pi * MU * P.SPEED * r**4 * 1.5 / (h**3 * (1 + 6 * b / h))
    return along + math.pi * r * r * MU * P.SPEED / h * (1 + 2 * slip)


def slipping_stress(mean, h, friction):
    """Stress at the wall (Pa) of the paste of paste.py that flows with the
    mean speed `mean` between plates it slides on."""
    low, high = 0.0, mean
    for _ in range(80):
        slip = 0.5 * (low + high)
        low, high = (slip, high) if friction * slip < P.wall_stress(mean - slip, h) else (low, slip)
    return friction * high


def paste_force(t, friction, parts=200):
    """Force (N) of a thin layer of that paste (the stretching left out)."""
    h, d = P.gap(t), P.radius(t) / parts
    return sum(
        math.pi * r * r * 2 * slipping_stress(P.SPEED * r / (2 * h), h, friction) / h * d
        for r in ((i + 0.5) * d for i in range(parts))
    )


def torque():
    """Torque (N m) between two cylinders on which the liquid slides."""
    mu, r1, r2, depth, omega, beta = CYLINDER
    b = omega / (1 / r1**2 - 1 / r2**2 + 2 * mu / beta * (1 / r1**3 + 1 / r2**3))
    return 4 * math.pi * mu * b * depth


def squeezed(folder, exact, mean_band=MEAN):
    """The force over the stroke, the first tenth left out: the dab starts as
    a cylinder."""

    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        f = [(x, exact(t)) for t, x in P.pressed(folder) if t > P.END / 10]
        off = [x / e - 1 for x, e in f]
        mean, worst = sum(off) / len(off), max(map(abs, off))
        v = rows(Path(folder) / "vof.csv")
        lost = abs(v[-1]["volume"] / v[0]["volume"] - 1)
        return abs(mean) <= mean_band and worst <= SINGLE and lost < VOLUME, (
            f"{f[-1][0]:.1f} N at the end (exact {f[-1][1]:.1f}), {100 * mean:+.1f} % on average and at most "
            f"{100 * worst:.1f} % off, volume to {lost:.0e}"
        )

    return judge


def turned(work):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)

        def walls(name):
            r = json.loads((work / name / "result.json").read_text(encoding="utf-8"))
            return {b["name"]: b["torque"] for b in r["solves"][0]["boundaries"] if b.get("torque") is not None}

        exact = torque()
        off = [max(abs(-w["inner"] / exact - 1), abs(w["outer"] / exact - 1))
               for w in (walls("cylinder_16"), walls("cylinder_32"))]
        solid = [max(map(abs, walls(f"solid_{n}").values())) / exact for n in (16, 32)]
        ok = off[1] < TORQUE and off[1] < off[0] and solid[0] / solid[1] > 3.5
        return ok, (f"torque {100 * off[0]:.1f} and {100 * off[1]:.1f} % off on 16 and 32 cells; turning as a solid "
                    f"{100 * solid[0]:.1f} and {100 * solid[1]:.1f} % of it is left")

    return judge


def drawn(folder):
    def judge(status, out, err):
        files = sorted(folder.glob("paste_slip*.png"))
        ok = status == 0 and len(files) == 2 and all(f.stat().st_size > 10_000 for f in files)
        return ok, ", ".join(str(frame.shown(f)) for f in files) if ok else frame.last_line(out + err)

    return judge


def changed(work, source, name, pairs):
    """The case `source` with some of its text replaced, as `name`.toml."""
    text = (REPO / CASES / source).read_text(encoding="utf-8")
    for a, b in pairs:
        if a not in text:
            raise SystemExit(f"{source} does not hold: {a}")
        text = text.replace(a, b)
    path = work / f"{name}.toml"
    path.write_text(text, encoding="utf-8")
    return str(path)


def slit_case(work, name):
    k, m = LAWS[name]
    return changed(work, "paste_slit_slip.toml", f"slit_{name}",
                   [("consistency = 4564.0 ", f"consistency = {k} "), ("index = 0.5                 #", f"index = {m} #")])


def cylinder_case(work, n, solid):
    pairs = [("n_theta = 64", f"n_theta = {4 * n}"), ("n_r = 16", f"n_r = {n}"), ("rotor_layers = 8", f"rotor_layers = {n // 2}")]
    if solid:
        pairs.append(("[boundary.outer]\ntype = \"wall\"\n",
                      "[boundary.outer]\ntype = \"wall\"\nvelocity = [\"-spin * y\", \"spin * x\", 0.0]\n"))
    return changed(work, "taylor_couette_slip.toml", f"{'solid' if solid else 'cylinder'}_{n}", pairs)


def paste_case(work, slides):
    """The paste with a yield stress in the press of this check: the finer
    mesh and the thinner air of paste_press_slip.toml."""
    pairs = [("viscosity = 0.1\n", "viscosity = 0.01\n"), ("cells = [12, 140, 1]", "cells = [12, 280, 1]")]
    if slides:
        pairs += [(f"[boundary.{w}]{note}\ntype = \"wall\"\n",
                   f"[boundary.{w}]\ntype = \"wall\"\n[boundary.{w}.slip]\nfriction = {PASTE_FRICTION}\n")
                  for w, note in (("xmin", "                      # the chip"), ("xmax", "                      # the heat sink"))]
    return changed(work, "paste_press.toml", "paste_slides" if slides else "paste_sticks", pairs)


def main():
    if "-h" in sys.argv or "--help" in sys.argv:
        sys.exit(__doc__)
    profile = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "release"
    if "--only" in sys.argv:
        frame.only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    foehn = str(frame.TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    work = frame.WORK = frame.TARGET / "paste-slip-check"
    if work.exists() and not frame.only:
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    print(f"Check of the slip of pastes along walls (step 41). Logs and results: {frame.shown(work)}/.\n")
    step = frame.step

    def flow(case, name):
        return [foehn, "flow", case, "--out", str(work / name)]

    if step("build foehn", ["cargo", "build", *cargo, "-p", "foehncraft-cli"], frame.built):
        step(
            "friction of a wall, unit tests",
            ["cargo", "test", *cargo, "-p", "foehncraft-kernels", "--lib", "--", "wall_slip::"],
            frame.tests(3),
        )
        step(
            "slit and moving walls, flow tests",
            ["cargo", "test", *cargo, "-p", "foehncraft-flow", "--test", "flow2", "--", "sliding"],
            frame.tests(2),
        )
        for name in LAWS:
            step(f"exact slit profile, {name} law", flow(slit_case(work, name), f"slit_{name}"),
                 second_order(work / f"slit_{name}"), fresh=[f"slit_{name}"])
        names = [("solid" if s else "cylinder", n, s) for s in (False, True) for n in (16, 32)]
        step(
            "torque between cylinders",
            [flow(cylinder_case(work, n, s), f"{what}_{n}") for what, n, s in names],
            turned(work),
            fresh=[f"{what}_{n}" for what, n, _ in names],
        )
        for b, beta in FRICTION.items():
            case = changed(work, "paste_press_slip.toml", f"press_{b}", [("friction = 1.0e6 ", f"friction = {beta} ")])
            step(f"force of the press, slip length {b} mm", flow(case, f"press_{b}"),
                 squeezed(work / f"press_{b}", lambda t, beta=beta: press_force(t, beta)), fresh=[f"press_{b}"])
        # the thin layer leaves the stretching out: the band of single means
        # only
        step("paste with a yield stress that sticks", flow(paste_case(work, False), "paste_sticks"),
             squeezed(work / "paste_sticks", P.force, SINGLE), fresh=["paste_sticks"])
        step("paste with a yield stress that slides", flow(paste_case(work, True), "paste_slides"),
             squeezed(work / "paste_slides", lambda t: paste_force(t, PASTE_FRICTION), SINGLE), fresh=["paste_slides"])
        pictures = work / "pictures"
        pictures.mkdir(exist_ok=True)
        step(
            "pictures",
            [sys.executable, "-m", "tools.plot.paste_slip", str(pictures), str(work)],
            drawn(pictures),
            needs=["paste_sticks", "paste_slides", *(f"slit_{n}" for n in LAWS)],
        )
    failed = [name for name, passed, _ in frame.results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(frame.results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(frame.results)} STEPS PASSED" + (" (only the chosen steps)" if frame.only else ""))


if __name__ == "__main__":
    main()
