"""One command that compares the stress and the shape of continuous castings
with measurements (step 41, stage R3).

    python3 tools/check/casting_stress.py

- A round billet of AA6063, 320 mm across: the stress that is left in it,
  measured with neutrons by Drezet & Phillion, Metallurgical and Materials
  Transactions A 41 (2010) 3396, figure 7.
- A sheet ingot of AA1201 cast at 60 and 80 mm/min: how far its rolling faces
  come in, measured by Drezet & Rappaz, ibid. 27 (1996) 3214, figures 11, 12.

It builds foehn, runs the tests of the creep and of the slice that travels,
computes the temperatures of the castings and then their stress, and draws the
picture. One line per step: PASS or FAIL and the numbers that matter. The whole
output of a step is kept in target/casting-stress-check/NN-step.log, the
results below the same folder. The last line says whether every step passed;
the exit status is 0 only then. It writes only below target/.

Needs Python 3, cargo and `pip install h5py numpy`; the picture needs
matplotlib. `--profile ci` takes the build profile of the CI in place of the
release build. `--only WORDS` runs the build and then only the steps whose
name contains one of the words (separated by commas).
"""

import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from tools.check import two_fluid_numerics_base as frame

FLOW = "examples/cases/flow/"
STRUCTURE = REPO / "examples/cases/structure"
RADIUS = 160.0
# read from figure 7 of the paper of 2010: radius in mm, stress in MPa
BILLET = {
    "radial": [(5, 60), (25, 58), (40, 55), (60, 47), (75, 39), (110, 20), (130, 10), (157, 0)],
    "hoop": [(5, 56), (25, 45), (40, 28), (60, 1), (75, -20), (110, -56), (130, -66), (157, -68)],
    "axial": [(39, 67), (78, 8), (117, -37), (137, -51), (149, -57), (157, -61)],
}
# The bands, set before the first run. Stress: the difference (root mean
# square) of each component in MPa; the radius at which hoop and axial stress
# change sign within 20 mm of 60 and 85 mm.
OFF, SIGN = {"radial": 15.0, "hoop": 30.0, "axial": 30.0}, (20.0, {"hoop": 60.0, "axial": 85.0})
# how far each rolling face comes in (mm) at the casting speeds (mm/min),
# within 15 %
PULL, SHARE = {60: 19.2, 80: 23.5}, 0.15
# the ingot in its mould, 550 mm thick at its middle, and the cooling of its
# face as figure 4 of the paper of 1996 has it
INGOT = [
    "mesh.generate.upper=[0.275,0.0,0.01]",
    "mesh.generate.cells=[55,200,1]",
    'boundary.xmax.energy.heat_transfer_coefficient="if(y > -0.045, 280.0, if(y > -0.065, 10.0, 20000.0))"',
    'boundary.xmax.energy.ambient_temperature="if(y > -0.065, 373.15, 298.15)"',
]


def last(folder):
    from tools.plot.structure_solid import read_vtk

    return read_vtk(str(max(Path(folder).glob("solidification_*.vtk"))))


def over_radius(folder):
    """Radius (mm) and the stress (MPa) along, around and across it on the
    cut y = 0 of the slice."""
    import numpy as np

    points, _, _, _, s = last(folder)
    on = (np.abs(points[:, 1]) < 1e-7) & (np.abs(points[:, 2]) < 1e-7)
    r = 1e3 * points[on, 0]
    order = np.argsort(r)
    return r[order], {
        k: s[f"stress_{c}"][on][order] / 1e6 for k, c in (("radial", "xx"), ("hoop", "yy"), ("axial", "zz"))
    }


def billet(folder):
    def judge(status, out, err):
        import numpy as np

        if status != 0:
            return False, frame.last_line(err)
        r, s = over_radius(folder)
        ok, said = True, []
        for k, points in BILLET.items():
            at, value = np.array(points, float).T
            off = float(np.sqrt(np.mean((np.interp(at, r, s[k]) - value) ** 2)))
            ok &= off <= OFF[k]
            text = f"{k} {s[k][0]:.0f} in the middle, {s[k][-1]:.0f} at the surface, {off:.0f} MPa off"
            if k in SIGN[1]:
                i = int(np.argmax(s[k] < 0))
                zero = float(r[i - 1] + (r[i] - r[i - 1]) * s[k][i - 1] / (s[k][i - 1] - s[k][i]))
                ok &= abs(zero - SIGN[1][k]) <= SIGN[0]
                text += f", zero at {zero:.0f} mm (measured {SIGN[1][k]:.0f})"
            said.append(text)
        return bool(ok), "; ".join(said)

    return judge


def pull_in(folder):
    """Height (m) and how far the face came in since it set (mm)."""
    import numpy as np

    points, _, _, vec, _ = last(folder)
    on = (np.abs(points[:, 0] - points[:, 0].max()) < 1e-7) & (np.abs(points[:, 2]) < 1e-7)
    order = np.argsort(points[on, 1])
    return points[on, 1][order], -1e3 * vec["displacement_since_set"][on, 0][order]


def ingot(folder, speed):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(err)
        import numpy as np

        y, u = pull_in(folder)
        middle = (y > 0.75) & (y < 1.05)
        got, spread = float(u[middle].mean()), float(np.ptp(u[middle]))
        return abs(got / PULL[speed] - 1) <= SHARE, (
            f"each face comes in by {got:.1f} mm (measured {PULL[speed]}), the same to {spread:.1f} mm over 300 mm"
        )

    return judge


def call(work, name, case, fields, change=()):
    """The call of a structure case that reads the file `fields`."""
    lines = (STRUCTURE / f"{case}.toml").read_text(encoding="utf-8").splitlines()
    text = "\n".join(f'series = "{fields.as_posix()}"' if x.startswith("series = ") else x for x in lines)
    text = text.replace('mesh = "', f'mesh = "{STRUCTURE.as_posix()}/')
    for a, b in change:
        assert a in text, a
        text = text.replace(a, b)
    path = work / f"{name}.toml"
    path.write_text(text + "\n", encoding="utf-8")
    call = work / f"{name}.json"
    call.write_text(f'{{ "case": "{path.as_posix()}", "out": "{(work / name).as_posix()}" }}\n', encoding="utf-8")
    return str(call)


def ran(folder):
    def judge(status, out, err):
        ok = status == 0 and (folder / "fields.vtkhdf").is_file()
        return ok, "" if ok else frame.last_line(err)

    return judge


def drawn(file):
    def judge(status, out, err):
        ok = status == 0 and file.is_file() and file.stat().st_size > 10_000
        return ok, str(frame.shown(file)) if ok else frame.last_line(err)

    return judge


def main():
    if "-h" in sys.argv or "--help" in sys.argv:
        sys.exit(__doc__)
    profile = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "release"
    if "--only" in sys.argv:
        frame.only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    foehn = str(frame.TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    work = frame.WORK = frame.TARGET / "casting-stress-check"
    if work.exists() and not frame.only:
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    print(f"Casting stress check (step 41, stage R3). Logs and results: {frame.shown(work)}/.\n")
    step = frame.step
    if step("build foehn", ["cargo", "build", *cargo, "-p", "foehncraft-cli"], frame.built):
        step(
            "creep, hardening and the slice that travels",
            ["cargo", "test", *cargo, "-p", "foehncraft-structure", "--test", "structure", "--", "growing::"],
            frame.tests(15),
        )
        step(
            "temperatures of the billet",
            [foehn, "flow", f"{FLOW}dc_cast_billet.toml", "--out", str(work / "billet_flow")],
            ran(work / "billet_flow"),
            fresh=["billet_flow"],
        )
        step(
            "stress left in the billet",
            [foehn, "call", "structure.run", "--input",
             call(work, "billet", "billet_residual_stress", work / "billet_flow" / "fields.vtkhdf")],
            billet(work / "billet"),
            fresh=["billet"],
            needs=["billet_flow"],
        )
        for speed in PULL:
            u = speed / 60e3
            flow = f"ingot_flow_{speed}"
            sets = [f"constants.U={u:.8g}", f"energy.melting.strand_velocity=[0.0,-{u:.8g},0.0]", *INGOT]
            step(
                f"temperatures of the ingot at {speed} mm/min",
                [foehn, "flow", f"{FLOW}dc_cast_ingot.toml", "--out", str(work / flow),
                 *(x for s in sets for x in ("--set", s))],
                ran(work / flow),
                fresh=[flow],
            )
            step(
                f"faces of the ingot at {speed} mm/min",
                [foehn, "call", "structure.run", "--input",
                 call(work, f"ingot_{speed}", "ingot_pull_in", work / flow / "fields.vtkhdf",
                      [("velocity = [0.0, -0.001, 0.0]", f"velocity = [0.0, -{u:.8g}, 0.0]"),
                       ("time = 2400.0", f"time = {2.4 / u:.6g}")])],
                ingot(work / f"ingot_{speed}", speed),
                fresh=[f"ingot_{speed}"],
                needs=[flow],
            )
        picture = work / "casting_stress.png"
        step(
            "picture",
            [sys.executable, "-m", "tools.plot.casting_stress", str(picture), str(work)],
            drawn(picture),
            needs=["billet", *(f"ingot_{u}" for u in PULL)],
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
