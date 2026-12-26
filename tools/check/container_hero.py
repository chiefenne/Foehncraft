"""One command that checks the tools of the hero video of the loaded
container (tools/render/container_hero) on this machine.

    python3 tools/check/container_hero.py
    python3 tools/check/container_hero.py --blender /path/to/Blender

It builds foehn, runs the first 0.6 ms of hydrogen_container_3d.toml and
then checks

    the reduced frames      every cell of the case once, the kernel of burnt
                            gas has the volume of its sphere
    the volume of the gas   the light of the gas on the regular grid is the
                            light on the cells, and it is mirrored
    the springs             the wire shapes of `structure.coilcurve`
    the plan of the video   its parts, times and cameras
    a picture               the container with the kernel, rendered by Blender

It prints one line per step: PASS or FAIL and the numbers. Logs and results
go to target/container-hero-check/. The last line says whether every step
passed; the exit status is 0 only then.

Needs Python 3 with numpy, h5py, matplotlib and pillow, cargo, and for the
picture Blender 4.5 LTS (`--blender PATH`, the variable BLENDER, or
`blender` on the path). `--only WORDS` runs the build and then only the
steps whose name contains one of the words; `--profile ci` builds with the
`ci` profile instead of `release`.
"""

import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "container-hero-check"
CASE = REPO / "examples" / "cases" / "flow" / "hydrogen_container_3d.toml"
COIL = REPO / "examples" / "cases" / "structure" / "relief_valve_coil.toml"

results = []
only = []


def shown(path):
    try:
        return Path(path).relative_to(REPO)
    except ValueError:
        return path


def step(name, commands, judge):
    """Run commands, let `judge(status, stdout, stderr)` say (passed, note), print one line."""
    if only and results and not any(word in name.lower() for word in only):
        return True
    if commands and isinstance(commands[0], str):
        commands = [commands]
    number = len(results) + 1
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    lines = "\n".join("$ " + " ".join(str(c) for c in command) for command in commands)
    if sys.stdout.isatty():
        print(f"  ...  {name}", end="\r", flush=True)
    start = time.time()
    status, out, err = 0, "", ""
    for command in commands:
        done = subprocess.run(command, cwd=REPO, capture_output=True, text=True, check=False)
        status, out, err = done.returncode, out + done.stdout, err + done.stderr
        if status != 0:
            break
    seconds = time.time() - start
    try:
        passed, note = judge(status, out, err)
    except (KeyError, IndexError, TypeError, ValueError, ArithmeticError, OSError, AttributeError, StopIteration) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    log.write_text(f"{lines}\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n--- judged\n{note}\n")
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {shown(log)}"
    print(f"{mark}  {name:<26} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def last_line(text):
    return (text.strip().splitlines() or ["no output"])[-1][:110]


def all_of(checks):
    missed = [name for name, ok in checks if not ok]
    return not missed, ("" if not missed else "; OUT OF BAND: " + ", ".join(missed))


def built(status, out, err):
    return status == 0, "foehn built" if status == 0 else "the build failed"


def frames(status, out, err):
    if status != 0:
        return False, last_line(err or out)
    with open(WORK / "frames" / "frames.json") as f:
        rows = json.load(f)["frames"]
    first = np.load(WORK / "frames" / rows[0]["file"])
    t = first["temperature"]
    cells = int((~np.isnan(t)).sum())
    burnt = float((t > 1500.0).sum()) * 0.04 ** 3 * 2.0
    sphere = 4.0 / 3.0 * math.pi * 0.12 ** 3
    ok, miss = all_of([
        ("four snapshots", len(rows) == 4),
        ("378 136 cells, each once", cells == 378136),
        ("the kernel within a quarter of its sphere", abs(burnt / sphere - 1.0) < 0.25),
        ("the plate on its seat", all(abs(e.get("lift", 0.0)) < 1e-12 for e in rows)),
    ])
    return ok, f"{len(rows)} frames, {cells} cells, kernel {burnt * 1e3:.2f} l of {sphere * 1e3:.2f} l{miss}"


def gas(status, out, err):
    from tools.render.container_hero import volume

    with open(WORK / "frames" / "frames.json") as f:
        rows = json.load(f)["frames"]
    frame = dict(np.load(WORK / "frames" / rows[-1]["file"]))
    g = volume.grids(frame, 0.0)
    cells = volume.cell_fields(frame)
    on_cells = 2.0 * float(np.nansum(cells["glow"])) * 0.04 ** 3      # both halves; the kernel lies in cells of 4 cm
    on_grid = float(g["glow"].sum()) * volume.H ** 3
    mirror = float(np.abs(g["glow"] - g["glow"][:, ::-1, :]).max())
    hottest = np.unravel_index(int(g["temperature"].argmax()), g["temperature"].shape)
    place = [(hottest[0] + 0.5) * volume.H, -1.2 + (hottest[1] + 0.5) * volume.H, (hottest[2] + 0.5) * volume.H]
    ok, miss = all_of([
        ("the light of the grid within 5 % of the cells", abs(on_grid / on_cells - 1.0) < 0.05),
        ("mirrored", mirror < 1e-6),
        ("the kernel at (0.3, 0, 0.8) m", abs(place[0] - 0.3) < 0.13 and abs(place[1]) < 0.13 and abs(place[2] - 0.8) < 0.13),
        ("cold gas has no light", float(g["glow"][150:, :, :].max()) == 0.0),
    ])
    return ok, f"light {on_grid:.5f} on the grid, {on_cells:.5f} on the cells, hottest at ({place[0]:.2f}, {place[1]:.2f}, {place[2]:.2f}) m{miss}"


def springs(status, out, err):
    if status != 0:
        return False, last_line(err or out)
    with open(WORK / "coil" / "spring_shapes.json") as f:
        shapes = json.load(f)
    d, p = np.asarray(shapes["deflections"]), np.asarray(shapes["shapes"])
    ok, miss = all_of([
        ("shapes up to the stop of the plate", d[-1] >= 0.30),
        ("a wire of 16 mm", abs(shapes["half_height"] - 0.008) < 1e-9),
        ("217 points a shape", p.shape[1:] == (217, 3)),
    ])
    return ok, f"{len(d)} shapes up to {d[-1] * 1e3:.0f} mm{miss}"


def planned(status, out, err):
    from tools.render.container_hero import movie

    jobs = movie.plan(30, (1920, 1080), 96)
    times = [j["time"] for j in jobs]
    parts = [p[0] for p in movie.PARTS]
    ok, miss = all_of([
        ("15 to 25 s", 15.0 <= len(jobs) / 30.0 <= 25.0),
        ("times within the run", min(times) >= 0.0 and max(times) <= 0.033 + 1e-12),
        ("the wall fades in the first part only", all(j["wall"] == 0.0 for j in jobs if j["part"] != parts[0])),
        ("the camera stays off the top view", all(abs(j["camera"][0][1] - j["camera"][1][1]) > 2.0 for j in jobs)),
    ])
    return ok, f"{len(jobs)} pictures, {len(jobs) / 30.0:.1f} s, parts {', '.join(parts)}{miss}"


def pictured(status, out, err):
    if status != 0:
        return False, last_line(err or out)
    from PIL import Image

    im = np.asarray(Image.open(WORK / "picture" / "stills" / "still_1_container.png").convert("RGB"), dtype=float)
    ok, miss = all_of([
        ("960 x 540", im.shape[:2] == (540, 960)),
        ("not black", im.mean() > 4.0),
        ("not flat", im.std() > 8.0),
    ])
    return ok, f"still_1_container.png {im.shape[1]} x {im.shape[0]}, mean {im.mean():.0f}, spread {im.std():.0f}{miss}"


def main():
    profile = "release"
    if "--profile" in sys.argv:
        profile = sys.argv[sys.argv.index("--profile") + 1]
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    foehn = str(TARGET / profile / "foehn")
    cargo = ["--locked"] + (["--release"] if profile == "release" else ["--profile", profile])
    if WORK.exists() and not only:
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True, exist_ok=True)
    py = sys.executable

    print(f"The hero video of the loaded container. Logs and results: {shown(WORK)}/.\n")
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        run = [foehn, "--quiet", "flow", str(CASE), "--out", str(WORK / "run"), "--set", "time.end_time=0.0006"]
        convert = [py, "-m", "tools.render.container_hero.fields", str(WORK / "run"), str(WORK / "frames")]
        step("the reduced frames", [run, convert], frames)
        step("the volume of the gas", [], gas)
        (WORK / "coil.json").write_text(json.dumps({"case": str(COIL), "out": str(WORK / "coil")}))
        step("the springs", [foehn, "call", "structure.coilcurve", "--input", str(WORK / "coil.json")], springs)
        step("the plan of the video", [], planned)
        blender = [py, "-m", "tools.render.container_hero.movie", "stills", str(WORK / "frames"), str(WORK / "coil"),
                   str(WORK / "picture"), "--size", "960x540", "--samples", "24", "--first"]
        if "--blender" in sys.argv:
            blender += ["--blender", sys.argv[sys.argv.index("--blender") + 1]]
        step("a picture", blender, pictured)
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))


if __name__ == "__main__":
    main()
