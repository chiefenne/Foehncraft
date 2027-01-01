#!/usr/bin/env python3
"""Makes one edition of the quick start (docs/quickstart.md): its numbers,
view files, pictures and downloads all come from one run of the programs
named in edition.toml. Readers of the quick start do not need this script.

    python3 make.py run WORK       mesh and compute (about 5 minutes), compare with edition.toml
    python3 make.py views WORK     views.json -> ../views/*.murmel
    python3 make.py pictures WORK OUT [NAME ...]
                                   open each view file in the MurmelCraft window and take its picture
    python3 make.py pack WORK OUT  the two downloads (inputs; finished meshes and results)

WORK is the reader's folder ~/t-junction. KOFL, FOEHN, MURMEL and MURMELCRAFT
name the programs when they are not on the PATH. `pictures` needs Linux with
Xvfb, xdotool and ImageMagick, and a Vulkan driver (Mesa lavapipe does).
Python 3.11 or newer, no packages.
"""
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
import tomllib
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
INPUTS = HERE.parent
VIEWS = INPUTS / "views"
EDITION = tomllib.loads((HERE / "edition.toml").read_text())
SIZE = (1500, 930)          # the window of the pictures, in points; drawn at twice the pixels
JPEG = ["-sampling-factor", "4:4:4", "-quality", "90"]
VIEWPORT = [1150, 830]      # what its panels leave for the 3D view


def program(name):
    return os.environ.get(name.upper(), name)


def call(*command, cwd, env=None):
    done = subprocess.run(command, cwd=cwd, env=env, capture_output=True, text=True)
    if done.returncode:
        sys.exit(f"{' '.join(map(str, command))}\n{done.stdout[-2000:]}{done.stderr[-2000:]}")
    return done.stdout


def check_versions():
    """Stops when a program is not the one of this edition."""
    want = EDITION["programs"]
    found = {
        "koflcraft": call(program("kofl"), "info", cwd=HERE),
        "foehncraft": call(program("foehn"), "--version", cwd=HERE),
        "murmelcraft": call(program("murmel"), "info", cwd=HERE),
    }
    for name, text in found.items():
        if want[name] not in text:
            sys.exit(f"{name}: this edition is made with {want[name]}, found: {text.strip()[:200]}")


def copy_inputs(work):
    work.mkdir(parents=True, exist_ok=True)
    for name in EDITION["inputs"]:
        shutil.copy(INPUTS / name, work / name)
    shutil.copytree(VIEWS, work / "views", dirs_exist_ok=True)


def run(work):
    """The commands of the page, then its numbers."""
    check_versions()
    copy_inputs(work)
    wrong = 0
    for name in ("coarse", "fine"):
        mesh, result = work / f"mesh_{name}", work / f"run_{name}"
        if mesh.exists() or result.exists():
            sys.exit(f"{mesh} or {result} is already there: choose an empty folder")
        call(program("kofl"), "mesh", "t_junction.stl", mesh.name, "--patches", "patches_ready.json",
             "--settings", f"mesh_{name}.json", cwd=work)
        call(program("foehn"), "flow", "t_junction.toml", "--set", f'mesh.file="{mesh.name}/foehncraft.vtkhdf"',
             "--out", result.name, cwd=work)
        last = (result / "monitors.csv").read_text().split()[-1].split(",")
        cells = json.loads((mesh / "mesh-evidence.json").read_text())
        got = {"cells": find(cells, "cells"), "iterations": int(last[0]),
               "outlet_temperature": round(float(last[1]), 2), "pressure_drop": round(float(last[2]) - 101325)}
        for key, value in EDITION[name].items():
            same = got[key] == value
            wrong += not same
            print(f"{'PASS' if same else 'FAIL'}  {name:6}  {key:20} {got[key]}" + ("" if same else f", the page says {value}"))
    print("THE NUMBERS ARE THOSE OF THE PAGE" if not wrong else f"{wrong} NUMBERS DIFFER FROM THE PAGE")
    return wrong


def find(tree, key):
    """The first value of `key` in nested JSON."""
    if isinstance(tree, dict):
        if isinstance(tree.get(key), int):
            return tree[key]
        tree = list(tree.values())
    if isinstance(tree, list):
        for item in tree:
            found = find(item, key)
            if found is not None:
                return found
    return None


def views(work):
    check_versions()
    (work / "views").mkdir(exist_ok=True)
    VIEWS.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory() as config:
        for name, view in recipes():
            if "open" not in view:  # a picture only: a menu open in another view, or a picture without the window
                continue
            calls = [["mesh.open", {"path": view["open"]}], ["view.set_camera", {"viewport": VIEWPORT}],
                     *view["calls"], ["session.save", {"path": f"views/{name}.murmel"}]]
            script = Path(config) / "script.json"
            script.write_text(json.dumps([{"tool": tool, "input": given} for tool, given in calls]))
            call(program("murmel"), "run", "--script", str(script), cwd=work,
                 env={**os.environ, "MURMEL_CONFIG_DIR": config})
            saved = work / "views" / f"{name}.murmel"
            session = json.loads(saved.read_text())
            # the reader's result is a file of their own: no folder and no digest of ours
            session["mesh"] = {"path": session["mesh"]["path"], "absolute": ""}
            saved.write_text(json.dumps(session, indent=2, ensure_ascii=False) + "\n")
            shutil.copy(saved, VIEWS / saved.name)
            print(saved.name)


def recipes(only=()):
    table = json.loads((HERE / "views.json").read_text())
    return [(n, v) for n, v in table.items() if not n.startswith("_") and (not only or n in only)]


def pictures(work, out, only):
    """Starts the window with each view file, as the reader does, and takes a picture."""
    check_versions()
    out.mkdir(parents=True, exist_ok=True)
    wide, high = SIZE[0] * 2, SIZE[1] * 2
    with tempfile.TemporaryDirectory() as tmp:
        runtime = Path(tmp) / "run"
        runtime.mkdir(mode=0o700)
        env = {**os.environ, "DISPLAY": f":{90 + os.getpid() % 900}", "XDG_RUNTIME_DIR": str(runtime),
               "MURMEL_CONFIG_DIR": f"{tmp}/config", "WINIT_X11_SCALE_FACTOR": "2"}
        screen = subprocess.Popen(["Xvfb", env["DISPLAY"], "-screen", "0", f"{wide}x{high}x24", "-nolisten", "tcp"],
                                  stderr=subprocess.DEVNULL)
        try:
            time.sleep(2)
            for name, view in recipes(only):
                if "pages" in view:
                    without_window(name, view, work, out, tmp)
                    continue
                file = f"{view.get('from', name)}.murmel"
                shutil.copy(VIEWS / file, work / "views" / file)
                window = subprocess.Popen([program("murmelcraft"), f"views/{file}"], cwd=work, env=env,
                                          stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                try:
                    time.sleep(5)
                    number = call("xdotool", "search", "--name", "MurmelCraft", cwd=work, env=env).split()[0]
                    call("xdotool", "windowmove", number, "0", "0", "windowsize", number, str(wide), str(high),
                         "mousemove", str(wide - 2), str(high - 2), cwd=work, env=env)
                    call("xdotool", "windowfocus", number, cwd=work, env=env)
                    time.sleep(8)
                    for action in view.get("actions", ()):
                        act(action, work, env)
                    call("import", "-window", "root", f"{tmp}/shot.png", cwd=work, env=env)
                    call("convert", f"{tmp}/shot.png", *badges(view), "-resize", "75%", *JPEG, str(out / f"{name}.jpg"), cwd=work)
                    print(f"{name}.jpg")
                finally:
                    window.terminate()
                    window.wait()
        finally:
            screen.terminate()
            screen.wait()


def without_window(name, view, work, out, tmp):
    """The 3D view alone, one picture below the other for several results."""
    wide, high = view["size"]
    rows = []
    for number, (result, label) in enumerate(view["pages"]):
        row, script = f"{tmp}/row{number}.png", Path(tmp) / "script.json"
        calls = [["mesh.open", {"path": result}], ["view.set_camera", {"viewport": [wide / view["scale"], high / view["scale"]]}], *view["calls"],
                 ["export.image", {"path": row, "width": wide, "height": high, "legend": not label, "axes": False}]]
        script.write_text(json.dumps([{"tool": tool, "input": given} for tool, given in calls]))
        call(program("murmel"), "run", "--script", str(script), cwd=work, env={**os.environ, "MURMEL_CONFIG_DIR": f"{tmp}/config"})
        if label:
            call("convert", row, "-fill", "white", "-font", "DejaVu-Sans", "-pointsize", "26", "-gravity", "north",
                 "-annotate", "+100+20", label, row, cwd=work)
        rows += [row]
    gap = ["-bordercolor", "white", "-splice", "0x6+0+0"] if len(rows) > 1 else []
    call("convert", *rows, *gap, "-append", *JPEG, str(out / f"{name}.jpg"), cwd=work)
    print(f"{name}.jpg")


def act(action, work, env):
    """One action of a person in the window; places are in points."""
    match action:
        case ["wait", seconds]:
            time.sleep(seconds)
        case ["click", x, y]:
            call("xdotool", "mousemove", str(2 * x), str(2 * y), "sleep", "0.3", "click", "1", "sleep", "0.5", cwd=work, env=env)
        case ["key" | "type" as verb, text]:
            call("xdotool", verb, "--delay", "80", text, cwd=work, env=env)
            time.sleep(0.5)


def badges(view):
    """Numbers on the parts of the window, for ImageMagick."""
    draw = ["-font", "DejaVu-Sans-Bold", "-pointsize", "28", "-gravity", "center"]
    for number, x, y in view.get("badges", ()):
        draw += ["-fill", "#F2B33D", "-draw", f"circle {2 * x},{2 * y} {2 * x + 23},{2 * y}",
                 "-fill", "#16181C", "-draw", f"text {2 * x - SIZE[0]},{2 * y - SIZE[1]} '{number}'"]
    return draw


def pack(work, out):
    """t-junction-<edition>.zip (inputs and views) and the same with -finished (meshes and results)."""
    check_versions()
    out.mkdir(parents=True, exist_ok=True)
    edition = EDITION["edition"]
    start = [INPUTS / name for name in EDITION["inputs"]] + sorted(VIEWS.glob("*.murmel"))
    write_zip(out / f"t-junction-{edition}.zip", [(p, p.relative_to(INPUTS)) for p in start])
    done = [p for name in EDITION["finished"] for p in sorted((work / name).rglob("*")) if p.is_file()]
    write_zip(out / f"t-junction-{edition}-finished.zip", [(p, p.relative_to(work)) for p in done])


def write_zip(path, files):
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as archive:
        for source, name in files:
            # a fixed date: the same files give the same archive
            entry = zipfile.ZipInfo(f"t-junction/{name.as_posix()}", (2027, 1, 1, 0, 0, 0))
            entry.compress_type, entry.external_attr = zipfile.ZIP_DEFLATED, 0o644 << 16
            archive.writestr(entry, source.read_bytes())
    print(f"{path}  {path.stat().st_size / 1e6:.1f} MB")


def main():
    match sys.argv[1:]:
        case ["run", work]:
            sys.exit(run(Path(work).resolve()) > 0)
        case ["views", work]:
            views(Path(work).resolve())
        case ["pictures", work, out, *only]:
            pictures(Path(work).resolve(), Path(out).resolve(), only)
        case ["pack", work, out]:
            pack(Path(work).resolve(), Path(out).resolve())
        case _:
            sys.exit(__doc__)


if __name__ == "__main__":
    main()
