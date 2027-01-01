"""What a wall feels, the empty spaces and the angular momentum of a liquid of particles (step 40, stage S13, D612).

    python3 tools/check/sph_loads.py                    # on the CPU threads
    python3 tools/check/sph_loads.py --backend cuda     # on an NVIDIA GPU, and the shares against the CPU
    python3 tools/check/sph_loads.py --only water,cylinders
    python3 tools/check/sph_loads.py --size 2           # the cost with 2 mm at the teeth of the gear (default 1)
    python3 tools/check/sph_loads.py --binary target/release/foehn       # with a foehn that is built already

A run writes the load of every wall in shares (`sph_loads.csv`: push,
suction, friction and the pull of the surface tension, for every part and
face of the wall, with the wetted share of its area), the empty spaces
(`sph_gaps.csv`) and the angular momentum budget of the liquid
(`sph_budget.csv`). The lines of the check:

- The shares add up to the load of `sph.csv`, every wall, row and component,
  to 1e-9 of the largest share of the wall, plus half a unit of the last
  digit that `sph.csv` prints. The largest share is the largest force share
  or the largest torque share over the size of the liquid, whichever is
  larger (times that size for a torque): a cylinder that the liquid loads
  evenly all around has no net force of its own to measure against. Runs
  with 64-bit pair sums: still water, rotating cylinders, the water column, a
  drum with bars and named parts, water under air as particles, a drum with
  particles of several sizes, and in 3D a disc in a housing, a column on a
  block and the gear in its oil bath.
- Still water (examples/cases/sph/still_water_parts.toml): the push on the
  floor within 1 % of the weight of the water, no suction on it, friction
  below a millionth of the push, the floor wet all over and the sides up to
  the depth of the water over their height within one spacing.
- Rotating cylinders (rotating_cylinders.toml, run to 4 s, where the flow is
  steady): the friction torque on each cylinder within 2 % of the exact one,
  4 pi mu w R1^2 R2^2 / (R2^2 - R1^2), the torques of push and suction below
  1 % of it.
- The angular momentum budget: what is left of the rate of the angular
  momentum after the torques of the walls and of the weight stays below 1 %
  of the largest of the three in every row, for the rotating cylinders from
  rest and for the water column. Both run with the forms that keep the
  angular momentum of the liquid (viscous force along the pairs, no
  shifting, no tension), for which the exact rest is zero. With the default
  forms the liquid itself loses or gains angular momentum; the check prints
  that as a stated finding (docs/requirements/step40-sph.md, findings of
  S13).
- The empty spaces: the air around the water column before it is let go is
  one open region, no closed one, its volume within one layer of cells; a
  wall of water between two air spaces of a closed tank
  (sealed_air_space.toml) leaves the larger one open and the smaller one
  closed, both volumes within one layer of cells, and one open space of
  both volumes once the water has fallen apart. A tank full of water and
  air as particles (two_layers.toml) has no empty space: every fluid counts
  as liquid. A round hole in the liquid, a liquid in disorder on fine cells
  and the wetted share are unit tests.
- The outputs change nothing: the restart file and `sph.csv` of the gear in
  its oil bath are the same bytes with the outputs on and off, and with the
  rules of `[sph.rules]` all listed as on and not listed.
- The cost: the steps and outputs of the gear with `--size` mm at the teeth
  take at most 5 % longer with the outputs than without (the faster of two
  runs each).

Every step prints PASS or FAIL, its numbers and its seconds; the last line
is "ALL N STEPS PASSED". The runs of the gear inside a step print a line
"ok" each. Logs, runs and pictures: target/sph-loads/. It
writes only below target/. The pictures need `pip install matplotlib h5py
numpy`.
"""

import argparse
import csv
import hashlib
import json
import math
import os
import re
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from tools.check.sph_gear import case_text  # noqa: E402

TARGET = Path(os.environ.get("CARGO_TARGET_DIR", ROOT / "target"))
WORK = TARGET / "sph-loads"
CASES = ROOT / "examples/cases/sph"
KINDS = ("push", "suction", "friction", "surface")
AXES = ("fx", "fy", "fz", "tx", "ty", "tz")
# The shares add up to the load: of the largest share of the wall.
ADD_UP = 1e-9
# Still water: the push on the floor, of the weight; the friction, of the push.
WEIGHT, RUB = 0.01, 1e-6
# Rotating cylinders: the friction torque, and the torques of push and
# suction, of the exact torque.
TORQUE, NORMAL = 0.02, 0.01
# The rest of the angular momentum budget, of its largest term.
REST = 0.01
# The cost of the outputs, of the seconds of the run without them.
COST = 0.05
# The forms that keep the angular momentum of the liquid: friction along the
# line of two particles, no shifting, and no pressure below zero (under
# tension the pressure of a pair is taken as a difference).
KEEPS = (("[sph]\n", '[sph]\nviscous = "pairs"\nshifting = false\n'),)
NO_TENSION = (("[fluid]\n", "[fluid]\ntension = 0.0\n"),)
PARTS = """
[[wall.part]]
name = "{0}"
shape = "box"
lower = {1}
upper = {2}
"""
# The drum with bars, with the floor of the drum and the halves of a bar as
# named parts.
DRUM = (
    ("radius = 0.1\n", "radius = 0.1\n" + PARTS.format("floor", "[-0.2, -0.2, 0.0]", "[0.2, -0.05, 0.0]")),
    (
        "radius = 0.013\nomega = [0.0, 0.0, 12.0]\n",
        "radius = 0.013\nomega = [0.0, 0.0, 12.0]\n"
        + PARTS.format("inner", "[-0.2, 0.0, 0.0]", "[0.2, 0.06, 0.0]")
        + PARTS.format("outer", "[-0.2, 0.06, 0.0]", "[0.2, 0.2, 0.0]"),
    ),
)
RPM = 1000

results = []
only = []
# Not empty while the runs of one step go: their lines are no steps.
part = []


def chosen(name):
    return not only or any(word in name.lower() for word in only)


def report(ok, name, text, seconds=0.0, log=None):
    results.append((name, ok))
    word = ("PASS" if ok else "FAIL") if not part else ("  ok" if ok else "FAIL")
    print(f"{word}  {name:<34} {text}  [{seconds:.0f} s]" + ("" if ok or log is None else f"   -> {log}"), flush=True)
    return ok


def step(name, command, judge):
    """Runs a command; `judge` turns its output into (passed, text)."""
    if not chosen(name):
        return None
    sys.stdout.write(f"  ...  {name}\r")
    sys.stdout.flush()
    t0 = time.time()
    r = subprocess.run([str(c) for c in command], cwd=ROOT, capture_output=True, text=True, check=False)
    log = WORK / f"{len(results) + 1:02}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text(f"$ {command}\n[exit {r.returncode}]\n{r.stdout}\n--- stderr\n{r.stderr}\n", encoding="utf-8")
    try:
        ok, text = judge(r) if r.returncode == 0 else (False, (r.stderr or r.stdout).strip()[-300:])
    except (OSError, KeyError, ValueError, IndexError, ImportError, ZeroDivisionError) as e:
        ok, text = False, f"{type(e).__name__}: {e}"
    return report(ok, name, text, time.time() - t0, log)


def rows_of(path):
    with Path(path).open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def mean(rows, key):
    return sum(float(r[key]) for r in rows) / len(rows)


def adds_up(out):
    """The shares of `sph_loads.csv` against the loads of `sph.csv`: whether
    every wall, row and component is within the line, the largest difference
    over the size of the largest share, and the numbers compared."""
    parts = {}
    for r in rows_of(out / "sph_loads.csv"):
        parts.setdefault((r["step"], r["wall"]), []).append(r)
    rows = rows_of(out / "sph.csv")
    walls = [k[:-3] for k in rows[0] if k.endswith("_fx")]
    ok, worst, count = True, 0.0, 0
    for m in rows:
        # the size of the liquid: the scale of the levers
        length = math.sqrt(sum(max(abs(float(m[f"{d}_min"])), abs(float(m[f"{d}_max"]))) ** 2 for d in "xyz"))
        for w in walls:
            mine = parts.get((m["step"], w), [])
            shares = {a: [float(r[f"{k}_{a}"]) for r in mine for k in KINDS] for a in AXES}
            force = max((abs(v) for a in AXES[:3] for v in shares[a]), default=0.0)
            torque = max((abs(v) for a in AXES[3:] for v in shares[a]), default=0.0)
            # (a body that the liquid loads evenly all around feels no net
            # force: the size of what it feels is then in its torque)
            sizes = {"f": max(force, torque / length) if length > 0 else force, "t": max(torque, length * force)}
            for a in AXES:
                load = float(m[f"{w}_{a}"])
                size = sizes[a[0]]
                off = abs(sum(shares[a]) - load)
                # (`sph.csv` prints ten digits: half a unit of the last one)
                ok &= off <= ADD_UP * size + 0.5e-9 * abs(load)
                if size > 0:
                    worst = max(worst, off / size)
                count += 1
    return ok, worst, count


def added(out):
    ok, worst, count = adds_up(out)
    return ok, f"the shares add up to the loads of sph.csv: largest difference {worst:.1e} of the largest share in {count:,} numbers (line {ADD_UP:.0e})"


def layers(out):
    """Water under air as particles in a closed tank: (passed, text)."""
    gaps = rows_of(out / "sph_gaps.csv")
    empty = max(int(r["open_regions"]) + int(r["closed_regions"]) for r in gaps)
    taken, full = float(gaps[0]["occupied_volume"]), 0.5 * 0.5
    ok, text = added(out)
    return ok and empty == 0 and abs(taken - full) <= 1e-9 * full, (
        f"a tank full of two fluids has no empty space in {len(gaps)} rows (every fluid counts as liquid), the fluids take up {taken:.4f} m2 (the tank, {full:.4f}); {text}"
    )


def kinds_of(rows, axis):
    """The means of the four shares of some rows of `sph_loads.csv`, summed over the parts and faces of a row of the monitor."""
    steps = {}
    for r in rows:
        to = steps.setdefault(r["step"], dict.fromkeys(KINDS, 0.0))
        for k in KINDS:
            to[k] += float(r[f"{k}_{axis}"])
    return {k: sum(s[k] for s in steps.values()) / len(steps) for k in KINDS}


def rest_of(out, after=0.0):
    """The rest of the angular momentum budget: the largest share of the
    largest term of its row, its time, and the rows."""
    worst, when, count = 0.0, 0.0, 0
    for r in rows_of(out / "sph_budget.csv"):
        if not r["rest"] or float(r["time"]) < after:
            continue
        largest = max(abs(float(r[k])) for k in ("rate", "walls", "weight"))
        share = abs(float(r["rest"])) / largest if largest > 0 else 0.0
        count += 1
        if share > worst:
            worst, when = share, float(r["time"])
    return worst, when, count


def still(out):
    """Still water with named parts: (passed, text)."""
    rows = rows_of(out / "sph_loads.csv")
    end = float(rows[-1]["time"])
    late = {part: [r for r in rows if r["part"] == part and float(r["time"]) > 0.5 * end] for part in ("floor", "left", "right")}
    floor = [r for r in rows if r["part"] == "floor"]
    weight = 1000.0 * 9.81 * 0.5 * 1.0
    push = -mean(late["floor"], "push_fy")
    suction = max(abs(float(r[f"suction_{a}"])) for r in floor for a in AXES)
    friction = max(abs(float(r[f"friction_{a}"])) for r in floor for a in AXES[:3])
    wet = min(float(r["wetted"]) for r in late["floor"])
    sides = [mean(late[s], "wetted") for s in ("left", "right")]
    spacing, height, depth = 0.02, 1.0, 0.5
    side = -mean(late["left"], "push_fx")
    pull = math.hypot(mean(late["left"], "suction_fx"), mean(late["left"], "suction_fy"))
    exact = 0.5 * 1000.0 * 9.81 * depth**2
    ok = abs(push / weight - 1) < WEIGHT and suction == 0.0 and friction < RUB * push and wet == 1.0
    ok &= all(abs(s - depth / height) <= spacing / height for s in sides)
    sums, text = added(out)
    return ok and sums, (
        f"push on the floor {push:.1f} N/m, weight {weight:.1f} ({100 * (push / weight - 1):+.3f} %, band {100 * WEIGHT:.0f} %), suction on it {suction:.1g} N/m (none), "
        f"friction {friction / push:.1g} of the push (below {RUB:.0e}), wetted share of the floor {wet:.3f} (1), of the sides {sides[0]:.3f} and {sides[1]:.3f} "
        f"(depth over height {depth / height:.3f}, within {spacing / height:.3f}); stated: push on a side {side:.1f} N/m (exact {exact:.1f}, {100 * (side / exact - 1):+.1f} % "
        f"with 25 particles over the depth), pull of the wall at the waterline {pull:.2f} N/m; {text}"
    )


def cylinders(out):
    """Rotating cylinders in the steady state: (passed, text)."""
    rows = rows_of(out / "sph_loads.csv")
    end = float(rows[-1]["time"])
    exact = 4 * math.pi * 1.0 * 10.0 * 0.05**2 * 0.1**2 / (0.1**2 - 0.05**2)
    found = {w: kinds_of([r for r in rows if r["wall"] == w and float(r["time"]) > 0.875 * end], "tz") for w in ("inner", "outer")}
    rub = {w: abs(found[w]["friction"]) / exact - 1 for w in found}
    normal = max(abs(found[w]["push"]) + abs(found[w]["suction"]) for w in found) / exact
    budget = [r for r in rows_of(out / "sph_budget.csv") if r["rest"] and float(r["time"]) > 0.875 * end]
    lost = mean(budget, "rest") / exact
    ok = all(abs(v) < TORQUE for v in rub.values()) and normal < NORMAL
    sums, text = added(out)
    return ok and sums, (
        f"friction torque over the last eighth of {end:.0f} s: inner {abs(found['inner']['friction']):.5f} N m/m ({100 * rub['inner']:+.2f} %), "
        f"outer {abs(found['outer']['friction']):.5f} ({100 * rub['outer']:+.2f} %), exact {exact:.5f} (band {100 * TORQUE:.0f} %), "
        f"torques of push and suction {100 * normal:.3f} % of it (below {100 * NORMAL:.0f} %); stated: the liquid itself changes its angular momentum by "
        f"{100 * lost:+.2f} % of the torque (rest of the budget, default forms); {text}"
    )


def budget(out):
    """The budget with the forms that keep the angular momentum: (passed, text)."""
    worst, when, count = rest_of(out)
    return worst < REST and count > 0, f"rest of the budget at most {100 * worst:.2g} % of the largest term of its row (at {when:.3f} s, {count} rows, band {100 * REST:.0f} %)"


def column(out):
    """The water column: the empty spaces at the start and the sums: (passed, text)."""
    gaps = rows_of(out / "sph_gaps.csv")
    first = gaps[0]
    cell = float(first["cell"])
    (width, height), (wide, high) = (0.05715, 0.1143), (0.6, 0.3)
    exact = wide * high - width * height
    # one layer of cells along the edge of the region
    layer = 2 * (wide + high) * cell
    open_, taken = float(first["open_volume"]), float(first["occupied_volume"])
    ok = (first["open_regions"], first["closed_regions"]) == ("1", "0") and abs(open_ - exact) <= layer
    ok &= abs(taken - width * height) <= 2 * (width + height) * cell
    most = max(gaps, key=lambda r: int(r["closed_regions"]))
    worst, when, _ = rest_of(out)
    sums, text = added(out)
    return ok and sums, (
        f"before the column is let go: {first['open_regions']} open region of {open_:.6f} m2 (exact {exact:.6f}, within a layer of cells {layer:.6f}), "
        f"{first['closed_regions']} closed, the water takes up {taken:.6f} m2 (exact {width * height:.6f}); stated: up to {most['closed_regions']} closed regions in the splash "
        f"(at {float(most['time']):.2f} s, {float(most['closed_volume']):.1e} m2), rest of the budget with the default forms up to {100 * worst:.0f} % of the largest term "
        f"of its row (at {when:.3f} s: the pressure under tension does not keep the angular momentum); {text}"
    )


def sealed(out):
    """A wall of water between two air spaces: (passed, text)."""
    gaps = rows_of(out / "sph_gaps.csv")
    first, last = gaps[0], gaps[-1]
    cell = float(first["cell"])
    (larger, smaller), high = (0.35, 0.15), 0.3
    open_, closed = float(first["open_volume"]), float(first["closed_volume"])
    ok = (first["open_regions"], first["closed_regions"]) == ("1", "1")
    ok &= abs(open_ - larger * high) <= 2 * (larger + high) * cell and abs(closed - smaller * high) <= 2 * (smaller + high) * cell
    joined = float(last["open_volume"])
    ok &= abs(joined / ((larger + smaller) * high) - 1) < 0.01
    broke = next(float(r["time"]) for r in gaps if float(r["largest_closed"]) < 0.5 * smaller * high)
    return ok, (
        f"at the start {first['open_regions']} open region of {open_:.4f} m2 (exact {larger * high:.4f}) and {first['closed_regions']} closed of {closed:.4f} m2 "
        f"(exact {smaller * high:.4f}), both within a layer of cells; the seal breaks at {broke:.2f} s, at the end the open space is {joined:.4f} m2 "
        f"(the two spaces as one, {(larger + smaller) * high:.4f}, within 1 %); stated: {last['closed_regions']} small closed regions in the splash at the end, "
        f"{float(last['closed_volume']):.1e} m2"
    )


def drum(out):
    """The drum with bars and named parts: (passed, text)."""
    rows = [r for r in rows_of(out / "sph_loads.csv") if r["wall"] == "bar1"]
    names = sorted({(r["part"], r["face"]) for r in rows})
    late = [r for r in rows if float(r["time"]) > 0.5 * float(rows[-1]["time"])]
    faces = {face: kinds_of([r for r in late if r["face"] == face], "tz") for face in ("leading", "trailing")}
    whole = kinds_of(late, "tz")
    sums, text = added(out)
    ok = sums and {p for p, _ in names} >= {"inner", "outer"} and {f for _, f in names} >= {"leading", "trailing", "sliding"}
    return ok, (
        f"the first bar in {len(names)} parts and faces; stated: its torque over the second half of the run is {whole['push']:+.3f} N m/m of push "
        f"({faces['leading']['push']:+.3f} on the faces that lead, {faces['trailing']['push']:+.3f} on those that trail), {whole['friction']:+.3f} of friction and "
        f"{whole['suction']:+.5f} of suction; {text}"
    )


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


class Runs:
    """The runs of the check with one foehn and backend."""

    def __init__(self, foehn, backend):
        self.foehn, self.backend = foehn, backend

    def case(self, label, text):
        """Writes a case and the input of `sph.run`; the input and the output folder."""
        out = WORK / label
        case = WORK / f"{label}.toml"
        case.write_text(text, encoding="utf-8")
        given = WORK / f"{label}.json"
        given.write_text(json.dumps({"case": str(case), "out": str(out)}), encoding="utf-8")
        return given, out

    def text(self, file, changes=(), end=None, wide=True):
        """A case of the catalogue with changes, the pair sums in 64 bits (`wide`) and the backend."""
        text = (CASES / file).read_text(encoding="utf-8").replace("\r\n", "\n")
        for old, new in (*changes, *((("[sph]\n", '[sph]\nprecision = "f64"\n'),) if wide else ())):
            if old not in text:
                raise ValueError(f"{file}: no `{old.strip()}`")
            text = text.replace(old, new, 1)
        if end is not None:
            text, n = re.subn(r"(?m)^end = \S+", f"end = {end!r}", text)
            if n != 1:
                raise ValueError(f"{file}: {n} lines `end`")
        return text + f'\n[run]\nbackend = "{self.backend}"\n'

    def gear(self, size, end, changes=(), wide=False):
        """The gear in its oil bath with `size` mm at the teeth and its own outputs."""
        text = case_text(size * 1e-3, RPM, end, self.backend)
        for old, new in (("particles_every = " + repr(end / 10), "particles_every = 0.006"), *changes, *((("[sph]\n", '[sph]\nprecision = "f64"\n'),) if wide else ())):
            if old not in text:
                raise ValueError(f"the gear case: no `{old.strip()}`")
            text = text.replace(old, new, 1)
        return text

    def run(self, name, text, judge):
        """A run; its output folder where it went through, else None."""
        label = re.sub("[^a-z0-9]+", "-", name.lower()).strip("-")
        given, out = self.case(label, text)
        summary = {}

        def whole(_):
            s = json.loads((out / "result.json").read_text(encoding="utf-8"))["summary"]
            summary.update(s)
            ok, text = judge(out)
            lost = "" if s["lost"] == 0 else f"; {s['lost']} particles lost"
            return ok and s["lost"] == 0, f"{text}{lost}; {s['particles']:,} particles, {s['steps']:,} steps, {s['device']}"

        done = step(name, [self.foehn, "call", "sph.run", "--input", given, "--json"], whole)
        return (out, summary) if done is not None and (out / "sph.csv").exists() else (None, summary)


def seconds_of(summary):
    """The seconds of the steps and outputs of a run: all but its start."""
    return sum(v for k, v in summary["seconds"].items() if k != "start")


def same_bytes(runs, size, end):
    """The gear with the outputs on and off, and with the rules listed."""
    name = "same bytes, outputs on and off"
    if not chosen(name):
        return
    t0 = time.time()
    plain = lambda _: (True, "ran")  # noqa: E731
    quiet, keep = list(results), list(only)
    outs = {}
    for label, changes in (
        ("on", ()),
        ("off", (("[output]\n", "[output]\nloads = false\n"),)),
        ("listed", (("[fluid]\n", "[sph.rules]\npassing = true\nholds = true\nthin = true\nfoam = true\n\n[fluid]\n"),)),
    ):
        only.clear()
        part.append(label)
        outs[label], _ = runs.run(f"gear for the same bytes, {label}", runs.gear(size, end, changes), plain)
        part.clear()
        only.extend(keep)
    failed = [n for n, ok in results[len(quiet):] if not ok]
    del results[len(quiet):]
    if failed or None in outs.values():
        report(False, name, "a run of the gear failed: " + ", ".join(failed), time.time() - t0)
        return
    off = [f for f in ("restart.sph", "sph.csv") if digest(outs["on"] / f) != digest(outs["off"] / f)]
    tables = ("restart.sph", "sph.csv", "sph_loads.csv", "sph_gaps.csv", "sph_budget.csv")
    listed = [f for f in tables if digest(outs["on"] / f) != digest(outs["listed"] / f)]
    gone = [f for f in tables[2:] if (outs["off"] / f).exists()]
    ok = not off and not listed and not gone
    text = (
        f"gear with {size:g} mm at the teeth, {end * 1e3:.1f} ms: restart.sph ({digest(outs['on'] / 'restart.sph')[:12]}) and sph.csv are the same bytes with the outputs on and off"
        + ("" if not off else f" (NOT: {', '.join(off)})")
        + "; the three tables are not written when off"
        + ("" if not gone else f" (NOT: {', '.join(gone)})")
        + "; with the four rules of [sph.rules] listed as on, all five files are the same bytes"
        + ("" if not listed else f" (NOT: {', '.join(listed)})")
    )
    report(ok, name, text, time.time() - t0)


def cost(runs, size, end):
    """The seconds of the gear with and without the outputs."""
    name = "cost of the outputs"
    if not chosen(name):
        return
    t0 = time.time()
    plain = lambda _: (True, "ran")  # noqa: E731
    quiet, keep = list(results), list(only)
    seconds = {"on": [], "off": []}
    found = {}
    for turn in (1, 2):
        for label, changes in (("on", ()), ("off", (("[output]\n", "[output]\nloads = false\n"),))):
            only.clear()
            part.append(label)
            out, summary = runs.run(f"gear for the cost, {label} {turn}", runs.gear(size, end, changes), plain)
            part.clear()
            only.extend(keep)
            if out is None:
                del results[len(quiet):]
                report(False, name, f"the run of the gear with the outputs {label} failed", time.time() - t0)
                return
            seconds[label].append(seconds_of(summary))
            found[label] = summary
    del results[len(quiet):]
    on, off = min(seconds["on"]), min(seconds["off"])
    s = found["on"]
    # (where the time goes, of the last run of each: the steps, the rows and
    # files, and the sampled forces of the timed steps)
    split = " against ".join(
        f"{f['seconds']['pairs']:.2f} + {f['seconds']['outputs']:.2f} + {f['passes']['forces']:.2f}" for f in (s, found["off"])
    )
    text = (
        f"gear with {size:g} mm at the teeth, {s['particles']:,} particles of oil and {s['wall_particles']:,} of the walls, {s['steps']:,} steps, {s['device']}: "
        f"{on:.2f} s with the outputs, {off:.2f} s without, the faster of two runs each "
        f"({', '.join(f'{v:.2f}' for v in seconds['on'])} and {', '.join(f'{v:.2f}' for v in seconds['off'])} s): {100 * (on / off - 1):+.1f} % (at most {100 * COST:.0f} %); "
        f"steps + rows and files + forces of the steps that sample, in s, with against without: {split}"
    )
    report(on / off - 1 <= COST, name, text, time.time() - t0)


def same_shares(out, first):
    """The shares of a device against those of the CPU threads over the first rows: (passed, text)."""
    a, b = rows_of(out / "sph_loads.csv"), rows_of(first / "sph_loads.csv")
    steps = sorted({int(r["step"]) for r in a})[:3]
    a = [r for r in a if int(r["step"]) in steps]
    b = [r for r in b if int(r["step"]) in steps]
    if [(r["step"], r["wall"], r["part"], r["face"]) for r in a] != [(r["step"], r["wall"], r["part"], r["face"]) for r in b]:
        return False, "the rows of the two runs differ"
    largest = max(abs(float(r[f"{k}_{x}"])) for r in b for k in KINDS for x in AXES)
    worst = max(abs(float(p[f"{k}_{x}"]) - float(q[f"{k}_{x}"])) for p, q in zip(a, b, strict=True) for k in KINDS for x in AXES)
    wet = max(abs(float(p["wetted"]) - float(q["wetted"])) for p, q in zip(a, b, strict=True))
    return worst < 1e-6 * largest and wet < 1e-6, f"{len(a)} rows of the first three rows of the monitor: largest difference of a share {worst / largest:.1e} of the largest share (below 1e-6), of a wetted share {wet:.1e}"


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--backend", default="cpu", choices=["cpu", "cuda", "hip", "cpu-kernels"])
    p.add_argument("--only", default="", help="run only the steps whose name holds one of these words (commas)")
    p.add_argument("--size", type=float, default=1.0, metavar="MM", help="size of the particles at the teeth of the gear for the cost")
    p.add_argument("--binary", type=Path, metavar="PATH", help="this foehn instead of a build")
    a = p.parse_args()
    only.extend(w.strip().lower() for w in a.only.split(",") if w.strip())
    (WORK / "pictures").mkdir(parents=True, exist_ok=True)
    print(f"Loads on the walls in shares, empty spaces and angular momentum of particles ({a.backend})")
    exe = "foehn.exe" if os.name == "nt" else "foehn"
    keep = list(only)
    only.clear()
    built = True
    if a.binary:
        cpu = foehn = a.binary.resolve()
    else:
        built = step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], lambda _: (True, "foehn built"))
        cpu = foehn = TARGET / "ci" / exe
    if a.backend != "cpu" and not a.binary:
        features = []
        if a.backend != "cpu-kernels":
            features = ["--features", a.backend]
            build = [sys.executable, "gpu/ptx-kernels/build.py"] + (["--amd"] if a.backend == "hip" else [])
            built &= step("build the kernels", build, lambda r: (True, r.stdout.strip().splitlines()[-1]))
        built &= step(f"build foehn, {a.backend}", ["cargo", "build", "--locked", "--release", "-p", "foehncraft-cli", *features], lambda _: (True, "foehn built"))
        foehn = TARGET / "release" / exe
    only.extend(keep)
    if not built:
        print(f"1 OF {len(results)} STEPS FAILED: the build")
        return 1

    def tests(r):
        passed = sum(int(n) for n in re.findall(r"test result: ok\. (\d+) passed", r.stdout))
        failed = sum(int(n) for n in re.findall(r"(\d+) failed", r.stdout))
        return passed >= 8 and failed == 0, (
            f"{passed} passed, {failed} failed: the shares add up in memory on the threads and in the device kernels and change no bit, "
            "a round hole is a closed region, liquid seals the smaller air space, no empty space between particles in disorder, still water wets its walls"
        )

    names = ["detail::", "the_loads_come_with_the_accelerations", "the_shares_change_no_bit"]
    step("unit tests", ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-sph", "--lib", "--", *names], tests)

    runs = Runs(foehn, a.backend)
    outs = {}
    outs["still"], _ = runs.run("still water, parts", runs.text("still_water_parts.toml"), still)
    outs["cylinders"], _ = runs.run("rotating cylinders, steady", runs.text("rotating_cylinders.toml", end=4.0), cylinders)
    outs["kept"], _ = runs.run("cylinders from rest, budget", runs.text("rotating_cylinders.toml", (*KEEPS, *NO_TENSION), end=0.5), budget)
    outs["column"], _ = runs.run("water column, spaces", runs.text("water_column.toml"), column)
    runs.run("water column, budget", runs.text("water_column.toml", (*KEEPS, *NO_TENSION), end=0.1), budget)
    outs["sealed"], _ = runs.run("sealed air space", runs.text("sealed_air_space.toml"), sealed)
    outs["drum"], _ = runs.run("drum with bars, parts", runs.text("drum_with_bars.toml", DRUM, end=0.4), drum)
    runs.run("two layers, two fluids", runs.text("two_layers.toml", end=0.2), layers)
    runs.run("drum with fine bars, sizes", runs.text("drum_with_fine_bars.toml", end=0.1), added)
    runs.run("disc in a housing, 3D", runs.text("disc_in_housing.toml", end=0.02), added)
    runs.run("column on a block, 3D", runs.text("column_on_block.toml", end=0.5), added)
    runs.run("gear in oil, 3D", runs.gear(2.0, 0.0024, wide=True), added)
    if a.backend != "cpu" and outs.get("drum"):
        name = f"same shares, {a.backend} and cpu"
        if chosen(name):
            first = Runs(cpu, "cpu")
            label = "drum-with-bars-parts-cpu"
            given, out = first.case(label, first.text("drum_with_bars.toml", DRUM, end=0.4))
            step(name, [cpu, "call", "sph.run", "--input", given, "--json"], lambda _: same_shares(outs["drum"], out))
    same_bytes(runs, 2.0, 0.0024)
    cost(runs, a.size, 0.0048)

    pictures = WORK / "pictures"
    for key, kind, file in (("drum", "loads", "sph_wall_shares.png"), ("sealed", "spaces", "sph_empty_spaces.png")):
        if outs.get(key):
            picture = pictures / file
            step(f"picture, {kind}", [sys.executable, "-m", "tools.plot.sph", kind, picture, outs[key]], lambda _, p=picture: (p.exists(), p.name))
    if outs.get("cylinders") and outs.get("kept"):
        picture = pictures / "sph_angular_momentum.png"
        step("picture, budget", [sys.executable, "-m", "tools.plot.sph", "budget", picture, outs["cylinders"], outs["kept"]], lambda _: (picture.exists(), picture.name))
    failed = [name for name, ok in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed) + f" (logs: {WORK})")
        return 1
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
