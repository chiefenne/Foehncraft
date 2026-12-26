"""Why a run of tools/check/sph_gear.py blew up: the runs on the disk, then a replay.

    python3 tools/check/sph_gear_blowup.py                          # the run with 1 mm at 1000 rpm
    python3 tools/check/sph_gear_blowup.py --run cuda-1mm-3000rpm

Call it in the folder of the repository, after the gear check has stopped. It
reads target/sph-gear/ and never writes there. First it says when the runs on
the disk were made. Then it goes on from the last restart file of the run
that failed (same steps, more output), once with a row every step and once
more with the particles near the moment of the failure, and prints where the
first fast particle was, what was around it and what it did. About 10 minutes
on an RTX 2080. Output: target/sph-gear-blowup/.
"""

import argparse
import csv
import datetime
import json
import math
import re
import shutil
import struct
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path.cwd()
RUNS = ROOT / "target" / "sph-gear"
OUT = ROOT / "target" / "sph-gear-blowup"
# the gear of the rig: module, teeth, width (m)
MODULE, TEETH, WIDTH = 0.003, 53, 0.024


def when(path):
    return datetime.datetime.fromtimestamp(path.stat().st_mtime).strftime("%d.%m. %H:%M") if path.exists() else "-"


def head_of(restart):
    with restart.open("rb") as f:
        f.readline()
        return json.loads(f.readline())


def rows_of(path):
    if not path.exists():
        return []
    with path.open(encoding="utf-8") as f:
        return [r for r in csv.DictReader(f) if r.get("max_speed")]


def inventory():
    at = subprocess.run(["git", "log", "-1", "--format=%h of %ci"], cwd=ROOT, capture_output=True, text=True, check=False)
    print(f"=== The runs on the disk (checked out: {at.stdout.strip()})")
    for d in sorted(p for p in RUNS.glob("*mm-*rpm*") if p.is_dir()):
        rows = rows_of(d / "sph.csv")
        line = f"{d.name:<34}"
        if rows:
            line += f" rows {float(rows[0]['time']):.3f}..{float(rows[-1]['time']):.4f} s, sph.csv {when(d / 'sph.csv')}"
        if (d / "result.json").exists():
            s = json.loads((d / "result.json").read_text(encoding="utf-8"))["summary"]
            line += f", result {when(d / 'result.json')}: {s['time']:.3f} s, {s['particle_steps_per_second'] / 1e6:.2f} M steps/s"
        if (d / "restart.sph").exists():
            k = head_of(d / "restart.sph")
            line += f", restart {when(d / 'restart.sph')} at {k['time']:.4f} s (fastest {k['largest'][0]:.1f} m/s)"
        print(line)
        log = RUNS / f"{d.name}.log"
        if log.exists():
            text = log.read_text(encoding="utf-8", errors="replace")
            said = re.findall(r'"message": "([^"]*)"', text)
            print(f"{'':<34} calls in its log: {len(re.findall(r'.tool.: .sph.run.', text))}; errors: {said or 'none'}")
        # the largest speed of every 20 ms: a slow growth or a sudden one?
        if rows and not (d / "result.json").exists():
            most = {}
            for r in rows:
                k = int(float(r["time"]) / 0.02)
                most[k] = max(most.get(k, 0.0), float(r["max_speed"]))
            print(f"{'':<34} fastest of every 20 ms (m/s): " + " ".join(f"{v:.0f}" for _, v in sorted(most.items())))


def replay(binary, key, name, text, restart):
    """Goes on from `restart` with the case `text`; returns the output folder."""
    out = OUT / key / name
    shutil.rmtree(out, ignore_errors=True)
    out.mkdir(parents=True)
    case = OUT / key / f"{name}.toml"
    case.write_text(text, encoding="utf-8")
    given = OUT / key / f"{name}.json"
    given.write_text(json.dumps({"case": str(case), "out": str(out), "restart": str(restart)}), encoding="utf-8")
    t0 = time.time()
    with (OUT / key / f"{name}.log").open("w", encoding="utf-8") as log:
        code = subprocess.run([str(binary), "call", "sph.run", "--input", str(given), "--json"], cwd=ROOT, stdout=log, stderr=log, check=False).returncode
    tail = (OUT / key / f"{name}.log").read_text(encoding="utf-8", errors="replace")
    said = re.findall(r'"message": "([^"]*)"', tail)
    print(f"replay {name}: exit {code} after {time.time() - t0:.0f} s; {said[-1] if said else tail.strip()[-300:] if code else 'ran to its end'}")
    return out


def with_output(text, end, rows, frames, saves):
    for key, value in (("end", end), ("monitor_every", rows), ("particles_every", frames), ("restart_every", saves)):
        text, n = re.subn(rf"(?m)^{key} = .*$", f"{key} = {value!r}", text)
        if n != 1:
            raise SystemExit(f"the case has {n} lines `{key} =`")
    return text


class Gear:
    def __init__(self, text):
        import numpy as np

        self.np = np
        self.omega = float(re.search(r"(?m)^omega = \[0\.0, 0\.0, ([^\]]+)\]", text).group(1))
        self.ramp = float(re.search(r"(?m)^ramp = (\S+)", text).group(1))
        self.tip = self.omega * (MODULE * TEETH / 2 + MODULE)
        raw = Path(re.search(r'(?m)^file = "([^"]+)"', text).group(1)).read_bytes()
        n = struct.unpack("<I", raw[80:84])[0]
        kind = np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")])
        self.tri = np.frombuffer(raw, dtype=kind, offset=84, count=n)["v"].astype(float) * 0.001

    def local(self, x, t):
        """A point in the frame of the gear."""
        a = self.omega * (t - 0.5 * self.ramp if t >= self.ramp else 0.5 * t * t / self.ramp)
        c, s = math.cos(a), math.sin(a)
        return self.np.array([c * x[0] + s * x[1], -s * x[0] + c * x[1], x[2]])

    def inside(self, p):
        """Whether a point of the gear's frame is in the solid (a ray, counted)."""
        np = self.np
        d = np.array([1.0, 1.3e-4, 2.9e-4])
        v0, e1, e2 = self.tri[:, 0], self.tri[:, 1] - self.tri[:, 0], self.tri[:, 2] - self.tri[:, 0]
        pv = np.cross(d, e2)
        det = (e1 * pv).sum(1)
        ok = np.abs(det) > 1e-18
        inv = np.where(ok, 1.0 / np.where(ok, det, 1.0), 0.0)
        tv = p - v0
        u = (tv * pv).sum(1) * inv
        qv = np.cross(tv, e1)
        v = (qv @ d) * inv
        w = (qv * e2).sum(1) * inv
        return int((ok & (u >= 0) & (v >= 0) & (u + v <= 1) & (w > 0)).sum()) % 2 == 1

    def where(self, x, t):
        p = self.local(x, t)
        r = math.hypot(p[0], p[1])
        pitch = 360.0 / TEETH
        phase = math.degrees(math.atan2(p[1], p[0])) % pitch
        return f"r {r * 1e3:6.2f} mm, {phase:4.1f} of {pitch:.1f} deg, z {x[2] * 1e3:+6.2f} mm{', INSIDE THE GEAR' if self.inside(p) else ''}"


class Snap:
    def __init__(self, path, step, t):
        import h5py
        import numpy as np

        with h5py.File(path, "r") as f:
            d = f["VTKHDF/PointData"]
            self.x = f["VTKHDF/Points"][()].astype(float)
            self.v = d["velocity"][()].astype(float)
            self.vol, self.rho, self.p = (d[n][()].astype(float) for n in ("volume", "density", "pressure"))
            self.id, self.kind, self.body = (d[n][()].astype(int) for n in ("particle_id", "kind", "body"))
        self.speed = np.linalg.norm(self.v, axis=1)
        self.liquid = self.kind == 0
        self.step, self.t = step, t

    def size(self, i):
        return abs(self.vol[i]) ** (1 / 3)


def around(np, gear, s, i, count=10):
    """The nearest particles of particle i."""
    r = np.linalg.norm(s.x - s.x[i], axis=1)
    r[i] = np.inf
    near = np.argpartition(r, count)[:count]
    for j in near[np.argsort(r[near])]:
        what = "liquid" if s.liquid[j] else ("gear wall" if s.body[j] == 1 else "housing")
        print(f"      {what:<9} at {r[j] * 1e3:5.2f} mm ({r[j] / s.size(i):4.2f} sizes), size {s.size(j) * 1e3:4.2f} mm, {s.speed[j]:7.1f} m/s, {s.p[j] / 1e3:9.1f} kPa{'; ' + gear.where(s.x[j], s.t) if s.liquid[j] else ''}")


def look(gear, out, fast, first_new):
    """The first fast particle of the frames and its way."""
    import numpy as np

    series = json.loads((out / "series.json").read_text(encoding="utf-8"))["entries"]
    paths = [(out / e["files"]["particles"], e["step"], e["time"]) for e in series if "particles" in e.get("files", {})]
    if not paths:
        print("no particle files in the replay")
        return
    culprit, onset, track = None, None, []
    for path, step, t in paths:
        s = Snap(path, step, t)
        v = np.where(s.liquid, s.speed, 0.0)
        many = int((v > fast).sum())
        if many and onset is None:
            onset, culprit = len(track), int(s.id[int(v.argmax())])
        track.append((path, step, t, float(v.max()), many, int(s.liquid.sum())))
    if culprit is None:
        s = Snap(*paths[-1])
        v = np.where(s.liquid, s.speed, 0.0)
        culprit, onset = int(s.id[int(v.argmax())]), len(paths) - 1
        print(f"no frame has a particle faster than {fast:.1f} m/s: the fastest of the last frame is shown")
    print("\n=== The frames (time, fastest liquid particle, how many are fast, liquid particles)")
    for path, step, t, v, many, n in track[max(0, onset - 6) : onset + 6]:
        print(f"  t {t:.6f} s  step {step}  {v:8.1f} m/s  {many:6d} fast  {n} particles")
    print(f"\n=== The first fast particle, number {culprit}" + (" (made by a split in this replay)" if culprit >= first_new else ""))
    for k in range(max(0, onset - 8), min(len(track), onset + 3)):
        s = Snap(*paths[k])
        found = np.nonzero((s.id == culprit) & s.liquid)[0]
        if not len(found):
            print(f"  t {s.t:.6f}  not there (not yet split off, or merged away)")
            continue
        i = int(found[0])
        r = np.linalg.norm(s.x - s.x[i], axis=1)
        r[i] = np.inf
        liquid = np.where(s.liquid, r, np.inf)
        gear_wall = np.where(~s.liquid & (s.body == 1), r, np.inf)
        print(
            f"  t {s.t:.6f}  {s.speed[i]:7.1f} m/s, size {s.size(i) * 1e3:4.2f} mm, rho {s.rho[i]:7.1f}, p {s.p[i] / 1e3:9.1f} kPa; {gear.where(s.x[i], s.t)}; "
            f"liquid: {int((liquid < 2 * s.size(i)).sum())} within 2 sizes, nearest {liquid.min() * 1e3:4.2f} mm; gear wall {gear_wall.min() * 1e3:4.2f} mm"
        )
    for k in dict.fromkeys((max(0, onset - 1), onset)):
        s = Snap(*paths[k])
        found = np.nonzero((s.id == culprit) & s.liquid)[0]
        if len(found):
            print(f"\n=== Around it at t {s.t:.6f} s")
            around(np, gear, s, int(found[0]))
    keep = {paths[onset][0], paths[max(0, onset - 1)][0]}
    for path, *_ in paths:
        if path not in keep:
            path.unlink()


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--run", default="cuda-1mm-1000rpm", help="the run below target/sph-gear/")
    p.add_argument("--binary", type=Path, default=ROOT / "target" / "release" / "foehn")
    p.add_argument("--fast", type=float, default=2.0, help="a particle is fast above this many times the speed of the tips")
    p.add_argument("--only-list", action="store_true", help="only the runs on the disk")
    a = p.parse_args()
    if not RUNS.is_dir():
        raise SystemExit(f"no runs in {RUNS}: call this in the folder of the repository")
    inventory()
    if a.only_list:
        return 0
    run, case = RUNS / a.run, RUNS / f"{a.run}.toml"
    restart = run / "restart.sph"
    if not (restart.exists() and case.exists()):
        raise SystemExit(f"{a.run} has no restart file or case file")
    (OUT / a.run).mkdir(parents=True, exist_ok=True)
    kept = OUT / a.run / "start.sph"  # (the gear check writes the original again when it goes on)
    shutil.copy2(restart, kept)
    text = case.read_text(encoding="utf-8")
    end = float(re.search(r"(?m)^end = (\S+)", text).group(1))
    gear = Gear(text)
    fast = a.fast * gear.tip
    head = head_of(kept)
    print(f"\n=== Replay of {a.run} from t {head['time']:.4f} s; speed of the tips {gear.tip:.2f} m/s, of sound {head['sound_speed']:.0f} m/s", flush=True)

    one = replay(a.binary, a.run, "rows", with_output(text, end, 1e-9, 0.0, 0.0001), kept)
    rows = rows_of(one / "sph.csv")
    if not rows:
        raise SystemExit("the replay made no rows: see its log above")
    over = next((k for k, r in enumerate(rows) if float(r["max_speed"]) > fast), None)
    show = sorted(set(range(0, len(rows), max(1, len(rows) // 8))) | set(range(max(0, (over or len(rows)) - 6), min(len(rows), (over or len(rows)) + 6))) | set(range(max(0, len(rows) - 3), len(rows))))
    print("step      time (s)    dt (s)     particles  fastest (m/s)  kinetic energy (J)")
    for k in show:
        r = rows[k]
        print(f"{r['step']:>8}  {float(r['time']):.6f}  {float(r['dt']):.3e}  {r['particles']:>9}  {float(r['max_speed']):12.1f}  {float(r['kinetic_energy']):12.4g}" + ("   <- first fast" if k == over else ""))
    saved = one / "restart.sph"
    if not saved.exists():
        saved = kept
    t0 = head_of(saved)["time"]
    last = float(rows[over if over is not None else -1]["time"])
    if last <= t0:  # fast already at the save: go on from the start
        saved, t0 = kept, head["time"]
    step = max((last - t0) / 30, 0.9 * float(rows[-1]["dt"]))
    two = replay(a.binary, a.run, "frames", with_output(text, min(end, last + 4 * step), 1e-9, step, 0.0), saved)
    first_new = head_of(saved).get("sizes", {}).get("next", 1 << 62)
    look(gear, two, fast, first_new)
    print(f"\nFiles: {OUT / a.run} (delete target/sph-gear-blowup when this is read)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
