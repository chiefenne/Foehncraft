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

    def depth(self, p):
        """The way from a point inside the gear to its surface (a straight gear:
        its outline, and its two faces)."""
        np = self.np
        z0 = self.tri[:, :, 2].min()
        low = [t[np.abs(t[:, 2] - z0) < 1e-6] for t in self.tri if len({round(float(z), 6) for z in t[:, 2]}) == 2]
        seg = np.array([e[:, :2] for e in low if len(e) == 2])
        a, ab = seg[:, 0], seg[:, 1] - seg[:, 0]
        s = np.clip(((p[:2] - a) * ab).sum(1) / (ab * ab).sum(1), 0, 1)
        side = float(np.linalg.norm(p[:2] - (a + s[:, None] * ab), axis=1).min())
        return min(side, WIDTH / 2 - abs(float(p[2])))

    def where(self, x, t):
        p = self.local(x, t)
        r = math.hypot(p[0], p[1])
        pitch = 360.0 / TEETH
        phase = math.degrees(math.atan2(p[1], p[0])) % pitch
        return f"r {r * 1e3:6.2f} mm, {phase:4.1f} of {pitch:.1f} deg, z {x[2] * 1e3:+6.2f} mm{f', INSIDE THE GEAR by {self.depth(p) * 1e3:.2f} mm' if self.inside(p) else ''}"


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
            self.ratio = float(f.attrs["smoothing_length"]) / float(f.attrs["spacing"])
        self.speed = np.linalg.norm(self.v, axis=1)
        self.liquid = self.kind == 0
        self.step, self.t = step, t

    def size(self, i):
        return abs(self.vol[i]) ** (1 / 3)

    def find(self, np, number):
        found = np.nonzero((self.id == number) & self.liquid)[0]
        return int(found[0]) if len(found) else None

    def summed(self, np, i, r):
        """The density that the neighbours give: the sum of mass times kernel."""
        near = np.nonzero(r < 6 * self.ratio * self.size(i))[0]
        h = 0.5 * self.ratio * (self.size(i) + np.abs(self.vol[near]) ** (1 / 3))
        q = r[near] / h
        w = np.where(q < 2, 21 / (16 * np.pi * h**3) * np.clip(1 - q / 2, 0, None) ** 4 * (2 * q + 1), 0.0)
        return float((self.vol[near] * self.rho[near] * w).sum())


def around(np, gear, s, i, first_new, count=8):
    """The nearest particles of particle i."""
    r = np.linalg.norm(s.x - s.x[i], axis=1)
    r[i] = np.inf
    near = np.argpartition(r, count)[:count]
    for j in near[np.argsort(r[near])]:
        what = "liquid" if s.liquid[j] else ("gear wall" if s.body[j] == 1 else "housing")
        born = f", number {s.id[j]}{' (split)' if s.id[j] >= first_new else ''}" if s.liquid[j] else ""
        print(f"      {what:<9} {r[j] * 1e3:5.2f} mm ({r[j] / s.size(i):4.2f} sizes), size {s.size(j) * 1e3:4.2f} mm, {s.speed[j]:6.1f} m/s, {s.p[j] / 1e3:8.1f} kPa, rho {s.rho[j]:6.1f}{born}")


def look(gear, out, floor, first_new):
    """The particle that is fastest when the run fails, and its way."""
    import numpy as np

    series = json.loads((out / "series.json").read_text(encoding="utf-8"))["entries"]
    paths = [(out / e["files"]["particles"], e["step"], e["time"]) for e in series if "particles" in e.get("files", {})]
    if not paths:
        print("no particle files in the replay")
        return
    last = Snap(*paths[-1])
    culprit = int(last.id[int(np.where(last.liquid, last.speed, 0.0).argmax())])
    first = Snap(*paths[0])
    p = first.p[first.liquid]
    print(f"\n{len(paths)} frames, t {paths[0][2]:.6f} to {paths[-1][2]:.6f} s. Of {len(p)} liquid particles {100 * (p <= -0.999 * floor).mean():.1f} % are at the floor of -{floor / 1e3:.0f} kPa, {100 * (p < -0.5 * floor).mean():.1f} % below half of it.")
    some = np.random.default_rng(1).choice(np.nonzero(first.liquid)[0], 100, replace=False)
    usual = np.median([first.summed(np, int(j), np.linalg.norm(first.x - first.x[j], axis=1)) / first.rho[j] for j in some])
    print(f"The summed density is the mass of the neighbours times the kernel; over 100 other particles it is {usual:.2f} of the particle's own density (median).")
    print(f"=== The particle that is fastest at the end, number {culprit}" + (" (made by a split in this replay)" if culprit >= first_new else ""))
    print("    step      t (s)     m/s      m/s2    kPa     rho  summed  size mm  nearest (sizes, kPa)  within 1 size  gear wall mm")
    before, show = None, [0, len(paths) - 1]
    for k, entry in enumerate(paths):
        s = Snap(*entry)
        i = s.find(np, culprit)
        if i is None:
            print(f"  {s.step:>8}  {s.t:.6f}  not there (not yet split off, or merged away)")
            before = None
            continue
        r = np.linalg.norm(s.x - s.x[i], axis=1)
        rho_sum = s.summed(np, i, r)
        r[i] = np.inf
        liquid = np.where(s.liquid, r, np.inf)
        j = int(liquid.argmin())
        wall = np.where(~s.liquid & (s.body == 1), r, np.inf)
        acc = f"{np.linalg.norm(s.v[i] - before[0]) / (s.t - before[1]):9.2g}" if before else " " * 9
        print(
            f"  {s.step:>8}  {s.t:.6f}  {s.speed[i]:6.1f} {acc}  {s.p[i] / 1e3:7.1f}  {s.rho[i]:6.1f}  {rho_sum:6.1f}  {s.size(i) * 1e3:5.2f}    "
            f"{liquid[j] / s.size(i):4.2f}, {s.p[j] / 1e3:8.1f}      {int((liquid < s.size(i)).sum()):6d}        {wall.min() * 1e3:5.2f}"
        )
        before = (s.v[i], s.t)
        if s.speed[i] > 2 * gear.tip and len(show) == 2:
            show.append(k)
    for k in sorted(set(show)):
        s = Snap(*paths[k])
        i = s.find(np, culprit)
        if i is None:
            continue
        print(f"\n=== Around it at step {s.step}: it moves {s.v[i][0]:.1f}, {s.v[i][1]:.1f}, {s.v[i][2]:.1f} m/s; {gear.where(s.x[i], s.t)}")
        around(np, gear, s, i, first_new)
    for path, *_ in paths[1:-1]:
        path.unlink()


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--run", default="cuda-1mm-1000rpm", help="the run below target/sph-gear/")
    p.add_argument("--binary", type=Path, default=ROOT / "target" / "release" / "foehn")
    p.add_argument("--fast", type=float, default=2.0, help="a particle is fast above this many times the speed of the tips")
    p.add_argument("--again", action="store_true", help="make the rows of the replay anew")
    p.add_argument("--only-list", action="store_true", help="only the runs on the disk")
    a = p.parse_args()
    if not RUNS.is_dir():
        raise SystemExit(f"no runs in {RUNS}: call this in the folder of the repository")
    if a.only_list or a.again or not (OUT / a.run / "rows" / "restart.sph").exists():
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

    one = OUT / a.run / "rows"
    if (one / "restart.sph").exists() and (one / "sph.csv").exists() and not a.again:
        print("the rows and the last save of the earlier replay are used (--again makes them anew)")
    else:
        one = replay(a.binary, a.run, "rows", with_output(text, end, 1e-9, 0.0, 0.0001), kept)
    rows = rows_of(one / "sph.csv")
    if not rows:
        raise SystemExit("the replay made no rows: see its log above")
    # the last rise: from the last row that was not fast to the end
    rise = next((k + 1 for k in range(len(rows) - 1, -1, -1) if float(rows[k]["max_speed"]) <= fast), 0)
    show = sorted(set(range(max(0, rise - 4), min(len(rows), rise + 4))) | set(range(max(0, len(rows) - 6), len(rows))))
    print("step      time (s)    dt (s)     particles  fastest (m/s)")
    for k in show:
        r = rows[k]
        print(f"{r['step']:>8}  {float(r['time']):.6f}  {float(r['dt']):.3e}  {r['particles']:>9}  {float(r['max_speed']):12.1f}")
    saved = one / "restart.sph"
    if not saved.exists():
        saved = kept
    t0 = head_of(saved)["time"]
    every = max((float(rows[-1]["time"]) - t0) / 40, 1e-12)
    two = replay(a.binary, a.run, "frames", with_output(text, end, 1e-9, every, 0.0), saved)
    floor = float(re.search(r"(?m)^tension = (\S+)", text).group(1))
    look(gear, two, floor, head_of(saved).get("sizes", {}).get("next", 1 << 62))
    print(f"\nFiles: {OUT / a.run} (delete target/sph-gear-blowup when this is read)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
