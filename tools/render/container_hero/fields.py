"""The fields of the 3D container run (hydrogen_container_3d.toml), reduced
to what the hero video draws.

    python3 -m tools.render.container_hero.fields --times
    python3 -m tools.render.container_hero.fields RUN OUT [--watch] [--delete]

`--times` prints the value of `output.fields_times` of the run the video
needs: beside `fields_interval` of the case (0.2 ms) a snapshot every
0.025 ms from 24 ms on and every 0.0125 ms from 28.4 to 30.6 ms, so that
the slow motion is smooth.

RUN is the output directory of the flow case. For every snapshot
`fields_<step>.vtkhdf` it writes OUT/frame_<step>.npz with the fields on the
(i, j, k) boxes of the generated mesh (150 x 100 x 30, the half z >= 0) as
32-bit numbers: temperature (K), pressure (Pa), density (kg/m3), the velocity
(m/s), the mass fraction of water and the height y of every cell centre (the
cells over the vent move with the plate). Cells inside the cargo, the roof
and the plate hold NaN. OUT/frames.json lists the frames with their times and
the lift of the plate.

`--watch` keeps converting while the run writes, until the run has ended;
`--delete` removes a snapshot after it was converted (378 000 cells are
127 MB a snapshot, the reduced frame about 12 MB).
"""

import json
import os
import re
import sys
import time

import numpy as np

DX = 0.04
SHAPE = (150, 100, 30)
KEEP = ("temperature", "pressure", "density", "peak_pressure", "reaction_progress")


def read(path):
    import h5py

    from tools.plot.vtkhdf import internal

    with h5py.File(path, "r") as f:
        g = internal(f)
        points = g["Points"][:]
        cells = g["Connectivity"][:].reshape(-1, 8).astype(np.int64)
        data = {k: g["CellData"][k][:] for k in g["CellData"]}
    return points, cells, data


def boxes(points, cells):
    """(i, j, k) of every cell, from the centres of the mesh at rest."""
    c = points[cells].mean(axis=1)
    i = np.floor(c[:, 0] / DX).astype(int)
    k = np.floor(c[:, 2] / DX).astype(int)
    levels = np.unique(np.round(c[:, 1], 6))
    if len(levels) != SHAPE[1]:
        raise ValueError(f"{len(levels)} levels of cells, expected {SHAPE[1]}: not the mesh at rest")
    j = np.searchsorted(levels, np.round(c[:, 1], 6))
    return i, j, k


def reduce(path, index):
    points, cells, data = read(path)
    i, j, k = index
    out = {}

    def put(values):
        a = np.full(SHAPE, np.nan, dtype=np.float32)
        a[i, j, k] = values
        return a

    out["y"] = put(points[cells][:, :, 1].mean(axis=1))
    for name in KEEP:
        if name in data:
            out[name] = put(data[name])
    for name in data:
        low = name.lower()
        if low in ("velocity", "u") and data[name].ndim == 2:
            for n, axis in enumerate("xyz"):
                out["velocity_" + axis] = put(data[name][:, n])
        if low in ("h2o", "y_h2o", "species_h2o", "h2", "y_h2", "species_h2", "ignition_time"):
            out[low.replace("species_", "").replace("y_", "")] = put(data[name])
    return out


def snapshots(run):
    path = os.path.join(run, "series.json")
    out = []
    if os.path.isfile(path):
        try:
            entries = json.load(open(path))["entries"]
        except (ValueError, KeyError):
            return out
        for e in entries:
            name = e.get("files", {}).get("fields", "")
            m = re.search(r"fields_(\d+)\.vtkhdf$", name)
            if m:
                out.append((int(m.group(1)), float(e["time"]), os.path.join(run, name)))
    return sorted(out)


def lifts(run):
    path = os.path.join(run, "body_relief_plate.csv")
    if not os.path.isfile(path):
        return None
    rows = [ln.strip().split(",") for ln in open(path) if ln.strip() and not ln.startswith("#")]
    if len(rows) < 2:
        return None
    head, rows = rows[0], rows[1:]
    t = np.array([float(r[head.index("time")]) for r in rows if len(r) == len(head)])
    lift = np.array([float(r[head.index("lift")]) for r in rows if len(r) == len(head)])
    return t, lift


def times():
    """The extra snapshot times of the run (s), without the multiples of 0.2 ms."""
    base = set(np.round(np.arange(2e-4, 0.0330001, 2e-4), 9).tolist())
    t = set(np.round(np.arange(0.024, 0.0330001, 2.5e-5), 9).tolist())
    t |= set(np.round(np.arange(0.0284, 0.0306001, 1.25e-5), 9).tolist())
    return sorted(t - base)


def main():
    if "--times" in sys.argv:
        print("[" + ",".join(f"{t:.7g}" for t in times()) + "]")
        return
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(args) != 2:
        sys.exit(__doc__)
    run, out = args
    watch, delete = "--watch" in sys.argv, "--delete" in sys.argv
    os.makedirs(out, exist_ok=True)
    index_path = os.path.join(out, "index.npz")
    index = None
    if os.path.isfile(index_path):
        z = np.load(index_path)
        index = (z["i"], z["j"], z["k"])
    listed = {}
    list_path = os.path.join(out, "frames.json")
    if os.path.isfile(list_path):
        listed = {int(e["step"]): e for e in json.load(open(list_path))["frames"]}
    while True:
        ended = os.path.isfile(os.path.join(run, "result.json"))
        snaps = snapshots(run)
        new = 0
        # the newest snapshot may still be written while the run goes on
        for step, t, path in snaps if ended else snaps[:-1]:
            target = os.path.join(out, f"frame_{step:07d}.npz")
            if os.path.isfile(target):
                listed.setdefault(step, {"step": step, "time": t, "file": os.path.basename(target)})
                continue
            if not os.path.isfile(path):
                continue
            if index is None:
                points, cells, _ = read(path)
                index = boxes(points, cells)
                np.savez(index_path, i=index[0], j=index[1], k=index[2])
            np.savez(target + ".tmp.npz", **reduce(path, index))
            os.replace(target + ".tmp.npz", target)
            listed[step] = {"step": step, "time": t, "file": os.path.basename(target)}
            new += 1
            if delete:
                os.remove(path)
            print(f"{os.path.basename(target)}  t = {t * 1e3:.4f} ms", flush=True)
        body = lifts(run)
        frames = [listed[s] for s in sorted(listed)]
        if body is not None:
            for e in frames:
                e["lift"] = float(np.interp(e["time"], body[0], body[1]))
        with open(list_path + ".tmp", "w") as f:
            json.dump({"frames": frames}, f, indent=1)
        os.replace(list_path + ".tmp", list_path)
        if not watch or (ended and new == 0):
            break
        if new == 0:
            time.sleep(20)
    print(f"{len(listed)} frames in {out}")


if __name__ == "__main__":
    main()
