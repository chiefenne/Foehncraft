"""Does a run on a GPU give the results of the run on the CPU? (Used by
`tools/check/all_speed.py --gpu`, stage AS5 of step 33.)

    python3 -m tools.check.gpu_same FOEHN CASE.toml OUT_DIR BACKEND [--timing] [key=value ...]

Runs the case on one rank with `FOEHN flow --backend cpu` into OUT_DIR/cpu
and with `--backend BACKEND` (`cuda` or `hip`) into OUT_DIR/BACKEND. The
CPU sums exactly and a GPU keeps its block sums (the maintainer's decision
of 2026-11-23), so the two agree to rounding, not bit for bit: compares
every cell field of the last field file (`fields.vtkhdf`) and gives the
largest difference relative to the range of the field. The `key=value`
words change the case for both runs (`--set`). With `--timing` the runs may
stop before they converge (a timing over a set number of iterations): a run
counts when it wrote its fields, even when its checks failed (not
converged, the mass account still open).

Prints one line `near: ...` with the largest difference, the field, the
number of cells where the switch of the shock flux (`flux_blending`, 0 or
1) differs, the pressure iterations and the seconds of both runs, or `differs: ...` when
a run fails or a field is missing; the exit status is 0 only for `near`.
Judging the difference is the caller's: `all_speed.py` holds the band and
judges the GPU run against the exact solution of the case.

Needs h5py and numpy.
"""

import json
import shutil
import subprocess
import sys
import time
from pathlib import Path

SKIPPED = ("GlobalCellIds", "OriginalCellIds", "vtkGhostType", "zone")


def fields(folder):
    """The cell fields of the last field file of a run folder."""
    import h5py
    import numpy as np

    out = {}
    with h5py.File(folder / "fields.vtkhdf", "r") as f:
        g = f["VTKHDF"]["CellData"] if "CellData" in f["VTKHDF"] else f["VTKHDF"]["internal"]["CellData"]
        for k in g:
            if k not in SKIPPED:
                out[k] = np.asarray(g[k][()], dtype=float)
    return out


# fields of decisions rather than of the flow: the blending of the shock
# flux is 0 or 1 on a face where the sensor is near its threshold, so the
# last bits of a run can flip it; such cells are counted, not measured
SWITCHES = ("flux_blending",)


def scale_of(k, va, a):
    """The size a difference of field `k` is measured against: its range, or
    its largest value; the components of the velocity against the speed (a
    component that is zero up to round-off would measure noise)."""
    import numpy as np

    ref = a["speed"] if k.startswith("velocity_") and "speed" in a else va
    vector = [a.get(f"{k[:-1]}{c}") for c in "xyz"]
    if k[:-1].endswith("_velocity_") and all(v is not None for v in vector):
        # the velocity of a phase (`gas_velocity_x`)
        ref = np.sqrt(sum(v * v for v in vector))
    return max(float(np.ptp(ref)), float(np.abs(ref).max()), 1e-300)


def flipped(a, b):
    """The number of cells where a switch field of the two runs differs."""
    import numpy as np

    return sum(int(np.count_nonzero(np.abs(a[k] - b[k]) > 1e-6)) for k in SWITCHES
               if k in a and k in b and a[k].shape == b[k].shape)


def differences(a, b):
    """The largest difference of every field of `a` relative to its size (`scale_of`); the
    switch fields are left out (`flipped`), a field missing in `b` is infinitely far."""
    import numpy as np

    out = {}
    for k, va in a.items():
        if k in SWITCHES:
            continue
        vb = b.get(k)
        if vb is None or va.shape != vb.shape:
            out[k] = float("inf")
        else:
            out[k] = float(np.abs(va - vb).max()) / scale_of(k, va, a)
    return out


def largest(a, b):
    """The largest of `differences`, and its field."""
    worst, name = 0.0, ""
    for k, d in differences(a, b).items():
        if not d <= worst:  # (a NaN is the largest)
            worst, name = d, k
        if d == float("inf"):
            break
    return worst, name


def pressure_iterations(folder):
    """The pressure iterations of the last solve of a run (the all-speed form, else the solver's)."""
    s = json.loads((folder / "flow.json").read_text())["solves"][-1]
    c = (s.get("density") or {}).get("compressible") or {}
    return c.get("pressure_iterations")


def main():
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    foehn, case, out, backend = sys.argv[1], sys.argv[2], Path(sys.argv[3]), sys.argv[4]
    changes = [w for w in sys.argv[5:] if w != "--timing"]
    timing = "--timing" in sys.argv[5:]
    seconds = {}
    out.mkdir(parents=True, exist_ok=True)
    for be in ("cpu", backend):
        folder = out / be
        shutil.rmtree(folder, ignore_errors=True)
        command = [foehn, "flow", case, "--out", str(folder), "--backend", be, "--ranks", "1"]
        for change in changes:
            command += ["--set", change]
        start = time.time()
        done = subprocess.run(command, capture_output=True, text=True, check=False)
        seconds[be] = time.time() - start
        (out / f"{be}.log").write_text(
            "$ " + " ".join(command) + f"\n[exit {done.returncode}]\n{done.stdout}\n{done.stderr}"
        )
        wrote = (folder / "flow.json").is_file() and (folder / "fields.vtkhdf").is_file()
        if done.returncode != 0 and not (timing and wrote):
            tail = (done.stdout + done.stderr).strip().splitlines()[-1:]
            sys.exit(f"differs: the run on {be} into {folder} failed: {' '.join(tail)[:200]}")
    a, b = fields(out / "cpu"), fields(out / backend)
    d, name = largest(a, b)
    flips = flipped(a, b)
    if d == float("inf"):
        sys.exit(f"differs: the field {name} is missing or has another size on {backend}")
    its = [pressure_iterations(out / be) for be in ("cpu", backend)]
    iterations = "" if None in its else f", pressure iterations {its[0]} on the CPU, {its[1]} on {backend}"
    print(
        f"near: largest difference {d:.1e} of the range ({name}), the shock-flux switch differs in {flips} cells"
        f"{iterations}; "
        f"cpu {seconds['cpu']:.1f} s, {backend} {seconds[backend]:.1f} s"
    )


if __name__ == "__main__":
    main()
