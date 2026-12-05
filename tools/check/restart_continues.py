"""Does a run that was interrupted and continued end as the run that was
not? (Used by `tools/check/all_speed.py`, stage AS4c of step 33.)

    python3 -m tools.check.restart_continues FOEHN CASE.toml STEP OUT_DIR [key=value ...]

Runs the case twice with `FOEHN flow`: once to its end, writing the
restart file of STEP on the way (`[run] restart_at`, a time step or, in a
steady run, an outer iteration), and once from that file (`[run]
restart`). Then compares the bytes of `restart.h5` and `fields.vtkhdf` of
both ends. The `key=value` words change the case for both runs (`--set`).
Prints one line, `same: ...` or `differs: ...`; the exit status is 0 only
when both files are the same. It writes OUT_DIR/full and OUT_DIR/continued.

Python only, no other module.
"""

import filecmp
import shutil
import subprocess
import sys
from pathlib import Path

FILES = ("restart.h5", "fields.vtkhdf")


def main():
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    foehn, case, step, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), Path(sys.argv[4])
    changes = sys.argv[5:]
    full, continued = out / "full", out / "continued"
    for folder in (full, continued):
        shutil.rmtree(folder, ignore_errors=True)

    def run(folder, more):
        command = [foehn, "flow", case, "--out", str(folder)]
        for change in changes + more:
            command += ["--set", change]
        done = subprocess.run(command, capture_output=True, text=True, check=False)
        if done.returncode != 0:
            tail = (done.stdout + done.stderr).strip().splitlines()[-1:]
            sys.exit(f"differs: the run into {folder} failed: {' '.join(tail)[:200]}")

    run(full, [f"run.restart_at=[{step}]"])
    file = full / f"restart_{step:06}.h5"
    if not file.is_file():
        sys.exit(f"differs: the run wrote no {file.name} (does it reach step {step}?)")
    run(continued, [f"run.restart='{file}'"])
    different = [name for name in FILES if not filecmp.cmp(full / name, continued / name, shallow=False)]
    if different:
        sys.exit(f"differs: {', '.join(different)} after the restart at {step}")
    sizes = ", ".join(f"{name} {(full / name).stat().st_size} bytes" for name in FILES)
    print(f"same: {sizes}, restart at {step}")


if __name__ == "__main__":
    main()
