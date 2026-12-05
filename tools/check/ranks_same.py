"""Does a run on several ranks write the files of the run on one rank?
(Used by `tools/check/all_speed.py`, stage AS4d of step 33.)

    python3 -m tools.check.ranks_same FOEHN CASE.toml OUT_DIR RANKS [restart=STEP] [key=value ...]

Runs the case with `FOEHN flow --ranks 1` (the reference, also for a case
with `[run] rank_count` in its file) and with `--ranks N` for each count of
RANKS (counts separated by commas, such as `2,4`). Then compares the bytes
of the output files of every count with those of one rank: every `.csv`,
`.vtkhdf` and `.h5` file the run on one rank wrote (the history of the run,
`history.csv` of time steps or `residuals.csv` of a steady run, the
ledger `balance.csv`, `heat.csv`, `boundaries.csv`, the lines and probes,
the field and restart files). `flow.json`, `run.jsonl` and `flow.md`
carry timings and are not compared; `ranks.vtkhdf` (the rank of every
cell) is written only on several ranks.

With `restart=STEP` every run also writes the restart file of STEP (`[run]
restart_at`, a time step or, in a steady run, an outer iteration); the
file of the largest count is then continued on one rank and on the
smallest count of RANKS, and the ends of these runs (`restart.h5`,
`fields.vtkhdf`) must be those of the run on one rank that was not
interrupted. The `key=value` words change the case for all runs (`--set`).

Prints the names of the files compared and one line `same: ...` (with the
seconds of the runs on one rank and on each count) or `differs: ...`; the
exit status is 0 only when every file is the same. It writes OUT_DIR/1, OUT_DIR/N for each count
and OUT_DIR/continued_N.

Python only, no other module.
"""

import filecmp
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

HISTORIES = ("history.csv", "residuals.csv")
COMPARED = (".csv", ".vtkhdf", ".h5")
ENDS = ("restart.h5", "fields.vtkhdf")


def main():
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    foehn, case, out = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    try:
        counts = sorted({int(n) for n in sys.argv[4].split(",") if n.strip()})
    except ValueError:
        sys.exit(f"differs: RANKS must be counts separated by commas, not {sys.argv[4]!r}")
    if not counts or min(counts) < 2:
        sys.exit("differs: RANKS must name counts of 2 or more")
    step, changes = None, []
    for word in sys.argv[5:]:
        if word.startswith("restart="):
            step = int(word.split("=", 1)[1])
        else:
            changes.append(word)
    seconds = {}

    def run(folder, ranks, more=()):
        shutil.rmtree(folder, ignore_errors=True)
        command = [foehn, "flow", case, "--out", str(folder), "--ranks", str(ranks)]
        for change in changes + list(more):
            command += ["--set", change]
        start = time.time()
        done = subprocess.run(command, capture_output=True, text=True, check=False)
        seconds[folder.name] = time.time() - start
        (folder.parent / f"{folder.name}.log").write_text(
            "$ " + " ".join(command) + f"\n[exit {done.returncode}]\n{done.stdout}\n{done.stderr}"
        )
        if done.returncode != 0:
            tail = (done.stdout + done.stderr).strip().splitlines()[-1:]
            sys.exit(f"differs: the run on {ranks} ranks into {folder} failed: {' '.join(tail)[:200]}")

    out.mkdir(parents=True, exist_ok=True)
    written = [f"run.restart_at=[{step}]"] if step is not None else []
    one = out / "1"
    run(one, 1, written)
    names = sorted(f.name for f in one.iterdir() if f.suffix in COMPARED)
    if not any(n in names for n in HISTORIES):
        sys.exit(f"differs: the run on one rank wrote neither {' nor '.join(HISTORIES)}")
    for n in counts:
        run(out / str(n), n, written)
        missing = [name for name in names if not (out / str(n) / name).is_file()]
        different = [
            name for name in names
            if name not in missing and not filecmp.cmp(one / name, out / str(n) / name, shallow=False)
        ]
        if missing or different:
            sys.exit(f"differs: on {n} ranks " + ", ".join(missing + different) + " (against one rank)")
    shown = [n for n in names if not re.search(r"_\d{6}\.", n)]  # the files of a step are counted only
    more = len(names) - len(shown)
    print("compared: " + ", ".join(shown) + (f" and {more} file{'s' if more > 1 else ''} of steps" if more else ""))
    note = f"same: {len(names)} files on {' and '.join(map(str, counts))} ranks as on one"
    if step is not None:
        file = out / str(max(counts)) / f"restart_{step:06}.h5"
        if not file.is_file():
            sys.exit(f"differs: the run on {max(counts)} ranks wrote no {file.name} (does it reach step {step}?)")
        on = sorted({1, min(counts)})
        for n in on:
            folder = out / f"continued_{n}"
            run(folder, n, [f"run.restart='{file.resolve()}'"])
            different = [name for name in ENDS if not filecmp.cmp(one / name, folder / name, shallow=False)]
            if different:
                sys.exit(
                    f"differs: {', '.join(different)} of the run continued on {n} from the file of step {step} "
                    f"written on {max(counts)} ranks"
                )
        note += f", restart {step} of {max(counts)} ranks continued on {' and '.join(map(str, on))}"
    timing = "/".join(f"{seconds[k]:.0f}" for k in ["1"] + [str(n) for n in counts])
    print(f"{note} ({timing} s)")


if __name__ == "__main__":
    main()
