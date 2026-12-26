"""Every GPU check that the open draft pull requests of the particle solver still need, in one command.

    python3 tools/check/sph_stack.py                  # NVIDIA GPU
    python3 tools/check/sph_stack.py --backend hip    # AMD GPU
    python3 tools/check/sph_stack.py --quick          # all but the long gear runs
    python3 tools/check/sph_stack.py --list           # show the commands only

Runs the checks one after the other, the short ones first and the gear runs
of pull request 501 (hours to days) at the end. Each check prints its own
lines. At the end all PASS and FAIL lines come again, and the last line is
"ALL N STEPS PASSED". A check that passed with the present commit is not run
again when the command is called again (`--fresh` runs all of them); the
gear runs go on from their restart files. Summary and state:
target/sph-stack/.

For the hand-over of the stages S6 to S11 (docs/requirements/step40-sph.md);
to be removed before the last of them is merged.
"""

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", ROOT / "target"))
WORK = TARGET / "sph-stack"
# The check of the speed compares the bytes of the results of a change with
# those of the commit before it: both of them as they were.
SPEED_AT, SPEED_BEFORE = "3eb8cec", "842b1fc"


def checks(backend):
    """The checks: (key, what it is for, script and arguments, commit or None)."""
    b = ["--backend", backend]
    return [
        ("gpu", "#501, the GPU against the CPU", ["sph_gpu.py", *b], None),
        ("disc", "#521 (merged), wall friction on a disc", ["sph_disc.py", *b], None),
        ("fluids", "#556, several fluids and the gear in oil and air", ["sph_fluids.py", *b, "--gear", "0.135"], None),
        ("tension", "#571, surface tension and wetting", ["sph_tension.py", *b], None),
        ("reference", "#580, the reference density", ["sph_reference.py", *b], None),
        ("speed", "#576, the same results in less time", ["sph_speed.py", "--before", SPEED_BEFORE, *b], SPEED_AT),
        ("gear", "#501, the torque of the gear (long)", ["sph_gear.py", *b], None),
    ]


def git(*args):
    return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True, check=False)


def tree_of(commit):
    """A worktree of a commit below target/, made if it is not there."""
    tree = WORK / f"tree-{commit}"
    if tree.exists():
        at = subprocess.run(["git", "rev-parse", "HEAD"], cwd=tree, capture_output=True, text=True, check=False)
        if at.returncode == 0 and at.stdout.startswith(commit):
            return tree, ""
        git("worktree", "remove", "--force", str(tree))
        shutil.rmtree(tree, ignore_errors=True)
    git("worktree", "prune")
    made = git("worktree", "add", "--detach", str(tree), commit)
    return (tree, "") if made.returncode == 0 else (None, made.stderr.strip()[-300:])


def call(command, cwd, env):
    """Runs a check, shows what it prints and keeps it: (exit code, text, stopped by Ctrl-C)."""
    p = subprocess.Popen(command, cwd=cwd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    got, stopped = bytearray(), False
    while True:
        try:
            chunk = os.read(p.stdout.fileno(), 4096)
        except KeyboardInterrupt:
            stopped = True  # the check got the interrupt too: let it end its run
            continue
        if not chunk:
            break
        got += chunk
        sys.stdout.buffer.write(chunk)
        sys.stdout.flush()
    p.wait()
    return p.returncode, got.decode("utf-8", "replace"), stopped


def lines_of(code, text):
    """The PASS and FAIL lines of a check; one FAIL more if it did not end as it should."""
    parts = [line.rstrip() for line in re.split(r"[\r\n]+", text)]
    lines = [line for line in parts if re.match(r"(PASS|FAIL)  ", line)]
    done = code == 0 and any(re.match(r"ALL \d+ STEPS PASSED", line) for line in parts)
    if not done and not any(line.startswith("FAIL") for line in lines):
        last = " ".join([line for line in parts if line.strip()][-3:])[-300:]
        lines.append(f"FAIL  {'the check did not end':<34} exit code {code}: {last}")
    return lines


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--backend", default="cuda", choices=["cuda", "hip"])
    p.add_argument("--quick", action="store_true", help="without the long gear runs")
    p.add_argument("--only", default="", help="only these checks: " + ",".join(c[0] for c in checks("cuda")))
    p.add_argument("--fresh", action="store_true", help="run also the checks that passed with this commit before")
    p.add_argument("--list", action="store_true", help="show the commands and leave")
    a = p.parse_args()
    keys = [k for k in a.only.split(",") if k]
    unknown = [k for k in keys if k not in [c[0] for c in checks(a.backend)]]
    if unknown:
        p.error(f"no check is named {', '.join(unknown)}")
    chosen = [c for c in checks(a.backend) if (not keys or c[0] in keys) and not (a.quick and c[0] == "gear")]
    if a.list:
        for key, what, command, commit in chosen:
            print(f"{key:<10} python3 tools/check/{' '.join(command)}" + (f"   (on commit {commit})" if commit else "") + f"   # {what}")
        return 0

    WORK.mkdir(parents=True, exist_ok=True)
    head = git("rev-parse", "--short", "HEAD").stdout.strip()
    state_file = WORK / "passed.json"
    try:
        state = json.loads(state_file.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        state = {}
    card = os.environ.get("CUDA_VISIBLE_DEVICES")
    print(f"The checks of the particle solver ({a.backend}, commit {head}" + (f", CUDA_VISIBLE_DEVICES={card}" if card else "") + f"): {len(chosen)} checks")
    results = []  # (what, lines, note)
    for number, (key, what, command, commit) in enumerate(chosen, 1):
        print(f"\n=== {number} of {len(chosen)}: {what}", flush=True)
        mark = f"{head} {a.backend} {' '.join(command)}"
        kept = state.get(key)
        if kept and kept["mark"] == mark and not a.fresh:
            print("passed with this commit in an earlier call: not run again (--fresh runs it)")
            results.append((what, kept["lines"], " (from an earlier call)"))
            continue
        cwd, env = ROOT, dict(os.environ, PYTHONUNBUFFERED="1")
        if commit:
            cwd, why = tree_of(commit)
            if cwd is None:
                results.append((what, [f"FAIL  {'worktree of ' + commit:<34} {why}"], ""))
                print(results[-1][1][0])
                continue
            env["CARGO_TARGET_DIR"] = str(cwd / "target")  # (one build folder a tree)
        code, text, stopped = call([sys.executable, f"tools/check/{command[0]}", *command[1:]], cwd, env)
        if stopped:
            print("\nStopped. Call the command again: what has passed is kept, and the gear runs go on.")
            return 130
        lines = lines_of(code, text)
        results.append((what, lines, ""))
        if all(line.startswith("PASS") for line in lines):
            state[key] = {"mark": mark, "lines": lines}
            state_file.write_text(json.dumps(state, indent=1), encoding="utf-8")
            if commit:
                git("worktree", "remove", "--force", str(cwd))

    out = [f"=== Summary: commit {head}, {a.backend}"]
    for what, lines, note in results:
        out += [f"--- {what}{note}", *lines]
    every = [line for _, lines, _ in results for line in lines]
    failed = sum(line.startswith("FAIL") for line in every)
    part = "" if not a.quick and not keys else " (not all checks: " + ("without the gear runs" if a.quick else "only the chosen ones") + ")"
    out.append((f"{failed} OF {len(every)} STEPS FAILED" if failed else f"ALL {len(every)} STEPS PASSED") + part)
    text = "\n".join(out)
    (WORK / "summary.txt").write_text(text + "\n", encoding="utf-8")
    pictures = sorted((TARGET / "sph-gear").glob("*.png"))
    if pictures:
        print("\nPictures of the gear for the gallery of #501 (please send them with the summary):")
        print("\n".join(f"  {p}" for p in pictures))
    print(f"\n{text}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
