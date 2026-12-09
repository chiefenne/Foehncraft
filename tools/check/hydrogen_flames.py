"""One command for the hand-over of the hydrogen flames of 2026-12-09: runs
the checks of the hydrogen chemistry base (stage H0), of balanced splitting
of transport and chemistry (D438) and of the cellular lean flame (stage H1)
one after the other and prints their lines.

    python3 tools/check/hydrogen_flames.py       # about an hour after the build (three cloud cores)

Each check keeps its logs and results below target/ (hydrogen-h0-check,
chemistry-splitting-check, hydrogen-h1-check); a failed step names its log.
The last line counts the steps of all three: `ALL N STEPS PASSED` or
`K OF N STEPS FAILED: ...`; the exit status is 0 only when every step
passed. `--profile ci` is passed on to each check. A check of its own
runs again with its own command (`python3 tools/check/<name>.py --only
WORDS`).
"""

import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
CHECKS = ["hydrogen_h0.py", "chemistry_splitting.py", "hydrogen_h1.py"]


def main():
    extra = []
    if "--profile" in sys.argv:
        i = sys.argv.index("--profile")
        if i + 1 >= len(sys.argv):
            print(__doc__)
            sys.exit(2)
        extra = ["--profile", sys.argv[i + 1]]
    elif len(sys.argv) > 1:
        print(__doc__)
        sys.exit(0 if sys.argv[1] in ("-h", "--help") else 2)
    passed, failed = 0, []
    for name in CHECKS:
        print(f"=== {name}", flush=True)
        proc = subprocess.Popen(
            [sys.executable, str(REPO / "tools" / "check" / name)] + extra,
            cwd=REPO, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
        )
        before = len(failed)
        for line in proc.stdout:
            sys.stdout.write(line)
            sys.stdout.flush()
            text = line.strip("\r\n").split("\r")[-1]
            if text.startswith("PASS  "):
                passed += 1
            elif text.startswith("FAIL  "):
                failed.append(f"{name}: {text[6:].split('  ')[0].strip()}")
        proc.wait()
        if proc.returncode != 0 and len(failed) == before:
            failed.append(f"{name}: ended with exit status {proc.returncode}")
        print()
    total = passed + len(failed)
    if failed:
        print(f"{len(failed)} OF {total} STEPS FAILED: " + "; ".join(failed))
        sys.exit(1)
    print(f"ALL {total} STEPS PASSED")


if __name__ == "__main__":
    main()
