"""Writes the run-output fixtures of D425 (tests/fixtures/run-output/).

Each fixture case `<name>.toml` is run with `foehn flow`; the text files a
reader of a run directory sees (the CSV tables, flow.log, run.jsonl,
result.json, case.resolved.toml) are copied into `steady/` or
`transient/`. Restart, field and picture files are left out. The
MurmelCraft log viewer and its tests read these folders.

    cargo build --profile ci -p foehncraft-cli
    python3 tools/fixtures/run_output.py [--foehn target/ci/foehn] [--check]

`--check` writes into a scratch folder and compares the CSV rows with the
committed ones (the header line `foehncraft = ...` and timings may differ
between versions and machines), exit 1 on a difference.
"""

from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
HERE = ROOT / "tests" / "fixtures" / "run-output"
FIXTURES = {
    "steady": "steady_cavity_monitors.toml",
    "transient": "transient_cylinder_monitors.toml",
}
KEEP = (".csv", ".log", ".jsonl", ".json", ".toml")
SKIP = {"control.json"}


def run(foehn: Path, case: Path, out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    r = subprocess.run(
        [str(foehn), "flow", str(case), "--out", str(out)],
        capture_output=True,
        text=True,
        check=False,
    )
    if r.returncode != 0:
        sys.stderr.write(r.stdout[-4000:] + r.stderr[-4000:])
        raise SystemExit(f"{case.name}: exit code {r.returncode}")


def copy_text(src: Path, dst: Path) -> list[str]:
    if dst.exists():
        shutil.rmtree(dst)
    dst.mkdir(parents=True)
    names = []
    for p in sorted(src.iterdir()):
        if p.is_file() and p.suffix in KEEP and p.name not in SKIP:
            shutil.copy2(p, dst / p.name)
            names.append(p.name)
    return names


def rows(path: Path) -> list[str]:
    return [
        line
        for line in path.read_text(encoding="utf-8").splitlines()
        if not line.startswith("#")
    ]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--foehn", default=str(ROOT / "target" / "ci" / "foehn"))
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    foehn = Path(a.foehn)
    bad = 0
    with tempfile.TemporaryDirectory() as tmp:
        for kind, case in FIXTURES.items():
            raw = Path(tmp) / kind
            run(foehn, HERE / case, raw)
            if a.check:
                for p in sorted(raw.glob("*.csv")):
                    ref = HERE / kind / p.name
                    if not ref.exists() or rows(ref) != rows(p):
                        print(f"differs: {kind}/{p.name}")
                        bad += 1
            else:
                names = copy_text(raw, HERE / kind)
                print(f"{kind}/: {', '.join(names)}")
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
