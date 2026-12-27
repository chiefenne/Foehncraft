"""Sends the restart file of the gear run that stops at 3000 rpm to a branch of
its own, so that the state can be run again elsewhere. Writes nothing into the
working tree and changes no branch of yours.

    python3 tools/check/sph_gear_send.py
"""

from __future__ import annotations

import json
import lzma
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RUN = "cuda-1mm-3000rpm"
BRANCH = "sph-gear-blowup-data"
OUT = ROOT / "target/sph-gear-send"
# GitHub refuses larger files
MOST = 95e6
# who signs the commit where git has no name set (a generic one)
SIGNED = {
    f"GIT_{role}_{key}": value
    for role in ("AUTHOR", "COMMITTER")
    for key, value in (("NAME", "gear data"), ("EMAIL", "gear-data@invalid"))
}

results: list[bool] = []


def step(name: str, work) -> object:
    t0 = time.time()
    try:
        value, text = work()
        ok = True
    except Exception as e:  # noqa: BLE001 (any failure is one line of the list)
        value, text, ok = None, f"{type(e).__name__}: {e}", False
    results.append(ok)
    print(
        f"{'PASS' if ok else 'FAIL'}  {name:<28} {text}  [{time.time() - t0:.0f} s]",
        flush=True,
    )
    return value


def git(*args: str, data: bytes | None = None) -> str:
    r = subprocess.run(
        ["git", *args],
        cwd=ROOT,
        input=data,
        capture_output=True,
        env={**os.environ, **SIGNED},
    )
    if r.returncode != 0:
        raise OSError(r.stderr.decode("utf-8", "replace").strip()[-400:])
    return r.stdout.decode().strip()


def find() -> tuple[Path, str]:
    """The newest restart file of the run before it stopped."""
    found = []
    for path in (ROOT / "target").glob(f"sph-gear*/{RUN}*/*.sph"):
        with path.open("rb") as f:
            f.readline()
            head = json.loads(f.readline())
        t = float(head["time"])
        if 0.2 < t < 0.2671:
            found.append((t, path.stat().st_mtime, path))
    if not found:
        raise FileNotFoundError(
            f"no restart file of {RUN} between 0.2 and 0.267 s under target/"
        )
    t, _, path = max(found)
    return (
        path,
        f"{path.relative_to(ROOT)} at t = {t:.4f} s, {path.stat().st_size / 1e6:.0f} MB",
    )


def pack(path: Path) -> tuple[Path, str]:
    OUT.mkdir(parents=True, exist_ok=True)
    out = OUT / "restart.sph.xz"
    out.write_bytes(lzma.compress(path.read_bytes(), preset=3))
    size = out.stat().st_size
    if size > MOST:
        raise OSError(f"{out}: {size / 1e6:.0f} MB, too large for GitHub")
    return out, f"{size / 1e6:.0f} MB"


def send(path: Path) -> tuple[str, str]:
    """A commit with that one file alone, made and pushed without a checkout."""
    blob = git("hash-object", "-w", str(path))
    tree = git("mktree", data=f"100644 blob {blob}\t{path.name}\n".encode())
    commit = git(
        "commit-tree",
        tree,
        "-m",
        f"Restart file of {RUN} (data only, never to be merged)",
    )
    git("push", "--force", "origin", f"{commit}:refs/heads/{BRANCH}")
    return commit, f"branch {BRANCH} at {commit[:8]}"


def main() -> int:
    print("Sending the restart file of the 3000 rpm run", flush=True)
    path = step("find the restart file", find)
    packed = path and step("compress it", lambda: pack(path))
    if packed:
        step("push it", lambda: send(packed))
    n = 3
    if len(results) == n and all(results):
        print(f"ALL {n} STEPS PASSED")
        return 0
    print(f"{n - sum(results)} OF {n} STEPS FAILED")
    if packed and len(results) == n and not results[-1]:
        print(f"The file to send by hand: {packed}")
    return 1


if __name__ == "__main__":
    sys.exit(main())
