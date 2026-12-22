"""R10: the kernels stay reproducible (D31) and on the float64 path (D7).

    python -m tools.check.kernels [PTX]   # default: the module of python3 gpu/ptx-kernels/build.py
    python -m tools.check.kernels --amd [DIR]   # the AMD code objects of build.py --amd (L16)

Fails when
- the kernel sources use atomics (no floating-point atomics, no atomic
  scatter: every output is gathered by one index), except the integer
  tallies of the Monte Carlo radiation (D269: `gpu/ptx-kernels/src/radiation.rs`);
- the kernel sources use f32 outside the particle pair sums (`sph.rs`,
  D502) and the multigrid modules (`amg.rs`: the
  float32 hierarchy of D37; everything else stays on the float64 path);
- the PTX module contains atomic or reduction instructions (atom., red.)
  other than 64-bit integer adds in the entries of INTEGER_ATOMICS (D269:
  a sum of integers is the same in any order, so it stays reproducible),
  fused multiply-adds (fma.rn.f64, fma.rn.f32: results would differ from
  the CPU), approximate division or reciprocals, or flush-to-zero f32
  arithmetic (.ftz).

With --amd, the AMD code objects instead (L16): for every
foehncraft_amdgpu_kernels.<gfx>.ll/.s of `build.py --amd`, fails when
- the LLVM IR has atomics other than `atomicrmw add i64` in the entries of
  INTEGER_ATOMICS, or a compare-and-swap;
- the LLVM IR contracts or approximates: the intrinsics llvm.fma,
  llvm.fmuladd and the approximate AMDGPU ones (rcp, rsq, sqrt, fdiv.fast,
  fmad, legacy), or the fast-math flags contract, afn, arcp, reassoc, fast
  (nnan, ninf and nsz are facts LLVM infers; they change no result);
- a kernel flushes denormals (.amdhsa_float_denorm_mode_32 and _16_64 must
  be 3: keep all);
- an entry point of build.py is missing.
The machine code itself has fused multiply-adds (v_fma_f64) and v_rcp_f64:
they are the IEEE-exact expansions of fdiv and of the float-to-integer
conversions, which the LLVM language reference requires to be correctly
rounded; the check is on the IR, where the program asks for them.
"""

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCES = [ROOT / "crates/foehncraft-kernels/src", ROOT / "gpu/ptx-kernels/src"]
DEFAULT_PTX = ROOT / "target/nvptx64-nvidia-cuda/release/foehncraft_ptx_kernels.ptx"
ATOMIC = re.compile(r"Atomic|atomic_|core::intrinsics::atomic")
F32 = re.compile(r"\bf32\b")
# comment lines and the Real impl of f32 are not uses
F32_OK = re.compile(r"^\s*//|impl Real for f32|//!|///")
PTX_ATOMIC = re.compile(r"^\s*(atom|red)\.")
# D269: entries that may add 64-bit integers atomically, and the files
# that may write the atomics
INTEGER_ATOMICS = {"radiation_transport"}
ATOMIC_SOURCES = {"gpu/ptx-kernels/src/radiation.rs"}
PTX_INTEGER_ADD = re.compile(r"^\s*(atom|red)(\.relaxed)?(\.(gpu|sys|cta))?(\.global)?\.add\.[us]64\s")
PTX_FUNCTION = re.compile(r"^\.(visible\s+)?(\.?entry|\.?func)\b.*?([A-Za-z_][A-Za-z0-9_$]*)\s*\(")
PTX_INEXACT = re.compile(r"fma\.rn\.f(64|32)|div\.(approx|full)\.f(64|32)|rcp\.approx|\.ftz\.")


def grep(pattern, files, skip=None):
    hits = []
    for f in files:
        for n, line in enumerate(f.read_text(encoding="utf-8", errors="replace").splitlines(), 1):
            if pattern.search(line) and not (skip and skip(f, line)):
                hits.append(f"{f.relative_to(ROOT) if f.is_relative_to(ROOT) else f}:{n}:{line}")
    return hits


AMD_DIR = ROOT / "target/amdgcn-amd-amdhsa/release"
IR_DEFINE = re.compile(r"^define\b[^@]*@([A-Za-z_][A-Za-z0-9_$.]*)\(")
IR_ATOMIC = re.compile(r"\b(atomicrmw|cmpxchg)\b")
IR_INTEGER_ADD = re.compile(r"\batomicrmw\s+(volatile\s+)?add\s+ptr\b[^,]*,\s*i64\b")
IR_INEXACT = re.compile(
    r"@llvm\.(fma|fmuladd)\.|@llvm\.amdgcn\.(rcp|rsq|sqrt|fdiv\.fast|fmad|fmul\.legacy|fma\.legacy)"
    r"|\b(fadd|fsub|fmul|fdiv|frem|fneg|fcmp|call|select|phi)\s+([a-z]+\s+)*(fast|contract|afn|arcp|reassoc)\b"
)
DENORM = re.compile(r"\.amdhsa_float_denorm_mode_(32|16_64)\s+(\d+)")


def check_amd(directory: Path) -> bool:
    """R10 on the AMD code objects in `directory`; True when they pass."""
    text = (ROOT / "gpu/ptx-kernels/build.py").read_text(encoding="utf-8")
    entries = text.split('ENTRIES = """')[1].split('"""')[0].split()

    objects = sorted(directory.glob("foehncraft_amdgpu_kernels.*.hsaco"))
    if not objects:
        print(f"no AMD code objects in {directory} (python3 gpu/ptx-kernels/build.py --amd)", file=sys.stderr)
        return False
    ok = True
    for obj in objects:
        ll, asm = obj.with_suffix(".ll"), obj.with_suffix(".s")
        if not ll.is_file() or not asm.is_file():
            print(f"{obj}: no .ll/.s next to it (rebuild with build.py --amd)", file=sys.stderr)
            ok = False
            continue
        hits = []
        function = None
        for n, line in enumerate(ll.read_text(encoding="utf-8", errors="replace").splitlines(), 1):
            m = IR_DEFINE.match(line)
            if m:
                function = m.group(1)
            if IR_ATOMIC.search(line) and not (
                function in INTEGER_ATOMICS and IR_INTEGER_ADD.search(line)
            ):
                hits.append(f"{ll}:{n}: atomic: {line.strip()[:160]}")
            if IR_INEXACT.search(line):
                hits.append(f"{ll}:{n}: contracted or approximate: {line.strip()[:160]}")
        text = asm.read_text(encoding="utf-8", errors="replace")
        for m in DENORM.finditer(text):
            if m.group(2) != "3":
                hits.append(f"{asm}: denormals flushed ({m.group(0)})")
                break
        missing = [k for k in entries if f".amdhsa_kernel {k}\n" not in text]
        if missing:
            hits.append(f"{asm}: missing entry points {' '.join(missing)}")
        if hits:
            print("\n".join(hits[:50]))
            print(f"R10: {len(hits)} finding(s) in {obj.name} (above)", file=sys.stderr)
            ok = False
        else:
            print(f"AMD code object checked: {obj.name}")
    return ok


def main(argv) -> int:
    if argv and argv[0] in ("-h", "--help"):
        print(__doc__)
        return 0
    if argv and argv[0] == "--amd":
        src = sorted(p for d in SOURCES for p in d.rglob("*") if p.is_file())
        fail = bool(grep(ATOMIC, src, lambda f, line: f.relative_to(ROOT).as_posix() in ATOMIC_SOURCES))
        if fail:
            print("R10: atomics in the kernel sources", file=sys.stderr)
        fail |= not check_amd(Path(argv[1]) if len(argv) > 1 else AMD_DIR)
        if not fail:
            print("R10 kernel checks passed (AMD)")
        return 1 if fail else 0
    ptx = Path(argv[0]) if argv else DEFAULT_PTX
    src = sorted(p for d in SOURCES for p in d.rglob("*") if p.is_file())
    fail = False
    hits = grep(ATOMIC, src, lambda f, line: f.relative_to(ROOT).as_posix() in ATOMIC_SOURCES)
    if hits:
        print("\n".join(hits))
        print("R10: atomics in the kernel sources (above)", file=sys.stderr)
        fail = True
    hits = grep(F32, src, lambda f, line: f.name in ("amg.rs", "sph.rs", "sph_step.rs") or F32_OK.search(line))
    if hits:
        print("\n".join(hits))
        print("R10: f32 outside the multigrid and particle kernels (above)", file=sys.stderr)
        fail = True
    if ptx.is_file():
        hits = []
        function = None
        for n, line in enumerate(ptx.read_text(encoding="utf-8", errors="replace").splitlines(), 1):
            m = PTX_FUNCTION.match(line)
            if m:
                function = m.group(3)
            if PTX_ATOMIC.search(line) and not (
                function in INTEGER_ATOMICS and PTX_INTEGER_ADD.search(line)
            ):
                hits.append(f"{ptx}:{n}:{line}")
        if hits:
            print("\n".join(hits))
            print(f"R10: atomic instructions in {ptx} (above)", file=sys.stderr)
            fail = True
        hits = grep(PTX_INEXACT, [ptx])
        if hits:
            print("\n".join(hits))
            print(f"R10: contracted, approximate or flush-to-zero arithmetic in {ptx} (above)", file=sys.stderr)
            fail = True
        print(f"PTX checked: {ptx}")
    else:
        print(f"no PTX module at {ptx} (build it with python3 gpu/ptx-kernels/build.py); sources checked only")
    if not fail:
        print("R10 kernel checks passed")
    return 1 if fail else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
