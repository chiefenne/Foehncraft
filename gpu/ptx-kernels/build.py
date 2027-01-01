"""Builds the single-source kernels as a PTX module for NVIDIA GPUs, or as
code objects for AMD GPUs (L16).

    python3 gpu/ptx-kernels/build.py            # PTX for sm_70 (Volta), JIT-compiled for newer GPUs
    python3 gpu/ptx-kernels/build.py sm_86      # PTX for a given architecture (rebuilds `core`)
    python3 gpu/ptx-kernels/build.py --amd      # AMD code objects for every family of AMD_FAMILIES
    python3 gpu/ptx-kernels/build.py --amd gfx1100 gfx942   # only these (any LLVM gfx name)

AMD: unlike PTX, a code object runs only on the architecture it was built
for, so one is built per family: Instinct MI200 (gfx90a), MI300 (gfx942),
MI350 (gfx950) and the Radeon RX 6000, 7000 and 9000 series through LLVM's
generic targets (code object version 6, ROCm 6.2 or newer). The HIP
backend loads the first file the GPU accepts. Output:
target/amdgcn-amd-amdhsa/release/foehncraft_amdgpu_kernels.<gfx>.hsaco, and
next to it the LLVM IR (.ll) and assembly (.s) that
`python3 -m tools.check.kernels --amd` checks (R10).

Needs rustup; the nightly toolchain, the nvptx64-nvidia-cuda target and the
llvm-bitcode-linker component are installed on first use
(rust-toolchain.toml). The rustc NVPTX target supports sm_70 and newer.
CARGO_FEATURES passes extra cargo arguments (for example
`--features adjoint`). Output:
target/nvptx64-nvidia-cuda/release/foehncraft_ptx_kernels.ptx in the
repository root (the default `run.rust_ptx` of the G1 case files).
"""

import os
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PTX = ROOT / "target/nvptx64-nvidia-cuda/release/foehncraft_ptx_kernels.ptx"
ENTRIES = """
g1_face_flux g1_cell_gather g1_spmv_csr g1_spmv_sell
fv_gradient fv_limiter fv_faces fv_assemble fv_residual
blas_block_dot blas_block_min_max blas_update_p blas_sub_scaled blas_update_x blas_scale
blas_axpy blas_xpby
amg_smooth_first_f32 amg_smooth_step_f32 amg_add_f32 amg_residual_f32 amg_spmv_f32
amg_prolong_f32 amg_dense_f32 amg_to_f32 amg_from_f32
amg_smooth_first_f64 amg_smooth_step_f64 amg_add_f64 amg_residual_f64 amg_spmv_f64
amg_prolong_f64 amg_dense_f64 amg_to_f64 amg_from_f64
flow_lincomb flow_scaled_difference flow_fill flow_subtract flow_scale_entry flow_pick flow_put
flow_pick_at flow_put_at flow_parcel_track
flow_block_sum_sq flow_block_min_max flow_block_change flow_porous_sink
flow_boundary_constants flow_boundary_values
flow_gradient flow_limiter flow_mass_flux flow_momentum_faces flow_blend_faces flow_momentum_rows
flow_momentum_operator flow_residual_scale flow_set_diagonal flow_diagonal_inverse
flow_net_outflow flow_throughflow flow_courant flow_pressure_faces
flow_pressure_rows flow_correct_fluxes flow_correct_velocity
flow_all_speed_rows flow_all_speed_fluxes flow_all_speed_faces flow_all_speed_momentum
flow_all_speed_density flow_all_speed_energy
flow_hybrid_tilting flow_hybrid_length flow_hybrid_blend flow_synthetic_inflow
flow_wall_model_columns flow_wall_model_cells
flow_neighbour_correction flow_delta_flux flow_transpose flow_matrix_product
flow_transposed_product
particle_step
radiation_transport
chemistry_react
motion_nodes motion_faces motion_cells
sph_cells sph_count sph_order sph_block_sum sph_block_max sph_starts sph_sort_walls sph_extremes sph_totals sph_load_sum sph_bin_sum sph_column_sum sph_lead
sph_sort_f32 sph_place_walls_f32 sph_reaches_f32 sph_list_f32 sph_half_f32 sph_strain_f32 sph_film_f32 sph_curve_f32 sph_force_f32 sph_force_torque_f32 sph_kick_f32 sph_continuity_f32 sph_loads_f32 sph_load_parts_f32
sph_sort_f64 sph_place_walls_f64 sph_reaches_f64 sph_list_f64 sph_half_f64 sph_strain_f64 sph_film_f64 sph_curve_f64 sph_force_f64 sph_force_torque_f64 sph_kick_f64 sph_continuity_f64 sph_loads_f64 sph_load_parts_f64
mgr_gather mgr_fine_gather mgr_block_differ mgr_diagonal mgr_spmv mgr_gershgorin
mgr_quotient mgr_divide mgr_inverse mgr_block_sum mgr_block_max mgr_sa_check
mgr_rd_check mgr_filtered mgr_product mgr_sa_prolongator mgr_rd_interpolation
mgr_rd_restriction mgr_sell_fill_f32 mgr_sell_fill_f64
""".split()


AMD_FAMILIES = ["gfx90a", "gfx942", "gfx950", "gfx10-3-generic", "gfx11-generic", "gfx12-generic"]
AMD_DIR = ROOT / "target/amdgcn-amd-amdhsa/release"


def amd(archs) -> int:
    """Builds one code object per architecture; returns 0 when all are built
    and have every entry point."""
    archs = archs or AMD_FAMILIES
    extra = shlex.split(os.environ.get("CARGO_FEATURES", ""))
    subprocess.run(["rustup", "component", "add", "rust-src", "--toolchain", "nightly"],
                   cwd=HERE, check=True, stdout=subprocess.DEVNULL)
    AMD_DIR.mkdir(parents=True, exist_ok=True)
    for arch in archs:
        flags = [f"-C target-cpu={arch}",
                 # identical bodies (amg_to_f64, amg_from_f64) must stay two kernels
                 "-Z merge-functions=disabled"]
        if arch.endswith("-generic"):
            flags.append("-C llvm-args=--amdhsa-code-object-version=6")
        env = dict(os.environ, RUSTFLAGS=" ".join(flags))
        # pin the nightly compiler itself: a stable rustc found first on PATH
        # (or RUSTC in the environment) rejects -Z in the target probe
        for var, tool in (("RUSTC", "rustc"), ("CARGO", "cargo")):
            found = subprocess.run(["rustup", "which", "--toolchain", "nightly", tool],
                                   capture_output=True, text=True, check=True)
            env[var] = found.stdout.strip()
        env.pop("RUSTC_WRAPPER", None)
        tdir = ROOT / "target/amdgpu" / arch
        # nightly cargo by name: a cargo on PATH that is not the rustup proxy
        # (Homebrew, a distribution package) is the stable one and rejects -Z
        cmd = ["rustup", "run", "nightly", "cargo", "rustc", "--release", "--target",
               "amdgcn-amd-amdhsa", "-Zbuild-std=core",
               "--target-dir", str(tdir)] + extra + ["--", "--emit=link,llvm-ir,asm"]
        if subprocess.run(cmd, cwd=HERE, env=env).returncode != 0:
            print(f"AMD build for {arch} failed", file=sys.stderr)
            return 1
        rel = tdir / "amdgcn-amd-amdhsa/release"
        elf = rel / "foehncraft_ptx_kernels.elf"
        out = AMD_DIR / f"foehncraft_amdgpu_kernels.{arch}.hsaco"
        shutil.copyfile(elf, out)
        for ext in ("ll", "s"):
            found = sorted((rel / "build").rglob(f"foehncraft_ptx_kernels.{ext}"),
                           key=lambda p: p.stat().st_mtime)
            if found:
                shutil.copyfile(found[-1], out.with_suffix(f".{ext}"))
        asm = out.with_suffix(".s").read_text(encoding="utf-8", errors="replace")
        missing = [k for k in ENTRIES if f".amdhsa_kernel {k}\n" not in asm]
        if missing:
            print(f"missing entry points in {out}: {' '.join(missing)}", file=sys.stderr)
            return 1
        print(f"wrote {out}")
    return 0


# The PTX ISA version an architecture needs where it is above the 7.0 that
# the rustc NVPTX target writes by default (CUDA C++ Programming Guide,
# PTX ISA release notes): an L4 or RTX 40 (sm_89) stops with "PTX version
# 7.0 does not support target 'sm_89'" without it.
PTX_ISA = {"sm_86": "ptx71", "sm_87": "ptx74", "sm_89": "ptx78", "sm_90": "ptx78",
           "sm_100": "ptx86", "sm_101": "ptx86", "sm_120": "ptx87"}


def main(argv) -> int:
    if argv and argv[0] == "--amd":
        return amd(argv[1:])
    arch = argv[0] if argv else ""
    extra = shlex.split(os.environ.get("CARGO_FEATURES", ""))
    cmd = ["cargo", "build", "--release", "--target", "nvptx64-nvidia-cuda",
           "--target-dir", str(ROOT / "target")]
    env = dict(os.environ)
    if arch and arch != "sm_70":
        subprocess.run(["rustup", "component", "add", "rust-src", "--toolchain", "nightly"],
                       cwd=HERE, check=True, stdout=subprocess.DEVNULL)
        env["RUSTFLAGS"] = f"-C target-cpu={arch}"
        if arch in PTX_ISA:
            env["RUSTFLAGS"] += f" -C target-feature=+{PTX_ISA[arch]}"
        cmd.append("-Zbuild-std=core")
    if subprocess.run(cmd + extra, cwd=HERE, env=env).returncode != 0:
        return 1
    text = PTX.read_text(encoding="utf-8", errors="replace")
    missing = [k for k in ENTRIES if f".entry {k}" not in text]
    if missing:
        print(f"missing entry points in {PTX}: {' '.join(missing)}", file=sys.stderr)
        return 1
    target = next((line for line in text.splitlines() if line.startswith(".target")), "")
    print(f"wrote {PTX} ({target})")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
