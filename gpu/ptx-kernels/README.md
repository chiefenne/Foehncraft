# Single-source GPU kernels

The kernel bodies of [`foehncraft-kernels`](../../crates/foehncraft-kernels),
wrapped as GPU entry points: PTX for NVIDIA GPUs and code objects for AMD
GPUs (L16), from the same source (`extern "gpu-kernel"`; only the thread
index and the panic handler differ by target). The same bodies run in the
CPU backends. Entry points: `g1_*` (gate G1, stage 0; `src/lib.rs`) and `fv_*`,
`blas_*` (the scalar operators and Krylov vector operations of stage 2,
`src/fv.rs`, launched by `crates/foehncraft-cuda/src/fv.rs`) and
`radiation_transport` (the energy bundles of the radiation, step 29,
`src/radiation.rs`, launched by `crates/foehncraft-cuda/src/radiation.rs`).

For G1, this crate is the "single-source Rust" half of
gate G1 (requirements D8, D11); the other half is the hand-written CUDA C
reference in [`crates/foehncraft-cuda/kernels/g1_reference.cu`](../../crates/foehncraft-cuda/kernels/g1_reference.cu).

```
python3 gpu/ptx-kernels/build.py          # sm_70 PTX, runs on Volta and every newer GPU
python3 gpu/ptx-kernels/build.py sm_86    # tuned for one architecture
```

For AMD GPUs (`crates/foehncraft-hip`):

```
python3 gpu/ptx-kernels/build.py --amd                 # one code object per family (MI200, MI300, MI350, Radeon RX 6000/7000/9000)
python3 gpu/ptx-kernels/build.py --amd gfx1100         # only one architecture (rocminfo | grep gfx)
python3 -m tools.check.kernels --amd                   # R10 on the LLVM IR and the kernel descriptors
```

The files are `target/amdgcn-amd-amdhsa/release/foehncraft_amdgpu_kernels.<gfx>.hsaco`;
the HIP backend loads the first one the GPU accepts. `amdgcn-amd-amdhsa` is a
tier-3 rustc target: `build.py` adds `rust-src` and builds `core` for it
(`-Zbuild-std`), and turns off the merging of identical functions so that
`amg_to_f64` and `amg_from_f64` stay two kernels. The Radeon families use
LLVM's generic targets (code object version 6, ROCm 6.2 or newer).

Needs the nightly toolchain (`rust-toolchain.toml` installs it): the
`gpu-kernel` ABI and the NVPTX and AMDGPU intrinsics are not stable Rust yet. The rustc
NVPTX target supports compute capability 7.0 (Volta) and newer; older GPUs
can run the CUDA reference but not this module.

Not a member of the main Cargo workspace, because it is built for another
target with another toolchain. CI builds it on every pull request and checks
that all entry points are present; `python3 -m tools.check.kernels` then checks
that the PTX has no atomic instructions and no fused or approximate f64
arithmetic (R10). The one exception is `radiation_transport`: its tallies
are whole numbers of quanta added with 64-bit integer atomics, which give
the same sum in any order (D269); floating-point atomics stay
forbidden.
