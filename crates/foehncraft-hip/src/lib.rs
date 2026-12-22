//! AMD GPU backends of Foehncraft (feature `hip`, L16). This is the only
//! crate with HIP calls (D60, checked in CI by `tools/check/backend.py`):
//! the solver crates use the vendor-neutral interfaces
//! (`foehncraft_fv::backend::Backend`, `foehncraft_flow::device::kernel::Exec`,
//! `foehncraft_bench::backend::Backend`) and find the GPU backends through the
//! factories that [`register`] installs under the name `hip`, next to `cuda`.
//!
//! The kernels are the same Rust bodies as on NVIDIA and on the CPU,
//! compiled by rustc for `amdgcn-amd-amdhsa` (`python3 gpu/ptx-kernels/build.py
//! --amd`): one code object per GPU family (Instinct MI200 `gfx90a`, MI300
//! `gfx942`, MI350 `gfx950`; Radeon RX 6000, 7000 and 9000 through the
//! generic targets `gfx10-3-generic`, `gfx11-generic`, `gfx12-generic`).
//! The backend loads the first one the GPU accepts. The host code mirrors
//! `foehncraft-cuda` module for module on a small binding of the HIP runtime
//! (`hip`), loaded at run time.
//!
//! - `flow`: the executor of the flow loop (entries `flow_*`);
//! - `fv`: the scalar operators, Krylov vector operations and AMG V-cycle
//!   (entries `fv_*`, `blas_*`, `amg_*`);
//! - `radiation`: the transport of the radiation bundles
//!   (`radiation_transport`);
//! - `steam`: water and steam states of IAPWS-IF97 (`steam_state`);
//! - `chemistry`: the gas-phase chemistry of the cells (`chemistry_react`);
//! - `motion`: the geometry of a moving mesh (`motion_nodes`,
//!   `motion_faces`, `motion_cells`, engine stage EN0);
//! - `sph`: the steps of the particle solver (entries `sph_*`, step 40);
//! - `bench`: the G1 benchmark backends `hip-reference` (the CUDA C
//!   reference compiled by HIPRTC) and `hip-rust` (`g1_*`).
// D202: a named unsafe module (tools/check/unsafe_modules.py);
// every unsafe block has a `// SAFETY:` comment.
#![allow(unsafe_code)]

#[cfg(feature = "hip")]
pub mod bench;
#[cfg(feature = "hip")]
pub mod chemistry;
#[cfg(feature = "hip")]
pub mod flow;
#[cfg(feature = "hip")]
pub mod fv;
#[cfg(feature = "hip")]
pub mod hip;
#[cfg(feature = "hip")]
pub mod motion;
#[cfg(feature = "hip")]
pub mod radiation;
#[cfg(feature = "hip")]
pub mod sph;
#[cfg(feature = "hip")]
pub mod steam;

/// Fails with a clear message when the HIP runtime library is missing.
#[cfg(feature = "hip")]
pub(crate) fn driver() -> anyhow::Result<()> {
    anyhow::ensure!(
        hip::present(),
        "the hip backend needs an AMD GPU with ROCm (Linux) or the HIP SDK \
         (Windows); libamdhip64 was not found"
    );
    Ok(())
}

/// Registers the AMD GPU backends of this build with the solver crates
/// (`hip` for the flow loop, the scalar operators, the radiation and the
/// chemistry, `hip-reference` and `hip-rust` for G1). Without the `hip`
/// feature it does nothing. Call it once at start-up, before any case is
/// run.
pub fn register() {
    #[cfg(feature = "hip")]
    {
        foehncraft_fv::backend::register_gpu("hip", |d, ordinal, code| {
            driver()?;
            Ok(Box::new(fv::HipBackend::new(d, ordinal, code)?))
        });
        foehncraft_flow::device::register_gpu("hip", flow::create);
        foehncraft_radiation::register_gpu("hip", |m, ordinal, code| {
            driver()?;
            Ok(Box::new(radiation::HipRadiation::new(m, ordinal, code)?))
        });
        foehncraft_flow::chemistry::device::register_gpu("hip", |prog, ordinal, code| {
            driver()?;
            Ok(Box::new(chemistry::HipChemistry::new(prog, ordinal, code)?))
        });
        foehncraft_flow::motion_device::register_gpu("hip", |setup, ordinal, code| {
            driver()?;
            Ok(Box::new(motion::HipMotion::new(setup, ordinal, code)?))
        });
        foehncraft_sph::device::register_gpu("hip", sph::create);
        foehncraft_bench::backend::register_gpu(&["hip-reference", "hip-rust"], |name, o| {
            driver()?;
            Ok(Box::new(match name {
                "hip-reference" => bench::HipBackend::reference(o.device)?,
                _ => bench::HipBackend::rust(o.device, &o.rust_ptx)?,
            }))
        });
    }
}

/// True when this build has the AMD GPU backends.
pub const AVAILABLE: bool = cfg!(feature = "hip");
