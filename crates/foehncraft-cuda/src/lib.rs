//! NVIDIA GPU backends of Foehncraft (feature `cuda`). This is the only crate
//! with CUDA types, calls or sources (D60, checked in CI by
//! `tools/check/backend.py`): the solver crates use the vendor-neutral
//! interfaces (`foehncraft_fv::backend::Backend`,
//! `foehncraft_flow::device::kernel::Exec`, `foehncraft_bench::backend::Backend`)
//! and find the GPU backends through the factories that [`register`]
//! installs. A backend for another vendor is another crate of this kind.
//!
//! - `flow`: the executor of the flow loop (entries `flow_*`);
//! - `fv`: the scalar operators, Krylov vector operations and AMG V-cycle
//!   (entries `fv_*`, `blas_*`, `amg_*`);
//! - `radiation`: the transport of the radiation bundles (entry
//!   `radiation_transport`, step 29);
//! - `steam`: water and steam states of IAPWS-IF97 (entry `steam_state`,
//!   stage SF7a);
//! - `chemistry`: the gas-phase chemistry of the cells (entry
//!   `chemistry_react`, SF2b);
//! - `motion`: the geometry of a moving mesh (entries `motion_nodes`,
//!   `motion_faces`, `motion_cells`, engine stage EN0);
//! - `sph`: the steps of the particle solver (entries `sph_*`, step 40);
//! - `bench`: the G1 benchmark backends `cuda-reference` (hand-written
//!   CUDA C, `kernels/g1_reference.cu`) and `cuda-rust` (`g1_*`).
//!
//! All PTX entries come from `gpu/ptx-kernels`, built with
//! `python3 gpu/ptx-kernels/build.py` (nightly Rust, sm_70 and newer).
// D202: a named unsafe module (tools/check/unsafe_modules.py);
// every unsafe block has a `// SAFETY:` comment.
#![allow(unsafe_code)]

#[cfg(feature = "cuda")]
pub mod bench;
#[cfg(feature = "cuda")]
pub mod chemistry;
#[cfg(feature = "cuda")]
pub mod flow;
#[cfg(feature = "cuda")]
pub mod fv;
#[cfg(feature = "cuda")]
pub mod motion;
#[cfg(feature = "cuda")]
pub mod radiation;
#[cfg(feature = "cuda")]
pub mod sph;
#[cfg(feature = "cuda")]
pub mod steam;

/// Fails with a clear message when the NVIDIA driver library is missing
/// (the bindings would panic on first use).
#[cfg(feature = "cuda")]
pub(crate) fn driver() -> anyhow::Result<()> {
    // SAFETY: only tries to open the shared library.
    let present = unsafe { cudarc::driver::sys::is_culib_present() };
    anyhow::ensure!(
        present,
        "the cuda backend needs an NVIDIA GPU and its driver (libcuda was not found)"
    );
    Ok(())
}

/// The context of GPU `ordinal` and the PTX module at `ptx`, loaded once
/// per process (GPU plan G3): a backend made again, as the flow device of a
/// moving mesh in every step, takes the loaded module instead of reading
/// and JIT-compiling the PTX file again. The context is the primary context
/// of the GPU, which every `CudaContext::new` of the process shares
/// anyway. A PTX file rebuilt while the process runs (other size or time)
/// is loaded anew.
#[cfg(feature = "cuda")]
pub(crate) fn module(
    ordinal: usize,
    ptx: &std::path::Path,
) -> anyhow::Result<(
    std::sync::Arc<cudarc::driver::CudaContext>,
    std::sync::Arc<cudarc::driver::CudaModule>,
)> {
    use anyhow::Context as _;
    use std::sync::{Arc, Mutex};
    type Loaded = (
        (
            usize,
            std::path::PathBuf,
            u64,
            Option<std::time::SystemTime>,
        ),
        Arc<cudarc::driver::CudaContext>,
        Arc<cudarc::driver::CudaModule>,
    );
    static LOADED: Mutex<Vec<Loaded>> = Mutex::new(Vec::new());
    let meta = std::fs::metadata(ptx).with_context(|| format!("PTX module `{}`", ptx.display()))?;
    let key = (
        ordinal,
        ptx.canonicalize().unwrap_or_else(|_| ptx.to_path_buf()),
        meta.len(),
        meta.modified().ok(),
    );
    let mut loaded = LOADED.lock().unwrap_or_else(|e| e.into_inner());
    if let Some((_, ctx, module)) = loaded.iter().find(|l| l.0 == key) {
        return Ok((ctx.clone(), module.clone()));
    }
    let ctx = cudarc::driver::CudaContext::new(ordinal)
        .context("CUDA device (is the NVIDIA driver installed?)")?;
    let module = ctx
        .load_module(cudarc::nvrtc::Ptx::from_src(std::fs::read_to_string(ptx)?))
        .context("loading the PTX module")?;
    // (a rebuilt file replaces the module of the old one)
    loaded.retain(|l| (l.0.0, &l.0.1) != (key.0, &key.1));
    loaded.push((key, ctx.clone(), module.clone()));
    Ok((ctx, module))
}

/// Registers the GPU backends of this build with the solver crates (`cuda`
/// for the flow loop, the scalar operators, the radiation and the
/// chemistry, `cuda-reference` and `cuda-rust` for G1). Without the `cuda`
/// feature it does nothing. Call it once at start-up, before any case is
/// run.
pub fn register() {
    #[cfg(feature = "cuda")]
    {
        foehncraft_fv::backend::register_gpu("cuda", |d, ordinal, ptx| {
            driver()?;
            Ok(Box::new(fv::CudaBackend::new(d, ordinal, ptx)?))
        });
        foehncraft_flow::device::register_gpu("cuda", flow::create);
        foehncraft_radiation::register_gpu("cuda", |m, ordinal, ptx| {
            driver()?;
            Ok(Box::new(radiation::CudaRadiation::new(m, ordinal, ptx)?))
        });
        foehncraft_flow::chemistry::device::register_gpu("cuda", |prog, ordinal, ptx| {
            driver()?;
            Ok(Box::new(chemistry::CudaChemistry::new(prog, ordinal, ptx)?))
        });
        foehncraft_flow::motion_device::register_gpu("cuda", |setup, ordinal, ptx| {
            driver()?;
            Ok(Box::new(motion::CudaMotion::new(setup, ordinal, ptx)?))
        });
        foehncraft_sph::device::register_gpu("cuda", sph::create);
        foehncraft_bench::backend::register_gpu(&["cuda-reference", "cuda-rust"], |name, o| {
            driver()?;
            Ok(Box::new(match name {
                "cuda-reference" => bench::CudaBackend::reference(o.device)?,
                _ => bench::CudaBackend::rust(o.device, &o.rust_ptx)?,
            }))
        });
    }
}

/// True when this build has the GPU backends.
pub const AVAILABLE: bool = cfg!(feature = "cuda");
