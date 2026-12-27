//! The particle solver (step 40, stage S2) on an NVIDIA GPU: the entries
//! `sph_*` of `gpu/ptx-kernels` on arrays that stay in GPU memory for the
//! whole run. The driver, `foehncraft_sph::device`, is the one of the CPU
//! run of the same entries.

use anyhow::{Context as _, Result, ensure};
use cudarc::driver::{
    CudaContext, CudaFunction, CudaSlice, CudaStream, DevicePtr, DeviceRepr, LaunchConfig,
    PushKernelArg,
};
use foehncraft_kernels::entry::Entry;
use foehncraft_kernels::sph_step::NAMES;
use foehncraft_sph::case::Case;
use foehncraft_sph::device::{Buf, Exec, on};
use foehncraft_sph::fill::Start;
use foehncraft_sph::restart::Checkpoint;
use foehncraft_sph::solve::Stepper;
use foehncraft_sph::{Error, codes};
use std::collections::HashMap;
use std::path::Path;
use std::sync::Arc;

/// Threads per block.
const THREADS: u32 = 256;

/// An argument block as a kernel parameter (passed by value).
#[repr(transparent)]
struct Arg<A>(A);
// SAFETY: the argument blocks are #[repr(C)] structs of integers and
// floating-point numbers; the PTX entries take them by value with the same
// layout (one definition in foehncraft-kernels).
unsafe impl<A: Copy> DeviceRepr for Arg<A> {}

/// The GPU executor.
pub struct CudaSph {
    ctx: Arc<CudaContext>,
    stream: Arc<CudaStream>,
    f: HashMap<&'static str, CudaFunction>,
    bufs: Vec<CudaSlice<u8>>,
}

impl CudaSph {
    /// An executor on GPU `ordinal` with the PTX module at `ptx`.
    pub fn new(ordinal: usize, ptx: &Path) -> Result<Self> {
        crate::driver()?;
        ensure!(
            ptx.exists(),
            "PTX module `{}` not found; build it with python3 gpu/ptx-kernels/build.py",
            ptx.display()
        );
        let (ctx, module) = crate::module(ordinal, ptx)?;
        let mut f = HashMap::new();
        for name in NAMES {
            let entry = format!("sph_{name}");
            f.insert(
                name,
                module.load_function(&entry).with_context(|| {
                    format!(
                        "entry point {entry} (rebuild the PTX module with python3 gpu/ptx-kernels/build.py)"
                    )
                })?,
            );
        }
        Ok(Self {
            stream: ctx.default_stream(),
            ctx,
            f,
            bufs: Vec::new(),
        })
    }

    fn run<K: Entry>(&self, n: usize, a: &K::Args) -> Result<()> {
        let f = self
            .f
            .get(K::NAME)
            .with_context(|| format!("no entry point sph_{}", K::NAME))?;
        let n64 = n as u64;
        let arg = Arg(*a);
        let mut l = self.stream.launch_builder(f);
        l.arg(&n64).arg(&arg);
        let cfg = LaunchConfig {
            grid_dim: (u32::try_from(n)?.div_ceil(THREADS).max(1), 1, 1),
            block_dim: (THREADS, 1, 1),
            shared_mem_bytes: 0,
        };
        // SAFETY: sph_<NAME> takes (u64, K::Args); the driver fills the
        // argument block with arrays of this executor sized for n, which
        // live as long as it does.
        unsafe { l.launch(cfg) }?;
        Ok(())
    }
}

fn text(e: impl std::fmt::Display) -> String {
    format!("{e:#}")
}

impl Exec for CudaSph {
    fn device(&self) -> String {
        let name = self.ctx.name().unwrap_or_else(|_| "NVIDIA GPU".into());
        let (ma, mi) = self.ctx.compute_capability().unwrap_or((0, 0));
        format!("{name} (sm_{ma}{mi})")
    }

    fn alloc(&mut self, bytes: usize) -> Result<Buf, String> {
        let b = self
            .stream
            .alloc_zeros::<u8>(bytes.max(1))
            .map_err(|e| format!("{} MB of memory: {e}", bytes >> 20))?;
        let address = b.device_ptr(&self.stream).0;
        self.bufs.push(b);
        Ok(Buf {
            index: self.bufs.len() - 1,
            address,
        })
    }

    fn free(&mut self, b: Buf) -> Result<(), String> {
        // (a dropped array gives its memory back)
        self.bufs[b.index] = self.stream.alloc_zeros::<u8>(1).map_err(text)?;
        Ok(())
    }

    fn upload(&mut self, b: Buf, v: &[u8]) -> Result<(), String> {
        let s = self.stream.clone();
        s.memcpy_htod(v, &mut self.bufs[b.index].slice_mut(..v.len()))
            .map_err(text)
    }

    fn download(&mut self, b: Buf, v: &mut [u8]) -> Result<(), String> {
        let from = self.bufs[b.index].slice(..v.len());
        self.stream.memcpy_dtoh(&from, v).map_err(text)?;
        self.stream.synchronize().map_err(text)
    }

    fn launch<K: Entry>(&mut self, n: usize, a: &K::Args) -> Result<(), String> {
        self.run::<K>(n, a).map_err(text)
    }

    fn sync(&mut self) -> Result<(), String> {
        self.stream.synchronize().map_err(text)
    }
}

/// The solver of a case on GPU 0 (registered as `cuda` by
/// [`crate::register`]).
pub fn create(
    c: &Case,
    start: Start,
    from: Option<Checkpoint>,
    ptx: &Path,
) -> Result<Box<dyn Stepper>, Error> {
    let e = CudaSph::new(0, ptx).map_err(|e| Error::new(codes::DEVICE, text(e)))?;
    on(e, c, start, from)
}
