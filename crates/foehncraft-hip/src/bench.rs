//! AMD GPU backends of gate G1 (feature `hip`).
//!
//! - `hip-reference`: the hand-written kernels of
//!   `crates/foehncraft-cuda/kernels/g1_reference.cu`, compiled at run time
//!   by HIPRTC for the installed GPU (HIP accepts this CUDA C unchanged);
//! - `hip-rust`: the single-source kernel bodies of `foehncraft-kernels`,
//!   compiled by rustc for `amdgcn-amd-amdhsa` (`gpu/ptx-kernels`,
//!   `build.py --amd`) and loaded from the code object.
//!
//! Both modules export the same entry points with the same arguments, so one
//! launch path serves both and the comparison is only the kernel code. The
//! HIP runtime and HIPRTC are loaded dynamically: a build needs no ROCm, a
//! run needs ROCm (Linux) or the HIP SDK (Windows).

use crate::hip::{HipContext, HipFunction, HipSlice, HipStream, LaunchConfig, PushKernelArg};
use anyhow::Context as _;
use foehncraft_bench::backend::Backend;
use foehncraft_bench::workload::{Kernel, Workload};
use std::collections::HashMap;
use std::path::Path;
use std::sync::Arc;

/// The CUDA C reference of the NVIDIA backend: HIP compiles the same source.
const REFERENCE_SRC: &str = include_str!("../../foehncraft-cuda/kernels/g1_reference.cu");

/// Threads per block, as on NVIDIA (four wavefronts of 64 on Instinct,
/// eight of 32 on Radeon).
const BLOCK: u32 = 256;

struct Device {
    owner: HipSlice<u32>,
    neighbour: HipSlice<u32>,
    phi: HipSlice<f64>,
    gamma: HipSlice<f64>,
    mass_flux: HipSlice<f64>,
    cell_ptr: HipSlice<u32>,
    cell_faces: HipSlice<u32>,
    flux: HipSlice<f64>,
    row_ptr: HipSlice<u32>,
    col: HipSlice<u32>,
    val: HipSlice<f64>,
    s_ptr: HipSlice<u32>,
    s_len: HipSlice<u32>,
    s_col: HipSlice<u32>,
    s_val: HipSlice<f64>,
    x: HipSlice<f64>,
    out: HipSlice<f64>,
    n_cells: u32,
    n_faces: u32,
    nnz: u32,
    chunk: u32,
    n_slices: u32,
    stored: u32,
}

/// HIP backend of gate G1.
pub struct HipBackend {
    name: &'static str,
    ctx: Arc<HipContext>,
    stream: Arc<HipStream>,
    functions: HashMap<Kernel, HipFunction>,
    dev: Option<Device>,
}

impl HipBackend {
    /// The hand-written CUDA C reference of G1, compiled by HIPRTC for the
    /// installed GPU (the source uses only what HIP shares with CUDA C).
    pub fn reference(ordinal: usize) -> anyhow::Result<Self> {
        let ctx = HipContext::new(ordinal)
            .context("AMD GPU (are ROCm and the amdgpu driver installed?)")?;
        // no a*b+c contraction: bitwise comparable with the CPU and the
        // Rust code objects (rustc does not contract by default)
        let code = crate::hip::compile(REFERENCE_SRC, "g1_reference.cu", &["-ffp-contract=off"])?;
        let module = ctx
            .load_module(&code)
            .context("loading the HIPRTC code object")?;
        Self::with_module("hip-reference", ctx, module)
    }

    /// The single-source Rust kernels, from the AMD code objects built by
    /// `python3 gpu/ptx-kernels/build.py --amd` (`path`: a `.hsaco` file,
    /// a directory of them, or the PTX default for the default directory).
    pub fn rust(ordinal: usize, path: &Path) -> anyhow::Result<Self> {
        let ctx = HipContext::new(ordinal)
            .context("AMD GPU (are ROCm and the amdgpu driver installed?)")?;
        let (module, _) = crate::hip::load_kernels(&ctx, path)?;
        Self::with_module("hip-rust", ctx, module)
    }

    fn with_module(
        name: &'static str,
        ctx: Arc<HipContext>,
        module: Arc<crate::hip::HipModule>,
    ) -> anyhow::Result<Self> {
        let mut functions = HashMap::new();
        for k in Kernel::ALL {
            functions.insert(
                k,
                module.load_function(k.entry()).with_context(|| k.entry())?,
            );
        }
        let stream = ctx.default_stream();
        Ok(Self {
            name,
            ctx,
            stream,
            functions,
            dev: None,
        })
    }
}

impl Backend for HipBackend {
    fn name(&self) -> &'static str {
        self.name
    }

    fn device(&self) -> String {
        let name = self.ctx.name().unwrap_or_else(|_| "AMD GPU".into());
        let arch = self.ctx.arch();
        let mem = self.ctx.total_mem().unwrap_or(0) as f64 / (1u64 << 30) as f64;
        format!("{name} ({arch}, {mem:.1} GiB)")
    }

    fn setup(&mut self, w: &Workload) -> anyhow::Result<()> {
        let s = &self.stream;
        let m = &w.mesh;
        let max_out = m
            .n_faces()
            .max(m.n_cells)
            .max(w.sell.slice_ptr.len() * w.sell.chunk);
        self.dev = Some(Device {
            owner: s.clone_htod(&m.owner)?,
            neighbour: s.clone_htod(&m.neighbour)?,
            phi: s.clone_htod(&w.phi)?,
            gamma: s.clone_htod(&w.gamma)?,
            mass_flux: s.clone_htod(&w.mass_flux)?,
            cell_ptr: s.clone_htod(&m.cell_ptr)?,
            cell_faces: s.clone_htod(&m.cell_faces)?,
            flux: s.clone_htod(&w.flux)?,
            row_ptr: s.clone_htod(&w.csr.row_ptr)?,
            col: s.clone_htod(&w.csr.col)?,
            val: s.clone_htod(&w.csr.val)?,
            s_ptr: s.clone_htod(&w.sell.slice_ptr)?,
            s_len: s.clone_htod(&w.sell.slice_len)?,
            s_col: s.clone_htod(&w.sell.col)?,
            s_val: s.clone_htod(&w.sell.val)?,
            x: s.clone_htod(&w.x)?,
            out: s.alloc_zeros(max_out)?,
            n_cells: m.n_cells as u32,
            n_faces: m.n_faces() as u32,
            nnz: w.csr.nnz() as u32,
            chunk: w.sell.chunk as u32,
            n_slices: w.sell.slice_ptr.len() as u32,
            stored: w.sell.stored() as u32,
        });
        s.synchronize()?;
        Ok(())
    }

    fn run(&mut self, _w: &Workload, k: Kernel) -> anyhow::Result<f64> {
        let d = self.dev.as_mut().context("setup before run")?;
        let f = &self.functions[&k];
        let n = match k {
            Kernel::FaceFlux => d.n_faces,
            _ => d.n_cells,
        };
        let cfg = LaunchConfig {
            grid_dim: (n.div_ceil(BLOCK), 1, 1),
            block_dim: (BLOCK, 1, 1),
            shared_mem_bytes: 0,
        };
        let start = self.ctx.new_event()?;
        let stop = self.ctx.new_event()?;
        start.record(&self.stream)?;
        let mut b = self.stream.launch_builder(f);
        let n_entries = 2 * d.n_faces;
        match k {
            Kernel::FaceFlux => {
                b.arg(&d.n_faces)
                    .arg(&d.n_cells)
                    .arg(&d.owner)
                    .arg(&d.neighbour);
                b.arg(&d.phi)
                    .arg(&d.gamma)
                    .arg(&d.mass_flux)
                    .arg(&mut d.out);
            }
            Kernel::CellGather => {
                b.arg(&d.n_cells).arg(&n_entries).arg(&d.n_faces);
                b.arg(&d.cell_ptr)
                    .arg(&d.cell_faces)
                    .arg(&d.flux)
                    .arg(&mut d.out);
            }
            Kernel::SpmvCsr => {
                b.arg(&d.n_cells).arg(&d.nnz).arg(&d.row_ptr).arg(&d.col);
                b.arg(&d.val).arg(&d.x).arg(&mut d.out);
            }
            Kernel::SpmvSell => {
                b.arg(&d.n_cells)
                    .arg(&d.chunk)
                    .arg(&d.n_slices)
                    .arg(&d.stored);
                b.arg(&d.s_ptr).arg(&d.s_len).arg(&d.s_col).arg(&d.s_val);
                b.arg(&d.x).arg(&mut d.out);
            }
        }
        // SAFETY: argument lists match the kernel signatures in
        // g1_reference.cu and gpu/ptx-kernels; every array holds the sizes
        // passed with it.
        unsafe { b.launch(cfg) }?;
        stop.record(&self.stream)?;
        stop.synchronize()?;
        Ok(start.elapsed_ms(&stop)? as f64 * 1e-3)
    }

    fn output(&mut self, w: &Workload, k: Kernel) -> anyhow::Result<Vec<f64>> {
        let d = self.dev.as_ref().context("setup before run")?;
        let all = self.stream.clone_dtoh(&d.out)?;
        let n = w.output_len(k);
        if k == Kernel::SpmvSell {
            let mut y = vec![0.0; n];
            for r in 0..n {
                y[w.sell.perm[r] as usize] = all[r];
            }
            return Ok(y);
        }
        Ok(all[..n].to_vec())
    }
}
