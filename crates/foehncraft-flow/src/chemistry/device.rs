//! Devices that integrate the chemistry of the cells (SF2b): the GPU
//! backend registered by `foehncraft_cuda::register` (PTX entry
//! `chemistry_react`), and the CPU threads. Both run the one kernel body
//! [`react_cell`](foehncraft_kernels::chemistry::react_cell) per cell, with
//! the operations in the same order, so the GPU gives bitwise the states of
//! the CPU (D31).

use anyhow::Result;
use foehncraft_kernels::chemistry::{self as kc, Program, Settings, Stats};
use rayon::prelude::*;
use std::path::Path;

/// A device that integrates the reactors of many cells over one time step.
pub trait Device: Send {
    /// Name of the device (`cuda`).
    fn name(&self) -> &str;

    /// Integrates every cell of `state` (species + 1 values per cell: the
    /// mass fractions, then the temperature) at the pressure `p` over `dt`
    /// (or over its own interval `dt_cell[c]`, the residence time of the
    /// fine structures of the eddy dissipation concept, SF3) with the
    /// mechanism the device was created with; writes the statistics of
    /// each cell into `stats`.
    #[allow(clippy::too_many_arguments)]
    fn react(
        &mut self,
        p: f64,
        dt: f64,
        dt_cell: Option<&[f64]>,
        min_temperature: f64,
        set: &Settings,
        state: &mut [f64],
        stats: &mut [Stats],
    ) -> Result<()>;
}

/// Builds a GPU device for a mechanism on device `ordinal` from the kernel
/// module (for CUDA the PTX file of `gpu/ptx-kernels/build.py`).
pub type GpuFactory = fn(&Program<'_>, usize, &Path) -> Result<Box<dyn Device>>;

static GPU: std::sync::Mutex<Vec<(&'static str, GpuFactory)>> = std::sync::Mutex::new(Vec::new());

/// Registers a GPU backend of this build under `name` (`cuda`, `hip`);
/// called once per vendor by `foehncraft_cuda::register` and
/// `foehncraft_hip::register`. A second registration of a name is ignored.
pub fn register_gpu(name: &'static str, f: GpuFactory) {
    let mut g = GPU.lock().unwrap_or_else(|e| e.into_inner());
    if !g.iter().any(|(n, _)| *n == name) {
        g.push((name, f));
    }
}

/// The name of the first registered GPU backend, if any.
pub fn gpu_backend() -> Option<&'static str> {
    GPU.lock()
        .unwrap_or_else(|e| e.into_inner())
        .first()
        .map(|g| g.0)
}

/// Creates the GPU device `name` for the mechanism `prog`.
pub fn create_gpu(
    name: &str,
    prog: &Program<'_>,
    ordinal: usize,
    ptx: &Path,
) -> Result<Box<dyn Device>> {
    let f = GPU
        .lock()
        .unwrap_or_else(|e| e.into_inner())
        .iter()
        .find(|g| g.0 == name)
        .map(|g| g.1);
    match f {
        Some(f) => f(prog, ordinal, ptx),
        None => anyhow::bail!(
            "this build has no `{name}` backend for the chemistry; build with `--features {name}`"
        ),
    }
}

/// The CPU threads: each cell on its own (any number of threads gives the
/// same bits); `dt_cell` as in [`Device::react`].
#[allow(clippy::too_many_arguments)]
pub fn react_cpu(
    prog: &Program<'_>,
    p: f64,
    dt: f64,
    dt_cell: Option<&[f64]>,
    min_temperature: f64,
    set: &Settings,
    state: &mut [f64],
    stats: &mut [Stats],
) {
    react_cells(prog, |_| p, dt, dt_cell, min_temperature, set, state, stats);
}

/// [`react_cpu`] with the pressure `p_cell[c]` (Pa) of each cell: the
/// all-speed form (step 33, stage AS7), whose density follows the local
/// pressure, integrates every cell at its own pressure.
#[allow(clippy::too_many_arguments)]
pub fn react_cpu_at(
    prog: &Program<'_>,
    p_cell: &[f64],
    dt: f64,
    dt_cell: Option<&[f64]>,
    min_temperature: f64,
    set: &Settings,
    state: &mut [f64],
    stats: &mut [Stats],
) {
    react_cells(
        prog,
        |c| p_cell.get(c).copied().unwrap_or(f64::NAN),
        dt,
        dt_cell,
        min_temperature,
        set,
        state,
        stats,
    );
}

/// The cells on the CPU threads with the pressure `p(c)` of cell `c`.
#[allow(clippy::too_many_arguments)]
fn react_cells(
    prog: &Program<'_>,
    p: impl Fn(usize) -> f64 + Sync,
    dt: f64,
    dt_cell: Option<&[f64]>,
    min_temperature: f64,
    set: &Settings,
    state: &mut [f64],
    stats: &mut [Stats],
) {
    let n = prog.n();
    state
        .par_chunks_mut(n + 1)
        .zip(stats.par_iter_mut())
        .enumerate()
        .for_each_init(
            || vec![0.0; kc::work_len(n)],
            |work, (c, (z, st))| {
                let d = dt_cell.map_or(dt, |d| d[c]);
                *st = kc::react_cell(prog, p(c), z, d, set, min_temperature, work);
            },
        );
}

/// The CPU threads with a constant forcing per cell (balanced splitting):
/// cell `c` integrates dz/dt = R(z) + `forcing[c]` (species + 1 values per
/// cell, cell-major) over `dt`.
#[allow(clippy::too_many_arguments)]
pub fn react_cpu_forced(
    prog: &Program<'_>,
    p: f64,
    dt: f64,
    min_temperature: f64,
    set: &Settings,
    forcing: &[f64],
    state: &mut [f64],
    stats: &mut [Stats],
) {
    let n = prog.n();
    state
        .par_chunks_mut(n + 1)
        .zip(forcing.par_chunks(n + 1))
        .zip(stats.par_iter_mut())
        .for_each_init(
            || vec![0.0; kc::work_len(n)],
            |work, ((z, f), st)| {
                *st = kc::react_cell_forced(prog, p, z, dt, set, min_temperature, Some(f), work);
            },
        );
}
