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

/// What a launch of the reactors integrates: the pressure, the interval
/// and the forcing of the cells (each either one value for all or one per
/// cell), the settings and the cold limit.
#[derive(Debug, Clone, Copy)]
pub struct Launch<'a> {
    /// The pressure (Pa) of every cell when `p_cell` is `None`.
    pub p: f64,
    /// The pressure of each cell (Pa): the all-speed form (step 33, stage
    /// AS7), whose density follows the local pressure.
    pub p_cell: Option<&'a [f64]>,
    /// The time step (s) of every cell when `dt_cell` is `None`.
    pub dt: f64,
    /// The interval of each cell (s): the residence time of the fine
    /// structures of the eddy dissipation concept (SF3).
    pub dt_cell: Option<&'a [f64]>,
    /// A constant rate added to the reactor of each cell, species + 1
    /// values per cell, cell-major: the balanced splitting of a laminar
    /// flame (D438).
    pub forcing: Option<&'a [f64]>,
    /// Cells colder than this (K) do not react.
    pub min_temperature: f64,
    /// The integrator settings.
    pub set: Settings,
}

impl<'a> Launch<'a> {
    /// Every cell at `p` over `dt`, alone.
    pub fn new(p: f64, dt: f64, min_temperature: f64, set: &Settings) -> Self {
        Self {
            p,
            p_cell: None,
            dt,
            dt_cell: None,
            forcing: None,
            min_temperature,
            set: *set,
        }
    }

    /// The pressure of cell `c`.
    fn p_of(&self, c: usize) -> f64 {
        self.p_cell
            .map_or(self.p, |pc| pc.get(c).copied().unwrap_or(f64::NAN))
    }
}

/// A device that integrates the reactors of many cells over one time step.
pub trait Device: Send {
    /// Name of the device (`cuda`).
    fn name(&self) -> &str;

    /// Integrates every cell of `state` (species + 1 values per cell: the
    /// mass fractions, then the temperature) as `l` says, with the
    /// mechanism the device was created with; writes the statistics of
    /// each cell into `stats`. The CPU threads ([`react_cpu_launch`]) give
    /// the same bits.
    fn react(&mut self, l: &Launch<'_>, state: &mut [f64], stats: &mut [Stats]) -> Result<()>;
}

/// The sizes of the per-cell arrays of `l` against `cells` cells of `nz`
/// values (the GPU backends check before a launch).
pub fn check_launch(l: &Launch<'_>, nz: usize, state: &[f64], cells: usize) -> Result<()> {
    anyhow::ensure!(
        state.len() == cells * nz,
        "chemistry launch: {} states for {cells} cells of {nz} values",
        state.len()
    );
    for (what, len, want) in [
        ("intervals", l.dt_cell.map(<[f64]>::len), cells),
        ("pressures", l.p_cell.map(<[f64]>::len), cells),
        ("forcing values", l.forcing.map(<[f64]>::len), cells * nz),
    ] {
        if let Some(len) = len {
            anyhow::ensure!(
                len == want,
                "chemistry launch: {len} {what} for {cells} cells (want {want})"
            );
        }
    }
    Ok(())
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
/// same bits), as `l` says; the one kernel body of the GPU entry
/// `chemistry_react`.
pub fn react_cpu_launch(
    prog: &Program<'_>,
    l: &Launch<'_>,
    state: &mut [f64],
    stats: &mut [Stats],
) {
    let n = prog.n();
    let nz = n + 1;
    state
        .par_chunks_mut(nz)
        .zip(stats.par_iter_mut())
        .enumerate()
        .for_each_init(
            || vec![0.0; kc::work_len(n)],
            |work, (c, (z, st))| {
                let d = l.dt_cell.map_or(l.dt, |d| d[c]);
                let f = l.forcing.map(|f| &f[c * nz..(c + 1) * nz]);
                *st = kc::react_cell_forced(
                    prog,
                    l.p_of(c),
                    z,
                    d,
                    &l.set,
                    l.min_temperature,
                    f,
                    work,
                );
            },
        );
}

/// The CPU threads, every cell at `p`; `dt_cell` as in [`Launch`].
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
    let l = Launch {
        dt_cell,
        ..Launch::new(p, dt, min_temperature, set)
    };
    react_cpu_launch(prog, &l, state, stats);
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
    let l = Launch {
        p_cell: Some(p_cell),
        dt_cell,
        ..Launch::new(f64::NAN, dt, min_temperature, set)
    };
    react_cpu_launch(prog, &l, state, stats);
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
    let l = Launch {
        forcing: Some(forcing),
        ..Launch::new(p, dt, min_temperature, set)
    };
    react_cpu_launch(prog, &l, state, stats);
}
