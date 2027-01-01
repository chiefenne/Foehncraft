//! Smoothed particle hydrodynamics (step 40, L56): a weakly compressible
//! liquid as particles, without a mesh, for splashing liquids around moving
//! walls.
//!
//! - [`case`]: the case file;
//! - [`shape`]: boxes, spheres, cylinders and STL surfaces as signed
//!   distances;
//! - [`fill`]: the particles at the start: a lattice, or packed onto the
//!   shapes;
//! - [`nozzle`]: liquid that comes in through openings;
//! - [`rheology`]: viscosity laws, shared with the finite volumes;
//! - [`adapt`]: particles of several sizes, split and merged;
//! - [`grid`]: the search cells;
//! - [`solve`]: the time steps on the CPU threads, in f64 or f32;
//! - `friction`: the implicit viscous step and the viscosity laws;
//! - [`slip`]: thick liquids that slide along walls;
//! - [`device`]: the time steps on a GPU;
//! - [`couple`]: the liquid in a flow that another solver computes;
//! - [`detail`]: the loads on the walls in shares, the wetted walls, the
//!   empty spaces and the angular momentum of the liquid;
//! - [`output`]: the particle files.
//!
//! The pair sums are `foehncraft_kernels::sph`, one source for the CPU and
//! the GPU.
pub mod adapt;
pub mod case;
pub mod couple;
pub mod detail;
pub mod device;
pub mod fill;
mod friction;
pub mod grid;
pub mod heat;
pub mod nozzle;
pub mod output;
pub mod restart;
pub mod rheology;
pub mod shape;
pub mod slip;
pub mod solve;

/// The diagnostic codes of the SPH solver (registered with the other codes
/// in `foehncraft_flow::diag`, D78).
pub mod codes {
    /// An SPH case that is not valid.
    pub const CASE: &str = "SPH001";
    /// A start without liquid, or with more particles than fit.
    pub const FILL: &str = "SPH002";
    /// The run diverged.
    pub const DIVERGED: &str = "SPH003";
    /// Particles left the domain (warning).
    pub const LOST: &str = "SPH004";
    /// The GPU of a run is missing or failed.
    pub const DEVICE: &str = "SPH005";
    /// A restart file that cannot be read or belongs to another case.
    pub const RESTART: &str = "SPH006";
    /// A coupling with a flow that the particles do not do.
    pub const COUPLING: &str = "SPH007";
    /// A wall slip that is not valid, or beside what it does not go with.
    pub const SLIP: &str = "SPH008";
    /// A viscosity law that is not valid.
    pub const RHEOLOGY: &str = "RHE001";
}

/// An error with its diagnostic code ([`codes`]).
#[derive(Debug, Clone, PartialEq)]
pub struct Error {
    /// Diagnostic code.
    pub code: &'static str,
    /// What went wrong, for a person.
    pub message: String,
}

impl Error {
    /// A new error.
    pub fn new(code: &'static str, message: impl Into<String>) -> Self {
        Self {
            code,
            message: message.into(),
        }
    }
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}: {}", self.code, self.message)
    }
}

impl std::error::Error for Error {}
