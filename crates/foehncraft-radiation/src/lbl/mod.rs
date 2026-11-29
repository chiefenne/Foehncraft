//! The line-by-line reference of the spectral gas radiation (RA3): an
//! offline tool, not part of a flow run.
//!
//! - [`hitran`]: line lists in the 160-character format of HITRAN and
//!   HITEMP, partition sums, the temperature scaling of the intensities;
//! - [`voigt`]: the Faddeeva function and the Voigt profile;
//! - [`spectrum`]: absorption coefficients on a fine wavenumber grid, line
//!   by line, and the Planck function;
//! - [`slab`]: the exact line-by-line slab between black walls and the
//!   spectral Monte Carlo slab;
//! - [`boxmc`]: spectral Monte Carlo in boxes of cells;
//! - [`synthetic`]: open synthetic line lists in the HITRAN format and the
//!   exact band results they are checked against (Elsasser band,
//!   Ladenburg–Reiche equivalent width).
//!
//! These spectral results are the reference of the WSGG (RA2) and FSCK and
//! SLW (RA4) models, and the generator of our own tables (D368: own tool
//! from HITEMP, plus the published sets). Results computed from a
//! spectroscopic database are the accepted class of reference of D201;
//! the database itself stays out of the repository.

pub mod boxmc;
pub mod hitran;
pub mod kdist;
pub mod slab;
pub mod spectrum;
pub mod synthetic;
pub mod table;
pub mod voigt;
pub mod wsgg_fit;

/// `1 − e^{−τ}`, accurate for small τ.
#[inline]
pub(crate) fn absorbed(tau: f64) -> f64 {
    foehncraft_kernels::radiation::absorbed_fraction(tau)
}
