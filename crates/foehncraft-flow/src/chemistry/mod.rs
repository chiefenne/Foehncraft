//! Gas-phase chemistry (steam furnace stage SF2; the gas-phase slice of
//! the chemistry program D120).
//!
//! - [`mechanism`]: the built-in mechanisms (GRI-Mech 3.0, the global
//!   mechanisms of Westbrook & Dryer 1981 and Jones & Lindstedt 1988) and
//!   the importer of the YAML mechanism format of D103;
//! - [`equilibrium`]: chemical equilibrium by Gibbs minimisation at fixed
//!   T and p or h and p;
//! - [`reactor`]: the 0D constant-pressure adiabatic reactor, run by the
//!   tool `chemistry.reactor` (`foehn chemistry reactor`);
//! - [`compare`]: mechanisms against a reference over a matrix of 0D
//!   reactors (step 35, BFB-2b), run by the tool `chemistry.compare`;
//! - [`flow`]: chemistry in the cells of a flow (`[chemistry]`): laminar
//!   flames (SF2b) and turbulent flames, steady or transient (SF3);
//! - [`edc`]: the turbulence–chemistry interaction of SF3, the eddy
//!   dissipation concept and the eddy dissipation model;
//! - [`device`]: the cells on the CPU threads or on a GPU (PTX entry
//!   `chemistry_react`), the same kernel body.
//!
//! The rates, their analytic Jacobian and the stiff integrator are the
//! kernels of [`foehncraft_kernels::chemistry`], the same code for the
//! cells of a flow (SF2b) and the GPU.

// `!(x > 0.0)` is meant (true for NaN too, so a broken input is refused),
// and `max(..).min(..)` keeps a NaN out where clamp would pass it on.
#![allow(clippy::neg_cmp_op_on_partial_ord, clippy::manual_clamp)]

pub mod compare;
pub mod deflagration;
pub mod detonation;
pub mod device;
pub mod edc;
pub mod equilibrium;
pub mod flamelet;
pub mod flow;
pub mod mechanism;
pub(crate) mod oned;
pub mod premixed;
pub mod reactor;
pub mod table;
pub mod table_flow;

pub use mechanism::Mechanism;

#[cfg(test)]
mod tests;
