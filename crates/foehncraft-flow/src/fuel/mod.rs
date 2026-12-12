//! Solid fuels (step 35, BFB-0 to BFB-10).
//!
//! - [`surrogate`]: a solid fuel as an equivalent gas over the species of
//!   a mechanism, closing the elements and the heating value (BFB-2a,
//!   D464), and the gas stream at the surface of a fluidized bed with a
//!   preset bed temperature (D463). Run by the tool `fuel.surrogate`
//!   (`foehn fuel surrogate`); the bed model of BFB-6 calls the same code.
//! - [`particle`]: one converting solid fuel particle in a frozen gas
//!   (BFB-5, D462) on the shared kernel `foehncraft_kernels::solid_fuel`:
//!   drying, devolatilisation, char oxidation and gasification, with the
//!   closures of mass, elements and energy. Run by the tool
//!   `fuel.particle` (`foehn fuel particle`).
//! - [`bed`]: the reduced fluidized bed (BFB-6a, D463): a 0D bed at a
//!   preset temperature whose share of volatiles burnt in it closes its
//!   energy balance against radiation, tubes and walls. Run by the tool
//!   `fuel.bed` (`foehn fuel bed`) and coupled to the freeboard of a flow
//!   case by `[bed]` ([`crate::bed`]).

// `!(x > 0.0)` is meant (true for NaN too, so a broken input is refused).
#![allow(clippy::neg_cmp_op_on_partial_ord)]

pub mod bed;
pub mod particle;
pub mod surrogate;
