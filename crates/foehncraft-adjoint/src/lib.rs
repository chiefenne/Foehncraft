//! The discrete adjoint of the steady flow solver (L17 stage A1,
//! docs/requirements/step27-adjoint-solver.md, decisions D220–D223).
//!
//! A converged steady run satisfies R(q; x) = 0 with the state
//! q = (u, p, ṁ) and the inputs x (boundary values, properties, cell
//! fields). For an objective J(q; x) the adjoint state λ solves
//!
//! ```text
//! (∂R/∂q)ᵀ λ = −(∂J/∂q)ᵀ,      dJ/dx = ∂J/∂x + λᵀ ∂R/∂x,
//! ```
//!
//! one linear system for the derivative by every input at once.
//!
//! - [`model`]: R as **one function generic over the number type**, built
//!   from the solver's own kernel bodies ([`foehncraft_kernels::local`]):
//!   plain numbers, dual numbers (the tangent product), complex numbers
//!   (the complex-step check).
//! - [`reverse`]: λ ↦ (∂R/∂q)ᵀ λ and (∂R/∂x)ᵀ λ in one reverse sweep, from
//!   small dense Jacobian blocks of each face made by dual numbers and
//!   gathered over the inverse stencil (D221), so the numbers do not depend
//!   on the number of threads (D31).
//! - [`objective`]: sums over faces and cells and their derivatives, the
//!   right-hand sides.
//! - [`precondition`] and [`krylov`]: FGMRES with a SIMPLE step or its
//!   transpose as the preconditioner.
//! - [`solve`]: the adjoint and the tangent system, Newton's method in real
//!   and in complex numbers.
//!
//! The crate does not know the solver that made the state: it sits below
//! `foehncraft-flow`, which builds the [`model::Model`] from a run.

pub mod krylov;
pub mod model;
pub mod objective;
pub mod precondition;
pub mod reverse;
pub mod solve;
