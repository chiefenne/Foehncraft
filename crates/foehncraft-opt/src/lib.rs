//! Optimisers for design problems (step 30, T1b, D386): the method of moving
//! asymptotes (MMA, Svanberg 1987) and its globally convergent variant
//! (GCMMA, Svanberg 2002), written from the papers and the note
//! "MMA and GCMMA, versions September 2007" (clean room, D201: no code read).
//!
//! The problem is
//!
//! ```text
//!   minimise   f₀(x) + z + Σ_i (c_i y_i + ½ y_i²)
//!   subject to f_i(x) − y_i ≤ 0   (i = 1..m),   x_min ≤ x ≤ x_max,  y ≥ 0,
//! ```
//!
//! with the elastic variables y_i (a large `c_i` makes a constraint nearly
//! hard, and an infeasible start still has a solution); z is fixed to 0 and
//! a₀ = 1, a_i = 0, the usual choice for design problems. Scale the
//! functions so that f₀ and the f_i are of order one, as `c_i = 1000` assumes.
//!
//! **MMA.** Each iteration replaces every function by a convex separable
//! approximation with moving asymptotes L_j < x_j < U_j,
//! f̃_i(x) = r_i + Σ_j (p_ij / (U_j − x_j) + q_ij / (x_j − L_j)), and solves
//! it through its dual (closed-form x_j(λ), the dual maximised over λ ≥ 0).
//! [`Mma::step`] does one such iteration for a caller that evaluates the
//! functions itself (a topology search that runs a flow solve per design).
//!
//! **GCMMA.** Inner iterations raise a term ρ_i in the approximation until
//! it is conservative (f̃_i(x̂) ≥ f_i(x̂)), which makes the method converge
//! to a KKT point from any start. [`solve`] runs the outer and inner loops
//! for a [`Problem`] whose functions can be evaluated cheaply.
//!
//! The result is deterministic: no threads, a fixed order of every sum.
//!
//! **Several objectives.** [`pareto`] sorts points into fronts (dominance,
//! ranks, crowding distance: Deb et al. 2002) and [`levels`] proposes
//! designs whose parameters take a few levels each (screening one parameter
//! at a time, offspring by tournament, crossover and mutation), for the
//! search over solver settings of `study.settings` (D566).

#![allow(clippy::needless_range_loop)] // numerical loops over several parallel arrays

mod dual;
pub mod levels;
mod mma;
pub mod pareto;

pub use mma::{Method, Mma, Options, Outcome, Problem, solve};
