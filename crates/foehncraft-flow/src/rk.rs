//! The explicit Runge–Kutta step of the momentum equation (step 37, LES7,
//! D483): `[time] scheme = "rk3"`.
//!
//! The three-stage, third-order strong-stability-preserving scheme of Shu
//! & Osher (1988) in its Butcher form, with the projection of every stage
//! (the stage velocity and the face fluxes are made divergence free by the
//! pressure of that stage, as in the explicit projection methods of
//! Sanderse & Koren 2012):
//!
//! ```text
//! u⁽²⁾   = uⁿ + Δt R₁                      (c = 1)
//! u⁽³⁾   = uⁿ + Δt (R₁ + R₂)/4             (c = 1/2)
//! uⁿ⁺¹   = uⁿ + Δt (R₁ + R₂ + 4 R₃)/6      (c = 1)
//! ```
//!
//! with R_j = −A(u_j) u_j/ρV, the convection and diffusion of stage j with
//! its own face fluxes and subgrid viscosity. Each stage solves
//! ρV (u − uⁿ)/(c Δt) = Σ (a_sj/c) A_j u_j − V ∇p with the PISO correctors:
//! the momentum matrix is the time term alone (θ = 0), so the pressure of
//! the stage is the projection, and the pressure of the last stage is
//! pⁿ⁺¹. Passive scalars, energy and the turbulence-free scalar equations
//! take one backward-difference step after the last stage with its fluxes.
//!
//! The time step is limited by the convective Courant number (about 1.7
//! (√3) for central convection on the imaginary axis) and by the
//! diffusion number ν Δt/Δx² (about 0.6 in one direction, 0.2 on a cube
//! mesh in 3D); `adaptive = true` with `max_cfl` keeps the first.

use anyhow::Result;

use crate::case::FlowCase;
use crate::diag::{self, Diagnostic};

/// The Butcher rows of the stage solves: the weights of R₁, R₂, R₃ and
/// the stage's c = Σ a_sj.
pub const ROWS: [([f64; 3], f64); 3] = [
    ([1.0, 0.0, 0.0], 1.0),
    ([0.25, 0.25, 0.0], 0.5),
    ([1.0 / 6.0, 1.0 / 6.0, 2.0 / 3.0], 1.0),
];

fn bad(key: &str, msg: impl Into<String>) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::LES_TIME, msg).key(key))
}

/// What the explicit step refuses (LES003), if anything.
fn refused(case: &FlowCase) -> Option<&'static str> {
    if !case.turbulence.is_laminar() {
        return Some("a turbulence model (the explicit step is for large-eddy and laminar runs)");
    }
    if !case.regions.is_empty() {
        return Some("regions");
    }
    if !case.vof.is_empty() || !case.two_fluid.is_empty() {
        return Some("a multiphase model");
    }
    if crate::compressible::wanted(case) || crate::density::wanted(case) {
        return Some("a variable density or the all-speed form");
    }
    if crate::spray::parcels(case) || case.fog.is_some() {
        return Some("sprays or fog");
    }
    if case.mesh_motion.is_some() || case.engine.is_some() || !case.sliding.is_empty() {
        return Some("a moving mesh");
    }
    if !case.mrf.is_empty() {
        return Some("rotating frames");
    }
    if !case.immersed.is_empty() {
        return Some("immersed bodies");
    }
    if case.boundary.values().any(|b| b.is_convective_outlet()) {
        return Some("convective outlets");
    }
    if case.solver.algorithm(true) != crate::simplec::Algorithm::Piso {
        return Some("an algorithm other than `piso`");
    }
    None
}

/// Checks `scheme = "rk3"` of a flow case without its mesh.
pub fn validate(case: &FlowCase) -> Result<()> {
    let Some(t) = &case.time else {
        return Ok(());
    };
    if t.scheme != crate::transient::TimeScheme::Rk3 {
        return Ok(());
    }
    if let Some(what) = refused(case) {
        return Err(bad(
            "time.scheme",
            format!("scheme = \"rk3\" does not work with {what} yet"),
        ));
    }
    if t.error_tolerance.is_some() {
        return Err(bad(
            "time.error_tolerance",
            "the error estimate is that of the backward differences: leave it out with rk3",
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::ROWS;

    /// The order conditions of a third-order scheme: Σb = 1, Σb c = 1/2,
    /// Σb c² = 1/3, Σ b_i a_ij c_j = 1/6.
    #[test]
    fn the_butcher_table_is_third_order() {
        let c = [0.0, ROWS[0].1, ROWS[1].1];
        let b = ROWS[2].0;
        let a = [[0.0; 3], ROWS[0].0, ROWS[1].0];
        let s1: f64 = b.iter().sum();
        let s2: f64 = (0..3).map(|i| b[i] * c[i]).sum();
        let s3: f64 = (0..3).map(|i| b[i] * c[i] * c[i]).sum();
        let s4: f64 = (0..3)
            .map(|i| b[i] * (0..3).map(|j| a[i][j] * c[j]).sum::<f64>())
            .sum();
        for (s, e) in [(s1, 1.0), (s2, 0.5), (s3, 1.0 / 3.0), (s4, 1.0 / 6.0)] {
            assert!((s - e).abs() < 1e-15, "{s} against {e}");
        }
        for (row, ci) in ROWS.iter().zip([1.0, 0.5, 1.0]) {
            assert!((row.0.iter().sum::<f64>() - ci).abs() < 1e-15);
            assert_eq!(row.1, ci);
        }
    }
}
