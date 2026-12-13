//! The Runge–Kutta steps of the momentum equation (step 37, LES7, D483):
//! `[time] scheme = "rk3"` (explicit) and `"rk3-imex"` (explicit
//! convection, implicit diffusion).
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
//!
//! `scheme = "rk3-imex"` lifts the diffusion limit, which rules the step
//! on wall-resolved meshes (Δy⁺ ≈ 1 at the wall): the convection C u
//! takes the explicit third-order scheme of Wray (the low-storage RK3 of
//! Spalart, Moser & Rogers, J. Comput. Phys. 96, 297 (1991)), the
//! diffusion D u (molecular and subgrid stress) their implicit
//! coefficients α_k, β_k, written here in Butcher form so that every
//! stage starts from uⁿ as the explicit step does:
//!
//! ```text
//! Y_{s+1} = uⁿ − Δt/ρV [ Σ_{j≤s} a^E_sj C_j + Σ_{j≤s+1} a^I_sj D_j ] − Δt ∇p
//! a^E: 8/15 | 1/4, 5/12 | 1/4, 0, 3/4                (c = 8/15, 2/3, 1)
//! a^I: 29/96, 37/160 | 29/96, 5/32, 5/24 | 29/96, 5/32, 3/8, 1/6
//! ```
//!
//! with C_j, D_j of stage value Y_j (Y₁ = uⁿ). Each stage solves
//! ρV (u − uⁿ)/(c Δt) + (a^I_{s,s+1}/c) D u = −Σ (a^E_sj/c) C_j
//! − Σ (a^I_sj/c) D_j − V ∇p: the matrix is the time term and the
//! diffusion alone (one Jacobi-preconditioned solve per component, as
//! Crank–Nicolson), the convection stays explicit. D is the compact
//! two-point diffusion with its boundary values; the gradient corrections
//! of graded and skewed meshes and the transposed stress belong to C (made
//! of the gradients of the stage's start, they would make the step first
//! order with an implicit weight). The scheme is third order for
//! convection and second order with diffusion (the implicit weights meet
//! Σ b = 1 and Σ b c = ½); its step is limited by the convective Courant
//! number alone (the same √3 as rk3). The old flux deviation of the
//! Rhie–Chow flux decays with γ_f = D^s_op/(D^s_op + D) (D^s_op of the
//! whole operator, as in the explicit step, plus the stage's D), which
//! stays in (0, 1) also where θD dominates the time term.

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

/// The explicit weights a^E_sj of the convection of the IMEX step, row s
/// for the solve of stage s + 1 (Wray's RK3 in Butcher form).
pub const IMEX_EXPLICIT: [[f64; 3]; 3] = [
    [8.0 / 15.0, 0.0, 0.0],
    [0.25, 5.0 / 12.0, 0.0],
    [0.25, 0.0, 0.75],
];

/// The implicit weights a^I_sj of the diffusion of the IMEX step (Spalart,
/// Moser & Rogers 1991 in Butcher form): entry s + 1 of row s is the
/// weight of the stage's own diffusion (the matrix).
pub const IMEX_IMPLICIT: [[f64; 4]; 3] = [
    [29.0 / 96.0, 37.0 / 160.0, 0.0, 0.0],
    [29.0 / 96.0, 5.0 / 32.0, 5.0 / 24.0, 0.0],
    [29.0 / 96.0, 5.0 / 32.0, 3.0 / 8.0, 1.0 / 6.0],
];

/// The stage times c of the IMEX step (the row sums of both tables).
pub const IMEX_C: [f64; 3] = [8.0 / 15.0, 2.0 / 3.0, 1.0];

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

/// Checks `scheme = "rk3"` and `"rk3-imex"` of a flow case without its
/// mesh.
pub fn validate(case: &FlowCase) -> Result<()> {
    let Some(t) = &case.time else {
        return Ok(());
    };
    let name = match t.scheme {
        crate::transient::TimeScheme::Rk3 => "rk3",
        crate::transient::TimeScheme::Rk3Imex => "rk3-imex",
        _ => return Ok(()),
    };
    if let Some(what) = refused(case) {
        return Err(bad(
            "time.scheme",
            format!("scheme = \"{name}\" does not work with {what} yet"),
        ));
    }
    if t.error_tolerance.is_some() {
        return Err(bad(
            "time.error_tolerance",
            format!(
                "the error estimate is that of the backward differences: leave it out with {name}"
            ),
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::{IMEX_C, IMEX_EXPLICIT, IMEX_IMPLICIT, ROWS};

    /// The IMEX tables: the explicit one is third order (Wray), the
    /// implicit one second order, both have the stage times c, and the
    /// low-storage form of Spalart, Moser & Rogers (1991) is the same
    /// scheme (γ_k, ζ_k, α_k, β_k).
    #[test]
    fn the_imex_tables_are_those_of_the_low_storage_scheme() {
        // explicit: stages Y1..Y3 at c = 0, 8/15, 2/3; weights b = row 3
        let ce = [0.0, IMEX_C[0], IMEX_C[1]];
        let be = IMEX_EXPLICIT[2];
        let ae = [[0.0; 3], IMEX_EXPLICIT[0], IMEX_EXPLICIT[1]];
        let s1: f64 = be.iter().sum();
        let s2: f64 = (0..3).map(|i| be[i] * ce[i]).sum();
        let s3: f64 = (0..3).map(|i| be[i] * ce[i] * ce[i]).sum();
        let s4: f64 = (0..3)
            .map(|i| be[i] * (0..3).map(|j| ae[i][j] * ce[j]).sum::<f64>())
            .sum();
        for (s, e) in [(s1, 1.0), (s2, 0.5), (s3, 1.0 / 3.0), (s4, 1.0 / 6.0)] {
            assert!((s - e).abs() < 1e-15, "explicit {s} against {e}");
        }
        // implicit: stages Y1..Y4 at c = 0, 8/15, 2/3, 1
        let ci = [0.0, IMEX_C[0], IMEX_C[1], IMEX_C[2]];
        let bi = IMEX_IMPLICIT[2];
        let t1: f64 = bi.iter().sum();
        let t2: f64 = (0..4).map(|i| bi[i] * ci[i]).sum();
        assert!((t1 - 1.0).abs() < 1e-15 && (t2 - 0.5).abs() < 1e-15);
        for s in 0..3 {
            let re: f64 = IMEX_EXPLICIT[s].iter().sum();
            let ri: f64 = IMEX_IMPLICIT[s].iter().sum();
            assert!((re - IMEX_C[s]).abs() < 1e-15 && (ri - IMEX_C[s]).abs() < 1e-15);
        }
        // the low-storage coefficients: stage k adds γ_k N_k + ζ_k N_{k−1}
        // + α_k L_k + β_k L_{k+1} to the stage before
        let g = [8.0 / 15.0, 5.0 / 12.0, 0.75];
        let z = [0.0, -17.0 / 60.0, -5.0 / 12.0];
        let a = [29.0 / 96.0, -3.0 / 40.0, 1.0 / 6.0];
        let b = [37.0 / 160.0, 5.0 / 24.0, 1.0 / 6.0];
        let (mut ex, mut im) = ([0.0f64; 3], [0.0f64; 4]);
        for k in 0..3 {
            ex[k] += g[k];
            if k > 0 {
                ex[k - 1] += z[k];
            }
            im[k] += a[k];
            im[k + 1] += b[k];
            for j in 0..3 {
                assert!((ex[j] - IMEX_EXPLICIT[k][j]).abs() < 1e-15, "a^E {k} {j}");
            }
            for j in 0..4 {
                assert!((im[j] - IMEX_IMPLICIT[k][j]).abs() < 1e-15, "a^I {k} {j}");
            }
        }
    }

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
