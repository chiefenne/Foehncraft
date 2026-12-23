//! The equilibrium wall model of wall-modelled large-eddy simulation
//! (step 37, LES5, D484).
//!
//! Between the wall and the exchange point at the distance h the thin
//! boundary-layer equation keeps only its stress term (equilibrium:
//! no pressure gradient, no convection, no time derivative),
//! d/dy[(ν + ν_t) dU/dy] = 0, so the total stress is the wall stress
//! τ_w/ρ = u_τ² all the way up, with the mixing-length eddy viscosity
//! ν_t = κ y u_τ D(y⁺), D = (1 − exp(−y⁺/A))² (Cabot & Moin, Flow Turb.
//! Combust. 63, 269–291 (2000); Kawai & Larsson, Phys. Fluids 24, 015105
//! (2012): κ 0.41, A 17). In wall units the profile depends on y⁺ alone:
//!
//! U⁺(h⁺) = ∫₀^{h⁺} dy⁺ / (1 + κ y⁺ D(y⁺)),
//!
//! integrated here with Simpson's rule in s = ln(1 + y⁺) (the integrand
//! e^s/(1 + κ y⁺ D) is smooth in s from the viscous sublayer to the log
//! layer). The wall stress follows from the velocity U at the exchange
//! point: u_τ U⁺(h u_τ/ν) = U, monotone in u_τ, solved by Newton steps
//! with the exact derivative U⁺ + h⁺/(1 + κ h⁺ D(h⁺)), safeguarded by a
//! bracket. The integral is the cost of the wall model (65 points with two
//! exponentials each), and a GPU waits for the wall face that needs the
//! most of them: a Newton step takes one integral for the residual and the
//! slope, and a step below the tolerance ends the solve before the bracket
//! can reject it (at most 13 integrals for h⁺ from 10⁻³ to 10⁶).

use foehncraft_core::Real;

/// The von Kármán constant of the wall model.
pub const KAPPA: f64 = 0.41;
/// The damping constant A of the wall model.
pub const A_PLUS: f64 = 17.0;
/// Simpson intervals of the U⁺ integral (even).
const INTERVALS: usize = 64;

#[inline(always)]
fn nu_t_plus(yp: f64, kappa: f64, a: f64) -> f64 {
    let d = 1.0 - (-yp / a).exp_of();
    kappa * yp * d * d
}

/// U⁺ at h⁺ of the equilibrium profile.
pub fn u_plus(hp: f64, kappa: f64, a: f64) -> f64 {
    if hp <= 0.0 {
        return 0.0;
    }
    let smax = (1.0 + hp).ln_of();
    let ds = smax / INTERVALS as f64;
    let f = |s: f64| {
        let e = s.exp_of();
        e / (1.0 + nu_t_plus(e - 1.0, kappa, a))
    };
    let mut sum = f(0.0) + f(smax);
    for i in 1..INTERVALS {
        let w = if i % 2 == 1 { 4.0 } else { 2.0 };
        sum += w * f(i as f64 * ds);
    }
    sum * ds / 3.0
}

/// The friction velocity u_τ for the velocity `u` (≥ 0) at the distance
/// `h` from the wall and the kinematic viscosity `nu`.
pub fn friction_velocity(u: f64, h: f64, nu: f64, kappa: f64, a: f64) -> f64 {
    solve(u, h, nu, kappa, a).0
}

/// [`friction_velocity`] and the number of U⁺ integrals it took.
#[inline(always)]
fn solve(u: f64, h: f64, nu: f64, kappa: f64, a: f64) -> (f64, u32) {
    if !(u > 0.0 && h > 0.0 && nu > 0.0) {
        return (0.0, 0);
    }
    // bracket: the laminar value u_τ² h/ν = U is a lower bound (U⁺ ≤ h⁺),
    // the upper bound is found by doubling
    let lam = (nu * u / h).sqrt_of();
    let (mut lo, mut hi) = (lam, 2.0 * lam);
    let mut n = 1;
    while hi * u_plus(h * hi / nu, kappa, a) - u < 0.0 && n <= 200 {
        lo = hi;
        hi *= 2.0;
        n += 1;
    }
    let mut ut = 0.5 * (lo + hi);
    for _ in 0..50 {
        let hp = h * ut / nu;
        let up = u_plus(hp, kappa, a);
        n += 1;
        let r = ut * up - u;
        if r > 0.0 {
            hi = ut;
        } else {
            lo = ut;
        }
        let dr = up + hp / (1.0 + nu_t_plus(hp, kappa, a));
        let mut next = if dr > 0.0 {
            ut - r / dr
        } else {
            0.5 * (lo + hi)
        };
        // converged: before the bracket test, which `ut` itself bounds now
        // (rounding puts the last step on or beside it, and a bisection
        // would leave the root again)
        if (next - ut).abs() <= 1e-12 * ut {
            return (next, n);
        }
        if !(next > lo && next < hi) {
            next = 0.5 * (lo + hi);
        }
        ut = next;
    }
    (ut, n)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_profile_is_linear_at_the_wall_and_logarithmic_far_from_it() {
        // viscous sublayer: U⁺ = y⁺
        let u = u_plus(1.0, KAPPA, A_PLUS);
        assert!((u - 1.0).abs() < 2e-3, "{u}");
        // log layer: slope 1/κ
        let (a, b) = (u_plus(500.0, KAPPA, A_PLUS), u_plus(1000.0, KAPPA, A_PLUS));
        let slope = (b - a) / (2.0f64).ln();
        assert!((slope * KAPPA - 1.0).abs() < 0.01, "{slope}");
        // the intercept of the mixing length with A = 17 is near 5
        let c = b - (1000.0f64).ln() / KAPPA;
        assert!((4.0..6.5).contains(&c), "{c}");
    }

    #[test]
    fn the_wall_stress_reproduces_the_profile() {
        let nu = 1e-5;
        for &(ut, h) in &[(0.05, 0.01), (0.3, 1e-4), (0.01, 0.5), (1.0, 1e-6)] {
            let u = ut * u_plus(h * ut / nu, KAPPA, A_PLUS);
            let back = friction_velocity(u, h, nu, KAPPA, A_PLUS);
            assert!((back / ut - 1.0).abs() < 1e-9, "{ut} {h}: {back}");
        }
        assert_eq!(friction_velocity(0.0, 0.1, nu, KAPPA, A_PLUS), 0.0);
    }

    /// Nine decades of h⁺: the root to rounding, and never more than 13
    /// integrals (52 to 77 before the convergence test moved in front of
    /// the bracket test; a GPU waits for the worst wall face).
    #[test]
    fn the_solve_is_short_for_every_wall_distance() {
        let (h, nu) = (0.01, 1.5e-5);
        for i in 0..9000 {
            let hp = 10f64.powf(f64::from(i) / 1000.0 - 3.0);
            let ut = hp * nu / h;
            // (not the exact root of a round number)
            let u = ut * u_plus(hp, KAPPA, A_PLUS) * (1.0 + 1e-6 * f64::from(i * 7919 % 1000));
            let (back, n) = solve(u, h, nu, KAPPA, A_PLUS);
            let r = back * u_plus(h * back / nu, KAPPA, A_PLUS) / u - 1.0;
            assert!(r.abs() < 1e-12, "h+ {hp}: residual {r}");
            assert!(n <= 13, "h+ {hp}: {n} integrals");
        }
    }
}
