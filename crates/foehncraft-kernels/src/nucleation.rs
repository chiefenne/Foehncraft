//! Fog: homogeneous nucleation of droplets in a supersaturated vapour and
//! their growth, with the size distribution carried by the quadrature
//! method of moments (stage C1 of the fog plan,
//! `foehncraft/assessments/spray-fog-nucleation-assessment.md`; owner
//! choices 2026-12-01: hybrid Eulerian fog with handover to the parcels,
//! humid air at low Mach first, classical nucleation with the
//! self-consistent correction and a factor on J, QMOM from the start).
//!
//! Own implementation from the equations of the cited papers (clean-room,
//! D201); the bodies are gathers over one cell with the in-house exp and ln
//! (D93 (6)).
//!
//! **Nucleation rate** (classical theory of Volmer and Weber, Becker and
//! Döring, Zeldovich and Frenkel, for an ideal vapour). With the monomer
//! number density n₁ = p_v/(k T), the monomer mass m₁ = M/N_A and volume
//! v₁ = m₁/ρ_l, its surface s₁ = (36π)^⅓ v₁^⅔, the reduced surface tension
//! θ = σ s₁/(k T) and the saturation ratio S = p_v/p_sat(T):
//!
//! J_CL = n₁² v₁ √(2σ/(π m₁)) exp(−4θ³/(27 ln² S)),
//!
//! the critical radius r* = 2σ v₁/(k T ln S), and the self-consistent form
//! of Girshick and Chiu (1990) J_SCC = J_CL exp(θ)/S (the default); both
//! take the case factor `factor` (1 by default) for calibration. S ≤ 1
//! gives J = 0.
//!
//! **Growth** of a droplet of radius r at the gas temperature far away
//! (the droplet temperature follows from the balance of latent heat and
//! conduction, Mason 1971):
//!
//! r dr/dt = (S − exp(a/r)) / (F_k/f(Kn_k) + F_d/f(Kn_d)),
//!
//! with the Kelvin term a = 2σ/(ρ_l R_v T), the heat term F_k = (L/(R_v T)
//! − 1) L ρ_l/(k T), the diffusion term F_d = ρ_l R_v T/(D p_sat), and the
//! transition-regime correction of Fuchs and Sutugin (1971) for unit
//! accommodation, f(Kn) = (1 + Kn)/(1 + 1.71 Kn + 1.33 Kn²), Kn = λ/r with
//! the mean free path λ of the gas. Negative rates (a sub-saturated gas, or
//! the Kelvin term of a small droplet) evaporate the fog.
//!
//! **Moments.** The fog is the number density n(r) per unit volume; its
//! moments μ_k = ∫ r^k n dr, k = 0 … 2N − 1, carry N quadrature nodes
//! (Wheeler 1974; the quadrature method of moments of McGraw 1997). The
//! liquid of the fog per unit volume is ρ_l (4π/3) μ₃. Sources:
//!
//! dμ_k/dt = J r*^k + k Σ_i w_i r_i^(k−1) G(r_i).
//!
//! A moment set that is not realisable (a negative recurrence coefficient
//! of Wheeler's algorithm) is answered with the largest realisable number
//! of nodes, and reported.

// `!(x > 0.0)` is deliberate (a NaN takes the refusing branch); the 3x3 and
// small-matrix loops index several arrays by the same counter.
#![allow(clippy::neg_cmp_op_on_partial_ord, clippy::needless_range_loop)]

use foehncraft_core::Real;

/// x^(1/3) for x > 0.
#[inline(always)]
fn cbrt(x: f64) -> f64 {
    (x.ln_of() / 3.0).exp_of()
}

/// x^k by k multiplications (the same bits on every target).
#[inline(always)]
fn pow_k(x: f64, k: usize) -> f64 {
    let mut p = 1.0;
    let mut i = 0;
    while i < k {
        p *= x;
        i += 1;
    }
    p
}

/// Boltzmann's constant (J/K).
pub const K_B: f64 = 1.380_649e-23;
/// Avogadro's number (1/mol).
pub const N_A: f64 = 6.022_140_76e23;
/// The molar gas constant (J/(mol K)).
pub const R: f64 = K_B * N_A;

/// The nucleation model (`[fog] nucleation`).
pub mod model {
    /// Classical nucleation theory.
    pub const CLASSICAL: u32 = 1;
    /// Classical theory with the self-consistent correction of Girshick
    /// and Chiu (1990), exp(θ)/S (the default).
    pub const SELF_CONSISTENT: u32 = 2;
}

/// The surface tension of water against its vapour (N/m) at `t` (K): the
/// IAPWS 2014 release, σ = 235.8e-3 τ^1.256 (1 − 0.625 τ), τ = 1 − T/T_c;
/// zero at and above the critical point.
#[inline]
pub fn water_surface_tension(t: f64) -> f64 {
    let tau = 1.0 - t / 647.096;
    if tau <= 0.0 {
        return 0.0;
    }
    235.8e-3 * (1.256 * tau.ln_of()).exp_of() * (1.0 - 0.625 * tau)
}

/// The state of the gas and the liquid of one cell.
#[derive(Clone, Copy, Debug)]
pub struct FogInput {
    /// Gas temperature (K).
    pub t: f64,
    /// Partial pressure of the vapour (Pa).
    pub p_v: f64,
    /// Saturation pressure of the liquid at `t` (Pa).
    pub p_sat: f64,
    /// Surface tension (N/m).
    pub sigma: f64,
    /// Liquid density (kg/m³).
    pub rho_l: f64,
    /// Molar mass of the vapour (kg/mol).
    pub m_v: f64,
    /// Latent heat at `t` (J/kg).
    pub latent: f64,
    /// Thermal conductivity of the gas (W/(m K)).
    pub k_g: f64,
    /// Diffusivity of the vapour in the gas (m²/s).
    pub diff: f64,
    /// Mean free path of the gas (m).
    pub lambda: f64,
    /// [`model`].
    pub model: u32,
    /// Factor on J (1: the theory).
    pub factor: f64,
}

/// The nucleation of [`nucleation`].
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Nucleation {
    /// Saturation ratio S.
    pub s: f64,
    /// Rate (1/(m³ s)).
    pub j: f64,
    /// Critical radius (m); 0 without nucleation.
    pub r_crit: f64,
}

/// The nucleation rate and the critical radius of a cell.
#[inline]
pub fn nucleation(i: &FogInput) -> Nucleation {
    let s = if i.p_sat > 0.0 { i.p_v / i.p_sat } else { 0.0 };
    if s <= 1.0 || i.sigma <= 0.0 {
        return Nucleation {
            s,
            ..Default::default()
        };
    }
    let kt = K_B * i.t;
    let m1 = i.m_v / N_A;
    let v1 = m1 / i.rho_l;
    let n1 = i.p_v / kt;
    let s1 = cbrt(36.0 * core::f64::consts::PI) * cbrt(v1 * v1);
    let theta = i.sigma * s1 / kt;
    let ln_s = s.ln_of();
    let barrier = 4.0 * theta * theta * theta / (27.0 * ln_s * ln_s);
    let pre = n1 * n1 * v1 * (2.0 * i.sigma / (core::f64::consts::PI * m1)).sqrt_of();
    let mut ln_j = pre.ln_of() - barrier;
    if i.model == model::SELF_CONSISTENT {
        ln_j += theta - ln_s;
    }
    // the factor scales J before the cut-off, so a large factor (a
    // stand-in for nuclei) can lift a rate that the theory puts far below
    // it; factor 0 switches J off
    if i.factor <= 0.0 {
        return Nucleation {
            s,
            ..Default::default()
        };
    }
    let ln_j = ln_j + i.factor.ln_of();
    // J below one droplet per m³ and per hour is none at all (and keeps
    // the exponential from underflowing into subnormal numbers)
    let j = if ln_j < -8.2 { 0.0 } else { ln_j.exp_of() };
    Nucleation {
        s,
        j,
        r_crit: 2.0 * i.sigma * v1 / (kt * ln_s),
    }
}

/// The correction of Fuchs and Sutugin (1971) for unit accommodation.
#[inline]
pub fn fuchs_sutugin(kn: f64) -> f64 {
    (1.0 + kn) / (1.0 + 1.71 * kn + 1.33 * kn * kn)
}

/// dr/dt (m/s) of a droplet of radius `r` (module documentation).
#[inline]
pub fn growth(i: &FogInput, r: f64) -> f64 {
    if r <= 0.0 || i.p_sat <= 0.0 {
        return 0.0;
    }
    let rv = R / i.m_v;
    let s = i.p_v / i.p_sat;
    let a = 2.0 * i.sigma / (i.rho_l * rv * i.t);
    let fk = (i.latent / (rv * i.t) - 1.0) * i.latent * i.rho_l / (i.k_g * i.t);
    let fd = i.rho_l * rv * i.t / (i.diff * i.p_sat);
    let f = fuchs_sutugin(i.lambda / r);
    // the Kelvin exponent of a cluster below a few molecules is huge: cap it
    let kelvin = (a / r).min(50.0).exp_of();
    (s - kelvin) / ((fk + fd) / f) / r
}

/// Most quadrature nodes.
pub const MAX_NODES: usize = 3;

/// A quadrature of the radius distribution: `n` nodes with radii and
/// weights (number densities, 1/m³).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Quadrature {
    /// Number of nodes (0 to [`MAX_NODES`]).
    pub n: usize,
    /// Radii (m).
    pub r: [f64; MAX_NODES],
    /// Weights (1/m³).
    pub w: [f64; MAX_NODES],
    /// True when the moments asked for more nodes than were realisable.
    pub reduced: bool,
}

/// The quadrature of `nodes` nodes from the moments μ₀ … μ_(2·nodes−1)
/// (`m`, at least that long) by the algorithm of Wheeler (1974): the
/// recurrence coefficients a_k, b_k of the orthogonal polynomials, then the
/// eigenvalues (the radii) and the first components of the eigenvectors
/// (the weights over μ₀) of the Jacobi matrix. Not realisable at some
/// order (b_k ≤ 0, or a node outside r > 0): the nodes of the order below.
pub fn quadrature(m: &[f64], nodes: usize) -> Quadrature {
    let nodes = nodes.min(MAX_NODES).min(m.len() / 2);
    let mut q = Quadrature::default();
    if nodes == 0 || !(m[0] > 0.0) || !m.iter().take(2 * nodes).all(|x| x.is_finite()) {
        return q;
    }
    // Wheeler: σ_{k,l} with σ_{−1,l} = 0, σ_{0,l} = m_l
    let nn = 2 * nodes;
    let mut sig_prev = [0.0f64; 2 * MAX_NODES];
    let mut sig = [0.0f64; 2 * MAX_NODES];
    sig[..nn].copy_from_slice(&m[..nn]);
    let mut a = [0.0f64; MAX_NODES];
    let mut b = [0.0f64; MAX_NODES];
    a[0] = m[1] / m[0];
    let mut usable = 1;
    for k in 1..nodes {
        let mut next = [0.0f64; 2 * MAX_NODES];
        for l in k..(nn - k) {
            next[l] = sig[l + 1] - a[k - 1] * sig[l] - b[k - 1] * sig_prev[l];
        }
        if !(next[k] > 0.0) || !(sig[k - 1] > 0.0) {
            break;
        }
        a[k] = next[k + 1] / next[k] - sig[k] / sig[k - 1];
        b[k] = next[k] / sig[k - 1];
        sig_prev = sig;
        sig = next;
        usable = k + 1;
    }
    // the Jacobi matrix: a on the diagonal, √b off it
    let mut n = usable;
    loop {
        let (lam, v0) = jacobi_eigen(&a, &b, n);
        if (0..n).all(|i| lam[i] > 0.0 && lam[i].is_finite()) {
            q.n = n;
            for i in 0..n {
                q.r[i] = lam[i];
                q.w[i] = m[0] * v0[i] * v0[i];
            }
            break;
        }
        n -= 1;
        if n == 0 {
            break;
        }
    }
    q.reduced = q.n < nodes;
    // the nodes in ascending radius
    for i in 1..q.n {
        let mut j = i;
        while j > 0 && q.r[j - 1] > q.r[j] {
            q.r.swap(j - 1, j);
            q.w.swap(j - 1, j);
            j -= 1;
        }
    }
    q
}

/// Eigenvalues and the first components of the normalised eigenvectors of
/// the symmetric tridiagonal matrix of order `n` (≤ 3) with diagonal `a`
/// and off-diagonal √b, by cyclic Jacobi rotations (a fixed number of
/// sweeps, so the same bits on every target).
fn jacobi_eigen(a: &[f64; MAX_NODES], b: &[f64; MAX_NODES], n: usize) -> ([f64; 3], [f64; 3]) {
    let mut m = [[0.0f64; 3]; 3];
    let mut v = [[0.0f64; 3]; 3];
    for i in 0..n {
        m[i][i] = a[i];
        v[i][i] = 1.0;
        if i + 1 < n {
            let o = b[i + 1].max(0.0).sqrt_of();
            m[i][i + 1] = o;
            m[i + 1][i] = o;
        }
    }
    for _ in 0..12 {
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = m[p][q];
                if apq == 0.0 {
                    continue;
                }
                let theta = (m[q][q] - m[p][p]) / (2.0 * apq);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt_of());
                let c = 1.0 / (t * t + 1.0).sqrt_of();
                let s = t * c;
                for k in 0..n {
                    let mkp = m[k][p];
                    let mkq = m[k][q];
                    m[k][p] = c * mkp - s * mkq;
                    m[k][q] = s * mkp + c * mkq;
                }
                for k in 0..n {
                    let mpk = m[p][k];
                    let mqk = m[q][k];
                    m[p][k] = c * mpk - s * mqk;
                    m[q][k] = s * mpk + c * mqk;
                }
                for k in 0..n {
                    let vkp = v[k][p];
                    let vkq = v[k][q];
                    v[k][p] = c * vkp - s * vkq;
                    v[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
    let mut lam = [0.0; 3];
    let mut v0 = [0.0; 3];
    for i in 0..n {
        lam[i] = m[i][i];
        v0[i] = v[0][i];
    }
    (lam, v0)
}

/// The moments μ₀ … μ_(len−1) of a quadrature.
pub fn moments_of(q: &Quadrature, out: &mut [f64]) {
    for (k, o) in out.iter_mut().enumerate() {
        *o = (0..q.n).map(|i| q.w[i] * pow_k(q.r[i], k)).sum();
    }
}

/// The radius at which the nuclei are born, as a multiple of the critical
/// radius. A cluster at r* is in unstable equilibrium (dr/dt = 0); one at
/// 1.05 r* grows at S > 1 (the Kelvin term S^(1/1.05) < S), so the latent
/// heat of the fog, which lifts r*, does not send the new droplets back.
pub const BIRTH_RADIUS: f64 = 1.05;

/// The sources of the moments (per unit volume and second) of a cell with
/// the quadrature `q`: nucleation at the critical radius and the growth of
/// each node, dμ_k/dt = J (1.05 r*)^k + k Σ_i w_i r_i^(k−1) G(r_i).
pub fn moment_sources(i: &FogInput, q: &Quadrature, out: &mut [f64]) -> Nucleation {
    let nuc = nucleation(i);
    let mut g = [0.0; MAX_NODES];
    for (n, gn) in g.iter_mut().enumerate().take(q.n) {
        *gn = growth(i, q.r[n]);
    }
    for (k, o) in out.iter_mut().enumerate() {
        let mut s = if nuc.j > 0.0 {
            nuc.j * pow_k(BIRTH_RADIUS * nuc.r_crit, k)
        } else {
            0.0
        };
        if k > 0 {
            for n in 0..q.n {
                s += k as f64 * q.w[n] * pow_k(q.r[n], k - 1) * g[n];
            }
        }
        *o = s;
    }
    nuc
}

/// The liquid of the fog per unit volume (kg/m³) from μ₃.
#[inline]
pub fn liquid_density_of(mu3: f64, rho_l: f64) -> f64 {
    rho_l * 4.0 / 3.0 * core::f64::consts::PI * mu3
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::evaporation::water;

    /// Humid air at 1 atm with water vapour at `s` times saturation at `t`.
    fn humid(t: f64, s: f64) -> FogInput {
        let p_sat = water::saturation_pressure(t);
        FogInput {
            t,
            p_v: s * p_sat,
            p_sat,
            sigma: water_surface_tension(t),
            rho_l: 1000.0,
            m_v: water::MOLAR_MASS,
            latent: 2.45e6,
            k_g: 0.026,
            diff: 2.5e-5,
            lambda: 68e-9,
            model: model::SELF_CONSISTENT,
            factor: 1.0,
        }
    }

    #[test]
    fn surface_tension_of_water_at_its_anchor_points() {
        // IAPWS 2014 table: 75.65 mN/m at 0.01 °C, 71.97 at 25 °C, 58.91
        // at 100 °C
        for (t, s) in [(273.16, 75.65e-3), (298.15, 71.97e-3), (373.15, 58.91e-3)] {
            let x = water_surface_tension(t);
            assert!((x / s - 1.0).abs() < 2e-3, "{t} K: {x}");
        }
        assert_eq!(water_surface_tension(700.0), 0.0);
    }

    #[test]
    fn no_nucleation_at_or_below_saturation() {
        for s in [0.5, 1.0] {
            let n = nucleation(&humid(290.0, s));
            assert_eq!(n.j, 0.0);
            assert_eq!(n.r_crit, 0.0);
        }
    }

    #[test]
    fn the_rate_rises_steeply_with_supersaturation() {
        // water at 290 K: the classical rate passes one droplet per cm³
        // and second (1e6 per m³) between S = 3 and 4, near the onset of
        // the cloud-chamber experiments (Volmer and Flood 1934: S ≈ 4 at
        // 275 K); it rises by many orders over a small range of S, and the
        // critical cluster holds tens of molecules (r* ≈ 0.7 nm at S = 5)
        let classical = |s: f64| {
            nucleation(&FogInput {
                model: model::CLASSICAL,
                ..humid(290.0, s)
            })
            .j
        };
        assert!(classical(3.0) < 1e6 && classical(4.0) > 1e6);
        let j4 = nucleation(&humid(290.0, 4.0));
        let j5 = nucleation(&humid(290.0, 5.0));
        let j6 = nucleation(&humid(290.0, 6.0));
        assert!(j4.j < j5.j && j5.j < j6.j);
        assert!(j6.j / j4.j > 1e6, "{} {}", j4.j, j6.j);
        assert!(j5.r_crit > 0.5e-9 && j5.r_crit < 0.9e-9, "{:e}", j5.r_crit);
        // the self-consistent correction exp(θ)/S against the classical
        let cl = nucleation(&FogInput {
            model: model::CLASSICAL,
            ..humid(290.0, 5.0)
        });
        let i = humid(290.0, 5.0);
        let m1 = i.m_v / N_A;
        let s1 = (36.0 * core::f64::consts::PI).cbrt() * ((m1 / i.rho_l).powi(2)).cbrt();
        let theta = i.sigma * s1 / (K_B * i.t);
        assert!((j5.j / cl.j / (theta.exp() / 5.0) - 1.0).abs() < 1e-9);
        // the factor scales J
        let f = nucleation(&FogInput {
            factor: 10.0,
            ..humid(290.0, 5.0)
        });
        assert!((f.j / j5.j - 10.0).abs() < 1e-9);
    }

    #[test]
    fn the_factor_acts_before_the_cut_off() {
        // a mixing line of breath into cold air: S = 2.4 at 263 K gives a
        // rate of e⁻¹⁰⁸ per m³ and second, far below one droplet per m³ and
        // hour, so none at all
        let low = nucleation(&humid(263.0, 2.4));
        assert_eq!(low.j, 0.0);
        assert!(low.r_crit > 0.0);
        // a factor of e¹²⁰ (a stand-in for nuclei) lifts it above the
        // cut-off; a factor after the cut-off would leave it at zero
        let lifted = nucleation(&FogInput {
            factor: 120f64.exp(),
            ..humid(263.0, 2.4)
        });
        assert!(lifted.j > 0.0 && lifted.j.is_finite(), "{}", lifted.j);
        assert_eq!(lifted.r_crit, low.r_crit);
        // factor 0 switches nucleation off, a negative one too (no
        // negative rates)
        for f in [0.0, -1.0] {
            let n = nucleation(&FogInput {
                factor: f,
                ..humid(290.0, 5.0)
            });
            assert_eq!(n.j, 0.0);
            assert_eq!(n.s, nucleation(&humid(290.0, 5.0)).s);
        }
    }

    #[test]
    fn droplets_grow_above_and_shrink_below_their_kelvin_saturation() {
        let i = humid(290.0, 1.01);
        // 1 µm: S − exp(a/r) ≈ 1.01 − 1.001 > 0, grows
        assert!(growth(&i, 1e-6) > 0.0);
        // 10 nm: exp(a/r) ≈ 1.11 > 1.01, evaporates
        assert!(growth(&i, 10e-9) < 0.0);
        // sub-saturated: every droplet evaporates
        assert!(growth(&humid(290.0, 0.9), 1e-6) < 0.0);
        // large droplets: r dr/dt → (S − 1)/(F_k + F_d), the classical
        // diffusion and heat limited growth (Mason 1971)
        let r = 100e-6;
        let rv = R / i.m_v;
        let fk = (i.latent / (rv * i.t) - 1.0) * i.latent * i.rho_l / (i.k_g * i.t);
        let fd = i.rho_l * rv * i.t / (i.diff * i.p_sat);
        let a = 2.0 * i.sigma / (i.rho_l * rv * i.t);
        let expect = (1.01 - (a / r).exp()) / (fk + fd) / r * fuchs_sutugin(i.lambda / r);
        assert!((growth(&i, r) / expect - 1.0).abs() < 1e-12);
        assert!(fuchs_sutugin(0.0) == 1.0 && fuchs_sutugin(10.0) < 0.1);
    }

    #[test]
    fn quadrature_reproduces_its_moments() {
        // a lognormal-like set of three nodes
        let q0 = Quadrature {
            n: 3,
            r: [5e-9, 50e-9, 400e-9],
            w: [1e12, 3e11, 2e9],
            reduced: false,
        };
        let mut m = [0.0; 6];
        moments_of(&q0, &mut m);
        // scale to O(1) as a transport would (radii in µm, weights in
        // 1/cm³) to keep the recurrence well conditioned
        let (lr, lw) = (1e-6f64, 1e6);
        let mut ms = [0.0; 6];
        for k in 0..6 {
            ms[k] = m[k] / lw / lr.powi(k as i32);
        }
        let q = quadrature(&ms, 3);
        assert_eq!(q.n, 3);
        assert!(!q.reduced);
        for i in 0..3 {
            assert!(
                (q.r[i] * lr / q0.r[i] - 1.0).abs() < 1e-8,
                "{i}: {}",
                q.r[i]
            );
            assert!(
                (q.w[i] * lw / q0.w[i] - 1.0).abs() < 1e-7,
                "{i}: {}",
                q.w[i]
            );
        }
        // two nodes from four moments reproduce μ0..μ3
        let q2 = quadrature(&ms[..4], 2);
        assert_eq!(q2.n, 2);
        let mut m2 = [0.0; 4];
        moments_of(&q2, &mut m2);
        for k in 0..4 {
            assert!((m2[k] / ms[k] - 1.0).abs() < 1e-10, "{k}");
        }
    }

    #[test]
    fn a_monodisperse_set_gives_one_node() {
        // all droplets of 0.2 (scaled): the moments of a single node; the
        // second recurrence coefficient is zero, so one node remains
        let mut ms = [0.0; 4];
        for (k, x) in ms.iter_mut().enumerate() {
            *x = 3.0 * 0.2f64.powi(k as i32);
        }
        let q = quadrature(&ms, 2);
        assert_eq!(q.n, 1);
        assert!(q.reduced);
        assert!((q.r[0] - 0.2).abs() < 1e-14);
        assert!((q.w[0] - 3.0).abs() < 1e-14);
        // not realisable (μ0 μ2 < μ1²): one node, flagged
        let bad = [1.0, 1.0, 0.5, 0.3];
        let q = quadrature(&bad, 2);
        assert!(q.n <= 1 && q.reduced);
        // empty
        assert_eq!(quadrature(&[0.0; 4], 2).n, 0);
    }

    #[test]
    fn moment_sources_add_nucleation_and_growth() {
        let i = humid(290.0, 5.0);
        let q = Quadrature {
            n: 1,
            r: [1e-6, 0.0, 0.0],
            w: [1e9, 0.0, 0.0],
            reduced: false,
        };
        let mut s = [0.0; 4];
        let nuc = moment_sources(&i, &q, &mut s);
        let g = growth(&i, 1e-6);
        assert!((s[0] - nuc.j).abs() <= 1e-12 * nuc.j);
        let expect3 = nuc.j * (BIRTH_RADIUS * nuc.r_crit).powi(3) + 3.0 * 1e9 * 1e-12 * g;
        assert!((s[3] / expect3 - 1.0).abs() < 1e-12);
        assert!(g > 0.0);
    }
}
