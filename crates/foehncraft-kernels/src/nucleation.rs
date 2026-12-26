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
//! **Compressible fog** (stage C10). The droplet-temperature law
//! ([`droplet_growth`], `law = DROPLET_TEMPERATURE`) solves the droplet
//! temperature from the balance of latent heat and conduction instead of
//! linearising it: in a pure vapour the droplet sits at the saturation
//! temperature of the vapour pressure over its curved surface and grows by
//! conduction with Gyarmathy's (1962) correction (Young 1982), with a
//! carrier gas the vapour diffuses with Stefan flow. The rate of a pure
//! vapour takes the non-isothermal correction of Kantrowitz (1951),
//! J/(1 + φ) ([`kantrowitz`]).
//!
//! **Nuclei** (stage C6). A droplet on a nucleus of dry radius r_d and
//! hygroscopicity κ has the equilibrium saturation of κ-Köhler theory
//! (Petters and Kreidenweis 2007), S_eq = exp(a/r) (r³ − r_d³)/(r³ −
//! r_d³ + κ r_d³), which replaces exp(a/r) in the growth law ([`raoult`]); its
//! critical point, in the dilute form, r_c = √(3κ r_d³/a), ln S_c =
//! √(4a³/(27 κ r_d³)) ([`kohler_critical`]), so at S the nuclei above
//! r_d = (4a³/(27 κ ln²S))^(1/3) are activated ([`kohler_dry_radius`]).
//! Insoluble particles (κ = 0) of contact angle θ nucleate a droplet when
//! the heterogeneous rate of Fletcher (1958), with the barrier of the
//! homogeneous one times f(cos θ, R/r*)/2 ([`fletcher`]), reaches one
//! event per particle and second ([`fletcher_dry_radius`]). The dry radii
//! of a population are log-normal ([`LogNormal`]).
//!
//! **Other vapours** (stage C11). The equations hold for any vapour; the
//! liquid ([`FogLiquid`]) is water, a liquid of the library
//! ([`crate::liquids`]) or one given by its Antoine equation and its
//! surface tension. The rates of the self-consistent form meet those that
//! Ogunronbi, Sepehri, Chen and Wyslouzil (2018) measured for n-heptane in
//! a supersonic nozzle within a factor of ten.
//!
//! **Moments.** The fog is the number density n(r) per unit volume; its
//! moments μ_k = ∫ r^k n dr, k = 0 … 2N − 1, carry N quadrature nodes
//! (Wheeler 1974; the quadrature method of moments of McGraw 1997). The
//! liquid of the fog per unit volume is ρ_l (4π/3) μ₃. Sources:
//!
//! dμ_k/dt = J r*^k + k Σ_i w_i r_i^(k−1) G(r_i).
//!
//! A step takes them along the radius (r_i → r_i + G h), not as rates of
//! the moments: a newborn grows many times over in one step.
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

/// The liquid of the fog (fog track C11): its vapour pressure and surface
/// tension as functions of the temperature, below the triple point those
/// of the supercooled liquid.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum FogLiquid {
    /// Water: the vapour pressure of the IAPWS-95 auxiliary equation
    /// ([`crate::evaporation::water`]) and [`water_surface_tension`].
    #[default]
    Water,
    /// A liquid of the library, by its index in [`crate::liquids::ALL`].
    Library(u32),
    /// A liquid given by its Antoine equation and its surface tension at
    /// one temperature.
    Given(AntoineLiquid),
}

/// A liquid given by a few numbers ([`FogLiquid::Given`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AntoineLiquid {
    /// A, B, C of ln(p/Pa) = A − B/(T + C), T in K.
    pub antoine: [f64; 3],
    /// Surface tension (N/m) at `t_sigma`.
    pub sigma: f64,
    /// Temperature (K) of `sigma`.
    pub t_sigma: f64,
    /// Critical temperature (K).
    pub t_critical: f64,
}

impl AntoineLiquid {
    /// The lowest T + C (K) of the Antoine equation: its pole is held off.
    const T_POLE: f64 = 1.0;

    /// Vapour pressure (Pa) at `t` (K).
    #[inline]
    pub fn saturation_pressure(&self, t: f64) -> f64 {
        let [a, b, c] = self.antoine;
        (a - b / (t.min(self.t_critical) + c).max(Self::T_POLE)).exp_of()
    }

    /// The temperature (K) at which the vapour pressure is `p`.
    #[inline]
    pub fn saturation_temperature(&self, p: f64) -> f64 {
        if p.is_nan() || p <= 0.0 {
            return 0.0;
        }
        let [a, b, c] = self.antoine;
        let d = a - p.ln_of();
        if d <= 0.0 {
            return self.t_critical;
        }
        (b / d - c).min(self.t_critical)
    }

    /// Surface tension (N/m) at `t` (K) after Guggenheim (1945),
    /// σ ∝ (1 − T/T_c)^(11/9); 0 at and above T_c.
    #[inline]
    pub fn surface_tension(&self, t: f64) -> f64 {
        if t >= self.t_critical {
            return 0.0;
        }
        let x = (self.t_critical - t) / (self.t_critical - self.t_sigma);
        self.sigma * (11.0 / 9.0 * x.ln_of()).exp_of()
    }

    /// Latent heat (J/kg) at `t` (K) of the Antoine equation with an ideal
    /// vapour (Clausius–Clapeyron), L = (R/M) T² d ln p/dT.
    #[inline]
    pub fn latent_heat(&self, t: f64, molar_mass: f64) -> f64 {
        let [_, b, c] = self.antoine;
        let d = (t + c).max(Self::T_POLE);
        R / molar_mass * b * (t / d) * (t / d)
    }
}

impl FogLiquid {
    /// Vapour pressure (Pa) of the liquid at `t` (K).
    #[inline]
    pub fn saturation_pressure(&self, t: f64) -> f64 {
        match self {
            FogLiquid::Water => crate::evaporation::water::saturation_pressure(t),
            FogLiquid::Library(i) => crate::liquids::by_index(*i).supercooled_pressure(t),
            FogLiquid::Given(l) => l.saturation_pressure(t),
        }
    }

    /// The temperature (K) at which the vapour pressure is `p` (Pa).
    #[inline]
    pub fn saturation_temperature(&self, p: f64) -> f64 {
        match self {
            FogLiquid::Water => crate::evaporation::water::saturation_temperature(p),
            FogLiquid::Library(i) => {
                crate::liquids::by_index(*i).supercooled_saturation_temperature(p)
            }
            FogLiquid::Given(l) => l.saturation_temperature(p),
        }
    }

    /// Surface tension (N/m) of the liquid against its vapour at `t` (K).
    #[inline]
    pub fn surface_tension(&self, t: f64) -> f64 {
        match self {
            FogLiquid::Water => water_surface_tension(t),
            FogLiquid::Library(i) => crate::liquids::by_index(*i).supercooled_surface_tension(t),
            FogLiquid::Given(l) => l.surface_tension(t),
        }
    }
}

/// The state of the gas and the liquid of one cell.
#[derive(Clone, Copy, Debug)]
pub struct FogInput {
    /// The liquid (its vapour pressure at the droplet temperature,
    /// [`droplet_growth`]).
    pub liquid: FogLiquid,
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
    /// Mean dry volume of the nucleus of a droplet, as r_d³ (m³ over
    /// 4π/3; fog track C6): the insoluble and soluble core, which holds no
    /// water. 0 for droplets of homogeneous nucleation.
    pub core: f64,
    /// Mean hygroscopic part of the nucleus of a droplet, κ r_d³ (m³ over
    /// 4π/3; C6): the Raoult term of κ-Köhler theory. 0 without solute.
    pub solute: f64,
    /// Total pressure of the gas (Pa; fog track C10): the Stefan flow of
    /// the droplet-temperature growth law ([`law::DROPLET_TEMPERATURE`]).
    /// The Mason law does not use it.
    pub p: f64,
    /// The growth law, [`law`].
    pub law: u32,
    /// Ratio of the specific heats of the vapour for the non-isothermal
    /// correction of Kantrowitz (1951) of the nucleation rate (C10); 0
    /// switches it off.
    pub gamma: f64,
}

/// The growth law of the droplets (`[fog] growth`, fog track C10).
pub mod law {
    /// Mason (1971): the droplet temperature linearised out of the
    /// balance of latent heat and conduction (the default of C1–C9).
    pub const MASON: u32 = 0;
    /// The droplet temperature solved from that balance per droplet
    /// ([`super::droplet_growth`]): Young and Gyarmathy in a pure vapour,
    /// Stefan flow through the carrier gas otherwise.
    pub const DROPLET_TEMPERATURE: u32 = 1;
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
    // the non-isothermal correction (Kantrowitz 1951; C10): a cluster
    // warms by the latent heat of the molecules it takes up, J/(1 + φ)
    if i.gamma > 1.0 {
        ln_j -= kantrowitz(i).ln_of();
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

/// The divisor 1 + φ of the non-isothermal correction of Kantrowitz
/// (1951) of the nucleation rate (C10): φ = 2(γ − 1)/(γ + 1) · (L/(R_v T))
/// · (L/(R_v T) − ½), with γ of the vapour; 1 with `gamma` ≤ 1.
#[inline]
pub fn kantrowitz(i: &FogInput) -> f64 {
    if !(i.gamma > 1.0) {
        return 1.0;
    }
    let x = i.latent / ((R / i.m_v) * i.t);
    1.0 + 2.0 * (i.gamma - 1.0) / (i.gamma + 1.0) * x * (x - 0.5)
}

/// The correction of Gyarmathy (1962) of the heat conduction to a
/// droplet in the transition regime, 1/(1 + 3.18 Kn) with Kn = l̄/(2r)
/// and his mean free path l̄ = 1.5 μ √(R T)/p, here from the kinetic one
/// λ = μ/p √(π R T/2) of `lambda`: l̄ = 1.5 λ/√(π/2).
#[inline]
pub fn gyarmathy(lambda: f64, r: f64) -> f64 {
    let lbar = 1.5 * lambda / 1.253_314_137_315_500_3;
    1.0 / (1.0 + 3.18 * lbar / (2.0 * r))
}

/// dr/dt (m/s) and the droplet temperature (K) of a droplet of radius `r`
/// after the droplet-temperature law (fog track C10, [`law`]). The
/// droplet takes the temperature T_d at which the latent heat of its mass
/// transfer is conducted away:
///
/// - in a pure vapour (p_v ≥ p, no carrier gas) the vapour reaches the
///   surface without resistance, so the vapour pressure over the droplet
///   is p_v: p_sat(T_d) exp(a/r) a_w = p_v (Kelvin and Raoult terms), and
///   ρ_l L dr/dt = k (T_d − T)/r · f_G with Gyarmathy's correction
///   [`gyarmathy`] (Young 1982, the growth of wet-steam codes; without
///   the linearisation of the capillary term in T_s − T);
/// - with a carrier gas the vapour diffuses through it with Stefan flow:
///   ρ_l dr/dt = f(Kn) D p M_v/(R T̄ r) · ln((p − p_vs)/(p − p_v)), with
///   p_vs = p_sat(T_d) exp(a/r) a_w and T̄ = (T + T_d)/2, and
///   L ρ_l dr/dt = k f(Kn) (T_d − T)/r (Fuchs–Sutugin for both); T_d by
///   the Illinois method between T and the temperature at which p_vs =
///   p_v, where the balance changes sign.
///
/// A sub-saturated gas gives T_d < T and dr/dt < 0.
#[inline]
pub fn droplet_growth(i: &FogInput, r: f64) -> (f64, f64) {
    if r <= 0.0 || i.p_sat <= 0.0 || !(i.latent > 0.0) {
        return (0.0, i.t);
    }
    let rv = R / i.m_v;
    let a = 2.0 * i.sigma / (i.rho_l * rv * i.t);
    let over = (a / r).min(50.0).exp_of() * raoult(r, i.core, i.solute);
    if !(over > 0.0) {
        return (0.0, i.t);
    }
    // the saturation pressure the droplet's surface must have to be in
    // equilibrium with the vapour, and its temperature
    let p_eq = i.p_v / over;
    let t_eq = i.liquid.saturation_temperature(p_eq);
    let pure = !(i.p > i.p_v * (1.0 + 1e-9));
    if pure {
        let f = gyarmathy(i.lambda, r);
        let dr = i.k_g * f * (t_eq - i.t) / (i.rho_l * i.latent * r);
        return (dr, t_eq);
    }
    let f = fuchs_sutugin(i.lambda / r);
    let p = i.p;
    let g = |td: f64| -> f64 {
        let pvs = (i.liquid.saturation_pressure(td) * over).min(0.999_999 * p);
        let tm = 0.5 * (i.t + td);
        let m = f * i.diff * p * i.m_v / (R * tm * r) * ((p - pvs) / (p - i.p_v)).ln_of();
        i.k_g * f * (td - i.t) / r - i.latent * m
    };
    let (mut lo, mut hi) = if t_eq > i.t { (i.t, t_eq) } else { (t_eq, i.t) };
    let (mut glo, mut ghi) = (g(lo), g(hi));
    let mut td = if glo == 0.0 {
        lo
    } else if ghi == 0.0 {
        hi
    } else {
        let mut x = 0.5 * (lo + hi);
        let mut side = 0i32;
        let mut it = 0;
        while it < 60 && (hi - lo) > 1e-9 * hi {
            x = (lo * ghi - hi * glo) / (ghi - glo);
            let gx = g(x);
            if gx == 0.0 {
                break;
            }
            if (gx < 0.0) == (glo < 0.0) {
                lo = x;
                glo = gx;
                if side == -1 {
                    ghi *= 0.5;
                }
                side = -1;
            } else {
                hi = x;
                ghi = gx;
                if side == 1 {
                    glo *= 0.5;
                }
                side = 1;
            }
            it += 1;
        }
        x
    };
    if !td.is_finite() {
        td = i.t;
    }
    let dr = i.k_g * f * (td - i.t) / (i.rho_l * i.latent * r);
    (dr, td)
}

/// dr/dt (m/s) of a droplet of radius `r` (module documentation; the law
/// of `i.law`).
#[inline]
pub fn growth(i: &FogInput, r: f64) -> f64 {
    if r <= 0.0 || i.p_sat <= 0.0 {
        return 0.0;
    }
    if i.law == law::DROPLET_TEMPERATURE {
        return droplet_growth(i, r).0;
    }
    let rv = R / i.m_v;
    let s = i.p_v / i.p_sat;
    let a = 2.0 * i.sigma / (i.rho_l * rv * i.t);
    let fk = (i.latent / (rv * i.t) - 1.0) * i.latent * i.rho_l / (i.k_g * i.t);
    let fd = i.rho_l * rv * i.t / (i.diff * i.p_sat);
    let f = fuchs_sutugin(i.lambda / r);
    // the Kelvin exponent of a cluster below a few molecules is huge: cap it
    let kelvin = (a / r).min(50.0).exp_of();
    (s - kelvin * raoult(r, i.core, i.solute)) / ((fk + fd) / f) / r
}

/// The Raoult factor of κ-Köhler theory (Petters and Kreidenweis 2007) of
/// a droplet of radius `r` on a nucleus of dry volume `core` (r_d³) whose
/// hygroscopic part is `solute` (κ r_d³): the water activity
/// (r³ − r_d³)/(r³ − r_d³ + κ r_d³); 1 without a nucleus, 0 for a droplet
/// no larger than its core (it can only take water up).
#[inline]
pub fn raoult(r: f64, core: f64, solute: f64) -> f64 {
    if !(core > 0.0 || solute > 0.0) {
        return 1.0;
    }
    let wet = (r * r * r - core).max(0.0);
    if wet + solute > 0.0 {
        wet / (wet + solute)
    } else {
        0.0
    }
}

/// The critical point of κ-Köhler theory for a droplet with the Kelvin
/// term `a` = 2σ/(ρ_l R_v T) (m) on a nucleus of hygroscopic part
/// `solute` = κ r_d³ (m³), in the dilute form ln S_eq = a/r − κ r_d³/r³:
/// the critical radius r_c = √(3 κ r_d³/a) and ln S_c = √(4a³/(27 κ r_d³)).
/// Returns (r_c, ln S_c); (0, ∞) without solute.
#[inline]
pub fn kohler_critical(a: f64, solute: f64) -> (f64, f64) {
    if !(solute > 0.0) || !(a > 0.0) {
        return (0.0, f64::INFINITY);
    }
    (
        (3.0 * solute / a).sqrt_of(),
        (4.0 * a * a * a / (27.0 * solute)).sqrt_of(),
    )
}

/// The smallest dry radius of the nuclei of hygroscopicity `kappa` that
/// are activated at the saturation ratio `s` (κ-Köhler, the inverse of
/// [`kohler_critical`]): r_d = (4a³/(27 κ ln² S))^(1/3); ∞ at S ≤ 1.
#[inline]
pub fn kohler_dry_radius(a: f64, kappa: f64, s: f64) -> f64 {
    if !(s > 1.0) || !(kappa > 0.0) || !(a > 0.0) {
        return f64::INFINITY;
    }
    let ln_s = s.ln_of();
    cbrt(4.0 * a * a * a / (27.0 * kappa * ln_s * ln_s))
}

/// The Kelvin term a = 2σ/(ρ_l R_v T) (m) of the state `i`.
#[inline]
pub fn kelvin_length(i: &FogInput) -> f64 {
    2.0 * i.sigma / (i.rho_l * (R / i.m_v) * i.t)
}

/// The fraction of the homogeneous barrier left by heterogeneous
/// nucleation on a sphere (Fletcher 1958), f(m, x)/2 with m = cos θ of the
/// contact angle θ and x = R/r* the radius of the particle over the
/// critical radius:
/// f = 1 + ((1 − m x)/g)³ + x³ (2 − 3φ + φ³) + 3 m x² (φ − 1),
/// g = √(1 + x² − 2 m x), φ = (x − m)/g; 1 for a non-wetting particle
/// (m = −1), 0 for a wetting one (m = 1), (2 + m)(1 − m)²/4 on a flat
/// surface. The cancelling terms are written with φ − 1 =
/// (m² − 1)/(g (x − m + g)) and 2 − 3φ + φ³ = (φ − 1)² (φ + 2).
#[inline]
pub fn fletcher(m: f64, x: f64) -> f64 {
    let m = m.clamp(-1.0, 1.0);
    let x = x.max(0.0);
    if m >= 1.0 {
        // a wetting particle: no barrier once it is larger than r* (the
        // Kelvin limit), the homogeneous one below
        return if x > 1.0 { 0.0 } else { 1.0 };
    }
    // m < 1: g > |x − m|, so g > 0 and x − m + g > 0
    let g = (1.0 + x * x - 2.0 * m * x).sqrt_of();
    let p1 = (m * m - 1.0) / (g * (x - m + g));
    let phi = 1.0 + p1;
    let u = (1.0 - m * x) / g;
    let f = 1.0 + u * u * u + x * x * x * p1 * p1 * (phi + 2.0) + 3.0 * m * x * x * p1;
    (0.5 * f).clamp(0.0, 1.0)
}

/// Kinetic prefactor of heterogeneous nucleation on a surface (1/(m² s)):
/// the order of magnitude of the monomer flux times the adsorbed monomers
/// (Pruppacher and Klett 1997, chapter 9). The threshold it gives is
/// insensitive to it (the barrier enters through an exponential).
pub const HETEROGENEOUS_PREFACTOR: f64 = 1e29;

/// The smallest radius of insoluble particles with the contact angle cos
/// `m` that nucleate a droplet at the state `i` within about a second
/// (Fletcher 1958): 4π R² K exp(−ΔG*_hom f(m, R/r*)/(2kT)) ≥ 1/s, found
/// by bisection in ln R between 1 nm and 100 µm. ∞ when none of them does
/// (S ≤ 1 or the barrier too high), 0 when all do.
pub fn fletcher_dry_radius(i: &FogInput, m: f64) -> f64 {
    let s = if i.p_sat > 0.0 { i.p_v / i.p_sat } else { 0.0 };
    if s <= 1.0 || i.sigma <= 0.0 {
        return f64::INFINITY;
    }
    let kt = K_B * i.t;
    let m1 = i.m_v / N_A;
    let v1 = m1 / i.rho_l;
    let s1 = cbrt(36.0 * core::f64::consts::PI) * cbrt(v1 * v1);
    let theta = i.sigma * s1 / kt;
    let ln_s = s.ln_of();
    let barrier = 4.0 * theta * theta * theta / (27.0 * ln_s * ln_s);
    let r_star = 2.0 * i.sigma * v1 / (kt * ln_s);
    // ln of the nucleation events per particle and second at radius e^l
    let excess = |l: f64| {
        let r = l.exp_of();
        (4.0 * core::f64::consts::PI * r * r * HETEROGENEOUS_PREFACTOR).ln_of()
            - barrier * fletcher(m, r / r_star)
    };
    let (mut lo, mut hi) = ((1e-9f64).ln_of(), (1e-4f64).ln_of());
    if excess(hi) < 0.0 {
        return f64::INFINITY;
    }
    if excess(lo) >= 0.0 {
        return 0.0;
    }
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if excess(mid) >= 0.0 {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    hi.exp_of()
}

/// The error function after Abramowitz and Stegun (1964), 7.1.26
/// (|error| < 1.5·10⁻⁷), with the in-house exp.
#[inline]
pub fn erf(x: f64) -> f64 {
    let s = if x < 0.0 { -1.0 } else { 1.0 };
    let x = x.abs();
    let t = 1.0 / (1.0 + 0.327_591_1 * x);
    let y = t
        * (0.254_829_592
            + t * (-0.284_496_736
                + t * (1.421_413_741 + t * (-1.453_152_027 + t * 1.061_405_429))));
    s * (1.0 - y * (-x * x).exp_of())
}

/// A log-normal number distribution of dry radii: median `r_g` (m) and
/// geometric standard deviation `sigma_g` (≥ 1; 1 is one size).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LogNormal {
    /// Median radius (m).
    pub r_g: f64,
    /// Geometric standard deviation (-).
    pub sigma_g: f64,
}

impl LogNormal {
    fn ln_sg(&self) -> f64 {
        self.sigma_g.max(1.0).ln_of()
    }

    /// The fraction of the k-th moment below radius `r` (k = 0: number,
    /// 3: volume): ½ erfc(−(ln(r/r_g) − k ln²σ)/(√2 ln σ)); a step at r_g
    /// for one size.
    pub fn below(&self, r: f64, k: usize) -> f64 {
        if !(r > 0.0) {
            return 0.0;
        }
        if r == f64::INFINITY {
            return 1.0;
        }
        let ls = self.ln_sg();
        let z = (r / self.r_g).ln_of();
        if ls < 1e-9 {
            return if z >= 0.0 { 1.0 } else { 0.0 };
        }
        let u = (z - k as f64 * ls * ls) / (core::f64::consts::SQRT_2 * ls);
        0.5 * (1.0 + erf(u))
    }

    /// The mean r³ of all its particles: r_g³ exp(4.5 ln²σ).
    pub fn mean_r3(&self) -> f64 {
        let ls = self.ln_sg();
        self.r_g * self.r_g * self.r_g * (4.5 * ls * ls).exp_of()
    }

    /// The radius below which the fraction `f` of the number lies (the
    /// inverse of [`Self::below`] for k = 0, by bisection in ln r over
    /// ±8 ln σ); r_g for one size.
    pub fn radius_at(&self, f: f64) -> f64 {
        let ls = self.ln_sg();
        if ls < 1e-9 {
            return self.r_g;
        }
        if f <= 0.0 {
            return 0.0;
        }
        if f >= 1.0 {
            return f64::INFINITY;
        }
        let l0 = self.r_g.ln_of();
        let (mut lo, mut hi) = (l0 - 8.0 * ls, l0 + 8.0 * ls);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if self.below(mid.exp_of(), 0) < f {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        (0.5 * (lo + hi)).exp_of()
    }

    /// The mean r³ of the particles with radii between `lo` and `hi`; for
    /// a slice that holds no number, the cube of its geometric middle.
    pub fn mean_r3_between(&self, lo: f64, hi: f64) -> f64 {
        let ls = self.ln_sg();
        if ls < 1e-9 {
            return self.r_g * self.r_g * self.r_g;
        }
        let n = self.below(hi, 0) - self.below(lo, 0);
        let v = self.below(hi, 3) - self.below(lo, 3);
        if n > 1e-9 && v > 0.0 {
            self.mean_r3() * v / n
        } else {
            let a = if lo > 0.0 { lo } else { hi.min(self.r_g) };
            let b = if hi < f64::INFINITY {
                hi
            } else {
                lo.max(self.r_g)
            };
            let r = (a * b).sqrt_of();
            r * r * r
        }
    }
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
            liquid: FogLiquid::Water,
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
            core: 0.0,
            solute: 0.0,
            p: 101_325.0,
            law: law::MASON,
            gamma: 0.0,
        }
    }

    /// Pure steam at `t` with the vapour at `s` times saturation (C10).
    fn steam(t: f64, s: f64) -> FogInput {
        let p_sat = water::saturation_pressure(t);
        FogInput {
            p: s * p_sat,
            k_g: 0.021,
            lambda: 1e-6 * 101_325.0 / (s * p_sat) * 0.1,
            law: law::DROPLET_TEMPERATURE,
            ..humid(t, s)
        }
    }

    #[test]
    fn saturation_temperature_inverts_the_saturation_pressure() {
        for t in [275.0, 300.0, 330.0, 373.124, 450.0, 600.0] {
            let p = water::saturation_pressure(t);
            let back = water::saturation_temperature(p);
            assert!((back - t).abs() < 1e-7, "{t} K: {back}");
        }
        // 1 atm boils at 373.124 K (IAPWS-95)
        let tb = water::saturation_temperature(101_325.0);
        assert!((tb - 373.124).abs() < 0.01, "{tb}");
    }

    #[test]
    fn pure_steam_grows_by_conduction_at_the_saturation_temperature() {
        // in pure steam the droplet sits at T_s(p_v e^(−a/r)): a large
        // droplet at T_s(p_v), and the growth is Gyarmathy's conduction
        // law k (T_d − T)/(ρ_l L r (1 + 3.18 Kn))
        let i = steam(330.0, 3.0);
        let r = 1e-6;
        let (g, td) = droplet_growth(&i, r);
        let ts = water::saturation_temperature(i.p_v);
        let a = kelvin_length(&i);
        assert!(td < ts && ts - td < 0.05 * (ts - i.t), "{td} {ts}");
        let ts_r = water::saturation_temperature(i.p_v / (a / r).exp());
        let lbar = 1.5 * i.lambda / (core::f64::consts::PI / 2.0).sqrt();
        let expect =
            i.k_g * (ts_r - i.t) / (i.rho_l * i.latent * r * (1.0 + 3.18 * lbar / (2.0 * r)));
        assert!((g / expect - 1.0).abs() < 1e-9, "{g} {expect}");
        assert!(g > 0.0);
        // below the critical radius the droplet evaporates even at S = 3
        let rc = nucleation(&FogInput {
            model: model::CLASSICAL,
            ..i
        })
        .r_crit;
        assert!(droplet_growth(&i, 0.9 * rc).0 < 0.0);
        assert!(droplet_growth(&i, 1.1 * rc).0 > 0.0);
        // a sub-saturated steam evaporates the droplet
        assert!(droplet_growth(&steam(330.0, 0.9), r).0 < 0.0);
    }

    #[test]
    fn with_air_the_droplet_temperature_law_meets_mason_at_small_supersaturation() {
        // near saturation the linearisation of Mason is exact to first
        // order, so the two laws agree to the Stefan flow, which Mason
        // leaves out (p/(p − p_v) = 1.02 here); far above saturation Mason
        // grows the droplet faster (it linearises p_sat(T_d))
        let r = 2e-6;
        let near = humid(290.0, 1.005);
        let m = growth(&near, r);
        let (d, td) = droplet_growth(
            &FogInput {
                law: law::DROPLET_TEMPERATURE,
                ..near
            },
            r,
        );
        assert!((d / m - 1.0).abs() < 0.05, "{d} {m}");
        assert!(td > near.t && td - near.t < 0.2, "{td}");
        let far = humid(290.0, 3.0);
        let m = growth(&far, r);
        let d = droplet_growth(
            &FogInput {
                law: law::DROPLET_TEMPERATURE,
                ..far
            },
            r,
        )
        .0;
        assert!(d > 0.0 && d < m, "{d} {m}");
        // and in sub-saturated air both evaporate the droplet
        let dry = humid(290.0, 0.8);
        assert!(
            droplet_growth(
                &FogInput {
                    law: law::DROPLET_TEMPERATURE,
                    ..dry
                },
                r
            )
            .0 < 0.0
        );
    }

    #[test]
    fn kantrowitz_lowers_the_rate_of_steam_by_its_factor() {
        // steam at 330 K: L/(R_v T) ≈ 15.4, γ 1.32 → φ ≈ 63
        let i = FogInput {
            model: model::CLASSICAL,
            ..steam(330.0, 5.0)
        };
        let k = FogInput { gamma: 1.32, ..i };
        let f = kantrowitz(&k);
        let x = i.latent / (R / i.m_v * i.t);
        let phi = 2.0 * 0.32 / 2.32 * x * (x - 0.5);
        assert!(
            (f - 1.0 - phi).abs() < 1e-12 && phi > 50.0 && phi < 80.0,
            "{phi}"
        );
        let (j0, j1) = (nucleation(&i).j, nucleation(&k).j);
        assert!((j0 / j1 / f - 1.0).abs() < 1e-9, "{j0} {j1}");
        assert_eq!(kantrowitz(&i), 1.0);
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
}

#[cfg(test)]
mod nuclei_tests {
    use super::*;
    use crate::evaporation::water;

    fn air(t: f64, s: f64) -> FogInput {
        let p_sat = water::saturation_pressure(t);
        FogInput {
            liquid: FogLiquid::Water,
            t,
            p_v: s * p_sat,
            p_sat,
            sigma: water_surface_tension(t),
            rho_l: 998.0,
            m_v: water::MOLAR_MASS,
            latent: 2.45e6,
            k_g: 0.026,
            diff: 2.5e-5,
            lambda: 68e-9,
            model: model::SELF_CONSISTENT,
            factor: 1.0,
            core: 0.0,
            solute: 0.0,
            p: 101_325.0,
            law: law::MASON,
            gamma: 0.0,
        }
    }

    #[test]
    fn erf_meets_its_table() {
        // Abramowitz and Stegun, table 7.1
        for (x, e) in [
            (0.0, 0.0),
            (0.5, 0.520_499_877_8),
            (1.0, 0.842_700_792_9),
            (2.0, 0.995_322_265_0),
        ] {
            assert!((erf(x) - e).abs() < 2e-7, "{x}");
            assert!((erf(-x) + e).abs() < 2e-7, "{x}");
        }
    }

    #[test]
    fn fletcher_has_its_limits() {
        // no particle, or a non-wetting one: the homogeneous barrier
        assert!((fletcher(0.5, 0.0) - 1.0).abs() < 1e-12);
        assert!((fletcher(-1.0, 3.0) - 1.0).abs() < 1e-12);
        // a flat surface: (2 + m)(1 − m)²/4
        for m in [-0.5, 0.0, 0.5, 0.9] {
            let flat = (2.0 + m) * (1.0 - m) * (1.0 - m) / 4.0;
            assert!(
                (fletcher(m, 1e6) - flat).abs() < 1e-5,
                "{m}: {} {flat}",
                fletcher(m, 1e6)
            );
        }
        // a wetting particle: no barrier once larger than r*
        assert_eq!(fletcher(1.0, 2.0), 0.0);
        assert_eq!(fletcher(1.0, 0.5), 1.0);
        // larger particles lower the barrier
        let mut last = 1.0;
        for x in [0.1, 0.5, 1.0, 2.0, 10.0] {
            let f = fletcher(0.7, x);
            assert!(f <= last + 1e-15 && f > 0.0);
            last = f;
        }
    }

    #[test]
    fn kohler_critical_point_is_the_maximum_of_the_equilibrium_curve() {
        let i = air(293.15, 1.0);
        let a = kelvin_length(&i);
        let (kappa, rd) = (0.6, 50e-9);
        let core = rd * rd * rd;
        let (rc, ln_sc) = kohler_critical(a, kappa * core);
        // the maximum of ln S_eq(r) on a fine grid
        let mut best = (0.0, -1.0);
        let mut r = 1.2 * rd;
        while r < 50.0 * rc {
            let v = a / r + raoult(r, core, kappa * core).ln_of();
            if v > best.1 {
                best = (r, v);
            }
            r *= 1.0005;
        }
        assert!((best.1 / ln_sc - 1.0).abs() < 0.02, "{} {}", best.1, ln_sc);
        assert!((best.0 / rc - 1.0).abs() < 0.05, "{} {}", best.0, rc);
        // the inverse: the nuclei activated at S_c start at r_d
        let r = kohler_dry_radius(a, kappa, ln_sc.exp_of());
        assert!((r / rd - 1.0).abs() < 1e-9);
        assert_eq!(kohler_dry_radius(a, kappa, 0.99), f64::INFINITY);
    }

    #[test]
    fn an_activated_droplet_grows_and_a_haze_droplet_does_not() {
        let i0 = air(293.15, 1.0);
        let a = kelvin_length(&i0);
        let (kappa, rd) = (0.6, 50e-9);
        let core = rd * rd * rd;
        let (rc, ln_sc) = kohler_critical(a, kappa * core);
        let sc = ln_sc.exp_of();
        // above S_c a droplet born at 1.05 r_c grows
        let mut i = air(293.15, sc * 1.000_1);
        i.core = core;
        i.solute = kappa * core;
        assert!(growth(&i, BIRTH_RADIUS * rc) > 0.0);
        // in sub-saturated air a droplet on the nucleus shrinks to its haze
        // radius and stops there: it never evaporates to its core
        let mut i = air(293.15, 0.95);
        i.core = core;
        i.solute = kappa * core;
        assert!(growth(&i, 5.0 * rd) < 0.0);
        assert!(growth(&i, 1.01 * rd) > 0.0);
        // the Raoult factor alone: 1 without a nucleus
        assert_eq!(raoult(1e-7, 0.0, 0.0), 1.0);
    }

    #[test]
    fn wetting_insoluble_particles_activate_at_their_kelvin_size() {
        // a perfectly wetting particle (θ = 0) nucleates once it is larger
        // than r*, i.e. at S = exp(a/R) (Kelvin)
        let i = air(293.15, 1.01);
        let a = kelvin_length(&i);
        let r = fletcher_dry_radius(&i, 1.0);
        let r_star = a / 1.01f64.ln();
        assert!((r / r_star - 1.0).abs() < 1e-6, "{r:e} {r_star:e}");
        // a contact angle of 30° needs larger particles at the same S
        let r30 = fletcher_dry_radius(&i, 30f64.to_radians().cos());
        assert!(r30 > r, "{r30:e}");
        // none at S ≤ 1
        assert_eq!(fletcher_dry_radius(&air(293.15, 1.0), 1.0), f64::INFINITY);
    }

    #[test]
    fn log_normal_fractions_and_slices() {
        let d = LogNormal {
            r_g: 50e-9,
            sigma_g: 1.8,
        };
        assert!((d.below(50e-9, 0) - 0.5).abs() < 1e-7);
        let ls = 1.8f64.ln();
        assert!((d.below(50e-9 * (3.0 * ls * ls).exp(), 3) - 0.5).abs() < 1e-7);
        for f in [0.01, 0.3, 0.5, 0.9, 0.999] {
            assert!((d.below(d.radius_at(f), 0) - f).abs() < 1e-9, "{f}");
        }
        let all = d.mean_r3_between(0.0, f64::INFINITY);
        assert!((all / d.mean_r3() - 1.0).abs() < 1e-6);
        // the upper half holds more volume per particle than the lower one
        assert!(d.mean_r3_between(50e-9, f64::INFINITY) > d.mean_r3_between(0.0, 50e-9));
        // one size
        let one = LogNormal {
            r_g: 1e-7,
            sigma_g: 1.0,
        };
        assert_eq!(one.below(0.99e-7, 0), 0.0);
        assert_eq!(one.below(1.0e-7, 0), 1.0);
        assert_eq!(one.radius_at(0.3), 1e-7);
    }

    /// n-heptane vapour in argon at 30 kPa.
    fn heptane(t: f64, p_v: f64) -> FogInput {
        let liquid = FogLiquid::Library(crate::liquids::index_of("n-heptane").unwrap());
        FogInput {
            liquid,
            p_v,
            p_sat: liquid.saturation_pressure(t),
            sigma: liquid.surface_tension(t),
            rho_l: 795.0,
            m_v: 0.100202,
            latent: 4.2e5,
            k_g: 0.010,
            diff: 1.5e-5,
            lambda: 2.0e-7,
            p: 5.0e3,
            ..air(t, 1.0)
        }
    }

    #[test]
    fn heptane_nucleates_at_the_measured_rates() {
        // Ogunronbi, Sepehri, Chen and Wyslouzil, J. Chem. Phys. 148,
        // 144312 (2018), Table I: n-heptane in argon in a supersonic
        // nozzle, (T K, p_v Pa, J 1/(cm³ s))
        let measured = [
            (145.06, 18.08, 5.48e17),
            (149.77, 25.94, 4.97e17),
            (154.63, 41.74, 2.91e17),
            (160.09, 58.10, 2.59e17),
            (162.05, 69.22, 2.28e17),
            (165.08, 83.58, 1.94e17),
            (168.35, 107.47, 1.22e17),
        ];
        for (t, p_v, j) in measured {
            let i = heptane(t, p_v);
            let r = nucleation(&i).j / (1e6 * j);
            assert!((0.1..10.0).contains(&r), "{t} K: J/J_measured {r}");
            // the plain classical rate is far too low for an alkane here
            let classical = nucleation(&FogInput {
                model: model::CLASSICAL,
                ..i
            })
            .j / (1e6 * j);
            assert!(classical < 1e-5, "{t} K: {classical:e}");
        }
    }

    #[test]
    fn heptane_needs_the_measured_critical_supersaturation() {
        // Katz (1970) as tabulated by Heist and He (1994): one droplet per
        // cm³ and second forms at S of 3 to 13 between 295 and 240 K
        let critical = |t: f64| {
            let (mut lo, mut hi) = (1.01f64, 100.0f64);
            for _ in 0..60 {
                let s = 0.5 * (lo + hi);
                let p_sat = heptane(t, 1.0).p_sat;
                let i = FogInput {
                    rho_l: 700.0,
                    ..heptane(t, s * p_sat)
                };
                if nucleation(&i).j > 1e6 {
                    hi = s;
                } else {
                    lo = s;
                }
            }
            lo
        };
        let (warm, cold) = (critical(295.0), critical(240.0));
        assert!((3.0..4.5).contains(&warm), "{warm}");
        assert!((9.0..13.5).contains(&cold), "{cold}");
    }

    #[test]
    fn a_given_liquid_meets_the_library() {
        // n-heptane by its Antoine equation (NIST WebBook, Willingham et
        // al. 1945: log10(p/bar) = 4.02832 − 1268.636/(T − 56.199)) and
        // σ = 20.14 mN/m at 293.15 K
        let ln10 = core::f64::consts::LN_10;
        let given = AntoineLiquid {
            antoine: [4.02832 * ln10 + 1e5f64.ln(), 1268.636 * ln10, -56.199],
            sigma: 0.02014,
            t_sigma: 293.15,
            t_critical: 540.2,
        };
        let library = heptane(300.0, 1.0).liquid;
        let l = FogLiquid::Given(given);
        for t in [300.0, 340.0, 370.0] {
            let r = l.saturation_pressure(t) / library.saturation_pressure(t);
            assert!((r - 1.0).abs() < 5e-3, "{t} {r}");
            let r = l.surface_tension(t) / library.surface_tension(t);
            assert!((r - 1.0).abs() < 0.03, "{t} {r}");
            let back = l.saturation_temperature(l.saturation_pressure(t));
            assert!((back - t).abs() < 1e-9, "{t} {back}");
        }
        // Clausius–Clapeyron of the Antoine equation against the latent
        // heat of the library, the vapour ideal
        let lat = given.latent_heat(300.0, 0.100202);
        let nist = crate::liquids::N_HEPTANE.latent_heat(300.0);
        assert!((lat / nist - 1.0).abs() < 0.02, "{lat} {nist}");
        assert_eq!(l.surface_tension(541.0), 0.0);
        assert_eq!(l.saturation_temperature(0.0), 0.0);
        assert!(l.saturation_pressure(20.0) >= 0.0);
    }

    #[test]
    fn a_heptane_droplet_grows_at_its_own_saturation_temperature() {
        // the droplet-temperature law with another liquid: T_d between the
        // gas and the dew point of the vapour, and no growth at S = 1
        let mut i = heptane(200.0, 0.0);
        i.law = law::DROPLET_TEMPERATURE;
        i.p_v = 5.0 * i.p_sat;
        let (g, td) = droplet_growth(&i, 1e-6);
        let dew = i.liquid.saturation_temperature(i.p_v);
        assert!(g > 0.0 && td > i.t && td < dew, "{g:e} {td} {dew}");
        i.p_v = i.p_sat;
        let (g, _) = droplet_growth(&i, 1e-3);
        assert!(g.abs() < 1e-9, "{g:e}");
    }
}
