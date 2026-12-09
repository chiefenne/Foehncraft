//! Mixture properties of an ideal-gas mixture (steam furnace stage SF1):
//! the bodies that turn the composition and the temperature of one cell or
//! face into its molar mass, specific heat, viscosity and conductivity.
//!
//! Every function is cell-local, allocation-free and sums in the fixed
//! order of the species, so the CPU and a GPU thread give the same bits
//! (D31) and a rank computes its cells as one rank does (D93).
//!
//! - Specific heat and enthalpy: NASA 7-coefficient polynomials (McBride,
//!   Gordon & Reno 1993; the GRI-Mech 3.0 THERMO data), two ranges, held at
//!   the value of the nearest limit outside the data range.
//! - Pure-species viscosity: Chapman–Enskog with the Lennard-Jones
//!   collision integral Ω(2,2)* of Neufeld, Janzen & Aziz (1972), with
//!   Brokaw's (1969) correction 0.2 δ*²/T* for polar molecules, δ* =
//!   μ_D²/(2 ε σ³) (Poling, Prausnitz & O'Connell 2001, eqs. 9-3.9, 9-4.3,
//!   9-4.4).
//! - Pure-species conductivity: for molecules the mean of the Eucken
//!   relation λ M/(μ C_v) = 1 + 2.25 R/C_v and the modified Eucken relation
//!   1.32 + 1.77 R/C_v, which bracket measured values (Poling et al. 2001,
//!   section 10-3, eqs. 10-3.3, 10-3.4); λ = 15/4 R μ/M for atoms (eq.
//!   10-3.1).
//! - Mixture viscosity: Wilke (1950); mixture conductivity: Mathur, Tondon
//!   & Saxena (1967), λ = ½ (Σ x_i λ_i + 1/Σ (x_i/λ_i)).
//! - Binary diffusion coefficients (for Lewis-number checks and the
//!   mixture-averaged model of stage H0): Chapman–Enskog with Ω(1,1)* of
//!   Neufeld et al. (1972), Poling et al. 2001, eq. 11-3.2.
//! - Mixture-averaged diffusion coefficients (stage H0): D_km =
//!   (1 − Y_k)/Σ_{j≠k} X_j/D_kj (Hirschfelder & Curtiss; Kee, Coltrin &
//!   Glarborg 2003, eq. 12.178), written with the molar masses as
//!   Σ_{j≠k} X_j W_j/(W̄ Σ_{j≠k} X_j/D_kj), every mole fraction raised by
//!   10⁻¹² so that a pure species keeps a finite coefficient.
//! - Thermal diffusion (the Soret effect) of the light species (W < 5
//!   g/mol, H and H₂): the thermal diffusion ratio Θ_k = Σ_{j≠k} θ_kj X_k
//!   X_j with θ_kj = 15/2 (2A* + 5)(6C* − 5)/(A* (16A* − 12B* + 55)) (W_k −
//!   W_j)/(W_k + W_j), the first approximation of Chapman & Cowling as in
//!   the TRANSPORT package (Kee, Dixon-Lewis, Warnatz, Coltrin & Miller
//!   1986, SAND86-8246, eqs. 3, 27); A* = Ω(2,2)*/Ω(1,1)*, B* = (5Ω(1,2)* −
//!   4Ω(1,3)*)/Ω(1,1)*, C* = Ω(1,2)*/Ω(1,1)*, with Ω(1,2)* and Ω(1,3)*
//!   from Ω(1,1)* by the recursion Ω(l,s+1)* = Ω(l,s)* + T*/(s + 2)
//!   dΩ(l,s)*/dT* (Hirschfelder, Curtiss & Bird 1954, section 8.2; exact
//!   for the Lennard-Jones integrals) applied to the Neufeld fit.

use foehncraft_core::Real;

/// The universal gas constant R (J/(mol K)), CODATA 2018.
pub const R: f64 = 8.314_462_618;

/// The Boltzmann constant in erg/K (cgs, for δ*).
const K_B_CGS: f64 = 1.380_649e-16;

/// One species of a mixture: its NASA-7 polynomials and its Lennard-Jones
/// transport data.
#[repr(C)]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Species {
    /// Molar mass (kg/mol).
    pub molar_mass: f64,
    /// Lower, middle and upper temperature of the two ranges (K).
    pub t_range: [f64; 3],
    /// Coefficients a₁…a₇ of the lower range.
    pub low: [f64; 7],
    /// Coefficients a₁…a₇ of the upper range.
    pub high: [f64; 7],
    /// ε/k_B of the Lennard-Jones potential (K).
    pub well_depth: f64,
    /// σ of the Lennard-Jones potential (Å).
    pub diameter: f64,
    /// Dipole moment (Debye).
    pub dipole: f64,
    /// 0 for an atom, 1 for a linear and 2 for a nonlinear molecule,
    /// [`CONDENSED`] for a liquid carried in the gas.
    pub geometry: u32,
}

/// The `geometry` of a condensed species (the liquid of a fog): it counts
/// in the mass, the c_p and the enthalpy of a mixture but not in its molar
/// mass, its mole fractions or its viscosity and conductivity (a dusty
/// gas: the liquid has no volume and no partial pressure).
pub const CONDENSED: u32 = 3;

impl Species {
    /// A liquid carried in the gas ([`CONDENSED`]).
    #[inline(always)]
    pub fn is_condensed(&self) -> bool {
        self.geometry == CONDENSED
    }

    /// The coefficients of the range of `t` and `t` held inside the data
    /// range.
    #[inline(always)]
    fn range(&self, t: f64) -> (&[f64; 7], f64) {
        let t = t.max(self.t_range[0]).min(self.t_range[2]);
        if t <= self.t_range[1] {
            (&self.low, t)
        } else {
            (&self.high, t)
        }
    }

    /// c_p/R at `t`.
    #[inline(always)]
    pub fn cp_over_r(&self, t: f64) -> f64 {
        let (a, t) = self.range(t);
        a[0] + t * (a[1] + t * (a[2] + t * (a[3] + t * a[4])))
    }

    /// h/(R T) at `t` inside the data range (the enthalpy of formation
    /// included).
    #[inline(always)]
    pub fn h_over_rt(&self, t: f64) -> f64 {
        // outside the data range c_p is held at its value at the edge
        // ([`Species::cp_over_r`]), so h continues linearly from the edge
        // with that c_p: h(T) = h(T_e) + c_p(T_e) (T − T_e). (Holding h/RT
        // instead made h nearly flat below T_min, a c_p of almost zero in
        // the enthalpy while the mixture's c_p kept its value; N2 of GRI
        // starts at 300 K.)
        let (a, te) = self.range(t);
        let h = a[0]
            + te * (a[1] / 2.0 + te * (a[2] / 3.0 + te * (a[3] / 4.0 + te * a[4] / 5.0)))
            + a[5] / te;
        if te == t {
            h
        } else {
            (h * te + self.cp_over_r(te) * (t - te)) / t
        }
    }

    /// Specific heat c_p (J/(kg K)) at `t`.
    #[inline(always)]
    pub fn cp(&self, t: f64) -> f64 {
        R * self.cp_over_r(t) / self.molar_mass
    }

    /// Dynamic viscosity of the pure gas (Pa s) at `t`.
    #[inline(always)]
    pub fn viscosity(&self, t: f64) -> f64 {
        let ts = t / self.well_depth;
        let mut om = omega22(ts);
        if self.dipole > 0.0 {
            let d = self.dipole * 1e-18;
            let s = self.diameter * 1e-8;
            let delta = d * d / (2.0 * self.well_depth * K_B_CGS * s * s * s);
            om += 0.2 * delta * delta / ts;
        }
        // 26.69 μP √(M T)/(σ² Ω) with M in g/mol, σ in Å
        2.6693e-6 * sqrt(1000.0 * self.molar_mass * t) / (self.diameter * self.diameter * om)
    }

    /// Thermal conductivity of the pure gas (W/(m K)) at `t` with its
    /// viscosity `mu`.
    #[inline(always)]
    pub fn conductivity(&self, t: f64, mu: f64) -> f64 {
        let cv = R * (self.cp_over_r(t) - 1.0); // molar C_v
        if self.geometry == 0 {
            3.75 * R * mu / self.molar_mass
        } else {
            // the mean of the Eucken (λM/(μC_v) = 1 + 2.25 R/C_v) and the
            // modified Eucken (1.32 + 1.77 R/C_v) values, between which
            // measured conductivities of polyatomic gases lie
            mu / self.molar_mass * (1.16 * cv + 2.01 * R)
        }
    }
}

/// √x on every target (no_std).
#[inline(always)]
fn sqrt(x: f64) -> f64 {
    x.sqrt_of()
}

/// exp on every target (no_std).
#[inline(always)]
fn exp(x: f64) -> f64 {
    x.exp_of()
}

/// x^y = exp(y ln x) for x > 0.
#[inline(always)]
fn powf(x: f64, y: f64) -> f64 {
    exp(y * x.ln_of())
}

/// The reduced collision integral Ω(2,2)* at T* = k_B T/ε (Neufeld, Janzen
/// & Aziz 1972), 0.3 ≤ T* ≤ 100 within 0.1 %.
#[inline(always)]
pub fn omega22(ts: f64) -> f64 {
    1.16145 * powf(ts, -0.14874) + 0.52487 * exp(-0.77320 * ts) + 2.16178 * exp(-2.43787 * ts)
}

/// The reduced collision integral Ω(1,1)* at T* (Neufeld et al. 1972).
#[inline(always)]
pub fn omega11(ts: f64) -> f64 {
    1.06036 * powf(ts, -0.15610)
        + 0.19300 * exp(-0.47635 * ts)
        + 1.03587 * exp(-1.52996 * ts)
        + 1.76474 * exp(-3.89411 * ts)
}

/// The binary diffusion coefficient D_ij (m²/s) of two species at `t` and
/// the pressure `p` (Pa), Chapman–Enskog with the combining rules σ_ij =
/// (σ_i + σ_j)/2, ε_ij = √(ε_i ε_j) (Poling et al. 2001, eq. 11-3.2).
#[inline(always)]
pub fn binary_diffusion(a: &Species, b: &Species, t: f64, p: f64) -> f64 {
    let m = 2.0 / (1.0 / (1000.0 * a.molar_mass) + 1.0 / (1000.0 * b.molar_mass));
    let s = 0.5 * (a.diameter + b.diameter);
    let e = sqrt(a.well_depth * b.well_depth);
    // 0.00266 T^1.5/(p[bar] √M σ² Ω_D) cm²/s
    let d = 0.00266 * t * sqrt(t) / (p * 1e-5 * sqrt(m) * s * s * omega11(t / e));
    d * 1e-4
}

/// Ω(1,1)* of Neufeld et al. (1972) with its first and second derivative
/// in T*.
#[inline(always)]
pub fn omega11_derivatives(ts: f64) -> (f64, f64, f64) {
    let (a, b) = (1.06036, 0.15610);
    let (c, d) = (0.19300, 0.47635);
    let (e, f) = (1.03587, 1.52996);
    let (g, h) = (1.76474, 3.89411);
    let p = powf(ts, -b);
    let (ed, ef, eh) = (exp(-d * ts), exp(-f * ts), exp(-h * ts));
    let o = a * p + c * ed + e * ef + g * eh;
    let o1 = -a * b * p / ts - c * d * ed - e * f * ef - g * h * eh;
    let o2 = a * b * (b + 1.0) * p / (ts * ts) + c * d * d * ed + e * f * f * ef + g * h * h * eh;
    (o, o1, o2)
}

/// The ratios A*, B*, C* of the Lennard-Jones collision integrals at T*
/// (module documentation).
#[inline(always)]
pub fn collision_ratios(ts: f64) -> (f64, f64, f64) {
    let (o11, d11, dd11) = omega11_derivatives(ts);
    // Ω(1,2)* = Ω(1,1)* + T*/3 Ω(1,1)*'; Ω(1,2)*' = 4/3 Ω(1,1)*' + T*/3 Ω(1,1)*''
    let o12 = o11 + ts / 3.0 * d11;
    let d12 = 4.0 / 3.0 * d11 + ts / 3.0 * dd11;
    // Ω(1,3)* = Ω(1,2)* + T*/4 Ω(1,2)*'
    let o13 = o12 + ts / 4.0 * d12;
    let a = omega22(ts) / o11;
    let b = (5.0 * o12 - 4.0 * o13) / o11;
    let c = o12 / o11;
    (a, b, c)
}

/// The constants of one pair of species for [`pair_diffusion`] and
/// [`pair_thermal_factor`]: computed once per mixture.
#[repr(C)]
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Pair {
    /// 0.00266 e-4/(1e-5 √M_ij σ_ij²): D_ij = this T^1.5/(p Ω(1,1)*) (m²/s
    /// with p in Pa).
    pub d0: f64,
    /// ε_ij/k_B (K).
    pub well_depth: f64,
    /// (W_i − W_j)/(W_i + W_j) · 15/2.
    pub mass_term: f64,
}

/// The pair constants of species `a` and `b` (the combining rules of
/// [`binary_diffusion`]).
#[inline(always)]
pub fn pair(a: &Species, b: &Species) -> Pair {
    let m = 2.0 / (1.0 / (1000.0 * a.molar_mass) + 1.0 / (1000.0 * b.molar_mass));
    let s = 0.5 * (a.diameter + b.diameter);
    Pair {
        d0: 0.00266 / (1e-5 * sqrt(m) * s * s) * 1e-4,
        well_depth: sqrt(a.well_depth * b.well_depth),
        mass_term: 7.5 * (a.molar_mass - b.molar_mass) / (a.molar_mass + b.molar_mass),
    }
}

/// D_ij (m²/s) of a pair at `t` (with `t15` = T^1.5) and `p` (Pa): the
/// value of [`binary_diffusion`].
#[inline(always)]
pub fn pair_diffusion(pp: &Pair, t: f64, t15: f64, p: f64) -> f64 {
    pp.d0 * t15 / (p * omega11(t / pp.well_depth))
}

/// θ_ij of the thermal diffusion ratio of species i in species j at `t`
/// (module documentation): negative for a light species in a heavier one
/// (it moves towards the heat).
#[inline(always)]
pub fn pair_thermal_factor(pp: &Pair, t: f64) -> f64 {
    let (a, b, c) = collision_ratios(t / pp.well_depth);
    (2.0 * a + 5.0) * (6.0 * c - 5.0) / (a * (16.0 * a - 12.0 * b + 55.0)) * pp.mass_term
}

/// The molar mass below which a species is light (kg/mol): its thermal
/// diffusion is kept (H, H₂ and He; the TRANSPORT package's limit).
pub const LIGHT_SPECIES: f64 = 5e-3;

/// Mixture-averaged diffusion coefficients D_km (m²/s) of every species
/// of the mixture with the mass fractions `y` at `t` and `p`, written to
/// `d`; with `theta`, also the thermal diffusion ratios Θ_k of the light
/// species (0 for the others). `pairs[k n + j]` from [`pair`].
///
/// D_km = Σ_{j≠k} X_j W_j / (W̄ Σ_{j≠k} X_j/D_kj) multiplies the
/// mole-fraction gradient: j_k = −ρ D_km (∇Y_k + Y_k ∇ln W̄ + Θ_k (W_k/W̄)
/// ∇ln T) (the TRANSPORT package of CHEMKIN, Kee et al. 1986). For two species it gives back
/// Fick's law j_k = −ρ D ∇Y_k.
#[inline(always)]
pub fn mixture_diffusion(
    sp: &[Species],
    pairs: &[Pair],
    y: &[f64],
    t: f64,
    p: f64,
    d: &mut [f64],
    mut theta: Option<&mut [f64]>,
) {
    const EPS: f64 = 1e-12;
    let n = sp.len();
    let mut x = [0.0; MAX_SPECIES];
    let mut inv_m = 0.0;
    for i in 0..n {
        if !sp[i].is_condensed() {
            inv_m += y[i].max(0.0) / sp[i].molar_mass;
        }
    }
    let m = 1.0 / inv_m;
    let mut wbar = 0.0;
    for i in 0..n {
        x[i] = if sp[i].is_condensed() {
            0.0
        } else {
            y[i].max(0.0) * m / sp[i].molar_mass + EPS
        };
        wbar += x[i] * sp[i].molar_mass;
    }
    let t15 = t * sqrt(t);
    // one evaluation per pair: D_kj = D_jk
    let want_theta = theta.is_some();
    let mut num = [0.0; MAX_SPECIES];
    let mut den = [0.0; MAX_SPECIES];
    let mut th = [0.0; MAX_SPECIES];
    for k in 0..n {
        if sp[k].is_condensed() {
            continue;
        }
        for j in k + 1..n {
            if sp[j].is_condensed() {
                continue;
            }
            let inv = 1.0 / pair_diffusion(&pairs[k * n + j], t, t15, p);
            num[k] += x[j] * sp[j].molar_mass;
            num[j] += x[k] * sp[k].molar_mass;
            den[k] += x[j] * inv;
            den[j] += x[k] * inv;
            if want_theta {
                let xx = x[k] * x[j];
                if sp[k].molar_mass < LIGHT_SPECIES {
                    th[k] += pair_thermal_factor(&pairs[k * n + j], t) * xx;
                }
                if sp[j].molar_mass < LIGHT_SPECIES {
                    th[j] += pair_thermal_factor(&pairs[j * n + k], t) * xx;
                }
            }
        }
    }
    for k in 0..n {
        d[k] = if sp[k].is_condensed() {
            0.0
        } else {
            num[k] / (wbar * den[k])
        };
        if let Some(tv) = theta.as_deref_mut() {
            tv[k] = if sp[k].is_condensed() { 0.0 } else { th[k] };
        }
    }
}

/// The properties of a mixture at one point.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Mixture {
    /// Mean molar mass (kg/mol).
    pub molar_mass: f64,
    /// Specific heat c_p (J/(kg K)).
    pub cp: f64,
    /// Dynamic viscosity (Pa s).
    pub viscosity: f64,
    /// Thermal conductivity (W/(m K)).
    pub conductivity: f64,
}

/// The largest number of species of a mixture of SF1 (the 53 species of
/// GRI-Mech 3.0 with room).
pub const MAX_SPECIES: usize = 64;

/// The temperature-free factors of Wilke's rule per pair of species,
/// `pairs[i n + j] = 1/√(8 (1 + M_i/M_j))`, for [`mixture_with`]: computed
/// once per mixture instead of once per point (each a square root).
pub fn wilke_pairs(sp: &[Species], pairs: &mut [f64]) {
    let n = sp.len();
    for i in 0..n {
        for j in 0..n {
            pairs[i * n + j] = 1.0 / sqrt(8.0 * (1.0 + sp[i].molar_mass / sp[j].molar_mass));
        }
    }
}

/// [`mixture`] with the factors of [`wilke_pairs`]: the same properties
/// (equal up to rounding), with one division per pair of species in place
/// of four square roots, for mixtures of many species (GRI-Mech 3.0 in a
/// flame).
#[inline(always)]
pub fn mixture_with(sp: &[Species], pairs: &[f64], y: &[f64], t: f64) -> Mixture {
    let n = sp.len();
    let mut x = [0.0; MAX_SPECIES];
    let mut mu = [0.0; MAX_SPECIES];
    let mut k = [0.0; MAX_SPECIES];
    // √μ_i/M_i^¼: Wilke's √(μ_i/μ_j) (M_j/M_i)^¼ is a_i/a_j
    let mut a = [0.0; MAX_SPECIES];
    let mut inv_m = 0.0;
    let mut cp = 0.0;
    for i in 0..n {
        let yi = y[i].max(0.0);
        if !sp[i].is_condensed() {
            inv_m += yi / sp[i].molar_mass;
        }
        cp += yi * sp[i].cp(t);
    }
    let m = 1.0 / inv_m;
    for i in 0..n {
        if sp[i].is_condensed() {
            // no mole fraction, so no part in μ and λ (the 1s are not used)
            (x[i], mu[i], k[i], a[i]) = (0.0, 1.0, 1.0, 1.0);
            continue;
        }
        x[i] = y[i].max(0.0) * m / sp[i].molar_mass;
        mu[i] = sp[i].viscosity(t);
        k[i] = sp[i].conductivity(t, mu[i]);
        a[i] = sqrt(mu[i]) / sqrt(sqrt(sp[i].molar_mass));
    }
    let mut visc = 0.0;
    for i in 0..n {
        if x[i] == 0.0 {
            continue;
        }
        let mut den = 0.0;
        for j in 0..n {
            if x[j] == 0.0 {
                continue;
            }
            let r = a[i] / a[j];
            den += x[j] * (1.0 + r) * (1.0 + r) * pairs[i * n + j];
        }
        visc += x[i] * mu[i] / den;
    }
    let (mut s1, mut s2) = (0.0, 0.0);
    for i in 0..n {
        if x[i] == 0.0 {
            continue;
        }
        s1 += x[i] * k[i];
        s2 += x[i] / k[i];
    }
    Mixture {
        molar_mass: m,
        cp,
        viscosity: visc,
        conductivity: 0.5 * (s1 + 1.0 / s2),
    }
}

/// The properties of the mixture of the species `sp` with the mass
/// fractions `y` at the temperature `t`; the work arrays hold the mole
/// fractions and the pure-species viscosities and conductivities. Mass
/// fractions below zero count as zero, and the fractions are taken as
/// they are (the caller closes them, Σ y = 1).
#[inline(always)]
pub fn mixture(sp: &[Species], y: &[f64], t: f64) -> Mixture {
    let n = sp.len();
    let mut x = [0.0; MAX_SPECIES];
    let mut mu = [0.0; MAX_SPECIES];
    let mut k = [0.0; MAX_SPECIES];
    // 1/M = Σ y_i/M_i
    let mut inv_m = 0.0;
    let mut cp = 0.0;
    for i in 0..n {
        let yi = y[i].max(0.0);
        if !sp[i].is_condensed() {
            inv_m += yi / sp[i].molar_mass;
        }
        cp += yi * sp[i].cp(t);
    }
    let m = 1.0 / inv_m;
    for i in 0..n {
        if sp[i].is_condensed() {
            (x[i], mu[i], k[i]) = (0.0, 1.0, 1.0);
            continue;
        }
        x[i] = y[i].max(0.0) * m / sp[i].molar_mass;
        mu[i] = sp[i].viscosity(t);
        k[i] = sp[i].conductivity(t, mu[i]);
    }
    // Wilke (1950)
    let mut visc = 0.0;
    for i in 0..n {
        if x[i] == 0.0 {
            continue;
        }
        let mut den = 0.0;
        for j in 0..n {
            if x[j] == 0.0 {
                continue;
            }
            let r = sqrt(mu[i] / mu[j]) * sqrt(sqrt(sp[j].molar_mass / sp[i].molar_mass));
            let phi =
                (1.0 + r) * (1.0 + r) / sqrt(8.0 * (1.0 + sp[i].molar_mass / sp[j].molar_mass));
            den += x[j] * phi;
        }
        visc += x[i] * mu[i] / den;
    }
    // Mathur, Tondon & Saxena (1967)
    let (mut s1, mut s2) = (0.0, 0.0);
    for i in 0..n {
        if x[i] == 0.0 {
            continue;
        }
        s1 += x[i] * k[i];
        s2 += x[i] / k[i];
    }
    Mixture {
        molar_mass: m,
        cp,
        viscosity: visc,
        conductivity: 0.5 * (s1 + 1.0 / s2),
    }
}

#[cfg(test)]
mod diffusion_tests {
    use super::*;

    fn gas(w: f64, eps: f64, sigma: f64, geometry: u32) -> Species {
        Species {
            molar_mass: w,
            t_range: [300.0, 1000.0, 5000.0],
            low: [3.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
            high: [3.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
            well_depth: eps,
            diameter: sigma,
            dipole: 0.0,
            geometry,
        }
    }

    // Lennard-Jones data of GRI-Mech 3.0 (H2, N2, O2)
    fn h2() -> Species {
        gas(2.01588e-3, 38.0, 2.92, 1)
    }
    fn n2() -> Species {
        gas(28.0134e-3, 97.53, 3.621, 1)
    }
    fn o2() -> Species {
        gas(31.9988e-3, 107.4, 3.458, 1)
    }

    #[test]
    fn pair_diffusion_is_the_binary_coefficient() {
        let (a, b) = (h2(), n2());
        let pp = pair(&a, &b);
        for t in [300.0, 1000.0, 2400.0] {
            for p in [1e5, 2e6] {
                let d1 = binary_diffusion(&a, &b, t, p);
                let d2 = pair_diffusion(&pp, t, t * t.sqrt(), p);
                assert!((d1 / d2 - 1.0).abs() < 1e-12, "{t} {p}: {d1} {d2}");
            }
        }
        // H2 in N2 at 1 atm and 293 K: measured 0.76-0.78 cm²/s (Marrero &
        // Mason 1972); Chapman–Enskog with these data within 10 %
        let d = binary_diffusion(&h2(), &n2(), 293.0, 101_325.0);
        assert!((d / 0.77e-4 - 1.0).abs() < 0.1, "{d}");
    }

    #[test]
    fn the_recursion_of_the_collision_integrals_holds() {
        // the derivatives of the Neufeld fit against differences, and the
        // ratios in the ranges of the Lennard-Jones tables (A* 1.0-1.2,
        // C* 0.75-1.0 for 0.3 < T* < 100; all three are 1 for rigid
        // spheres)
        for ts in [0.4, 1.0, 2.5, 7.0, 30.0, 90.0] {
            let h = 1e-5 * ts;
            let (o, d1, d2) = omega11_derivatives(ts);
            assert!((o - omega11(ts)).abs() < 1e-14);
            let fd1 = (omega11(ts + h) - omega11(ts - h)) / (2.0 * h);
            let fd2 = (omega11(ts + h) - 2.0 * o + omega11(ts - h)) / (h * h);
            assert!(
                (fd1 - d1).abs() < 1e-7 * (1.0 + d1.abs()),
                "{ts}: {fd1} {d1}"
            );
            assert!(
                (fd2 - d2).abs() < 1e-3 * (1.0 + d2.abs()),
                "{ts}: {fd2} {d2}"
            );
            let (a, _b, c) = collision_ratios(ts);
            assert!(a > 1.0 && a < 1.2, "A*({ts}) = {a}");
            assert!(c > 0.75 && c < 1.0, "C*({ts}) = {c}");
        }
    }

    #[test]
    fn hydrogen_moves_towards_the_heat() {
        // the thermal diffusion factor of H2 in N2 near room temperature:
        // measured α_T ≈ 0.3-0.4 (Grew & Ibbs 1952), the first
        // approximation a little below; light species negative θ
        let pp = pair(&h2(), &n2());
        let th = pair_thermal_factor(&pp, 300.0);
        assert!(th < -0.2 && th > -0.45, "θ(H2, N2) = {th}");
        // antisymmetric in the masses
        let qq = pair(&n2(), &h2());
        assert!((pair_thermal_factor(&qq, 300.0) + th).abs() < 1e-12);
    }

    #[test]
    fn mixture_averaged_coefficients_reduce_to_the_binary_ones() {
        // two species: D_km = D W_j / W̄ (the coefficient of the gradient
        // (W_k/W̄)∇X_k = ∇Y_k + Y_k ∇ln W̄), which gives back Fick's law
        // j_k = -ρ D ∇Y_k exactly; in a trace (W̄ -> W_j) D_km -> D
        let sp = [h2(), n2()];
        let mut pairs = [Pair::default(); 4];
        for i in 0..2 {
            for j in 0..2 {
                pairs[i * 2 + j] = pair(&sp[i], &sp[j]);
            }
        }
        let (t, p) = (1200.0, 101_325.0);
        let dbin = binary_diffusion(&sp[0], &sp[1], t, p);
        let mut d = [0.0; 2];
        let mut th = [0.0; 2];
        for y0 in [1e-9, 0.02, 0.3, 0.9] {
            mixture_diffusion(&sp, &pairs, &[y0, 1.0 - y0], t, p, &mut d, Some(&mut th));
            let w = [sp[0].molar_mass, sp[1].molar_mass];
            let wbar = 1.0 / (y0 / w[0] + (1.0 - y0) / w[1]);
            for k in 0..2 {
                let expect = dbin * w[1 - k] / wbar;
                // the 1e-12 mole-fraction floor moves the value by ~1e-11
                assert!(
                    (d[k] / expect - 1.0).abs() < 1e-9,
                    "y0 {y0} k {k}: {} {expect}",
                    d[k]
                );
            }
            // only H2 is light; its ratio is θ X_H2 X_N2
            assert_eq!(th[1], 0.0);
            assert!(th[0] < 0.0);
        }
        // three species: (1 - X_k)/(1 - Y_k) D_km is a mole-fraction
        // weighted harmonic mean of the binary values, so it lies between them
        let sp3 = [h2(), o2(), n2()];
        let mut p3 = [Pair::default(); 9];
        for i in 0..3 {
            for j in 0..3 {
                p3[i * 3 + j] = pair(&sp3[i], &sp3[j]);
            }
        }
        let mut d3 = [0.0; 3];
        let y3 = [0.02, 0.23, 0.75];
        mixture_diffusion(&sp3, &p3, &y3, t, p, &mut d3, None);
        let wbar = 1.0 / (0..3).map(|i| y3[i] / sp3[i].molar_mass).sum::<f64>();
        let x0 = y3[0] * wbar / sp3[0].molar_mass;
        let h = d3[0] * (1.0 - x0) / (1.0 - y3[0]);
        let a = binary_diffusion(&sp3[0], &sp3[1], t, p);
        let b = binary_diffusion(&sp3[0], &sp3[2], t, p);
        assert!(h > a.min(b) && h < a.max(b), "{h} {a} {b}");
    }
}

#[cfg(test)]
mod range_tests {
    use super::*;

    fn n2() -> Species {
        Species {
            molar_mass: 0.0280134,
            t_range: [300.0, 1000.0, 5000.0],
            low: [
                3.298677,
                0.0014082404,
                -3.963222e-06,
                5.641515e-09,
                -2.444854e-12,
                -1020.8999,
                3.950372,
            ],
            high: [
                2.92664,
                0.0014879768,
                -5.68476e-07,
                1.0097038e-10,
                -6.753351e-15,
                -922.7977,
                5.980528,
            ],
            well_depth: 97.53,
            diameter: 3.621,
            dipole: 0.0,
            geometry: 1,
        }
    }

    #[test]
    fn enthalpy_follows_the_held_heat_capacity_outside_the_data_range() {
        let s = n2();
        let h = |t: f64| R / s.molar_mass * t * s.h_over_rt(t);
        // below T_min (300 K) and above T_max (5000 K): dh/dT = c_p of the edge
        for (t, e) in [(280.0, 300.0), (250.0, 300.0), (5200.0, 5000.0)] {
            let d = (h(t + 0.5) - h(t - 0.5)) / 1.0;
            assert!(
                (d - s.cp(e)).abs() < 1e-6 * s.cp(e),
                "{t}: {d} vs {}",
                s.cp(e)
            );
        }
        // continuous at the edges
        for e in [300.0, 5000.0] {
            assert!((h(e - 1e-9) - h(e + 1e-9)).abs() < 1e-3, "{e}");
        }
        // inside the range unchanged: dh/dT = c_p
        let d = (h(400.5) - h(399.5)) / 1.0;
        assert!((d - s.cp(400.0)).abs() < 1e-3 * s.cp(400.0));
    }

    #[test]
    fn a_condensed_species_adds_mass_and_heat_capacity_but_no_gas() {
        let gas = n2();
        let mut liq = n2();
        liq.geometry = CONDENSED;
        liq.low = [9.0601165, 0.0, 0.0, 0.0, 0.0, -37078.721, -43.207839];
        liq.high = liq.low;
        liq.t_range = [200.0, 373.15, 647.096];
        liq.molar_mass = 0.01801528;
        let t = 300.0;
        let pure = mixture(&[gas, liq], &[1.0, 0.0], t);
        let fog = mixture(&[gas, liq], &[0.99, 0.01], t);
        // the gas part alone sets μ and λ; the molar mass is that of the
        // density of a dusty gas, ρ = p M/(R T) with 1/M = Σ_gas Y_i/M_i
        assert!((fog.molar_mass - pure.molar_mass / 0.99).abs() < 1e-15);
        assert!((fog.viscosity - pure.viscosity).abs() < 1e-18);
        assert!((fog.conductivity - pure.conductivity).abs() < 1e-15);
        // c_p by mass
        let cp = 0.99 * gas.cp(t) + 0.01 * liq.cp(t);
        assert!((fog.cp - cp).abs() < 1e-9 * cp);
        assert!((liq.cp(t) - 4181.4).abs() < 1.0, "{}", liq.cp(t));
        let mut pairs = [0.0; 4];
        wilke_pairs(&[gas, liq], &mut pairs);
        let w = mixture_with(&[gas, liq], &pairs, &[0.99, 0.01], t);
        assert!((w.viscosity - fog.viscosity).abs() < 1e-12 * fog.viscosity);
        assert!((w.molar_mass - fog.molar_mass).abs() < 1e-15);
    }
}
