//! The laws of plastics (step 41) and their steps per cell or face on the
//! device (GPU plan, plastics stages P1, P4, P6 and P7): the viscosity by
//! shear rate, temperature and pressure, the orientation of short fibres,
//! the cure of resins, the crystallisation and the bubbles of a foam.
//!
//! The laws are checked where a case is read (`foehncraft-flow`:
//! `rheology.rs`, `fibres.rs`, `cure.rs`, `crystallisation.rs`) and carried
//! here as plain numbers; the host uses the same functions, so that a run
//! on a GPU has the numbers of the CPU (D31). Every output is written by one
//! index.

use crate::entry::{Entry, Mesh, Raw, Raw3, RawGrad};
use crate::ld;
use foehncraft_core::math;

/// The gas constant (J/(mol K)).
const R: f64 = 8.314_462_618;

/// eˣ − 1, also for small x.
#[inline(always)]
fn exp_m1(x: f64) -> f64 {
    if x > -0.01 && x < 0.01 {
        // the next term is below 10⁻¹⁵ of the sum
        x * (1.0 + x / 2.0 * (1.0 + x / 3.0 * (1.0 + x / 4.0 * (1.0 + x / 5.0 * (1.0 + x / 6.0)))))
    } else {
        math::exp(x) - 1.0
    }
}

#[inline(always)]
fn clamp(x: f64, lo: f64, hi: f64) -> f64 {
    if x < lo {
        lo
    } else if x > hi {
        hi
    } else {
        x
    }
}

/// η = k γ̇ⁿ⁻¹ (`c` = k, n).
pub const CURVE_POWER: u64 = 0;
/// Cross (`c` = η₀, τ*, n, η∞).
pub const CURVE_CROSS: u64 = 1;
/// Carreau and Yasuda (`c` = η₀, η∞, λ, a, n).
pub const CURVE_CARREAU: u64 = 2;
/// Herschel and Bulkley with Papanastasiou's regularisation (`c` = τ_y, m,
/// k, n).
pub const CURVE_HERSCHEL: u64 = 3;
/// Cross with the zero-shear viscosity of Williams, Landel and Ferry (`c` =
/// D₁, D₂, D₃, A₁, A₂, τ*, n).
pub const CURVE_CROSS_WLF: u64 = 4;
/// Casson with Papanastasiou's regularisation (`c` = τ_y, m, η_p).
pub const CURVE_CASSON: u64 = 5;
/// No change of the curve with the temperature.
pub const SHIFT_NONE: u64 = 0;
/// Arrhenius (`s` = E, T_ref).
pub const SHIFT_ARRHENIUS: u64 = 1;
/// Williams, Landel and Ferry (`s` = C₁, C₂, T_ref).
pub const SHIFT_WLF: u64 = 2;

/// A viscosity law η(γ̇, T, p).
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct ViscosityLaw {
    /// The curve ([`CURVE_POWER`] …).
    pub curve: u64,
    /// Its numbers.
    pub c: [f64; 7],
    /// The change with the temperature ([`SHIFT_NONE`] …).
    pub shift: u64,
    /// Its numbers.
    pub s: [f64; 3],
    /// The pressure coefficient (1/Pa).
    pub beta: f64,
    /// Its reference pressure (Pa).
    pub p_ref: f64,
    /// The smallest shear rate the law sees (1/s).
    pub rate_floor: f64,
    /// The bounds of η (Pa s).
    pub min: f64,
    /// The upper bound.
    pub max: f64,
    /// Below this temperature (K) η is `max`.
    pub no_flow: f64,
}

/// η₀ / (1 + (η₀ γ̇/τ*)¹⁻ⁿ).
#[inline(always)]
fn cross(eta0: f64, tau: f64, n: f64, rate: f64) -> f64 {
    eta0 / (1.0 + math::pow(eta0 * rate / tau, 1.0 - n))
}

impl ViscosityLaw {
    /// The factor a(T, p) by which the curve moves along the line of
    /// constant stress.
    #[inline(always)]
    fn moved(&self, t: f64, p: f64) -> f64 {
        let s = self.s;
        let a_t = if self.shift == SHIFT_ARRHENIUS {
            let t = if t > 1.0 { t } else { 1.0 };
            math::exp(s[0] / R * (1.0 / t - 1.0 / s[1]))
        } else if self.shift == SHIFT_WLF {
            // below T_ref − C₂ the law has no meaning: the melt is glass
            let d = s[1] + t - s[2];
            if d <= 0.0 {
                return f64::INFINITY;
            }
            math::pow(10.0, -s[0] * (t - s[2]) / d)
        } else {
            1.0
        };
        if self.beta > 0.0 {
            a_t * math::exp(self.beta * (p - self.p_ref))
        } else {
            a_t
        }
    }

    /// The curve at the reference temperature and pressure.
    #[inline(always)]
    fn reference(&self, rate: f64) -> f64 {
        let c = self.c;
        if self.curve == CURVE_POWER {
            c[0] * math::pow(rate, c[1] - 1.0)
        } else if self.curve == CURVE_CROSS {
            // η₀ and τ* set where the thinning starts, whatever η∞
            c[3] + (1.0 - c[3] / c[0]) * cross(c[0], c[1], c[2], rate)
        } else if self.curve == CURVE_CARREAU {
            c[1] + (c[0] - c[1])
                * math::pow(1.0 + math::pow(c[2] * rate, c[3]), (c[4] - 1.0) / c[3])
        } else if self.curve == CURVE_CASSON {
            let root = math::sqrt(c[2]) + math::sqrt(c[0] * -exp_m1(-c[1] * rate) / rate);
            root * root
        } else {
            c[0] * -exp_m1(-c[1] * rate) / rate + c[2] * math::pow(rate, c[3] - 1.0)
        }
    }

    /// η (Pa s) at the shear rate `rate` (1/s), the temperature `t` (K) and
    /// the absolute pressure `p` (Pa).
    #[inline(always)]
    pub fn viscosity(&self, rate: f64, t: f64, p: f64) -> f64 {
        if t < self.no_flow {
            return self.max;
        }
        let rate = if rate > self.rate_floor {
            rate
        } else {
            self.rate_floor
        };
        let eta = if self.curve == CURVE_CROSS_WLF {
            let [d1, d2, d3, a1, a2, tau, n] = self.c;
            let p = if p > 0.0 { p } else { 0.0 };
            let dt = t - (d2 + d3 * p);
            if dt <= 0.0 {
                return self.max;
            }
            cross(d1 * math::exp(-a1 * dt / (a2 + d3 * p + dt)), tau, n, rate)
        } else {
            let a = self.moved(t, p);
            if !a.is_finite() {
                return self.max;
            }
            a * self.reference(a * rate)
        };
        if eta.is_nan() {
            self.max
        } else {
            clamp(eta, self.min, self.max)
        }
    }
}

/// A₄ = A A.
pub const CLOSURE_QUADRATIC: u64 = 0;
/// Linear in A.
pub const CLOSURE_LINEAR: u64 = 1;
/// The mix of the two of Advani and Tucker.
pub const CLOSURE_HYBRID: u64 = 2;
/// The largest strain of one substep of the fibres.
const FIBRE_SUBSTEP: f64 = 0.05;
/// The most substeps of the fibres in one time step.
const FIBRE_MOST: f64 = 2000.0;

/// The law of Folgar and Tucker for the orientation tensor of short fibres
/// (components xx, yy, zz, xy, yz, zx).
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct FibreLaw {
    /// C_I.
    pub interaction: f64,
    /// ξ.
    pub shape: f64,
    /// The closure ([`CLOSURE_QUADRATIC`] …).
    pub closure: u64,
    /// The orientation where no melt is.
    pub initial: [f64; 6],
}

#[inline(always)]
fn matrix(a: &[f64; 6]) -> [[f64; 3]; 3] {
    [[a[0], a[3], a[5]], [a[3], a[1], a[4]], [a[5], a[4], a[2]]]
}

/// The determinant of a 3 × 3 matrix.
#[inline(always)]
pub fn det(m: &[[f64; 3]; 3]) -> f64 {
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}

#[inline(always)]
fn mul(x: &[[f64; 3]; 3], y: &[[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mut o = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            o[i][j] = x[i][0] * y[0][j] + x[i][1] * y[1][j] + x[i][2] * y[2][j];
        }
    }
    o
}

#[inline(always)]
fn moved(a: &[f64; 6], k: &[f64; 6], h: f64) -> [f64; 6] {
    let mut o = *a;
    for i in 0..6 {
        o[i] += h * k[i];
    }
    o
}

impl FibreLaw {
    /// dA/dt of the orientation `a` in the velocity gradient `l`
    /// (`l[i][j]` = ∂u_i/∂x_j, 1/s).
    #[inline(always)]
    pub fn rate(&self, a: &[f64; 6], l: &[[f64; 3]; 3]) -> [f64; 6] {
        let m = matrix(a);
        let mut d = [[0.0; 3]; 3];
        let mut w = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                d[i][j] = 0.5 * (l[i][j] + l[j][i]);
                w[i][j] = 0.5 * (l[i][j] - l[j][i]);
            }
        }
        let (wa, aw, da, ad) = (mul(&w, &m), mul(&m, &w), mul(&d, &m), mul(&m, &d));
        let mut a_d = 0.0; // A : D
        let mut dd = 0.0;
        for i in 0..3 {
            for j in 0..3 {
                a_d += m[i][j] * d[i][j];
                dd += d[i][j] * d[i][j];
            }
        }
        let trace = d[0][0] + d[1][1] + d[2][2];
        let shear = math::sqrt(2.0 * dd);
        // the share of the quadratic closure
        let f = if self.closure == CLOSURE_QUADRATIC {
            1.0
        } else if self.closure == CLOSURE_LINEAR {
            0.0
        } else {
            clamp(1.0 - 27.0 * det(&m), 0.0, 1.0)
        };
        let mut o = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                let unit = if i == j { 1.0 } else { 0.0 };
                let quadratic = m[i][j] * a_d;
                let linear = -(unit * trace + 2.0 * d[i][j]) / 35.0
                    + (m[i][j] * trace + unit * a_d + 2.0 * (ad[i][j] + da[i][j])) / 7.0;
                let closed = f * quadratic + (1.0 - f) * linear;
                o[i][j] = wa[i][j] - aw[i][j]
                    + self.shape * (da[i][j] + ad[i][j] - 2.0 * closed)
                    + 2.0 * self.interaction * shear * (unit - 3.0 * m[i][j]);
            }
        }
        [o[0][0], o[1][1], o[2][2], o[0][1], o[1][2], o[2][0]]
    }

    /// The orientation `a` after `dt` seconds in the velocity gradient `l`:
    /// classical Runge-Kutta substeps of at most 0.05 of strain, the
    /// trace set back to 1.
    #[inline(always)]
    pub fn after(&self, a: &[f64; 6], l: &[[f64; 3]; 3], dt: f64) -> [f64; 6] {
        let mut size = 0.0;
        for row in l {
            for v in row {
                size += v * v;
            }
        }
        let strain = math::sqrt(size) * dt;
        if !(strain > 0.0 && strain.is_finite()) {
            return *a;
        }
        let n = clamp(math::ceil(strain / FIBRE_SUBSTEP), 1.0, FIBRE_MOST);
        let h = dt / n;
        let mut a = *a;
        for _ in 0..n as u32 {
            let k1 = self.rate(&a, l);
            let k2 = self.rate(&moved(&a, &k1, 0.5 * h), l);
            let k3 = self.rate(&moved(&a, &k2, 0.5 * h), l);
            let k4 = self.rate(&moved(&a, &k3, h), l);
            for i in 0..6 {
                a[i] += h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
            }
            let trace = a[0] + a[1] + a[2];
            if trace > 0.0 {
                for v in &mut a {
                    *v /= trace;
                }
            }
        }
        a
    }
}

/// The largest degree of cure of one substep at the fastest rate.
const CURE_SUBSTEP: f64 = 0.02;
/// The viscosity factor of a resin past its gel point: the cap of the
/// viscosity law is what holds it.
pub const GELLED: f64 = 1.0e30;

/// The cure of Kamal and Sourour with an induction time and the viscosity
/// of Castro and Macosko.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct CureLaw {
    /// A₁ (1/s), E₁ (J/mol).
    pub first: [f64; 2],
    /// A₂, E₂.
    pub second: [f64; 2],
    /// The exponents.
    pub m: f64,
    /// The exponent of 1 − α.
    pub n: f64,
    /// 1 with an induction time.
    pub waits: u64,
    /// t₀ (s), E_i (J/mol) of the induction time.
    pub induction: [f64; 2],
    /// ΔH (J/kg).
    pub heat: f64,
    /// 1 where the viscosity follows the cure.
    pub gels: u64,
    /// α_g, C₁, C₂.
    pub viscosity: [f64; 3],
    /// The degree of cure where no resin is.
    pub initial: f64,
}

impl CureLaw {
    /// k₁ and k₂ (1/s) at the temperature `t` (K).
    #[inline(always)]
    pub fn rates(&self, t: f64) -> [f64; 2] {
        let k = |a: f64, e: f64| {
            if a > 0.0 && t > 0.0 {
                a * math::exp(-e / (R * t))
            } else {
                0.0
            }
        };
        [
            k(self.first[0], self.first[1]),
            k(self.second[0], self.second[1]),
        ]
    }

    /// dα/dt (1/s) at the degree of cure `alpha` with the constants `k`.
    #[inline(always)]
    fn at(&self, alpha: f64, k: [f64; 2]) -> f64 {
        let a = clamp(alpha, 0.0, 1.0);
        let grown = if k[1] > 0.0 && a > 0.0 {
            k[1] * math::pow(a, self.m)
        } else {
            0.0
        };
        let left = 1.0 - a;
        if left <= 0.0 {
            return 0.0;
        }
        (k[0] + grown) * math::pow(left, self.n)
    }

    /// dα/dt (1/s) at the degree of cure `alpha` and the temperature `t`
    /// (K), once the induction time is over.
    #[inline(always)]
    pub fn rate(&self, alpha: f64, t: f64) -> f64 {
        self.at(alpha, self.rates(t))
    }

    /// The induction time (s) at the temperature `t` (K); 0 without one.
    #[inline(always)]
    pub fn induction_time(&self, t: f64) -> f64 {
        if self.waits == 0 {
            0.0
        } else if t > 0.0 {
            self.induction[0] * math::exp(self.induction[1] / (R * t))
        } else {
            f64::INFINITY
        }
    }

    /// The degree of cure and the induction integral after the time `dt`
    /// (s) at the temperature `t` (K), from `alpha` and `waited`.
    #[inline(always)]
    pub fn after(&self, alpha: f64, waited: f64, t: f64, dt: f64) -> (f64, f64) {
        if dt <= 0.0 || dt.is_nan() {
            return (alpha, waited);
        }
        let mut left = dt;
        let mut waited = waited;
        if self.waits != 0 && waited < 1.0 {
            let ti = self.induction_time(t);
            let need = (1.0 - waited) * ti;
            if need >= left {
                return (alpha, waited + left / ti);
            }
            waited = 1.0;
            left -= need;
        }
        let mut a = clamp(alpha, 0.0, 1.0);
        // the rate is largest where α^m (1 − α)^n is: a bound from the
        // rate at the start and the two constants
        let k = self.rates(t);
        let (now, most) = (self.at(a, k), k[0] + k[1]);
        let bound = if now > most { now } else { most };
        let steps = clamp(math::ceil(left * bound / CURE_SUBSTEP), 1.0, 100_000.0);
        let h = left / steps;
        for _ in 0..steps as u32 {
            let s1 = self.at(a, k);
            let s2 = self.at(a + 0.5 * h * s1, k);
            let s3 = self.at(a + 0.5 * h * s2, k);
            let s4 = self.at(a + h * s3, k);
            a = clamp(a + h * (s1 + 2.0 * s2 + 2.0 * s3 + s4) / 6.0, 0.0, 1.0);
        }
        (a, waited)
    }

    /// The factor of the viscosity at the degree of cure `alpha`.
    #[inline(always)]
    pub fn viscosity_factor(&self, alpha: f64) -> f64 {
        let [g, c1, c2] = self.viscosity;
        if self.gels == 0 || alpha <= 0.0 {
            1.0
        } else if alpha >= g {
            GELLED
        } else {
            let f = math::pow(g / (g - alpha), c1 + c2 * alpha);
            if f < GELLED { f } else { GELLED }
        }
    }
}

/// K(T) of Hoffman and Lauritzen (`k` = K₀, U/R, T∞, T_m, K_g, c, 1 with
/// the correction of the undercooling).
pub const CRYSTAL_HOFFMAN: u64 = 0;
/// K(T) as a bell curve (`k` = K_max, T_max, width at half height).
pub const CRYSTAL_GAUSSIAN: u64 = 1;

/// The crystallisation of Nakamura, χ = 1 − exp(−θⁿ), dθ/dt = K(T).
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct CrystalLaw {
    /// [`CRYSTAL_HOFFMAN`] or [`CRYSTAL_GAUSSIAN`].
    pub kind: u64,
    /// The numbers of K(T).
    pub k: [f64; 7],
    /// The Avrami exponent.
    pub n: f64,
    /// 1 where the viscosity follows the crystallinity.
    pub thickens: u64,
    /// f, h, m of the viscosity factor.
    pub viscosity: [f64; 3],
}

impl CrystalLaw {
    /// K (1/s) at the temperature `t` (K).
    #[inline(always)]
    pub fn rate(&self, t: f64) -> f64 {
        let k = self.k;
        if self.kind == CRYSTAL_HOFFMAN {
            let [k0, u, t_inf, t_m, kg, more, corrected] = k;
            if t > t_inf && t < t_m {
                let f = if corrected > 0.0 {
                    2.0 * t / (t + t_m)
                } else {
                    1.0
                };
                k0 * math::exp(more * (t_m - t) - u / (t - t_inf) - kg / (f * t * (t_m - t)))
            } else {
                0.0
            }
        } else {
            let x = (t - k[1]) / k[2];
            k[0] * math::exp(-4.0 * core::f64::consts::LN_2 * x * x)
        }
    }

    /// The relative crystallinity χ of θ = ∫ K dt.
    #[inline(always)]
    pub fn relative(&self, theta: f64) -> f64 {
        if theta > 0.0 {
            -exp_m1(-math::pow(theta, self.n))
        } else {
            0.0
        }
    }

    /// The factor of the viscosity at the relative crystallinity `chi`.
    #[inline(always)]
    pub fn viscosity_factor(&self, chi: f64) -> f64 {
        let [f, h, m] = self.viscosity;
        if self.thickens != 0 && chi > 0.0 {
            1.0 + f * math::exp(-h / math::pow(chi, m))
        } else {
            1.0
        }
    }
}

/// γ̇ = √(2 D:D) of a velocity gradient.
#[inline(always)]
pub fn shear_rate(g: &[[f64; 3]; 3]) -> f64 {
    let mut s = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            let d = 0.5 * (g[i][j] + g[j][i]);
            s += d * d;
        }
    }
    math::sqrt(2.0 * s)
}

/// [`MeltViscosity`] over the cells: `out` = η, `rate` = γ̇ of the output.
pub const VISCOSITY_CELLS: u64 = 0;
/// [`MeltViscosity`] over the faces: `out` = the viscosity of the momentum
/// equations.
pub const VISCOSITY_FACES: u64 = 1;

/// Arguments of [`MeltViscosity`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct MeltViscosityArgs {
    /// Mesh (connectivity, centroids, weights, periodic shifts).
    pub m: Mesh,
    /// [`VISCOSITY_CELLS`] or [`VISCOSITY_FACES`].
    pub op: u64,
    /// The law.
    pub law: ViscosityLaw,
    /// The velocity gradients per cell.
    pub g: RawGrad,
    /// The velocity per cell.
    pub u: Raw3,
    /// The velocity per boundary face.
    pub ub: Raw3,
    /// The temperature per cell (empty: `t0` everywhere).
    pub t: Raw<f64>,
    /// The pressure per cell without `p0` (empty: 0).
    pub p: Raw<f64>,
    /// The temperature of a run without an energy equation (K).
    pub t0: f64,
    /// What makes the pressure absolute (Pa).
    pub p0: f64,
    /// The factor of the crystals per cell (empty: 1).
    pub grown: Raw<f64>,
    /// The factor of the cure per cell (empty: 1).
    pub cured: Raw<f64>,
    /// The under-relaxation of the faces.
    pub relax: f64,
    /// The largest factor by which a face changes (0: no limit).
    pub limit: f64,
    /// η of the last update per face, updated in place (faces).
    pub last: Raw<f64>,
    /// α per face of two fluids (empty: one fluid).
    pub alpha: Raw<f64>,
    /// The phase (0 or 1) that has the law.
    pub phase: u64,
    /// The viscosity of the other phase (Pa s).
    pub other: f64,
    /// Two melts: 1, and the other phase has `other_law` in place of `other`.
    pub both: u64,
    /// The law of the other phase.
    pub other_law: ViscosityLaw,
    /// α per cell of two fluids (empty: one fluid).
    pub share: Raw<f64>,
    /// Output: η per cell or face.
    pub out: Raw<f64>,
    /// Output (cells): γ̇.
    pub rate: Raw<f64>,
}

/// The viscosity of a melt from the velocity gradient, the temperature and
/// the pressure. On a face the gradient is the interpolated one with the
/// compact difference along the line of the centroids, so that the wall
/// friction η(γ̇) γ̇ is that of the difference to the wall it is used with.
pub struct MeltViscosity;
impl Entry for MeltViscosity {
    type Args = MeltViscosityArgs;
    const NAME: &'static str = "melt_viscosity";
    #[inline(always)]
    unsafe fn run(f: usize, a: &MeltViscosityArgs) {
        // SAFETY: guaranteed by the caller: f below the number of cells or
        // faces; the arrays of the mesh, the fields per cell and the ones
        // per face cover their indices; `out[f]`, `rate[f]` and `last[f]`
        // are written by index f only.
        unsafe {
            let at = |x: &Raw<f64>, c: usize, none: f64| {
                if x.len > 0 { ld(x.get(), c) } else { none }
            };
            let thick = |c: usize| at(&a.grown, c, 1.0) * at(&a.cured, c, 1.0);
            let t_at = |c: usize| at(&a.t, c, a.t0);
            let p_at = |c: usize| a.p0 + at(&a.p, c, 0.0);
            let grad = |c: usize| {
                let mut g = [[0.0; 3]; 3];
                for (row, b) in g.iter_mut().zip(&a.g.g) {
                    *row = [ld(b.x.get(), c), ld(b.y.get(), c), ld(b.z.get(), c)];
                }
                g
            };
            let cap = a.law.max;
            let capped = |e: f64| if e < cap { e } else { cap };
            if a.op == VISCOSITY_CELLS {
                let r = shear_rate(&grad(f));
                *a.rate.out().add(f) = r;
                let mut eta = capped(thick(f) * a.law.viscosity(r, t_at(f), p_at(f)));
                if a.both == 1 {
                    let s = share(ld(a.share.get(), f), a.phase);
                    eta = s * eta + (1.0 - s) * a.other_law.viscosity(r, t_at(f), p_at(f));
                }
                *a.out.out().add(f) = eta;
                return;
            }
            let three = |v: &Raw3, c: usize| [ld(v.x.get(), c), ld(v.y.get(), c), ld(v.z.get(), c)];
            let (ni, periodic) = (a.m.n_interior as usize, a.m.periodic as usize);
            let o = ld(a.m.owner.get(), f) as usize;
            let mut g = grad(o);
            let (xo, uo) = (three(&a.m.cell_centroid, o), three(&a.u, o));
            let (mut dx, un, tf, pf, compact, factor, alpha);
            let two = a.alpha.len > 0;
            if f < ni {
                let n = ld(a.m.neighbour.get(), f) as usize;
                let w = ld(a.m.weight.get(), f);
                let gn = grad(n);
                for (r, s) in g.iter_mut().zip(&gn) {
                    for (v, x) in r.iter_mut().zip(s) {
                        *v = w * *v + (1.0 - w) * x;
                    }
                }
                dx = three(&a.m.cell_centroid, n);
                for (x, o) in dx.iter_mut().zip(&xo) {
                    *x -= o;
                }
                if f >= periodic {
                    let s = three(&a.m.shift, f - periodic);
                    for (x, s) in dx.iter_mut().zip(&s) {
                        *x += s;
                    }
                }
                un = three(&a.u, n);
                tf = w * t_at(o) + (1.0 - w) * t_at(n);
                pf = w * p_at(o) + (1.0 - w) * p_at(n);
                factor = w * thick(o) + (1.0 - w) * thick(n);
                // between two cells the α of the cells, not the one that the
                // flux carried: that is 0 or 1 beside a front, also on a
                // face that nothing crosses, and a cell of melt and gas
                // between two such faces would feel no friction at all
                alpha = if two {
                    w * ld(a.share.get(), o) + (1.0 - w) * ld(a.share.get(), n)
                } else {
                    1.0
                };
                // the velocity beyond a turned periodic pair is turned too
                compact = !(a.m.turn.len > 0 && f >= periodic);
            } else {
                dx = three(&a.m.face_centroid, f);
                for (x, o) in dx.iter_mut().zip(&xo) {
                    *x -= o;
                }
                un = three(&a.ub, f - ni);
                tf = t_at(o);
                pf = p_at(o);
                factor = thick(o);
                alpha = at(&a.alpha, f, 1.0);
                compact = true;
            }
            let d2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];
            if compact && d2 > 0.0 {
                for i in 0..3 {
                    let r = g[i];
                    let c = (un[i] - uo[i] - r[0] * dx[0] - r[1] * dx[1] - r[2] * dx[2]) / d2;
                    for (v, x) in g[i].iter_mut().zip(&dx) {
                        *v += c * x;
                    }
                }
            }
            let r = shear_rate(&g);
            let eta = capped(factor * a.law.viscosity(r, tf, pf));
            let old = ld(a.last.get(), f);
            let mut new = eta;
            if a.relax < 1.0 || a.limit > 0.0 {
                new = old + a.relax * (eta - old);
                if a.limit > 0.0 {
                    new = clamp(new, old / a.limit, old * a.limit);
                }
            }
            *a.last.out().add(f) = new;
            // two fluids: the law is that of one phase, mixed by α like a
            // constant (or like the law of the other phase)
            let other = if a.both == 1 {
                a.other_law.viscosity(r, tf, pf)
            } else {
                a.other
            };
            *a.out.out().add(f) = if two {
                let s = share(alpha, a.phase);
                s * new + (1.0 - s) * other
            } else {
                new
            };
        }
    }
}

/// Arguments of [`FibreStep`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct FibreStepArgs {
    /// The law.
    pub law: FibreLaw,
    /// The velocity gradients per cell.
    pub g: RawGrad,
    /// The time step (s).
    pub dt: f64,
    /// α of the melt per cell (empty: melt everywhere).
    pub melt: Raw<f64>,
    /// The six components per cell, updated in place.
    pub a: [Raw<f64>; 6],
}

/// The fibres of cell `c` after a time step ([`FibreLaw::after`]); the
/// initial orientation where no melt is.
pub struct FibreStep;
impl Entry for FibreStep {
    type Args = FibreStepArgs;
    const NAME: &'static str = "fibre_step";
    #[inline(always)]
    unsafe fn run(c: usize, a: &FibreStepArgs) {
        // SAFETY: guaranteed by the caller: every array covers cell c, and
        // the components of c are written by index c only.
        unsafe {
            let mut now = a.law.initial;
            if a.melt.len == 0 || ld(a.melt.get(), c) >= 0.5 {
                let mut l = [[0.0; 3]; 3];
                for (row, b) in l.iter_mut().zip(&a.g.g) {
                    *row = [ld(b.x.get(), c), ld(b.y.get(), c), ld(b.z.get(), c)];
                }
                for (v, b) in now.iter_mut().zip(&a.a) {
                    *v = ld(b.get(), c);
                }
                now = a.law.after(&now, &l, a.dt);
            }
            for (v, b) in now.iter().zip(&a.a) {
                *b.out().add(c) = *v;
            }
        }
    }
}

/// The share of the phase `phase` in a cell of α.
#[inline(always)]
fn share(alpha: f64, phase: u64) -> f64 {
    if phase == 0 { alpha } else { 1.0 - alpha }
}

/// Arguments of [`CureStep`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct CureStepArgs {
    /// The law.
    pub law: CureLaw,
    /// The time step (s).
    pub dt: f64,
    /// The density of the resin (kg/m³).
    pub rho: f64,
    /// The phase (0 or 1) that cures.
    pub phase: u64,
    /// α per cell.
    pub alpha: Raw<f64>,
    /// The temperature per cell (K).
    pub t: Raw<f64>,
    /// Cell volumes.
    pub volume: Raw<f64>,
    /// The degree of cure per cell, updated in place.
    pub cure: Raw<f64>,
    /// The induction integral per cell, updated in place (empty: none).
    pub waited: Raw<f64>,
    /// Output: the heat set free per cell (W; empty: none).
    pub heat: Raw<f64>,
    /// Output: the viscosity factor per cell (empty: none).
    pub factor: Raw<f64>,
}

/// The cure of cell `c` over a time step at its temperature
/// ([`CureLaw::after`]).
pub struct CureStep;
impl Entry for CureStep {
    type Args = CureStepArgs;
    const NAME: &'static str = "cure_step";
    #[inline(always)]
    unsafe fn run(c: usize, a: &CureStepArgs) {
        // SAFETY: guaranteed by the caller: every array covers cell c and
        // is written at c by index c only.
        unsafe {
            let s = share(ld(a.alpha.get(), c), a.phase);
            let waits = a.waited.len > 0;
            // the other phase does not cure
            let (mut now, mut waited, mut heat) = (a.law.initial, 0.0, 0.0);
            if s >= 0.5 {
                let before = clamp(ld(a.cure.get(), c), 0.0, 1.0);
                let w = if waits { ld(a.waited.get(), c) } else { 1.0 };
                (now, waited) = a.law.after(before, w, ld(a.t.get(), c), a.dt);
                heat = a.rho * s * ld(a.volume.get(), c) * a.law.heat * (now - before) / a.dt;
            }
            *a.cure.out().add(c) = now;
            if waits {
                *a.waited.out().add(c) = waited;
            }
            if a.heat.len > 0 {
                *a.heat.out().add(c) = heat;
            }
            if a.factor.len > 0 {
                *a.factor.out().add(c) = a.law.viscosity_factor(now);
            }
        }
    }
}

/// Arguments of [`CrystalStep`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct CrystalStepArgs {
    /// The law.
    pub law: CrystalLaw,
    /// The time step (s).
    pub dt: f64,
    /// ρ X∞ ΔH (J/m³ of the phase).
    pub latent: f64,
    /// The phase (0 or 1) that crystallises.
    pub phase: u64,
    /// α per cell.
    pub alpha: Raw<f64>,
    /// The temperature per cell (K).
    pub t: Raw<f64>,
    /// Cell volumes.
    pub volume: Raw<f64>,
    /// θ per cell.
    pub theta: Raw<f64>,
    /// Output: χ per cell.
    pub chi: Raw<f64>,
    /// Output: the heat set free per cell in the step (W; empty: none).
    pub heat: Raw<f64>,
    /// Output: the viscosity factor per cell (empty: none).
    pub factor: Raw<f64>,
}

/// The crystals of cell `c` from θ and the heat of the step that θ just
/// made, χ(θ) − χ(θ − K Δt).
pub struct CrystalStep;
impl Entry for CrystalStep {
    type Args = CrystalStepArgs;
    const NAME: &'static str = "crystal_step";
    #[inline(always)]
    unsafe fn run(c: usize, a: &CrystalStepArgs) {
        // SAFETY: guaranteed by the caller: every array covers cell c and
        // is written at c by index c only.
        unsafe {
            let theta = ld(a.theta.get(), c);
            let chi = a.law.relative(theta);
            *a.chi.out().add(c) = chi;
            if a.heat.len > 0 {
                let s = share(ld(a.alpha.get(), c), a.phase);
                let before = a.law.relative(theta - a.law.rate(ld(a.t.get(), c)) * a.dt);
                *a.heat.out().add(c) = a.latent * s * ld(a.volume.get(), c) * (chi - before) / a.dt;
            }
            if a.factor.len > 0 {
                *a.factor.out().add(c) = a.law.viscosity_factor(chi);
            }
        }
    }
}

/// The constant C of the Tait equation.
pub const TAIT_C: f64 = 0.0894;
/// A constant compressibility and expansion (`c` = v_ref, κ, β, T_ref).
pub const PVT_CONSTANT: u64 = 0;
/// The two-domain Tait equation (`c` = b₁ to b₄ of the melt, then of the
/// solid, b₅ to b₉).
pub const PVT_TAIT: u64 = 1;

/// The law of the specific volume of a phase, v(T, p).
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct PvtLaw {
    /// [`PVT_CONSTANT`] or [`PVT_TAIT`].
    pub kind: u64,
    /// Its numbers.
    pub c: [f64; 13],
    /// The absolute pressure from which the law counts (Pa).
    pub p_ref: f64,
    /// The share by which the cavity widens per pascal (1/Pa; the give of
    /// the mould, 0: rigid).
    pub give: f64,
}

/// One domain of the Tait equation at a temperature: v at the reference
/// pressure, the pressure B, and the crystal term.
struct TaitState {
    v0: f64,
    b: f64,
    crystal: f64,
}

impl PvtLaw {
    /// The state of the Tait equation at the temperature `t` (K) and the
    /// pressure `p` (Pa) above the reference.
    #[inline(always)]
    fn tait(&self, t: f64, p: f64) -> TaitState {
        let [m1, m2, m3, m4, s1, s2, s3, s4, b5, b6, b7, b8, b9] = self.c;
        let molten = t > b5 + b6 * p;
        let (b1, b2, b3, b4) = if molten {
            (m1, m2, m3, m4)
        } else {
            (s1, s2, s3, s4)
        };
        let dt = t - b5;
        TaitState {
            v0: b1 + b2 * dt,
            b: b3 * math::exp(-b4 * dt),
            crystal: if molten || b7 == 0.0 {
                0.0
            } else {
                b7 * math::exp(b8 * dt - b9 * p)
            },
        }
    }

    /// The specific volume (m³/kg) at the temperature `t` (K) and the
    /// absolute pressure `p` (Pa).
    #[inline(always)]
    pub fn volume(&self, t: f64, p: f64) -> f64 {
        let p = p - self.p_ref;
        if self.kind == PVT_CONSTANT {
            let c = self.c;
            return c[0] * math::exp(c[2] * (t - c[3]) - c[1] * p);
        }
        let s = self.tait(t, p);
        // (below the reference pressure the line of the last slope: a
        // logarithm has no value at −B)
        let squeeze = if p >= 0.0 {
            1.0 - TAIT_C * math::ln(1.0 + p / s.b)
        } else {
            1.0 - TAIT_C * p / s.b
        };
        s.v0 * squeeze + s.crystal
    }

    /// The compressibility κ = −(1/v) ∂v/∂p (1/Pa) at `t` (K) and the
    /// absolute pressure `p` (Pa).
    #[inline(always)]
    pub fn compressibility(&self, t: f64, p: f64) -> f64 {
        if self.kind == PVT_CONSTANT {
            return self.c[1];
        }
        let gauge = p - self.p_ref;
        let s = self.tait(t, gauge);
        let up = if gauge > 0.0 { gauge } else { 0.0 };
        (s.v0 * TAIT_C / (s.b + up) + self.c[12] * s.crystal) / self.volume(t, p)
    }

    /// The share by which the cavity is wider at the absolute pressure `p`
    /// (Pa) than at the reference pressure: the pressure opens the mould,
    /// a pressure below the reference does not close it.
    #[inline(always)]
    pub fn widening(&self, p: f64) -> f64 {
        let up = p - self.p_ref;
        if up > 0.0 { self.give * up } else { 0.0 }
    }

    /// The volume of the cavity at rest that a kilogram of the phase takes
    /// (m³/kg): v(T, p) over the widening of the cavity. The mesh keeps
    /// the shape of the cavity at rest.
    #[inline(always)]
    pub fn room(&self, t: f64, p: f64) -> f64 {
        self.volume(t, p) / (1.0 + self.widening(p))
    }

    /// −(1/r) ∂r/∂p of [`PvtLaw::room`] (1/Pa).
    #[inline(always)]
    pub fn room_compressibility(&self, t: f64, p: f64) -> f64 {
        // (at the reference pressure itself the cavity opens: a melt that
        // starts there and warms goes up)
        let open = if p >= self.p_ref { self.give } else { 0.0 };
        self.compressibility(t, p) + open / (1.0 + self.widening(p))
    }
}

/// The band of the pressure around the reference pressure of a `pvt` law
/// in which a void opens (Pa).
pub const VOID_BAND: f64 = 1000.0;
/// The largest rate at which gas takes the room of a shrinking melt, over
/// the rate at which the melt gives it up.
pub const VOID_SHARE: f64 = 2.0;

/// [`MeltVolume`]: v at the start of a step.
pub const VOLUME_START: u64 = 0;
/// [`MeltVolume`]: the terms of the pressure rows.
pub const VOLUME_ROWS: u64 = 1;
/// [`MeltVolume`]: the rates after the pressure solve.
pub const VOLUME_CORRECT: u64 = 2;

/// Arguments of [`MeltVolume`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct MeltVolumeArgs {
    /// Mesh (matrix layout, volumes).
    pub m: Mesh,
    /// [`VOLUME_START`], [`VOLUME_ROWS`] or [`VOLUME_CORRECT`].
    pub op: u64,
    /// The time step (s).
    pub dt: f64,
    /// α per cell.
    pub alpha: Raw<f64>,
    /// The pressure per cell (its correction with [`VOLUME_CORRECT`]).
    pub p: Raw<f64>,
    /// The temperature per cell (empty: the one of `seen` stays).
    pub t: Raw<f64>,
    /// 1 in the cells at venting walls that are open to the gas (empty:
    /// none).
    pub vent: Raw<f64>,
    /// The phase of the gas (0 or 1).
    pub gas: u64,
    /// The pressure behind the vents (Pa).
    pub outside: f64,
    /// The pressure at which the vents reach their full rate (Pa).
    pub scale: f64,
    /// The time steps in which a cell empties at the full rate.
    pub steps: f64,
    /// The rate of the vents (1/s) and its change with the pressure.
    pub vent_rate: Raw<f64>,
    /// See `vent_rate`.
    pub vent_slope: Raw<f64>,
    /// The law of the phase that can be compressed.
    pub law: PvtLaw,
    /// Its number (0 or 1).
    pub phase: u64,
    /// What makes the pressure absolute (Pa).
    pub operating: f64,
    /// The pressure below which a void opens (Pa).
    pub floor: f64,
    /// v at the start of the step (empty: no such phase).
    pub v_old: Raw<f64>,
    /// The temperature the last pressure solve saw.
    pub seen: Raw<f64>,
    /// The pressure of the last pressure solve.
    pub p_seen: Raw<f64>,
    /// The volume lost per cell volume and second, and its change with the
    /// pressure.
    pub rate: Raw<f64>,
    /// See `rate`.
    pub slope: Raw<f64>,
    /// The gas that comes in there (voids), and its change with the
    /// pressure.
    pub inflow: Raw<f64>,
    /// See `inflow`.
    pub give: Raw<f64>,
    /// The matrix of the pressure rows, updated in place.
    pub val: Raw<f64>,
    /// Their right-hand side, updated in place.
    pub rhs: Raw<f64>,
}

/// Venting walls and a phase that can be compressed in the pressure rows of
/// cell `c`: the volume that leaves the cell at the pressure of now on the
/// right-hand side, its change with the pressure on the diagonal, and the
/// rates of the corrected pressure.
pub struct MeltVolume;
impl Entry for MeltVolume {
    type Args = MeltVolumeArgs;
    const NAME: &'static str = "melt_volume";
    #[inline(always)]
    unsafe fn run(c: usize, a: &MeltVolumeArgs) {
        // SAFETY: guaranteed by the caller: every array that is not empty
        // covers cell c, `val` the matrix; an array is written at c (the
        // matrix at the diagonal of c) by index c only.
        unsafe {
            let squeezes = a.v_old.len > 0;
            if a.op == VOLUME_START {
                if squeezes {
                    *a.v_old.out().add(c) = a
                        .law
                        .room(ld(a.seen.get(), c), a.operating + ld(a.p.get(), c));
                }
                return;
            }
            let p = ld(a.p.get(), c);
            let add = |b: &Raw<f64>, x: f64| *b.out().add(c) = ld(b.get(), c) + x;
            if a.op == VOLUME_CORRECT {
                if a.vent.len > 0 {
                    add(&a.vent_rate, ld(a.vent_slope.get(), c) * p);
                }
                if squeezes {
                    add(&a.rate, ld(a.slope.get(), c) * p);
                    add(&a.p_seen, p);
                    // (as the pressure rows took it, with no bound: the
                    // volume account of the run books what the solve did)
                    add(&a.inflow, -(ld(a.give.get(), c) * p));
                }
                return;
            }
            let alpha = clamp(ld(a.alpha.get(), c), 0.0, 1.0);
            let v = ld(a.m.volume.get(), c);
            let diagonal = a.m.layout().pos(c, 0);
            let row = |leaves: f64, slope: f64| {
                add(&a.rhs, -leaves);
                *a.val.out().add(diagonal) = ld(a.val.get(), diagonal) + slope;
            };
            if a.vent.len > 0 {
                let (mut rate, mut slope) = (0.0, 0.0);
                let gas = share(alpha, a.gas);
                if ld(a.vent.get(), c) > 0.0 && gas >= 1e-9 {
                    let over = (p - a.outside) / a.scale;
                    rate = gas * clamp(over, 0.0, 1.0) / (a.steps * a.dt);
                    // below the full rate the pressure rows hold the rate
                    // as a term of the pressure of this step
                    if over < 1.0 {
                        slope = gas / (a.scale * a.steps * a.dt);
                    }
                    row(rate * v, slope * v);
                }
                *a.vent_rate.out().add(c) = rate;
                *a.vent_slope.out().add(c) = slope;
            }
            if !squeezes {
                return;
            }
            if a.t.len > 0 {
                *a.seen.out().add(c) = ld(a.t.get(), c);
            }
            *a.p_seen.out().add(c) = p;
            let s = share(alpha, a.phase);
            let (mut rate, mut slope, mut inflow, mut give) = (0.0, 0.0, 0.0, 0.0);
            if s > 1e-9 {
                let (t, pa) = (ld(a.seen.get(), c), a.operating + p);
                let ratio = a.law.room(t, pa) / ld(a.v_old.get(), c);
                rate = s * (1.0 - ratio) / a.dt;
                slope = s * a.law.room_compressibility(t, pa) * ratio / a.dt;
                // a melt carries no tension: around the reference pressure
                // of its law the shrinking melt comes off the wall, and gas
                // takes the room (a void): nothing above the band of
                // [`VOID_BAND`], [`VOID_SHARE`] times the rate at which the
                // melt of the cell gives its room up below it, and exactly
                // that rate in its middle, the reference pressure. A dip of
                // the pressure in a fast release then cannot blow the melt
                // out, and a pressure that fell below comes back.
                let most = VOID_SHARE * if rate > 0.0 { rate } else { 0.0 };
                let depth = (a.floor - p) / VOID_BAND + 0.5;
                if depth > 0.0 {
                    inflow = most * if depth < 1.0 { depth } else { 1.0 };
                    give = most / VOID_BAND;
                }
                row((rate - inflow) * v, (slope + give) * v);
            }
            *a.rate.out().add(c) = rate;
            *a.slope.out().add(c) = slope;
            *a.inflow.out().add(c) = inflow;
            *a.give.out().add(c) = give;
        }
    }
}

/// A melt that foams (step 41, P8): a gas dissolved in the melt goes into
/// bubbles that push the melt apart. Every kilogram of melt holds the same
/// number of bubbles, each in its own shell of melt (the cell model of
/// Amon and Denson).
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct FoamLaw {
    /// The density of the melt without bubbles (kg/m³).
    pub rho: f64,
    /// The viscosity that a growing bubble feels (Pa s).
    pub viscosity: f64,
    /// The gas in the melt, dissolved and in bubbles (kg per kg of melt).
    pub content: f64,
    /// The solubility: gas dissolved per kg of melt and Pa.
    pub solubility: f64,
    /// The diffusivity of the gas in the melt (m²/s).
    pub diffusivity: f64,
    /// ρ R T/M: the pressure of one kilogram of gas per kilogram of melt in
    /// bubbles as large as the melt (Pa).
    pub gas: f64,
    /// The surface tension (N/m).
    pub sigma: f64,
    /// Bubbles per m³ of melt.
    pub number: f64,
    /// The volume of the bubbles at the start over that of the melt.
    pub nucleus: f64,
}

impl FoamLaw {
    /// The radius of the bubbles (m) with the volume `x` of bubbles per
    /// volume of melt.
    #[inline(always)]
    pub fn radius(&self, x: f64) -> f64 {
        math::pow(
            3.0 * x / (4.0 * core::f64::consts::PI * self.number),
            1.0 / 3.0,
        )
    }

    /// The gas in the bubbles at the start (kg per kg of melt): a nucleus
    /// is in equilibrium with the melt around it.
    #[inline(always)]
    pub fn nucleus_gas(&self) -> f64 {
        self.content / self.solubility * self.nucleus / self.gas
    }

    /// The rate ε (1/s) at which the foam with the bubbles `x` and the gas
    /// `g` in them grows over a step `dt` at the absolute pressure `p`, per
    /// volume of foam, and −∂ε/∂p. The melt between the bubbles resists:
    /// 4 η Ṙ/R (1 − (R/S)³) = p_gas − p − 2σ/R with the radius S of the
    /// shell of melt, where the gas pressure is that of the end of the step.
    #[inline(always)]
    pub fn growth(&self, x: f64, g: f64, p: f64, dt: f64) -> (f64, f64) {
        let x = if x > self.nucleus { x } else { self.nucleus };
        let drag = 4.0 * self.viscosity / (3.0 * x);
        // (a bubble does not get smaller than its nucleus)
        let least = (self.nucleus - x) / ((1.0 + x) * dt);
        // the excess of the gas pressure falls as ε grows, but for the
        // surface tension of the smallest bubbles: the root lies
        // between the nucleus and the bubble without a push from outside
        let over = |e: f64| {
            let to = (1.0 + x) * (1.0 + e * dt) - 1.0;
            self.gas * g / to - p - 2.0 * self.sigma / self.radius(to) - drag * e
        };
        if over(least) <= 0.0 {
            return (least, 0.0);
        }
        let mut low = least;
        let mut high = self.gas * g / x / drag;
        let bare = -p / drag;
        if bare > 0.0 {
            high += bare;
        }
        if high < least {
            high = least;
        }
        // Newton's steps from the bubble as it is, inside the bracket
        let mut e = clamp(0.0, low, high);
        let mut i = 0;
        while i < 100 && high - low > 1e-13 * (high.max(-high) + low.max(-low)) {
            let f = over(e);
            if f > 0.0 {
                low = e;
            } else {
                high = e;
            }
            let to = (1.0 + x) * (1.0 + e * dt) - 1.0;
            let film = 2.0 * self.sigma / self.radius(to);
            let fall = drag + (self.gas * g / to - film / 3.0) * (1.0 + x) * dt / to;
            let next = e + f / fall;
            let inside = fall > 0.0 && next > low && next < high;
            let next = if inside { next } else { 0.5 * (low + high) };
            let moved = next - e;
            e = next;
            if inside && moved.max(-moved) <= 1e-14 * e.max(-e) {
                break;
            }
            i += 1;
        }
        let to = (1.0 + x) * (1.0 + e * dt) - 1.0;
        let gas = self.gas * g / to;
        let film = 2.0 * self.sigma / self.radius(to);
        let slope = drag + (gas - film / 3.0) * (1.0 + x) * dt / to;
        (
            e,
            if slope > drag * 1e-6 {
                1.0 / slope
            } else {
                0.0
            },
        )
    }

    /// The gas in the bubbles after a step `dt` of diffusion with the
    /// bubbles `x`, from `g`. The melt gives its gas from a layer around
    /// the bubble with a parabolic profile (Rosner and Epstein; Patel), δ
    /// thick, as thick as the gas already taken needs it, and by steady
    /// diffusion: 4πR² D Δc (2/δ + 1/R). Δc is the mean of the melt less
    /// what the melt holds at the pressure of the bubble (Henry), so the
    /// growth ends where the two are in equilibrium.
    #[inline(always)]
    pub fn diffused(&self, x: f64, g: f64, dt: f64) -> f64 {
        let x = if x > self.nucleus { x } else { self.nucleus };
        let r = self.radius(x);
        let area = 3.0 * x / r;
        let start = self.nucleus_gas();
        let hold = self.solubility * self.gas / x;
        // (the gas at which the melt has no more to give)
        let end = self.content / (1.0 + hold);
        let free = |y: f64| self.content - y - hold * y;
        let k = area * self.diffusivity * dt;
        if g >= end {
            // too much gas in the bubble: back into the melt
            let steady = k / r * (1.0 + hold);
            return (g + steady * end) / (1.0 + steady);
        }
        // y − g = k Δc (2 a Δc/(3 (y − start)) + 1/r) at the end of the step
        let before = if g > start { g } else { start };
        if before >= end {
            return end;
        }
        // with y = before + u a quadratic, a u² + b u = c, whose root
        // between 0 and the gas that is left is the stable one
        let (d, taken, fall) = (free(before), before - start, 1.0 + hold);
        let q = [
            2.0 * area * d / 3.0 + taken / r,
            1.0 / r - 2.0 * area * fall / 3.0,
        ];
        let a = 1.0 + k * fall * q[1];
        let b = taken - k * (d * q[1] - fall * q[0]);
        let c = k * d * q[0];
        let root = b * b + 4.0 * a * c;
        let root = math::sqrt(if root > 0.0 { root } else { 0.0 });
        if b + root <= 0.0 {
            return before;
        }
        let y = before + 2.0 * c / (b + root);
        if y < end { y } else { end }
    }

    /// The bubbles `x` and their gas `g` after a step `dt` at the absolute
    /// pressure `p`, and the bubbles at the pressure `p + more`. A new bubble
    /// multiplies its size many times within a step of the flow, so growth
    /// and diffusion take turns in steps that change neither by more than
    /// half a percent or so. The second bubble takes the same steps, so the
    /// difference of the two is smooth; with `more` = 0 it is left out.
    #[inline(always)]
    pub fn path(&self, x: f64, g: f64, p: f64, dt: f64, more: f64) -> (f64, f64, f64) {
        let mut x = if x > self.nucleus { x } else { self.nucleus };
        let mut g = g;
        let mut other = (x, g);
        let (mut left, mut h) = (dt, dt * 1e-3);
        let mut i = 0;
        while left > 0.0 && i < 5000 {
            // (what is too short to be left takes the last step along)
            if h > left * 0.999 || i == 4999 {
                h = left;
            }
            let (to, taken) = self.turn(x, g, p, h);
            if more > 0.0 {
                other = self.turn(other.0, other.1, p + more, h);
            }
            let change = |a: f64, b: f64| if a > b { a / b - 1.0 } else { b / a - 1.0 };
            let (dx, dg) = (change(to, x), change(taken, g));
            let most = if dx > dg { dx } else { dg };
            (x, g) = (to, taken);
            left -= h;
            h *= clamp(0.005 / (most + 1e-30), 0.25, 2.0);
            i += 1;
        }
        (x, g, if more > 0.0 { other.0 } else { x })
    }

    /// One turn of [`FoamLaw::path`]: half the diffusion, the growth and the
    /// other half.
    #[inline(always)]
    fn turn(&self, x: f64, g: f64, p: f64, h: f64) -> (f64, f64) {
        let half = self.diffused(x, g, 0.5 * h);
        let (e, _) = self.growth(x, half, p, h);
        let grown = (1.0 + x) * (1.0 + e * h) - 1.0;
        let to = if grown > self.nucleus {
            grown
        } else {
            self.nucleus
        };
        (to, self.diffused(to, half, 0.5 * h))
    }

    /// The rate ε (1/s) of [`FoamLaw::path`] per volume of foam, and −∂ε/∂p.
    #[inline(always)]
    pub fn swelling(&self, x: f64, g: f64, p: f64, dt: f64) -> (f64, f64) {
        let first = if x > self.nucleus { x } else { self.nucleus };
        // (a small part of the pressure of the gas that is there)
        let more = 1e-4 * (self.gas * g / first + p.max(-p));
        let (to, _, less) = self.path(first, g, p, dt, more);
        let whole = (1.0 + first) * dt;
        let gives = if to > less { (to - less) / more } else { 0.0 };
        ((to - first) / whole, gives / whole)
    }
}

/// [`FoamStep`]: the terms of the pressure rows.
pub const FOAM_ROWS: u64 = 0;
/// [`FoamStep`]: the rates after the pressure solve.
pub const FOAM_CORRECT: u64 = 1;
/// [`FoamStep`]: the bubbles at the end of the step.
pub const FOAM_GROW: u64 = 2;

/// Arguments of [`FoamStep`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct FoamStepArgs {
    /// Mesh (matrix layout, volumes).
    pub m: Mesh,
    /// [`FOAM_ROWS`], [`FOAM_CORRECT`] or [`FOAM_GROW`].
    pub op: u64,
    /// The law.
    pub law: FoamLaw,
    /// The time step (s).
    pub dt: f64,
    /// The phase (0 or 1) that foams.
    pub phase: u64,
    /// What makes the pressure absolute (Pa).
    pub operating: f64,
    /// α per cell.
    pub alpha: Raw<f64>,
    /// The pressure per cell (its correction with [`FOAM_CORRECT`]).
    pub p: Raw<f64>,
    /// The volume of the bubbles over that of the melt per cell.
    pub bubbles: Raw<f64>,
    /// The gas in the bubbles per kilogram of melt.
    pub gas: Raw<f64>,
    /// ε per cell and −∂ε/∂p.
    pub rate: Raw<f64>,
    /// See `rate`.
    pub slope: Raw<f64>,
    /// The matrix of the pressure rows, updated in place.
    pub val: Raw<f64>,
    /// Their right-hand side, updated in place.
    pub rhs: Raw<f64>,
}

/// A melt that foams in cell `c`: the volume that its bubbles gain in the
/// pressure rows, and the bubbles themselves at the end of the step
/// ([`FoamLaw`]).
pub struct FoamStep;
impl Entry for FoamStep {
    type Args = FoamStepArgs;
    const NAME: &'static str = "foam_step";
    #[inline(always)]
    unsafe fn run(c: usize, a: &FoamStepArgs) {
        // SAFETY: guaranteed by the caller: the arrays that the operation
        // reads cover cell c, `val` the matrix; an array is written at c
        // (the matrix at the diagonal of c) by index c only.
        unsafe {
            if a.op == FOAM_CORRECT {
                let e = ld(a.rate.get(), c) - ld(a.slope.get(), c) * ld(a.p.get(), c);
                *a.rate.out().add(c) = e;
                return;
            }
            let s = share(clamp(ld(a.alpha.get(), c), 0.0, 1.0), a.phase);
            let (x, g) = (ld(a.bubbles.get(), c), ld(a.gas.get(), c));
            if a.op == FOAM_ROWS {
                let (mut e, mut slope) = (0.0, 0.0);
                if s > 1e-9 {
                    (e, slope) = a.law.swelling(x, g, a.operating + ld(a.p.get(), c), a.dt);
                    let v = s * ld(a.m.volume.get(), c);
                    let diagonal = a.m.layout().pos(c, 0);
                    *a.rhs.out().add(c) = ld(a.rhs.get(), c) + e * v;
                    *a.val.out().add(diagonal) = ld(a.val.get(), diagonal) + slope * v;
                }
                *a.rate.out().add(c) = e;
                *a.slope.out().add(c) = slope;
                return;
            }
            let least = a.law.nucleus;
            let (mut x, mut g) = (if x > least { x } else { least }, g);
            if s > 1e-9 {
                let to = (1.0 + x) * (1.0 + ld(a.rate.get(), c) * a.dt) - 1.0;
                g = a
                    .law
                    .path(x, g, a.operating + ld(a.p.get(), c), a.dt, 0.0)
                    .1;
                x = if to > least { to } else { least };
            } else {
                (x, g) = (least, a.law.nucleus_gas());
            }
            *a.bubbles.out().add(c) = x;
            *a.gas.out().add(c) = g;
        }
    }
}

/// [`MeltMobility`]: D = min(D, `dt` / (`a0` ρ)).
pub const MOBILITY_BOUND: u64 = 0;
/// [`MeltMobility`]: `d` = the smallest of the three `x`.
pub const MOBILITY_LEAST: u64 = 1;
/// [`MeltMobility`]: 1/D = (1 − x₁)/D + x₁/min(D, max(x₀, 10⁻⁶ D)), with
/// the share x₁ of a cell that takes x₀ (0 to 1).
pub const MOBILITY_WALL: u64 = 2;

/// Arguments of [`MeltMobility`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct MeltMobilityArgs {
    /// [`MOBILITY_BOUND`], [`MOBILITY_LEAST`] or [`MOBILITY_WALL`].
    pub op: u64,
    /// a₀ of the time scheme.
    pub a0: f64,
    /// The time step (s).
    pub dt: f64,
    /// Inputs per cell.
    pub x: [Raw<f64>; 3],
    /// The mobility per cell, updated in place.
    pub d: Raw<f64>,
}

/// The mobility of the corrector in a thick melt.
pub struct MeltMobility;
impl Entry for MeltMobility {
    type Args = MeltMobilityArgs;
    const NAME: &'static str = "melt_mobility";
    #[inline(always)]
    unsafe fn run(c: usize, a: &MeltMobilityArgs) {
        // SAFETY: guaranteed by the caller: the arrays that the operation
        // reads cover cell c; `d` is written at c by index c only.
        unsafe {
            let least = |x: f64, y: f64| if x < y { x } else { y };
            let x0 = ld(a.x[0].get(), c);
            *a.d.out().add(c) = if a.op == MOBILITY_LEAST {
                least(least(x0, ld(a.x[1].get(), c)), ld(a.x[2].get(), c))
            } else {
                let d = ld(a.d.get(), c);
                if a.op == MOBILITY_BOUND {
                    least(d, a.dt / (a.a0 * x0))
                } else {
                    let w = ld(a.x[1].get(), c);
                    // (a solve that stopped short may leave a cell at a
                    // wall below zero: never less than a millionth of the
                    // row sum)
                    let low = 1e-6 * d;
                    let x = least(d, if x0 > low { x0 } else { low });
                    if w >= 1.0 {
                        x
                    } else if w > 0.0 {
                        1.0 / ((1.0 - w) / d + w / x)
                    } else {
                        d
                    }
                }
            };
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_series_of_exp_m1_meets_the_function() {
        for x in [
            -0.3, -0.010_001, -0.009_999, -1e-9, 1e-12, 0.009_999, 0.010_001, 2.0f64,
        ] {
            let exact = x.exp_m1();
            assert!(
                (exp_m1(x) - exact).abs() <= 1e-13 * exact.abs(),
                "{x}: {} against {exact}",
                exp_m1(x)
            );
        }
        assert_eq!(exp_m1(0.0), 0.0);
    }

    /// −(1/v) ∂v/∂p of the volume by a central difference, in the melt, in
    /// the solid with its crystal term, and below the reference pressure
    /// (one side of it).
    #[test]
    fn the_compressibility_is_the_slope_of_the_volume() {
        let tait = PvtLaw {
            kind: PVT_TAIT,
            c: [
                1.24e-3, 9.0e-7, 9.0e7, 4.5e-3, 1.12e-3, 4.0e-7, 1.6e8, 3.0e-3, 400.0, 2.0e-7,
                6.0e-5, 0.09, 1.3e-8,
            ],
            p_ref: 1.0e5,
            give: 0.0,
        };
        let constant = PvtLaw {
            kind: PVT_CONSTANT,
            c: [
                1e-3, 8e-10, 6e-4, 450.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            ],
            p_ref: 1.0e5,
            give: 0.0,
        };
        for (law, t, p) in [
            (&tait, 500.0, 4.0e7),
            (&tait, 350.0, 4.0e7),
            (&tait, 500.0, 2.0e5),
            (&constant, 480.0, 6.0e7),
        ] {
            let h = 5.0e4;
            let slope = (law.volume(t, p + h) - law.volume(t, p - h)) / (2.0 * h);
            let kappa = law.compressibility(t, p);
            assert!(
                (kappa + slope / law.volume(t, p)).abs() < 1e-6 * kappa,
                "{t} K, {p} Pa: {kappa} against {}",
                -slope / law.volume(t, p)
            );
        }
        // no jump where the logarithm hands over to the line
        let (a, b) = (
            tait.volume(500.0, 1.0e5 - 1.0),
            tait.volume(500.0, 1.0e5 + 1.0),
        );
        let slope = 2.0 * tait.compressibility(500.0, 1.0e5) * a;
        assert!((a - b - slope).abs() < 1e-11 * a);
    }

    /// The parts that the device asks one after the other: least of three,
    /// the bound by the time step, the diagonal of a wall cell.
    #[test]
    fn the_mobility_of_a_cell_is_bounded_from_both_sides() {
        let run = |op: u64, d: f64, x: [f64; 3]| {
            let mut out = [d];
            let a = MeltMobilityArgs {
                op,
                a0: 1.5,
                dt: 0.3,
                d: Raw::new(out.as_mut_ptr() as u64, 1),
                x: [0, 1, 2].map(|k: usize| Raw::new(x[k..].as_ptr() as u64, 1)),
            };
            // SAFETY: one cell, every array has one value.
            unsafe { MeltMobility::run(0, &a) };
            out[0]
        };
        assert_eq!(run(MOBILITY_LEAST, 9.0, [3.0, 1.0, 2.0]), 1.0);
        assert_eq!(run(MOBILITY_BOUND, 9.0, [0.1, 0.0, 0.0]), 0.3 / (1.5 * 0.1));
        assert_eq!(run(MOBILITY_BOUND, 1.0, [0.1, 0.0, 0.0]), 1.0);
        assert_eq!(run(MOBILITY_WALL, 1.0, [0.2, 1.0, 0.0]), 0.2);
        assert_eq!(run(MOBILITY_WALL, 1.0, [-5.0, 1.0, 0.0]), 1e-6);
        assert_eq!(run(MOBILITY_WALL, 1.0, [0.2, 0.0, 0.0]), 1.0);
        // a cell of melt and gas: the friction counts by its share
        assert_eq!(run(MOBILITY_WALL, 1.0, [0.25, 0.5, 0.0]), 0.4);
    }
}
