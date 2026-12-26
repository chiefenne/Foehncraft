//! The radius of one gas and vapour bubble in a liquid (step 36, stage
//! CV7): the equation of Keller and Miksis (1980) for a spherical bubble in
//! a slightly compressible liquid of sound speed c,
//!
//! ```text
//! (1 − Ṙ/c) R R̈ + (3/2) Ṙ² (1 − Ṙ/(3c))
//!   = (1 + Ṙ/c + (R/c) d/dt) (p_B − p)/ρ + |u − u_b|²/4
//! p_B = p_g0 (R₀/R)^{3κ} + p_v − 2σ/R − 4μṘ/R
//! ```
//!
//! with the pressure `p` of the liquid at the place of the bubble, linear in
//! time over a step, a polytropic gas of exponent κ and, as the last term,
//! the pressure drop of the slip past the bubble (Hsiao and Chahine 2004).
//! For c → ∞ it is the equation of Rayleigh and Plesset.
//!
//! The integrator is the L-stable Rosenbrock method RODAS4 (Hairer and
//! Wanner, Solving Ordinary Differential Equations II, 1996) in y = ln
//! (R/R₀) and w = Ṙ with the exact Jacobian and an error-controlled step. y
//! keeps the radius positive at any collapse. L-stability lets a nucleus of
//! a few micrometres, whose own period is below a microsecond, follow the
//! slow pressure of a flow in long steps along its equilibrium radius; the
//! control shortens the step where the bubble grows, collapses or rings.
//!
//! [`motion`] is the motion of the bubble: added mass, the pressure
//! gradient of the liquid, buoyancy, drag and lift (Johnson and Hsieh 1966).

use foehncraft_core::math::{exp, ln, pow, sqrt};

/// The liquid and the gas law of the bubbles.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Medium {
    /// Density of the liquid (kg/m³).
    pub rho: f64,
    /// Dynamic viscosity of the liquid (Pa s).
    pub mu: f64,
    /// Surface tension (N/m).
    pub sigma: f64,
    /// Speed of sound of the liquid (m/s); infinite: incompressible.
    pub c: f64,
    /// Vapour pressure (Pa).
    pub p_v: f64,
    /// Polytropic exponent κ of the gas in the bubble.
    pub kappa: f64,
}

/// The state of a bubble.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bubble {
    /// y = ln(R/R₀).
    pub y: f64,
    /// The speed of the wall Ṙ (m/s).
    pub w: f64,
}

/// The gas pressure (Pa) in a nucleus of radius `r0` at rest at the pressure
/// `p0` of the liquid: p₀ − p_v + 2σ/R₀.
#[inline(always)]
pub fn gas_pressure(m: &Medium, r0: f64, p0: f64) -> f64 {
    p0 - m.p_v + 2.0 * m.sigma / r0
}

/// The critical radius (m) and the critical pressure (Pa) of a nucleus
/// (Blake's threshold for the exponent κ): below this pressure no radius is
/// at rest and the nucleus grows without bound.
#[inline(always)]
pub fn critical(m: &Medium, r0: f64, p_g0: f64) -> (f64, f64) {
    let k3 = 3.0 * m.kappa;
    // the minimum of p_v + p_g0 (R₀/R)^{3κ} − 2σ/R
    let ratio = pow(k3 * p_g0 * r0 / (2.0 * m.sigma), 1.0 / (k3 - 1.0));
    let r = r0 * ratio;
    (r, m.p_v - 2.0 * m.sigma / r * (1.0 - 1.0 / k3))
}

/// ln(R/R₀) of the nucleus at rest at the pressure `p` of the liquid: the
/// stable radius, at most the critical one (which it has at and below the
/// critical pressure).
#[inline(always)]
pub fn equilibrium(m: &Medium, r0: f64, p_g0: f64, p: f64) -> f64 {
    let (rc, pc) = critical(m, r0, p_g0);
    let mut hi = ln(rc / r0);
    if p <= pc {
        return hi;
    }
    // p_B(y) falls from large values to p_c at the critical radius
    let mut lo = hi - 12.0;
    for _ in 0..60 {
        let y = 0.5 * (lo + hi);
        let b = m.p_v + p_g0 * exp(-3.0 * m.kappa * y) - 2.0 * m.sigma / (r0 * exp(y));
        if b > p {
            lo = y;
        } else {
            hi = y;
        }
    }
    0.5 * (lo + hi)
}

/// The natural angular frequency (rad/s) of the nucleus at rest at `p0`
/// (Minnaert with surface tension, without damping).
#[inline(always)]
pub fn natural_frequency(m: &Medium, r0: f64, p0: f64) -> f64 {
    let g = 3.0 * m.kappa * gas_pressure(m, r0, p0) - 2.0 * m.sigma / r0;
    sqrt((g / m.rho).max(0.0)) / r0
}

/// The largest |Ṙ|/c in the factors of the liquid's compressibility: the
/// equation holds to the first order in the Mach number of the wall, and
/// its inertia (1 − Ṙ/c) R would change its sign in a rebound at Ṙ > c.
pub const MACH_MAX: f64 = 0.9;

/// The right side (ẏ, ẇ), its Jacobian and its slope in time ∂ẇ/∂t.
struct Rhs {
    f: [f64; 2],
    j: [[f64; 2]; 2],
    ft: f64,
}

#[inline(always)]
fn rhs(m: &Medium, r0: f64, p_g0: f64, slip2: f64, p: f64, dp: f64, s: Bubble) -> Rhs {
    let r = r0 * exp(s.y);
    let w = s.w;
    let ic = 1.0 / m.c;
    let k3 = 3.0 * m.kappa;
    // (the factors stay at MACH_MAX beyond it: no slope there)
    let raw = w * ic;
    let ma = raw.clamp(-MACH_MAX, MACH_MAX);
    let dma = if raw == ma { ic } else { 0.0 };
    let ir = 1.0 / m.rho;
    let pg = p_g0 * exp(-k3 * s.y);
    let st = 2.0 * m.sigma / r;
    let vis = 4.0 * m.mu * w / r;
    let pb = pg + m.p_v - st - vis - p;
    let pb_y = -k3 * pg + st + vis;
    let pb_w = -4.0 * m.mu / r;
    let d = (1.0 - ma) * r + 4.0 * m.mu * ir * ic;
    let d_y = (1.0 - ma) * r;
    let d_w = -dma * r;
    // R dp_B/dt without the part of R̈ (in d) and R dp/dt
    let rate = -k3 * pg * w + st * w + vis * w - r * dp;
    let rate_y = k3 * k3 * pg * w - st * w - vis * w - r * dp;
    let rate_w = -k3 * pg + st + 2.0 * vis;
    let n = (1.0 + ma) * pb * ir + rate * ir * ic - 1.5 * w * w * (1.0 - ma / 3.0) + 0.25 * slip2;
    let n_y = (1.0 + ma) * pb_y * ir + rate_y * ir * ic;
    let n_w = dma * pb * ir + (1.0 + ma) * pb_w * ir + rate_w * ir * ic
        - 3.0 * w * (1.0 - ma / 3.0)
        + 0.5 * w * w * dma;
    let id = 1.0 / d;
    let a = n * id;
    Rhs {
        f: [w / r, a],
        j: [
            [-w / r, 1.0 / r],
            [(n_y - a * d_y) * id, (n_w - a * d_w) * id],
        ],
        ft: -(1.0 + ma) * dp * ir * id,
    }
}

/// What a step of [`advance`] did.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Advanced {
    /// The bubble at the end.
    pub bubble: Bubble,
    /// The largest y over the accepted steps.
    pub y_max: f64,
    /// The next step (s) of the control.
    pub h: f64,
    /// Accepted and rejected steps.
    pub steps: u32,
    /// `false` when `max_steps` ended the integration before `dt`.
    pub done: bool,
}

const GAMMA: f64 = 0.25;
const A: [[f64; 5]; 6] = [
    [0.0; 5],
    [1.544, 0.0, 0.0, 0.0, 0.0],
    [
        0.946_678_528_081_582_6,
        0.255_701_169_898_328_4,
        0.0,
        0.0,
        0.0,
    ],
    [
        3.314_825_187_068_521,
        2.896_124_015_972_201,
        0.998_641_913_997_781_7,
        0.0,
        0.0,
    ],
    [
        1.221_224_509_226_641,
        6.019_134_481_288_629,
        12.537_083_329_320_87,
        -0.687_886_036_105_895,
        0.0,
    ],
    M,
];
const C: [[f64; 5]; 6] = [
    [0.0; 5],
    [-5.6688, 0.0, 0.0, 0.0, 0.0],
    [
        -2.430_093_356_833_875,
        -0.206_359_915_709_191_5,
        0.0,
        0.0,
        0.0,
    ],
    [
        -0.107_352_905_815_137_5,
        -9.594_562_251_023_355,
        -20.470_286_148_096_16,
        0.0,
        0.0,
    ],
    [
        7.496_443_313_967_647,
        -10.246_804_314_643_52,
        -33.999_903_528_199_05,
        11.708_908_932_061_6,
        0.0,
    ],
    [
        8.083_246_795_921_522,
        -7.981_132_988_064_893,
        -31.521_594_328_743_71,
        16.319_305_431_231_36,
        -6.058_818_238_834_054,
    ],
];
const M: [f64; 5] = [
    1.221_224_509_226_641,
    6.019_134_481_288_629,
    12.537_083_329_320_87,
    -0.687_886_036_105_895,
    1.0,
];
const ALPHA: [f64; 6] = [0.0, 0.386, 0.21, 0.63, 1.0, 1.0];
const GAMMA_T: [f64; 6] = [0.25, -0.1043, 0.1035, -0.0362, 0.0, 0.0];

/// Moves the bubble `s` over `dt` while the pressure of the liquid goes
/// linearly from `p0` to `p1`: `r0` and `p_g0` the reference radius and its
/// gas pressure, `slip2` = |u − u_b|², `tol` the relative tolerance of a
/// step in ln R and in Ṙ (against the speed of free collapse where Ṙ is
/// small), `h` the first step (0: chosen here).
#[allow(clippy::too_many_arguments)]
pub fn advance(
    m: &Medium,
    r0: f64,
    p_g0: f64,
    s: Bubble,
    dt: f64,
    [p0, p1]: [f64; 2],
    slip2: f64,
    tol: f64,
    h: f64,
    max_steps: u32,
) -> Advanced {
    let mut s = s;
    let mut out = Advanced {
        bubble: s,
        y_max: s.y,
        h,
        steps: 0,
        done: true,
    };
    if dt <= 0.0 {
        return out;
    }
    let dp = (p1 - p0) / dt;
    let scale = sqrt(((p0 - m.p_v).abs().max((p1 - m.p_v).abs()) + 2.0 * m.sigma / r0) / m.rho);
    let mut t = 0.0;
    let mut h = if h > 0.0 {
        h
    } else {
        // a hundredth of the period of the nucleus
        0.01 * r0 / scale.max(f64::MIN_POSITIVE)
    };
    let mut rejected = false;
    while t < dt {
        if out.steps >= max_steps {
            out.done = false;
            break;
        }
        out.steps += 1;
        let whole = h >= dt - t;
        let hh = if whole { dt - t } else { h };
        let base = rhs(m, r0, p_g0, slip2, p0 + dp * t, dp, s);
        let g = 1.0 / (GAMMA * hh);
        let (a, b, c, d) = (
            g - base.j[0][0],
            -base.j[0][1],
            -base.j[1][0],
            g - base.j[1][1],
        );
        let idet = 1.0 / (a * d - b * c);
        let mut k = [[0.0_f64; 2]; 6];
        for i in 0..6 {
            let f = if i == 0 {
                base.f
            } else {
                let mut e = s;
                for j in 0..i {
                    e.y += A[i][j] * k[j][0];
                    e.w += A[i][j] * k[j][1];
                }
                let tp = t + ALPHA[i] * hh;
                rhs(m, r0, p_g0, slip2, p0 + dp * tp, dp, e).f
            };
            let mut q = [f[0], f[1] + hh * GAMMA_T[i] * base.ft];
            for j in 0..i {
                q[0] += C[i][j] / hh * k[j][0];
                q[1] += C[i][j] / hh * k[j][1];
            }
            k[i] = [(d * q[0] - b * q[1]) * idet, (a * q[1] - c * q[0]) * idet];
        }
        let mut n = s;
        for j in 0..5 {
            n.y += M[j] * k[j][0];
            n.w += M[j] * k[j][1];
        }
        n.y += k[5][0];
        n.w += k[5][1];
        let ey = k[5][0] / tol;
        let ew = k[5][1] / (tol * (scale + s.w.abs().max(n.w.abs())));
        let e = sqrt(0.5 * (ey * ey + ew * ew));
        if !(e.is_finite() && n.y.is_finite() && n.w.is_finite()) {
            h = 0.1 * hh;
            rejected = true;
            continue;
        }
        let f = (0.9 / pow(e.max(1e-12), 0.25)).clamp(0.2, 6.0);
        if e <= 1.0 {
            t = if whole { dt } else { t + hh };
            s = n;
            out.y_max = out.y_max.max(s.y);
            let f = if rejected { f.min(1.0) } else { f };
            // (the short last step does not shorten the next one)
            h = if whole { h.max(hh * f) } else { hh * f };
            rejected = false;
        } else {
            h = hh * f.min(1.0);
            rejected = true;
        }
    }
    out.bubble = s;
    out.h = h;
    out
}

/// The drag coefficient of a bubble with an immobile surface (Haberman and
/// Morton 1953): 24/Re (1 + 0.197 Re^0.63 + 2.6·10⁻⁴ Re^1.38), times Re.
#[inline(always)]
pub fn drag_re(re: f64) -> f64 {
    if re <= 0.0 {
        return 24.0;
    }
    24.0 * (1.0 + 0.197 * pow(re, 0.63) + 2.6e-4 * pow(re, 1.38))
}

/// The liquid at the place of a bubble.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Carrier {
    /// Velocity (m/s).
    pub u: [f64; 3],
    /// Its material acceleration Du/Dt (m/s²).
    pub a: [f64; 3],
    /// Its vorticity (1/s).
    pub curl: [f64; 3],
    /// Gravity (m/s²).
    pub g: [f64; 3],
}

/// The velocity of a bubble of radius `r` and wall speed `w` after `dt` in
/// the liquid `l` and its mean velocity over `dt`: a bubble of negligible
/// mass,
///
/// ```text
/// ½ du_b/dt = (3/2) Du/Dt − g + (k_d + (3/2) Ṙ/R)(u − u_b)
///             + C_L (u − u_b) × ω,     k_d = (3/8) C_D |u − u_b|/R
/// ```
///
/// (added mass ½, the pressure gradient of the liquid, buoyancy, drag, the
/// change of the added mass with the volume, lift), exact in the slip with
/// frozen coefficients.
#[inline(always)]
pub fn motion(
    m: &Medium,
    l: &Carrier,
    ub: [f64; 3],
    r: f64,
    w: f64,
    lift: f64,
    dt: f64,
) -> ([f64; 3], [f64; 3]) {
    let s = [l.u[0] - ub[0], l.u[1] - ub[1], l.u[2] - ub[2]];
    let sm = sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2]);
    let nu = m.mu / m.rho;
    let re = 2.0 * r * sm / nu;
    // (3/8) C_D |s|/R with C_D = drag_re/Re
    let kd = 0.1875 * drag_re(re) * nu / (r * r);
    // 1/τ of the slip; a fast collapse (Ṙ < 0) may drive the bubble on,
    // held so that the slip at most doubles in the step
    let k = (2.0 * kd + 3.0 * w / r).max(-0.7 / dt);
    let c = l.curl;
    let x = [
        s[1] * c[2] - s[2] * c[1],
        s[2] * c[0] - s[0] * c[2],
        s[0] * c[1] - s[1] * c[0],
    ];
    let e = exp(-k * dt);
    // ∫₀^dt e^{−k t} dt and its mean over the step
    let (i1, i2) = if (k * dt).abs() < 1e-5 {
        (dt * (1.0 - 0.5 * k * dt), 0.5 * dt * dt)
    } else {
        let i1 = (1.0 - e) / k;
        (i1, (dt - i1) / k)
    };
    let mut v = [0.0; 3];
    let mut mean = [0.0; 3];
    for d in 0..3 {
        // the constant force per (added) mass
        let f = 3.0 * l.a[d] - 2.0 * l.g[d] + 2.0 * lift * x[d];
        // u_b' = f + k (u − u_b), u frozen: slip s' = −k s − f
        let after = s[d] * e - f * i1;
        v[d] = l.u[d] - after;
        mean[d] = l.u[d] - (s[d] * i1 - f * i2) / dt;
    }
    (v, mean)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn water(c: f64) -> Medium {
        Medium {
            rho: 998.0,
            mu: 1.0e-3,
            sigma: 0.0725,
            c,
            p_v: 2339.0,
            kappa: 1.4,
        }
    }

    const REST: Bubble = Bubble { y: 0.0, w: 0.0 };

    /// An empty cavity collapses in 0.914681 R₀ √(ρ/Δp) (Rayleigh 1917): the
    /// time to R/R₀ = 10⁻³, with a trace of gas far from acting.
    #[test]
    fn rayleigh_collapse_time() {
        let m = Medium {
            mu: 0.0,
            sigma: 0.0,
            p_v: 0.0,
            ..water(1e30)
        };
        let (r0, dp) = (1e-3, 1e5);
        let t = 0.914_681 * r0 * (m.rho / dp).sqrt();
        // just before: small; R³ ~ (t_c − t)^{6/5}
        let a = advance(
            &m,
            r0,
            0.0,
            REST,
            0.9999 * t,
            [dp; 2],
            0.0,
            1e-7,
            0.0,
            100_000,
        );
        assert!(a.done);
        let r = a.bubble.y.exp();
        // near the end Ṙ² = (2/3)(Δp/ρ)(R₀/R)³: R/R₀ = (5/2 √(2/3) ·
        // 0.914681 (1 − t/t_c))^{2/5}
        let near = (2.5 * (2.0_f64 / 3.0).sqrt() * 0.914_681e-4).powf(0.4);
        assert!((r / near - 1.0).abs() < 0.01, "{r} {near}");
    }

    /// Order four: the error of fixed steps falls 16 times per halving.
    #[test]
    fn the_method_is_of_order_four() {
        let m = water(1500.0);
        let (r0, p0) = (1e-4, 1e5);
        let pg = gas_pressure(&m, r0, p0);
        let run = |n: usize| {
            let dt = 2e-5 / n as f64;
            let mut s = REST;
            for i in 0..n {
                let p = |j: usize| p0 + 5e4 * j as f64 / n as f64;
                s = advance(&m, r0, pg, s, dt, [p(i), p(i + 1)], 0.0, 1e9, 1.0, 1).bubble;
            }
            s.y
        };
        let fine = run(3200);
        let (a, b) = ((run(100) - fine).abs(), (run(200) - fine).abs());
        assert!(a / b > 13.0 && a / b < 19.0, "{a:e} {b:e} {}", a / b);
    }

    /// A small push rings at the natural frequency and decays with the
    /// viscous and the acoustic damping, β = 2ν/R² + ω²R/(2c).
    #[test]
    fn a_nucleus_rings_at_its_frequency() {
        let m = water(1500.0);
        let (r0, p0) = (5e-5, 1e5);
        let pg = gas_pressure(&m, r0, p0);
        let om = natural_frequency(&m, r0, p0);
        let beta = 2.0 * m.mu / m.rho / (r0 * r0) + om * om * r0 / (2.0 * m.c);
        let y0 = 1e-4;
        let mut s = Bubble { y: y0, w: 0.0 };
        let mut worst: f64 = 0.0;
        let h = 0.05 / om;
        for i in 1..=600 {
            s = advance(&m, r0, pg, s, h, [p0; 2], 0.0, 1e-9, 0.0, 10_000).bubble;
            let t = h * f64::from(i);
            let od = (om * om - beta * beta).sqrt();
            let exact = y0 * (-beta * t).exp() * ((od * t).cos() + beta / od * (od * t).sin());
            worst = worst.max((s.y - exact).abs() / y0);
        }
        assert!(worst < 0.01, "{worst}");
    }

    /// Blake's threshold: a nucleus stays just above its critical pressure
    /// and grows without bound just below it.
    #[test]
    fn growth_starts_at_the_critical_pressure() {
        for kappa in [1.0, 1.4] {
            let m = Medium {
                kappa,
                ..water(1500.0)
            };
            let (r0, p0) = (5e-6, 1e5);
            let pg = gas_pressure(&m, r0, p0);
            let (rc, pc) = critical(&m, r0, pg);
            assert!(pc < m.p_v);
            let eq = m.p_v + pg * (r0 / rc).powf(3.0 * kappa) - 2.0 * m.sigma / rc;
            assert!((eq - pc).abs() < 1e-6 * p0);
            // the radius at rest: R₀ at p₀, R_c at and below p_c
            assert!(equilibrium(&m, r0, pg, p0).abs() < 1e-9);
            assert!((equilibrium(&m, r0, pg, pc) - (rc / r0).ln()).abs() < 1e-9);
            let y = equilibrium(&m, r0, pg, 1e4);
            let still = advance(
                &m,
                r0,
                pg,
                Bubble { y, w: 0.0 },
                1e-3,
                [1e4; 2],
                0.0,
                1e-6,
                0.0,
                9999,
            );
            assert!((still.bubble.y - y).abs() < 1e-6);
            let end = |p: f64| {
                // slowly down, then hold
                let a = advance(&m, r0, pg, REST, 5e-3, [p0, p], 0.0, 1e-6, 0.0, 1_000_000);
                let a = advance(
                    &m, r0, pg, a.bubble, 2e-3, [p; 2], 0.0, 1e-6, a.h, 1_000_000,
                );
                assert!(a.done);
                r0 * a.bubble.y.exp()
            };
            let d = 0.02 * (m.p_v - pc);
            assert!(end(pc + d) < rc, "{kappa}");
            assert!(end(pc - d) > 20.0 * rc, "{kappa}");
        }
    }

    /// A slow pressure needs few steps: the L-stable method follows the
    /// equilibrium radius and does not resolve the period of 1 µs.
    #[test]
    fn a_slow_pressure_takes_long_steps() {
        let m = water(1500.0);
        let (r0, p0) = (5e-6, 1e5);
        let pg = gas_pressure(&m, r0, p0);
        let a = advance(&m, r0, pg, REST, 0.01, [p0, 2e4], 0.0, 1e-4, 0.0, 100_000);
        let periods = 0.01 * natural_frequency(&m, r0, p0) / core::f64::consts::TAU;
        assert!(
            a.done && f64::from(a.steps) < 0.05 * periods,
            "{} {periods}",
            a.steps
        );
        let r = r0 * a.bubble.y.exp();
        let at = m.p_v + pg * (r0 / r).powf(4.2) - 2.0 * m.sigma / r;
        assert!((at - 2e4).abs() < 50.0, "{at}");
    }

    /// In a liquid of finite sound speed the rebound loses energy: the
    /// second maximum is smaller, and not so for c → ∞ without viscosity.
    #[test]
    fn the_rebound_radiates_sound() {
        let max2 = |c: f64| {
            let m = Medium {
                mu: 0.0,
                sigma: 0.0,
                ..water(c)
            };
            // a vapour bubble of 1 mm with 100 Pa of gas at 1 bar
            let (r0, pg) = (1e-3, 100.0);
            let mut s = REST;
            let mut h = 0.0;
            let mut low = false;
            let mut top: f64 = 0.0;
            for _ in 0..400 {
                let a = advance(&m, r0, pg, s, 1e-6, [1e5; 2], 0.0, 1e-7, h, 100_000);
                (s, h) = (a.bubble, a.h);
                low |= s.w > 0.0;
                if low {
                    top = top.max(s.y.exp());
                    if s.w < 0.0 {
                        break;
                    }
                }
            }
            top
        };
        assert!((max2(1e30) - 1.0).abs() < 1e-2, "{}", max2(1e30));
        let r = max2(1500.0);
        assert!(r > 0.1 && r < 0.8, "{r}");
    }

    /// The motion: a bubble rises at the speed where drag and buoyancy
    /// balance; without drag it takes three times the acceleration.
    #[test]
    fn bubbles_rise_and_run_ahead() {
        let m = water(1500.0);
        let g = [0.0, -9.81, 0.0];
        let l = Carrier {
            u: [0.0; 3],
            a: [0.0; 3],
            curl: [0.0; 3],
            g,
        };
        let r = 2e-5;
        let mut v = [0.0; 3];
        for _ in 0..2000 {
            v = motion(&m, &l, v, r, 0.0, 0.0, 1e-5).0;
        }
        // Stokes with an immobile surface: 2 g R²/(9 ν)
        let stokes = 2.0 / 9.0 * 9.81 * r * r * m.rho / m.mu;
        assert!((v[1] / stokes - 1.0).abs() < 0.05, "{} {stokes}", v[1]);
        let thin = Medium { mu: 1e-12, ..m };
        let l = Carrier {
            a: [10.0, 0.0, 0.0],
            g: [0.0; 3],
            ..l
        };
        let (v, mean) = motion(&thin, &l, [0.0; 3], 1e-3, 0.0, 0.0, 1e-4);
        assert!((v[0] - 3e-3).abs() < 1e-6 && (mean[0] - 1.5e-3).abs() < 1e-6);
    }
}
