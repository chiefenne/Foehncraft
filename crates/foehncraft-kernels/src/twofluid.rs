//! Kernel bodies of the two-fluid (Euler–Euler) model of dispersed bubbles
//! in a liquid (L3, stage MP3, D352, D353): the interphase forces per cell
//! and the face arrays of the two momentum equations.
//!
//! Like [`crate::flow`], every body computes the outputs of one cell or one
//! face from its inputs (a gather, no atomics), so a CPU loop and one GPU
//! thread per index give bitwise the same results (D31).
//!
//! **Forces** (per unit volume, on the gas; the liquid takes the opposite):
//!
//! - drag K (u_l − u_g), K = ¾ C_D ρ_l α_g |u_r| / d with C_D of Ishii &
//!   Zuber (1979): the largest of the viscous sphere 24/Re (1 + 0.1
//!   Re^0.75) and the smaller of the distorted bubble ⅔ √Eo and the cap
//!   8/3, Re with the mixture viscosity μ_l/(1 − α_g) of the bubbly
//!   regime. K is written as ¾ (C_D Re) μ_m α_g / d², which stays finite
//!   for u_r → 0 (Stokes drag);
//! - lift −C_L ρ_l α_g (u_g − u_l) × (∇ × u_l) with C_L of Tomiyama et al.
//!   (2002): min(0.288 tanh(0.121 Re), f(Eo_d)) for Eo_d < 4, f(Eo_d) =
//!   0.00105 Eo_d³ − 0.0159 Eo_d² − 0.0204 Eo_d + 0.474 for 4 ≤ Eo_d ≤ 10,
//!   −0.27 above, Eo_d of the horizontal diameter d_h = d (1 + 0.163
//!   Eo^0.757)^⅓ (Wellek et al. 1966); or a constant C_L;
//! - wall lubrication of Hosokawa et al. (2002) in the form of Rzehak et al.
//!   (2012): (2/d) C_W α_g ρ_l |u_r,∥|² n̂_w with C_W = f(Eo) (d/(2y))²,
//!   f = max(7/Re^1.9, 0.0217 Eo), u_r,∥ the slip along the wall, y at
//!   least d/2;
//! - turbulent dispersion of Burns et al. (2004, the Favre-averaged drag):
//!   −C_TD K (ν_t/σ_TD) (1/α_g + 1/α_l) ∇α_g, σ_TD = 0.9, a gradient force
//!   that the face offsets carry (below), like gravity;
//! - bubble-induced turbulence of Sato et al. (1981): μ_BIT = C_μb ρ_l
//!   α_g d |u_r| on the liquid's viscosity (C_μb = 0.6).
//!
//! **Pressure and gravity** (D352). The pressure is p_rgh = p − ρ_l g·x:
//! the force α_k (−∇p + ρ_k g) of phase k is −α_k ∇p_rgh + α_k (ρ_k − ρ_l)
//! g. The rows take α_k (∇p − b_k) with the cell force per unit phase
//! volume b_k (gravity and dispersion over α_k); the Rhie–Chow flux of
//! phase k, whose D is α_k V/a_P, takes the same b_k as its cell body
//! force and the face offsets o_k,f/α_k,f, so that the face flux reacts
//! to the pressure and to these forces as the cell velocities do.

use crate::fv::{Topology, Vec3};
use crate::ld;
use foehncraft_core::Real;

/// No lift.
pub const LIFT_NONE: u32 = 0;
/// Lift of Tomiyama et al. (2002).
pub const LIFT_TOMIYAMA: u32 = 1;
/// Lift with a constant coefficient.
pub const LIFT_CONSTANT: u32 = 2;

/// No wall lubrication.
pub const WALL_NONE: u32 = 0;
/// Wall lubrication of Hosokawa et al. (2002).
pub const WALL_HOSOKAWA: u32 = 1;

/// σ_TD of the turbulent dispersion of Burns et al. (2004).
pub const SIGMA_TD: f64 = 0.9;

/// The constants of the bubbly mixture.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default)]
pub struct Constants<T> {
    /// Liquid density ρ_l (kg/m³).
    pub rho_l: T,
    /// Gas density ρ_g (kg/m³).
    pub rho_g: T,
    /// Liquid viscosity μ_l (Pa s).
    pub mu_l: T,
    /// Gas viscosity μ_g (Pa s).
    pub mu_g: T,
    /// Surface tension σ (N/m).
    pub sigma: T,
    /// Bubble diameter d (m).
    pub d: T,
    /// Gravity g (m/s²).
    pub g: [T; 3],
    /// Lift model ([`LIFT_NONE`] …).
    pub lift: u32,
    /// C_L of [`LIFT_CONSTANT`].
    pub c_lift: T,
    /// 1: the lift is damped near walls ([`lift_wall_damping`]), 0: not.
    pub lift_damping: u32,
    /// Wall lubrication ([`WALL_NONE`] …).
    pub wall: u32,
    /// C_TD of the turbulent dispersion (0: none).
    pub c_td: T,
    /// C_μb of the bubble-induced viscosity (0: none).
    pub sato: T,
    /// The smallest phase fraction of the divisions (the residual
    /// fraction, 10⁻⁶).
    pub alpha_min: T,
    /// The droplet diameter of the liquid where it is dispersed in this
    /// phase (m; MP5e blending, 0 without blending).
    pub d_l: T,
}

#[inline(always)]
fn dot<T: Real>(a: [T; 3], b: [T; 3]) -> T {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline(always)]
fn cross<T: Real>(a: [T; 3], b: [T; 3]) -> [T; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline(always)]
fn sub<T: Real>(a: [T; 3], b: [T; 3]) -> [T; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// x^p for x > 0 (0 for x ≤ 0).
#[inline(always)]
fn pow<T: Real>(x: T, p: f64) -> T {
    if x > T::ZERO {
        (x.ln_of() * T::from_f64(p)).exp_of()
    } else {
        T::ZERO
    }
}

/// |g| (m/s²).
#[inline(always)]
fn g_abs<T: Real>(c: &Constants<T>) -> T {
    dot(c.g, c.g).sqrt_of()
}

/// Face scheme of the bounded transport of the fractions (MP5a): first
/// order (the donor value).
pub const TRANSPORT_UPWIND: u32 = 0;
/// Face scheme of the bounded transport: second order with the limiter of
/// van Leer (1974).
pub const TRANSPORT_VAN_LEER: u32 = 1;

/// All phases of the transport: the dispersed ones and the liquid.
pub const MAX_PH: usize = MAX_DISP + 1;

/// The limiter ψ(r) of van Leer, (r + |r|)/(1 + |r|): 0 for r ≤ 0, below
/// 2 and below 2 r (total variation diminishing).
#[inline(always)]
pub fn van_leer<T: Real>(r: T) -> T {
    if r > T::ZERO {
        (r + r) / (T::ONE + r)
    } else {
        T::ZERO
    }
}

/// The limiter of the face between the donor (value `au`, slope `su` =
/// ∇α_U·d along d from the donor to the acceptor) and the acceptor `ad`:
/// (ψ, true), or (0, false) where the two values are equal (the face value
/// is then theirs for any ψ). r = 2 ∇α_U·d/(α_D − α_U) − 1 (Darwish &
/// Moukalled 2003).
#[inline(always)]
fn transport_psi<T: Real>(scheme: u32, au: T, ad: T, su: T) -> (T, bool) {
    let den = ad - au;
    if den.abs() < T::from_f64(1e-12) {
        return (T::ZERO, false);
    }
    if scheme == TRANSPORT_UPWIND {
        return (T::ZERO, true);
    }
    (van_leer((su + su) / den - T::ONE), true)
}

/// The volume fluxes G_k (m³/s, out of the owner P) of the fractions of
/// the dispersed phases through an interior face (MP5a), in the mixture
/// form
///
///   G_k = α_k,f j + Σ_m α_k,f α_m,f (φ_k − φ_m),
///
/// with the volume flux φ_m of each phase (the liquid is phase `nd`), the
/// mixture volume flux j = Σ_m α_m φ_m of the last pressure solution
/// (free of divergence), and:
///
/// - α_k,f of the mixture part from the donor of j, second order with ONE
///   limiter for all phases (the smallest of the phases' limiters), so
///   that Σ_m α_m,f = 1 and the mixture parts of all phases add up to j;
/// - each pair (k, m) of the slip part with the face value of k from its
///   donor side and that of m from the other side (each phase moves
///   against the other), the same product for both phases with opposite
///   signs, so that the pairs cancel in the sum.
///
/// So Σ_k G_k + G_l = j for any limiter and in every sub-step: the
/// fractions of all phases keep the sum 1 where j is free of divergence.
/// `ap`, `an`: α of the dispersed phases in P and N; `sp`, `sn`: ∇α·d in P
/// and N with d from P to N; `phi`: the volume fluxes of the dispersed
/// phases, `phi_l` the liquid's.
#[inline(always)]
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn transport_interior<T: Real>(
    nd: usize,
    scheme: u32,
    ap: &[T; MAX_DISP],
    an: &[T; MAX_DISP],
    sp: &[T; MAX_DISP],
    sn: &[T; MAX_DISP],
    phi: &[T; MAX_DISP],
    phi_l: T,
    j: T,
) -> [T; MAX_DISP] {
    let np = nd + 1;
    let half = T::from_f64(0.5);
    // all phases: the liquid last, as the remainder
    let mut a_p = [T::ZERO; MAX_PH];
    let mut a_n = [T::ZERO; MAX_PH];
    let mut s_p = [T::ZERO; MAX_PH];
    let mut s_n = [T::ZERO; MAX_PH];
    let mut f = [T::ZERO; MAX_PH];
    let (mut tp, mut tn, mut gp, mut gn) = (T::ZERO, T::ZERO, T::ZERO, T::ZERO);
    for k in 0..nd {
        a_p[k] = ap[k];
        a_n[k] = an[k];
        s_p[k] = sp[k];
        s_n[k] = sn[k];
        f[k] = phi[k];
        tp += ap[k];
        tn += an[k];
        gp += sp[k];
        gn += sn[k];
    }
    a_p[nd] = T::ONE - tp;
    a_n[nd] = T::ONE - tn;
    s_p[nd] = -gp;
    s_n[nd] = -gn;
    f[nd] = phi_l;
    // the limited states of both sides: L from P towards N, R from N
    // towards P (the slope of N along −d is −s_n, so r is that of s_n
    // against a_n − a_p)
    let mut lft = [T::ZERO; MAX_PH];
    let mut rgt = [T::ZERO; MAX_PH];
    let mut psi_c = T::from_f64(2.0);
    for m in 0..np {
        let (pl, live) = transport_psi(scheme, a_p[m], a_n[m], s_p[m]);
        let (pr, _) = transport_psi(scheme, a_n[m], a_p[m], -s_n[m]);
        lft[m] = a_p[m] + half * pl * (a_n[m] - a_p[m]);
        rgt[m] = a_n[m] + half * pr * (a_p[m] - a_n[m]);
        if live {
            let p = if j >= T::ZERO { pl } else { pr };
            psi_c = psi_c.min_of(p);
        }
    }
    let mut g = [T::ZERO; MAX_PH];
    for m in 0..np {
        let (u, d) = if j >= T::ZERO {
            (a_p[m], a_n[m])
        } else {
            (a_n[m], a_p[m])
        };
        g[m] = (u + half * psi_c * (d - u)) * j;
    }
    for k in 0..np {
        for m in (k + 1)..np {
            let r = f[k] - f[m];
            let t = if r >= T::ZERO {
                lft[k] * rgt[m] * r
            } else {
                rgt[k] * lft[m] * r
            };
            g[k] += t;
            g[m] -= t;
        }
    }
    let mut out = [T::ZERO; MAX_DISP];
    out[..nd].copy_from_slice(&g[..nd]);
    out
}

/// As [`transport_interior`] for a boundary face: each phase has one face
/// value, the owner's where its flux leaves and the inflow value `ab`
/// where it enters (the liquid's are the remainders), and G_k = a_k (j +
/// Σ_m a_m (φ_k − φ_m)): a_k φ_k where all phases enter or all leave with
/// the fractions the mixture flux was made of. A closed face
/// ([`crate::vof::CLOSED`] in `ab`) has the owner's values both ways.
#[inline(always)]
#[allow(clippy::needless_range_loop)]
pub fn transport_boundary<T: Real>(
    nd: usize,
    ap: &[T; MAX_DISP],
    ab: &[T; MAX_DISP],
    phi: &[T; MAX_DISP],
    phi_l: T,
    j: T,
) -> [T; MAX_DISP] {
    let np = nd + 1;
    let mut a = [T::ZERO; MAX_PH];
    let mut f = [T::ZERO; MAX_PH];
    let (mut tp, mut tb) = (T::ZERO, T::ZERO);
    for k in 0..nd {
        let inflow = if ab[k] < T::ZERO { ap[k] } else { ab[k] };
        a[k] = if phi[k] >= T::ZERO { ap[k] } else { inflow };
        f[k] = phi[k];
        tp += ap[k];
        tb += inflow;
    }
    a[nd] = if phi_l >= T::ZERO {
        T::ONE - tp
    } else {
        T::ONE - tb
    };
    f[nd] = phi_l;
    let mut mean = T::ZERO;
    let mut sum = T::ZERO;
    for m in 0..np {
        mean += a[m] * f[m];
        sum += a[m];
    }
    let mut out = [T::ZERO; MAX_DISP];
    for k in 0..nd {
        out[k] = a[k] * (j + sum * f[k] - mean);
    }
    out
}

/// The Eötvös number g Δρ d²/σ of the diameter `d` (0 without σ).
#[inline(always)]
pub fn eotvos<T: Real>(c: &Constants<T>, d: T) -> T {
    if c.sigma > T::ZERO {
        g_abs(c) * (c.rho_l - c.rho_g) * d * d / c.sigma
    } else {
        T::ZERO
    }
}

/// C_D Re of Ishii & Zuber (1979) at the bubble Reynolds number `re` and
/// the Eötvös number `eo`, gas fraction `alpha` (the viscous sphere at
/// small Re, else the smaller of the distorted bubble and the cap).
#[inline(always)]
pub fn drag_cd_re<T: Real>(re: T, eo: T, alpha: T) -> T {
    let sphere = T::from_f64(24.0) * (T::ONE + T::from_f64(0.1) * pow(re, 0.75));
    let al = (T::ONE - alpha).max_of(T::from_f64(1e-3));
    let ellipse = T::from_f64(2.0 / 3.0) * eo.sqrt_of() * re;
    let cap = T::from_f64(8.0 / 3.0) * al * al * re;
    sphere.max_of(ellipse.min_of(cap))
}

/// The drag coefficient K (kg/(m³ s)) of gas fraction `alpha` (floored at
/// the residual fraction) and slip `ur` (m/s).
#[inline(always)]
pub fn drag_k<T: Real>(c: &Constants<T>, alpha: T, ur: T) -> T {
    drag_k_d(c, alpha, ur, c.d)
}

/// [`drag_k`] of bubbles of the diameter `d` (m).
#[inline(always)]
pub fn drag_k_d<T: Real>(c: &Constants<T>, alpha: T, ur: T, d: T) -> T {
    drag_k_swarm(c, alpha, alpha, ur, d)
}

/// [`drag_k_d`] of a phase of the fraction `alpha` among several dispersed
/// phases of the total fraction `total` (MP5, D380): K is proportional to
/// the phase's own fraction, while the mixture viscosity and the cap
/// regime of the swarm correction see the total dispersed fraction
/// (Frank et al. 2005, Sec. 2.4). With `total = alpha` (one dispersed
/// phase) it is [`drag_k_d`], bit for bit.
#[inline(always)]
pub fn drag_k_swarm<T: Real>(c: &Constants<T>, alpha: T, total: T, ur: T, d: T) -> T {
    let a = alpha.max_of(c.alpha_min).min_of(T::ONE - c.alpha_min);
    let at = total.max_of(c.alpha_min).min_of(T::ONE - c.alpha_min);
    let mu_m = c.mu_l / (T::ONE - at);
    let re = c.rho_l * ur * d / mu_m;
    let eo = eotvos(c, d);
    T::from_f64(0.75) * drag_cd_re(re, eo, at) * mu_m * a / (d * d)
}

/// The weight ε of the fractions in the continuity shares
/// ([`blend_shares`]): where no phase is continuous at all (four phases or
/// more, all below the start of the blending) the shares are the
/// fractions.
pub const SHARE_EPS: f64 = 1e-6;

/// The most pairs of dispersed phases (MP5e).
pub const MAX_PAIRS: usize = MAX_DISP * (MAX_DISP - 1) / 2;

/// The index of the pair (k, m), k < m < `nd`, of dispersed phases in the
/// arrays of [`MAX_PAIRS`] entries: the upper triangle row by row.
#[inline(always)]
pub const fn pair_index(nd: usize, k: usize, m: usize) -> usize {
    k * nd - k * (k + 1) / 2 + (m - k - 1)
}

/// How continuous a phase of the fraction `alpha` is (MP5e): 0 below
/// `a0`, 1 from `a1` on and the smooth step 3x² − 2x³ of x = (α − a0)/(a1
/// − a0) between.
#[inline(always)]
pub fn continuity<T: Real>(alpha: T, a0: T, a1: T) -> T {
    if alpha <= a0 {
        T::ZERO
    } else if alpha >= a1 {
        T::ONE
    } else {
        let x = (alpha - a0) / (a1 - a0);
        x * x * (T::from_f64(3.0) - T::from_f64(2.0) * x)
    }
}

/// The continuity shares s_m of all phases of a cell (MP5e): the
/// dispersed phases `alpha[..nd]`, the liquid the remainder (entry `nd`).
/// With c_m of [`continuity`] and w = ε max(0, 1 − Σ c), s_m = (c_m + w
/// α_m)/(Σ c + w), so Σ s_m = 1: one phase of a fraction of at least `a1`
/// is the continuous phase of the cell (s = 1 exactly, the others 0), and
/// between `a0` and `a1` the share moves smoothly from one phase to the
/// other (for two phases and a0 + a1 = 1, Σ c = 1 at every fraction).
/// Where no phase reaches `a0` the shares are the fractions. The drag of a
/// pair (i, j) is s_j K(i in j) + s_i K(j in i) ([`pair_drag`]).
#[inline(always)]
pub fn blend_shares<T: Real>(nd: usize, alpha: &[T; MAX_DISP], a0: T, a1: T) -> [T; MAX_PH] {
    let nd = nd.min(MAX_DISP);
    let eps = T::from_f64(SHARE_EPS);
    let mut a = [T::ZERO; MAX_PH];
    let mut tot = T::ZERO;
    for k in 0..nd {
        a[k] = alpha[k].max_of(T::ZERO).min_of(T::ONE);
        tot += a[k];
    }
    a[nd] = (T::ONE - tot).max_of(T::ZERO);
    let mut s = [T::ZERO; MAX_PH];
    let mut sum = T::ZERO;
    let mut asum = T::ZERO;
    for m in 0..=nd {
        s[m] = continuity(a[m], a0, a1);
        sum += s[m];
        asum += a[m];
    }
    let w = eps * (T::ONE - sum).max_of(T::ZERO);
    let den = sum + w * asum;
    for m in 0..=nd {
        s[m] = (s[m] + w * a[m]) / den;
    }
    s
}

/// The drag coefficient K (kg/(m³ s)) of a phase of the fraction `a_d`,
/// density `rho_d` and diameter `d` dispersed in a continuous phase of the
/// fraction `a_c`, density `rho_c` and viscosity `mu_c` at the slip `ur`
/// (MP5e): a phase lighter than its continuous phase (bubbles, drops of a
/// lighter liquid) takes C_D of Ishii & Zuber (1979) as [`drag_k_swarm`],
/// with the mixture viscosity μ_c/α_c and Eo of |ρ_c − ρ_d|; a heavier one
/// (drops in a gas, drops of a heavier liquid) the sphere of Schiller &
/// Naumann (1935), C_D = 24/Re (1 + 0.15 Re^0.687) up to Re = 1000 and
/// 0.44 above, with μ_c. Written as ¾ (C_D Re) μ α_d/d², finite at zero
/// slip. `sigma` the surface tension, `g` |g|, `a_min` the residual
/// fraction.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
pub fn drag_k_in<T: Real>(
    a_d: T,
    rho_d: T,
    d: T,
    a_c: T,
    rho_c: T,
    mu_c: T,
    sigma: T,
    g: T,
    ur: T,
    a_min: T,
) -> T {
    let a = a_d.max_of(a_min).min_of(T::ONE - a_min);
    if rho_d < rho_c {
        // (the cap of the swarm and the mixture viscosity see the
        // fraction of everything that is not the continuous phase)
        let ac = a_c.max_of(T::from_f64(1e-3)).min_of(T::ONE);
        let mu_m = mu_c / ac;
        let re = rho_c * ur * d / mu_m;
        let eo = if sigma > T::ZERO {
            g * (rho_c - rho_d) * d * d / sigma
        } else {
            T::ZERO
        };
        T::from_f64(0.75) * drag_cd_re(re, eo, T::ONE - ac) * mu_c / ac * a / (d * d)
    } else {
        let re = rho_c * ur * d / mu_c;
        let cd_re = if re < T::from_f64(1000.0) {
            T::from_f64(24.0) * (T::ONE + T::from_f64(0.15) * pow(re, 0.687))
        } else {
            T::from_f64(0.44) * re
        };
        T::from_f64(0.75) * cd_re * mu_c * a / (d * d)
    }
}

/// The blended drag coefficient K of the pair of dispersed phases k
/// (constants `ck`, fraction `ak`, share `sk`) and m (`cm`, `am`, `sm`)
/// at the slip `ur` (MP5e): s_m K(k in m) + s_k K(m in k) of
/// [`drag_k_in`], each phase with the density, viscosity and diameter of
/// its constants (`rho_g`, `mu_g`, `d`) and the surface tension of the
/// dispersed one. 0 where neither is continuous: two phases dispersed in
/// a third have no drag between them (D380).
#[inline(always)]
#[allow(clippy::too_many_arguments)]
pub fn pair_drag<T: Real>(
    ck: &Constants<T>,
    ak: T,
    sk: T,
    cm: &Constants<T>,
    am: T,
    sm: T,
    ur: T,
) -> T {
    let g = g_abs(ck);
    let mut kk = T::ZERO;
    if sm > T::ZERO {
        kk += sm
            * drag_k_in(
                ak,
                ck.rho_g,
                ck.d,
                am,
                cm.rho_g,
                cm.mu_g,
                ck.sigma,
                g,
                ur,
                ck.alpha_min,
            );
    }
    if sk > T::ZERO {
        kk += sk
            * drag_k_in(
                am,
                cm.rho_g,
                cm.d,
                ak,
                ck.rho_g,
                ck.mu_g,
                cm.sigma,
                g,
                ur,
                ck.alpha_min,
            );
    }
    kk
}

/// C_L of Tomiyama et al. (2002) at the bubble Reynolds number `re`.
#[inline(always)]
pub fn lift_tomiyama<T: Real>(c: &Constants<T>, re: T) -> T {
    lift_tomiyama_d(c, re, c.d)
}

/// [`lift_tomiyama`] of bubbles of the diameter `d` (m).
#[inline(always)]
pub fn lift_tomiyama_d<T: Real>(c: &Constants<T>, re: T, d: T) -> T {
    let eo = eotvos(c, d);
    let dh = d * pow(T::ONE + T::from_f64(0.163) * pow(eo, 0.757), 1.0 / 3.0);
    let e = eotvos(c, dh);
    let f =
        T::from_f64(0.00105) * e * e * e - T::from_f64(0.0159) * e * e - T::from_f64(0.0204) * e
            + T::from_f64(0.474);
    if e < T::from_f64(4.0) {
        (T::from_f64(0.288) * (T::from_f64(0.121) * re).tanh_of()).min_of(f)
    } else if e <= T::from_f64(10.0) {
        f
    } else {
        T::from_f64(-0.27)
    }
}

/// The near-wall damping of the lift of Shaver & Podowski (2015) at the
/// wall distance `s` = y/d in bubble diameters: 0 for s < ½ (a bubble
/// whose centre is closer than its radius touches the wall, the shear
/// lift of the free stream does not apply), 3(2s − 1)² − 2(2s − 1)³
/// between ½ and 1 and 1 beyond. On wall-resolving grids the first cells
/// lie well inside a bubble radius, where the undamped lift with the wall
/// shear drives the bubbles into the wall at metres per second.
#[inline(always)]
pub fn lift_wall_damping<T: Real>(s: T) -> T {
    if !(s.to_f64().is_finite()) || s >= T::ONE {
        T::ONE
    } else if s <= T::from_f64(0.5) {
        T::ZERO
    } else {
        let x = T::from_f64(2.0) * s - T::ONE;
        T::from_f64(3.0) * x * x - T::from_f64(2.0) * x * x * x
    }
}

/// What [`cell_forces`] gives per cell.
#[derive(Clone, Copy, Debug, Default)]
pub struct CellForces<T> {
    /// K V (kg/s): the implicit drag of the rows.
    pub kv: T,
    /// (lift + wall lubrication) V on the gas (N).
    pub fv: [T; 3],
    /// μ_BIT of Sato (Pa s).
    pub mu_bit: T,
    /// The dispersion coefficient D = C_TD K (ν_t/σ_TD)(1/α_g + 1/α_l)
    /// (kg/(m s²)... per unit gradient of α: N/m³).
    pub disp: T,
    /// α* of the dispersion ([`alpha_dispersion`]), the α_g of the gas's
    /// [`cell_body`].
    pub alpha_td: T,
}

/// Inputs of [`cell_forces`].
#[derive(Clone, Copy)]
pub struct CellIn<'a, T> {
    /// Cell volumes.
    pub volume: &'a [T],
    /// α_g per cell.
    pub alpha: &'a [T],
    /// The total fraction of all dispersed phases per cell (MP5); empty:
    /// `alpha` (one dispersed phase).
    pub alpha_tot: &'a [T],
    /// Liquid velocity.
    pub ul: Vec3<'a, T>,
    /// Gas velocity.
    pub ug: Vec3<'a, T>,
    /// The gradients of the three liquid velocity components (∇u_x, ∇u_y,
    /// ∇u_z).
    pub grad_ul: [Vec3<'a, T>; 3],
    /// Wall distance per cell (m).
    pub wall_y: &'a [T],
    /// Unit wall normal into the fluid per cell.
    pub wall_n: Vec3<'a, T>,
    /// ν_t of the liquid per cell (m²/s); empty: laminar.
    pub nu_t: &'a [T],
    /// The cell size h (m): the shortest distance to a neighbour centre.
    pub h: &'a [T],
    /// ∇α_g per cell.
    pub grad_alpha: Vec3<'a, T>,
    /// The bubble diameter per cell (m; MP4, the size of the local
    /// subcooling); empty: the constant d.
    pub diam: &'a [T],
    /// The continuity share s_l of the liquid per cell (MP5e,
    /// [`blend_shares`]); empty: no blending (the liquid is continuous
    /// everywhere).
    pub share_l: &'a [T],
    /// The continuity share s_k of this dispersed phase per cell (MP5e;
    /// empty with `share_l`).
    pub share_g: &'a [T],
}

/// The gas fraction α* of the turbulent dispersion of a cell: α_g, but at
/// least h |∇α_g| (and the residual fraction). The dispersion of Burns et
/// al. drifts the gas at (ν_t/σ_TD) ∇α_g/α_g, a diffusion velocity that
/// grows without bound where a cell is nearly empty beside a full one;
/// with α* it is at most about (ν_t/σ_TD)/h, the diffusion velocity of
/// the grid, and where α_g varies over several cells (α_g > h |∇α_g|) the
/// model is unchanged (D354).
#[inline(always)]
pub fn alpha_dispersion<T: Real>(alpha: T, h: T, grad: [T; 3], alpha_min: T) -> T {
    let g = dot(grad, grad).sqrt_of();
    alpha.max_of(h * g).max_of(alpha_min)
}

/// The interphase forces of cell `c`.
///
/// # Safety
/// The arrays have an entry for `c`.
#[inline(always)]
pub unsafe fn cell_forces<T: Real>(c: usize, inp: &CellIn<T>, k: &Constants<T>) -> CellForces<T> {
    // SAFETY: guaranteed by the caller.
    unsafe {
        let vol = ld(inp.volume, c);
        let a = ld(inp.alpha, c).max_of(T::ZERO).min_of(T::ONE);
        let a_tot = if inp.alpha_tot.is_empty() {
            a
        } else {
            ld(inp.alpha_tot, c).max_of(a).min_of(T::ONE)
        };
        let ul = inp.ul.at(c);
        let ug = inp.ug.at(c);
        let ur = sub(ug, ul);
        let urm = dot(ur, ur).sqrt_of();
        let dd = if inp.diam.is_empty() {
            k.d
        } else {
            ld(inp.diam, c)
        };
        let kk = drag_k_swarm(k, a, a_tot, urm, dd);
        // (MP5e: the liquid's share s_l of being the continuous phase; the
        // bubble law above holds with s_l, the liquid as droplets in this
        // phase with its share s_k, and the other forces fade with s_l)
        let blend = !inp.share_l.is_empty();
        let (s_l, s_g) = if blend {
            (ld(inp.share_l, c), ld(inp.share_g, c))
        } else {
            (T::ONE, T::ZERO)
        };
        let k_drag = if blend {
            let drops = if s_g > T::ZERO {
                drag_k_in(
                    T::ONE - a_tot,
                    k.rho_l,
                    k.d_l,
                    a,
                    k.rho_g,
                    k.mu_g,
                    k.sigma,
                    g_abs(k),
                    urm,
                    k.alpha_min,
                )
            } else {
                T::ZERO
            };
            s_l * kk + s_g * drops
        } else {
            kk
        };
        let re = k.rho_l * urm * dd / k.mu_l;
        let mut f = [T::ZERO; 3];
        // lift
        let cl = match k.lift {
            LIFT_TOMIYAMA => lift_tomiyama_d(k, re, dd),
            LIFT_CONSTANT => k.c_lift,
            _ => T::ZERO,
        };
        let cl = if k.lift_damping != 0 {
            cl * lift_wall_damping(ld(inp.wall_y, c) / dd)
        } else {
            cl
        };
        if cl != T::ZERO {
            let g = [
                inp.grad_ul[0].at(c),
                inp.grad_ul[1].at(c),
                inp.grad_ul[2].at(c),
            ];
            // ω = ∇ × u (g[i][j] = ∂u_i/∂x_j)
            let w = [g[2][1] - g[1][2], g[0][2] - g[2][0], g[1][0] - g[0][1]];
            let x = cross(ur, w);
            let s = -cl * k.rho_l * a;
            f = [s * x[0], s * x[1], s * x[2]];
        }
        // wall lubrication
        if k.wall == WALL_HOSOKAWA {
            // (a bubble centre is at least d/2 from the wall: closer cell
            // centres take the force at y = d/2, where (d/2y)² = 1; the
            // force of the formula there grows as 1/y² and drove the gas
            // of the wall cells at tens of m/s at a pipe inlet, D353)
            let y = ld(inp.wall_y, c).max_of(T::from_f64(0.5) * dd);
            if y > T::ZERO && y.to_f64().is_finite() {
                let n = inp.wall_n.at(c);
                let un = dot(ur, n);
                let par = [ur[0] - un * n[0], ur[1] - un * n[1], ur[2] - un * n[2]];
                let u2 = dot(par, par);
                let eo = eotvos(k, dd);
                let fw = if re > T::ZERO {
                    (T::from_f64(7.0) / pow(re, 1.9)).max_of(T::from_f64(0.0217) * eo)
                } else {
                    T::from_f64(0.0217) * eo
                };
                // (2/d) f (d/2y)² = f d/(2 y²)
                let s = fw * dd / (T::from_f64(2.0) * y * y) * a * k.rho_l * u2;
                f = [f[0] + s * n[0], f[1] + s * n[1], f[2] + s * n[2]];
            }
        }
        let mu_bit = k.sato * k.rho_l * a * dd * urm;
        let a_td = alpha_dispersion(a, ld(inp.h, c), inp.grad_alpha.at(c), k.alpha_min);
        let disp = if k.c_td > T::ZERO && !inp.nu_t.is_empty() {
            let ag = a_td;
            let al = (T::ONE - a_tot).max_of(k.alpha_min);
            k.c_td * kk * ld(inp.nu_t, c) / T::from_f64(SIGMA_TD) * (T::ONE / ag + T::ONE / al)
        } else {
            T::ZERO
        };
        if blend {
            // (lift, wall force, turbulent dispersion and the bubble-induced
            // viscosity are those of bubbles in the liquid: they act with
            // the liquid's share; the liquid as droplets in a gas has none
            // of them in this model)
            CellForces {
                kv: k_drag * vol,
                fv: [s_l * f[0] * vol, s_l * f[1] * vol, s_l * f[2] * vol],
                mu_bit: s_l * mu_bit,
                disp: s_l * disp,
                alpha_td: a_td,
            }
        } else {
            CellForces {
                kv: kk * vol,
                fv: [f[0] * vol, f[1] * vol, f[2] * vol],
                mu_bit,
                disp,
                alpha_td: a_td,
            }
        }
    }
}

/// Partial elimination of the drag (Spalding 1980, D353) of one velocity
/// component of a cell. The rows were solved with the drag K V on the
/// diagonals a_g, a_l and the other phase lagged in the source: the gas
/// with the liquid `ul_lag`, the liquid with the solved gas `ug`. With
/// H_g = a_g u_g − K V u_l,lag and H_l = a_l u_l − K V u_g (everything of
/// the rows but the drag) the pair
///   a_g u_g − K V u_l = H_g,   a_l u_l − K V u_g = H_l
/// is solved exactly: the drag is implicit between the phases, and a
/// light phase follows the heavy one at once in place of over the outer
/// iterations. Returns (u_g, u_l); a singular pair (no drag) keeps the
/// solved values.
#[inline(always)]
pub fn eliminate<T: Real>(kv: T, ag: T, al: T, ug: T, ul: T, ul_lag: T) -> (T, T) {
    let det = ag * al - kv * kv;
    if det.partial_cmp(&T::ZERO) != Some(core::cmp::Ordering::Greater) || kv == T::ZERO {
        return (ug, ul);
    }
    let hg = ag * ug - kv * ul_lag;
    let hl = al * ul - kv * ug;
    ((al * hg + kv * hl) / det, (ag * hl + kv * hg) / det)
}

/// The phase coefficients D_k = ∂u_k/∂(−∇p) V of the eliminated pair
/// (D353) from the coefficients of the separate rows d_k = V/a_k (without
/// the phase fraction; `v` the cell volume): with a_k = V/d_k and
/// det = a_g a_l − (K V)²,
///   D_g = V (a_l α_g + K V α_l)/det,  D_l = V (a_g α_l + K V α_g)/det.
/// Without drag that is α_k d_k; a gas without volume (α_g = 0) gets the
/// liquid's response through the drag. Returns (D_g, D_l).
#[inline(always)]
pub fn eliminate_d<T: Real>(v: T, kv: T, alpha_g: T, dg: T, dl: T) -> (T, T) {
    let al_ = T::ONE - alpha_g;
    let (ag, al) = (v / dg, v / dl);
    let det = ag * al - kv * kv;
    if det.partial_cmp(&T::ZERO) != Some(core::cmp::Ordering::Greater) || kv == T::ZERO {
        return (alpha_g * dg, al_ * dl);
    }
    (
        v * (al * alpha_g + kv * al_) / det,
        v * (ag * al_ + kv * alpha_g) / det,
    )
}

/// The most dispersed phases one device call eliminates (MP5, D380).
pub const MAX_DISP: usize = 8;

/// Partial elimination of the drag of one velocity component of a cell
/// with `nd` dispersed phases (MP5, D380): [`eliminate`] for a liquid
/// that has drag with each of them. The rows of the dispersed phases k were
/// solved with their drag K_k V on the diagonals `a[k]` and the liquid
/// `ul_lag` in the source, the liquid's row with the solved `u[k]`; with
/// H_k = a_k u_k − K_k V u_l,lag and H_l = a_l u_l − Σ_k K_k V u_k the
/// system
///   a_k u_k − K_k V u_l = H_k,   a_l u_l − Σ_k K_k V u_k = H_l
/// has an arrowhead matrix (symmetric, diagonally dominant), solved in
/// O(nd) by the Schur complement of the liquid:
///   u_l (a_l − Σ K_k² V²/a_k) = H_l + Σ K_k V H_k/a_k,
///   u_k = (H_k + K_k V u_l)/a_k.
/// With `nd` = 1 it is [`eliminate`] itself. Returns the solved
/// `(u[..nd], u_l)`; a singular system (no drag) keeps the solved values.
#[inline(always)]
pub fn eliminate_many<T: Real>(
    nd: usize,
    kv: &[T; MAX_DISP],
    a: &[T; MAX_DISP],
    al: T,
    u: &[T; MAX_DISP],
    ul: T,
    ul_lag: T,
) -> ([T; MAX_DISP], T) {
    if nd == 1 {
        let (g, l) = eliminate(kv[0], a[0], al, u[0], ul, ul_lag);
        let mut o = *u;
        o[0] = g;
        return (o, l);
    }
    let mut s = T::ZERO;
    let mut sh = T::ZERO;
    let mut sku = T::ZERO;
    let mut h = [T::ZERO; MAX_DISP];
    for k in 0..nd.min(MAX_DISP) {
        if kv[k] == T::ZERO {
            continue;
        }
        h[k] = a[k] * u[k] - kv[k] * ul_lag;
        let q = kv[k] / a[k];
        s += q * kv[k];
        sh += q * h[k];
        sku += kv[k] * u[k];
    }
    let det = al - s;
    if det.partial_cmp(&T::ZERO) != Some(core::cmp::Ordering::Greater) || s == T::ZERO {
        return (*u, ul);
    }
    let hl = al * ul - sku;
    let nl = (hl + sh) / det;
    let mut o = *u;
    for k in 0..nd.min(MAX_DISP) {
        if kv[k] != T::ZERO {
            o[k] = (h[k] + kv[k] * nl) / a[k];
        }
    }
    (o, nl)
}

/// The phase coefficients of the eliminated system of [`eliminate_many`]
/// (D_k = ∂u_k/∂(−∇p) V of every phase, MP5): the solution x of the same
/// system with the fractions on the right, a_k x_k − K_k V x_l = α_k,
/// a_l x_l − Σ K_k V x_k = α_l, times V. `d` holds the separate rows'
/// V/a_k (without the phase fractions) in and D_k out; `dl` the liquid's
/// in the same way, `alpha` the fractions of the dispersed phases and
/// `v` the cell volume. With `nd` = 1 it is [`eliminate_d`]; without drag
/// D_k = α_k d_k. Returns (D[..nd], D_l).
#[inline(always)]
pub fn eliminate_d_many<T: Real>(
    nd: usize,
    v: T,
    kv: &[T; MAX_DISP],
    alpha: &[T; MAX_DISP],
    d: &[T; MAX_DISP],
    dl: T,
) -> ([T; MAX_DISP], T) {
    if nd == 1 {
        let (g, l) = eliminate_d(v, kv[0], alpha[0], d[0], dl);
        let mut o = *d;
        o[0] = g;
        return (o, l);
    }
    let mut at = T::ZERO;
    for &a in alpha.iter().take(nd) {
        at += a;
    }
    let al_ = T::ONE - at;
    let al = v / dl;
    let mut s = T::ZERO;
    let mut sa = T::ZERO;
    let mut a = [T::ZERO; MAX_DISP];
    for k in 0..nd.min(MAX_DISP) {
        a[k] = v / d[k];
        if kv[k] == T::ZERO {
            continue;
        }
        let q = kv[k] / a[k];
        s += q * kv[k];
        sa += q * alpha[k];
    }
    let det = al - s;
    let mut o = *d;
    if det.partial_cmp(&T::ZERO) != Some(core::cmp::Ordering::Greater) || s == T::ZERO {
        for k in 0..nd.min(MAX_DISP) {
            o[k] = alpha[k] * d[k];
        }
        return (o, al_ * dl);
    }
    let xl = (al_ + sa) / det;
    for k in 0..nd.min(MAX_DISP) {
        let x = if kv[k] == T::ZERO {
            alpha[k] / a[k]
        } else {
            (alpha[k] + kv[k] * xl) / a[k]
        };
        o[k] = v * x;
    }
    (o, v * xl)
}

/// Solves A x = b for the `n` × `n` matrix `a` (n ≤ [`MAX_PH`]) by
/// Gaussian elimination without pivoting, in place (x in `b`). The
/// matrices of the elimination are symmetric and diagonally dominant (the
/// drag of every pair is on both diagonals), so every pivot stays
/// positive; false where one is not (then `b` is spoiled and the caller
/// keeps its values).
#[inline(always)]
#[allow(clippy::needless_range_loop)]
pub fn solve_dense<T: Real>(n: usize, a: &mut [[T; MAX_PH]; MAX_PH], b: &mut [T; MAX_PH]) -> bool {
    let n = n.min(MAX_PH);
    for i in 0..n {
        let p = a[i][i];
        if p.partial_cmp(&T::ZERO) != Some(core::cmp::Ordering::Greater) {
            return false;
        }
        for r in (i + 1)..n {
            if a[r][i] == T::ZERO {
                continue;
            }
            let f = a[r][i] / p;
            for c in (i + 1)..n {
                a[r][c] -= f * a[i][c];
            }
            a[r][i] = T::ZERO;
            b[r] -= f * b[i];
        }
    }
    for i in (0..n).rev() {
        let mut s = b[i];
        for c in (i + 1)..n {
            s -= a[i][c] * b[c];
        }
        b[i] = s / a[i][i];
    }
    true
}

/// The off-diagonal of the elimination matrix: −K V of every pair, the
/// liquid last (`kt` of the pairs with the liquid, `pairs` of the
/// dispersed pairs, [`pair_index`]).
#[inline(always)]
#[allow(clippy::needless_range_loop)]
fn couple<T: Real>(
    nd: usize,
    kt: &[T; MAX_DISP],
    pairs: &[T; MAX_PAIRS],
    a: &mut [[T; MAX_PH]; MAX_PH],
) {
    for k in 0..nd {
        a[k][nd] = -kt[k];
        a[nd][k] = -kt[k];
        for m in (k + 1)..nd {
            let q = pairs[pair_index(nd, k, m)];
            a[k][m] = -q;
            a[m][k] = -q;
        }
    }
}

/// [`eliminate_many`] with drag between dispersed phases too (MP5e, the
/// N × N drag matrix): the rows of the dispersed phases k were solved with
/// all their drag on the diagonal `a[k]` (with the liquid, `kt[k]`, and
/// with every other dispersed phase m, `pairs`) and the other phases
/// lagged in the source (the liquid `ul_lag`, the dispersed phases
/// `u_lag`), the liquid's row with the solved `u`. With H_k = a_k u_k −
/// kt_k u_l,lag − Σ_m K_km V u_m,lag and H_l = a_l u_l − Σ_k kt_k u_k the
/// system a_k u_k − kt_k u_l − Σ_m K_km V u_m = H_k, a_l u_l − Σ_k kt_k
/// u_k = H_l is solved directly ([`solve_dense`]). Returns (u[..nd],
/// u_l); a singular system keeps the solved values.
#[inline(always)]
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn eliminate_full<T: Real>(
    nd: usize,
    kt: &[T; MAX_DISP],
    pairs: &[T; MAX_PAIRS],
    a: &[T; MAX_DISP],
    al: T,
    u: &[T; MAX_DISP],
    ul: T,
    ul_lag: T,
    u_lag: &[T; MAX_DISP],
) -> ([T; MAX_DISP], T) {
    let nd = nd.min(MAX_DISP);
    let mut m = [[T::ZERO; MAX_PH]; MAX_PH];
    let mut b = [T::ZERO; MAX_PH];
    couple(nd, kt, pairs, &mut m);
    let mut hl = al * ul;
    for k in 0..nd {
        m[k][k] = a[k];
        let mut h = a[k] * u[k] - kt[k] * ul_lag;
        for j in 0..nd {
            if j != k {
                // (−K_kj V u_j,lag: the stored off-diagonal is −K V)
                h += m[k][j] * u_lag[j];
            }
        }
        b[k] = h;
        hl -= kt[k] * u[k];
    }
    m[nd][nd] = al;
    b[nd] = hl;
    if !solve_dense(nd + 1, &mut m, &mut b) {
        return (*u, ul);
    }
    let mut o = *u;
    o[..nd].copy_from_slice(&b[..nd]);
    (o, b[nd])
}

/// The phase coefficients D of the system of [`eliminate_full`] (MP5e):
/// the solution x of the same matrix with the fractions on the right
/// (the liquid's 1 − Σ α_k), times V; `d` the separate rows' V/a_k in, as
/// [`eliminate_d_many`]. A singular system gives α_k d_k.
#[inline(always)]
#[allow(clippy::needless_range_loop)]
pub fn eliminate_d_full<T: Real>(
    nd: usize,
    v: T,
    kt: &[T; MAX_DISP],
    pairs: &[T; MAX_PAIRS],
    alpha: &[T; MAX_DISP],
    d: &[T; MAX_DISP],
    dl: T,
) -> ([T; MAX_DISP], T) {
    let nd = nd.min(MAX_DISP);
    let mut m = [[T::ZERO; MAX_PH]; MAX_PH];
    let mut b = [T::ZERO; MAX_PH];
    couple(nd, kt, pairs, &mut m);
    let mut at = T::ZERO;
    for k in 0..nd {
        m[k][k] = v / d[k];
        b[k] = alpha[k];
        at += alpha[k];
    }
    m[nd][nd] = v / dl;
    b[nd] = T::ONE - at;
    let mut o = *d;
    if !solve_dense(nd + 1, &mut m, &mut b) {
        for k in 0..nd {
            o[k] = alpha[k] * d[k];
        }
        return (o, (T::ONE - at) * dl);
    }
    for k in 0..nd {
        o[k] = v * b[k];
    }
    (o, v * b[nd])
}

/// The cell force per unit phase volume b_k of the gas (`gas`) or the
/// liquid: gravity (ρ_k − ρ_l) g and the dispersion ∓(D/α_k) ∇α_g
/// (`alpha`: α* of [`alpha_dispersion`] for the gas, α_g for the liquid).
#[inline(always)]
pub fn cell_body<T: Real>(k: &Constants<T>, gas: bool, alpha: T, disp: T, grad: [T; 3]) -> [T; 3] {
    if gas {
        let a = alpha.max_of(k.alpha_min);
        let s = disp / a;
        let r = k.rho_g - k.rho_l;
        [
            r * k.g[0] - s * grad[0],
            r * k.g[1] - s * grad[1],
            r * k.g[2] - s * grad[2],
        ]
    } else {
        let a = (T::ONE - alpha).max_of(k.alpha_min);
        let s = disp / a;
        [s * grad[0], s * grad[1], s * grad[2]]
    }
}

/// What [`face_arrays`] gives per face.
#[derive(Clone, Copy, Debug, Default)]
pub struct FaceArrays<T> {
    /// The face viscosity α_g,f (μ_g + μ_t,f ρ_g/ρ_l) of the gas.
    pub mu_g: T,
    /// α_l,f (μ_eff,f + μ_BIT,f) of the liquid.
    pub mu_l: T,
    /// The offset o_g,f/α_g,f of the gas.
    pub off_g: T,
    /// The offset o_l,f/α_l,f of the liquid.
    pub off_l: T,
    /// The conductance C_TD (ν_t/σ_TD)/α_l,f |S|²/(d·S) of the dispersion
    /// in the α equation (interior faces; 0 on the boundary and without
    /// dispersion): the drift −C_TD (ν_t/σ_TD)(1/α_g + 1/α_l) ∇α_g of the
    /// gas carries the volume C_TD (ν_t/σ_TD) ∇α_g/α_l (D354).
    pub td: T,
}

/// Inputs of [`face_arrays`].
#[derive(Clone, Copy)]
pub struct FaceIn<'a, T> {
    /// Connectivity.
    pub topo: &'a Topology<'a>,
    /// Interpolation weights of the owner.
    pub weight: &'a [T],
    /// Cell centroids.
    pub cell_centroid: &'a Vec3<'a, T>,
    /// Face centroids.
    pub face_centroid: &'a Vec3<'a, T>,
    /// The shift of the periodic faces (the neighbour centroid); empty.
    pub shift: &'a Vec3<'a, T>,
    /// α_g per cell.
    pub alpha: &'a [T],
    /// α_g of the inflow per boundary face.
    pub alpha_b: &'a [T],
    /// α_g per face (the face value of the gas flux).
    pub alpha_gf: &'a [T],
    /// α_l per face (the face value of the liquid flux).
    pub alpha_lf: &'a [T],
    /// μ_l + μ_t of the liquid per face (the turbulence model's face
    /// viscosity).
    pub mu_eff: &'a [T],
    /// μ_BIT per cell.
    pub mu_bit: &'a [T],
    /// The dispersion coefficient D per cell.
    pub disp: &'a [T],
    /// 1 per boundary face of an inflow (α_b given), 0 elsewhere (α_b =
    /// α_P).
    pub inflow: &'a [u32],
    /// |S|²/(d·S) per face.
    pub dgeo: &'a [T],
    /// The continuity share s_l of the liquid per cell (MP5e); empty: no
    /// blending.
    pub share_l: &'a [T],
}

/// The face arrays of face `f`.
///
/// # Safety
/// The arrays have an entry for `f` and its cells.
#[inline(always)]
pub unsafe fn face_arrays<T: Real>(f: usize, inp: &FaceIn<T>, k: &Constants<T>) -> FaceArrays<T> {
    // SAFETY: guaranteed by the caller.
    unsafe {
        let t = inp.topo;
        let p = ld(t.owner, f) as usize;
        let xp = inp.cell_centroid.at(p);
        let ap = ld(inp.alpha, p);
        let (d, an, w, nb) = if f < t.n_interior {
            let n = ld(t.neighbour, f) as usize;
            let xn = crate::fv::neighbour_centroid(f, n, t, inp.cell_centroid, inp.shift);
            (sub(xn, xp), ld(inp.alpha, n), ld(inp.weight, f), Some(n))
        } else {
            let fb = f - t.n_interior;
            let ab = if ld(inp.inflow, fb) != 0 {
                ld(inp.alpha_b, fb)
            } else {
                ap
            };
            (sub(inp.face_centroid.at(f), xp), ab, T::ONE, None)
        };
        let wn = T::ONE - w;
        let (bit, disp) = match nb {
            Some(n) => (
                w * ld(inp.mu_bit, p) + wn * ld(inp.mu_bit, n),
                w * ld(inp.disp, p) + wn * ld(inp.disp, n),
            ),
            None => (ld(inp.mu_bit, p), ld(inp.disp, p)),
        };
        let agf = ld(inp.alpha_gf, f);
        let alf = ld(inp.alpha_lf, f);
        let mu_eff = ld(inp.mu_eff, f);
        let mu_t = (mu_eff - k.mu_l).max_of(T::ZERO);
        let jump = an - ap;
        // (the face α* of the dispersion, as alpha_dispersion: at least the
        // jump of α across the face)
        let ag = agf.max_of(k.alpha_min);
        let ag_td = ag.max_of(jump.abs());
        let al = alf.max_of(k.alpha_min);
        let r = k.rho_g - k.rho_l;
        let td = if nb.is_some() && k.c_td > T::ZERO {
            // (1/α_l at most 10: the conductance only damps the step)
            let al = al.max_of(T::from_f64(0.1));
            let td = k.c_td * mu_t / (k.rho_l * T::from_f64(SIGMA_TD) * al) * ld(inp.dgeo, f);
            match nb {
                // (MP5e: the dispersion fades with the liquid's share, as
                // its force in the cells; 1 exactly where both cells are
                // liquid-continuous)
                Some(n) if !inp.share_l.is_empty() => {
                    let sp = ld(inp.share_l, p);
                    (sp + wn * (ld(inp.share_l, n) - sp)) * td
                }
                _ => td,
            }
        } else {
            T::ZERO
        };
        FaceArrays {
            mu_g: ag * (k.mu_g + mu_t * k.rho_g / k.rho_l),
            mu_l: al * (mu_eff + bit),
            off_g: r * dot(k.g, d) - disp / ag_td * jump,
            off_l: disp / al * jump,
            td,
        }
    }
}

#[cfg(test)]
mod tests {
    extern crate std;
    use super::*;
    use std::vec;
    use std::vec::Vec;

    /// With one dispersed phase the N-phase elimination is the pair of
    /// [`eliminate`] and [`eliminate_d`] bit for bit.
    #[test]
    fn one_dispersed_phase_is_the_pair() {
        let (kv, ag, al) = (3.0_f64, 5.0, 40.0);
        let (ug, ul, lag) = (0.7_f64, 0.4, 0.45);
        let mut k = [0.0; MAX_DISP];
        let mut a = [0.0; MAX_DISP];
        let mut u = [0.0; MAX_DISP];
        (k[0], a[0], u[0]) = (kv, ag, ug);
        let (o, l) = eliminate_many(1, &k, &a, al, &u, ul, lag);
        let (g0, l0) = eliminate(kv, ag, al, ug, ul, lag);
        assert_eq!((o[0].to_bits(), l.to_bits()), (g0.to_bits(), l0.to_bits()));
        let mut al_ = [0.0; MAX_DISP];
        al_[0] = 0.25;
        let mut d = [0.0; MAX_DISP];
        d[0] = 0.1;
        let (o, l) = eliminate_d_many(1, 2.0, &k, &al_, &d, 0.3);
        let (g0, l0) = eliminate_d(2.0, kv, 0.25, 0.1, 0.3);
        assert_eq!((o[0].to_bits(), l.to_bits()), (g0.to_bits(), l0.to_bits()));
    }

    /// Three dispersed phases: the solution satisfies every row of the
    /// arrowhead system, and the coefficients D solve the same system with
    /// the fractions on the right.
    #[test]
    fn several_phases_solve_the_arrowhead_system() {
        let nd = 3;
        let k = [3.0_f64, 1.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        let a = [5.0_f64, 4.0, 2.0, 1.0, 1.0, 1.0, 1.0, 1.0];
        let u = [0.7_f64, 0.6, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0];
        let (al, ul, lag) = (40.0_f64, 0.4, 0.45);
        let (o, l) = eliminate_many(nd, &k, &a, al, &u, ul, lag);
        // the rows: a_k u_k' − K_k u_l' = a_k u_k − K_k lag
        for i in 0..nd {
            let lhs = a[i] * o[i] - k[i] * l;
            let rhs = a[i] * u[i] - k[i] * lag;
            assert!((lhs - rhs).abs() < 1e-12, "row {i}: {lhs} against {rhs}");
        }
        let sum: f64 = (0..nd).map(|i| k[i] * u[i]).sum();
        let sum_new: f64 = (0..nd).map(|i| k[i] * o[i]).sum();
        assert!((al * l - sum_new - (al * ul - sum)).abs() < 1e-12);
        // a phase without drag keeps its velocity exactly
        assert_eq!(o[2], u[2]);
        // D: two phases with the same K, a and α behave as one phase of
        // twice the K and α with the diagonal of both (half the V/a)
        let v = 2.0;
        let (alpha, dd) = ([0.1_f64, 0.1, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], 0.05_f64);
        let kk = [1.2_f64, 1.2, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        let d2 = [dd, dd, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0];
        let (dm, dlm) = eliminate_d_many(2, v, &kk, &alpha, &d2, 0.2);
        // as one phase: the same liquid, the drag and fraction doubled, a
        // diagonal that is the sum of the two rows' (V/d is additive)
        let (d1, dl1) = eliminate_d(v, 2.4, 0.2, dd / 2.0, 0.2);
        // (each phase moves like the combined one)
        assert!((dm[0] - d1).abs() < 1e-12 * d1.abs(), "{dm:?} {d1}");
        assert!((dm[1] - d1).abs() < 1e-12 * d1.abs(), "{dm:?} {d1}");
        assert!((dlm - dl1).abs() < 1e-12 * dl1.abs(), "{dlm} {dl1}");
    }

    /// The swarm correction: with the total fraction equal to the phase's
    /// own it is the drag of one phase; more fraction from other phases
    /// raises the mixture viscosity and with it K per unit α.
    #[test]
    fn swarm_drag_sees_the_total_fraction() {
        let c = Constants::<f64> {
            rho_l: 998.2,
            rho_g: 1.2,
            mu_l: 1.0e-3,
            mu_g: 1.8e-5,
            sigma: 0.072,
            d: 4.0e-3,
            g: [0.0, -9.81, 0.0],
            lift: LIFT_NONE,
            c_lift: 0.0,
            lift_damping: 0,
            wall: WALL_NONE,
            c_td: 0.0,
            sato: 0.0,
            alpha_min: 1e-6,
            d_l: 0.0,
        };
        let one = drag_k_d(&c, 0.05, 0.01, c.d);
        assert_eq!(
            drag_k_swarm(&c, 0.05, 0.05, 0.01, c.d).to_bits(),
            one.to_bits()
        );
        // Stokes regime: K = 18 μ α/((1 − α_tot) d²)
        let k2 = drag_k_swarm(&c, 0.05, 0.25, 1e-9, c.d);
        let stokes = 18.0 * c.mu_l * 0.05 / (0.75 * c.d * c.d);
        assert!((k2 / stokes - 1.0).abs() < 1e-4, "{k2} {stokes}");
    }

    fn water_steam() -> Constants<f64> {
        Constants::<f64> {
            rho_l: 958.4,
            rho_g: 0.5977,
            mu_l: 2.82e-4,
            mu_g: 1.227e-5,
            sigma: 0.0589,
            d: 7.0e-3,
            g: [-9.81, 0.0, 0.0],
            lift: LIFT_TOMIYAMA,
            c_lift: 0.0,
            lift_damping: 1,
            wall: WALL_HOSOKAWA,
            c_td: 1.0,
            sato: 0.6,
            alpha_min: 1e-6,
            d_l: 0.5e-3,
        }
    }

    /// The continuity shares (MP5e): they add up to 1; a phase of at least
    /// the full fraction is the continuous phase alone; between the start
    /// and the full fraction the share moves smoothly and monotonely; with
    /// every phase below the start the shares are the fractions.
    #[test]
    fn blending_shares_add_up_and_switch_smoothly() {
        let (a0, a1) = (0.3, 0.7);
        assert_eq!(continuity(0.3_f64, a0, a1), 0.0);
        assert_eq!(continuity(0.7_f64, a0, a1), 1.0);
        assert!((continuity(0.5_f64, a0, a1) - 0.5).abs() < 1e-15);
        // the bubbly liquid: the liquid is the continuous phase alone
        let s = blend_shares(2, &arr(&[0.1, 0.15]), a0, a1);
        assert_eq!((s[0], s[1], s[2]), (0.0, 0.0, 1.0));
        // packed steam: steam continuous, water and air dispersed in it
        let s = blend_shares(2, &arr(&[0.005, 0.98]), a0, a1);
        assert_eq!((s[0], s[1], s[2]), (0.0, 1.0, 0.0));
        // three phases between start and full: no phase alone, Σ s = 1
        let s = blend_shares(2, &arr(&[0.35, 0.33]), a0, a1);
        assert!(
            (s[0] + s[1] + s[2] - 1.0).abs() < 1e-15 && s[0] > s[1],
            "{s:?}"
        );
        // a sweep of steam from 0 to 1 against the liquid: Σ s = 1 and
        // the steam's share rises monotonely
        let mut last = -1.0;
        for i in 0..=200 {
            let a = 0.005 * f64::from(i);
            let s = blend_shares(1, &arr(&[a]), a0, a1);
            assert!((s[0] + s[1] - 1.0).abs() < 1e-14, "{a}: {s:?}");
            assert!(s[0] >= last - 1e-15, "{a}: {} after {last}", s[0]);
            last = s[0];
        }
        // half and half: both continuous by half
        let s = blend_shares(1, &arr(&[0.5]), a0, a1);
        assert!((s[0] - 0.5).abs() < 1e-14, "{s:?}");
        // five phases all below the start: the shares are the fractions
        let al = arr(&[0.2, 0.2, 0.2, 0.2]);
        let s = blend_shares(4, &al, a0, a1);
        for x in s.iter().take(5) {
            assert!((x - 0.2).abs() < 1e-12, "{s:?}");
        }
    }

    /// The drag of one phase dispersed in another (MP5e): bubbles in the
    /// liquid are the law of [`drag_k_swarm`]; drops in a gas tend to
    /// Stokes drag 18 μ_c α/d² at zero slip and to C_D = 0.44 at a large
    /// Reynolds number.
    #[test]
    fn drag_of_one_phase_in_another() {
        let c = water_steam();
        let g = 9.81;
        for (a, at, ur) in [(0.1, 0.2, 0.3), (0.3, 0.3, 0.01), (0.05, 0.6, 1.0)] {
            let k1 = drag_k_swarm(&c, a, at, ur, c.d);
            let k2 = drag_k_in(
                a,
                c.rho_g,
                c.d,
                1.0 - at,
                c.rho_l,
                c.mu_l,
                c.sigma,
                g,
                ur,
                c.alpha_min,
            );
            assert!((k1 / k2 - 1.0).abs() < 1e-12, "{k1} {k2}");
        }
        // water drops of 0.5 mm in steam
        let a = 0.02;
        let stokes = 18.0 * c.mu_g * a / (c.d_l * c.d_l);
        let k0 = drag_k_in(
            a,
            c.rho_l,
            c.d_l,
            0.98,
            c.rho_g,
            c.mu_g,
            c.sigma,
            g,
            0.0,
            c.alpha_min,
        );
        assert!((k0 / stokes - 1.0).abs() < 1e-14, "{k0} {stokes}");
        let ur = 200.0; // Re about 4900
        let kf = drag_k_in(
            a,
            c.rho_l,
            c.d_l,
            0.98,
            c.rho_g,
            c.mu_g,
            c.sigma,
            g,
            ur,
            c.alpha_min,
        );
        let newton = 0.75 * 0.44 * c.rho_g * a * ur / c.d_l;
        assert!((kf / newton - 1.0).abs() < 1e-12, "{kf} {newton}");
        // the drops in steam drag far less than steam bubbles of the same
        // fraction in water
        let kb = drag_k_swarm(&c, a, a, 0.2, c.d);
        let kd = drag_k_in(
            a,
            c.rho_l,
            c.d_l,
            1.0 - a,
            c.rho_g,
            c.mu_g,
            c.sigma,
            g,
            0.2,
            c.alpha_min,
        );
        assert!(kd < 0.1 * kb, "{kd} {kb}");
    }

    /// The pair drag of two dispersed phases (MP5e) is symmetric in the
    /// two phases, and none where neither is continuous (D380).
    #[test]
    fn pair_drag_is_symmetric_and_needs_a_continuous_phase() {
        let steam = water_steam();
        let mut air = water_steam();
        (air.rho_g, air.mu_g, air.d) = (0.946, 2.19e-5, 3.0e-3);
        let (a, b) = (
            pair_drag(&air, 0.01, 0.0, &steam, 0.97, 1.0, 0.4),
            pair_drag(&steam, 0.97, 1.0, &air, 0.01, 0.0, 0.4),
        );
        assert!(a > 0.0);
        assert_eq!(a.to_bits(), b.to_bits());
        let s = blend_shares(2, &arr(&[0.1, 0.12]), 0.3, 0.7);
        let k = pair_drag(&air, 0.1, s[0], &steam, 0.12, s[1], 0.4);
        assert_eq!(k, 0.0);
    }

    /// A random symmetric, diagonally dominant system: the direct solve
    /// satisfies every row.
    #[test]
    #[allow(clippy::needless_range_loop)]
    fn dense_solve_of_a_dominant_system() {
        let n = 6;
        let mut seed = 12345u64;
        let mut rnd = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            ((seed >> 11) as f64) / ((1u64 << 53) as f64)
        };
        let mut a = [[0.0; MAX_PH]; MAX_PH];
        for i in 0..n {
            for j in (i + 1)..n {
                let x = -rnd();
                a[i][j] = x;
                a[j][i] = x;
            }
        }
        for i in 0..n {
            let off: f64 = (0..n).filter(|&j| j != i).map(|j| a[i][j].abs()).sum();
            a[i][i] = off + 0.1 + rnd();
        }
        let b0: Vec<f64> = (0..n).map(|_| rnd() - 0.5).collect();
        let mut b = [0.0; MAX_PH];
        b[..n].copy_from_slice(&b0);
        let a0 = a;
        assert!(solve_dense(n, &mut a, &mut b));
        for i in 0..n {
            let r: f64 = (0..n).map(|j| a0[i][j] * b[j]).sum::<f64>() - b0[i];
            assert!(r.abs() < 1e-13, "row {i}: {r}");
        }
        let mut z = [[0.0; MAX_PH]; MAX_PH];
        assert!(!solve_dense(2, &mut z, &mut [0.0; MAX_PH]));
    }

    /// The N × N elimination (MP5e): without drag between dispersed phases
    /// it is the arrowhead of [`eliminate_many`] and [`eliminate_d_many`];
    /// with it every row of the full system holds, the drag forces of the
    /// cell add up to zero, and D solves the same matrix with the
    /// fractions.
    #[test]
    fn full_elimination_solves_the_n_by_n_system() {
        let nd = 3;
        let kt = arr(&[3.0, 1.5, 0.7]);
        let a = arr(&[5.0, 4.0, 2.5]);
        let u = arr(&[0.7, 0.6, 0.5]);
        let lag = arr(&[0.65, 0.62, 0.4]);
        let (al, ul, ul_lag) = (40.0_f64, 0.4, 0.45);
        let zero = [0.0; MAX_PAIRS];
        let (o1, l1) = eliminate_full(nd, &kt, &zero, &a, al, &u, ul, ul_lag, &lag);
        let (o2, l2) = eliminate_many(nd, &kt, &a, al, &u, ul, ul_lag);
        for k in 0..nd {
            assert!((o1[k] - o2[k]).abs() < 1e-13, "{o1:?} {o2:?}");
        }
        assert!((l1 - l2).abs() < 1e-13);
        let alpha = arr(&[0.1, 0.05, 0.2]);
        let d = arr(&[0.05, 0.08, 0.02]);
        let (v, dl) = (2.0, 0.3);
        let (e1, f1) = eliminate_d_full(nd, v, &kt, &zero, &alpha, &d, dl);
        let (e2, f2) = eliminate_d_many(nd, v, &kt, &alpha, &d, dl);
        for k in 0..nd {
            assert!((e1[k] / e2[k] - 1.0).abs() < 1e-12, "{e1:?} {e2:?}");
        }
        assert!((f1 / f2 - 1.0).abs() < 1e-12);
        // with drag between the dispersed phases; their rows carry it on
        // the diagonal
        let mut pairs = [0.0; MAX_PAIRS];
        pairs[pair_index(nd, 0, 1)] = 0.9;
        pairs[pair_index(nd, 1, 2)] = 2.0;
        let mut ad = a;
        ad[0] += 0.9;
        ad[1] += 0.9 + 2.0;
        ad[2] += 2.0;
        let (o, l) = eliminate_full(nd, &kt, &pairs, &ad, al, &u, ul, ul_lag, &lag);
        let kp = |i: usize, j: usize| -> f64 {
            if i == j {
                0.0
            } else {
                pairs[pair_index(nd, i.min(j), i.max(j))]
            }
        };
        for i in 0..nd {
            let others: f64 = (0..nd).map(|j| kp(i, j) * o[j]).sum();
            let others_lag: f64 = (0..nd).map(|j| kp(i, j) * lag[j]).sum();
            let lhs = ad[i] * o[i] - kt[i] * l - others;
            let rhs = ad[i] * u[i] - kt[i] * ul_lag - others_lag;
            assert!((lhs - rhs).abs() < 1e-12, "row {i}: {lhs} {rhs}");
        }
        let lhs = al * l - (0..nd).map(|i| kt[i] * o[i]).sum::<f64>();
        let rhs = al * ul - (0..nd).map(|i| kt[i] * u[i]).sum::<f64>();
        assert!((lhs - rhs).abs() < 1e-12);
        // the drag forces of the cell cancel (each pair equal and
        // opposite)
        let mut sum = 0.0;
        for i in 0..nd {
            sum += kt[i] * (l - o[i]) + kt[i] * (o[i] - l);
            for j in 0..nd {
                sum += kp(i, j) * (o[j] - o[i]);
            }
        }
        assert!(sum.abs() < 1e-13, "{sum}");
        // D: the same matrix with the fractions on the right
        let dd = arr(&[v / ad[0], v / ad[1], v / ad[2]]);
        let (e, f) = eliminate_d_full(nd, v, &kt, &pairs, &alpha, &dd, v / al);
        let x: Vec<f64> = (0..nd).map(|i| e[i] / v).collect();
        let xl = f / v;
        for i in 0..nd {
            let others: f64 = (0..nd).map(|j| kp(i, j) * x[j]).sum();
            let r = ad[i] * x[i] - kt[i] * xl - others - alpha[i];
            assert!(r.abs() < 1e-13, "D row {i}: {r}");
        }
        let at: f64 = (0..nd).map(|i| alpha[i]).sum();
        let r = al * xl - (0..nd).map(|i| kt[i] * x[i]).sum::<f64>() - (1.0 - at);
        assert!(r.abs() < 1e-13, "D row of the liquid: {r}");
    }

    fn arr(v: &[f64]) -> [f64; MAX_DISP] {
        let mut a = [0.0; MAX_DISP];
        a[..v.len()].copy_from_slice(v);
        a
    }

    /// The limiter of van Leer: 0 against the slope, 1 on a uniform slope,
    /// below 2 and below 2 r.
    #[test]
    fn van_leer_limiter() {
        assert_eq!(van_leer(-1.0_f64), 0.0);
        assert_eq!(van_leer(0.0_f64), 0.0);
        assert_eq!(van_leer(1.0_f64), 1.0);
        for i in 1..200 {
            let r = 0.05 * f64::from(i);
            let p = van_leer(r);
            assert!(p <= 2.0 * r && p < 2.0, "{r} {p}");
        }
    }

    /// The fluxes of the fractions of ALL phases through an interior face
    /// add up to the mixture flux j, for any limiter: the liquid's flux is
    /// that of the same function with the liquid as a listed phase and
    /// another phase as the remainder.
    #[test]
    fn transport_fluxes_add_up_to_the_mixture_flux() {
        // three phases a, b, c with Σ α = 1 in both cells and Σ ∇α·d = 0
        let ap = [0.12_f64, 0.31, 0.57];
        let an = [0.30_f64, 0.05, 0.65];
        let sp = [0.10_f64, -0.20, 0.10];
        let sn = [0.25_f64, -0.05, -0.20];
        let phi = [0.8_f64, -0.3, 0.45];
        for scheme in [TRANSPORT_UPWIND, TRANSPORT_VAN_LEER] {
            for j in [0.37_f64, -0.37, 0.0] {
                // a and b listed, c the remainder
                let g = transport_interior(
                    2,
                    scheme,
                    &arr(&ap[..2]),
                    &arr(&an[..2]),
                    &arr(&sp[..2]),
                    &arr(&sn[..2]),
                    &arr(&phi[..2]),
                    phi[2],
                    j,
                );
                // c and a listed, b the remainder
                let h = transport_interior(
                    2,
                    scheme,
                    &arr(&[ap[2], ap[0]]),
                    &arr(&[an[2], an[0]]),
                    &arr(&[sp[2], sp[0]]),
                    &arr(&[sn[2], sn[0]]),
                    &arr(&[phi[2], phi[0]]),
                    phi[1],
                    j,
                );
                assert!((g[0] - h[1]).abs() < 1e-15, "{} {}", g[0], h[1]);
                let sum = g[0] + g[1] + h[0];
                assert!((sum - j).abs() < 1e-15, "scheme {scheme} j {j}: {sum}");
            }
        }
    }

    /// Phases that move together are carried by the mixture flux alone,
    /// and a uniform field gives α_k φ_k whatever the slip.
    #[test]
    fn transport_of_equal_velocities_and_uniform_fields() {
        let ap = arr(&[0.2, 0.1]);
        let an = arr(&[0.4, 0.3]);
        let z = arr(&[0.0, 0.0]);
        let g = transport_interior(
            2,
            TRANSPORT_UPWIND,
            &ap,
            &an,
            &z,
            &z,
            &arr(&[0.5, 0.5]),
            0.5,
            0.5,
        );
        assert!((g[0] - 0.1).abs() < 1e-15 && (g[1] - 0.05).abs() < 1e-15);
        // uniform: j = Σ α φ
        let a = arr(&[0.25, 0.15]);
        let phi = [0.9_f64, -0.2];
        let phi_l = 0.3;
        let j = 0.25 * 0.9 - 0.15 * 0.2 + 0.6 * phi_l;
        let g = transport_interior(2, TRANSPORT_VAN_LEER, &a, &a, &z, &z, &arr(&phi), phi_l, j);
        assert!((g[0] - 0.25 * 0.9).abs() < 1e-15, "{}", g[0]);
        assert!((g[1] + 0.15 * 0.2).abs() < 1e-15, "{}", g[1]);
    }

    /// A boundary face: an inflow gives the inflow fraction times the
    /// phase flux, an outflow the owner's, a wall nothing.
    #[test]
    fn transport_boundary_faces() {
        let ap = arr(&[0.3, 0.2]);
        let ab = arr(&[0.05, 0.0]);
        // inflow: all phases enter, j of the inflow fractions
        let phi = [-0.4_f64, -0.6];
        let phi_l = -0.2;
        let j = 0.05 * phi[0] + 0.95 * phi_l;
        let g = transport_boundary(2, &ap, &ab, &arr(&phi), phi_l, j);
        assert!((g[0] - 0.05 * phi[0]).abs() < 1e-15, "{}", g[0]);
        assert_eq!(g[1], 0.0);
        // outflow with the fractions of the mixture flux
        let phi = [0.7_f64, 0.5];
        let phi_l = 0.4;
        let j = 0.3 * 0.7 + 0.2 * 0.5 + 0.5 * 0.4;
        let g = transport_boundary(2, &ap, &ab, &arr(&phi), phi_l, j);
        assert!((g[0] - 0.21).abs() < 1e-15 && (g[1] - 0.1).abs() < 1e-15);
        // a wall
        let g = transport_boundary(2, &ap, &ab, &arr(&[0.0, 0.0]), 0.0, 0.0);
        assert_eq!((g[0], g[1]), (0.0, 0.0));
        // a closed face: a flux of round-off has the fractions of the cell
        // whatever its sign
        let shut = arr(&[crate::vof::CLOSED; 2]);
        let g = |s: f64| transport_boundary(2, &ap, &shut, &arr(&[s, 2.0 * s]), 3.0 * s, 0.0);
        let (out, back) = (g(1e-25), g(-1e-25));
        assert_eq!((out[0], out[1]), (-back[0], -back[1]));
    }

    /// One row of cells, two dispersed phases that slip against the liquid
    /// in opposite directions in a closed box (j = 0): the fractions stay
    /// in [0, 1], each phase keeps its volume, the three fractions keep
    /// the sum 1 to round-off, and the second-order scheme keeps a block
    /// sharper than the first-order one.
    #[test]
    fn transport_in_a_row_of_cells_is_bounded_and_sharp() {
        let n = 80;
        let run = |scheme: u32| -> (Vec<[f64; 2]>, f64) {
            let mut a: Vec<[f64; 2]> = (0..n)
                .map(|i| {
                    [
                        if (20..40).contains(&i) { 0.3 } else { 0.0 },
                        if (45..60).contains(&i) { 0.2 } else { 0.0 },
                    ]
                })
                .collect();
            let grad = |a: &Vec<[f64; 2]>, i: usize, k: usize| -> f64 {
                let l = if i == 0 { a[i][k] } else { a[i - 1][k] };
                let r = if i == n - 1 { a[i][k] } else { a[i + 1][k] };
                0.5 * (r - l)
            };
            let mut worst: f64 = 0.0;
            // interior face i between cells i and i + 1; phase volume
            // fluxes: phase 0 to the right, phase 1 to the left, the
            // liquid such that j = 0 with the upwind fractions
            for _ in 0..120 {
                let mut flux = vec![[0.0; 2]; n - 1];
                let mut liq = vec![0.0; n - 1];
                for f in 0..n - 1 {
                    let (p, q) = (f, f + 1);
                    let (u0, u1) = (0.2, -0.15);
                    let al = 1.0 - a[p][0] - a[q][1];
                    let ul = -(a[p][0] * u0 + a[q][1] * u1) / al;
                    let g = transport_interior(
                        2,
                        scheme,
                        &arr(&a[p]),
                        &arr(&a[q]),
                        &arr(&[grad(&a, p, 0), grad(&a, p, 1)]),
                        &arr(&[grad(&a, q, 0), grad(&a, q, 1)]),
                        &arr(&[u0, u1]),
                        ul,
                        0.0,
                    );
                    // the liquid's own flux: the liquid listed, phase 1
                    // the remainder
                    let lp = 1.0 - a[p][0] - a[p][1];
                    let lq = 1.0 - a[q][0] - a[q][1];
                    let gl = |c: usize| -(grad(&a, c, 0) + grad(&a, c, 1));
                    let h = transport_interior(
                        2,
                        scheme,
                        &arr(&[lp, a[p][0]]),
                        &arr(&[lq, a[q][0]]),
                        &arr(&[gl(p), grad(&a, p, 0)]),
                        &arr(&[gl(q), grad(&a, q, 0)]),
                        &arr(&[ul, u0]),
                        u1,
                        0.0,
                    );
                    flux[f] = [g[0], g[1]];
                    liq[f] = h[0];
                    worst = worst.max((g[0] + g[1] + h[0]).abs());
                }
                let dt = 1.0; // Courant number 0.2 with a cell length of 1
                for i in 0..n {
                    for k in 0..2 {
                        let out = if i < n - 1 { flux[i][k] } else { 0.0 };
                        let inn = if i > 0 { flux[i - 1][k] } else { 0.0 };
                        a[i][k] -= dt * (out - inn);
                    }
                }
            }
            (a, worst)
        };
        let (up, e1) = run(TRANSPORT_UPWIND);
        let (vl, e2) = run(TRANSPORT_VAN_LEER);
        assert!(e1 < 1e-15 && e2 < 1e-15, "sum of the fluxes: {e1} {e2}");
        for a in [&up, &vl] {
            for k in 0..2 {
                let v: f64 = a.iter().map(|x| x[k]).sum();
                let v0 = if k == 0 { 0.3 * 20.0 } else { 0.2 * 15.0 };
                assert!((v - v0).abs() < 1e-12, "volume of phase {k}: {v}");
                for x in a.iter() {
                    assert!(x[k] > -1e-12 && x[k] < 1.0 + 1e-12, "{}", x[k]);
                    assert!(x[0] + x[1] < 1.0 + 1e-12);
                }
            }
        }
        // sharper: the block that moved 24 cells keeps its height (within
        // 0.1 %: the speed of a phase follows the face fractions of the
        // others, so its field is compressed slightly where they change)
        let peak = |a: &Vec<[f64; 2]>| a.iter().map(|x| x[0]).fold(0.0, f64::max);
        assert!((peak(&vl) / 0.3 - 1.0).abs() < 1e-3, "{}", peak(&vl));
        assert!(peak(&up) <= 0.3 + 1e-12, "{}", peak(&up));
        let width = |a: &Vec<[f64; 2]>| a.iter().filter(|x| x[0] > 0.003 && x[0] < 0.297).count();
        assert!(
            width(&vl) * 2 <= width(&up),
            "smeared cells: second order {} first order {}",
            width(&vl),
            width(&up)
        );
    }
}
