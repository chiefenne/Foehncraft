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
    for k in 0..nd {
        out[k] = g[k];
    }
    out
}

/// As [`transport_interior`] for a boundary face: each phase has one face
/// value, the owner's where its flux leaves and the inflow value `ab`
/// where it enters (the liquid's are the remainders), and G_k = a_k (j +
/// Σ_m a_m (φ_k − φ_m)): a_k φ_k where all phases enter or all leave with
/// the fractions the mixture flux was made of.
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
        a[k] = if phi[k] >= T::ZERO { ap[k] } else { ab[k] };
        f[k] = phi[k];
        tp += ap[k];
        tb += ab[k];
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
        CellForces {
            kv: kk * vol,
            fv: [f[0] * vol, f[1] * vol, f[2] * vol],
            mu_bit,
            disp,
            alpha_td: a_td,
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
            k.c_td * mu_t / (k.rho_l * T::from_f64(SIGMA_TD) * al) * ld(inp.dgeo, f)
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
