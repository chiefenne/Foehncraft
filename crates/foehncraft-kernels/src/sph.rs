//! Smoothed particle hydrodynamics (step 40, L56): the pair sums of a
//! weakly compressible liquid, written once for the CPU threads and the
//! GPU, in f64 or f32.
//!
//! Every body gathers over the neighbour list of one particle and returns
//! its sums; nothing is scattered, so a result does not depend on the
//! number of threads (D31).
//!
//! # Precision without large coordinates
//!
//! Positions enter as offsets from the centre of the particle's search
//! cell. The distance of a pair is the difference of the two offsets minus
//! the shift of the neighbour's cell (one of 27, packed into the upper bits
//! of the list entry). The numbers stay of the size of the kernel support
//! wherever the particle is, so f32 pair sums do not lose digits in a long
//! domain.
//!
//! # Equations
//!
//! With the Wendland C2 kernel W (Wendland 1995), r_ij = r_i − r_j,
//! e_ij = r_ij/|r_ij|, volumes V and v_ij = v_i − v_j:
//!
//! ```text
//! dρ_i/dt = ρ_i Σ_j v_ij·∇W V_j + diffusion
//! dv_i/dt = −(2/ρ_i) Σ_j P*_ij ∇W V_j + viscosity + g
//! ```
//!
//! The stabilisation is one of two published forms (`RIEMANN` of the bodies):
//!
//! - **Riemann**: P* and the density diffusion are those of a linear
//!   Riemann problem along e_ij with the dissipation limiter of Zhang, Hu &
//!   Adams (2017, J. Comput. Phys. 335);
//! - **delta**: the density diffusion of Molteni & Colagrossi (2009) and
//!   Antuono et al. (2010, Comput. Phys. Commun. 181) with a small
//!   artificial viscosity.
//!
//! In both the hydrostatic part ρ₀ g·r_ij is taken out of the pressure
//! difference of the diffusion (Fourtakas et al. 2019, Comput. Fluids 190),
//! so that still water is not diffused.
//!
//! In the bulk of the liquid a negative pressure takes the difference form
//! p_j − p_i (tensile instability control, Sun et al. 2018, Comput. Phys.
//! Commun. 224); at the free surface the sum form stays.
//!
//! A wall is several layers of wall particles that carry their normal, depth
//! and motion but no pressure of their own: a pair of a liquid and a wall
//! particle is a one-sided Riemann problem along the wall normal (Zhang et
//! al. 2017). The viscous force acts along the pair (Monaghan & Gingold
//! 1983, J. Comput. Phys. 52), so that the pairs keep the angular momentum.
//! No-slip takes the wall particle's velocity from the linear
//! profile through the wall (Morris, Fox & Zhu 1997, J. Comput. Phys. 136).
//!
//! # Particles of several sizes
//!
//! With `ADAPT` every particle has a smoothing length of its own and a pair
//! takes the kernel of the mean of its two ([`Reach`]): the kernel is the
//! same from both sides, so the forces of a pair stay equal and opposite,
//! V_i V_j being symmetric too.

use foehncraft_core::Real;

/// Bits of a list entry that hold the particle index.
pub const INDEX_BITS: u32 = 27;
const INDEX_MASK: u32 = (1 << INDEX_BITS) - 1;
/// Largest number of particles of one kind that a list entry can address.
pub const MAX_PARTICLES: usize = 1 << INDEX_BITS;

/// Packs a neighbour: its index and the code of its cell (0 to 26,
/// (dx+1) + 3 (dy+1) + 9 (dz+1)).
#[inline(always)]
pub fn pack(index: u32, cell: u32) -> u32 {
    index | (cell << INDEX_BITS)
}

/// The index and the cell code of a list entry.
#[inline(always)]
pub fn unpack(entry: u32) -> (usize, usize) {
    (
        (entry & INDEX_MASK) as usize,
        (entry >> INDEX_BITS) as usize,
    )
}

/// A number type of the pair sums: an inverse square root from the bit
/// pattern of the number and Newton's iterations, additions and
/// multiplications only, so it is fast and has the same bits on every CPU
/// and GPU (the correctly rounded root of `foehncraft_core::math` takes
/// integer divisions).
pub trait PairReal: Real {
    /// 1/√x for a normal x > 0.
    fn rsqrt(self) -> Self;
}

impl PairReal for f64 {
    #[inline(always)]
    fn rsqrt(self) -> Self {
        let mut y = f64::from_bits(0x5FE6_EB50_C7B5_37A9 - (self.to_bits() >> 1));
        let half = 0.5 * self;
        y = y * (1.5 - half * y * y);
        y = y * (1.5 - half * y * y);
        y = y * (1.5 - half * y * y);
        y * (1.5 - half * y * y)
    }
}

impl PairReal for f32 {
    #[inline(always)]
    fn rsqrt(self) -> Self {
        let mut y = f32::from_bits(0x5F37_59DF - (self.to_bits() >> 1));
        let half = 0.5 * self;
        y = y * (1.5 - half * y * y);
        y = y * (1.5 - half * y * y);
        y * (1.5 - half * y * y)
    }
}

/// The constants of the pair sums.
#[derive(Clone, Copy, Debug)]
#[repr(C)]
pub struct Params<R> {
    /// 1/(2h): the kernel ends at r = 2h.
    pub inv_support: R,
    /// (2h)².
    pub support2: R,
    /// G of ∇W = −G (1 − r/2h)³ r_ij.
    pub grad: R,
    /// Reference density ρ₀.
    pub rho0: R,
    /// Speed of sound c₀.
    pub c0: R,
    /// 2 (d + 2) times the dynamic viscosity, d the number of dimensions.
    pub shear: R,
    /// Gravity.
    pub g: [R; 3],
    /// Limiter constant η of the Riemann dissipation.
    pub limiter: R,
    /// 2 δ h of the density diffusion.
    pub delta: R,
    /// α h of the artificial viscosity.
    pub alpha: R,
    /// Half the particle spacing: the least wall distance of the no-slip
    /// profile.
    pub half_spacing: R,
    /// div r below which a particle is at the free surface.
    pub surface: R,
    /// 1/W at the particle spacing, over the kernel's leading factor (for
    /// the clumping term of the shifting).
    pub inv_w_spacing: R,
    /// 1: walls hold the liquid (no-slip), 0: free slip.
    pub no_slip: u32,
    /// Twice the dynamic viscosity.
    pub viscosity2: R,
    /// 1 in two dimensions, else 0: closes the correction of the gradients.
    pub flat: R,
    /// G (2h)^(d+2), the same for every smoothing length (`ADAPT`).
    pub grad_unit: R,
}

/// The kernel of a pair.
#[derive(Clone, Copy)]
pub struct Reach<R> {
    /// 1/(2h).
    inv: R,
    /// (2h)².
    support2: R,
    /// G of ∇W = −G (1 − r/2h)³ r_ij.
    grad: R,
    /// h over the smoothing length of [`Params`].
    scale: R,
}

/// The kernel of a pair of particles with the smoothing lengths `hi` and
/// `hj`; without `ADAPT` that of [`Params`].
#[inline(always)]
fn reach<R: Real, const ADAPT: bool>(p: &Params<R>, hi: R, hj: R) -> Reach<R> {
    if !ADAPT {
        return Reach {
            inv: p.inv_support,
            support2: p.support2,
            grad: p.grad,
            scale: R::ONE,
        };
    }
    let support = hi + hj;
    let inv = R::ONE / support;
    let i2 = inv * inv;
    Reach {
        inv,
        support2: support * support,
        // (2h)^-4 in two dimensions, (2h)^-5 in three
        grad: p.grad_unit * i2 * i2 * (p.flat + (R::ONE - p.flat) * inv),
        scale: support * p.inv_support,
    }
}

/// The particles and lists that the bodies read.
#[derive(Clone, Copy)]
pub struct View<'a, R> {
    /// Liquid: offset from the cell centre, and pressure.
    pub x: &'a [[R; 4]],
    /// Liquid: velocity, and volume.
    pub v: &'a [[R; 4]],
    /// Wall: offset from the cell centre, and volume.
    pub wx: &'a [[R; 4]],
    /// Wall: velocity.
    pub wv: &'a [[R; 4]],
    /// Wall: unit normal into the liquid, and depth below the surface.
    pub wn: &'a [[R; 4]],
    /// Wall: acceleration.
    pub wa: &'a [[R; 4]],
    /// Wall: angular velocity (read by [`strain`] only).
    pub ws: &'a [[R; 4]],
    /// Liquid: rate of strain of the step (two entries per particle, see
    /// [`strain`]); empty: the viscous force along the pairs alone.
    pub strain: &'a [[R; 4]],
    /// List ranges: liquid neighbours of i in `ptr[2i]..ptr[2i+1]`,
    /// wall neighbours in `ptr[2i+1]..ptr[2i+2]`.
    pub ptr: &'a [u32],
    /// Packed neighbours.
    pub list: &'a [u32],
    /// Liquid: smoothing lengths, read with `ADAPT` only.
    pub h: &'a [R],
    /// Wall: smoothing lengths, read with `ADAPT` only.
    pub wh: &'a [R],
    /// Vector from the centre of the own cell to that of cell code c, for
    /// the vector form; the plain form computes it from `size`.
    pub shift: &'a [[R; 4]],
    /// Size of a search cell.
    pub size: R,
    /// 0: the lists lie one after the other, as `ptr` says. n: list i is
    /// the entries i, i + n, i + 2n, … (the GPU, whose threads then read
    /// neighbours in memory together), and `ptr[2i]` counts its liquid,
    /// `ptr[2i+1]` all its entries.
    pub stride: usize,
}

/// Where the list of a particle lies.
#[derive(Clone, Copy)]
struct Row {
    first: usize,
    liquid: usize,
    all: usize,
    step: usize,
}

/// Vector from the centre of a cell of `size` to that of cell code `c`: a
/// table would go to the slow local memory of a GPU thread.
#[inline(always)]
pub fn cell_shift<R: Real>(c: u32, size: R) -> [R; 4] {
    let y = c / 3;
    let z = y / 3;
    let of = |o: u32| match o {
        0 => -size,
        1 => R::ZERO,
        _ => size,
    };
    [of(c - 3 * y), of(y - 3 * z), of(z), R::ZERO]
}

impl<R: Real> View<'_, R> {
    /// The smoothing length of liquid particle `i` (0 without `ADAPT`).
    #[inline(always)]
    fn h<const ADAPT: bool>(&self, i: usize) -> R {
        if ADAPT { self.h[i] } else { R::ZERO }
    }

    /// The smoothing length of wall particle `j` (0 without `ADAPT`).
    #[inline(always)]
    fn wh<const ADAPT: bool>(&self, j: usize) -> R {
        if ADAPT { self.wh[j] } else { R::ZERO }
    }

    #[inline(always)]
    fn shift<const LANED: bool>(&self, c: usize) -> [R; 4] {
        if LANED {
            self.shift[c]
        } else {
            cell_shift(c as u32, self.size)
        }
    }

    #[inline(always)]
    fn row(&self, i: usize) -> Row {
        if self.stride == 0 {
            let first = self.ptr[2 * i] as usize;
            Row {
                first,
                liquid: self.ptr[2 * i + 1] as usize - first,
                all: self.ptr[2 * i + 2] as usize - first,
                step: 1,
            }
        } else {
            Row {
                first: i,
                liquid: self.ptr[2 * i] as usize,
                all: self.ptr[2 * i + 1] as usize,
                step: self.stride,
            }
        }
    }
}

#[inline(always)]
fn dot<R: Real>(a: [R; 3], b: [R; 3]) -> R {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// r_ij, r², from the offsets.
#[inline(always)]
fn pair<R: Real>(xi: [R; 4], xj: [R; 4], s: [R; 4]) -> ([R; 3], R) {
    let d = [
        xi[0] - xj[0] - s[0],
        xi[1] - xj[1] - s[1],
        xi[2] - xj[2] - s[2],
    ];
    (d, dot(d, d))
}

/// Pairs that the CPU handles together (vector lanes).
pub const LANES: usize = 8;

/// What a pair sum knows of its own particle.
#[derive(Clone, Copy)]
struct Own<R> {
    /// Pressure, and the pressure of the liquid pairs.
    p: R,
    pair_p: R,
    /// 2/ρ and 2 (d + 2) μ/ρ.
    k: R,
    visc: R,
    /// 2 μ/ρ.
    stress: R,
    /// Velocity of the shifting.
    drift: [R; 3],
}

/// A symmetric tensor: xx, yy, zz, xy, yz, zx.
type Sym<R> = [R; 6];

/// Reads the rate of strain of a particle.
#[inline(always)]
fn strain_of<R: Real>(s: &[[R; 4]], i: usize) -> Sym<R> {
    let (a, b) = (s[2 * i], s[2 * i + 1]);
    [a[0], a[1], a[2], a[3], b[0], b[1]]
}

/// S·d.
#[inline(always)]
fn times<R: Real>(s: &Sym<R>, d: [R; 3]) -> [R; 3] {
    [
        s[0] * d[0] + s[3] * d[1] + s[5] * d[2],
        s[3] * d[0] + s[1] * d[1] + s[4] * d[2],
        s[5] * d[0] + s[4] * d[1] + s[2] * d[2],
    ]
}

/// The two sums of a corrected velocity gradient: Σ G dd V and Σ G d Δv V.
#[inline(always)]
fn moments<R: Real>(d: [R; 3], dv: [R; 3], gw: R) -> [R; 15] {
    let g = [gw * d[0], gw * d[1], gw * d[2]];
    [
        g[0] * d[0],
        g[1] * d[1],
        g[2] * d[2],
        g[0] * d[1],
        g[1] * d[2],
        g[2] * d[0],
        g[0] * dv[0],
        g[0] * dv[1],
        g[0] * dv[2],
        g[1] * dv[0],
        g[1] * dv[1],
        g[1] * dv[2],
        g[2] * dv[0],
        g[2] * dv[1],
        g[2] * dv[2],
    ]
}

/// Half the spacing of the particles of smoothing length `hi`.
#[inline(always)]
fn half_spacing<R: Real, const ADAPT: bool>(p: &Params<R>, hi: R) -> R {
    if ADAPT {
        p.half_spacing * (hi + hi) * p.inv_support
    } else {
        p.half_spacing
    }
}

/// How much farther a wall particle at distance `d` lies from the liquid
/// particle than the wall: the no-slip profile goes on straight through the
/// surface (Takeda et al. 1994, Prog. Theor. Phys. 92; Morris et al. 1997,
/// J. Comput. Phys. 136).
#[inline(always)]
fn stretch<R: Real>(half_spacing: R, d: [R; 3], n: [R; 4]) -> R {
    let di = (dot(d, [n[0], n[1], n[2]]) - n[3]).max_of(half_spacing);
    R::ONE + n[3] / di
}

/// Distance factors of a pair: r², 1/r, 1 − r/2h (0 outside the kernel) and
/// G (1 − r/2h)³ V_j. Without a branch, so that the compiler can put the
/// pairs of a chunk into vector registers.
#[inline(always)]
fn factors<R: PairReal>(k: &Reach<R>, d: [R; 3], volume: R) -> (R, R, R, R) {
    let r2 = dot(d, d).max_of(k.support2 * R::from_f64(1e-12));
    let ir = r2.rsqrt();
    let f = (R::ONE - r2 * ir * k.inv).max_of(R::ZERO);
    (r2, ir, f, k.grad * f * f * f * volume)
}

/// Share of a liquid pair in the acceleration. With `STRESS` the viscous
/// part is that of the stresses of both particles, plus the force along the
/// pair of what the velocity differs from their gradients (`strain`: the sum
/// of both rates of strain), which damps what the gradients do not see.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn liquid_force<R: PairReal, const RIEMANN: bool, const STRESS: bool>(
    p: &Params<R>,
    k: &Reach<R>,
    o: &Own<R>,
    d: [R; 3],
    dv: [R; 3],
    pj: R,
    volume: R,
    strain: &Sym<R>,
) -> [R; 3] {
    let half = R::from_f64(0.5);
    let (_, ir, _, gw) = factors(k, d, volume);
    // approach speed U_L − U_R; with the gradients what is left of it between
    // the values that both particles have halfway
    let mut u = -dot(dv, d) * ir;
    let t = if STRESS {
        times(strain, d)
    } else {
        [R::ZERO; 3]
    };
    if STRESS {
        u += half * dot(t, d) * ir;
    }
    let q = if RIEMANN {
        half * p.rho0 * (p.limiter * u.max_of(R::ZERO)).min_of(p.c0) * u
    } else {
        half * (p.alpha * k.scale) * p.c0 * p.rho0 * ir * u
    };
    let press = o.k * (half * (o.pair_p + pj) + q) * gw;
    // along the pair, so that the pairs keep the angular momentum
    let sum = press + o.visc * gw * u * ir;
    let carry = gw * dot(o.drift, d);
    let mut out = [carry * dv[0], carry * dv[1], carry * dv[2]];
    if STRESS {
        for m in 0..3 {
            out[m] -= o.stress * gw * t[m];
        }
    }
    [
        sum * d[0] + out[0],
        sum * d[1] + out[1],
        sum * d[2] + out[2],
    ]
}

/// Share of a liquid pair in the density sums: rate, diffusion, div r and
/// the concentration gradient.
#[inline(always)]
fn liquid_density<R: PairReal, const RIEMANN: bool, const SHIFT: bool>(
    p: &Params<R>,
    k: &Reach<R>,
    pi: R,
    d: [R; 3],
    dv: [R; 3],
    pj: R,
    volume: R,
) -> [R; 6] {
    let (r2, ir, f, gw) = factors(k, d, volume);
    let jump = pi - pj - p.rho0 * dot(p.g, d);
    let along = if RIEMANN { r2 * ir } else { p.delta * k.scale };
    let t = if SHIFT { -gw * clump(p, f) } else { R::ZERO };
    [
        -gw * dot(dv, d),
        -gw * jump * along,
        gw * r2,
        t * d[0],
        t * d[1],
        t * d[2],
    ]
}

/// 1 + 0.2 (W/W(Δx))⁴ with W ∝ f⁴ (4 r/2h + 1).
#[inline(always)]
fn clump<R: Real>(p: &Params<R>, f: R) -> R {
    let w = f * f * f * f * (R::from_f64(5.0) - R::from_f64(4.0) * f) * p.inv_w_spacing;
    R::ONE + R::from_f64(0.2) * w * w * w * w
}

/// Sums `share(kernel, d, v_i − v_j, p_j, V_j, S_i + S_j)` over the liquid neighbours
/// of `i`, in the order of the list; the rates of strain S are zero without
/// `STRESS`. `LANED` collects the pairs inside the kernel
/// in chunks of [`LANES`]: the loop of a chunk has no branch and turns into
/// vector instructions, and each lane has its own sum (the same bits on
/// every CPU, not those of the plain loop); its lists lie one after the
/// other.
#[inline(always)]
fn over_liquid<
    R: PairReal,
    const N: usize,
    const LANED: bool,
    const STRESS: bool,
    const ADAPT: bool,
>(
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
    row: Row,
    share: impl Fn(&Reach<R>, [R; 3], [R; 3], R, R, &Sym<R>) -> [R; N],
) -> [R; N] {
    let (xi, vi) = (s.x[i], s.v[i]);
    let hi = s.h::<ADAPT>(i);
    let si = if STRESS {
        strain_of(s.strain, i)
    } else {
        [R::ZERO; 6]
    };
    let mut out = [R::ZERO; N];
    let gather = |e: u32| {
        let (j, c) = unpack(e);
        let (xj, vj) = (s.x[j], s.v[j]);
        let (d, _) = pair(xi, xj, s.shift::<LANED>(c));
        (
            d,
            [vi[0] - vj[0], vi[1] - vj[1], vi[2] - vj[2]],
            xj[3],
            vj[3],
            j,
        )
    };
    let strain = |j: usize| -> Sym<R> {
        let sj = strain_of(s.strain, j);
        core::array::from_fn(|m| si[m] + sj[m])
    };
    if !LANED {
        for k in 0..row.liquid {
            let (d, dv, pj, volume, j) = gather(s.list[row.first + k * row.step]);
            let t = if STRESS { strain(j) } else { si };
            let k = reach::<R, ADAPT>(p, hi, s.h::<ADAPT>(j));
            let a = share(&k, d, dv, pj, volume, &t);
            for m in 0..N {
                out[m] += a[m];
            }
        }
        return out;
    }
    let mut sums = [[R::ZERO; LANES]; N];
    let mut lanes = [[R::ZERO; LANES]; 15];
    let mut l = 0;
    let flush = |lanes: &[[R; LANES]; 15]| -> [[R; LANES]; N] {
        let mut part = [[R::ZERO; LANES]; N];
        for l in 0..LANES {
            let a = share(
                &reach::<R, ADAPT>(p, hi, lanes[14][l]),
                [lanes[0][l], lanes[1][l], lanes[2][l]],
                [lanes[3][l], lanes[4][l], lanes[5][l]],
                lanes[6][l],
                lanes[7][l],
                &core::array::from_fn(|m| if STRESS { lanes[8 + m][l] } else { R::ZERO }),
            );
            for m in 0..N {
                part[m][l] = a[m];
            }
        }
        part
    };
    let mut add = |part: [[R; LANES]; N]| {
        for m in 0..N {
            for l in 0..LANES {
                sums[m][l] += part[m][l];
            }
        }
    };
    for &e in &s.list[row.first..row.first + row.liquid] {
        let (d, dv, pj, volume, j) = gather(e);
        // written in any case, kept (l moves on) only inside the kernel
        let at = l & (LANES - 1);
        for m in 0..3 {
            lanes[m][at] = d[m];
            lanes[m + 3][at] = dv[m];
        }
        lanes[6][at] = pj;
        lanes[7][at] = volume;
        if STRESS {
            let t = strain(j);
            for m in 0..6 {
                lanes[8 + m][at] = t[m];
            }
        }
        let support2 = if ADAPT {
            let hj = s.h[j];
            lanes[14][at] = hj;
            (hi + hj) * (hi + hj)
        } else {
            p.support2
        };
        l += usize::from(dot(d, d) < support2);
        if l == LANES {
            add(flush(&lanes));
            l = 0;
        }
    }
    // the rest of the lanes: no volume, no share
    for v in &mut lanes[7][l..] {
        *v = R::ZERO;
    }
    add(flush(&lanes));
    for m in 0..N {
        let t = &sums[m];
        out[m] = ((t[0] + t[4]) + (t[1] + t[5])) + ((t[2] + t[6]) + (t[3] + t[7]));
    }
    out
}

/// The acceleration of liquid particle `i` without gravity. `surface` says
/// that the particle is at the free surface (of the step before); `rho` is
/// its density; `drift` the velocity of its shifting, against which the
/// velocity field is carried (the particle samples the field, it does not
/// take its velocity along). `wall(j, a)` gets the share of every wall
/// particle, for the forces on the bodies. `RIEMANN` is the stabilisation,
/// `LANED` the vector form for CPUs, `STRESS` the viscous force with the
/// rates of strain of the view.
#[inline(always)]
pub fn momentum<
    R: PairReal,
    const RIEMANN: bool,
    const LANED: bool,
    const STRESS: bool,
    const ADAPT: bool,
>(
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
    rho: R,
    surface: bool,
    drift: [R; 3],
    mut wall: impl FnMut(usize, [R; 3]),
) -> [R; 3] {
    let half = R::from_f64(0.5);
    let two = R::from_f64(2.0);
    let (xi, vi) = (s.x[i], s.v[i]);
    let pi = xi[3];
    let own = Own {
        p: pi,
        pair_p: if pi < R::ZERO && !surface { -pi } else { pi },
        k: two / rho,
        visc: p.shear / rho,
        stress: p.viscosity2 / rho,
        drift,
    };
    let row = s.row(i);
    let mut a =
        over_liquid::<R, 3, LANED, STRESS, ADAPT>(i, p, s, row, |k, d, dv, pj, volume, t| {
            liquid_force::<R, RIEMANN, STRESS>(p, k, &own, d, dv, pj, volume, t)
        });
    let hi = s.h::<ADAPT>(i);
    let nearest = half_spacing::<R, ADAPT>(p, hi);
    // a wall particle takes the stress of the particle
    let twice = if STRESS {
        strain_of(s.strain, i).map(|v| two * v)
    } else {
        [R::ZERO; 6]
    };
    for k in row.liquid..row.all {
        let (j, c) = unpack(s.list[row.first + k * row.step]);
        let xj = s.wx[j];
        let (d, r2) = pair(xi, xj, s.shift::<LANED>(c));
        let q = reach::<R, ADAPT>(p, hi, s.wh::<ADAPT>(j));
        if r2 >= q.support2 {
            continue;
        }
        let (_, ir, _, gw) = factors(&q, d, xj[3]);
        let scale = q.scale;
        let (vj, n, aw) = (s.wv[j], s.wn[j], s.wa[j]);
        let nn = [n[0], n[1], n[2]];
        let dv = [vi[0] - vj[0], vi[1] - vj[1], vi[2] - vj[2]];
        let rel = [p.g[0] - aw[0], p.g[1] - aw[1], p.g[2] - aw[2]];
        // the pressure at the wall particle: hydrostatic from particle i
        let pw = own.p - p.rho0 * dot(rel, d);
        let u = -two * dot(dv, nn);
        let q = if RIEMANN {
            half * p.rho0 * (p.limiter * u.max_of(R::ZERO)).min_of(p.c0) * u
        } else {
            half * (p.alpha * scale) * p.c0 * p.rho0 * ir * u.max_of(R::ZERO)
        };
        // under tension the difference, as for the liquid pairs: the sum form
        // on one side only would pull the particle into the wall
        let mut ps = half * (own.pair_p + pw) + q;
        // a wall does not pull at drops and at the edge of the liquid
        if surface {
            ps = ps.max_of(R::ZERO);
        }
        let mut sum = own.k * ps * gw;
        let mut shear = [R::ZERO; 3];
        if p.no_slip != 0 {
            sum += -own.visc * gw * stretch(nearest, d, n) * dot(dv, d) * ir * ir;
            if STRESS {
                shear = times(&twice, d);
                sum += half * own.visc * gw * dot(shear, d) * ir * ir;
            }
        }
        let share: [R; 3] = core::array::from_fn(|m| sum * d[m] - own.stress * gw * shear[m]);
        // a slip wall mirrors the tangential velocity
        let carry = gw * dot(own.drift, d);
        let through = dot(dv, nn);
        for m in 0..3 {
            let jump = if p.no_slip != 0 {
                dv[m]
            } else {
                through * nn[m]
            };
            a[m] += share[m] + carry * jump;
        }
        wall(j, share);
    }
    a
}

/// The rate of strain ½(∇v + ∇vᵀ) of liquid particle `i` with corrected
/// gradients (Randles & Libersky 1996, Comput. Methods Appl. Mech. Eng. 139;
/// Bonet & Lok 1999, ibid. 180: exact for a linear velocity), as xx, yy, zz,
/// xy and yz, zx. In no-slip walls the velocity relative to the motion of
/// the wall goes on straight through the surface. Where the neighbours do
/// not span the space (drops, the rim of the liquid) it fades to zero, and
/// with it the force of [`momentum`] to that along the pairs.
#[inline(always)]
pub fn strain<R: PairReal, const LANED: bool, const ADAPT: bool>(
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
) -> [[R; 4]; 2] {
    let (xi, vi) = (s.x[i], s.v[i]);
    let row = s.row(i);
    let mut a =
        over_liquid::<R, 15, LANED, false, ADAPT>(i, p, s, row, |k, d, dv, _, volume, _| {
            let (_, _, _, gw) = factors(k, d, volume);
            moments(d, dv, gw)
        });
    let hi = s.h::<ADAPT>(i);
    let nearest = half_spacing::<R, ADAPT>(p, hi);
    for k in row.liquid..row.all {
        let (j, c) = unpack(s.list[row.first + k * row.step]);
        let xj = s.wx[j];
        let (d, r2) = pair(xi, xj, s.shift::<LANED>(c));
        let q = reach::<R, ADAPT>(p, hi, s.wh::<ADAPT>(j));
        if r2 >= q.support2 {
            continue;
        }
        let (_, _, _, gw) = factors(&q, d, xj[3]);
        let (vj, n, w) = (s.wv[j], s.wn[j], s.ws[j]);
        // the motion of the wall as a solid body, from the wall particle to i
        let u = [
            w[1] * d[2] - w[2] * d[1],
            w[2] * d[0] - w[0] * d[2],
            w[0] * d[1] - w[1] * d[0],
        ];
        let rel: [R; 3] = core::array::from_fn(|m| vi[m] - vj[m] - u[m]);
        let f = stretch(nearest, d, n);
        let through = dot(rel, [n[0], n[1], n[2]]);
        let dv = core::array::from_fn(|m| {
            u[m] + f * if p.no_slip != 0 {
                rel[m]
            } else {
                through * n[m]
            }
        });
        let b = moments(d, dv, gw);
        for m in 0..15 {
            a[m] += b[m];
        }
    }
    let [xx, yy, mut zz, xy, yz, zx, ..] = a;
    zz += p.flat;
    let (cx, cy, cz) = (yy * zz - yz * yz, yz * zx - xy * zz, xy * yz - yy * zx);
    let det = xx * cx + xy * cy + zx * cz;
    // half a space of neighbours: 0.5, a quarter: 0.25
    let share = ((det - R::from_f64(0.2)) * R::from_f64(5.0))
        .max_of(R::ZERO)
        .min_of(R::ONE);
    if share == R::ZERO {
        return [[R::ZERO; 4]; 2];
    }
    let f = share / det;
    let b = [
        [cx, cy, cz],
        [cy, xx * zz - zx * zx, xy * zx - xx * yz],
        [cz, xy * zx - xx * yz, xx * yy - xy * xy],
    ];
    // row m of the inverse times column n of the sum
    let g = |m: usize, n: usize| b[m][0] * a[6 + n] + b[m][1] * a[9 + n] + b[m][2] * a[12 + n];
    let half = R::from_f64(0.5);
    let mean = |m: usize, n: usize| f * half * (g(m, n) + g(n, m));
    [
        [f * g(0, 0), f * g(1, 1), f * g(2, 2), mean(0, 1)],
        [mean(1, 2), mean(2, 0), R::ZERO, R::ZERO],
    ]
}

/// The sums of [`density`].
#[derive(Clone, Copy, Debug, Default)]
pub struct DensitySums<R> {
    /// dρ/dt.
    pub rate: R,
    /// div r: the number of dimensions inside the liquid, less at a free
    /// surface (Lee et al. 2008, J. Comput. Phys. 227).
    pub div_r: R,
    /// Σ (1 + 0.2 (W/W(Δx))⁴) ∇W V: the gradient of the particle
    /// concentration of the shifting (zero without `SHIFT`).
    pub drift: [R; 3],
}

/// The density rate of liquid particle `i`, its div r and, with `SHIFT`,
/// the gradient of the particle concentration (Lind et al. 2012; Sun et al.
/// 2017, Comput. Methods Appl. Mech. Eng. 315). `RIEMANN` and `LANED` as in
/// [`momentum`].
#[inline(always)]
pub fn density<
    R: PairReal,
    const RIEMANN: bool,
    const SHIFT: bool,
    const LANED: bool,
    const ADAPT: bool,
>(
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
    rho: R,
) -> DensitySums<R> {
    let two = R::from_f64(2.0);
    let (xi, vi) = (s.x[i], s.v[i]);
    let row = s.row(i);
    let [mut div, diff, mut div_r, d0, d1, d2] =
        over_liquid::<R, 6, LANED, false, ADAPT>(i, p, s, row, |k, d, dv, pj, volume, _| {
            liquid_density::<R, RIEMANN, SHIFT>(p, k, xi[3], d, dv, pj, volume)
        });
    let hi = s.h::<ADAPT>(i);
    let mut drift = [d0, d1, d2];
    // the share of walls that the liquid leaves
    let mut open = R::ZERO;
    for k in row.liquid..row.all {
        let (j, c) = unpack(s.list[row.first + k * row.step]);
        let xj = s.wx[j];
        let (d, r2) = pair(xi, xj, s.shift::<LANED>(c));
        let q = reach::<R, ADAPT>(p, hi, s.wh::<ADAPT>(j));
        if r2 >= q.support2 {
            continue;
        }
        let (r2, _, f, gw) = factors(&q, d, xj[3]);
        let (vj, n) = (s.wv[j], s.wn[j]);
        let nn = [n[0], n[1], n[2]];
        let dv = [vi[0] - vj[0], vi[1] - vj[1], vi[2] - vj[2]];
        // only the motion along the normal of the wall compresses
        let away = dot(dv, nn);
        let part = -two * gw * away * dot(nn, d);
        if away > R::ZERO {
            open += part;
        } else {
            div += part;
        }
        div_r += gw * r2;
        if SHIFT {
            let t = -gw * clump(p, f);
            for m in 0..3 {
                drift[m] += t * d[m];
            }
        }
    }
    // the pressure jump over ρ₀ c₀ (Riemann), over c₀² times c₀ (delta):
    // the same factor for ρ_i ≈ ρ₀
    let rest = div + diff / (p.rho0 * p.c0);
    // a wall does not hold liquid under tension that leaves it, a gap opens:
    // its share takes away the pressure within the time h/c₀, but does not
    // pull below zero
    let inv = if ADAPT {
        R::ONE / (hi + hi)
    } else {
        p.inv_support
    };
    let above = xi[3].max_of(R::ZERO) / (p.rho0 * p.c0) * two * inv;
    let open = open.max_of(-above - rest.max_of(R::ZERO));
    DensitySums {
        rate: rho * (rest + open),
        div_r,
        drift,
    }
}

/// [`momentum`] in the form that the view asks for: `STRESS` when it has
/// rates of strain, `ADAPT` when it has smoothing lengths.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
pub fn acceleration<R: PairReal, const LANED: bool>(
    riemann: bool,
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
    rho: R,
    surface: bool,
    drift: [R; 3],
    wall: impl FnMut(usize, [R; 3]),
) -> [R; 3] {
    macro_rules! go {
        ($a:literal, $b:literal, $c:literal) => {
            momentum::<R, $a, LANED, $b, $c>(i, p, s, rho, surface, drift, wall)
        };
    }
    match (riemann, !s.strain.is_empty(), !s.h.is_empty()) {
        (true, false, false) => go!(true, false, false),
        (true, true, false) => go!(true, true, false),
        (false, false, false) => go!(false, false, false),
        (false, true, false) => go!(false, true, false),
        (true, false, true) => go!(true, false, true),
        (true, true, true) => go!(true, true, true),
        (false, false, true) => go!(false, false, true),
        (false, true, true) => go!(false, true, true),
    }
}

/// [`density`] in the form that the view asks for.
#[inline(always)]
pub fn continuity<R: PairReal, const LANED: bool>(
    riemann: bool,
    shift: bool,
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
    rho: R,
) -> DensitySums<R> {
    match (riemann, shift, !s.h.is_empty()) {
        (true, true, false) => density::<R, true, true, LANED, false>(i, p, s, rho),
        (true, false, false) => density::<R, true, false, LANED, false>(i, p, s, rho),
        (false, true, false) => density::<R, false, true, LANED, false>(i, p, s, rho),
        (false, false, false) => density::<R, false, false, LANED, false>(i, p, s, rho),
        (true, true, true) => density::<R, true, true, LANED, true>(i, p, s, rho),
        (true, false, true) => density::<R, true, false, LANED, true>(i, p, s, rho),
        (false, true, true) => density::<R, false, true, LANED, true>(i, p, s, rho),
        (false, false, true) => density::<R, false, false, LANED, true>(i, p, s, rho),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn inverse_square_root() {
        let mut x = 1.3e-12_f64;
        while x < 1e12 {
            assert!((x.rsqrt() * foehncraft_core::math::sqrt(x) - 1.0).abs() < 1e-15 * 8.0);
            let y = x as f32;
            let e = f64::from(y.rsqrt()) * foehncraft_core::math::sqrt(f64::from(y)) - 1.0;
            assert!(e.abs() < 5e-7, "{x} {e}");
            x *= 1.37;
        }
    }

    #[test]
    fn entries_round_trip() {
        for (i, c) in [(0, 0), (5, 26), (MAX_PARTICLES as u32 - 1, 13)] {
            assert_eq!(unpack(pack(i, c)), (i as usize, c as usize));
        }
    }

    /// The rate of strain is exact for a linear velocity, with particles
    /// anywhere, and zero for a lone particle.
    #[test]
    fn strain_of_a_linear_velocity() {
        const N: usize = 40;
        let a = [[0.3, -1.2, 0.7], [2.1, 0.4, -0.6], [1.5, 0.9, -0.8]];
        let mut x = [[0.0; 4]; N];
        let mut v = [[0.0; 4]; N];
        let mut s = 0.37_f64;
        for i in 0..N {
            for q in x[i].iter_mut().take(3) {
                s = (s * 997.13 + 0.217) % 1.0;
                *q = if i == 0 { 0.0 } else { 1.2 * s - 0.6 };
            }
            for m in 0..3 {
                v[i][m] = 5.0 + (0..3).map(|n| a[m][n] * x[i][n]).sum::<f64>();
            }
            v[i][3] = 0.3;
        }
        let p = Params {
            inv_support: 0.8,
            support2: 1.0 / 0.64,
            grad: 5.0,
            rho0: 1.0,
            c0: 10.0,
            shear: 0.4,
            g: [0.0; 3],
            limiter: 3.0,
            delta: 0.1,
            alpha: 0.02,
            half_spacing: 0.1,
            surface: 2.0,
            inv_w_spacing: 1.3,
            no_slip: 1,
            viscosity2: 0.08,
            flat: 0.0,
            grad_unit: 5.0 / 0.8_f64.powi(5),
        };
        let list: [u32; N - 1] = core::array::from_fn(|j| pack(j as u32 + 1, 13));
        for n in [N as u32 - 1, 1] {
            let ptr = [0, n, n];
            let view = View {
                x: &x,
                v: &v,
                wx: &[],
                wv: &[],
                wn: &[],
                wa: &[],
                ws: &[],
                strain: &[],
                ptr: &ptr,
                list: &list,
                h: &[],
                wh: &[],
                shift: &[[0.0; 4]; 27],
                size: 0.0,
                stride: 0,
            };
            let on = f64::from(u8::from(n > 1));
            let of = |m: usize, n: usize| on * 0.5 * (a[m][n] + a[n][m]);
            let s = [
                strain::<f64, false, false>(0, &p, &view),
                strain::<f64, true, false>(0, &p, &view),
            ];
            for s in s {
                let exact = [of(0, 0), of(1, 1), of(2, 2), of(0, 1), of(1, 2), of(2, 0)];
                for (m, e) in exact.into_iter().enumerate() {
                    assert!((s[m / 4][m % 4] - e).abs() < 1e-11, "{m} {s:?} {exact:?}");
                }
            }
        }
    }

    /// The vector form of the sums gives the plain sums to rounding.
    #[test]
    fn lanes_agree_with_the_plain_loop() {
        const N: usize = 21;
        let mut x = [[0.0; 4]; N];
        let mut v = [[0.0; 4]; N];
        let mut s = 0.37_f64;
        for i in 0..N {
            for m in 0..4 {
                s = (s * 997.13 + 0.217) % 1.0;
                x[i][m] = 2.0 * s - 1.0;
                s = (s * 991.57 + 0.411) % 1.0;
                v[i][m] = s;
            }
        }
        let p = Params {
            inv_support: 0.8,
            support2: 1.0 / 0.64,
            grad: 3.0,
            rho0: 1.1,
            c0: 10.0,
            shear: 0.4,
            g: [0.1, -0.7, 0.2],
            limiter: 3.0,
            delta: 0.1,
            alpha: 0.02,
            half_spacing: 0.1,
            surface: 2.0,
            inv_w_spacing: 1.3,
            no_slip: 0,
            viscosity2: 0.1,
            flat: 0.0,
            grad_unit: 3.0 / 0.8_f64.powi(5),
        };
        let list: [u32; N - 1] = core::array::from_fn(|j| pack(j as u32 + 1, 13));
        let ptr = [0, N as u32 - 1, N as u32 - 1];
        // the smoothing length of the constants, and one of every particle
        let (same, mut own) = ([0.625; N], [0.0; N]);
        for h in &mut own {
            s = (s * 997.13 + 0.217) % 1.0;
            *h = 0.4 + 0.4 * s;
        }
        let of = |h| View {
            x: &x,
            v: &v,
            wx: &[],
            wv: &[],
            wn: &[],
            wa: &[],
            ws: &[],
            strain: &[],
            ptr: &ptr,
            list: &list,
            h,
            wh: &[],
            shift: &[[0.0; 4]; 27],
            size: 0.0,
            stride: 0,
        };
        let close = |a: f64, b: f64| assert!((a - b).abs() < 1e-11 * (1.0 + a.abs()), "{a} {b}");
        let d = [0.1, 0.2, -0.3];
        let q = &p;
        let force = |a: &View<'_, f64>| {
            [
                momentum::<f64, true, false, false, true>(0, q, a, 1.2, false, d, |_, _| {}),
                momentum::<f64, true, true, false, true>(0, q, a, 1.2, false, d, |_, _| {}),
            ]
        };
        let a =
            momentum::<f64, true, false, false, false>(0, q, &of(&[]), 1.2, false, d, |_, _| {});
        let b = momentum::<f64, true, true, false, false>(0, q, &of(&[]), 1.2, false, d, |_, _| {});
        let [c, e] = force(&of(&same));
        let [f, g] = force(&of(&own));
        for m in 0..3 {
            close(a[m], b[m]);
            close(a[m], c[m]);
            close(a[m], e[m]);
            close(f[m], g[m]);
        }
        assert!(a[0] != 0.0 && (a[0] - f[0]).abs() > 1e-3);
        let a = density::<f64, false, true, false, false>(0, q, &of(&[]), 1.2);
        let b = density::<f64, false, true, true, false>(0, q, &of(&[]), 1.2);
        let c = density::<f64, false, true, true, true>(0, q, &of(&same), 1.2);
        for b in [b, c] {
            close(a.rate, b.rate);
            close(a.div_r, b.div_r);
            (0..3).for_each(|m| close(a.drift[m], b.drift[m]));
        }
    }

    /// Two particles of different size push each other with equal and
    /// opposite forces.
    #[test]
    fn a_pair_of_two_sizes_keeps_the_momentum() {
        let p = Params {
            inv_support: 0.5,
            support2: 4.0,
            grad: 0.0,
            rho0: 1.0,
            c0: 10.0,
            shear: 0.4,
            g: [0.0; 3],
            limiter: 3.0,
            delta: 0.1,
            alpha: 0.02,
            half_spacing: 0.1,
            surface: 2.0,
            inv_w_spacing: 1.3,
            no_slip: 0,
            viscosity2: 0.1,
            flat: 0.0,
            grad_unit: 66.8,
        };
        let x = [[0.0, 0.1, 0.0, 3.0], [0.4, -0.2, 0.3, 5.0]];
        let v = [[1.0, 0.0, 0.2, 0.5], [-1.0, 0.3, 0.0, 0.1]];
        let (rho, h) = ([1.1, 0.9], [1.0, 0.5]);
        let view = View {
            x: &x,
            v: &v,
            wx: &[],
            wv: &[],
            wn: &[],
            wa: &[],
            ws: &[],
            strain: &[[0.1, 0.2, 0.3, 0.4]; 4],
            ptr: &[0, 1, 1, 2, 2],
            list: &[pack(1, 13), pack(0, 13)],
            h: &h,
            wh: &[],
            shift: &[[0.0; 4]; 27],
            size: 0.0,
            stride: 0,
        };
        let f = [0, 1].map(|i| {
            momentum::<f64, true, true, true, true>(i, &p, &view, rho[i], true, [0.0; 3], |_, _| {})
                .map(|a| a * rho[i] * v[i][3])
        });
        for m in 0..3 {
            assert!(f[0][m] != 0.0 && (f[0][m] + f[1][m]).abs() < 1e-12, "{f:?}");
        }
    }
}
