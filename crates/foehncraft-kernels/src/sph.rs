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
//! With a wall function (`wall_law`) the wall adds what the law of Werner &
//! Wengle (1991, 8th Symp. Turbulent Shear Flows) gives beyond the linear
//! profile: the shear stress is the same at any distance in the layer next
//! to the wall, so every particle that feels the wall computes it from its
//! own distance and velocity. The eddies smaller than the particles
//! (`eddy`) take the σ model of [`crate::turb::sgs`].
//!
//! On a wall that turns, and under a liquid that turns, the layer does not
//! grow beyond a thickness that the turning sets, about 1 % of the radius on
//! a disc at Re = 10⁶. A particle beyond it would read the stress of a layer
//! as thick as its own distance, which is too little. There the law takes
//! the stress of the turning layer ([`wall_layer`]): laminar from the
//! similarity solutions between von Kármán's disc (1921, Z. Angew. Math.
//! Mech. 1) and Bödewadt's turning liquid (1940, ibid. 20), turbulent from
//! von Kármán's momentum integrals with the 1/7 power profiles, here with a
//! turning core. The turning of the liquid is half the curl of its velocity
//! from the liquid neighbours alone (`spin_of`).
//!
//! # Particles of several sizes
//!
//! With `ADAPT` every particle has a smoothing length of its own and a pair
//! takes the kernel of the mean of its two ([`Reach`]): the kernel is the
//! same from both sides, so the forces of a pair stay equal and opposite,
//! V_i V_j being symmetric too.

use crate::turb::sgs::{SIGMA, eddy_viscosity};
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

/// √x from [`PairReal::rsqrt`], for the law of the wall, which takes roots
/// for every wall particle in reach: to 1e-7 in 32 bits and to 1e-15 in 64,
/// and zero for zero.
#[inline(always)]
fn root<R: PairReal>(x: R) -> R {
    x * x.max_of(R::from_f64(1e-30)).rsqrt()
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
    /// ρ₀/μ for the wall function; 0: without it.
    pub wall_law: R,
    /// C² Δ² ρ₀/μ of the σ model with Δ the particle spacing; 0: no eddy
    /// viscosity.
    pub eddy: R,
}

/// Eddy viscosity over the viscosity beside a wall, κ (y⁺ − 11.81): zero in
/// the viscous sublayer, κ u_τ y in the logarithmic layer.
#[inline(always)]
fn wall_eddy<R: Real>(plus: R) -> R {
    R::from_f64(0.41) * (plus - R::from_f64(11.81)).max_of(R::ZERO)
}

/// How many times the shear stress at a wall is that of the linear profile,
/// for the velocity along the wall at the distance y with Re = u y/ν: the
/// two layers of Werner & Wengle (1991), u⁺ = y⁺ up to 11.81 and
/// u⁺ = 8.3 y⁺^(1/7) above, solved for the stress: Re^(3/4)/8.3^(7/4).
#[inline(always)]
pub fn wall_factor<R: PairReal>(re: R) -> R {
    let q = root(re);
    // 8.3^(−7/4)
    (q * root(q) * R::from_f64(0.024_638_9)).max_of(R::ONE)
}

/// The friction of a wall and its layer at the particle: how many times the
/// shear stress is that of the linear profile, the eddy viscosity over the
/// viscosity, and how many times the slope of the velocity is that of the
/// linear profile. `speed` is the velocity along the wall at the distance
/// `y`, `law` is 1/ν, `wall` and `core` are the angular velocities of the
/// wall and of the liquid about the wall normal.
///
/// Without turning this is the law of [`wall_factor`]. With it the layer
/// ends where the turning lets it, and beyond that the stress no longer
/// depends on the distance:
///
/// - laminar, τ = μ u √(Λ/ν) with Λ² = 0.1439 ω_w² + 0.4993 ω_w ω_c +
///   0.3569 ω_c²: the similarity solutions of a disc under a turning liquid
///   within 0.3 % (0.6159 for von Kármán's disc, 0.7729 for Bödewadt's
///   liquid, 1 for the Ekman layer); towards the wall it goes over into the
///   linear profile like (1 + zᵖ)^(1/p) with z = y √(Λ/ν), p = 2 where the
///   wall turns and 4 where the liquid does;
/// - turbulent, a layer of the thickness δ = Γ u^(3/5) ν^(1/5) Ω^(−4/5) with
///   the 1/7 power profiles of von Kármán's momentum integrals, the stress
///   0.0225 ρ U^(7/4) (ν/δ)^(1/4) along the velocity at the wall, and a core
///   that turns K times as fast as the wall: Γ = 0.526 for K = 0, which is
///   von Kármán's disc, and 0.098 for K → 1, which also serves where the
///   liquid turns faster than the wall (Ω is the faster of the two). In the
///   power law of Werner & Wengle the factor is
///   8.3^(−7/4) G (Re³ y² Ω/ν)^(1/5), G(K) a cubic within 0.8 % of the
///   closed form.
///
/// The larger of the two counts, as with the two layers of the law without
/// turning. Whether the layer has become turbulent is not modelled: a disc
/// in a liquid at rest stays laminar up to Re_r = 2.6 · 10⁵ (Lingwood 1995,
/// J. Fluid Mech. 299), where this law is turbulent from 3.5 · 10⁴ on.
///
/// A particle carries the mean velocity of its slice of the liquid, `size`
/// thick. Where the layer is thinner than the slice, the speed at the edge
/// of the layer is larger than the particle's: by δ₁/`size` of it for the
/// particle on the wall, δ₁ the displacement thickness of the layer
/// (0.783, 0.5 and 0.146 times μ u/τ for the disc, the Ekman layer and the
/// turning liquid; an eighth of the turbulent layer). The stress goes with
/// the speed at the edge.
///
/// Inside the layer the stress is the same at any distance, so the slope is
/// the stress over the viscosity with its eddies. Beyond the layer the
/// liquid turns as a whole: slope and eddies fade with the square of the
/// distance, (δ/y)². A slope as steep as the stress would there tear the
/// particle next to the wall from its neighbours.
#[inline(always)]
pub fn wall_layer<R: PairReal>(speed: R, y: R, size: R, law: R, wall: R, core: R) -> (R, R, R) {
    let re = speed * y * law;
    let q = root(re);
    // 8.3^(−7/4)
    let c = R::from_f64(0.024_638_9);
    let flat = q * root(q) * c;
    let (ww, cc) = (wall * wall, core * core);
    if ww + cc == R::ZERO {
        let more = flat.max_of(R::ONE);
        let eddy = wall_eddy(root(more * re));
        return (more, eddy, more / (R::ONE + eddy));
    }
    // (a core that turns against the wall counts as one at rest)
    let both = (wall * core).max_of(R::ZERO);
    let lambda =
        root(R::from_f64(0.1439) * ww + R::from_f64(0.4993) * both + R::from_f64(0.3569) * cc);
    let z2 = y * y * law * lambda;
    let share = ww / (ww + cc);
    let laminar = share * root(R::ONE + z2) + (R::ONE - share) * root(root(R::ONE + z2 * z2));
    let (k, rate) = if ww > cc {
        (both / ww, root(ww))
    } else {
        (R::ONE, root(cc))
    };
    let g = R::from_f64(1.091_09)
        + k * (R::from_f64(1.056_59) + k * (R::from_f64(-0.614_61) + k * R::from_f64(0.273_03)));
    // thin > flat is g⁵ y² Ω/ν > Re^(3/4): the fifth root is taken only
    // where the layer of the turning can be the thinner one
    let g5 = g * g * g * g * g * R::from_f64(1.000_001);
    let turbulent = if c * g5 * (y * y * law * rate) > flat {
        let x = (re * re * re * y * y * law * rate).max_of(R::from_f64(1e-30));
        flat.max_of(c * g * (R::from_f64(0.2) * x.ln_of()).exp_of())
    } else {
        flat
    };
    if turbulent > laminar {
        // (δ/y)^(1/4), and y⁺ of the edge of the layer
        let edge = flat / turbulent;
        let e4 = edge * edge * edge * edge;
        let eddy = wall_eddy(root(turbulent * re) * e4);
        let fade = e4 * e4;
        // the stress goes with the 8/5th power of the speed at the edge
        // (nothing where the layer reaches the particle: the law as it is)
        // δ₁ = δ/8; δ is 0.72 (K = 0) to 1.04 (K → 1) of the thickness that
        // the power law of Werner & Wengle gives the same stress with
        let eighth = R::from_f64(0.0904) + R::from_f64(0.0394) * k;
        let more = if e4 < R::ONE {
            (R::ONE - e4) * (edge_speed(y, size, eighth * e4 * y) - R::ONE)
        } else {
            R::ZERO
        };
        let up = R::ONE + more * (R::from_f64(1.6) + R::from_f64(0.48) * more);
        (
            up * turbulent,
            fade * eddy,
            fade * turbulent / (R::ONE + eddy),
        )
    } else {
        // δ₁ τ/(μ u) of the similarity solutions within 0.01, from the disc
        // (+1) over the Ekman layer (0) to the turning liquid (−1)
        let x = (ww - cc) / (ww + cc + both + both);
        let thick = R::from_f64(0.5)
            + x * (R::from_f64(0.31) + x * (R::from_f64(-0.0355) + R::from_f64(0.0085) * x));
        let up = edge_speed(y, size, thick * y / root(z2).max_of(R::from_f64(1e-12)));
        // 1/(1 + z²)
        (up * laminar, R::ZERO, R::ONE / (laminar * laminar))
    }
}

/// [`wall_layer`] for the wall particles in the reach of one liquid
/// particle. All the particles of a flat wall give the same layer, so it is
/// worked out anew only where the speed, the distance or the turning differ
/// from the last ones by more than one part in 10⁹: once per wall and not
/// once per wall particle, of which there are some eighty. Without turning
/// the law is cheap and is taken as it is, to the bit.
#[derive(Clone, Copy)]
struct Layer<R> {
    seen: [R; 4],
    kept: (R, R, R),
}

impl<R: PairReal> Layer<R> {
    #[inline(always)]
    fn new() -> Self {
        Self {
            // (a speed is never negative)
            seen: [R::from_f64(-1.0); 4],
            kept: (R::ONE, R::ZERO, R::ONE),
        }
    }

    #[inline(always)]
    fn at(&mut self, speed: R, y: R, size: R, law: R, wall: R, core: R) -> (R, R, R) {
        if wall == R::ZERO && core == R::ZERO {
            return wall_layer(speed, y, size, law, wall, core);
        }
        let now = [speed, y, wall, core];
        let mut same = true;
        for m in 0..4 {
            let far = (now[m] - self.seen[m]).abs();
            same &= far <= R::from_f64(1e-9) * (now[m].abs() + self.seen[m].abs());
        }
        if !same {
            self.kept = wall_layer(speed, y, size, law, wall, core);
            self.seen = now;
        }
        self.kept
    }
}

/// How many times the velocity at the distance `y` from a wall is the mean
/// velocity of the slice of the liquid around it, `size` thick and cut off
/// at the wall, in a layer of the displacement thickness `d` whose missing
/// velocity falls off like e^(−y/d). 1 where the slice is thin against the
/// layer, 1/(1 − d/size) for the particle on the wall of a thin layer, 1
/// again for the particles beyond it.
#[inline(always)]
fn edge_speed<R: Real>(y: R, size: R, d: R) -> R {
    let half = R::from_f64(0.5) * size;
    let (a, b) = ((y - half).max_of(R::ZERO), y + half);
    let d = d.max_of(R::from_f64(1e-6) * size);
    let missing = |at: R| (-(at / d).min_of(R::from_f64(60.0))).exp_of();
    let first = if a > R::ZERO { missing(a) } else { R::ONE };
    let mean = d * (first - missing(b)) / (b - a);
    (R::ONE - missing(y)) / (R::ONE - mean).max_of(R::from_f64(1e-3))
}

/// Half the curl of the velocity of the liquid, from the sums of
/// [`moments`] over the liquid neighbours alone: the angular velocity with
/// which the liquid turns beside a wall, without the wall. Zero where the
/// neighbours do not span the space: beside a wall the determinant of their
/// sums is about 0.2, in a corner 0.1, in a film two particles thick less.
#[inline(always)]
fn spin_of<R: Real>(a: &[R; 15], flat: R) -> [R; 3] {
    let [xx, yy, mut zz, xy, yz, zx, ..] = *a;
    zz += flat;
    let (cx, cy, cz) = (yy * zz - yz * yz, yz * zx - xy * zz, xy * yz - yy * zx);
    let det = xx * cx + xy * cy + zx * cz;
    let share = ((det - R::from_f64(0.02)) * R::from_f64(25.0))
        .max_of(R::ZERO)
        .min_of(R::ONE);
    if share == R::ZERO {
        return [R::ZERO; 3];
    }
    let f = R::from_f64(0.5) * share / det;
    let b = [
        [cx, cy, cz],
        [cy, xx * zz - zx * zx, xy * zx - xx * yz],
        [cz, xy * zx - xx * yz, xx * yy - xy * xy],
    ];
    // ∂v_n/∂x_m
    let g = |m: usize, n: usize| b[m][0] * a[6 + n] + b[m][1] * a[9 + n] + b[m][2] * a[12 + n];
    [
        f * (g(1, 2) - g(2, 1)),
        f * (g(2, 0) - g(0, 2)),
        f * (g(0, 1) - g(1, 0)),
    ]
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
    /// Wall: angular velocity (read by [`strain`] and the wall function only).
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

/// a × b.
#[inline(always)]
fn cross<R: Real>(a: [R; 3], b: [R; 3]) -> [R; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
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

/// A symmetric tensor: xx, yy, zz, xy, yz, zx, and the eddy viscosity over
/// the viscosity.
type Sym<R> = [R; 7];

/// Reads the rate of strain of a particle.
#[inline(always)]
fn strain_of<R: Real>(s: &[[R; 4]], i: usize) -> Sym<R> {
    let (a, b) = (s[2 * i], s[2 * i + 1]);
    [a[0], a[1], a[2], a[3], b[0], b[1], b[2]]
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

/// The normal with which a wall particle acts on a liquid particle at the
/// distance `d`. On the far side of a thin wall and behind an edge lie
/// particles whose surface looks away. With their own normal, what brakes
/// the liquid would drive it, and what slides past an edge would be
/// compressed by it: they act along the normal `to` of the nearest surface.
#[inline(always)]
fn facing<R: Real>(d: [R; 3], n: [R; 4], to: [R; 3]) -> [R; 3] {
    let n = [n[0], n[1], n[2]];
    if dot(d, n) >= R::ZERO {
        n
    } else if dot(d, to) > R::ZERO {
        to
    } else {
        n.map(|v| -v)
    }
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
    // the mean eddy viscosity of both
    let more = if STRESS {
        R::ONE + half * strain[6]
    } else {
        R::ONE
    };
    let sum = press + o.visc * more * gw * u * ir;
    let carry = gw * dot(o.drift, d);
    let mut out = [carry * dv[0], carry * dv[1], carry * dv[2]];
    if STRESS {
        for m in 0..3 {
            out[m] -= o.stress * more * gw * t[m];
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
        [R::ZERO; 7]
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
    let mut lanes = [[R::ZERO; LANES]; 16];
    let mut l = 0;
    let flush = |lanes: &[[R; LANES]; 16]| -> [[R; LANES]; N] {
        let mut part = [[R::ZERO; LANES]; N];
        for l in 0..LANES {
            let a = share(
                &reach::<R, ADAPT>(p, hi, lanes[15][l]),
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
            for m in 0..7 {
                lanes[8 + m][at] = t[m];
            }
        }
        let support2 = if ADAPT {
            let hj = s.h[j];
            lanes[15][at] = hj;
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

/// The walls beside a liquid particle.
struct Beside<R> {
    /// Takes the directions out of a vector in which the walls go on.
    across: [[R; 3]; 3],
    /// How flat they are, 1 to 0 (near edges and corners).
    flat: R,
    /// Their mean normal.
    normal: [R; 3],
    /// The smallest distance to a wall particle's surface within the
    /// smoothing length, and its normal.
    gap: R,
    to: [R; 3],
}

/// The walls beside liquid particle `i`, from T = Σ w n nᵀ/Σ w over the
/// normals of the wall particles. T is zero along a direction in which the
/// walls go on: both tangents of a flat wall, the edge between two. There
/// (1 + e²) T² (T² + e² I)⁻¹ is zero and across it one, but for the little
/// that a round wall turns within the kernel. Where the size of the wall
/// particles is another one, they balance the uneven sums of the liquid, and
/// nothing is taken out.
#[inline(always)]
fn walls_beside<R: PairReal, const LANED: bool, const ADAPT: bool>(
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
    row: &Row,
) -> Beside<R> {
    let (zero, one, four) = (R::ZERO, R::ONE, R::from_f64(4.0));
    let unit = |m: usize, n: usize| if m == n { one } else { zero };
    let hi = s.h::<ADAPT>(i);
    let mut out = Beside {
        across: core::array::from_fn(|m| core::array::from_fn(|n| unit(m, n))),
        flat: zero,
        normal: [zero; 3],
        gap: R::from_f64(1e30),
        to: [zero; 3],
    };
    let mut mean = [zero; 3];
    let mut t = [zero; 6];
    let mut all = zero;
    let mut uneven = zero;
    for k in row.liquid..row.all {
        let (j, c) = unpack(s.list[row.first + k * row.step]);
        let xj = s.wx[j];
        let (d, r2) = pair(s.x[i], xj, s.shift::<LANED>(c));
        let q = reach::<R, ADAPT>(p, hi, s.wh::<ADAPT>(j));
        if r2 < q.support2 {
            let gw = factors(&q, d, xj[3]).3;
            let n = s.wn[j];
            for m in 0..3 {
                mean[m] += gw * n[m];
                t[m] += gw * n[m] * n[m];
            }
            t[3] += gw * n[0] * n[1];
            t[4] += gw * n[1] * n[2];
            t[5] += gw * n[2] * n[0];
            all += gw;
            let off = dot(d, [n[0], n[1], n[2]]);
            let gap = off - n[3];
            // (not the far side of a thin wall)
            if off > zero && gap < out.gap && r2 * four < q.support2 {
                out.gap = gap;
                out.to = [n[0], n[1], n[2]];
            }
            if ADAPT {
                uneven += gw * Real::abs(s.wh::<ADAPT>(j) - hi);
            }
        }
    }
    if all <= zero {
        return out;
    }
    let part = if ADAPT {
        (one - R::from_f64(50.0) * uneven / (all * hi)).max_of(zero)
    } else {
        one
    };
    let l = dot(mean, mean).sqrt_of();
    if l > zero {
        // cos 13 degrees and cos 26 degrees
        let f = (l / all - R::from_f64(0.9)) * R::from_f64(1.0 / 0.075);
        out.flat = f.max_of(zero).min_of(part);
        out.normal = mean.map(|v| v / l);
    }
    let t = t.map(|v| v / all);
    let t = [[t[0], t[3], t[5]], [t[3], t[1], t[4]], [t[5], t[4], t[2]]];
    let square: [[R; 3]; 3] = core::array::from_fn(|m| core::array::from_fn(|n| dot(t[m], t[n])));
    let e = R::from_f64(0.0001);
    // T² (T² + e² I)⁻¹ = I − e² (T² + e² I)⁻¹
    let a: [[R; 3]; 3] =
        core::array::from_fn(|m| core::array::from_fn(|n| square[m][n] + e * unit(m, n)));
    let minor = |m: usize, n: usize| {
        let (a1, a2, b1, b2) = ((m + 1) % 3, (m + 2) % 3, (n + 1) % 3, (n + 2) % 3);
        a[a1][b1] * a[a2][b2] - a[a1][b2] * a[a2][b1]
    };
    let whole = a[0][0] * minor(0, 0) + a[0][1] * minor(0, 1) + a[0][2] * minor(0, 2);
    for (m, row) in out.across.iter_mut().enumerate() {
        for (n, v) in row.iter_mut().enumerate() {
            let of = (unit(m, n) - e * minor(m, n) / whole) * (one + e);
            *v += part * (of - unit(m, n));
        }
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
    // beside a wall with its law the same pass over the liquid also gathers
    // how the liquid turns there, for the law of the wall
    let (mut a, spin) = if p.wall_law > R::ZERO && row.all > row.liquid {
        let all =
            over_liquid::<R, 18, LANED, STRESS, ADAPT>(i, p, s, row, |k, d, dv, pj, volume, t| {
                let f = liquid_force::<R, RIEMANN, STRESS>(p, k, &own, d, dv, pj, volume, t);
                let (_, _, _, gw) = factors(k, d, volume);
                let m = moments(d, dv, gw);
                core::array::from_fn(|n| if n < 3 { f[n] } else { m[n - 3] })
            });
        (
            [all[0], all[1], all[2]],
            spin_of(&core::array::from_fn(|n| all[n + 3]), p.flat),
        )
    } else {
        (
            over_liquid::<R, 3, LANED, STRESS, ADAPT>(i, p, s, row, |k, d, dv, pj, volume, t| {
                liquid_force::<R, RIEMANN, STRESS>(p, k, &own, d, dv, pj, volume, t)
            }),
            [R::ZERO; 3],
        )
    };
    let hi = s.h::<ADAPT>(i);
    let nearest = half_spacing::<R, ADAPT>(p, hi);
    // a wall particle takes the stress of the particle
    let twice = if STRESS {
        strain_of(s.strain, i).map(|v| two * v)
    } else {
        [R::ZERO; 7]
    };
    // a wall does not push along the directions in which it goes on: the pull
    // of single wall particles there is the roughness of their lattice
    let beside = walls_beside::<R, LANED, ADAPT>(i, p, s, &row);
    let mut layer = Layer::new();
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
        let nn = facing(d, n, beside.to);
        let dv = [vi[0] - vj[0], vi[1] - vj[1], vi[2] - vj[2]];
        let mut rel = [p.g[0] - aw[0], p.g[1] - aw[1], p.g[2] - aw[2]];
        // with the law of the wall: the wall goes on as a solid body up to
        // the particle, and the liquid slips along it
        let (w, slip) = if p.wall_law > R::ZERO {
            let w = s.ws[j];
            let w = [w[0], w[1], w[2]];
            let turn = cross(w, d);
            (w, [dv[0] - turn[0], dv[1] - turn[1], dv[2] - turn[2]])
        } else {
            ([R::ZERO; 3], dv)
        };
        if p.wall_law > R::ZERO {
            // a liquid that slips does not follow the wall along it: beside a
            // turning disc it would be pulled to the axis as if it turned
            // with the disc. Along the wall the pressure goes on with the
            // acceleration of the liquid itself, steady as the wall sees it,
            // ω_liquid × slip + ω_wall × v; through the wall with the wall's
            let (a, b) = (cross(spin, slip), cross(w, [vi[0], vi[1], vi[2]]));
            let free = [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
            let off = dot([free[0] - aw[0], free[1] - aw[1], free[2] - aw[2]], nn);
            for m in 0..3 {
                rel[m] = p.g[m] - (free[m] - off * nn[m]);
            }
        }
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
        let mut even = own.pair_p + q;
        if surface {
            ps = ps.max_of(R::ZERO);
            even = even.max_of(R::ZERO);
        }
        let press = own.k * gw;
        // (but the change of the pressure along it does push)
        let push: [R; 3] = core::array::from_fn(|m| press * even * dot(beside.across[m], d));
        let mut sum = press * (ps - even);
        let mut shear = [R::ZERO; 3];
        if p.no_slip != 0 {
            sum += -own.visc * gw * stretch(nearest, d, n) * dot(dv, d) * ir * ir;
            if STRESS {
                shear = times(&twice, d);
                sum += half * own.visc * gw * dot(shear, d) * ir * ir;
            }
        }
        let mut share: [R; 3] =
            core::array::from_fn(|m| push[m] + sum * d[m] - own.stress * gw * shear[m]);
        if p.wall_law > R::ZERO {
            // what the law of the wall adds to the stress of the linear
            // profile: τ (t n + n t), the same at any distance in the layer
            let off = dot(d, nn);
            let y = (off - n[3]).max_of(nearest);
            let through = dot(slip, nn);
            let t: [R; 3] = core::array::from_fn(|m| slip[m] - through * nn[m]);
            let turns = dot(w, nn);
            let size = nearest + nearest;
            let (factor, ..) = layer.at(root(dot(t, t)), y, size, p.wall_law, turns, dot(spin, nn));
            let more = factor - R::ONE;
            let tau = half * own.stress * more / y * gw;
            let along = dot(t, d);
            for m in 0..3 {
                share[m] -= two * tau * (t[m] * off + nn[m] * along);
            }
        }
        // a slip wall mirrors the tangential velocity. With the law of the
        // wall the jump to the wall is no gradient of the field that the
        // particle samples: carried against the shift it would brake a
        // liquid that turns with its walls
        let carry = if p.wall_law > R::ZERO {
            R::ZERO
        } else {
            gw * dot(own.drift, d)
        };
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
    // how the liquid turns beside the walls, as in [`momentum`] (in two
    // dimensions it turns about no wall normal)
    let spin = if p.wall_law > R::ZERO && p.flat == R::ZERO && row.all > row.liquid {
        spin_of(&a, p.flat)
    } else {
        [R::ZERO; 3]
    };
    // the nearest wall: its distance and the eddy viscosity of its layer
    let mut beside = (R::from_f64(1e30), R::ZERO);
    let mut layer = Layer::new();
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
        let dv = if p.wall_law > R::ZERO {
            // the profile goes on into the wall with the slope that the law
            // of the wall has at the particle
            let y = (dot(d, [n[0], n[1], n[2]]) - n[3]).max_of(nearest);
            let t: [R; 3] = core::array::from_fn(|m| rel[m] - through * n[m]);
            let normal = [n[0], n[1], n[2]];
            let turns = dot([w[0], w[1], w[2]], normal);
            let (_, eddy, slope) = layer.at(
                root(dot(t, t)),
                y,
                nearest + nearest,
                p.wall_law,
                turns,
                dot(spin, normal),
            );
            if y < beside.0 {
                beside = (y, eddy);
            }
            core::array::from_fn(|m| u[m] + f * (slope * t[m] + through * n[m]))
        } else {
            core::array::from_fn(|m| {
                u[m] + f * if p.no_slip != 0 {
                    rel[m]
                } else {
                    through * n[m]
                }
            })
        };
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
    let excess = if p.eddy > R::ZERO {
        // (the order of the two indices changes nothing in the model; in
        // 64 bits, because it takes differences of singular values)
        let t = core::array::from_fn(|m| core::array::from_fn(|n| (f * g(m, n)).to_f64()));
        let scale = if ADAPT {
            (hi + hi) * p.inv_support
        } else {
            R::ONE
        };
        p.eddy * scale * scale * R::from_f64(eddy_viscosity(SIGMA, 1.0, 1.0, &t))
    } else {
        R::ZERO
    };
    let excess = excess.max_of(beside.1);
    [
        [f * g(0, 0), f * g(1, 1), f * g(2, 2), mean(0, 1)],
        [mean(1, 2), mean(2, 0), excess, R::ZERO],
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
    /// The shortest way out of a wall that the particle got into, a unit
    /// vector; zero outside of every wall. Inside, every motion comes nearer
    /// to some wall particle, so that the density can only rise, and the
    /// particle would leave at more than the speed of sound. At
    /// [`INSIDE_MOST`] it stops rising and the particle goes out this way.
    pub escape: [R; 3],
}

/// Largest density of a particle inside a wall, over that of rest: the
/// pressure rho0 c0 v of an impact at the largest speed of the case (the
/// speed of sound is ten times that), more than any wall needs to stop a
/// particle.
pub const INSIDE_MOST: f64 = 1.1;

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
    let half = R::from_f64(0.5);
    let (xi, vi) = (s.x[i], s.v[i]);
    let row = s.row(i);
    let [mut div, diff, mut div_r, d0, d1, d2] =
        over_liquid::<R, 6, LANED, false, ADAPT>(i, p, s, row, |k, d, dv, pj, volume, _| {
            liquid_density::<R, RIEMANN, SHIFT>(p, k, xi[3], d, dv, pj, volume)
        });
    let hi = s.h::<ADAPT>(i);
    let mut drift = [d0, d1, d2];
    let beside = walls_beside::<R, LANED, ADAPT>(i, p, s, &row);
    // the share of walls that the liquid leaves
    let mut open = R::ZERO;
    // how high the particle stands over the surface at the wall particles
    // (the highest of them) and the normal there; whether walls go on past
    // it; the sum of the normals and their number
    let (mut over, mut out) = (R::from_f64(-1e30), [R::ZERO; 3]);
    let (mut past, mut sum, mut walls) = (false, [R::ZERO; 3], R::ZERO);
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
        let nn = facing(d, n, beside.to);
        let off = dot(d, [n[0], n[1], n[2]]);
        if off - n[3] > over {
            (over, out) = (off - n[3], [n[0], n[1], n[2]]);
        }
        past |= off > R::ZERO;
        for m in 0..3 {
            sum[m] += n[m];
        }
        walls += R::ONE;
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
    let inv = if ADAPT {
        R::ONE / (hi + hi)
    } else {
        p.inv_support
    };
    if SHIFT && row.all > row.liquid {
        // (the shifting goes against this gradient.) Not away from a smooth
        // wall: the pressure would push the particle back, and in a turning
        // liquid this circle takes spin away
        // but out of the first quarter of a spacing beside it
        let near = half * half_spacing::<R, ADAPT>(p, hi);
        let out = (R::ONE - beside.gap / near).max_of(R::ZERO) * inv;
        let through = beside.flat * dot(drift, beside.normal).min_of(R::ZERO);
        for m in 0..3 {
            drift[m] -= through * beside.normal[m] + out * beside.to[m];
        }
    }
    // the pressure jump over ρ₀ c₀ (Riemann), over c₀² times c₀ (delta):
    // the same factor for ρ_i ≈ ρ₀
    let rest = div + diff / (p.rho0 * p.c0);
    // a wall does not hold liquid under tension that leaves it, a gap opens:
    // its share takes away the pressure within the time h/c₀, but does not
    // pull below zero
    let above = xi[3].max_of(R::ZERO) / (p.rho0 * p.c0) * two * inv;
    let open = open.max_of(-above - rest.max_of(R::ZERO));
    // inside a wall: a quarter of a spacing and more under every surface
    // around it. Behind a thin wall all normals agree and no wall goes on
    // past the particle
    let under = half * half_spacing::<R, ADAPT>(p, hi);
    let inside =
        walls > R::ZERO && over < -under && (past || dot(sum, sum) < half * half * walls * walls);
    DensitySums {
        rate: rho * (rest + open),
        div_r,
        drift,
        escape: if inside { out } else { [R::ZERO; 3] },
    }
}

/// Σ V ∇W over the liquid and the walls: zero inside the liquid, along the
/// inner normal of a free surface next to it. Times 2 p/ρ it is the
/// acceleration by a pressure p that acts on the surface from outside.
#[inline(always)]
pub fn open_side<R: PairReal>(i: usize, p: &Params<R>, s: &View<'_, R>) -> [R; 3] {
    let row = s.row(i);
    let part = |from: usize, to: usize| {
        let mut sum = [R::ZERO; 3];
        for k in from..to {
            let (j, c) = unpack(s.list[row.first + k * row.step]);
            let (xj, volume) = if k < row.liquid {
                (s.x[j], s.v[j][3])
            } else {
                (s.wx[j], s.wx[j][3])
            };
            let (d, r2) = pair(s.x[i], xj, s.shift::<false>(c));
            let q = reach::<R, false>(p, R::ZERO, R::ZERO);
            if r2 < q.support2 {
                let gw = factors(&q, d, volume).3;
                for m in 0..3 {
                    sum[m] -= gw * d[m];
                }
            }
        }
        sum
    };
    let liquid = part(0, row.liquid);
    if row.all == row.liquid {
        return liquid;
    }
    // (as in the pair forces, a wall does not push where it goes on)
    let wall = part(row.liquid, row.all);
    let beside = walls_beside::<R, false, false>(i, p, s, &row);
    core::array::from_fn(|m| liquid[m] + dot(beside.across[m], wall))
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
            wall_law: 0.0,
            eddy: 0.0,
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
            wall_law: 0.0,
            eddy: 0.0,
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

    /// The law of the wall: u⁺(y⁺) back from the stress, and no step where
    /// its two layers meet.
    #[test]
    fn the_wall_law_gives_back_its_stress() {
        for plus in [15.0_f64, 60.0, 300.0, 1000.0] {
            // u⁺ y⁺ = u y/ν and τ y/(μ u) = y⁺/u⁺
            let u = 8.3 * plus.powf(1.0 / 7.0);
            let f = wall_factor(u * plus);
            assert!((f * u / plus - 1.0).abs() < 1e-4, "{plus}: {f}");
        }
        assert_eq!(wall_factor(100.0_f64), 1.0);
        assert!((wall_factor(139.6) - 1.0) < 1e-2);
    }

    /// Without turning the layer of a wall is the law of the wall, to the
    /// bit; with it the stress far from the wall is that of the turning
    /// layers: von Kármán's disc and Bödewadt's liquid when laminar, von
    /// Kármán's turbulent disc, and the same stress at any distance.
    #[test]
    fn the_layer_of_a_turning_wall() {
        for re in [10.0_f64, 139.0, 150.0, 5e3, 1e6] {
            let (y, law) = (0.01, 1e5);
            let speed = re / (y * law);
            let re = speed * y * law;
            let (more, eddy, slope) = wall_layer(speed, y, 2.0 * y, law, 0.0, 0.0);
            assert_eq!(more, wall_factor(re));
            assert_eq!(eddy, wall_eddy(root(more * re)));
            assert_eq!(slope, more / (1.0 + eddy));
        }
        // laminar: τ y/(μ u) → y √(Λ/ν), here with ν = 0.01 and y √(ω/ν) = 20
        let (y, law, omega) = (0.2_f64, 100.0_f64, 100.0_f64);
        let far = y * (omega * law).sqrt();
        let (disc, eddy, slope) = wall_layer(1e-3, y, 0.1 * y, law, omega, 0.0);
        assert!((disc / (0.6159 * far) - 1.0).abs() < 5e-3, "{disc}");
        assert_eq!(eddy, 0.0);
        // beyond the layer the velocity has no slope left
        assert!(slope < 0.01, "{slope}");
        let (liquid, ..) = wall_layer(1e-3, y, 0.1 * y, law, 0.0, omega);
        assert!((liquid / (0.7729 * far) - 1.0).abs() < 5e-3, "{liquid}");
        let (ekman, ..) = wall_layer(1e-3, y, 0.1 * y, law, omega, omega);
        assert!((ekman / far - 1.0).abs() < 5e-3, "{ekman}");
        // and the linear profile next to the wall
        let (near, _, slope) = wall_layer(1e-3, 1e-4 * y, 2e-4 * y, law, omega, 0.0);
        assert!(
            (near - 1.0).abs() < 1e-3 && (slope - 1.0).abs() < 1e-5,
            "{near} {slope}"
        );
        // turbulent: the free disc, τ = 0.0267 ρ (ω r)^1.8 (ν/r)^0.2 along
        // the rim (von Kármán 1921: C_m = 0.146 Re^(−1/5) for both sides)
        let (omega, r, nu) = (10.0_f64, 0.1, 1e-7);
        let u = omega * r;
        let karman = 0.02668 * u.powf(1.8) * (nu / r).powf(0.2);
        let mut stress = [0.0; 2];
        // (the layer is 4.6 mm thick there)
        for (m, y) in [6e-3, 2e-2].into_iter().enumerate() {
            let (more, eddy, slope) = wall_layer(u, y, 0.1 * y, 1.0 / nu, omega, 0.0);
            stress[m] = more * nu * u / y;
            assert!(
                (stress[m] / karman - 1.0).abs() < 0.01,
                "{y}: {}",
                stress[m] / karman
            );
            // eddies and slope fade beyond the layer
            assert!(eddy > 0.0 && slope < [1.0, 0.01][m] * more / (1.0 + eddy));
        }
        assert!((stress[0] / stress[1] - 1.0).abs() < 1e-5);
        // inside the layer the law of the wall stays as it is
        let (speed, law) = (0.9 * u, 1.0 / nu);
        assert_eq!(
            wall_layer(speed, 2e-3, 4e-3, law, omega, 0.0).0,
            wall_factor(speed * 2e-3 * law)
        );
        // a core that turns with the wall thins the layer: more stress for
        // the same slip, and the same law from both sides where they meet
        let (alone, ..) = wall_layer(0.6 * u, 1e-2, 1e-3, 1.0 / nu, omega, 0.0);
        let (core, ..) = wall_layer(0.6 * u, 1e-2, 1e-3, 1.0 / nu, omega, 0.4 * omega);
        assert!(
            (core / alone - 1.4312 / 1.0827).abs() < 0.02,
            "{}",
            core / alone
        );
        // the particle on the wall carries the mean of its slice: the edge of
        // the layer is faster by the displacement thickness over the slice,
        // 1.2714 √(ν/ω) on the disc, 0.5 in the Ekman layer; an eighth of
        // the turbulent layer, with the 8/5th power of the speed
        let (y, law, omega) = (0.2_f64, 100.0_f64, 100.0_f64);
        let root = (1.0 / (law * omega)).sqrt();
        for (wall, core, thick) in [(omega, 0.0, 1.2714), (omega, omega, 0.5)] {
            let (alone, ..) = wall_layer(1e-3, y, 0.1 * y, law, wall, core);
            let (on, ..) = wall_layer(1e-3, y, 2.0 * y, law, wall, core);
            let exact = 1.0 / (1.0 - thick * root / (2.0 * y));
            assert!((on / alone / exact - 1.0).abs() < 2e-3, "{}", on / alone);
            // and nothing in a layer that the particles resolve
            let (fine, ..) = wall_layer(1e-3, 0.01 * root, 0.02 * root, law, wall, core);
            assert!((fine - 1.0).abs() < 4e-3, "{fine}");
        }
        let (omega, y) = (10.0_f64, 2e-2);
        let (alone, ..) = wall_layer(u, y, 0.1 * y, 1.0 / nu, omega, 0.0);
        let (on, ..) = wall_layer(u, y, 2.0 * y, 1.0 / nu, omega, 0.0);
        let layer = 0.526 * u.powf(0.6) * nu.powf(0.2) / omega.powf(0.8);
        let same = layer * 0.7276 / 0.526;
        let exact = (1.0 - same / y) * (1.0 / (1.0 - layer / (16.0 * y)) - 1.0);
        assert!(
            (on / alone - (1.0 + exact).powf(1.6)).abs() < 2e-3,
            "{}",
            on / alone
        );
        let (below, ..) = wall_layer(0.01 * u, 1e-2, 1e-3, 1.0 / nu, omega, 0.999 * omega);
        let (above, ..) = wall_layer(0.01 * u, 1e-2, 1e-3, 1.0 / nu, 0.999 * omega, omega);
        assert!((below / above - 1.0).abs() < 2e-3, "{below} {above}");
    }

    /// The turning of the liquid from its neighbours on one side: a solid
    /// rotation gives its angular velocity, a shear flow half its curl.
    #[test]
    fn spin_of_a_turning_liquid() {
        let omega = [0.3, -1.1, 2.0];
        let mut sums = [0.0_f64; 15];
        let mut seed = 7_u64;
        let mut random = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5
        };
        let mut n = 0;
        while n < 400 {
            let d = [random(), random(), random().abs()];
            let r2 = dot(d, d);
            if r2 > 0.25 {
                continue;
            }
            n += 1;
            // ω × d, and a shear u_x = 0.8 z on top
            let dv = [
                omega[1] * d[2] - omega[2] * d[1] + 0.8 * d[2],
                omega[2] * d[0] - omega[0] * d[2],
                omega[0] * d[1] - omega[1] * d[0],
            ];
            let b = moments(d, dv, 0.1);
            (0..15).for_each(|m| sums[m] += b[m]);
        }
        let spin = spin_of(&sums, 0.0);
        let exact = [omega[0], omega[1] + 0.4, omega[2]];
        for m in 0..3 {
            assert!((spin[m] - exact[m]).abs() < 1e-12, "{spin:?}");
        }
        // too few neighbours: none
        assert_eq!(spin_of(&sums.map(|v| 0.1 * v), 0.0), [0.0; 3]);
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
            wall_law: 0.0,
            eddy: 0.0,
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
