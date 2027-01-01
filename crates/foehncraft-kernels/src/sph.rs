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
//! # Surface tension
//!
//! The surface tension γ acts as the pressure γ κ on the free surface, with
//! the curvature κ of the surface (continuum surface force: Brackbill, Kothe
//! & Zemach 1992, J. Comput. Phys. 100; with particles Morris 2000, Int. J.
//! Numer. Methods Fluids 33), in three gathers: [`film`] gives every
//! particle near the surface a vector c out of the liquid, 2 γ times what
//! its kernel lacks, which adds up to γ across the surface; [`film_curve`]
//! gives the particles of the first row the curvature, from a least-squares
//! fit of the directions of the films around them; [`film_force`] is the
//! acceleration −κ c/ρ with the mean curvature of the first row around the
//! particle. Beside a wall the film of the first row on the wall takes the
//! direction of the contact angle of the wall (Brackbill et al. 1992;
//! Breinlinger et al. 2013, J. Comput. Phys. 243), which is the advancing
//! or the receding one by the motion of the edge, and the surface pulls at
//! the wall with γ along itself (the surface stress of Lafaurie et al.
//! 1994, J. Comput. Phys. 113).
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

/// Rule: a wall that passes fast does not damp ([`Params::rules`], D606).
pub const PASSING: u32 = 1;
/// Rule: a flat wall that slides fast holds the liquid (D607).
pub const HOLDS: u32 = 2;
/// Rule: air gets in where a held layer is thin (D611).
pub const THIN: u32 = 4;
/// Rule: foam closes (D608).
pub const FOAM: u32 = 8;
/// All rules.
pub const RULES: u32 = PASSING | HOLDS | THIN | FOAM;

/// The face of a wall particle by its own motion ([`Share::face`]): at rest.
pub const STILL: u32 = 0;
/// Its normal lies within 60 degrees of its velocity: it leads.
pub const LEADS: u32 = 1;
/// Its normal lies within 60 degrees of the opposite direction: it trails.
pub const TRAILS: u32 = 2;
/// It moves along itself.
pub const SLIDES: u32 = 3;

/// What a wall particle takes of the force on a liquid particle, as an
/// acceleration of that particle, with its parts for the shares of the loads.
#[derive(Clone, Copy, Debug)]
pub struct Share<R> {
    /// The whole share.
    pub all: [R; 3],
    /// Its friction: the viscous stress and the law of the wall. The rest is
    /// pressure.
    pub rub: [R; 3],
    /// Whether the pressure pulls the particle to the wall particle
    /// (suction) instead of pushing it off.
    pub pulls: bool,
    /// [`STILL`], [`LEADS`], [`TRAILS`] or [`SLIDES`]: how the wall particle
    /// moves against its normal.
    pub face: u32,
    /// The whole share is the pull of the surface tension at the wall
    /// ([`film_pull`]), neither pressure nor friction.
    pub film: bool,
}

impl<R: Real> Share<R> {
    /// The share `a` of the pull of the surface tension on a wall particle
    /// with the normal `n` and the velocity `v`.
    #[inline(always)]
    pub fn of_film(a: [R; 3], n: [R; 4], v: [R; 4]) -> Self {
        Self {
            all: a,
            rub: [R::ZERO; 3],
            pulls: false,
            face: face_of(n, v),
            film: true,
        }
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
    /// Which rules of the walls and the foam act (`[sph.rules]`): the bits
    /// [`PASSING`], [`HOLDS`], [`THIN`] and [`FOAM`]; [`RULES`] for all.
    pub rules: u32,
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
    /// Reference density of the pressure (0: none). The pressure of the run
    /// is counted from the weight of a fluid of this density at rest,
    /// p = p' + ρ_ref (g·x − [`Self::datum`]): gravity pulls at a particle
    /// with [`Self::heft`] of itself, and the walls get the weight of the
    /// reference back in their loads. For a container full of fluids, where
    /// the lightest would else stand under the weight of itself.
    pub reference: R,
    /// 1 − ρ_ref/ρ₀: the share of gravity that the fluid feels.
    pub heft: R,
    /// g·x where the pressure of the reference weight is zero.
    pub datum: R,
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

/// The constants as the particle of a fluid of reference density `f[0]` and
/// dynamic viscosity `f[1]` reads them (`MULTI`): the walls and the particle's
/// own terms take them, a pair with another fluid adds what `liquid_force`
/// and `liquid_density` say.
#[inline(always)]
pub fn own_params<R: Real>(p: &Params<R>, f: [R; 2]) -> Params<R> {
    let two = R::from_f64(2.0);
    // ρ₀/μ of this fluid over that of the constants
    let thin = f[0] * p.viscosity2 / (two * f[1] * p.rho0).max_of(R::from_f64(1e-30));
    Params {
        rho0: f[0],
        shear: two * (R::from_f64(5.0) - p.flat) * f[1],
        viscosity2: two * f[1],
        wall_law: p.wall_law * thin,
        eddy: p.eddy * thin,
        heft: R::ONE - p.reference / f[0],
        ..*p
    }
}

/// The pressure of the reference weight at the place `x` of a particle,
/// ρ_ref (g·x − datum): what a wall bears beside the pressure of the run.
/// Zero without a reference density.
#[inline(always)]
pub fn reference_pressure<R: Real>(p: &Params<R>, g: [f64; 3], x: [f64; 3]) -> R {
    if p.reference > R::ZERO {
        let gx = g[0] * x[0] + g[1] * x[1] + g[2] * x[2];
        R::from_f64(p.reference.to_f64() * (gx - p.datum.to_f64()))
    } else {
        R::ZERO
    }
}

/// The share of gravity that particle `i` feels over the reference density
/// of the pressure: [`Params::heft`] of its fluid.
#[inline(always)]
pub fn heft_of<R: Real>(p: &Params<R>, s: &View<'_, R>, i: usize) -> R {
    if s.fluid.is_empty() {
        p.heft
    } else {
        R::ONE - p.reference / s.fluid[i][0]
    }
}

/// How much a particle of reference density `a` sees of a neighbour of `b`
/// in what it counts around itself (div r, the particle concentration, the
/// velocity it carries along): all of a fluid at least half as dense as its
/// own, of a lighter one b/(a − b), which is its share b/a where it is much
/// lighter. Under a gas a liquid then has a free surface as without the gas,
/// and the gas has the liquid as full neighbours; two liquids are full
/// neighbours of each other.
#[inline(always)]
fn seen<R: Real>(a: R, b: R) -> R {
    if b + b >= a { R::ONE } else { b / (a - b) }
}

/// How much of a neighbour of another fluid the velocity gradient of a
/// particle takes (1 without `MULTI`): all of one as viscous as its own
/// fluid or more, which holds it like a wall that moves; of a thinner one
/// the ratio of the two viscosities, because the stress on both sides is
/// the same and so the thinner fluid shears that much more. An oil under air
/// then has the gradient of a free surface.
#[inline(always)]
fn stiff<R: Real, const MULTI: bool>(p: &Params<R>, other: [R; 2]) -> R {
    if !MULTI {
        return R::ONE;
    }
    let mu = other[1] + other[1];
    if mu >= p.viscosity2 {
        R::ONE
    } else {
        mu / p.viscosity2
    }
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
    /// Liquid: reference density and dynamic viscosity of the fluid of
    /// every particle, read with `MULTI` only; empty with one fluid.
    pub fluid: &'a [[R; 2]],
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
/// the viscosity, or, below zero, how much of the viscosity the force along
/// the pairs of [`liquid_force`] leaves out (see [`excess_force`]).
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
fn liquid_force<R: PairReal, const RIEMANN: bool, const STRESS: bool, const MULTI: bool>(
    p: &Params<R>,
    k: &Reach<R>,
    o: &Own<R>,
    d: [R; 3],
    dv: [R; 3],
    pj: R,
    volume: R,
    strain: &Sym<R>,
    other: [R; 2],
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
    // the mean eddy viscosity of both
    let more = if STRESS {
        R::ONE + half * strain[6].max_of(R::ZERO)
    } else {
        R::ONE
    };
    let less = if STRESS && MULTI {
        R::ONE + half * strain[6].min_of(R::ZERO)
    } else {
        R::ONE
    };
    let (press, more, carry) = if MULTI {
        // two fluids with the same speed of sound: pressure and velocity
        // between them are the means weighted by the densities (Rezavand,
        // Zhang & Hu 2020), so that the light one meets the heavy one as a
        // wall that moves and the heavy one the light one as a free surface
        // under its pressure
        let (a, b) = (p.rho0, other[0]);
        let s = R::ONE / (a + b);
        let q = if RIEMANN {
            a * b * s * (p.limiter * u.max_of(R::ZERO)).min_of(p.c0) * u
        } else {
            a * b * s * (p.alpha * k.scale) * p.c0 * ir * u
        };
        // the stress is the same on both sides of the surface between two
        // fluids: the harmonic mean of the two viscosities
        let mu = other[1] + other[1];
        let thick = (mu + mu) / (p.viscosity2 + mu).max_of(R::from_f64(1e-30));
        (
            o.k * ((a * pj + b * o.pair_p) * s + q) * gw,
            more * thick,
            gw * seen(a, b) * dot(o.drift, d),
        )
    } else {
        let q = if RIEMANN {
            half * p.rho0 * (p.limiter * u.max_of(R::ZERO)).min_of(p.c0) * u
        } else {
            half * (p.alpha * k.scale) * p.c0 * p.rho0 * ir * u
        };
        (
            o.k * (half * (o.pair_p + pj) + q) * gw,
            more,
            gw * dot(o.drift, d),
        )
    };
    // along the pair, so that the pairs keep the angular momentum
    let sum = press + o.visc * more * less * gw * u * ir;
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
#[allow(clippy::too_many_arguments)]
fn liquid_density<R: PairReal, const RIEMANN: bool, const SHIFT: bool, const MULTI: bool>(
    p: &Params<R>,
    k: &Reach<R>,
    pi: R,
    d: [R; 3],
    dv: [R; 3],
    pj: R,
    volume: R,
    other: [R; 2],
) -> [R; 6] {
    let (r2, ir, f, gw) = factors(k, d, volume);
    let along = if RIEMANN { r2 * ir } else { p.delta * k.scale };
    if MULTI {
        // dρ_i/dt = 2 ρ_i Σ (v_i − v*)·∇W V_j with the velocity v* between
        // the two (see [`liquid_force`]): the neighbour's velocity counts
        // by its share of the two densities, the pressure jump by the own
        // one; the weight of the liquid between the two is that of half of
        // each. The jump counts no more than between two particles of one
        // fluid: a heavy particle beside a light one would even out its
        // pressure twice as fast, and with half of its neighbours light it
        // would take a time step of two thirds (odd and even particles of
        // the row at the surface swing up with the usual one)
        let (a, b) = (p.rho0, other[0]);
        let half = R::from_f64(0.5);
        let s = R::from_f64(2.0) / (a + b);
        // (less the weight of the reference, which the pressure leaves out)
        let jump = pi - pj - (half * (a + b) - p.reference) * dot(p.g, d);
        let w = seen(a, b);
        let t = if SHIFT {
            -gw * w * clump(p, f)
        } else {
            R::ZERO
        };
        return [
            -gw * b * s * dot(dv, d),
            -gw * (a * s).min_of(R::ONE) * jump * along,
            gw * w * r2,
            t * d[0],
            t * d[1],
            t * d[2],
        ];
    }
    let jump = pi - pj - p.rho0 * p.heft * dot(p.g, d);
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

/// Sums `share(kernel, d, v_i − v_j, p_j, V_j, S_i + S_j, fluid_j)` over the
/// liquid neighbours of `i`, in the order of the list; the rates of strain S
/// are zero without `STRESS`, the fluid of the neighbour (reference density
/// and viscosity) without `MULTI`. `LANED` collects the pairs inside the kernel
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
    const MULTI: bool,
>(
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
    row: Row,
    share: impl Fn(&Reach<R>, [R; 3], [R; 3], R, R, &Sym<R>, [R; 2]) -> [R; N],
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
            let other = if MULTI { s.fluid[j] } else { [R::ZERO; 2] };
            let a = share(&k, d, dv, pj, volume, &t, other);
            for m in 0..N {
                out[m] += a[m];
            }
        }
        return out;
    }
    let mut sums = [[R::ZERO; LANES]; N];
    let mut lanes = [[R::ZERO; LANES]; 18];
    let mut l = 0;
    let flush = |lanes: &[[R; LANES]; 18]| -> [[R; LANES]; N] {
        let mut part = [[R::ZERO; LANES]; N];
        for l in 0..LANES {
            let a = share(
                &reach::<R, ADAPT>(p, hi, lanes[15][l]),
                [lanes[0][l], lanes[1][l], lanes[2][l]],
                [lanes[3][l], lanes[4][l], lanes[5][l]],
                lanes[6][l],
                lanes[7][l],
                &core::array::from_fn(|m| if STRESS { lanes[8 + m][l] } else { R::ZERO }),
                [lanes[16][l], lanes[17][l]],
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
        if MULTI {
            let f = s.fluid[j];
            lanes[16][at] = f[0];
            lanes[17][at] = f[1];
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

/// How fast a wall particle passes, 0 (at rest) to 1, from the velocity `dv`
/// of the liquid against it: half at a hundredth of the speed of sound, a
/// tenth of the largest speed of the case, and steep, so that a drop that
/// creeps along a wall stays near 0. A wall damps what comes nearer, not what
/// leaves, and that is a push that nothing takes back: the teeth of a gear
/// pass the liquid outside them hundreds of times in a second, and every tooth
/// would drive it farther out of their reach. A wall that passes has none.
#[inline(always)]
fn passing<R: Real>(p: &Params<R>, dv: [R; 3]) -> R {
    let slow = p.c0 * R::from_f64(0.01);
    let q = dot(dv, dv) / (slow * slow);
    q * q / (R::ONE + q * q)
}

/// Whether a wall holds the liquid beside it, from the velocity `dv` of the
/// liquid against it, the normal `n` and how flat the walls are: a flat wall
/// that passes fast and along itself, as the end of a gear or a disc. What it
/// drags along is a wetted layer and no free surface, also where its particles
/// lie thinly (Zhang, Fan, Zhang, Adams & Hu 2023, arXiv:2310.11179, for the
/// walls of bodies that enter and leave water). Taken for a free surface the
/// layer bears no tension, nothing draws liquid after what is flung out, and
/// a gap opens between the wall and the liquid. Behind a wall that moves along
/// its normal, as the flank of a tooth, air has to get in.
#[inline(always)]
fn holds<R: Real>(p: &Params<R>, dv: [R; 3], n: [R; 3], flat: R) -> bool {
    let across = dot(dv, n);
    // (within 12 degrees)
    across * across < R::from_f64(0.04) * dot(dv, dv) && flat * passing(p, dv) > R::from_f64(0.5)
}

/// The share of the space around liquid particle `i` that is empty though the
/// liquid lies all around it, from its div r (`packed`, every fluid and the
/// walls in full): foam of particles, not a free surface.
///
/// The density of a weakly compressible liquid comes from its motion, and at
/// a free surface it is that of rest. Liquid that is flung out and falls back
/// joins the rest at full density whatever gaps lie between, resists every
/// compression, and the gaps stay: in violent flows the liquid swells
/// (Pilloton, Sun, Zhang & Colagrossi 2024, Comput. Methods Appl. Mech. Eng.
/// 419, 116640). The sum of the pairs sees the gaps.
///
/// Beside a flat free surface div r is short too, by 0.33 to 0.4 times
/// |Σ V ∇W| 2h wherever the particle lies; what is short in addition is
/// foam. The first twentieth is none: so much the sums are off in a liquid
/// without order.
#[inline(always)]
fn foam<R: PairReal, const LANED: bool, const ADAPT: bool>(
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
    packed: R,
) -> R {
    let hi = s.h::<ADAPT>(i);
    let dim = R::from_f64(3.0) - p.flat;
    let short = R::ONE - packed / dim - R::from_f64(0.05);
    if short <= R::ZERO {
        return R::ZERO;
    }
    let row = s.row(i);
    let mut g = [R::ZERO; 3];
    for k in 0..row.all {
        let (j, c) = unpack(s.list[row.first + k * row.step]);
        let (xj, volume, hj) = if k < row.liquid {
            (s.x[j], s.v[j][3], s.h::<ADAPT>(j))
        } else {
            (s.wx[j], s.wx[j][3], s.wh::<ADAPT>(j))
        };
        let (d, r2) = pair(s.x[i], xj, s.shift::<LANED>(c));
        let q = reach::<R, ADAPT>(p, hi, hj);
        if r2 < q.support2 {
            let gw = factors(&q, d, volume).3;
            for m in 0..3 {
                g[m] += gw * d[m];
            }
        }
    }
    let support = if ADAPT {
        hi + hi
    } else {
        R::ONE / p.inv_support
    };
    (short - R::from_f64(0.4) * dot(g, g).sqrt_of() * support).max_of(R::ZERO)
}

/// The time in which foam closes ([`foam`]), in passages of sound over the
/// reach of the kernel: long against every pressure wave, short against the
/// time in which gravity or a wall that passes moves the liquid on.
const FOAM_CLOSES: f64 = 500.0;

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
/// particle, for the forces on the bodies; with a reference density of the
/// pressure those shares hold the weight of the reference too, whose
/// pressure at the particle is `lift` ([`reference_pressure`]). `RIEMANN`
/// is the stabilisation, `LANED` the vector form for CPUs, `STRESS` the
/// viscous force with the rates of strain of the view.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
pub fn momentum<
    R: PairReal,
    const RIEMANN: bool,
    const LANED: bool,
    const STRESS: bool,
    const ADAPT: bool,
    const MULTI: bool,
>(
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
    rho: R,
    surface: bool,
    drift: [R; 3],
    lift: R,
    mut wall: impl FnMut(usize, Share<R>),
) -> [R; 3] {
    let half = R::from_f64(0.5);
    let two = R::from_f64(2.0);
    let own_fluid;
    let p = if MULTI {
        own_fluid = own_params(p, s.fluid[i]);
        &own_fluid
    } else {
        p
    };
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
        let all = over_liquid::<R, 18, LANED, STRESS, ADAPT, MULTI>(
            i,
            p,
            s,
            row,
            |k, d, dv, pj, volume, t, other| {
                let f = liquid_force::<R, RIEMANN, STRESS, MULTI>(
                    p, k, &own, d, dv, pj, volume, t, other,
                );
                let (_, _, _, gw) = factors(k, d, volume);
                let m = moments(d, dv, gw * stiff::<R, MULTI>(p, other));
                core::array::from_fn(|n| if n < 3 { f[n] } else { m[n - 3] })
            },
        );
        (
            [all[0], all[1], all[2]],
            spin_of(&core::array::from_fn(|n| all[n + 3]), p.flat),
        )
    } else {
        (
            over_liquid::<R, 3, LANED, STRESS, ADAPT, MULTI>(
                i,
                p,
                s,
                row,
                |k, d, dv, pj, volume, t, other| {
                    liquid_force::<R, RIEMANN, STRESS, MULTI>(
                        p, k, &own, d, dv, pj, volume, t, other,
                    )
                },
            ),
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
    let less = if STRESS && MULTI {
        R::ONE + half * twice[6].min_of(R::ZERO)
    } else {
        R::ONE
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
        // (gravity as the fluid feels it over a reference density)
        let own_g = [p.g[0] * p.heft, p.g[1] * p.heft, p.g[2] * p.heft];
        let mut rel = [own_g[0] - aw[0], own_g[1] - aw[1], own_g[2] - aw[2]];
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
                rel[m] = own_g[m] - (free[m] - off * nn[m]);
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
        // (no damping by a wall that passes)
        let q = if p.rules & PASSING != 0 {
            q * (R::ONE - passing(p, dv))
        } else {
            q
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
        // (what of `sum` is friction, for the shares of the loads)
        let mut rub_along = R::ZERO;
        let mut shear = [R::ZERO; 3];
        if p.no_slip != 0 {
            let visc = own.visc * less;
            let t = -visc * gw * stretch(nearest, d, n) * dot(dv, d) * ir * ir;
            sum += t;
            rub_along += t;
            if STRESS {
                shear = times(&twice, d);
                let t = half * visc * gw * dot(shear, d) * ir * ir;
                sum += t;
                rub_along += t;
            }
        }
        let mut share: [R; 3] =
            core::array::from_fn(|m| push[m] + sum * d[m] - own.stress * gw * shear[m]);
        let mut rub: [R; 3] =
            core::array::from_fn(|m| rub_along * d[m] - own.stress * gw * shear[m]);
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
                let more = two * tau * (t[m] * off + nn[m] * along);
                share[m] -= more;
                rub[m] -= more;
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
        if p.reference > R::ZERO {
            // the wall bears the weight of the reference too, which the
            // pressure of the run leaves out: `lift` at the particle, and
            // its change to the wall particle
            let change = half * p.reference * dot(p.g, d);
            for m in 0..3 {
                share[m] += press * (lift * dot(beside.across[m], d) - change * d[m]);
            }
        }
        // the pressure of the pair pushes the particle off the wall particle
        // or pulls it on
        let off_wall =
            (share[0] - rub[0]) * d[0] + (share[1] - rub[1]) * d[1] + (share[2] - rub[2]) * d[2];
        wall(
            j,
            Share {
                all: share,
                rub,
                pulls: off_wall < R::ZERO,
                face: face_of(n, vj),
                film: false,
            },
        );
    }
    a
}

/// How a wall particle with the normal `n` and the velocity `v` moves
/// against its normal: [`STILL`], [`LEADS`], [`TRAILS`] or [`SLIDES`].
#[inline(always)]
pub fn face_of<R: Real>(n: [R; 4], v: [R; 4]) -> u32 {
    let speed2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
    if speed2 <= R::ZERO {
        return STILL;
    }
    let along = n[0] * v[0] + n[1] * v[1] + n[2] * v[2];
    // (within 60 degrees: cos² = 1/4)
    if along * along <= R::from_f64(0.25) * speed2 {
        SLIDES
    } else if along > R::ZERO {
        LEADS
    } else {
        TRAILS
    }
}

/// The rate of strain ½(∇v + ∇vᵀ) of liquid particle `i` with corrected
/// gradients (Randles & Libersky 1996, Comput. Methods Appl. Mech. Eng. 139;
/// Bonet & Lok 1999, ibid. 180: exact for a linear velocity), as xx, yy, zz,
/// xy and yz, zx. In no-slip walls the velocity relative to the motion of
/// the wall goes on straight through the surface. Where the neighbours do
/// not span the space (drops, the rim of the liquid) it fades to zero, and
/// with it the force of [`momentum`] to that along the pairs.
#[inline(always)]
pub fn strain<R: PairReal, const LANED: bool, const ADAPT: bool, const MULTI: bool>(
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
) -> [[R; 4]; 2] {
    let own_fluid;
    let p = if MULTI {
        own_fluid = own_params(p, s.fluid[i]);
        &own_fluid
    } else {
        p
    };
    let (xi, vi) = (s.x[i], s.v[i]);
    let row = s.row(i);
    let mut a = over_liquid::<R, 15, LANED, false, ADAPT, MULTI>(
        i,
        p,
        s,
        row,
        |k, d, dv, _, volume, _, other| {
            let (_, _, _, gw) = factors(k, d, volume);
            moments(d, dv, gw * stiff::<R, MULTI>(p, other))
        },
    );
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
        [mean(1, 2), mean(2, 0), excess, share],
    ]
}

/// The sums of [`density`].
#[derive(Clone, Copy, Debug, Default)]
pub struct DensitySums<R> {
    /// dρ/dt.
    pub rate: R,
    /// div r: the number of dimensions inside the liquid, less at a free
    /// surface (Lee et al. 2008, J. Comput. Phys. 227). With several fluids
    /// a much lighter neighbour counts little (`seen`): less at the
    /// surface to a gas too.
    pub div_r: R,
    /// div r with every fluid in full: less than the number of dimensions
    /// only where nothing is beyond the surface. The same as `div_r` with
    /// one fluid.
    pub bare: R,
    /// Σ (1 + 0.2 (W/W(Δx))⁴) ∇W V: the gradient of the particle
    /// concentration of the shifting (zero without `SHIFT`).
    pub drift: [R; 3],
    /// The way out from the nearest wall particle, a unit vector; zero
    /// without walls in reach. A particle that got into a wall has wall
    /// particles all around: every motion comes nearer to one of them, its
    /// density can only rise, and it would leave at more than the speed of
    /// sound. At [`WALL_MOST`] the density stops rising and the particle goes
    /// this way.
    pub escape: [R; 3],
}

/// Largest density of a particle beside walls, over that of rest: the
/// pressure rho0 c0 v of an impact at the largest speed of the case (the
/// speed of sound is ten times that), more than any wall needs to stop a
/// particle. A weakly compressible liquid comes nowhere near it otherwise.
pub const WALL_MOST: f64 = 1.1;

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
    const MULTI: bool,
>(
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
    rho: R,
) -> DensitySums<R> {
    let two = R::from_f64(2.0);
    let half = R::from_f64(0.5);
    let own_fluid;
    let p = if MULTI {
        own_fluid = own_params(p, s.fluid[i]);
        &own_fluid
    } else {
        p
    };
    let (xi, vi) = (s.x[i], s.v[i]);
    let row = s.row(i);
    let ([mut div, diff, mut div_r, d0, d1, d2], mut bare) = if MULTI {
        // with the div r that counts every fluid in full
        let a = over_liquid::<R, 7, LANED, false, ADAPT, MULTI>(
            i,
            p,
            s,
            row,
            |k, d, dv, pj, volume, _, other| {
                let q = liquid_density::<R, RIEMANN, SHIFT, MULTI>(
                    p, k, xi[3], d, dv, pj, volume, other,
                );
                let (r2, _, _, gw) = factors(k, d, volume);
                [q[0], q[1], q[2], q[3], q[4], q[5], gw * r2]
            },
        );
        ([a[0], a[1], a[2], a[3], a[4], a[5]], a[6])
    } else {
        (
            over_liquid::<R, 6, LANED, false, ADAPT, MULTI>(
                i,
                p,
                s,
                row,
                |k, d, dv, pj, volume, _, other| {
                    liquid_density::<R, RIEMANN, SHIFT, MULTI>(
                        p, k, xi[3], d, dv, pj, volume, other,
                    )
                },
            ),
            R::ZERO,
        )
    };
    let hi = s.h::<ADAPT>(i);
    let mut drift = [d0, d1, d2];
    let beside = walls_beside::<R, LANED, ADAPT>(i, p, s, &row);
    // the share of walls that the liquid leaves
    let mut open = R::ZERO;
    // of the nearest wall particle: its normal and the one it acts along;
    // whether walls go on past the particle; the sum of the normals and
    // their number
    let mut nearest = R::from_f64(1e30);
    let (mut own, mut acting) = ([R::ZERO; 3], [R::ZERO; 3]);
    let (mut past, mut sum, mut walls) = (false, [R::ZERO; 3], R::ZERO);
    let mut held = false;
    let mut along = R::ZERO;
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
        let dv = [vi[0] - vj[0], vi[1] - vj[1], vi[2] - vj[2]];
        if r2 < nearest {
            (nearest, own, acting) = (r2, [n[0], n[1], n[2]], nn);
            held = p.rules & HOLDS != 0 && holds(p, dv, nn, beside.flat);
            along = dot(dv, dv);
        }
        past |= dot(d, [n[0], n[1], n[2]]) > R::ZERO;
        for m in 0..3 {
            sum[m] += n[m];
        }
        walls += R::ONE;
        // only the motion along the normal of the wall compresses
        let away = dot(dv, nn);
        let part = -two * gw * away * dot(nn, d);
        if away > R::ZERO {
            open += part;
        } else {
            div += part;
        }
        div_r += gw * r2;
        bare += gw * r2;
        if SHIFT {
            let t = -gw * clump(p, f);
            for m in 0..3 {
                drift[m] += t * d[m];
            }
        }
    }
    if !MULTI {
        bare = div_r;
    }
    let foam = if p.rules & FOAM != 0 {
        foam::<R, LANED, ADAPT>(i, p, s, bare)
    } else {
        R::ZERO
    };
    // no free surface beside a wall that holds the liquid, down to two thirds
    // of the limit: with less around it the particle is spray
    let mut thin = false;
    if held && bare > p.surface * R::from_f64(2.0 / 3.0) {
        thin = p.rules & THIN != 0 && bare < p.surface;
        div_r = div_r.max_of(p.surface);
        bare = bare.max_of(p.surface);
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
    // foam gives way until its gaps are closed
    let close = foam * p.c0 * inv * R::from_f64(1.0 / FOAM_CLOSES);
    // behind a thin wall all normals agree and no wall goes on past the
    // particle: the way out is that in which the wall acts, not its normal
    let within = past || dot(sum, sum) < half * half * walls * walls;
    let mut rate = rest + open - close;
    if thin {
        // where such a layer lies thinly, air is near: it gets in once the
        // liquid is drawn off the wall harder than the wall drags it along
        let y = beside.gap.max_of(half_spacing::<R, ADAPT>(p, hi));
        let u = along.sqrt_of();
        let drag = half * p.viscosity2 * u / y * wall_factor(u * y * p.wall_law);
        let beyond = (R::ZERO - xi[3] - drag) / (p.rho0 * p.c0) * two * inv;
        if beyond > R::ZERO {
            rate = rate.max_of(beyond);
        }
    }
    DensitySums {
        rate: rho * rate,
        div_r,
        bare,
        drift,
        escape: if within { own } else { acting },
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

/// |Σ V ∇W| h from which a particle begins to carry a film, and from which
/// it carries all of it. Inside a liquid the sum is the noise of the particle
/// order, a few thousandths; in the second row below a free surface it is
/// 0.10 in two dimensions and 0.035 in three, in the first 0.6.
const FILM_FROM: f64 = 0.012;
const FILM_FULL: f64 = 0.03;
/// The same sum from which the normal of a particle begins to count for the
/// curvature, and from which it counts in full: the first row.
const ROW_FROM: f64 = 0.2;
const ROW_FULL: f64 = 0.4;

/// The share of a film along a wall, of its length, from which the surface
/// begins to count as one that meets the wall, and from which it counts in
/// full. The film of a surface that lies along the wall, as that of a thin
/// layer on it, has a few hundredths along the wall, the noise of the
/// particle order.
const MEET_FROM: f64 = 0.1;
const MEET_FULL: f64 = 0.25;

/// The speed of the edge of a surface along a wall, over the capillary
/// speed of a particle √(γ/(ρ Δ)) with the spacing Δ, at which the contact
/// angle is 0.7 of the way from its middle to the advancing or the receding
/// angle. Below it the solver cannot tell a moving edge from one at rest:
/// the particles of a surface at rest move with some thousandths of that
/// speed.
const EDGE_SPEED: f64 = 0.01;

/// 0 below `from`, 1 above `full`, smooth between.
#[inline(always)]
fn step_up<R: Real>(x: R, from: f64, full: f64) -> R {
    let (from, full) = (R::from_f64(from), R::from_f64(full));
    let t = ((x - from) / (full - from)).max_of(R::ZERO).min_of(R::ONE);
    t * t * (R::from_f64(3.0) - R::from_f64(2.0) * t)
}

/// What is missing around liquid particle `i`, for the surface tension: the
/// surface tension times the gradient of the share of its surroundings that
/// is not its own fluid, a vector out of the fluid; the factor of the open
/// side in it; the largest such vector that a neighbour can make; and the
/// smoothing length.
///
/// The surface tension acts as the force γ κ ∇C per volume, with the
/// curvature κ of the surface and the gradient of a colour C that tells
/// the fluids apart (continuum surface force, Brackbill, Kothe & Zemach
/// 1992, J. Comput. Phys. 100; with particles Morris 2000, Int. J. Numer.
/// Methods Fluids 33). Of two fluids with the densities a and b the one of
/// a carries the share a/(a + b), so that both get the same acceleration
/// (Adami, Hu & Adams 2010, J. Comput. Phys. 229). Beyond a free surface is
/// nothing, with the density zero: the liquid carries all of it, and what
/// is missing around the particle, −Σ V ∇W over the liquid and the walls,
/// is the gradient. It is zero where the particle has all its neighbours,
/// the walls among them. The force is then that of the pressure γ κ on the
/// free surface from outside.
///
/// `tension(j)` is the surface tension of the fluid of particle `j` against
/// a gas. This is the surface tension of one liquid with a free surface;
/// several fluids as particles have the skins of [`skin`].
#[inline(always)]
fn film_sums<R: PairReal, const ADAPT: bool>(
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
    tension: impl Fn(usize) -> R,
) -> ([R; 3], R, R, R) {
    let row = s.row(i);
    let (xi, hi) = (s.x[i], s.h::<ADAPT>(i));
    let own = tension(i);
    let two = R::from_f64(2.0);
    // what is missing around the particle
    let mut open = [R::ZERO; 3];
    // the largest film that a neighbour can make
    let most = two * own;
    for k in 0..row.all {
        let (j, c) = unpack(s.list[row.first + k * row.step]);
        let liquid = k < row.liquid;
        let (xj, volume, hj) = if liquid {
            (s.x[j], s.v[j][3], s.h::<ADAPT>(j))
        } else {
            (s.wx[j], s.wx[j][3], s.wh::<ADAPT>(j))
        };
        let (d, r2) = pair(xi, xj, s.shift::<false>(c));
        let q = reach::<R, ADAPT>(p, hi, hj);
        if r2 >= q.support2 {
            continue;
        }
        let gw = factors(&q, d, volume).3;
        for m in 0..3 {
            open[m] += gw * d[m];
        }
    }
    // (h of the particle)
    let h = if ADAPT {
        hi
    } else {
        R::from_f64(0.5) / p.inv_support
    };
    let gate = step_up(root(dot(open, open)) * h, FILM_FROM, FILM_FULL) * two * own;
    let c = [gate * open[0], gate * open[1], gate * open[2]];
    (c, gate, most, h)
}

/// The wall beside a liquid particle, for the surface tension.
struct Edge<R> {
    /// Unit normal of the wall, into the liquid.
    up: [R; 3],
    /// Height of the particle above the face of the wall.
    height: R,
    /// Mean of the cosines of the advancing and the receding contact angle
    /// (the fourth number of the wall velocities).
    cos: R,
    /// Half the difference of the two cosines (the fourth number of the
    /// wall accelerations).
    spread: R,
    /// Velocity of the wall.
    velocity: [R; 3],
}

/// The wall beside liquid particle `i`; nothing without a wall particle in
/// the kernel.
#[inline(always)]
fn edge<R: PairReal, const ADAPT: bool>(
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
) -> Option<Edge<R>> {
    // Σ ∇W V over the wall particles: along the normal, into the wall
    let mut to = [R::ZERO; 3];
    let mut velocity = [R::ZERO; 3];
    let (mut cos, mut spread, mut weight) = (R::ZERO, R::ZERO, R::ZERO);
    over_walls::<R, ADAPT>(i, p, s, |j, gw, d| {
        for m in 0..3 {
            to[m] -= gw * d[m];
            velocity[m] += gw * s.wv[j][m];
        }
        cos += gw * s.wv[j][3];
        spread += gw * s.wa[j][3];
        weight += gw;
    });
    let t2 = dot(to, to);
    if t2 <= R::ZERO || weight <= R::ZERO {
        return None;
    }
    let unit = t2.rsqrt();
    let up = [-to[0] * unit, -to[1] * unit, -to[2] * unit];
    let mut height = R::from_f64(1e30);
    over_walls::<R, ADAPT>(i, p, s, |j, _, d| {
        let half = half_spacing::<R, ADAPT>(p, s.wh::<ADAPT>(j));
        height = height.min_of(dot(d, up) - half);
    });
    let inv = R::ONE / weight;
    Some(Edge {
        up,
        height: height.max_of(R::ZERO),
        cos: cos * inv,
        spread: spread * inv,
        velocity: [velocity[0] * inv, velocity[1] * inv, velocity[2] * inv],
    })
}

/// The film of liquid particle `i`, for the surface tension: a vector out
/// of the fluid with the length of what is missing around the particle
/// (`film_sums`), in the direction of the normal of the surface; and how
/// much the particle counts for the curvature (1 in the first row of
/// particles at the surface, 0 below).
///
/// Away from walls the direction is that of what is missing. A wall counts
/// as filled, so beside a wall that direction leans to the wall by tens of
/// degrees, and a surface that meets the wall has to take the contact angle
/// θ of the wall there. Both at once: in the row of particles on the wall
/// the direction is the normal of a surface at the angle θ, cos θ along the
/// normal of the wall and sin θ along the wall to the dry side; above that
/// row it goes over into the direction of what is missing, which it is from
/// where the kernel no longer reaches the wall. A surface that meets the
/// wall at another angle is then curved above its edge, and its force moves
/// the edge until the angle is θ (the wall adhesion of Brackbill, Kothe &
/// Zemach 1992; the normals near the wall as in Breinlinger et al. 2013, J.
/// Comput. Phys. 243).
///
/// A wall gives two angles, the advancing one of an edge that moves to the
/// dry side and the receding one of an edge that moves back (their cosines
/// are the fourth numbers of the wall velocities and accelerations: the
/// mean and half the difference). θ goes from one to the other with the
/// speed of the particle along the wall to the dry side, u/√(u² + u₀²) of
/// the way, with u₀ = `EDGE_SPEED` √(γ/(ρ Δ)). An edge between the two
/// angles is held: this is what holds a drop in its place on a real
/// surface, and here also against the forces that do not add up to zero
/// ([`film_force`]).
#[inline(always)]
pub fn film<R: PairReal, const ADAPT: bool, const MULTI: bool>(
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
    tension: impl Fn(usize) -> R,
) -> [R; 4] {
    if MULTI {
        // several fluids: the first four numbers of the skin
        let t = skin::<R, ADAPT>(i, p, s, tension);
        return [t[0], t[1], t[2], t[3]];
    }
    let own = tension(i);
    let (c, _, most, h) = film_sums::<R, ADAPT>(i, p, s, tension);
    if most == R::ZERO {
        return [R::ZERO; 4];
    }
    let length = root(dot(c, c));
    let counts = step_up(length * h / most, ROW_FROM, ROW_FULL);
    let row = s.row(i);
    if counts == R::ZERO || row.all == row.liquid {
        return [c[0], c[1], c[2], counts];
    }
    let Some(wall) = edge::<R, ADAPT>(i, p, s) else {
        return [c[0], c[1], c[2], counts];
    };
    let up = wall.up;
    let un = dot(up, c);
    let dry = [c[0] - un * up[0], c[1] - un * up[1], c[2] - un * up[2]];
    let d2 = dot(dry, dry);
    // (a surface that lies along the wall does not meet it)
    let meets = step_up(root(d2) / length, MEET_FROM, MEET_FULL);
    if meets == R::ZERO {
        return [c[0], c[1], c[2], counts];
    }
    // all of it in the row of particles on the wall, none from where the
    // kernel no longer reaches the wall
    let hi = s.h::<ADAPT>(i);
    let half = half_spacing::<R, ADAPT>(p, hi);
    let (near, far) = (
        half + half,
        R::ONE / reach::<R, ADAPT>(p, hi, hi).inv - half,
    );
    let share = meets
        * ((far - wall.height) / (far - near))
            .max_of(R::ZERO)
            .min_of(R::ONE);
    // the speed of the particle along the wall to the dry side
    let inv_dry = d2.rsqrt();
    let mut u = R::ZERO;
    for m in 0..3 {
        u += (s.v[i][m] - wall.velocity[m]) * dry[m] * inv_dry;
    }
    let slow2 = R::from_f64(EDGE_SPEED * EDGE_SPEED) * own / (p.rho0 * near);
    let cos = (wall.cos - wall.spread * u * (u * u + slow2).max_of(R::from_f64(1e-30)).rsqrt())
        .max_of(-R::ONE)
        .min_of(R::ONE);
    let sin = root((R::ONE - cos * cos).max_of(R::ZERO));
    let (along, across) = (share * sin * length * inv_dry, share * cos * length);
    let mixed: [R; 3] =
        core::array::from_fn(|m| (R::ONE - share) * c[m] + along * dry[m] + across * up[m]);
    let scale = length * dot(mixed, mixed).max_of(R::from_f64(1e-30)).rsqrt();
    [mixed[0] * scale, mixed[1] * scale, mixed[2] * scale, counts]
}

/// The first row of particles around liquid particle `i`: calls
/// `f(film_j, r_ij, 1 − r/2h, G f³ V_j)` for each.
#[inline(always)]
fn over_row<R: PairReal, const ADAPT: bool>(
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
    film: &[[R; 4]],
    mut f: impl FnMut([R; 4], [R; 3], R, R),
) {
    let row = s.row(i);
    let (xi, hi) = (s.x[i], s.h::<ADAPT>(i));
    for k in 0..row.liquid {
        let (j, cell) = unpack(s.list[row.first + k * row.step]);
        let cj = film[j];
        if cj[3] == R::ZERO {
            continue;
        }
        let (d, r2) = pair(xi, s.x[j], s.shift::<false>(cell));
        let q = reach::<R, ADAPT>(p, hi, s.h::<ADAPT>(j));
        if r2 < q.support2 {
            let (_, _, w, gw) = factors(&q, d, s.v[j][3]);
            f(cj, d, w, gw);
        }
    }
}

/// W over its value at r = 0, from 1 − r/2h: f⁴ (4 r/2h + 1).
#[inline(always)]
fn bell<R: Real>(f: R) -> R {
    f * f * f * f * (R::from_f64(5.0) - R::from_f64(4.0) * f)
}

/// The curvature of the surface at liquid particle `i` of its first row,
/// and the weight of the particle in the mean of [`film_force`]; zeros for
/// the other particles.
///
/// The curvature is the divergence of the unit normals along the surface:
/// the slope of the straight line through the normals of the first row
/// around the particle over their places along the surface, by least
/// squares, times the number of dimensions of the surface. The line goes
/// through the means of the normals and of the places, so that it is as
/// good for a particle with neighbours on one side only, at the end of a
/// surface, as for one in the middle of them. The normals are the films of
/// [`film`], each with the length of its film as weight; "along the
/// surface" is across the mean of the normals around the particle, because
/// the film of one particle follows every gap in its neighbours. The row
/// lies half a spacing below the surface: the curvature is that of the
/// surface.
#[inline(always)]
pub fn film_curve<R: PairReal, const ADAPT: bool, const MULTI: bool>(
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
    film: &[[R; 4]],
    tension: impl Fn(usize) -> R,
) -> [R; 2] {
    if MULTI {
        // several fluids: the last two numbers of the skin, which are zero
        // in two dimensions
        if p.flat != R::ZERO {
            return [R::ZERO; 2];
        }
        let t = skin::<R, ADAPT>(i, p, s, tension);
        return [t[4], t[5]];
    }
    let ci = film[i];
    if ci[3] == R::ZERO {
        return [R::ZERO; 2];
    }
    let c = [ci[0], ci[1], ci[2]];
    let mut mean = [ci[3] * c[0], ci[3] * c[1], ci[3] * c[2]];
    over_row::<R, ADAPT>(i, p, s, film, |cj, _, f, _| {
        let w = cj[3] * bell(f);
        for m in 0..3 {
            mean[m] += w * cj[m];
        }
    });
    let inv = dot(mean, mean).max_of(R::from_f64(1e-30)).rsqrt();
    let n = [mean[0] * inv, mean[1] * inv, mean[2] * inv];
    // the sums of the line: weights, places, normals and their products;
    // the particle itself is at the place zero
    let hi = s.h::<ADAPT>(i);
    let size = root(dot(c, c));
    let mut weight = reach::<R, ADAPT>(p, hi, hi).grad * s.v[i][3] * ci[3] * size;
    let mut places = [R::ZERO; 3];
    let mut normals = [
        weight * c[0] / size,
        weight * c[1] / size,
        weight * c[2] / size,
    ];
    let (mut both, mut spread) = (R::ZERO, R::ZERO);
    over_row::<R, ADAPT>(i, p, s, film, |cj, d, _, gw| {
        // the pair along the surface
        let dn = dot(d, n);
        let t = [d[0] - dn * n[0], d[1] - dn * n[1], d[2] - dn * n[2]];
        let cj3 = [cj[0], cj[1], cj[2]];
        // (the weight is the length of the film: w times the unit normal)
        let w = gw * cj[3];
        let length = root(dot(cj3, cj3));
        weight += w * length;
        for m in 0..3 {
            places[m] += w * length * t[m];
            normals[m] += w * cj3[m];
        }
        both += w * dot(cj3, t);
        spread += w * length * dot(t, t);
    });
    if weight <= R::ZERO {
        return [R::ZERO; 2];
    }
    let spread = spread - dot(places, places) / weight;
    let both = both - dot(normals, places) / weight;
    let half = half_spacing::<R, ADAPT>(p, hi);
    // (the places of a row spread over a spacing and more)
    if spread <= R::from_f64(1e-3) * weight * half * half {
        return [R::ZERO, ci[3] * size];
    }
    let dims = R::ONE - p.flat + R::ONE;
    // (a particle is at least half a spacing wide)
    let k = (-dims * both / spread)
        .max_of(-R::ONE / half)
        .min_of(R::ONE / half);
    [
        k / (R::ONE + k * half / dims).max_of(R::from_f64(0.5)),
        ci[3] * size,
    ]
}

/// The acceleration of liquid particle `i` by the surface tension, −κ c/ρ:
/// what is missing around the particle (`film_sums`) times the mean of
/// the curvatures of the first row around it ([`film_curve`]), each with
/// its weight and the kernel. It is the acceleration by the pressure γ κ
/// on the free surface from outside, in balance with the pressure force of
/// a liquid at the pressure γ κ at every particle. Summed over a closed
/// surface the forces are zero where the curvature is the same everywhere,
/// and add up to about a hundredth of the force on one side of it
/// otherwise: the continuum surface force does not keep the momentum.
///
/// Beside a wall the part of the force that pushes a particle into the
/// wall goes to zero as the particle comes down to the face of the wall:
/// there the wall carries it, and the liquid has no pressure to give way
/// with.
///
/// `wall(j, a)` gets the share of every wall particle in the load on its
/// wall, as in [`momentum`]: the pull of the surface where it ends on the
/// wall. The forces above push the liquid of a drop onto its wall, which
/// feels the pressure of the drop; the surface, under the tension γ along
/// itself, pulls at the wall with as much. It is the stress
/// |c| (1 − n n) of a film c with the direction n (continuum surface
/// stress, Lafaurie et al. 1994, J. Comput. Phys. 113), which pulls at the
/// wall particles in the kernel as the pressure pushes at them, with the
/// film of the free surface alone: the part of c along the wall, over
/// sin θ, for the normal n of a surface at the contact angle θ. Where a
/// straight surface ends on a flat wall, the liquid bears ¾ (1 + cos θ/π)
/// of the film of a whole surface (the kernel integrals of the wedge of
/// liquid), and the pull is taken over that. Summed over the edge of a
/// drop it is γ along the surface per length of the edge, γ sin θ of it
/// along the normal of the wall; with particles it comes out 1 to 1.3
/// times that (docs/requirements/step40-sph.md, findings of S9).
#[inline(always)]
#[allow(clippy::too_many_arguments)]
pub fn film_force<R: PairReal, const ADAPT: bool, const MULTI: bool>(
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
    film: &[[R; 4]],
    curve: &[[R; 2]],
    rho: R,
    tension: impl Fn(usize) -> R,
    mut wall: impl FnMut(usize, [R; 3]),
) -> [R; 3] {
    if MULTI {
        return skin_force::<R, ADAPT>(i, p, s, film, curve, rho, tension, wall);
    }
    let ci = film[i];
    if ci[0] == R::ZERO && ci[1] == R::ZERO && ci[2] == R::ZERO {
        return [R::ZERO; 3];
    }
    let row = s.row(i);
    let (xi, hi) = (s.x[i], s.h::<ADAPT>(i));
    let (mut sum, mut weight) = (curve[i][0] * curve[i][1], curve[i][1]);
    for k in 0..row.liquid {
        let (j, cell) = unpack(s.list[row.first + k * row.step]);
        let kj = curve[j];
        if kj[1] == R::ZERO {
            continue;
        }
        let (d, r2) = pair(xi, s.x[j], s.shift::<false>(cell));
        let q = reach::<R, ADAPT>(p, hi, s.h::<ADAPT>(j));
        if r2 < q.support2 {
            let w = kj[1] * bell(factors(&q, d, s.v[j][3]).2);
            sum += w * kj[0];
            weight += w;
        }
    }
    if weight <= R::ZERO {
        return [R::ZERO; 3];
    }
    let pull = -sum / (weight * rho);
    if row.all == row.liquid {
        return [pull * ci[0], pull * ci[1], pull * ci[2]];
    }
    // (beside a wall the film has the direction of the surface)
    let (c, _, _, _) = film_sums::<R, ADAPT>(i, p, s, tension);
    let mut a = [pull * c[0], pull * c[1], pull * c[2]];
    let Some(e) = edge::<R, ADAPT>(i, p, s) else {
        return a;
    };
    let half = half_spacing::<R, ADAPT>(p, hi);
    let touch = (R::ONE - e.height / half).max_of(R::ZERO);
    let into = touch * dot(a, e.up).min_of(R::ZERO);
    for m in 0..3 {
        a[m] -= into * e.up[m];
    }
    // the film along the wall, to the dry side: the free surface makes it
    let up = dot(c, e.up);
    let dry: [R; 3] = core::array::from_fn(|m| c[m] - up * e.up[m]);
    let size = root(dot(dry, dry));
    if size > R::ZERO {
        let cos = e.cos;
        let sin = root((R::ONE - cos * cos).max_of(R::from_f64(0.0625)));
        // the normal of a surface that meets the wall at its contact angle
        let n: [R; 3] = core::array::from_fn(|m| cos * e.up[m] + sin * dry[m] / size);
        // (the film is twice the gradient of the colour, as the liquid
        // alone bears it; a surface that ends on a wall has less of it
        // there than a whole one)
        let end = R::from_f64(0.75) * (R::ONE + cos * R::from_f64(core::f64::consts::FRAC_1_PI));
        let stress = R::from_f64(2.0) * size / (sin * end * rho);
        over_walls::<R, ADAPT>(i, p, s, |j, gw, d| {
            let along = dot(n, d);
            let t = stress * gw;
            wall(j, core::array::from_fn(|m| -t * (d[m] - n[m] * along)));
        });
    }
    a
}

/// Calls `f(j, G (1 − r/2h)³ V_j, r_ij)` for the wall particles in the kernel
/// of liquid particle `i`.
#[inline(always)]
fn over_walls<R: PairReal, const ADAPT: bool>(
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
    mut f: impl FnMut(usize, R, [R; 3]),
) {
    let row = s.row(i);
    let (xi, hi) = (s.x[i], s.h::<ADAPT>(i));
    for k in row.liquid..row.all {
        let (j, c) = unpack(s.list[row.first + k * row.step]);
        let xj = s.wx[j];
        let (d, r2) = pair(xi, xj, s.shift::<false>(c));
        let q = reach::<R, ADAPT>(p, hi, s.wh::<ADAPT>(j));
        if r2 < q.support2 {
            f(j, factors(&q, d, xj[3]).3, d);
        }
    }
}

/// As `FILM_FROM` and `FILM_FULL` for a particle with no other fluid within
/// reach: a free surface has about 0.6 there, a particle inside a fluid in
/// motion a few hundredths, whose skins would add up to a tension in the
/// whole fluid (10 Pa too much pressure in the water under a flat surface of
/// water and air).
const ALONE_FROM: f64 = 0.2;
const ALONE_FULL: f64 = 0.35;

/// The least share of its nominal stress that a particle is taken to carry
/// through its pairs ([`skin`]): a particle with fewer neighbours of its
/// fluid than that is no part of a skin.
const CARRIED: f64 = 0.25;

/// The damping of the skin, β in µ = β √(γ ρ Δx): the pair forces of the
/// stress answer the places of single particles, so that a skin with no
/// viscosity of its own keeps stray velocities (0.11 m/s on a water drop of
/// 1 mm radius at rest in air without it, 0.018 m/s with 0.2).
const SKIN_DAMPING: f64 = 0.2;

/// The weight of a pair in the pull of a skin under tension, from
/// 1 − r/2h: (1 − (r/2h)²) V_j times a constant that makes Σ w r r the unit
/// tensor in a full kernel. The force of a pair is this weight times the
/// distance: it grows with the distance up to 0.58 of the kernel radius,
/// beyond the nearest neighbours, so that two particles that come closer
/// pull less at each other. With the gradient of the kernel they would pull
/// more, and a row of particles under tension would clump (the tensile
/// instability; a kernel whose pull grows with the distance cures it, Yang,
/// Peng & Liu 2014, Int. J. Comput. Methods 11).
#[inline(always)]
fn pull_weight<R: Real>(p: &Params<R>, k: &Reach<R>, f: R, volume: R) -> R {
    // 12/140 of G in two dimensions, 1/16 in three
    let unit = p.flat * R::from_f64(12.0 / 140.0) + (R::ONE - p.flat) * R::from_f64(1.0 / 16.0);
    k.grad * unit * f * (R::from_f64(2.0) - f) * volume
}

/// The surface at fluid particle `i` in a run with several fluids: the
/// vector of what is missing of its own fluid around it, −Σ ∇W V over its
/// own fluid and the walls, times γ_ij 2a/(a + b), with γ_ij the difference
/// of the surface tensions `tension` of the two fluids against a gas
/// (Antonow's rule, exact where one is a gas with none; the mean over the
/// neighbours of other fluids), or times 2 γ where nothing lies beyond the
/// surface. It points to the other side, and across the surface its lengths
/// add up to the share of γ_ij that the fluid carries. Of two fluids with
/// the densities a and b the one of a carries a/(a + b), a liquid under a
/// gas nearly all (Adami, Hu & Adams 2010, J. Comput. Phys. 229, for the
/// surface force). With it the side of a wall's contact angle: +1 for the
/// fluid with the larger surface tension against a gas, −1 for the other.
#[inline(always)]
fn surface<R: PairReal, const ADAPT: bool>(
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
    tension: &impl Fn(usize) -> R,
) -> ([R; 3], R) {
    let row = s.row(i);
    let (xi, hi) = (s.x[i], s.h::<ADAPT>(i));
    let own = tension(i);
    let two = R::from_f64(2.0);
    let fluid = s.fluid[i];
    let mut open = [R::ZERO; 3];
    let (mut between, mut lean, mut count) = (R::ZERO, R::ZERO, R::ZERO);
    for k in 0..row.liquid {
        let (j, c) = unpack(s.list[row.first + k * row.step]);
        let (d, r2) = pair(xi, s.x[j], s.shift::<false>(c));
        let q = reach::<R, ADAPT>(p, hi, s.h::<ADAPT>(j));
        if r2 >= q.support2 {
            continue;
        }
        let (r2, _, _, gw) = factors(&q, d, s.v[j][3]);
        let other = s.fluid[j];
        if other != fluid {
            let (a, b) = (fluid[0], other[0]);
            let t = own - tension(j);
            between += t.max_of(-t) * two * a / (a + b) * gw * r2;
            lean += t * gw * r2;
            count += gw * r2;
        } else {
            for m in 0..3 {
                open[m] += gw * d[m];
            }
        }
    }
    over_walls::<R, ADAPT>(i, p, s, |_, gw, d| {
        for m in 0..3 {
            open[m] += gw * d[m];
        }
    });
    let h = if ADAPT {
        hi
    } else {
        R::from_f64(0.5) / p.inv_support
    };
    let against = if count > R::ZERO {
        between / count
    } else {
        two * own
    };
    let side = if lean < R::ZERO { -R::ONE } else { R::ONE };
    // (deep inside a fluid the disorder of the particles alone leaves a part
    // of the vector: with no other fluid within reach it counts only where
    // much is missing)
    let near = (R::from_f64(4.0) * count).min_of(R::ONE);
    let from = R::from_f64(ALONE_FROM) + near * R::from_f64(FILM_FROM - ALONE_FROM);
    let full = R::from_f64(ALONE_FULL) + near * R::from_f64(FILM_FULL - ALONE_FULL);
    let part = ((root(dot(open, open)) * h - from) / (full - from))
        .max_of(R::ZERO)
        .min_of(R::ONE);
    let gate = part * part * (R::from_f64(3.0) - two * part) * against;
    (core::array::from_fn(|m| gate * open[m]), side)
}

/// The skin of fluid particle `i` in a run with several fluids, for the
/// surface tension: a stress tensor as xx, yy, zz, xy, yz, zx (Pa).
///
/// The surface between two fluids is a skin under the tension γ along
/// itself: the stress γ |∇C| (I − n n) with the gradient of a colour C that
/// tells the fluids apart and its direction n (continuum surface stress,
/// Lafaurie et al. 1994, J. Comput. Phys. 113; with particles Hu & Adams
/// 2006, J. Comput. Phys. 213). Its divergence is the force γ κ n of the
/// surface, without a curvature κ to compute, and as pair forces between
/// particles ([`skin_force`]) it keeps the momentum to the last bit.
///
/// Every fluid carries its share of the skin in its own particles
/// (`surface`). The vector of a particle follows the places of the
/// particles of the own fluid alone, which lie in rows at a surface under
/// tension; those of a gas beside a liquid move about.
///
/// A particle carries its stress through the pairs with the neighbours of
/// its own fluid, each with the weight w of `pull_weight`: the tension
/// through a cut across a row of particles is the stress times Σ w (r·t)² V
/// along the row. The stress is divided by that sum, taken across the
/// normal of the skin, so that a skin carries γ whatever the neighbours of
/// its particles are.
#[inline(always)]
pub fn skin<R: PairReal, const ADAPT: bool>(
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
    tension: impl Fn(usize) -> R,
) -> [R; 6] {
    let (c, _) = surface::<R, ADAPT>(i, p, s, &tension);
    let size = root(dot(c, c));
    if size == R::ZERO {
        return [R::ZERO; 6];
    }
    let row = s.row(i);
    let (xi, hi) = (s.x[i], s.h::<ADAPT>(i));
    let fluid = s.fluid[i];
    // Σ w r r V over its own fluid
    let mut sums = [R::ZERO; 6];
    for k in 0..row.liquid {
        let (j, cell) = unpack(s.list[row.first + k * row.step]);
        if s.fluid[j] != fluid {
            continue;
        }
        let (d, r2) = pair(xi, s.x[j], s.shift::<false>(cell));
        let q = reach::<R, ADAPT>(p, hi, s.h::<ADAPT>(j));
        if r2 >= q.support2 {
            continue;
        }
        let (_, _, f, _) = factors(&q, d, s.v[j][3]);
        let w = pull_weight(p, &q, f, s.v[j][3]);
        let m6 = [
            d[0] * d[0],
            d[1] * d[1],
            d[2] * d[2],
            d[0] * d[1],
            d[1] * d[2],
            d[2] * d[0],
        ];
        for m in 0..6 {
            sums[m] += w * m6[m];
        }
    }
    let inv = R::ONE / size;
    let n = [c[0] * inv, c[1] * inv, c[2] * inv];
    let two = R::from_f64(2.0);
    let nn = sums[0] * n[0] * n[0]
        + sums[1] * n[1] * n[1]
        + sums[2] * n[2] * n[2]
        + two * (sums[3] * n[0] * n[1] + sums[4] * n[1] * n[2] + sums[5] * n[2] * n[0]);
    let trace = sums[0] + sums[1] + sums[2];
    let carried = ((trace - nn) / (two - p.flat)).max_of(R::from_f64(CARRIED));
    let t = size / carried;
    [
        t * (R::ONE - n[0] * n[0]),
        t * (R::ONE - n[1] * n[1]),
        t * (R::ONE - p.flat - n[2] * n[2]),
        -t * n[0] * n[1],
        -t * n[1] * n[2],
        -t * n[2] * n[0],
    ]
}

/// The acceleration of fluid particle `i` by the surface tension in a run
/// with several fluids: that of the skins ([`skin`], whose six numbers are
/// in `film` and `curve`), −(1/ρ_i) Σ_j w (Π_i + Π_j)·r_ij over the
/// neighbours of its own fluid, the divergence of the stress in the form
/// that makes the forces of a pair equal and opposite, with the damping of
/// `SKIN_DAMPING`, and that of the walls where a surface meets them.
///
/// A skin that ends on a wall is held by it along the normal of the wall
/// only: the pair with a wall particle is that with the particle's own
/// stress on both sides, of which the part along the wall's normal stays.
/// Along itself the wall pulls the surface where it meets it with the force
/// of Young's law, γ cos θ for each length of the edge, to the side of the
/// other fluid: the density γ cos θ δ_w δ_e of the contact angle θ with the
/// distributions δ_w = 2 |Σ ∇W V| over the wall particles, across the wall,
/// and δ_e of the surface (`surface`, its part along the wall), across the
/// edge. The edge moves until the surface has the angle at which that force
/// and the pull of the skin along the wall are in balance. The particles of
/// the surface near a wall bear less of the film than those away from it, the
/// more so on a wall that the liquid does not wet, and the force is taken
/// over (1 + cos θ/π) for it (the range that holds is 45 to 120 degrees,
/// docs/requirements/step40-sph.md, findings of S12). θ is the advancing or
/// the receding angle by the motion of the particle along the
/// wall to the dry side, as in [`film`]. `wall(j, a)` gets the share of
/// every wall particle, as in [`momentum`]: it is the pull of the surface on
/// its wall.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
pub fn skin_force<R: PairReal, const ADAPT: bool>(
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
    film: &[[R; 4]],
    curve: &[[R; 2]],
    rho: R,
    tension: impl Fn(usize) -> R,
    mut wall: impl FnMut(usize, [R; 3]),
) -> [R; 3] {
    let of = |j: usize| -> Sym<R> {
        let (a, b) = (film[j], curve[j]);
        [a[0], a[1], a[2], a[3], b[0], b[1], R::ZERO]
    };
    let ti = of(i);
    let row = s.row(i);
    let (xi, hi) = (s.x[i], s.h::<ADAPT>(i));
    let fluid = s.fluid[i];
    let mut a = [R::ZERO; 3];
    for k in 0..row.liquid {
        let (j, c) = unpack(s.list[row.first + k * row.step]);
        if s.fluid[j] != fluid {
            continue;
        }
        let (d, r2) = pair(xi, s.x[j], s.shift::<false>(c));
        let q = reach::<R, ADAPT>(p, hi, s.h::<ADAPT>(j));
        if r2 >= q.support2 {
            continue;
        }
        let tj = of(j);
        let (_, _, f, gw) = factors(&q, d, s.v[j][3]);
        let w = pull_weight(p, &q, f, s.v[j][3]);
        let sum: Sym<R> = core::array::from_fn(|m| w * (ti[m] + tj[m]));
        let v = times(&sum, d);
        for m in 0..3 {
            a[m] -= v[m];
        }
        // the damping of the skin (see `SKIN_DAMPING`): a viscosity
        // µ = β √(γ ρ Δx) on the velocity of the pair along its line, in the
        // form of Monaghan & Gingold (1983, J. Comput. Phys. 52)
        if ti.iter().chain(tj.iter()).any(|v| *v != R::ZERO) {
            let dx = half_spacing::<R, ADAPT>(p, hi) + half_spacing::<R, ADAPT>(p, s.h::<ADAPT>(j));
            let mu = R::from_f64(SKIN_DAMPING) * root(tension(i) * fluid[0] * dx);
            let (vi, vj) = (s.v[i], s.v[j]);
            let vr = dot([vi[0] - vj[0], vi[1] - vj[1], vi[2] - vj[2]], d);
            let c5 = R::from_f64(5.0) - p.flat;
            let apart = r2.max_of(q.support2 * R::from_f64(0.0025));
            let damp = (c5 + c5) * mu * vr * gw / apart;
            for m in 0..3 {
                a[m] -= damp * d[m];
            }
        }
    }
    let inv = R::ONE / rho;
    for v in &mut a {
        *v *= inv;
    }
    if row.all > row.liquid && ti.iter().any(|v| *v != R::ZERO) {
        let two = R::from_f64(2.0);
        over_walls::<R, ADAPT>(i, p, s, |j, _, d| {
            let n = s.wn[j];
            let n = [n[0], n[1], n[2]];
            let q = reach::<R, ADAPT>(p, hi, s.wh::<ADAPT>(j));
            let (_, _, f, _) = factors(&q, d, s.wx[j][3]);
            let w = pull_weight(p, &q, f, s.wx[j][3]);
            let hold = -two * w * inv * dot(times(&ti, d), n);
            let share = [hold * n[0], hold * n[1], hold * n[2]];
            for m in 0..3 {
                a[m] += share[m];
            }
            wall(j, share);
        });
    }
    if row.all > row.liquid
        && let Some(e) = edge::<R, ADAPT>(i, p, s)
    {
        // Young's force where the surface meets the wall
        let (c, side) = surface::<R, ADAPT>(i, p, s, &tension);
        let up = dot(c, e.up);
        let dry: [R; 3] = core::array::from_fn(|m| c[m] - up * e.up[m]);
        let d2 = dot(dry, dry);
        let mut whole = R::ZERO;
        let mut to = [R::ZERO; 3];
        over_walls::<R, ADAPT>(i, p, s, |_, gw, d| {
            whole += gw;
            for m in 0..3 {
                to[m] -= gw * d[m];
            }
        });
        if d2 > R::from_f64(1e-30) {
            let two = R::from_f64(2.0);
            let unit = d2.rsqrt();
            // the speed of the particle along the wall to the dry side
            let mut u = R::ZERO;
            for m in 0..3 {
                u += (s.v[i][m] - e.velocity[m]) * dry[m] * unit;
            }
            let near = two * half_spacing::<R, ADAPT>(p, hi);
            let gamma = root(d2) * half_spacing::<R, ADAPT>(p, hi);
            let slow2 =
                R::from_f64(EDGE_SPEED * EDGE_SPEED) * tension(i).max_of(gamma) / (fluid[0] * near);
            let cos = (e.cos - e.spread * u * (u * u + slow2).max_of(R::from_f64(1e-30)).rsqrt())
                .max_of(-R::ONE)
                .min_of(R::ONE);
            // near the wall the liquid bears ¾ (1 + cos θ/π) of the film of
            // a whole surface (the kernel integrals of the wedge, as in
            // [`film_force`]), so the pull of this sum is weaker on a wall
            // that the liquid does not wet. Only the part that depends on the
            // angle is taken out: with the ¾ taken out as well, a liquid
            // that wets its wall spreads far too far (the pressure at the
            // line pulls in the same direction)
            let angle = R::ONE + cos * R::from_f64(core::f64::consts::FRAC_1_PI);
            let young = side * cos / angle * two * root(dot(to, to)) * inv;
            for m in 0..3 {
                a[m] += young * dry[m];
            }
            over_walls::<R, ADAPT>(i, p, s, |j, gw, _| {
                let part = young * gw / whole;
                wall(j, core::array::from_fn(|m| part * dry[m]));
            });
        }
        // the part of the force into the wall fades as the particle comes
        // down to the face of the wall (as in [`film_force`]): the wall
        // takes it
        let half = half_spacing::<R, ADAPT>(p, hi);
        let touch = (R::ONE - e.height / half).max_of(R::ZERO);
        let into = touch * dot(a, e.up).min_of(R::ZERO);
        if into < R::ZERO {
            over_walls::<R, ADAPT>(i, p, s, |j, gw, _| {
                let part = -into * gw / whole;
                wall(j, [part * e.up[0], part * e.up[1], part * e.up[2]]);
            });
            for m in 0..3 {
                a[m] -= into * e.up[m];
            }
        }
    }
    a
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
    lift: R,
    wall: impl FnMut(usize, Share<R>),
) -> [R; 3] {
    macro_rules! go {
        ($a:literal, $b:literal, $c:literal) => {
            if s.fluid.is_empty() {
                momentum::<R, $a, LANED, $b, $c, false>(i, p, s, rho, surface, drift, lift, wall)
            } else {
                momentum::<R, $a, LANED, $b, $c, true>(i, p, s, rho, surface, drift, lift, wall)
            }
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

/// [`strain`] in the form that the view asks for, with the share of the
/// gradients as the last number.
#[inline(always)]
pub fn strain_share<R: PairReal, const LANED: bool>(
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
) -> [[R; 4]; 2] {
    match (!s.h.is_empty(), !s.fluid.is_empty()) {
        (false, false) => strain::<R, LANED, false, false>(i, p, s),
        (true, false) => strain::<R, LANED, true, false>(i, p, s),
        (false, true) => strain::<R, LANED, false, true>(i, p, s),
        (true, true) => strain::<R, LANED, true, true>(i, p, s),
    }
}

/// [`strain_share`] without the share.
#[inline(always)]
pub fn strain_rate<R: PairReal, const LANED: bool>(
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
) -> [[R; 4]; 2] {
    let mut out = strain_share::<R, LANED>(i, p, s);
    out[1][3] = R::ZERO;
    out
}

/// 2 (d + 2) times the viscosity between two particles: the harmonic mean
/// of the two, because the stress between them is one.
#[inline(always)]
fn between<R: Real>(p: &Params<R>, a: R, b: R) -> R {
    let two = R::from_f64(2.0);
    two * (R::from_f64(5.0) - p.flat) * two * a * b / (a + b).max_of(R::from_f64(1e-30))
}

/// The friction along the pairs on liquid particle `i`, less its sign:
/// Σ_j κ_ij e (e·(v_i − v_j)) with κ_ij = 2 (d + 2) μ_ij V_i V_j G
/// (1 − r/2h)³, the force of Monaghan & Gingold (1983) with a viscosity of
/// every particle, `fluid[i][1]`. The pairs give a symmetric matrix that is
/// never negative: what an implicit step needs. A wall particle stands still
/// and has the velocity of the straight profile through the wall. `wall(j,
/// f)` gets the share of every wall particle.
#[inline(always)]
pub fn friction<R: PairReal, const LANED: bool, const ADAPT: bool>(
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
    mut wall: impl FnMut(usize, [R; 3]),
) -> [R; 3] {
    let (own, mine) = (s.fluid[i][1], s.v[i][3]);
    let row = s.row(i);
    let mut out = over_liquid::<R, 3, LANED, false, ADAPT, true>(
        i,
        p,
        s,
        row,
        |k, d, dv, _, volume, _, other| {
            let (_, ir, _, gw) = factors(k, d, volume);
            let f = between(p, own, other[1]) * mine * gw * dot(dv, d) * ir * ir;
            [f * d[0], f * d[1], f * d[2]]
        },
    );
    if p.no_slip == 0 {
        return out;
    }
    let (xi, vi) = (s.x[i], s.v[i]);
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
        let (_, ir, _, gw) = factors(&q, d, xj[3]);
        let f = between(p, own, own) * mine * gw * stretch(nearest, d, s.wn[j]) * ir * ir;
        let f = f * dot([vi[0], vi[1], vi[2]], d);
        let a = [f * d[0], f * d[1], f * d[2]];
        for m in 0..3 {
            out[m] += a[m];
        }
        wall(j, a);
    }
    out
}

/// f d d as xx, yy, zz, xy, yz, zx.
#[inline(always)]
fn square<R: Real>(f: R, d: [R; 3]) -> [R; 6] {
    let g = [f * d[0], f * d[1], f * d[2]];
    [
        g[0] * d[0],
        g[1] * d[1],
        g[2] * d[2],
        g[0] * d[1],
        g[1] * d[2],
        g[2] * d[0],
    ]
}

/// The block of particle `i` on the diagonal of the matrix of [`friction`]
/// as xx, yy, zz, xy, yz, zx.
#[inline(always)]
pub fn friction_block<R: PairReal, const LANED: bool, const ADAPT: bool>(
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
) -> [R; 6] {
    let (own, mine) = (s.fluid[i][1], s.v[i][3]);
    let row = s.row(i);
    let mut out = over_liquid::<R, 6, LANED, false, ADAPT, true>(
        i,
        p,
        s,
        row,
        |k, d, _, _, volume, _, other| {
            let (_, ir, _, gw) = factors(k, d, volume);
            square(between(p, own, other[1]) * mine * gw * ir * ir, d)
        },
    );
    if p.no_slip == 0 {
        return out;
    }
    let xi = s.x[i];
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
        let (_, ir, _, gw) = factors(&q, d, xj[3]);
        let f = between(p, own, own) * mine * gw * stretch(nearest, d, s.wn[j]) * ir * ir;
        let b = square(f, d);
        for m in 0..6 {
            out[m] += b[m];
        }
    }
    out
}

/// The heat of liquid particle `i`: what the other particles conduct into it
/// (W), the change of its temperature because its shifting `drift` carries it
/// through the gradient (K/s), and Σ_j V_j ∇W_ij over all neighbours (1/m),
/// which points into the liquid at a surface and is zero inside. The
/// velocities of the view are (T, 0, 0) and the second number of a fluid is
/// its conductivity. The conduction is that of Cleary & Monaghan (1999, J.
/// Comput. Phys. 148), with the harmonic mean of two conductivities, and keeps
/// the heat. `wall(j, a, d)` gets the share `a` of wall particle `j` in the
/// area of the wall at the particle (m²; their sum over all particles at a
/// flat wall is its area) and the distance `d` of the particle from the
/// surface: a · k (T_w − T_i)/d is the same exchange with a wall particle
/// that has the temperature of the straight profile through the surface.
#[inline(always)]
pub fn heat<R: PairReal, const LANED: bool>(
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
    drift: [R; 3],
    mut wall: impl FnMut(usize, R, R),
) -> [R; 5] {
    let (own, mine) = (s.fluid[i][1], s.v[i][3]);
    let row = s.row(i);
    let two = R::from_f64(2.0);
    let mut out = over_liquid::<R, 5, LANED, false, false, true>(
        i,
        p,
        s,
        row,
        |k, d, dt, _, volume, _, other| {
            let (_, _, _, gw) = factors(k, d, volume);
            let b = other[1];
            let mean = two * own * b / (own + b).max_of(R::from_f64(1e-30));
            [
                -(two * mean * mine * gw * dt[0]),
                gw * dot(drift, d) * dt[0],
                -gw * d[0],
                -gw * d[1],
                -gw * d[2],
            ]
        },
    );
    let (xi, hi) = (s.x[i], s.h::<false>(i));
    for k in row.liquid..row.all {
        let (j, c) = unpack(s.list[row.first + k * row.step]);
        let (xj, n) = (s.wx[j], s.wn[j]);
        let (d, r2) = pair(xi, xj, s.shift::<LANED>(c));
        let q = reach::<R, false>(p, hi, s.wh::<false>(j));
        if r2 >= q.support2 {
            continue;
        }
        let (_, _, _, gw) = factors(&q, d, xj[3]);
        for m in 0..3 {
            out[2 + m] -= gw * d[m];
        }
        let away = (dot(d, [n[0], n[1], n[2]]) - n[3]).max_of(p.half_spacing);
        wall(j, two * mine * gw * (away + n[3]), away);
    }
    out
}

/// The shear rate √(2 D:D) of the rate of strain D of a particle, as
/// [`strain`] gives it.
#[inline(always)]
pub fn shear_rate<R: PairReal>(s: &[[R; 4]; 2]) -> R {
    let (a, b) = (s[0], s[1]);
    let two = R::from_f64(2.0);
    let normal = a[0] * a[0] + a[1] * a[1] + a[2] * a[2];
    let shear = a[3] * a[3] + b[0] * b[0] + b[1] * b[1];
    root(two * normal + two * two * shear)
}

/// How much of the viscosity the force along the pairs leaves out, as a
/// number below zero (see `Sym`). It damps what the velocity differs from
/// its gradients, and there a small change of the shear rate changes the
/// stress of a law by the viscosity `tangent` = dτ/dγ̇ only. With the whole
/// τ/γ̇ of a paste that yields it would add to the yield stress. Where the
/// gradients fade (`share` below 1) that force stands for them and keeps the
/// viscosity.
#[inline(always)]
pub fn excess_force<R: Real>(viscosity: R, tangent: R, share: R) -> R {
    let part = (tangent / viscosity.max_of(R::from_f64(1e-30)))
        .max_of(R::ZERO)
        .min_of(R::ONE);
    share * (part - R::ONE)
}

/// The solution of (m I + B) x = r with the block B of [`friction_block`].
#[inline(always)]
pub fn block_solve(m: f64, b: &[f64; 6], r: [f64; 3]) -> [f64; 3] {
    let (xx, yy, zz) = (m + b[0], m + b[1], m + b[2]);
    let (xy, yz, zx) = (b[3], b[4], b[5]);
    let c = [
        yy * zz - yz * yz,
        zx * yz - xy * zz,
        xy * yz - zx * yy,
        xx * zz - zx * zx,
        xy * zx - xx * yz,
        xx * yy - xy * xy,
    ];
    let f = 1.0 / (xx * c[0] + xy * c[1] + zx * c[2]);
    [
        f * (c[0] * r[0] + c[1] * r[1] + c[2] * r[2]),
        f * (c[1] * r[0] + c[3] * r[1] + c[4] * r[2]),
        f * (c[2] * r[0] + c[4] * r[1] + c[5] * r[2]),
    ]
}

/// [`film`] in the form that the view asks for.
#[inline(always)]
pub fn film_of<R: PairReal>(
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
    tension: impl Fn(usize) -> R,
) -> [R; 4] {
    match (!s.h.is_empty(), !s.fluid.is_empty()) {
        (false, false) => film::<R, false, false>(i, p, s, tension),
        (true, false) => film::<R, true, false>(i, p, s, tension),
        (false, true) => film::<R, false, true>(i, p, s, tension),
        (true, true) => film::<R, true, true>(i, p, s, tension),
    }
}

/// [`film_curve`] in the form that the view asks for.
#[inline(always)]
pub fn film_bend<R: PairReal>(
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
    film: &[[R; 4]],
    tension: impl Fn(usize) -> R,
) -> [R; 2] {
    match (!s.h.is_empty(), !s.fluid.is_empty()) {
        (false, false) => film_curve::<R, false, false>(i, p, s, film, tension),
        (true, false) => film_curve::<R, true, false>(i, p, s, film, tension),
        (false, true) => film_curve::<R, false, true>(i, p, s, film, tension),
        (true, true) => film_curve::<R, true, true>(i, p, s, film, tension),
    }
}

/// [`film_force`] in the form that the view asks for.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
pub fn film_pull<R: PairReal>(
    i: usize,
    p: &Params<R>,
    s: &View<'_, R>,
    film: &[[R; 4]],
    curve: &[[R; 2]],
    rho: R,
    tension: impl Fn(usize) -> R,
    wall: impl FnMut(usize, [R; 3]),
) -> [R; 3] {
    match (!s.h.is_empty(), !s.fluid.is_empty()) {
        (false, false) => film_force::<R, false, false>(i, p, s, film, curve, rho, tension, wall),
        (true, false) => film_force::<R, true, false>(i, p, s, film, curve, rho, tension, wall),
        (false, true) => film_force::<R, false, true>(i, p, s, film, curve, rho, tension, wall),
        (true, true) => film_force::<R, true, true>(i, p, s, film, curve, rho, tension, wall),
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
    macro_rules! go {
        ($a:literal, $b:literal, $c:literal) => {
            if s.fluid.is_empty() {
                density::<R, $a, $b, LANED, $c, false>(i, p, s, rho)
            } else {
                density::<R, $a, $b, LANED, $c, true>(i, p, s, rho)
            }
        };
    }
    match (riemann, shift, !s.h.is_empty()) {
        (true, true, false) => go!(true, true, false),
        (true, false, false) => go!(true, false, false),
        (false, true, false) => go!(false, true, false),
        (false, false, false) => go!(false, false, false),
        (true, true, true) => go!(true, true, true),
        (true, false, true) => go!(true, false, true),
        (false, true, true) => go!(false, true, true),
        (false, false, true) => go!(false, false, true),
    }
}

#[cfg(test)]
mod tests {
    extern crate std;
    use super::*;
    use std::vec;
    use std::vec::Vec;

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
            rules: RULES,
            viscosity2: 0.08,
            flat: 0.0,
            grad_unit: 5.0 / 0.8_f64.powi(5),
            wall_law: 0.0,
            eddy: 0.0,
            reference: 0.0,
            heft: 1.0,
            datum: 0.0,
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
                fluid: &[],
                shift: &[[0.0; 4]; 27],
                size: 0.0,
                stride: 0,
            };
            let on = f64::from(u8::from(n > 1));
            let of = |m: usize, n: usize| on * 0.5 * (a[m][n] + a[n][m]);
            let s = [
                strain::<f64, false, false, false>(0, &p, &view),
                strain::<f64, true, false, false>(0, &p, &view),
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
            rules: RULES,
            viscosity2: 0.1,
            flat: 0.0,
            grad_unit: 3.0 / 0.8_f64.powi(5),
            wall_law: 0.0,
            eddy: 0.0,
            reference: 0.0,
            heft: 1.0,
            datum: 0.0,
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
            fluid: &[],
            shift: &[[0.0; 4]; 27],
            size: 0.0,
            stride: 0,
        };
        let close = |a: f64, b: f64| assert!((a - b).abs() < 1e-11 * (1.0 + a.abs()), "{a} {b}");
        let d = [0.1, 0.2, -0.3];
        let q = &p;
        let force = |a: &View<'_, f64>| {
            [
                momentum::<f64, true, false, false, true, false>(
                    0,
                    q,
                    a,
                    1.2,
                    false,
                    d,
                    0.0,
                    |_, _| {},
                ),
                momentum::<f64, true, true, false, true, false>(
                    0,
                    q,
                    a,
                    1.2,
                    false,
                    d,
                    0.0,
                    |_, _| {},
                ),
            ]
        };
        let a = momentum::<f64, true, false, false, false, false>(
            0,
            q,
            &of(&[]),
            1.2,
            false,
            d,
            0.0,
            |_, _| {},
        );
        let b = momentum::<f64, true, true, false, false, false>(
            0,
            q,
            &of(&[]),
            1.2,
            false,
            d,
            0.0,
            |_, _| {},
        );
        let [c, e] = force(&of(&same));
        let [f, g] = force(&of(&own));
        for m in 0..3 {
            close(a[m], b[m]);
            close(a[m], c[m]);
            close(a[m], e[m]);
            close(f[m], g[m]);
        }
        assert!(a[0] != 0.0 && (a[0] - f[0]).abs() > 1e-3);
        let a = density::<f64, false, true, false, false, false>(0, q, &of(&[]), 1.2);
        let b = density::<f64, false, true, true, false, false>(0, q, &of(&[]), 1.2);
        let c = density::<f64, false, true, true, true, false>(0, q, &of(&same), 1.2);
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
            rules: RULES,
            viscosity2: 0.1,
            flat: 0.0,
            grad_unit: 66.8,
            wall_law: 0.0,
            eddy: 0.0,
            reference: 0.0,
            heft: 1.0,
            datum: 0.0,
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
            fluid: &[],
            shift: &[[0.0; 4]; 27],
            size: 0.0,
            stride: 0,
        };
        let f = [0, 1].map(|i| {
            momentum::<f64, true, true, true, true, false>(
                i,
                &p,
                &view,
                rho[i],
                true,
                [0.0; 3],
                0.0,
                |_, _| {},
            )
            .map(|a| a * rho[i] * v[i][3])
        });
        for m in 0..3 {
            assert!(f[0][m] != 0.0 && (f[0][m] + f[1][m]).abs() < 1e-12, "{f:?}");
        }
    }

    /// A flat free surface of a lattice: the films point along its normal
    /// and add up to the surface tension over the depth, there is none
    /// deep in the liquid, the surface has no curvature and no particle a
    /// force.
    #[test]
    fn a_flat_surface_has_films_and_no_force() {
        let h = 1.45;
        let grad = 35.0 / (4.0 * core::f64::consts::PI * h * h * h * h);
        let p = Params {
            inv_support: 0.5 / h,
            support2: 4.0 * h * h,
            grad,
            rho0: 1.0,
            c0: 10.0,
            shear: 0.0,
            g: [0.0; 3],
            limiter: 3.0,
            delta: 0.1,
            alpha: 0.02,
            half_spacing: 0.5,
            surface: 1.5,
            inv_w_spacing: 1.0,
            no_slip: 0,
            rules: RULES,
            viscosity2: 0.0,
            flat: 1.0,
            grad_unit: grad * (2.0 * h).powi(4),
            wall_law: 0.0,
            eddy: 0.0,
            reference: 0.0,
            heft: 1.0,
            datum: 0.0,
        };
        // 17 columns of 12 particles below y = 0
        let (columns, rows) = (17, 12);
        let x: Vec<[f64; 4]> = (0..columns * rows)
            .map(|k| [(k / rows) as f64, -0.5 - (k % rows) as f64, 0.0, 0.0])
            .collect();
        let v = vec![[0.0, 0.0, 0.0, 1.0]; x.len()];
        let (mut ptr, mut list) = (vec![0u32], Vec::new());
        for (i, a) in x.iter().enumerate() {
            for (j, b) in x.iter().enumerate() {
                if i != j && (a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) < p.support2 {
                    list.push(pack(j as u32, 13));
                }
            }
            // (no walls)
            ptr.extend([list.len() as u32; 2]);
        }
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
            fluid: &[],
            shift: &[[0.0; 4]; 27],
            size: 0.0,
            stride: 0,
        };
        let tension = 0.07;
        let films: Vec<[f64; 4]> = (0..x.len())
            .map(|i| film_of::<f64>(i, &p, &view, |_| tension))
            .collect();
        let curves: Vec<[f64; 2]> = (0..x.len())
            .map(|i| film_bend::<f64>(i, &p, &view, &films, |_| tension))
            .collect();
        // the upper half of the column in the middle, from the surface down
        let mut sum = 0.0;
        for row in 0..rows / 2 {
            let i = (columns / 2) * rows + row;
            let c = films[i];
            sum += c[1];
            assert!(c[0].abs() < 1e-12 && c[1] >= 0.0, "row {row}: {c:?}");
            assert!(curves[i][0].abs() < 1e-9, "row {row}: {:?}", curves[i]);
            let a = film_pull::<f64>(i, &p, &view, &films, &curves, 1.0, |_| tension, |_, _| {});
            assert!(a.iter().all(|a| a.abs() < 1e-9), "row {row}: {a:?}");
            match row {
                // the first row is the surface, with a curvature that counts
                0 => assert!(c[3] == 1.0 && curves[i][1] > 0.0, "{c:?} {:?}", curves[i]),
                // beyond the kernel from the surface there is no film
                3.. => assert!(c == [0.0; 4], "row {row}: {c:?}"),
                _ => {}
            }
        }
        // (with the tension 1 the films are twice the gradient of the
        // colour, which falls from a half at the surface to nothing)
        assert!((sum / tension - 1.0).abs() < 0.1, "{}", sum / tension);
    }

    /// Two particles of two fluids push each other with equal and opposite
    /// forces; with one fluid for both, the sums are those without `MULTI`.
    #[test]
    fn a_pair_of_two_fluids_keeps_the_momentum() {
        let p = Params {
            inv_support: 0.5,
            support2: 4.0,
            grad: 0.7,
            rho0: 1.0,
            c0: 10.0,
            shear: 0.5,
            g: [0.0, -9.81, 0.0],
            limiter: 3.0,
            delta: 0.1,
            alpha: 0.02,
            half_spacing: 0.1,
            surface: 2.0,
            inv_w_spacing: 1.3,
            no_slip: 0,
            rules: RULES,
            viscosity2: 0.1,
            flat: 0.0,
            grad_unit: 66.8,
            wall_law: 0.0,
            eddy: 0.0,
            reference: 0.0,
            heft: 1.0,
            datum: 0.0,
        };
        let x = [[0.0, 0.1, 0.0, 3.0], [0.4, -0.2, 0.3, 5.0]];
        let v = [[1.0, 0.0, 0.2, 0.5], [-1.0, 0.3, 0.0, 0.1]];
        let strain = [[0.1, 0.2, 0.3, 0.4]; 4];
        let (ptr, list, shift) = ([0, 1, 1, 2, 2], [pack(1, 13), pack(0, 13)], [[0.0; 4]; 27]);
        let of = |fluid| View {
            x: &x,
            v: &v,
            wx: &[],
            wv: &[],
            wn: &[],
            wa: &[],
            ws: &[],
            strain: &strain,
            ptr: &ptr,
            list: &list,
            h: &[],
            wh: &[],
            fluid,
            shift: &shift,
            size: 0.0,
            stride: 0,
        };
        // a liquid and a gas: mass times acceleration
        let two = [[1.0, 0.05], [0.002, 0.001]];
        let rho = [1.1, 0.0019];
        for stress in [false, true] {
            let view = of(&two);
            let f = [0, 1].map(|i| {
                let d = [0.0; 3];
                let a = if stress {
                    momentum::<f64, true, false, true, false, true>(
                        i,
                        &p,
                        &view,
                        rho[i],
                        true,
                        d,
                        0.0,
                        |_, _| {},
                    )
                } else {
                    momentum::<f64, false, true, false, false, true>(
                        i,
                        &p,
                        &view,
                        rho[i],
                        true,
                        d,
                        0.0,
                        |_, _| {},
                    )
                };
                a.map(|a| a * rho[i] * v[i][3])
            });
            for m in 0..3 {
                assert!(f[0][m] != 0.0 && (f[0][m] + f[1][m]).abs() < 1e-12, "{f:?}");
            }
        }
        // the gas hardly counts around the liquid, the liquid fully around the gas
        let seen = [0, 1]
            .map(|i| density::<f64, true, true, false, false, true>(i, &p, &of(&two), rho[i]));
        let all = density::<f64, true, true, false, false, false>(0, &p, &of(&[]), rho[0]);
        assert!((seen[0].div_r - 0.002 / 0.998 * all.div_r).abs() < 1e-12 * all.div_r);
        assert!((seen[0].bare - all.div_r).abs() < 1e-12 * all.div_r);
        assert!((seen[1].div_r - all.div_r * v[0][3] / v[1][3]).abs() < 1e-12 * all.div_r);
        // one fluid for both
        let same = [[1.0, 0.05]; 2];
        let close = |a: f64, b: f64| assert!((a - b).abs() < 1e-12 * (1.0 + a.abs()), "{a} {b}");
        for i in 0..2 {
            let d = [0.1, 0.2, -0.3];
            let (a, b) = (of(&same), of(&[]));
            let f = momentum::<f64, true, false, true, false, true>(
                i,
                &p,
                &a,
                1.2,
                false,
                d,
                0.0,
                |_, _| {},
            );
            let g = momentum::<f64, true, false, true, false, false>(
                i,
                &p,
                &b,
                1.2,
                false,
                d,
                0.0,
                |_, _| {},
            );
            let h = momentum::<f64, false, true, false, false, true>(
                i,
                &p,
                &a,
                1.2,
                false,
                d,
                0.0,
                |_, _| {},
            );
            let k = momentum::<f64, false, true, false, false, false>(
                i,
                &p,
                &b,
                1.2,
                false,
                d,
                0.0,
                |_, _| {},
            );
            for m in 0..3 {
                close(f[m], g[m]);
                close(h[m], k[m]);
            }
            for riemann in [false, true] {
                let (q, r) = if riemann {
                    (
                        density::<f64, true, true, false, false, true>(i, &p, &a, 1.2),
                        density::<f64, true, true, false, false, false>(i, &p, &b, 1.2),
                    )
                } else {
                    (
                        density::<f64, false, true, true, false, true>(i, &p, &a, 1.2),
                        density::<f64, false, true, true, false, false>(i, &p, &b, 1.2),
                    )
                };
                close(q.rate, r.rate);
                close(q.div_r, r.div_r);
                for m in 0..3 {
                    close(q.drift[m], r.drift[m]);
                }
            }
            let (q, r) = (
                super::strain::<f64, false, false, true>(i, &p, &a),
                super::strain::<f64, false, false, false>(i, &p, &b),
            );
            for m in 0..8 {
                close(q[m / 4][m % 4], r[m / 4][m % 4]);
            }
        }
        // a thin fluid beside a thick one: the constants of its own
        let q = own_params(&p, [0.002, 0.001]);
        close(q.rho0, 0.002);
        close(q.shear, 0.01);
        close(q.viscosity2, 0.002);
        // over a reference density every fluid has its weight less that of
        // the reference, and the reference bears on a wall with its weight
        // below the datum; without one nothing is taken off
        let g = [0.0, -9.81, 0.0];
        let at = [3.0, 0.5, 1.0];
        assert_eq!(q.heft, 1.0);
        assert_eq!(heft_of(&p, &of(&two), 1), 1.0);
        assert_eq!(reference_pressure(&p, g, at), 0.0);
        let over = Params {
            reference: 0.002,
            heft: 0.998,
            datum: 1.0,
            ..p
        };
        close(own_params(&over, [0.002, 0.001]).heft, 0.0);
        close(heft_of(&over, &of(&two), 0), 0.998);
        close(heft_of(&over, &of(&two), 1), 0.0);
        close(heft_of(&over, &of(&[]), 1), 0.998);
        close(
            reference_pressure(&over, g, at),
            0.002 * (-9.81 * 0.5 - 1.0),
        );
        // the pair forces of two fluids stay equal and opposite
        let view = of(&two);
        let f = [0, 1].map(|i| {
            momentum::<f64, false, true, false, false, true>(
                i,
                &over,
                &view,
                rho[i],
                true,
                [0.0; 3],
                0.3,
                |_, _| {},
            )
            .map(|a| a * rho[i] * v[i][3])
        });
        for m in 0..3 {
            assert!(f[0][m] != 0.0 && (f[0][m] + f[1][m]).abs() < 1e-12, "{f:?}");
        }
    }

    /// Water (fluid 0) as a half disc of radius 6 on the floor y = 0 in a gas
    /// (fluid 1), particles of spacing 1 a little off their places, with the
    /// floor's particles below, all of the contact cosine `cos`: of every
    /// particle its mass times the acceleration by the surface tension, and
    /// the sum of what it puts on the floor.
    fn drop_on_a_floor(cos: f64, floor: bool) -> (Vec<[f64; 4]>, Vec<[[f64; 3]; 2]>) {
        let h = 1.3;
        let grad = 35.0 / (4.0 * core::f64::consts::PI * h * h * h * h);
        let p = Params {
            inv_support: 0.5 / h,
            support2: 4.0 * h * h,
            grad,
            rho0: 1.0,
            c0: 10.0,
            shear: 0.0,
            g: [0.0; 3],
            limiter: 3.0,
            delta: 0.1,
            alpha: 0.02,
            half_spacing: 0.5,
            surface: 1.5,
            inv_w_spacing: 1.0,
            no_slip: 0,
            rules: RULES,
            viscosity2: 0.0,
            flat: 1.0,
            grad_unit: grad * (2.0 * h).powi(4),
            wall_law: 0.0,
            eddy: 0.0,
            reference: 0.0,
            heft: 1.0,
            datum: 0.0,
        };
        let off = |k: usize, m: f64| 0.15 * (12.9898 * k as f64 + m).sin();
        let x: Vec<[f64; 4]> = (0..30 * 14)
            .map(|k| {
                let (i, j) = (k % 30, k / 30);
                let at = [i as f64 - 14.5 + off(k, 0.0), j as f64 + 0.5 + off(k, 1.0)];
                [at[0], at[1], 0.0, 0.0]
            })
            .collect();
        // (the velocities: none, and the volume of every particle)
        let v: Vec<[f64; 4]> = vec![[0.0, 0.0, 0.0, 1.0]; x.len()];
        let water = |a: &[f64; 4]| a[0] * a[0] + a[1] * a[1] < 36.0;
        let fluid: Vec<[f64; 2]> = (x.iter())
            .map(|a| [if water(a) { 1.0 } else { 0.0012 }, 0.0])
            .collect();
        let wx: Vec<[f64; 4]> = (0..36 * 3)
            .map(|k| [(k % 36) as f64 - 17.5, -0.5 - (k / 36) as f64, 0.0, 1.0])
            .collect();
        let wv = vec![[0.0, 0.0, 0.0, cos]; wx.len()];
        let wa = vec![[0.0; 4]; wx.len()];
        let wn = vec![[0.0, 1.0, 0.0, 0.0]; wx.len()];
        let near =
            |a: &[f64; 4], b: &[f64; 4]| (a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) < p.support2;
        let (mut ptr, mut list) = (vec![0u32], Vec::new());
        for (i, a) in x.iter().enumerate() {
            for (j, b) in x.iter().enumerate() {
                if i != j && near(a, b) {
                    list.push(pack(j as u32, 13));
                }
            }
            ptr.push(list.len() as u32);
            for (j, b) in wx.iter().enumerate() {
                if floor && near(a, b) {
                    list.push(pack(j as u32, 13));
                }
            }
            ptr.push(list.len() as u32);
        }
        let view = View {
            x: &x,
            v: &v,
            wx: &wx,
            wv: &wv,
            wn: &wn,
            wa: &wa,
            ws: &[],
            strain: &[],
            ptr: &ptr,
            list: &list,
            h: &[],
            wh: &[],
            fluid: &fluid,
            shift: &[[0.0; 4]; 27],
            size: 0.0,
            stride: 0,
        };
        let tension = |i: usize| if water(&x[i]) { 0.07 } else { 0.0 };
        let films: Vec<[f64; 4]> = (0..x.len())
            .map(|i| film_of::<f64>(i, &p, &view, tension))
            .collect();
        let curves: Vec<[f64; 2]> = (0..x.len())
            .map(|i| film_bend::<f64>(i, &p, &view, &films, tension))
            .collect();
        let forces = (0..x.len())
            .map(|i| {
                let (rho, mut floor) = (fluid[i][0], [0.0; 3]);
                let a = film_pull::<f64>(i, &p, &view, &films, &curves, rho, tension, |_, s| {
                    for m in 0..3 {
                        floor[m] += s[m];
                    }
                });
                [a.map(|a| a * rho), floor.map(|a| a * rho)]
            })
            .collect();
        (x, forces)
    }

    #[test]
    fn a_skin_keeps_the_momentum_and_a_wall_takes_its_share() {
        let sum = |f: &[[[f64; 3]; 2]], k: usize, m: usize| f.iter().map(|f| f[k][m]).sum::<f64>();
        let size =
            |f: &[[[f64; 3]; 2]]| f.iter().map(|f| f[0][0].abs() + f[0][1].abs()).sum::<f64>();
        // the surface between the two fluids alone
        let (_, free) = drop_on_a_floor(0.5, false);
        assert!(size(&free) > 0.1, "{}", size(&free));
        for m in 0..3 {
            assert!(
                sum(&free, 0, m).abs() < 1e-12 * size(&free),
                "{}",
                sum(&free, 0, m)
            );
        }
        // on a floor: the particles together get what the floor gives
        let mut outward = [0.0; 2];
        for (k, cos) in [0.5, -0.5].into_iter().enumerate() {
            let (x, f) = drop_on_a_floor(cos, true);
            assert!(f.iter().any(|f| f[1][0] != 0.0), "no force of the floor");
            for m in 0..3 {
                let off = sum(&f, 0, m) - sum(&f, 1, m);
                assert!(off.abs() < 1e-12 * size(&f), "cos {cos}, {m}: {off}");
            }
            // the force to the right on the right edge of the drop
            outward[k] = (x.iter().zip(&f))
                .filter(|(a, _)| a[0] > 3.0 && a[1] < 2.0)
                .map(|(_, f)| f[0][0])
                .sum();
        }
        // a wetting floor pulls the edge out, one that is not wetted holds it
        assert!(outward[0] > outward[1], "{outward:?}");
    }

    #[test]
    fn a_passing_wall_does_not_damp() {
        let h = 1.3;
        let grad = 35.0 / (4.0 * core::f64::consts::PI * h * h * h * h);
        let p = Params {
            inv_support: 0.5 / h,
            support2: 4.0 * h * h,
            grad,
            rho0: 1.0,
            c0: 10.0,
            shear: 0.0,
            g: [0.0; 3],
            limiter: 3.0,
            delta: 0.1,
            alpha: 0.02,
            half_spacing: 0.5,
            surface: 1.5,
            inv_w_spacing: 1.0,
            no_slip: 0,
            rules: RULES,
            viscosity2: 0.0,
            flat: 1.0,
            grad_unit: grad * (2.0 * h).powi(4),
            wall_law: 0.0,
            eddy: 0.0,
            reference: 0.0,
            heft: 1.0,
            datum: 0.0,
        };
        // the flank of a tooth, below a particle and at `at` beside it, that
        // moves to the right: the acceleration
        let flank = |at: f64, speed: f64| {
            let (x, v) = ([[0.0; 4]], [[0.0, 0.0, 0.0, 1.0]]);
            let wx: [[f64; 4]; 3] = core::array::from_fn(|k| [at, -0.5 - k as f64, 0.0, 1.0]);
            let list = [pack(0, 13), pack(1, 13), pack(2, 13)];
            let view = View {
                x: &x,
                v: &v,
                wx: &wx,
                wv: &[[speed, 0.0, 0.0, 0.0]; 3],
                wn: &[[1.0, 0.0, 0.0, 0.0]; 3],
                wa: &[[0.0; 4]; 3],
                ws: &[],
                strain: &[],
                ptr: &[0, 0, 3],
                list: &list,
                h: &[],
                wh: &[],
                fluid: &[],
                shift: &[[0.0; 4]; 27],
                size: 0.0,
                stride: 0,
            };
            let a =
                acceleration::<f64, false>(true, 0, &p, &view, 1.0, true, [0.0; 3], 0.0, |_, _| {});
            dot(a, a).sqrt()
        };
        // one that comes nearer slowly damps; two hundred times as fast the
        // damping would be 40,000 times as strong, and is less than the slow
        // one. What leaves is not pulled at
        let (slow, fast) = (flank(-1.0, 0.01), flank(-1.0, 2.0));
        assert!(slow > 0.0 && fast < slow, "{slow} {fast}");
        assert!(flank(1.0, 0.01) < 1e-9 && flank(1.0, 2.0) < 1e-9);
    }

    #[test]
    fn a_wall_that_slides_fast_holds_the_liquid() {
        // the half space below a flat wall, filled with one row of liquid: a
        // free surface beside a wall at rest, one that is slow and one that
        // comes nearer, none beside a wall that slides fast along itself
        let h = 1.3;
        let grad = 35.0 / (4.0 * core::f64::consts::PI * h * h * h * h);
        let p = Params {
            inv_support: 0.5 / h,
            support2: 4.0 * h * h,
            grad,
            rho0: 1.0,
            c0: 10.0,
            shear: 0.0,
            g: [0.0; 3],
            limiter: 3.0,
            delta: 0.1,
            alpha: 0.02,
            half_spacing: 0.5,
            surface: 1.5,
            inv_w_spacing: 1.0,
            no_slip: 0,
            rules: RULES,
            viscosity2: 0.0,
            flat: 1.0,
            grad_unit: grad * (2.0 * h).powi(4),
            wall_law: 0.0,
            eddy: 0.0,
            reference: 0.0,
            heft: 1.0,
            datum: 0.0,
        };
        let sums = |row: i32, wall: [f64; 2], pressure: f64, viscosity2: f64| {
            let p = Params { viscosity2, ..p };
            let mut x = [[0.0; 4]; 5];
            for (k, x) in x.iter_mut().enumerate().skip(1) {
                x[0] = [1.0, -1.0, 2.0, -2.0][k - 1];
            }
            x[0][3] = pressure;
            let wx: [[f64; 4]; 10] =
                core::array::from_fn(|k| [(k % 5) as f64 - 2.0, -1.0 - (k / 5) as f64, 0.0, 1.0]);
            let n = row as usize;
            let list: [u32; 14] =
                core::array::from_fn(|k| pack((if k < n { k + 1 } else { k - n }) as u32, 13));
            let view = View {
                x: &x,
                v: &[[0.0, 0.0, 0.0, 1.0]; 5],
                wx: &wx,
                wv: &[[wall[0], wall[1], 0.0, 0.0]; 10],
                wn: &[[0.0, 1.0, 0.0, 0.5]; 10],
                wa: &[[0.0; 4]; 10],
                ws: &[],
                strain: &[],
                ptr: &[0, n as u32, n as u32 + 10],
                list: &list,
                h: &[],
                wh: &[],
                fluid: &[],
                shift: &[[0.0; 4]; 27],
                size: 0.0,
                stride: 0,
            };
            continuity::<f64, false>(true, false, 0, &p, &view, 1.0)
        };
        let div_r = |row, wall| sums(row, wall, 0.0, 0.0).div_r;
        for wall in [[0.0, 0.0], [0.01, 0.0], [2.0, 2.0]] {
            assert!(div_r(4, wall) < p.surface, "{wall:?} {}", div_r(4, wall));
        }
        assert!(div_r(4, [2.0, 0.0]) >= p.surface);
        // spray is not held
        assert!(div_r(0, [2.0, 0.0]) < p.surface, "{}", div_r(0, [2.0, 0.0]));
        // a thin layer that is drawn off harder than the friction gives way
        // within the time of sound over the reach, one that is not keeps the
        // rate of its pairs
        let gives = 5.0 / (p.rho0 * p.c0) * 2.0 * p.inv_support;
        let rate = |viscosity2| sums(4, [2.0, 0.0], -5.0, viscosity2).rate;
        assert!(rate(0.0) >= 0.999 * gives, "{} {gives}", rate(0.0));
        assert!(rate(100.0) < 0.7 * gives, "{} {gives}", rate(100.0));
    }

    #[test]
    fn foam_closes_and_a_free_surface_stays() {
        // particles at rest without pressure on a square lattice: their
        // density changes only where gaps lie all around
        let h = 1.3;
        let grad = 35.0 / (4.0 * core::f64::consts::PI * h * h * h * h);
        let p = Params {
            inv_support: 0.5 / h,
            support2: 4.0 * h * h,
            grad,
            rho0: 1.0,
            c0: 10.0,
            shear: 0.0,
            g: [0.0; 3],
            limiter: 3.0,
            delta: 0.1,
            alpha: 0.02,
            half_spacing: 0.5,
            surface: 1.5,
            inv_w_spacing: 1.0,
            no_slip: 0,
            rules: RULES,
            viscosity2: 0.0,
            flat: 1.0,
            grad_unit: grad * (2.0 * h).powi(4),
            wall_law: 0.0,
            eddy: 0.0,
            reference: 0.0,
            heft: 1.0,
            datum: 0.0,
        };
        let rate = |there: &dyn Fn(i32, i32) -> bool| {
            let mut x = vec![[0.0; 4]];
            for a in -3..=3 {
                for b in -3..=3 {
                    if (a, b) != (0, 0) && there(a, b) {
                        x.push([f64::from(a), f64::from(b), 0.0, 0.0]);
                    }
                }
            }
            let n = x.len() as u32 - 1;
            let list: Vec<u32> = (1..=n).map(|j| pack(j, 13)).collect();
            let view = View {
                x: &x,
                v: &vec![[0.0, 0.0, 0.0, 1.0]; x.len()],
                wx: &[],
                wv: &[],
                wn: &[],
                wa: &[],
                ws: &[],
                strain: &[],
                ptr: &[0, n, n],
                list: &list,
                h: &[],
                wh: &[],
                fluid: &[],
                shift: &[[0.0; 4]; 27],
                size: 0.0,
                stride: 0,
            };
            continuity::<f64, false>(true, false, 0, &p, &view, 1.0).rate
        };
        assert_eq!(rate(&|_, _| true), 0.0);
        // a flat surface, right above the particle and farther up
        for up in 0..3 {
            assert_eq!(rate(&|_, b| b <= up), 0.0, "{up}");
        }
        // every other particle, and one of four, is missing
        let half = rate(&|a, b| (a + b) % 2 == 0);
        let quarter = rate(&|a, b| a % 2 == 0 || b % 2 == 0);
        assert!(half < quarter && quarter < 0.0, "{half} {quarter}");
        // half empty it closes within some hundred passages of sound
        let time = 2.0 * h / p.c0;
        assert!(
            (-1.2e-3..-0.6e-3).contains(&(half * time)),
            "{}",
            half * time
        );
    }
}
