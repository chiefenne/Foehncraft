//! Monte Carlo radiation (step 29, R1a): the sampling of the energy bundles
//! and their transport, one source for the CPU and the GPU (D259).
//!
//! - **Points**: Owen-scrambled Sobol points after Burley, *Practical
//!   hash-based Owen scrambling*, JCGT 9(4), 2020: the Sobol sequence in
//!   four dimensions (direction numbers by the Bratley–Fox recurrence from
//!   the primitive polynomials x + 1, x² + x + 1, x³ + x + 1, dimension 0
//!   the van der Corput sequence), its index shuffled and every coordinate
//!   scrambled by a nested uniform scramble with a hash (Laine & Karras).
//!   One emitter's bundles are the first points of one scrambled sequence,
//!   so they are stratified over position and direction.
//! - **Sampling**: a uniform point in a tetrahedron by folding the unit cube
//!   (Rocchini & Cignoni, *Generating random points in a tetrahedron*,
//!   J. Graphics Tools 5(4), 2000), in a triangle by folding the square, an
//!   isotropic direction, and a cosine-weighted direction about a normal in
//!   the branchless orthonormal basis of Duff et al., *Building an
//!   orthonormal basis, revisited*, JCGT 6(1), 2017.
//! - **Transport** ([`transport`]): a bundle walks through the cells
//!   ([`crate::walk`]) and leaves the fraction `1 − exp(−κ ℓ)` of its weight
//!   in each cell it crosses (track-length estimator, D107). Its weight is
//!   an integer number of quanta (D107 (3)): each deposit is rounded once
//!   and subtracted exactly, so emitted = absorbed + escaped holds in
//!   integers, on every call (D107 (4)). Walls are grey diffuse (absorb the
//!   fraction ε, reflect the rest with a cosine-weighted direction), mirrors
//!   (symmetry planes) or open. A weight below `w0 / 1024` plays Russian
//!   roulette; the weight it adds or removes is tallied, so the ledger still
//!   closes exactly.
//!
//! - **Scattering** (fog track C9, D497): where the medium scatters
//!   (`Medium::sigma`), a bundle carries the scattering optical depth it
//!   has still to travel, drawn as −ln u; the cells it crosses use it up at
//!   σ_s ℓ, and where it runs out the bundle stops inside the cell (having
//!   left the absorbed fraction of the partial path) and goes on in a new
//!   direction from the Henyey–Greenstein phase function of the cell's
//!   asymmetry factor g (Henyey & Greenstein, ApJ 93 (1941) 70; the
//!   inversion of Witt, ApJS 35 (1977) 1). Scattering does not change the
//!   weight, so the ledger closes as before; the depth travels with the
//!   bundle through processor faces, so the paths do not depend on the
//!   ranks. Without scattering (`sigma` empty) no number is drawn and the
//!   paths are bitwise those of before.
//!
//! Every random number is keyed by (emitter, bundle, call, event) in the
//! radiation stream (D107 (2), D121), so a bundle's path does not depend on
//! the thread, the rank or the order of the bundles.

use crate::entry::Raw;
use crate::walk::{Walk, WalkEnd, WalkMesh, fan_edge, locate, walk};
use foehncraft_core::math::{cos, exp, floor, ln, sin, sqrt};
use foehncraft_core::rng::{keyed, stream, uniform_keyed};

/// Sobol direction numbers of one dimension (Bratley–Fox recurrence).
const fn directions(s: u32, a: u32, m: [u32; 3]) -> [u32; 32] {
    let mut v = [0u32; 32];
    let mut k = 0;
    while k < 32 {
        let j = k as u32 + 1; // 1-based
        if s == 0 {
            v[k] = 1u32 << (32 - j);
        } else if j <= s {
            v[k] = m[k] << (32 - j);
        } else {
            let mut x = v[k - s as usize] ^ (v[k - s as usize] >> s);
            let mut i = 1;
            while i < s {
                if (a >> (s - 1 - i)) & 1 == 1 {
                    x ^= v[k - i as usize];
                }
                i += 1;
            }
            v[k] = x;
        }
        k += 1;
    }
    v
}

/// Direction numbers of the four dimensions.
const SOBOL: [[u32; 32]; 4] = [
    directions(0, 0, [0, 0, 0]),
    directions(1, 0, [1, 0, 0]),
    directions(2, 1, [1, 3, 0]),
    directions(3, 1, [1, 3, 1]),
];

/// Coordinate `dim` (0 to 3) of Sobol point `index`, as 32 bits.
#[inline(always)]
pub fn sobol(index: u32, dim: usize) -> u32 {
    let v = &SOBOL[dim];
    let mut x = 0u32;
    let mut i = index;
    let mut b = 0;
    while i != 0 {
        if i & 1 == 1 {
            x ^= v[b];
        }
        i >>= 1;
        b += 1;
    }
    x
}

#[inline(always)]
fn laine_karras(mut x: u32, seed: u32) -> u32 {
    x = x.wrapping_add(seed);
    x ^= x.wrapping_mul(0x6c50_b47c);
    x ^= x.wrapping_mul(0xb82f_1e52);
    x ^= x.wrapping_mul(0xc7af_e638);
    x ^= x.wrapping_mul(0x8d22_f6e6);
    x
}

/// Nested uniform scramble of the bits of `x` (an Owen scramble by hash).
#[inline(always)]
pub fn nested_uniform_scramble(x: u32, seed: u32) -> u32 {
    laine_karras(x.reverse_bits(), seed).reverse_bits()
}

#[inline(always)]
fn hash_combine(seed: u32, v: u32) -> u32 {
    seed ^ v
        .wrapping_add(seed << 6)
        .wrapping_add(seed >> 2)
        .wrapping_add(0x9e37_79b9)
}

/// Point `index` of the shuffled, Owen-scrambled Sobol sequence `seed` in
/// [0, 1)⁴.
#[inline(always)]
pub fn owen_sobol4(index: u32, seed: u32) -> [f64; 4] {
    let i = nested_uniform_scramble(index, seed);
    let mut x = [0.0; 4];
    let mut d = 0;
    while d < 4 {
        let s = nested_uniform_scramble(sobol(i, d), hash_combine(seed, d as u32));
        x[d] = f64::from(s) * (1.0 / 4_294_967_296.0);
        d += 1;
    }
    x
}

#[inline(always)]
fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

#[inline(always)]
fn scale(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

#[inline(always)]
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// A uniform point in the tetrahedron `t` from three uniform numbers.
pub fn point_in_tet(t: &[[f64; 3]; 4], u: [f64; 3]) -> [f64; 3] {
    let [mut s, mut v, mut w] = u;
    if s + v > 1.0 {
        s = 1.0 - s;
        v = 1.0 - v;
    }
    if v + w > 1.0 {
        let tmp = w;
        w = 1.0 - s - v;
        v = 1.0 - tmp;
    } else if s + v + w > 1.0 {
        let tmp = w;
        w = s + v + w - 1.0;
        s = 1.0 - v - tmp;
    }
    let a = 1.0 - s - v - w;
    add(
        add(scale(t[0], a), scale(t[1], s)),
        add(scale(t[2], v), scale(t[3], w)),
    )
}

/// A uniform point in the triangle (a, b, c) from two uniform numbers.
pub fn point_in_triangle(a: [f64; 3], b: [f64; 3], c: [f64; 3], u: [f64; 2]) -> [f64; 3] {
    let [mut s, mut v] = u;
    if s + v > 1.0 {
        s = 1.0 - s;
        v = 1.0 - v;
    }
    add(add(scale(a, 1.0 - s - v), scale(b, s)), scale(c, v))
}

/// A direction uniform on the unit sphere from two uniform numbers.
pub fn isotropic(u: [f64; 2]) -> [f64; 3] {
    let z = 1.0 - 2.0 * u[0];
    let r = sqrt((1.0 - z * z).max(0.0));
    let phi = 2.0 * core::f64::consts::PI * u[1];
    [r * cos(phi), r * sin(phi), z]
}

/// A direction about the unit normal `n` with the density cos θ / π
/// (Lambert's law), from two uniform numbers.
pub fn cosine_about(n: [f64; 3], u: [f64; 2]) -> [f64; 3] {
    // orthonormal basis (t, b, n) after Duff et al. 2017
    let sign = if n[2] >= 0.0 { 1.0 } else { -1.0 };
    let a = -1.0 / (sign + n[2]);
    let bb = n[0] * n[1] * a;
    let t = [1.0 + sign * n[0] * n[0] * a, sign * bb, -sign * n[0]];
    let b = [bb, sign + n[1] * n[1] * a, -n[1]];
    let r = sqrt(u[0]);
    let phi = 2.0 * core::f64::consts::PI * u[1];
    let (x, y) = (r * cos(phi), r * sin(phi));
    let z = sqrt((1.0 - u[0]).max(0.0));
    add(add(scale(t, x), scale(b, y)), scale(n, z))
}

/// `1 − exp(−τ)` for τ ≥ 0, accurate also for small τ.
#[inline(always)]
pub fn absorbed_fraction(tau: f64) -> f64 {
    if tau < 1e-5 {
        tau * (1.0 - tau * (0.5 - tau * (1.0 / 6.0)))
    } else {
        1.0 - exp(-tau)
    }
}

/// The fraction `f` of `w` quanta, rounded to the nearest quantum.
#[inline(always)]
fn part(w: i64, f: f64) -> i64 {
    (floor(w as f64 * f + 0.5) as i64).clamp(0, w)
}

/// Kind of a boundary face for the radiation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub enum WallKind {
    /// Grey diffuse wall: absorbs the fraction ε, reflects the rest with a
    /// cosine-weighted direction (black: ε = 1).
    Grey = 0,
    /// Symmetry plane: specular reflection.
    Mirror = 1,
    /// Open boundary: the bundle leaves the domain.
    Open = 2,
}

/// What a bundle crosses: absorption coefficient per local cell and the
/// boundary faces.
#[derive(Clone, Copy)]
pub struct Medium<'a> {
    /// Absorption coefficient of each local cell (1/m).
    pub kappa: &'a [f64],
    /// Kind of each boundary face, indexed by face − first boundary face.
    pub wall: &'a [WallKind],
    /// Emissivity of each boundary face (same index).
    pub emissivity: &'a [f64],
    /// Unit normal into the domain of each boundary face (same index).
    pub normal: &'a [[f64; 3]],
    /// Scattering coefficient of each local cell (1/m, C9); empty: the
    /// medium does not scatter.
    pub sigma: &'a [f64],
    /// Asymmetry factor g of the Henyey–Greenstein phase function of each
    /// local cell (C9); empty: isotropic scattering.
    pub asymmetry: &'a [f64],
    /// First boundary face.
    pub first_boundary: usize,
    /// Length of a ray segment: longer than any chord of the domain.
    pub reach: f64,
    /// Tetrahedra a walk may visit before it counts as lost.
    pub max_steps: u32,
    /// Per periodic face (index `face − periodic_start` of the walk mesh):
    /// the partner face (R1b). Empty: a bundle that reaches a periodic face
    /// counts as lost.
    pub partner: &'a [u32],
    /// Per periodic face: the shift s of the mesh's periodic pairs (the
    /// neighbour cell sits at x_N + s); a bundle leaving through the face at
    /// x goes on at x − s on the partner face.
    pub shift: &'a [[f64; 3]],
}

/// An energy bundle in flight.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bundle {
    /// Where it is and where it goes.
    pub walk: Walk,
    /// Weight in quanta.
    pub w: i64,
    /// Weight at emission, in quanta (the roulette threshold is `w0/1024`).
    pub w0: i64,
    /// Global identity of the emitter.
    pub emitter: u64,
    /// Index of the bundle among the emitter's bundles.
    pub index: u32,
    /// Events so far (wall interactions, roulette).
    pub event: u32,
    /// Batch of the statistical error estimate.
    pub batch: u32,
    /// Scattering optical depth still to travel before the next scattering
    /// event (C9); negative: draw a new one.
    pub depth: f64,
}

/// Where a traced bundle stands ([`Tally::trace`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub enum Trace {
    /// It leaves a cell, with the weight that is left after the cell.
    Cell = 0,
    /// It is reflected by a grey wall, with the weight that is left.
    Wall = 1,
    /// It is reflected by a mirror.
    Mirror = 2,
    /// Its last quanta stay: in the gas at the exit of the cell where
    /// Russian roulette ended it, or at a grey wall.
    Absorbed = 3,
    /// It leaves through an open boundary, with the weight it carries out.
    Escaped = 4,
    /// It was lost (degenerate geometry).
    Lost = 5,
    /// It leaves through a periodic face and goes on from the partner face
    /// (R1b), with its weight.
    Wrap = 6,
    /// It is scattered inside a cell (C9), with its weight.
    Scatter = 7,
}

/// Where the tallies of a call go: integer quanta, so the order of the
/// additions does not matter (atomics on the GPU, atomics or per-thread
/// arrays on the CPU).
pub trait Tally {
    /// `q` quanta absorbed in local cell `cell`.
    fn cell(&self, batch: u32, cell: usize, q: i64);
    /// `incident` quanta arrive at boundary face `face` (index from the
    /// first boundary face), `absorbed` of them stay.
    fn wall(&self, batch: u32, face: usize, incident: i64, absorbed: i64);
    /// `q` quanta leave through an open boundary.
    fn escaped(&self, q: i64);
    /// Russian roulette removed (`q > 0`) or added (`q < 0`) quanta.
    fn roulette(&self, q: i64);
    /// A bundle with `q` quanta was lost (degenerate geometry).
    fn lost(&self, q: i64);
    /// The bundle stands at `x` with `w` quanta (tracing of bundle paths;
    /// the default does nothing, so a call and the GPU code are unchanged).
    #[inline(always)]
    fn trace(&self, _at: Trace, _x: [f64; 3], _w: i64) {}
}

/// How [`transport`] ended for a bundle.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Fate {
    /// The bundle's weight is all tallied.
    Done,
    /// The bundle stands at a processor face, in the halo cell behind it:
    /// hand it to the rank that owns the cell.
    HandOver,
}

/// A uniform number of bundle (emitter, index) for an event and a purpose:
/// the (identity, step, event) key of D121 in the radiation stream.
#[inline(always)]
fn uniform(emitter: u64, index: u32, call: u64, event: u32, purpose: u64) -> f64 {
    let step = (call << 32) | u64::from(index);
    let event = (u64::from(event) << 8) | purpose;
    (keyed([stream::RADIATION, emitter, step, event]) >> 11) as f64 * (1.0 / (1u64 << 53) as f64)
}

/// Russian roulette on a bundle of `w < w_min` quanta: it survives with
/// probability `w / w_min` and then carries `w_min`. Returns the new
/// weight; the quanta removed (or, negative, added) go to the tally.
#[inline(always)]
fn roulette<T: Tally>(w: i64, w_min: i64, u: f64, tally: &T) -> i64 {
    if u * (w_min as f64) < w as f64 {
        tally.roulette(w - w_min);
        w_min
    } else {
        tally.roulette(w);
        0
    }
}

/// Seed of the scrambled Sobol sequence of an emitter for one purpose.
#[inline(always)]
pub fn sobol_seed(emitter: u64, call: u64, purpose: u64) -> u32 {
    (keyed([
        stream::RADIATION,
        emitter,
        (call << 32) | 0xffff_ffff,
        purpose,
    ]) >> 32) as u32
}

/// Purposes of the keyed numbers.
const ROULETTE: u64 = 1;
const REFLECT: u64 = 2;
/// The free path to the next scattering event (C9).
const FREE_PATH: u64 = 3;
/// The new direction at a scattering event (C9).
const SCATTER: u64 = 4;

/// A direction scattered from the unit direction `dir` after the
/// Henyey–Greenstein phase function of asymmetry `g` (|g| < 1), from two
/// uniform numbers: cos θ by the inversion of the cumulative distribution,
/// the azimuth uniform.
pub fn henyey_greenstein(dir: [f64; 3], g: f64, u: [f64; 2]) -> [f64; 3] {
    let mu = if g.abs() < 1e-6 {
        1.0 - 2.0 * u[0]
    } else {
        let s = (1.0 - g * g) / (1.0 - g + 2.0 * g * u[0]);
        ((1.0 + g * g - s * s) / (2.0 * g)).clamp(-1.0, 1.0)
    };
    let st = sqrt((1.0 - mu * mu).max(0.0));
    let phi = 2.0 * core::f64::consts::PI * u[1];
    // orthonormal basis (t, b, dir) after Duff et al. 2017
    let n = dir;
    let sign = if n[2] >= 0.0 { 1.0 } else { -1.0 };
    let a = -1.0 / (sign + n[2]);
    let bb = n[0] * n[1] * a;
    let t = [1.0 + sign * n[0] * n[0] * a, sign * bb, -sign * n[0]];
    let b = [bb, sign + n[1] * n[1] * a, -n[1]];
    let (x, y) = (st * cos(phi), st * sin(phi));
    let v = add(add(scale(t, x), scale(b, y)), scale(n, mu));
    let l = 1.0 / sqrt(dot(v, v));
    scale(v, l)
}

/// Events (wall interactions and roulette) after which a bundle counts as
/// lost: a guard against endless reflections, far above any physical case
/// (a bundle loses at least the fraction ε at a grey wall).
pub const MAX_EVENTS: u32 = 1 << 20;

/// Moves bundle `b` until its weight is all tallied or it reaches a
/// processor face. `call` is the number of the radiation call.
pub fn transport<T: Tally>(
    m: &WalkMesh<'_>,
    md: &Medium<'_>,
    b: &mut Bundle,
    call: u64,
    tally: &T,
) -> Fate {
    let w_min = (b.w0 >> 10).max(1);
    let (emitter, index, batch) = (b.emitter, b.index, b.batch);
    let scattering = !md.sigma.is_empty();
    loop {
        let d = [
            b.walk.target[0] - b.walk.origin[0],
            b.walk.target[1] - b.walk.origin[1],
            b.walk.target[2] - b.walk.origin[2],
        ];
        let len = sqrt(dot(d, d));
        let o = b.walk.origin;
        if scattering && b.depth < 0.0 {
            // the scattering depth to the next event, −ln u (u in (0, 1])
            let u = uniform(emitter, index, call, b.event, FREE_PATH);
            b.depth = -ln(1.0 - u);
        }
        let (mut w, mut event, mut depth) = (b.w, b.event, b.depth);
        // the cell and the segment parameter of a scattering event
        let mut hit: Option<(u32, f64)> = None;
        let end = walk(m, &mut b.walk, md.max_steps, |cell, a, c| {
            let mut tau = md.kappa[cell as usize] * ((c - a) * len);
            if scattering {
                let s = md.sigma[cell as usize];
                let ell = (c - a) * len;
                if s * ell > depth {
                    // the event lies in this cell: absorb along the part
                    // of the path up to it
                    let part_len = depth / s;
                    tau = md.kappa[cell as usize] * part_len;
                    hit = Some((cell, a + part_len / len));
                    depth = 0.0;
                } else {
                    depth -= s * ell;
                }
            }
            let q = part(w, absorbed_fraction(tau));
            if q > 0 {
                tally.cell(batch, cell as usize, q);
                w -= q;
                if w < w_min {
                    let u = uniform(emitter, index, call, event, ROULETTE);
                    event += 1;
                    w = roulette(w, w_min, u, tally);
                }
            }
            if w > 0 && hit.is_some() {
                return false;
            }
            let at = if w > 0 { Trace::Cell } else { Trace::Absorbed };
            tally.trace(at, add(o, scale(d, c)), w);
            w > 0
        });
        b.w = w;
        b.event = event;
        b.depth = depth;
        match end {
            WalkEnd::Stopped => {
                let Some((cell, lam)) = hit.filter(|_| b.w > 0) else {
                    return Fate::Done;
                };
                // a scattering event inside `cell`: a new direction from
                // the phase function, the walk goes on from that point
                let x = add(o, scale(d, lam));
                let rest = 1.0 / len;
                let dir = [d[0] * rest, d[1] * rest, d[2] * rest];
                let g = md.asymmetry.get(cell as usize).copied().unwrap_or(0.0);
                let u = [
                    uniform(emitter, index, call, b.event, SCATTER),
                    uniform(emitter, index, call, b.event, SCATTER | 0x80),
                ];
                b.event += 1;
                b.depth = -1.0;
                let Some((face, edge)) =
                    locate(m, cell as usize, x).filter(|_| b.event < MAX_EVENTS)
                else {
                    tally.trace(Trace::Lost, x, b.w);
                    tally.lost(b.w);
                    b.w = 0;
                    return Fate::Done;
                };
                tally.trace(Trace::Scatter, x, b.w);
                let new_dir = henyey_greenstein(dir, g, u);
                let target = add(x, scale(new_dir, md.reach));
                b.walk = Walk::new(x, cell, face, edge, target);
            }
            WalkEnd::Processor { .. } => return Fate::HandOver,
            WalkEnd::Lost | WalkEnd::Reached => {
                // the segment is longer than any chord, so Reached means a
                // broken walk as well
                tally.trace(Trace::Lost, b.walk.x, b.w);
                tally.lost(b.w);
                b.w = 0;
                return Fate::Done;
            }
            WalkEnd::Boundary { face } if (face as usize) < md.first_boundary => {
                // a periodic face (R1b): the bundle goes on from the partner
                // face, moved by the translation of the pair, in the same
                // direction; a wrap is an event (the guard against a bundle
                // that runs along a periodic direction for ever)
                let g = face as usize;
                let k = g.wrapping_sub(m.periodic_start);
                b.event += 1;
                if k >= md.partner.len() || k >= md.shift.len() || b.event >= MAX_EVENTS {
                    tally.trace(Trace::Lost, b.walk.x, b.w);
                    tally.lost(b.w);
                    b.w = 0;
                    return Fate::Done;
                }
                let p = md.partner[k] as usize;
                let s = md.shift[k];
                let cell = m.neighbour[g];
                let x = b.walk.x;
                let x = [x[0] - s[0], x[1] - s[1], x[2] - s[2]];
                tally.trace(Trace::Wrap, b.walk.x, b.w);
                let rest = 1.0 / len;
                let dir = [d[0] * rest, d[1] * rest, d[2] * rest];
                let edge = fan_edge(m, p, x);
                let target = add(x, scale(dir, md.reach));
                b.walk = Walk::new(x, cell, p as u32, edge, target);
            }
            WalkEnd::Boundary { face } => {
                let f = face as usize - md.first_boundary;
                let n = md.normal[f];
                let s = 1.0 / len;
                let dir = [d[0] * s, d[1] * s, d[2] * s];
                let new_dir = match md.wall[f] {
                    WallKind::Open => {
                        // the flux through the open face, none of it stays
                        tally.trace(Trace::Escaped, b.walk.x, b.w);
                        tally.wall(batch, f, b.w, 0);
                        tally.escaped(b.w);
                        b.w = 0;
                        return Fate::Done;
                    }
                    WallKind::Mirror => {
                        b.event += 1;
                        if b.event >= MAX_EVENTS {
                            tally.trace(Trace::Lost, b.walk.x, b.w);
                            tally.lost(b.w);
                            b.w = 0;
                            return Fate::Done;
                        }
                        tally.trace(Trace::Mirror, b.walk.x, b.w);
                        let k = 2.0 * dot(dir, n);
                        [dir[0] - k * n[0], dir[1] - k * n[1], dir[2] - k * n[2]]
                    }
                    WallKind::Grey => {
                        let q = part(b.w, md.emissivity[f]);
                        tally.wall(batch, f, b.w, q);
                        b.w -= q;
                        if b.w == 0 {
                            tally.trace(Trace::Absorbed, b.walk.x, 0);
                            return Fate::Done;
                        }
                        let u = [
                            uniform(emitter, index, call, b.event, REFLECT),
                            uniform(emitter, index, call, b.event, REFLECT | 0x80),
                        ];
                        b.event += 1;
                        if b.event >= MAX_EVENTS {
                            tally.trace(Trace::Lost, b.walk.x, b.w);
                            tally.lost(b.w);
                            b.w = 0;
                            return Fate::Done;
                        }
                        if b.w < w_min {
                            let u = uniform(emitter, index, call, b.event, ROULETTE);
                            b.event += 1;
                            b.w = roulette(b.w, w_min, u, tally);
                            if b.w == 0 {
                                tally.trace(Trace::Absorbed, b.walk.x, 0);
                                return Fate::Done;
                            }
                        }
                        tally.trace(Trace::Wall, b.walk.x, b.w);
                        cosine_about(n, u)
                    }
                };
                let x = b.walk.x;
                let target = add(x, scale(new_dir, md.reach));
                b.walk = Walk::new(x, b.walk.cell, b.walk.face, b.walk.edge, target);
            }
        }
    }
}

/// Words of a bundle in the flat records of the device path
/// ([`Bundle::to_words`]).
pub const BUNDLE_WORDS: usize = 23;

impl Bundle {
    /// The bundle as 64-bit words: the bits of origin, target, λ and x, then
    /// cell, face, edge, entered, steps, crossed, the weights, the emitter,
    /// the index, the event, the batch and the bits of the scattering depth.
    pub fn to_words(&self) -> [u64; BUNDLE_WORDS] {
        let w = &self.walk;
        [
            w.origin[0].to_bits(),
            w.origin[1].to_bits(),
            w.origin[2].to_bits(),
            w.target[0].to_bits(),
            w.target[1].to_bits(),
            w.target[2].to_bits(),
            w.lambda.to_bits(),
            w.x[0].to_bits(),
            w.x[1].to_bits(),
            w.x[2].to_bits(),
            u64::from(w.cell),
            u64::from(w.face),
            u64::from(w.edge),
            u64::from(w.entered),
            u64::from(w.steps),
            u64::from(w.crossed),
            self.w as u64,
            self.w0 as u64,
            self.emitter,
            u64::from(self.index),
            u64::from(self.event),
            u64::from(self.batch),
            self.depth.to_bits(),
        ]
    }

    /// The bundle of [`Bundle::to_words`] (`v` holds at least
    /// [`BUNDLE_WORDS`] words).
    pub fn from_words(v: &[u64]) -> Self {
        let f = |k: usize| f64::from_bits(v[k]);
        Self {
            walk: Walk {
                origin: [f(0), f(1), f(2)],
                target: [f(3), f(4), f(5)],
                lambda: f(6),
                x: [f(7), f(8), f(9)],
                cell: v[10] as u32,
                face: v[11] as u32,
                edge: v[12] as u32,
                entered: v[13] as u32,
                steps: v[14] as u32,
                crossed: v[15] as u32,
            },
            w: v[16] as i64,
            w0: v[17] as i64,
            emitter: v[18],
            index: v[19] as u32,
            event: v[20] as u32,
            batch: v[21] as u32,
            depth: f64::from_bits(v[22]),
        }
    }
}

/// Moves bundle `i` of the flat records `words` ([`Bundle::to_words`]) to
/// its end: the body of the device path, the same on the CPU and the GPU.
pub fn transport_words<T: Tally>(
    m: &WalkMesh<'_>,
    md: &Medium<'_>,
    words: &[u64],
    i: usize,
    call: u64,
    tally: &T,
) -> Fate {
    let mut b = Bundle::from_words(&words[i * BUNDLE_WORDS..(i + 1) * BUNDLE_WORDS]);
    transport(m, md, &mut b, call, tally)
}

/// Where the bundles of the emitters start (GPU plan G5): the tetrahedra
/// of the cells and the fan triangles of the boundary faces with their
/// cumulative fractions. They belong to the mesh, so a device holds them
/// beside its walk mesh.
#[derive(Clone, Copy, Debug)]
pub struct Shapes<'a> {
    /// Tetrahedron offsets of each local cell.
    pub tet_ptr: &'a [u32],
    /// Face and fan edge of each tetrahedron.
    pub tet: &'a [[u32; 2]],
    /// Cumulative volume fraction of each tetrahedron in its cell.
    pub tet_cdf: &'a [f64],
    /// Fan-triangle offsets of each boundary face.
    pub tri_ptr: &'a [u32],
    /// Cumulative area fraction of each fan triangle in its face.
    pub tri_cdf: &'a [f64],
    /// Unit normal into the domain of each boundary face.
    pub normal: &'a [[f64; 3]],
    /// First boundary face.
    pub first: usize,
    /// Length of a ray segment, longer than any chord of the domain.
    pub reach: f64,
}

/// What every bundle of a call shares at its emission.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Emission {
    /// Number of the call.
    pub call: u64,
    /// Batches of the statistical error estimate.
    pub batches: u32,
    /// Keyed pseudo-random points instead of the scrambled Sobol points.
    pub random: bool,
}

/// Words of an emitter in the flat records of a launch that emits on the
/// device ([`emitter_words`]).
pub const EMITTER_WORDS: usize = 5;

/// An emitter as words: its global identity, its cell with its boundary
/// face in the upper half (`u32::MAX` for a cell), its quanta, its bundles
/// and the index of its first bundle in the launch.
#[inline(always)]
pub fn emitter_words(
    id: u64,
    cell: u32,
    face: u32,
    quanta: i64,
    bundles: u32,
    first: u64,
) -> [u64; EMITTER_WORDS] {
    [
        id,
        u64::from(cell) | (u64::from(face) << 32),
        quanta as u64,
        u64::from(bundles),
        first,
    ]
}

/// Quanta of bundle `k` of an emitter with `quanta` in `bundles` bundles:
/// the quanta shared out, the rest one by one to the first bundles.
#[inline(always)]
pub fn weight(quanta: i64, bundles: u32, k: u32) -> i64 {
    let n = bundles as i64;
    quanta / n + ((k as i64) < quanta % n) as i64
}

/// The first index whose cumulative fraction exceeds `u` (the last one if
/// none does).
#[inline(always)]
fn pick(cdf: &[f64], u: f64) -> usize {
    let mut i = 0;
    while i + 1 < cdf.len() && u >= cdf[i] {
        i += 1;
    }
    i
}

/// Bundle `k` of the emitter `id` (a cell, or the boundary face `face` of
/// the cell; `face == u32::MAX`: the cell) with `w` quanta: position and
/// direction from two scrambled Sobol sequences of the emitter (D107 (2)),
/// or from keyed pseudo-random numbers. One body for the CPU threads and
/// the device.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
pub fn emit(
    sh: &Shapes<'_>,
    wm: &WalkMesh<'_>,
    id: u64,
    cell: u32,
    face: u32,
    k: u32,
    w: i64,
    em: &Emission,
) -> Bundle {
    let (u, v) = if em.random {
        let r =
            |d: u64| uniform_keyed([stream::RADIATION, id, (em.call << 32) | k as u64, 0x100 | d]);
        ([r(0), r(1), r(2), r(3)], [r(4), r(5), r(6), r(7)])
    } else {
        (
            owen_sobol4(k, sobol_seed(id, em.call, 1)),
            owen_sobol4(k, sobol_seed(id, em.call, 2)),
        )
    };
    let c = cell as usize;
    let (x, face, edge, dir) = if face == u32::MAX {
        let (lo, hi) = (sh.tet_ptr[c] as usize, sh.tet_ptr[c + 1] as usize);
        let i = lo + pick(&sh.tet_cdf[lo..hi], u[0]);
        let [face, edge] = sh.tet[i];
        let t = wm.tet(c, face as usize, edge as usize);
        let x = point_in_tet(&t, [u[1], u[2], u[3]]);
        (x, face, edge, isotropic([v[0], v[1]]))
    } else {
        let f = face as usize;
        let face = sh.first + f;
        let (lo, hi) = (sh.tri_ptr[f] as usize, sh.tri_ptr[f + 1] as usize);
        let cdf = &sh.tri_cdf[lo..hi];
        let edge = pick(cdf, u[0]);
        // the rest of the first number within the chosen triangle is
        // the first coordinate in it, so that position and direction
        // are one stratified point of four dimensions
        let lo = if edge == 0 { 0.0 } else { cdf[edge - 1] };
        let a = ((u[0] - lo) / (cdf[edge] - lo)).clamp(0.0, 1.0);
        let t = wm.tet(c, face, edge);
        // the outer triangle (fan point, p, q) of the tetrahedron
        let x = point_in_triangle(t[1], t[2], t[3], [a, u[1]]);
        (
            x,
            face as u32,
            edge as u32,
            cosine_about(sh.normal[f], [u[2], u[3]]),
        )
    };
    let target = [
        x[0] + sh.reach * dir[0],
        x[1] + sh.reach * dir[1],
        x[2] + sh.reach * dir[2],
    ];
    let batch = (keyed([stream::RADIATION, id, (em.call << 32) | k as u64, 0xff])
        % em.batches as u64) as u32;
    Bundle {
        walk: Walk::new(x, cell, face, edge, target),
        w,
        w0: w,
        emitter: id,
        index: k,
        event: 0,
        batch,
        depth: -1.0,
    }
}

/// The emitter of bundle `i` of a launch among the records `emitters`
/// ([`emitter_words`], sorted by their first bundle, the first one 0): the
/// last one whose first bundle is not after `i`, by bisection.
#[inline(always)]
pub fn emitter_at(emitters: &[u64], i: usize) -> usize {
    let (mut lo, mut hi) = (0, emitters.len() / EMITTER_WORDS);
    while hi - lo > 1 {
        let mid = lo + (hi - lo) / 2;
        if emitters[mid * EMITTER_WORDS + 4] as usize <= i {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    lo
}

/// Bundle `i` of a launch from the emitter records `emitters` (`i` is
/// below the number of bundles of the launch): bundle `i − first` of its
/// emitter ([`emitter_at`]).
#[inline(always)]
pub fn emit_at(
    sh: &Shapes<'_>,
    wm: &WalkMesh<'_>,
    emitters: &[u64],
    i: usize,
    em: &Emission,
) -> Bundle {
    let lo = emitter_at(emitters, i);
    let e = &emitters[lo * EMITTER_WORDS..(lo + 1) * EMITTER_WORDS];
    let k = (i as u64 - e[4]) as u32;
    let (quanta, bundles) = (e[2] as i64, e[3] as u32);
    emit(
        sh,
        wm,
        e[0],
        e[1] as u32,
        (e[1] >> 32) as u32,
        k,
        weight(quanta, bundles, k),
        em,
    )
}

/// Argument block of the PTX entry `radiation_transport`
/// (`gpu/ptx-kernels/src/radiation.rs`), one GPU thread per bundle: the
/// walk mesh, the medium, the bundles and the integer tallies, as device
/// addresses ([`Raw`]). The host side is `crates/foehncraft-cuda/src/radiation.rs`.
/// The tallies are batch-major (`batch × n + i`); `ledger` holds the
/// escaped, roulette and lost quanta, all as two's-complement sums.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default)]
pub struct TransportArgs {
    /// Node coordinates.
    pub points: Raw<[f64; 3]>,
    /// Face node offsets.
    pub face_ptr: Raw<u32>,
    /// Face nodes.
    pub face_nodes: Raw<u32>,
    /// Owner of each face.
    pub owner: Raw<u32>,
    /// Neighbour of each interior face.
    pub neighbour: Raw<u32>,
    /// Cell face offsets.
    pub cell_ptr: Raw<u32>,
    /// Packed cell faces.
    pub cell_faces: Raw<u32>,
    /// Apex of each cell.
    pub apex: Raw<[f64; 3]>,
    /// Fan point of each face.
    pub fan: Raw<[f64; 3]>,
    /// Plane of each face (`[n, d]`, RA0), empty: no plane walk.
    pub plane: Raw<[f64; 4]>,
    /// Convex-cell flag of each local cell (RA0), empty: no plane walk.
    pub convex: Raw<u8>,
    /// Number of local cells.
    pub n_cells: u64,
    /// First periodic face.
    pub periodic_start: u64,
    /// Absorption coefficient per cell.
    pub kappa: Raw<f64>,
    /// [`WallKind`] of each boundary face as its `u8` value.
    pub wall: Raw<u8>,
    /// Emissivity of each boundary face.
    pub emissivity: Raw<f64>,
    /// Inward unit normal of each boundary face.
    pub normal: Raw<[f64; 3]>,
    /// First boundary face.
    pub first_boundary: u64,
    /// Segment length.
    pub reach: f64,
    /// Step limit of a walk.
    pub max_steps: u64,
    /// Partner face of each periodic face (R1b), empty: none.
    pub partner: Raw<u32>,
    /// Shift of each periodic face (R1b), empty: none.
    pub shift: Raw<[f64; 3]>,
    /// Bundles, [`BUNDLE_WORDS`] words each.
    pub bundles: Raw<u64>,
    /// Number of bundles.
    pub n_bundles: u64,
    /// Number of the call.
    pub call: u64,
    /// Number of boundary faces.
    pub n_boundary: u64,
    /// Quanta absorbed per batch and cell.
    pub cell: Raw<u64>,
    /// Quanta arriving per batch and boundary face.
    pub incident: Raw<u64>,
    /// Quanta absorbed per batch and boundary face.
    pub absorbed: Raw<u64>,
    /// Escaped, roulette and lost quanta.
    pub ledger: Raw<u64>,
    /// Scattering coefficient per cell (C9), empty: the medium does not
    /// scatter.
    pub sigma: Raw<f64>,
    /// Asymmetry factor per cell (C9), empty: isotropic scattering.
    pub asymmetry: Raw<f64>,
    /// Emitter records of the launch ([`emitter_words`]), `n_bundles`
    /// bundles in all: the bundles are emitted on the device (GPU plan G5).
    /// Empty: the bundles come as records in `bundles`.
    pub emitters: Raw<u64>,
    /// Tetrahedron offsets of each cell ([`Shapes`]).
    pub tet_ptr: Raw<u32>,
    /// Face and fan edge of each tetrahedron.
    pub tet: Raw<[u32; 2]>,
    /// Cumulative volume fractions of the tetrahedra.
    pub tet_cdf: Raw<f64>,
    /// Fan-triangle offsets of each boundary face.
    pub tri_ptr: Raw<u32>,
    /// Cumulative area fractions of the fan triangles.
    pub tri_cdf: Raw<f64>,
    /// Batches of the statistical error estimate (emission on the device).
    pub batches: u64,
    /// Not zero: keyed pseudo-random points instead of Sobol points.
    pub random: u64,
}

/// Moves bundle `i` of the argument block (the body of the PTX entry).
///
/// # Safety
/// The addresses of `a` hold the arrays of one walk mesh and medium (as
/// for [`WalkMesh`] and [`Medium`], `wall` with valid [`WallKind`] values)
/// and `n_bundles` records, or the emitter records of `n_bundles` bundles
/// with the shapes of the mesh; `i < n_bundles`. The tallies are written
/// only through `tally`.
#[inline(always)]
pub unsafe fn transport_entry<T: Tally>(i: usize, a: &TransportArgs, tally: &T) -> Fate {
    // SAFETY: guaranteed by the caller; WallKind is repr(u8) and the host
    // writes only its values into `wall`.
    unsafe {
        let m = WalkMesh {
            points: a.points.get(),
            face_ptr: a.face_ptr.get(),
            face_nodes: a.face_nodes.get(),
            owner: a.owner.get(),
            neighbour: a.neighbour.get(),
            cell_ptr: a.cell_ptr.get(),
            cell_faces: a.cell_faces.get(),
            apex: a.apex.get(),
            fan: a.fan.get(),
            n_cells: a.n_cells as usize,
            periodic_start: a.periodic_start as usize,
            plane: a.plane.get(),
            convex: a.convex.get(),
        };
        let wall = if a.wall.len == 0 {
            &[]
        } else {
            core::slice::from_raw_parts(a.wall.ptr as usize as *const WallKind, a.wall.len as usize)
        };
        let md = Medium {
            kappa: a.kappa.get(),
            wall,
            emissivity: a.emissivity.get(),
            normal: a.normal.get(),
            sigma: a.sigma.get(),
            asymmetry: a.asymmetry.get(),
            first_boundary: a.first_boundary as usize,
            reach: a.reach,
            max_steps: a.max_steps as u32,
            partner: a.partner.get(),
            shift: a.shift.get(),
        };
        // one call of the transport for both kinds of launch: it stays
        // inlined in the entry (R10 admits the integer atomics only there)
        let mut b = if a.emitters.len == 0 {
            let words = a.bundles.get();
            Bundle::from_words(&words[i * BUNDLE_WORDS..(i + 1) * BUNDLE_WORDS])
        } else {
            let sh = Shapes {
                tet_ptr: a.tet_ptr.get(),
                tet: a.tet.get(),
                tet_cdf: a.tet_cdf.get(),
                tri_ptr: a.tri_ptr.get(),
                tri_cdf: a.tri_cdf.get(),
                normal: md.normal,
                first: md.first_boundary,
                reach: md.reach,
            };
            let em = Emission {
                call: a.call,
                batches: a.batches as u32,
                random: a.random != 0,
            };
            emit_at(&sh, &m, a.emitters.get(), i, &em)
        };
        transport(&m, &md, &mut b, a.call, tally)
    }
}

#[cfg(test)]
mod tests {
    extern crate std;
    use super::*;
    use std::{vec, vec::Vec};

    /// Each coordinate of the first 2^m points, unscrambled and scrambled,
    /// has exactly one point in each of the 2^m intervals of width 2^-m
    /// (a (0, 1)-sequence).
    #[test]
    fn every_coordinate_is_stratified() {
        let m = 10;
        let n = 1usize << m;
        for d in 0..4 {
            let mut hit = vec![0u32; n];
            for i in 0..n as u32 {
                hit[(sobol(i, d) >> (32 - m)) as usize] += 1;
            }
            assert!(hit.iter().all(|&h| h == 1), "dimension {d}");
        }
        for seed in [0u32, 7, 0xdead_beef] {
            for d in 0..4 {
                let mut hit = vec![0u32; n];
                for i in 0..n as u32 {
                    hit[(owen_sobol4(i, seed)[d] * n as f64) as usize] += 1;
                }
                assert!(hit.iter().all(|&h| h == 1), "seed {seed}, dimension {d}");
            }
        }
    }

    /// The first two coordinates form a (0, 2)-sequence: the first 2^m
    /// points put one point in every elementary box of area 2^-m, also
    /// after the scramble.
    #[test]
    fn first_two_coordinates_are_a_02_net() {
        let m = 8u32;
        let n = 1usize << m;
        for seed in [0u32, 3, 0x1234_5678] {
            let pts: Vec<[f64; 4]> = (0..n as u32).map(|i| owen_sobol4(i, seed)).collect();
            for a in 0..=m {
                let (nx, ny) = (1usize << a, 1usize << (m - a));
                let mut hit = vec![0u32; n];
                for p in &pts {
                    let (i, j) = ((p[0] * nx as f64) as usize, (p[1] * ny as f64) as usize);
                    hit[i * ny + j] += 1;
                }
                assert!(
                    hit.iter().all(|&h| h == 1),
                    "seed {seed}, boxes {nx} x {ny}"
                );
            }
        }
    }

    #[test]
    fn henyey_greenstein_has_its_mean_cosine() {
        // the mean cosine of the scattering angle is g, the directions stay
        // unit vectors, and g = 0 is isotropic (mean of each axis near 0)
        let dir = [0.36, -0.48, 0.8];
        for g in [0.0, 0.3, 0.8, -0.5] {
            let n = 200_000;
            let (mut mu, mut sum) = (0.0, [0.0; 3]);
            for i in 0..n {
                let u = [
                    (i as f64 + 0.5) / n as f64,
                    ((i as f64) * 0.618_033_988_749_895).fract(),
                ];
                let v = henyey_greenstein(dir, g, u);
                assert!((dot(v, v) - 1.0).abs() < 1e-12);
                mu += dot(v, dir);
                sum = add(sum, v);
            }
            mu /= n as f64;
            assert!((mu - g).abs() < 2e-3, "g {g}: mean cosine {mu}");
            if g == 0.0 {
                assert!(sum.iter().all(|s| (s / n as f64).abs() < 2e-3), "{sum:?}");
            }
        }
    }

    #[test]
    fn a_launch_finds_the_emitter_of_every_bundle() {
        // emitters with 3, 1, 5, 1 and 2 bundles: their first bundles 0, 3, 4, 9, 10
        let counts = [3u32, 1, 5, 1, 2];
        let quanta = [10i64, 7, 5, 1, 1_000_003];
        let mut records = Vec::new();
        let mut first = 0u64;
        for (e, (&n, &q)) in counts.iter().zip(&quanta).enumerate() {
            records.extend(emitter_words(
                100 + e as u64,
                e as u32,
                u32::MAX,
                q,
                n,
                first,
            ));
            first += u64::from(n);
        }
        let mut i = 0;
        for (e, (&n, &q)) in counts.iter().zip(&quanta).enumerate() {
            let mut sum = 0;
            for k in 0..n {
                assert_eq!(emitter_at(&records, i), e, "bundle {i}");
                assert_eq!(i as u64 - records[e * EMITTER_WORDS + 4], u64::from(k));
                let w = weight(q, n, k);
                assert!(w >= 1 && w - q / i64::from(n) <= 1);
                sum += w;
                i += 1;
            }
            assert_eq!(sum, q, "the bundles of emitter {e} carry its quanta");
        }
        assert_eq!(i as u64, first);
        // cell and face of a record
        let w = emitter_words(7, 11, 13, 5, 2, 0);
        assert_eq!((w[1] as u32, (w[1] >> 32) as u32), (11, 13));
        // one emitter alone
        assert_eq!(emitter_at(&w, 1), 0);
    }

    #[test]
    fn bundle_words_round_trip() {
        let b = Bundle {
            walk: Walk::new([0.1, -2.5, 3.0], 17, 99, 3, [1e300, -0.0, 5e-324]),
            w: (1 << 52) - 3,
            w0: 1 << 40,
            emitter: (1 << 50) + 7,
            index: u32::MAX,
            event: 12,
            batch: 7,
            depth: 0.625,
        };
        let mut c = b;
        c.depth = -1.0;
        c.walk.lambda = 0.375;
        c.walk.steps = 40_000;
        c.walk.crossed = 12;
        c.walk.entered = 2;
        for x in [b, c] {
            assert_eq!(Bundle::from_words(&x.to_words()), x);
        }
    }

    #[test]
    fn samples_have_the_right_moments() {
        let n = 1u32 << 14;
        // uniform in a tetrahedron: mean at the centroid
        let t = [
            [0.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.3, 0.2, 1.5],
        ];
        let mut mean = [0.0; 3];
        for i in 0..n {
            let u = owen_sobol4(i, 11);
            let x = point_in_tet(&t, [u[1], u[2], u[3]]);
            for k in 0..3 {
                mean[k] += x[k] / f64::from(n);
            }
        }
        for k in 0..3 {
            let c = (t[0][k] + t[1][k] + t[2][k] + t[3][k]) / 4.0;
            assert!((mean[k] - c).abs() < 2e-3, "{mean:?}");
        }
        // cosine-weighted about a tilted normal: all inward, mean cos θ = 2/3
        let nrm = {
            let v = [0.3f64, -0.8, -0.52];
            let l = dot(v, v).sqrt();
            [v[0] / l, v[1] / l, v[2] / l]
        };
        let mut mc = 0.0;
        let mut iso = [0.0; 3];
        for i in 0..n {
            let u = owen_sobol4(i, 5);
            let d = cosine_about(nrm, [u[0], u[1]]);
            assert!((dot(d, d) - 1.0).abs() < 1e-12);
            let c = dot(d, nrm);
            assert!(c >= 0.0);
            mc += c / f64::from(n);
            let s = isotropic([u[2], u[3]]);
            assert!((dot(s, s) - 1.0).abs() < 1e-12);
            for k in 0..3 {
                iso[k] += s[k] / f64::from(n);
            }
        }
        assert!((mc - 2.0 / 3.0).abs() < 1e-3, "{mc}");
        assert!(iso.iter().all(|v| v.abs() < 1e-3), "{iso:?}");
        // the absorbed fraction is continuous where the series takes over
        let (a, b) = (
            absorbed_fraction(1e-5 * (1.0 - 1e-12)),
            absorbed_fraction(1e-5),
        );
        assert!((a - b).abs() < 1e-15, "{a} {b}");
    }
}
