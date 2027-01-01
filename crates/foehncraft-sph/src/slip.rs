//! Thick liquids that slide along walls (`[wall.slip]`; step 42, wall slip).
//!
//! A wall pulls at the liquid with the stress τ = β s along itself, s the
//! velocity of the liquid against the wall (Navier 1823). The velocities
//! after the friction of a time step are those of one implicit step,
//!
//! ```text
//! (M/Δt + K + C) (v − vₙ) = F − K vₙ − C (vₙ − V),
//! ```
//!
//! with the viscosity K and the friction of the walls C, both derivatives of
//! a power, symmetric and never negative: conjugate gradients solve it.
//!
//! **The liquid.** K is the derivative of the dissipation
//! Σ V μ D:D of the rates of strain from corrected gradients over the liquid
//! alone, and of what the velocity between two particles differs from them
//! (Bonet & Lok 1999, Comput. Methods Appl. Mech. Eng. 180, for forces from
//! an energy; the difference is damped by the friction along the pairs of
//! Monaghan & Gingold 1983). Without wall particles in these sums a wall is
//! free of shear by itself.
//!
//! **The walls.** Points on the surfaces have an area A and a normal. The
//! velocity of the liquid at a point is a linear least-squares fit to the
//! liquid particles, û = Σ Φ_j v_j: no velocity of the wall, no distance and
//! no viscosity enter it. The traction A β (û − V) along the wall goes back
//! to the particles with the same weights, as finite elements put slip on a
//! boundary (Silliman & Scriven 1980, J. Comput. Phys. 34).
//!
//! The weights add up to 1 and give back the place of the point. So the
//! liquid gets what the wall loses, in force and in torque; the power of the
//! walls is the heat of the viscosity and of the slip; and a liquid that moves
//! with its walls feels nothing. All three hold for any arrangement of the
//! particles.
//!
//! What the patent search of 2027-01-01 ruled out: a velocity at the wall
//! mixed from that at a distance and that of the wall, with a weight from
//! viscosity, distance and friction (US 9,135,380 and its family).

use crate::case::{Case, Solid, Wall, WallSpec};
use crate::fill::Start;
use crate::friction::{TOLERANCE, Viscosity};
use crate::shape::Shape;
use crate::solve::{GRAIN, Load, Solver, cross, dot, total};
use crate::{Error, codes};
use foehncraft_kernels::sph::{self, PairReal};
use rayon::prelude::*;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

/// `[wall.slip]`: the friction between a wall and the liquid that slides
/// along it.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SlipSpec {
    /// β of Navier's law τ = β s (Pa s/m).
    pub friction: f64,
}

/// The friction of a wall without `[wall.slip]` where others have it, over
/// μ/Δx: what is left of the slip is a hundredth of a spacing.
const STICK: f64 = 100.0;
/// The damping of what the gradients do not see, over the friction along the
/// pairs.
const PAIRS: f64 = 0.5;
/// The wetted share of a wall point rises from 0 to 1 over this range of the
/// share of the space around it that is liquid: a flat wall under liquid has
/// a half, the edge of a layer a quarter, so that the wetted area ends there.
const WET: [f64; 2] = [0.15, 0.35];
/// The most iterations of a step.
const MOST: usize = 2000;

/// A symmetric matrix: xx, yy, zz, xy, yz, zx.
type Sym = [f64; 6];

fn of(s: &Sym, d: [f64; 3]) -> [f64; 3] {
    [
        s[0] * d[0] + s[3] * d[1] + s[5] * d[2],
        s[3] * d[0] + s[1] * d[1] + s[4] * d[2],
        s[5] * d[0] + s[4] * d[1] + s[2] * d[2],
    ]
}

/// f d d.
fn square(f: f64, d: [f64; 3]) -> Sym {
    [
        f * d[0] * d[0],
        f * d[1] * d[1],
        f * d[2] * d[2],
        f * d[0] * d[1],
        f * d[1] * d[2],
        f * d[2] * d[0],
    ]
}

/// D:D.
fn doubled(s: &Sym) -> f64 {
    s[0] * s[0] + s[1] * s[1] + s[2] * s[2] + 2.0 * (s[3] * s[3] + s[4] * s[4] + s[5] * s[5])
}

fn less(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn over<T: Send>(n: usize, f: impl Fn(usize) -> T + Sync + Send) -> Vec<T> {
    (0..n).into_par_iter().with_min_len(GRAIN).map(f).collect()
}

/// A point on the surface of a wall, at the start.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Spot {
    x: [f64; 3],
    /// The normal into the liquid.
    n: [f64; 3],
    /// Area (m²; in 2D a length).
    area: f64,
    wall: u32,
    /// The wall and its named part, as `crate::detail` numbers them.
    code: u32,
}

/// What slides at a wall: means over the last rows of the monitor.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
pub struct Sliding {
    /// Wetted area (m²; in 2D a length).
    pub wetted: f64,
    /// Mean speed of the liquid against the wall over the wetted area (m/s).
    pub speed: f64,
    /// Force of the friction on the wall (N; in 2D per metre).
    pub force: [f64; 3],
    /// Its torque about the pivot of the wall (N m).
    pub torque: [f64; 3],
    /// Power that the wall gives to the liquid by friction (W).
    pub power: f64,
    /// Heat of the friction at the wall (W).
    pub heat: f64,
}

/// The friction of the walls and of the liquid in a run that slides.
#[derive(Debug, Clone, Default, PartialEq, Serialize)]
pub struct Slides {
    /// Each wall, in case order.
    pub walls: Vec<Sliding>,
    /// Heat of the viscosity (W; in 2D per metre).
    pub viscous: f64,
}

/// The implicit step with slip.
#[derive(Debug, Clone)]
pub(crate) struct Slip {
    fluid: Viscosity,
    spots: Vec<Spot>,
    /// β of every wall; `None`: the liquid sticks.
    friction: Vec<Option<f64>>,
    /// The viscosity and the shear rate of every particle in the last step.
    pub(crate) thick: Vec<f64>,
    pub(crate) rate: Vec<f64>,
    pub(crate) last: Slides,
    pub(crate) steps: usize,
    pub(crate) iterations: usize,
}

/// A neighbour: its index, x_i − x_j and G (1 − r/2h)³.
#[derive(Clone, Copy)]
struct Near {
    j: u32,
    d: [f64; 3],
    g: f64,
}

/// A row of lists one after the other.
struct Rows<T> {
    start: Vec<usize>,
    all: Vec<T>,
}

impl<T: Send + Sync + Copy> Rows<T> {
    fn of(lists: Vec<Vec<T>>) -> Self {
        let mut start = Vec::with_capacity(lists.len() + 1);
        start.push(0);
        for l in &lists {
            start.push(start[start.len() - 1] + l.len());
        }
        Self {
            start,
            all: lists.concat(),
        }
    }

    fn row(&self, i: usize) -> &[T] {
        &self.all[self.start[i]..self.start[i + 1]]
    }
}

/// The matrix of a step.
struct Matrix {
    near: Rows<Near>,
    volume: Vec<f64>,
    viscosity: Vec<f64>,
    /// The corrected gradients, with the share to which they count.
    correct: Vec<Sym>,
    /// 2 (d + 2) [`PAIRS`].
    pairs: f64,
    /// The weights Φ of every wall point and, the other way, of every
    /// particle.
    fit: Rows<(u32, f64)>,
    back: Rows<(u32, f64)>,
    normal: Vec<[f64; 3]>,
    /// A β of every wall point (kg/s).
    grip: Vec<f64>,
}

impl Matrix {
    /// The rates of strain of the velocities `v`.
    fn strain(&self, v: &[[f64; 3]]) -> Vec<Sym> {
        over(v.len(), |i| {
            let mut s = [0.0; 6];
            for q in self.near.row(i) {
                let j = q.j as usize;
                let b = of(&self.correct[i], q.d);
                let f = self.volume[j] * q.g;
                let u = less(v[i], v[j]);
                for d in 0..3 {
                    s[d] += f * u[d] * b[d];
                }
                s[3] += 0.5 * f * (u[0] * b[1] + u[1] * b[0]);
                s[4] += 0.5 * f * (u[1] * b[2] + u[2] * b[1]);
                s[5] += 0.5 * f * (u[2] * b[0] + u[0] * b[2]);
            }
            s
        })
    }

    /// κ of a pair, and e·(v_i − v_j) less its part in the gradients, over
    /// r: the force along the pair is κ q d, twice its power κ q² r².
    fn rest(&self, i: usize, q: &Near, v: &[[f64; 3]], strain: &[Sym]) -> (f64, f64) {
        let j = q.j as usize;
        let (a, b) = (self.viscosity[i], self.viscosity[j]);
        let mu = 2.0 * a * b / (a + b).max(1e-300);
        let r2 = dot(q.d, q.d);
        let k = self.pairs * mu * self.volume[i] * self.volume[j] * q.g;
        let s: Sym = core::array::from_fn(|m| 0.5 * (strain[i][m] + strain[j][m]));
        let seen = dot(q.d, of(&s, q.d));
        (k, (dot(less(v[i], v[j]), q.d) - seen) / r2)
    }

    /// The velocity of the liquid at the wall points.
    fn at_walls(&self, v: &[[f64; 3]]) -> Vec<[f64; 3]> {
        over(self.grip.len(), |w| {
            let mut u = [0.0; 3];
            for (j, f) in self.fit.row(w) {
                for d in 0..3 {
                    u[d] += f * v[*j as usize][d];
                }
            }
            u
        })
    }

    /// The traction along the wall from the velocity against it (N).
    fn traction(&self, w: usize, u: [f64; 3]) -> [f64; 3] {
        let n = self.normal[w];
        let through = dot(u, n);
        [0, 1, 2].map(|d| self.grip[w] * (u[d] - through * n[d]))
    }

    /// Minus the forces on the particles of the velocities `v` and of the
    /// tractions at the walls.
    fn force(&self, v: &[[f64; 3]], strain: &[Sym], pull: &[[f64; 3]]) -> Vec<[f64; 3]> {
        // the stress times the volume, and what the damping along the pairs
        // adds to it
        let stress = over(v.len(), |i| {
            let f = 2.0 * self.viscosity[i] * self.volume[i];
            let mut s = strain[i].map(|d| f * d);
            for q in self.near.row(i) {
                let (k, rest) = self.rest(i, q, v, strain);
                let b = square(-0.5 * k * rest, q.d);
                for m in 0..6 {
                    s[m] += b[m];
                }
            }
            s
        });
        over(v.len(), |i| {
            let mut a = [0.0; 3];
            for q in self.near.row(i) {
                let j = q.j as usize;
                let own = of(&stress[i], of(&self.correct[i], q.d));
                let other = of(&stress[j], of(&self.correct[j], q.d));
                let (k, rest) = self.rest(i, q, v, strain);
                for d in 0..3 {
                    a[d] += q.g * (self.volume[j] * own[d] + self.volume[i] * other[d])
                        + k * rest * q.d[d];
                }
            }
            for (w, f) in self.back.row(i) {
                for d in 0..3 {
                    a[d] += f * pull[*w as usize][d];
                }
            }
            a
        })
    }

    /// K v + C v.
    fn times(&self, v: &[[f64; 3]]) -> Vec<[f64; 3]> {
        let at = self.at_walls(v);
        let pull = over(at.len(), |w| self.traction(w, at[w]));
        self.force(v, &self.strain(v), &pull)
    }

    /// Roughly the block of particle `i` on the diagonal.
    fn block(&self, i: usize) -> Sym {
        let mut b = [0.0; 6];
        for q in self.near.row(i) {
            let j = q.j as usize;
            let k = self.pairs / PAIRS * self.volume[i] * self.volume[j] * q.g;
            let mu = 0.5 * (self.viscosity[i] + self.viscosity[j]);
            let s = square(k * mu / dot(q.d, q.d), q.d);
            for m in 0..6 {
                b[m] += s[m];
            }
        }
        for (w, f) in self.back.row(i) {
            let w = *w as usize;
            let c = f * f * self.grip[w];
            let s = square(-c, self.normal[w]);
            for m in 0..6 {
                b[m] += s[m] + if m < 3 { c } else { 0.0 };
            }
        }
        b
    }
}

/// The inverse of Σ V g d d, with the share to which it counts: nothing with
/// too few neighbours.
fn correction(m: &Sym, planar: bool) -> Sym {
    let [xx, yy, mut zz, xy, yz, zx] = *m;
    if planar {
        zz += 1.0;
    }
    let (cx, cy, cz) = (yy * zz - yz * yz, yz * zx - xy * zz, xy * yz - yy * zx);
    let det = (xx * cx + xy * cy + zx * cz).max(0.0);
    // (half a space of neighbours: 0.5)
    let side = if planar { det.sqrt() } else { det.cbrt() };
    let share = ((side - 0.2) * 5.0).clamp(0.0, 1.0);
    if share == 0.0 {
        return [0.0; 6];
    }
    let f = share / det;
    [
        f * cx,
        f * (xx * zz - zx * zx),
        f * (xx * yy - xy * xy),
        f * cy,
        f * (xy * zx - xx * yz),
        f * cz,
    ]
}

/// The weights of a linear fit at a point from the offsets, in smoothing
/// lengths, and the kernels of the particles around it.
fn weights(near: &[(u32, [f64; 3], f64)], planar: bool) -> Vec<(u32, f64)> {
    let n = if planar { 3 } else { 4 };
    let all: f64 = near.iter().map(|q| q.2).sum();
    let p = |d: &[f64; 3]| [1.0, d[0], d[1], d[2]];
    let mut a = [[0.0; 5]; 4];
    for (_, d, w) in near {
        let p = p(d);
        for r in 0..n {
            for c in 0..n {
                a[r][c] += w / all * p[r] * p[c];
            }
        }
    }
    a[0][n] = 1.0;
    // elimination with pivots; too flat a cloud takes the plain mean
    let mut fine = near.len() >= n;
    for k in 0..n {
        let top = (k..n).max_by(|i, j| a[*i][k].abs().total_cmp(&a[*j][k].abs()));
        a.swap(k, top.unwrap_or(k));
        if a[k][k].abs() < 1e-3 {
            fine = false;
            break;
        }
        for r in 0..n {
            if r != k {
                let f = a[r][k] / a[k][k];
                for c in k..=n {
                    a[r][c] -= f * a[k][c];
                }
            }
        }
    }
    (near.iter())
        .map(|(j, d, w)| {
            let p = p(d);
            let f = if fine {
                (0..n).map(|k| a[k][n] / a[k][k] * p[k]).sum()
            } else {
                1.0
            };
            (*j, w / all * f)
        })
        .collect()
}

/// The points on the surfaces of the walls: the surface cuts the cells of a
/// lattice, each split into triangles (in 3D tetrahedra), and every cell
/// that is cut gives one point.
fn spots(c: &Case, start: &Start) -> Result<Vec<Spot>, Error> {
    let planar = c.sph.dimension == 2;
    let dx = c.sph.spacing;
    let size = if planar { 0.5 * dx } else { dx };
    let shapes: Vec<(Shape, Solid)> = (c.wall.iter())
        .map(|w| Ok((Shape::new(&w.shape, planar, &c.base)?, w.solid)))
        .collect::<Result<_, Error>>()?;
    let gap = |k: usize, x: [f64; 3]| {
        let d = shapes[k].0.distance(x);
        if shapes[k].1 == Solid::Inside { d } else { -d }
    };
    let mut out = Vec::new();
    const BLOCK: usize = 8;
    for (k, (shape, _)) in shapes.iter().enumerate() {
        let b = shape.bounds();
        let (lo, hi) = start.domain;
        // (off the planes of the lattice of the particles, which are those of
        // the boxes)
        let lo = [0, 1, 2].map(|d| b.0[d].max(lo[d] - dx) - 0.618 * size);
        let hi = [0, 1, 2].map(|d| b.1[d].min(hi[d] + dx) + size);
        let n = [0, 1, 2].map(|d| {
            if planar && d == 2 {
                1
            } else {
                (((hi[d] - lo[d]) / size).ceil().max(0.0) as usize).div_ceil(BLOCK)
            }
        });
        let found: Vec<Vec<Spot>> = (0..n[0] * n[1] * n[2])
            .into_par_iter()
            .map(|q| {
                let q = [q % n[0], (q / n[0]) % n[1], q / (n[0] * n[1])];
                let side = BLOCK as f64 * size;
                let at = |c: [f64; 3]| {
                    let z = if planar { 0.0 } else { lo[2] + c[2] * size };
                    [lo[0] + c[0] * size, lo[1] + c[1] * size, z]
                };
                let first = q.map(|v| (v * BLOCK) as f64);
                let middle = at(first.map(|v| v + 0.5 * BLOCK as f64));
                let mut found = Vec::new();
                if gap(k, middle).abs() > 0.9 * side {
                    return found;
                }
                for m in 0..BLOCK * BLOCK * if planar { 1 } else { BLOCK } {
                    let c = [m % BLOCK, (m / BLOCK) % BLOCK, m / (BLOCK * BLOCK)];
                    let corner = |o: usize| {
                        let x = at([0, 1, 2].map(|d| first[d] + (c[d] + ((o >> d) & 1)) as f64));
                        (x, gap(k, x))
                    };
                    let corners: Vec<_> = (0..if planar { 4 } else { 8 }).map(corner).collect();
                    if let Some(s) = cut(&corners, planar, k as u32) {
                        let inside = (0..3).all(|d| {
                            (planar && d == 2)
                                || (s.x[d] > start.domain.0[d] - 1e-9 * dx
                                    && s.x[d] < start.domain.1[d] + 1e-9 * dx)
                        });
                        let open = (0..shapes.len()).all(|o| o == k || gap(o, s.x) > 1e-3 * dx);
                        if inside && open {
                            found.push(s);
                        }
                    }
                }
                found
            })
            .collect();
        out.extend(found.concat());
    }
    Ok(out)
}

/// The point, normal and area of the surface in a cell, from its corners and
/// their distances from the wall.
fn cut(c: &[([f64; 3], f64)], planar: bool, wall: u32) -> Option<Spot> {
    if c.iter().all(|q| q.1 > 0.0) || c.iter().all(|q| q.1 <= 0.0) {
        return None;
    }
    let edge = |a: usize, b: usize| {
        let t = c[a].1 / (c[a].1 - c[b].1);
        [0, 1, 2].map(|d| c[a].0[d] + t * (c[b].0[d] - c[a].0[d]))
    };
    let (mut area, mut normal, mut centre) = (0.0, [0.0; 3], [0.0; 3]);
    let mut add = |x: [f64; 3], n: [f64; 3], out: [f64; 3]| {
        let sign = if dot(n, out) < 0.0 { -1.0 } else { 1.0 };
        let a = dot(n, n).sqrt();
        area += a;
        for d in 0..3 {
            normal[d] += sign * n[d];
            centre[d] += a * x[d];
        }
    };
    // (the path along the edges x, y, z in every order)
    let parts: &[&[usize]] = if planar {
        &[&[0, 1, 3], &[0, 2, 3]]
    } else {
        &[
            &[0, 1, 3, 7],
            &[0, 1, 5, 7],
            &[0, 2, 3, 7],
            &[0, 2, 6, 7],
            &[0, 4, 5, 7],
            &[0, 4, 6, 7],
        ]
    };
    for p in parts {
        let (wet, dry): (Vec<usize>, Vec<usize>) = p.iter().partition(|i| c[**i].1 > 0.0);
        if wet.is_empty() || dry.is_empty() {
            continue;
        }
        let out = less(c[wet[0]].0, c[dry[0]].0);
        if planar {
            let (a, b) = if wet.len() == 1 {
                (edge(wet[0], dry[0]), edge(wet[0], dry[1]))
            } else {
                (edge(wet[0], dry[0]), edge(wet[1], dry[0]))
            };
            let t = less(b, a);
            add(
                [0, 1, 2].map(|d| 0.5 * (a[d] + b[d])),
                [t[1], -t[0], 0.0],
                out,
            );
            continue;
        }
        let ring: Vec<[f64; 3]> = match (wet.len(), dry.len()) {
            (1, _) => dry.iter().map(|d| edge(wet[0], *d)).collect(),
            (_, 1) => wet.iter().map(|w| edge(*w, dry[0])).collect(),
            _ => vec![
                edge(wet[0], dry[0]),
                edge(wet[0], dry[1]),
                edge(wet[1], dry[1]),
                edge(wet[1], dry[0]),
            ],
        };
        for k in 2..ring.len() {
            let n = cross(less(ring[k - 1], ring[0]), less(ring[k], ring[0]));
            let x = [0, 1, 2].map(|d| (ring[0][d] + ring[k - 1][d] + ring[k][d]) / 3.0);
            add(x, n.map(|v| 0.5 * v), out);
        }
    }
    let l = dot(normal, normal).sqrt();
    (area > 0.0 && l > 0.0).then(|| Spot {
        x: centre.map(|v| v / area),
        n: normal.map(|v| v / l),
        area,
        wall,
        code: wall,
    })
}

/// Checks the slip tables of a case.
pub(crate) fn check(c: &Case) -> Result<(), Error> {
    let bad = |m: String| Err(Error::new(codes::SLIP, m));
    if !slides(c) {
        return Ok(());
    }
    for w in &c.wall {
        if let Some(s) = &w.slip
            && !(s.friction.is_finite() && s.friction >= 0.0)
        {
            return bad(format!(
                "wall `{}`: `slip.friction` must be a number not below 0",
                w.name
            ));
        }
    }
    let mut no = Vec::new();
    let mut add = |on: bool, what: &'static str| {
        if on {
            no.push(what);
        }
    };
    add(!c.fluids.is_empty(), "several fluids (`[fluids]`)");
    add(!c.refine.is_empty(), "`[[refine]]`");
    add(!c.nozzle.is_empty(), "`[[nozzle]]`");
    add(c.energy.is_some(), "`[energy]`");
    add(
        c.sph.walls == WallSpec::WallFunction,
        "`sph.walls = \"wall-function\"`",
    );
    add(
        c.sph.turbulence != crate::case::TurbulenceSpec::None,
        "`sph.turbulence`",
    );
    add(
        c.sph
            .viscous
            .is_some_and(|v| v != crate::case::ViscousSpec::Implicit),
        "an explicit `sph.viscous`",
    );
    add(
        c.fluid.viscosity == 0.0 && c.fluid.rheology.is_none(),
        "a liquid without viscosity",
    );
    if no.is_empty() {
        Ok(())
    } else {
        bad(format!(
            "`[wall.slip]` does not work yet with: {}",
            no.join("; ")
        ))
    }
}

/// Whether a wall of the case has a slip law.
pub(crate) fn slides(c: &Case) -> bool {
    c.wall.iter().any(|w| w.slip.is_some())
}

impl Slip {
    /// The step of a case, if a wall has a slip law.
    pub(crate) fn of(c: &Case, start: &Start) -> Result<Option<Self>, Error> {
        if !slides(c) {
            return Ok(None);
        }
        let free = c.sph.walls == WallSpec::Slip;
        let law = |w: &Wall| match &w.slip {
            Some(s) => Some(s.friction),
            None => free.then_some(0.0),
        };
        let mut points = spots(c, start)?;
        // (a point belongs to the part that holds the wall particles there,
        // half a spacing below the surface)
        let below: Vec<_> = (points.iter())
            .map(|s| [0, 1, 2].map(|d| s.x[d] - 0.5 * c.sph.spacing * s.n[d]))
            .collect();
        let mut codes: Vec<u32> = points.iter().map(|s| s.wall).collect();
        crate::detail::Named::new(c)?.mark(&below, &mut codes);
        for (s, code) in points.iter_mut().zip(codes) {
            s.code = code;
        }
        Ok(Some(Self {
            fluid: Viscosity::of(&c.materials()[0]),
            spots: points,
            friction: c.wall.iter().map(law).collect(),
            thick: Vec::new(),
            rate: Vec::new(),
            last: Slides {
                walls: vec![Sliding::default(); c.wall.len()],
                viscous: 0.0,
            },
            steps: 0,
            iterations: 0,
        }))
    }

    /// Whether the viscosity follows a law.
    pub(crate) fn laws(&self) -> bool {
        matches!(self.fluid, Viscosity::Law(..))
    }

    /// The viscosity at rest.
    pub(crate) fn still(&self) -> f64 {
        self.fluid.at(0.0)
    }
}

impl<R: PairReal> Solver<R> {
    /// The neighbours of every particle and the corrected gradients.
    fn surroundings(&self) -> (Rows<Near>, Vec<f64>, Vec<Sym>) {
        let l = &self.liquid;
        let n = l.x.len();
        let support = 2.0 * self.kernel.h;
        let grad = self.kernel.grad();
        let volume = over(n, |i| l.mass(i, self.mass) / l.rho[i]);
        let near = Rows::of(over(n, |i| {
            let (a, b) = (self.ptr[2 * i] as usize, self.ptr[2 * i + 1] as usize);
            (self.list[a..b].iter())
                .filter_map(|e| {
                    let j = sph::unpack(*e).0;
                    let d = less(l.x[i], l.x[j]);
                    let r2 = dot(d, d);
                    (j != i && r2 < support * support && r2 > 0.0).then(|| Near {
                        j: j as u32,
                        d,
                        g: grad * (1.0 - r2.sqrt() / support).powi(3),
                    })
                })
                .collect()
        }));
        let planar = self.dim == 2;
        let correct = over(n, |i| {
            let mut m = [0.0; 6];
            for q in near.row(i) {
                let s = square(volume[q.j as usize] * q.g, q.d);
                for k in 0..6 {
                    m[k] += s[k];
                }
            }
            correction(&m, planar)
        });
        (near, volume, correct)
    }

    /// The liquid around the wall points at `x`: for each the particles, the
    /// offsets from it in smoothing lengths and V W.
    fn around(&self, x: &[[f64; 3]], volume: &[f64]) -> Vec<Vec<(u32, [f64; 3], f64)>> {
        let l = &self.liquid;
        let h = self.kernel.h;
        let support = 2.0 * h;
        // the particles by cells of the support
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for p in &l.x {
            for d in 0..3 {
                lo[d] = lo[d].min(p[d]);
                hi[d] = hi[d].max(p[d]);
            }
        }
        let n = [0, 1, 2].map(|d| ((hi[d] - lo[d]) / support).max(0.0) as usize + 1);
        let cell = |p: &[f64; 3]| {
            let c = [0, 1, 2].map(|d| (((p[d] - lo[d]) / support) as usize).min(n[d] - 1));
            c[0] + n[0] * (c[1] + n[1] * c[2])
        };
        let mut first = vec![0u32; n[0] * n[1] * n[2] + 1];
        for p in &l.x {
            first[cell(p) + 1] += 1;
        }
        for c in 1..first.len() {
            first[c] += first[c - 1];
        }
        let mut next = first.clone();
        let mut order = vec![0u32; l.x.len()];
        for (i, p) in l.x.iter().enumerate() {
            let c = cell(p);
            order[next[c] as usize] = i as u32;
            next[c] += 1;
        }
        let range = |d: usize, v: f64| {
            let at = |v: f64| ((v - lo[d]) / support).floor();
            let (a, b) = (at(v - support).max(0.0), at(v + support));
            if b < 0.0 {
                0..0
            } else {
                a as usize..(b as usize + 1).min(n[d])
            }
        };
        over(x.len(), |w| {
            let mut out = Vec::new();
            for c2 in range(2, x[w][2]) {
                for c1 in range(1, x[w][1]) {
                    for c0 in range(0, x[w][0]) {
                        let c = c0 + n[0] * (c1 + n[1] * c2);
                        for j in &order[first[c] as usize..first[c + 1] as usize] {
                            let d = less(l.x[*j as usize], x[w]);
                            let r2 = dot(d, d);
                            if r2 < support * support {
                                let v = volume[*j as usize] * self.kernel.w(r2.sqrt());
                                out.push((*j, d.map(|v| v / h), v));
                            }
                        }
                    }
                }
            }
            out
        })
    }

    /// The acceleration over a step, as [`Solver::rub`] gives it, with slip
    /// at the walls. `sample`: also what slides, and the loads of the
    /// friction on the walls.
    pub(crate) fn slide(
        &mut self,
        dt: f64,
        accel: &mut [[f64; 3]],
        sample: bool,
    ) -> Result<(Vec<Load>, Vec<f64>), Error> {
        let Some(mut s) = self.slip.take() else {
            return Ok(Default::default());
        };
        let l = &self.liquid;
        let n = l.x.len();
        let mass = |i: usize| l.mass(i, self.mass);
        // the walls where they are now
        let t = self.time;
        let poses: Vec<_> = self.motions.iter().map(|m| m.pose(t)).collect();
        let placed = over(s.spots.len(), |w| {
            let p = &s.spots[w];
            let k = p.wall as usize;
            let arm = less(self.motions[k].placed(p.x, t), poses[k].at);
            let turn = cross(poses[k].omega, arm);
            (
                [0, 1, 2].map(|d| poses[k].at[d] + arm[d]),
                self.motions[k].turned(p.n, t),
                [0, 1, 2].map(|d| poses[k].velocity[d] + turn[d]),
            )
        });
        let (near, volume, correct) = self.surroundings();
        let at: Vec<[f64; 3]> = placed.iter().map(|p| p.0).collect();
        let cloud = self.around(&at, &volume);
        let planar = self.dim == 2;
        let mut m = Matrix {
            near,
            viscosity: Vec::new(),
            correct,
            pairs: PAIRS * 2.0 * (self.dim as f64 + 2.0),
            fit: Rows::of(over(at.len(), |w| weights(&cloud[w], planar))),
            back: Rows {
                start: Vec::new(),
                all: Vec::new(),
            },
            normal: placed.iter().map(|p| p.1).collect(),
            grip: Vec::new(),
            volume,
        };
        let strain = m.strain(&l.v);
        s.rate = over(n, |i| (2.0 * doubled(&strain[i])).sqrt());
        s.thick = over(n, |i| s.fluid.at(s.rate[i]));
        m.viscosity.clone_from(&s.thick);
        let wet = over(at.len(), |w| {
            let all: f64 = cloud[w].iter().map(|q| q.2).sum();
            ((all - WET[0]) / (WET[1] - WET[0])).clamp(0.0, 1.0) * s.spots[w].area
        });
        m.grip = over(at.len(), |w| {
            let beta = s.friction[s.spots[w].wall as usize].unwrap_or_else(|| {
                let (mut mu, mut all) = (0.0, 1e-300);
                for (j, _, v) in &cloud[w] {
                    mu += v * s.thick[*j as usize];
                    all += v;
                }
                STICK * mu / all * self.volume.powf(-1.0 / self.dim as f64)
            });
            beta * wet[w]
        });
        let mut back = vec![Vec::new(); n];
        for w in 0..at.len() {
            for (j, f) in m.fit.row(w) {
                back[*j as usize].push((w as u32, *f));
            }
        }
        m.back = Rows::of(back);

        // conjugate gradients for the change of the velocities
        let against = |v: &[[f64; 3]]| {
            let u = m.at_walls(v);
            over(at.len(), |w| less(u[w], placed[w].2))
        };
        let slip = against(&l.v);
        let pull = over(at.len(), |w| m.traction(w, slip[w]));
        let held = m.force(&l.v, &strain, &pull);
        let mut r = over(n, |i| [0, 1, 2].map(|d| mass(i) * accel[i][d] - held[i][d]));
        let block = over(n, |i| m.block(i));
        let g = dot(self.gravity, self.gravity);
        let least = 1e-8 * g + (1e-9 * self.c0 / dt).powi(2);
        let size = total(n, |i| {
            mass(i).powi(2) * (dot(accel[i], accel[i]) + least) + dot(r[i], r[i])
        });
        let goal = TOLERANCE.powi(2) * size;
        let mut change = vec![[0.0; 3]; n];
        let mut left = total(n, |i| dot(r[i], r[i]));
        let mut z = over(n, |i| sph::block_solve(mass(i) / dt, &block[i], r[i]));
        let mut q = z.clone();
        let mut rz = total(n, |i| dot(r[i], z[i]));
        let mut it = 0;
        while left > goal && it < MOST {
            let k = m.times(&q);
            let a = over(n, |i| [0, 1, 2].map(|d| mass(i) / dt * q[i][d] + k[i][d]));
            let alpha = rz / total(n, |i| dot(q[i], a[i]));
            (change.par_iter_mut().zip(&mut r).zip(&mut z).enumerate())
                .with_min_len(GRAIN)
                .for_each(|(i, ((x, r), z))| {
                    for d in 0..3 {
                        x[d] += alpha * q[i][d];
                        r[d] -= alpha * a[i][d];
                    }
                    *z = sph::block_solve(mass(i) / dt, &block[i], *r);
                });
            left = total(n, |i| dot(r[i], r[i]));
            let next = total(n, |i| dot(r[i], z[i]));
            let beta = next / rz;
            rz = next;
            (q.par_iter_mut().zip(&z))
                .with_min_len(GRAIN)
                .for_each(|(q, z)| {
                    for d in 0..3 {
                        q[d] = z[d] + beta * q[d];
                    }
                });
            it += 1;
        }
        if !left.is_finite() {
            return Err(Error::new(
                codes::DIVERGED,
                format!(
                    "step {}, t = {:.4e} s: the implicit step with wall slip found no velocities",
                    self.step, self.time
                ),
            ));
        }
        s.steps += 1;
        s.iterations += it;
        (accel.par_iter_mut().zip(&change))
            .with_min_len(GRAIN)
            .for_each(|(a, c)| *a = c.map(|v| v / dt));
        let (mut loads, mut shares) = (Vec::new(), Vec::new());
        if sample || self.detail.is_some() {
            let v = over(n, |i| [0, 1, 2].map(|d| l.v[i][d] + change[i][d]));
            let slip = against(&v);
            let pull = over(at.len(), |w| m.traction(w, slip[w]));
            // (with the numbers of `crate::detail` in every step: the budget
            // of the angular momentum needs them)
            loads = vec![Load::default(); self.motions.len()];
            shares = vec![0.0; self.share_width()];
            let pivots: Vec<_> = poses.iter().map(|p| p.at).collect();
            for (w, f) in pull.iter().enumerate().filter(|(w, _)| wet[*w] > 0.0) {
                let flat = |v: [f64; 3]| [v[0], v[1], v[2], 0.0];
                let face = sph::face_of(flat(placed[w].1), flat(placed[w].2));
                let on = (s.spots[w].code, face);
                self.rubbed((&mut loads, &mut shares), &pivots, at[w], on, *f);
            }
            if sample {
                let strain = m.strain(&v);
                let mut walls: Vec<Sliding> = (loads.iter())
                    .map(|l| Sliding {
                        force: l.force,
                        torque: l.torque,
                        ..Default::default()
                    })
                    .collect();
                for (w, f) in pull.iter().enumerate() {
                    let o = &mut walls[s.spots[w].wall as usize];
                    let through = dot(slip[w], placed[w].1);
                    let speed = (dot(slip[w], slip[w]) - through * through).max(0.0).sqrt();
                    o.wetted += wet[w];
                    o.speed += wet[w] * speed;
                    o.heat += dot(*f, slip[w]);
                    o.power -= dot(*f, placed[w].2);
                }
                for o in &mut walls {
                    o.speed /= o.wetted.max(1e-300);
                }
                let viscous = total(n, |i| {
                    let own = 2.0 * m.viscosity[i] * m.volume[i] * doubled(&strain[i]);
                    let pairs: f64 = (m.near.row(i).iter())
                        .map(|q| {
                            let (k, rest) = m.rest(i, q, &v, &strain);
                            0.5 * k * rest * rest * dot(q.d, q.d)
                        })
                        .sum();
                    own + pairs
                });
                s.last = Slides { walls, viscous };
            }
        }
        self.slip = Some(s);
        Ok((loads, shares))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    fn points(dimension: usize, shape: &str, upper: &str) -> Vec<Spot> {
        let text = format!(
            "case_format = \"sph-0.1\"\n[sph]\ndimension = {dimension}\nspacing = 0.05\n\
             max_speed = 1.0\n[fluid]\ndensity = 1.0\nviscosity = 1.0\n[[fill]]\n\
             shape = \"box\"\nlower = [-1.0, -1.0, -1.0]\nupper = {upper}\n\
             [[wall]]\nname = \"body\"\nshape = \"{shape}\"\n\
             center = [0.03, 0.01, 0.02]\nradius = 0.5\n[wall.slip]\nfriction = 1.0\n\
             [time]\nend = 1.0\n"
        );
        let c = Case::from_toml(&text, std::path::Path::new(".")).unwrap();
        spots(&c, &crate::fill::start(&c).unwrap()).unwrap()
    }

    /// The points of a round wall have its area and its normals.
    #[test]
    fn the_points_of_a_wall_have_its_area() {
        let circle = points(2, "cylinder", "[1.0, 1.0, 0.0]");
        let ball = points(3, "sphere", "[1.0, 1.0, 1.0]");
        for (all, area) in [(circle, PI), (ball, PI)] {
            let sum: f64 = all.iter().map(|s| s.area).sum();
            assert!((sum / area - 1.0).abs() < 0.01, "{sum}");
            let net = [0, 1, 2].map(|d| all.iter().map(|s| s.area * s.n[d]).sum::<f64>());
            assert!(dot(net, net).sqrt() < 1e-2 * area, "{net:?}");
            for s in &all {
                let r = less(s.x, [0.03, 0.01, if s.x[2] == 0.0 { 0.0 } else { 0.02 }]);
                assert!(dot(s.n, r) > 0.97 * 0.5, "{s:?}");
            }
        }
    }
}
