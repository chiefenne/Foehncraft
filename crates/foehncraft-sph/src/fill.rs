//! The particles at the start.
//!
//! **Lattice**: the points of a cubic lattice that lie in the liquid, and
//! those in the walls up to the depth of the kernel. Exact for boxes whose
//! sides are multiples of the spacing, with steps on curved walls.
//!
//! **Packed**: the lattice points of the liquid, of the walls and of the
//! space around the liquid relax together under a constant background
//! pressure, each kept on its side of the surfaces and half a spacing away
//! from them. This is the body-fitted relaxation on a signed distance of
//! Zhu et al. (2021, J. Comput. Phys. 439) and Yu, Zhu & Hu (2022,
//! arXiv:2209.04424), with the walls packed in the same pass as in
//! arXiv:2506.21206. It is also the blue-noise
//! sampling of computer graphics by an SPH relaxation (Jiang et al. 2015,
//! ACM Trans. Graph. 34).

use crate::case::{Case, Solid, StartSpec};
use crate::grid::Grid;
use crate::shape::{Shape, norm};
use crate::{Error, codes};
use rayon::prelude::*;
use serde::Serialize;

/// The Wendland C2 kernel.
#[derive(Debug, Clone, Copy)]
pub struct Kernel {
    /// Smoothing length h.
    pub h: f64,
    /// Leading factor α_d.
    pub alpha: f64,
}

impl Kernel {
    /// The kernel in `dim` dimensions.
    pub fn new(h: f64, dim: usize) -> Self {
        use std::f64::consts::PI;
        let alpha = if dim == 2 {
            7.0 / (4.0 * PI * h * h)
        } else {
            21.0 / (16.0 * PI * h * h * h)
        };
        Self { h, alpha }
    }

    /// W at the distance `r`.
    pub fn w(&self, r: f64) -> f64 {
        let q = r / self.h;
        let f = (1.0 - 0.5 * q).max(0.0);
        self.alpha * f.powi(4) * (2.0 * q + 1.0)
    }

    /// G of ∇W = −G (1 − r/2h)³ r_ij.
    pub fn grad(&self) -> f64 {
        5.0 * self.alpha / (self.h * self.h)
    }
}

/// How good a start is, over the liquid particles.
#[derive(Debug, Clone, Copy, Default, Serialize, schemars::JsonSchema)]
pub struct Quality {
    /// Root mean square of Σ V W − 1.
    pub density_rms: f64,
    /// Largest |Σ V W − 1|.
    pub density_max: f64,
    /// Root mean square of h |Σ V ∇W|.
    pub gradient_rms: f64,
    /// Largest h |Σ V ∇W|.
    pub gradient_max: f64,
    /// How far the first particles on both sides of a surface are from half
    /// a spacing off it, root mean square over the spacing: 0 on a surface
    /// that the particles follow, 0.29 on one that cuts through a lattice.
    pub surface_rms: f64,
    /// Relaxation steps.
    pub steps: usize,
}

/// A wall particle.
#[derive(Debug, Clone, Copy)]
pub struct WallParticle {
    /// Position.
    pub x: [f64; 3],
    /// Unit normal into the liquid.
    pub n: [f64; 3],
    /// Depth below the surface.
    pub depth: f64,
    /// Index of its `[[wall]]`.
    pub wall: u32,
}

/// The particles of a start.
#[derive(Debug, Clone)]
pub struct Start {
    /// Positions of the liquid.
    pub x: Vec<[f64; 3]>,
    /// Velocities of the liquid.
    pub v: Vec<[f64; 3]>,
    /// Wall particles.
    pub walls: Vec<WallParticle>,
    /// Volume of a particle.
    pub volume: f64,
    /// The kernel.
    pub kernel: Kernel,
    /// Quality of the start.
    pub quality: Quality,
    /// The space the liquid may reach.
    pub domain: ([f64; 3], [f64; 3]),
}

/// The shapes of a case.
struct Shapes {
    fills: Vec<Shape>,
    walls: Vec<(Shape, Solid)>,
}

/// The side of the surfaces a particle stays on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Side {
    Liquid,
    Wall,
    /// Around the liquid; packed with it, then dropped.
    Around,
}

impl Shapes {
    /// Depth in the solid (negative outside of it), and the wall.
    fn depth(&self, x: [f64; 3]) -> (f64, u32) {
        let mut best = (f64::NEG_INFINITY, 0);
        for (k, (s, solid)) in self.walls.iter().enumerate() {
            let d = s.distance(x);
            let d = if *solid == Solid::Inside { -d } else { d };
            if d > best.0 {
                best = (d, k as u32);
            }
        }
        best
    }

    /// Depth in the filled shapes, and the `[[fill]]`.
    fn filled(&self, x: [f64; 3]) -> (f64, usize) {
        let mut best = (f64::NEG_INFINITY, 0);
        for (k, s) in self.fills.iter().enumerate() {
            let d = -s.distance(x);
            if d > best.0 {
                best = (d, k);
            }
        }
        best
    }

    /// Distance to the edge of a side, positive on it.
    fn room(&self, side: Side, x: [f64; 3]) -> f64 {
        match side {
            Side::Wall => self.depth(x).0,
            Side::Liquid => self.filled(x).0.min(-self.depth(x).0),
            Side::Around => (-self.filled(x).0).min(-self.depth(x).0),
        }
    }
}

/// The corners of the lattice (every finite bound of the shapes), and the
/// point it starts from.
fn extent(sh: &Shapes) -> Result<[[f64; 3]; 3], Error> {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    let mut anchor = None;
    let mut grow = |b: ([f64; 3], [f64; 3])| {
        for d in 0..3 {
            if b.0[d].is_finite() {
                lo[d] = lo[d].min(b.0[d]);
            }
            if b.1[d].is_finite() {
                hi[d] = hi[d].max(b.1[d]);
            }
        }
    };
    for (s, solid) in &sh.walls {
        let b = s.bounds();
        if *solid == Solid::Outside && anchor.is_none() && b.0.iter().all(|v| v.is_finite()) {
            anchor = Some(b.0);
        }
        grow(b);
    }
    for s in &sh.fills {
        grow(s.bounds());
    }
    if (0..3).any(|d| !(lo[d].is_finite() && hi[d].is_finite())) {
        return Err(Error::new(
            codes::FILL,
            "the shapes are endless in one direction: give a cylinder a `length`",
        ));
    }
    Ok([lo, hi, anchor.unwrap_or(lo)])
}

/// Places the particles of a case.
pub fn start(c: &Case) -> Result<Start, Error> {
    let s = &c.sph;
    let (dim, dx) = (s.dimension, s.spacing);
    let planar = dim == 2;
    let kernel = Kernel::new(s.smoothing() * dx, dim);
    let support = 2.0 * kernel.h;
    let sh = Shapes {
        fills: c
            .fill
            .iter()
            .map(|f| Shape::new(&f.shape, planar, &c.base))
            .collect::<Result<_, _>>()?,
        walls: c
            .wall
            .iter()
            .map(|w| Ok((Shape::new(&w.shape, planar, &c.base)?, w.solid)))
            .collect::<Result<_, Error>>()?,
    };
    let [lo, hi, anchor] = extent(&sh)?;
    // walls as deep as the kernel; packing holds a second depth at rest
    let deep = support + 0.5 * dx;
    let packed = s.start == StartSpec::Packed;
    let band = if packed { deep + support } else { deep };
    let mut first = [0i64; 3];
    let mut count = [1usize; 3];
    let mut total = 1.0;
    for d in 0..dim {
        let a = ((lo[d] - band - anchor[d]) / dx).floor();
        let b = ((hi[d] + band - anchor[d]) / dx).ceil();
        total *= b - a;
        first[d] = a as i64;
        count[d] = (b - a) as usize;
    }
    if total.is_nan() || total >= 2e10 {
        return Err(Error::new(
            codes::FILL,
            format!("{total:.1e} lattice points to look at: the spacing is too small"),
        ));
    }
    let point = |i: usize, j: usize, k: usize| {
        let mut x = [0.0; 3];
        for (d, n) in [i, j, k].into_iter().enumerate().take(dim) {
            x[d] = anchor[d] + ((first[d] + n as i64) as f64 + 0.5) * dx;
        }
        x
    };
    let rows: Vec<Vec<([f64; 3], Side, f64)>> = (0..count[1] * count[2])
        .into_par_iter()
        .map(|r| {
            let mut out = Vec::new();
            for i in 0..count[0] {
                let x = point(i, r % count[1], r / count[1]);
                let depth = sh.depth(x).0;
                if depth > 0.0 {
                    if depth <= band {
                        out.push((x, Side::Wall, depth));
                    }
                } else {
                    let f = sh.filled(x).0;
                    if f > 0.0 {
                        out.push((x, Side::Liquid, f.min(-depth)));
                    } else if packed && -f <= band {
                        out.push((x, Side::Around, (-f).min(-depth)));
                    }
                }
            }
            out
        })
        .collect();
    let mut pts: Vec<([f64; 3], Side, f64)> = rows.into_iter().flatten().collect();
    let volume = dx.powi(dim as i32);
    let steps = if packed {
        // always with the same kernel: a wider one feels the rows at the
        // walls less and leaves them farther from the surface
        relax(&sh, &mut pts, dx, Kernel::new(1.3 * dx, dim), volume, deep)?
    } else {
        0
    };
    let mut quality = measure(&pts, kernel, volume, support)?;
    quality.steps = steps;
    let near: Vec<f64> = pts
        .iter()
        .filter(|p| p.1 != Side::Around && p.2 < dx)
        .map(|p| (p.2 / dx - 0.5).powi(2))
        .collect();
    quality.surface_rms = (near.iter().sum::<f64>() / near.len().max(1) as f64).sqrt();

    let mut out = Start {
        x: Vec::new(),
        v: Vec::new(),
        walls: Vec::new(),
        volume,
        kernel,
        quality,
        domain: (lo, hi),
    };
    for (x, side, _) in &pts {
        match side {
            Side::Liquid => {
                out.x.push(*x);
                out.v.push(c.fill[sh.filled(*x).1].velocity);
            }
            Side::Wall => {
                let (depth, wall) = sh.depth(*x);
                if depth <= deep {
                    let (shape, solid) = &sh.walls[wall as usize];
                    let n = shape.normal(*x, 1e-4 * dx);
                    let sign = if *solid == Solid::Inside { 1.0 } else { -1.0 };
                    out.walls.push(WallParticle {
                        x: *x,
                        n: n.map(|v| v * sign),
                        depth,
                        wall,
                    });
                }
            }
            Side::Around => {}
        }
    }
    if out.x.is_empty() {
        return Err(Error::new(
            codes::FILL,
            "no particle lies in the liquid: check the `[[fill]]` shapes, the walls and the spacing",
        ));
    }
    let most = foehncraft_kernels::sph::MAX_PARTICLES;
    if out.x.len() > most || out.walls.len() > most {
        return Err(Error::new(
            codes::FILL,
            format!(
                "{} liquid and {} wall particles; at most {most} of each fit",
                out.x.len(),
                out.walls.len()
            ),
        ));
    }
    out.domain = domain(c, &sh, lo, hi, dx, planar);
    Ok(out)
}

/// The space the liquid may reach.
fn domain(
    c: &Case,
    sh: &Shapes,
    lo: [f64; 3],
    hi: [f64; 3],
    dx: f64,
    planar: bool,
) -> ([f64; 3], [f64; 3]) {
    let (mut a, mut b) = if let Some([a, b]) = c.sph.domain {
        (a, b)
    } else if sh.walls.iter().any(|w| w.1 == Solid::Outside) {
        (lo, hi)
    } else {
        let m = norm([hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]]);
        (lo.map(|v| v - m), hi.map(|v| v + m))
    };
    for d in 0..3 {
        a[d] -= dx;
        b[d] += dx;
    }
    if planar {
        (a[2], b[2]) = (-dx, dx);
    }
    (a, b)
}

/// The search cells, the cell of every point, the first entry of every cell
/// and the points in the order of the cells.
type Cells = (Grid, Vec<u32>, Vec<u32>, Vec<u32>);

/// Σ V W and Σ V ∇W of a point.
type Sums = (f64, [f64; 3]);

/// Points sorted into cells of the size of the support.
fn cells(pts: &[([f64; 3], Side, f64)], support: f64) -> Result<Cells, Error> {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for (x, _, _) in pts {
        for d in 0..3 {
            lo[d] = lo[d].min(x[d]);
            hi[d] = hi[d].max(x[d]);
        }
    }
    let m = 0.01 * support;
    let grid = Grid::new(lo.map(|v| v - m), hi.map(|v| v + m), support)
        .ok_or_else(|| Error::new(codes::FILL, "too many search cells for the start"))?;
    let cell: Vec<u32> = pts
        .par_iter()
        .map(|p| grid.cell(p.0).map_or(0, |c| grid.index(c) as u32))
        .collect();
    let (start, order) = grid.sort(&cell);
    Ok((grid, cell, start, order))
}

/// Σ V W and Σ V ∇W of every point (`None` of `skip` points).
fn sums(
    pts: &[([f64; 3], Side, f64)],
    k: Kernel,
    volume: f64,
    skip: impl Fn(usize) -> bool + Sync,
) -> Result<Vec<Option<Sums>>, Error> {
    let support = 2.0 * k.h;
    let (grid, cell, start, order) = cells(pts, support)?;
    let g = k.grad();
    Ok(pts
        .par_iter()
        .enumerate()
        .map(|(i, p)| {
            if skip(i) {
                return None;
            }
            let (mut w, mut a) = (0.0, [0.0; 3]);
            for (c, _) in grid.around(grid.coordinates(cell[i] as usize)) {
                for &j in &order[start[c] as usize..start[c + 1] as usize] {
                    let q = pts[j as usize].0;
                    let d = [p.0[0] - q[0], p.0[1] - q[1], p.0[2] - q[2]];
                    let r = norm(d);
                    if r < support {
                        w += volume * k.w(r);
                        let f = volume * g * (1.0 - r / support).powi(3);
                        for m in 0..3 {
                            a[m] -= f * d[m];
                        }
                    }
                }
            }
            Some((w, a))
        })
        .collect())
}

/// Relaxes the points; returns the number of steps.
fn relax(
    sh: &Shapes,
    pts: &mut [([f64; 3], Side, f64)],
    dx: f64,
    k: Kernel,
    volume: f64,
    deep: f64,
) -> Result<usize, Error> {
    const STEPS: usize = 400;
    // the outer half of the band holds the rest in place
    let held: Vec<bool> = pts
        .iter()
        .map(|p| p.1 != Side::Liquid && p.2 > deep)
        .collect();
    // first onto their side of the surfaces
    let settle = |p: &mut ([f64; 3], Side, f64)| {
        for _ in 0..4 {
            p.2 = sh.room(p.1, p.0);
            let lack = 0.5 * dx - p.2;
            if lack <= 1e-9 * dx {
                break;
            }
            let e = 1e-4 * dx;
            let mut g = [0.0; 3];
            for (d, v) in g.iter_mut().enumerate() {
                let (mut a, mut b) = (p.0, p.0);
                a[d] -= e;
                b[d] += e;
                *v = sh.room(p.1, b) - sh.room(p.1, a);
            }
            let l = norm(g);
            if l == 0.0 {
                break;
            }
            for d in 0..3 {
                p.0[d] += lack * g[d] / l;
            }
        }
    };
    pts.par_iter_mut()
        .zip(&held)
        .filter(|(_, h)| !**h)
        .for_each(|(p, _)| settle(p));
    for step in 0..STEPS {
        let s = sums(pts, k, volume, |i| held[i])?;
        // a step that shrinks, so that the points come to rest
        let gain = 0.2 * k.h * k.h * (1.0 - 0.7 * step as f64 / STEPS as f64);
        let largest = pts
            .par_iter_mut()
            .zip(&s)
            .map(|(p, s)| {
                let Some((_, a)) = s else { return 0.0 };
                let mut d = a.map(|v| -gain * v);
                let l = norm(d);
                let cap = 0.1 * dx;
                if l > cap {
                    d = d.map(|v| v * cap / l);
                }
                for m in 0..3 {
                    p.0[m] += d[m];
                }
                // the distance changes by no more than the step: look at the
                // surfaces only when the point can have reached one
                p.2 -= l.min(cap);
                if p.2 < 0.5 * dx {
                    settle(p);
                }
                l.min(cap)
            })
            .reduce(|| 0.0, f64::max);
        if largest < 1e-4 * dx {
            return Ok(step + 1);
        }
    }
    Ok(STEPS)
}

/// The quality of the liquid particles a kernel away from the free surface.
fn measure(
    pts: &[([f64; 3], Side, f64)],
    k: Kernel,
    volume: f64,
    support: f64,
) -> Result<Quality, Error> {
    let has_around = pts.iter().any(|p| p.1 == Side::Around);
    let s = sums(pts, k, volume, |i| pts[i].1 != Side::Liquid)?;
    let mut q = Quality::default();
    let mut n = 0.0;
    for (w, a) in s.into_iter().flatten() {
        let g = k.h * norm(a);
        // without points around the liquid its free surface is no error of
        // the start: leave out what the kernel cuts off
        if !has_around && g > 0.5 / support * k.h {
            continue;
        }
        let e = (w - 1.0).abs();
        q.density_rms += e * e;
        q.gradient_rms += g * g;
        q.density_max = q.density_max.max(e);
        q.gradient_max = q.gradient_max.max(g);
        n += 1.0;
    }
    if n > 0.0 {
        q.density_rms = (q.density_rms / n).sqrt();
        q.gradient_rms = (q.gradient_rms / n).sqrt();
    }
    Ok(q)
}
