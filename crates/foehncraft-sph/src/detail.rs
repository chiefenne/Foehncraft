//! The loads on the walls in shares, the wetted walls, the empty spaces and
//! the angular momentum of the liquid (step 40, stage S13, D612). Outputs
//! only: a run has the same bits with and without them.
//!
//! - The load on a wall, by named parts of the wall, by faces (still,
//!   leading, trailing, sliding: how the wall moves against its own normal)
//!   and by kinds (the push of the pressure, its suction, the friction, the
//!   surface tension): the sums of the pair forces that `sph.csv` has as a
//!   whole ([`Layout`], [`Shares`]).
//! - The wetted share of a part: the share of its face that has liquid
//!   within one particle spacing ([`PartRow`]).
//! - The empty spaces: the connected regions without liquid on cells of
//!   the finest particle spacing of the case, with every particle spread
//!   over them as a tent of its own size, each region open to the outside
//!   of the liquid or closed in by liquid and walls ([`Gaps`]).
//! - The angular momentum of the liquid about an axis and what changes it:
//!   the walls, the weight, and a rest that is the error of the budget
//!   ([`Budget`]).

use crate::case::Case;
use crate::shape::{Shape, norm};
use crate::solve::{Frame, Load, cross, dot};
use crate::{Error, codes};
use foehncraft_kernels::sph;
use foehncraft_kernels::sph_step::{FACES, PART_SHIFT, SHARES, WALL, bin_of};
use rayon::prelude::*;
use std::fmt::Write;

/// The most named parts of a wall.
pub const MOST_PARTS: usize = 15;
/// Particles of a block of the sums of the angular momentum.
const BLOCK: usize = 4096;

/// Names of the kinds of a share, in the order of their numbers.
pub const KINDS: [&str; 4] = ["push", "suction", "friction", "surface"];

/// Names of the faces, in the order of `foehncraft_kernels::sph::face_of`.
pub const FACE_NAMES: [&str; FACES] = ["still", "leading", "trailing", "sliding"];

/// Name of the part of a wall without named parts, and of what the named
/// parts of a wall leave over.
pub const WHOLE: [&str; 2] = ["all", "rest"];

/// The named parts of the walls: which part a wall particle belongs to.
#[derive(Default)]
pub(crate) struct Named {
    /// The shapes of the parts of every wall, and whether a part is what
    /// lies outside of its shape.
    shapes: Vec<Vec<(Shape, bool)>>,
}

impl Named {
    /// The named parts of a case.
    pub(crate) fn new(c: &Case) -> Result<Self, Error> {
        let planar = c.sph.dimension == 2;
        let shapes = (c.wall.iter())
            .map(|w| {
                (w.part.iter())
                    .map(|p| Ok((Shape::new(&p.shape, planar, &c.base)?, p.outside)))
                    .collect::<Result<Vec<_>, Error>>()
            })
            .collect::<Result<Vec<_>, Error>>()?;
        Ok(Self { shapes })
    }

    /// Writes the part of every wall particle into its number: the wall in
    /// the bits of [`WALL`], the part above them (0: none; else the first
    /// part that holds the place at rest `x0`, counted from 1).
    pub(crate) fn mark(&self, x0: &[[f64; 3]], wall: &mut [u32]) {
        for (x, w) in x0.iter().zip(wall) {
            let b = *w & WALL;
            let part = self.shapes.get(b as usize).and_then(|parts| {
                let holds = |(s, outside): &(Shape, bool)| (s.distance(*x) <= 0.0) != *outside;
                parts.iter().position(holds)
            });
            *w = b | (part.map_or(0, |k| k as u32 + 1) << PART_SHIFT);
        }
    }
}

/// The wall of the number of a wall particle.
pub(crate) fn wall_of(code: u32) -> usize {
    (code & WALL) as usize
}

/// Where the shares of the loads are kept: a bin for every face of every
/// part of every wall, [`SHARES`] numbers each, and at the end the torque of
/// the liquid on all walls about the point of the budget. A wall at rest
/// has one face, a wall that moves [`FACES`].
#[derive(Debug, Clone, PartialEq)]
pub struct Layout {
    /// First bin and number of faces of every wall
    /// (`foehncraft_kernels::sph_step::bin_of`).
    pub first: Vec<u32>,
    /// Names of the parts of every wall: what the named parts leave over
    /// first, then the named parts.
    pub parts: Vec<Vec<String>>,
    /// Names of the walls.
    pub walls: Vec<String>,
    /// Point on the axis of the angular momentum.
    pub about: [f64; 3],
    /// Unit axis of the angular momentum.
    pub axis: [f64; 3],
}

impl Layout {
    /// The layout of a case; `None` without walls or with
    /// `output.loads = false`.
    pub fn new(c: &Case) -> Option<Self> {
        if c.wall.is_empty() || !c.output.loads {
            return None;
        }
        let mut first = Vec::new();
        let mut bins = 0;
        for w in &c.wall {
            let moves = w.velocity != [0.0; 3] || w.omega != [0.0; 3];
            let faces = if moves { FACES as u32 } else { 1 };
            first.extend([bins, faces]);
            bins += faces * (w.part.len() + 1) as u32;
        }
        let parts = (c.wall.iter())
            .map(|w| {
                let whole = WHOLE[usize::from(!w.part.is_empty())];
                (std::iter::once(whole.to_string()))
                    .chain(w.part.iter().map(|p| p.name.clone()))
                    .collect()
            })
            .collect();
        let (axis, about) = axis_of(c);
        Some(Self {
            first,
            parts,
            walls: c.wall.iter().map(|w| w.name.clone()).collect(),
            about,
            axis,
        })
    }

    /// Number of bins.
    pub fn bins(&self) -> usize {
        (self.parts.iter().enumerate())
            .map(|(w, p)| self.first[2 * w + 1] as usize * p.len())
            .sum()
    }

    /// Numbers of a sample: [`SHARES`] for each bin, and the torque about
    /// the point of the budget.
    pub fn width(&self) -> usize {
        SHARES * self.bins() + 3
    }

    /// The bin of a wall particle with the number `code` and the face
    /// `face`.
    pub fn bin(&self, code: u32, face: u32) -> usize {
        bin_of(&self.first, code, face)
    }

    /// The loads on the walls as the sums of their shares.
    pub fn totals(&self, shares: &[f64]) -> Vec<Load> {
        let mut out = vec![Load::default(); self.walls.len()];
        for bin in 0..self.bins() {
            let to = &mut out[self.of(bin).0];
            for k in 0..KINDS.len() {
                let v = &shares[SHARES * bin + 6 * k..][..6];
                for d in 0..3 {
                    to.force[d] += v[d];
                    to.torque[d] += v[3 + d];
                }
            }
        }
        out
    }

    /// Wall, part and face of a bin.
    pub fn of(&self, bin: usize) -> (usize, usize, usize) {
        let walls = self.walls.len();
        let wall = (0..walls)
            .rev()
            .find(|w| self.first[2 * w] as usize <= bin)
            .unwrap_or(0);
        let k = bin - self.first[2 * wall] as usize;
        let faces = self.first[2 * wall + 1] as usize;
        (wall, k / faces, k % faces)
    }
}

/// Axis and point of the angular momentum of the liquid: `[output.budget]`,
/// else the axis of the first wall that turns, else the third axis through
/// the origin.
pub fn axis_of(c: &Case) -> ([f64; 3], [f64; 3]) {
    let unit = |a: [f64; 3]| {
        let n = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
        a.map(|v| v / n)
    };
    if let Some(b) = &c.output.budget {
        return (unit(b.axis), b.point);
    }
    match c.wall.iter().find(|w| w.omega != [0.0; 3]) {
        Some(w) => (unit(w.omega), w.pivot),
        None => ([0.0, 0.0, 1.0], [0.0; 3]),
    }
}

/// The loads on the walls in shares, as a mean of samples: the numbers of
/// a [`Layout`].
#[derive(Debug, Clone, PartialEq)]
pub struct Shares {
    /// [`SHARES`] numbers for each bin, then the torque of the liquid on
    /// all walls about the point of the budget.
    pub numbers: Vec<f64>,
}

impl Shares {
    /// The load of a kind ([`KINDS`]) on a bin.
    pub fn load(&self, bin: usize, kind: usize) -> Load {
        let at = SHARES * bin + 6 * kind;
        let v = &self.numbers[at..at + 6];
        Load {
            force: [v[0], v[1], v[2]],
            torque: [v[3], v[4], v[5]],
        }
    }
}

/// The torque of the liquid on all walls about the point of the budget: the
/// last three numbers of the shares of a sample.
pub(crate) fn about_of(shares: &[f64]) -> [f64; 3] {
    let n = shares.len();
    [shares[n - 3], shares[n - 2], shares[n - 1]]
}

/// What a solver has gathered for a row of the monitor.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Sampled {
    /// The mean shares of the loads since the row before (the numbers of a
    /// [`Layout`]); empty without a new sample.
    pub shares: Vec<f64>,
    /// The torque of the liquid on all walls about the point of the budget,
    /// times the time step, summed over every step since the row before
    /// (N m s).
    pub impulse: [f64; 3],
    /// The time of those steps (s).
    pub span: f64,
}

/// Checks the numbers of wall particles of a restart file.
pub(crate) fn check_walls(wall: &[u32], walls: usize) -> Result<(), Error> {
    if wall.iter().any(|w| wall_of(*w) >= walls) {
        return Err(Error::new(
            codes::RESTART,
            "the restart file has no particles, or a wall particle without a wall",
        ));
    }
    Ok(())
}

/// The state of a run that the numbers of this module are taken from.
#[derive(Debug, Clone)]
pub struct Probe {
    /// The particles, the liquid first, then the walls.
    pub frame: Frame,
    /// Unit normals of the wall particles into the liquid, as they stand.
    pub normal: Vec<[f64; 3]>,
    /// Depths of the wall particles below the face of their wall.
    pub depth: Vec<f64>,
    /// Numbers of the wall particles: wall and named part.
    pub code: Vec<u32>,
    /// Mass of a liquid particle of a run with one size and one fluid.
    pub mass: f64,
    /// Masses of the liquid particles, else.
    pub m: Vec<f64>,
    /// Volume of a particle at rest, where the frame has none of its own.
    pub volume: f64,
}

impl Probe {
    fn mass(&self, i: usize) -> f64 {
        self.m.get(i).copied().unwrap_or(self.mass)
    }

    fn volume(&self, i: usize) -> f64 {
        self.frame.volume.get(i).copied().unwrap_or(self.volume)
    }
}

/// A part of a wall at a time: a row of `sph_loads.csv`.
#[derive(Debug, Clone, PartialEq)]
pub struct PartRow {
    /// Wall, part and face (indices of the [`Layout`]).
    pub at: (usize, usize, usize),
    /// Area of the face of the part (m²; m in 2D).
    pub area: f64,
    /// Share of the area with liquid within one particle spacing.
    pub wetted: f64,
    /// The mean load since the row before, by [`KINDS`]; `None` without a
    /// new sample.
    pub loads: Option<[Load; 4]>,
}

/// The empty spaces at a time: a row of `sph_gaps.csv`.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Gaps {
    /// Size of the cells of the count (m).
    pub cell: f64,
    /// Regions open to the air around the liquid.
    pub open: usize,
    /// Regions closed in by liquid, or by liquid and walls.
    pub closed: usize,
    /// Volume of the open regions (m³; m² in 2D).
    pub open_volume: f64,
    /// Volume of the closed regions.
    pub closed_volume: f64,
    /// Volume of the largest closed region.
    pub largest_closed: f64,
    /// Volume of the liquid: that of its particles.
    pub liquid_volume: f64,
    /// Volume of the cells with liquid: the space that the liquid takes up.
    /// What it has more than the volume of the liquid is the room between
    /// the particles of a liquid that has swollen.
    pub occupied_volume: f64,
}

/// The angular momentum of the liquid at a time: a row of `sph_budget.csv`.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Budget {
    /// Angular momentum about the axis (kg m²/s; per metre in 2D).
    pub momentum: f64,
    /// Its rate since the row before (N m), and what gave it: the torque of
    /// the walls on the liquid (the mean over every step, weighted with the
    /// time steps), the torque of the weight (the mean of the two rows) and
    /// the rest: what the pair forces inside the liquid, the shifting and
    /// particles that leave add or take, which an exact scheme keeps at
    /// zero. `None` in the first row of a run.
    pub terms: Option<[f64; 4]>,
}

/// The numbers of a row of the monitor.
#[derive(Debug, Clone, PartialEq)]
pub struct Row {
    /// Step.
    pub step: usize,
    /// Time (s).
    pub time: f64,
    /// The parts of the walls that have a face or a load.
    pub parts: Vec<PartRow>,
    /// The empty spaces (`output.gaps`).
    pub gaps: Option<Gaps>,
    /// The angular momentum.
    pub budget: Budget,
}

/// Fields of the particle files, for every particle of a frame.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Fields {
    /// 1: a wall particle at the face of its wall with liquid within one
    /// particle spacing; else 0.
    pub wetted: Vec<f64>,
    /// Pressure of the liquid at the wall particles at the face of a wall
    /// (Pa; 0 where dry, and at the liquid).
    pub wall_pressure: Vec<f64>,
    /// 0: no empty space beside the particle; 1: an open region; 2: a
    /// closed region.
    pub region: Vec<f64>,
}

/// Search cells over points.
struct Cells {
    origin: [f64; 3],
    size: f64,
    dims: [usize; 3],
    start: Vec<u32>,
    order: Vec<u32>,
}

/// The most cells of a grid of this module.
const MOST_CELLS: f64 = 3e7;

/// Lower corner, cell size and cells of a grid over the box from `lower` to
/// `upper` with cells of `size` or, with too many of them, larger ones.
fn grid_over(lower: [f64; 3], upper: [f64; 3], mut size: f64, dim: usize) -> (f64, [usize; 3]) {
    loop {
        let mut dims = [1_usize; 3];
        let mut total = 1.0;
        for d in 0..dim {
            // (a box of a whole number of cells has that number)
            let n = ((upper[d] - lower[d]) / size - 1e-9).ceil().max(1.0);
            total *= n;
            dims[d] = n as usize;
        }
        if total <= MOST_CELLS {
            return (size, dims);
        }
        size *= 2.0;
    }
}

fn bounds(x: &[[f64; 3]]) -> ([f64; 3], [f64; 3]) {
    let mut lower = [f64::INFINITY; 3];
    let mut upper = [f64::NEG_INFINITY; 3];
    for p in x {
        for d in 0..3 {
            lower[d] = lower[d].min(p[d]);
            upper[d] = upper[d].max(p[d]);
        }
    }
    (lower, upper)
}

impl Cells {
    /// The points in cells of at least `size`.
    fn new(x: &[[f64; 3]], size: f64, dim: usize) -> Self {
        let (lower, upper) = if x.is_empty() {
            ([0.0; 3], [0.0; 3])
        } else {
            bounds(x)
        };
        let (size, dims) = grid_over(lower, upper, size, dim);
        let mut out = Self {
            origin: lower,
            size,
            dims,
            start: Vec::new(),
            order: Vec::new(),
        };
        let cells: Vec<u32> = x
            .par_iter()
            .map(|p| out.cell(out.index(*p)) as u32)
            .collect();
        let mut start = vec![0_u32; dims[0] * dims[1] * dims[2] + 1];
        for c in &cells {
            start[*c as usize + 1] += 1;
        }
        for c in 1..start.len() {
            start[c] += start[c - 1];
        }
        let mut next = start.clone();
        let mut order = vec![0_u32; x.len()];
        for (i, c) in cells.iter().enumerate() {
            order[next[*c as usize] as usize] = i as u32;
            next[*c as usize] += 1;
        }
        out.start = start;
        out.order = order;
        out
    }

    /// The cell of a point, each direction; a point outside counts to the
    /// cell at the edge.
    fn index(&self, p: [f64; 3]) -> [usize; 3] {
        [0, 1, 2].map(|d| {
            let q = ((p[d] - self.origin[d]) / self.size).floor();
            (q.max(0.0) as usize).min(self.dims[d] - 1)
        })
    }

    fn cell(&self, c: [usize; 3]) -> usize {
        c[0] + self.dims[0] * (c[1] + self.dims[1] * c[2])
    }

    /// Calls `f` with every point within `reach` of `p` and its distance.
    fn within(&self, x: &[[f64; 3]], p: [f64; 3], reach: f64, mut f: impl FnMut(usize, f64)) {
        let low = self.index(p.map(|v| v - reach));
        let high = self.index(p.map(|v| v + reach));
        for c2 in low[2]..=high[2] {
            for c1 in low[1]..=high[1] {
                for c0 in low[0]..=high[0] {
                    let c = self.cell([c0, c1, c2]);
                    for k in self.start[c]..self.start[c + 1] {
                        let i = self.order[k as usize] as usize;
                        let r = norm([0, 1, 2].map(|d| x[i][d] - p[d]));
                        if r <= reach {
                            f(i, r);
                        }
                    }
                }
            }
        }
    }
}

/// The wall particles at the faces of the walls: for every wall particle
/// its area of the face (0 below the first layer), whether liquid lies
/// within one particle spacing of its place on the face, and the pressure
/// of that liquid.
fn faces(p: &Probe, spacing: f64, dim: usize) -> (Vec<f64>, Vec<bool>, Vec<f64>) {
    let f = &p.frame;
    let (n, nw) = (f.liquid, f.x.len() - f.liquid);
    let liquid = &f.x[..n];
    // (with several fluids of one size only the liquid has volumes)
    let size = |j: usize| {
        f.volume
            .get(n + j)
            .map_or(spacing, |v| v.powf(1.0 / dim as f64))
    };
    let widest = (0..nw).map(size).fold(spacing, f64::max);
    let cells = Cells::new(liquid, widest, dim);
    let each: Vec<(f64, bool, f64)> = (0..nw)
        .into_par_iter()
        .map(|j| {
            let s = size(j);
            if p.depth[j] >= s {
                return (0.0, false, 0.0);
            }
            let at = [0, 1, 2].map(|d| f.x[n + j][d] + p.normal[j][d] * p.depth[j]);
            let (mut weight, mut sum) = (0.0, 0.0);
            cells.within(liquid, at, s, |i, r| {
                // (a weight that falls to a tenth at the reach, so that a
                // particle at the reach counts)
                let w = 1.0 - 0.9 * r / s;
                weight += w;
                sum += w * f.p[i];
            });
            let wet = weight > 0.0;
            (
                s.powi(dim as i32 - 1),
                wet,
                if wet { sum / weight } else { 0.0 },
            )
        })
        .collect();
    (
        each.iter().map(|e| e.0).collect(),
        each.iter().map(|e| e.1).collect(),
        each.iter().map(|e| e.2).collect(),
    )
}

/// What a cell of the count of the empty spaces holds; [`BORDER`] is the
/// layer of cells around the grid, which no region passes.
const EMPTY: u8 = 0;
const LIQUID: u8 = 1;
const SOLID: u8 = 2;
const BORDER: u8 = 3;

/// Planes of cells in a slab of the count of the empty spaces: the work of
/// one thread at a time.
const SLAB: usize = 8;

/// The integral of the tent 1 − |t|/r (0 outside ±r) up to `u`.
fn tent_up_to(u: f64, r: f64) -> f64 {
    if u <= -r {
        0.0
    } else if u <= 0.0 {
        0.5 * (u + r) * (u + r) / r
    } else if u < r {
        r - 0.5 * (r - u) * (r - u) / r
    } else {
        r
    }
}

/// Connected sets of cells, as runs along the first direction.
struct Sets {
    /// The runs of row `r` of the grid are `first[r]..first[r + 1]`.
    first: Vec<usize>,
    /// Where every run begins and ends in its row.
    runs: Vec<(u32, u32)>,
    /// The set of every run, numbered in the order of their first cells.
    of: Vec<u32>,
    /// Number of sets.
    len: usize,
}

impl Sets {
    fn row(&self, r: usize) -> std::ops::Range<usize> {
        self.first[r]..self.first[r + 1]
    }

    fn run(&self, i: usize) -> (usize, usize) {
        (self.runs[i].0 as usize, self.runs[i].1 as usize)
    }
}

/// The empty spaces on a grid over the walls.
struct Spaces {
    origin: [f64; 3],
    size: f64,
    /// Cells along every direction, without the border.
    dims: [usize; 3],
    dim: usize,
    /// From the index of a cell to that of the next cell along every
    /// direction.
    stride: [usize; 3],
    /// [`EMPTY`], [`LIQUID`], [`SOLID`] or [`BORDER`] for every cell.
    kind: Vec<u8>,
    /// For every empty cell 1 (open region) or 2 (closed region); else 0.
    class: Vec<u8>,
    /// The share of the last cell of every direction that lies in the box.
    last: [f64; 3],
    numbers: Gaps,
}

impl Spaces {
    /// Counts the empty spaces: cells of `cell` over the box of the walls.
    /// Every particle is spread over the cells as a tent of its own size
    /// around it (the cloud-in-cell weight of particle methods). The tents
    /// of a liquid add up to one, also between coarse particles on fine
    /// cells and in a liquid in disorder, and to one half at a flat
    /// surface. A cell is filled when they add up to one half or more, and
    /// a wall cell when the walls have the larger share. The empty cells that touch through faces make a region. A
    /// region is open when it reaches the edge of the box; in a space that
    /// walls close off from the edge, the largest region is the open one
    /// (the air of a closed housing). Every other region is closed: liquid,
    /// or liquid and walls, cut it off from the air. Spaces without liquid
    /// are not counted.
    fn new(p: &Probe, cell: f64, dim: usize) -> Self {
        let f = &p.frame;
        let n = f.liquid;
        let (mut lower, mut upper) = bounds(&f.x[n..]);
        for d in 0..dim {
            lower[d] -= 0.5 * cell;
            upper[d] += 0.5 * cell;
        }
        let (size, dims) = grid_over(lower, upper, cell, dim);
        let mut stride = [0; 3];
        let mut cells = 1;
        for d in 0..dim {
            stride[d] = cells;
            cells *= dims[d] + 2;
        }
        let mut out = Self {
            origin: lower,
            size,
            dims,
            dim,
            stride,
            kind: vec![BORDER; cells],
            class: vec![0; cells],
            last: [0, 1, 2].map(|d| {
                if d < dim {
                    (upper[d] - lower[d]) / size - (dims[d] - 1) as f64
                } else {
                    1.0
                }
            }),
            numbers: Gaps {
                cell: size,
                liquid_volume: (0..n).map(|i| p.volume(i)).sum(),
                ..Gaps::default()
            },
        };
        // the filled shares of the cells: liquid and walls. A particle over
        // the cells: its place and its size, in cells
        let spread = |i: usize| {
            let r = p.volume(i).powf(1.0 / dim as f64) / size;
            let mut at = [0.0; 3];
            for d in 0..dim {
                at[d] = (f.x[i][d] - lower[d]) / size;
                if at[d] + r <= 0.0 || at[d] - r >= dims[d] as f64 {
                    return None;
                }
            }
            Some((at, r))
        };
        // (the cells that it reaches along a direction)
        let reach = |at: f64, r: f64, d: usize| {
            (
                (at - r).max(0.0) as usize,
                ((at + r).ceil() as usize).min(dims[d]),
            )
        };
        // The threads take slabs of planes across the last direction, each
        // with the particles that reach it, in their order: a cell gets its
        // shares in the same order with any number of threads.
        let across = dim - 1;
        let plane = stride[across];
        let mut lists = vec![Vec::new(); (dims[across] + 2).div_ceil(SLAB)];
        for i in 0..f.x.len() {
            if let Some((at, r)) = spread(i) {
                let (from, to) = reach(at[across], r, across);
                for list in &mut lists[(from + 1) / SLAB..=to / SLAB] {
                    list.push(i as u32);
                }
            }
        }
        let mut filled = vec![[0.0_f32; 2]; cells];
        let grid = &out;
        filled
            .par_chunks_mut(SLAB * plane)
            .zip(&lists)
            .enumerate()
            .for_each(|(s, (filled, list))| {
                // (the planes of the slab, the border counted)
                let planes = s * SLAB..s * SLAB + filled.len() / plane;
                // the first cell and the shares of the cells along every
                // direction
                let mut first = [0_usize; 3];
                let mut shares: [Vec<f64>; 3] = [vec![1.0], vec![1.0], vec![1.0]];
                for i in list.iter().map(|i| *i as usize) {
                    let Some((at, r)) = spread(i) else { continue };
                    for d in 0..dim {
                        let (from, to) = reach(at[d], r, d);
                        first[d] = from;
                        shares[d].clear();
                        let mut before = tent_up_to(from as f64 - at[d], r);
                        shares[d].extend((from..to).map(|c| {
                            let up_to = tent_up_to((c + 1) as f64 - at[d], r);
                            let share = up_to - before;
                            before = up_to;
                            share
                        }));
                    }
                    let k = usize::from(i >= n);
                    for (c2, s2) in shares[2].iter().enumerate() {
                        for (c1, s1) in shares[1].iter().enumerate() {
                            let c = [first[0], first[1] + c1, first[2] + c2];
                            if !planes.contains(&(c[across] + 1)) {
                                continue;
                            }
                            let at = grid.cell(c) - planes.start * plane;
                            let share = s1 * s2;
                            for (to, s0) in filled[at..].iter_mut().zip(&shares[0]) {
                                to[k] += (s0 * share) as f32;
                            }
                        }
                    }
                }
            });
        out.each(|_, c| {
            let f = filled[c];
            if f[0] + f[1] < 0.5 {
                EMPTY
            } else if f[1] >= f[0] {
                SOLID
            } else {
                LIQUID
            }
        });
        out.count(size.powi(dim as i32));
        // (only the classes of the cells are asked after the count)
        out.kind = Vec::new();
        out
    }

    /// The index of the cell at `c` (without the border).
    fn cell(&self, c: [usize; 3]) -> usize {
        (0..self.dim).map(|d| (c[d] + 1) * self.stride[d]).sum()
    }

    /// Sets the kind of every cell (without the border) from its place and
    /// its index.
    fn each(&mut self, mut kind: impl FnMut([usize; 3], usize) -> u8) {
        for c2 in 0..self.dims[2] {
            for c1 in 0..self.dims[1] {
                let row = self.cell([0, c1, c2]);
                for c0 in 0..self.dims[0] {
                    self.kind[row + c0] = kind([c0, c1, c2], row + c0);
                }
            }
        }
    }

    /// The connected sets of the cells that `take` holds. The cells are
    /// taken in runs along the first direction and runs that touch are
    /// joined: a grid of some million cells is counted with the rows of the
    /// monitor.
    fn sets(&self, take: impl Fn(u8) -> bool) -> Sets {
        let [nx, ny, nz] = self.dims;
        let mut runs: Vec<(u32, u32)> = Vec::new();
        let mut first = Vec::with_capacity(ny * nz + 1);
        // for every run an earlier run of its set, itself at the root
        let mut root: Vec<u32> = Vec::new();
        let find = |root: &mut Vec<u32>, mut a: u32| {
            while root[a as usize] != a {
                let up = root[root[a as usize] as usize];
                root[a as usize] = up;
                a = up;
            }
            a
        };
        for c2 in 0..nz {
            for c1 in 0..ny {
                let r = first.len();
                first.push(runs.len());
                let from = self.cell([0, c1, c2]);
                let row = &self.kind[from..from + nx];
                let mut x = 0;
                while let Some(start) = row[x..].iter().position(|k| take(*k)) {
                    let start = x + start;
                    let end = row[start..].iter().position(|k| !take(*k));
                    x = end.map_or(nx, |e| start + e);
                    root.push(runs.len() as u32);
                    runs.push((start as u32, x as u32));
                }
                // (joined with the runs that touch them through a face, in
                // the rows before this one)
                let before = [
                    (c1 > 0).then(|| r - 1),
                    (self.dim == 3 && c2 > 0).then(|| r - ny),
                ];
                for other in before.into_iter().flatten() {
                    let (mut i, mut j) = (first[r], first[other]);
                    while i < runs.len() && j < first[other + 1] {
                        let (a, b) = (runs[i], runs[j]);
                        if a.0 < b.1 && b.0 < a.1 {
                            let p = find(&mut root, i as u32);
                            let q = find(&mut root, j as u32);
                            // (the earlier root stays: its first cell is
                            // the first of both)
                            root[p.max(q) as usize] = p.min(q);
                        }
                        if a.1 <= b.1 {
                            i += 1;
                        } else {
                            j += 1;
                        }
                    }
                }
            }
        }
        first.push(runs.len());
        // (the sets in the order of their first cells)
        let mut of = vec![0_u32; root.len()];
        let mut len = 0;
        for a in 0..root.len() as u32 {
            let r = find(&mut root, a);
            of[a as usize] = if r == a {
                len += 1;
                len - 1
            } else {
                of[r as usize]
            };
        }
        Sets {
            first,
            runs,
            of,
            len: len as usize,
        }
    }

    fn count(&mut self, cell_volume: f64) {
        // the spaces between the walls, and the empty regions in them
        let space = self.sets(|k| k == EMPTY || k == LIQUID);
        let region = self.sets(|k| k == EMPTY);
        let mut edge = vec![false; space.len];
        let mut wet = vec![false; space.len];
        let mut cells = vec![0.0_f64; region.len];
        let mut reaches = vec![false; region.len];
        let mut home = vec![0_usize; region.len];
        let mut occupied = 0.0;
        let (dims, dim, last) = (self.dims, self.dim, self.last);
        let (nx, ny) = (dims[0], dims[1]);
        for row in 0..ny * dims[2] {
            let (c1, c2) = (row % ny, row / ny);
            // at the edge of the box, and the share of the cells of the row
            // that lies in the box: less than 1 for the last cells of a box
            // that is no whole number of cells
            let (mut row_edge, mut row_inside) = (false, 1.0);
            for (d, c) in [(1, c1), (2, c2)] {
                if d < dim {
                    row_edge |= c == 0 || c + 1 == dims[d];
                    if c + 1 == dims[d] {
                        row_inside *= last[d];
                    }
                }
            }
            // (`count` cells of the row, the last one of it among them)
            let volume = |count: usize, with_last: bool| {
                let end = if with_last { last[0] - 1.0 } else { 0.0 };
                (count as f64 + end) * row_inside
            };
            let from = self.cell([0, c1, c2]);
            let kind = &self.kind[from..from + nx];
            for i in space.row(row) {
                let (a, b) = space.run(i);
                let s = space.of[i] as usize;
                edge[s] |= row_edge || a == 0 || b == nx;
                let liquid = kind[a..b].iter().filter(|k| **k == LIQUID).count();
                if liquid > 0 {
                    wet[s] = true;
                    occupied += volume(liquid, b == nx && kind[nx - 1] == LIQUID);
                }
            }
            let mut j = space.first[row];
            for i in region.row(row) {
                let (a, b) = region.run(i);
                // (the run of the space that the empty cells are part of)
                while space.run(j).1 <= a {
                    j += 1;
                }
                let r = region.of[i] as usize;
                home[r] = space.of[j] as usize;
                cells[r] += volume(b - a, b == nx);
                reaches[r] |= row_edge || a == 0 || b == nx;
            }
        }
        // the largest region of every space that is closed off from the edge
        let mut largest = vec![None; space.len];
        for r in 0..region.len {
            let best = &mut largest[home[r]];
            if best.is_none_or(|b: usize| cells[r] > cells[b]) {
                *best = Some(r);
            }
        }
        let open = |r: usize| {
            let s = home[r];
            if edge[s] {
                reaches[r]
            } else {
                largest[s] == Some(r)
            }
        };
        let g = &mut self.numbers;
        g.occupied_volume = occupied * cell_volume;
        for r in 0..region.len {
            if !wet[home[r]] {
                continue;
            }
            let volume = cells[r] * cell_volume;
            if open(r) {
                g.open += 1;
                g.open_volume += volume;
            } else {
                g.closed += 1;
                g.closed_volume += volume;
                g.largest_closed = g.largest_closed.max(volume);
            }
        }
        for row in 0..ny * dims[2] {
            let from = self.cell([0, row % ny, row / ny]);
            for i in region.row(row) {
                let r = region.of[i] as usize;
                if wet[home[r]] {
                    let (a, b) = region.run(i);
                    self.class[from + a..from + b].fill(if open(r) { 1 } else { 2 });
                }
            }
        }
    }

    /// 0: no empty space in the cell of `x` or beside it; 2: a closed
    /// region; 1: an open one.
    fn beside_point(&self, x: [f64; 3]) -> u8 {
        let mut at = [0; 3];
        for d in 0..self.dim {
            let q = ((x[d] - self.origin[d]) / self.size).floor();
            if q < 0.0 || q >= self.dims[d] as f64 {
                return 0;
            }
            at[d] = q as usize;
        }
        let c = self.cell(at);
        let mut class = self.class[c];
        for step in &self.stride[..self.dim] {
            class = class.max(self.class[c - step]).max(self.class[c + step]);
        }
        class
    }
}

/// Takes the numbers of this module from the states of a run.
pub struct Analyst {
    layout: Layout,
    gaps: bool,
    spacing: f64,
    /// Size of the cells of the count of the empty spaces: that of the
    /// finest particles of the case.
    cell: f64,
    dim: usize,
    gravity: [f64; 3],
    /// Time, angular momentum and torque of the weight of the row before.
    last: Option<[f64; 3]>,
    /// The empty spaces of the row before and its step: a particle file of
    /// the same step takes them, without a count of its own.
    counted: Option<(usize, Spaces)>,
}

impl Analyst {
    /// For a case; `None` without walls or with `output.loads = false`.
    pub fn new(c: &Case) -> Option<Self> {
        Some(Self {
            layout: Layout::new(c)?,
            gaps: c.output.gaps,
            spacing: c.sph.spacing,
            cell: c
                .refine
                .iter()
                .map(|r| r.spacing)
                .fold(c.sph.spacing, f64::min),
            dim: c.sph.dimension,
            gravity: c.sph.gravity,
            last: None,
            counted: None,
        })
    }

    /// The layout of the shares.
    pub fn layout(&self) -> &Layout {
        &self.layout
    }

    /// The numbers of a row of the monitor, with what the solver gathered
    /// since the row before.
    pub fn row(&mut self, sampled: &Sampled, p: &Probe) -> Row {
        let shares = &sampled.shares;
        let f = &p.frame;
        let n = f.liquid;
        let (area, wet, _) = faces(p, self.spacing, self.dim);
        let bins = self.layout.bins();
        let mut sums = vec![[0.0; 2]; bins];
        for j in 0..area.len() {
            if area[j] > 0.0 {
                let face = sph::face_of(four(p.normal[j]), four(f.v[n + j]));
                let b = self.layout.bin(p.code[j], face);
                sums[b][0] += area[j];
                if wet[j] {
                    sums[b][1] += area[j];
                }
            }
        }
        let shares = (shares.len() == self.layout.width()).then(|| Shares {
            numbers: shares.to_vec(),
        });
        let parts = (0..bins)
            .filter_map(|b| {
                let loads = shares.as_ref().map(|s| [0, 1, 2, 3].map(|k| s.load(b, k)));
                let loaded = loads.is_some_and(|l| l.iter().any(|l| *l != Load::default()));
                (sums[b][0] > 0.0 || loaded).then(|| PartRow {
                    at: self.layout.of(b),
                    area: sums[b][0],
                    wetted: if sums[b][0] > 0.0 {
                        sums[b][1] / sums[b][0]
                    } else {
                        0.0
                    },
                    loads,
                })
            })
            .collect();
        // the angular momentum of the liquid and the torque of its weight
        let (c, e, g) = (self.layout.about, self.layout.axis, self.gravity);
        // (summed in blocks of particles that are added up in their order:
        // the same bits whatever the threads do)
        let blocks: Vec<(f64, f64)> = (0..n.div_ceil(BLOCK))
            .into_par_iter()
            .map(|k| {
                (k * BLOCK..((k + 1) * BLOCK).min(n)).fold((0.0, 0.0), |sum, i| {
                    let r = [0, 1, 2].map(|d| f.x[i][d] - c[d]);
                    let m = p.mass(i);
                    (
                        sum.0 + m * dot(cross(r, f.v[i]), e),
                        sum.1 + m * dot(cross(r, g), e),
                    )
                })
            })
            .collect();
        let (momentum, weight) = blocks
            .iter()
            .fold((0.0, 0.0), |a, b| (a.0 + b.0, a.1 + b.1));
        let terms = match self.last {
            Some([t, before, weight_before]) if f.time > t && sampled.span > 0.0 => {
                let rate = (momentum - before) / (f.time - t);
                // (the walls on the liquid: minus the liquid on the walls)
                let walls = -dot(sampled.impulse, e) / sampled.span;
                let weight = 0.5 * (weight + weight_before);
                Some([rate, walls, weight, rate - walls - weight])
            }
            _ => None,
        };
        self.last = Some([f.time, momentum, weight]);
        self.counted = self
            .gaps
            .then(|| (f.step, Spaces::new(p, self.cell, self.dim)));
        Row {
            step: f.step,
            time: f.time,
            parts,
            gaps: self.counted.as_ref().map(|(_, s)| s.numbers),
            budget: Budget { momentum, terms },
        }
    }

    /// The fields of the particle files.
    pub fn fields(&self, p: &Probe) -> Fields {
        let f = &p.frame;
        let n = f.liquid;
        let (area, wet, pressure) = faces(p, self.spacing, self.dim);
        let mut out = Fields {
            wetted: vec![0.0; f.x.len()],
            wall_pressure: vec![0.0; f.x.len()],
            region: Vec::new(),
        };
        for j in 0..area.len() {
            if area[j] > 0.0 && wet[j] {
                out.wetted[n + j] = 1.0;
                out.wall_pressure[n + j] = pressure[j];
            }
        }
        if self.gaps {
            let fresh;
            let spaces = match &self.counted {
                Some((step, spaces)) if *step == f.step => spaces,
                _ => {
                    fresh = Spaces::new(p, self.cell, self.dim);
                    &fresh
                }
            };
            out.region =
                f.x.par_iter()
                    .map(|x| f64::from(spaces.beside_point(*x)))
                    .collect();
        }
        out
    }
}

fn four(v: [f64; 3]) -> [f64; 4] {
    [v[0], v[1], v[2], 0.0]
}

/// The header of `sph_loads.csv`.
pub fn loads_header() -> String {
    let mut s = String::from("step,time,wall,part,face,area,wetted");
    for kind in KINDS {
        for k in ["fx", "fy", "fz", "tx", "ty", "tz"] {
            let _ = write!(s, ",{kind}_{k}");
        }
    }
    s
}

/// The rows of `sph_loads.csv` of a row of the monitor, each with its end
/// of line.
pub fn loads_rows(layout: &Layout, r: &Row) -> String {
    let mut s = String::new();
    for p in &r.parts {
        let (wall, part, face) = p.at;
        let _ = write!(
            s,
            "{},{:.9e},{},{},{},{:.9e},{:.6}",
            r.step,
            r.time,
            layout.walls[wall],
            layout.parts[wall][part],
            FACE_NAMES[face],
            p.area,
            p.wetted
        );
        for k in 0..4 {
            for d in 0..6 {
                match &p.loads {
                    Some(l) => {
                        let v = if d < 3 {
                            l[k].force[d]
                        } else {
                            l[k].torque[d - 3]
                        };
                        let _ = write!(s, ",{v:.12e}");
                    }
                    None => s.push(','),
                }
            }
        }
        s.push('\n');
    }
    s
}

/// The header of `sph_gaps.csv`.
pub const GAPS_HEADER: &str = "step,time,cell,liquid_volume,occupied_volume,open_regions,open_volume,closed_regions,closed_volume,largest_closed";

/// The row of `sph_gaps.csv` of a row of the monitor.
pub fn gaps_row(r: &Row) -> Option<String> {
    let g = r.gaps.as_ref()?;
    Some(format!(
        "{},{:.9e},{:.9e},{:.9e},{:.9e},{},{:.9e},{},{:.9e},{:.9e}",
        r.step,
        r.time,
        g.cell,
        g.liquid_volume,
        g.occupied_volume,
        g.open,
        g.open_volume,
        g.closed,
        g.closed_volume,
        g.largest_closed
    ))
}

/// The header of `sph_budget.csv`.
pub const BUDGET_HEADER: &str = "step,time,angular_momentum,rate,walls,weight,rest";

/// The row of `sph_budget.csv` of a row of the monitor.
pub fn budget_row(r: &Row) -> String {
    let mut s = format!("{},{:.9e},{:.12e}", r.step, r.time, r.budget.momentum);
    for k in 0..4 {
        match r.budget.terms {
            Some(t) => {
                let _ = write!(s, ",{:.9e}", t[k]);
            }
            None => s.push(','),
        }
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    const DX: f64 = 0.01;

    /// A state in two dimensions on a lattice of [`DX`]: liquid where
    /// `liquid` says so, and a tank of three layers of wall particles
    /// around the box from (0, 0) to `(width, height)`, with a lid or open
    /// at the top.
    fn tank(width: f64, height: f64, lid: bool, liquid: impl Fn(f64, f64) -> bool) -> Probe {
        let (nx, ny) = ((width / DX).round() as i64, (height / DX).round() as i64);
        let at = |i: i64| (i as f64 + 0.5) * DX;
        let mut x = Vec::new();
        for j in 0..ny {
            for i in 0..nx {
                if liquid(at(i), at(j)) {
                    x.push([at(i), at(j), 0.0]);
                }
            }
        }
        let n = x.len();
        let (mut normal, mut depth) = (Vec::new(), Vec::new());
        for j in -3..ny + 3 {
            for i in -3..nx + 3 {
                let inside = (0..nx).contains(&i) && (0..ny).contains(&j);
                if inside || (j >= ny && !lid) {
                    continue;
                }
                // the nearest place of the box, and the way to it
                let to = [
                    at(i).clamp(0.0, width) - at(i),
                    at(j).clamp(0.0, height) - at(j),
                    0.0,
                ];
                let d = norm(to);
                x.push([at(i), at(j), 0.0]);
                normal.push(to.map(|v| v / d));
                depth.push(d);
            }
        }
        let all = x.len();
        Probe {
            frame: Frame {
                step: 0,
                time: 0.0,
                v: vec![[0.0; 3]; all],
                p: x.iter().map(|x| 1e4 * (height - x[1])).collect(),
                rho: vec![1000.0; all],
                surface: vec![false; all],
                id: (0..all as u32).collect(),
                wall: vec![0; all],
                liquid: n,
                volume: Vec::new(),
                fluid: Vec::new(),
                fields: None,
                nozzle: Vec::new(),
                viscosity: Vec::new(),
                shear_rate: Vec::new(),
                temperature: Vec::new(),
                x,
            },
            normal,
            depth,
            code: vec![0; all - n],
            mass: 1000.0 * DX * DX,
            m: Vec::new(),
            volume: DX * DX,
        }
    }

    fn gaps(p: &Probe) -> Gaps {
        Spaces::new(p, DX, 2).numbers
    }

    /// A column of liquid in an open tank, before it is let go: one open
    /// region, the air beside and above it, and no closed one.
    #[test]
    fn a_column_leaves_one_open_region() {
        let g = gaps(&tank(0.8, 0.4, false, |x, y| x < 0.2 && y < 0.3));
        assert_eq!((g.open, g.closed), (1, 0));
        let exact = 0.8 * 0.4 - 0.2 * 0.3;
        assert!((g.open_volume - exact).abs() <= 1e-12, "{g:?}");
        assert!((g.liquid_volume - 0.2 * 0.3).abs() <= 1e-12, "{g:?}");
        assert!((g.occupied_volume - 0.2 * 0.3).abs() <= 1e-12, "{g:?}");
    }

    /// A round hole in the liquid of an open tank is a closed region of
    /// its volume, within one layer of cells around it.
    #[test]
    fn a_hole_in_the_liquid_is_closed() {
        let radius = 0.05;
        let hole = |x: f64, y: f64| (x - 0.2).hypot(y - 0.12) < radius;
        let g = gaps(&tank(0.4, 0.4, false, |x, y| y < 0.3 && !hole(x, y)));
        assert_eq!((g.open, g.closed), (1, 1), "{g:?}");
        let exact = std::f64::consts::PI * radius * radius;
        let layer = 2.0 * std::f64::consts::PI * radius * DX;
        assert!((g.closed_volume - exact).abs() <= layer, "{g:?}");
        assert!((g.largest_closed - g.closed_volume).abs() <= 1e-15);
        assert!((g.open_volume - 0.4 * 0.1).abs() <= 1e-12, "{g:?}");
    }

    /// Two air spaces in a closed housing with a wall of liquid between
    /// them: the larger is the air of the housing, the smaller is closed.
    #[test]
    fn liquid_seals_the_smaller_air_space() {
        let g = gaps(&tank(0.6, 0.3, true, |x, _| (0.35..0.45).contains(&x)));
        assert_eq!((g.open, g.closed), (1, 1), "{g:?}");
        assert!((g.open_volume - 0.35 * 0.3).abs() <= 1e-12, "{g:?}");
        assert!((g.closed_volume - 0.15 * 0.3).abs() <= 1e-12, "{g:?}");
        // without the liquid it is one space, and it is not counted
        let g = gaps(&tank(0.6, 0.3, true, |_, _| false));
        assert_eq!((g.open, g.closed), (0, 0), "{g:?}");
    }

    /// Liquid in disorder, counted on cells of a quarter of its particles
    /// (a case with finer particles elsewhere): the room between the
    /// particles is no empty space; a hole two particles wide is one closed
    /// region.
    #[test]
    fn the_room_between_particles_is_no_empty_space() {
        let shaken = |hole: f64| {
            let gone =
                move |x: f64, y: f64| (x - 0.2).abs() < hole * DX && (y - 0.15).abs() < hole * DX;
            let mut p = tank(0.4, 0.4, false, |x, y| y < 0.3 && !gone(x, y));
            // each particle off its place by up to a tenth of the spacing
            let mut seed = 12345_u64;
            let mut next = || {
                seed = seed
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                ((seed >> 33) as f64 / (1_u64 << 31) as f64 - 0.5) * 0.2 * DX
            };
            let n = p.frame.liquid;
            for x in &mut p.frame.x[..n] {
                x[0] += next();
                x[1] += next();
            }
            Spaces::new(&p, 0.25 * DX, 2).numbers
        };
        let whole = shaken(0.0);
        assert_eq!((whole.open, whole.closed), (1, 0), "{whole:?}");
        assert!(
            (whole.occupied_volume - 0.4 * 0.3).abs() < 0.4 * DX,
            "{whole:?}"
        );
        let four = shaken(1.0);
        assert_eq!((four.open, four.closed), (1, 1), "{four:?}");
        // (the hole of four particles, within a layer of cells around it)
        let exact = 4.0 * DX * DX;
        assert!(
            (four.closed_volume - exact).abs() < 8.0 * DX * 0.25 * DX,
            "{four:?}"
        );
    }

    /// Still water in an open tank wets the floor and the sides up to its
    /// depth: the wetted share of the face is the depth over the height
    /// within one spacing, and the pressure at the floor is that of the
    /// liquid beside it.
    #[test]
    fn still_water_wets_the_walls_to_its_depth() {
        let (width, height, depth) = (0.4, 0.4, 0.25);
        let p = tank(width, height, false, |_, y| y < depth);
        let n = p.frame.liquid;
        let (area, wet, pressure) = faces(&p, DX, 2);
        // the first layer of the walls: the floor and the two sides
        let (mut floor, mut side) = ([0.0; 2], [0.0; 2]);
        for j in 0..area.len() {
            if area[j] == 0.0 {
                continue;
            }
            let x = p.frame.x[n + j];
            let to = if x[1] < 0.0 && (0.0..width).contains(&x[0]) {
                &mut floor
            } else if x[1] > 0.0 {
                &mut side
            } else {
                continue;
            };
            to[0] += area[j];
            if wet[j] {
                to[1] += area[j];
                if x[1] < 0.0 {
                    let exact = 1e4 * (height - 0.5 * DX);
                    assert!((pressure[j] - exact).abs() < 1e-9 * exact);
                }
            }
        }
        assert!((floor[0] - width).abs() < 1e-12 && floor[1] == floor[0]);
        assert!((side[0] - 2.0 * height).abs() < 1e-12);
        assert!((side[1] / side[0] - depth / height).abs() <= DX / height);
    }
}
