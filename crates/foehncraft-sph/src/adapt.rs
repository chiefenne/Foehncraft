//! Particles of several sizes: the wanted spacing in space (`[[refine]]`),
//! and the splitting and merging that keeps the particles near it.
//!
//! A particle splits into two halves when it is a third heavier than the
//! wanted spacing asks for, and two particles merge when the lighter one is
//! a third too light and both together are not too heavy (Yang & Kong 2019,
//! Comput. Phys. Commun. 239; the same band as Muta & Ramachandran 2022,
//! Comput. Methods Appl. Mech. Eng. 395). Halves keep mass, momentum and
//! energy, a merged pair mass and momentum. The smoothing length follows the
//! wanted spacing, not the mass of the particle, so that it is smooth in
//! space.
//!
//! All decisions are taken in the order of the particles from a state that
//! does not change meanwhile: the same bits for any number of threads.

use crate::case::{Case, Solid};
use crate::fill::Kernel;
use crate::grid::Grid;
use crate::restart::Sizes;
use crate::shape::{Shape, ShapeSpec, norm};
use crate::solve::{Liquid, Motion};
use crate::{Error, codes};
use rayon::prelude::*;
use std::sync::Arc;

/// Mass over the wanted mass at which a particle splits.
const HEAVY: f64 = 4.0 / 3.0;
/// Mass over the wanted mass below which a particle looks for a partner.
const LIGHT: f64 = 2.0 / 3.0;
/// Distance of the two halves over the spacing of the split particle.
const APART: f64 = 0.5;

/// A zone of fine particles.
#[derive(Debug, Clone)]
struct Zone {
    shape: Arc<Shape>,
    /// The distances of a triangle surface, for speed.
    table: Option<Arc<Table>>,
    /// −1 for a container, whose solid is outside of its shape.
    sign: f64,
    /// The wall it moves with.
    wall: Option<usize>,
    spacing: f64,
    distance: f64,
}

/// Signed distances to a shape on a lattice around it.
#[derive(Debug)]
struct Table {
    lower: [f64; 3],
    cell: f64,
    dims: [usize; 3],
    values: Vec<f64>,
}

impl Table {
    /// The distances up to `reach` from the shape, in cells of size `cell`.
    fn new(shape: &Shape, reach: f64, cell: f64, dim: usize) -> Self {
        let (lo, hi) = shape.bounds();
        let mut lower = [0.0; 3];
        let mut dims = [1; 3];
        for d in 0..dim {
            lower[d] = lo[d] - reach;
            dims[d] = ((hi[d] - lo[d] + 2.0 * reach) / cell).ceil() as usize + 1;
        }
        let values = (0..dims[0] * dims[1] * dims[2])
            .into_par_iter()
            .map(|n| {
                let i = [n % dims[0], n / dims[0] % dims[1], n / (dims[0] * dims[1])];
                shape.distance([0, 1, 2].map(|d| lower[d] + i[d] as f64 * cell))
            })
            .collect();
        Self {
            lower,
            cell,
            dims,
            values,
        }
    }

    /// The distance by linear interpolation, infinite out of the table.
    fn at(&self, x: [f64; 3]) -> f64 {
        let (mut first, mut share) = ([0; 3], [0.0; 3]);
        for d in 0..3 {
            if self.dims[d] == 1 {
                continue;
            }
            let q = (x[d] - self.lower[d]) / self.cell;
            if !(q >= 0.0 && q < (self.dims[d] - 1) as f64) {
                return f64::INFINITY;
            }
            first[d] = q as usize;
            share[d] = q - first[d] as f64;
        }
        let mut sum = 0.0;
        for k in 0..8 {
            let up = [k & 1, k >> 1 & 1, k >> 2];
            if (0..3).any(|d| up[d] == 1 && self.dims[d] == 1) {
                continue;
            }
            let i = [0, 1, 2].map(|d| first[d] + up[d]);
            let w: f64 = (0..3)
                .map(|d| if up[d] == 1 { share[d] } else { 1.0 - share[d] })
                .product();
            sum += w * self.values[i[0] + self.dims[0] * (i[1] + self.dims[1] * i[2])];
        }
        sum
    }
}

/// The wanted spacing of the particles.
#[derive(Debug, Clone)]
pub struct Field {
    zones: Vec<Zone>,
    /// Spacing far from the zones.
    pub coarse: f64,
    /// Finest spacing of all zones.
    pub fine: f64,
    pub(crate) growth: f64,
}

impl Field {
    /// The field of a case; `None` without `[[refine]]`.
    pub fn new(c: &Case) -> Result<Option<Self>, Error> {
        if c.refine.is_empty() {
            return Ok(None);
        }
        let planar = c.sph.dimension == 2;
        let zones = c
            .refine
            .iter()
            .map(|r| {
                let wall = r
                    .wall
                    .as_ref()
                    .and_then(|n| c.wall.iter().position(|w| w.name == *n));
                let (spec, solid) = match (&r.shape, wall) {
                    (Some(s), None) => (s, Solid::Inside),
                    (None, Some(k)) => (&c.wall[k].shape, c.wall[k].solid),
                    _ => {
                        return Err(Error::new(
                            codes::CASE,
                            "a `[[refine]]` needs a `wall` of the case or a `shape`",
                        ));
                    }
                };
                let shape = Shape::new(spec, planar, &c.base)?;
                let far = c.sph.growth > 0.0 && matches!(spec, ShapeSpec::Surface { .. });
                let table = far.then(|| {
                    let reach = r.distance + (c.sph.spacing - r.spacing) / c.sph.growth;
                    let reach = reach + 2.0 * r.spacing;
                    Arc::new(Table::new(&shape, reach, r.spacing, c.sph.dimension))
                });
                Ok(Zone {
                    shape: Arc::new(shape),
                    table,
                    sign: if solid == Solid::Inside { 1.0 } else { -1.0 },
                    wall,
                    spacing: r.spacing,
                    distance: r.distance,
                })
            })
            .collect::<Result<Vec<_>, Error>>()?;
        Ok(Some(Self {
            fine: zones
                .iter()
                .map(|z| z.spacing)
                .fold(c.sph.spacing, f64::min),
            zones,
            coarse: c.sph.spacing,
            growth: c.sph.growth,
        }))
    }

    /// The wanted spacing at a point and a time.
    pub(crate) fn at(&self, x: [f64; 3], motions: &[Motion], time: f64) -> f64 {
        self.within(x, motions, time, 0.0)
    }

    /// The smallest wanted spacing up to `reach` from a point.
    pub(crate) fn within(&self, x: [f64; 3], motions: &[Motion], time: f64, reach: f64) -> f64 {
        let mut s = self.coarse;
        for z in &self.zones {
            let x = z.wall.map_or(x, |w| motions[w].at_rest(x, time));
            let to = match &z.table {
                Some(t) => t.at(x),
                None => z.shape.distance(x),
            };
            let d = z.sign * to - z.distance - reach;
            s = s.min(z.spacing + self.growth * d.max(0.0));
        }
        s
    }
}

/// Points sorted into bins, for a search with a reach of every point.
pub(crate) struct Bins {
    grid: Grid,
    start: Vec<u32>,
    order: Vec<u32>,
    /// Largest smoothing length of every bin.
    most: Vec<f64>,
}

impl Bins {
    /// The bins of points `x` with smoothing lengths `h`.
    pub(crate) fn new(x: &[[f64; 3]], h: &[f64], dim: usize) -> Result<Self, Error> {
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for x in x {
            for d in 0..3 {
                lo[d] = lo[d].min(x[d]);
                hi[d] = hi[d].max(x[d]);
            }
        }
        let largest = h.iter().copied().fold(0.0, f64::max);
        let least = h.iter().copied().fold(f64::INFINITY, f64::min);
        let size = 2.0 * largest;
        let m = 0.01 * size;
        let grid = Grid::new(lo.map(|v| v - m), hi.map(|v| v + m), size)
            .ok_or_else(|| Error::new(codes::FILL, "too many search cells for the particles"))?
            .cut(2.0 * least, dim);
        let bin: Vec<u32> = x
            .par_iter()
            .map(|x| grid.bin(*x).unwrap_or(0) as u32)
            .collect();
        let (start, order) = grid.sort(&bin);
        let most = largest_of_bins(&start, |k| h[order[k] as usize]);
        Ok(Self {
            grid,
            start,
            order,
            most,
        })
    }

    /// Calls `f` with the points of the bins that come nearer to `x` than
    /// `reach` of the largest smoothing length in the bin.
    pub(crate) fn near(&self, x: [f64; 3], reach: impl Fn(f64) -> f64, mut f: impl FnMut(usize)) {
        let g = &self.grid;
        let Some(c) = g.cell(x) else { return };
        for (cell, _) in g.around(c) {
            let first = g.first_corner(cell);
            for l in 0..g.per() {
                let b = cell * g.per() + l;
                if self.start[b] == self.start[b + 1] {
                    continue;
                }
                let d = g.off_bin(x, first, l);
                let r = reach(self.most[b]);
                if d[0] * d[0] + d[1] * d[1] + d[2] * d[2] >= r * r {
                    continue;
                }
                for &j in &self.order[self.start[b] as usize..self.start[b + 1] as usize] {
                    f(j as usize);
                }
            }
        }
    }
}

/// The largest of `h(k)` over the places k of every bin.
pub(crate) fn largest_of_bins(start: &[u32], h: impl Fn(usize) -> f64 + Sync) -> Vec<f64> {
    start
        .par_windows(2)
        .with_min_len(1024)
        .map(|r| (r[0] as usize..r[1] as usize).map(&h).fold(0.0, f64::max))
        .collect()
}

/// What becomes of the particles.
pub(crate) struct Changes {
    /// Particles that split, and the way from their place to the first half.
    pub(crate) split: Vec<(usize, [f64; 3])>,
    /// Pairs that merge into the first of them.
    pub(crate) merge: Vec<(usize, usize)>,
}

impl Changes {
    pub(crate) fn is_empty(&self) -> bool {
        self.split.is_empty() && self.merge.is_empty()
    }
}

/// Looks for the particles to split and to merge. `wanted` is the wanted
/// volume at every particle, `volume` what it has; only particles of the
/// same `kind` merge. `flat(x, r)` gives the normal of a wall within
/// `r` of a point: the halves lie along the wall.
pub(crate) fn changes(
    x: &[[f64; 3]],
    volume: &[f64],
    wanted: &[f64],
    dim: usize,
    kind: impl Fn(usize) -> u32 + Sync,
    flat: impl Fn([f64; 3], f64) -> Option<[f64; 3]> + Sync,
) -> Result<Changes, Error> {
    let size = |v: f64| if dim == 2 { v.sqrt() } else { v.cbrt() };
    let some = (0..x.len())
        .into_par_iter()
        .any(|i| volume[i] > HEAVY * wanted[i] || volume[i] < LIGHT * wanted[i]);
    if !some {
        return Ok(Changes {
            split: Vec::new(),
            merge: Vec::new(),
        });
    }
    let h: Vec<f64> = volume.par_iter().map(|v| size(*v)).collect();
    let bins = Bins::new(x, &h, dim)?;
    let apart = |i: usize, j: usize| [0, 1, 2].map(|d| x[j][d] - x[i][d]);
    let split: Vec<(usize, [f64; 3])> = (0..x.len())
        .into_par_iter()
        .filter(|&i| volume[i] > HEAVY * wanted[i])
        .map(|i| {
            // away from the two nearest neighbours
            let mut near = [(f64::INFINITY, usize::MAX); 2];
            bins.near(
                x[i],
                |m| h[i] + m,
                |j| {
                    let a = (norm(apart(i, j)), j);
                    if j == i || a >= near[1] {
                        return;
                    }
                    near[1] = a;
                    if near[1] < near[0] {
                        near.swap(0, 1);
                    }
                },
            );
            let to = |k: usize| {
                if near[k].1 == usize::MAX {
                    [0.0; 3]
                } else {
                    apart(i, near[k].1)
                }
            };
            let e = direction(to(0), to(1), flat(x[i], h[i]), dim);
            (i, e.map(|v| 0.5 * APART * h[i] * v))
        })
        .collect();
    let mut pairs: Vec<(f64, usize, usize)> = (0..x.len())
        .into_par_iter()
        .filter(|&i| volume[i] < LIGHT * wanted[i])
        .filter_map(|i| {
            let mut best = (f64::INFINITY, usize::MAX);
            bins.near(
                x[i],
                |m| h[i] + m,
                |j| {
                    let r = norm(apart(i, j));
                    if j != i
                        && kind(i) == kind(j)
                        && volume[i] + volume[j] < HEAVY * wanted[i].min(wanted[j])
                        && r < 0.9 * (h[i] + h[j])
                        && (r, j) < best
                    {
                        best = (r, j);
                    }
                },
            );
            (best.1 != usize::MAX).then(|| (best.0, i.min(best.1), i.max(best.1)))
        })
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0).then((a.1, a.2).cmp(&(b.1, b.2))));
    let mut used = vec![false; x.len()];
    let mut merge = Vec::new();
    for (_, i, j) in pairs {
        if !used[i] && !used[j] {
            (used[i], used[j]) = (true, true);
            merge.push((i, j));
        }
    }
    merge.sort_unstable();
    Ok(Changes { split, merge })
}

/// A unit vector across `a` and `b`, and across the normal of a wall.
fn direction(a: [f64; 3], b: [f64; 3], wall: Option<[f64; 3]>, dim: usize) -> [f64; 3] {
    let unit = |v: [f64; 3]| {
        let l = norm(v);
        (l > 1e-12).then(|| v.map(|c| c / l))
    };
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let any = [1.0, 0.0, 0.0];
    let a = unit(a).unwrap_or(any);
    if dim == 2 {
        let n = wall.unwrap_or(a);
        return unit([-n[1], n[0], 0.0]).unwrap_or(any);
    }
    let across = |n: [f64; 3], m: [f64; 3]| {
        unit(cross(n, m)).filter(|_| {
            // (not when both point the same way)
            unit(m).is_some_and(|m| norm(cross(n, m)) > 0.1)
        })
    };
    across(wall.unwrap_or(a), if wall.is_some() { a } else { b })
        .or_else(|| across(wall.unwrap_or(a), [0.0, 0.0, 1.0]))
        .or_else(|| across(wall.unwrap_or(a), [0.0, 1.0, 0.0]))
        .unwrap_or(any)
}

/// The numbers of the splitting and merging of a run.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(crate) struct Counts {
    /// Particles split so far.
    pub(crate) split: usize,
    /// Pairs merged so far.
    pub(crate) merged: usize,
    /// Number of the next new particle.
    pub(crate) next: u32,
    /// Neighbour lists since the last look.
    pub(crate) lists: usize,
}

impl From<Counts> for Sizes {
    fn from(c: Counts) -> Self {
        Self {
            split: c.split,
            merged: c.merged,
            next: c.next,
            lists: c.lists,
        }
    }
}

impl From<Sizes> for Counts {
    fn from(c: Sizes) -> Self {
        Self {
            split: c.split,
            merged: c.merged,
            next: c.next,
            lists: c.lists,
        }
    }
}

impl Liquid {
    /// Splits and merges the particles towards the wanted spacing and gives
    /// all their smoothing lengths. Returns whether there are other
    /// particles than before (then they are not sorted any more). The three
    /// numbers are h over the spacing, the density at rest and the
    /// dimensions.
    pub(crate) fn adapt(
        &mut self,
        field: &Field,
        motions: &[Motion],
        time: f64,
        (smoothing, rho0, dim): (f64, f64, usize),
        n: &mut Counts,
        flat: impl Fn([f64; 3], f64) -> Option<[f64; 3]> + Sync,
    ) -> Result<bool, Error> {
        let spacing: Vec<f64> = self
            .x
            .par_iter()
            .map(|x| field.at(*x, motions, time))
            .collect();
        let wanted: Vec<f64> = spacing.par_iter().map(|s| s.powi(dim as i32)).collect();
        // the volume at rest; with several fluids the volume that the
        // particle has, because a gas does not keep that of its start
        let volume: Vec<f64> = if self.kind.is_empty() {
            self.m.par_iter().map(|m| m / rho0).collect()
        } else {
            (self.m.par_iter().zip(&self.rho))
                .map(|(m, rho)| m / rho)
                .collect()
        };
        let kind = |i: usize| self.kind.get(i).map_or(0, |k| u32::from(*k));
        let c = changes(&self.x, &volume, &wanted, dim, kind, flat)?;
        self.h = spacing.iter().map(|s| smoothing * s).collect();
        if c.is_empty() {
            return Ok(false);
        }
        n.split += c.split.len();
        n.merged += c.merge.len();
        for &(i, j) in &c.merge {
            let (a, b) = (self.m[i], self.m[j]);
            let m = a + b;
            let mean = |p: f64, q: f64| (a * p + b * q) / m;
            let mean3 = |p: [f64; 3], q: [f64; 3]| [0, 1, 2].map(|d| mean(p[d], q[d]));
            self.x[i] = mean3(self.x[i], self.x[j]);
            self.v[i] = mean3(self.v[i], self.v[j]);
            self.drift[i] = mean3(self.drift[i], self.drift[j]);
            self.rho[i] = mean(self.rho[i], self.rho[j]);
            self.rate[i] = mean(self.rate[i], self.rate[j]);
            self.surface[i] |= self.surface[j];
            self.alone[i] &= self.alone[j];
            self.m[i] = m;
            self.h[i] = smoothing * field.at(self.x[i], motions, time);
        }
        for &(i, e) in &c.split {
            let x = self.x[i];
            self.x[i] = [0, 1, 2].map(|d| x[d] + e[d]);
            self.m[i] *= 0.5;
            self.x.push([0, 1, 2].map(|d| x[d] - e[d]));
            self.v.push(self.v[i]);
            self.drift.push(self.drift[i]);
            self.rho.push(self.rho[i]);
            self.rate.push(self.rate[i]);
            self.surface.push(self.surface[i]);
            self.alone.push(self.alone[i]);
            self.m.push(self.m[i]);
            self.h.push(self.h[i]);
            if !self.kind.is_empty() {
                self.kind.push(self.kind[i]);
            }
            self.id.push(n.next);
            n.next = n.next.wrapping_add(1);
        }
        let mut gone = vec![false; self.x.len()];
        for &(_, j) in &c.merge {
            gone[j] = true;
        }
        fn keep<T: Copy>(v: &mut Vec<T>, gone: &[bool]) {
            let mut k = 0;
            v.retain(|_| {
                k += 1;
                !gone[k - 1]
            });
        }
        keep(&mut self.x, &gone);
        keep(&mut self.v, &gone);
        keep(&mut self.drift, &gone);
        keep(&mut self.rho, &gone);
        keep(&mut self.rate, &gone);
        keep(&mut self.surface, &gone);
        keep(&mut self.alone, &gone);
        keep(&mut self.m, &gone);
        keep(&mut self.h, &gone);
        keep(&mut self.id, &gone);
        if !self.kind.is_empty() {
            keep(&mut self.kind, &gone);
        }
        Ok(true)
    }
}

/// Σ V W and Σ V ∇W of a point.
pub(crate) type Sums = (f64, [f64; 3]);

/// The [`Sums`] of every point with the kernel of each pair (`None` of
/// `skip` points).
pub(crate) fn sums(
    x: &[[f64; 3]],
    volume: &[f64],
    h: &[f64],
    dim: usize,
    skip: impl Fn(usize) -> bool + Sync,
) -> Result<Vec<Option<Sums>>, Error> {
    let bins = Bins::new(x, h, dim)?;
    Ok((0..x.len())
        .into_par_iter()
        .map(|i| {
            if skip(i) {
                return None;
            }
            let (mut w, mut a) = (0.0, [0.0; 3]);
            bins.near(
                x[i],
                |m| h[i] + m,
                |j| {
                    let d = [0, 1, 2].map(|m| x[i][m] - x[j][m]);
                    let (r, support) = (norm(d), h[i] + h[j]);
                    if r < support {
                        let k = Kernel::new(0.5 * support, dim);
                        w += volume[j] * k.w(r);
                        let f = volume[j] * k.grad() * (1.0 - r / support).powi(3);
                        for m in 0..3 {
                            a[m] -= f * d[m];
                        }
                    }
                },
            );
            Some((w, a))
        })
        .collect())
}
