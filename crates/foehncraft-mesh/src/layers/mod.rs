//! Boundary-fitted layers around an immersed body, with the cut away from
//! the wall (L13 stage 3, D230–D232).
//!
//! **Why.** Cut cells at the wall have any size and shape, just where the
//! velocity and the temperature change most: the first cell height, and
//! with it y+, jumps from face to face. Here the background mesh is cut at
//! an outer surface a stack of layers away from the wall, and the space
//! between is filled with prisms of a controlled height that end on the
//! wall itself. The irregular cut cells lie outside the wall layer, where
//! the fields are smooth.
//!
//! **Steps** ([`cut_layered`]):
//!
//! 1. the local thickness of the stack: the full one where there is room,
//!    less in a gap between two walls, none where nothing fits (`thickness`);
//! 2. the cut of the background at the outer surface φ(x) = t(x)
//!    ([`crate::cut::cut`] on the body grown by its layers, `offset`);
//! 3. the columns: every wall face of that cut is the top of a column that
//!    runs back to the wall, split at the sharp edges of the body, filled
//!    with cells of growing height (`columns`). The layers share every
//!    outer face with one cut cell, so the mesh is conformal: no
//!    interpolation, no overlap;
//! 4. the check: every face must have d · S > 0 and every cell a positive
//!    volume; where a column fails, its stack is made thinner and the steps
//!    run again, down to a cut at the wall itself.
//!
//! The body gives its closest point ([`WallBody`]); no surface mesh of it is
//! needed, a triangle surface works as well as a formula.

mod cleave;
mod columns;
mod offset;
mod thickness;

use crate::cut::{CutOptions, CutReport, ImplicitBody, Sphere, cut};
use crate::geometry::{add, dot, norm, scale, sub};
use crate::surface::{Surface, SurfaceBody};
use crate::{Geometry, Mesh};
use offset::OffsetBody;
use rayon::prelude::*;

/// The closest point of a wall.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Foot {
    /// The point.
    pub point: [f64; 3],
    /// Unit normal of the wall there, out of the solid.
    pub normal: [f64; 3],
}

/// A body whose [`ImplicitBody::value`] is the signed distance and that
/// knows its closest wall point.
pub trait WallBody: ImplicitBody {
    /// The wall point nearest to `x`, `None` for a body without a wall.
    fn closest(&self, x: [f64; 3]) -> Option<Foot>;
}

impl WallBody for Sphere {
    fn closest(&self, x: [f64; 3]) -> Option<Foot> {
        let d = sub(x, self.centre);
        let l = norm(d);
        let normal = if l > 0.0 {
            scale(d, 1.0 / l)
        } else {
            [1.0, 0.0, 0.0]
        };
        Some(Foot {
            point: std::array::from_fn(|i| self.centre[i] + self.radius * normal[i]),
            normal,
        })
    }
}

impl WallBody for SurfaceBody<'_> {
    fn closest(&self, x: [f64; 3]) -> Option<Foot> {
        self.surface.closest_foot(x)
    }
}

impl Surface {
    fn closest_foot(&self, x: [f64; 3]) -> Option<Foot> {
        let c = self.bvh().closest(x)?;
        Some(Foot {
            point: c.point,
            normal: c.normal,
        })
    }
}

/// Options of the layers.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LayerOptions {
    /// Height of the first cell at the wall (m).
    pub first_height: f64,
    /// Ratio of the heights of two layers.
    pub growth: f64,
    /// Number of layers.
    pub count: usize,
    /// Background cells to keep in the middle of a gap between two walls.
    pub core_cells: f64,
    /// Stacks thinner than this fraction of the full one are left out: the
    /// cut runs along the wall there.
    pub min_thickness: f64,
    /// Largest slope of the thickness along the wall.
    pub slope: f64,
    /// Columns with a smaller part of the shadow of a background cell are
    /// joined to a neighbour.
    pub min_column: f64,
    /// Most sweeps that slide the feet into the inner corners (0: off).
    pub slide: usize,
    /// Cut cells below this volume fraction are merged
    /// ([`CutOptions::min_fraction`]).
    pub min_fraction: f64,
    /// Most rounds of making the stack thinner where a column fails.
    pub rounds: usize,
}

impl Default for LayerOptions {
    fn default() -> Self {
        Self {
            first_height: 0.0,
            growth: 1.2,
            count: 5,
            core_cells: 2.0,
            min_thickness: 0.1,
            slope: 0.5,
            min_column: 0.3,
            slide: 40,
            min_fraction: 0.3,
            rounds: 20,
        }
    }
}

impl LayerOptions {
    /// Thickness of the full stack (m).
    pub fn thickness(&self) -> f64 {
        self.first_height * geometric_sum(self.growth, self.count)
    }

    /// The heights of the layer edges over the stack, `count + 1` numbers
    /// from 0 (wall) to 1.
    pub fn fractions(&self) -> Vec<f64> {
        let all = geometric_sum(self.growth, self.count);
        let mut s: Vec<f64> = (0..=self.count)
            .map(|k| geometric_sum(self.growth, k) / all)
            .collect();
        s[self.count] = 1.0;
        s
    }

    /// Layers until the outermost is half as high as the background cells of
    /// the width `h` (m) are wide.
    pub fn count_for(&mut self, h: f64) {
        let (mut n, mut top) = (1, self.first_height);
        let mut all = top;
        while n < 1000 && (top * self.growth.sqrt() < 0.5 * h || all < 0.5 * h) {
            top *= self.growth;
            all += top;
            n += 1;
        }
        self.count = n;
    }

    /// Layers that fill the thickness `t` (m): the number that comes closest
    /// with the growth ratio, which is then adjusted to fill it exactly.
    pub fn fill(&mut self, t: f64) {
        let sum = |r: f64, n: usize| self.first_height * geometric_sum(r, n);
        let mut n = 1;
        while n < 1000 && sum(self.growth, n) < t {
            n += 1;
        }
        if n > 1 && t - sum(self.growth, n - 1) < sum(self.growth, n) - t {
            n -= 1;
        }
        self.count = n;
        if n == 1 || sum(1.0, n) >= t {
            self.first_height = t / n as f64;
            self.growth = 1.0;
            return;
        }
        let (mut lo, mut hi) = (1.0, 3.0f64.max(self.growth));
        while sum(hi, n) < t && hi < 100.0 {
            hi *= 2.0;
        }
        for _ in 0..60 {
            let m = 0.5 * (lo + hi);
            if sum(m, n) < t {
                lo = m;
            } else {
                hi = m;
            }
        }
        self.growth = 0.5 * (lo + hi);
    }

    fn check(&self) -> Result<(), String> {
        let bad = |what: &str| Err(format!("layers: {what}"));
        if !(self.first_height > 0.0 && self.first_height.is_finite()) {
            return bad("the height of the first layer must be positive");
        }
        if !(self.growth >= 1.0 && self.growth <= 3.0) {
            return bad("the growth ratio must be between 1 and 3");
        }
        if self.count == 0 || self.count > 1000 {
            return bad("the number of layers must be between 1 and 1000");
        }
        if !(self.slope > 0.0 && self.core_cells >= 0.0) {
            return bad("the slope must be positive and the core cells not negative");
        }
        if !(0.0..1.0).contains(&self.min_thickness) {
            return bad("the smallest stack must be a fraction below 1 of the full one");
        }
        Ok(())
    }
}

/// The width of the background cells across the wall (m): the median, over
/// the nodes of `mesh` within a cell of the wall, of the longest edge
/// projected on the wall normal; `None` when no wall crosses the mesh.
pub fn cell_width(mesh: &Mesh, body: &dyn WallBody) -> Option<f64> {
    let near = thickness::near_wall(mesh, body);
    if !(near.iter().any(|w| w.phi <= 0.0) && near.iter().any(|w| w.phi > 0.0)) {
        return None;
    }
    let mut h: Vec<f64> = near.iter().map(|w| w.width).filter(|&h| h > 0.0).collect();
    h.sort_by(f64::total_cmp);
    h.get(h.len() / 2).copied()
}

/// 1 + r + … (n terms).
fn geometric_sum(r: f64, n: usize) -> f64 {
    let mut s = 0.0;
    let mut t = 1.0;
    for _ in 0..n {
        s += t;
        t *= r;
    }
    s
}

/// What [`cut_layered`] did.
#[derive(Debug, Clone, Default)]
pub struct LayerReport {
    /// The cut at the outer surface.
    pub cut: CutReport,
    /// Columns of layer cells.
    pub columns: usize,
    /// Layer cells.
    pub cells: usize,
    /// Columns without a wall face: they end on a sharp edge of the body.
    pub wedges: usize,
    /// Outer faces split along an edge of the body.
    pub split: usize,
    /// Cut cells that wrapped round an edge of the body, cut in two.
    pub cleft: usize,
    /// Small pieces joined to a neighbour.
    pub joined: usize,
    /// Edges of the outer surface that span an inner corner.
    pub inner_corners: usize,
    /// Points of a sharp edge left out since the stack is too thin above
    /// them.
    pub chamfered: usize,
    /// Outer faces that lie on the wall itself (no room for layers).
    pub bare: usize,
    /// Wall points where the stack is thinner than the full one.
    pub limited: usize,
    /// Smallest and mean height of the first layer over the wall faces with
    /// layers, twice the distance from the cell centroid to its wall face
    /// (m).
    pub first_height: (f64, f64),
    /// Share of the wall area that carries layers, that carries the full
    /// stack (within 5 %).
    pub covered: f64,
    /// Share of the wall area that carries the full stack (within 5 %).
    pub full: f64,
    /// Share of the wall area with layers where the wall bends by more than half the
    /// height of the first cell between two columns: the middle of a side
    /// face lies further from the cell centroid along the normal than the
    /// wall does, so an unlimited linear extrapolation to that face passes
    /// the wall value.
    pub bent: f64,
    /// Rounds of the build.
    pub rounds: usize,
    /// Wall area per body (m²).
    pub wall_area: Vec<f64>,
    /// Fluid volume (m³).
    pub fluid_volume: f64,
    /// Largest |Σ S| of a cell over its largest face.
    pub max_closure: f64,
    /// Faces with d · S ≤ 0 left (zero on a usable mesh).
    pub bad_faces: usize,
    /// Cells that do not close or with a volume that is not positive (zero
    /// on a usable mesh).
    pub bad_cells: usize,
}

/// The result of [`cut_layered`].
#[derive(Debug, Clone)]
pub struct LayeredMesh {
    /// The mesh: first the cells of the cut background, then the layer
    /// cells, column by column from the wall outward; the boundaries as for
    /// [`crate::cut::cut`].
    pub mesh: Mesh,
    /// Cells of the cut background, `0..n_background`.
    pub n_background: usize,
    /// Cell of the input mesh each cell comes from: for a layer cell that
    /// of the cut cell above its column.
    pub parent: Vec<u32>,
    /// The input cells in every cell of the cut background.
    pub covers: Vec<Vec<u32>>,
    /// Layer of every cell, counted from the wall (0: background).
    pub layer: Vec<u16>,
    /// The report.
    pub report: LayerReport,
}

/// Cuts `mesh` a stack of layers away from the wall of `body` and fills the
/// space with the layers. `names` are the wall boundaries, one per body
/// ([`ImplicitBody::patch`]).
pub fn cut_layered(
    mesh: &Mesh,
    body: &dyn WallBody,
    names: &[String],
    opt: &LayerOptions,
) -> Result<LayeredMesh, String> {
    opt.check()?;
    let full = opt.thickness();
    let mut th = thickness::rooms(mesh, body, full, opt);
    let limited = th.limits();
    let geo0 = Geometry::compute(mesh);
    let width = cell_width(mesh, body).unwrap_or(full);
    let mut retreat = Retreat {
        width,
        least: (opt.min_thickness * full).max(thickness::LOWEST * width),
        rounds: opt.rounds,
        failed: Vec::new(),
    };
    let copt = CutOptions {
        min_fraction: opt.min_fraction,
        // (on the walls without layers)
        wall_point: true,
        face_point: true,
    };
    let mut round = 0;
    loop {
        round += 1;
        let outer = OffsetBody {
            body,
            thickness: &th,
        };
        let mut c = cut(mesh, &outer, names, &copt)?;
        let first_wall = c.mesh.boundaries.len() - names.len();
        if let Some(m) = columns::close_gaps(&c.mesh, first_wall)? {
            c.mesh = m;
        }
        let size =
            |cell: usize, n: [f64; 3]| columns::shadow(mesh, &geo0, c.parent[cell] as usize, n);
        let outside = std::mem::take(&mut c.mesh);
        let g = match columns::grow(outside, body, first_wall, &th, opt, &size) {
            Ok(g) => g,
            Err(f) if f.places.is_empty() || round >= opt.rounds => return Err(f.what),
            Err(f) => {
                let failed = f
                    .places
                    .iter()
                    .map(|&(x, r)| place(body, x, th.at(x), r))
                    .collect();
                if retreat.back(&mut th, failed) {
                    continue;
                }
                return Err(f.what);
            }
        };
        let n_background = g.origin.len();
        let geo = &g.geo;
        // (a little more than the whole input cell: a merged one is longer
        // than the place that fails)
        let around = |i: usize| {
            let k = c.parent[g.origin[i] as usize] as usize;
            let x: Vec<[f64; 3]> = mesh
                .cell_face_iter(k)
                .flat_map(|(f, _)| mesh.face(f))
                .map(|&i| sub(mesh.points[i as usize], geo0.cell_centroid[k]))
                .collect();
            scale(thickness::longest(&x), 2.4)
        };
        let (bad_faces, bad_cells, cols, bare) = check(&g, geo, n_background, &around);
        if !(cols.is_empty() && bare.is_empty()) && round < opt.rounds {
            // (a face of the cut itself: the stack below it, if there is one)
            let mut failed: Vec<Failure> = bare
                .iter()
                .map(|&(x, r)| place(body, x, th.at(x), r))
                .collect();
            failed.extend(cols.iter().map(|&k| {
                let (at, up, t) = g.feet[k as usize];
                let r = g.reach[k as usize];
                Failure { at, up, t, r }
            }));
            if retreat.back(&mut th, failed) {
                continue;
            }
        }
        let mut parent: Vec<u32> = g.origin.iter().map(|&i| c.parent[i as usize]).collect();
        let covers = g
            .origin
            .iter()
            .map(|&i| c.covers[i as usize].clone())
            .collect();
        for i in n_background..g.mesh.n_cells {
            parent.push(parent[g.above[i] as usize]);
        }
        let mut report = LayerReport {
            columns: g.report.columns,
            cells: g.mesh.n_cells - n_background,
            wedges: g.report.wedges,
            split: g.report.split,
            cleft: g.report.cleft,
            joined: g.report.joined,
            inner_corners: g.report.inner_corners,
            chamfered: g.report.chamfered,
            bare: g.report.flat_tops,
            limited,
            rounds: round,
            fluid_volume: geo.cell_volume.iter().sum(),
            bad_faces,
            bad_cells,
            cut: c.report,
            ..LayerReport::default()
        };
        measure(&g, geo, names.len(), full, &mut report);
        return Ok(LayeredMesh {
            n_background,
            mesh: g.mesh,
            parent,
            covers,
            layer: g.layer,
            report,
        });
    }
}

/// A place where a column fails.
#[derive(Debug, Clone, Copy)]
struct Failure {
    /// Its foot.
    at: [f64; 3],
    /// Direction of the stack.
    up: [f64; 3],
    /// Height of the stack (0: a bare wall).
    t: f64,
    /// Half its extent along x, y and z.
    r: [f64; 3],
}

/// The failure at the point `x` over the wall.
fn place(body: &dyn WallBody, x: [f64; 3], t: f64, r: [f64; 3]) -> Failure {
    let (at, up) = match body.closest(x) {
        Some(f) => {
            let d = sub(x, f.point);
            let l = norm(d);
            let up = if l > 1e-3 * norm(r) && body.value(x) > 0.0 {
                scale(d, 1.0 / l)
            } else {
                f.normal
            };
            (f.point, up)
        }
        None => (x, [0.0; 3]),
    };
    Failure { at, up, t, r }
}

/// Makes the stacks thinner where columns fail.
struct Retreat {
    /// Width of the background cells at the wall.
    width: f64,
    /// Lower stacks are left out.
    least: f64,
    /// Most rounds.
    rounds: usize,
    /// The places of every round so far.
    failed: Vec<Vec<Failure>>,
}

impl Retreat {
    /// Thinner stacks at the places of this round: a little the first time a
    /// place fails, since the cut then meets the background elsewhere; none
    /// where it has failed in many rounds, and in the last rounds, over a
    /// neighbourhood that grows: between a bare wall and a full stack the
    /// stack needs some width.
    /// Whether anything changed.
    fn back(&mut self, th: &mut thickness::Thickness, failed: Vec<Failure>) -> bool {
        const LESS: [f64; 10] = [0.95, 0.9, 0.85, 0.8, 0.75, 0.7, 0.65, 0.6, 0.5, 0.4];
        const LAST: usize = 4;
        // how many rounds the last ones have gone on
        let round = self.failed.len() + 1;
        let end = (round + LAST + 1).saturating_sub(self.rounds);
        let mut changed = false;
        for &Failure { at, up, t, r } in &failed {
            let near = |q: &Failure| {
                let d = sub(at, q.at);
                (0..3).all(|i| d[i].abs() <= r[i].max(q.r[i]).max(0.5 * self.width))
            };
            let before = self.failed.iter().filter(|v| v.iter().any(near)).count();
            if t <= 0.0 && before > 5 {
                // the cut along the bare wall itself fails here
                continue;
            }
            changed = true;
            if t <= 0.0 {
                th.limit(at, up, 0.0, scale(r, 1.5 + 0.5 * before as f64));
            } else if end == 0 && before < LESS.len() && LESS[before] * t >= self.least {
                th.limit(at, up, LESS[before] * t, r);
            } else {
                let more = end.max((before + 1).saturating_sub(LESS.len()));
                let wide = r.map(|r| r.max(0.6 * self.width) * (more + 1) as f64);
                th.limit(at, up, 0.0, wide);
            }
        }
        self.failed.push(failed);
        changed
    }
}

/// Number of faces and of cells the discretisation refuses, the columns
/// they belong to and the places (centre, extent along x, y and z) of those
/// that touch no layer.
type Faults = (usize, usize, Vec<u32>, Vec<([f64; 3], [f64; 3])>);

/// What the discretisation would refuse. `around` gives the extent of the
/// place at a background cell.
fn check(
    g: &columns::Grown,
    geo: &Geometry,
    n_background: usize,
    around: &dyn Fn(usize) -> [f64; 3],
) -> Faults {
    let m = &g.mesh;
    let ni = m.n_interior_faces();
    let first_layer = |f: usize| {
        m.owner[f] as usize >= n_background || (f < ni && m.neighbour[f] as usize >= n_background)
    };
    let bad: Vec<usize> = (0..m.n_faces())
        .into_par_iter()
        .filter(|&f| {
            if !first_layer(f) {
                return !crate::cut::face_ok(m, geo, f);
            }
            let mut s = geo.face_area[f];
            let o = m.owner[f] as usize;
            if f < ni {
                // the faces of one pair of cells are one face to the
                // discretisation
                let same = |g: usize| m.owner[g] == m.owner[f] && m.neighbour[g] == m.neighbour[f];
                let mut g = f;
                while g > 0 && same(g - 1) {
                    g -= 1;
                    s = add(s, geo.face_area[g]);
                }
                g = f + 1;
                while g < ni && same(g) {
                    s = add(s, geo.face_area[g]);
                    g += 1;
                }
            }
            let d = if f < ni {
                sub(
                    geo.cell_centroid[m.neighbour[f] as usize],
                    geo.cell_centroid[o],
                )
            } else {
                sub(geo.face_centroid[f], geo.cell_centroid[o])
            };
            let v = dot(d, s);
            v.is_nan() || v <= 1e-3 * norm(d) * norm(s)
        })
        .collect();
    let mut cells: Vec<usize> = (0..m.n_cells)
        .filter(|&c| geo.cell_volume[c].is_nan() || geo.cell_volume[c] <= 0.0)
        .collect();
    let mut cols: Vec<u32> = Vec::new();
    let mut bare = Vec::new();
    for &f in &bad {
        if !first_layer(f) {
            let c = m.owner[f] as usize;
            bare.push((geo.face_centroid[f], around(c)));
            continue;
        }
        cols.push(g.column[m.owner[f] as usize]);
        if f < ni {
            cols.push(g.column[m.neighbour[f] as usize]);
        }
    }
    // cells whose faces do not close, edge by edge: the feet of the column
    // cross
    cells.par_extend((0..m.n_cells).into_par_iter().filter(|&c| {
        let mut e: Vec<(u32, u32)> = Vec::new();
        for (f, nb) in m.cell_face_iter(c) {
            let r = m.face(f);
            for i in 0..r.len() {
                let (u, v) = (r[i], r[(i + 1) % r.len()]);
                e.push(if nb { (v, u) } else { (u, v) });
            }
        }
        e.sort_unstable();
        e.windows(2).any(|w| w[0] == w[1])
            || e.iter().any(|&(u, v)| e.binary_search(&(v, u)).is_err())
    }));
    cells.sort_unstable();
    cells.dedup();
    for &c in &cells {
        if c < n_background {
            bare.push((geo.cell_centroid[c], around(c)));
        } else {
            cols.push(g.column[c]);
        }
    }
    cols.retain(|&c| c != u32::MAX);
    cols.sort_unstable();
    cols.dedup();
    (bad.len(), cells.len(), cols, bare)
}

/// Areas, heights and closure of the final mesh.
fn measure(g: &columns::Grown, geo: &Geometry, n_bodies: usize, full: f64, r: &mut LayerReport) {
    let m = &g.mesh;
    let first_wall = m.boundaries.len() - n_bodies;
    let (mut all, mut with, mut whole, mut bent) = (0.0, 0.0, 0.0, 0.0);
    let (mut hmin, mut hsum) = (f64::INFINITY, 0.0);
    for b in &m.boundaries[first_wall..] {
        let mut area = 0.0;
        for f in b.range() {
            let a = norm(geo.face_area[f]);
            area += a;
            let c = m.owner[f] as usize;
            if g.layer[c] == 1 {
                with += a;
                let col = g.column[c] as usize;
                if g.feet[col].2 >= 0.95 * full {
                    whole += a;
                }
                let d = sub(geo.cell_centroid[c], geo.face_centroid[f]);
                let h = 2.0 * dot(d, geo.face_area[f]).abs() / a;
                hmin = hmin.min(h);
                hsum += h * a;
                // the side faces towards the first cells of other columns
                let off = m
                    .cell_face_iter(c)
                    .filter(|&(s, _)| {
                        m.neighbour.get(s).is_some_and(|&n| {
                            let o = if n as usize == c { m.owner[s] } else { n };
                            g.layer[o as usize] == 1
                        })
                    })
                    .map(|(s, _)| {
                        let e = sub(geo.face_centroid[s], geo.cell_centroid[c]);
                        dot(e, geo.face_area[f]).abs() / a
                    })
                    .fold(0.0, f64::max);
                if off > 0.5 * h {
                    bent += a;
                }
            }
        }
        all += area;
        r.wall_area.push(area);
    }
    if with > 0.0 {
        r.first_height = (hmin, hsum / with);
        r.bent = bent / with;
    }
    if all > 0.0 {
        r.covered = with / all;
        r.full = whole / all;
    }
    r.max_closure = (0..m.n_cells)
        .map(|c| {
            let largest = m
                .cell_face_iter(c)
                .map(|(f, _)| norm(geo.face_area[f]))
                .fold(0.0, f64::max);
            norm(geo.closure(m, c)) / largest
        })
        .fold(0.0, f64::max);
}
