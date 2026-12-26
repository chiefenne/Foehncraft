//! Refinement steered by a finished run, `[mesh.refine]` (first
//! solution-driven step of L14, on the kernel of [`crate::refine`]).
//!
//! The hexahedra where the quantities of a result file are largest are
//! halved in the three directions, between two runs. Every quantity of
//! `by` ranks the cells from the largest value down; the rank of a cell is
//! the volume of the cells before it. With several quantities a cell takes
//! its best rank, so each quantity has the same say whatever its unit, and
//! `share` is the volume refined in all: two quantities share it, they do
//! not double it.
//!
//! The result may lie on another mesh of the same body. A cell takes the
//! largest value of the result cells that lie nearest to its centre, or
//! the value of the nearest result cell when there is none.

use crate::geometry::{Geometry, dot, norm, sub};
use crate::mesh::Mesh;
use crate::refine::{MAX_LEVELS, RefineOptions, refine_keeping_height};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

/// `[mesh.refine]`: halve the hexahedra where a finished run asks for it.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct RefineSection {
    /// Result file of the finished run, `<run folder>/fields.vtkhdf`
    /// (relative to the case file). Its mesh may be another one of the same
    /// body, in metres.
    pub result: PathBuf,
    /// The quantities that steer: a cell field of the result such as `k`, or
    /// `grad(pressure)` for the size of the gradient of a field. With
    /// several, each ranks the cells and a cell takes its best rank.
    pub by: Vec<String>,
    /// Share of the volume of the mesh that is refined, for all quantities
    /// together (default 0.1).
    #[serde(default = "share_default")]
    pub share: f64,
    /// Halvings where the rank is best (1 to 6, default 1): each further
    /// level takes the better half of the volume of the level before.
    #[serde(default = "levels_default")]
    pub levels: u32,
    /// Walls whose first cells keep their height: they are halved along the
    /// wall only, so that y+ stays as it is.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub keep_height: Vec<String>,
    /// Cells left as they are, `boundary = distance` in m: the cells on that
    /// boundary, and those whose centre lies closer to it than the distance.
    /// `inlet = 0.025` leaves out the flow next to an opening.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub keep: BTreeMap<String, f64>,
}

fn share_default() -> f64 {
    0.1
}

fn levels_default() -> u32 {
    1
}

/// A `[mesh.refine]` table that cannot be used. The flow layer gives it the
/// diagnostic code `MESH007`.
#[derive(Debug, Clone)]
pub struct RefineError(pub String);

impl std::fmt::Display for RefineError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "[mesh.refine]: {}", self.0)
    }
}

impl std::error::Error for RefineError {}

fn bad<T>(message: impl Into<String>) -> anyhow::Result<T> {
    Err(anyhow::Error::new(RefineError(message.into())))
}

/// Refines `mesh` (in metres, boundaries renamed) as `[mesh.refine]` asks;
/// returns the mesh and a sentence on what was done.
pub fn refine_by_result(mesh: &Mesh, s: &RefineSection) -> anyhow::Result<(Mesh, String)> {
    if s.by.is_empty() {
        return bad("`by` names no quantity, for example by = [\"grad(pressure)\", \"k\"]");
    }
    if !(s.share > 0.0 && s.share <= 1.0) {
        return bad(format!(
            "`share` must lie above 0 and up to 1, not {}",
            s.share
        ));
    }
    if !(1..=MAX_LEVELS).contains(&s.levels) {
        return bad(format!(
            "`levels` must be 1 to {MAX_LEVELS}, not {}",
            s.levels
        ));
    }
    let geo = Geometry::compute(mesh);
    let kept = kept_cells(mesh, &geo, &s.keep)?;
    let walls = s
        .keep_height
        .iter()
        .map(|name| boundary(mesh, "keep_height", name))
        .collect::<anyhow::Result<Vec<usize>>>()?;

    let fields: Vec<(&str, bool)> = s.by.iter().map(|q| quantity(q)).collect();
    let names: Vec<&str> = fields.iter().map(|&(n, _)| n).collect();
    let (old, values) = read_result(&s.result, &names).map_err(|e| {
        anyhow::Error::new(crate::case::ReadError(format!(
            "[mesh.refine] result {}: {e}",
            s.result.display()
        )))
    })?;
    let old_geo = Geometry::compute(&old);
    let map = Transfer::new(&old_geo.cell_centroid, &geo.cell_centroid[..mesh.n_cells]);
    // the best rank of each cell over the quantities
    let mut rank = vec![f64::INFINITY; mesh.n_cells];
    for (v, &(_, gradient)) in values.iter().zip(&fields) {
        let steering = if gradient {
            gradient_size(&old, &old_geo, v)
        } else {
            v.clone()
        };
        if let Some(c) = steering.iter().position(|x| !x.is_finite()) {
            return bad(format!(
                "a quantity of `by` is not a finite number in cell {c} of the result"
            ));
        }
        let here = map.largest(&steering);
        let mut before = 0.0;
        for c in ordered(&kept, |a, b| here[b].total_cmp(&here[a])) {
            rank[c] = rank[c].min(before);
            before += geo.cell_volume[c];
        }
    }
    let volume: f64 = geo.cell_volume[..mesh.n_cells].iter().sum();
    let mut halvings = vec![0u32; mesh.n_cells];
    let mut before = 0.0;
    for c in ordered(&kept, |a, b| rank[a].total_cmp(&rank[b])) {
        // to the nearest cell: more than half of it lies within the share
        let middle = before + 0.5 * geo.cell_volume[c];
        halvings[c] = (0..s.levels)
            .take_while(|&l| middle < s.share * volume * 0.5f64.powi(l as i32))
            .count() as u32;
        if halvings[c] == 0 {
            break;
        }
        before += geo.cell_volume[c];
    }

    let r = refine_keeping_height(
        mesh,
        &RefineOptions {
            levels: s.levels,
            keep_direction: is_planar(mesh).then_some([0.0, 0.0, 1.0]),
        },
        &walls,
        |c| c.level < halvings[c.parent],
    )
    .or_else(bad)?;
    let rep = &r.report;
    if rep.refined == 0 {
        return bad(format!(
            "no cell was refined: {} of {} cells are not hexahedra and only hexahedra can be \
             halved (a mesh of blocks has them), {} are kept by `keep`, and `share` must hold a cell",
            rep.not_hexahedra,
            rep.cells_in,
            kept.iter().filter(|&&k| k).count()
        ));
    }
    let describe = format!(
        "refined by {} of {}: {} of {} cells halved ({} more by the 2:1 balance), {} cells kept by \
         `keep`, {} not hexahedra, {} faces between levels",
        s.by.join(" and "),
        s.result.display(),
        rep.refined,
        rep.cells_in,
        rep.balance,
        kept.iter().filter(|&&k| k).count(),
        rep.not_hexahedra,
        rep.hanging_faces
    );
    Ok((r.mesh, describe))
}

/// The mesh of a result file and the cell fields `names` on it.
#[cfg(feature = "hdf5")]
fn read_result(file: &Path, names: &[&str]) -> Result<(Mesh, Vec<Vec<f64>>), String> {
    use crate::format::vtkhdf;
    let mesh = vtkhdf::read_file(file, &crate::format::ReadOptions::default())?.mesh;
    let values = vtkhdf::read_cell_fields(file, names)?;
    if mesh.n_cells == 0 || values.iter().any(|v| v.len() != mesh.n_cells) {
        return Err("the fields and the mesh differ in length".into());
    }
    Ok((mesh, values))
}

#[cfg(not(feature = "hdf5"))]
fn read_result(_: &Path, _: &[&str]) -> Result<(Mesh, Vec<Vec<f64>>), String> {
    Err("this program was built without HDF5 and cannot read it".into())
}

/// The field a quantity of `by` reads and whether its gradient is meant.
fn quantity(q: &str) -> (&str, bool) {
    let q = q.trim();
    match q.strip_prefix("grad(").and_then(|r| r.strip_suffix(')')) {
        Some(field) => (field.trim(), true),
        None => (q, false),
    }
}

/// The cells that are not kept, in the order of `by` (ties: cell number).
fn ordered(kept: &[bool], by: impl Fn(usize, usize) -> std::cmp::Ordering) -> Vec<usize> {
    let mut order: Vec<usize> = (0..kept.len()).filter(|&c| !kept[c]).collect();
    order.sort_by(|&a, &b| by(a, b).then(a.cmp(&b)));
    order
}

/// Every node on one of two planes z = const (one cell thick).
fn is_planar(mesh: &Mesh) -> bool {
    let (lo, hi) = mesh.bounding_box();
    let tol = 1e-9 * norm(sub(hi, lo));
    mesh.points
        .iter()
        .all(|p| (p[2] - lo[2]).abs() <= tol || (p[2] - hi[2]).abs() <= tol)
}

/// The number of the boundary that the setting `key` names.
fn boundary(mesh: &Mesh, key: &str, name: &str) -> anyhow::Result<usize> {
    let at = mesh.boundaries.iter().position(|b| b.name == name);
    at.map_or_else(
        || {
            let have: Vec<&str> = mesh.boundaries.iter().map(|b| b.name.as_str()).collect();
            bad(format!(
                "`{key}` names the boundary `{name}`; the mesh has {}",
                have.join(", ")
            ))
        },
        Ok,
    )
}

/// The cells that `keep` leaves as they are.
fn kept_cells(
    mesh: &Mesh,
    geo: &Geometry,
    keep: &BTreeMap<String, f64>,
) -> anyhow::Result<Vec<bool>> {
    let mut kept = vec![false; mesh.n_cells];
    for (name, &distance) in keep {
        let b = &mesh.boundaries[boundary(mesh, "keep", name)?];
        if !(distance.is_finite() && distance >= 0.0) {
            return bad(format!(
                "keep.{name} must be a distance in m from 0 up, not {distance}"
            ));
        }
        for f in b.range() {
            kept[mesh.owner[f] as usize] = true;
        }
        if distance > 0.0 && b.len > 0 {
            let faces = &geo.face_centroid[b.range()];
            let tree = KdTree::new(faces);
            for (k, &x) in kept.iter_mut().zip(&geo.cell_centroid) {
                *k = *k || norm(sub(faces[tree.nearest(x)], x)) < distance;
            }
        }
    }
    Ok(kept)
}

/// The size of the gradient of a cell field: least squares over the
/// neighbours across the faces, weighted by the inverse squared distance.
fn gradient_size(mesh: &Mesh, geo: &Geometry, v: &[f64]) -> Vec<f64> {
    let mut a = vec![[[0.0; 3]; 3]; mesh.n_cells];
    let mut b = vec![[0.0; 3]; mesh.n_cells];
    for f in 0..mesh.n_inner_faces {
        let (p, n) = (mesh.owner[f] as usize, mesh.neighbour[f] as usize);
        let d = sub(geo.cell_centroid[n], geo.cell_centroid[p]);
        let w = 1.0 / dot(d, d);
        // the same from both sides: d and the difference change sign together
        for c in [p, n] {
            for i in 0..3 {
                b[c][i] += w * d[i] * (v[n] - v[p]);
                for j in 0..3 {
                    a[c][i][j] += w * d[i] * d[j];
                }
            }
        }
    }
    a.iter_mut()
        .zip(&b)
        .map(|(a, &b)| {
            // a direction without neighbours (a planar mesh) gets no gradient
            let small = 1e-9 * (a[0][0] + a[1][1] + a[2][2]);
            if small == 0.0 {
                return 0.0;
            }
            for (i, row) in a.iter_mut().enumerate() {
                row[i] += small;
            }
            norm(solve(a, b))
        })
        .collect()
}

/// Cramer's rule for a symmetric matrix.
fn solve(a: &[[f64; 3]; 3], b: [f64; 3]) -> [f64; 3] {
    use crate::geometry::{cross, scale};
    let det = dot(a[0], cross(a[1], a[2]));
    let x = [cross(a[1], a[2]), cross(a[2], a[0]), cross(a[0], a[1])];
    scale([dot(x[0], b), dot(x[1], b), dot(x[2], b)], 1.0 / det)
}

/// Carries values of the result's cells to the cells of the mesh.
struct Transfer {
    /// The nearest result cell of each cell.
    nearest: Vec<usize>,
    /// The nearest cell of each result cell.
    into: Vec<usize>,
}

impl Transfer {
    fn new(old: &[[f64; 3]], new: &[[f64; 3]]) -> Self {
        let (from, to) = (KdTree::new(old), KdTree::new(new));
        Self {
            nearest: new.iter().map(|&x| from.nearest(x)).collect(),
            into: old.iter().map(|&x| to.nearest(x)).collect(),
        }
    }

    fn largest(&self, v: &[f64]) -> Vec<f64> {
        let mut out = vec![f64::NEG_INFINITY; self.nearest.len()];
        for (&c, &x) in self.into.iter().zip(v) {
            out[c] = out[c].max(x);
        }
        for (o, &n) in out.iter_mut().zip(&self.nearest) {
            if *o == f64::NEG_INFINITY {
                *o = v[n];
            }
        }
        out
    }
}

/// The nearest of a fixed set of points: a balanced k-d tree, the median of
/// each range at its middle, split along x, y, z in turn.
struct KdTree<'a> {
    points: &'a [[f64; 3]],
    order: Vec<usize>,
}

impl<'a> KdTree<'a> {
    fn new(points: &'a [[f64; 3]]) -> Self {
        fn build(points: &[[f64; 3]], order: &mut [usize], axis: usize) {
            if order.len() < 2 {
                return;
            }
            let (low, _, high) = order.select_nth_unstable_by(order.len() / 2, |&a, &b| {
                points[a][axis].total_cmp(&points[b][axis]).then(a.cmp(&b))
            });
            build(points, low, (axis + 1) % 3);
            build(points, high, (axis + 1) % 3);
        }
        let mut order: Vec<usize> = (0..points.len()).collect();
        build(points, &mut order, 0);
        Self { points, order }
    }

    /// The nearest point; of several at the same distance the one with the
    /// smallest number. The set must not be empty.
    fn nearest(&self, x: [f64; 3]) -> usize {
        let mut best = (f64::INFINITY, usize::MAX);
        self.search(&self.order, 0, x, &mut best);
        best.1
    }

    fn search(&self, order: &[usize], axis: usize, x: [f64; 3], best: &mut (f64, usize)) {
        let Some(&at) = order.get(order.len() / 2) else {
            return;
        };
        let d = sub(self.points[at], x);
        let here = (dot(d, d), at);
        if here < *best {
            *best = here;
        }
        let (low, high) = (&order[..order.len() / 2], &order[order.len() / 2 + 1..]);
        let (first, second) = if d[axis] > 0.0 {
            (low, high)
        } else {
            (high, low)
        };
        self.search(first, (axis + 1) % 3, x, best);
        if d[axis] * d[axis] <= best.0 {
            self.search(second, (axis + 1) % 3, x, best);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The tree finds what a search through all points finds, ties
    /// included (points on a grid).
    #[test]
    fn the_nearest_point_is_the_nearest() {
        let points: Vec<[f64; 3]> = (0..343)
            .map(|i| [(i % 7) as f64, (i / 7 % 7) as f64, (i / 49) as f64])
            .collect();
        let tree = KdTree::new(&points);
        for i in 0..500 {
            let t = i as f64;
            // every second point halfway between grid points
            let x = if i % 2 == 0 {
                [
                    (i % 13) as f64 / 2.0,
                    (i % 11) as f64 / 2.0,
                    (i % 5) as f64 / 2.0,
                ]
            } else {
                [t * 0.37 % 7.0, t * 0.73 % 7.0, t * 0.19 % 7.0]
            };
            let want = (0..points.len())
                .map(|k| {
                    let d = sub(points[k], x);
                    (dot(d, d), k)
                })
                .min_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)))
                .map(|w| w.1);
            assert_eq!(Some(tree.nearest(x)), want);
        }
    }

    #[test]
    fn quantities_are_fields_or_gradients() {
        assert_eq!(quantity("k"), ("k", false));
        assert_eq!(quantity(" grad( pressure ) "), ("pressure", true));
    }
}
