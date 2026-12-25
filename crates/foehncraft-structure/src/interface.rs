//! The map between a structure and the points of a flow mesh on its wet
//! surface (stage MS6 of the moving solids plan).
//!
//! Every point of the flow (a node of a wall face) is tied to the closest
//! point of the structure: the axis of a beam, the mid-surface of a shell
//! or the outer faces of a solid. Its displacement comes from the shape
//! functions of that element; beams and shells add θ × r for the lever r
//! from the axis or mid-surface to the point (half the thickness, the
//! overhang at an edge), so a point on the face of a reed moves with the
//! section it belongs to. Written for all points,
//!
//! d = H u,
//!
//! a sparse matrix H on the free unknowns u of the structure. The forces on
//! the points go back by its transpose, f = Hᵀ F, so the work of the flow on
//! the points and the work on the structure are the same number, F·d = f·u,
//! for any two meshes (Farhat, Lesoinne & Le Tallec 1998, *Comput. Methods
//! Appl. Mech. Eng.* 157). A rigid motion of the structure moves the points
//! rigidly, so the total force and moment are kept too.

use crate::beam::{self, cross, dot3, norm, sub};
use crate::model::{DOFS, Model, System};
use crate::{Error, codes, solid};
use std::collections::HashMap;

/// The matrix H of a set of points.
#[derive(Debug, Clone, Default)]
pub struct Interface {
    /// Row starts (3 rows per point).
    ptr: Vec<usize>,
    /// Free unknown and weight of the entries.
    entries: Vec<(usize, f64)>,
    /// Distance of each point from the structure's axis, mid-surface or
    /// face (m).
    pub distance: Vec<f64>,
}

/// The place of a point on the structure.
struct Place {
    distance: f64,
    /// Unknowns of the model and their weights for x, y, z.
    rows: [Vec<(usize, f64)>; 3],
}

/// The closest point of the segment a–b to `x`: ξ ∈ [0, 1].
fn on_segment(a: [f64; 3], b: [f64; 3], x: [f64; 3]) -> f64 {
    let d = sub(b, a);
    (dot3(sub(x, a), d) / dot3(d, d)).clamp(0.0, 1.0)
}

/// The closest point of the triangle a, b, c to `x` as (r, s) with the
/// point a + r (b − a) + s (c − a) (Ericson, *Real-Time Collision
/// Detection*, 2005, section 5.1.5).
fn on_triangle(t: [[f64; 3]; 3], x: [f64; 3]) -> [f64; 2] {
    let [a, b, c] = t;
    let (ab, ac, ap) = (sub(b, a), sub(c, a), sub(x, a));
    let (d1, d2) = (dot3(ab, ap), dot3(ac, ap));
    if d1 <= 0.0 && d2 <= 0.0 {
        return [0.0, 0.0];
    }
    let bp = sub(x, b);
    let (d3, d4) = (dot3(ab, bp), dot3(ac, bp));
    if d3 >= 0.0 && d4 <= d3 {
        return [1.0, 0.0];
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        return [d1 / (d1 - d3), 0.0];
    }
    let cp = sub(x, c);
    let (d5, d6) = (dot3(ab, cp), dot3(ac, cp));
    if d6 >= 0.0 && d5 <= d6 {
        return [0.0, 1.0];
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        return [0.0, d2 / (d2 - d6)];
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && d4 - d3 >= 0.0 && d5 - d6 >= 0.0 {
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return [1.0 - w, w];
    }
    let den = 1.0 / (va + vb + vc);
    [vb * den, vc * den]
}

/// The closest point of a quadrilateral surface `at(r, s)` (position and
/// its two derivatives) on [−1, 1]² to `x`: Gauss–Newton with the bounds
/// held one at a time.
fn on_quad(at: impl Fn(f64, f64) -> [[f64; 3]; 3], x: [f64; 3]) -> [f64; 2] {
    let (mut r, mut s) = (0.0, 0.0);
    for _ in 0..50 {
        let [p, tr, ts] = at(r, s);
        let d = sub(x, p);
        let (a, b, c) = (dot3(tr, tr), dot3(tr, ts), dot3(ts, ts));
        let (f, g) = (dot3(tr, d), dot3(ts, d));
        let det = a * c - b * b;
        if det <= 0.0 {
            break;
        }
        let (mut nr, mut ns) = (r + (c * f - b * g) / det, s + (a * g - b * f) / det);
        if !(-1.0..=1.0).contains(&nr) {
            // on the side r = ±1 the best s
            nr = nr.clamp(-1.0, 1.0);
            ns = s + (g - b * (nr - r)) / c;
        }
        if !(-1.0..=1.0).contains(&ns) {
            ns = ns.clamp(-1.0, 1.0);
            nr = (r + (f - b * (ns - s)) / a).clamp(-1.0, 1.0);
        }
        let moved = (nr - r).abs().max((ns - s).abs());
        (r, s) = (nr, ns);
        if moved < 1e-14 {
            break;
        }
    }
    [r, s]
}

/// The rows of d = Σ N_i (u_i + θ_i × r) (`lever`: with the rotations).
fn nodal_rows(nodes: &[usize], n: &[f64], lever: Option<[f64; 3]>) -> [Vec<(usize, f64)>; 3] {
    let mut rows: [Vec<(usize, f64)>; 3] = Default::default();
    for (&nd, &w) in nodes.iter().zip(n) {
        for (c, row) in rows.iter_mut().enumerate() {
            row.push((DOFS * nd + c, w));
        }
        if let Some(r) = lever {
            // θ × r = (θy rz − θz ry, θz rx − θx rz, θx ry − θy rx)
            for (row, a, b) in [(0, 1, 2), (1, 2, 0), (2, 0, 1)] {
                rows[row].push((DOFS * nd + 3 + a, w * r[b]));
                rows[row].push((DOFS * nd + 3 + b, -w * r[a]));
            }
        }
    }
    rows
}

/// The outer faces of the solids: those that belong to one element.
fn outer_faces(model: &Model) -> Vec<Vec<usize>> {
    let mut seen: HashMap<Vec<usize>, (usize, Vec<usize>)> = HashMap::new();
    let mut order = 0;
    for el in &model.solids {
        let corners_of = |f: &[usize]| {
            let k = if f.len() == 8 { 4 } else { 3 };
            let mut c = f[..k].to_vec();
            c.sort_unstable();
            c
        };
        for f in el.kind.faces() {
            let nodes: Vec<usize> = f.iter().map(|&i| el.nodes[i]).collect();
            let key = corners_of(&nodes);
            if seen.remove(&key).is_none() {
                seen.insert(key, (order, nodes));
                order += 1;
            }
        }
    }
    let mut v: Vec<(usize, Vec<usize>)> = seen.into_values().collect();
    v.sort_unstable();
    v.into_iter().map(|(_, f)| f).collect()
}

/// A piece of the structure a point may lie on.
enum Piece {
    Beam(usize),
    Shell(usize),
    Face(Vec<usize>),
}

fn place(model: &Model, piece: &Piece, x: [f64; 3]) -> Place {
    match piece {
        Piece::Beam(e) => {
            let b = &model.beams[*e];
            let (xa, xb) = (model.nodes[b.nodes[0]], model.nodes[b.nodes[1]]);
            let xi = on_segment(xa, xb, x);
            let axis: [f64; 3] = std::array::from_fn(|k| xa[k] + xi * (xb[k] - xa[k]));
            let r = sub(x, axis);
            let n = beam::local_interpolation(&model.props[b.props], b.len, xi);
            let mut rows: [Vec<(usize, f64)>; 3] = Default::default();
            for blk in 0..4 {
                for j in 0..3 {
                    // the local displacement and rotation for a unit of the
                    // global unknown 3 blk + j, turned to global axes
                    let local = |row: usize| -> f64 {
                        (0..3).map(|i| n[row][3 * blk + i] * b.frame[i][j]).sum()
                    };
                    let turn = |v: [f64; 3]| -> [f64; 3] {
                        std::array::from_fn(|c| (0..3).map(|i| b.frame[i][c] * v[i]).sum())
                    };
                    let u = turn([local(0), local(1), local(2)]);
                    let t = turn([local(3), local(4), local(5)]);
                    let lever = cross(t, r);
                    let dof = DOFS * b.nodes[blk / 2] + 3 * (blk % 2) + j;
                    for c in 0..3 {
                        rows[c].push((dof, u[c] + lever[c]));
                    }
                }
            }
            Place {
                distance: norm(r),
                rows,
            }
        }
        Piece::Shell(e) => {
            let sh = &model.shells[*e];
            let used = sh.used();
            let p: Vec<[f64; 3]> = used.iter().map(|&n| model.nodes[n]).collect();
            let n: Vec<f64> = if sh.tri {
                let [r, s] = on_triangle([p[0], p[1], p[2]], x);
                vec![1.0 - r - s, r, s]
            } else {
                let shape = |r: f64, s: f64| {
                    [
                        0.25 * (1.0 - r) * (1.0 - s),
                        0.25 * (1.0 + r) * (1.0 - s),
                        0.25 * (1.0 + r) * (1.0 + s),
                        0.25 * (1.0 - r) * (1.0 + s),
                    ]
                };
                let at = |r: f64, s: f64| {
                    let n = shape(r, s);
                    let dr = [
                        -0.25 * (1.0 - s),
                        0.25 * (1.0 - s),
                        0.25 * (1.0 + s),
                        -0.25 * (1.0 + s),
                    ];
                    let ds = [
                        -0.25 * (1.0 - r),
                        -0.25 * (1.0 + r),
                        0.25 * (1.0 + r),
                        0.25 * (1.0 - r),
                    ];
                    [combine(&p, &n), combine(&p, &dr), combine(&p, &ds)]
                };
                let [r, s] = on_quad(at, x);
                shape(r, s).to_vec()
            };
            let r = sub(x, combine(&p, &n));
            Place {
                distance: norm(r),
                rows: nodal_rows(used, &n, Some(r)),
            }
        }
        Piece::Face(f) => {
            let p: Vec<[f64; 3]> = f.iter().map(|&n| model.nodes[n]).collect();
            let quad = f.len() == 8;
            let at = |r: f64, s: f64| {
                let (n, d) = solid::face_shape(quad, r, s);
                let col = |k: usize| -> Vec<f64> { d.iter().map(|x| x[k]).collect() };
                [combine(&p, &n), combine(&p, &col(0)), combine(&p, &col(1))]
            };
            let [r, s] = if quad {
                on_quad(at, x)
            } else {
                // the plane triangle of the corners (exact for a flat face)
                on_triangle([p[0], p[1], p[2]], x)
            };
            let (n, _) = solid::face_shape(quad, r, s);
            Place {
                distance: norm(sub(x, combine(&p, &n))),
                rows: nodal_rows(f, &n, None),
            }
        }
    }
}

fn combine(p: &[[f64; 3]], n: &[f64]) -> [f64; 3] {
    let mut x = [0.0; 3];
    for (q, w) in p.iter().zip(n) {
        for k in 0..3 {
            x[k] += w * q[k];
        }
    }
    x
}

impl Interface {
    /// Ties `points` to the structure `model` with the assembled `sys`. A
    /// point farther away than `reach` (m) is an error: the wall of the
    /// flow mesh and the structure do not lie on each other.
    pub fn new(
        model: &Model,
        sys: &System,
        points: &[[f64; 3]],
        reach: f64,
    ) -> Result<Self, Error> {
        let mut pieces: Vec<Piece> = (0..model.beams.len()).map(Piece::Beam).collect();
        pieces.extend((0..model.shells.len()).map(Piece::Shell));
        pieces.extend(outer_faces(model).into_iter().map(Piece::Face));
        // a sphere around each piece: only the ones that can be closest
        let balls: Vec<([f64; 3], f64)> = pieces
            .iter()
            .map(|p| {
                let nodes: Vec<usize> = match p {
                    Piece::Beam(e) => model.beams[*e].nodes.to_vec(),
                    Piece::Shell(e) => model.shells[*e].used().to_vec(),
                    Piece::Face(f) => f.clone(),
                };
                let mut c = [0.0; 3];
                for &n in &nodes {
                    for k in 0..3 {
                        c[k] += model.nodes[n][k] / nodes.len() as f64;
                    }
                }
                let r = nodes
                    .iter()
                    .map(|&n| norm(sub(model.nodes[n], c)))
                    .fold(0.0, f64::max);
                (c, r)
            })
            .collect();
        let mut out = Self {
            ptr: vec![0],
            entries: Vec::new(),
            distance: Vec::with_capacity(points.len()),
        };
        for &x in points {
            let mut near: Vec<(f64, usize)> = balls
                .iter()
                .enumerate()
                .map(|(i, (c, r))| (norm(sub(x, *c)) - r, i))
                .collect();
            near.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
            let mut best: Option<Place> = None;
            for (low, i) in near {
                if best.as_ref().is_some_and(|b| low > b.distance) {
                    break;
                }
                let p = place(model, &pieces[i], x);
                if best.as_ref().is_none_or(|b| p.distance < b.distance) {
                    best = Some(p);
                }
            }
            let Some(b) = best else {
                return Err(Error::new(
                    codes::CASE,
                    "the structure has no element for the flow to act on".into(),
                ));
            };
            if b.distance > reach {
                return Err(Error::new(
                    codes::CASE,
                    format!(
                        "the wall node at ({}, {}, {}) lies {:.3e} m from the structure (more \
                         than {reach:.3e} m): the wall of the flow mesh and the structure must \
                         lie on each other",
                        x[0], x[1], x[2], b.distance
                    ),
                ));
            }
            for row in &b.rows {
                let mut r: Vec<(usize, f64)> = row
                    .iter()
                    .filter_map(|&(d, w)| sys.map[d].map(|i| (i, w)))
                    .filter(|e| e.1 != 0.0)
                    .collect();
                r.sort_unstable_by_key(|e| e.0);
                for (i, w) in r {
                    let start = out.ptr[out.ptr.len() - 1];
                    let more = out.entries.len() > start;
                    match out.entries.last_mut() {
                        Some(e) if more && e.0 == i => e.1 += w,
                        _ => out.entries.push((i, w)),
                    }
                }
                out.ptr.push(out.entries.len());
            }
            out.distance.push(b.distance);
        }
        Ok(out)
    }

    /// Number of points.
    pub fn points(&self) -> usize {
        self.distance.len()
    }

    /// Holds component `axis` of point `p`: it neither moves nor passes a
    /// force on (a point on a symmetry plane or on a fixed wall).
    pub fn hold(&mut self, p: usize, axis: usize) {
        let row = 3 * p + axis;
        for e in &mut self.entries[self.ptr[row]..self.ptr[row + 1]] {
            e.1 = 0.0;
        }
    }

    /// d = H u: three components per point.
    pub fn displace(&self, u: &[f64]) -> Vec<f64> {
        self.ptr
            .windows(2)
            .map(|w| {
                self.entries[w[0]..w[1]]
                    .iter()
                    .map(|&(i, h)| h * u[i])
                    .sum()
            })
            .collect()
    }

    /// f = Hᵀ F on the `n` free unknowns.
    pub fn collect(&self, force: &[f64], n: usize) -> Vec<f64> {
        let mut f = vec![0.0; n];
        for (w, fr) in self.ptr.windows(2).zip(force) {
            for &(i, h) in &self.entries[w[0]..w[1]] {
                f[i] += h * fr;
            }
        }
        f
    }
}

/// A length for the reach of the points: the thickness of the beams and
/// shells, or a hundredth of the size of a solid.
pub fn natural_reach(model: &Model) -> f64 {
    let beams = model
        .props
        .iter()
        .map(|p| (p.area / p.iy.min(p.iz).max(f64::MIN_POSITIVE)).sqrt())
        .map(|inv| 12f64.sqrt() / inv)
        .fold(0.0, f64::max);
    let shells = model
        .shell_props
        .iter()
        .map(|p| p.thickness)
        .fold(0.0, f64::max);
    let solids = if model.solids.is_empty() {
        0.0
    } else {
        0.01 * model.size()
    };
    beams.max(shells).max(solids)
}

/// The diagonal of the bounding box of `points` (m).
pub fn extent(points: &[[f64; 3]]) -> f64 {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in points {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    if points.is_empty() {
        0.0
    } else {
        norm(sub(hi, lo))
    }
}
