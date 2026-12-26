//! The surface check (L13 stage 0, D225 item 1): what is wrong with a
//! triangle surface before it is used as an immersed body. A report, no
//! silent repair (owner decision Q2, 2026-11-22).
//!
//! Every decision is exact: corners are the same vertex only when their
//! coordinates are bitwise equal; a triangle is degenerate when its corners
//! are exactly collinear, and two triangles intersect when the exact
//! orientation predicates of D225 (Shewchuk 1997) say so
//! ([`mesh_query::meet`]). Self-intersection candidates come from the
//! surface hierarchy (box overlap), so the check costs O(n log n).
//!
//! Two triangles that share an edge intersect only when they fold onto
//! each other (coplanar, the third corners on the same side); two that
//! share a corner intersect when they meet anywhere else. Touching counts
//! as intersecting (a corner on another triangle is a defect of a solid).
//!
//! Whether a closed piece is wound the right way is decided as KoflCraft
//! and MurmelCraft do ([`mesh_features::check`]): outward where it lies in
//! no other piece or in two, inward where it is the cavity of one. The
//! total volume does not show it: a cavity wound like the outside only
//! makes the volume larger, and the winding number 2 there reads as solid.

use super::Surface;
use crate::geometry::{cross, dot, sub};
use mesh_query::meet::degenerate;
use schemars::JsonSchema;
use serde::Serialize;
use std::collections::HashMap;

/// Most items of a list kept in the report.
const LISTED: usize = 20;

/// One finding of the check.
#[derive(Debug, Clone, Serialize, PartialEq, JsonSchema)]
pub struct Finding {
    /// Diagnostic code (`IMM001` to `IMM009`).
    pub code: &'static str,
    /// What was found.
    pub message: String,
}

/// The report of [`check`].
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct SurfaceReport {
    /// Triangles.
    pub triangles: usize,
    /// Distinct corners.
    pub vertices: usize,
    /// Lower corner of the bounding box.
    pub lower: [f64; 3],
    /// Upper corner of the bounding box.
    pub upper: [f64; 3],
    /// Length of the box diagonal.
    pub diagonal: f64,
    /// Total area.
    pub area: f64,
    /// Enclosed volume, Σ a·(b×c)/6: positive for an outward closed
    /// surface (meaningful only when closed).
    pub volume: f64,
    /// Connected pieces (triangles joined by edges).
    pub components: usize,
    /// Closed pieces wound the wrong way: a body with inward normals, or a
    /// cavity wound like the outside (it counts as solid).
    pub inward_shells: usize,
    /// Every edge has exactly two triangles that run it in opposite
    /// directions: a closed, consistently oriented 2-manifold.
    pub closed: bool,
    /// Edges with only one triangle (holes, open borders).
    pub boundary_edges: usize,
    /// Edges with more than two triangles.
    pub non_manifold_edges: usize,
    /// Edges whose two triangles run them in the same direction.
    pub flipped_edges: usize,
    /// Triangles with collinear or repeated corners (first ones).
    pub degenerate: Vec<usize>,
    /// Number of degenerate triangles.
    pub n_degenerate: usize,
    /// Pairs of triangles with the same three corners (first ones).
    pub duplicates: Vec<[usize; 2]>,
    /// Number of duplicate pairs.
    pub n_duplicates: usize,
    /// Pairs of triangles that intersect (first ones).
    pub intersecting: Vec<[usize; 2]>,
    /// Number of intersecting pairs.
    pub n_intersecting: usize,
    /// Distinct corners closer than 1e-9 of the box diagonal (welding
    /// candidates; not welded).
    pub near_duplicate_vertices: usize,
    /// The findings, worst first.
    pub findings: Vec<Finding>,
}

impl SurfaceReport {
    /// The surface can be used as a solid body as it is: closed, oriented
    /// outward (its cavities inward), no self-intersections, no degenerate
    /// or duplicate triangles.
    pub fn clean(&self) -> bool {
        self.closed
            && self.volume > 0.0
            && self.inward_shells == 0
            && self.n_intersecting == 0
            && self.n_degenerate == 0
            && self.n_duplicates == 0
    }
}

/// Checks the surface.
pub fn check(s: &Surface) -> SurfaceReport {
    let n = s.len();
    let (lower, upper) = s.bounding_box();
    let diagonal = if n == 0 {
        0.0
    } else {
        let d = sub(upper, lower);
        dot(d, d).sqrt()
    };
    let mut area = 0.0;
    let mut volume = 0.0;
    for t in 0..n {
        let [a, b, c] = s.corners(t);
        area += 0.5 * dot(cross(sub(b, a), sub(c, a)), cross(sub(b, a), sub(c, a))).sqrt();
        volume += dot(a, cross(b, c)) / 6.0;
    }

    // degenerate triangles: repeated corner or exactly collinear corners
    let degenerate_all: Vec<usize> = (0..n).filter(|&t| degenerate(&s.corners(t))).collect();

    // duplicate triangles: the same set of corners
    let mut by_set: HashMap<[u32; 3], usize> = HashMap::new();
    let mut dup_all: Vec<[usize; 2]> = Vec::new();
    for (t, tri) in s.triangles.iter().enumerate() {
        let mut k = *tri;
        k.sort_unstable();
        if let Some(&first) = by_set.get(&k) {
            dup_all.push([first, t]);
        } else {
            by_set.insert(k, t);
        }
    }

    // edges: (low, high) -> (triangles, runs low -> high)
    let mut edges: HashMap<(u32, u32), (u32, u32)> = HashMap::new();
    let mut tri_edges: Vec<[(u32, u32); 3]> = Vec::with_capacity(n);
    for tri in &s.triangles {
        let mut te = [(0, 0); 3];
        for k in 0..3 {
            let (a, b) = (tri[k], tri[(k + 1) % 3]);
            let key = (a.min(b), a.max(b));
            let e = edges.entry(key).or_insert((0, 0));
            e.0 += 1;
            if a < b {
                e.1 += 1;
            }
            te[k] = key;
        }
        tri_edges.push(te);
    }
    let (mut boundary, mut non_manifold, mut flipped) = (0, 0, 0);
    for (&(a, b), &(count, fwd)) in &edges {
        if a == b {
            continue;
        }
        match count {
            1 => boundary += 1,
            2 => {
                if fwd != 1 {
                    flipped += 1;
                }
            }
            _ => non_manifold += 1,
        }
    }

    // components by union–find over shared edges
    let mut parent: Vec<usize> = (0..n).collect();
    fn find(p: &mut [usize], mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }
    let mut owner: HashMap<(u32, u32), usize> = HashMap::new();
    for (t, te) in tri_edges.iter().enumerate() {
        for e in te {
            if let Some(&o) = owner.get(e) {
                let (ra, rb) = (find(&mut parent, o), find(&mut parent, t));
                if ra != rb {
                    parent[ra.max(rb)] = ra.min(rb);
                }
            } else {
                owner.insert(*e, t);
            }
        }
    }
    let components = (0..n).filter(|&t| find(&mut parent, t) == t).count();

    let closed = n > 0 && boundary == 0 && non_manifold == 0 && flipped == 0;
    let mut skip = vec![false; n];
    for &t in degenerate_all.iter().chain(dup_all.iter().map(|d| &d[1])) {
        skip[t] = true;
    }
    let intersecting_all = s.meeting_pairs(|t| skip[t], rayon::current_num_threads());
    let inward = if components > 1 {
        inward_shells(s)
    } else {
        usize::from(closed && volume < 0.0)
    };
    let near = near_duplicates(s, 1e-9 * diagonal);

    let mut findings = Vec::new();
    if n == 0 {
        findings.push(Finding {
            code: "IMM001",
            message: "the surface has no triangles".into(),
        });
    }
    if s.vertices.iter().any(|v| v.iter().any(|x| !x.is_finite())) {
        findings.push(Finding {
            code: "IMM001",
            message: "corners with non-finite coordinates".into(),
        });
    }
    if !intersecting_all.is_empty() {
        findings.push(Finding {
            code: "IMM005",
            message: format!(
                "{} pairs of triangles intersect (first: {:?}); inside/outside comes from the winding number",
                intersecting_all.len(),
                &intersecting_all[..intersecting_all.len().min(3)]
            ),
        });
    }
    if boundary > 0 {
        findings.push(Finding {
            code: "IMM002",
            message: format!(
                "open surface: {boundary} edges with one triangle (holes); the winding number closes them smoothly"
            ),
        });
    }
    if non_manifold > 0 {
        findings.push(Finding {
            code: "IMM003",
            message: format!("{non_manifold} edges shared by more than two triangles"),
        });
    }
    if flipped > 0 {
        findings.push(Finding {
            code: "IMM004",
            message: format!(
                "{flipped} edges whose two triangles run them in the same direction (inconsistent orientation)"
            ),
        });
    }
    if !degenerate_all.is_empty() {
        findings.push(Finding {
            code: "IMM006",
            message: format!(
                "{} degenerate triangles (collinear or repeated corners)",
                degenerate_all.len()
            ),
        });
    }
    if !dup_all.is_empty() {
        findings.push(Finding {
            code: "IMM007",
            message: format!("{} duplicate triangles", dup_all.len()),
        });
    }
    if closed && volume < 0.0 {
        findings.push(Finding {
            code: "IMM008",
            message: format!(
                "the normals point inward (enclosed volume {volume:.6e} < 0): the body would be its complement"
            ),
        });
    }
    if inward > 0 && !(closed && volume < 0.0) {
        findings.push(Finding {
            code: "IMM008",
            message: format!(
                "{inward} closed pieces of {components} are wound the wrong way (inward normals, or a cavity wound like the outside, which counts as solid)"
            ),
        });
    }
    if diagonal > 20.0 {
        findings.push(Finding {
            code: "IMM009",
            message: format!(
                "the bounding box diagonal is {diagonal:.4} m: a file in millimetres needs scale = 1e-3"
            ),
        });
    }
    if diagonal > 0.0 && diagonal < 2e-3 {
        findings.push(Finding {
            code: "IMM009",
            message: format!(
                "the bounding box diagonal is {diagonal:.4e} m: a file in metres needs scale = 1"
            ),
        });
    }
    if near > 0 {
        findings.push(Finding {
            code: "IMM009",
            message: format!(
                "{near} pairs of distinct corners closer than 1e-9 of the box diagonal (not welded)"
            ),
        });
    }

    SurfaceReport {
        triangles: n,
        vertices: s.vertices.len(),
        lower,
        upper,
        diagonal,
        area,
        volume,
        components,
        inward_shells: inward,
        closed,
        boundary_edges: boundary,
        non_manifold_edges: non_manifold,
        flipped_edges: flipped,
        n_degenerate: degenerate_all.len(),
        degenerate: degenerate_all.into_iter().take(LISTED).collect(),
        n_duplicates: dup_all.len(),
        duplicates: dup_all.into_iter().take(LISTED).collect(),
        n_intersecting: intersecting_all.len(),
        intersecting: intersecting_all.into_iter().take(LISTED).collect(),
        near_duplicate_vertices: near,
        findings,
    }
}

/// The closed pieces wound the wrong way for where they lie, of a surface
/// in several pieces.
fn inward_shells(s: &Surface) -> usize {
    let options = mesh_features::HealOptions {
        // the corners as they are welded here, and only the topology
        weld: false,
        self_intersections: false,
        ..Default::default()
    };
    // it refuses corners that are not finite, which are IMM001
    mesh_features::check(&s.vertices, &s.triangles, &options).map_or(0, |r| r.inward_shells.len())
}

/// Pairs of distinct corners closer than `tol` (grid hashing).
fn near_duplicates(s: &Surface, tol: f64) -> usize {
    if tol <= 0.0 || s.vertices.len() < 2 {
        return 0;
    }
    let key = |p: [f64; 3]| p.map(|x| (x / tol).floor() as i64);
    let mut grid: HashMap<[i64; 3], Vec<u32>> = HashMap::new();
    for (i, &v) in s.vertices.iter().enumerate() {
        grid.entry(key(v)).or_default().push(i as u32);
    }
    let mut count = 0;
    for (i, &v) in s.vertices.iter().enumerate() {
        let k = key(v);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    if let Some(list) = grid.get(&[k[0] + dx, k[1] + dy, k[2] + dz]) {
                        for &j in list {
                            let j = j as usize;
                            if j > i {
                                let d = sub(s.vertices[j], v);
                                if dot(d, d) <= tol * tol {
                                    count += 1;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    count
}
