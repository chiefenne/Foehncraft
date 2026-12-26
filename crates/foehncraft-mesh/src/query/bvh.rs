//! The surface hierarchy of mesh boundaries and the exact wall distance
//! (D108 part 1, D48).
//!
//! The hierarchy itself (binned surface-area heuristic, closest point, rays)
//! is that of the crate `mesh-query`, which FoehnCraft, KoflCraft and
//! MurmelCraft share; it is the same tree on every machine and for any
//! number of threads, and among faces at the same distance the smallest
//! global face id wins (D93). Here are the faces of a mesh for it.
//!
//! Each face is split into the triangles of the face geometry
//! ([`crate::geometry::polygon_area_centroid`]: one triangle for a
//! triangle, otherwise the fan around the node average), so the surface
//! the query sees is the surface whose areas and centroids the solver uses.

use crate::geometry::{node_average, norm, scale};
use crate::{Geometry, Mesh};
use rayon::prelude::*;

pub(crate) use mesh_query::bvh::{Aabb, Node, build_nodes};
pub use mesh_query::bvh::{Bvh, Closest, LEAF, SurfaceFaces, closest_on_triangle};

/// The faces of a mesh as the faces of a surface.
pub trait MeshFaces {
    /// The boundary faces of `mesh` on the boundaries `boundaries`
    /// (indices into `mesh.boundaries`), in mesh face order.
    fn of_boundaries(mesh: &Mesh, geo: &Geometry, boundaries: &[usize]) -> Self;

    /// Appends the mesh face `f` (its triangles, global id and normal).
    fn push_face(&mut self, mesh: &Mesh, geo: &Geometry, f: usize);
}

impl MeshFaces for SurfaceFaces {
    fn of_boundaries(mesh: &Mesh, geo: &Geometry, boundaries: &[usize]) -> Self {
        let mut s = SurfaceFaces::default();
        let mut list: Vec<usize> = boundaries.to_vec();
        list.sort_unstable();
        list.dedup();
        for b in list {
            for f in mesh.boundaries[b].range() {
                s.push_face(mesh, geo, f);
            }
        }
        s
    }

    fn push_face(&mut self, mesh: &Mesh, geo: &Geometry, f: usize) {
        let id = self.global_id.len() as u32;
        let nodes = mesh.face(f);
        let p = |i: usize| mesh.points[nodes[i] as usize];
        if nodes.len() == 3 {
            self.tris.push([p(0), p(1), p(2)]);
            self.tri_face.push(id);
        } else {
            let m = node_average(&mesh.points, nodes);
            for i in 0..nodes.len() {
                self.tris.push([p(i), p((i + 1) % nodes.len()), m]);
                self.tri_face.push(id);
            }
        }
        let s = geo.face_area[f];
        let a = norm(s);
        let n = if a > 0.0 {
            scale(s, -1.0 / a)
        } else {
            [0.0; 3]
        };
        self.global_id
            .push(mesh.face_id.get(f).copied().unwrap_or(f as u64));
        self.mesh_face.push(f);
        self.normal.push(n);
    }
}

/// The hierarchy over `faces`, built on the threads of the current pool.
pub fn build(faces: SurfaceFaces) -> Bvh {
    Bvh::build_on(faces, rayon::current_num_threads())
}

/// The exact wall distance of D48 at the cell centroids of `mesh`: the
/// closest point on the faces of the boundaries `walls` (indices into
/// `mesh.boundaries`) per local cell, or `None` without wall faces. The
/// cells are independent queries (any number of threads gives the same
/// result).
pub fn wall_distance(mesh: &Mesh, geo: &Geometry, walls: &[usize]) -> Option<Vec<Closest>> {
    let faces = SurfaceFaces::of_boundaries(mesh, geo, walls);
    if faces.is_empty() {
        return None;
    }
    let bvh = build(faces);
    let nc = mesh.n_cells;
    Some(
        (0..nc)
            .into_par_iter()
            .map(|c| {
                bvh.closest(geo.cell_centroid[c])
                    .expect("a non-empty surface")
            })
            .collect(),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::sub;

    fn lcg(s: &mut u64) -> f64 {
        *s = s
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((*s >> 11) as f64) / ((1u64 << 53) as f64)
    }

    #[test]
    fn closest_point_on_a_triangle_by_regions() {
        let t = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        assert_eq!(closest_on_triangle([0.2, 0.2, 3.0], &t), [0.2, 0.2, 0.0]);
        assert_eq!(closest_on_triangle([-1.0, -1.0, 0.0], &t), [0.0, 0.0, 0.0]);
        assert_eq!(closest_on_triangle([2.0, -0.5, 1.0], &t), [1.0, 0.0, 0.0]);
        assert_eq!(closest_on_triangle([0.5, -1.0, 0.0], &t), [0.5, 0.0, 0.0]);
        assert_eq!(closest_on_triangle([-1.0, 0.5, 0.0], &t), [0.0, 0.5, 0.0]);
        let p = closest_on_triangle([1.0, 1.0, 0.0], &t);
        assert!((p[0] - 0.5).abs() < 1e-15 && (p[1] - 0.5).abs() < 1e-15);
        // degenerate (collinear) triangle
        let d = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
        assert_eq!(closest_on_triangle([1.5, 1.0, 0.0], &d), [1.5, 0.0, 0.0]);
    }

    /// A random soup of triangles: the hierarchy gives the brute-force
    /// answer bitwise, ties included.
    #[test]
    fn hierarchy_agrees_with_brute_force() {
        let mut s = 7u64;
        let mut f = SurfaceFaces::default();
        for i in 0..500 {
            let c = [lcg(&mut s), lcg(&mut s), lcg(&mut s)];
            let mut t = [[0.0; 3]; 3];
            for p in &mut t {
                for k in 0..3 {
                    p[k] = c[k] + 0.05 * (lcg(&mut s) - 0.5);
                }
            }
            f.tris.push(t);
            f.tri_face.push(i);
            f.global_id.push(1000 - i as u64);
            f.mesh_face.push(i as usize);
            f.normal.push([0.0, 0.0, 1.0]);
        }
        // a duplicate triangle with a smaller global id: ties go to it
        let t0 = f.tris[17];
        f.tris.push(t0);
        f.tri_face.push(500);
        f.global_id.push(1);
        f.mesh_face.push(500);
        f.normal.push([0.0, 0.0, 1.0]);
        let bvh = Bvh::build(f);
        assert!(bvh.n_nodes() > 1);
        for _ in 0..2000 {
            let x = [
                2.0 * lcg(&mut s) - 0.5,
                2.0 * lcg(&mut s) - 0.5,
                2.0 * lcg(&mut s) - 0.5,
            ];
            assert_eq!(bvh.closest(x), bvh.brute_force(x));
        }
        let c = bvh.closest(f_centroid(&t0)).unwrap();
        assert!(c.distance < 1e-15 && c.global_id == 1, "{c:?}");
    }

    fn f_centroid(t: &[[f64; 3]; 3]) -> [f64; 3] {
        [
            (t[0][0] + t[1][0] + t[2][0]) / 3.0,
            (t[0][1] + t[1][1] + t[2][1]) / 3.0,
            (t[0][2] + t[1][2] + t[2][2]) / 3.0,
        ]
    }
    /// Plane walls of a channel (D48 acceptance, stage 6 spec 9.2): the
    /// distance is min(y, H − y) to round-off on hexahedra, polyhedra and
    /// perturbed tetrahedra (the walls stay planes).
    #[test]
    fn channel_walls_give_the_exact_distance() {
        use crate::generate::{BoxSpec, Kind};
        for (kind, perturb) in [(Kind::Hex, 0.0), (Kind::Poly, 0.0), (Kind::Tet, 0.2)] {
            let mut spec = BoxSpec::new(kind, 3, [6, 8, 4]);
            spec.upper = [2.0, 0.5, 1.0];
            spec.perturb = perturb;
            let mesh = spec.generate().unwrap();
            let geo = Geometry::compute(&mesh);
            let walls: Vec<usize> = ["ymin", "ymax"]
                .iter()
                .map(|n| mesh.boundaries.iter().position(|b| b.name == *n).unwrap())
                .collect();
            let d = wall_distance(&mesh, &geo, &walls).unwrap();
            for (c, w) in d.iter().enumerate() {
                let y = geo.cell_centroid[c][1];
                let exact = y.min(0.5 - y);
                assert!(
                    (w.distance - exact).abs() <= 1e-14,
                    "{kind:?} cell {c}: {} vs {exact}",
                    w.distance
                );
                // the normal points into the domain
                let n = w.normal[1];
                assert!(if y < 0.25 {
                    n > 0.99
                } else if y > 0.25 {
                    n < -0.99
                } else {
                    n.abs() > 0.99
                });
            }
        }
    }

    /// The cylinder of the O-grid: the BVH gives the brute-force answer for
    /// every cell, and the distance to the faceted wall is within the
    /// faceting error of the distance to the circle.
    #[test]
    fn cylinder_wall_distance() {
        let spec = crate::cylinder::CylinderSpec {
            n: 8,
            radial: 8,
            wake: 8,
            ..Default::default()
        };
        let mesh = spec.generate().unwrap();
        let geo = Geometry::compute(&mesh);
        let b = mesh
            .boundaries
            .iter()
            .position(|b| b.name == "cylinder")
            .unwrap();
        let faces = SurfaceFaces::of_boundaries(&mesh, &geo, &[b]);
        let bvh = Bvh::build(faces);
        let r = 0.5 * spec.diameter;
        let facet = r * (1.0 - (std::f64::consts::PI / (4 * spec.n) as f64).cos());
        for &x in &geo.cell_centroid[..mesh.n_cells] {
            let q = bvh.closest(x).unwrap();
            assert_eq!(Some(q), bvh.brute_force(x));
            let rc = ((x[0] - spec.center[0]).powi(2) + (x[1] - spec.center[1]).powi(2)).sqrt();
            assert!(q.distance >= rc - r - 1e-14 && q.distance <= rc - r + facet + 1e-14);
        }
    }

    /// A faceted sphere (octahedron refined four times, nodes on the
    /// sphere): the hierarchy agrees with brute force, and the distance lies
    /// between that to the sphere and that plus the faceting error.
    #[test]
    fn sphere_wall_distance() {
        let mut tris: Vec<[[f64; 3]; 3]> = Vec::new();
        let o = [
            [1.0, 0.0, 0.0],
            [-1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, -1.0, 0.0],
            [0.0, 0.0, 1.0],
            [0.0, 0.0, -1.0],
        ];
        for &(a, b) in &[(0, 2), (2, 1), (1, 3), (3, 0)] {
            tris.push([o[a], o[b], o[4]]);
            tris.push([o[b], o[a], o[5]]);
        }
        let unit = |p: [f64; 3]| scale(p, 1.0 / norm(p));
        for _ in 0..4 {
            let mut next = Vec::new();
            for t in &tris {
                let m = |i: usize, j: usize| {
                    unit(scale(
                        [t[i][0] + t[j][0], t[i][1] + t[j][1], t[i][2] + t[j][2]],
                        0.5,
                    ))
                };
                let (ab, bc, ca) = (m(0, 1), m(1, 2), m(2, 0));
                next.push([t[0], ab, ca]);
                next.push([ab, t[1], bc]);
                next.push([ca, bc, t[2]]);
                next.push([ab, bc, ca]);
            }
            tris = next;
        }
        let mut f = SurfaceFaces::default();
        let mut max_edge: f64 = 0.0;
        for (i, t) in tris.iter().enumerate() {
            for k in 0..3 {
                max_edge = max_edge.max(norm(sub(t[k], t[(k + 1) % 3])));
            }
            f.tris.push(*t);
            f.tri_face.push(i as u32);
            f.global_id.push(i as u64);
            f.mesh_face.push(i);
            f.normal.push([0.0; 3]);
        }
        // the circumradius of the facets bounds the gap to the sphere
        let facet = 1.0 - (1.0 - max_edge * max_edge / 3.0).sqrt();
        let bvh = Bvh::build(f);
        let mut s = 11u64;
        for _ in 0..500 {
            let x = [
                4.0 * lcg(&mut s) - 2.0,
                4.0 * lcg(&mut s) - 2.0,
                4.0 * lcg(&mut s) - 2.0,
            ];
            let q = bvh.closest(x).unwrap();
            assert_eq!(Some(q), bvh.brute_force(x));
            let exact = (norm(x) - 1.0).abs();
            assert!(
                (q.distance - exact).abs() <= facet + 1e-14,
                "{} vs {exact}",
                q.distance
            );
        }
    }
}
