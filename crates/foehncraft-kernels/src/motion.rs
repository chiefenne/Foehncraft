//! The geometry of a moving mesh (engine stage EN0, L55): node positions
//! from the weights of a motion bundle, face area vectors and centroids,
//! the volumes the faces sweep in a step, cell volumes and centroids.
//!
//! One body per output index, as everywhere in this crate: a node, a face
//! or a cell reads its inputs and writes its own outputs, with a fixed
//! order of operations and no fused multiply-adds, so the CPU threads and
//! the GPU entries `motion_nodes`, `motion_faces` and `motion_cells`
//! (`gpu/ptx-kernels/src/motion.rs`) give the same bits (D31).
//!
//! The formulas are those of the host geometry
//! (`foehncraft_mesh::geometry`), operation for operation: a face is the
//! fan of triangles about the average of its nodes, a cell the tetrahedra
//! between an interior point (the average of its face centroids), the fan
//! point of a face and one edge of the face, and the swept volume of a
//! face is the exact integral of that fan over a straight move of the
//! nodes (Simpson's rule, Demirdžić & Perić 1988). The host functions stay
//! the reference; `foehncraft-flow` checks that these bodies give their
//! bits on hexahedra, tetrahedra, prisms and polyhedra.
//!
//! # The motion rule
//!
//! A node with the rest position x₀ and the weights w_b of the bodies b
//! stands at
//!
//! ```text
//! x = x₀ + Σ_b w_b · d_b
//! ```
//!
//! with d_b the displacement vector of body b (its scalar displacement
//! times its axis, computed once per step on the host). The sum runs over
//! the bodies in their order in the bundle, one multiplication and one
//! addition per body and coordinate.

use crate::entry::{Raw, Raw3};
use crate::unpack_face;
use foehncraft_core::math::sqrt;

/// Node coordinates (or any vector per item) as three arrays.
#[derive(Clone, Copy, Debug)]
pub struct Points<'a> {
    /// x.
    pub x: &'a [f64],
    /// y.
    pub y: &'a [f64],
    /// z.
    pub z: &'a [f64],
}

impl Points<'_> {
    /// Item `i`.
    #[inline(always)]
    pub fn at(&self, i: usize) -> [f64; 3] {
        [self.x[i], self.y[i], self.z[i]]
    }
}

/// The faces and cells of a mesh, as the geometry bodies read them.
#[derive(Clone, Copy, Debug)]
pub struct Topology<'a> {
    /// Start of the node list of each face (faces + 1 entries).
    pub face_ptr: &'a [u32],
    /// Nodes of the faces **in the node order of the global mesh** (a face
    /// that a rank's part stores the other way round is listed as the
    /// global mesh has it).
    pub face_nodes: &'a [u32],
    /// 1 for a face stored the other way round than in the global mesh, 0
    /// otherwise; empty when no face is.
    pub face_flip: &'a [u32],
    /// Start of the face list of each cell (cells + 1 entries).
    pub cell_ptr: &'a [u32],
    /// Faces of the cells, packed with their orientation
    /// ([`crate::pack_face`]).
    pub cell_faces: &'a [u32],
}

impl Topology<'_> {
    /// The nodes of face `f` in global order.
    #[inline(always)]
    fn nodes(&self, f: usize) -> &[u32] {
        &self.face_nodes[self.face_ptr[f] as usize..self.face_ptr[f + 1] as usize]
    }

    /// Whether face `f` is stored the other way round.
    #[inline(always)]
    fn flipped(&self, f: usize) -> bool {
        !self.face_flip.is_empty() && self.face_flip[f] != 0
    }
}

#[inline(always)]
fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

#[inline(always)]
fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline(always)]
fn scale(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

#[inline(always)]
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline(always)]
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline(always)]
fn norm(a: [f64; 3]) -> f64 {
    sqrt(dot(a, a))
}

/// The node after `i` on a loop of `k` nodes.
#[inline(always)]
fn next(i: usize, k: usize) -> usize {
    if i + 1 == k { 0 } else { i + 1 }
}

/// Average of the nodes of a polygon.
#[inline(always)]
fn node_average(p: Points, nodes: &[u32]) -> [f64; 3] {
    let mut c = [0.0; 3];
    for &n in nodes {
        c = add(c, p.at(n as usize));
    }
    scale(c, 1.0 / nodes.len() as f64)
}

/// Half the cross product of the edge (i, i + 1) of a polygon about `m`.
#[inline(always)]
fn fan(p: Points, nodes: &[u32], i: usize, m: [f64; 3]) -> ([f64; 3], [f64; 3], [f64; 3]) {
    let a = p.at(nodes[i] as usize);
    let b = p.at(nodes[next(i, nodes.len())] as usize);
    (a, b, scale(cross(sub(a, m), sub(b, m)), 0.5))
}

/// Relative margin of the node box (of its largest side), as on the host.
const BOX_MARGIN: f64 = 1e-9;

/// `true` if `x` lies in the bounding box of the polygon's nodes, widened
/// by [`BOX_MARGIN`].
#[inline(always)]
fn in_node_box(p: Points, nodes: &[u32], x: [f64; 3]) -> bool {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for &v in nodes {
        let q = p.at(v as usize);
        for d in 0..3 {
            if q[d] < lo[d] {
                lo[d] = q[d];
            }
            if q[d] > hi[d] {
                hi[d] = q[d];
            }
        }
    }
    let mut side = 0.0;
    for d in 0..3 {
        let s = hi[d] - lo[d];
        if s > side {
            side = s;
        }
    }
    let pad = BOX_MARGIN * side;
    let mut inside = true;
    for d in 0..3 {
        inside &= x[d] >= lo[d] - pad && x[d] <= hi[d] + pad;
    }
    inside
}

/// Area vector and centroid of a (possibly non-planar) polygon with the
/// nodes `nodes`: the bits of `foehncraft_mesh::geometry::
/// polygon_area_centroid`.
#[inline(always)]
pub fn polygon_area_centroid(p: Points, nodes: &[u32]) -> ([f64; 3], [f64; 3]) {
    let k = nodes.len();
    if k == 3 {
        let (a, b, c) = (
            p.at(nodes[0] as usize),
            p.at(nodes[1] as usize),
            p.at(nodes[2] as usize),
        );
        let s = scale(cross(sub(b, a), sub(c, a)), 0.5);
        return (s, scale(add(add(a, b), c), 1.0 / 3.0));
    }
    let m = node_average(p, nodes);
    let mut s = [0.0; 3];
    for i in 0..k {
        let (_, _, t) = fan(p, nodes, i, m);
        s = add(s, t);
    }
    let ns = norm(s);
    if ns == 0.0 {
        return (s, m);
    }
    let n = scale(s, 1.0 / ns);
    let mut c = [0.0; 3];
    let mut w = 0.0;
    let mut turned = false;
    for i in 0..k {
        let (a, b, t) = fan(p, nodes, i, m);
        let area = dot(t, n);
        turned |= area <= 0.0;
        c = add(c, scale(add(add(a, b), m), area / 3.0));
        w += area;
    }
    let centroid = scale(c, 1.0 / w);
    if turned && !in_node_box(p, nodes, centroid) {
        // a ribbon-thin face twisted along its length: weigh by the
        // triangle areas, as the host does
        let mut c = [0.0; 3];
        let mut w = 0.0;
        for i in 0..k {
            let (a, b, t) = fan(p, nodes, i, m);
            let area = norm(t);
            c = add(c, scale(add(add(a, b), m), area / 3.0));
            w += area;
        }
        if w > 0.0 {
            return (s, scale(c, 1.0 / w));
        }
        return (s, m);
    }
    (s, centroid)
}

/// The position of node `i`: its rest position plus Σ_b w_b d_b over the
/// `disp.len() / 3` bodies. `weights` holds the weights body by body
/// (`weights[b · n + i]` with `n` the number of nodes), `disp` the
/// displacement vectors (x, y, z of body 0 first).
#[inline(always)]
pub fn move_node(rest: Points, weights: &[f64], disp: &[f64], i: usize) -> [f64; 3] {
    let n = rest.x.len();
    let mut x = rest.at(i);
    for b in 0..disp.len() / 3 {
        let w = weights[b * n + i];
        x[0] += w * disp[3 * b];
        x[1] += w * disp[3 * b + 1];
        x[2] += w * disp[3 * b + 2];
    }
    x
}

/// Area vector (out of the local owner) and centroid of face `f` with the
/// node coordinates `p`: the bits of `foehncraft_mesh::geometry::
/// face_area_centroid`.
#[inline(always)]
pub fn face_area_centroid(t: &Topology, p: Points, f: usize) -> ([f64; 3], [f64; 3]) {
    let (s, c) = polygon_area_centroid(p, t.nodes(f));
    if t.flipped(f) {
        ([-s[0], -s[1], -s[2]], c)
    } else {
        (s, c)
    }
}

/// The volume face `f` sweeps when its nodes move on straight lines from
/// `old` to `new` (positive when the face moves out of its local owner):
/// the bits of `foehncraft_mesh::geometry::swept_volume`.
#[inline(always)]
pub fn face_swept(t: &Topology, old: Points, new: Points, f: usize) -> f64 {
    let nodes = t.nodes(f);
    let k = nodes.len();
    let half = |n: u32| scale(add(old.at(n as usize), new.at(n as usize)), 0.5);
    let (m0, m1) = (node_average(old, nodes), node_average(new, nodes));
    let mh = scale(add(m0, m1), 0.5);
    let dm = sub(m1, m0);
    let mut v = 0.0;
    for i in 0..k {
        let (a, b) = (nodes[i], nodes[next(i, k)]);
        let (oa, ob) = (old.at(a as usize), old.at(b as usize));
        let (na, nb) = (new.at(a as usize), new.at(b as usize));
        let s0 = cross(sub(oa, m0), sub(ob, m0));
        let s1 = cross(sub(na, m1), sub(nb, m1));
        let sh = cross(sub(half(a), mh), sub(half(b), mh));
        // ∫ S dτ = ½ (S₀ + 4 S½ + S₁)/6 with S = ½ (p − m) × (q − m)
        let s = scale(add(add(s0, scale(sh, 4.0)), s1), 1.0 / 12.0);
        let d = scale(add(add(dm, sub(na, oa)), sub(nb, ob)), 1.0 / 3.0);
        v += dot(d, s);
    }
    if t.flipped(f) { -v } else { v }
}

/// Volume and centroid of cell `c` with the node coordinates `p` and the
/// face centroids `face_centroid` of the same nodes: the bits of
/// `foehncraft_mesh::geometry::cell_volume_centroid`.
#[inline(always)]
pub fn cell_volume_centroid(
    t: &Topology,
    p: Points,
    face_centroid: Points,
    c: usize,
) -> (f64, [f64; 3]) {
    let faces = &t.cell_faces[t.cell_ptr[c] as usize..t.cell_ptr[c + 1] as usize];
    // the interior point: the average of the face centroids
    let mut apex = [0.0; 3];
    let mut count = 0.0;
    for &e in faces {
        let (f, _) = unpack_face(e);
        apex = add(apex, face_centroid.at(f));
        count += 1.0;
    }
    let apex = scale(apex, 1.0 / count);
    let mut vol = 0.0;
    let mut cen = [0.0; 3];
    for &e in faces {
        let (f, is_nb) = unpack_face(e);
        let is_nb = is_nb != t.flipped(f);
        let nodes = t.nodes(f);
        let k = nodes.len();
        // fan about the node average, the same surface as the area vector
        let fc = if k == 3 {
            face_centroid.at(f)
        } else {
            node_average(p, nodes)
        };
        for i in 0..k {
            let a = p.at(nodes[i] as usize);
            let b = p.at(nodes[next(i, k)] as usize);
            // tetrahedron (apex, fc, a, b), outward orientation of (fc, a, b)
            let mut v = dot(sub(fc, apex), cross(sub(a, apex), sub(b, apex))) / 6.0;
            if is_nb {
                v = -v;
            }
            vol += v;
            let tc = scale(add(add(apex, fc), add(a, b)), 0.25);
            cen = add(cen, scale(tc, v));
        }
    }
    (vol, scale(cen, 1.0 / vol))
}

/// The topology arrays of a mesh on a device.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default)]
pub struct RawTopology {
    /// See [`Topology::face_ptr`].
    pub face_ptr: Raw<u32>,
    /// See [`Topology::face_nodes`].
    pub face_nodes: Raw<u32>,
    /// See [`Topology::face_flip`] (empty: none).
    pub face_flip: Raw<u32>,
    /// See [`Topology::cell_ptr`].
    pub cell_ptr: Raw<u32>,
    /// See [`Topology::cell_faces`].
    pub cell_faces: Raw<u32>,
}

impl RawTopology {
    /// As a [`Topology`].
    ///
    /// # Safety
    /// As [`Raw::get`] for every array.
    #[inline(always)]
    unsafe fn get<'a>(self) -> Topology<'a> {
        // SAFETY: guaranteed by the caller.
        unsafe {
            Topology {
                face_ptr: self.face_ptr.get(),
                face_nodes: self.face_nodes.get(),
                face_flip: self.face_flip.get(),
                cell_ptr: self.cell_ptr.get(),
                cell_faces: self.cell_faces.get(),
            }
        }
    }
}

/// Three device arrays as [`Points`].
///
/// # Safety
/// As [`Raw::get`] for all three.
#[inline(always)]
unsafe fn points<'a>(r: Raw3) -> Points<'a> {
    // SAFETY: guaranteed by the caller.
    unsafe {
        Points {
            x: r.x.get(),
            y: r.y.get(),
            z: r.z.get(),
        }
    }
}

/// Writes `v` to entry `i` of the three arrays of `r`.
///
/// # Safety
/// `i` is inside all three arrays and no other thread writes entry `i`.
#[inline(always)]
unsafe fn put3(r: Raw3, i: usize, v: [f64; 3]) {
    // SAFETY: guaranteed by the caller.
    unsafe {
        *r.x.out().add(i) = v[0];
        *r.y.out().add(i) = v[1];
        *r.z.out().add(i) = v[2];
    }
}

/// The argument block of the GPU entry `motion_nodes` (one thread per
/// node).
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct NodeArgs {
    /// Nodes of this launch.
    pub n: u64,
    /// Rest positions.
    pub rest: Raw3,
    /// Weights, body by body (`bodies · n` entries).
    pub weights: Raw<f64>,
    /// Displacement vectors of the bodies (3 per body).
    pub disp: Raw<f64>,
    /// The moved positions (written).
    pub out: Raw3,
}

/// The body of `motion_nodes` for node `i`.
///
/// # Safety
/// The arrays of `a` hold their stated sizes, `i < n`, `out` is none of
/// the inputs and no other thread writes entry `i` of it.
#[inline(always)]
pub unsafe fn node_entry(i: usize, a: &NodeArgs) {
    // SAFETY: guaranteed by the caller; each index writes its own entries.
    unsafe {
        let x = move_node(points(a.rest), a.weights.get(), a.disp.get(), i);
        put3(a.out, i, x);
    }
}

/// The argument block of the GPU entry `motion_faces` (one thread per
/// face).
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct FaceArgs {
    /// Faces of this launch.
    pub n: u64,
    /// The mesh.
    pub topology: RawTopology,
    /// The node positions.
    pub points: Raw3,
    /// The node positions before the step; empty arrays: no swept volumes.
    pub old: Raw3,
    /// Area vectors (written).
    pub area: Raw3,
    /// Centroids (written).
    pub centroid: Raw3,
    /// Swept volumes (written when `old` is given).
    pub swept: Raw<f64>,
}

/// The body of `motion_faces` for face `f`.
///
/// # Safety
/// The arrays of `a` hold their stated sizes and fit the topology,
/// `f < n`, the outputs are none of the inputs and no other thread writes
/// entry `f` of them.
#[inline(always)]
pub unsafe fn face_entry(f: usize, a: &FaceArgs) {
    // SAFETY: guaranteed by the caller; each index writes its own entries.
    unsafe {
        let t = a.topology.get();
        let p = points(a.points);
        let (s, c) = face_area_centroid(&t, p, f);
        put3(a.area, f, s);
        put3(a.centroid, f, c);
        if a.old.x.len != 0 {
            *a.swept.out().add(f) = face_swept(&t, points(a.old), p, f);
        }
    }
}

/// The argument block of the GPU entry `motion_cells` (one thread per
/// cell).
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct CellArgs {
    /// Cells of this launch.
    pub n: u64,
    /// The mesh.
    pub topology: RawTopology,
    /// The node positions.
    pub points: Raw3,
    /// The face centroids of these positions.
    pub face_centroid: Raw3,
    /// Volumes (written).
    pub volume: Raw<f64>,
    /// Centroids (written).
    pub centroid: Raw3,
}

/// The body of `motion_cells` for cell `c`.
///
/// # Safety
/// The arrays of `a` hold their stated sizes and fit the topology,
/// `c < n`, the outputs are none of the inputs and no other thread writes
/// entry `c` of them.
#[inline(always)]
pub unsafe fn cell_entry(c: usize, a: &CellArgs) {
    // SAFETY: guaranteed by the caller; each index writes its own entries.
    unsafe {
        let t = a.topology.get();
        let (v, x) = cell_volume_centroid(&t, points(a.points), points(a.face_centroid), c);
        *a.volume.out().add(c) = v;
        put3(a.centroid, c, x);
    }
}

#[cfg(test)]
mod tests {
    extern crate std;
    use super::*;
    use crate::pack_face;
    use std::{vec, vec::Vec};

    /// Face offsets, face nodes, cell offsets, cell faces and the nodes.
    type Cube = (Vec<u32>, Vec<u32>, Vec<u32>, Vec<u32>, [Vec<f64>; 3]);

    /// A unit cube as six quadrilaterals of one cell.
    fn cube() -> Cube {
        let pts = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
        ];
        // outward normals
        let faces: [[u32; 4]; 6] = [
            [0, 3, 2, 1],
            [4, 5, 6, 7],
            [0, 1, 5, 4],
            [2, 3, 7, 6],
            [0, 4, 7, 3],
            [1, 2, 6, 5],
        ];
        let face_ptr: Vec<u32> = (0..=6).map(|i| 4 * i).collect();
        let face_nodes: Vec<u32> = faces.iter().flatten().copied().collect();
        let cell_ptr = vec![0, 6];
        let cell_faces: Vec<u32> = (0..6).map(|f| pack_face(f, false)).collect();
        let xyz = [
            pts.iter().map(|p| p[0]).collect(),
            pts.iter().map(|p| p[1]).collect(),
            pts.iter().map(|p| p[2]).collect(),
        ];
        (face_ptr, face_nodes, cell_ptr, cell_faces, xyz)
    }

    #[test]
    fn a_cube_moved_by_a_weighted_lid_keeps_the_space_conservation_law() {
        let (face_ptr, face_nodes, cell_ptr, cell_faces, xyz) = cube();
        let t = Topology {
            face_ptr: &face_ptr,
            face_nodes: &face_nodes,
            face_flip: &[],
            cell_ptr: &cell_ptr,
            cell_faces: &cell_faces,
        };
        let rest = Points {
            x: &xyz[0],
            y: &xyz[1],
            z: &xyz[2],
        };
        // the lid z = 1 follows the body, the floor stays
        let weights: Vec<f64> = xyz[2].clone();
        let disp = [0.0, 0.0, -0.25];
        let moved: Vec<[f64; 3]> = (0..8)
            .map(|i| move_node(rest, &weights, &disp, i))
            .collect();
        let m = [
            moved.iter().map(|p| p[0]).collect::<Vec<_>>(),
            moved.iter().map(|p| p[1]).collect::<Vec<_>>(),
            moved.iter().map(|p| p[2]).collect::<Vec<_>>(),
        ];
        let new = Points {
            x: &m[0],
            y: &m[1],
            z: &m[2],
        };
        let volume = |p: Points| {
            let fc: Vec<[f64; 3]> = (0..6).map(|f| face_area_centroid(&t, p, f).1).collect();
            let c = [
                fc.iter().map(|p| p[0]).collect::<Vec<_>>(),
                fc.iter().map(|p| p[1]).collect::<Vec<_>>(),
                fc.iter().map(|p| p[2]).collect::<Vec<_>>(),
            ];
            cell_volume_centroid(
                &t,
                p,
                Points {
                    x: &c[0],
                    y: &c[1],
                    z: &c[2],
                },
                0,
            )
        };
        let (v0, _) = volume(rest);
        let (v1, x1) = volume(new);
        assert!((v0 - 1.0).abs() < 1e-15);
        assert!((v1 - 0.75).abs() < 1e-15);
        assert!((x1[2] - 0.375).abs() < 1e-15);
        let swept: f64 = (0..6).map(|f| face_swept(&t, rest, new, f)).sum();
        assert!((swept - (v1 - v0)).abs() < 1e-15, "swept {swept}");
        // only the lid sweeps a volume
        assert!((face_swept(&t, rest, new, 1) + 0.25).abs() < 1e-15);
        assert_eq!(face_swept(&t, rest, new, 0), 0.0);
    }

    #[test]
    fn the_entries_give_the_bits_of_the_bodies() {
        let (face_ptr, face_nodes, cell_ptr, cell_faces, xyz) = cube();
        let t = Topology {
            face_ptr: &face_ptr,
            face_nodes: &face_nodes,
            face_flip: &[],
            cell_ptr: &cell_ptr,
            cell_faces: &cell_faces,
        };
        let raw_u = |v: &Vec<u32>| Raw::<u32>::new(v.as_ptr() as u64, v.len());
        let raw = |v: &Vec<f64>| Raw::<f64>::new(v.as_ptr() as u64, v.len());
        let raw3 = |v: &[Vec<f64>; 3]| Raw3 {
            x: raw(&v[0]),
            y: raw(&v[1]),
            z: raw(&v[2]),
        };
        // an output array: written through its own address
        fn out(v: &mut Vec<f64>) -> Raw<f64> {
            Raw::new(v.as_mut_ptr() as u64, v.len())
        }
        fn out3(v: &mut [Vec<f64>; 3]) -> Raw3 {
            let [x, y, z] = v;
            Raw3 {
                x: out(x),
                y: out(y),
                z: out(z),
            }
        }
        let topology = RawTopology {
            face_ptr: raw_u(&face_ptr),
            face_nodes: raw_u(&face_nodes),
            face_flip: Raw::EMPTY,
            cell_ptr: raw_u(&cell_ptr),
            cell_faces: raw_u(&cell_faces),
        };
        let weights: Vec<f64> = xyz[2].iter().map(|z| 0.5 * z).collect();
        let disp = vec![0.125, -0.0625, 0.3];
        let mut new = [vec![0.0; 8], vec![0.0; 8], vec![0.0; 8]];
        let na = NodeArgs {
            n: 8,
            rest: raw3(&xyz),
            weights: raw(&weights),
            disp: raw(&disp),
            out: out3(&mut new),
        };
        for i in 0..8 {
            // SAFETY: the arrays hold 8 nodes; one thread.
            unsafe { node_entry(i, &na) };
        }
        let rest = Points {
            x: &xyz[0],
            y: &xyz[1],
            z: &xyz[2],
        };
        for (i, x0) in new[0].iter().enumerate() {
            let x = move_node(rest, &weights, &disp, i);
            assert_eq!([*x0, new[1][i], new[2][i]], x);
        }
        let mut area = [vec![0.0; 6], vec![0.0; 6], vec![0.0; 6]];
        let mut cen = [vec![0.0; 6], vec![0.0; 6], vec![0.0; 6]];
        let mut swept = vec![0.0; 6];
        let fa = FaceArgs {
            n: 6,
            topology,
            points: raw3(&new),
            old: raw3(&xyz),
            area: out3(&mut area),
            centroid: out3(&mut cen),
            swept: out(&mut swept),
        };
        for f in 0..6 {
            // SAFETY: the arrays hold 6 faces of the cube; one thread.
            unsafe { face_entry(f, &fa) };
        }
        let p = Points {
            x: &new[0],
            y: &new[1],
            z: &new[2],
        };
        for f in 0..6 {
            let (s, c) = face_area_centroid(&t, p, f);
            assert_eq!([area[0][f], area[1][f], area[2][f]], s);
            assert_eq!([cen[0][f], cen[1][f], cen[2][f]], c);
            assert_eq!(swept[f], face_swept(&t, rest, p, f));
        }
        let mut vol = vec![0.0; 1];
        let mut cc = [vec![0.0; 1], vec![0.0; 1], vec![0.0; 1]];
        let ca = CellArgs {
            n: 1,
            topology,
            points: raw3(&new),
            face_centroid: raw3(&cen),
            volume: out(&mut vol),
            centroid: out3(&mut cc),
        };
        // SAFETY: one cell of six faces; one thread.
        unsafe { cell_entry(0, &ca) };
        let fc = Points {
            x: &cen[0],
            y: &cen[1],
            z: &cen[2],
        };
        let (v, x) = cell_volume_centroid(&t, p, fc, 0);
        assert_eq!(vol[0], v);
        assert_eq!([cc[0][0], cc[1][0], cc[2][0]], x);
    }
}
