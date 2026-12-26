//! The mesh as the explicit path sees it: the faces that carry a flux,
//! the least-squares gradients and the limited face values.

use super::flux::{NV, Prim};
use foehncraft_mesh::{Geometry, Mesh};
use rayon::prelude::*;

/// What a boundary face is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Face {
    /// Both sides are cells.
    Interior,
    /// An impermeable face: a wall or a symmetry plane (no shear).
    Wall,
    /// The still gas outside, entry of the list of open states.
    Open(u32),
    /// The planes of a 2D mesh: no flux.
    Skip,
}

/// The gradient of the primitive variables.
pub type Grad = [[f64; 3]; NV];

/// The faces and weights of the current position of the mesh.
#[derive(Debug, Clone, Default)]
pub struct Stencil {
    /// Unit normal and area per face.
    pub normal: Vec<([f64; 3], f64)>,
    /// Per entry of the cell-face list: the weight vector g of the
    /// gradient, ∇φ = Σ g (φ_N − φ_C) (zero for a closed or skipped face).
    weight: Vec<[f64; 3]>,
    /// Per interior face: the vector from the owner to the neighbour and
    /// the share of the way at which the face lies, seen from either side.
    reach: Vec<([f64; 3], f64, f64)>,
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline(always)]
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// The inverse of the symmetric matrix (xx, yy, zz, xy, xz, yz).
fn inverse(m: [f64; 6]) -> [[f64; 3]; 3] {
    let [a, b, c, d, e, f] = m;
    let (c00, c01, c02) = (b * c - f * f, e * f - d * c, d * f - b * e);
    let det = a * c00 + d * c01 + e * c02;
    let i = 1.0 / det;
    let (c11, c12, c22) = (a * c - e * e, d * e - a * f, a * b - d * d);
    [
        [c00 * i, c01 * i, c02 * i],
        [c01 * i, c11 * i, c12 * i],
        [c02 * i, c12 * i, c22 * i],
    ]
}

impl Stencil {
    /// The weights on the mesh at `geo`. A face that is a wall now (`kind`,
    /// and the interior faces with `closed`) enters the gradient of its
    /// cell as a mirror, so that a cell with few neighbours still has one.
    pub fn build(mesh: &Mesh, geo: &Geometry, kind: &[Face], closed: &[bool]) -> Self {
        let ni = mesh.n_interior_faces();
        let normal: Vec<([f64; 3], f64)> = (0..mesh.n_faces())
            .into_par_iter()
            .map(|f| geo.normal_area(f))
            .collect();
        let x = &geo.cell_centroid;
        let reach = (0..ni)
            .into_par_iter()
            .map(|f| {
                let (o, n) = (mesh.owner[f] as usize, mesh.neighbour[f] as usize);
                let d = sub(x[n], x[o]);
                let nv = normal[f].0;
                // the plane of the face cuts the way between the centroids
                let (a, b) = (
                    dot(sub(geo.face_centroid[f], x[o]), nv),
                    dot(sub(x[n], geo.face_centroid[f]), nv),
                );
                let s = a + b;
                let k = if s > 0.0 {
                    (a / s).clamp(0.0, 1.0)
                } else {
                    0.5
                };
                (d, k, 1.0 - k)
            })
            .collect();
        let entries: Vec<Vec<[f64; 3]>> = (0..mesh.n_cells)
            .into_par_iter()
            .with_min_len(256)
            .map(|c| {
                let vec_of = |f: usize, is_nb: bool| -> [f64; 3] {
                    if f < ni && !closed.get(f).copied().unwrap_or(false) {
                        let o = if is_nb {
                            mesh.owner[f]
                        } else {
                            mesh.neighbour[f]
                        };
                        sub(x[o as usize], x[c])
                    } else {
                        // the mirror image across the plane of the face
                        let n = normal[f].0;
                        let h = 2.0 * dot(sub(geo.face_centroid[f], x[c]), n);
                        [h * n[0], h * n[1], h * n[2]]
                    }
                };
                let mut m = [0.0; 6];
                let mut v = Vec::with_capacity(6);
                for (f, is_nb) in mesh.cell_face_iter(c) {
                    let d = vec_of(f, is_nb);
                    let w = 1.0 / dot(d, d);
                    for (m, x) in m.iter_mut().zip([
                        d[0] * d[0],
                        d[1] * d[1],
                        d[2] * d[2],
                        d[0] * d[1],
                        d[0] * d[2],
                        d[1] * d[2],
                    ]) {
                        *m += w * x;
                    }
                    let zero = f >= ni && kind[f - ni] == Face::Skip;
                    v.push((d, if zero { 0.0 } else { w }));
                }
                let i = inverse(m);
                v.into_iter()
                    .map(|(d, w)| std::array::from_fn(|k| w * dot(i[k], d)))
                    .collect()
            })
            .collect();
        Self {
            normal,
            weight: entries.into_iter().flatten().collect(),
            reach,
        }
    }

    /// The gradient of cell `c`: `other(f, is_nb)` gives the state across
    /// the face `f` (`None`: a wall, where the normal velocity changes its
    /// sign and the rest does not change; skipped faces have weight 0).
    #[inline(always)]
    pub fn gradient(
        &self,
        mesh: &Mesh,
        q: &[Prim],
        c: usize,
        other: impl Fn(usize, bool) -> Option<Prim>,
        wall_speed: impl Fn(usize) -> f64,
    ) -> Grad {
        let mut g = [[0.0; 3]; NV];
        let (lo, _) = (mesh.cell_ptr[c] as usize, ());
        let me = &q[c];
        for (e, (f, is_nb)) in mesh.cell_face_iter(c).enumerate() {
            let w = self.weight[lo + e];
            match other(f, is_nb) {
                Some(o) => {
                    for (g, (a, b)) in g.iter_mut().zip(o.iter().zip(me)) {
                        let d = a - b;
                        g[0] += w[0] * d;
                        g[1] += w[1] * d;
                        g[2] += w[2] * d;
                    }
                }
                None => {
                    let n = self.normal[f].0;
                    let un = me[1] * n[0] + me[2] * n[1] + me[3] * n[2] - wall_speed(f);
                    for (k, n) in n.iter().enumerate() {
                        let d = -2.0 * un * n;
                        for (g, w) in g[1 + k].iter_mut().zip(w) {
                            *g += w * d;
                        }
                    }
                }
            }
        }
        g
    }

    /// The states on both sides of the interior face `f`: the cell value
    /// plus the share of the way to the face of the harmonic mean (van Leer
    /// 1974) of the difference across the face and the one behind the cell,
    /// 2 ∇φ·d − (φ_N − φ_C). The value lies between the two cells, so a
    /// density or a pressure stays positive.
    #[inline(always)]
    pub fn sides(&self, f: usize, ql: &Prim, qr: &Prim, gl: &Grad, gr: &Grad) -> (Prim, Prim) {
        let (d, kl, kr) = self.reach[f];
        let (mut l, mut r) = (*ql, *qr);
        for k in 0..NV {
            let dq = qr[k] - ql[k];
            if dq == 0.0 {
                continue;
            }
            l[k] += limited(dq, 2.0 * dot(gl[k], d) - dq, kl);
            r[k] -= limited(dq, 2.0 * dot(gr[k], d) - dq, kr);
        }
        (l, r)
    }

    /// The largest |φ_N − φ_C| of a scalar gradient, |∇φ| of cell `c`.
    pub fn scalar_gradient(&self, mesh: &Mesh, phi: &[f64], closed: &[bool], c: usize) -> f64 {
        let ni = mesh.n_interior_faces();
        let lo = mesh.cell_ptr[c] as usize;
        let mut g = [0.0; 3];
        for (e, (f, is_nb)) in mesh.cell_face_iter(c).enumerate() {
            if f >= ni || closed.get(f).copied().unwrap_or(false) {
                continue;
            }
            let o = if is_nb {
                mesh.owner[f]
            } else {
                mesh.neighbour[f]
            } as usize;
            let d = phi[o] - phi[c];
            let w = self.weight[lo + e];
            for k in 0..3 {
                g[k] += w[k] * d;
            }
        }
        dot(g, g).sqrt()
    }
}

/// The limited step from a cell to its face: `a` the difference across the
/// face, `b` the one behind the cell, `k` the share of the way.
#[inline(always)]
fn limited(a: f64, b: f64, k: f64) -> f64 {
    let ab = a * b;
    if ab <= 0.0 {
        return 0.0;
    }
    let s = k * 2.0 * ab / (a + b);
    if s.abs() > a.abs() { a } else { s }
}
