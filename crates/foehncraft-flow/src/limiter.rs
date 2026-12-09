//! The multi-dimensional limiting process (MLP, Park & Kim 2012) for the
//! scalars and the energy equation: the vertex stencil of a mesh and the
//! limiter functions of the settings.
//!
//! A face-neighbour limiter (Barth–Jespersen, Venkatakrishnan) keeps the
//! reconstructed face values of a cell inside the range of its face
//! neighbours. On a multi-dimensional mesh the face value that flows into
//! a cell then still comes from the range of the upwind cell's neighbours,
//! which are not all neighbours of the receiving cell, so a converged
//! solution can carry new extrema (the 12 K overshoot of the hot-air nozzle
//! of the heat exchanger on tetrahedra). MLP bounds the reconstruction at
//! every vertex by the cells that share the vertex: a face value is then
//! inside the range of every cell that touches the face's vertices, which
//! is local extremum diminishing in multi-dimensions.

use crate::device::VertexStencil;
use foehncraft_core::exact::ExactSumIter as _;
use foehncraft_mesh::Mesh;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

/// The limiter function of `limiter = "mlp"` (`limiter_function`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum LimiterFunction {
    /// ψ = min(1, Δ₊/Δ₋): strictly bounded, not differentiable (can stall a
    /// steady residual).
    BarthJespersen,
    /// Venkatakrishnan's function (second order in smooth regions).
    Venkatakrishnan,
    /// Nishikawa's R3 (2022): third order in smooth regions,
    /// differentiable.
    #[default]
    R3,
    /// Nishikawa's R4.
    R4,
    /// Nishikawa's R5.
    R5,
}

impl LimiterFunction {
    /// The code of [`foehncraft_kernels::fv::mlp_limiter`].
    pub fn code(self) -> u32 {
        match self {
            Self::BarthJespersen => foehncraft_kernels::fv::MLP_BARTH_JESPERSEN,
            Self::Venkatakrishnan => foehncraft_kernels::fv::MLP_VENKATAKRISHNAN,
            Self::R3 => 3,
            Self::R4 => 4,
            Self::R5 => 5,
        }
    }
}

/// How ε of `limiter = "mlp"` scales (`limiter_epsilon_scaling`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum EpsilonScaling {
    /// ε = c (φ_max − φ_min): one value for the domain (Wang 2000).
    #[default]
    Domain,
    /// ε_c = c (φ_max − φ_min) √(V_c / V_domain): shrinks with the cell
    /// size (as h^1.5 in 3D, h in a 2D case one cell thick; Moe et al.
    /// 2015, Setzwein et al. 2026), so the bounds tighten as the mesh is
    /// refined.
    Cell,
}

/// The factors √(V_c / V_domain) of [`EpsilonScaling::Cell`]: `volume`
/// of the own cells; on ranks (`comm`) V_domain is the exact sum over all
/// ranks (the same value as on one rank).
pub fn cell_factors(
    volume: &[f64],
    comm: Option<&foehncraft_mesh::decompose::SharedComm>,
) -> Vec<f64> {
    let total: f64 = match comm {
        Some(c) => {
            let mut s = foehncraft_core::exact::ExactSum::new();
            for &v in volume {
                s.add(v);
            }
            c.sum_exact(&s)
        }
        None => volume.iter().exact_sum(),
    };
    volume.iter().map(|v| (v / total).sqrt()).collect()
}

/// The vertex stencil of `mesh`: the cells and boundary faces of every
/// vertex and the vertices of every cell (each list sorted, no
/// duplicates). Vertices no cell uses (the points of the solid cells in
/// the flow mesh of a conjugate case) keep an empty list; no cell reads
/// them.
///
/// A periodic face (each side keeps its own face) counts for its owner
/// only. With `across_periodic` a vertex on a periodic plane then takes
/// the cells and boundary faces of its twin across the pair as well (the
/// vertex of the partner face at the same place, D29), so its bounds are
/// those of all cells around it and the limiter does not see where the
/// pair lies: a field moved across the pair is limited as it was. Without
/// it the bounds come from the cells on the vertex's own side (tighter,
/// never looser): the form for a field that jumps across the pair (the
/// heat-flux mode), whose cells across the pair hold other values.
///
/// The part of a rank (MPI step W7): the own cells only (a processor face
/// counts for its own side, the halo cells for no vertex); the vertices of
/// the processor faces are `shared`, and the ranks that share one combine
/// their bounds into those of the whole mesh (a minimum and a maximum: the
/// same in any order).
pub fn vertex_stencil(mesh: &Mesh, across_periodic: bool) -> VertexStencil {
    let nv = mesh.points.len();
    let nc = mesh.n_cells;
    let inner = mesh.n_inner_faces;
    let processor_end = mesh.periodic_start();
    let ni = mesh.n_interior_faces();
    let nf = mesh.n_faces();
    let mut of_cell: Vec<Vec<u32>> = vec![Vec::new(); nc];
    let mut bf_of_vert: Vec<Vec<u32>> = vec![Vec::new(); nv];
    let mut shared = Vec::new();
    for f in 0..nf {
        let nodes = mesh.face(f);
        let o = mesh.owner[f] as usize;
        if o < nc {
            of_cell[o].extend_from_slice(nodes);
        }
        if f < inner {
            of_cell[mesh.neighbour[f] as usize].extend_from_slice(nodes);
        } else if f < processor_end {
            // a processor face: its own side (the owner may be the halo)
            let n = mesh.neighbour[f] as usize;
            if n < nc {
                of_cell[n].extend_from_slice(nodes);
            }
            shared.extend_from_slice(nodes);
        } else if f >= ni {
            for &v in nodes {
                bf_of_vert[v as usize].push((f - ni) as u32);
            }
        }
    }
    shared.sort_unstable();
    shared.dedup();
    let shared_id = shared
        .iter()
        .map(|&v| {
            mesh.point_id
                .get(v as usize)
                .copied()
                .unwrap_or(u64::from(v))
        })
        .collect();
    let mut cells_of_vert: Vec<Vec<u32>> = vec![Vec::new(); nv];
    let mut cell_ptr = Vec::with_capacity(nc + 1);
    let mut cell_verts = Vec::new();
    cell_ptr.push(0u32);
    for (c, vs) in of_cell.iter_mut().enumerate() {
        vs.sort_unstable();
        vs.dedup();
        for &v in vs.iter() {
            cells_of_vert[v as usize].push(c as u32);
        }
        cell_verts.extend_from_slice(vs);
        cell_ptr.push(cell_verts.len() as u32);
    }
    let csr = |lists: &mut [Vec<u32>]| {
        let mut ptr = Vec::with_capacity(lists.len() + 1);
        let mut out = Vec::new();
        ptr.push(0u32);
        for l in lists.iter_mut() {
            l.sort_unstable();
            l.dedup();
            out.extend_from_slice(l);
            ptr.push(out.len() as u32);
        }
        (ptr, out)
    };
    if across_periodic && let Some(per) = mesh.periodic.as_ref().filter(|p| !p.is_empty()) {
        // the vertices at the same place across the pairs, as classes (a
        // vertex on two pairs has three twins)
        let mut up: Vec<u32> = (0..nv as u32).collect();
        fn root(up: &mut [u32], mut v: u32) -> u32 {
            while up[v as usize] != v {
                let g = up[up[v as usize] as usize];
                up[v as usize] = g;
                v = g;
            }
            v
        }
        for f in per.start..ni {
            let q = per.partner[f - per.start] as usize;
            if q < f {
                continue;
            }
            // the partner face lies at this face moved by −s (x_N + s
            // places the cell behind the partner next to this face)
            let sh = per.shift[f - per.start];
            for &v in mesh.face(f) {
                let x = mesh.points[v as usize];
                let at = [x[0] - sh[0], x[1] - sh[1], x[2] - sh[2]];
                let twin = mesh.face(q).iter().copied().min_by(|&a, &b| {
                    let d = |w: u32| {
                        let y = mesh.points[w as usize];
                        (0..3).map(|i| (y[i] - at[i]).powi(2)).sum::<f64>()
                    };
                    d(a).total_cmp(&d(b))
                });
                if let Some(w) = twin {
                    let (a, b) = (root(&mut up, v), root(&mut up, w));
                    if a != b {
                        up[a.max(b) as usize] = a.min(b);
                    }
                }
            }
        }
        let mut members: Vec<Vec<u32>> = vec![Vec::new(); nv];
        for v in 0..nv as u32 {
            let r = root(&mut up, v);
            if r != v {
                members[r as usize].push(v);
            }
        }
        for (r, others) in members.iter().enumerate().filter(|(_, m)| !m.is_empty()) {
            for lists in [&mut cells_of_vert, &mut bf_of_vert] {
                let mut all = lists[r].clone();
                for &v in others {
                    all.extend_from_slice(&lists[v as usize]);
                }
                for &v in others {
                    lists[v as usize] = all.clone();
                }
                lists[r] = all;
            }
        }
    }
    let (vert_ptr, vert_cells) = csr(&mut cells_of_vert);
    let (bface_ptr, bfaces) = csr(&mut bf_of_vert);
    let points = [
        mesh.points.iter().map(|p| p[0]).collect(),
        mesh.points.iter().map(|p| p[1]).collect(),
        mesh.points.iter().map(|p| p[2]).collect(),
    ];
    VertexStencil {
        vert_ptr,
        vert_cells,
        bface_ptr,
        bfaces,
        cell_ptr,
        cell_verts,
        points,
        shared,
        shared_id,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_strip_of_two_hexahedra_shares_four_vertices() {
        let src = r#"
[mesh.generate]
type = "hex"
dimension = 2
upper = [2.0, 1.0, 1.0]
cells = [2, 1, 1]
"#;
        let case: crate::case::FlowCase = toml::from_str(src).unwrap();
        let (mesh, _, _) = crate::case::mesh_for(&case, None).unwrap();
        let s = vertex_stencil(&mesh, true);
        assert_eq!(s.cell_ptr, vec![0, 8, 16]);
        let shared = (0..mesh.points.len())
            .filter(|&v| s.vert_ptr[v + 1] - s.vert_ptr[v] == 2)
            .count();
        assert_eq!(shared, 4);
        // every vertex of the strip is on the boundary
        assert!((0..mesh.points.len()).all(|v| s.bface_ptr[v + 1] > s.bface_ptr[v]));
    }

    /// A channel of 3 × 4 cells with periodic sides: a vertex on the pair
    /// takes the cells across it, so every vertex inside the channel's
    /// length has four cells as one of a mesh without a pair; on its own
    /// side it has two.
    #[test]
    fn a_vertex_on_a_periodic_pair_takes_the_cells_across() {
        let src = r#"
[mesh.generate]
type = "hex"
dimension = 2
upper = [3.0, 4.0, 1.0]
cells = [3, 4, 1]

[boundary.xmin]
type = "wall"
[boundary.xmax]
type = "wall"
[boundary.ymin]
type = "periodic"
partner = "ymax"
[boundary.ymax]
type = "periodic"
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
"#;
        let case: crate::case::FlowCase = toml::from_str(src).unwrap();
        let (mesh, _, _) = crate::case::mesh_for(&case, None).unwrap();
        assert!(mesh.periodic.is_some(), "the sides are a pair");
        let count = |s: &VertexStencil, v: usize| (s.vert_ptr[v + 1] - s.vert_ptr[v]) as usize;
        let (across, own) = (vertex_stencil(&mesh, true), vertex_stencil(&mesh, false));
        let on_pair = |v: usize| mesh.points[v][1] == 0.0 || mesh.points[v][1] == 4.0;
        let inside = |v: usize| mesh.points[v][0] > 0.0 && mesh.points[v][0] < 3.0;
        let mut seen = 0;
        for v in 0..mesh.points.len() {
            let want = if inside(v) { 4 } else { 2 };
            assert_eq!(
                count(&across, v),
                want,
                "vertex {v} at {:?}",
                mesh.points[v]
            );
            if on_pair(v) {
                seen += 1;
                assert_eq!(count(&own, v), want / 2, "vertex {v} on its own side");
                // the walls' faces of both sides of the pair
                let faces = |s: &VertexStencil| s.bface_ptr[v + 1] - s.bface_ptr[v];
                if !inside(v) {
                    assert_eq!(faces(&across), 2 * faces(&own));
                }
            } else {
                assert_eq!(count(&own, v), want);
            }
        }
        // 4 columns of vertices, two planes of the pair, two layers in z
        assert_eq!(seen, 16);
    }
}
