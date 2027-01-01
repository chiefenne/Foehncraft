//! Conservative cut cells (L13 stage 2, D227–D229): a body is cut out of
//! any polyhedral mesh, the fluid parts of the cut cells stay ordinary
//! polyhedral cells (D23), small ones are merged into a neighbour (D228)
//! and the body surface becomes an ordinary wall boundary, or a region
//! interface for a body kept as a solid (D160, D229).
//!
//! The method is in the crate `mesh-cut`, which KoflCraft builds its
//! Cartesian core with too. That crate has a mesh of its own, without
//! periodic faces and halo cells; this module copies the [`Mesh`] in and
//! takes the result back. The cut is a serial operation on the global mesh,
//! before renumbering, periodic pairing and partitioning, so the cut mesh is
//! bitwise the same for any number of threads and ranks (D93).

use crate::{Boundary, Mesh};
pub use mesh_cut::cut::{
    CutOptions, CutReport, FEATURE_COS, ImplicitBody, Sphere, chord_point, edge_root,
    feature_point, project_newton, sym_eigen3,
};

/// The mesh with the bodies cut out and their report; the cells of the cut
/// mesh know their cell in the input mesh (`parent`).
#[derive(Debug, Clone)]
pub struct CutMesh {
    /// The cut mesh: the input boundaries first, then one wall boundary per
    /// body (named by `names`, empty ones included) that is cut out; a
    /// body kept as solid cells ([`cut_both`]) has none.
    pub mesh: Mesh,
    /// The fluid cells come first, `0..n_fluid`; the solid cells of
    /// [`cut_both`] follow, in the zone named by their body.
    pub n_fluid: usize,
    /// Input cell of each cut-mesh cell (for a merged cell, the cell it
    /// was merged into).
    pub parent: Vec<u32>,
    /// The input cells whose fluid makes up each cut-mesh cell, in
    /// increasing order (one for a plain or split cell, several for a
    /// merged one).
    pub covers: Vec<Vec<u32>>,
    /// The fluid area of every input face as the cut clipped it (zero for
    /// a face inside the body): the aperture times the face area.
    pub face_fluid_area: Vec<f64>,
    /// The report.
    pub report: CutReport,
}

/// Cuts the bodies of `body` out of `mesh`. `names` names the body
/// boundaries; the mesh must be a global mesh (no halo) without periodic
/// faces (they are paired after the cut).
pub fn cut(
    mesh: &Mesh,
    body: &dyn ImplicitBody,
    names: &[String],
    opt: &CutOptions,
) -> Result<CutMesh, String> {
    cut_both(mesh, body, names, &[], opt)
}

/// [`cut`] both ways (L13 stage 2d, D229): the bodies with `solid[k]` keep
/// their inside as cells of their own zone, named by the body, after the
/// fluid cells ([`CutMesh::n_fluid`]); see [`mesh_cut::cut::cut_both`].
pub fn cut_both(
    mesh: &Mesh,
    body: &dyn ImplicitBody,
    names: &[String],
    solid: &[bool],
    opt: &CutOptions,
) -> Result<CutMesh, String> {
    let c = mesh_cut::cut::cut_both(&shared(mesh)?, body, names, solid, opt)?;
    Ok(CutMesh {
        mesh: ours(c.mesh),
        n_fluid: c.n_fluid,
        parent: c.parent,
        covers: c.covers,
        face_fluid_area: c.face_fluid_area,
        report: c.report,
    })
}

/// `mesh` as the crate `mesh-cut` takes it.
pub(crate) fn shared(mesh: &Mesh) -> Result<mesh_cut::Mesh, String> {
    if mesh.n_halo != 0 {
        return Err("the cut runs on the global mesh, not on a rank's part".into());
    }
    if mesh.periodic.is_some() {
        return Err("the cut runs before the periodic pairing".into());
    }
    let mut m = mesh_cut::Mesh {
        points: mesh.points.clone(),
        face_ptr: mesh.face_ptr.clone(),
        face_nodes: mesh.face_nodes.clone(),
        owner: mesh.owner.clone(),
        neighbour: mesh.neighbour.clone(),
        n_cells: mesh.n_cells,
        boundaries: mesh
            .boundaries
            .iter()
            .map(|b| mesh_cut::Boundary {
                name: b.name.clone(),
                start: b.start,
                len: b.len,
            })
            .collect(),
        cell_zone: mesh.cell_zone.clone(),
        zones: mesh.zones.clone(),
        ..Default::default()
    };
    m.build_cell_faces();
    Ok(m)
}

/// A mesh of the crate `mesh-cut` as a global [`Mesh`].
pub(crate) fn ours(m: mesh_cut::Mesh) -> Mesh {
    let mut mesh = Mesh {
        n_inner_faces: m.neighbour.len(),
        n_cells: m.n_cells,
        n_inner_cells: m.n_cells,
        cell_id: (0..m.n_cells as u64).collect(),
        face_id: (0..m.owner.len() as u64).collect(),
        point_id: (0..m.points.len() as u64).collect(),
        points: m.points,
        face_ptr: m.face_ptr,
        face_nodes: m.face_nodes,
        owner: m.owner,
        neighbour: m.neighbour,
        boundaries: m
            .boundaries
            .into_iter()
            .map(|b| Boundary {
                name: b.name,
                start: b.start,
                len: b.len,
            })
            .collect(),
        cell_zone: m.cell_zone,
        zones: m.zones,
        ..Default::default()
    };
    mesh.build_cell_faces();
    mesh
}
