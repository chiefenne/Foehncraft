//! Boundary-fitted layers around an immersed body, with the cut away from
//! the wall (L13 stage 3, D230–D232): the background mesh is cut at an outer
//! surface a stack of layers away from the wall, and the space between is
//! filled with prisms of a controlled height that end on the wall itself.
//!
//! The method is in the crate `mesh-cut`, which KoflCraft builds its
//! layers under a Cartesian core with too; this module copies the [`Mesh`]
//! in and takes the result back (see [`crate::cut`]).

use crate::Mesh;
use crate::cut::{ours, shared};
use crate::surface::SurfaceBody;
pub use mesh_cut::layers::{Foot, LayerOptions, LayerReport, WallBody};

impl WallBody for SurfaceBody<'_> {
    fn closest(&self, x: [f64; 3]) -> Option<Foot> {
        let c = self.surface.bvh().closest(x)?;
        Some(Foot {
            point: c.point,
            normal: c.normal,
        })
    }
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
    /// The body a cell belongs to as a solid ([`cut_layered_both`]), `None`
    /// for the fluid.
    pub solid: Vec<Option<u32>>,
    /// The report.
    pub report: LayerReport,
}

/// The width of the background cells across the wall (m), see
/// [`mesh_cut::layers::cell_width`]; `None` when no wall crosses the mesh.
pub fn cell_width(mesh: &Mesh, body: &dyn WallBody) -> Option<f64> {
    mesh_cut::layers::cell_width(&shared(mesh).ok()?, body)
}

/// Cuts `mesh` a stack of layers away from the wall of `body` and fills the
/// space with the layers. `names` are the wall boundaries, one per body
/// ([`crate::cut::ImplicitBody::patch`]).
pub fn cut_layered(
    mesh: &Mesh,
    body: &dyn WallBody,
    names: &[String],
    opt: &LayerOptions,
) -> Result<LayeredMesh, String> {
    cut_layered_both(mesh, body, names, &[], opt)
}

/// [`cut_layered`] that keeps the inside of the bodies with `solid[k]` as
/// cells of their own zone, named by the body, for conjugate heat transfer
/// (L13 stage 3h, D232); see [`mesh_cut::layers::cut_layered_both`].
pub fn cut_layered_both(
    mesh: &Mesh,
    body: &dyn WallBody,
    names: &[String],
    solid: &[bool],
    opt: &LayerOptions,
) -> Result<LayeredMesh, String> {
    let l = mesh_cut::layers::cut_layered_both(&shared(mesh)?, body, names, solid, opt)?;
    Ok(LayeredMesh {
        mesh: ours(l.mesh),
        n_background: l.n_background,
        parent: l.parent,
        covers: l.covers,
        layer: l.layer,
        solid: l.solid,
        report: l.report,
    })
}
