//! Immersed bodies by Brinkman penalisation (L13 stage 1, D226).
//!
//! A body is put into the flow without meshing it: every cell gets its
//! solid fraction χ_P ∈ [0, 1] (the part of its volume inside the body), and
//! the momentum rows get the Brinkman drag (Angot, Bruneau & Fabrie 1999)
//!
//! −(μ / K) χ_P u_P V_P = −s_P u_P,
//!
//! with K a permeability (m²): as K → 0 the velocity in the solid goes to
//! zero and the body acts as a no-slip wall smeared over about one cell.
//! The sink s_P is implicit: it is added to the diagonal a_P of the momentum
//! row before the under-relaxation, inside the shared kernel
//! (`foehncraft_kernels::flow::momentum_row`), so that D_P = V_P / a_P of
//! the Rhie–Chow flux and the SIMPLEC factor see it as well. Otherwise the
//! pressure decouples in the solid. The CPU and GPU paths run the same
//! kernel; the coupled solver takes the same momentum rows.
//!
//! The force of the fluid on a body is the sum of the sink over its cells,
//! F = Σ s_P u_P (the momentum the penalisation takes out of the fluid).
//!
//! **What this is and what it is not (D226, owner decisions Q5, Q9).** A
//! topology search and a cheap first look: laminar and low-Re only. The wall
//! is smeared over about one cell, the wall shear stress and heat flux are
//! not accurate, a wall function does not fit (refused, IMM102), the
//! result depends on K and on the mesh width, the stiffness grows as K → 0,
//! and thin walls leak. Sharp walls come with the cut cells of stage 2.
//!
//! **Solid fraction.** Each cell is split into tetrahedra (cell centroid,
//! face centroid, one face edge); each tetrahedron is sampled with the
//! midpoint rule of `samples³` points in collapsed coordinates (Duffy), each
//! point weighted with its Jacobian. The inside test of the primitive
//! shapes is exact; the fraction converges with the number of samples. The
//! result is deterministic and independent of threads and ranks (each cell
//! by itself).
//!
//! Case file:
//!
//! ```toml
//! [immersed]
//! permeability = 1e-8        # K (m²); the sink is μ χ V / K
//! samples = 4                # per direction and tetrahedron (default 4)
//!
//! [[immersed.body]]
//! name = "cylinder"
//! shape = "cylinder"         # "cylinder" | "sphere" | "box"
//! centre = [0.2, 0.2, 0.0]   # cylinder: a point on the axis; sphere: centre
//! radius = 0.05
//! axis = [0.0, 0.0, 1.0]     # cylinder axis (default z)
//! # length = 0.1             # cylinder length centred on `centre`; default endless
//! # lower = [..], upper = [..]   # box corners
//!
//! [[immersed.body]]
//! name = "part"
//! shape = "surface"          # a surface from a file (L13 stage 2, D589)
//! file = "part.stl"          # STL, surface file of MurmelCraft or STEP
//! scale = 1e-3               # to metres (default: a file in mm; STEP knows)
//! ```
//!
//! **STL bodies.** The surface is checked when the case is read (IMM001 to
//! IMM009 of stage 0: holes, flips, self-intersections; nothing is
//! repaired) and its triangles are the body: inside is where the
//! generalised winding number exceeds ½. A penalised STL body gets the
//! exact solid fraction of every cell from the cut moments of stage 0
//! (`Surface::cut_moments`, no sampling); a cut STL body is cut with the
//! exact segment–triangle crossings, the exact closest point and the
//! dual-contouring point on its sharp edges ([`foehncraft_mesh::surface::SurfaceBody`]).

use crate::diag::{self, Diagnostic};
use anyhow::Result;
use foehncraft_mesh::surface::file;
pub use foehncraft_mesh::surface::file::Resolution;
use foehncraft_mesh::{Geometry, Mesh};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

/// The shape of an immersed body.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum Shape {
    /// A circular cylinder about `axis` through `centre`, endless or of
    /// `length`.
    Cylinder,
    /// A sphere.
    Sphere,
    /// An axis-aligned box from `lower` to `upper`.
    Box,
    /// A solid fraction given as a field χ(x, y, z) ∈ [0, 1] (an
    /// expression, D53): a smooth density, as in the manufactured solution
    /// of the penalised equations or a design density.
    Field,
    /// A closed surface from a file (`file`, `scale`, `resolution`): STL, a
    /// surface file of MurmelCraft or STEP. `stl` is its older name.
    #[serde(alias = "stl")]
    Surface,
    /// A half-space: the solid lies behind the plane through `centre`
    /// with the unit `normal` pointing into the fluid (an inclined wall
    /// across the mesh, L13 stage 2c).
    Plane,
}

/// One `[[immersed.body]]`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BodySection {
    /// Name of the body (in the report, the solid-fraction field and as the
    /// `[verification] benchmark_boundary`).
    pub name: String,
    /// Shape.
    pub shape: Shape,
    /// Cylinder: a point on the axis (the middle of a finite one); sphere:
    /// the centre (m).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub centre: Option<[f64; 3]>,
    /// Radius of a cylinder or sphere (m).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub radius: Option<f64>,
    /// Axis of a cylinder (default z).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub axis: Option<[f64; 3]>,
    /// Normal of a `plane` body, pointing out of the solid into the fluid.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub normal: Option<[f64; 3]>,
    /// Length of a cylinder, centred on `centre` (m); default endless.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub length: Option<f64>,
    /// Lower corner of a box (m).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lower: Option<[f64; 3]>,
    /// Upper corner of a box (m).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub upper: Option<[f64; 3]>,
    /// The solid fraction χ(x, y, z) of a `field` body (an expression of
    /// x, y, z and the case constants, clipped to [0, 1]).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fraction: Option<crate::expr::Scalar>,
    /// The file of a `surface` body, relative to the case file: STL (ASCII
    /// or binary), a surface file of MurmelCraft (`.vtkhdf`) or STEP, told
    /// apart by the content.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub file: Option<std::path::PathBuf>,
    /// Factor from the coordinates of the file to metres (default 1e-3, a
    /// file in millimetres; 1 for a file in metres, the default before case
    /// format 0.8). STEP states its unit, the factor comes on top (default
    /// 1); so does a surface file that MurmelCraft made from STEP.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub scale: Option<f64>,
    /// How finely the faces of a STEP file are cut into triangles: `coarse`,
    /// `normal` or `fine` (default), within 1/500, 1/2000 or 1/10000 of the
    /// diagonal of its box.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub resolution: Option<Resolution>,
    /// The fluid lies inside the shape and the solid outside it: a pipe or
    /// the outer cylinder of a gap cut out of a box mesh (cylinder, sphere
    /// and box; L13 stage 2e).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub invert: Option<bool>,
    /// The body turns rigidly with this angular velocity (rad/s, right-hand
    /// about `axis` through `centre`; a box turns about its middle when
    /// `centre` is not given): its wall faces move with ω × (x − centre),
    /// and the summary of each wall of the body gives the torque about the
    /// axis. 0 gives the torque of a body at rest. Cut bodies only (L13
    /// stage 2e).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub omega: Option<f64>,
    /// Named surface patches of a `surface` body (L13 stage 2e): `"solids"`
    /// takes the names in the file (the solids of an ASCII STL, the patches
    /// of a surface file, the named faces of STEP, other faces after their
    /// part), a table `{ <patch> = <tag> }` the 16-bit attributes of a
    /// binary STL. The wall faces of the cut become
    /// one boundary per patch, `<body>-<patch>`, each with any condition of
    /// `[boundary.<name>]`; faces of triangles of no listed tag stay in the
    /// boundary `<body>`. A face takes the patch of the triangle closest to
    /// its centroid.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub patches: Option<Patches>,
}

/// The named surface patches of a `surface` body.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(untagged)]
pub enum Patches {
    /// `"solids"`: one patch per name in the file.
    Solids(PatchSource),
    /// The patches of a binary STL: patch name to attribute value.
    Tags(std::collections::BTreeMap<String, u16>),
}

/// Where the patches of a `surface` body come from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum PatchSource {
    /// The names in the file.
    Solids,
}

/// How the bodies enter the flow.
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum Method {
    /// Brinkman penalisation on the uncut mesh (stage 1, D226).
    #[default]
    Penalisation,
    /// Conservative cut cells: the bodies are cut out of the mesh and their
    /// surfaces become wall boundaries named after them (stage 2, D227).
    Cut,
    /// The cut a stack of layers away from the bodies, the space between
    /// filled with boundary-fitted layers of a controlled height (stage 3,
    /// D230 to D232); walls named as with `cut`.
    Layered,
}

/// How a cut puts the crossing point on a mesh edge.
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum EdgeRoot {
    /// The root of the body's own function on the edge: the point lies on
    /// the true surface.
    #[default]
    Exact,
    /// The zero of the linear interpolant of the node values (marching
    /// cubes).
    Linear,
}

/// `[immersed.cut]`: the settings of the cut cells.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CutSection {
    /// Cut cells below this fraction of their uncut volume are merged into
    /// a neighbour (0 to 0.9, default 0.3).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min_volume_fraction: Option<f64>,
    /// The crossing point on a mesh edge (default `exact`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub edge_root: Option<EdgeRoot>,
    /// Fan every wall face around a point on the surface, so that it
    /// follows a curved body inside the cell, and a sharp edge or corner
    /// of an STL body (default true).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wall_point: Option<bool>,
    /// Bend every straight cut across a face through a point on the
    /// surface in the face plane (or where a sharp edge pierces the face),
    /// so that the clipped faces follow the body too (default true).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub face_point: Option<bool>,
    /// The wall function of a cut cell takes its velocity from the cell one
    /// layer out along the wall normal, whose distance does not depend on
    /// how the cell was cut (L13 stage 2c, default true); false: from the
    /// cut cell itself.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wall_sample: Option<bool>,
}

impl CutSection {
    /// The merge threshold.
    pub fn min_volume_fraction(&self) -> f64 {
        self.min_volume_fraction.unwrap_or(0.3)
    }

    /// Bent face chords (default true).
    pub fn face_point(&self) -> bool {
        self.face_point.unwrap_or(true)
    }

    /// Sampled wall functions on cut walls (default true).
    pub fn wall_sample(&self) -> bool {
        self.wall_sample.unwrap_or(true)
    }
}

/// `[immersed.layers]`: the boundary-fitted layers of `method = "layered"`
/// (L13 stage 3).
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct LayersSection {
    /// Height of the first cell at the wall (m). In a sweep over
    /// `[verification] levels` it is halved with the mesh.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub first_height: Option<f64>,
    /// Instead of `first_height`: the y⁺ of the first cell centre that 95 %
    /// of the area of every wall with layers stays at or below. A steady
    /// turbulent run finds the height in a few short trials before it
    /// starts, from the wall shear they give (L13 stage 3g); about 1 for a
    /// resolved boundary layer, 50 to 100 for wall functions.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub y_plus: Option<f64>,
    /// Ratio of the heights of two neighbouring layers (1 to 3, default
    /// 1.2).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub growth: Option<f64>,
    /// Number of layers (default: until the outermost layer is half as high
    /// as the cells of the background mesh at the wall are wide).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub count: Option<u32>,
    /// Thickness of the whole stack (m), instead of `count`: the number of
    /// layers follows, and `growth` is adjusted so that they fill it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub total_thickness: Option<f64>,
    /// First layers that keep their height where the stack does not fit (a
    /// narrow gap): the layers outside them take the loss (default 0: every
    /// layer gets thinner alike). KoflCraft's `layers.keep_first`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub keep_first: Option<u32>,
    /// Background cells to keep in the middle of a gap between two walls
    /// (default 2); the stacks get thinner there, but never below 30 % of
    /// the gap each.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub core_cells: Option<f64>,
    /// A stack thinner than this fraction of the full one is left out and
    /// the wall is cut as with `method = "cut"` (default 0.1).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min_thickness: Option<f64>,
    /// Layers on the inner side of the wall too, for bodies kept as a solid
    /// region (L13 stage 3h): the height of the first one (m); they grow by
    /// `growth`. Without it the solid cells of the background begin at the
    /// wall.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub solid_first_height: Option<f64>,
    /// Number of layers inside the solid bodies (default: until the
    /// innermost is half as high as the background cells are wide; given
    /// alone, the first one is as high as that outside).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub solid_count: Option<u32>,
}

impl LayersSection {
    /// The options for background cells of the width `h` at the wall (m);
    /// `size` scales the heights of the case file (a sweep over levels).
    fn options(&self, h: f64, size: f64) -> Result<foehncraft_mesh::layers::LayerOptions> {
        let key = |k: &str| format!("immersed.layers.{k}");
        let Some(first) = self.first_height else {
            return Err(bad(
                key("first_height"),
                "[immersed] method = \"layered\" needs [immersed.layers] first_height, the height \
                 of the first cell at the wall (m), or y_plus, from which a turbulent steady run \
                 finds it"
                    .into(),
            ));
        };
        if !(first > 0.0 && first.is_finite()) {
            return Err(bad(
                key("first_height"),
                format!("[immersed.layers] first_height = {first}: give a height > 0 (m)"),
            ));
        }
        let growth = self.growth.unwrap_or(1.2);
        if !(1.0..=3.0).contains(&growth) {
            return Err(bad(
                key("growth"),
                format!("[immersed.layers] growth = {growth}: give 1 to 3"),
            ));
        }
        if self.count.is_some() && self.total_thickness.is_some() {
            return Err(bad(
                key("count"),
                "[immersed.layers]: give `count` or `total_thickness`, not both".into(),
            ));
        }
        let core_cells = self.core_cells.unwrap_or(2.0);
        if !(0.0..=100.0).contains(&core_cells) {
            return Err(bad(
                key("core_cells"),
                format!("[immersed.layers] core_cells = {core_cells}: give 0 to 100"),
            ));
        }
        let min_thickness = self.min_thickness.unwrap_or(0.1);
        if !(0.0..1.0).contains(&min_thickness) {
            return Err(bad(
                key("min_thickness"),
                format!("[immersed.layers] min_thickness = {min_thickness}: give 0 to below 1"),
            ));
        }
        let mut opt = foehncraft_mesh::layers::LayerOptions {
            first_height: size * first,
            growth,
            keep_first: self.keep_first.unwrap_or(0) as usize,
            core_cells,
            min_thickness,
            ..Default::default()
        };
        if let Some(t) = self.total_thickness {
            if !(t >= first && t.is_finite()) {
                return Err(bad(
                    key("total_thickness"),
                    format!(
                        "[immersed.layers] total_thickness = {t}: give at least the first height \
                         ({first} m)"
                    ),
                ));
            }
            opt.fill(size * t);
        } else if let Some(n) = self.count {
            opt.count = n as usize;
        } else {
            opt.count_for(h);
        }
        if !(1..=1000).contains(&opt.count) {
            return Err(bad(
                key("count"),
                format!(
                    "[immersed.layers] count = {}: 1 to 1000 layers are possible",
                    opt.count
                ),
            ));
        }
        if self.solid_first_height.is_some() || self.solid_count.is_some() {
            let inner = self.solid_first_height.unwrap_or(first);
            if !(inner > 0.0 && inner.is_finite()) {
                return Err(bad(
                    key("solid_first_height"),
                    format!(
                        "[immersed.layers] solid_first_height = {inner}: give a height > 0 (m)"
                    ),
                ));
            }
            let mut o = foehncraft_mesh::layers::LayerOptions {
                first_height: size * inner,
                ..opt
            };
            match self.solid_count {
                Some(n) => o.count = n as usize,
                None => o.count_for(h),
            }
            if !(1..=1000).contains(&o.count) {
                return Err(bad(
                    key("solid_count"),
                    format!(
                        "[immersed.layers] solid_count = {}: 1 to 1000 layers are possible",
                        o.count
                    ),
                ));
            }
            opt.solid_first_height = o.first_height;
            opt.solid_count = o.count;
        }
        Ok(opt)
    }
}

/// `[immersed]`: bodies in the flow by Brinkman penalisation, cut cells or
/// boundary-fitted layers.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ImmersedSection {
    /// `penalisation` (default), `cut` or `layered`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub method: Option<Method>,
    /// The settings of the cut cells, `[immersed.cut]`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cut: Option<CutSection>,
    /// The boundary-fitted layers, `[immersed.layers]`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub layers: Option<LayersSection>,
    /// Permeability K (m²) of the Brinkman term μ χ / K; smaller is closer
    /// to a no-slip wall and stiffer. No default: the error depends on it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub permeability: Option<f64>,
    /// Sample points per direction and tetrahedron of the solid fraction
    /// (1 to 16, default 4).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub samples: Option<u32>,
    /// The bodies.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub body: Vec<BodySection>,
    /// A density-field topology search (D226): `[immersed.topology]`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub topology: Option<crate::topology::TopologySection>,
    /// Refinement of the hexahedra near the bodies before the cut (L13
    /// stage 2f), `[immersed.refine]`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub refine: Option<RefineSection>,
}

/// `[immersed.refine]`: the hexahedra of the mesh near the surfaces of the
/// bodies are halved, up to `levels` times, into hexahedra with
/// hanging-node faces (L13 stage 2f, D57); 2:1 balanced. In a planar mesh
/// (one cell thick) the cells are halved in the plane only.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct RefineSection {
    /// Halvings of a cell next to a surface (1 to 6).
    pub levels: u32,
    /// Width of each level around the surfaces, in cells of that level
    /// (default 4): a cell is halved while it comes closer to a surface
    /// than `layers` times the size of its halves.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub layers: Option<f64>,
    /// Width (m) of the finest level around the surfaces, instead of
    /// `layers`: a cell of level l is halved while it comes closer to a
    /// surface than distance · 2^(levels − 1 − l), so every level is twice
    /// as wide as the next finer one, the same in metres on any mesh (a
    /// convergence study refines the same region).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub distance: Option<f64>,
}

/// Refines the hexahedra near the bodies (L13 stage 2f): a cell is halved
/// while the distance of its centre to the nearest body surface, less its
/// radius, is below the width of its level (`layers` times half its size,
/// or from `distance`).
pub fn refine_mesh(case: &crate::case::FlowCase, mesh: &Mesh) -> Result<(Mesh, Vec<Diagnostic>)> {
    let Some(rs) = &case.immersed.refine else {
        return Ok((mesh.clone(), Vec::new()));
    };
    if rs.layers.is_some() && rs.distance.is_some() {
        return Err(bad(
            "immersed.refine".into(),
            "give `layers` or `distance`, not both".into(),
        ));
    }
    if let Some(d) = rs.distance
        && !(d.is_finite() && d > 0.0)
    {
        return Err(bad(
            "immersed.refine.distance".into(),
            format!("`distance` must be positive, not {d}"),
        ));
    }
    let layers = rs.layers.unwrap_or(4.0);
    if !(1..=foehncraft_mesh::refine::MAX_LEVELS).contains(&rs.levels) {
        return Err(bad(
            "immersed.refine.levels".into(),
            format!(
                "`levels` must be 1 to {}, not {}",
                foehncraft_mesh::refine::MAX_LEVELS,
                rs.levels
            ),
        ));
    }
    if !(layers.is_finite() && layers >= 1.0) {
        return Err(bad(
            "immersed.refine.layers".into(),
            format!("`layers` must be at least 1, not {layers}"),
        ));
    }
    let bs = bodies_of(case)?;
    if bs.is_empty() {
        return Err(bad(
            "immersed.refine".into(),
            "near-body refinement needs `[[immersed.body]]` bodies".into(),
        ));
    }
    // a planar mesh: every node on one of two planes z = const
    let (lo, hi) = mesh.bounding_box();
    let tol = 1e-9 * norm(sub(hi, lo));
    let planar = mesh
        .points
        .iter()
        .all(|p| (p[2] - lo[2]).abs() <= tol || (p[2] - hi[2]).abs() <= tol);
    let opt = foehncraft_mesh::refine::RefineOptions {
        levels: rs.levels,
        keep_direction: planar.then_some([0.0, 0.0, 1.0]),
    };
    let r = foehncraft_mesh::refine::refine(mesh, &opt, |c| {
        let d = bs
            .iter()
            .map(|b| b.distance(c.centre).abs())
            .fold(f64::INFINITY, f64::min);
        let band = match rs.distance {
            Some(w) => w * f64::powi(2.0, rs.levels as i32 - 1 - c.level as i32),
            None => layers * 0.5 * c.size,
        };
        d - c.radius < band
    })
    .map_err(|e| {
        bad(
            "immersed.refine".into(),
            format!("near-body refinement: {e}"),
        )
    })?;
    let geo = foehncraft_mesh::Geometry::compute(&r.mesh);
    let (q, _) = foehncraft_mesh::quality::QualityReport::compute(&r.mesh, &geo);
    let rep = &r.report;
    let levels: Vec<String> = rep
        .per_level
        .iter()
        .enumerate()
        .map(|(l, n)| format!("level {l}: {n}"))
        .collect();
    let note = Diagnostic::new(
        diag::IMM_REFINE_REPORT,
        format!(
            "near-body refinement: {} cells into {} ({}; {} input cells refined, {} more by the \
             2:1 balance, {} not hexahedra kept whole), {} faces between levels, {} faces with \
             hanging nodes; max non-orthogonality {:.1}°, max skewness {:.3}, max closure {:.2e}",
            rep.cells_in,
            rep.cells_out,
            levels.join(", "),
            rep.refined,
            rep.balance,
            rep.not_hexahedra,
            rep.hanging_faces,
            rep.faces_with_hanging_nodes,
            q.non_orthogonality.max,
            q.skewness.max,
            q.closure.max,
        ),
    );
    Ok((r.mesh, vec![note]))
}

/// Resolves the surface files of the bodies against the case directory.
pub fn resolve_paths(s: &mut ImmersedSection, dir: &std::path::Path) {
    for b in &mut s.body {
        if let Some(f) = &mut b.file {
            *f = dir.join(&*f);
        }
    }
}

/// The momentum limiter of a turbulent run on boundary-fitted layers: with
/// `solver.remediation = "auto"` (D50) linear upwind without a limiter takes
/// Venkatakrishnan's. The first cells are far wider than high; where the
/// wall bends between two columns, or where the stack meets the background,
/// the linear extrapolation along the steep gradient of the boundary layer
/// overshoots the wall value and the run diverges or stalls.
pub fn declare(c: &mut crate::case::FlowCase) {
    use crate::simplec::Remediation;
    use foehncraft_fv::solver::{LimiterKind, Scheme};
    let s = &mut c.solver;
    if c.immersed.is_layered()
        && !c.turbulence.is_laminar()
        && s.remediation == Remediation::Auto
        && s.momentum.scheme == Scheme::LinearUpwind
        && s.momentum.limiter == LimiterKind::None
    {
        s.momentum.limiter = LimiterKind::Venkatakrishnan;
        c.notes.push(
            "solver.momentum.limiter: \"none\" -> \"venkatakrishnan\", since the first cells of \
             boundary-fitted layers are far wider than high (solver.remediation = \"auto\")"
                .into(),
        );
    }
}

impl ImmersedSection {
    /// True without an `[immersed]` table.
    pub fn is_empty(&self) -> bool {
        self == &Self::default()
    }

    /// True if the bodies are cut out of the mesh and their surfaces are
    /// walls: `method = "cut"` or `"layered"`.
    pub fn is_cut(&self) -> bool {
        matches!(self.method, Some(Method::Cut | Method::Layered))
    }

    /// True with `method = "layered"`.
    pub fn is_layered(&self) -> bool {
        self.method == Some(Method::Layered)
    }

    /// Samples per direction.
    pub fn samples(&self) -> usize {
        self.samples.unwrap_or(4) as usize
    }
}

fn bad(key: String, msg: String) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::IMM_CONFIG, msg).key(key))
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// A checked body with its inside test.
#[derive(Debug, Clone)]
pub struct Body {
    /// Name.
    pub name: String,
    kind: Kind,
    /// Fluid inside, solid outside (`invert`).
    invert: bool,
    /// Rigid rotation of the wall (`omega`): ω, the unit axis and a point on
    /// it.
    pub rotation: Option<Rotation>,
    /// The surface patches of an STL body: the patch names (without the
    /// body prefix) and, per triangle, its patch (None: the body itself).
    patches: Option<(Vec<String>, Vec<Option<u32>>)>,
    /// The surface check of an STL body (IMM001 to IMM009).
    pub findings: Vec<foehncraft_mesh::surface::check::Finding>,
}

/// The rigid rotation of a cut body's wall (`omega`, L13 stage 2e).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Rotation {
    /// Angular velocity (rad/s), right-hand about `axis`.
    pub omega: f64,
    /// Unit axis.
    pub axis: [f64; 3],
    /// A point on the axis (m).
    pub origin: [f64; 3],
}

impl Rotation {
    /// The wall velocity ω a × (x − o) at `x`.
    pub fn velocity(&self, x: [f64; 3]) -> [f64; 3] {
        let w = cross(self.axis, sub(x, self.origin));
        [self.omega * w[0], self.omega * w[1], self.omega * w[2]]
    }
}

/// An STL body: the surface and what its check found.
#[derive(Debug, Clone)]
struct StlBody {
    surface: std::sync::Arc<foehncraft_mesh::surface::Surface>,
    /// What was read, in words.
    origin: std::sync::Arc<str>,
    /// The tag of every triangle and the patch names of the file.
    tags: std::sync::Arc<(Vec<u32>, Vec<String>)>,
    /// Closed, oriented outward and free of self-intersections: its
    /// enclosed volume and area are exact references.
    clean: bool,
    volume: f64,
    area: f64,
}

#[derive(Debug, Clone)]
enum Kind {
    Cylinder {
        c: [f64; 3],
        a: [f64; 3],
        r2: f64,
        half: f64,
    },
    Sphere {
        c: [f64; 3],
        r2: f64,
    },
    Box {
        lo: [f64; 3],
        hi: [f64; 3],
    },
    Field(crate::expr::Value),
    Stl(StlBody),
    Plane {
        p: [f64; 3],
        n: [f64; 3],
    },
}

impl Body {
    /// The surface of an STL body.
    pub fn surface(&self) -> Option<&foehncraft_mesh::surface::Surface> {
        match &self.kind {
            Kind::Stl(s) => Some(&s.surface),
            _ => None,
        }
    }

    /// The solid fraction at `x`: 1 inside a primitive body (the surface
    /// counts as inside), 0 outside; the clipped field of a `field` body.
    #[inline]
    pub fn value(&self, x: [f64; 3]) -> f64 {
        match &self.kind {
            Kind::Field(v) => {
                let f = v.at(x, 0.0);
                if f.is_nan() { 0.0 } else { f.clamp(0.0, 1.0) }
            }
            _ => {
                if self.inside(x) {
                    1.0
                } else {
                    0.0
                }
            }
        }
    }

    /// The signed distance to the surface, negative inside (exact for the
    /// primitive shapes); for a `field` body the level ½ − χ.
    pub fn distance(&self, x: [f64; 3]) -> f64 {
        let d = self.shape_distance(x);
        if self.invert { -d } else { d }
    }

    /// The signed distance of the shape, before `invert`.
    fn shape_distance(&self, x: [f64; 3]) -> f64 {
        match &self.kind {
            Kind::Cylinder { c, a, r2, half } => {
                let d = sub(x, *c);
                let t = dot(d, *a);
                let p = [d[0] - t * a[0], d[1] - t * a[1], d[2] - t * a[2]];
                let dr = dot(p, p).sqrt() - r2.sqrt();
                if half.is_infinite() {
                    return dr;
                }
                let dz = t.abs() - half;
                let (er, ez) = (dr.max(0.0), dz.max(0.0));
                (er * er + ez * ez).sqrt() + dr.max(dz).min(0.0)
            }
            Kind::Sphere { c, r2 } => {
                let d = sub(x, *c);
                dot(d, d).sqrt() - r2.sqrt()
            }
            Kind::Box { lo, hi } => {
                let mut q = [0.0; 3];
                for i in 0..3 {
                    let m = 0.5 * (lo[i] + hi[i]);
                    q[i] = (x[i] - m).abs() - 0.5 * (hi[i] - lo[i]);
                }
                let o = [q[0].max(0.0), q[1].max(0.0), q[2].max(0.0)];
                dot(o, o).sqrt() + q[0].max(q[1]).max(q[2]).min(0.0)
            }
            Kind::Field(v) => {
                let f = v.at(x, 0.0);
                if f.is_nan() {
                    0.5
                } else {
                    0.5 - f.clamp(0.0, 1.0)
                }
            }
            Kind::Stl(s) => s.surface.signed_distance(x),
            Kind::Plane { p, n } => dot(sub(x, *p), *n),
        }
    }

    /// The largest edge of the box around the part of the shape inside the
    /// box `lo`–`hi` (0: outside); a half-space or a `field` body: that of
    /// the box itself.
    pub fn extent(&self, lo: [f64; 3], hi: [f64; 3]) -> f64 {
        let (a, b) = match &self.kind {
            Kind::Sphere { c, r2 } => {
                let r = r2.sqrt();
                (c.map(|x| x - r), c.map(|x| x + r))
            }
            Kind::Box { lo, hi } => (*lo, *hi),
            Kind::Stl(s) => s.surface.bounding_box(),
            Kind::Cylinder { c, a, r2, half } => {
                let e: [f64; 3] = std::array::from_fn(|i| {
                    let along = if a[i] == 0.0 { 0.0 } else { a[i].abs() * half };
                    along + (r2 * (1.0 - a[i] * a[i]).max(0.0)).sqrt()
                });
                (sub(*c, e), add3(*c, e))
            }
            Kind::Field(_) | Kind::Plane { .. } => (lo, hi),
        };
        (0..3)
            .map(|i| b[i].min(hi[i]) - a[i].max(lo[i]))
            .fold(0.0, f64::max)
    }

    /// The point of the surface nearest to `x` and the unit normal there,
    /// out of the solid; `None` for a `field` body, which has a level and no
    /// distance.
    pub fn foot(&self, x: [f64; 3]) -> Option<foehncraft_mesh::layers::Foot> {
        let (point, n) = self.shape_foot(x)?;
        let normal = if self.invert { scale3(n, -1.0) } else { n };
        Some(foehncraft_mesh::layers::Foot { point, normal })
    }

    /// The nearest point of the shape's surface and its normal, before
    /// `invert`.
    fn shape_foot(&self, x: [f64; 3]) -> Option<([f64; 3], [f64; 3])> {
        // any unit vector across `a`
        let across = |a: [f64; 3]| {
            let e = if a[0].abs() < 0.6 {
                [1.0, 0.0, 0.0]
            } else {
                [0.0, 1.0, 0.0]
            };
            let v = cross(a, e);
            scale3(v, 1.0 / norm(v))
        };
        match &self.kind {
            Kind::Cylinder { c, a, r2, half } => {
                let d = sub(x, *c);
                let t = dot(d, *a);
                let p = sub(d, scale3(*a, t));
                let l = norm(p);
                let r = r2.sqrt();
                let e = if l > 0.0 {
                    scale3(p, 1.0 / l)
                } else {
                    across(*a)
                };
                let point = |t: f64, r: f64| add3(*c, add3(scale3(*a, t), scale3(e, r)));
                // the mantle, or a cap when that is nearer
                let (dr, dz) = (l - r, t.abs() - half);
                if dz <= 0.0 && dr >= dz {
                    Some((point(t, r), e))
                } else {
                    let end = half.copysign(t);
                    Some((point(end, l.min(r)), scale3(*a, 1f64.copysign(t))))
                }
            }
            Kind::Sphere { c, r2 } => {
                let d = sub(x, *c);
                let l = norm(d);
                let n = if l > 0.0 {
                    scale3(d, 1.0 / l)
                } else {
                    [1.0, 0.0, 0.0]
                };
                Some((add3(*c, scale3(n, r2.sqrt())), n))
            }
            Kind::Box { lo, hi } => {
                // the face whose plane `x` is farthest outside of, or
                // nearest to from the inside
                let mut best = (f64::NEG_INFINITY, 0, 0.0);
                for i in 0..3 {
                    for (d, s) in [(lo[i] - x[i], -1.0), (x[i] - hi[i], 1.0)] {
                        if d > best.0 {
                            best = (d, i, s);
                        }
                    }
                }
                let (_, i, s) = best;
                let mut q: [f64; 3] = std::array::from_fn(|k| x[k].clamp(lo[k], hi[k]));
                q[i] = if s > 0.0 { hi[i] } else { lo[i] };
                let mut n = [0.0; 3];
                n[i] = s;
                Some((q, n))
            }
            Kind::Plane { p, n } => {
                let d = dot(sub(x, *p), *n);
                Some((sub(x, scale3(*n, d)), *n))
            }
            Kind::Stl(s) => {
                let c = s.surface.bvh().closest(x)?;
                Some((c.point, c.normal))
            }
            Kind::Field(_) => None,
        }
    }

    /// The area of the body's surface inside the box `lo`–`hi`, where
    /// simple (as [`Self::exact_volume`]; a cylinder that spans the box:
    /// its mantle only).
    pub fn exact_area(&self, lo: [f64; 3], hi: [f64; 3]) -> Option<f64> {
        let inside = |p: [f64; 3]| (0..3).all(|i| p[i] >= lo[i] && p[i] <= hi[i]);
        match &self.kind {
            Kind::Sphere { c, r2 } => {
                let r = r2.sqrt();
                (inside(sub(*c, [r; 3])) && inside([c[0] + r, c[1] + r, c[2] + r]))
                    .then(|| 4.0 * std::f64::consts::PI * r2)
            }
            Kind::Box { lo: a, hi: b } => (inside(*a) && inside(*b)).then(|| {
                let e = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
                2.0 * (e[0] * e[1] + e[1] * e[2] + e[2] * e[0])
            }),
            Kind::Cylinder { c, a, r2, half } => {
                let i = (0..3).find(|&i| a[i].abs() == 1.0)?;
                let r = r2.sqrt();
                for j in (0..3).filter(|&j| j != i) {
                    if c[j] - r < lo[j] || c[j] + r > hi[j] {
                        return None;
                    }
                }
                if c[i] - half > lo[i] || c[i] + half < hi[i] {
                    return None;
                }
                Some(2.0 * std::f64::consts::PI * r * (hi[i] - lo[i]))
            }
            Kind::Field(_) | Kind::Plane { .. } => None,
            Kind::Stl(s) => {
                let (a, b) = s.surface.bounding_box();
                (s.clean && inside(a) && inside(b)).then_some(s.area)
            }
        }
    }

    /// True if `x` lies inside the body (the surface counts as inside; a
    /// `field` body where χ ≥ ½).
    #[inline]
    pub fn inside(&self, x: [f64; 3]) -> bool {
        if self.invert {
            // the surface counts as inside both ways
            return self.shape_distance(x) >= 0.0;
        }
        match &self.kind {
            Kind::Cylinder { c, a, r2, half } => {
                let d = sub(x, *c);
                let t = dot(d, *a);
                if t.abs() > *half {
                    return false;
                }
                let p = [d[0] - t * a[0], d[1] - t * a[1], d[2] - t * a[2]];
                dot(p, p) <= *r2
            }
            Kind::Sphere { c, r2 } => {
                let d = sub(x, *c);
                dot(d, d) <= *r2
            }
            Kind::Box { lo, hi } => (0..3).all(|i| x[i] >= lo[i] && x[i] <= hi[i]),
            Kind::Field(v) => v.at(x, 0.0) >= 0.5,
            Kind::Stl(s) => s.surface.inside(x),
            Kind::Plane { p, n } => dot(sub(x, *p), *n) <= 0.0,
        }
    }

    /// The exact volume of the body inside the box `lo`–`hi`, where it is
    /// simple to give: a sphere or box inside it, a cylinder along a
    /// coordinate axis that spans it or lies inside it. None otherwise.
    pub fn exact_volume(&self, lo: [f64; 3], hi: [f64; 3]) -> Option<f64> {
        let v = self.shape_volume(lo, hi)?;
        Some(if self.invert {
            (0..3).map(|i| hi[i] - lo[i]).product::<f64>() - v
        } else {
            v
        })
    }

    /// The volume of the shape inside the box, before `invert`.
    fn shape_volume(&self, lo: [f64; 3], hi: [f64; 3]) -> Option<f64> {
        let inside = |p: [f64; 3]| (0..3).all(|i| p[i] >= lo[i] && p[i] <= hi[i]);
        match &self.kind {
            Kind::Sphere { c, r2 } => {
                let r = r2.sqrt();
                (inside(sub(*c, [r; 3])) && inside([c[0] + r, c[1] + r, c[2] + r]))
                    .then_some(4.0 / 3.0 * std::f64::consts::PI * r * r * r)
            }
            Kind::Box { lo: a, hi: b } => {
                let v: f64 = (0..3)
                    .map(|i| (b[i].min(hi[i]) - a[i].max(lo[i])).max(0.0))
                    .product();
                Some(v)
            }
            Kind::Cylinder { c, a, r2, half } => {
                let i = (0..3).find(|&i| a[i].abs() == 1.0)?;
                let r = r2.sqrt();
                for j in (0..3).filter(|&j| j != i) {
                    if c[j] - r < lo[j] || c[j] + r > hi[j] {
                        return None;
                    }
                }
                let l = (c[i] + half).min(hi[i]) - (c[i] - half).max(lo[i]);
                Some(std::f64::consts::PI * r2 * l.max(0.0))
            }
            Kind::Field(_) | Kind::Plane { .. } => None,
            Kind::Stl(s) => {
                let (a, b) = s.surface.bounding_box();
                (s.clean && inside(a) && inside(b)).then_some(s.volume)
            }
        }
    }
}

/// The checked bodies of a case (its constants for the expressions of
/// `field` bodies).
pub fn bodies_of(case: &crate::case::FlowCase) -> Result<Vec<Body>> {
    bodies_with(&case.immersed, &case.env()?)
}

/// The checked bodies, expressions without case constants.
pub fn bodies(s: &ImmersedSection) -> Result<Vec<Body>> {
    bodies_with(s, &crate::expr::Env::default())
}

/// The checked bodies; `env` holds the constants of the expressions.
pub fn bodies_with(s: &ImmersedSection, env: &crate::expr::Env) -> Result<Vec<Body>> {
    let mut out: Vec<Body> = Vec::with_capacity(s.body.len());
    if s.body.is_empty() && s.topology.is_none() {
        return Err(bad(
            "immersed.body".into(),
            "[immersed] without a [[immersed.body]]".into(),
        ));
    }
    match s.permeability {
        Some(k) if k > 0.0 && k.is_finite() => {}
        None if s.is_cut() => {}
        _ => {
            return Err(bad(
                "immersed.permeability".into(),
                "[immersed] permeability must be given and > 0 (m²); the penalisation error \
                 depends on it, so there is no default (try 1e-4 h² for cell width h)"
                    .into(),
            ));
        }
    }
    if s.is_cut() {
        let f = s.cut.clone().unwrap_or_default().min_volume_fraction();
        if !(0.0..=0.9).contains(&f) {
            return Err(diag::err(
                Diagnostic::new(
                    diag::IMM_CUT,
                    format!("[immersed.cut] min_volume_fraction = {f}: give 0 to 0.9"),
                )
                .key("immersed.cut.min_volume_fraction"),
            ));
        }
    } else if s.cut.is_some() {
        return Err(bad(
            "immersed.cut".into(),
            "[immersed.cut] needs [immersed] method = \"cut\"".into(),
        ));
    }
    if s.is_layered() {
        // the keys; the cell width at the wall comes with the mesh, and the
        // height for `y_plus` with the run (here one that fits any stack)
        let mut l = s.layers.clone().unwrap_or_default();
        if l.y_plus.is_some() && l.first_height.is_none() {
            l.first_height = Some(1e-6 * l.total_thickness.unwrap_or(1.0).abs());
        }
        l.options(f64::NAN, 1.0)?;
        if let Some(b) = s.body.iter().find(|b| b.shape == Shape::Field) {
            return Err(diag::err(
                Diagnostic::new(
                    diag::IMM_LAYERS,
                    format!(
                        "the layered body `{}` is a field: the layers need the distance to the \
                         wall, which a level of an expression is not; export the surface \
                         (STL) and give it as shape = \"stl\", or use method = \"cut\"",
                        b.name
                    ),
                )
                .key("immersed.body.shape"),
            ));
        }
    } else if s.layers.is_some() {
        return Err(bad(
            "immersed.layers".into(),
            "[immersed.layers] needs [immersed] method = \"layered\"".into(),
        ));
    }
    if let Some(n) = s.samples
        && !(1..=16).contains(&n)
    {
        return Err(bad(
            "immersed.samples".into(),
            format!("[immersed] samples = {n}: give 1 to 16"),
        ));
    }
    for (i, b) in s.body.iter().enumerate() {
        let key = format!("immersed.body[{i}]");
        let mut findings = Vec::new();
        if b.shape != Shape::Surface
            && (b.file.is_some() || b.scale.is_some() || b.resolution.is_some())
        {
            return Err(bad(
                format!("{key}.file"),
                format!(
                    "immersed body {}: `file`, `scale` and `resolution` belong to shape = \"surface\"",
                    b.name
                ),
            ));
        }
        if out.iter().any(|o| o.name == b.name) {
            return Err(bad(key, format!("two immersed bodies named {}", b.name)));
        }
        let need = |v: Option<[f64; 3]>, k: &str| {
            v.ok_or_else(|| {
                bad(
                    format!("{key}.{k}"),
                    format!("immersed body {}: a {:?} needs `{k}`", b.name, b.shape),
                )
            })
        };
        let radius = || match b.radius {
            Some(r) if r > 0.0 && r.is_finite() => Ok(r),
            _ => Err(bad(
                format!("{key}.radius"),
                format!("immersed body {}: `radius` must be given and > 0", b.name),
            )),
        };
        let kind = match b.shape {
            Shape::Cylinder => {
                let c = need(b.centre, "centre")?;
                let r = radius()?;
                let a = b.axis.unwrap_or([0.0, 0.0, 1.0]);
                let n = dot(a, a).sqrt();
                if n.is_nan() || n == 0.0 {
                    return Err(bad(
                        format!("{key}.axis"),
                        format!("immersed body {}: the axis has zero length", b.name),
                    ));
                }
                let half = match b.length {
                    None => f64::INFINITY,
                    Some(l) if l > 0.0 && l.is_finite() => 0.5 * l,
                    Some(_) => {
                        return Err(bad(
                            format!("{key}.length"),
                            format!("immersed body {}: `length` must be > 0", b.name),
                        ));
                    }
                };
                Kind::Cylinder {
                    c,
                    a: [a[0] / n, a[1] / n, a[2] / n],
                    r2: r * r,
                    half,
                }
            }
            Shape::Sphere => {
                let c = need(b.centre, "centre")?;
                let r = radius()?;
                Kind::Sphere { c, r2: r * r }
            }
            Shape::Box => {
                let lo = need(b.lower, "lower")?;
                let hi = need(b.upper, "upper")?;
                if (0..3).any(|i| hi[i] <= lo[i]) {
                    return Err(bad(
                        format!("{key}.upper"),
                        format!("immersed body {}: `upper` must exceed `lower`", b.name),
                    ));
                }
                Kind::Box { lo, hi }
            }
            Shape::Field => {
                let f = b.fraction.as_ref().ok_or_else(|| {
                    bad(
                        format!("{key}.fraction"),
                        format!(
                            "immersed body {}: a field body needs `fraction`, the solid \
                             fraction as an expression of x, y, z",
                            b.name
                        ),
                    )
                })?;
                Kind::Field(crate::expr::value(
                    f,
                    env,
                    crate::expr::Vars::SPACE,
                    &format!("{key}.fraction"),
                )?)
            }
            Shape::Surface => {
                let (st, f) = stl_body(b, &key)?;
                findings = f;
                Kind::Stl(st)
            }
            Shape::Plane => {
                let p = need(b.centre, "centre")?;
                let n = need(b.normal, "normal")?;
                let l = dot(n, n).sqrt();
                if !(l > 0.0 && l.is_finite()) {
                    return Err(bad(
                        format!("{key}.normal"),
                        format!("immersed body {}: the normal has zero length", b.name),
                    ));
                }
                Kind::Plane {
                    p,
                    n: [n[0] / l, n[1] / l, n[2] / l],
                }
            }
        };
        let invert = b.invert.unwrap_or(false);
        if invert && !matches!(b.shape, Shape::Cylinder | Shape::Sphere | Shape::Box) {
            return Err(bad(
                format!("{key}.invert"),
                format!(
                    "immersed body {}: `invert` is for a cylinder, sphere or box (turn the \
                     normal of a plane; a surface is inverted in its file)",
                    b.name
                ),
            ));
        }
        let rotation = match b.omega {
            None => None,
            Some(w) => {
                if !w.is_finite() {
                    return Err(bad(
                        format!("{key}.omega"),
                        format!("immersed body {}: `omega` must be a number", b.name),
                    ));
                }
                if !s.is_cut() {
                    return Err(bad(
                        format!("{key}.omega"),
                        format!(
                            "immersed body {}: `omega` moves the wall of a cut body \
                             ([immersed] method = \"cut\")",
                            b.name
                        ),
                    ));
                }
                let (axis, origin) = match &kind {
                    Kind::Cylinder { c, a, .. } => (*a, *c),
                    _ => {
                        let a = b.axis.unwrap_or([0.0, 0.0, 1.0]);
                        let n = dot(a, a).sqrt();
                        if !(n > 0.0 && n.is_finite()) {
                            return Err(bad(
                                format!("{key}.axis"),
                                format!("immersed body {}: the axis has zero length", b.name),
                            ));
                        }
                        let o = match (&kind, b.centre) {
                            (_, Some(c)) => c,
                            (Kind::Box { lo, hi }, None) => {
                                std::array::from_fn(|i| 0.5 * (lo[i] + hi[i]))
                            }
                            _ => need(None, "centre")?,
                        };
                        ([a[0] / n, a[1] / n, a[2] / n], o)
                    }
                };
                Some(Rotation {
                    omega: w,
                    axis,
                    origin,
                })
            }
        };
        let patches = match (&b.patches, &kind) {
            (None, _) => None,
            (Some(p), Kind::Stl(st)) => {
                if !s.is_cut() {
                    return Err(bad(
                        format!("{key}.patches"),
                        format!(
                            "immersed body {}: surface patches are walls of a cut body \
                             ([immersed] method = \"cut\")",
                            b.name
                        ),
                    ));
                }
                let (tags, solids) = &*st.tags;
                let (names, of_tag): (Vec<String>, Vec<Option<u32>>) = match p {
                    Patches::Solids(PatchSource::Solids) => {
                        if solids.is_empty() {
                            return Err(bad(
                                format!("{key}.patches"),
                                format!(
                                    "immersed body {}: patches = \"solids\" needs a file with \
                                     names; a binary STL tags its triangles: give \
                                     patches = {{ <name> = <attribute> }}",
                                    b.name
                                ),
                            ));
                        }
                        // one patch per distinct solid name, in file order
                        let mut names: Vec<String> = Vec::new();
                        let mut of_solid = Vec::with_capacity(solids.len());
                        for (k, n) in solids.iter().enumerate() {
                            let n = if n.is_empty() {
                                format!("solid{}", k + 1)
                            } else {
                                n.replace(char::is_whitespace, "_")
                            };
                            let i = match names.iter().position(|m| *m == n) {
                                Some(i) => i,
                                None => {
                                    names.push(n);
                                    names.len() - 1
                                }
                            };
                            of_solid.push(Some(i as u32));
                        }
                        (names, of_solid)
                    }
                    Patches::Tags(t) => {
                        if !solids.is_empty() {
                            return Err(bad(
                                format!("{key}.patches"),
                                format!(
                                    "immersed body {}: attribute tags need a binary STL file \
                                     (this one has names: give patches = \"solids\")",
                                    b.name
                                ),
                            ));
                        }
                        let names: Vec<String> = t.keys().cloned().collect();
                        let top = t.values().copied().max().unwrap_or(0) as usize;
                        let mut of_tag = vec![None; top + 1];
                        for (i, v) in t.values().enumerate() {
                            if of_tag[*v as usize].is_some() {
                                return Err(bad(
                                    format!("{key}.patches"),
                                    format!(
                                        "immersed body {}: two patches with the attribute {v}",
                                        b.name
                                    ),
                                ));
                            }
                            of_tag[*v as usize] = Some(i as u32);
                        }
                        (names, of_tag)
                    }
                };
                for n in &names {
                    if n.is_empty()
                        || !n
                            .chars()
                            .all(|c| c.is_ascii_alphanumeric() || "_-".contains(c))
                    {
                        return Err(bad(
                            format!("{key}.patches"),
                            format!(
                                "immersed body {}: the patch name `{n}` must be letters, digits, \
                                 `_` or `-`",
                                b.name
                            ),
                        ));
                    }
                }
                let per_tri: Vec<Option<u32>> = tags
                    .iter()
                    .map(|&t| of_tag.get(t as usize).copied().flatten())
                    .collect();
                Some((names, per_tri))
            }
            (Some(_), _) => {
                return Err(bad(
                    format!("{key}.patches"),
                    format!(
                        "immersed body {}: `patches` belong to shape = \"surface\"",
                        b.name
                    ),
                ));
            }
        };
        out.push(Body {
            name: b.name.clone(),
            kind,
            invert,
            rotation,
            patches,
            findings,
        });
    }
    Ok(out)
}

/// Reads and checks the surface of a `surface` body (IMM001 is an error, the
/// other findings of the check are reported).
fn stl_body(
    b: &BodySection,
    key: &str,
) -> Result<(StlBody, Vec<foehncraft_mesh::surface::check::Finding>)> {
    let file = b.file.as_ref().ok_or_else(|| {
        bad(
            format!("{key}.file"),
            format!(
                "immersed body {}: a surface body needs `file` (STL, surface file of \
                 MurmelCraft or STEP)",
                b.name
            ),
        )
    })?;
    if b.scale.is_some_and(|s| !(s > 0.0 && s.is_finite())) {
        return Err(bad(
            format!("{key}.scale"),
            format!("immersed body {}: `scale` must be > 0", b.name),
        ));
    }
    // the case is checked and read several times per run: the surface,
    // its hierarchy and its check are kept for the same file and scale
    let meta = std::fs::metadata(file).ok();
    let id: StlKey = (
        file.clone(),
        b.scale.map(f64::to_bits),
        b.resolution.unwrap_or_default(),
        meta.as_ref().map_or(0, |m| m.len()),
        meta.and_then(|m| m.modified().ok()),
    );
    let cache = STL_CACHE.get_or_init(Default::default);
    if let Ok(c) = cache.lock()
        && let Some((_, hit)) = c.iter().find(|(k, _)| *k == id)
    {
        return Ok(hit.clone());
    }
    let loaded = file::read(file, b.scale, b.resolution.unwrap_or_default()).map_err(|e| {
        diag::err(
            Diagnostic::new(diag::CASE_FILE, format!("immersed body {}: {e}", b.name))
                .key(format!("{key}.file")),
        )
    })?;
    let origin = loaded.words();
    let t = loaded.into_metres();
    let surface = foehncraft_mesh::surface::Surface::new(&t.triangles);
    let report = foehncraft_mesh::surface::check(&surface);
    if let Some(f) = report
        .findings
        .iter()
        .find(|f| f.code == diag::IMM_SURFACE_EMPTY)
    {
        return Err(diag::err(
            Diagnostic::new(
                diag::IMM_SURFACE_EMPTY,
                format!("immersed body {}: {}", b.name, f.message),
            )
            .key(format!("{key}.file")),
        ));
    }
    let out = (
        StlBody {
            surface: std::sync::Arc::new(surface),
            tags: std::sync::Arc::new((t.tags, t.solids)),
            origin: origin.into(),
            clean: report.clean(),
            volume: report.volume,
            area: report.area,
        },
        report.findings,
    );
    if let Ok(mut c) = cache.lock() {
        if c.len() >= 8 {
            c.remove(0);
        }
        c.push((id, out.clone()));
    }
    Ok(out)
}

/// File, scale, resolution, length and modification time of a read surface.
type StlKey = (
    std::path::PathBuf,
    Option<u64>,
    Resolution,
    u64,
    Option<std::time::SystemTime>,
);

/// The STL bodies read in this process.
#[allow(clippy::type_complexity)]
static STL_CACHE: std::sync::OnceLock<
    std::sync::Mutex<
        Vec<(
            StlKey,
            (StlBody, Vec<foehncraft_mesh::surface::check::Finding>),
        )>,
    >,
> = std::sync::OnceLock::new();

/// The settings that do not go with a penalised body (IMM102).
pub fn check_case(case: &crate::case::FlowCase) -> Result<()> {
    if case.immersed.is_empty() {
        return Ok(());
    }
    bodies_of(case)?;
    crate::layer_height::check(case)?;
    if case.immersed.is_cut() {
        let what = if case.immersed.topology.is_some() {
            Some("a topology search (it runs on the penalised density field)")
        } else if !case.mrf.is_empty() || !case.sliding.is_empty() {
            Some("rotating zones")
        } else {
            None
        };
        return match what {
            Some(w) => Err(diag::err(
                Diagnostic::new(
                    diag::IMM_CUT_UNSUPPORTED,
                    format!(
                        "[immersed] method = \"{}\" with {w} is not available yet",
                        if case.immersed.is_layered() {
                            "layered"
                        } else {
                            "cut"
                        }
                    ),
                )
                .key("immersed.method"),
            )),
            None => Ok(()),
        };
    }
    if let Some(t) = &case.immersed.topology {
        t.check()?;
    }
    let what = if !case.turbulence.is_laminar() {
        Some(
            "a turbulence model (penalised walls are laminar and low-Re only; wall functions do \
             not fit a smeared wall)",
        )
    } else if case.energy.is_some() {
        Some("the energy equation (no penalised conjugate heat transfer)")
    } else if !case.scalars.is_empty() {
        Some("passive scalars")
    } else if case.gravity.is_some() {
        Some("gravity")
    } else if !case.regions.is_empty() {
        Some("regions")
    } else if !case.mrf.is_empty() || !case.sliding.is_empty() {
        Some("rotating zones")
    } else if crate::spray::parcels(case) {
        Some("sprays")
    } else if case.immersed.topology.is_some() && case.time.is_some() {
        Some("a transient run (the topology search is steady)")
    } else {
        None
    };
    match what {
        Some(w) => Err(diag::err(
            Diagnostic::new(
                diag::IMM_UNSUPPORTED,
                format!(
                    "[immersed] bodies with {w} are not available (L13 stage 1 is laminar, \
                     isothermal flow; sharp walls come with the cut cells of stage 2)"
                ),
            )
            .key("immersed"),
        )),
        None => Ok(()),
    }
}

/// The midpoint rule of `n³` points in collapsed coordinates of the unit
/// tetrahedron: barycentric-free maps (s, t, w) ∈ [0, 1]³ to
/// x = v0 + s (e1 + t (e2 + w e3)) with e1 = v1 − v0, e2 = v2 − v1,
/// e3 = v3 − v2, Jacobian ∝ s² t; returns the points as (s, st, stw) and
/// the normalised weights.
fn rule(n: usize) -> Vec<([f64; 3], f64)> {
    let mut out = Vec::with_capacity(n * n * n);
    let h = 1.0 / n as f64;
    let mut sum = 0.0;
    for i in 0..n {
        let s = (i as f64 + 0.5) * h;
        for j in 0..n {
            let t = (j as f64 + 0.5) * h;
            for k in 0..n {
                let w = (k as f64 + 0.5) * h;
                let wt = s * s * t;
                sum += wt;
                out.push(([s, s * t, s * t * w], wt));
            }
        }
    }
    for p in &mut out {
        p.1 /= sum;
    }
    out
}

/// The value of a field body where it is the same at all probes of cell `c`:
/// its nodes, its face centroids and the points `q` of each tetrahedron.
fn constant_in(
    body: &Body,
    q: &[([f64; 3], f64)],
    mesh: &Mesh,
    geo: &Geometry,
    c: usize,
) -> Option<f64> {
    let xc = geo.cell_centroid[c];
    let value = body.value(xc);
    let same = |x: [f64; 3]| body.value(x).to_bits() == value.to_bits();
    let all = mesh.cell_face_iter(c).all(|(f, _)| {
        let nodes = mesh.face(f);
        let xf = geo.face_centroid[f];
        let point = |i: usize| mesh.points[nodes[i % nodes.len()] as usize];
        same(xf)
            && (0..nodes.len()).all(|e| {
                let (p, r) = (point(e), point(e + 1));
                let (e1, e2, e3) = (sub(xf, xc), sub(p, xf), sub(r, p));
                same(p)
                    && q.iter().all(|(z, _)| {
                        same(std::array::from_fn(|i| {
                            xc[i] + z[0] * e1[i] + z[1] * e2[i] + z[2] * e3[i]
                        }))
                    })
            })
    });
    all.then_some(value)
}

/// The solid fraction χ of every local cell, one array per body: sampled
/// for the primitive and field bodies, exact for STL bodies (the inside
/// volume of the cut moments of stage 0 over the cell volume).
pub fn fractions(bodies: &[Body], samples: usize, mesh: &Mesh, geo: &Geometry) -> Vec<Vec<f64>> {
    let nc = mesh.n_cells;
    let q = rule(samples);
    let mut out = vec![vec![0.0; nc]; bodies.len()];
    let sampled: Vec<usize> = (0..bodies.len())
        .filter(|&b| bodies[b].surface().is_none())
        .collect();
    for (b, body) in bodies.iter().enumerate() {
        if let Some(s) = body.surface() {
            let m = s.cut_moments(mesh, geo);
            for (o, (&vi, &v)) in out[b]
                .iter_mut()
                .zip(m.cell_inside_volume.iter().zip(&geo.cell_volume))
            {
                *o = if v > 0.0 {
                    (vi / v).clamp(0.0, 1.0)
                } else {
                    0.0
                };
            }
        }
    }
    if sampled.is_empty() {
        return out;
    }
    // (thousands of evaluations of an expression per cell: on all threads,
    // and only where it changes)
    let probes = rule(2);
    let level: Vec<Vec<Option<f64>>> = sampled
        .iter()
        .map(|&b| match bodies[b].kind {
            Kind::Field(_) => (0..nc)
                .into_par_iter()
                .with_min_len(64)
                .map(|c| constant_in(&bodies[b], &probes, mesh, geo, c))
                .collect(),
            _ => Vec::new(),
        })
        .collect();
    // the one value of a field in a cell and its neighbours
    let settled = |level: &[Option<f64>], c: usize| {
        let v = level.get(c).copied().flatten()?;
        let same = mesh.cell_face_iter(c).all(|(f, _)| {
            let n = match mesh.neighbour.get(f) {
                Some(&n) if mesh.owner[f] as usize == c => n as usize,
                Some(_) => mesh.owner[f] as usize,
                None => c,
            };
            level.get(n).copied().flatten().map(f64::to_bits) == Some(v.to_bits())
        });
        same.then_some(v)
    };
    let per_cell = |c: usize| {
        let known: Vec<Option<f64>> = level.iter().map(|l| settled(l, c)).collect();
        let mut inside = vec![0.0; sampled.len()];
        let xc = geo.cell_centroid[c];
        let mut vol = 0.0;
        for (f, _) in mesh.cell_face_iter(c) {
            let nodes = mesh.face(f);
            let xf = geo.face_centroid[f];
            for e in 0..nodes.len() {
                let p = mesh.points[nodes[e] as usize];
                let r = mesh.points[nodes[(e + 1) % nodes.len()] as usize];
                // the tetrahedron (centroid, face centroid, p, r)
                let (e1, e2, e3) = (sub(xf, xc), sub(p, xf), sub(r, p));
                let v = dot(sub(xf, xc), cross(sub(p, xc), sub(r, xc))).abs() / 6.0;
                if v == 0.0 {
                    continue;
                }
                vol += v;
                for ((inside, &b), known) in inside.iter_mut().zip(&sampled).zip(&known) {
                    let body = &bodies[b];
                    let mut frac = 0.0;
                    if let Some(value) = known {
                        // (the sum below, to the bit)
                        for (_, w) in &q {
                            frac += w * value;
                        }
                        *inside += v * frac;
                        continue;
                    }
                    for (z, w) in &q {
                        let x = [
                            xc[0] + z[0] * e1[0] + z[1] * e2[0] + z[2] * e3[0],
                            xc[1] + z[0] * e1[1] + z[1] * e2[1] + z[2] * e3[1],
                            xc[2] + z[0] * e1[2] + z[1] * e2[2] + z[2] * e3[2],
                        ];
                        frac += w * body.value(x);
                    }
                    *inside += v * frac;
                }
            }
        }
        for i in &mut inside {
            *i = if vol > 0.0 {
                (*i / vol).clamp(0.0, 1.0)
            } else {
                0.0
            };
        }
        inside
    };
    let cells: Vec<Vec<f64>> = (0..nc)
        .into_par_iter()
        .with_min_len(64)
        .map(per_cell)
        .collect();
    for (c, inside) in cells.iter().enumerate() {
        for (&b, &v) in sampled.iter().zip(inside) {
            out[b][c] = v;
        }
    }
    out
}

/// The solid fraction of all bodies together (capped at 1).
pub fn total_fraction(per_body: &[Vec<f64>], nc: usize) -> Vec<f64> {
    (0..nc)
        .map(|c| per_body.iter().map(|b| b[c]).sum::<f64>().min(1.0))
        .collect()
}

/// The penalisation attached to a flow: the device buffer of the sink
/// s_P = μ χ_P V_P / K (kg/s) per cell.
#[derive(Debug, Clone)]
pub struct Attached {
    /// The sink on the device.
    pub sink: crate::device::Buf,
}

/// One body in the report: its solid volume and the force of the fluid on
/// it, Σ s_P u_P (N).
#[derive(Debug, Clone, Serialize)]
pub struct BodyForce {
    /// Name.
    pub name: String,
    /// Σ χ_P V_P (m³).
    pub solid_volume: f64,
    /// The exact volume inside the mesh's bounding box, where simple.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub exact_volume: Option<f64>,
    /// Cells with χ > 0.
    pub cells: usize,
    /// Force of the fluid on the body (N).
    pub force: [f64; 3],
}

/// The solid fraction χ of every local cell of the primitive and field
/// bodies (zero everywhere without bodies).
pub fn body_fraction(bs: &[Body], samples: usize, mesh: &Mesh, geo: &Geometry) -> Vec<f64> {
    if bs.is_empty() {
        return vec![0.0; mesh.n_cells];
    }
    total_fraction(&fractions(bs, samples, mesh, geo), mesh.n_cells)
}

/// Sets the penalisation of `case` on the flow (nothing without
/// `[immersed]`); returns the diagnostics (IMM103, IMM104) and the topology
/// search of `[immersed.topology]`, if any.
pub fn attach(
    fl: &mut crate::simplec::Flow,
    case: &crate::case::FlowCase,
    mesh: &Mesh,
    geo: &Geometry,
) -> Result<(Vec<Diagnostic>, Option<crate::topology::Search>)> {
    if case.immersed.is_empty() {
        return Ok((Vec::new(), None));
    }
    check_case(case)?;
    if case.immersed.is_cut() {
        // the bodies are walls of the cut mesh (`cut_mesh`)
        return Ok((Vec::new(), None));
    }
    let bs = bodies_of(case)?;
    let k = case.immersed.permeability.unwrap_or(f64::INFINITY);
    let mu = case.mu();
    let nc = mesh.n_cells;
    let per = fractions(&bs, case.immersed.samples(), mesh, geo);
    let chi = if bs.is_empty() {
        vec![0.0; nc]
    } else {
        total_fraction(&per, nc)
    };
    let mut notes = surface_notes(&bs);
    let (lo, hi) = mesh.bounding_box();
    for (b, x) in bs.iter().zip(&per) {
        let vol: f64 = x.iter().zip(&geo.cell_volume).map(|(a, v)| a * v).sum();
        let cells = x.iter().filter(|&&a| a > 0.0).count();
        let half = x.iter().any(|&a| a > 0.5);
        let exact = b.exact_volume(lo, hi);
        let mut line = format!(
            "immersed body {}: solid volume {vol:.6e} m³ in {cells} cells, μ/K = {:.3e} kg/(m³ s)",
            b.name,
            mu / k
        );
        if let Some(e) = exact {
            line.push_str(&format!(
                ", exact {e:.6e} m³ ({:+.2} %)",
                100.0 * (vol - e) / e.max(f64::MIN_POSITIVE)
            ));
        }
        notes.push(Diagnostic::new(diag::IMM_BODIES, line));
        let off = exact.is_some_and(|e| e > 0.0 && ((vol - e) / e).abs() > 0.05);
        if !half || off {
            notes.push(Diagnostic::new(
                diag::IMM_RESOLUTION,
                format!(
                    "immersed body {}: the mesh does not resolve it ({}); refine the mesh \
                     around it",
                    b.name,
                    if half {
                        "solid volume more than 5 % off the exact volume"
                    } else {
                        "no cell lies more than half inside it"
                    }
                ),
            ));
        }
    }
    let search = crate::topology::Search::new(case, mesh, geo, chi.clone())?;
    match &search {
        Some(t) => {
            notes.push(Diagnostic::new(
                diag::IMM_BODIES,
                format!(
                    "topology search: {} design cells, fluid fraction {}, μ/K = {:.3e} kg/(m³ s)",
                    t.cells.len(),
                    case.immersed
                        .topology
                        .as_ref()
                        .map_or(0.0, |s| s.fluid_fraction),
                    mu / k
                ),
            ));
            fl.set_immersed(&t.sink(geo))?;
            fl.set_immersed_fields(t.solid(), t.design_chi(nc));
        }
        None => {
            let sink: Vec<f64> = chi
                .iter()
                .zip(&geo.cell_volume)
                .map(|(x, v)| mu * x * v / k)
                .collect();
            fl.set_immersed(&sink)?;
            fl.set_immersed_fields(chi, Vec::new());
        }
    }
    Ok((notes, search))
}

/// Puts the current design of a topology search on the flow.
pub fn update_design(
    fl: &mut crate::simplec::Flow,
    t: &crate::topology::Search,
    geo: &Geometry,
) -> Result<()> {
    fl.set_immersed(&t.sink(geo))?;
    fl.set_immersed_fields(t.solid(), t.design_chi(geo.cell_volume.len()));
    Ok(())
}

/// The force of the fluid on every body, Σ s_P u_P, from the host velocity;
/// with a topology search the design is the last entry (`design`), with
/// χ from `phys`.
pub fn forces(
    case: &crate::case::FlowCase,
    mesh: &Mesh,
    geo: &Geometry,
    u: &foehncraft_fv::disc::Soa3,
    phys: &crate::simplec::Physics,
) -> Result<Vec<BodyForce>> {
    if case.immersed.is_empty() || case.immersed.is_cut() {
        // cut bodies are wall boundaries: their forces are in the boundaries
        return Ok(Vec::new());
    }
    let bs = bodies_of(case)?;
    let k = case.immersed.permeability.unwrap_or(f64::INFINITY);
    let mu = case.mu();
    let per = fractions(&bs, case.immersed.samples(), mesh, geo);
    let (lo, hi) = mesh.bounding_box();
    let one = |name: String, x: &[f64], exact: Option<f64>| {
        let mut f = [0.0; 3];
        let mut vol = 0.0;
        for (c, &a) in x.iter().enumerate() {
            if a == 0.0 {
                continue;
            }
            let v = geo.cell_volume[c];
            vol += a * v;
            let s = mu * a * v / k;
            let uc = u.get(c);
            for i in 0..3 {
                f[i] += s * uc[i];
            }
        }
        BodyForce {
            name,
            solid_volume: vol,
            exact_volume: exact,
            cells: x.iter().filter(|&&a| a > 0.0).count(),
            force: f,
        }
    };
    let mut out: Vec<BodyForce> = bs
        .iter()
        .zip(&per)
        .map(|(b, x)| one(b.name.clone(), x, b.exact_volume(lo, hi)))
        .collect();
    if case.immersed.topology.is_some()
        && let Some(f) = &phys.immersed_fields
        && !f.1.is_empty()
    {
        out.push(one("design".into(), &f.1, None));
    }
    Ok(out)
}

/// The bodies of a cut as one implicit function: φ is the smallest signed
/// distance (narrow band for STL bodies), the crossing point on an edge is
/// the nearest entry into any body the edge ends in (the exact crossing of
/// an STL body, the root of a primitive's own function; or linear), the
/// wall and face points are those of the nearest body (dual contouring on
/// the sharp edges of an STL body, the Newton projection or the bisector
/// root of a primitive).
struct CutBodies<'a> {
    bodies: &'a [Body],
    exact: bool,
    /// Step of the gradient of the projection (m).
    h: f64,
}

impl CutBodies<'_> {
    fn nearest(&self, x: [f64; 3]) -> usize {
        let mut best = (f64::INFINITY, 0);
        for (i, b) in self.bodies.iter().enumerate() {
            let d = match b.surface() {
                Some(s) => s.distance(x),
                None => b.distance(x).abs(),
            };
            if d < best.0 {
                best = (d, i);
            }
        }
        best.1
    }

    fn stl(&self, i: usize) -> Option<foehncraft_mesh::surface::SurfaceBody<'_>> {
        self.bodies[i]
            .surface()
            .map(|s| foehncraft_mesh::surface::SurfaceBody {
                surface: s,
                exact: self.exact,
                features: true,
            })
    }

    /// The unit outward normal of primitive body `b` at `x` (central
    /// differences of its distance).
    fn normal(&self, b: &Body, x: [f64; 3]) -> Option<[f64; 3]> {
        let mut g = [0.0; 3];
        for (k, gk) in g.iter_mut().enumerate() {
            let (mut a, mut c) = (x, x);
            a[k] += self.h;
            c[k] -= self.h;
            *gk = b.distance(a) - b.distance(c);
        }
        let n = norm(g);
        (n > 0.0 && n.is_finite()).then(|| [g[0] / n, g[1] / n, g[2] / n])
    }
}

impl foehncraft_mesh::cut::ImplicitBody for CutBodies<'_> {
    fn value(&self, x: [f64; 3]) -> f64 {
        self.bodies
            .iter()
            .map(|b| b.distance(x))
            .fold(f64::INFINITY, f64::min)
    }
    fn values(&self, points: &[[f64; 3]], reach: &[f64]) -> Vec<f64> {
        use rayon::prelude::*;
        let mut phi = vec![f64::INFINITY; points.len()];
        for (i, b) in self.bodies.iter().enumerate() {
            let v: Vec<f64> = match self.stl(i) {
                Some(s) => s.values(points, reach),
                None => points.par_iter().map(|&x| b.distance(x)).collect(),
            };
            for (p, x) in phi.iter_mut().zip(v) {
                *p = p.min(x);
            }
        }
        phi
    }
    fn edge_point(&self, a: [f64; 3], b: [f64; 3], fa: f64, fb: f64) -> [f64; 3] {
        let linear = || {
            let t = fa / (fa - fb);
            [
                a[0] + t * (b[0] - a[0]),
                a[1] + t * (b[1] - a[1]),
                a[2] + t * (b[2] - a[2]),
            ]
        };
        if !self.exact {
            return linear();
        }
        // the nearest entry along the edge into a body that holds `b`
        let mut best: Option<(f64, [f64; 3])> = None;
        for (i, body) in self.bodies.iter().enumerate() {
            let x = match body.surface() {
                Some(s) => {
                    if !s.inside(b) {
                        continue;
                    }
                    match s.first_crossing(a, b) {
                        Some(c) => c.point,
                        None => continue,
                    }
                }
                None => {
                    let (da, db) = (body.distance(a), body.distance(b));
                    if db > 0.0 || da <= 0.0 {
                        continue;
                    }
                    foehncraft_mesh::cut::edge_root(|x| body.distance(x), a, b, da, db)
                }
            };
            let t = norm(sub(x, a));
            if best.is_none_or(|(bt, _)| t < bt) {
                best = Some((t, x));
            }
            let _ = i;
        }
        match best {
            Some((_, x)) => x,
            None => foehncraft_mesh::cut::edge_root(|x| self.value(x), a, b, fa, fb),
        }
    }
    fn project(&self, x: [f64; 3]) -> Option<[f64; 3]> {
        let i = self.nearest(x);
        match self.stl(i) {
            Some(s) => s.project(x),
            None => {
                let b = &self.bodies[i];
                foehncraft_mesh::cut::project_newton(|y| b.distance(y), x, self.h)
            }
        }
    }
    fn wall_point(&self, ring: &[[f64; 3]], centre: [f64; 3]) -> Option<[f64; 3]> {
        let i = self.nearest(centre);
        match self.stl(i) {
            Some(s) => s.wall_point(ring, centre),
            None => {
                let b = &self.bodies[i];
                // a sharp edge of a box: the dual-contouring point
                let n: Vec<[f64; 3]> = ring
                    .iter()
                    .map(|&p| self.normal(b, p).unwrap_or([0.0; 3]))
                    .collect();
                if let Some(x) = foehncraft_mesh::cut::feature_point(ring, &n, centre) {
                    let r = ring
                        .iter()
                        .map(|&y| norm(sub(y, centre)))
                        .fold(0.0, f64::max);
                    if b.distance(x).abs() <= 1e-7 * r {
                        return Some(x);
                    }
                }
                self.project(centre)
            }
        }
    }
    fn face_point(&self, p: [f64; 3], q: [f64; 3], n: [f64; 3]) -> Option<[f64; 3]> {
        let i = self.nearest(scale3(add3(p, q), 0.5));
        match self.stl(i) {
            Some(s) => s.face_point(p, q, n),
            None => {
                let b = &self.bodies[i];
                foehncraft_mesh::cut::chord_point(|x| b.distance(x), |x| self.normal(b, x), p, q, n)
            }
        }
    }
    fn patch(&self, x: [f64; 3]) -> usize {
        self.nearest(x)
    }
}

impl foehncraft_mesh::layers::WallBody for CutBodies<'_> {
    fn closest(&self, x: [f64; 3]) -> Option<foehncraft_mesh::layers::Foot> {
        self.bodies[self.nearest(x)].foot(x)
    }
}

fn add3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn scale3(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

/// The solid region a cut body is kept as (L13 stage 2d, D229): the
/// `[regions.<name>] kind = "solid"` whose `zones` name the body.
pub fn solid_region_of<'a>(case: &'a crate::case::FlowCase, body: &str) -> Option<&'a str> {
    case.regions
        .iter()
        .find(|(_, r)| {
            r.kind == crate::materials::RegionKind::Solid && r.zones.iter().any(|z| z == body)
        })
        .map(|(n, _)| n.as_str())
}

/// The cut of `[immersed] method = "cut"` (L13 stage 2, D227): the mesh
/// with the bodies cut out, their surfaces as wall boundaries named after
/// the bodies, and the notes for the log (IMM203, IMM204). A body that is
/// a solid region keeps its inside as cells of a zone named by the body,
/// joined to the fluid cells by interior faces (stage 2d, D229); thin ones
/// are refused (IMM205).
///
/// `level` is that of a sweep over `[verification] levels`: the layers are
/// refined with the mesh.
pub fn cut_mesh(
    case: &crate::case::FlowCase,
    mesh: &Mesh,
    level: Option<u32>,
) -> Result<(Mesh, Vec<Diagnostic>)> {
    let bs = bodies_of(case)?;
    let solid: Vec<bool> = bs
        .iter()
        .map(|b| solid_region_of(case, &b.name).is_some())
        .collect();
    for (b, &s) in bs.iter().zip(&solid) {
        if s && case.energy.is_none() {
            return Err(diag::err(
                Diagnostic::new(
                    diag::IMM_CUT_UNSUPPORTED,
                    format!(
                        "the cut body `{}` is a solid region, which needs the energy equation \
                         ([energy])",
                        b.name
                    ),
                )
                .key("regions"),
            ));
        }
    }
    if case.immersed.is_layered() {
        let first = case.verification.levels.first();
        let finer = level.zip(first).map_or(0, |(l, f)| l as i32 - *f as i32);
        return layered_mesh(case, mesh, &bs, &solid, 0.5f64.powi(finer));
    }
    let sec = case.immersed.cut.clone().unwrap_or_default();
    let (lo, hi) = mesh.bounding_box();
    let diag_len = norm(sub(hi, lo));
    let body = CutBodies {
        bodies: &bs,
        exact: sec.edge_root.unwrap_or_default() == EdgeRoot::Exact,
        h: 1e-7 * diag_len.max(f64::MIN_POSITIVE),
    };
    let names: Vec<String> = bs.iter().map(|b| b.name.clone()).collect();
    let opt = foehncraft_mesh::cut::CutOptions {
        min_fraction: sec.min_volume_fraction(),
        wall_point: sec.wall_point.unwrap_or(true),
        face_point: sec.face_point(),
    };
    let c = foehncraft_mesh::cut::cut_both(mesh, &body, &names, &solid, &opt)
        .map_err(|e| diag::err(Diagnostic::new(diag::IMM_CUT, format!("cut cells: {e}"))))?;
    let r = &c.report;
    let mut notes = surface_notes(&bs);
    notes.push(Diagnostic::new(
        diag::IMM_CUT_REPORT,
        format!(
            "cut cells: {} of {} cells cut, {} removed, {} extra from split cells, {} merged \
             (min_volume_fraction {}), smallest kept fraction {:.3}, closure {:.1e}; {} cells",
            r.cells_cut,
            r.cells_in,
            r.cells_removed,
            r.cells_split,
            r.cells_merged,
            opt.min_fraction,
            r.min_fraction,
            r.max_closure,
            r.cells_out
        ),
    ));
    for (k, (b, a)) in bs.iter().zip(&r.wall_area).enumerate() {
        let mut line = if solid[k] {
            format!(
                "cut body {} (solid region {}): interface area {a:.6e} m²",
                b.name,
                solid_region_of(case, &b.name).unwrap_or_default()
            )
        } else {
            format!("cut body {}: wall area {a:.6e} m²", b.name)
        };
        if let Some(e) = b.exact_area(lo, hi) {
            line.push_str(&format!(
                ", exact {e:.6e} m² ({:+.3} %)",
                100.0 * (a - e) / e
            ));
        }
        if solid[k] {
            line.push_str(&format!(", solid volume {:.6e} m³", r.solid_volume[k]));
            if let Some(e) = b.exact_volume(lo, hi) {
                let v = r.solid_volume[k];
                line.push_str(&format!(
                    ", exact {e:.6e} m³ ({:+.3} %)",
                    100.0 * (v - e) / e
                ));
            }
        }
        notes.push(Diagnostic::new(diag::IMM_CUT_REPORT, line));
    }
    if solid.iter().any(|&s| s) {
        notes.push(Diagnostic::new(
            diag::IMM_CUT_REPORT,
            format!(
                "cut cells both ways: {} solid cells, {} small ones merged, smallest kept \
                 fraction {:.3}",
                r.solid_cells, r.solid_merged, r.solid_min_fraction
            ),
        ));
        thin_solids(
            &bs,
            &solid,
            &SolidCells {
                mesh: &c.mesh,
                fluid: &|k| k < c.n_fluid,
                covers: &c.covers,
                merge_failed: r.solid_merge_failed,
                layered: false,
            },
            mesh,
        )?;
    }
    if r.simplified > 0 {
        notes.push(Diagnostic::new(
            diag::IMM_CUT_REPORT,
            format!(
                "cut cells: {} cells cut with fewer wall and face points so that the \
                 discretisation takes their faces ({} rounds)",
                r.simplified, r.rounds
            ),
        ));
    }
    if r.shared_pairs > 0 {
        notes.push(Diagnostic::new(
            diag::IMM_CUT_REPORT,
            format!(
                "cut cells: {} merged cells share several faces with a neighbour (faces \
                 that do not lie in one plane are kept apart, not joined)",
                r.shared_pairs
            ),
        ));
    }
    if r.merge_failed > 0 || r.bad_faces > 0 {
        notes.push(Diagnostic::new(
            diag::IMM_CUT_QUALITY,
            format!(
                "cut cells: {} small cells could not be merged, {} faces with the normal \
                 against the centroid distance; refine the mesh near the body",
                r.merge_failed, r.bad_faces
            ),
        ));
    }
    let mut out = c.mesh;
    drop_gone(case, &bs, &mut out, &mut notes);
    split_patches(&bs, &solid, &mut out, &mut notes)?;
    Ok((out, notes))
}

/// Leaves out the boundaries of the input mesh that lie inside the bodies.
fn drop_gone(
    case: &crate::case::FlowCase,
    bs: &[Body],
    out: &mut Mesh,
    notes: &mut Vec<Diagnostic>,
) {
    // a boundary of the input mesh that lies inside the bodies is gone: it
    // needs no condition (the box around an inverted cylinder, stage 2e);
    // one the case gives a condition stays, empty
    let walls: Vec<&str> = bs.iter().map(|b| b.name.as_str()).collect();
    let keep = |p: &foehncraft_mesh::mesh::Boundary| {
        p.len > 0 || walls.contains(&p.name.as_str()) || case.boundary.contains_key(&p.name)
    };
    let gone: Vec<String> = out
        .boundaries
        .iter()
        .filter(|p| !keep(p))
        .map(|p| p.name.clone())
        .collect();
    if !gone.is_empty() {
        out.boundaries.retain(keep);
        notes.push(Diagnostic::new(
            diag::IMM_CUT_REPORT,
            format!(
                "cut cells: the boundaries {} lie inside the bodies and are left out",
                gone.join(", ")
            ),
        ));
    }
}

/// The mesh of `[immersed] method = "layered"` (L13 stage 3, D230 to D232):
/// the background cut a stack of layers away from the bodies and the layers
/// between ([`foehncraft_mesh::layers::cut_layered`]), the walls as
/// boundaries named after the bodies, with the notes for the log (IMM208,
/// IMM209). A mesh the discretisation would refuse is an error (IMM207).
fn layered_mesh(
    case: &crate::case::FlowCase,
    mesh: &Mesh,
    bs: &[Body],
    solid: &[bool],
    size: f64,
) -> Result<(Mesh, Vec<Diagnostic>)> {
    let (lo, hi) = mesh.bounding_box();
    let body = CutBodies {
        bodies: bs,
        exact: true,
        h: 1e-7 * norm(sub(hi, lo)).max(f64::MIN_POSITIVE),
    };
    let names: Vec<String> = bs.iter().map(|b| b.name.clone()).collect();
    let failed = |e: String| {
        diag::err(Diagnostic::new(
            diag::IMM_LAYERS,
            format!("boundary-fitted layers: {e}"),
        ))
    };
    let Some(h) = foehncraft_mesh::layers::cell_width(mesh, &body) else {
        return Err(failed(
            "no body surface crosses the mesh; check the position and the units of the bodies"
                .into(),
        ));
    };
    let mut sec = case.immersed.layers.clone().unwrap_or_default();
    // the mesh of a case whose run finds the height: with the first guess
    let guessed = crate::layer_height::wanted(case).filter(|_| sec.first_height.is_none());
    if let Some(y) = guessed {
        sec.first_height = Some(crate::layer_height::guess(case, y, bs, lo, hi).height);
    }
    let opt = sec.options(h, size)?;
    if opt.solid_count > 0 && !solid.iter().any(|&s| s) {
        return Err(bad(
            "immersed.layers.solid_first_height".into(),
            "[immersed.layers] solid_first_height and solid_count are for bodies kept as a solid \
             region, and no [regions] entry names a body"
                .into(),
        ));
    }
    let l = foehncraft_mesh::layers::cut_layered_both(mesh, &body, &names, solid, &opt)
        .map_err(failed)?;
    let r = &l.report;
    if r.bad_faces > 0 || r.bad_cells > 0 {
        return Err(failed(format!(
            "{} faces and {} cells the discretisation refuses are left after {} rounds; refine the \
             background mesh near the bodies ([immersed.refine]) or use method = \"cut\"",
            r.bad_faces, r.bad_cells, r.rounds
        )));
    }
    if let Some((b, _)) = bs.iter().zip(&r.wall_area).find(|(_, a)| **a <= 0.0) {
        return Err(failed(format!(
            "no wall of the body `{}` is left: it lies outside the mesh, or it is thinner than \
             the cells and no layers fit on it; refine the background mesh there \
             ([immersed.refine])",
            b.name
        )));
    }
    let mut notes = surface_notes(bs);
    if let Some(y) = guessed {
        notes.push(Diagnostic::new(
            diag::IMM_LAYERS_REPORT,
            format!(
                "boundary-fitted layers: the first height is a guess from the flat plate for \
                 y_plus = {y}; the run measures y⁺ and corrects it before it starts"
            ),
        ));
    }
    let last = opt.first_height * opt.growth.powi(opt.count as i32 - 1);
    let full = opt.thickness();
    notes.push(Diagnostic::new(
        diag::IMM_LAYERS_REPORT,
        format!(
            "boundary-fitted layers: {} layers from {:.3e} m (growth {:.3}), {full:.3e} m thick, \
             the outermost {last:.3e} m high next to background cells {h:.3e} m wide; {} columns, \
             {} layer cells on {} background cells, {} cells; first cell {:.3e} m high on average, \
             at least {:.3e} m; {:.1} % of the wall with layers, {:.1} % with the full stack; {} \
             columns end on an edge, {} faces split at an edge, {} small ones joined; closure \
             {:.1e}; {} rounds",
            opt.count,
            opt.first_height,
            opt.growth,
            r.columns,
            r.cells,
            l.n_background,
            l.mesh.n_cells,
            r.first_height.1,
            r.first_height.0,
            100.0 * r.covered,
            100.0 * r.full,
            r.wedges,
            r.split,
            r.joined,
            r.max_closure,
            r.rounds
        ),
    ));
    for (k, (b, a)) in bs.iter().zip(&r.wall_area).enumerate() {
        let mut line = if solid[k] {
            format!(
                "layered body {} (solid region {}): interface area {a:.6e} m²",
                b.name,
                solid_region_of(case, &b.name).unwrap_or_default()
            )
        } else {
            format!("layered body {}: wall area {a:.6e} m²", b.name)
        };
        if let Some(e) = b.exact_area(lo, hi) {
            line.push_str(&format!(
                ", exact {e:.6e} m² ({:+.3} %)",
                100.0 * (a - e) / e
            ));
        }
        if solid[k] {
            let v = r.solid_volume[k];
            line.push_str(&format!(", solid volume {v:.6e} m³"));
            if let Some(e) = b.exact_volume(lo, hi) {
                line.push_str(&format!(
                    ", exact {e:.6e} m³ ({:+.3} %)",
                    100.0 * (v - e) / e
                ));
            }
        }
        notes.push(Diagnostic::new(diag::IMM_LAYERS_REPORT, line));
    }
    if r.bent > 0.0 && case.solver.momentum.limiter == foehncraft_fv::solver::LimiterKind::None {
        notes.push(Diagnostic::new(
            diag::IMM_LAYERS_REPORT,
            format!(
                "boundary-fitted layers: the wall bends by more than half the height of the first \
                 cell between two columns on {:.1} % of the wall; if the run diverges there, set \
                 solver.momentum.limiter = \"venkatakrishnan\" or refine the background mesh",
                100.0 * r.bent
            ),
        ));
    }
    if full < 0.35 * h {
        notes.push(Diagnostic::new(
            diag::IMM_LAYERS_QUALITY,
            format!(
                "boundary-fitted layers: the stack ({full:.3e} m) is much thinner than the \
                 background cells ({h:.3e} m), so the cut cells still lie close to the wall; give \
                 more layers (at least about {:.1e} m) or refine the background near the bodies",
                0.5 * h
            ),
        ));
    }
    if r.covered < 0.98 {
        notes.push(Diagnostic::new(
            diag::IMM_LAYERS_QUALITY,
            format!(
                "boundary-fitted layers: {:.1} % of the wall has no layers (no room, or no valid \
                 column); it is cut as with method = \"cut\" there; refine the background mesh in \
                 the gaps, or give a thinner stack",
                100.0 * (1.0 - r.covered)
            ),
        ));
    }
    if solid.iter().any(|&s| s) {
        notes.push(Diagnostic::new(
            diag::IMM_LAYERS_REPORT,
            format!(
                "layered bodies kept as a solid: {} solid cells, {} small ones merged; {}",
                r.solid_cells,
                r.solid_merged,
                if opt.solid_count == 0 {
                    "every wall face of a layer is the face of a solid cell".to_string()
                } else {
                    format!(
                        "{} cells in {} layers inside from {:.3e} m at {:.1} % of their surface, \
                         {:.1} % with the full depth",
                        r.solid_layer_cells,
                        opt.solid_count,
                        opt.solid_first_height,
                        100.0 * r.solid_covered,
                        100.0 * r.solid_full
                    )
                }
            ),
        ));
        if opt.solid_count > 0 && r.solid_covered < 0.5 {
            notes.push(Diagnostic::new(
                diag::IMM_LAYERS_QUALITY,
                format!(
                    "the layers inside the solid bodies are left out at {:.0} % of their surface: \
                     the body is thin there, or its edges leave no room; make them thinner \
                     ([immersed.layers] solid_count, solid_first_height) or refine the background \
                     mesh",
                    100.0 * (1.0 - r.solid_covered)
                ),
            ));
        }
        thin_solids(
            bs,
            solid,
            &SolidCells {
                mesh: &l.mesh,
                fluid: &|c| l.solid[c].is_none(),
                covers: &l.covers,
                merge_failed: r.solid_merge_failed,
                layered: true,
            },
            mesh,
        )?;
    }
    let mut out = l.mesh;
    drop_gone(case, bs, &mut out, &mut notes);
    split_patches(bs, solid, &mut out, &mut notes)?;
    Ok((out, notes))
}

/// The walls that turn with their cut body (`omega`, L13 stage 2e): the
/// boundary names of the body and its patches with the rotation.
pub fn wall_rotations(
    case: &crate::case::FlowCase,
) -> Result<std::collections::BTreeMap<String, Rotation>> {
    let mut out = std::collections::BTreeMap::new();
    if !case.immersed.is_cut() || case.immersed.body.iter().all(|b| b.omega.is_none()) {
        return Ok(out);
    }
    for b in bodies_of(case)? {
        let Some(r) = b.rotation else { continue };
        if solid_region_of(case, &b.name).is_some() {
            return Err(diag::err(
                Diagnostic::new(
                    diag::IMM_CUT_UNSUPPORTED,
                    format!(
                        "the cut body `{}` is a solid region: a turning solid is rigid motion \
                         (stage 5), `omega` moves walls only",
                        b.name
                    ),
                )
                .key("immersed.body.omega"),
            ));
        }
        for n in wall_names(&b) {
            out.insert(n, r);
        }
    }
    Ok(out)
}

/// Gives the walls of turning cut bodies their velocity ω × (x − o) in the
/// compiled boundary values (L13 stage 2e); a wall of such a body with a
/// `velocity` of its own is refused.
pub fn moving_walls(case: &crate::case::FlowCase, c: &mut crate::bc::Compiled) -> Result<()> {
    for (name, r) in wall_rotations(case)? {
        let Some(crate::bc::BoundaryCondition::Wall { velocity, .. }) = case.boundary.get(&name)
        else {
            continue;
        };
        if velocity.iter().any(|v| v.number() != Some(0.0)) {
            return Err(bad(
                format!("boundary.{name}.velocity"),
                format!(
                    "the wall `{name}` turns with its body (`omega`): give its speed by \
                     `omega` or by `velocity`, not both"
                ),
            ));
        }
        let [ax, ay, az] = r.axis;
        let [ox, oy, oz] = r.origin;
        let w = r.omega;
        let e = |a: f64, u: &str, ou: f64, b: f64, v: &str, ov: f64| {
            crate::expr::Scalar::Expr(format!(
                "({w:?}) * (({a:?}) * ({u} - ({ou:?})) - ({b:?}) * ({v} - ({ov:?})))"
            ))
        };
        let v = [
            e(ay, "z", oz, az, "y", oy),
            e(az, "x", ox, ax, "z", oz),
            e(ax, "y", oy, ay, "x", ox),
        ];
        let vals = crate::expr::vector_value(
            &v,
            &case.env()?,
            crate::expr::Vars::SPACE,
            &format!("immersed.body.omega ({name})"),
        )?;
        c.entry(name).or_default().velocity = Some(vals);
    }
    Ok(())
}

/// The boundary of every name of a cut body's walls: the body itself and
/// its surface patches `<body>-<patch>` (L13 stage 2e).
pub fn wall_names(b: &Body) -> Vec<String> {
    let mut v = vec![b.name.clone()];
    if let Some((names, _)) = &b.patches {
        v.extend(names.iter().map(|n| format!("{}-{n}", b.name)));
    }
    v
}

/// Splits the wall boundary of every STL body with `patches` into one
/// boundary per patch (L13 stage 2e): a face takes the patch of the triangle
/// closest to its centroid.
fn split_patches(
    bs: &[Body],
    solid: &[bool],
    m: &mut Mesh,
    notes: &mut Vec<Diagnostic>,
) -> Result<()> {
    if !bs.iter().any(|b| b.patches.is_some()) {
        return Ok(());
    }
    let geo = Geometry::compute(m);
    for (b, &s) in bs.iter().zip(solid) {
        let (Some((names, per_tri)), Some(surf)) = (&b.patches, b.surface()) else {
            continue;
        };
        if s {
            return Err(diag::err(
                Diagnostic::new(
                    diag::IMM_CUT_UNSUPPORTED,
                    format!(
                        "the cut body `{}` is a solid region: its surface is the region \
                         interface, which has no patches",
                        b.name
                    ),
                )
                .key("immersed.body.patches"),
            ));
        }
        let Some(range) = m.boundary(&b.name).map(|p| p.range()) else {
            continue;
        };
        // part 0 is the body itself, part k + 1 patch k
        let part: Vec<usize> = range
            .clone()
            .map(|f| {
                surf.bvh()
                    .closest(geo.face_centroid[f])
                    .and_then(|c| per_tri.get(c.global_id as usize).copied().flatten())
                    .map_or(0, |k| k as usize + 1)
            })
            .collect();
        let all = wall_names(b);
        let mut line = format!("cut body {}: surface patches", b.name);
        for (k, n) in all.iter().enumerate() {
            let a: f64 = range
                .clone()
                .zip(&part)
                .filter(|(_, p)| **p == k)
                .map(|(f, _)| norm(geo.face_area[f]))
                .sum();
            let nf = part.iter().filter(|p| **p == k).count();
            if k > 0 || nf > 0 {
                line.push_str(&format!(", {n} {nf} faces {a:.6e} m²"));
            }
        }
        m.split_boundary(&b.name, &part, &all)
            .map_err(|e| diag::err(Diagnostic::new(diag::IMM_CUT, format!("cut cells: {e}"))))?;
        let _ = names;
        notes.push(Diagnostic::new(diag::IMM_CUT_REPORT, line));
    }
    Ok(())
}

/// The cells of a cut mesh as [`thin_solids`] sees them.
struct SolidCells<'a> {
    mesh: &'a Mesh,
    fluid: &'a dyn Fn(usize) -> bool,
    /// The input cells in every solid cell.
    covers: &'a [Vec<u32>],
    merge_failed: usize,
    /// Below layers: the cells were pressed together with the outer surface,
    /// so their number across the body counts, not its thickness.
    layered: bool,
}

/// The refusal of thin solids (L13 stage 2d, owner decision Q4): a body kept
/// as solid cells must be about two cells thick. Its depth is the largest
/// distance of a solid cell centroid to the surface, the cell width the
/// median over its cut cells of the uncut volume over the interface area
/// in the cell (the width across the surface, in 2D and 3D alike); the body
/// is refused when the depth is below one cell width (a slab thinner than
/// two cells, a pin thinner than two cells across) or when small solid
/// cells found no solid neighbour to merge into.
fn thin_solids(bs: &[Body], solid: &[bool], c: &SolidCells, input: &Mesh) -> Result<()> {
    let m = c.mesh;
    let geo = Geometry::compute(m);
    let geo0 = Geometry::compute(input);
    let thin = |name: &str, why: String| {
        Err(diag::err(
            Diagnostic::new(
                diag::IMM_THIN_SOLID,
                format!(
                    "the cut body `{name}` is too thin for a solid region on this mesh: {why}; \
                     refine the mesh in the body, or model it as a thin wall on a region \
                     interface ([interfaces.<name>] thin_wall, D189)"
                ),
            )
            .key("regions"),
        ))
    };
    if c.merge_failed > 0 {
        let name = bs
            .iter()
            .zip(solid)
            .find(|(_, s)| **s)
            .map_or("", |(b, _)| b.name.as_str());
        return thin(
            name,
            format!(
                "{} small solid cells found no solid neighbour to merge into",
                c.merge_failed
            ),
        );
    }
    for (b, _) in bs.iter().zip(solid).filter(|(_, s)| **s) {
        // a `field` body has a level, not a distance
        if matches!(b.kind, Kind::Field(_)) {
            continue;
        }
        let Some(z) = m.zones.iter().position(|z| *z == b.name) else {
            continue;
        };
        let cells: Vec<usize> = (0..m.n_cells)
            .filter(|&k| !(c.fluid)(k) && m.cell_zone[k] as usize == z)
            .collect();
        if cells.is_empty() {
            return thin(&b.name, "no node of the mesh lies inside it".into());
        }
        // the faces of a solid cell on the surface of the body
        let surface = |k: usize| {
            m.cell_face_iter(k).filter(move |&(f, _)| {
                f < m.n_interior_faces() && {
                    let o = if m.owner[f] as usize == k {
                        m.neighbour[f]
                    } else {
                        m.owner[f]
                    };
                    (c.fluid)(o as usize)
                }
            })
        };
        if c.layered {
            // the part of the surface whose cell reaches through to the
            // other side: its wall faces look in opposite directions
            let (mut all, mut through) = (0.0, 0.0);
            for &k in &cells {
                let (mut a, mut s) = (0.0, [0.0; 3]);
                for (f, nb) in surface(k) {
                    a += norm(geo.face_area[f]);
                    s = add3(s, scale3(geo.face_area[f], if nb { -1.0 } else { 1.0 }));
                }
                all += a;
                if norm(s) < 0.4 * a {
                    through += a;
                }
            }
            if through > 0.5 * all {
                return thin(
                    &b.name,
                    format!(
                        "at {:.0} % of its surface one solid cell reaches from side to side, so \
                         it is less than two cells thick; the solid cells come from the cut one \
                         stack of layers away from the surface",
                        100.0 * through / all
                    ),
                );
            }
            continue;
        }
        let depth = cells
            .iter()
            .map(|&k| -b.distance(geo.cell_centroid[k]))
            .fold(0.0f64, f64::max);
        let mut widths: Vec<f64> = Vec::new();
        for &k in &cells {
            let a: f64 = surface(k).map(|(f, _)| norm(geo.face_area[f])).sum();
            if a > 0.0 {
                let v: f64 = c.covers[k]
                    .iter()
                    .map(|&p| geo0.cell_volume[p as usize])
                    .sum();
                widths.push(v / a);
            }
        }
        if widths.is_empty() {
            continue;
        }
        widths.sort_by(f64::total_cmp);
        let h = widths[widths.len() / 2];
        if depth < h {
            return thin(
                &b.name,
                format!(
                    "its deepest solid cell lies {depth:.3e} m inside the surface, less than \
                     one cell width ({h:.3e} m), so it is less than about two cells thick"
                ),
            );
        }
    }
    Ok(())
}

/// The cut bodies whose whole surface is a wall, by the name of their
/// wall boundary: the exact first-cell distance of the wall functions and
/// the exact wall distance (L13 stage 2c, D229, D108).
#[derive(Debug, Clone)]
pub struct WallBodies {
    bodies: Vec<Body>,
    /// `[immersed.cut] wall_sample`.
    sample: bool,
    /// Wall boundary name → body.
    by_boundary: std::collections::BTreeMap<String, usize>,
}

impl WallBodies {
    /// The bodies of a cut case whose surfaces are walls (`None` without a
    /// cut or without such a body).
    pub fn of(case: &crate::case::FlowCase) -> Result<Option<Self>> {
        // (the layers give an ordinary body-fitted wall)
        if !case.immersed.is_cut() || case.immersed.is_layered() {
            return Ok(None);
        }
        let bodies = bodies_of(case)?;
        let mut by_boundary = std::collections::BTreeMap::new();
        for (i, b) in bodies.iter().enumerate() {
            // a `field` body has a level, not a distance: its wall faces
            // keep the distance to the face
            if matches!(b.kind, Kind::Field(_)) {
                continue;
            }
            if let Some(r) = solid_region_of(case, &b.name) {
                // a solid region: its surface is the interface wall of the
                // fluid view (stage 2d)
                by_boundary.insert(crate::cht::interface_name(r), i);
            } else {
                for n in wall_names(b) {
                    if matches!(
                        case.boundary.get(&n),
                        Some(crate::bc::BoundaryCondition::Wall { .. })
                    ) {
                        by_boundary.insert(n, i);
                    }
                }
            }
        }
        let sample = case
            .immersed
            .cut
            .as_ref()
            .is_none_or(CutSection::wall_sample);
        Ok((!by_boundary.is_empty()).then_some(Self {
            bodies,
            sample,
            by_boundary,
        }))
    }

    /// The wall functions of the cut walls sample the cell one layer out
    /// (`[immersed.cut] wall_sample`, default true).
    pub fn sample(&self) -> bool {
        self.sample
    }

    /// True if `boundary` is the wall of a cut body.
    pub fn is_body(&self, boundary: &str) -> bool {
        self.by_boundary.contains_key(boundary)
    }

    /// The exact distance of `x` to the surface of the body whose wall
    /// boundary is `boundary` (closest point, D108).
    pub fn distance_to(&self, boundary: &str, x: [f64; 3]) -> Option<f64> {
        let &i = self.by_boundary.get(boundary)?;
        Some(self.bodies[i].distance(x).abs())
    }

    /// The exact distance of every point to the nearest wall body.
    pub fn distance(&self, points: &[[f64; 3]]) -> Vec<f64> {
        use rayon::prelude::*;
        points
            .par_iter()
            .map(|&x| {
                self.by_boundary
                    .values()
                    .map(|&i| self.bodies[i].distance(x).abs())
                    .fold(f64::INFINITY, f64::min)
            })
            .collect()
    }
}

/// The momentum faces of the cut walls under a wall function (L13 stage
/// 2c): the wall shear stress of the wall function, ν_w = τ_w y_P/U_P, is
/// carried to the cut cell only when its wall faces take the exact y_P as
/// the distance, μ_w |S| (u_w − u_P)/y_P, and no non-orthogonal
/// correction: on the facets of a cut cell the correction k · ∇u_P picks up
/// the steep wall-normal gradient of the cell (its centroid does not lie
/// over the facet centroids) and moved the wall stress of single faces by
/// up to ±50 % on the tilted plate. Laminar flows and the low-Re
/// treatment keep the face gradient with its correction.
pub fn wall_function_faces(
    case: &crate::case::FlowCase,
    mesh: &Mesh,
    geo: &Geometry,
    disc: &mut foehncraft_fv::disc::Discretisation,
) -> Result<()> {
    let t = &case.turbulence;
    if t.is_laminar() || t.treatment() == crate::turbulence::WallTreatment::LowRe {
        return Ok(());
    }
    let Some(wb) = WallBodies::of(case)? else {
        return Ok(());
    };
    for p in &mesh.boundaries {
        if !wb.is_body(&p.name) {
            continue;
        }
        for f in p.range() {
            let c = mesh.owner[f] as usize;
            let Some(d) = wb.distance_to(&p.name, geo.cell_centroid[c]) else {
                continue;
            };
            let a = norm(geo.face_area[f]);
            let y = d.max(1e-3 * geo.cell_volume[c] / a);
            disc.dgeo[f] = a / y;
            disc.k.x[f] = 0.0;
            disc.k.y[f] = 0.0;
            disc.k.z[f] = 0.0;
        }
    }
    Ok(())
}

fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

/// What was read for every surface body (IMM010) and the findings of its
/// check (IMM002 to IMM009), for the log.
fn surface_notes(bs: &[Body]) -> Vec<Diagnostic> {
    let mut out = Vec::new();
    for b in bs {
        if let Kind::Stl(s) = &b.kind {
            let (lo, hi) = s.surface.bounding_box();
            let [x, y, z] = [0, 1, 2].map(|k| hi[k] - lo[k]);
            out.push(Diagnostic::new(
                diag::IMM_SURFACE_READ,
                format!(
                    "immersed body {}: {}; its box is {x:.4e} by {y:.4e} by {z:.4e} m",
                    b.name, s.origin
                ),
            ));
        }
        for f in &b.findings {
            out.push(Diagnostic::new(
                f.code,
                format!("immersed body {}: {}", b.name, f.message),
            ));
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cyl(r: f64) -> ImmersedSection {
        ImmersedSection {
            method: None,
            cut: None,
            permeability: Some(1e-8),
            samples: None,
            refine: None,
            layers: None,
            body: vec![BodySection {
                name: "c".into(),
                shape: Shape::Cylinder,
                centre: Some([0.5, 0.5, 0.0]),
                radius: Some(r),
                axis: None,
                normal: None,
                length: None,
                lower: None,
                upper: None,
                fraction: None,
                file: None,
                scale: None,
                resolution: None,
                invert: None,
                omega: None,
                patches: None,
            }],
            topology: None,
        }
    }

    #[test]
    fn rule_integrates_tetrahedron_moments() {
        // the mean of the collapsed coordinates over the unit tetrahedron
        // (0,0,0) (1,0,0) (1,1,0) (1,1,1): its centroid (3/4, 1/2, 1/4)
        for n in [2, 4, 8] {
            let q = rule(n);
            let m: [f64; 3] = std::array::from_fn(|i| q.iter().map(|(z, w)| z[i] * w).sum());
            let tol = 2.0 / (n * n) as f64;
            assert!((m[0] - 0.75).abs() < tol, "{n} {m:?}");
            assert!((m[1] - 0.5).abs() < tol, "{n} {m:?}");
            assert!((m[2] - 0.25).abs() < tol, "{n} {m:?}");
        }
    }

    #[test]
    fn checks_refuse_bad_bodies() {
        let mut s = cyl(0.1);
        assert!(bodies(&s).is_ok());
        s.permeability = None;
        assert!(bodies(&s).is_err());
        s.permeability = Some(1e-8);
        s.body[0].radius = Some(0.0);
        assert!(bodies(&s).is_err());
        s.body[0].radius = Some(0.1);
        s.body[0].axis = Some([0.0; 3]);
        assert!(bodies(&s).is_err());
        s.body[0].axis = None;
        s.body.push(s.body[0].clone());
        assert!(bodies(&s).is_err());
        s.body.clear();
        assert!(bodies(&s).is_err());
    }

    #[test]
    fn solid_volume_of_a_cylinder_converges() {
        // a 2D box mesh with an endless cylinder of radius 0.2: the solid
        // volume on the mesh against π r² (depth of the mesh)
        let spec: foehncraft_mesh::generate::BoxSpec = toml::from_str(
            "dimension = 2\nlower = [0.0, 0.0, 0.0]\nupper = [1.0, 1.0, 0.1]\ncells = [20, 20, 1]",
        )
        .expect("spec");
        let mesh = spec.generate().expect("mesh");
        let geo = Geometry::compute(&mesh);
        let s = cyl(0.2);
        let bs = bodies(&s).expect("bodies");
        let exact = bs[0]
            .exact_volume(mesh.bounding_box().0, mesh.bounding_box().1)
            .expect("exact");
        let mut errs = Vec::new();
        for n in [2, 4, 8] {
            let x = fractions(&bs, n, &mesh, &geo);
            let v: f64 = x[0].iter().zip(&geo.cell_volume).map(|(a, v)| a * v).sum();
            errs.push(((v - exact) / exact).abs());
            assert!(x[0].iter().all(|a| (0.0..=1.0).contains(a)));
        }
        assert!(errs[2] < 5e-3, "{errs:?}");
        assert!(errs[2] < errs[0], "{errs:?}");
    }

    /// The foot of a point on every shape: it lies on the surface at the
    /// distance of the point, and its normal points into the fluid.
    #[test]
    fn feet_lie_on_the_shapes() {
        let shape = |kind: Kind, invert: bool| Body {
            name: "b".into(),
            kind,
            invert,
            rotation: None,
            patches: None,
            findings: Vec::new(),
        };
        let a = {
            let v = [0.3, -0.5, 0.8];
            scale3(v, 1.0 / norm(v))
        };
        let (c, r2) = ([0.1, -0.05, 0.2], 0.09);
        let kinds = || {
            [
                Kind::Cylinder {
                    c,
                    a,
                    r2,
                    half: 0.4,
                },
                Kind::Sphere { c, r2 },
                Kind::Box {
                    lo: [-0.3, -0.2, -0.4],
                    hi: [0.2, 0.3, 0.1],
                },
                Kind::Plane { p: c, n: a },
            ]
        };
        // the extent inside a box: of the shape, and cut off by the box
        let e: Vec<f64> = kinds()
            .into_iter()
            .map(|k| shape(k, false).extent([-1.0; 3], [1.0, 0.35, 1.0]))
            .collect();
        let long = |i: usize| 0.8 * a[i].abs() + 0.6 * (1.0 - a[i] * a[i]).sqrt();
        for (e, w) in e.iter().zip([long(0).max(long(2)), 0.6, 0.5, 2.0]) {
            assert!((e - w).abs() < 1e-12, "{e} {w}");
        }
        // points of a Weyl sequence in a cube around the bodies
        let w = [0.819_172_513, 0.671_043_606, 0.549_700_477];
        for invert in [false, true] {
            for (k, kind) in kinds().into_iter().enumerate() {
                let b = shape(kind, invert);
                for i in 1..200 {
                    let x: [f64; 3] =
                        std::array::from_fn(|j| 2.0 * (w[j] * i as f64).fract() - 1.0);
                    let f = b.foot(x).expect("a foot");
                    let at = |s: f64| add3(f.point, scale3(f.normal, s));
                    assert!((norm(f.normal) - 1.0).abs() < 1e-12);
                    assert!(
                        b.distance(f.point).abs() < 1e-12,
                        "shape {k} at {x:?}: {f:?}"
                    );
                    let d = norm(sub(x, f.point));
                    assert!(
                        (d - b.distance(x).abs()).abs() < 1e-9,
                        "shape {k} at {x:?}: {f:?}"
                    );
                    // (at an edge the normal is that of one of its faces: a
                    // step to one side may stay on the other face)
                    let (up, down) = (b.distance(at(1e-3)), b.distance(at(-1e-3)));
                    assert!(up > -1e-12 && down < 1e-12 && up - down > 0.99e-3);
                }
            }
        }
    }

    /// `[immersed.layers]`: the heights of the case file, halved in a finer
    /// level, and the values that are refused with their key.
    #[test]
    fn layer_keys_become_a_stack() {
        let sec = |t: &str| toml::from_str::<LayersSection>(t).expect("section");
        let o = sec("first_height = 1e-3\ncount = 5")
            .options(0.01, 1.0)
            .expect("options");
        assert_eq!((o.first_height, o.count, o.growth), (1e-3, 5, 1.2));
        let half = sec("first_height = 1e-3\ncount = 5")
            .options(0.005, 0.5)
            .expect("options");
        assert!((half.thickness() - 0.5 * o.thickness()).abs() < 1e-15);
        let o = sec("first_height = 1e-3")
            .options(0.01, 1.0)
            .expect("options");
        let last = o.first_height * o.growth.powi(o.count as i32 - 1);
        assert!((0.004..0.006).contains(&last), "{last}");
        let o = sec("first_height = 1e-3\ntotal_thickness = 1e-2")
            .options(0.01, 1.0)
            .expect("options");
        assert!((o.thickness() - 1e-2).abs() < 1e-9, "{}", o.thickness());
        for (text, key) in [
            ("count = 5", "first_height"),
            ("first_height = -1.0", "first_height"),
            ("first_height = 1e-3\ngrowth = 0.9", "growth"),
            ("first_height = 1e-3\ncount = 0", "count"),
            (
                "first_height = 1e-3\ncount = 4\ntotal_thickness = 1e-2",
                "count",
            ),
            (
                "first_height = 1e-3\ntotal_thickness = 1e-4",
                "total_thickness",
            ),
            ("first_height = 1e-3\ncore_cells = -1.0", "core_cells"),
            ("first_height = 1e-3\nmin_thickness = 1.0", "min_thickness"),
        ] {
            let e = sec(text).options(0.01, 1.0).expect_err(text);
            assert!(format!("{e:#}").contains(key), "{text}: {e:#}");
        }
    }

    /// A turbulent case on layers takes a momentum limiter and says so; one
    /// that sets its own, a laminar one, one with the remediation off and one
    /// that is cut keep theirs.
    #[test]
    fn turbulent_layers_take_a_limiter() {
        use foehncraft_fv::solver::LimiterKind;
        let base = "[mesh.generate]\ntype = \"hex\"\ncells = [4, 4, 1]\n\
                    [fluid]\ndensity = 1.0\nviscosity = 1e-3\n\
                    [turbulence]\nmodel = \"k-omega-sst\"\n\
                    [immersed]\nmethod = \"layered\"\n[immersed.layers]\nfirst_height = 1e-3\n\
                    [[immersed.body]]\nname = \"b\"\nshape = \"cylinder\"\ncentre = [0.5, 0.5, 0.0]\n\
                    radius = 0.2\n";
        let limiter = |t: &str| {
            let c = crate::case::FlowCase::from_toml(t, std::path::Path::new(".")).expect("case");
            let said = c
                .notes
                .iter()
                .any(|n| n.contains("solver.momentum.limiter"));
            (c.solver.momentum.limiter, said)
        };
        assert_eq!(limiter(base), (LimiterKind::Venkatakrishnan, true));
        for other in [
            base.replace("[turbulence]\nmodel = \"k-omega-sst\"\n", ""),
            format!("{base}[solver]\nremediation = \"off\"\n"),
            base.replace(
                "\"layered\"\n[immersed.layers]\nfirst_height = 1e-3",
                "\"cut\"",
            ),
        ] {
            assert_eq!(limiter(&other), (LimiterKind::None, false), "{other}");
        }
        let own = format!("{base}[solver.momentum]\nlimiter = \"barth-jespersen\"\n");
        assert_eq!(limiter(&own), (LimiterKind::BarthJespersen, false));
    }

    /// Cells where a field is constant skip the dense sampling: the
    /// fractions have the bits of the sampling of every cell, and few cells
    /// are sampled.
    #[test]
    fn a_field_is_sampled_only_where_it_changes() {
        let spec: foehncraft_mesh::generate::BoxSpec =
            toml::from_str("upper = [1.0, 1.0, 1.0]\ncells = [12, 12, 12]").expect("spec");
        let mesh = spec.generate().expect("mesh");
        let geo = Geometry::compute(&mesh);
        let mut s = cyl(0.2);
        s.body[0].shape = Shape::Field;
        s.body[0].centre = None;
        s.body[0].radius = None;
        s.body[0].fraction = Some(crate::expr::Scalar::Expr(
            "min(1, max(0, 0.5 + 200*(z - 0.5 - 0.06*cos(9*x + 5*y))))".into(),
        ));
        let bs = bodies(&s).expect("bodies");
        let x = fractions(&bs, 6, &mesh, &geo);
        let q = rule(6);
        for (c, x) in x[0].iter().enumerate() {
            let xc = geo.cell_centroid[c];
            let (mut inside, mut vol) = (0.0, 0.0);
            for (f, _) in mesh.cell_face_iter(c) {
                let (nodes, xf) = (mesh.face(f), geo.face_centroid[f]);
                for e in 0..nodes.len() {
                    let p = mesh.points[nodes[e] as usize];
                    let r = mesh.points[nodes[(e + 1) % nodes.len()] as usize];
                    let (e1, e2, e3) = (sub(xf, xc), sub(p, xf), sub(r, p));
                    let v = dot(sub(xf, xc), cross(sub(p, xc), sub(r, xc))).abs() / 6.0;
                    vol += v;
                    let mut frac = 0.0;
                    for (z, w) in &q {
                        frac += w * bs[0].value(std::array::from_fn(|i| {
                            xc[i] + z[0] * e1[i] + z[1] * e2[i] + z[2] * e3[i]
                        }));
                    }
                    inside += v * frac;
                }
            }
            let all = (inside / vol).clamp(0.0, 1.0);
            assert_eq!(x.to_bits(), all.to_bits(), "cell {c}: {x} and {all}");
        }
        let probes = rule(2);
        let constant = (0..mesh.n_cells)
            .filter(|&c| constant_in(&bs[0], &probes, &mesh, &geo, c).is_some())
            .count();
        assert!(constant > mesh.n_cells / 2, "{constant}");
    }
}
