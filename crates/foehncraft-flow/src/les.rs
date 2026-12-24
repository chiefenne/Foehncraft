//! Large-eddy simulation with an equation-free subgrid model (step 37,
//! LES0b and LES1, D481 and D487): `[les]`.
//!
//! ```toml
//! [les]
//! model = "sigma"          # sigma (default) | wale | vreman | amd | smagorinsky | none
//! constant = 1.35          # optional: the published value of the model
//! filter_width = "cube-root"   # cube-root (default) | max-extent | face-distance
//!
//! [les.dynamic]            # optional: the dynamic procedure (step 37, item 7)
//! averaging = "lagrangian" # lagrangian (default) | volume | planes | local
//! homogeneous = ["x", "z"] # planes: the directions averaged over
//! filter_ratio = 2.0       # optional Δ̂/Δ; default from the stencil's second moment
//! max_coefficient = 1.0    # optional upper clip of C (default none)
//! ```
//!
//! Every outer iteration, after the gradients and before the momentum
//! rows, the subgrid viscosity ν_sgs of each cell is computed from the
//! resolved velocity gradient and the filter width Δ (kernels
//! [`foehncraft_kernels::turb::sgs`], in the device entries `sgs_cells`
//! and `sgs_faces` since LES6), interpolated to the interior faces and
//! added to the laminar face viscosity of the momentum rows:
//! μ_f = μ_f,lam + ρ_f ν_sgs,f. On ranks the halo cells take the ν_sgs of
//! their owners, so the face values are those of one rank; the output
//! fields come to the host with every host copy of the fields
//! ([`refresh_fields`]). Boundary faces keep the laminar viscosity
//! (the models vanish at walls, ν ∝ y³ for σ and WALE). The transposed
//! part of the stress is on, as with a turbulence model.
//!
//! The filter widths per cell, from the face-normal distances
//! δ_f = |S_f|/(d_f·n_f) between the cell centroids of each face (twice the
//! centroid-to-face distance on a boundary face):
//!
//! - `cube-root`: Δ = V^{1/3} (Deardorff);
//! - `max-extent`: Δ = max_f δ_f, the largest extent of the cell (the
//!   choice of detached-eddy simulation for anisotropic cells);
//! - `face-distance`: Δ = (Σ_f |S_f| δ_f²/Σ_f |S_f|)^{1/2}, the
//!   area-weighted rms of the face distances: h on a cube, between the
//!   two others on stretched cells.
//!
//! `model = "none"` runs without a model (implicit LES: the numerics alone
//! dissipate), with the same fields and ledger rows.
//!
//! The kinetic-energy ledger (`balance.csv`, `result.json`) gets the
//! column `subgrid_dissipation`: the part of the viscous dissipation of
//! the discrete viscous operator that the subgrid viscosity makes.
//!
//! `[les.dynamic]` computes the coefficient C of ν = C Δ² 𝒟(g) of the
//! model in every outer iteration from the resolved field (Germano et al.
//! 1991, Lilly 1992; kernels [`foehncraft_kernels::turb::sgs_dynamic`]):
//! the test filter is the volume mean over each cell and its face
//! neighbours, Δ̂² = Δ² + 4 m with m the second moment of that stencil
//! (α = Δ̂/Δ ≈ 2.1 on hexahedra), and C = ⟨L:M⟩/⟨M:M⟩ clipped to
//! [0, `max_coefficient`] with ⟨·⟩
//!
//! - `lagrangian`: along the path lines (Meneveau, Lund & Cabot 1996), the
//!   averages of the last step carried by one implicit upwind sweep and
//!   relaxed over T = 1.5 Δ (I_LM I_MM)^{−1/8}; the first step starts from
//!   the static constant; for any mesh and flow;
//! - `volume`: one C for the whole fluid (homogeneous turbulence);
//! - `planes`: over the cells that share their coordinates in the
//!   directions not in `homogeneous` (a channel: `["x", "z"]`, the
//!   planes y = const of Germano et al.);
//! - `local`: over the test-filter stencil of each cell.
//!
//! The sums of `volume` and `planes` are exact, so ranks give the bits of
//! one rank. The field `sgs_dynamic_coefficient` is C per cell.

use crate::case::FlowCase;
use crate::diag::{self, Diagnostic};
use anyhow::Result;
use foehncraft_fv::disc::Discretisation;
use foehncraft_kernels::turb::sgs;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::sync::Arc;

/// The subgrid model.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum SgsModel {
    /// σ (Nicoud et al. 2011), C = 1.35.
    #[default]
    Sigma,
    /// WALE (Nicoud & Ducros 1999), C = 0.325.
    Wale,
    /// Vreman (2004), c = 0.07.
    Vreman,
    /// Anisotropic minimum dissipation (Rozema et al. 2015), C = 0.3.
    Amd,
    /// Smagorinsky, C = 0.17 (the classic model of the dynamic procedure).
    Smagorinsky,
    /// A transport equation of the subgrid kinetic energy k, ν = C_k Δ √k
    /// with C_k = 0.094 (Yoshizawa & Horiuti 1985; step 38, LM3).
    KEquation,
    /// No model (implicit LES).
    None,
}

impl SgsModel {
    fn kernel(self) -> Option<u32> {
        match self {
            Self::Sigma => Some(sgs::SIGMA),
            Self::Wale => Some(sgs::WALE),
            Self::Vreman => Some(sgs::VREMAN),
            Self::Amd => Some(sgs::AMD),
            Self::Smagorinsky => Some(sgs::SMAGORINSKY),
            Self::KEquation | Self::None => None,
        }
    }

    /// The name in the case file.
    pub fn name(self) -> &'static str {
        match self {
            Self::Sigma => "sigma",
            Self::Wale => "wale",
            Self::Vreman => "vreman",
            Self::Amd => "amd",
            Self::Smagorinsky => "smagorinsky",
            Self::KEquation => "k-equation",
            Self::None => "none",
        }
    }
}

/// The filter width Δ per cell.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum FilterWidth {
    /// V^{1/3}.
    #[default]
    CubeRoot,
    /// The largest face-normal distance of the cell.
    MaxExtent,
    /// The area-weighted rms of the face-normal distances.
    FaceDistance,
}

/// `[les]`: large-eddy simulation with an equation-free subgrid model.
#[derive(Debug, Clone, Default, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct LesSection {
    /// The subgrid model: `sigma` (default), `wale`, `vreman`, `amd`,
    /// `smagorinsky`, `k-equation` (one transport equation, step 38) or
    /// `none` (implicit LES).
    #[serde(default)]
    pub model: SgsModel,
    /// The model constant (default: the published value: σ 1.35, WALE
    /// 0.325, Vreman 0.07, AMD 0.3, Smagorinsky 0.17, C_k of `k-equation`
    /// 0.094).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub constant: Option<f64>,
    /// The filter width: `cube-root` (default), `max-extent` or
    /// `face-distance`.
    #[serde(default)]
    pub filter_width: FilterWidth,
    /// The equilibrium wall model of wall-modelled LES (LES5):
    /// `[les.wall_model]`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wall_model: Option<crate::les_wall::WallModelSection>,
    /// The dynamic procedure of the model's coefficient (step 37, item 7):
    /// `[les.dynamic]`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dynamic: Option<DynamicSection>,
    /// The settings of `model = "k-equation"` (step 38, LM3):
    /// `[les.k_equation]`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub k_equation: Option<crate::les_interface::KEquationSection>,
    /// The subgrid terms of an interface with `[vof]` (step 38, LM3):
    /// `[les.interface]`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub interface: Option<crate::les_interface::InterfaceSection>,
}

/// How the dynamic procedure averages L:M and M:M.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum DynamicAveraging {
    /// Along the path lines (Meneveau, Lund & Cabot 1996).
    #[default]
    Lagrangian,
    /// Over the whole fluid.
    Volume,
    /// Over the planes of the homogeneous directions.
    Planes,
    /// Over the test-filter stencil of each cell.
    Local,
}

/// `[les.dynamic]`: the dynamic procedure of the subgrid model.
#[derive(Debug, Clone, Default, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct DynamicSection {
    /// `lagrangian` (default), `volume`, `planes` or `local`.
    #[serde(default)]
    pub averaging: DynamicAveraging,
    /// The directions that `planes` averages over (`["x", "z"]` for a
    /// channel along x with walls at y = const).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub homogeneous: Vec<crate::homogeneous::Axis>,
    /// Δ̂/Δ of the test filter (> 1); default: per cell from the second
    /// moment of the stencil (about 2.1 on hexahedra).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub filter_ratio: Option<f64>,
    /// The upper clip of the coefficient C (default: none).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_coefficient: Option<f64>,
    /// θ of the Lagrangian time scale T = θ Δ (I_LM I_MM)^{−1/8} (1.5,
    /// Meneveau, Lund & Cabot 1996).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lagrangian_theta: Option<f64>,
}

fn bad(key: &str, msg: impl Into<String>) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::LES_INPUT, msg).key(key))
}

/// What `[les]` refuses (LES001), if anything.
fn refused(case: &FlowCase) -> Option<&'static str> {
    if case.time.is_none() {
        return Some("a steady case (large-eddy simulation is transient)");
    }
    if !case.turbulence.is_laminar() {
        return Some("a turbulence model (`[turbulence]`; hybrid RANS-LES comes in stage LES3)");
    }
    if !case.regions.is_empty() {
        return Some("regions (conjugate heat transfer, several fluids, porous regions)");
    }
    if !case.two_fluid.is_empty() {
        return Some("the two-fluid model ([two_fluid])");
    }
    if let Some(what) = crate::les_interface::refused(case) {
        return Some(what);
    }
    if crate::compressible::wanted(case) {
        return Some("the all-speed form");
    }
    if case.species.is_some() {
        return Some("species (their subgrid flux comes in a later stage)");
    }
    None
}

/// Checks `[les]` of a flow case without its mesh.
pub fn validate(case: &FlowCase) -> Result<()> {
    if case.turbulence.hybrid.is_some() && case.time.is_none() {
        return Err(bad(
            "turbulence.hybrid",
            "[turbulence.hybrid] (hybrid RANS-LES) needs a transient case",
        ));
    }
    let Some(c) = &case.les else {
        return Ok(());
    };
    if let Some(what) = refused(case) {
        return Err(bad("les", format!("[les] does not work with {what} yet")));
    }
    if let Some(v) = c.constant {
        if !(v > 0.0 && v.is_finite()) {
            return Err(bad("les.constant", "must be a number > 0"));
        }
        if c.model == SgsModel::None {
            return Err(bad(
                "les.constant",
                "model = \"none\" has no constant: leave it out",
            ));
        }
    }
    if let Some(dy) = &c.dynamic {
        if c.model == SgsModel::None {
            return Err(bad(
                "les.dynamic",
                "the dynamic procedure needs a model (model = \"none\" has no coefficient)",
            ));
        }
        if let Some(r) = dy.filter_ratio
            && !(r > 1.0 && r.is_finite())
        {
            return Err(bad("les.dynamic.filter_ratio", "must be a number > 1"));
        }
        if let Some(v) = dy.max_coefficient
            && !(v.is_finite() && v > 0.0)
        {
            return Err(bad("les.dynamic.max_coefficient", "must be a number > 0"));
        }
        if let Some(v) = dy.lagrangian_theta
            && !(v > 0.0 && v.is_finite())
        {
            return Err(bad("les.dynamic.lagrangian_theta", "must be a number > 0"));
        }
        let planes = dy.averaging == DynamicAveraging::Planes;
        if planes && dy.homogeneous.is_empty() {
            return Err(bad(
                "les.dynamic.homogeneous",
                "averaging = \"planes\" needs the homogeneous directions, e.g. [\"x\", \"z\"]",
            ));
        }
        if !planes && !dy.homogeneous.is_empty() {
            return Err(bad(
                "les.dynamic.homogeneous",
                "only averaging = \"planes\" takes homogeneous directions",
            ));
        }
        let mut h = dy.homogeneous.clone();
        h.sort();
        h.dedup();
        if h.len() != dy.homogeneous.len() || h.len() > 2 {
            return Err(bad(
                "les.dynamic.homogeneous",
                "one or two different directions (three: use averaging = \"volume\")",
            ));
        }
    }
    crate::les_interface::validate(case)?;
    if let Some(w) = &c.wall_model {
        if case.run.ranks.iter().any(|&r| r > 1) {
            return Err(bad(
                "les.wall_model",
                "the check of [run] ranks does not apply the wall model on several ranks; run \
                 the case on ranks with [run] rank_count (foehn flow --ranks N)",
            ));
        }
        crate::les_wall::validate(case, w)?;
    }
    Ok(())
}

/// The filter width Δ of every cell of `d`.
pub fn filter_width(d: &Discretisation, kind: FilterWidth) -> Vec<f64> {
    let nc = d.n_cells;
    if kind == FilterWidth::CubeRoot {
        return d.cell_volume[..nc].iter().map(|v| v.cbrt()).collect();
    }
    let mut out = vec![0.0; nc];
    for (c, o) in out.iter_mut().enumerate() {
        let (a, b) = (d.cell_ptr[c] as usize, d.cell_ptr[c + 1] as usize);
        let (mut mx, mut sa, mut sad) = (0.0f64, 0.0, 0.0);
        for &fc in &d.cell_faces[a..b] {
            let fc = foehncraft_kernels::unpack_face(fc).0;
            let s = d.face_area.get(fc);
            let area = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt();
            if d.dgeo[fc] <= 0.0 || area <= 0.0 {
                continue;
            }
            let mut delta = area / d.dgeo[fc];
            if fc >= d.n_interior {
                delta *= 2.0;
            }
            mx = mx.max(delta);
            sa += area;
            sad += area * delta * delta;
        }
        *o = match kind {
            FilterWidth::MaxExtent => mx,
            _ if sa > 0.0 => (sad / sa).sqrt(),
            _ => d.cell_volume[c].cbrt(),
        };
        if o.is_nan() || *o <= 0.0 {
            *o = d.cell_volume[c].cbrt();
        }
    }
    out
}

/// The LES fields of the last update, for the ledger and the output.
#[derive(Debug, Clone, Default)]
pub struct LesFields {
    /// The model in the case file.
    pub model: &'static str,
    /// ν_sgs per cell (m²/s).
    pub nu_sgs: Vec<f64>,
    /// Δ per cell (m).
    pub filter_width: Vec<f64>,
    /// ρ_f ν_sgs,f per face (Pa s); zero on the boundary faces, μ_w − μ
    /// on the walls of the wall model.
    pub mu_sgs_face: Vec<f64>,
    /// ν_sgs/ν per cell.
    pub ratio: Vec<f64>,
    /// The coefficient C of the dynamic procedure per cell (empty without
    /// `[les.dynamic]`).
    pub coefficient: Vec<f64>,
    /// k per cell of the one-equation model (m²/s²; empty without it).
    pub k: Vec<f64>,
    /// The factor of ν_sgs at the interface per cell (empty without
    /// `[les.interface] damping`).
    pub damping: Vec<f64>,
    /// The cells per diameter of a drop of the local curvature, 4/(|κ| Δ)
    /// in the cells of the interface, 0 elsewhere (empty without a surface
    /// tension; D496).
    pub resolution: Vec<f64>,
}

impl LesFields {
    /// The cell fields of the output, with their units.
    pub fn output(&self) -> Vec<(&'static str, &[f64])> {
        let mut v = vec![
            ("nu_sgs", self.nu_sgs.as_slice()),
            ("filter_width", self.filter_width.as_slice()),
            ("sgs_viscosity_ratio", self.ratio.as_slice()),
        ];
        for (name, values) in [
            ("sgs_dynamic_coefficient", &self.coefficient),
            ("k_sgs", &self.k),
            ("sgs_interface_damping", &self.damping),
            ("cells_per_drop_diameter", &self.resolution),
        ] {
            if !values.is_empty() {
                v.push((name, values.as_slice()));
            }
        }
        v
    }

    /// The units of [`Self::output`] for the field file.
    pub fn units(&self) -> String {
        self.output()
            .iter()
            .map(|(name, _)| {
                let unit = match *name {
                    "nu_sgs" => "m2/s",
                    "filter_width" => "m",
                    "k_sgs" => "m2/s2",
                    _ => "1",
                };
                format!("; {name} {unit}")
            })
            .collect()
    }
}

/// The subgrid model of a flow solver.
#[derive(Debug, Clone)]
pub struct Les {
    model: SgsModel,
    kernel: Option<u32>,
    constant: f64,
    delta: Vec<f64>,
    wall: Option<crate::les_wall::WallModel>,
    /// The case has a wall model: on ranks it comes with [`wall_on_ranks`].
    wall_wanted: bool,
    /// On ranks: the cells and wall faces of the columns that this rank
    /// owns (LES6).
    wall_ranks: Option<WallRanks>,
    /// 1 on the wall faces (per boundary face): the scalars keep their
    /// molecular diffusivity there.
    wall_mask: Vec<f64>,
    /// The device buffers (allocated at the first update).
    bufs: Option<Bufs>,
    /// The wall faces of the wall model with their μ_w of the last update
    /// (of the host loop; the columns on the device keep μ_w there).
    wall_mu: Vec<(usize, f64)>,
    /// The last update of the wall model ran on the device (GPU plan G6).
    wall_on_device: bool,
    /// The interior and the boundary faces of the mesh.
    sizes: (usize, usize),
    /// The output fields are those of the last update.
    fields_current: bool,
    /// The dynamic procedure (`[les.dynamic]`).
    dynamic: Option<Dynamic>,
    /// Δ per cell on the device ([`filter_buffer`]).
    delta_buf: Option<crate::device::Buf>,
    /// The one-equation model (`model = "k-equation"`).
    pub(crate) k_model: Option<crate::les_interface::KModel>,
    /// The cell volumes on the device ([`crate::les_interface::integrals`]).
    pub(crate) volume_buf: Option<crate::device::Buf>,
    /// The laminar face viscosity that is on the device.
    mu_sent: Option<Arc<Vec<f64>>>,
}

/// The state of the dynamic procedure.
#[derive(Debug, Clone)]
struct Dynamic {
    averaging: DynamicAveraging,
    /// The directions kept by `planes` (none for `volume`).
    keep: Vec<usize>,
    /// A fixed (Δ̂/Δ)², or 0.
    ratio2: f64,
    cmax: f64,
    theta: f64,
    /// The static coefficient of the model's constant.
    c0: f64,
    /// `volume` and `planes`: the group of every cell and their number.
    groups: Option<(Vec<usize>, usize)>,
    bufs: Option<DynBufs>,
    /// The step of the last update.
    step: Option<usize>,
    /// The averages of this step (`i_lm_new`, `i_mm_new`) hold values.
    have_new: bool,
    /// The averages of the last step (`i_lm`, `i_mm`) hold values.
    have_old: bool,
    /// The Lagrangian averages of a restart file, uploaded at the first
    /// update.
    restart: Option<[Vec<f64>; 2]>,
}

/// The device buffers of the dynamic procedure.
#[derive(Debug, Clone, Copy)]
struct DynBufs {
    q: [crate::device::Buf; foehncraft_kernels::turb::sgs_dynamic::N],
    lm: crate::device::Buf,
    mm: crate::device::Buf,
    i_lm: crate::device::Buf,
    i_mm: crate::device::Buf,
    i_lm_new: crate::device::Buf,
    i_mm_new: crate::device::Buf,
    coef: crate::device::Buf,
}

/// The device buffers of the subgrid model.
#[derive(Debug, Clone, Copy)]
struct Bufs {
    /// Δ per cell.
    delta: crate::device::Buf,
    /// ν_sgs per cell (with the halo on ranks).
    nu: crate::device::Buf,
    /// The laminar face viscosity (also of the scalar coupling).
    mu: crate::device::Buf,
    /// The wall mask per boundary face (of the scalar coupling).
    mask: crate::device::Buf,
    /// μ_w of the wall model per boundary face (0 elsewhere).
    wall: Option<crate::device::Buf>,
}

impl Les {
    /// The model of `case` on the cells of `d` (`None` without `[les]`);
    /// `ranks`: the mesh is a rank's part, whose wall model comes with
    /// `les::wall_on_ranks` (its columns may cross the parts).
    pub fn new(
        case: &FlowCase,
        d: &Discretisation,
        mesh: &foehncraft_mesh::Mesh,
        ranks: bool,
    ) -> Result<Option<Self>> {
        let Some(c) = case.les.as_ref() else {
            return Ok(None);
        };
        let kernel = c.model.kernel();
        let ni = mesh.n_interior_faces();
        let mut wall_mask = vec![0.0; d.n_faces - d.n_interior];
        for b in &mesh.boundaries {
            if matches!(
                case.boundary.get(&b.name),
                Some(crate::bc::BoundaryCondition::Wall { .. })
            ) {
                for f in b.range() {
                    if let Some(m) = wall_mask.get_mut(f - ni) {
                        *m = 1.0;
                    }
                }
            }
        }
        let wall = match &c.wall_model {
            Some(w) if !ranks => Some(crate::les_wall::WallModel::new(
                w,
                d,
                &wall_faces(case, w, mesh),
            )?),
            _ => None,
        };
        Ok(Some(Self {
            model: c.model,
            kernel,
            constant: c
                .constant
                .unwrap_or_else(|| kernel.map_or(0.0, sgs::default_constant)),
            delta: filter_width(d, c.filter_width),
            wall,
            wall_wanted: c.wall_model.is_some(),
            wall_ranks: None,
            wall_mask,
            bufs: None,
            wall_mu: Vec::new(),
            wall_on_device: false,
            sizes: (d.n_interior, d.n_faces - d.n_interior),
            fields_current: false,
            delta_buf: None,
            k_model: None,
            volume_buf: None,
            mu_sent: None,
            dynamic: c.dynamic.as_ref().and_then(|dy| {
                let model = kernel?;
                let c0 = sgs::static_coefficient(
                    model,
                    c.constant.unwrap_or_else(|| sgs::default_constant(model)),
                );
                let keep = match dy.averaging {
                    DynamicAveraging::Planes => (0..3)
                        .filter(|&d| !dy.homogeneous.iter().any(|a| a.index() == d))
                        .collect(),
                    _ => Vec::new(),
                };
                Some(Dynamic {
                    averaging: dy.averaging,
                    keep,
                    ratio2: dy.filter_ratio.map_or(0.0, |r| r * r),
                    cmax: dy.max_coefficient.unwrap_or(f64::INFINITY),
                    theta: dy.lagrangian_theta.unwrap_or(1.5),
                    c0,
                    groups: None,
                    bufs: None,
                    step: None,
                    have_new: false,
                    have_old: false,
                    restart: None,
                })
            }),
        }))
    }

    /// The Lagrangian averages I_LM, I_MM of the dynamic procedure per
    /// cell for a restart file (`None` without them). Downloads.
    pub fn dynamic_state(
        &self,
        dev: &mut dyn crate::device::FlowDevice,
    ) -> Result<Option<[Vec<f64>; 2]>> {
        let Some(d) = &self.dynamic else {
            return Ok(None);
        };
        if d.averaging != DynamicAveraging::Lagrangian {
            return Ok(None);
        }
        match (&d.bufs, &d.restart) {
            (Some(b), _) if d.have_new => {
                Ok(Some([dev.download(b.i_lm_new)?, dev.download(b.i_mm_new)?]))
            }
            (_, Some(r)) => Ok(Some(r.clone())),
            _ => Ok(None),
        }
    }

    /// Takes the Lagrangian averages of a restart file
    /// ([`Self::dynamic_state`]) for the next update.
    pub fn set_dynamic_state(&mut self, state: [Vec<f64>; 2]) {
        if let Some(d) = self.dynamic.as_mut()
            && d.averaging == DynamicAveraging::Lagrangian
        {
            d.restart = Some(state);
            d.have_new = false;
            d.have_old = false;
            d.step = None;
        }
    }

    /// ν_sgs per cell on the device (`None` before the first update).
    pub(crate) fn viscosity_buffer(&self) -> Option<crate::device::Buf> {
        self.bufs.map(|b| b.nu)
    }

    /// The coupling of the energy equation and the passive scalars to the
    /// subgrid viscosity: the subgrid flux ρ ν_sgs/Pr_sgs ∇φ with Pr_sgs
    /// the `turbulent_prandtl` of the scalar (0.85 by default), walls
    /// molecular. `None` before the first update.
    pub(crate) fn scalar_coupling(
        &self,
        dev: &dyn crate::device::FlowDevice,
    ) -> Option<crate::scalar::TurbCoupling> {
        self.bufs.map(|b| crate::scalar::TurbCoupling {
            mu: b.mu,
            mu_eff: dev.face_viscosity(),
            wall: b.mask,
            y_plus: None,
            y_floor: 0.0,
        })
    }

    /// The wall model: wall faces and the shortest column.
    pub fn wall_summary(&self) -> Option<(usize, usize)> {
        self.wall.as_ref().map(|w| w.summary())
    }

    /// The wall faces of the wall model with their u_τ (empty without a
    /// wall model), for the thermal wall model of the scalar equations. On
    /// ranks the faces of this rank's part, whose exchange cells are
    /// positions in the column cells of [`WallHeat::gather`].
    pub fn wall_heat_faces(&self) -> WallHeat {
        let Some(w) = self.wall.as_ref() else {
            return WallHeat::default();
        };
        let Some(r) = &self.wall_ranks else {
            return WallHeat {
                faces: w.heat_faces(),
                gather: None,
                sizes: self.sizes,
            };
        };
        let all = w.heat_faces();
        let mut local = vec![usize::MAX; r.cells.n];
        for &(i, c) in &r.cells.own {
            local[i] = c;
        }
        let faces = r
            .faces
            .own
            .iter()
            .filter_map(|&(k, fb)| {
                let hf = all.get(k)?;
                let wall_cell = *local.get(hf.wall_cell).filter(|&&c| c != usize::MAX)?;
                Some(crate::les_wall::HeatFace {
                    face: r.n_interior + fb,
                    wall_cell,
                    ..*hf
                })
            })
            .collect();
        WallHeat {
            faces,
            gather: Some(r.cells.clone()),
            sizes: self.sizes,
        }
    }

    /// ν_sgs per cell from the velocity gradients `g[i]` (the gradient of
    /// u_i, per component of x).
    pub fn cell_viscosity(&self, g: &[[Vec<f64>; 3]; 3]) -> Vec<f64> {
        let n = self.delta.len();
        let Some(m) = self.kernel else {
            return vec![0.0; n];
        };
        (0..n)
            .map(|c| {
                let t = [
                    [g[0][0][c], g[0][1][c], g[0][2][c]],
                    [g[1][0][c], g[1][1][c], g[1][2][c]],
                    [g[2][0][c], g[2][1][c], g[2][2][c]],
                ];
                sgs::eddy_viscosity(m, self.constant, self.delta[c], &t)
            })
            .collect()
    }
}

/// The wall faces of the wall model in `mesh`: the walls of
/// `w.boundaries`, every wall when it is empty.
fn wall_faces(
    case: &FlowCase,
    w: &crate::les_wall::WallModelSection,
    mesh: &foehncraft_mesh::Mesh,
) -> Vec<usize> {
    let mut faces = Vec::new();
    for b in &mesh.boundaries {
        let wanted = w.boundaries.is_empty() || w.boundaries.contains(&b.name);
        if wanted
            && matches!(
                case.boundary.get(&b.name),
                Some(crate::bc::BoundaryCondition::Wall { .. })
            )
        {
            faces.extend(b.range());
        }
    }
    faces
}

/// Values of a list of `n` entries (column cells or columns) that the
/// ranks own in parts (LES6): `own` pairs each entry this rank owns with
/// its local index.
#[derive(Clone)]
pub struct Gather {
    comm: foehncraft_mesh::decompose::SharedComm,
    n: usize,
    own: Vec<(usize, usize)>,
}

impl std::fmt::Debug for Gather {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Gather")
            .field("n", &self.n)
            .field("own", &self.own.len())
            .finish()
    }
}

impl Gather {
    /// The values of the local arrays `fields` at the n entries, each from
    /// the rank that owns it. Collective.
    pub fn gather(&self, fields: &[&[f64]]) -> Vec<Vec<f64>> {
        let m = fields.len();
        let mut send = Vec::with_capacity(self.own.len() * (m + 1));
        for &(i, l) in &self.own {
            send.push(i as f64);
            send.extend(fields.iter().map(|v| v.get(l).copied().unwrap_or(0.0)));
        }
        let mut out = vec![vec![0.0; self.n]; m];
        for part in self.comm.all_gather_vec_f64(&send) {
            for ch in part.chunks_exact(m + 1) {
                let i = ch[0] as usize;
                for (o, &v) in out.iter_mut().zip(&ch[1..]) {
                    if let Some(x) = o.get_mut(i) {
                        *x = v;
                    }
                }
            }
        }
        out
    }
}

/// The wall model on ranks (LES6): every rank holds the columns of all
/// wall faces of the whole mesh, gathers the values of their cells from
/// the owners and updates every column as one rank does (so u_τ, μ_w and
/// the TSSC averages are bitwise those of one rank), and takes the wall
/// faces and cells of its part.
#[derive(Debug, Clone)]
struct WallRanks {
    /// The column cells, owned as local cells.
    cells: Gather,
    /// The columns, owned as local boundary faces.
    faces: Gather,
    /// The local interior faces.
    n_interior: usize,
}

/// The wall faces of the thermal wall model for the scalar equations.
#[derive(Debug, Clone, Default)]
pub struct WallHeat {
    /// The wall faces (of this rank's part on ranks).
    pub faces: Vec<crate::les_wall::HeatFace>,
    /// On ranks: the values of the column cells, from their owners; the
    /// exchange cells of `faces` are positions in that list. Collective.
    pub gather: Option<Gather>,
    /// The interior and the boundary faces of the mesh (one rank).
    pub sizes: (usize, usize),
}

impl WallHeat {
    /// The scalar equations apply the thermal wall model (on ranks every
    /// rank, so that the gathers meet).
    pub fn active(&self) -> bool {
        !self.faces.is_empty() || self.gather.is_some()
    }
}

/// Sets up the wall model of a rank's part (LES6): the columns of the
/// whole mesh `mesh` with its discretisation `disc` (identical on every
/// rank), `cell_position` the position in `mesh` of every own cell (and
/// halo cell), `faces` the boundary faces of the part as (local, whole
/// mesh) boundary-face pairs. A no-op without a wall model or when not on
/// ranks. Collective.
pub(crate) fn wall_on_ranks(
    fl: &mut crate::simplec::Flow,
    case: &FlowCase,
    mesh: &foehncraft_mesh::Mesh,
    disc: &Discretisation,
    cell_position: &[u32],
    faces: &[(usize, usize)],
) -> Result<()> {
    let Some(section) = case.les.as_ref().and_then(|l| l.wall_model.as_ref()) else {
        return Ok(());
    };
    let Some(comm) = fl.dev.comm() else {
        return Ok(());
    };
    let (nc, ni) = (fl.disc.n_cells, fl.disc.n_interior);
    let mut model =
        crate::les_wall::WallModel::new(section, disc, &wall_faces(case, section, mesh))?;
    let (cells, columns) = model.compact(disc.n_interior);
    let at: std::collections::HashMap<usize, usize> = cell_position
        .iter()
        .take(nc)
        .enumerate()
        .map(|(l, &g)| (g as usize, l))
        .collect();
    let own_cells = cells
        .iter()
        .enumerate()
        .filter_map(|(i, g)| at.get(g).map(|&l| (i, l)))
        .collect();
    // the wall faces of own cells
    let at: std::collections::HashMap<usize, usize> = faces
        .iter()
        .filter(|&&(l, _)| {
            fl.disc
                .owner
                .get(ni + l)
                .is_some_and(|&c| (c as usize) < nc)
        })
        .map(|&(l, g)| (g, l))
        .collect();
    let own_faces = columns
        .iter()
        .enumerate()
        .filter_map(|(k, g)| at.get(g).map(|&l| (k, l)))
        .collect();
    let Some(les) = fl.les.as_mut() else {
        return Ok(());
    };
    les.wall = Some(model);
    les.wall_ranks = Some(WallRanks {
        cells: Gather {
            comm: comm.clone(),
            n: cells.len(),
            own: own_cells,
        },
        faces: Gather {
            comm,
            n: columns.len(),
            own: own_faces,
        },
        n_interior: ni,
    });
    Ok(())
}

/// Recomputes ν_sgs from the velocity gradient on the device and puts
/// μ_lam + ρ ν_sgs into the face viscosity of the momentum rows (kernels
/// `sgs_cells` and `sgs_faces`, one body for CPU and GPU, LES6); a no-op
/// without `[les]`. The wall model runs on the device too (kernels
/// `wall_model_columns` and `wall_model_cells`, GPU plan G6). On ranks, and
/// with TSSC when columns share cells, ν_sgs and the velocity come to the
/// host for the wall stress (and the TSSC correction below the exchange
/// points) and go back with the μ_w of the wall faces.
pub fn update(fl: &mut crate::simplec::Flow, step: usize, dt: f64) -> Result<()> {
    let Some(les) = fl.les.as_ref() else {
        return Ok(());
    };
    let (nc, ni, nf) = (fl.disc.n_cells, fl.disc.n_interior, fl.disc.n_faces);
    anyhow::ensure!(
        les.wall.is_some() || !les.wall_wanted,
        "the LES wall model of this rank's part was not set up (this kind of run does not \
         take the wall model on ranks yet; run it on one rank)"
    );
    let has_wall = les.wall.is_some();
    let lam =
        |fl: &crate::simplec::Flow| -> Vec<f64> { (0..nf).map(|f| fl.phys.mu_at(f)).collect() };
    let b = match les.bufs {
        Some(b) => {
            // (a viscosity that varies with the temperature or the fluid)
            let sent = match (&fl.phys.mu_face, &les.mu_sent) {
                (Some(a), Some(b)) => Arc::ptr_eq(a, b),
                (None, _) => true,
                _ => false,
            };
            if !sent {
                let mu = lam(fl);
                fl.dev.upload(b.mu, &mu)?;
                if let Some(l) = fl.les.as_mut() {
                    l.mu_sent = fl.phys.mu_face.clone();
                }
            }
            b
        }
        None => {
            let Some(delta) = filter_buffer(fl)? else {
                return Ok(());
            };
            let Some(les) = fl.les.as_ref() else {
                return Ok(());
            };
            let nu = fl.dev.alloc(nc)?;
            let mu = fl.dev.alloc(nf)?;
            let mask = fl.dev.alloc(nf - ni)?;
            fl.dev.upload(mask, &les.wall_mask)?;
            let wall = if has_wall {
                Some(fl.dev.alloc(nf - ni)?)
            } else {
                None
            };
            let m = lam(fl);
            fl.dev.upload(mu, &m)?;
            let b = Bufs {
                delta,
                nu,
                mu,
                mask,
                wall,
            };
            if let Some(l) = fl.les.as_mut() {
                l.bufs = Some(b);
                l.mu_sent = fl.phys.mu_face.clone();
            }
            b
        }
    };
    let Some(les) = fl.les.as_ref() else {
        return Ok(());
    };
    let ops = crate::device::SgsOps {
        grad_u: fl.f.grad_u,
        delta: b.delta,
        model: les.kernel.unwrap_or(sgs::SIGMA),
        constant: les.constant,
        nu: b.nu,
        mu: b.mu,
        wall: b.wall,
    };
    if les.kernel.is_some() {
        if les.dynamic.is_some() {
            dynamic_update(fl, step, dt, b)?;
        } else {
            fl.dev.sgs_cells(&ops)?;
        }
    }
    let grad_u = fl.f.grad_u;
    if let Some(k) = fl.les.as_mut().and_then(|l| l.k_model.as_mut()) {
        k.viscosity(fl.dev.as_mut(), b.delta, grad_u, b.nu)?;
    }
    // the damping at the interface of two fluids (step 38, LM3)
    if let Some(f) = fl.vof.as_deref().and_then(|v| v.subgrid.as_ref()?.factor()) {
        fl.dev.product(b.nu, 1.0, b.nu, f)?;
    }
    // the wall model (LES5): the wall-face viscosities, and the corrected
    // ν_sgs below the exchange points with tssc. On one rank the columns
    // run on the device (GPU plan G6): no field comes to the host.
    let on_device = has_wall
        && b.wall.is_some()
        && fl.les.as_ref().is_some_and(|l| {
            l.wall_ranks.is_none() && l.wall.as_ref().is_some_and(|w| w.runs_on_device())
        });
    if on_device {
        let (u, ub) = (fl.f.u, fl.f.ub);
        // (the thermal wall model of the scalars reads u_τ)
        let friction = fl.scalars.is_some();
        let phys = &fl.phys;
        if let (Some(l), Some(bw)) = (fl.les.as_mut(), b.wall) {
            if let Some(w) = l.wall.as_mut() {
                w.update_on_device(
                    fl.dev.as_mut(),
                    ni,
                    u,
                    ub,
                    b.nu,
                    bw,
                    &|c| phys.rho_at(c),
                    phys.mu,
                    step,
                    dt,
                    friction,
                )?;
            }
            l.wall_on_device = true;
        }
    } else if has_wall {
        let mut nu = fl.dev.download(b.nu)?;
        let fu = fl.f.u;
        let fub = fl.f.ub;
        let u = [
            fl.dev.download(fu.x)?,
            fl.dev.download(fu.y)?,
            fl.dev.download(fu.z)?,
        ];
        let ub = [
            fl.dev.download(fub.x)?,
            fl.dev.download(fub.y)?,
            fl.dev.download(fub.z)?,
        ];
        let n = nu.len();
        let rho: Vec<f64> = (0..n).map(|c| fl.phys.rho_at(c)).collect();
        let nul: Vec<f64> = (0..n).map(|c| fl.phys.mu / rho[c]).collect();
        let mut wall_mu = Vec::new();
        if let Some(Les {
            wall: Some(w),
            wall_ranks,
            ..
        }) = fl.les.as_mut()
        {
            match wall_ranks {
                None => wall_mu = w.update(ni, &u, &ub, &nul, &rho, &mut nu, step, dt),
                // on ranks (LES6): every column from the gathered values,
                // this rank's faces and cells taken
                Some(r) => {
                    let mut g = r
                        .cells
                        .gather(&[&u[0], &u[1], &u[2], &rho, &nul, &nu])
                        .into_iter();
                    let mut take = || g.next().unwrap_or_default();
                    let uc = [take(), take(), take()];
                    let (rc, nlc, mut nuc) = (take(), take(), take());
                    let mut gb = r.faces.gather(&[&ub[0], &ub[1], &ub[2]]).into_iter();
                    let mut take = || gb.next().unwrap_or_default();
                    let ubc = [take(), take(), take()];
                    let all = w.update(0, &uc, &ubc, &nlc, &rc, &mut nuc, step, dt);
                    for &(i, l) in &r.cells.own {
                        nu[l] = nuc[i];
                    }
                    wall_mu = r
                        .faces
                        .own
                        .iter()
                        .filter_map(|&(k, l)| all.get(k).map(|&(_, m)| (ni + l, m)))
                        .collect();
                }
            }
        }
        fl.dev.upload(b.nu, &nu)?;
        let mut per_face = vec![0.0; nf - ni];
        for &(f, mu_w) in &wall_mu {
            if let Some(v) = per_face.get_mut(f - ni) {
                *v = mu_w;
            }
        }
        if let Some(bw) = b.wall {
            fl.dev.upload(bw, &per_face)?;
        }
        if let Some(l) = fl.les.as_mut() {
            l.wall_mu = wall_mu;
            l.wall_on_device = false;
        }
    }
    fl.dev.sgs_faces(&ops)?;
    if let Some(l) = fl.les.as_mut() {
        l.fields_current = false;
    }
    Ok(())
}

/// The filter width Δ per cell on the device (`None` without `[les]`).
pub(crate) fn filter_buffer(
    fl: &mut crate::simplec::Flow,
) -> Result<Option<crate::device::Buf>> {
    let Some(l) = fl.les.as_mut() else {
        return Ok(None);
    };
    if l.delta_buf.is_none() {
        let b = fl.dev.alloc(fl.disc.n_cells)?;
        fl.dev.upload(b, &l.delta)?;
        l.delta_buf = Some(b);
    }
    Ok(l.delta_buf)
}

/// ν_sgs of the dynamic procedure into `b.nu` (with its halo on ranks).
fn dynamic_update(fl: &mut crate::simplec::Flow, step: usize, dt: f64, b: Bufs) -> Result<()> {
    use foehncraft_kernels::turb::sgs_dynamic::N;
    let nc = fl.disc.n_cells;
    let needs = fl
        .les
        .as_ref()
        .and_then(|l| l.dynamic.as_ref())
        .is_some_and(|d| d.bufs.is_none());
    if needs {
        let mut q = [crate::device::Buf::new(0); N];
        for x in q.iter_mut() {
            *x = fl.dev.alloc(nc)?;
        }
        let bufs = DynBufs {
            q,
            lm: fl.dev.alloc(nc)?,
            mm: fl.dev.alloc(nc)?,
            i_lm: fl.dev.alloc(nc)?,
            i_mm: fl.dev.alloc(nc)?,
            i_lm_new: fl.dev.alloc(nc)?,
            i_mm_new: fl.dev.alloc(nc)?,
            coef: fl.dev.alloc(nc)?,
        };
        if let Some(d) = fl.les.as_mut().and_then(|l| l.dynamic.as_mut()) {
            d.bufs = Some(bufs);
        }
    }
    // the averages of a restart file
    let restart = fl
        .les
        .as_mut()
        .and_then(|l| l.dynamic.as_mut())
        .and_then(|d| d.restart.take());
    let Some((les, d)) = fl
        .les
        .as_ref()
        .and_then(|l| l.dynamic.as_ref().map(|d| (l, d)))
    else {
        return Ok(());
    };
    let Some(db) = d.bufs else {
        return Ok(());
    };
    let model = les.kernel.unwrap_or(sgs::SIGMA);
    let averaging = d.averaging;
    let new_step = d.step != Some(step);
    let (mut have_new, mut have_old) = (d.have_new, d.have_old);
    if let Some([a, c]) = &restart {
        anyhow::ensure!(
            a.len() == nc && c.len() == nc,
            "the Lagrangian averages of the restart file do not fit the mesh"
        );
        fl.dev.upload(db.i_lm_new, a)?;
        fl.dev.upload(db.i_mm_new, c)?;
        have_new = true;
    }
    if averaging == DynamicAveraging::Lagrangian && new_step && have_new {
        // the averages of the step that ended are those of the last step
        fl.dev.copy(db.i_lm_new, db.i_lm)?;
        fl.dev.copy(db.i_mm_new, db.i_mm)?;
        have_old = true;
    }
    let Some(d) = fl.les.as_ref().and_then(|l| l.dynamic.as_ref()) else {
        return Ok(());
    };
    let ops = crate::device::SgsDynOps {
        grad_u: fl.f.grad_u,
        u: fl.f.u,
        delta: b.delta,
        model,
        q: db.q,
        ratio2: d.ratio2,
        lm: db.lm,
        mm: db.mm,
        i_lm: db.i_lm,
        i_mm: db.i_mm,
        i_lm_new: db.i_lm_new,
        i_mm_new: db.i_mm_new,
        mass: fl.f.mass_flux,
        dt,
        theta: d.theta,
        first: !have_old,
        c0: d.c0,
        cmax: d.cmax,
        coef: db.coef,
        nu: b.nu,
    };
    let (keep, cmax) = (d.keep.clone(), d.cmax);
    fl.dev.sgs_dyn_germano(&ops)?;
    match averaging {
        DynamicAveraging::Lagrangian => {
            fl.dev.sgs_dyn_average(&ops, true)?;
            have_new = true;
        }
        DynamicAveraging::Local => fl.dev.sgs_dyn_average(&ops, false)?,
        DynamicAveraging::Volume | DynamicAveraging::Planes => {
            let groups = match fl
                .les
                .as_ref()
                .and_then(|l| l.dynamic.as_ref())
                .and_then(|d| d.groups.clone())
            {
                Some(g) => g,
                None => {
                    let g = plane_groups(&fl.disc, fl.dev.comm(), &keep);
                    if let Some(d) = fl.les.as_mut().and_then(|l| l.dynamic.as_mut()) {
                        d.groups = Some(g.clone());
                    }
                    g
                }
            };
            let lm = fl.dev.download(ops.lm)?;
            let mm = fl.dev.download(ops.mm)?;
            let coef =
                group_coefficients(&lm, &mm, &fl.disc.cell_volume, &groups, fl.dev.comm(), cmax);
            fl.dev.upload(ops.coef, &coef)?;
        }
    }
    fl.dev.sgs_dyn_cells(&ops)?;
    if let Some(d) = fl.les.as_mut().and_then(|l| l.dynamic.as_mut()) {
        d.step = Some(step);
        d.have_new = have_new;
        d.have_old = have_old;
    }
    Ok(())
}

/// The groups of the cells of `disc` for `volume` (`keep` empty: one
/// group) and `planes` (the cells that share their coordinates along
/// `keep`, equal to 10⁻⁶ of the largest extent of the whole mesh): the
/// group of every own cell and the number of groups, numbered in ascending
/// order of the coordinates, the same on every rank. Collective.
fn plane_groups(
    disc: &Discretisation,
    comm: Option<foehncraft_mesh::decompose::SharedComm>,
    keep: &[usize],
) -> (Vec<usize>, usize) {
    let nc = disc.n_cells;
    if keep.is_empty() {
        return (vec![0; nc], 1);
    }
    let x = |c: usize| {
        [
            disc.cell_centroid.x[c],
            disc.cell_centroid.y[c],
            disc.cell_centroid.z[c],
        ]
    };
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for c in 0..nc {
        let p = x(c);
        for d in 0..3 {
            lo[d] = lo[d].min(p[d]);
            hi[d] = hi[d].max(p[d]);
        }
    }
    if let Some(cm) = &comm {
        for d in 0..3 {
            lo[d] = -cm.max(-lo[d]);
            hi[d] = cm.max(hi[d]);
        }
    }
    let ext = (0..3)
        .map(|d| hi[d] - lo[d])
        .fold(0.0f64, f64::max)
        .max(1e-300);
    let tol = 1e-6 * ext;
    let key = |c: usize| -> Vec<i64> {
        let p = x(c);
        keep.iter()
            .map(|&d| ((p[d] - lo[d]) / tol).round() as i64)
            .collect()
    };
    let keys: Vec<Vec<i64>> = (0..nc).map(key).collect();
    let mut all: std::collections::BTreeSet<Vec<i64>> = keys.iter().cloned().collect();
    if let Some(cm) = &comm {
        // the keys of every rank (integers below 2⁵³: exact as f64)
        let flat: Vec<f64> = all.iter().flatten().map(|&k| k as f64).collect();
        for part in cm.all_gather_vec_f64(&flat) {
            for ch in part.chunks_exact(keep.len()) {
                all.insert(ch.iter().map(|&v| v as i64).collect());
            }
        }
    }
    let index: std::collections::BTreeMap<&Vec<i64>, usize> =
        all.iter().enumerate().map(|(i, k)| (k, i)).collect();
    let groups = keys.iter().map(|k| index[k]).collect();
    (groups, all.len())
}

/// The coefficient of every own cell from the exact volume-weighted sums
/// of L:M and M:M over its group (over all ranks), clipped to [0, cmax].
fn group_coefficients(
    lm: &[f64],
    mm: &[f64],
    volume: &[f64],
    groups: &(Vec<usize>, usize),
    comm: Option<foehncraft_mesh::decompose::SharedComm>,
    cmax: f64,
) -> Vec<f64> {
    use foehncraft_core::exact::ExactSum;
    let (g, n) = groups;
    let mut acc = vec![ExactSum::new(); 2 * n];
    for (c, &k) in g.iter().enumerate() {
        acc[2 * k].add(volume[c] * lm[c]);
        acc[2 * k + 1].add(volume[c] * mm[c]);
    }
    let sums: Vec<f64> = match &comm {
        Some(cm) => cm.sum_exact_many(&acc),
        None => acc.iter().map(ExactSum::value).collect(),
    };
    let per: Vec<f64> = (0..*n)
        .map(|k| {
            foehncraft_kernels::turb::sgs_dynamic::coefficient(sums[2 * k], sums[2 * k + 1], cmax)
        })
        .collect();
    g.iter().map(|&k| per[k]).collect()
}

/// The Lagrangian averages of the dynamic procedure for a restart file
/// (`None` without them).
pub fn restart_part(fl: &mut crate::simplec::Flow) -> Result<Option<[Vec<f64>; 2]>> {
    match fl.les.as_ref() {
        Some(l) => l.dynamic_state(fl.dev.as_mut()),
        None => Ok(None),
    }
}

/// Continues the Lagrangian averages of a restart file (a no-op without
/// them or without the Lagrangian dynamic procedure).
pub fn restore(fl: &mut crate::simplec::Flow, state: Option<&[Vec<f64>; 2]>) {
    if let (Some(l), Some(s)) = (fl.les.as_mut(), state) {
        l.set_dynamic_state(s.clone());
    }
}

/// Brings the subgrid fields of the last update to the host
/// (`Physics::les`, for the ledger and the output); called with every host
/// copy of the fields ([`crate::simplec::Flow::state`]), so the GPU keeps
/// ν_sgs between them. A no-op without `[les]`, before the first update or
/// when the fields are current.
pub fn refresh_fields(fl: &mut crate::simplec::Flow) -> Result<()> {
    let Some(les) = fl.les.as_ref() else {
        return Ok(());
    };
    let Some(b) = les.bufs else {
        return Ok(());
    };
    if les.fields_current {
        return Ok(());
    }
    // with the halo on ranks, so the face values are those of one rank
    let mut nu = fl.dev.download_with_halo(b.nu)?;
    // μ_w of the columns on the device (GPU plan G6): the wall faces alone
    if let (true, Some(bw), Some(w)) = (les.wall_on_device, b.wall, les.wall.as_ref()) {
        let faces: Vec<usize> = w.faces().collect();
        let idx: Vec<u32> = faces
            .iter()
            .map(|f| (f - fl.disc.n_interior) as u32)
            .collect();
        let mu_w = fl.dev.gather(bw, &idx)?;
        if let Some(l) = fl.les.as_mut() {
            l.wall_mu = faces.into_iter().zip(mu_w).collect();
        }
    }
    let Some(les) = fl.les.as_ref() else {
        return Ok(());
    };
    let d = &fl.disc;
    let (ni, nf) = (d.n_interior, d.n_faces);
    let mut mu_sgs = vec![0.0; nf];
    for (fc, m) in mu_sgs.iter_mut().enumerate().take(ni) {
        let (p, n) = (d.owner[fc] as usize, d.neighbour[fc] as usize);
        let w = d.weight[fc];
        // (a neighbour outside the cells takes the owner's value)
        let nn = nu.get(n).copied().unwrap_or(nu[p]);
        *m = fl.phys.rho_face_at(fc) * (w * nu[p] + (1.0 - w) * nn);
    }
    for &(f, mu_w) in &les.wall_mu {
        mu_sgs[f] = mu_w - fl.phys.mu_at(f);
    }
    // the own cells (the halo entries only served the faces)
    nu.truncate(d.n_cells);
    // the laminar viscosity per cell: of the mixture with two fluids
    let mixture = fl
        .vof
        .as_deref()
        .map(|v| (v.properties().1, v.alpha_host.as_slice()));
    let mu_cell = |c: usize| match mixture {
        Some(([m1, m2], a)) => a[c] * m1 + (1.0 - a[c]) * m2,
        None => fl.phys.mu,
    };
    let ratio: Vec<f64> = (0..nu.len())
        .map(|c| {
            let nul = mu_cell(c) / fl.phys.rho_at(c);
            if nul > 0.0 { nu[c] / nul } else { 0.0 }
        })
        .collect();
    let coef_buf = les.dynamic.as_ref().and_then(|d| d.bufs).map(|b| b.coef);
    let model = les.model.name();
    let delta = les.delta.clone();
    let coefficient = match coef_buf {
        Some(cb) => fl.dev.download(cb)?,
        None => Vec::new(),
    };
    let k = match les.k_model.as_ref().map(|k| k.k) {
        Some(b) => fl.dev.download(b)?,
        None => Vec::new(),
    };
    let (damping, resolution) = match fl.vof.as_deref() {
        Some(v) => {
            let f = match v.subgrid.as_ref().and_then(|s| s.factor()) {
                Some(b) => fl.dev.download(b)?,
                None => Vec::new(),
            };
            (f, v.cells_per_diameter(fl.dev.as_mut(), &delta)?)
        }
        None => Default::default(),
    };
    let fields = LesFields {
        k,
        damping,
        resolution,
        model,
        filter_width: delta,
        nu_sgs: nu,
        mu_sgs_face: mu_sgs,
        ratio,
        coefficient,
    };
    fl.phys.les = Some(Arc::new(fields));
    if let Some(l) = fl.les.as_mut() {
        l.fields_current = true;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn section_reads_with_defaults() {
        let s: LesSection = toml::from_str("").unwrap();
        assert_eq!(s.model, SgsModel::Sigma);
        assert_eq!(s.filter_width, FilterWidth::CubeRoot);
        let s: LesSection =
            toml::from_str("model = \"wale\"\nfilter_width = \"max-extent\"\nconstant = 0.5")
                .unwrap();
        assert_eq!(s.model, SgsModel::Wale);
        assert_eq!(s.constant, Some(0.5));
        assert!(toml::from_str::<LesSection>("modle = \"wale\"").is_err());
    }

    #[test]
    fn dynamic_section_reads_with_defaults() {
        let s: LesSection = toml::from_str("model = \"smagorinsky\"\n[dynamic]\n").unwrap();
        assert_eq!(s.model, SgsModel::Smagorinsky);
        let d = s.dynamic.unwrap();
        assert_eq!(d.averaging, DynamicAveraging::Lagrangian);
        assert!(d.homogeneous.is_empty() && d.filter_ratio.is_none());
        let s: LesSection = toml::from_str(
            "[dynamic]\naveraging = \"planes\"\nhomogeneous = [\"x\", \"z\"]\nfilter_ratio = 2.0",
        )
        .unwrap();
        let d = s.dynamic.unwrap();
        assert_eq!(d.averaging, DynamicAveraging::Planes);
        assert_eq!(d.homogeneous.len(), 2);
        assert!(toml::from_str::<LesSection>("[dynamic]\naveraging = \"global\"").is_err());
        assert!(toml::from_str::<LesSection>("[dynamic]\nratio = 2.0").is_err());
    }

    #[test]
    fn group_coefficients_are_exact_volume_means_clipped() {
        // two groups: cells 0, 2 and cells 1, 3
        let groups = (vec![0, 1, 0, 1], 2);
        let lm = [1.0, -1.0, 3.0, -2.0];
        let mm = [2.0, 1.0, 2.0, 1.0];
        let v = [1.0, 1.0, 3.0, 1.0];
        let c = group_coefficients(&lm, &mm, &v, &groups, None, f64::INFINITY);
        // (1 + 9)/(2 + 6) = 1.25; the second group is negative: clipped
        assert_eq!(c, vec![1.25, 0.0, 1.25, 0.0]);
        let c = group_coefficients(&lm, &mm, &v, &groups, None, 1.0);
        assert_eq!(c[0], 1.0);
        // the order of the cells does not change the bits
        let lm = [0.1, 0.2, 0.3, 1e-17];
        let a = group_coefficients(&lm, &[1.0; 4], &[1.0; 4], &(vec![0; 4], 1), None, 9.0);
        let r = [1e-17, 0.3, 0.2, 0.1];
        let b = group_coefficients(&r, &[1.0; 4], &[1.0; 4], &(vec![0; 4], 1), None, 9.0);
        assert_eq!(a[0].to_bits(), b[0].to_bits());
    }
}
