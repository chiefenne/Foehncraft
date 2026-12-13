//! Large-eddy simulation with an equation-free subgrid model (step 37,
//! LES0b and LES1, D481 and D487): `[les]`.
//!
//! ```toml
//! [les]
//! model = "sigma"          # sigma (default) | wale | vreman | amd | none
//! constant = 1.35          # optional: the published value of the model
//! filter_width = "cube-root"   # cube-root (default) | max-extent | face-distance
//! ```
//!
//! Every outer iteration, after the gradients and before the momentum
//! rows, the subgrid viscosity ν_sgs of each cell is computed from the
//! resolved velocity gradient and the filter width Δ (kernels
//! [`foehncraft_kernels::turb::sgs`]), interpolated to the interior faces
//! and added to the laminar face viscosity of the momentum rows:
//! μ_f = μ_f,lam + ρ_f ν_sgs,f. Boundary faces keep the laminar viscosity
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
            Self::None => None,
        }
    }

    /// The name in the case file.
    pub fn name(self) -> &'static str {
        match self {
            Self::Sigma => "sigma",
            Self::Wale => "wale",
            Self::Vreman => "vreman",
            Self::Amd => "amd",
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
    /// The subgrid model: `sigma` (default), `wale`, `vreman`, `amd` or
    /// `none` (implicit LES).
    #[serde(default)]
    pub model: SgsModel,
    /// The model constant (default: the published value: σ 1.35, WALE
    /// 0.325, Vreman 0.07, AMD 0.3).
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
    if !case.vof.is_empty() || !case.two_fluid.is_empty() {
        return Some("a multiphase model");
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
    if case.turbulence.hybrid.is_some() {
        if case.time.is_none() {
            return Err(bad(
                "turbulence.hybrid",
                "[turbulence.hybrid] (hybrid RANS-LES) needs a transient case",
            ));
        }
        if case.run.ranks.iter().any(|&r| r > 1) {
            return Err(bad(
                "turbulence.hybrid",
                "[turbulence.hybrid] does not work with several ranks yet (stage LES6)",
            ));
        }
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
    if let Some(w) = &c.wall_model {
        if case.run.ranks.iter().any(|&r| r > 1) {
            return Err(bad(
                "les.wall_model",
                "the wall model does not work with several ranks yet (its columns cross the parts)",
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
}

impl LesFields {
    /// The cell fields of the output, with their units.
    pub fn output(&self) -> Vec<(&'static str, &[f64])> {
        vec![
            ("nu_sgs", self.nu_sgs.as_slice()),
            ("filter_width", self.filter_width.as_slice()),
            ("sgs_viscosity_ratio", self.ratio.as_slice()),
        ]
    }

    /// The units of [`Self::output`] for the field file.
    pub const UNITS: &'static str = "; nu_sgs m2/s; filter_width m; sgs_viscosity_ratio 1";
}

/// The subgrid model of a flow solver.
#[derive(Debug, Clone)]
pub struct Les {
    model: SgsModel,
    kernel: Option<u32>,
    constant: f64,
    delta: Vec<f64>,
    wall: Option<crate::les_wall::WallModel>,
    /// A cell buffer for the halo values of ν_sgs on ranks (LES6).
    halo: Option<crate::device::Buf>,
    /// 1 on the wall faces (per boundary face): the scalars keep their
    /// molecular diffusivity there.
    wall_mask: Vec<f64>,
    /// The device buffers of the scalar coupling: the laminar face
    /// viscosity and the wall mask.
    coupling: Option<(crate::device::Buf, crate::device::Buf)>,
}

impl Les {
    /// The model of `case` on the cells of `d` (`None` without `[les]`).
    pub fn new(
        case: &FlowCase,
        d: &Discretisation,
        mesh: &foehncraft_mesh::Mesh,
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
            Some(w) => {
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
                Some(crate::les_wall::WallModel::new(w, d, &faces)?)
            }
            None => None,
        };
        Ok(Some(Self {
            model: c.model,
            kernel,
            constant: c
                .constant
                .unwrap_or_else(|| kernel.map_or(0.0, sgs::default_constant)),
            delta: filter_width(d, c.filter_width),
            wall,
            halo: None,
            wall_mask,
            coupling: None,
        }))
    }

    /// The coupling of the energy equation and the passive scalars to the
    /// subgrid viscosity: the subgrid flux ρ ν_sgs/Pr_sgs ∇φ with Pr_sgs
    /// the `turbulent_prandtl` of the scalar (0.85 by default), walls
    /// molecular. `None` before the first update.
    pub(crate) fn scalar_coupling(
        &self,
        dev: &dyn crate::device::FlowDevice,
    ) -> Option<crate::scalar::TurbCoupling> {
        self.coupling.map(|(mu, wall)| crate::scalar::TurbCoupling {
            mu,
            mu_eff: dev.face_viscosity(),
            wall,
            y_plus: None,
            y_floor: 0.0,
        })
    }

    /// The wall model: wall faces and the shortest column.
    pub fn wall_summary(&self) -> Option<(usize, usize)> {
        self.wall.as_ref().map(|w| w.summary())
    }

    /// The wall faces of the wall model with their u_τ (empty without a
    /// wall model or before its first update), for the thermal wall model
    /// of the scalar equations.
    pub fn wall_heat_faces(&self) -> Vec<crate::les_wall::HeatFace> {
        self.wall.as_ref().map_or_else(Vec::new, |w| w.heat_faces())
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

/// Recomputes ν_sgs from the velocity gradient on the device and puts
/// μ_lam + ρ ν_sgs into the face viscosity of the momentum rows; a no-op
/// without `[les]`.
pub fn update(fl: &mut crate::simplec::Flow, step: usize, dt: f64) -> Result<()> {
    let Some(les) = fl.les.as_ref() else {
        return Ok(());
    };
    let gb = fl.f.grad_u;
    let mut g: [[Vec<f64>; 3]; 3] = Default::default();
    for (i, b) in gb.iter().enumerate() {
        g[i][0] = fl.dev.download(b.x)?;
        g[i][1] = fl.dev.download(b.y)?;
        g[i][2] = fl.dev.download(b.z)?;
    }
    let mut nu = les.cell_viscosity(&g);
    // the wall model (LES5): the wall-face viscosities, and the corrected
    // ν_sgs below the exchange points with tssc
    let mut wall_mu = Vec::new();
    if fl.les.as_ref().is_some_and(|l| l.wall.is_some()) {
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
        let d = &fl.disc;
        if let Some(w) = fl.les.as_mut().and_then(|l| l.wall.as_mut()) {
            wall_mu = w.update(d, &u, &ub, &nul, &rho, &mut nu, step, dt);
        }
    }
    // on ranks (LES6): the halo cells take the ν_sgs of their owners, so
    // the face values are bitwise those of one rank
    if fl.dev.comm().is_some() {
        let b = match fl.les.as_ref().and_then(|l| l.halo) {
            Some(b) => b,
            None => {
                let b = fl.dev.alloc(nu.len())?;
                if let Some(l) = fl.les.as_mut() {
                    l.halo = Some(b);
                }
                b
            }
        };
        fl.dev.upload(b, &nu)?;
        nu = fl.dev.download_with_halo(b)?;
    }
    let d = &fl.disc;
    let (ni, nf) = (d.n_interior, d.n_faces);
    let mut mu_sgs = vec![0.0; nf];
    for (fc, m) in mu_sgs.iter_mut().enumerate().take(ni) {
        let (p, n) = (d.owner[fc] as usize, d.neighbour[fc] as usize);
        let w = d.weight[fc];
        // (a neighbour outside the own cells takes the owner's value)
        let nn = nu.get(n).copied().unwrap_or(nu[p]);
        *m = fl.phys.rho_face_at(fc) * (w * nu[p] + (1.0 - w) * nn);
    }
    for &(f, mu_w) in &wall_mu {
        mu_sgs[f] = mu_w - fl.phys.mu_at(f);
    }
    let mu: Vec<f64> = (0..nf).map(|f| fl.phys.mu_at(f) + mu_sgs[f]).collect();
    let target = fl.dev.face_viscosity();
    fl.dev.upload(target, &mu)?;
    // the laminar face viscosity and the wall mask of the scalar coupling
    let lam: Vec<f64> = (0..nf).map(|f| fl.phys.mu_at(f)).collect();
    let (bl, _) = match fl.les.as_ref().and_then(|l| l.coupling) {
        Some(c) => c,
        None => {
            let bl = fl.dev.alloc(nf)?;
            let bw = fl.dev.alloc(nf - ni)?;
            let mask = fl
                .les
                .as_ref()
                .map(|l| l.wall_mask.clone())
                .unwrap_or_default();
            fl.dev.upload(bw, &mask)?;
            if let Some(l) = fl.les.as_mut() {
                l.coupling = Some((bl, bw));
            }
            (bl, bw)
        }
    };
    fl.dev.upload(bl, &lam)?;
    // the own cells (the halo entries only served the faces)
    nu.truncate(fl.disc.n_cells);
    let ratio: Vec<f64> = (0..nu.len())
        .map(|c| {
            let nul = fl.phys.mu / fl.phys.rho_at(c);
            if nul > 0.0 { nu[c] / nul } else { 0.0 }
        })
        .collect();
    let Some(les) = fl.les.as_ref() else {
        return Ok(());
    };
    let fields = LesFields {
        model: les.model.name(),
        filter_width: les.delta.clone(),
        nu_sgs: nu,
        mu_sgs_face: mu_sgs,
        ratio,
    };
    fl.phys.les = Some(Arc::new(fields));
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
}
