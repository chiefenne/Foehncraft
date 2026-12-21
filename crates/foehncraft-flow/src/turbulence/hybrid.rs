//! Hybrid RANS-LES on k-ω SST (step 37, LES3, D482): `[turbulence.hybrid]`.
//!
//! ```toml
//! [turbulence]
//! model = "k-omega-sst"
//! [turbulence.hybrid]
//! model = "ddes"           # ddes | iddes | shielded-sigma
//! length = "max-extent"    # max-extent | sla (DDES and shielded-sigma)
//! ```
//!
//! - `ddes`: delayed DES with the SST constants of Gritskevich et al. 2012
//!   (kernels [`foehncraft_kernels::turb::hybrid`]): the destruction of k
//!   with l_hyb = l_RANS − f_d max(0, l_RANS − C_DES Δ).
//! - `iddes`: improved DDES (Shur et al. 2008): the wall-modified Δ, the
//!   blending f̃_d and the elevating function f_e; in a resolved boundary
//!   layer it acts as a wall model (WMLES branch).
//! - `shielded-sigma`: an own blend of the stresses. The SST equations run
//!   in DDES mode, and the eddy viscosity of the momentum rows is
//!   ν = (1 − f_d) ν_SST + f_d ν_σ with the σ subgrid model of LES1 on the
//!   LES length Δ: inside the shielded boundary layer the RANS stress, in
//!   the LES region the σ stress, which vanishes in two-dimensional shear
//!   and so lets the instabilities of a free shear layer grow (the "grey
//!   area" of DES, without an extra length scale).
//!
//! The length Δ: `max-extent` the largest face-normal distance of the
//! cell; `sla` the shear-layer-adapted Δ_SLA = Δ̃_ω F_KH(⟨VTM⟩) of Shur,
//! Spalart, Strelets & Travin (Flow Turb. Combust. 95, 709–737 (2015)),
//! with Δ̃_ω = (1/√3) max_{f,f'} |l_f − l_f'|, l_f = n_ω × (x_f − x_P) over
//! the face centroids f of the cell (the vertices in the paper), and
//! ⟨VTM⟩ the mean of the vortex-tilting measure over the cell and its face
//! neighbours. Δ_SLA is recomputed every outer iteration from the velocity
//! gradient, on the device (kernels `hybrid_tilting` and `hybrid_length`,
//! GPU plan G6), as is the stress blend of `shielded-sigma`
//! (`hybrid_blend`): no field goes through the host.
//!
//! Output fields: `les_region` (1 − f_d, or 1 − f̃_d of IDDES: 0 RANS, 1
//! LES) and `hybrid_length` (Δ).

use crate::device::{Buf, Buf3, FlowDevice, HybridOps};
use anyhow::Result;
use foehncraft_fv::disc::Discretisation;
use foehncraft_kernels::turb::{hybrid as kh, sgs};
use serde::{Deserialize, Serialize};

/// The hybrid model.
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum HybridModel {
    /// Delayed DES.
    #[default]
    Ddes,
    /// Improved delayed DES.
    Iddes,
    /// DDES equations with the stress blend (1 − f_d) ν_SST + f_d ν_σ.
    ShieldedSigma,
}

/// The LES length of DDES and of the shielded blend.
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum HybridLength {
    /// The largest extent of the cell.
    #[default]
    MaxExtent,
    /// The shear-layer-adapted Δ_SLA.
    Sla,
}

/// `[turbulence.hybrid]`.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct HybridSection {
    /// `ddes` (default), `iddes` or `shielded-sigma`.
    pub model: HybridModel,
    /// `max-extent` (default) or `sla` (DDES and `shielded-sigma`; IDDES
    /// builds its own wall-modified length).
    pub length: HybridLength,
}

/// The hybrid model on the device.
#[derive(Debug, Clone)]
pub(crate) struct HybridDev {
    section: HybridSection,
    delta: Buf,
    h_max: Buf,
    h_min: Buf,
    les: Buf,
}

/// The largest and smallest face-normal distance of every cell.
pub(crate) fn extents(d: &Discretisation) -> (Vec<f64>, Vec<f64>) {
    let nc = d.n_cells;
    let (mut hi, mut lo) = (vec![0.0; nc], vec![0.0; nc]);
    for c in 0..nc {
        let (a, b) = (d.cell_ptr[c] as usize, d.cell_ptr[c + 1] as usize);
        let (mut mx, mut mn) = (0.0f64, f64::INFINITY);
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
            mn = mn.min(delta);
        }
        let cube = d.cell_volume[c].cbrt();
        hi[c] = if mx > 0.0 { mx } else { cube };
        lo[c] = if mn.is_finite() && mn > 0.0 { mn } else { cube };
    }
    (hi, lo)
}

impl HybridDev {
    pub(crate) fn new(
        dev: &mut dyn FlowDevice,
        section: &HybridSection,
        d: &Discretisation,
    ) -> Result<Self> {
        let nc = d.n_cells;
        let (hi, lo) = extents(d);
        let alloc = |dev: &mut dyn FlowDevice, v: &[f64]| -> Result<Buf> {
            let b = dev.alloc(nc)?;
            dev.upload(b, v)?;
            Ok(b)
        };
        let delta = alloc(dev, &hi)?;
        let h_max = alloc(dev, &hi)?;
        let h_min = alloc(dev, &lo)?;
        let les = alloc(dev, &vec![0.0; nc])?;
        Ok(Self {
            section: section.clone(),
            delta,
            h_max,
            h_min,
            les,
        })
    }

    /// The operands of the SST cell kernel.
    pub(crate) fn ops(&self) -> HybridOps {
        HybridOps {
            mode: match self.section.model {
                HybridModel::Iddes => kh::IDDES,
                _ => kh::DDES,
            },
            delta: self.delta,
            h_max: self.h_max,
            h_min: self.h_min,
            les: self.les,
        }
    }

    /// Δ_SLA from the velocity gradient `gu` on the device (a no-op for
    /// the other lengths).
    pub(crate) fn update(&self, dev: &mut dyn FlowDevice, gu: [Buf3; 3]) -> Result<()> {
        if self.section.length != HybridLength::Sla || self.section.model == HybridModel::Iddes {
            return Ok(());
        }
        dev.hybrid_length(gu, self.h_max, self.delta)
    }

    /// The stress blend of `shielded-sigma` on the device: ν_t ← (1 − f_d)
    /// ν_t + f_d ν_σ (a no-op for DDES and IDDES).
    pub(crate) fn blend(&self, dev: &mut dyn FlowDevice, gu: [Buf3; 3], nu_t: Buf) -> Result<()> {
        if self.section.model != HybridModel::ShieldedSigma {
            return Ok(());
        }
        let c_sigma = sgs::default_constant(sgs::SIGMA);
        dev.hybrid_blend(gu, self.les, self.delta, c_sigma, nu_t)
    }

    /// The output fields `les_region` and `hybrid_length`.
    pub(crate) fn fields(&self, dev: &mut dyn FlowDevice) -> Result<Vec<(String, Vec<f64>)>> {
        Ok(vec![
            ("les_region".into(), dev.download(self.les)?),
            ("hybrid_length".into(), dev.download(self.delta)?),
        ])
    }
}
