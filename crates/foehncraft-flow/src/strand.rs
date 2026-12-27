//! Continuous casting: a solid that is drawn away (step 41, stage M5, D598).
//!
//! `[energy.melting] strand_velocity` gives the solid of the melting fluid a
//! velocity **v** (m/s), one for the whole strand. Two things change:
//!
//! - The solid holds the melt to its own motion, not to rest: the drag of
//!   the mush is −C (1 − f)²/(f³ + ε) (**u** − **v**).
//! - The solid carries no latent heat. Of the mass flux ρ**u** of a face the
//!   part ρ (1 − f) **v** is solid, so the latent heat that crosses it is
//!   ρL (**u** − (1 − f) **v**), and with ∇·**u** = 0 a cell gains
//!   Σ_f ρL (1 − f) **v**·**S**. (Where the solid stands still that is
//!   nothing; [`crate::melting`].) f is that of the cell the solid comes
//!   from; through a boundary only melt comes in.
//!
//! The heat follows f of the last iterate. What leaves a cell depends on its
//! own f; its slope joins that of the storage ([`crate::melting::Melt::refresh`]),
//! else a step in which the strand crosses a whole cell runs away.
//!
//! The heat stands in the accounts as `source`.

use foehncraft_core::exact::ExactSumIter as _;

use crate::melting::{FrontMethod, MeltingSettings, Model};
use crate::melting_front::Geometry;
use crate::scalar::RadiationRows;

/// The solid of a continuous casting.
#[derive(Debug, Clone)]
pub struct Strand {
    /// Its velocity (m/s).
    pub velocity: [f64; 3],
    geo: Geometry,
    /// The volume of strand that leaves each cell per time (m³/s).
    pub(crate) out: Vec<f64>,
}

impl Strand {
    /// A strand with the velocity `velocity` in the cells of `geo`.
    pub fn new(velocity: [f64; 3], geo: Geometry) -> Self {
        let ni = geo.neighbour.len();
        let out = (0..geo.ptr.len().saturating_sub(1))
            .map(|c| {
                let faces = &geo.faces[geo.ptr[c] as usize..geo.ptr[c + 1] as usize];
                let leaves = faces.iter().map(|&i| {
                    let i = i as usize;
                    let s = geo.area[i];
                    let q = velocity[0] * s[0] + velocity[1] * s[1] + velocity[2] * s[2];
                    let inward = i < ni && geo.owner[i] as usize != c;
                    if inward { -q } else { q }.max(0.0)
                });
                leaves.exact_sum()
            })
            .collect();
        Self { velocity, geo, out }
    }

    /// The latent heat (W) that the solid does not carry, per cell that has
    /// any, with the liquid fractions `f` and the material of every cell.
    pub(crate) fn heat<'a>(
        &self,
        f: &[f64],
        model: &dyn Fn(usize) -> Option<(&'a Model, f64)>,
    ) -> RadiationRows {
        let g = &self.geo;
        let v = self.velocity;
        let ni = g.neighbour.len();
        let through: Vec<f64> = (g.area.iter().enumerate())
            .map(|(i, s)| {
                let q = v[0] * s[0] + v[1] * s[1] + v[2] * s[2];
                let from = match (g.split[i], q >= 0.0) {
                    (_, true) => g.owner[i] as usize,
                    (false, false) => g.neighbour[i] as usize,
                    (true, false) => return 0.0,
                };
                q * (1.0 - f[from])
            })
            .collect();
        (0..f.len())
            .filter_map(|c| {
                let (m, rho) = model(c)?;
                let faces = &g.faces[g.ptr[c] as usize..g.ptr[c + 1] as usize];
                let out = (faces.iter())
                    .map(|&i| i as usize)
                    .map(|i| {
                        if i < ni && g.owner[i] as usize != c {
                            -through[i]
                        } else {
                            through[i]
                        }
                    })
                    .exact_sum();
                let q = rho * m.latent * out;
                (q != 0.0).then_some(((c as u32, q, 0.0), q))
            })
            .unzip()
    }
}

/// Checks `strand_velocity`.
pub fn validate(case: &crate::case::FlowCase, s: &MeltingSettings) -> anyhow::Result<()> {
    let Some(v) = s.strand_velocity else {
        return Ok(());
    };
    crate::need!(
        v.iter().all(|x| x.is_finite()),
        MELTING,
        "[energy.melting] strand_velocity needs three numbers (m/s)"
    );
    let melting = (case.fluid.material.as_ref())
        .and_then(|n| crate::materials::lookup(n, &case.materials).ok())
        .and_then(|m| m.melting.clone());
    crate::need!(
        melting.is_some(),
        MELTING,
        "[energy.melting] strand_velocity needs a material of [fluid] that melts: the strand is \
         the solid of the melt"
    );
    crate::need!(
        case.vof.is_empty()
            && s.front == FrontMethod::Enthalpy
            && s.casting.is_none()
            && s.pool.is_none()
            && melting.is_none_or(|m| m.solute.is_none()),
        MELTING_UNSUPPORTED,
        "[energy.melting] strand_velocity does not work with [vof], front = \"sharp\", \
         [energy.melting.casting], [energy.melting.pool] or a solute yet"
    );
    Ok(())
}
