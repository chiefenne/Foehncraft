//! Resin infusion (step 41, stage P8, D-NEW): two phases that share a
//! preform of dry fibres, `[vof.preform]`.
//!
//! The preform fills the whole mesh. **u** is the superficial (Darcy)
//! velocity, the volume of fluid per area of preform. Two things change:
//!
//! - The fibres hold the fluid: −(μ/K) **u** per volume, with the viscosity
//!   μ = α μ₁ + (1 − α) μ₂ of the cell. Across a front that crosses the flow
//!   this is exact, because the pressure drops of the two parts add up. It
//!   stands implicitly in the momentum rows, as the drag of a porous region
//!   does ([`crate::porous`]).
//! - The front runs faster than **u**, for the fibres take up room:
//!   φ ∂α/∂t + ∇·(α **u**) = 0 with the porosity φ. With one φ for the whole
//!   mesh that is the equation without fibres over a step Δt/φ.
//!
//! The volumes of `vof.csv` are volumes of filled preform; φ times them is
//! the resin.

use crate::diag::{self, Diagnostic};
use crate::expr::Scalar;
use anyhow::Result;
use foehncraft_mesh::Geometry;
use serde::{Deserialize, Serialize};

/// `[vof.preform]`: dry fibres that fill the whole mesh.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PreformSection {
    /// The share φ of the volume that the fibres leave open (0 to 1).
    pub porosity: f64,
    /// Permeability K (m²): a number, or an expression of x, y, z (a layer
    /// of flow mesh, a gap along an edge).
    pub permeability: Scalar,
}

/// The preform of a run.
#[derive(Debug, Clone)]
pub(crate) struct Preform {
    /// φ.
    pub porosity: f64,
    /// V/K per cell (m).
    resistance: Vec<f64>,
}

fn bad(key: &str, msg: String) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::VOF_CONFIG, msg).key(format!("vof.preform.{key}")))
}

/// The checks of `[vof.preform]` that need no mesh.
pub(crate) fn validate(case: &crate::case::FlowCase, s: &PreformSection) -> Result<()> {
    if !(s.porosity > 0.0 && s.porosity <= 1.0) {
        return Err(bad(
            "porosity",
            format!("[vof.preform] porosity {} must be in (0, 1]", s.porosity),
        ));
    }
    if let Some(k) = s.permeability.number()
        && !(k > 0.0 && k.is_finite())
    {
        return Err(bad(
            "permeability",
            format!("[vof.preform] permeability {k:e} must be > 0 (m²)"),
        ));
    }
    let v = &case.vof;
    let mut no: Vec<&str> = Vec::new();
    if v.phase.iter().any(|p| p.rheology.is_some()) {
        no.push("a viscosity law (give `viscosity`)");
    }
    if v.phase.iter().any(|p| p.melting.is_some()) {
        no.push("a phase that melts");
    }
    if v.phase_change.is_some() {
        no.push("[vof.phase_change]");
    }
    if v.venting.is_some() {
        no.push("[vof.venting]");
    }
    if case.energy.is_some() {
        no.push("[energy] (the heat of the fibres is not in it)");
    }
    if !case.scalars.is_empty() {
        no.push("[scalars]");
    }
    if case.turbulence.model != crate::turbulence::TurbulenceModel::Laminar {
        no.push("a turbulence model");
    }
    if !no.is_empty() {
        return Err(diag::err(Diagnostic::new(
            diag::VOF_UNSUPPORTED,
            format!(
                "[vof.preform] does not work with {} in this version",
                no.join(", ")
            ),
        )));
    }
    Ok(())
}

impl Preform {
    /// The preform of `case` in the first `n` cells of the mesh.
    pub(crate) fn new(
        case: &crate::case::FlowCase,
        s: &PreformSection,
        geo: &Geometry,
        n: usize,
    ) -> Result<Self> {
        let key = "vof.preform.permeability";
        let k = crate::expr::value(&s.permeability, &case.env()?, crate::expr::Vars::SPACE, key)?;
        let resistance = (geo.cell_centroid.iter().zip(&geo.cell_volume).take(n))
            .map(|(x, v)| {
                let k = k.at(*x, 0.0);
                if k > 0.0 && k.is_finite() {
                    Ok(v / k)
                } else {
                    Err(bad(
                        "permeability",
                        format!("[vof.preform] permeability {k:e} at {x:?} must be > 0 (m²)"),
                    ))
                }
            })
            .collect::<Result<_>>()?;
        Ok(Self {
            porosity: s.porosity,
            resistance,
        })
    }

    /// μV/K per cell (kg/s) with the volume fraction `alpha` of the phase of
    /// viscosity `mu[0]`.
    pub(crate) fn drag(&self, alpha: &[f64], mu: [f64; 2]) -> Vec<f64> {
        (self.resistance.iter().zip(alpha))
            .map(|(r, a)| r * (a * mu[0] + (1.0 - a) * mu[1]))
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_drag_adds_up_across_a_front() {
        let p = Preform {
            porosity: 0.5,
            resistance: vec![2.0, 2.0, 2.0],
        };
        // half a cell of resin and half a cell of air: the mean of both
        assert_eq!(p.drag(&[1.0, 0.5, 0.0], [0.1, 0.0]), vec![0.2, 0.1, 0.0]);
    }
}
