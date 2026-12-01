//! Model-correction fields (D104): `[corrections]`.
//!
//! A per-cell multiplier β on the production of turbulence kinetic energy
//! and added sources of the momentum, k and ω (or ε) equations, given as a
//! number, an expression of x, y, z (D53) or a cell field of a VTKHDF file.
//! They are read once as input data, so a run stays reproducible (D31);
//! no model code is linked into the solver. A learned correction enters
//! the solver only this way, or through the stepping API, which sets the
//! same fields from arrays (D105, `beta` and `source_*` of a session).
//!
//! The correction acts inside the step as right-hand-side terms (the
//! indirect-corrector form of Wei, Franz, List & Thuerey 2025), not as a
//! state update after it:
//!
//! - **β** multiplies P_k where the model takes it: the production of the
//!   k equation, P_k → β P_k (k-ω SST and the k-ε family; in k-ε-ζ-f and
//!   the elliptic-blending model also the production in the ζ (φ)
//!   equation, which is P_k/k). Near walls the production that the wall
//!   treatment blends in, (1 − m) P_k + m P_wall, is multiplied as a
//!   whole. β = 1 is the model itself; β ≥ 0.
//! - **`k`, `omega` / `epsilon`**: sources per unit mass (m²/s³; 1/s² or
//!   m²/s⁴), split by sign into the rows (positive explicit, negative
//!   implicit), the same path as the manufactured solutions.
//! - **`momentum`**: a force per unit volume (N/m³) added to the body
//!   force; with it the body force goes the per-cell way of expressions.
//!
//! The fields are explicit kernel parameters in the sense of D59 (5), so
//! the adjoint (L17) can give dJ/dβ per cell (field inversion).

use crate::case::FlowCase;
use crate::diag::{self, Diagnostic};
use crate::expr::{Scalar, Vars, Vector};
use anyhow::Result;
use foehncraft_mesh::Geometry;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};

/// `[corrections]`: model-correction fields (D104), all off by default.
#[derive(Debug, Clone, Default, PartialEq, Deserialize, Serialize, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct CorrectionsSection {
    /// β on the production of k (-): a number or an expression of x, y, z
    /// (default 1, the model itself).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub production: Option<Scalar>,
    /// Added source of k per unit mass (m²/s³).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub k: Option<Scalar>,
    /// Added source of ω per unit mass (1/s²), k-ω models.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub omega: Option<Scalar>,
    /// Added source of ε per unit mass (m²/s⁴), k-ε models.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub epsilon: Option<Scalar>,
    /// Added momentum source (N/m³), three components.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub momentum: Option<Vector>,
    /// A VTKHDF file on the mesh of the case (a result of a run of it, or a
    /// file written for it) whose cell fields give the corrections:
    /// `beta`, `source_k`, `source_omega` or `source_epsilon`,
    /// `source_momentum_x`, `_y`, `_z` (any of them; relative to the case
    /// file). A field in the file and a key above for the same quantity is
    /// an error.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub file: Option<PathBuf>,
}

impl CorrectionsSection {
    /// True without `[corrections]`.
    pub fn is_default(&self) -> bool {
        *self == Self::default()
    }

    /// Some correction of the turbulence equations.
    pub fn turbulence(&self) -> bool {
        self.production.is_some()
            || self.k.is_some()
            || self.omega.is_some()
            || self.epsilon.is_some()
            || self.file.is_some()
    }

    /// A momentum correction (by key; a file is known after reading it).
    pub fn momentum(&self) -> bool {
        self.momentum.is_some() || self.file.is_some()
    }
}

fn err(msg: String) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::COR_INVALID, msg).key("corrections"))
}

/// The cell values of the corrections on a mesh.
#[derive(Debug, Clone, Default)]
pub struct Fields {
    /// β per cell.
    pub beta: Option<Vec<f64>>,
    /// Source of k per cell.
    pub k: Option<Vec<f64>>,
    /// Source of the second turbulence variable per cell.
    pub second: Option<Vec<f64>>,
    /// Momentum source per cell.
    pub momentum: Option<[Vec<f64>; 3]>,
}

/// The file of `[corrections] file` (relative to the case file, resolved
/// when the case is read).
pub fn file_path(case: &FlowCase) -> Option<PathBuf> {
    case.corrections.file.clone()
}

#[cfg(feature = "hdf5")]
fn read_file(path: &Path, names: &[&str]) -> Result<Vec<Option<Vec<f64>>>> {
    use foehncraft_mesh::format::vtkhdf;
    let have =
        vtkhdf::cell_field_names(path).map_err(|e| err(format!("{}: {e}", path.display())))?;
    let wanted: Vec<&str> = names
        .iter()
        .copied()
        .filter(|n| have.iter().any(|h| h == n))
        .collect();
    if wanted.is_empty() {
        return Err(err(format!(
            "{} has none of the correction fields {} (it has: {})",
            path.display(),
            names.join(", "),
            have.join(", ")
        )));
    }
    let read = vtkhdf::read_cell_fields(path, &wanted)
        .map_err(|e| err(format!("{}: {e}", path.display())))?;
    Ok(names
        .iter()
        .map(|n| wanted.iter().position(|w| w == n).map(|i| read[i].clone()))
        .collect())
}

#[cfg(not(feature = "hdf5"))]
fn read_file(path: &Path, _names: &[&str]) -> Result<Vec<Option<Vec<f64>>>> {
    Err(err(format!(
        "{}: correction fields from a VTKHDF file need the `hdf5` feature",
        path.display()
    )))
}

/// The value of `s` in every cell (`key` for the messages).
fn cells(case: &FlowCase, s: &Scalar, key: &str, geo: &Geometry, nc: usize) -> Result<Vec<f64>> {
    let v = crate::expr::value(s, &case.env()?, Vars::SPACE, key)?;
    let out: Vec<f64> = (0..nc).map(|c| v.at(geo.cell_centroid[c], 0.0)).collect();
    if let Some(c) = out.iter().position(|x| !x.is_finite()) {
        return Err(diag::err(
            Diagnostic::new(
                diag::EXPR_VALUE,
                format!(
                    "{key} is not finite at the centroid {:?} of cell {c}",
                    geo.cell_centroid[c]
                ),
            )
            .key(key.to_string()),
        ));
    }
    Ok(out)
}

/// The correction fields of `case` on the cells of `geo` (`nc` cells, the
/// whole mesh of the case: a file is in its cell order).
pub fn fields(case: &FlowCase, geo: &Geometry, nc: usize) -> Result<Fields> {
    let c = &case.corrections;
    if c.is_default() {
        return Ok(Fields::default());
    }
    let eps = crate::turbulence::equations(case.turbulence.model).get(1) == Some(&"epsilon");
    if c.omega.is_some() && (eps || case.turbulence.is_laminar()) {
        return Err(err(
            "`corrections.omega` needs a k-ω model; the case has none".into(),
        ));
    }
    if c.epsilon.is_some() && !eps {
        return Err(err(
            "`corrections.epsilon` needs a k-ε model; the case has none".into(),
        ));
    }
    let mut f = Fields {
        beta: c
            .production
            .as_ref()
            .map(|s| cells(case, s, "corrections.production", geo, nc))
            .transpose()?,
        k: c.k
            .as_ref()
            .map(|s| cells(case, s, "corrections.k", geo, nc))
            .transpose()?,
        second: match (&c.omega, &c.epsilon) {
            (Some(s), _) => Some(cells(case, s, "corrections.omega", geo, nc)?),
            (_, Some(s)) => Some(cells(case, s, "corrections.epsilon", geo, nc)?),
            _ => None,
        },
        momentum: match &c.momentum {
            Some(v) => Some([
                cells(case, &v[0], "corrections.momentum[0]", geo, nc)?,
                cells(case, &v[1], "corrections.momentum[1]", geo, nc)?,
                cells(case, &v[2], "corrections.momentum[2]", geo, nc)?,
            ]),
            None => None,
        },
    };
    if let Some(path) = file_path(case) {
        let second = if eps {
            "source_epsilon"
        } else {
            "source_omega"
        };
        let names = [
            "beta",
            "source_k",
            second,
            "source_momentum_x",
            "source_momentum_y",
            "source_momentum_z",
        ];
        let mut read = read_file(&path, &names)?;
        for (n, v) in names.iter().zip(&read) {
            if let Some(v) = v
                && v.len() != nc
            {
                return Err(err(format!(
                    "{}: field `{n}` has {} values; the mesh of the case has {nc} cells",
                    path.display(),
                    v.len()
                )));
            }
        }
        let mut take = |slot: &mut Option<Vec<f64>>, i: usize, key: &str| -> Result<()> {
            if let Some(v) = read[i].take() {
                if slot.is_some() {
                    return Err(err(format!(
                        "`{}` of {} and the key `corrections.{key}` give the same correction",
                        names[i],
                        path.display()
                    )));
                }
                *slot = Some(v);
            }
            Ok(())
        };
        take(&mut f.beta, 0, "production")?;
        take(&mut f.k, 1, "k")?;
        take(&mut f.second, 2, if eps { "epsilon" } else { "omega" })?;
        let m: Vec<Option<Vec<f64>>> = (3..6).map(|i| read[i].take()).collect();
        if m.iter().any(Option::is_some) {
            if f.momentum.is_some() {
                return Err(err(format!(
                    "the momentum sources of {} and the key `corrections.momentum` give the same correction",
                    path.display()
                )));
            }
            let mut it = m.into_iter().map(|v| v.unwrap_or_else(|| vec![0.0; nc]));
            f.momentum = Some([
                it.next().unwrap_or_default(),
                it.next().unwrap_or_default(),
                it.next().unwrap_or_default(),
            ]);
        }
    }
    if let Some(b) = &f.beta
        && let Some(c) = b.iter().position(|&x| x.is_nan() || x < 0.0)
    {
        return Err(err(format!(
            "β = {} in cell {c}: the production multiplier must be >= 0",
            b[c]
        )));
    }
    if (f.beta.is_some() || f.k.is_some() || f.second.is_some()) && case.turbulence.is_laminar() {
        return Err(err(
            "corrections of the turbulence equations need a turbulence model; the case is laminar"
                .into(),
        ));
    }
    Ok(f)
}

/// The momentum source of the corrections (N/m³) per cell, if any.
pub fn momentum(case: &FlowCase, geo: &Geometry, nc: usize) -> Result<Option<[Vec<f64>; 3]>> {
    if !case.corrections.momentum() {
        return Ok(None);
    }
    Ok(fields(case, geo, nc)?.momentum)
}

/// True when the corrections hold a momentum source (reads the file).
pub fn has_momentum(case: &FlowCase, geo: &Geometry, nc: usize) -> Result<bool> {
    Ok(momentum(case, geo, nc)?.is_some())
}

/// Attaches the corrections of the turbulence equations to the solver
/// (after the turbulence model).
pub fn attach(
    fl: &mut crate::simplec::Flow,
    case: &FlowCase,
    geo: &Geometry,
    nc: usize,
) -> Result<()> {
    if !case.corrections.turbulence() {
        return Ok(());
    }
    let f = fields(case, geo, nc)?;
    apply(fl, f.beta.as_deref(), f.k.as_deref(), f.second.as_deref())
}

/// Sets β and the turbulence sources of a solver (any of them).
pub fn apply(
    fl: &mut crate::simplec::Flow,
    beta: Option<&[f64]>,
    k: Option<&[f64]>,
    second: Option<&[f64]>,
) -> Result<()> {
    if beta.is_none() && k.is_none() && second.is_none() {
        return Ok(());
    }
    let nc = fl.disc.n_cells;
    let (dev, t) = fl.device_and_turbulence();
    let Some(t) = t else {
        return Err(err(
            "corrections of the turbulence equations need a turbulence model; the case is laminar"
                .into(),
        ));
    };
    if let Some(b) = beta {
        t.set_production_multiplier(dev, b)?;
    }
    if k.is_some() || second.is_some() {
        let (old_k, old_w) = t.added_sources(dev)?;
        let zero = vec![0.0; nc];
        let sk = k.map_or(old_k.unwrap_or_else(|| zero.clone()), <[f64]>::to_vec);
        let sw = second.map_or(old_w.unwrap_or(zero), <[f64]>::to_vec);
        t.set_added_sources(dev, &sk, &sw)?;
    }
    Ok(())
}
