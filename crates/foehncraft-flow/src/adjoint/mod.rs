//! The discrete adjoint of a steady laminar run (L17 stage A1): the
//! derivatives of monitors of a case by numbers of the same case.
//!
//! [`model`] borrows the mesh, the scheme and the boundary kinds of the
//! solver for the equations of [`foehncraft_adjoint`]; [`point`] copies its
//! inputs (properties, boundary values, sources) and its state. What the
//! residual does not cover is refused with ADJ001 and the reason, never
//! left out silently. The objectives are monitors ([`objective`]), the
//! parameters paths into the case file ([`parameters`]); [`run::solve`]
//! takes the flow to the solution of its equations and solves one adjoint
//! system per objective, [`run::check`] compares the derivatives with three
//! other ways to compute them.

pub mod objective;
pub mod parameters;
pub mod run;

use crate::diag::{self, Diagnostic};
use crate::simplec::{FaceVelocity, Flow};
use anyhow::Result;
use foehncraft_adjoint::model::{Inputs, Model, Vector};
use foehncraft_fv::solver::{LimiterKind, Scheme};
use foehncraft_kernels::local;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

/// `[adjoint]`: the derivatives of monitors by numbers of the case
/// (`foehn adjoint`, L17). A run of the flow alone does not read it.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct AdjointSection {
    /// The objectives: names of `[[monitor]]` tables, `<name>.x` for a
    /// component of a force. One linear solve each.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub objectives: Vec<String>,
    /// The parameters: keys of the case file that hold a number or a list
    /// of numbers (`fluid.viscosity`, `boundary.inlet.velocity[0]`,
    /// `constants.speed`). Their number costs almost nothing.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub parameters: Vec<String>,
    /// Reduction of the residual of the adjoint equations.
    pub tolerance: f64,
    /// Largest number of iterations of the linear solver per objective.
    pub max_iterations: usize,
    /// Directions the linear solver keeps before it restarts (memory: two
    /// copies of the unknowns each).
    pub restart: usize,
}

impl Default for AdjointSection {
    fn default() -> Self {
        Self {
            objectives: Vec::new(),
            parameters: Vec::new(),
            tolerance: 1e-8,
            max_iterations: 1000,
            restart: 100,
        }
    }
}

impl AdjointSection {
    /// True for a case without the table.
    pub fn is_empty(&self) -> bool {
        *self == Self::default()
    }

    /// The ranges of the numbers.
    pub fn validate(&self) -> Result<()> {
        let bad = |key: &str, what: &str| {
            Err(diag::err(
                Diagnostic::new(
                    diag::CASE_BAD_VALUE,
                    format!("[adjoint] {key} must be {what}"),
                )
                .key(format!("adjoint.{key}")),
            ))
        };
        if !(self.tolerance > 0.0 && self.tolerance < 1.0) {
            return bad("tolerance", "between 0 and 1");
        }
        if self.max_iterations == 0 {
            return bad("max_iterations", "at least 1");
        }
        if self.restart < 2 {
            return bad("restart", "at least 2");
        }
        Ok(())
    }
}

fn unsupported(what: &str) -> anyhow::Error {
    diag::err(Diagnostic::new(
        diag::ADJ_UNSUPPORTED,
        format!(
            "the adjoint (L17 stage A1) covers steady laminar flow of constant density on one \
             rank; this run has {what}"
        ),
    ))
}

/// Refuses a run whose equations the residual of the adjoint does not hold
/// (ADJ001).
pub fn supported(fl: &Flow) -> Result<()> {
    let m = &fl.settings.momentum;
    let blended = m.scheme == Scheme::Central && m.blending != crate::simplec::Blending::Constant;
    for (cond, what) in [
        (fl.transient, "time steps"),
        (fl.comm.is_some(), "several ranks"),
        (fl.turbulence.is_some(), "a turbulence model"),
        (fl.les.is_some(), "a subgrid model"),
        (
            fl.scalars.is_some() || fl.cht.is_some(),
            "transported scalars (energy or passive scalars)",
        ),
        (
            fl.density.is_some() || fl.compressible.is_some() || fl.phys.rho_var.is_some(),
            "a variable density",
        ),
        (fl.vof.is_some() || fl.two_fluid.is_some(), "two phases"),
        (!fl.periodic.is_empty(), "periodic boundaries"),
        (fl.disc.periodic != fl.disc.n_interior, "periodic faces"),
        (fl.conv.is_some(), "convective outlets"),
        (fl.frames.is_some(), "rotating zones"),
        (fl.porous.is_some(), "porous regions"),
        (fl.wedge_swirl.is_some(), "swirl in a wedge"),
        (
            fl.spray_momentum.is_some() || fl.spray_mass.is_some() || fl.fog_mass.is_some(),
            "a spray",
        ),
        (fl.volume_sources.is_some(), "volume sources"),
        (fl.buoyancy.is_some(), "buoyancy"),
        (!fl.sealed.is_empty(), "sealed faces"),
        (fl.grid.is_some(), "a moving mesh"),
        (!fl.part_references.is_empty(), "several closed fluid parts"),
        (
            blended,
            "a central blending that depends on the mesh or the flow",
        ),
        (
            matches!(
                m.limiter,
                LimiterKind::VenkatakrishnanWang | LimiterKind::BarthJespersen | LimiterKind::Mlp
            ) && m.scheme != Scheme::Upwind,
            "a limiter other than venkatakrishnan",
        ),
    ] {
        if cond {
            return Err(unsupported(what));
        }
    }
    Ok(())
}

/// The discrete problem of `fl` for the adjoint: its mesh, scheme and
/// boundary kinds.
pub fn model(fl: &Flow) -> Result<Model<'_>> {
    supported(fl)?;
    let (d, s) = (&fl.disc, &fl.settings);
    let m = &s.momentum;
    let bounded = s.face_velocity == FaceVelocity::Bounded;
    let limited = bounded || (m.scheme != Scheme::Upwind && m.limiter != LimiterKind::None);
    let model = Model {
        disc: d,
        lsq_p: &fl.lsq_p,
        mom_kind: &fl.bc.mom_kind,
        flux_kind: &fl.bc.flux_kind,
        ub_rule: &fl.bc.ub_rule,
        pb_rule: &fl.bc.pb_rule,
        u_mask: &fl.bc.u_zero_gradient,
        p_mask: &fl.bc.p_zero_gradient,
        // the arguments of `Flow::momentum_faces`
        scheme: local::Scheme {
            blend: if m.scheme == Scheme::Upwind { 0.0 } else { 1.0 },
            central: if m.scheme == Scheme::Central {
                m.central_blending
            } else {
                0.0
            },
            beta: if m.kinetic_energy_preserving {
                -1.0
            } else {
                m.central_bounding
            },
            nonorth: if s.nonorth_correction { 1.0 } else { 0.0 },
            convection: if fl.phys.convection { 1.0 } else { 0.0 },
            bounded,
        },
        eps2: if limited {
            d.venkat_eps2(m.limiter_k)
        } else {
            Vec::new()
        },
        // the row s (p − p₀) of the size of a continuity row, ρ V/μ (D of
        // a cell is about V/(μ Σ|S|²/(d·S)))
        reference: fl
            .reference_cell
            .map(|c| (c, fl.phys.rho * d.cell_volume[c] / fl.phys.mu)),
    };
    model.check()?;
    Ok(model)
}

/// The inputs of the equations of `fl` as they stand.
pub fn inputs(fl: &Flow) -> Result<Inputs<f64>> {
    let d = &fl.disc;
    let (nc, nf) = (d.n_cells, d.n_faces);
    let ph = &fl.phys;
    let b = fl.body_force();
    let mut source: Vec<[f64; 3]> = d.cell_volume.iter().map(|&v| b.map(|x| x * v)).collect();
    if let Some(s) = &ph.source {
        for (c, r) in source.iter_mut().enumerate() {
            for (r, s) in r.iter_mut().zip(s.iter()) {
                *r += s[c] * d.cell_volume[c];
            }
        }
    }
    let ub = &fl.bc.ub;
    Ok(Inputs {
        rho: vec![ph.rho; nf],
        mu: (0..nf).map(|f| ph.mu_at(f)).collect(),
        ub: (0..nf - d.n_interior)
            .map(|fb| [ub[0][fb], ub[1][fb], ub[2][fb]])
            .collect(),
        pset: fl.bc.pset.clone(),
        source,
        sink: ph
            .sink
            .as_ref()
            .map_or_else(|| vec![0.0; nc], |s| s.to_vec()),
        reference: 0.0,
    })
}

/// The inputs of the equations of a session, with the reference pressure of
/// the case.
pub(crate) fn inputs_of(s: &crate::session::Session) -> Result<Inputs<f64>> {
    let mut x = inputs(&s.fl)?;
    if s.fl.reference_cell.is_some() {
        x.reference = s.case().pressure.reference_value;
    }
    Ok(x)
}

/// The inputs and the state of `fl`: the point the adjoint linearises at.
pub fn point(fl: &mut Flow) -> Result<(Inputs<f64>, Vector<f64>)> {
    let mut x = inputs(fl)?;
    let f = fl.f;
    let u = f.u.all();
    let u = [
        fl.dev.download(u[0])?,
        fl.dev.download(u[1])?,
        fl.dev.download(u[2])?,
    ];
    let q = Vector {
        u: (0..fl.disc.n_cells)
            .map(|c| [u[0][c], u[1][c], u[2][c]])
            .collect(),
        p: fl.dev.download(f.p)?,
        m: fl.dev.download(f.mass_flux)?,
    };
    if let Some(c) = fl.reference_cell {
        x.reference = q.p[c];
    }
    Ok((x, q))
}
