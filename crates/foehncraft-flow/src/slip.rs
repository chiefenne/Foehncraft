//! Partial slip at walls for thick liquids (step 41): pastes, melts and
//! rubber slide along a wall, held back by a friction.
//!
//! ```toml
//! [boundary.plate]
//! type = "wall"
//! [boundary.plate.slip]
//! friction = 2.0e5        # β in τ = β s (Pa s/m), or
//! # consistency = 1.0e6   # k and
//! # index = 0.5           # m of τ = k sᵐ
//! ```
//!
//! s is the speed of the liquid against the wall, τ the shear stress between
//! the two. The slip length of a Newtonian liquid is b = μ/β. A law measured
//! as s = B τᵖ has k = B^(−1/p) and m = 1/p.
//!
//! The speed of the liquid at the wall comes from the liquid alone, by the
//! linear extrapolation of the cells, and the law gives the friction at that
//! speed, a force in the momentum equations
//! ([`foehncraft_kernels::wall_slip`]). Navier's law is older than
//! numerics (1823); the discretisation is that of an outlet, whose face value
//! is extrapolated in the same way, with a traction in place of none. What the
//! patent search of 2027-01-01 ruled out: a wall velocity mixed from the
//! speed at a distance d and that of the wall with a weight from the viscosity,
//! d and the friction (US 9,135,380 and its family), and a slip speed from the
//! volume fractions of several materials (JP 7743747).
//!
//! `[energy] viscous_heating` heats the cells at the wall with τ s.

use crate::bc::BoundaryCondition;
use crate::case::FlowCase;
use crate::device::{Buf, WallSlipOps};
use crate::simplec::{Flow, Solution};
use anyhow::Result;
use foehncraft_kernels::wall_slip as k;
use foehncraft_mesh::{Geometry, Mesh};
use serde::{Deserialize, Serialize};
use std::sync::Arc;

/// `[boundary.<name>.slip]`: the friction between a wall and the liquid that
/// slides along it.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SlipSection {
    /// β of Navier's law τ = β s (Pa s/m).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub friction: Option<f64>,
    /// k of the law τ = k sᵐ (Pa (s/m)ᵐ), in place of `friction`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub consistency: Option<f64>,
    /// m of the law τ = k sᵐ.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub index: Option<f64>,
}

impl SlipSection {
    /// k and m of the law.
    pub fn law(&self) -> (f64, f64) {
        match self.friction {
            Some(b) => (b, 1.0),
            None => (self.consistency.unwrap_or(0.0), self.index.unwrap_or(1.0)),
        }
    }

    /// The speed (m/s) at which the liquid slides under the stress `tau`
    /// (Pa).
    pub fn speed(&self, tau: f64) -> f64 {
        let (k, m) = self.law();
        (tau / k).powf(1.0 / m)
    }
}

/// Below this speed (m/s) the power law is smooth: a slip of a nanometre per
/// second is none.
const FLOOR: f64 = 1e-9;

/// Beside a gas ([vof]) a fluid sticks where the friction is this many times
/// stiffer than its own hold on the wall, μ D; the slip left out is then below
/// 1/20 of the speed in the cell at the wall. Without a gas nothing needs
/// it, and every slip counts.
const HOLD: f64 = 20.0;

/// The laws of the walls and their arrays.
#[derive(Debug, Clone)]
pub struct Slip {
    law: [Vec<f64>; 2],
    /// [`HOLD`] beside a gas, else ∞.
    hold: f64,
    bufs: Option<[Buf; 3]>,
}

impl Slip {
    /// The implicit part of the friction per cell, for the momentum rows.
    pub(crate) fn sink(&self) -> Option<Buf> {
        self.bufs.map(|b| b[2])
    }
}

/// The slipping walls of a solution, for what is made from it.
#[derive(Debug, Clone)]
pub struct SlipWalls {
    /// k (below 0: no slip law) and m per boundary face.
    law: [Vec<f64>; 2],
    hold: f64,
    /// The velocity of the wall per boundary face.
    wall: [Vec<f64>; 3],
}

/// Checks the slip tables of a case.
pub fn validate(case: &FlowCase) -> Result<()> {
    let mut any = false;
    for (name, bc) in &case.boundary {
        let Some(s) = bc.slip() else { continue };
        any = true;
        let pair = s.consistency.is_some() && s.index.is_some();
        crate::need!(
            if s.friction.is_some() {
                s.consistency.is_none() && s.index.is_none()
            } else {
                pair
            },
            SLIP,
            "[boundary.{name}.slip] takes `friction` (stress = friction · speed), or \
             `consistency` and `index` (stress = consistency · speed^index)"
        );
        let (k, m) = s.law();
        crate::need!(
            k.is_finite() && k >= 0.0,
            SLIP,
            "[boundary.{name}.slip] the friction must be a number ≥ 0, not {k}"
        );
        crate::need!(
            (0.1..=3.0).contains(&m),
            SLIP,
            "[boundary.{name}.slip] index = {m}: between 0.1 and 3"
        );
        crate::need!(
            !bc.has_wall_mass_flux(),
            SLIP_UNSUPPORTED,
            "[boundary.{name}.slip] does not work yet with: a `mass_flux` through the wall"
        );
    }
    if !any {
        return Ok(());
    }
    if let Some(crate::analytic::Analytic::LawSlit { .. }) = case.analytic {
        let mut walls = (case.boundary.values())
            .filter(|b| matches!(b, BoundaryCondition::Wall { .. }))
            .map(BoundaryCondition::slip);
        let first = walls.next();
        crate::need!(
            walls.all(|w| Some(w) == first),
            SLIP,
            "[analytic] type = \"law-slit\" needs the same slip law on both walls"
        );
    }
    use crate::transient::TimeScheme;
    let mut no: Vec<&str> = Vec::new();
    let mut add = |on: bool, what: &'static str| {
        if on {
            no.push(what);
        }
    };
    add(
        case.turbulence.model != crate::turbulence::TurbulenceModel::Laminar,
        "a turbulence model",
    );
    add(case.les.is_some(), "[les]");
    add(!case.two_fluid.is_empty(), "[two_fluid]");
    add(crate::density::wanted(case), "a variable density");
    add(!case.immersed.is_empty(), "[immersed] bodies");
    add(
        !crate::melting::regions(case).is_empty()
            || case.vof.phase.iter().any(|p| p.melting.is_some()),
        "a material that melts",
    );
    add(
        case.time
            .as_ref()
            .is_some_and(|t| t.scheme.is_runge_kutta() || t.scheme == TimeScheme::CrankNicolson),
        "a Runge–Kutta or the Crank–Nicolson scheme",
    );
    add(
        case.solver.algorithm(case.time.is_some()) == crate::simplec::Algorithm::Coupled,
        "the coupled algorithm ([solver] algorithm = \"coupled\")",
    );
    crate::need!(
        no.is_empty(),
        SLIP_UNSUPPORTED,
        "partial slip at a wall ([boundary.<name>.slip]) does not work yet with: {}",
        no.join("; ")
    );
    Ok(())
}

/// Gives `fl` the slip laws of the case (nothing without one).
pub fn attach(fl: &mut Flow, case: &FlowCase, mesh: &Mesh) -> Result<()> {
    if case.boundary.values().all(|b| b.slip().is_none()) {
        return Ok(());
    }
    crate::need!(
        fl.dev.comm().is_none(),
        SLIP_UNSUPPORTED,
        "partial slip at a wall ([boundary.<name>.slip]) does not work yet with: several ranks"
    );
    let ni = mesh.n_interior_faces();
    let nb = fl.disc.n_faces - ni;
    let mut law = [vec![-1.0; nb], vec![1.0; nb]];
    for p in &mesh.boundaries {
        let Some((k, m)) = (case.boundary.get(&p.name))
            .and_then(BoundaryCondition::slip)
            .map(SlipSection::law)
        else {
            continue;
        };
        for f in p.range() {
            law[0][f - ni] = k;
            law[1][f - ni] = m;
        }
    }
    let b = [
        fl.dev.alloc(nb)?,
        fl.dev.alloc(nb)?,
        fl.dev.alloc(fl.disc.n_cells)?,
    ];
    fl.dev.upload(b[0], &law[0])?;
    fl.dev.upload(b[1], &law[1])?;
    fl.dev.fill(b[2], 0.0)?;
    fl.slip = Some(Slip {
        law,
        hold: if case.vof.phase.is_empty() {
            f64::INFINITY
        } else {
            HOLD
        },
        bufs: Some(b),
    });
    Ok(())
}

fn step(fl: &mut Flow, op: u64, laplacian: bool) -> Result<()> {
    let Some((hold, [a, b, sink])) = fl.slip.as_ref().and_then(|s| Some((s.hold, s.bufs?))) else {
        return Ok(());
    };
    fl.dev.wall_slip(&WallSlipOps {
        op,
        law: [a, b],
        floor: FLOOR,
        hold,
        laplacian,
        u: fl.f.u,
        grad_u: fl.f.grad_u,
        wall: fl.f.ub_set,
        cp: fl.w.cp,
        ub: fl.f.ub,
        sink,
        bf: fl.w.bf,
    })
}

/// The velocity of the liquid at the walls where it slips into the boundary
/// velocity, after the other boundary values.
pub(crate) fn velocity(fl: &mut Flow) -> Result<()> {
    step(fl, k::SLIP_VELOCITY, false)
}

/// The friction of those walls into the face coefficients and the sink of
/// the momentum rows; `laplacian`: the rows have ∇·(μ ∇u) without the
/// transposed part.
pub(crate) fn friction(fl: &mut Flow, laplacian: bool) -> Result<()> {
    step(fl, k::SLIP_CELLS, laplacian)?;
    step(fl, k::SLIP_FORCE, laplacian)
}

/// What the output needs of the walls.
pub(crate) fn refresh_fields(fl: &mut Flow) -> Result<()> {
    let Some((law, hold)) = fl.slip.as_ref().map(|s| (s.law.clone(), s.hold)) else {
        return Ok(());
    };
    let w = fl.f.ub_set;
    let wall = [
        fl.dev.download(w.x)?,
        fl.dev.download(w.y)?,
        fl.dev.download(w.z)?,
    ];
    fl.phys.wall_slip = Some(Arc::new(SlipWalls { law, hold, wall }));
    Ok(())
}

/// The slip and the friction force on the wall of the boundary face `f` of a
/// solution; `None` where the liquid sticks.
pub(crate) fn of_face(fl: &Solution, geo: &Geometry, f: usize, ni: usize) -> Option<k::SlipFace> {
    let w = fl.phys.wall_slip.as_deref()?;
    let fb = f - ni;
    let (kf, m) = (w.law[0][fb], w.law[1][fb]);
    if kf < 0.0 {
        return None;
    }
    let c = fl.disc.owner[f] as usize;
    let (xf, xc) = (geo.face_centroid[f], geo.cell_centroid[c]);
    let mut u = fl.u.get(c);
    for (i, ui) in u.iter_mut().enumerate() {
        let g = fl.grad_u[i].get(c);
        *ui += (0..3).map(|j| g[j] * (xf[j] - xc[j])).sum::<f64>();
    }
    let v = [w.wall[0][fb], w.wall[1][fb], w.wall[2][fb]];
    let law = k::Law {
        k: kf,
        m,
        floor: FLOOR,
        hold: w.hold * fl.mu_eff_at(f) * fl.disc.dgeo[f],
    };
    Some(law.face(geo.face_area[f], u, v)).filter(|q| !q.sticks)
}

/// The heat of the friction at the walls per cell (W/m³), at the velocity of
/// now: all of it goes into the liquid.
pub(crate) fn friction_heat(fl: &mut Flow) -> Result<Option<Vec<f64>>> {
    let Some(law) = fl.slip.as_ref().map(|s| s.law.clone()) else {
        return Ok(None);
    };
    let mut down = |b: crate::device::Buf3| -> Result<[Vec<f64>; 3]> {
        Ok([
            fl.dev.download(b.x)?,
            fl.dev.download(b.y)?,
            fl.dev.download(b.z)?,
        ])
    };
    let (ub, wall) = (down(fl.f.ub)?, down(fl.f.ub_set)?);
    let d = &fl.disc;
    let ni = d.n_faces - ub[0].len();
    let mut heat = vec![0.0; d.n_cells];
    for (fb, (&kf, &m)) in law[0].iter().zip(&law[1]).enumerate() {
        if kf < 0.0 {
            continue;
        }
        let at = |v: &[Vec<f64>; 3]| [v[0][fb], v[1][fb], v[2][fb]];
        let s = d.face_area.get(ni + fb);
        // (a fluid that sticks has û = V: no slip, no heat)
        let law = k::Law {
            k: kf,
            m,
            floor: FLOOR,
            hold: f64::INFINITY,
        };
        let q = law.face(s, at(&ub), at(&wall));
        let c = d.owner[ni + fb] as usize;
        heat[c] += (0..3).map(|i| q.force[i] * q.slip[i]).sum::<f64>() / d.cell_volume[c];
    }
    Ok(Some(heat))
}
