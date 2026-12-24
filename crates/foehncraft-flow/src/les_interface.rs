//! Large-eddy simulation of two fluids by the volume of fluid (step 38,
//! LM3, D490 and D491): `[les.interface]` and the one-equation model
//! `[les] model = "k-equation"`.
//!
//! ```toml
//! [les]
//! model = "k-equation"       # or an equation-free model of `[les]`
//!
//! [les.k_equation]           # optional
//! dissipation = 1.048        # C_ε of ε = C_ε k^{3/2}/Δ
//! initial = 1e-4             # k at the start (m²/s²); default: in balance
//! inflow = 0.0               # k of the fluid that comes in (m²/s²)
//!
//! [les.interface]            # optional, with [vof]
//! volume_fraction_flux = "scale-similarity"   # none (default) | scale-similarity | bimodal
//! surface_tension = "scale-similarity"        # none (default) | scale-similarity
//! damping = 1.0              # C of the damping of ν_sgs near the interface (default: off)
//! damping_side = "air"       # the phase it acts in (default: both)
//! central_blending = 0.5     # the central fraction at the interface, at most
//! ```
//!
//! `[les]` with `[vof]` works without this section: the subgrid stress
//! takes the density and the viscosity of the mixture of each face. The
//! section adds the terms that only an interface has, each behind its own
//! switch (kernels [`foehncraft_kernels::turb::sgs_interface`]):
//!
//! - **the subgrid flux of the volume fraction**, once per time step after
//!   the advection of α with the velocity of the last level. Its face
//!   fluxes J_f are limited so that α stays between 0 and 1 (Zalesak 1979)
//!   and conserve the volume of both phases to round-off. They carry mass,
//!   (ρ₁ − ρ₂) J_f, which the momentum, k and the passive scalars are
//!   convected with too, as with the fluxes of the advection: without it
//!   the heavy fluid would arrive with the momentum of the light one. The
//!   velocity is the volume-filtered one, so its fluxes stay divergence-free
//!   and the pressure equation does not change;
//! - **the subgrid surface tension**, a force per cell, taken to the faces
//!   as a jump of the pressure like the resolved one, so that the discrete
//!   balance of pressure and force holds;
//! - **the damping of ν_sgs** towards the interface;
//! - **the central fraction at the interface**, where the density jumps.
//!
//! **The k equation** (Yoshizawa & Horiuti 1985)
//!
//!   ∂(ρk)/∂t + ∇·(ρuk) = ∇·((μ + ρν)∇k) + ρν 2S:S − ρC_ε k^{3/2}/Δ + P,
//!
//! ν = C_k Δ √k, is solved in every outer iteration after the pressure
//! corrections with the time scheme of the turbulence models (first-order,
//! then second-order backward differences), clipped linear upwind and k = 0
//! at walls. P is the work on the subgrid motion of the terms above: of the
//! subgrid surface tension ⟨f·u⟩ − ⟨f⟩·⟨u⟩, and of gravity on the subgrid
//! mass flux, (ρ₁ − ρ₂) g·τ_α, each with its switch.

use crate::case::FlowCase;
use crate::device::{
    Buf, Buf3, FlowDevice, ScalarFaceArgs, ScalarRowArgs, ScalarTime, SgsInterfaceBufs,
    SgsInterfaceOp as Op,
};
use crate::diag::{self, Diagnostic};
use anyhow::Result;
use foehncraft_fv::disc::Discretisation;
use foehncraft_fv::problem::BoundaryKind;
use foehncraft_fv::solver::Preconditioner;
use foehncraft_kernels::turb::sgs_interface as ks;
use foehncraft_mesh::{Geometry, Mesh};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

/// The model of the subgrid flux of the volume fraction.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum AlphaFlux {
    /// None: the advection of the resolved velocity alone.
    #[default]
    None,
    /// Scale similarity between the cell and its neighbours.
    ScaleSimilarity,
    /// Two phases on the two sides of a plane, ½ α(1 − α) Δ (n·∇)u.
    Bimodal,
}

/// The model of the subgrid surface tension.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum Tension {
    /// None: the resolved surface tension alone.
    #[default]
    None,
    /// Scale similarity with means weighted by the interface area.
    ScaleSimilarity,
}

/// `[les.interface]`: the subgrid terms of a large-eddy simulation with
/// `[vof]`.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct InterfaceSection {
    /// The subgrid flux of the volume fraction: `none` (default),
    /// `scale-similarity` or `bimodal`.
    #[serde(default)]
    pub volume_fraction_flux: AlphaFlux,
    /// Its coefficient (default: 1 of the scale similarity, 0.5 of the
    /// bimodal model, the values that a smooth field and a plane give).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub flux_constant: Option<f64>,
    /// The subgrid surface tension: `none` (default) or `scale-similarity`.
    #[serde(default)]
    pub surface_tension: Tension,
    /// Its coefficient (default 1).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tension_constant: Option<f64>,
    /// C of the damping of ν_sgs near the interface, 1 − exp(−(d/(C Δ))²)
    /// with the distance d to the interface (default: no damping).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub damping: Option<f64>,
    /// The name of the phase in which the damping acts (default: both).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub damping_side: Option<String>,
    /// The central fraction of the momentum convection (0 to 1) at the
    /// interface, at most (default: as everywhere); with
    /// `[solver.momentum] scheme = "central"`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub central_blending: Option<f64>,
}

/// `[les.k_equation]`: the settings of `model = "k-equation"`.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct KEquationSection {
    /// C_ε of the dissipation C_ε k^{3/2}/Δ (1.048).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dissipation: Option<f64>,
    /// k at the start (m²/s²); default: where production and dissipation
    /// balance in the start field, (C_k/C_ε) Δ² 2S:S.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub initial: Option<f64>,
    /// k of the fluid that comes in through inlets (m²/s², default 0).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub inflow: Option<f64>,
}

/// The floor of k (m²/s²).
const K_FLOOR: f64 = 1e-14;

fn bad(key: &str, msg: impl Into<String>) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::LES_INPUT, msg).key(key))
}

fn positive(key: &str, v: Option<f64>) -> Result<()> {
    match v {
        Some(v) if !(v > 0.0 && v.is_finite()) => Err(bad(key, "must be a number > 0")),
        _ => Ok(()),
    }
}

/// What `[les]` with `[vof]` refuses (LES001), if anything.
pub(crate) fn refused(case: &FlowCase) -> Option<&'static str> {
    if case.vof.is_empty() {
        return None;
    }
    let les = case.les.as_ref()?;
    if les.dynamic.is_some() {
        return Some("[vof] and the dynamic procedure ([les.dynamic])");
    }
    if les.wall_model.is_some() {
        return Some("[vof] and the wall model ([les.wall_model])");
    }
    None
}

/// Checks `[les.interface]` and `[les.k_equation]` without the mesh.
pub(crate) fn validate(case: &FlowCase) -> Result<()> {
    let Some(les) = &case.les else {
        return Ok(());
    };
    let k_model = les.model == crate::les::SgsModel::KEquation;
    if let Some(k) = &les.k_equation {
        if !k_model {
            return Err(bad(
                "les.k_equation",
                "only model = \"k-equation\" takes these settings",
            ));
        }
        positive("les.k_equation.dissipation", k.dissipation)?;
        for (key, v) in [("initial", k.initial), ("inflow", k.inflow)] {
            if v.is_some_and(|v| !(v >= 0.0 && v.is_finite())) {
                return Err(bad(
                    &format!("les.k_equation.{key}"),
                    "must be a number >= 0",
                ));
            }
        }
    }
    if k_model {
        let what = if les.dynamic.is_some() {
            Some("the dynamic procedure ([les.dynamic])")
        } else if les.wall_model.is_some() {
            Some("the wall model ([les.wall_model])")
        } else if !case.sliding.is_empty() {
            Some("a sliding mesh ([[sliding]])")
        } else if case.mesh_motion.is_some() || case.engine.is_some() || !case.bodies.is_empty() {
            Some("a mesh that moves")
        } else if case
            .time
            .as_ref()
            .is_some_and(|t| t.scheme.is_runge_kutta())
        {
            Some("a Runge–Kutta scheme")
        } else {
            None
        };
        if let Some(what) = what {
            return Err(bad(
                "les.model",
                format!("model = \"k-equation\" does not work with {what} yet"),
            ));
        }
    }
    let Some(i) = &les.interface else {
        return Ok(());
    };
    if case.vof.is_empty() {
        return Err(bad(
            "les.interface",
            "the subgrid terms of an interface need two fluids ([vof])",
        ));
    }
    positive("les.interface.flux_constant", i.flux_constant)?;
    positive("les.interface.tension_constant", i.tension_constant)?;
    positive("les.interface.damping", i.damping)?;
    if i.volume_fraction_flux != AlphaFlux::None && case.energy.is_some() {
        return Err(bad(
            "les.interface.volume_fraction_flux",
            "does not work with [energy] yet (the subgrid flux of the enthalpy of the two \
             fluids is missing)",
        ));
    }
    if i.flux_constant.is_some() && i.volume_fraction_flux == AlphaFlux::None {
        return Err(bad(
            "les.interface.flux_constant",
            "needs volume_fraction_flux = \"scale-similarity\" or \"bimodal\"",
        ));
    }
    if i.tension_constant.is_some() && i.surface_tension == Tension::None {
        return Err(bad(
            "les.interface.tension_constant",
            "needs surface_tension = \"scale-similarity\"",
        ));
    }
    if i.surface_tension != Tension::None && case.vof.sigma() == 0.0 {
        return Err(bad(
            "les.interface.surface_tension",
            "needs a surface tension > 0 ([vof] surface_tension)",
        ));
    }
    if let Some(name) = &i.damping_side {
        if i.damping.is_none() {
            return Err(bad(
                "les.interface.damping_side",
                "needs the damping (damping = 1.0)",
            ));
        }
        if !case.vof.phase.iter().any(|p| &p.name == name) {
            return Err(bad(
                "les.interface.damping_side",
                format!("`{name}` is not the name of a [[vof.phase]]"),
            ));
        }
    }
    if let Some(c) = i.central_blending {
        if !(0.0..=1.0).contains(&c) {
            return Err(bad(
                "les.interface.central_blending",
                "must be a number between 0 and 1",
            ));
        }
        if case.solver.momentum.scheme != foehncraft_fv::solver::Scheme::Central {
            return Err(bad(
                "les.interface.central_blending",
                "needs [solver.momentum] scheme = \"central\"",
            ));
        }
    }
    Ok(())
}

/// The subgrid terms that a run with `[les]` and `[vof]` leaves out (the
/// run record; D496).
pub fn neglected(case: &FlowCase) -> Vec<&'static str> {
    let (Some(les), false) = (&case.les, case.vof.is_empty()) else {
        return Vec::new();
    };
    let i = les.interface.clone().unwrap_or_default();
    let mut v = Vec::new();
    if i.volume_fraction_flux == AlphaFlux::None {
        v.push("the subgrid flux of the volume fraction");
    }
    if case.vof.sigma() > 0.0 && i.surface_tension == Tension::None {
        v.push("the subgrid surface tension");
    }
    v.push("the subgrid correlation of the velocity with the time derivative of the momentum");
    v.push("the subgrid part of the viscous stress where the viscosity jumps");
    v
}

fn cell3(dev: &mut dyn FlowDevice, nc: usize) -> Result<Buf3> {
    Ok(Buf3 {
        x: dev.alloc(nc)?,
        y: dev.alloc(nc)?,
        z: dev.alloc(nc)?,
    })
}

/// The subgrid flux of α.
#[derive(Debug, Clone, Copy)]
struct FluxState {
    mode: u32,
    c: f64,
    /// τ_α per cell.
    tau: Buf3,
    /// τ_α·S per face before the limiter.
    raw: Buf,
    room: [Buf; 2],
    /// The limited fluxes J_f (m³/s) of the last step and of the one before
    /// (a rejected step).
    j: Buf,
    j_saved: Buf,
    /// (ρ₁ − ρ₂) J_f, and the scratch of the sum with a mass flux.
    mass: Buf,
    sum: Buf,
}

/// The subgrid surface tension.
#[derive(Debug, Clone, Copy)]
struct TensionState {
    c: f64,
    force: Buf3,
    power: Buf,
    offset: Buf,
}

/// The terms of `[les.interface]` on the device; the volume of fluid
/// ([`crate::vof::Vof`]) holds them.
#[derive(Debug, Clone)]
pub(crate) struct Subgrid {
    delta: Buf,
    u: Buf3,
    grad_u: [Buf3; 3],
    /// The gradient below which there is no interface (1/m).
    tiny: f64,
    drho: f64,
    flux: Option<FluxState>,
    tension: Option<TensionState>,
    /// C, the side and the factor per cell.
    damping: Option<(f64, u32, Buf)>,
    /// The central fraction at the interface and per face.
    blend: Option<(f64, Buf)>,
}

impl Subgrid {
    /// True when the smoothed α and its gradient are needed without a
    /// surface tension too.
    pub(crate) fn damps(&self) -> bool {
        self.damping.is_some()
    }

    /// The factor of ν_sgs per cell.
    pub(crate) fn factor(&self) -> Option<Buf> {
        self.damping.map(|d| d.2)
    }

    /// True with a model of the flux of α that reads its gradient.
    pub(crate) fn flux_needs_gradient(&self) -> bool {
        self.flux.is_some_and(|f| f.mode == ks::FLUX_BIMODAL)
    }

    /// True with a model of the flux of α.
    pub(crate) fn moves_alpha(&self) -> bool {
        self.flux.is_some()
    }

    /// The subgrid flux over the step `dt`: τ_α of the present α (`alpha`,
    /// its gradient `grad`, `gnorm`) and the velocity of the last level, the
    /// limited face fluxes and the new α into `out`.
    pub(crate) fn move_alpha(
        &self,
        dev: &mut dyn FlowDevice,
        dt: f64,
        alpha: Buf,
        (grad, gnorm): (Buf3, Buf),
        out: Buf,
    ) -> Result<()> {
        let Some(f) = self.flux else {
            return Ok(());
        };
        let b = SgsInterfaceBufs {
            alpha: Some(alpha),
            dt,
            ..Default::default()
        };
        dev.sgs_interface(
            Op::AlphaFlux,
            &SgsInterfaceBufs {
                u: Some(self.u),
                grad_u: Some(self.grad_u),
                grad: Some(grad),
                gnorm: Some(gnorm),
                delta: Some(self.delta),
                c: f.c,
                tiny: self.tiny,
                mode: f.mode,
                out3: Some(f.tau),
                ..b
            },
        )?;
        dev.sgs_interface(
            Op::AlphaFaces,
            &SgsInterfaceBufs {
                tau: Some(f.tau),
                out: Some(f.raw),
                ..b
            },
        )?;
        dev.sgs_interface(
            Op::AlphaRoom,
            &SgsInterfaceBufs {
                face: Some(f.raw),
                out: Some(f.room[0]),
                out2: Some(f.room[1]),
                ..b
            },
        )?;
        dev.sgs_interface(
            Op::AlphaLimit,
            &SgsInterfaceBufs {
                face: Some(f.raw),
                give: Some(f.room[0]),
                take: Some(f.room[1]),
                out: Some(f.j),
                ..b
            },
        )?;
        dev.sgs_interface(
            Op::AlphaUpdate,
            &SgsInterfaceBufs {
                face: Some(f.j),
                out: Some(out),
                ..b
            },
        )?;
        dev.lincomb(f.mass, self.drho, f.j, 0.0, f.j)
    }

    /// Keeps the fluxes of the last step for [`Subgrid::step_back`].
    pub(crate) fn step_start(&self, dev: &mut dyn FlowDevice) -> Result<()> {
        match self.flux {
            Some(f) => dev.copy(f.j, f.j_saved),
            None => Ok(()),
        }
    }

    /// Takes the fluxes of the step before back.
    pub(crate) fn step_back(&self, dev: &mut dyn FlowDevice) -> Result<()> {
        match self.flux {
            Some(f) => {
                dev.copy(f.j_saved, f.j)?;
                dev.lincomb(f.mass, self.drho, f.j, 0.0, f.j)
            }
            None => Ok(()),
        }
    }

    /// J_f for a restart file.
    pub(crate) fn flux_values(&self, dev: &mut dyn FlowDevice) -> Result<Option<Vec<f64>>> {
        self.flux.map(|f| dev.download(f.j)).transpose()
    }

    /// Takes J_f of a restart file.
    pub(crate) fn set_flux_values(&self, dev: &mut dyn FlowDevice, j: &[f64]) -> Result<()> {
        if let Some(f) = self.flux {
            dev.upload(f.j, j)?;
            dev.lincomb(f.mass, self.drho, f.j, 0.0, f.j)?;
        }
        Ok(())
    }

    /// The mass flux (ρ₁ − ρ₂) J_f and a scratch for its sum with another.
    pub(crate) fn mass_flux(&self) -> Option<(Buf, Buf)> {
        self.flux.map(|f| (f.mass, f.sum))
    }

    /// The factor of ν_sgs from α, the smoothed α and its gradient.
    pub(crate) fn update_damping(
        &self,
        dev: &mut dyn FlowDevice,
        alpha: Buf,
        alpha_s: Buf,
        gnorm: Buf,
    ) -> Result<()> {
        let Some((c, side, out)) = self.damping else {
            return Ok(());
        };
        dev.sgs_interface(
            Op::Damping,
            &SgsInterfaceBufs {
                alpha: Some(alpha),
                alpha_s: Some(alpha_s),
                gnorm: Some(gnorm),
                delta: Some(self.delta),
                c,
                mode: side,
                out: Some(out),
                ..Default::default()
            },
        )
    }

    /// The subgrid surface tension added to the face offsets `tension` of
    /// the resolved one; returns the array of the sum.
    pub(crate) fn add_tension(
        &self,
        dev: &mut dyn FlowDevice,
        sigma: f64,
        (grad, gnorm): (Buf3, Buf),
        kappa: Buf,
        tension: Buf,
    ) -> Result<Buf> {
        let Some(t) = self.tension else {
            return Ok(tension);
        };
        dev.sgs_interface(
            Op::TensionCells,
            &SgsInterfaceBufs {
                grad: Some(grad),
                gnorm: Some(gnorm),
                kappa: Some(kappa),
                u: Some(self.u),
                delta: Some(self.delta),
                sigma,
                c: t.c,
                tiny: self.tiny,
                out: Some(t.power),
                out3: Some(t.force),
                ..Default::default()
            },
        )?;
        dev.sgs_interface(
            Op::TensionFaces,
            &SgsInterfaceBufs {
                face: Some(tension),
                force: Some(t.force),
                out: Some(t.offset),
                ..Default::default()
            },
        )?;
        Ok(t.offset)
    }

    /// The central fraction per face with the limit at the interface of
    /// `alpha`, from the fractions `base` (or `central` everywhere).
    pub(crate) fn blend(
        &self,
        dev: &mut dyn FlowDevice,
        alpha: Buf,
        base: Option<Buf>,
        central: f64,
    ) -> Result<Option<Buf>> {
        let Some((c, out)) = self.blend else {
            return Ok(base);
        };
        dev.sgs_interface(
            Op::Blend,
            &SgsInterfaceBufs {
                alpha: Some(alpha),
                face: base,
                c: central,
                c2: c,
                out: Some(out),
                ..Default::default()
            },
        )?;
        Ok(Some(out))
    }
}

/// The one-equation model on the device.
#[derive(Debug, Clone)]
pub(crate) struct KModel {
    ck: f64,
    ce: f64,
    start: Option<f64>,
    started: bool,
    /// k per cell.
    pub(crate) k: Buf,
    grad: Buf3,
    ones: Buf,
    bc: [Buf; 2],
    lsq: Buf3,
    /// kⁿ, kⁿ⁻¹ and the one before (a rejected step).
    old: [Buf; 3],
    valid: Option<Buf>,
    su: Buf,
    sp: Buf,
    face: [Buf; 3],
    val: Buf,
    rhs: Buf,
    diag: Buf,
    order: Buf,
    work: Buf,
    /// The scaled residual and the iterations of the last solve.
    pub(crate) last: (f64, usize),
}

impl KModel {
    fn new(
        dev: &mut dyn FlowDevice,
        case: &FlowCase,
        mesh: &Mesh,
        geo: &Geometry,
        d: &Discretisation,
    ) -> Result<Option<Self>> {
        let Some(les) = case
            .les
            .as_ref()
            .filter(|l| l.model == crate::les::SgsModel::KEquation)
        else {
            return Ok(None);
        };
        let s = les.k_equation.clone().unwrap_or_default();
        let (nc, nf, ni) = (d.n_cells, d.n_faces, d.n_interior);
        let inflow = s.inflow.unwrap_or(0.0).max(K_FLOOR);
        // k = 0 at the walls, that of the inflow at the inlets
        let (mut a, mut b) = (vec![1.0; nf - ni], vec![0.0; nf - ni]);
        let mut points = std::collections::BTreeMap::new();
        for p in &mesh.boundaries {
            let value = match case.boundary.get(&p.name) {
                Some(crate::bc::BoundaryCondition::Wall { .. }) => Some(0.0),
                Some(c) if crate::turbulence::inlet::is_inlet(c) => Some(inflow),
                _ => None,
            };
            let kind = match value {
                Some(_) => BoundaryKind::FixedValue,
                None => BoundaryKind::ZeroGradient,
            };
            points.insert(p.name.clone(), kind);
            if let Some(v) = value {
                for f in p.range() {
                    if let (Some(a), Some(b)) = (a.get_mut(f - ni), b.get_mut(f - ni)) {
                        (*a, *b) = (0.0, v);
                    }
                }
            }
        }
        let w = crate::simplec::disc_with(mesh, geo, &points)?.lsq;
        let mut up = |v: &[f64]| -> Result<Buf> {
            let b = dev.alloc(v.len())?;
            dev.upload(b, v)?;
            Ok(b)
        };
        let lsq = Buf3 {
            x: up(&w.x)?,
            y: up(&w.y)?,
            z: up(&w.z)?,
        };
        let bc = [up(&a)?, up(&b)?];
        let ones = dev.alloc(nc)?;
        dev.fill(ones, 1.0)?;
        Ok(Some(Self {
            ck: les.constant.unwrap_or(ks::C_K),
            ce: s.dissipation.unwrap_or(ks::C_EPSILON),
            start: s.initial,
            started: false,
            k: dev.alloc(nc)?,
            grad: cell3(dev, nc)?,
            ones,
            bc,
            lsq,
            old: [dev.alloc(nc)?, dev.alloc(nc)?, dev.alloc(nc)?],
            valid: None,
            su: dev.alloc(nc)?,
            sp: dev.alloc(nc)?,
            face: [dev.alloc(nf)?, dev.alloc(nf)?, dev.alloc(nf)?],
            val: dev.alloc(d.sell.stored())?,
            rhs: dev.alloc(nc)?,
            diag: dev.alloc(nc)?,
            order: dev.alloc(nc)?,
            work: dev.alloc(nc)?,
            last: (0.0, 0),
        }))
    }

    /// The start value of k from the velocity gradient (a no-op after the
    /// first call or a restart).
    fn begin(&mut self, dev: &mut dyn FlowDevice, delta: Buf, grad_u: [Buf3; 3]) -> Result<()> {
        if self.started {
            return Ok(());
        }
        self.started = true;
        match self.start {
            Some(k) => dev.fill(self.k, k.max(K_FLOOR)),
            None => dev.sgs_interface(
                Op::KStart,
                &SgsInterfaceBufs {
                    grad_u: Some(grad_u),
                    delta: Some(delta),
                    c: self.ck,
                    c2: self.ce,
                    tiny: K_FLOOR,
                    out: Some(self.k),
                    ..Default::default()
                },
            ),
        }
    }

    /// ν_sgs = C_k Δ √k into `nu` (with its halo on ranks).
    pub(crate) fn viscosity(
        &mut self,
        dev: &mut dyn FlowDevice,
        delta: Buf,
        grad_u: [Buf3; 3],
        nu: Buf,
    ) -> Result<()> {
        self.begin(dev, delta, grad_u)?;
        dev.sgs_interface(
            Op::KViscosity,
            &SgsInterfaceBufs {
                k: Some(self.k),
                delta: Some(delta),
                c: self.ck,
                out: Some(nu),
                ..Default::default()
            },
        )
    }

    /// Start of a time step: kⁿ⁻¹ ← kⁿ ← k, and the extrapolated start
    /// value of a second-order step, at least a tenth of kⁿ.
    fn step_start(
        &mut self,
        dev: &mut dyn FlowDevice,
        has_old: bool,
        extrapolate: Option<f64>,
    ) -> Result<()> {
        let [o1, o2, keep] = self.old;
        dev.copy(o2, keep)?;
        if has_old {
            dev.copy(o1, o2)?;
        }
        dev.copy(self.k, o1)?;
        if has_old && let Some(w) = extrapolate {
            dev.lincomb(self.k, 1.0 + w, o1, -w, o2)?;
            dev.floor(self.k, K_FLOOR, f64::INFINITY, Some((o1, 0.1)), self.work)?;
        }
        Ok(())
    }
}

/// Attaches the k equation and the subgrid terms of the interface of
/// `case` to the flow (a no-op without them); after the volume of fluid
/// and [`crate::les::Les::new`].
pub(crate) fn attach(
    fl: &mut crate::simplec::Flow,
    case: &FlowCase,
    mesh: &Mesh,
    geo: &Geometry,
) -> Result<()> {
    let Some(delta) = crate::les::filter_buffer(fl)? else {
        return Ok(());
    };
    let k = KModel::new(fl.dev.as_mut(), case, mesh, geo, &fl.disc)?;
    if let Some(l) = fl.les.as_mut() {
        l.k_model = k;
    }
    let Some(s) = case.les.as_ref().and_then(|l| l.interface.as_ref()) else {
        return Ok(());
    };
    if !fl.disc.turn.is_empty() {
        return Err(bad(
            "les.interface",
            "does not work with a periodic pair that is turned yet",
        ));
    }
    let (nc, nf) = (fl.disc.n_cells, fl.disc.n_faces);
    let (u, grad_u) = (fl.f.u, fl.f.grad_u);
    let dev = fl.dev.as_mut();
    let Some(v) = fl.vof.as_deref_mut() else {
        return Ok(());
    };
    let (rho, _) = v.properties();
    let mode = match s.volume_fraction_flux {
        AlphaFlux::None => ks::FLUX_NONE,
        AlphaFlux::ScaleSimilarity => ks::FLUX_SIMILARITY,
        AlphaFlux::Bimodal => ks::FLUX_BIMODAL,
    };
    let flux = if mode == ks::FLUX_NONE {
        None
    } else {
        Some(FluxState {
            mode,
            c: s.flux_constant.unwrap_or(if mode == ks::FLUX_BIMODAL {
                ks::C_BIMODAL
            } else {
                1.0
            }),
            tau: cell3(dev, nc)?,
            raw: dev.alloc(nf)?,
            room: [dev.alloc(nc)?, dev.alloc(nc)?],
            j: dev.alloc(nf)?,
            j_saved: dev.alloc(nf)?,
            mass: dev.alloc(nf)?,
            sum: dev.alloc(nf)?,
        })
    };
    let tension = if s.surface_tension == Tension::None {
        None
    } else {
        Some(TensionState {
            c: s.tension_constant.unwrap_or(1.0),
            force: cell3(dev, nc)?,
            power: dev.alloc(nc)?,
            offset: dev.alloc(nf)?,
        })
    };
    let side = s.damping_side.as_ref().map_or(0, |n| {
        case.vof
            .phase
            .iter()
            .position(|p| &p.name == n)
            .map_or(0, |i| i as u32 + 1)
    });
    let damping = match s.damping {
        Some(c) => Some((c, side, dev.alloc(nc)?)),
        None => None,
    };
    let blend = match s.central_blending {
        Some(c) => Some((c, dev.alloc(nf)?)),
        None => None,
    };
    v.subgrid = Some(Subgrid {
        delta,
        u,
        grad_u,
        tiny: v.smallest_gradient(),
        drho: rho[0] - rho[1],
        flux,
        tension,
        damping,
        blend,
    });
    // the forces of the start field with the subgrid part
    fl.refresh_vof_forces()
}

/// Start of a time step of the k equation (as the turbulence variables); a
/// no-op without it.
pub(crate) fn step_start(
    fl: &mut crate::simplec::Flow,
    has_old: bool,
    extrapolate: Option<f64>,
) -> Result<()> {
    let grad_u = fl.f.grad_u;
    let delta = crate::les::filter_buffer(fl)?;
    if let (Some(k), Some(d)) = (k_model(&mut fl.les), delta) {
        k.begin(fl.dev.as_mut(), d, grad_u)?;
        k.step_start(fl.dev.as_mut(), has_old, extrapolate)?;
    }
    Ok(())
}

/// The k equation of a flow, if it has one.
fn k_model(les: &mut Option<crate::les::Les>) -> Option<&mut KModel> {
    les.as_mut().and_then(|l| l.k_model.as_mut())
}

/// True with the k equation.
pub(crate) fn has_k(fl: &crate::simplec::Flow) -> bool {
    fl.les.as_ref().is_some_and(|l| l.k_model.is_some())
}

/// Takes the last step of k back (a rejected step).
pub(crate) fn step_back(fl: &mut crate::simplec::Flow) -> Result<()> {
    let dev = fl.dev.as_mut();
    if let Some(k) = k_model(&mut fl.les) {
        let [o1, o2, keep] = k.old;
        dev.copy(o1, k.k)?;
        dev.copy(o2, o1)?;
        dev.copy(keep, o2)?;
    }
    Ok(())
}

/// After a rewind of a time step: the level n − 1 of k back into kⁿ.
pub(crate) fn rewind_levels(fl: &mut crate::simplec::Flow) -> Result<()> {
    let dev = fl.dev.as_mut();
    if let Some(k) = k_model(&mut fl.les) {
        dev.copy(k.old[1], k.old[0])?;
    }
    Ok(())
}

/// Keeps a copy of k as the last valid state (D63).
pub(crate) fn keep_valid(fl: &mut crate::simplec::Flow) -> Result<()> {
    let nc = fl.disc.n_cells;
    let dev = fl.dev.as_mut();
    if let Some(k) = k_model(&mut fl.les) {
        let b = match k.valid {
            Some(b) => b,
            None => dev.alloc(nc)?,
        };
        k.valid = Some(b);
        dev.copy(k.k, b)?;
    }
    Ok(())
}

/// Puts the last valid k back.
pub(crate) fn rewind(fl: &mut crate::simplec::Flow) -> Result<()> {
    let dev = fl.dev.as_mut();
    if let Some(k) = k_model(&mut fl.les)
        && let Some(b) = k.valid
    {
        dev.copy(b, k.k)?;
    }
    Ok(())
}

/// k and its last level for a restart file (`None` without the equation).
pub(crate) fn restart_part(fl: &mut crate::simplec::Flow) -> Result<Option<[Vec<f64>; 2]>> {
    let dev = fl.dev.as_mut();
    match k_model(&mut fl.les) {
        Some(k) if k.started => Ok(Some([dev.download(k.k)?, dev.download(k.old[0])?])),
        _ => Ok(None),
    }
}

/// Continues k from a restart file (a file without it: the start value from
/// the velocity of the file).
pub(crate) fn restore(
    fl: &mut crate::simplec::Flow,
    state: Option<&[Vec<f64>; 2]>,
) -> Result<()> {
    let dev = fl.dev.as_mut();
    if let (Some(k), Some([a, b])) = (k_model(&mut fl.les), state) {
        dev.upload(k.k, a)?;
        dev.upload(k.old[0], b)?;
        k.started = true;
    }
    Ok(())
}

/// The header of `les_interface.csv`.
pub const CSV_HEAD: &str = "step,time,interface_area,surface_energy,subgrid_energy,\
    subgrid_tension_power,subgrid_weight_power";

/// The integrals of a large-eddy simulation of two fluids after a step
/// (`les_interface.csv`).
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Integrals {
    /// The interface area Σ |∇α̃| V (m²).
    pub area: f64,
    /// The surface energy σ A (J).
    pub surface_energy: f64,
    /// The subgrid kinetic energy Σ ρ k V (J; 0 without the k equation).
    pub subgrid_energy: f64,
    /// The power of the subgrid surface tension on the subgrid motion (W).
    pub tension_power: f64,
    /// The power of the weight on the subgrid mass flux (W).
    pub weight_power: f64,
}

/// The integrals of `fl` now, by sums on the device (`None` without `[les]`
/// or `[vof]`). Collective on ranks.
pub fn integrals(fl: &mut crate::simplec::Flow) -> Result<Option<Integrals>> {
    let gravity = fl.buoyancy.as_ref().map_or([0.0; 3], |b| b.constants.g);
    let nc = fl.disc.n_cells;
    let dev = fl.dev.as_mut();
    let (Some(les), Some(v)) = (fl.les.as_mut(), fl.vof.as_deref()) else {
        return Ok(None);
    };
    let volume = match les.volume_buf {
        Some(b) => b,
        None => {
            let b = dev.alloc(nc)?;
            dev.upload(b, &fl.disc.cell_volume[..nc])?;
            les.volume_buf = Some(b);
            b
        }
    };
    let sigma = v.section.sigma();
    if sigma == 0.0 && !v.subgrid.as_ref().is_some_and(Subgrid::damps) {
        v.smoothed(dev)?;
    }
    let area = dev.dot(v.gnorm, volume)?;
    let mut out = Integrals {
        area,
        surface_energy: sigma * area,
        ..Default::default()
    };
    if let Some(k) = &les.k_model {
        dev.product(v.work, 1.0, v.rho_c, k.k)?;
        out.subgrid_energy = dev.dot(v.work, volume)?;
    }
    if let Some(s) = &v.subgrid {
        if let Some(t) = s.tension {
            out.tension_power = dev.dot(t.power, volume)?;
        }
        if let Some(f) = s.flux {
            for (g, t) in gravity.into_iter().zip(f.tau.all()) {
                if g != 0.0 {
                    out.weight_power += g * s.drho * dev.dot(t, volume)?;
                }
            }
        }
    }
    Ok(Some(out))
}

impl Integrals {
    /// The row of `les_interface.csv` after step `n` at `time`.
    pub fn row(&self, n: usize, time: f64) -> String {
        format!(
            "{n},{time:e},{:e},{:e},{:e},{:e},{:e}",
            self.area,
            self.surface_energy,
            self.subgrid_energy,
            self.tension_power,
            self.weight_power
        )
    }
}

/// Solves the equation of k with the present fluxes, over the time step
/// `step`; a no-op without it.
pub(crate) fn solve(
    fl: &mut crate::simplec::Flow,
    step: Option<crate::scalar::StepTime>,
) -> Result<()> {
    if !has_k(fl) {
        return Ok(());
    }
    let mass_flux = fl.convecting_flux()?;
    let gamma = fl.dev.face_viscosity();
    let grad_u = fl.f.grad_u;
    let (Some(delta), Some(nu)) = (
        crate::les::filter_buffer(fl)?,
        fl.les.as_ref().and_then(|l| l.viscosity_buffer()),
    ) else {
        return Ok(());
    };
    let gravity = fl.buoyancy.as_ref().map_or([0.0; 3], |b| b.constants.g);
    let sub = fl.vof.as_deref().and_then(|v| v.subgrid.as_ref());
    let power = sub.and_then(|s| s.tension).map(|t| t.power);
    let tau = sub.and_then(|s| s.flux).map(|f| f.tau);
    let weight = gravity.map(|g| g * sub.map_or(0.0, |s| s.drho));
    let dev = fl.dev.as_mut();
    let Some(k) = k_model(&mut fl.les) else {
        return Ok(());
    };
    let [bc_a, bc_b] = k.bc;
    dev.sgs_interface(
        Op::KSources,
        &SgsInterfaceBufs {
            k: Some(k.k),
            nu: Some(nu),
            grad_u: Some(grad_u),
            delta: Some(delta),
            power,
            tau,
            weight,
            c2: k.ce,
            tiny: K_FLOOR,
            out: Some(k.su),
            out2: Some(k.sp),
            ..Default::default()
        },
    )?;
    dev.gradient_with(k.lsq, k.k, bc_a, bc_b, None, k.grad)?;
    let [cp, cn, bf] = k.face;
    dev.scalar_faces(&ScalarFaceArgs {
        bc_a,
        bc_b,
        jump: None,
        mass_flux,
        gamma,
        phi: k.k,
        grad: k.grad,
        psi: k.ones,
        blend: 1.0,
        central: 0.0,
        beta: 0.1,
        nonorth: 1.0,
        bound: 1.0,
        cp,
        cn,
        bf,
    })?;
    dev.scalar_rows(&ScalarRowArgs {
        cp,
        cn,
        bf,
        mass_flux,
        phi: k.k,
        su: Some(k.su),
        sp: Some(k.sp),
        alpha: 1.0,
        time: step.map(|st| ScalarTime {
            inv_dt: 1.0 / st.dt,
            a: st.a,
            old: k.old[0],
            old2: k.old[1],
            bounds: (0.0, f64::INFINITY),
        }),
        fix: None,
        positive: true,
        pseudo: None,
        capacity: None,
        val: k.val,
        rhs: k.rhs,
        diag: k.diag,
        order: k.order,
    })?;
    let scale = dev.scalar_scale(k.k, k.rhs, k.diag, 1.0, None)?;
    let (it, r0) = dev.solve(k.val, k.rhs, k.k, Preconditioner::Jacobi, false, 1e-6, 200)?;
    dev.floor(k.k, K_FLOOR, f64::INFINITY, None, k.work)?;
    k.last = (if scale > 0.0 { r0 / scale } else { r0 }, it);
    Ok(())
}
