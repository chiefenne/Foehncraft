//! Cavitation in the two-fluid model (step 36, stage CV1, D470 to D473):
//! a dispersed phase is the vapour of the liquid, made where the pressure
//! falls below the vapour pressure and condensed where it rises above it,
//! at the rate of Rayleigh and Plesset on the interfacial area of a
//! transported number density of bubbles
//! ([`foehncraft_kernels::cavitation`]).
//!
//! It builds on the full enthalpy of the phases (MP5c, `[two_fluid.energy]`):
//! the vapour is IF97 steam at the local pressure and temperature, the
//! liquid gives the latent heat of the vapour made and takes it back at the
//! collapse, and with `vapour_pressure = { liquid = "water" }` the vapour
//! pressure follows the liquid's temperature, so the cooling of the liquid
//! slows cavitation (the thermal effect of hot water and cryogens).
//!
//! The steps of a time step:
//!
//! 1. at the start, after the advection of the fractions: the bubble
//!    size d = (6 α_v/(π n))^⅓ and the break-up above `maximum_diameter`
//!    (the forces on the bubbles take d);
//! 2. in each outer iteration before the pressure equation: Γ at the
//!    current pressure, its volume source −V Γ (1/ρ_v − 1/ρ_l) in the
//!    continuity and V (1/ρ_v − 1/ρ_l)(−∂Γ/∂p) on the diagonal of the
//!    pressure equation (Γ implicit in p, as the storage of MP5c), and the
//!    heat sources of the mass transfer;
//! 3. after the energy: the vapour fraction takes Δt Γ/ρ_v of the step
//!    where it was made, then the number density n moves with the
//!    vapour's velocity, ∂n/∂t + ∇·(n u_v) = 0, explicit, conservative
//!    and upwind in sub-steps (the form of the fractions, which move with
//!    the same fluxes at the start of the next step, so that a cloud keeps
//!    its bubble size α/n), with n = `nuclei_density` at the inlets (the
//!    nuclei the liquid brings).

#[path = "twofluid_erosion.rs"]
pub mod erosion;
pub use erosion::{ErosionSection, ErosionTotals};

use super::{Energy, TwoFluid};
use crate::device::{Buf, CavitationBufs, CavitationConsts, CavitationOp};
use crate::diag::{self, Diagnostic};
use crate::simplec::Flow;
use anyhow::Result;
use foehncraft_core::exact::ExactSumIter;
use foehncraft_kernels::cavitation as kc;
use foehncraft_mesh::Mesh;
use serde::{Deserialize, Serialize};

/// The vapour pressure of `[two_fluid.cavitation]`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(untagged)]
pub enum VapourPressure {
    /// A constant vapour pressure (Pa); the interface sits at T_sat of
    /// IF97 at that pressure.
    Value(f64),
    /// The vapour pressure of the liquid at its temperature: `{ liquid =
    /// "water" }` (IAPWS-IF97) or a liquid of the library, e.g. `{ liquid =
    /// "nitrogen" }` or `"parahydrogen"` (the fits of
    /// `foehncraft_kernels::liquids` to the NIST tables; CV2b).
    Liquid {
        /// The liquid: `"water"`, or a name of the liquid library
        /// (`"n-heptane"`, `"n-dodecane"`, `"iso-octane"`, `"nitrogen"`,
        /// `"parahydrogen"`, `"methanol"`, `"ammonia"`).
        liquid: String,
    },
}

/// `[two_fluid.cavitation]`: vapour made from the pressure (step 36, CV1).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CavitationSection {
    /// The dispersed phase that is the vapour (its density `"if97"` or
    /// `"saturated"` in `[two_fluid.energy.phase.<name>]`; `"saturated"`
    /// for a liquid of the library).
    pub phase: String,
    /// The vapour pressure: a number (Pa) or `{ liquid = "water" }` (or
    /// another liquid of the library).
    pub vapour_pressure: VapourPressure,
    /// Bubbles (nuclei) per m³ in the liquid at the start and at the inlets.
    pub nuclei_density: f64,
    /// The diameter of a nucleus (m): the smallest bubble.
    pub nucleus_diameter: f64,
    /// The largest bubble (m): larger ones break up (default: the
    /// diameter of the phase).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub maximum_diameter: Option<f64>,
    /// The vapour fraction that condensation leaves in a cell (default 0).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub condensation_floor: Option<f64>,
    /// The largest vapour fraction that the rate makes in a cell (default
    /// 0.9; 0.99 with `[two_fluid.blending]`, where the vapour of a sheet
    /// cavity becomes the continuous phase).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub vapour_max: Option<f64>,
    /// Erosion indicators: the energy of the collapses on the walls.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub erosion: Option<ErosionSection>,
}

/// The totals of cavitation per step.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
pub struct CavitationTotals {
    /// The vapour volume (m³).
    pub vapour_volume: f64,
    /// The vapour made and condensed in the step (kg/s, both ≥ 0).
    pub vaporised: f64,
    /// See `vaporised`.
    pub condensed: f64,
    /// Their sums over the run (kg).
    pub vaporised_sum: f64,
    /// See `vaporised_sum`.
    pub condensed_sum: f64,
    /// The lowest p − p_v of a cell (Pa).
    pub margin_min: f64,
    /// The bubbles in the domain and the largest diameter (m).
    pub bubbles: f64,
    /// See `bubbles`.
    pub diameter_max: f64,
    /// The sub-steps of the number density's transport.
    pub iterations: usize,
    /// The erosion indicators (CV6).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub erosion: Option<ErosionTotals>,
}

/// The state of cavitation.
#[derive(Debug)]
pub struct Cav {
    /// The dispersed phase of the vapour.
    pub(super) phase: usize,
    k: kc::CavitationConst,
    number: Buf,
    number_new: Buf,
    diam: Buf,
    dalpha: Buf,
    diag: Buf,
    flux: Buf,
    /// The bubbles per volume entering per boundary face (< 0: none).
    inflow: Buf,
    /// The volume (m³) per cell that the nuclei brought and the continuity
    /// has not seen yet, and the share of it that a step takes
    /// (`[nuclei.hybrid]`, CV7).
    pub(super) exchange: Option<(Buf, f64)>,
    /// The erosion indicators (CV6).
    pub(super) erosion: Option<Box<erosion::Erosion>>,
}

fn bad(code: &'static str, key: &str, msg: String) -> anyhow::Error {
    diag::err(Diagnostic::new(code, msg).key(key.to_string()))
}

/// The ranges of `[two_fluid.cavitation]` (CAV001 to CAV003).
pub fn validate(case: &crate::case::FlowCase) -> Result<()> {
    let t = &case.two_fluid;
    let Some(c) = &t.cavitation else {
        return Ok(());
    };
    let Some(e) = &t.energy else {
        return Err(bad(
            diag::CAVITATION_UNSUPPORTED,
            "two_fluid.cavitation",
            "[two_fluid.cavitation] needs [two_fluid.energy]: the vapour is IF97 steam at the \
             local pressure and temperature, and the liquid gives its latent heat (D473)"
                .into(),
        ));
    };
    if t.boiling.is_some() || e.phase_change.is_some() {
        return Err(bad(
            diag::CAVITATION_UNSUPPORTED,
            "two_fluid.cavitation",
            "[two_fluid.cavitation] cannot be used with [two_fluid.boiling] or with \
             [two_fluid.energy] phase_change in this version: the vapour of cavitation makes \
             its own phase change"
                .into(),
        ));
    }
    let cfg = |key: &str, msg: String| bad(diag::CAVITATION_CONFIG, key, msg);
    if !t.dispersed().iter().any(|g| g.name == c.phase) {
        return Err(cfg(
            "two_fluid.cavitation.phase",
            format!(
                "[two_fluid.cavitation] phase `{}` is no dispersed phase of the case",
                c.phase
            ),
        ));
    }
    let library = match &c.vapour_pressure {
        VapourPressure::Liquid { liquid } if liquid != "water" => Some(liquid.as_str()),
        _ => None,
    };
    let density = e.phase.get(&c.phase).map(|p| p.density);
    let fits = match library {
        None => matches!(
            density,
            Some(super::DensityModel::If97 | super::DensityModel::Saturated)
        ),
        Some(_) => density == Some(super::DensityModel::Saturated),
    };
    if !fits {
        let want = if library.is_some() {
            "density = \"saturated\""
        } else {
            "density = \"if97\" or \"saturated\""
        };
        return Err(cfg(
            "two_fluid.cavitation.phase",
            format!(
                "[two_fluid.cavitation] the vapour `{}` needs {want} in \
                 [two_fluid.energy.phase.{}]",
                c.phase, c.phase
            ),
        ));
    }
    let pos = |x: f64| x > 0.0 && x.is_finite();
    match &c.vapour_pressure {
        VapourPressure::Value(p) if !pos(*p) => {
            return Err(cfg(
                "two_fluid.cavitation.vapour_pressure",
                format!("[two_fluid.cavitation] vapour_pressure {p} Pa must be > 0"),
            ));
        }
        VapourPressure::Value(p) if *p >= foehncraft_kernels::steam::P_CRIT => {
            return Err(bad(
                diag::CAVITATION_RANGE,
                "two_fluid.cavitation.vapour_pressure",
                format!(
                    "[two_fluid.cavitation] vapour_pressure {p} Pa is above the critical \
                     pressure of water (22.064 MPa)"
                ),
            ));
        }
        VapourPressure::Liquid { liquid } if liquid != "water" => {
            let Some(l) = foehncraft_kernels::liquids::by_name(liquid) else {
                let names: Vec<&str> = foehncraft_kernels::liquids::ALL
                    .iter()
                    .map(|l| l.name)
                    .collect();
                return Err(cfg(
                    "two_fluid.cavitation.vapour_pressure",
                    format!(
                        "[two_fluid.cavitation] vapour_pressure liquid `{liquid}` is not in the \
                         liquid library ({})",
                        names.join(", ")
                    ),
                ));
            };
            let range = l.t_min..=l.tc;
            for (what, tk) in std::iter::once(("initial_temperature", e.initial_temperature)).chain(
                e.inflow_temperature
                    .values()
                    .map(|t| ("inflow_temperature", *t)),
            ) {
                if !range.contains(&tk) {
                    return Err(bad(
                        diag::CAVITATION_RANGE,
                        &format!("two_fluid.energy.{what}"),
                        format!(
                            "[two_fluid.cavitation] the liquid's {what} {tk} K is outside {} K \
                             to {} K, where the fits give the vapour pressure of {liquid}",
                            l.t_min, l.tc
                        ),
                    ));
                }
            }
        }
        VapourPressure::Liquid { .. } => {
            let range = foehncraft_kernels::steam::T_MIN..=foehncraft_kernels::steam::T_CRIT;
            for (what, tk) in std::iter::once(("initial_temperature", e.initial_temperature)).chain(
                e.inflow_temperature
                    .values()
                    .map(|t| ("inflow_temperature", *t)),
            ) {
                if !range.contains(&tk) {
                    return Err(bad(
                        diag::CAVITATION_RANGE,
                        &format!("two_fluid.energy.{what}"),
                        format!(
                            "[two_fluid.cavitation] the liquid's {what} {tk} K is outside \
                             273.15 K to 647.096 K, where IF97 gives the vapour pressure of water"
                        ),
                    ));
                }
            }
        }
        VapourPressure::Value(_) => {}
    }
    for (key, v) in [
        ("nuclei_density", Some(c.nuclei_density)),
        ("nucleus_diameter", Some(c.nucleus_diameter)),
        ("maximum_diameter", c.maximum_diameter),
    ] {
        if let Some(v) = v
            && !pos(v)
        {
            return Err(cfg(
                &format!("two_fluid.cavitation.{key}"),
                format!("[two_fluid.cavitation] {key} {v} must be > 0"),
            ));
        }
    }
    if let Some(m) = c.maximum_diameter
        && m < c.nucleus_diameter
    {
        return Err(cfg(
            "two_fluid.cavitation.maximum_diameter",
            format!(
                "[two_fluid.cavitation] maximum_diameter {m} m is below the nucleus_diameter {} m",
                c.nucleus_diameter
            ),
        ));
    }
    if let Some(m) = c.vapour_max
        && !(m > 0.0 && m < 1.0)
    {
        return Err(cfg(
            "two_fluid.cavitation.vapour_max",
            format!("[two_fluid.cavitation] vapour_max {m} must be in (0, 1)"),
        ));
    }
    if let Some(f) = c.condensation_floor
        && !(0.0..1.0).contains(&f)
    {
        return Err(cfg(
            "two_fluid.cavitation.condensation_floor",
            format!("[two_fluid.cavitation] condensation_floor {f} must be in [0, 1)"),
        ));
    }
    erosion::validate(case, c)
}

/// True for a boundary through which the liquid and its nuclei enter.
fn inlet(b: &crate::bc::BoundaryCondition) -> bool {
    use crate::bc::BoundaryCondition as B;
    matches!(
        b,
        B::VelocityInlet { .. }
            | B::MassFlowInlet { .. }
            | B::StaticPressureInlet { .. }
            | B::TotalPressureInlet { .. }
    )
}

/// Attaches `[two_fluid.cavitation]` to the energy `en` (after its attach).
pub(super) fn attach(
    fl: &mut Flow,
    case: &crate::case::FlowCase,
    mesh: &Mesh,
) -> Result<Option<Cav>> {
    let Some(c) = &case.two_fluid.cavitation else {
        return Ok(None);
    };
    let dispersed = case.two_fluid.dispersed();
    let phase = dispersed
        .iter()
        .position(|g| g.name == c.phase)
        .ok_or_else(|| anyhow::anyhow!("[two_fluid.cavitation] phase `{}`", c.phase))?;
    let (model, liquid, p_v) = match &c.vapour_pressure {
        VapourPressure::Value(p) => (kc::VAPOUR_PRESSURE_CONSTANT, 0, *p),
        VapourPressure::Liquid { liquid } if liquid == "water" => {
            (kc::VAPOUR_PRESSURE_WATER, 0, 0.0)
        }
        VapourPressure::Liquid { liquid } => (
            kc::VAPOUR_PRESSURE_LIBRARY,
            foehncraft_kernels::liquids::index_of(liquid)
                .ok_or_else(|| anyhow::anyhow!("[two_fluid.cavitation] liquid `{liquid}`"))?,
            0.0,
        ),
    };
    let hybrid = case.nuclei.as_ref().is_some_and(|n| n.hybrid.is_some());
    let k = kc::CavitationConst {
        model,
        liquid,
        p_v,
        d0: c.nucleus_diameter,
        d_max: c.maximum_diameter.unwrap_or(dispersed[phase].diameter),
        floor: c.condensation_floor.unwrap_or(0.0),
        dp_min: 10.0,
        // (in the hybrid the nuclei are parcels: the vapour phase starts
        // and is fed without its own)
        n0: if hybrid { 0.0 } else { c.nuclei_density },
        alpha_max: c
            .vapour_max
            .unwrap_or(if case.two_fluid.blending.is_some() {
                kc::VAPOUR_MAX_BLENDED
            } else {
                kc::VAPOUR_MAX
            }),
    };
    let (nc, nf, ni) = (fl.disc.n_cells, fl.disc.n_faces, fl.disc.n_interior);
    let nb = nf - ni;
    let mut b = vec![-1.0; nb];
    for p in &mesh.boundaries {
        if case.boundary.get(&p.name).is_some_and(inlet) {
            for f in p.range() {
                if f >= ni {
                    b[f - ni] = k.n0;
                }
            }
        }
    }
    let dev = fl.dev.as_mut();
    let mut cell = |v: f64| -> Result<Buf> {
        let x = dev.alloc(nc)?;
        dev.fill(x, v)?;
        Ok(x)
    };
    let number = cell(k.n0)?;
    let number_new = cell(k.n0)?;
    let diam = cell(k.d0)?;
    let dalpha = cell(0.0)?;
    let diag_b = cell(0.0)?;
    let exchange = match case.nuclei.as_ref().and_then(|n| n.hybrid.as_ref()) {
        Some(h) => Some((cell(0.0)?, 1.0 / h.smoothing_steps)),
        None => None,
    };
    let flux = dev.alloc(nf)?;
    let inflow = dev.alloc(nb)?;
    dev.upload(inflow, &b)?;
    let erosion = match &c.erosion {
        Some(e) => Some(Box::new(erosion::attach(dev, case, e, mesh, nc, nb)?)),
        None => None,
    };
    Ok(Some(Cav {
        phase,
        k,
        number,
        number_new,
        diam,
        dalpha,
        diag: diag_b,
        flux,
        inflow,
        exchange,
        erosion,
    }))
}

fn consts(en: &Energy, cav: &Cav, dt: f64) -> CavitationConsts {
    CavitationConsts {
        dt,
        cav: cav.k,
        liquid: en.liquid.c,
        phase: en.disp[cav.phase].c,
    }
}

/// Step (1), after the fractions moved: the bubble size.
pub(super) fn start(fl: &mut Flow, tf: &TwoFluid, en: &Energy, cav: &Cav, dt: f64) -> Result<()> {
    let alpha = tf.disp[cav.phase].ph.alpha;
    let dev = fl.dev.as_mut();
    dev.two_fluid_cavitation(
        CavitationOp::Size,
        &CavitationBufs {
            alpha: Some(alpha),
            number: Some(cav.number),
            diam: Some(cav.diam),
            ..Default::default()
        },
        &consts(en, cav, dt),
    )
}

/// Step (3), at the end of the step before the bubble number moves:
/// α_v += Δt Γ/ρ_v of the step, in the cells where the bubbles grew, so
/// that the vapour and the bubble number then move together with the
/// fluxes of the step (growing after the transport would give the growth
/// of the bubbles that left a cell to those that stayed) and the heat
/// ledger of the step sees the vapour it made.
pub(super) fn grow(fl: &mut Flow, tf: &TwoFluid, cav: &Cav) -> Result<()> {
    let alpha = tf.disp[cav.phase].ph.alpha;
    let dev = fl.dev.as_mut();
    dev.lincomb(alpha, 1.0, alpha, 1.0, cav.dalpha)?;
    dev.floor(alpha, 0.0, 1.0, None, tf.work)?;
    // the liquid, the remainder, at once (the heat of the step counts it)
    dev.lincomb(tf.liq.alpha, 1.0, tf.liq.alpha, -1.0, cav.dalpha)?;
    dev.floor(tf.liq.alpha, 0.0, 1.0, None, tf.work)?;
    Ok(())
}

/// Step (2), in each outer iteration after the volume sources of MP5c:
/// Γ at the current pressure into the continuity source, its diagonal and
/// the heat sources.
pub(super) fn rate(fl: &mut Flow, tf: &TwoFluid, en: &Energy, cav: &Cav, dt: f64) -> Result<()> {
    let Some((_, b)) = en.pc else {
        return Ok(());
    };
    let h = &en.disp[cav.phase];
    fl.dev.two_fluid_cavitation(
        CavitationOp::Rate,
        &CavitationBufs {
            p: Some(fl.f.p),
            p_base: Some(en.p_base),
            alpha: Some(tf.disp[cav.phase].ph.alpha),
            alpha_l: Some(tf.liq.alpha),
            t: Some(h.t),
            t_l: Some(en.liquid.t),
            rho: Some(h.rho),
            rho_l: Some(en.liquid.rho),
            number: Some(cav.number),
            gamma: Some(b.gamma),
            dalpha: Some(cav.dalpha),
            diag: Some(cav.diag),
            diam: Some(cav.diam),
            src: Some(en.src),
            qsu: Some(b.qsu_g),
            qsp: Some(b.qsp_g),
            qsu_l: Some(b.qsu_l),
            qsp_l: Some(b.qsp_l),
            ..Default::default()
        },
        &consts(en, cav, dt),
    )
}

/// Step (2), after the pressure solve and before the pressure moves: the
/// rate that the pressure equation held, Γ − (−∂Γ/∂p) p′ with the
/// correction `pc`, into the vapour of the step, the continuity source and
/// the heat sources (CV2).
pub(super) fn correct(
    fl: &mut Flow,
    tf: &TwoFluid,
    en: &Energy,
    cav: &Cav,
    pc: Buf,
    dt: f64,
) -> Result<()> {
    let Some((_, b)) = en.pc else {
        return Ok(());
    };
    let h = &en.disp[cav.phase];
    fl.dev.two_fluid_cavitation(
        CavitationOp::Correct,
        &CavitationBufs {
            p: Some(fl.f.p),
            p_base: Some(en.p_base),
            alpha: Some(tf.disp[cav.phase].ph.alpha),
            alpha_l: Some(tf.liq.alpha),
            t: Some(h.t),
            t_l: Some(en.liquid.t),
            rho: Some(h.rho),
            rho_l: Some(en.liquid.rho),
            number: Some(cav.number),
            dp: Some(pc),
            gamma: Some(b.gamma),
            dalpha: Some(cav.dalpha),
            src: Some(en.src),
            qsu: Some(b.qsu_g),
            qsp: Some(b.qsp_g),
            qsu_l: Some(b.qsu_l),
            qsp_l: Some(b.qsp_l),
            ..Default::default()
        },
        &consts(en, cav, dt),
    )
}

/// Step (2), after the pressure rows: −∂(source)/∂p on the diagonal.
pub(super) fn diagonal(fl: &mut Flow, en: &Energy, cav: &Cav, val: Buf, dt: f64) -> Result<()> {
    fl.dev.two_fluid_cavitation(
        CavitationOp::Diagonal,
        &CavitationBufs {
            diag: Some(cav.diag),
            val: Some(val),
            ..Default::default()
        },
        &consts(en, cav, dt),
    )
}

/// Step (3), after [`grow`]: the number density with the vapour's velocity over `dt`:
/// explicit, conservative and upwind in sub-steps of an outflow Courant
/// number of at most 1/2 (the inlets bring `nuclei_density`); returns the
/// number of sub-steps.
pub(super) fn transport(
    fl: &mut Flow,
    tf: &TwoFluid,
    en: &Energy,
    cav: &Cav,
    dt: f64,
) -> Result<usize> {
    let d = &tf.disp[cav.phase];
    let ni = fl.disc.n_interior;
    let dev = fl.dev.as_mut();
    // the volume flux of the vapour's velocity (no α): ṁ/ρ_ref
    dev.lincomb(cav.flux, 1.0 / d.ph.rho, d.f.mass_flux, 0.0, d.f.mass_flux)?;
    let q = dev.download(cav.flux)?;
    let mut out = vec![0.0; fl.disc.n_cells];
    for (f, &x) in q.iter().enumerate() {
        let o = fl.disc.owner[f] as usize;
        if x > 0.0 {
            out[o] += x;
        } else if f < ni {
            out[fl.disc.neighbour[f] as usize] -= x;
        }
    }
    let co = out
        .iter()
        .zip(&fl.disc.cell_volume)
        .map(|(o, v)| o * dt / v)
        .fold(0.0, f64::max);
    let steps = if co.is_finite() {
        ((co / 0.5).ceil() as usize).clamp(1, 10_000)
    } else {
        anyhow::bail!("[two_fluid.cavitation]: the vapour's volume flux is not finite")
    };
    let k = CavitationConsts {
        dt: dt / steps as f64,
        ..consts(en, cav, dt)
    };
    // (CV6: the energy the collapsing bubbles hold moves with them)
    let carried = cav.erosion.as_deref().filter(|e| e.carries());
    for _ in 0..steps {
        dev.two_fluid_cavitation(
            CavitationOp::Number,
            &CavitationBufs {
                flux: Some(cav.flux),
                inflow: Some(cav.inflow),
                number: Some(cav.number),
                number_new: Some(cav.number_new),
                ..Default::default()
            },
            &k,
        )?;
        dev.copy(cav.number_new, cav.number)?;
        if let Some(e) = carried {
            dev.two_fluid_cavitation(
                CavitationOp::Number,
                &CavitationBufs {
                    flux: Some(cav.flux),
                    inflow: Some(e.none_in),
                    number: Some(e.held),
                    number_new: Some(e.held_new),
                    ..Default::default()
                },
                &k,
            )?;
            dev.copy(e.held_new, e.held)?;
        }
    }
    Ok(steps)
}

/// The exchange of bubbles with the nuclei after a step (CV7), see
/// [`super::nuclei_exchange`].
pub(super) fn exchange(
    fl: &mut Flow,
    tf: &TwoFluid,
    cav: &Cav,
    given: &[crate::twofluid::CellBubbles],
    back: impl Fn(usize, f64, f64) -> bool,
) -> Result<(Vec<crate::twofluid::CellBubbles>, f64)> {
    let Some((pending, _)) = cav.exchange else {
        return Ok((Vec::new(), 0.0));
    };
    let vol = &fl.disc.cell_volume;
    let dev = fl.dev.as_mut();
    let vapour = tf.disp[cav.phase].ph.alpha;
    let mut a = dev.download(vapour)?;
    let mut l = dev.download(tf.liq.alpha)?;
    let mut n = dev.download(cav.number)?;
    let mut moved = dev.download(pending)?;
    let mut out = Vec::new();
    for c in 0..vol.len() {
        if a[c] > 0.0 && n[c] > 0.0 && back(c, a[c], n[c]) {
            out.push((c, a[c] * vol[c], n[c] * vol[c]));
            moved[c] -= a[c] * vol[c];
            l[c] += a[c];
            a[c] = 0.0;
            n[c] = 0.0;
        }
    }
    let mut clipped = 0.0;
    for &(c, volume, number) in given {
        let room = (l[c] - (1.0 - cav.k.alpha_max)).max(0.0) * vol[c];
        let v = volume.min(room);
        clipped += volume - v;
        a[c] += v / vol[c];
        l[c] -= v / vol[c];
        moved[c] += v;
        n[c] += number / vol[c];
    }
    dev.upload(vapour, &a)?;
    dev.upload(tf.liq.alpha, &l)?;
    dev.upload(cav.number, &n)?;
    dev.upload(pending, &moved)?;
    Ok((out, clipped))
}

/// After [`grow`]: the energy of the vapour that condensed in the step and
/// its share on the walls (CV6).
pub(super) fn collapse(
    fl: &mut Flow,
    tf: &TwoFluid,
    en: &Energy,
    cav: &mut Cav,
    dt: f64,
) -> Result<()> {
    let Some(e) = cav.erosion.as_deref_mut() else {
        return Ok(());
    };
    let dev = fl.dev.as_mut();
    let mut p = dev.download(fl.f.p)?;
    for (p, b) in p.iter_mut().zip(dev.download(en.p_base)?) {
        *p += b;
    }
    let p_v: Vec<f64> = dev
        .download(en.liquid.t)?
        .into_iter()
        .map(|t| kc::vapour_pressure(&cav.k, t))
        .collect();
    let v0 = std::f64::consts::PI * cav.k.d0.powi(3) / 6.0;
    let nuclei: Vec<f64> = dev
        .download(cav.number)?
        .into_iter()
        .map(|n| n * v0)
        .collect();
    let alpha = dev.download(tf.disp[cav.phase].ph.alpha)?;
    let dalpha = dev.download(cav.dalpha)?;
    e.step(
        dev,
        &erosion::Cells {
            vol: &fl.disc.cell_volume,
            p: &p,
            p_v: &p_v,
            alpha: &alpha,
            dalpha: &dalpha,
            nuclei: &nuclei,
        },
        dt,
    )
}

/// The vapour made and condensed in the step of size `dt` with the rate
/// `gamma` (kg/(m³ s)) of the step, into `totals`.
pub(super) fn sums(
    dev: &mut dyn crate::device::FlowDevice,
    vol: &[f64],
    gamma: Buf,
    totals: &mut CavitationTotals,
    dt: f64,
) -> Result<()> {
    let g = dev.download(gamma)?;
    totals.vaporised = g.iter().zip(vol).map(|(g, v)| g.max(0.0) * v).exact_sum();
    totals.condensed = g
        .iter()
        .zip(vol)
        .map(|(g, v)| (-g).max(0.0) * v)
        .exact_sum();
    totals.vaporised_sum += totals.vaporised * dt;
    totals.condensed_sum += totals.condensed * dt;
    Ok(())
}

/// The state totals and the output fields of cavitation: `alpha` the
/// vapour fraction, `p`, `p_base` the pressure, `t_l` the liquid's
/// temperature, `gamma` the rate of the step.
#[allow(clippy::too_many_arguments)]
pub(super) fn download(
    dev: &mut dyn crate::device::FlowDevice,
    vol: &[f64],
    cav: &Cav,
    [alpha, p, p_base, t_l, gamma]: [Buf; 5],
    totals: &mut CavitationTotals,
    fields: &mut Vec<(String, Vec<f64>)>,
) -> Result<()> {
    let a = dev.download(alpha)?;
    let g = dev.download(gamma)?;
    let n = dev.download(cav.number)?;
    let d = dev.download(cav.diam)?;
    let p = dev.download(p)?;
    let base = dev.download(p_base)?;
    let tl = dev.download(t_l)?;
    totals.vapour_volume = a.iter().zip(vol).map(|(a, v)| a * v).exact_sum();
    totals.bubbles = n.iter().zip(vol).map(|(n, v)| n * v).exact_sum();
    totals.diameter_max = d.iter().copied().fold(0.0, f64::max);
    let margin: Vec<f64> = (0..p.len())
        .map(|c| p[c] + base[c] - kc::vapour_pressure(&cav.k, tl[c]))
        .collect();
    totals.margin_min = margin.iter().copied().fold(f64::INFINITY, f64::min);
    fields.push(("vapour_fraction".to_string(), a));
    fields.push(("bubble_number".to_string(), n));
    fields.push(("bubble_diameter".to_string(), d));
    fields.push(("mass_transfer".to_string(), g));
    fields.push(("pressure_above_vapour".to_string(), margin));
    if let Some(e) = &cav.erosion {
        e.fields(fields);
    }
    Ok(())
}

impl Cav {
    /// The bubble diameter per cell (m) of the dispersed phase `i`, when
    /// it is the vapour: the forces on the bubbles take it.
    pub(super) fn diameter_of(&self, i: usize) -> Option<Buf> {
        (i == self.phase).then_some(self.diam)
    }

    /// The constants of the kernels.
    /// The index of the liquid of the library whose vapour this is
    /// (CV2b); `None` for water and for a constant vapour pressure.
    pub(super) fn library_liquid(&self) -> Option<u32> {
        (self.k.model == kc::VAPOUR_PRESSURE_LIBRARY).then_some(self.k.liquid)
    }

    pub(super) fn constants(&self) -> kc::CavitationConst {
        self.k
    }

    /// The cell arrays of a restart file.
    pub(super) fn restart_cells(
        &self,
        dev: &mut dyn crate::device::FlowDevice,
    ) -> Result<Vec<(String, Vec<f64>)>> {
        let mut out = vec![
            ("cavitation_number".to_string(), dev.download(self.number)?),
            ("cavitation_dalpha".to_string(), dev.download(self.dalpha)?),
            ("cavitation_diameter".to_string(), dev.download(self.diam)?),
        ];
        if let Some((x, _)) = self.exchange {
            out.push(("cavitation_exchange".to_string(), dev.download(x)?));
        }
        if let Some(e) = &self.erosion {
            out.extend(e.restart_cells(dev)?);
        }
        Ok(out)
    }

    /// Takes the arrays of [`Self::restart_cells`] by name from `get`.
    pub(super) fn restore_cells(
        &mut self,
        dev: &mut dyn crate::device::FlowDevice,
        get: &mut dyn FnMut(&str) -> Result<Vec<f64>>,
        totals: Option<&CavitationTotals>,
    ) -> Result<()> {
        if let Some(e) = self.erosion.as_deref_mut() {
            e.restore(dev, get, totals.and_then(|t| t.erosion.as_ref()))?;
        }
        dev.upload(self.number, &get("cavitation_number")?)?;
        dev.upload(self.dalpha, &get("cavitation_dalpha")?)?;
        dev.upload(self.diam, &get("cavitation_diameter")?)?;
        // (a run may turn the hybrid on at a restart: nothing pending)
        if let Some((x, _)) = self.exchange
            && let Ok(v) = get("cavitation_exchange")
        {
            dev.upload(x, &v)?;
        }
        Ok(())
    }
}
