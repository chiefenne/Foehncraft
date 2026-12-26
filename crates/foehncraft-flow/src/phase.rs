//! Phase-change interfaces between a liquid region and a vapour region
//! (heat pipes, vapour chambers; D401): the surface of a wick saturated
//! with liquid, where the liquid evaporates into the vapour core or the
//! vapour condenses.
//!
//! Case file: an `[interfaces.<name>]` entry with the two regions, the
//! liquid side first, and a `phase_change` table:
//!
//! ```toml
//! [interfaces.wick-surface]
//! regions = ["wick", "core"]          # liquid side, vapour side
//! phase_change = { pore_radius = 40e-6 }
//! ```
//!
//! **Flow.** The faces between the two regions are no interior faces of
//! the flow: each side gets a wall of its own (`phase-<name>-<region>`)
//! with the mass flux of the phase change through it, so the liquid and
//! the vapour are separate fluid parts with their own pressure levels
//! (D194). The mass that leaves the liquid enters the vapour, face by
//! face: ρ_l u_l·n = ρ_v u_v·n = ṁ″.
//!
//! **Energy.** The interface is at the saturation temperature of the
//! local vapour pressure, T_i = T_sat(p₀ + p′) (IAPWS-IF97 for water, or
//! the Clausius–Clapeyron line through a given point); the faces conduct
//! nothing directly, each side conducts to T_i, and the jump of the two
//! conduction fluxes is the latent heat of the mass flux,
//!
//!   ṁ″ Δh = q_l + q_v,  q = k (T_cell − T_i)/δ,
//!
//! with Δh the enthalpy the mass takes across the face: it leaves one
//! side at the temperature of its cell and arrives on the other at T_i,
//! and h_fg follows Kirchhoff's law about its value at the saturation
//! level, h_fg(T) = L₀ + (c_v − c_l) T. So the energy of the two fluids
//! closes exactly when what evaporates condenses.
//!
//! With `accommodation` the kinetic resistance of the interface (Schrage
//! 1953, linearised after Carey 1992) acts in series with the liquid
//! side. Mass that enters a side comes in at T_i.
//!
//! **Pressure level.** The vapour pressure p₀ is no input: in a steady
//! state evaporation and condensation balance, Σ ṁ = 0, and that one
//! condition gives the saturation temperature level T₀ (and
//! p₀ = p_sat(T₀)) in closed form in every outer iteration, so the closed
//! liquid and vapour parts stay compatible while the iteration converges.
//! The operating point of the heat pipe then follows from the heat load
//! and the condenser alone.
//!
//! **Capillary pressure.** The liquid pressure level is that of a flat
//! meniscus at the wettest point (p_c = p_v − p_l = 0 at its minimum); the
//! largest p_c along the interface is the capillary pressure the wick has
//! to hold, reported against 2σ/r of `pore_radius` (the capillary limit;
//! a wick that dries out, with a saturation of its own, is a later
//! stage).

use crate::case::FlowCase;
use crate::cht::FluidView;
use crate::diag::{self, Diagnostic};
use crate::materials::RegionKind;
use anyhow::Result;
use foehncraft_core::exact::ExactSumIter as _;
use foehncraft_kernels::steam;
use serde::{Deserialize, Serialize};

/// The change of the saturation level per outer iteration below which an
/// interface counts as settled (K).
pub const LEVEL_TOLERANCE: f64 = 1.0e-6;

/// The prefix of the walls of a phase-change interface in the flow.
pub const PREFIX: &str = "phase-";

/// `phase_change = { .. }` of an `[interfaces.<name>]` entry.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct PhaseChangeSection {
    /// A point (T in K, p in Pa) of the saturation line of a fluid that is
    /// not water: the line is then Clausius–Clapeyron through it, with
    /// `latent_heat` and the gas constant of the vapour. Left out: water,
    /// IAPWS-IF97.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub saturation_point: Option<[f64; 2]>,
    /// Latent heat h_fg (J/kg); default that of water at the saturation
    /// temperature (IAPWS-IF97).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub latent_heat: Option<f64>,
    /// Accommodation coefficient σ̂ (0 < σ̂ ≤ 1) of the kinetic interface
    /// resistance (Schrage); left out: the interface is at T_sat on both
    /// sides (no kinetic resistance).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub accommodation: Option<f64>,
    /// Effective pore radius r of the wick surface (m): the capillary
    /// limit 2σ/r in the report.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub pore_radius: Option<f64>,
    /// Surface tension σ (N/m); default that of water at the saturation
    /// temperature (IAPWS).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub surface_tension: Option<f64>,
    /// Under-relaxation of the local saturation temperature against the
    /// vapour pressure of the iteration (default 1, none): the offset of
    /// T_i from the level follows the pressure field by this share per
    /// outer iteration.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub pressure_relaxation: Option<f64>,
    /// Under-relaxation of the mass flux the flow sees (default 1, none).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mass_relaxation: Option<f64>,
    /// The saturation temperature the iteration starts from (K); default:
    /// from the start temperatures of the two sides.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub initial_temperature: Option<f64>,
    /// A fixed saturation temperature (K): the level is then an input,
    /// not the result of Σ ṁ = 0. For a heat pipe whose heat leaves
    /// through a given flux only (no h, no ambient), where the heat
    /// balance alone leaves the temperature level open.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub saturation_temperature: Option<f64>,
    /// The boundaries where the heat enters (the evaporator: CPU, GPU) for
    /// the heat pipe report (HP4); default: every boundary of the case
    /// through which heat enters.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub evaporator: Option<Vec<String>>,
    /// The boundaries where the heat leaves (the condenser); default:
    /// every boundary through which heat leaves.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub condenser: Option<Vec<String>>,
    /// The cross-section of the whole pipe (m²) for the equivalent
    /// conductivity; default: the volume of the case over its length
    /// along the pipe axis (exact for a straight pipe of one section).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cross_section: Option<f64>,
    /// The cross-section of the vapour space (m²) for the sonic and the
    /// entrainment limits; default: the volume of the vapour region over
    /// its length along the axis.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub vapour_cross_section: Option<f64>,
    /// Dry-out of the wick (stage HP7; default on with `pore_radius`):
    /// where the capillary pressure the wick has to hold rises above its
    /// entry pressure 2σ/r, the wick drains (the curve of Brooks and
    /// Corey), its liquid permeability falls, and the part of the wick
    /// surface it no longer wets stops evaporating and only conducts.
    /// `false` keeps the wick saturated (above the capillary limit the
    /// run then only warns, CHT005).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub dry_out: Option<bool>,
    /// λ of the capillary pressure curve of Brooks and Corey (default 2):
    /// the effective saturation s_e = (p_e/p_c)^λ above the entry pressure
    /// p_e = 2σ/r, and the relative permeability of the liquid
    /// k_rl = s_e^(3 + 2/λ) (Burdine).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub pore_size_index: Option<f64>,
    /// The residual liquid saturation s_r of the wick (default 0): the
    /// saturation s = s_r + (1 − s_r) s_e.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub residual_saturation: Option<f64>,
    /// Under-relaxation of the saturation per outer iteration (default
    /// 0.1; 0.5 lets the saturation and the saturation level swing
    /// against each other).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub saturation_relaxation: Option<f64>,
    /// The lowest relative permeability of the liquid in a drained wick
    /// (default 1e-4): below it the liquid is taken as immobile, and the
    /// share of the face the wick wets falls with the permeability it
    /// would have, so that a dry patch stops evaporating instead of
    /// drawing liquid through the floor.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub permeability_floor: Option<f64>,
    /// The radius r_n of the vapour nuclei in the cavities of the heated
    /// wall (m) for the boiling limit (stage HP8): a bubble grows where
    /// p_sat(T_wall) − p_l reaches 2σ/r_n. Default 2.54·10⁻⁷ m (Chi
    /// 1976; Faghri gives 10⁻⁷ to 10⁻⁶ m for conventional wicks).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub nucleation_radius: Option<f64>,
}

/// The default radius of the vapour nuclei at the heated wall (m).
pub const NUCLEATION_RADIUS: f64 = 2.54e-7;

/// The saturation line of an interface.
#[derive(Debug, Clone, Copy)]
enum Line {
    /// Water (IAPWS-IF97).
    Water,
    /// Clausius–Clapeyron through (T, p) with h_fg and the gas constant.
    Clapeyron {
        t: f64,
        p: f64,
        h_fg: f64,
        r_gas: f64,
    },
}

impl Line {
    fn p_sat(self, t: f64) -> f64 {
        match self {
            Line::Water => steam::p_sat(t),
            Line::Clapeyron {
                t: t0,
                p,
                h_fg,
                r_gas,
            } => p * (h_fg / r_gas * (1.0 / t0 - 1.0 / t)).exp(),
        }
    }

    /// dT_sat/dp at `t` (K/Pa).
    fn dt_dp(self, t: f64) -> f64 {
        let h = 0.01;
        2.0 * h / (self.p_sat(t + h) - self.p_sat(t - h))
    }

    /// The saturation temperature at `p` (K): Newton steps on ln p over
    /// 1/T from 373 K (Clausius–Clapeyron makes that nearly a line), kept
    /// below the critical point of water.
    fn t_sat(self, p: f64) -> f64 {
        let mut t: f64 = 373.15;
        for _ in 0..60 {
            let ps = self.p_sat(t);
            // d ln p / d(1/T) = −T² (dp/dT) / p
            let slope = -t * t / (ps * self.dt_dp(t));
            let next = (1.0 / (1.0 / t - (ps / p).ln() / slope)).clamp(150.0, 640.0);
            let done = (next - t).abs() < 1e-10;
            t = next;
            if done {
                break;
            }
        }
        t
    }
}

/// The nucleation in a wick at its wall (HP8).
struct Nucleation {
    /// The largest (p_sat(T_wall) − p_l)/(2σ/r_n).
    used: f64,
    /// The face where the boiling limit is decided.
    boiling: Option<Boiling>,
}

/// Where the boiling limit of a heat pipe is decided (stage HP8): the face
/// of the wall of the wick whose superheat comes closest to the one at
/// which bubbles grow. The limit is the load times
/// `nucleation_superheat / wall_superheat` (the superheat of the wall
/// grows with the load).
#[derive(Debug, Clone, Serialize)]
pub struct Boiling {
    /// The face centroid (m).
    pub at: [f64; 3],
    /// The wall temperature T_f at the face (K), from the two cell
    /// temperatures and their conductances.
    pub wall_temperature: f64,
    /// The static pressure p_l of the liquid in the wick cell (Pa,
    /// absolute).
    pub liquid_pressure: f64,
    /// 2σ/r_n (Pa).
    pub nucleation_pressure: f64,
    /// T_f − T₀ (K), with T₀ the saturation level of the interface.
    pub wall_superheat: f64,
    /// T_sat(p_l + 2σ/r_n) − T₀ (K): the superheat at which bubbles grow.
    pub nucleation_superheat: f64,
}

/// One face of a phase-change interface.
#[derive(Debug, Clone)]
struct Face {
    /// The cells of the full mesh on the liquid and on the vapour side.
    liquid: u32,
    vapour: u32,
    /// The cells of the flow on the two sides.
    liquid_flow: u32,
    vapour_flow: u32,
    /// The boundary faces of the flow (index among its boundary faces).
    liquid_b: usize,
    vapour_b: usize,
    /// Area (m²) and the unit normal from the liquid to the vapour.
    area: f64,
    normal: [f64; 3],
    /// Normal distances of the two cell centroids to the face (m).
    dl: f64,
    dv: f64,
    /// The face of the full mesh.
    full: usize,
}

/// One phase-change interface of a flow.
#[derive(Debug, Clone)]
pub struct Interface {
    /// The `[interfaces]` entry.
    pub name: String,
    /// The regions on the liquid and on the vapour side.
    pub liquid: String,
    /// See `liquid`.
    pub vapour: String,
    sec: PhaseChangeSection,
    line: Line,
    faces: Vec<Face>,
    /// c_p of the liquid and of the vapour (J/(kg K)).
    cp_l: crate::materials::Curve,
    cp_v: crate::materials::Curve,
    /// The saturation temperature level T₀ (K) and its last change.
    t0: f64,
    change: f64,
    /// The mass flow per face of the last update (kg/s, positive:
    /// evaporation) and the interface temperature (K).
    mdot: Vec<f64>,
    ti: Vec<f64>,
    /// The offset of T_i from the level by the local vapour pressure (K,
    /// relaxed) and the mass flow the flow sees (kg/s, relaxed).
    offset: Vec<f64>,
    applied: Vec<f64>,
    /// The level of the last energy solve and the net mass flow it left
    /// at the interface (K, kg/s): the secant step of the level.
    previous: Option<(f64, f64)>,
    /// The net mass flow the last energy solve left at the interface
    /// over the mass flow that evaporates: the residual of the level.
    residual: f64,
    /// With gravity (stage HP6): the hydrostatic part of the static
    /// pressure at each face, ρ_ref g·(x_f − x_ref), with the reference
    /// density of the liquid and of the vapour (Pa; empty without gravity
    /// or before the first iteration).
    head_l: Vec<f64>,
    head_v: Vec<f64>,
}

/// The phase-change interfaces of a flow (`None` without any).
#[derive(Debug, Clone)]
pub struct Interfaces {
    list: Vec<Interface>,
    /// Number of boundary faces before the first face (the interior
    /// faces of the flow).
    ni: usize,
    /// `[gravity]`: g and x_ref (stage HP6).
    gravity: Option<([f64; 3], [f64; 3])>,
    /// The cells of the wicks (stage HP7; set at the first iteration).
    wick: Option<Wick>,
    /// The cells at the interface faces, in the flow and in the whole mesh
    /// (set at the first iteration).
    beside: Option<[Vec<u32>; 2]>,
}

/// The default lowest relative permeability of a drained wick: the dry
/// cells keep a little, so that their pressure stays defined (HP7).
const KR_MIN: f64 = 1e-4;
/// Default under-relaxation of the wick saturation (HP7).
const SATURATION_RELAXATION: f64 = 0.1;
/// The wick of an interface starts to drain once its operating point has
/// formed (the saturation level changes by less than this, K, and the net
/// mass flow is below `DRAIN_START.1` of the evaporating one), at the
/// latest after `DRAIN_START.2` outer iterations: the first iterations
/// overshoot the capillary pressure, and a wick that drains in them can
/// run away (HP7).
const DRAIN_START: (f64, f64, usize) = (1e-2, 1e-3, 200);
/// The largest change of the saturation in an outer iteration at which a
/// run with dry-out may stop.
const SATURATION_SETTLED: f64 = 1e-5;

/// The liquid-filled porous cells of the heat pipes (stage HP7).
#[derive(Debug, Clone)]
struct Wick {
    /// Per cell: the flow cell, the interface and the face of the nearest
    /// face of the wick surface, and the hydrostatic head of the liquid at
    /// the cell centre (Pa; 0 without gravity).
    cells: Vec<(u32, u32, u32, f64)>,
    /// The effective saturation s_e of every cell of the flow (1 outside
    /// the wick).
    se: Vec<f64>,
    /// The share of the faces next to every cell the wick wets: s_e,
    /// lowered further where the liquid is all but immobile.
    wet: Vec<f64>,
    /// Per interface: whether the wick may drain yet (see `DRAIN_START`).
    started: Vec<bool>,
    /// The outer iterations so far.
    calls: usize,
    /// The largest change of s_e in the last outer iteration.
    change: f64,
}

/// The names of the two walls of interface `name` between `liquid` and
/// `vapour`.
pub fn wall_names(name: &str, liquid: &str, vapour: &str) -> [String; 2] {
    [
        format!("{PREFIX}{name}-{liquid}"),
        format!("{PREFIX}{name}-{vapour}"),
    ]
}

/// True for a case with a phase-change interface.
pub fn any(case: &FlowCase) -> bool {
    let full = case.fluid_view.as_ref().map_or(case, |v| &v.full_case);
    full.interfaces.values().any(|i| i.phase_change.is_some())
}

fn bad(name: &str, msg: String) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::CHT_INTERFACE, msg).key(format!("interfaces.{name}")))
}

/// The checks of the phase-change interfaces (the case as written).
pub fn validate(case: &FlowCase) -> Result<()> {
    for (name, sec) in &case.interfaces {
        let Some(pc) = &sec.phase_change else {
            continue;
        };
        let [l, v] = &sec.regions;
        if sec.contact_resistance.is_some() || sec.thin_wall.is_some() || sec.casting_gap.is_some()
        {
            return Err(bad(
                name,
                format!(
                    "[interfaces.{name}] phase_change with a contact resistance or a thin wall: \
                     a phase-change interface is the free surface of the liquid"
                ),
            ));
        }
        let kind = |n: &str| case.regions.get(n).map(|r| r.kind);
        if !matches!(kind(l), Some(RegionKind::Porous | RegionKind::Fluid))
            || kind(v) != Some(RegionKind::Fluid)
            || !crate::energy::own_fluid(case, v)
        {
            return Err(bad(
                name,
                format!(
                    "[interfaces.{name}] phase_change: regions = [\"{l}\", \"{v}\"] names the \
                     liquid side first (a porous or a fluid region with the liquid) and the \
                     vapour side second (a fluid region with a material of its own, the vapour)"
                ),
            ));
        }
        let positive = |v: Option<f64>, what: &str| match v {
            Some(x) if !(x.is_finite() && x > 0.0) => Err(bad(
                name,
                format!("[interfaces.{name}] phase_change {what} = {x}: positive"),
            )),
            _ => Ok(()),
        };
        positive(pc.latent_heat, "latent_heat")?;
        positive(pc.pore_radius, "pore_radius")?;
        positive(pc.surface_tension, "surface_tension")?;
        positive(pc.initial_temperature, "initial_temperature")?;
        positive(pc.saturation_temperature, "saturation_temperature")?;
        positive(pc.cross_section, "cross_section")?;
        positive(pc.vapour_cross_section, "vapour_cross_section")?;
        positive(pc.pore_size_index, "pore_size_index")?;
        positive(pc.nucleation_radius, "nucleation_radius")?;
        if let Some(s) = pc.residual_saturation
            && !(0.0..1.0).contains(&s)
        {
            return Err(bad(
                name,
                format!("[interfaces.{name}] phase_change residual_saturation = {s}: 0 ≤ s_r < 1"),
            ));
        }
        if pc.dry_out == Some(true) && pc.pore_radius.is_none() {
            return Err(bad(
                name,
                format!(
                    "[interfaces.{name}] phase_change dry_out = true needs pore_radius (the entry \
                     pressure 2σ/r of the wick)"
                ),
            ));
        }
        for (list, what) in [(&pc.evaporator, "evaporator"), (&pc.condenser, "condenser")] {
            if let Some(l) = list
                && (l.is_empty() || l.iter().any(|b| !case.boundary.contains_key(b)))
            {
                return Err(bad(
                    name,
                    format!(
                        "[interfaces.{name}] phase_change {what} = {l:?}: one or more boundaries \
                         of the case with an energy condition ([boundary.<name>])"
                    ),
                ));
            }
        }
        for (v, what) in [
            (pc.pressure_relaxation, "pressure_relaxation"),
            (pc.mass_relaxation, "mass_relaxation"),
            (pc.saturation_relaxation, "saturation_relaxation"),
            (pc.permeability_floor, "permeability_floor"),
        ] {
            if let Some(x) = v
                && !(x > 0.0 && x <= 1.0)
            {
                return Err(bad(
                    name,
                    format!("[interfaces.{name}] phase_change {what} = {x}: 0 < value ≤ 1"),
                ));
            }
        }
        if let Some(a) = pc.accommodation
            && !(a > 0.0 && a <= 1.0)
        {
            return Err(bad(
                name,
                format!("[interfaces.{name}] phase_change accommodation = {a}: 0 < σ̂ ≤ 1"),
            ));
        }
        if let Some([t, p]) = pc.saturation_point {
            if !(t > 0.0 && p > 0.0 && t.is_finite() && p.is_finite()) {
                return Err(bad(
                    name,
                    format!(
                        "[interfaces.{name}] phase_change saturation_point = [{t}, {p}]: a \
                         temperature (K) and a pressure (Pa), both positive"
                    ),
                ));
            }
            if pc.latent_heat.is_none() {
                return Err(bad(
                    name,
                    format!(
                        "[interfaces.{name}] phase_change saturation_point needs latent_heat \
                         (J/kg): the line is Clausius–Clapeyron through the point"
                    ),
                ));
            }
        }
        let unsupported = if case.energy.is_none() {
            Some("no energy equation ([energy])")
        } else if !crate::cht::is_cht(case) {
            Some("no solid region (the wall of the heat pipe: [regions.<name>] kind = \"solid\")")
        } else if case.time.is_some() {
            Some(
                "a transient run (the storage of vapour and liquid at the interface is a later \
                 stage)",
            )
        } else if !case.turbulence.is_laminar() {
            Some("a turbulence model")
        } else if case.run.restart.is_some() {
            Some("a restart")
        } else {
            None
        };
        if let Some(w) = unsupported {
            return Err(bad(
                name,
                format!("[interfaces.{name}] phase_change does not work with {w} in this version"),
            ));
        }
    }
    Ok(())
}

impl Interfaces {
    /// The interfaces of the flow case `case` (the fluid view) on its mesh
    /// `flow_mesh`, or `None` without any.
    pub fn create(case: &FlowCase, flow_mesh: &foehncraft_mesh::Mesh) -> Result<Option<Self>> {
        let Some(view) = case.fluid_view.as_ref() else {
            return Ok(None);
        };
        let full = &view.full_case;
        if !full.interfaces.values().any(|i| i.phase_change.is_some()) {
            return Ok(None);
        }
        let env = full.env()?;
        let ni = flow_mesh.n_interior_faces();
        let mut list = Vec::new();
        for (name, isec) in &full.interfaces {
            let Some(sec) = &isec.phase_change else {
                continue;
            };
            let [l, v] = &isec.regions;
            let [wl, wv] = wall_names(name, l, v);
            let (Some(pl), Some(pv)) = (flow_mesh.boundary(&wl), flow_mesh.boundary(&wv)) else {
                return Err(bad(
                    name,
                    format!(
                        "[interfaces.{name}] phase_change: regions `{l}` and `{v}` do not touch \
                         (no face between them)"
                    ),
                ));
            };
            let faces = faces_of(view, flow_mesh, pl.range(), pv.range(), ni)?;
            let fl = crate::energy::fluid_of(full, &env, Some(l))?;
            let fv = crate::energy::fluid_of(full, &env, Some(v))?;
            let line = match sec.saturation_point {
                None => Line::Water,
                Some([t, p]) => {
                    let curves = crate::density::region_curves(full)?;
                    let r_gas = curves
                        .iter()
                        .find(|c| &c.0 == v)
                        .and_then(|c| c.1.ideal_gas().map(|pm| c.2 / pm))
                        .ok_or_else(|| {
                            bad(
                                name,
                                format!(
                                    "[interfaces.{name}] phase_change saturation_point: the \
                                     vapour `{v}` needs an ideal-gas density (its gas constant)"
                                ),
                            )
                        })?;
                    Line::Clapeyron {
                        t,
                        p,
                        h_fg: sec.latent_heat.expect("checked by validate"),
                        r_gas,
                    }
                }
            };
            let n = faces.len();
            list.push(Interface {
                name: name.clone(),
                liquid: l.clone(),
                vapour: v.clone(),
                sec: sec.clone(),
                line,
                faces,
                cp_l: fl.cp,
                cp_v: fv.cp,
                t0: sec
                    .saturation_temperature
                    .or(sec.initial_temperature)
                    .unwrap_or(f64::NAN),
                change: f64::INFINITY,
                mdot: vec![0.0; n],
                ti: vec![f64::NAN; n],
                offset: vec![0.0; n],
                applied: vec![0.0; n],
                previous: None,
                residual: f64::INFINITY,
                head_l: Vec::new(),
                head_v: Vec::new(),
            });
        }
        let gravity = full.gravity.as_ref().map(|g| (g.vector, g.reference_point));
        Ok(Some(Self {
            list,
            ni,
            gravity,
            wick: None,
            beside: None,
        }))
    }

    /// Before outer iteration `next`: the saturation level, the interface
    /// temperatures and the mass fluxes from the current fields; the
    /// conditions of the energy equation, the wall velocities of the flow
    /// and the pressure of the vapour.
    pub fn before_iteration(&mut self, fl: &mut crate::simplec::Flow) -> Result<()> {
        let ni = self.ni;
        self.set_heads(fl);
        self.set_wick(fl);
        // the pressure and the temperature of the cells at the faces alone
        // (D498 stage D); a wick that may dry out reads the pressure of all
        // its cells
        let dries = self.list.iter().any(Interface::dries);
        let [flow_cells, full_cells] = match self.beside.take() {
            Some(c) => c,
            None => [
                self.cells(|f| [f.liquid_flow, f.vapour_flow]),
                self.cells(|f| [f.liquid, f.vapour]),
            ],
        };
        let p = if dries && self.wick.is_some() {
            fl.dev.download(fl.f.p)?
        } else {
            values_at(fl.dev.as_mut(), fl.f.p, &flow_cells, fl.disc.n_cells)?
        };
        self.update_saturation(fl, &p);
        let mut ub = fl.bc.ub.clone();
        let mut rows: Vec<(u32, f64, f64)> = Vec::new();
        let mut carry: Vec<(u32, f64)> = Vec::new();
        let mut pressures: Vec<(String, f64)> = Vec::new();
        {
            let c = fl.cht.as_deref_mut().expect("a conjugate case");
            let fe = &mut c.fe;
            let Some(phi) = fe.scalars.as_ref().and_then(|s| s.energy_phi()) else {
                anyhow::bail!("a phase-change interface needs the energy equation");
            };
            let t = values_at(fe.dev.as_mut(), phi, &full_cells, fe.disc.n_cells)?;
            let k = fe
                .scalars
                .as_ref()
                .and_then(|s| s.energy_conductivity_at(&full_cells, &t))
                .expect("the energy equation");
            let wet = self.wick.as_ref().map(|w| &w.wet);
            for i in &mut self.list {
                // the dynamic pressure of the vapour along the interface
                // about its area mean
                let area: f64 = i.faces.iter().map(|f| f.area).exact_sum();
                // the static pressure of the vapour at the faces (the
                // reduced pressure plus its hydrostatic part with gravity)
                let pvs: Vec<f64> = (0..i.faces.len()).map(|j| i.vapour_static(&p, j)).collect();
                let pm: f64 = i
                    .faces
                    .iter()
                    .zip(&pvs)
                    .map(|(f, pv)| pv * f.area)
                    .exact_sum()
                    / area;
                if i.t0.is_nan() {
                    i.t0 = i
                        .faces
                        .iter()
                        .map(|f| 0.5 * (t[f.liquid as usize] + t[f.vapour as usize]) * f.area)
                        .exact_sum()
                        / area;
                }
                let t_old = i.t0;
                let p0 = i.line.p_sat(t_old);
                let h_fg = i.h_fg(t_old);
                let slope = i.line.dt_dp(t_old);
                // the conductances of the two sides (W/K) and the offsets
                // of T_i from the level
                let wp = i.sec.pressure_relaxation.unwrap_or(1.0);
                let wm = i.sec.mass_relaxation.unwrap_or(1.0);
                // the temperatures were solved with the offsets of the
                // last call: the mass fluxes of the flow are the heat
                // fluxes of that solution (`solved`); the pressure acts
                // on them through the next energy solve only
                let solved = i.offset.clone();
                for (o, pv) in i.offset.iter_mut().zip(&pvs) {
                    let new = slope * (pv - pm);
                    *o += wp * (new - *o);
                }
                // the share of each face the wick wets (HP7): the rest
                // neither evaporates nor condenses, it only conducts
                let dries = i.dries();
                let g: Vec<(f64, f64, f64, f64)> = i
                    .faces
                    .iter()
                    .enumerate()
                    .map(|(j, f)| {
                        let w = match (dries, wet) {
                            (true, Some(s)) => s[f.liquid_flow as usize],
                            _ => 1.0,
                        };
                        let rho_v = fl.phys.rho_face_at(ni + f.vapour_b);
                        let rl = f.dl / k[f.liquid as usize]
                            + i.sec.accommodation.map_or(0.0, |a| {
                                1.0 / kinetic_coefficient(a, h_fg, rho_v, t_old, p0)
                            });
                        (
                            f.area / rl,
                            f.area * k[f.vapour as usize] / f.dv,
                            solved[j],
                            w,
                        )
                    })
                    .collect();
                // the enthalpy jump of the mass that crosses a face: the
                // liquid leaves at its cell temperature and arrives as
                // vapour at T_i (evaporation), or the vapour leaves at its
                // cell temperature and arrives as liquid at T_i
                // (condensation). With h_l = c_l T and h_v = c_v T + L₀
                // the latent heat follows Kirchhoff's law,
                // h_fg(T) = L₀ + (c_v − c_l) T, so the energy of the two
                // fluids closes exactly when Σ ṁ = 0
                let (cl0, cv0) = (i.cp_l.at(t_old), i.cp_v.at(t_old));
                let l0 = h_fg - (cv0 - cl0) * t_old;
                let jump = |evaporates: bool, ti: f64, tl: f64, tv: f64| {
                    if evaporates {
                        l0 + cv0 * ti - cl0 * tl
                    } else {
                        l0 + cv0 * tv - cl0 * ti
                    }
                };
                // the mass flow of every face at the level `lv` (kg/s)
                let flows = |lv: f64| -> Vec<f64> {
                    i.faces
                        .iter()
                        .zip(&g)
                        .map(|(f, &(gl, gv, d, w))| {
                            let (tl, tv) = (t[f.liquid as usize], t[f.vapour as usize]);
                            let ti = lv + d;
                            let q = gl * (tl - ti) + gv * (tv - ti);
                            w * q / jump(q > 0.0, ti, tl, tv)
                        })
                        .collect()
                };
                // the level at which evaporation and condensation balance
                // with the current temperatures, Σ ṁ = 0: the mass fluxes
                // of the flow (compatible closed parts in every iteration)
                let mut tc = t_old;
                for _ in 0..4 {
                    let (mut num, mut den) = (Vec::new(), Vec::new());
                    for (f, &(gl, gv, d, w)) in i.faces.iter().zip(&g) {
                        let (tl, tv) = (t[f.liquid as usize], t[f.vapour as usize]);
                        let ti = tc + d;
                        let q = gl * (tl - ti) + gv * (tv - ti);
                        let j = jump(q > 0.0, ti, tl, tv);
                        num.push(w * (gl * (tl - d) + gv * (tv - d)) / j);
                        den.push(w * (gl + gv) / j);
                    }
                    let den: f64 = den.iter().exact_sum();
                    if den > 0.0 {
                        tc = num.iter().exact_sum() / den;
                    }
                }
                // the level of the energy equation: the net mass flow M
                // the last solve left at the interface is zero at
                // convergence; M is nearly affine in the level, so a
                // secant step finds it (the balance level alone creeps:
                // the cells at the interface follow the level they were
                // solved with)
                let net: f64 = flows(t_old).iter().exact_sum();
                let scale: f64 = flows(t_old).iter().map(|m| m.abs()).exact_sum();
                let secant = i.previous.and_then(|(tp, np)| {
                    let dn = net - np;
                    (dn.abs() > 1e-14 * scale && tp != t_old)
                        .then_some(t_old - net * (t_old - tp) / dn)
                });
                i.previous = Some((t_old, net));
                i.t0 = match (i.sec.saturation_temperature, secant) {
                    (Some(fixed), _) => fixed,
                    (None, Some(ts)) if ts.is_finite() => t_old + (ts - t_old).clamp(-10.0, 10.0),
                    _ => tc,
                };
                i.change = if i.sec.saturation_temperature.is_some() {
                    0.0
                } else {
                    (i.t0 - t_old).abs().max((tc - t_old).abs())
                };
                i.residual = if scale > 0.0 {
                    2.0 * net.abs() / scale
                } else {
                    f64::INFINITY
                };
                let balanced = flows(tc);
                for (j, (f, &(gl, gv, _, w))) in i.faces.iter().zip(&g).enumerate() {
                    let ti = i.t0 + i.offset[j];
                    let m = balanced[j];
                    // the part of the face the wick no longer wets conducts
                    // from one cell to the other through a face temperature
                    // of the current cell temperatures (HP7)
                    let (tl, tv) = (t[f.liquid as usize], t[f.vapour as usize]);
                    let td = (gl * tl + gv * tv) / (gl + gv);
                    i.ti[j] = w * ti + (1.0 - w) * td;
                    i.mdot[j] = m;
                    // each side conducts to T_i; mass that enters a side
                    // comes in at T_i
                    let cl = (-m).max(0.0) * i.cp_l.at(ti);
                    let cv = m.max(0.0) * i.cp_v.at(ti);
                    rows.push((f.liquid, (w * gl + cl) * ti + (1.0 - w) * gl * td, gl + cl));
                    rows.push((f.vapour, (w * gv + cv) * ti + (1.0 - w) * gv * td, gv + cv));
                    // the wall velocities: out of the liquid, into the
                    // vapour
                    let rho_l = fl.phys.rho_face_at(ni + f.liquid_b);
                    let rho_v = fl.phys.rho_face_at(ni + f.vapour_b);
                    i.applied[j] += wm * (m - i.applied[j]);
                    let ma = i.applied[j];
                    let (ul, uv) = (ma / (rho_l * f.area), ma / (rho_v * f.area));
                    // the sensible heat that leaves the two cells with
                    // the mass (for the heat balance)
                    carry.push((f.liquid, ma));
                    carry.push((f.vapour, -ma));
                    for (u, n) in ub.iter_mut().zip(f.normal) {
                        u[f.liquid_b] = n * ul;
                        u[f.vapour_b] = n * uv;
                    }
                }
                pressures.push((i.vapour.clone(), i.line.p_sat(i.t0)));
            }
            let (sc, dev) = (fe.scalars.as_mut().expect("scalars"), fe.dev.as_mut());
            sc.set_energy_phase(dev, Some(rows))?;
            sc.set_energy_phase_carry(carry);
        }
        self.beside = Some([flow_cells, full_cells]);
        fl.set_boundary_velocity(&ub)?;
        if let Some(d) = fl.density.as_deref_mut() {
            for (region, p0) in &pressures {
                d.set_region_pressure(region, *p0);
            }
        }
        Ok(())
    }

    /// True when the saturation levels stopped changing (`level`, K) and
    /// the net mass flow left at each interface is below `tolerance` times
    /// the mass flow that evaporates.
    pub fn settled(&self, level: f64, tolerance: f64) -> bool {
        self.list
            .iter()
            .all(|i| i.change <= level && i.residual <= tolerance)
            && self
                .wick
                .as_ref()
                .is_none_or(|w| w.change <= SATURATION_SETTLED)
    }

    /// The worst change of the saturation level (K) and the worst net mass
    /// flow over the evaporating one: the two numbers of the stop test.
    pub fn residuals(&self) -> [f64; 2] {
        self.list.iter().fold([0.0, 0.0], |a, i| {
            [a[0].max(i.change), a[1].max(i.residual)]
        })
    }

    /// The summaries of the interfaces at the end of a run.
    pub fn summaries(&self, fl: &mut crate::simplec::Flow) -> Result<Vec<Summary>> {
        let p = fl.dev.download(fl.f.p)?;
        Ok(self
            .list
            .iter()
            .enumerate()
            .map(|(k, i)| {
                let area: f64 = i.faces.iter().map(|f| f.area).exact_sum();
                let evap: f64 = i.mdot.iter().map(|m| m.max(0.0)).exact_sum();
                let cond: f64 = i.mdot.iter().map(|m| (-m).max(0.0)).exact_sum();
                let h_fg = i.h_fg(i.t0);
                // p_c = p_v − p_l of the static pressures, zero at its
                // smallest value (a flat meniscus at the wettest point)
                let pc: Vec<f64> = (0..i.faces.len())
                    .map(|j| i.vapour_static(&p, j) - i.liquid_static(&p, j))
                    .collect();
                let gh: Vec<f64> = (0..i.faces.len()).map(|j| i.head_difference(j)).collect();
                let lo = pc.iter().copied().fold(f64::INFINITY, f64::min);
                let hi = pc.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                let pv: Vec<f64> = i.faces.iter().map(|f| p[f.vapour_flow as usize]).collect();
                let pl: Vec<f64> = i.faces.iter().map(|f| p[f.liquid_flow as usize]).collect();
                let range = |v: &[f64]| {
                    v.iter().copied().fold(f64::NEG_INFINITY, f64::max)
                        - v.iter().copied().fold(f64::INFINITY, f64::min)
                };
                let sigma = i
                    .sec
                    .surface_tension
                    .unwrap_or_else(|| steam::surface_tension(i.t0));
                let limit = i.sec.pore_radius.map(|r| 2.0 * sigma / r);
                let (tlo, thi) =
                    i.ti.iter()
                        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &x| {
                            (a.min(x), b.max(x))
                        });
                let (dry_fraction, saturation_min) = self.dry_out(k, i);
                Summary {
                    interface: i.name.clone(),
                    liquid: i.liquid.clone(),
                    vapour: i.vapour.clone(),
                    faces: i.faces.len(),
                    area,
                    saturation_temperature: i.t0,
                    saturation_pressure: i.line.p_sat(i.t0),
                    interface_temperature: [tlo, thi],
                    latent_heat: h_fg,
                    evaporation: evap,
                    condensation: cond,
                    heat: evap * h_fg,
                    mass_flux_max: i
                        .mdot
                        .iter()
                        .zip(&i.faces)
                        .map(|(m, f)| (m / f.area).abs())
                        .fold(0.0, f64::max),
                    vapour_pressure_drop: range(&pv),
                    liquid_pressure_drop: range(&pl),
                    capillary_pressure: hi - lo,
                    gravity_head: range(&gh),
                    capillary_limit: limit,
                    capillary_use: limit.map(|l| (hi - lo) / l),
                    dry_fraction,
                    saturation_min,
                    level_change: i.change,
                    level_residual: i.residual,
                }
            })
            .collect())
    }
}

impl Interfaces {
    /// The heat pipe report of each interface at the end of a run (HP4,
    /// D403): the heat load and where it enters and leaves, the thermal
    /// resistance and the equivalent conductivity, the uniformity of the
    /// wall temperature, the vapour Mach and Weber numbers of the resolved
    /// flow and the heat transport limits. `sums` are the
    /// [`Interfaces::summaries`] of the same state.
    pub fn heat_pipes(
        &self,
        fl: &mut crate::simplec::Flow,
        sums: &[Summary],
    ) -> Result<Vec<HeatPipe>> {
        let ni = self.ni;
        let u: Vec<Vec<f64>> =
            fl.f.u
                .all()
                .into_iter()
                .map(|b| fl.dev.download(b))
                .collect::<Result<_>>()?;
        let p = fl.dev.download(fl.f.p)?;
        // the vapour density at the faces of each interface
        let rho_v: Vec<f64> = self
            .list
            .iter()
            .map(|i| {
                let area: f64 = i.faces.iter().map(|f| f.area).exact_sum();
                i.faces
                    .iter()
                    .map(|f| fl.phys.rho_face_at(ni + f.vapour_b) * f.area)
                    .exact_sum()
                    / area
            })
            .collect();
        // the heat flow of each boundary as the heat balance books it
        // (with the non-orthogonal part of the flux)
        let booked: Vec<(String, f64)> = crate::cht::summaries(fl, 3, 0.0)?
            .into_iter()
            .find(|s| s.name == crate::energy::FIELD)
            .map(|s| {
                s.boundaries
                    .into_iter()
                    .filter(|b| b.interface.is_none())
                    .filter_map(|b| b.heat_flow.map(|q| (b.boundary, q)))
                    .collect()
            })
            .unwrap_or_default();
        let c = fl.cht.as_deref_mut().expect("a conjugate case");
        let view = c.view.clone();
        let sc = c.fe.scalars.as_ref().expect("the energy equation");
        let Some((a, b, gb, tp)) = sc.energy_boundary_coefficients(c.fe.dev.as_mut())? else {
            anyhow::bail!("a phase-change interface needs the energy equation");
        };
        let phi = sc.energy_phi().expect("the energy equation");
        let t = c.fe.dev.download(phi)?;
        let walls = Walls::of(&view, &a, &b, &gb, &tp, &booked);
        let regions = RegionOf::of(&view);
        let (_, _, kc) = sc.energy_cell_materials(&t).expect("the energy equation");
        let mut out = Vec::new();
        for (k, ((i, s), &rho)) in self.list.iter().zip(sums).zip(&rho_v).enumerate() {
            let mut h = i.heat_pipe(&view, &walls, &regions, s, rho, &u, &p, &t)?;
            // the boiling limit (HP8): the superheat at the heated wall
            // grows with the load, as does the capillary pressure
            if let Some(n) = self.nucleation(k, &view, &p, &t, &kc) {
                h.nucleation_use = Some(n.used);
                h.limits.boiling = n
                    .boiling
                    .as_ref()
                    .map(|b| h.heat_load * (b.nucleation_superheat / b.wall_superheat).max(0.0));
                h.boiling = n.boiling;
                let (limiting, limit) = h.limits.smallest();
                h.limiting = limiting.to_string();
                h.limit_use = if limit > 0.0 {
                    h.heat_load / limit
                } else {
                    f64::INFINITY
                };
            }
            out.push(h);
        }
        Ok(out)
    }
}

impl Interfaces {
    /// Writes `phase_<name>.csv` per interface into `dir`: one row per face
    /// with its centroid, area, interface temperature, mass flux (positive:
    /// evaporation), the static pressures of the vapour and of the liquid
    /// relative to the saturation pressure, the capillary pressure
    /// p_v − p_l (zero at the wettest point) and its hydrostatic part.
    pub fn write_faces(&self, fl: &mut crate::simplec::Flow, dir: &std::path::Path) -> Result<()> {
        use std::fmt::Write as _;
        let p = fl.dev.download(fl.f.p)?;
        let Some(view) = fl.cht.as_deref().map(|c| c.view.clone()) else {
            return Ok(());
        };
        for i in &self.list {
            let n = i.faces.len();
            let pc: Vec<f64> = (0..n)
                .map(|j| i.vapour_static(&p, j) - i.liquid_static(&p, j))
                .collect();
            let lo = pc.iter().copied().fold(f64::INFINITY, f64::min);
            let mut t = format!(
                "# phase-change interface {} (liquid {}, vapour {}): one row per face; \
                 p_vapour, p_liquid static, relative to the saturation pressure {:.6e} Pa; \
                 capillary = p_vapour - p_liquid, zero at the wettest face; head = its \
                 hydrostatic part; wetness = the share of the face the wick wets\n\
                 x,y,z,area,t_interface,mass_flux,p_vapour,p_liquid,capillary,head,wetness\n",
                i.name,
                i.liquid,
                i.vapour,
                i.line.p_sat(i.t0)
            );
            let pm = {
                let area: f64 = i.faces.iter().map(|f| f.area).exact_sum();
                (0..n)
                    .map(|j| i.vapour_static(&p, j) * i.faces[j].area)
                    .exact_sum()
                    / area
            };
            for (j, f) in i.faces.iter().enumerate() {
                let x = view.geo.face_centroid[f.full];
                let pv = i.vapour_static(&p, j) - pm;
                let _ = writeln!(
                    t,
                    "{:.9e},{:.9e},{:.9e},{:.6e},{:.9e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e}",
                    x[0],
                    x[1],
                    x[2],
                    f.area,
                    i.ti[j],
                    i.mdot[j] / f.area,
                    pv,
                    pv - (pc[j] - lo),
                    pc[j] - lo,
                    i.head_difference(j),
                    self.wetness(i, j)
                );
            }
            std::fs::write(dir.join(format!("phase_{}.csv", i.name)), t)?;
        }
        Ok(())
    }
}

/// The boundary faces of the full mesh with their temperature and the
/// heat they let into the domain.
struct Walls {
    /// Per boundary: name, symmetry-like, and its faces.
    list: Vec<(String, bool, Vec<WallFace>)>,
}

/// A boundary face of the full mesh: (full face, temperature K, heat into
/// the domain W, area m²).
type WallFace = (usize, f64, f64, f64);

impl Walls {
    /// The faces with T_b = a T_P + b and the orthogonal part of the
    /// conduction k_f |S|²/(d·S) (T_b − T_P), scaled per boundary to the
    /// heat flow the balance books for it (`booked`).
    fn of(
        view: &FluidView,
        a: &[f64],
        b: &[f64],
        gb: &[f64],
        tp: &[f64],
        booked: &[(String, f64)],
    ) -> Self {
        let (mesh, geo, full) = (&view.mesh, &view.geo, &view.full_case);
        let ni = mesh.n_inner_faces;
        let dot = |u: [f64; 3], v: [f64; 3]| u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
        let list = mesh
            .boundaries
            .iter()
            .map(|p| {
                let sym = full
                    .boundary
                    .get(&p.name)
                    .is_some_and(|c| c.is_symmetry_like());
                let mut faces: Vec<(usize, f64, f64, f64)> = p
                    .range()
                    .map(|f| {
                        let fb = f - ni;
                        let tb = a[fb] * tp[fb] + b[fb];
                        let s = geo.face_area[f];
                        let o = geo.cell_centroid[mesh.owner[f] as usize];
                        let x = geo.face_centroid[f];
                        let d = [x[0] - o[0], x[1] - o[1], x[2] - o[2]];
                        let area2 = dot(s, s);
                        let ds = dot(d, s);
                        let dgeo = if ds.abs() > 0.0 { area2 / ds } else { 0.0 };
                        (f, tb, gb[fb] * dgeo * (tb - tp[fb]), area2.sqrt())
                    })
                    .collect();
                if let Some((_, q)) = booked.iter().find(|x| x.0 == p.name) {
                    let own: f64 = faces.iter().map(|x| x.2).exact_sum();
                    if own.abs() > 1e-12 * q.abs().max(1e-300) {
                        let k = q / own;
                        for x in &mut faces {
                            x.2 *= k;
                        }
                    }
                }
                (p.name.clone(), sym, faces)
            })
            .collect();
        Self { list }
    }

    /// The net heat into the domain through each boundary (W).
    fn heat(&self) -> Vec<(String, f64)> {
        self.list
            .iter()
            .map(|(n, _, f)| (n.clone(), f.iter().map(|x| x.2).exact_sum()))
            .collect()
    }

    fn faces<'a>(
        &'a self,
        names: &'a [String],
    ) -> impl Iterator<Item = &'a (usize, f64, f64, f64)> {
        self.list
            .iter()
            .filter(move |(n, _, _)| names.contains(n))
            .flat_map(|(_, _, f)| f.iter())
    }
}

/// The region of each cell of the full mesh (by its zone) and whether it
/// is a solid.
struct RegionOf {
    zone: Vec<Option<(String, bool)>>,
}

impl RegionOf {
    fn of(view: &FluidView) -> Self {
        let zone = view
            .mesh
            .zones
            .iter()
            .map(|z| {
                view.full_case
                    .regions
                    .iter()
                    .find(|(_, r)| r.zones.contains(z))
                    .map(|(n, r)| (n.clone(), r.kind == RegionKind::Solid))
            })
            .collect();
        Self { zone }
    }

    fn of_cell(&self, view: &FluidView, c: usize) -> Option<&(String, bool)> {
        self.zone
            .get(view.mesh.cell_zone[c] as usize)
            .and_then(|z| z.as_ref())
    }
}

/// The area mean, the smallest and the largest temperature of faces
/// (full face, T, Q, area).
fn face_stats<'a>(faces: impl Iterator<Item = &'a (usize, f64, f64, f64)>) -> [f64; 4] {
    let (mut ta, mut aa, mut lo, mut hi) =
        (Vec::new(), Vec::new(), f64::INFINITY, f64::NEG_INFINITY);
    for &(_, t, _, area) in faces {
        ta.push(t * area);
        aa.push(area);
        lo = lo.min(t);
        hi = hi.max(t);
    }
    let area = aa.iter().exact_sum();
    [ta.iter().exact_sum() / area, lo, hi, area]
}

/// The centre of the heat of boundaries: the area centroid of each
/// boundary, weighted with the magnitude of its net heat. For one heated
/// and one cooled section this gives L_eff = L_a + (L_e + L_c)/2 whatever
/// the distribution of the heat on each; of several chips it is the centre
/// of their heat.
fn heat_centre(geo: &foehncraft_mesh::Geometry, walls: &Walls, names: &[String]) -> [f64; 3] {
    let (mut w, mut x) = (Vec::new(), [Vec::new(), Vec::new(), Vec::new()]);
    for (_, _, faces) in walls.list.iter().filter(|(n, _, _)| names.contains(n)) {
        let area: f64 = faces.iter().map(|f| f.3).exact_sum();
        let q: f64 = faces.iter().map(|f| f.2).exact_sum();
        if area <= 0.0 {
            continue;
        }
        let c = [0, 1, 2].map(|d| {
            faces
                .iter()
                .map(|f| f.3 * geo.face_centroid[f.0][d])
                .exact_sum()
                / area
        });
        let wb = q.abs().max(1e-300);
        w.push(wb);
        for d in 0..3 {
            x[d].push(wb * c[d]);
        }
    }
    let ws = w.iter().exact_sum();
    [0, 1, 2].map(|d| x[d].iter().exact_sum() / ws)
}

impl Interface {
    #[allow(clippy::too_many_arguments)]
    fn heat_pipe(
        &self,
        view: &FluidView,
        walls: &Walls,
        regions: &RegionOf,
        s: &Summary,
        rho_v: f64,
        u: &[Vec<f64>],
        p: &[f64],
        t: &[f64],
    ) -> Result<HeatPipe> {
        let (mesh, geo) = (&view.mesh, &view.geo);
        let heat = walls.heat();
        let scale = 0.5 * heat.iter().map(|h| h.1.abs()).exact_sum();
        let pick = |given: &Option<Vec<String>>, sign: f64| -> Vec<String> {
            given.clone().unwrap_or_else(|| {
                heat.iter()
                    .filter(|(_, q)| sign * q > 1e-3 * scale)
                    .map(|(n, _)| n.clone())
                    .collect()
            })
        };
        let evaporator = pick(&self.sec.evaporator, 1.0);
        let condenser = pick(&self.sec.condenser, -1.0);
        let sum_of = |names: &[String]| -> f64 {
            heat.iter()
                .filter(|(n, _)| names.contains(n))
                .map(|h| h.1)
                .exact_sum()
        };
        let q_in = sum_of(&evaporator);
        let q_out = -sum_of(&condenser);
        let [te, te_lo, te_hi, _] = face_stats(walls.faces(&evaporator));
        let [tc, tc_lo, tc_hi, _] = face_stats(walls.faces(&condenser));
        // the outer surface of the wall: the boundary faces of the solids
        // that are no symmetry planes
        let outer: Vec<&(usize, f64, f64, f64)> = walls
            .list
            .iter()
            .filter(|(_, sym, _)| !sym)
            .flat_map(|(_, _, f)| f.iter())
            .filter(|x| {
                regions
                    .of_cell(view, mesh.owner[x.0] as usize)
                    .is_some_and(|r| r.1)
            })
            .collect();
        let [tw, tw_lo, tw_hi, aw] = face_stats(outer.iter().copied());
        let deviation = (outer
            .iter()
            .map(|x| (x.1 - tw) * (x.1 - tw) * x.3)
            .exact_sum()
            / aw)
            .sqrt();
        // the axis from the centre of the heat input to the centre of the
        // heat output, and the length of the pipe along it
        let xe = heat_centre(geo, walls, &evaporator);
        let xc = heat_centre(geo, walls, &condenser);
        let d = [xc[0] - xe[0], xc[1] - xe[1], xc[2] - xe[2]];
        let l_eff = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        let axis = if l_eff > 0.0 {
            d.map(|x| x / l_eff)
        } else {
            [1.0, 0.0, 0.0]
        };
        let along = |x: [f64; 3]| x[0] * axis[0] + x[1] * axis[1] + x[2] * axis[2];
        let extent = |it: &mut dyn Iterator<Item = [f64; 3]>| {
            let (lo, hi) = it.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                let a = along(x);
                (lo.min(a), hi.max(a))
            });
            hi - lo
        };
        let nb = mesh.owner.len();
        let length = extent(&mut (mesh.n_inner_faces..nb).map(|f| geo.face_centroid[f]));
        let volume: f64 = geo.cell_volume[..mesh.n_cells].iter().exact_sum();
        let area = self.sec.cross_section.unwrap_or(volume / length);
        // the vapour space
        let vapour_cells: Vec<usize> = (0..mesh.n_cells)
            .filter(|&c| regions.of_cell(view, c).is_some_and(|r| r.0 == self.vapour))
            .collect();
        let v_vapour: f64 = vapour_cells.iter().map(|&c| geo.cell_volume[c]).exact_sum();
        let l_vapour = extent(&mut vapour_cells.iter().flat_map(|&c| {
            mesh.cell_face_iter(c)
                .map(|(f, _)| geo.face_centroid[f])
                .collect::<Vec<_>>()
        }));
        let area_v = self.sec.vapour_cross_section.unwrap_or(v_vapour / l_vapour);
        // the vapour as a gas: R from p₀ = ρ R T₀, c_p and γ
        let (t0, p0, h_fg) = (
            s.saturation_temperature,
            s.saturation_pressure,
            s.latent_heat,
        );
        let r_gas = p0 / (rho_v * t0);
        let cp = self.cp_v.at(t0);
        let gamma = if cp > r_gas {
            cp / (cp - r_gas)
        } else {
            4.0 / 3.0
        };
        // the largest Mach number of the vapour (the flow cells of the
        // vapour region)
        let mut mach: f64 = 0.0;
        for (cf, &cfull) in view.cell.iter().enumerate() {
            let cfull = cfull as usize;
            if regions
                .of_cell(view, cfull)
                .is_some_and(|r| r.0 == self.vapour)
            {
                let speed =
                    (u[0][cf] * u[0][cf] + u[1][cf] * u[1][cf] + u[2][cf] * u[2][cf]).sqrt();
                mach = mach.max(speed / (gamma * r_gas * t[cfull].max(1.0)).sqrt());
            }
        }
        // the largest Weber number of the vapour along the wick surface,
        // ρ_v |u_t|² 2r/σ with the tangential velocity of the vapour cell
        let sigma = self
            .sec
            .surface_tension
            .unwrap_or_else(|| steam::surface_tension(t0));
        let weber = self.sec.pore_radius.map(|r| {
            self.faces
                .iter()
                .map(|f| {
                    let c = f.vapour_flow as usize;
                    let v = [u[0][c], u[1][c], u[2][c]];
                    let un = v[0] * f.normal[0] + v[1] * f.normal[1] + v[2] * f.normal[2];
                    let ut2 = (0..3)
                        .map(|k| (v[k] - un * f.normal[k]).powi(2))
                        .sum::<f64>();
                    rho_v * ut2 * 2.0 * r / sigma
                })
                .fold(0.0, f64::max)
        });
        // the limits (W): the capillary limit from the resolved pressure
        // drops (both scale with the load), the sonic limit of the choked
        // vapour at the evaporator end (Levy 1968; Chi 1976), the
        // entrainment limit (Cotter 1967) and the viscous limit (Busse
        // 1973: the vapour pressure falls to zero at the condenser end; the
        // resolved vapour pressure drop scales with the load)
        // (with gravity a part of the capillary pressure does not scale
        // with the load: the load factor at which the range of
        // p_c = s (p′_v − p′_l) + (ρ_v − ρ_l) g·x reaches 2σ/r)
        let capillary = s.capillary_limit.map(|limit| {
            let f: Vec<f64> = self
                .faces
                .iter()
                .map(|x| p[x.vapour_flow as usize] - p[x.liquid_flow as usize])
                .collect();
            let g: Vec<f64> = (0..self.faces.len())
                .map(|j| self.head_difference(j))
                .collect();
            q_in * capillary_scale(&f, &g, limit)
        });
        let sonic = area_v * rho_v * h_fg * (gamma * r_gas * t0 / (2.0 * (gamma + 1.0))).sqrt();
        let entrainment = self
            .sec
            .pore_radius
            .map(|r| area_v * h_fg * (sigma * rho_v / (2.0 * r)).sqrt());
        let viscous = (s.vapour_pressure_drop > 0.0).then_some(q_in * p0 / s.vapour_pressure_drop);
        let limits = Limits {
            capillary,
            sonic,
            entrainment,
            viscous,
            boiling: None,
        };
        let (limiting, limit) = limits.smallest();
        let dt = te - tc;
        Ok(HeatPipe {
            interface: self.name.clone(),
            evaporator,
            condenser,
            heat_load: q_in,
            heat_rejected: q_out,
            latent_share: s.heat / q_in,
            evaporator_temperature: te,
            condenser_temperature: tc,
            thermal_resistance: dt / q_in,
            evaporator_resistance: (te - t0) / q_in,
            condenser_resistance: (t0 - tc) / q_in,
            effective_length: l_eff,
            length,
            cross_section: area,
            vapour_cross_section: area_v,
            equivalent_conductivity: q_in * l_eff / (area * dt),
            uniformity: Uniformity {
                evaporator_spread: te_hi - te_lo,
                condenser_spread: tc_hi - tc_lo,
                wall_spread: tw_hi - tw_lo,
                wall_deviation: deviation,
                wall_range: [tw_lo, tw_hi],
            },
            vapour_mach: mach,
            weber,
            limits,
            limiting: limiting.to_string(),
            // (infinite, null in result.json, when the limit is 0: a wick
            // that cannot lift the liquid against gravity)
            limit_use: if limit > 0.0 {
                q_in / limit
            } else {
                f64::INFINITY
            },
            nucleation_use: None,
            boiling: None,
        })
    }
}

/// The load factor s ≥ 0 at which the range of s f + g over the faces
/// reaches `limit`: the frictional part `f` of the capillary pressure
/// scales with the load, the hydrostatic part `g` does not. 0 when `g`
/// alone reaches the limit (the wick cannot lift the liquid at all); with
/// g = 0 it is limit / range(f).
pub fn capillary_scale(f: &[f64], g: &[f64], limit: f64) -> f64 {
    let range = |s: f64| {
        let (lo, hi) =
            f.iter()
                .zip(g)
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), (a, b)| {
                    let x = s * a + b;
                    (lo.min(x), hi.max(x))
                });
        hi - lo
    };
    if range(0.0) >= limit {
        return 0.0;
    }
    let mut hi = 1.0;
    while range(hi) < limit {
        hi *= 2.0;
        if hi > 1e15 {
            return f64::INFINITY;
        }
    }
    // the range is convex in s and below the limit at 0: one crossing
    let mut lo = 0.0;
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if range(mid) < limit {
            lo = mid;
        } else {
            hi = mid;
        }
        if hi - lo <= 1e-15 * hi {
            break;
        }
    }
    0.5 * (lo + hi)
}

/// CHT006 when the heat load is above a limit other than the capillary
/// one (CHT005 has that).
pub fn limit_warning(h: &HeatPipe) -> Option<Diagnostic> {
    let l = &h.limits;
    let over: Vec<String> = [
        ("sonic", Some(l.sonic)),
        ("entrainment", l.entrainment),
        ("viscous", l.viscous),
        ("boiling", l.boiling),
    ]
    .into_iter()
    .filter_map(|(n, v)| {
        v.filter(|x| h.heat_load > *x)
            .map(|x| format!("{n} {x:.3e} W"))
    })
    .collect();
    (!over.is_empty()).then(|| {
        Diagnostic::new(
            diag::HEAT_PIPE_LIMIT,
            format!(
                "interface {}: the heat load {:.3e} W is above the {} limit of the pipe",
                h.interface,
                h.heat_load,
                over.join(", ")
            ),
        )
    })
}

/// The heat transport limits of a heat pipe (W) at its operating point
/// (HP4).
#[derive(Debug, Clone, Default, Serialize)]
pub struct Limits {
    /// The capillary limit: the load at which the capillary pressure the
    /// wick has to hold reaches 2σ/r (`pore_radius`); with gravity the
    /// hydrostatic part of the capillary pressure stays as it is (0 when
    /// it alone reaches the limit).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub capillary: Option<f64>,
    /// The sonic limit: choked vapour at the end of the evaporator,
    /// A_v ρ_v h_fg √(γ R T/(2(γ + 1))) (Levy 1968).
    pub sonic: f64,
    /// The entrainment limit: the vapour tears liquid from the wick
    /// surface, A_v h_fg √(σ ρ_v/(2 r)) (Cotter 1967), with `pore_radius`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub entrainment: Option<f64>,
    /// The viscous limit: the vapour pressure drop reaches the vapour
    /// pressure (Busse 1973), from the resolved drop.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub viscous: Option<f64>,
    /// The boiling limit: bubbles form in the wick at the heated wall.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub boiling: Option<f64>,
}

impl Limits {
    /// The name and the value of the smallest limit.
    pub fn smallest(&self) -> (&'static str, f64) {
        [
            ("capillary", self.capillary),
            ("sonic", Some(self.sonic)),
            ("entrainment", self.entrainment),
            ("viscous", self.viscous),
            ("boiling", self.boiling),
        ]
        .into_iter()
        .filter_map(|(n, v)| v.filter(|x| x.is_finite() && *x >= 0.0).map(|x| (n, x)))
        .fold(
            ("sonic", f64::INFINITY),
            |a, b| if b.1 < a.1 { b } else { a },
        )
    }
}

/// How even the wall temperature of a heat pipe is (K).
#[derive(Debug, Clone, Default, Serialize)]
pub struct Uniformity {
    /// The largest minus the smallest temperature of the evaporator faces.
    pub evaporator_spread: f64,
    /// The same of the condenser faces.
    pub condenser_spread: f64,
    /// The same of the whole outer surface of the wall (the boundary faces
    /// of the solids that are no symmetry planes).
    pub wall_spread: f64,
    /// The area-weighted standard deviation of the outer wall temperature.
    pub wall_deviation: f64,
    /// The smallest and the largest outer wall temperature.
    pub wall_range: [f64; 2],
}

/// The heat pipe report of one phase-change interface (HP4, D403): the
/// `heat_pipe` block of `result.json`.
#[derive(Debug, Clone, Default, Serialize)]
pub struct HeatPipe {
    /// The `[interfaces]` entry.
    pub interface: String,
    /// The boundaries of the heat input and of the heat output.
    pub evaporator: Vec<String>,
    /// See `evaporator`.
    pub condenser: Vec<String>,
    /// The heat that enters through the evaporator (W): Q.
    pub heat_load: f64,
    /// The heat that leaves through the condenser (W).
    pub heat_rejected: f64,
    /// The share of Q the vapour carries as latent heat.
    pub latent_share: f64,
    /// The area-mean temperatures of the evaporator and the condenser
    /// faces (K).
    pub evaporator_temperature: f64,
    /// See `evaporator_temperature`.
    pub condenser_temperature: f64,
    /// R_th = (T̄_e − T̄_c)/Q (K/W).
    pub thermal_resistance: f64,
    /// (T̄_e − T_sat)/Q and (T_sat − T̄_c)/Q (K/W): the two ends of R_th
    /// (wall and wick of the evaporator; vapour, wick and wall of the
    /// condenser).
    pub evaporator_resistance: f64,
    /// See `evaporator_resistance`.
    pub condenser_resistance: f64,
    /// L_eff (m): the distance between the centres of the heat input and
    /// the heat output (the area centroid of each boundary, boundaries
    /// weighted with their heat).
    pub effective_length: f64,
    /// The length of the pipe along that axis (m).
    pub length: f64,
    /// The cross-sections of the pipe and of the vapour space (m²).
    pub cross_section: f64,
    /// See `cross_section`.
    pub vapour_cross_section: f64,
    /// k_eq = Q L_eff/(A (T̄_e − T̄_c)) (W/(m K)): the conductivity of a
    /// solid bar of the same section that carries Q at the same ΔT.
    pub equivalent_conductivity: f64,
    /// The spreads of the wall temperature.
    pub uniformity: Uniformity,
    /// The largest Mach number of the vapour.
    pub vapour_mach: f64,
    /// The largest Weber number of the vapour along the wick surface,
    /// ρ_v u_t² 2r/σ (entrainment above about 1), with `pore_radius`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub weber: Option<f64>,
    /// The heat transport limits (W).
    pub limits: Limits,
    /// The smallest limit and Q over it.
    pub limiting: String,
    /// See `limiting` (infinite, `null` in result.json, when the limit is
    /// 0).
    pub limit_use: f64,
    /// The largest (p_sat(T_wall) − p_l)/(2σ/r_n) at the wall of the wick
    /// (HP8): above 1 bubbles grow in the wick at the heated wall.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub nucleation_use: Option<f64>,
    /// Where the boiling limit is decided (HP8).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub boiling: Option<Boiling>,
}

impl Interfaces {
    /// The hydrostatic parts of the interface faces with gravity, at the
    /// first call (stage HP6): the reference densities of the buoyancy
    /// model, or of the fluids at the start without one.
    fn set_heads(&mut self, fl: &crate::simplec::Flow) {
        let Some((g, x0)) = self.gravity else {
            return;
        };
        if self.list.iter().all(|i| !i.head_l.is_empty()) {
            return;
        }
        let own = crate::fluids::part_reference_densities(fl);
        let rho = |c: usize| match fl.buoyancy.as_deref() {
            Some(b) => b.reference_of(c),
            None => own.as_ref().map_or(fl.phys.rho_at(c), |r| r[c]),
        };
        let Some(view) = fl.cht.as_deref().map(|c| c.view.clone()) else {
            return;
        };
        for i in &mut self.list {
            let h = |f: &Face, c: u32| {
                let x = view.geo.face_centroid[f.full];
                rho(c as usize)
                    * (g[0] * (x[0] - x0[0]) + g[1] * (x[1] - x0[1]) + g[2] * (x[2] - x0[2]))
            };
            i.head_l = i.faces.iter().map(|f| h(f, f.liquid_flow)).collect();
            i.head_v = i.faces.iter().map(|f| h(f, f.vapour_flow)).collect();
        }
    }
}

/// The values of `b` at `cells` in an array of all `n` cells, zero
/// elsewhere (on ranks those of every cell).
fn values_at(
    dev: &mut dyn crate::device::FlowDevice,
    b: crate::device::Buf,
    cells: &[u32],
    n: usize,
) -> Result<Vec<f64>> {
    if dev.comm().is_some() {
        return dev.download(b);
    }
    let mut all = vec![0.0; n];
    for (&c, v) in cells.iter().zip(dev.gather(b, cells)?) {
        all[c as usize] = v;
    }
    Ok(all)
}

impl Interfaces {
    /// The two cells `of` every interface face, each once.
    fn cells(&self, of: impl Fn(&Face) -> [u32; 2]) -> Vec<u32> {
        let mut c: Vec<u32> = self
            .list
            .iter()
            .flat_map(|i| i.faces.iter())
            .flat_map(of)
            .collect();
        c.sort_unstable();
        c.dedup();
        c
    }

    /// The wick cells (HP7), at the first call: the cells of the porous
    /// regions of the `[fluid]` (the liquid), each with the nearest face of
    /// a wick surface and its hydrostatic head.
    fn set_wick(&mut self, fl: &crate::simplec::Flow) {
        if self.wick.is_some() {
            return;
        }
        let (Some(view), Some(po)) = (
            fl.cht.as_deref().map(|c| c.view.clone()),
            fl.porous.as_ref(),
        ) else {
            return;
        };
        let geo = &view.geo;
        let targets: Vec<(u32, u32, [f64; 3])> = self
            .list
            .iter()
            .enumerate()
            .flat_map(|(k, i)| {
                i.faces
                    .iter()
                    .enumerate()
                    .map(move |(j, f)| (k as u32, j as u32, geo.face_centroid[f.full]))
            })
            .collect();
        let own = crate::fluids::part_reference_densities(fl);
        let rho = |c: usize| match fl.buoyancy.as_deref() {
            Some(b) => b.reference_of(c),
            None => own.as_ref().map_or(fl.phys.rho_at(c), |r| r[c]),
        };
        let tree = crate::nearest::Nearest::new(targets.iter().map(|t| t.2));
        let mut cells = Vec::new();
        for b in &po.blocks {
            if crate::energy::own_fluid(&view.full_case, &b.name) {
                continue;
            }
            for &c in &b.cells {
                let x = geo.cell_centroid[view.cell[c] as usize];
                let Some((k, j, _)) = tree.find(x).map(|i| targets[i as usize]) else {
                    continue;
                };
                let head = self.gravity.map_or(0.0, |(g, x0)| {
                    rho(c) * (g[0] * (x[0] - x0[0]) + g[1] * (x[1] - x0[1]) + g[2] * (x[2] - x0[2]))
                });
                cells.push((c as u32, k, j, head));
            }
        }
        self.wick = Some(Wick {
            cells,
            se: vec![1.0; fl.disc.n_cells],
            wet: vec![1.0; fl.disc.n_cells],
            started: vec![false; self.list.len()],
            calls: 0,
            change: 0.0,
        });
    }

    /// The saturation of the wick from the capillary pressure it has to
    /// hold (HP7): p_c = p_v − p_l of the static pressures, with p_v of the
    /// nearest face of the wick surface and zero at the wettest face;
    /// s_e = 1 up to the entry pressure p_e = 2σ/r, (p_e/p_c)^λ above it
    /// (Brooks and Corey), relaxed; the relative permeability
    /// k_rl = s_e^(3 + 2/λ) of the liquid goes to the porous resistance.
    fn update_saturation(&mut self, fl: &mut crate::simplec::Flow, p: &[f64]) {
        let Some(w) = self.wick.as_mut() else {
            return;
        };
        let zero: Vec<f64> = self
            .list
            .iter()
            .map(|i| {
                (0..i.faces.len())
                    .map(|j| i.vapour_static(p, j) - i.liquid_static(p, j))
                    .fold(f64::INFINITY, f64::min)
            })
            .collect();
        w.calls += 1;
        for (k, i) in self.list.iter().enumerate() {
            let (level, net, latest) = DRAIN_START;
            if (i.change < level && i.residual < net) || w.calls > latest {
                w.started[k] = true;
            }
        }
        w.change = 0.0;
        let mut kr = vec![1.0; w.se.len()];
        for &(c, k, j, head) in &w.cells {
            if !w.started[k as usize] {
                continue;
            }
            let i = &self.list[k as usize];
            let (Some(r), true) = (i.sec.pore_radius, i.dries() && i.t0.is_finite()) else {
                continue;
            };
            let lambda = i.sec.pore_size_index.unwrap_or(2.0);
            let relax = i.sec.saturation_relaxation.unwrap_or(SATURATION_RELAXATION);
            let entry = 2.0 * i.sigma(i.t0) / r;
            let pc = i.vapour_static(p, j as usize) - (p[c as usize] + head) - zero[k as usize];
            let target = if pc <= entry {
                1.0
            } else {
                (entry / pc).powf(lambda)
            };
            let s = &mut w.se[c as usize];
            let step = relax * (target - *s);
            *s += step;
            w.change = w.change.max(step.abs());
            // below the floor the liquid is all but immobile: the face it
            // wets shrinks with the permeability it would have, else a dry
            // patch would draw its liquid through the floor
            let floor = i.sec.permeability_floor.unwrap_or(KR_MIN);
            let k = s.powf(3.0 + 2.0 / lambda);
            kr[c as usize] = k.max(floor);
            w.wet[c as usize] = *s * (k / floor).min(1.0);
        }
        if let Some(po) = fl.porous.as_mut() {
            po.relative = kr;
        }
    }

    /// The nucleation of the wick of interface `k` at the wall (HP8): over
    /// the faces between a solid cell and a wet cell of its wick
    /// (s_e ≥ 0.5), with T_f the face temperature from the two cell
    /// temperatures and their conductances and p_l the static pressure of
    /// the liquid in the wick cell (the operating pressure plus the reduced
    /// pressure, the hydrostatic head and the level of the vapour at the
    /// wettest face, where the meniscus is flat), the largest
    /// (p_sat(T_f) − p_l)/(2σ/r_n) (above 1 bubbles grow at the wall and
    /// block the liquid return) and the smallest ratio of the superheat at
    /// which they would, T_sat(p_l + 2σ/r_n) − T₀, to the superheat of the
    /// wall, T_f − T₀ (the superheat grows with the load).
    fn nucleation(
        &self,
        k: usize,
        view: &FluidView,
        p: &[f64],
        t: &[f64],
        kc: &[f64],
    ) -> Option<Nucleation> {
        let w = self.wick.as_ref()?;
        let i = &self.list[k];
        if !i.t0.is_finite() {
            return None;
        }
        let (mesh, geo) = (&view.mesh, &view.geo);
        let n = i.faces.len();
        let zero = (0..n)
            .map(|j| i.vapour_static(p, j) - i.liquid_static(p, j))
            .fold(f64::INFINITY, f64::min);
        let pm = {
            let area: f64 = i.faces.iter().map(|f| f.area).exact_sum();
            (0..n)
                .map(|j| i.vapour_static(p, j) * i.faces[j].area)
                .exact_sum()
                / area
        };
        let p0 = i.line.p_sat(i.t0);
        let limit = 2.0 * i.sigma(i.t0) / i.sec.nucleation_radius.unwrap_or(NUCLEATION_RADIUS);
        // the wick cells of this interface by their cell of the full mesh
        let mut of = vec![u32::MAX; mesh.n_cells];
        for (x, &(c, kk, _, _)) in w.cells.iter().enumerate() {
            if kk as usize == k && w.se[c as usize] >= 0.5 {
                of[view.cell[c as usize] as usize] = x as u32;
            }
        }
        let dist = |c: usize, f: usize, n: [f64; 3]| {
            let (xc, xf) = (geo.cell_centroid[c], geo.face_centroid[f]);
            ((xf[0] - xc[0]) * n[0] + (xf[1] - xc[1]) * n[1] + (xf[2] - xc[2]) * n[2])
                .abs()
                .max(1e-300)
        };
        let mut used = f64::NEG_INFINITY;
        let mut decided: Option<(f64, Boiling)> = None;
        for f in 0..mesh.n_interior_faces() {
            let (o, nb) = (mesh.owner[f] as usize, mesh.neighbour[f] as usize);
            let (wick, solid) = match (of[o] != u32::MAX, of[nb] != u32::MAX) {
                (true, false) if view.solid[nb].is_some() => (o, nb),
                (false, true) if view.solid[o].is_some() => (nb, o),
                _ => continue,
            };
            let s = geo.face_area[f];
            let a = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt();
            let nrm = [s[0] / a, s[1] / a, s[2] / a];
            let (gw, gs) = (
                kc[wick] / dist(wick, f, nrm),
                kc[solid] / dist(solid, f, nrm),
            );
            let tf = (gw * t[wick] + gs * t[solid]) / (gw + gs);
            let (c, _, _, head) = w.cells[of[wick] as usize];
            let pl = p0 + p[c as usize] + head + zero - pm;
            used = used.max((i.line.p_sat(tf) - pl) / limit);
            let superheat = tf - i.t0;
            if superheat > 1e-9 {
                let grow = i.line.t_sat(pl + limit) - i.t0;
                let r = grow / superheat;
                if r.is_finite() && decided.as_ref().is_none_or(|b| r < b.0) {
                    decided = Some((
                        r,
                        Boiling {
                            at: geo.face_centroid[f],
                            wall_temperature: tf,
                            liquid_pressure: pl,
                            nucleation_pressure: limit,
                            wall_superheat: superheat,
                            nucleation_superheat: grow,
                        },
                    ));
                }
            }
        }
        used.is_finite().then(|| Nucleation {
            used,
            boiling: decided.map(|d| d.1),
        })
    }

    /// The share of face `j` of interface `i` the wick wets (1 without
    /// dry-out).
    fn wetness(&self, i: &Interface, j: usize) -> f64 {
        match (&self.wick, i.dries()) {
            (Some(w), true) => w.wet[i.faces[j].liquid_flow as usize],
            _ => 1.0,
        }
    }

    /// The dry share of the area of interface `i` (number `k`) and the
    /// lowest saturation of its wick, with dry-out.
    fn dry_out(&self, k: usize, i: &Interface) -> (Option<f64>, Option<f64>) {
        if !i.dries() {
            return (None, None);
        }
        let area: f64 = i.faces.iter().map(|f| f.area).exact_sum();
        let dry: f64 = (0..i.faces.len())
            .map(|j| (1.0 - self.wetness(i, j)) * i.faces[j].area)
            .exact_sum();
        let sr = i.sec.residual_saturation.unwrap_or(0.0);
        let low = self.wick.as_ref().map_or(1.0, |w| {
            w.cells
                .iter()
                .filter(|x| x.1 as usize == k)
                .map(|x| w.se[x.0 as usize])
                .fold(1.0, f64::min)
        });
        (Some(dry / area), Some(sr + (1.0 - sr) * low))
    }

    /// The saturation of the wick as a cell field of the full mesh for
    /// `fields.vtkhdf` (HP7; NaN outside the wick).
    pub fn saturation_field(&self, fl: &mut crate::simplec::Flow) {
        let Some(w) = self
            .wick
            .as_ref()
            .filter(|_| self.list.iter().any(Interface::dries))
        else {
            return;
        };
        let Some(c) = fl.cht.as_deref_mut() else {
            return;
        };
        let n = c.view.mesh.n_cells;
        let mut s = vec![f64::NAN; n];
        for &(cell, k, _, _) in &w.cells {
            let sr = self.list[k as usize].sec.residual_saturation.unwrap_or(0.0);
            s[c.view.cell[cell as usize] as usize] = sr + (1.0 - sr) * w.se[cell as usize];
        }
        let mut fields =
            c.fe.phys
                .phase_fields
                .as_deref()
                .cloned()
                .unwrap_or_default();
        fields.retain(|(name, _)| name != "saturation");
        fields.push(("saturation".to_string(), s));
        c.fe.phys.phase_fields = Some(std::sync::Arc::new(fields));
    }
}

impl Interface {
    /// Whether the wick of this interface can dry out (HP7).
    fn dries(&self) -> bool {
        self.sec.pore_radius.is_some() && self.sec.dry_out.unwrap_or(true)
    }

    /// σ at `t` (N/m).
    fn sigma(&self, t: f64) -> f64 {
        self.sec
            .surface_tension
            .unwrap_or_else(|| steam::surface_tension(t))
    }

    /// The static pressure of the vapour at face `j` from the reduced
    /// pressure `p` of the flow (Pa, relative to the operating level).
    fn vapour_static(&self, p: &[f64], j: usize) -> f64 {
        p[self.faces[j].vapour_flow as usize] + self.head_v.get(j).copied().unwrap_or(0.0)
    }

    /// The same of the liquid.
    fn liquid_static(&self, p: &[f64], j: usize) -> f64 {
        p[self.faces[j].liquid_flow as usize] + self.head_l.get(j).copied().unwrap_or(0.0)
    }

    /// The hydrostatic part of p_v − p_l at face `j` (Pa).
    fn head_difference(&self, j: usize) -> f64 {
        self.head_v.get(j).copied().unwrap_or(0.0) - self.head_l.get(j).copied().unwrap_or(0.0)
    }

    fn h_fg(&self, t: f64) -> f64 {
        match (self.sec.latent_heat, self.line) {
            (Some(h), _) => h,
            (None, Line::Clapeyron { h_fg, .. }) => h_fg,
            (None, Line::Water) => steam::saturation_t(t).map_or(f64::NAN, |s| s.h_fg()),
        }
    }
}

/// The heat transfer coefficient of the kinetic resistance of an
/// evaporating or condensing interface (W/(m² K)), Schrage's relation
/// linearised about saturation (Carey 1992, eq. 4.153): accommodation `a`,
/// latent heat, vapour density, saturation temperature and pressure.
pub fn kinetic_coefficient(a: f64, h_fg: f64, rho_v: f64, t_sat: f64, p_sat: f64) -> f64 {
    let r_gas = p_sat / (rho_v * t_sat);
    2.0 * a / (2.0 - a) * h_fg * h_fg * rho_v / t_sat
        * (1.0 / (2.0 * std::f64::consts::PI * r_gas * t_sat)).sqrt()
        * (1.0 - p_sat / (2.0 * rho_v * h_fg))
}

/// The faces of an interface from its two walls of the flow mesh.
fn faces_of(
    view: &FluidView,
    flow_mesh: &foehncraft_mesh::Mesh,
    liquid: std::ops::Range<usize>,
    vapour: std::ops::Range<usize>,
    ni: usize,
) -> Result<Vec<Face>> {
    let (mesh, geo) = (&view.mesh, &view.geo);
    let by_full: std::collections::HashMap<u32, usize> =
        vapour.map(|fv| (view.face[fv], fv)).collect();
    let mut out = Vec::new();
    for fl in liquid {
        let full = view.face[fl] as usize;
        let Some(&fv) = by_full.get(&(full as u32)) else {
            anyhow::bail!("phase-change interface: a face without its vapour side");
        };
        let (s, area) = geo.normal_area(full);
        let (lf, vf) = (flow_mesh.owner[fl], flow_mesh.owner[fv]);
        let (lc, vc) = (view.cell[lf as usize], view.cell[vf as usize]);
        // the unit normal of the full face points from its owner
        let sign = if mesh.owner[full] == lc { 1.0 } else { -1.0 };
        let normal = [sign * s[0], sign * s[1], sign * s[2]];
        let dist = |c: u32| -> f64 {
            (0..3)
                .map(|d| {
                    (geo.face_centroid[full][d] - geo.cell_centroid[c as usize][d]) * normal[d]
                })
                .sum::<f64>()
                .abs()
        };
        out.push(Face {
            liquid: lc,
            vapour: vc,
            liquid_flow: lf,
            vapour_flow: vf,
            liquid_b: fl - ni,
            vapour_b: fv - ni,
            area,
            normal,
            dl: dist(lc),
            dv: dist(vc),
            full,
        });
    }
    Ok(out)
}

/// One phase-change interface at the end of a run.
#[derive(Debug, Clone, Serialize)]
pub struct Summary {
    /// The `[interfaces]` entry.
    pub interface: String,
    /// The region of the liquid and of the vapour.
    pub liquid: String,
    /// See `liquid`.
    pub vapour: String,
    /// Number of faces and their area (m²).
    pub faces: usize,
    /// See `faces`.
    pub area: f64,
    /// The saturation level T₀ (K) and p₀ = p_sat(T₀) (Pa): the operating
    /// point of the vapour.
    pub saturation_temperature: f64,
    /// See `saturation_temperature`.
    pub saturation_pressure: f64,
    /// The lowest and the highest interface temperature (K).
    pub interface_temperature: [f64; 2],
    /// h_fg (J/kg).
    pub latent_heat: f64,
    /// The mass flows that evaporate and that condense (kg/s); equal in a
    /// steady state.
    pub evaporation: f64,
    /// See `evaporation`.
    pub condensation: f64,
    /// The heat carried as latent heat (W).
    pub heat: f64,
    /// The largest mass flux (kg/(m² s)).
    pub mass_flux_max: f64,
    /// The range of the vapour pressure along the interface (Pa).
    pub vapour_pressure_drop: f64,
    /// The range of the liquid pressure along the interface (Pa).
    pub liquid_pressure_drop: f64,
    /// The largest capillary pressure p_v − p_l the wick has to hold
    /// (Pa), with a flat meniscus at the wettest point.
    pub capillary_pressure: f64,
    /// With gravity (stage HP6): the range of the hydrostatic part of
    /// p_v − p_l along the interface, (ρ_v − ρ_l) g·Δx (Pa; 0 without).
    pub gravity_head: f64,
    /// The capillary limit 2σ/r (Pa), with `pore_radius`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub capillary_limit: Option<f64>,
    /// `capillary_pressure` over the limit: above 1 the wick dries out.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub capillary_use: Option<f64>,
    /// With dry-out (stage HP7): the share of the interface area the wick
    /// no longer wets, Σ (1 − w) A / Σ A over the faces (w = s_e, lower
    /// where the liquid is all but immobile).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub dry_fraction: Option<f64>,
    /// With dry-out: the lowest liquid saturation s of the wick.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub saturation_min: Option<f64>,
    /// The last change of the saturation level (K).
    pub level_change: f64,
    /// The net mass flow the last energy solve left at the interface over
    /// the mass flow that evaporates (the residual of the level).
    pub level_residual: f64,
}
