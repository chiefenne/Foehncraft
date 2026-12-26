//! The full enthalpy of the two-fluid model (L3, stage MP5c): a
//! temperature per phase for the liquid and every dispersed phase, the
//! heat exchange of each dispersed phase with the liquid, the density of
//! each phase from its pressure and temperature with the volume source of
//! its change, and the phase change at the local saturation temperature;
//! the kernels are those of [`foehncraft_kernels::twofluid_energy`].
//!
//! **Equations.** Each phase k has the temperature form of its enthalpy
//! with constant c_p,k and k_k,
//!
//! α_k ρ_k c_p,k (∂T_k/∂t + u_k·∇T_k) = ∇·(α_k (k_k + c_p,k μ_t,k/Pr_t)
//!     ∇T_k) + H_k (T_l − T_k) + q‴_wall,
//!
//! H_k the series coefficient of Ranz & Marshall on the liquid side and
//! conduction inside ([`foehncraft_kernels::twofluid_energy::sides`]); the
//! liquid takes Σ_k H_k (T_k − T_l) and the heat of the walls of
//! `heat_flux`. ρ_k = ρ_k(p, T_k) of its density model at the absolute
//! pressure p_op + p + ρ_l g·(x − x_ref), x_ref the mean height of the
//! pressure boundaries (the solver's p leaves out the hydrostatic part of
//! the liquid). The momentum and the mass fluxes keep the reference
//! density of each phase (`[two_fluid.gas] density`); the change of ρ_k
//! along the path of the phase enters its fraction and the volume
//! continuity as S_k = −(α_k/ρ_k) D_kρ_k/Dt.
//!
//! **Discretisation.** Per step: (1) after the advection of the fractions,
//! ρ_k of the temperatures and the pressure of the step start, S_k (the
//! change of the last step, lagged as the phase change of MP2 and MP4)
//! into α_k and the continuity source of the pressure equation; (2) the
//! outer iterations; (3) the temperature equations of all phases with the
//! final fluxes, backward Euler, upwind convection of the heat-capacity
//! flux c_p α_f ṁ ρ_up/ρ_ref (the scalar rows with the capacity α_k ρ_k
//! c_p,k, in the bounded form), then the heat exchange of each cell,
//! implicit in all phases at once (Σ C T kept to round-off, no overshoot
//! at any step size).

use super::TwoFluid;
use crate::device::{
    Buf, Buf3, EnergyBufs, EnergyConsts, EnergyOp, ScalarFaceArgs, ScalarRowArgs, ScalarTime,
};
use crate::diag::{self, Diagnostic};
use crate::simplec::Flow;
use anyhow::Result;
use foehncraft_core::exact::ExactSumIter;
use foehncraft_kernels::twofluid_energy as ke;
use foehncraft_mesh::{Geometry, Mesh};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

#[path = "twofluid_cavitation.rs"]
pub mod cavitation;
pub use cavitation::{
    CavitationSection, CavitationTotals, ErosionSection, ErosionTotals, VapourPressure,
};

/// The universal gas constant (J/(mol K)).
const R_UNIVERSAL: f64 = 8.314_462_618;

/// The density model of a phase.
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum DensityModel {
    /// The density of `[fluid]` or of the phase, constant.
    #[default]
    Constant,
    /// ρ = p M/(R T) (needs `molar_mass`).
    IdealGas,
    /// Water (the liquid) or steam (a dispersed phase) of IAPWS-IF97 at
    /// (p, T).
    If97,
    /// The saturated vapour of the liquid of `[two_fluid.cavitation]` at
    /// its temperature: IF97 for water, the fits of the liquid library for
    /// the others, e.g. nitrogen (only the vapour of cavitation; CV2b).
    Saturated,
}

/// One `[two_fluid.energy.phase.<name>]`: the heat of a dispersed phase.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PhaseEnergySection {
    /// Specific heat c_p (J/(kg K)).
    pub specific_heat: f64,
    /// Thermal conductivity (W/(m K)).
    pub conductivity: f64,
    /// The density model (default constant: that of the phase).
    #[serde(default)]
    pub density: DensityModel,
    /// Molar mass (kg/mol) of `density = "ideal-gas"`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub molar_mass: Option<f64>,
    /// The temperature (K) at the start (default: that of the liquid).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub initial_temperature: Option<f64>,
    /// Nu inside a bubble or drop (default 2: conduction in a sphere).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub inside_nusselt: Option<f64>,
}

/// `[two_fluid.energy]`: the temperature of every phase (MP5c).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct EnergySection {
    /// Specific heat of the liquid c_p,l (J/(kg K)).
    pub liquid_specific_heat: f64,
    /// Thermal conductivity of the liquid (W/(m K)).
    pub liquid_conductivity: f64,
    /// The density model of the liquid (default constant, that of
    /// `[fluid]`; `if97`: liquid water at (p, T)).
    #[serde(default)]
    pub liquid_density: DensityModel,
    /// The liquid's temperature (K) at the start, also of every phase
    /// without its own.
    pub initial_temperature: f64,
    /// The temperature (K) of all phases per inflow boundary.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub inflow_temperature: BTreeMap<String, f64>,
    /// The heat flux into the liquid (W/m²) per wall boundary.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub heat_flux: BTreeMap<String, f64>,
    /// Pr_t of the turbulent conductivity (default 0.85).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub turbulent_prandtl: Option<f64>,
    /// The heat of each dispersed phase, by its name (`[two_fluid.gas]
    /// name`, default "gas").
    #[serde(default)]
    pub phase: BTreeMap<String, PhaseEnergySection>,
    /// The dispersed phase that is the vapour of the liquid (water): it
    /// evaporates from and condenses into the liquid at the saturation
    /// temperature of the local pressure (IAPWS-IF97); its density must be
    /// `if97`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub phase_change: Option<String>,
}

fn bad(key: &str, msg: String) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::TWO_FLUID_CONFIG, msg).key(key.to_string()))
}

/// The ranges of `[two_fluid.energy]`.
pub fn validate(case: &crate::case::FlowCase) -> Result<()> {
    let t = &case.two_fluid;
    let Some(e) = &t.energy else {
        return Ok(());
    };
    let pos = |x: f64| x > 0.0 && x.is_finite();
    if t.boiling.is_some() {
        return Err(diag::err(Diagnostic::new(
            diag::TWO_FLUID_UNSUPPORTED,
            "[two_fluid.energy] and [two_fluid.boiling] cannot be used together in this \
             version (the boiling has its own energy equations)"
                .to_string(),
        )));
    }
    if !(pos(e.liquid_specific_heat) && pos(e.liquid_conductivity)) {
        return Err(bad(
            "two_fluid.energy",
            "[two_fluid.energy] liquid_specific_heat and liquid_conductivity must be > 0".into(),
        ));
    }
    if matches!(
        e.liquid_density,
        DensityModel::IdealGas | DensityModel::Saturated
    ) {
        return Err(bad(
            "two_fluid.energy.liquid_density",
            "[two_fluid.energy] liquid_density = \"ideal-gas\" or \"saturated\" is not a \
             liquid; use \"constant\" or \"if97\""
                .into(),
        ));
    }
    let temp = |key: &str, v: f64| -> Result<()> {
        if pos(v) {
            Ok(())
        } else {
            Err(bad(
                &format!("two_fluid.energy.{key}"),
                format!("[two_fluid.energy] {key} {v} K must be > 0"),
            ))
        }
    };
    temp("initial_temperature", e.initial_temperature)?;
    if let Some(p) = e.turbulent_prandtl
        && !pos(p)
    {
        return Err(bad(
            "two_fluid.energy.turbulent_prandtl",
            format!("[two_fluid.energy] turbulent_prandtl {p} must be > 0"),
        ));
    }
    for (name, v) in &e.inflow_temperature {
        temp("inflow_temperature", *v)?;
        if !case.boundary.contains_key(name) {
            return Err(bad(
                "two_fluid.energy.inflow_temperature",
                format!(
                    "[two_fluid.energy.inflow_temperature] names the boundary `{name}`, which \
                     the case does not have"
                ),
            ));
        }
    }
    for (name, q) in &e.heat_flux {
        if !q.is_finite() {
            return Err(bad(
                "two_fluid.energy.heat_flux",
                format!("[two_fluid.energy.heat_flux] {name} = {q} must be finite"),
            ));
        }
        if !matches!(
            case.boundary.get(name),
            Some(crate::bc::BoundaryCondition::Wall { .. })
        ) {
            return Err(bad(
                "two_fluid.energy.heat_flux",
                format!("[two_fluid.energy.heat_flux] names `{name}`, which is not a wall"),
            ));
        }
    }
    let phases = t.dispersed();
    for name in e.phase.keys() {
        if !phases.iter().any(|g| &g.name == name) {
            return Err(bad(
                "two_fluid.energy.phase",
                format!(
                    "[two_fluid.energy.phase.{name}] names no dispersed phase (the phases are \
                     {:?})",
                    phases.iter().map(|g| g.name.as_str()).collect::<Vec<_>>()
                ),
            ));
        }
    }
    for g in &phases {
        let key = format!("two_fluid.energy.phase.{}", g.name);
        let Some(pe) = e.phase.get(&g.name) else {
            return Err(bad(
                &key,
                format!(
                    "[two_fluid.energy] needs [{key}] with specific_heat and conductivity of \
                     the phase `{}`",
                    g.name
                ),
            ));
        };
        if !(pos(pe.specific_heat) && pos(pe.conductivity)) {
            return Err(bad(
                &key,
                format!("[{key}] specific_heat and conductivity must be > 0"),
            ));
        }
        if let Some(v) = pe.initial_temperature {
            temp("phase.initial_temperature", v)?;
        }
        if let Some(n) = pe.inside_nusselt
            && !pos(n)
        {
            return Err(bad(&key, format!("[{key}] inside_nusselt {n} must be > 0")));
        }
        match pe.density {
            DensityModel::IdealGas if !pe.molar_mass.is_some_and(pos) => {
                return Err(bad(
                    &key,
                    format!("[{key}] density = \"ideal-gas\" needs molar_mass > 0 (kg/mol)"),
                ));
            }
            DensityModel::Saturated if t.cavitation.as_ref().is_none_or(|c| c.phase != g.name) => {
                return Err(bad(
                    &key,
                    format!(
                        "[{key}] density = \"saturated\" is the vapour of [two_fluid.cavitation] \
                         only"
                    ),
                ));
            }
            DensityModel::IdealGas
            | DensityModel::Constant
            | DensityModel::If97
            | DensityModel::Saturated => {}
        }
    }
    if let Some(v) = &e.phase_change {
        let key = "two_fluid.energy.phase_change";
        match e.phase.get(v) {
            None => {
                return Err(bad(
                    key,
                    format!(
                        "[two_fluid.energy] phase_change names `{v}`, which is no dispersed phase"
                    ),
                ));
            }
            Some(pe) if pe.density != DensityModel::If97 => {
                return Err(bad(
                    key,
                    format!(
                        "[two_fluid.energy] phase_change: the vapour `{v}` needs density = \"if97\" \
                         (steam of IAPWS-IF97)"
                    ),
                ));
            }
            Some(_) => {}
        }
    }
    Ok(())
}

/// The totals of the energy (for `result.json` and `two_fluid.csv`).
#[derive(Debug, Clone, Default, Serialize, Deserialize, schemars::JsonSchema, PartialEq)]
pub struct EnergyTotals {
    /// The heat content Σ V α_k ρ_k c_p,k T_k of all phases (J).
    pub heat: f64,
    /// The heat content at the start (J).
    pub heat_start: f64,
    /// Heat into the liquid through the heated walls (W).
    pub wall_heat: f64,
    /// Enthalpy flowing out less in through the boundaries (W).
    pub enthalpy_out: f64,
    /// The time integrals of `wall_heat` and `enthalpy_out` (J).
    pub wall_heat_sum: f64,
    /// See `wall_heat_sum`.
    pub enthalpy_out_sum: f64,
    /// The heat balance heat − heat_start + enthalpy_out_sum −
    /// wall_heat_sum (J), and relative to the largest of its terms (at
    /// least 10⁻⁶ of the heat content at the start).
    pub imbalance: f64,
    /// See `imbalance`.
    pub imbalance_relative: f64,
    /// The smallest and largest temperature of the liquid and of each
    /// dispersed phase (K).
    pub liquid_temperature: [f64; 2],
    /// See `liquid_temperature`.
    pub phase_temperature: Vec<[f64; 2]>,
    /// The smallest and largest density of each dispersed phase (kg/m³).
    pub phase_density: Vec<[f64; 2]>,
    /// The largest |S_k| Δt of the step: the volume source of the density
    /// change per step.
    pub volume_source_max: f64,
    /// Iterations of the temperature solves of the last step (the liquid
    /// first).
    pub iterations: Vec<usize>,
    /// The vapour made in the last step (kg/s; negative: condensed) and
    /// since the start (kg), with `phase_change`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub vapour_made: Option<f64>,
    /// See `vapour_made`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub vapour_made_sum: Option<f64>,
    /// The totals of cavitation (step 36, CV1).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cavitation: Option<CavitationTotals>,
}

/// The temperature state of one phase.
#[derive(Debug, Clone, Copy)]
struct PhaseHeat {
    c: ke::PhaseConst,
    t: Buf,
    t_old: Buf,
    rho: Buf,
    rho_old: Buf,
    cap: Buf,
    su: Buf,
    sp: Buf,
    dalpha: Buf,
    psi: Buf,
    /// The boundary arrays (a, b): a = 0 fixed at the inflows.
    bc: (Buf, Buf),
}

/// The arrays of the phase change per cell.
#[derive(Debug, Clone, Copy)]
struct ChangeBufs {
    gamma: Buf,
    alpha_out: Buf,
    qsu_l: Buf,
    qsp_l: Buf,
    qsu_g: Buf,
    qsp_g: Buf,
}

/// The energy state of a two-fluid flow.
#[derive(Debug)]
pub struct Energy {
    liquid: PhaseHeat,
    disp: Vec<PhaseHeat>,
    prt: f64,
    /// p_op + ρ_l g·(x − x_ref) per cell.
    p_base: Buf,
    /// The liquid's wall heat per cell (W/m³), `None` without heated walls.
    q_wall: Option<Buf>,
    /// The continuity source −V Σ S per cell (m³/s), and its part that
    /// stays over the outer iterations (the phase change).
    src: Buf,
    src_base: Buf,
    /// Any density not constant: the volume sources are on.
    compressible: bool,
    /// The phase change: the dispersed phase of the vapour and its arrays
    /// (also of cavitation).
    pc: Option<(usize, ChangeBufs)>,
    /// Cavitation (step 36, CV1): the rate of the vapour `pc` from the
    /// pressure in place of the heat at the interface.
    cav: Option<cavitation::Cav>,
    conv: Buf,
    gam: Buf,
    grad: Buf3,
    psi: Buf,
    /// The inflow temperature per boundary face (NaN elsewhere).
    t_in: Vec<f64>,
    /// The wall heat (W).
    q_total: f64,
    /// The totals.
    pub totals: EnergyTotals,
}

impl Energy {
    /// The bubble diameter per cell of the dispersed phase `i` when it is
    /// the vapour of cavitation (step 36): drag, lift, wall force and
    /// dispersion act on bubbles of that size.
    pub fn bubble_diameter(&self, i: usize) -> Option<Buf> {
        self.cav.as_ref().and_then(|c| c.diameter_of(i))
    }

    /// The continuity source per cell (m³/s) when a density changes.
    pub fn source(&self) -> Option<Buf> {
        self.compressible.then_some(self.src)
    }

    /// The density per cell of the liquid (0) or of the dispersed phase
    /// i − 1.
    pub(super) fn density(&self, i: usize) -> Buf {
        i.checked_sub(1)
            .map_or(self.liquid.rho, |d| self.disp[d].rho)
    }

    /// Writes the erosion indicators of the walls (CV6).
    pub(super) fn write_erosion(
        &self,
        out: &std::path::Path,
        case: &str,
        at: (usize, Option<f64>),
    ) -> Result<()> {
        match self.cav.as_ref().and_then(|c| c.erosion.as_deref()) {
            Some(e) => e.write(out, case, at),
            None => Ok(()),
        }
    }

    /// The vapour pressure (Pa) of cavitation at `t` (K).
    pub(super) fn vapour_pressure(&self, t: f64) -> Option<f64> {
        self.cav
            .as_ref()
            .map(|c| foehncraft_kernels::cavitation::vapour_pressure(&c.constants(), t))
    }

    fn all(&self) -> impl Iterator<Item = &PhaseHeat> {
        std::iter::once(&self.liquid).chain(&self.disp)
    }

    /// The base of the absolute pressure per cell.
    pub(super) fn p_base(&self) -> Buf {
        self.p_base
    }

    /// The cell arrays of a restart file: per phase T and ρ, and the
    /// continuity source.
    pub(super) fn restart_cells(
        &self,
        dev: &mut dyn crate::device::FlowDevice,
    ) -> Result<Vec<(String, Vec<f64>)>> {
        let mut v = Vec::new();
        for (i, h) in self.all().enumerate() {
            v.push((format!("energy_t_{i}"), dev.download(h.t)?));
            v.push((format!("energy_rho_{i}"), dev.download(h.rho)?));
            v.push((format!("energy_rho_old_{i}"), dev.download(h.rho_old)?));
            v.push((format!("energy_source_{i}"), dev.download(h.dalpha)?));
        }
        v.push(("energy_source".to_string(), dev.download(self.src)?));
        if let Some(c) = &self.cav {
            v.extend(c.restart_cells(dev)?);
        }
        Ok(v)
    }

    /// Takes the arrays of [`Self::restart_cells`] by name from `get`.
    pub(super) fn restore_cells(
        &mut self,
        dev: &mut dyn crate::device::FlowDevice,
        get: &mut dyn FnMut(&str) -> Result<Vec<f64>>,
        totals: Option<&EnergyTotals>,
    ) -> Result<()> {
        let list: Vec<PhaseHeat> = self.all().copied().collect();
        for (i, h) in list.iter().enumerate() {
            dev.upload(h.t, &get(&format!("energy_t_{i}"))?)?;
            dev.upload(h.rho, &get(&format!("energy_rho_{i}"))?)?;
            dev.upload(h.rho_old, &get(&format!("energy_rho_old_{i}"))?)?;
            dev.upload(h.dalpha, &get(&format!("energy_source_{i}"))?)?;
        }
        dev.upload(self.src, &get("energy_source")?)?;
        if let Some(c) = &mut self.cav {
            c.restore_cells(dev, get, totals.and_then(|t| t.cavitation.as_ref()))?;
        }
        Ok(())
    }
}

#[allow(clippy::too_many_arguments)]
/// The constants of a phase of reference density `rho`, viscosity `mu`,
/// diameter `d` and the settings of its heat.
fn constants(
    model: DensityModel,
    molar_mass: Option<f64>,
    liquid: bool,
    rho: f64,
    mu: f64,
    d: f64,
    cp: f64,
    k: f64,
    nu_in: f64,
) -> ke::PhaseConst {
    ke::PhaseConst {
        model: match model {
            DensityModel::Constant => ke::DENSITY_CONSTANT,
            DensityModel::IdealGas => ke::DENSITY_IDEAL_GAS,
            DensityModel::If97 if liquid => ke::DENSITY_IF97_LIQUID,
            DensityModel::If97 => ke::DENSITY_IF97_VAPOUR,
            // set by the cavitation's attach
            DensityModel::Saturated => ke::DENSITY_IF97_SATURATED,
        },
        liquid: 0,
        rho_ref: rho,
        r_gas: molar_mass.map_or(0.0, |m| R_UNIVERSAL / m),
        cp,
        k,
        mu,
        d,
        nu_in,
    }
}

/// Attaches `[two_fluid.energy]` (after the two-fluid state).
pub(super) fn attach(
    fl: &mut Flow,
    tf: &TwoFluid,
    case: &crate::case::FlowCase,
    mesh: &Mesh,
    geo: &Geometry,
) -> Result<Option<Box<Energy>>> {
    let Some(e) = &case.two_fluid.energy else {
        return Ok(None);
    };
    let (nc, nf, ni) = (fl.disc.n_cells, fl.disc.n_faces, fl.disc.n_interior);
    let nb = nf - ni;
    // the absolute pressure of the densities: p_op + p + ρ_l g·(x − x_ref)
    let g = case
        .gravity
        .as_ref()
        .map(|g| g.vector)
        .unwrap_or([0.0, 0.0, 0.0]);
    let gx = |x: [f64; 3]| g[0] * x[0] + g[1] * x[1] + g[2] * x[2];
    let mut href = Vec::new();
    for p in &mesh.boundaries {
        if case.boundary.get(&p.name).is_some_and(|b| b.is_pressure()) {
            for f in p.range() {
                let s = geo.face_area[f];
                let a = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt();
                href.push((a * gx(geo.face_centroid[f]), a));
            }
        }
    }
    let area: f64 = href.iter().map(|x| x.1).exact_sum();
    let x_ref = if area > 0.0 {
        href.iter().map(|x| x.0).exact_sum() / area
    } else {
        0.0
    };
    let p_op = case.fluid.conditions().pressure;
    let rho_l = tf.liq.rho;
    let base: Vec<f64> = (0..nc)
        .map(|c| p_op + rho_l * (gx(geo.cell_centroid[c]) - x_ref))
        .collect();
    // the wall heat per cell and the inflow temperatures
    let mut q_cell = vec![0.0; nc];
    let mut q_total = Vec::new();
    for p in &mesh.boundaries {
        if let Some(&q) = e.heat_flux.get(&p.name) {
            for f in p.range() {
                let s = geo.face_area[f];
                let a = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt();
                let c = mesh.owner[f] as usize;
                q_cell[c] += q * a / fl.disc.cell_volume[c];
                q_total.push(q * a);
            }
        }
    }
    let mut t_in = vec![f64::NAN; nb];
    for p in &mesh.boundaries {
        if let Some(&t) = e.inflow_temperature.get(&p.name) {
            for f in p.range() {
                if f >= ni {
                    t_in[f - ni] = t;
                }
            }
        }
    }
    let lc = constants(
        e.liquid_density,
        None,
        true,
        rho_l,
        tf.k.mu_l,
        0.0,
        e.liquid_specific_heat,
        e.liquid_conductivity,
        0.0,
    );
    let mut dc = Vec::new();
    let mut t0 = Vec::new();
    for (g, d) in case.two_fluid.dispersed().iter().zip(&tf.disp) {
        let pe = &e.phase[&g.name];
        dc.push(constants(
            pe.density,
            pe.molar_mass,
            false,
            d.ph.rho,
            g.viscosity,
            g.diameter,
            pe.specific_heat,
            pe.conductivity,
            pe.inside_nusselt.unwrap_or(2.0),
        ));
        t0.push(pe.initial_temperature.unwrap_or(e.initial_temperature));
    }
    let compressible =
        lc.model != ke::DENSITY_CONSTANT || dc.iter().any(|c| c.model != ke::DENSITY_CONSTANT);
    let dev = fl.dev.as_mut();
    let cell = |dev: &mut dyn crate::device::FlowDevice| -> Result<Buf> {
        let x = dev.alloc(nc)?;
        dev.fill(x, 0.0)?;
        Ok(x)
    };
    let bc = |dev: &mut dyn crate::device::FlowDevice| -> Result<(Buf, Buf)> {
        let a: Vec<f64> = t_in
            .iter()
            .map(|t| if t.is_finite() { 0.0 } else { 1.0 })
            .collect();
        let v: Vec<f64> = t_in
            .iter()
            .map(|t| if t.is_finite() { *t } else { 0.0 })
            .collect();
        let (ba, bb) = (dev.alloc(nb)?, dev.alloc(nb)?);
        dev.upload(ba, &a)?;
        dev.upload(bb, &v)?;
        Ok((ba, bb))
    };
    let heat = |dev: &mut dyn crate::device::FlowDevice,
                c: ke::PhaseConst,
                t0: f64|
     -> Result<PhaseHeat> {
        let h = PhaseHeat {
            c,
            t: cell(dev)?,
            t_old: cell(dev)?,
            rho: cell(dev)?,
            rho_old: cell(dev)?,
            cap: cell(dev)?,
            su: cell(dev)?,
            sp: cell(dev)?,
            dalpha: cell(dev)?,
            psi: cell(dev)?,
            bc: bc(dev)?,
        };
        dev.fill(h.t, t0)?;
        Ok(h)
    };
    let liquid = heat(dev, lc, e.initial_temperature)?;
    let mut disp = Vec::new();
    for (c, t) in dc.iter().zip(&t0) {
        disp.push(heat(dev, *c, *t)?);
    }
    let p_base = cell(dev)?;
    dev.upload(p_base, &base)?;
    let q_wall = if e.heat_flux.is_empty() {
        None
    } else {
        let b = cell(dev)?;
        dev.upload(b, &q_cell)?;
        Some(b)
    };
    let vapour = e
        .phase_change
        .as_ref()
        .or(case.two_fluid.cavitation.as_ref().map(|c| &c.phase));
    let pc = match vapour {
        Some(v) => {
            let i = case
                .two_fluid
                .dispersed()
                .iter()
                .position(|g| &g.name == v)
                .ok_or_else(|| anyhow::anyhow!("[two_fluid.energy] phase_change `{v}`"))?;
            Some((
                i,
                ChangeBufs {
                    gamma: cell(dev)?,
                    alpha_out: cell(dev)?,
                    qsu_l: cell(dev)?,
                    qsp_l: cell(dev)?,
                    qsu_g: cell(dev)?,
                    qsp_g: cell(dev)?,
                },
            ))
        }
        None => None,
    };
    let cav = cavitation::attach(fl, case, mesh)?;
    if let Some(c) = &cav {
        // (CV2: the bubbles of cavitation hold saturated vapour at its own
        // temperature, the content of a bubble of Rayleigh and Plesset at
        // the vapour pressure, not steam at the pressure of the liquid
        // around it, which below p_v let the vapour of a cell at the
        // largest fraction expand without a bound)
        disp[c.phase].c.model = ke::DENSITY_IF97_SATURATED;
        if let Some(i) = c.library_liquid() {
            // the saturated vapour of a cryogen of the library (CV2b)
            disp[c.phase].c.model = ke::DENSITY_LIBRARY_SATURATED;
            disp[c.phase].c.liquid = i;
        }
    }
    let dev = fl.dev.as_mut();
    let en = Energy {
        pc,
        cav,
        liquid,
        disp,
        prt: e.turbulent_prandtl.unwrap_or(0.85),
        p_base,
        q_wall,
        src: cell(dev)?,
        src_base: cell(dev)?,
        compressible,
        conv: dev.alloc(nf)?,
        gam: dev.alloc(nf)?,
        grad: Buf3 {
            x: cell(dev)?,
            y: cell(dev)?,
            z: cell(dev)?,
        },
        psi: cell(dev)?,
        t_in,
        q_total: q_total.into_iter().exact_sum(),
        totals: EnergyTotals::default(),
    };
    dev.fill(en.psi, 1.0)?;
    // the densities of the start
    let consts = consts(tf, &en, 0.0);
    for h in en.all() {
        dev.two_fluid_energy(
            EnergyOp::Density,
            &EnergyBufs {
                p: Some(fl.f.p),
                p_base: Some(en.p_base),
                t: Some(h.t),
                rho: Some(h.rho),
                ..Default::default()
            },
            &EnergyConsts {
                phase: h.c,
                ..consts.clone()
            },
        )?;
        dev.copy(h.rho, h.rho_old)?;
    }
    if compressible {
        dev.set_mass_source(Some(en.src))?;
    }
    Ok(Some(Box::new(en)))
}

/// The constants of the device operations.
fn consts(tf: &TwoFluid, en: &Energy, dt: f64) -> EnergyConsts {
    EnergyConsts {
        dt,
        alpha_min: tf.k.alpha_min,
        phase: en.liquid.c,
        liquid: en.liquid.c,
        disp: en.disp.iter().map(|h| h.c).collect(),
        pc: en.pc.map(|p| p.0),
    }
}

/// The compressible phases with their fraction, face fraction, mass
/// flux and whether they are dispersed.
fn compressible_phases(
    fl: &Flow,
    tf: &TwoFluid,
    en: &Energy,
) -> Vec<(PhaseHeat, Buf, Buf, Buf, bool)> {
    std::iter::once((
        en.liquid,
        tf.liq.alpha,
        tf.liq.alpha_f,
        fl.f.mass_flux,
        false,
    ))
    .chain(
        en.disp
            .iter()
            .zip(&tf.disp)
            .map(|(h, d)| (*h, d.ph.alpha, d.ph.alpha_f, d.f.mass_flux, true)),
    )
    .filter(|x| x.0.c.model != ke::DENSITY_CONSTANT)
    .collect()
}

/// Step (1): after the advection of the fractions with the fluxes of the
/// last step, the volume sources S_k of that step into the fractions of
/// the dispersed phases (the advection and the source of a step go
/// together, as the volume continuity of the pressure had them); then the
/// densities ρⁿ of the step start.
pub(super) fn start(fl: &mut Flow, tf: &mut TwoFluid, dt: f64) -> Result<()> {
    let Some(mut en) = tf.energy.take() else {
        return Ok(());
    };
    let r = start_inner(fl, tf, &mut en, dt);
    tf.energy = Some(en);
    r
}

fn start_inner(fl: &mut Flow, tf: &TwoFluid, en: &mut Energy, dt: f64) -> Result<()> {
    if !en.compressible {
        return Ok(());
    }
    let k = consts(tf, en, dt);
    let list = compressible_phases(fl, tf, en);
    let dev = fl.dev.as_mut();
    dev.fill(en.src_base, 0.0)?;
    let mut smax: f64 = 0.0;
    for (h, alpha, _, _, dispersed) in list {
        if dispersed {
            // α_k += Δt S_k, at least 0 (the step is constant in a
            // two-fluid run; S is 0 before the first step)
            let s = dev.download(h.dalpha)?;
            smax = s.iter().fold(smax, |m, x| m.max(x.abs() * dt));
            dev.lincomb(alpha, 1.0, alpha, dt, h.dalpha)?;
            dev.floor(alpha, 0.0, 1.0, None, tf.work)?;
        }
        dev.two_fluid_energy(
            EnergyOp::Density,
            &EnergyBufs {
                p: Some(fl.f.p),
                p_base: Some(en.p_base),
                t: Some(h.t),
                rho: Some(h.rho),
                ..Default::default()
            },
            &EnergyConsts {
                phase: h.c,
                ..k.clone()
            },
        )?;
        dev.copy(h.rho, h.rho_old)?;
    }
    en.totals.volume_source_max = smax;
    // cavitation: the vapour of the last step's rate, the bubble size, and
    // the volume that the nuclei brought or took (CV7)
    if let Some(c) = &en.cav {
        if let Some((x, share)) = c.exchange {
            dev.lincomb(en.src_base, 1.0, en.src_base, -share / dt, x)?;
            dev.lincomb(x, 1.0 - share, x, 0.0, x)?;
        }
        return cavitation::start(fl, tf, en, c, dt);
    }
    // the phase change at the saturation temperature of the local pressure
    if let Some((i, b)) = en.pc {
        let h = en.disp[i];
        let alpha = tf.disp[i].ph.alpha;
        dev.two_fluid_energy(
            EnergyOp::Change,
            &EnergyBufs {
                p: Some(fl.f.p),
                p_base: Some(en.p_base),
                alpha: Some(alpha),
                t: Some(h.t),
                t_l: Some(en.liquid.t),
                rho: Some(h.rho),
                rho_l: Some(en.liquid.rho),
                u_l: Some(fl.f.u),
                u_d: vec![tf.disp[i].f.u],
                alpha_out: Some(b.alpha_out),
                gamma: Some(b.gamma),
                qsu: Some(b.qsu_g),
                qsp: Some(b.qsp_g),
                qsu_l: Some(b.qsu_l),
                qsp_l: Some(b.qsp_l),
                src: Some(en.src_base),
                ..Default::default()
            },
            &EnergyConsts {
                phase: h.c,
                ..k.clone()
            },
        )?;
        dev.copy(b.alpha_out, alpha)?;
        let g = dev.download(b.gamma)?;
        let made = g
            .iter()
            .zip(&fl.disc.cell_volume)
            .map(|(g, v)| g * v)
            .exact_sum();
        en.totals.vapour_made = Some(made);
        en.totals.vapour_made_sum = Some(en.totals.vapour_made_sum.unwrap_or(0.0) + made * dt);
    }
    Ok(())
}

/// [`super::nuclei_exchange`] in the vapour of cavitation.
pub(super) fn nuclei_exchange(
    fl: &mut Flow,
    tf: &TwoFluid,
    given: &[crate::twofluid::CellBubbles],
    back: impl Fn(usize, f64, f64) -> bool,
) -> Result<(Vec<crate::twofluid::CellBubbles>, f64)> {
    match tf.energy.as_deref().and_then(|e| e.cav.as_ref()) {
        Some(c) => cavitation::exchange(fl, tf, c, given, back),
        None => Ok((Vec::new(), 0.0)),
    }
}

/// Step (2), in each outer iteration before the pressure equation: ρ_k of
/// the current pressure (the temperatures of the step start), ψ_k, and the
/// volume sources S_k = −(α_k/ρ_k) ((ρ_k − ρ_kⁿ)/Δt + u_k·∇ρ_k) into the
/// continuity source.
pub(super) fn pressure_source(fl: &mut Flow, tf: &mut TwoFluid, dt: f64) -> Result<()> {
    let Some(en) = tf.energy.as_deref() else {
        return Ok(());
    };
    if !en.compressible {
        return Ok(());
    }
    let k = consts(tf, en, dt);
    let list = compressible_phases(fl, tf, en);
    let dev = fl.dev.as_mut();
    dev.copy(en.src_base, en.src)?;
    for (h, alpha, alpha_f, mass, _) in list {
        let kc = EnergyConsts {
            phase: h.c,
            ..k.clone()
        };
        dev.two_fluid_energy(
            EnergyOp::Density,
            &EnergyBufs {
                p: Some(fl.f.p),
                p_base: Some(en.p_base),
                t: Some(h.t),
                rho: Some(h.rho),
                psi: Some(h.psi),
                ..Default::default()
            },
            &kc,
        )?;
        dev.two_fluid_energy(
            EnergyOp::Volume,
            &EnergyBufs {
                alpha: Some(alpha),
                alpha_f: Some(alpha_f),
                mass: Some(mass),
                rho: Some(h.rho),
                rho_old: Some(h.rho_old),
                dalpha: Some(h.dalpha),
                src: Some(en.src),
                ..Default::default()
            },
            &kc,
        )?;
    }
    if let Some(c) = &en.cav {
        cavitation::rate(fl, tf, en, c, dt)?;
    }
    Ok(())
}

/// Step (2), after the pressure rows: the storage α_k ψ_k V/(ρ_k Δt) of
/// every compressible phase on the diagonal of the pressure matrix `val`.
pub(super) fn storage(fl: &mut Flow, tf: &mut TwoFluid, val: Buf, dt: f64) -> Result<()> {
    let Some(en) = tf.energy.as_deref() else {
        return Ok(());
    };
    if !en.compressible {
        return Ok(());
    }
    let k = consts(tf, en, dt);
    let list = compressible_phases(fl, tf, en);
    let dev = fl.dev.as_mut();
    for (h, alpha, _, _, _) in list {
        dev.two_fluid_energy(
            EnergyOp::Storage,
            &EnergyBufs {
                alpha: Some(alpha),
                psi: Some(h.psi),
                rho: Some(h.rho),
                val: Some(val),
                ..Default::default()
            },
            &EnergyConsts {
                phase: h.c,
                ..k.clone()
            },
        )?;
    }
    if let Some(c) = &en.cav {
        cavitation::diagonal(fl, en, c, val, dt)?;
    }
    Ok(())
}

/// Step (2), after the pressure solve and before the pressure moves: the
/// volume sources of the densities and the rate of cavitation linear in
/// the correction `pc`, as the diagonal of the pressure equation held them
/// (CV2). The fractions then take the volume that the corrected fluxes
/// carry, so the volume account of the step closes to the tolerance of the
/// pressure solve (the cavitating slot: 7e-12; single steps of the venturi,
/// whose outer iterations stop at their cap, still reach 5e-6: CV2b).
pub(super) fn correct(fl: &mut Flow, tf: &mut TwoFluid, pc: Buf, dt: f64) -> Result<()> {
    let Some(en) = tf.energy.as_deref() else {
        return Ok(());
    };
    if !en.compressible {
        return Ok(());
    }
    let k = consts(tf, en, dt);
    let list = compressible_phases(fl, tf, en);
    let dev = fl.dev.as_mut();
    for (h, alpha, _, _, _) in list {
        dev.two_fluid_energy(
            EnergyOp::Correct,
            &EnergyBufs {
                alpha: Some(alpha),
                psi: Some(h.psi),
                rho: Some(h.rho),
                dalpha: Some(h.dalpha),
                src: Some(en.src),
                dp: Some(pc),
                ..Default::default()
            },
            &EnergyConsts {
                phase: h.c,
                ..k.clone()
            },
        )?;
    }
    if let Some(c) = &en.cav {
        cavitation::correct(fl, tf, en, c, pc, dt)?;
    }
    Ok(())
}

/// Step (3): the temperature equations of all phases over `dt` with the
/// final fluxes of the step, then the heat exchange of every cell.
pub(super) fn energy(fl: &mut Flow, tf: &mut TwoFluid, dt: f64) -> Result<()> {
    let Some(mut en) = tf.energy.take() else {
        return Ok(());
    };
    let r = energy_inner(fl, tf, &mut en, dt);
    tf.energy = Some(en);
    r
}

fn energy_inner(fl: &mut Flow, tf: &TwoFluid, en: &mut Energy, dt: f64) -> Result<()> {
    let w = fl.w;
    let mu_l = tf.k.mu_l;
    let k = consts(tf, en, dt);
    let dev = fl.dev.as_mut();
    let phases: Vec<(PhaseHeat, Buf, Buf, Buf, f64)> =
        std::iter::once((en.liquid, tf.liq.alpha, tf.liq.alpha_f, fl.f.mass_flux, 1.0))
            .chain(en.disp.iter().zip(&tf.disp).map(|(h, d)| {
                (
                    *h,
                    d.ph.alpha,
                    d.ph.alpha_f,
                    d.f.mass_flux,
                    d.ph.rho / tf.liq.rho,
                )
            }))
            .collect();
    en.totals.iterations.clear();
    for (i, (h, alpha, alpha_f, mass, s)) in phases.iter().copied().enumerate() {
        let kc = EnergyConsts {
            phase: h.c,
            ..k.clone()
        };
        dev.copy(h.t, h.t_old)?;
        dev.two_fluid_energy(
            EnergyOp::Capacity,
            &EnergyBufs {
                alpha: Some(alpha),
                rho: Some(h.rho),
                q_wall: if i == 0 { en.q_wall } else { None },
                qsu: match en.pc {
                    Some((_, b)) if i == 0 => Some(b.qsu_l),
                    Some((j, b)) if i == j + 1 => Some(b.qsu_g),
                    _ => None,
                },
                qsp: match en.pc {
                    Some((_, b)) if i == 0 => Some(b.qsp_l),
                    Some((j, b)) if i == j + 1 => Some(b.qsp_g),
                    _ => None,
                },
                cap: Some(h.cap),
                su: Some(h.su),
                sp: Some(h.sp),
                ..Default::default()
            },
            &kc,
        )?;
        dev.two_fluid_energy(
            EnergyOp::Faces,
            &EnergyBufs {
                alpha_f: Some(alpha_f),
                mass: Some(mass),
                rho: Some(h.rho),
                conv: Some(en.conv),
                ..Default::default()
            },
            &kc,
        )?;
        // the conductance α_f (k + c_p (μ_t s)/Pr_t)
        dev.copy(tf.mu_eff, en.gam)?;
        dev.subtract(en.gam, mu_l)?;
        dev.lincomb(en.gam, h.c.cp * s / en.prt, en.gam, 0.0, en.gam)?;
        dev.subtract(en.gam, -h.c.k)?;
        dev.product(en.gam, 1.0, alpha_f, en.gam)?;
        let (ba, bb) = h.bc;
        dev.scalar_faces(&ScalarFaceArgs {
            bc_a: ba,
            bc_b: bb,
            jump: None,
            mass_flux: en.conv,
            gamma: en.gam,
            phi: h.t,
            grad: en.grad,
            psi: en.psi,
            blend: 0.0,
            central: 0.0,
            beta: 1.0,
            nonorth: 0.0,
            bound: 0.0,
            cp: w.cp,
            cn: w.cn,
            bf: w.bf.x,
        })?;
        dev.scalar_rows(&ScalarRowArgs {
            cp: w.cp,
            cn: w.cn,
            bf: w.bf.x,
            mass_flux: en.conv,
            phi: h.t,
            su: Some(h.su),
            sp: Some(h.sp),
            alpha: 1.0,
            time: Some(ScalarTime {
                inv_dt: 1.0 / dt,
                a: [1.0, -1.0, 0.0],
                old: h.t_old,
                old2: h.t_old,
                bounds: (f64::NEG_INFINITY, f64::INFINITY),
            }),
            fix: None,
            positive: false,
            pseudo: None,
            capacity: Some(h.cap),
            val: w.val,
            rhs: w.rhs.x,
            diag: w.diag.x,
            order: w.defect,
        })?;
        let (it, _) = dev.solve(
            w.val,
            w.rhs.x,
            h.t,
            foehncraft_fv::solver::Preconditioner::Jacobi,
            false,
            1e-10,
            1000,
        )?;
        en.totals.iterations.push(it);
    }
    // the heat exchange of each cell, implicit in all phases
    dev.two_fluid_energy(
        EnergyOp::Exchange,
        &EnergyBufs {
            t_l: Some(en.liquid.t),
            cap_l: Some(en.liquid.cap),
            rho_l: Some(en.liquid.rho),
            u_l: Some(fl.f.u),
            t_d: en.disp.iter().map(|h| h.t).collect(),
            cap_d: en.disp.iter().map(|h| h.cap).collect(),
            alpha_d: tf.disp.iter().map(|d| d.ph.alpha).collect(),
            u_d: tf.disp.iter().map(|d| d.f.u).collect(),
            ..Default::default()
        },
        &k,
    )?;
    // the enthalpy through the boundaries of the step (with the fluxes
    // of the solves)
    let ni = fl.disc.n_interior;
    let owner = &fl.disc.owner;
    let mut parts = Vec::new();
    // (the vapour of the phase change carries its latent part, per kg
    // (c_p,l − c_p,g) T_sat + h_fg of the local pressure)
    let latent = match en.pc {
        Some(_) => latent_heat(dev, fl.f.p, en)?,
        None => Vec::new(),
    };
    for (i, (h, _, alpha_f, mass, _)) in phases.into_iter().enumerate() {
        dev.two_fluid_energy(
            EnergyOp::Faces,
            &EnergyBufs {
                alpha_f: Some(alpha_f),
                mass: Some(mass),
                rho: Some(h.rho),
                conv: Some(en.conv),
                ..Default::default()
            },
            &EnergyConsts {
                phase: h.c,
                ..k.clone()
            },
        )?;
        let cv = dev.download(en.conv)?;
        let t = dev.download(h.t)?;
        for f in ni..cv.len() {
            let tin = en.t_in[f - ni];
            let tb = if tin.is_finite() && cv[f] < 0.0 {
                tin
            } else {
                t[owner[f] as usize]
            };
            parts.push(cv[f] * tb);
            if en.pc.is_some_and(|(j, _)| i == j + 1) {
                parts.push(cv[f] / h.c.cp * latent[owner[f] as usize]);
            }
        }
    }
    if let (Some(mut c), Some((_, b))) = (en.cav.take(), en.pc) {
        cavitation::grow(fl, tf, &c)?;
        cavitation::collapse(fl, tf, en, &mut c, dt)?;
        let it = cavitation::transport(fl, tf, en, &c, dt)?;
        let mut ct = en.totals.cavitation.take().unwrap_or_default();
        cavitation::sums(fl.dev.as_mut(), &fl.disc.cell_volume, b.gamma, &mut ct, dt)?;
        ct.iterations = it;
        if let Some(e) = c.erosion.as_deref_mut() {
            if e.carries() {
                e.moved(fl.dev.as_mut(), &fl.disc.cell_volume)?;
            }
            ct.erosion = Some(e.totals.clone());
        }
        en.totals.cavitation = Some(ct);
        en.cav = Some(c);
    }
    let t = &mut en.totals;
    t.enthalpy_out = parts.into_iter().exact_sum();
    t.wall_heat = en.q_total;
    t.enthalpy_out_sum += t.enthalpy_out * dt;
    t.wall_heat_sum += t.wall_heat * dt;
    Ok(())
}

/// The latent part (c_p,l − c_p,g) T_sat + h_fg (J/kg) of the vapour per
/// cell at the pressure `p` of the solver.
fn latent_heat(dev: &mut dyn crate::device::FlowDevice, p: Buf, en: &Energy) -> Result<Vec<f64>> {
    let Some((i, _)) = en.pc else {
        return Ok(Vec::new());
    };
    let pv = dev.download(p)?;
    let base = dev.download(en.p_base)?;
    let (cl, cg) = (en.liquid.c.cp, en.disp[i].c.cp);
    if let Some(c) = &en.cav {
        // the interface of cavitation: T_sat(p_v), or T_l itself
        let tl = dev.download(en.liquid.t)?;
        let k = c.constants();
        return Ok(tl
            .iter()
            .map(|t| {
                let (ts, hfg) = foehncraft_kernels::cavitation::interface(
                    &k,
                    *t,
                    foehncraft_kernels::cavitation::vapour_pressure(&k, *t),
                );
                (cl - cg) * ts + hfg
            })
            .collect());
    }
    Ok(pv
        .iter()
        .zip(&base)
        .map(|(p, b)| {
            let (ts, hf, hg) = ke::saturation(p + b);
            (cl - cg) * ts + hg - hf
        })
        .collect())
}

/// The host copies, the totals and the output fields of the energy.
pub(super) fn download(fl: &mut Flow, tf: &mut TwoFluid, start: bool) -> Result<()> {
    let Some(en) = tf.energy.as_mut() else {
        return Ok(());
    };
    let dev = fl.dev.as_mut();
    let vol = &fl.disc.cell_volume;
    let alphas: Vec<Vec<f64>> = std::iter::once(tf.liq.alpha)
        .chain(tf.disp.iter().map(|d| d.ph.alpha))
        .map(|a| dev.download(a))
        .collect::<Result<_>>()?;
    let mut fields = Vec::new();
    let mut heat = Vec::new();
    let mut ranges = Vec::new();
    let mut dens = Vec::new();
    let names: Vec<String> = std::iter::once("liquid".to_string())
        .chain(tf.disp.iter().map(|d| d.name.clone()))
        .collect();
    let latent = latent_heat(dev, fl.f.p, en)?;
    for (i, ((h, a), name)) in en.all().zip(&alphas).zip(&names).enumerate() {
        let t = dev.download(h.t)?;
        let rho = dev.download(h.rho)?;
        for c in 0..t.len() {
            heat.push(vol[c] * a[c].max(tf.k.alpha_min) * rho[c] * h.c.cp * t[c]);
        }
        if en.pc.is_some_and(|(j, _)| i == j + 1) {
            for c in 0..t.len() {
                heat.push(vol[c] * a[c].max(0.0) * rho[c] * latent[c]);
            }
        }
        let lo = t.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = t.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        ranges.push([lo, hi]);
        let lo = rho.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = rho.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        dens.push([lo, hi]);
        fields.push((format!("{name}_temperature"), t));
        if h.c.model != ke::DENSITY_CONSTANT {
            fields.push((format!("{name}_density"), rho));
        }
    }
    let t = &mut en.totals;
    t.heat = heat.into_iter().exact_sum();
    if start {
        t.heat_start = t.heat;
    }
    t.liquid_temperature = ranges[0];
    t.phase_temperature = ranges[1..].to_vec();
    t.phase_density = dens[1..].to_vec();
    t.imbalance = t.heat - t.heat_start + t.enthalpy_out_sum - t.wall_heat_sum;
    let scale = (t.heat - t.heat_start)
        .abs()
        .max(t.enthalpy_out_sum.abs())
        .max(t.wall_heat_sum.abs())
        .max(1e-6 * t.heat_start.abs())
        .max(f64::MIN_POSITIVE);
    t.imbalance_relative = t.imbalance / scale;
    match (&en.cav, en.pc) {
        (Some(c), Some((i, b))) => {
            let mut ct = t.cavitation.take().unwrap_or_default();
            let bufs = [tf.disp[i].ph.alpha, fl.f.p, en.p_base, en.liquid.t, b.gamma];
            cavitation::download(dev, vol, c, bufs, &mut ct, &mut fields)?;
            t.cavitation = Some(ct);
        }
        (None, Some((_, b))) => {
            fields.push(("vapour_generation".to_string(), dev.download(b.gamma)?));
        }
        _ => {}
    }
    fl.phys.boiling_fields = Some(std::sync::Arc::new(fields));
    Ok(())
}
