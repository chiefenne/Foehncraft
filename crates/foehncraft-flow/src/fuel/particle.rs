//! One converting solid fuel particle in a frozen gas (step 35, BFB-5,
//! D462): the single-particle tool `fuel.particle` (`foehn fuel
//! particle`) on the shared kernel [`foehncraft_kernels::solid_fuel`],
//! which the bed model (BFB-6) and the fuel parcels (BFB-7) call too.
//!
//! # The particle from the fuel
//!
//! The fuel is the `[fuel]` table of the surrogate tool (BFB-2a): its
//! analysis is measured, its volatile split is assumed. Per kilogram of
//! fuel as received the particle holds the moisture M (liquid water), the
//! volatile matter V = 1 − M − FC − A (the ultimate analysis less the fixed
//! carbon), the char FC (the fixed carbon as pure carbon) and the ash A.
//! `[particle.start]` sets other mass fractions (a char particle that left
//! a bed, a dry fuel) with the same constituents.
//!
//! The volatile matter decomposes into the gas of the surrogate split (the
//! volatile species of `[fuel.assumed]`, the fuel nitrogen as N₂, the
//! sulphur and the HCl that the mechanism does not carry), so its elements
//! close exactly. Its formation enthalpy per kilogram follows from the
//! fuel's: h_V = (h_fuel − M h_w,l)/V, with h_fuel derived from the heating
//! value (BFB-2a) and h_w,l that of liquid water; char and ash take zero.
//! The particle at 298.15 K therefore holds exactly the formation enthalpy
//! of the fuel, and the gas of the surrogate split carries it with no heat
//! of pyrolysis at 298.15 K. Competing routes (Kobayashi et al. 1977) that
//! form char need their own products (`routes[].products`): the tool
//! reports their element closure and the heat of pyrolysis they imply.
//!
//! # The gas
//!
//! `[gas]` is frozen: temperature, pressure, mole fractions over the
//! species of the mechanism, the speed relative to the particle and the
//! radiation (black surroundings at `radiation_temperature`, default the
//! gas temperature, or the incident radiation G). The transport
//! properties are those of the mixture (Wilke, Mathur et al., the
//! mixture-averaged diffusion coefficients of O₂, CO₂ and H₂O) at the film
//! temperature, renewed every output interval, unless `[gas.properties]`
//! fixes them (the exact checks do).
//!
//! # Output
//!
//! The report gives the history at every output interval, the times of the
//! events (end of drying, 95 % and the end of devolatilisation, the char
//! burnout), the gas released per kilogram of particle and the closures of
//! mass, elements and energy, and of the formation enthalpy against the
//! heating value.

use super::surrogate::{self as su, AssumedValue, FuelSection, h_molar, species_data};
use crate::chemistry::mechanism::Mechanism;
use crate::diag::{self, Diagnostic};
use crate::species;
use anyhow::Result;
use foehncraft_kernels::solid_fuel::{
    self as sf, Arrhenius, FuelSpec, GasState, MAX_FRACTIONS, MAX_GAS, ParticleState, StepOptions,
    slot,
};
use foehncraft_kernels::species::{self as ks, R, Species};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

fn bad(key: impl Into<String>, msg: impl Into<String>) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::FUEL_PARTICLE, msg).key(key))
}

/// An Arrhenius law k = A exp(−E/(R T)).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Rate {
    /// A (unit of the rate).
    pub pre_exponential: f64,
    /// E (J/mol).
    pub activation_energy: f64,
}

impl Rate {
    fn kernel(&self) -> Arrhenius {
        Arrhenius {
            a: self.pre_exponential,
            e: self.activation_energy,
        }
    }
    fn text(&self) -> String {
        format!(
            "A = {:e}, E = {:.4e} J/mol",
            self.pre_exponential, self.activation_energy
        )
    }
}

/// A volatile fraction of `fractions`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FractionInput {
    /// Its share of the volatile matter (the shares sum to 1).
    pub share: f64,
    /// A (1/s).
    pub pre_exponential: f64,
    /// E (J/mol).
    pub activation_energy: f64,
}

/// A competing route of `routes`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct RouteInput {
    /// A (1/s).
    pub pre_exponential: f64,
    /// E (J/mol).
    pub activation_energy: f64,
    /// Char formed per kg decomposed (kg/kg); default 0.
    #[serde(default)]
    pub char_yield: f64,
    /// The gas formed per kg decomposed (kg/kg over species of the
    /// mechanism); default the surrogate gas (only with `char_yield` 0).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub products: Option<BTreeMap<String, f64>>,
}

/// `[particle.devolatilisation]`: one of `rate`, `fractions`, `routes`.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Devolatilisation {
    /// A single first-order step (1/s).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rate: Option<Rate>,
    /// Parallel independent fractions with their own rates.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fractions: Option<Vec<FractionInput>>,
    /// Two competing routes (Kobayashi et al. 1977).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub routes: Option<Vec<RouteInput>>,
}

/// The drying model.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum DryingModel {
    /// Heat-transfer limit at the evaporation temperature.
    Thermal,
    /// First-order Arrhenius rate.
    Kinetic,
    /// Mass transfer from a wet surface below the evaporation temperature.
    Diffusion,
}

/// `[particle.drying]`.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Drying {
    /// `thermal` (default), `kinetic` or `diffusion`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub model: Option<DryingModel>,
    /// The evaporation temperature (K); default the boiling temperature
    /// of water at the gas pressure.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature: Option<f64>,
    /// The rate of `kinetic` (1/s).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rate: Option<Rate>,
}

/// `[particle.char]`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CharInput {
    /// Apparent oxidation kinetics: carbon per external surface and O₂
    /// partial pressure (kg/(m² s Pa)).
    pub oxidation: Rate,
    /// The molar ratio CO/CO₂ at the surface; default Arthur (1951),
    /// 2500 exp(−51.8 kJ/mol/(R T)).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub co_co2: Option<Rate>,
    /// Gasification by CO₂ (kg/(m² s Pa)); default off.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gasification_co2: Option<Rate>,
    /// Gasification by H₂O (kg/(m² s Pa)); default off.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gasification_h2o: Option<Rate>,
}

/// Specific heats of the constituents (J/(kg K)).
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SpecificHeats {
    /// Moisture (default 4186).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub water: Option<f64>,
    /// Volatile matter (default 1500).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub volatiles: Option<f64>,
    /// Char (default 1000).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub char: Option<f64>,
    /// Ash (default 1000).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ash: Option<f64>,
}

/// `[particle.start]`: mass fractions of the particle at the start.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Start {
    /// Moisture.
    pub water: f64,
    /// Volatile matter.
    pub volatiles: f64,
    /// Char.
    pub char: f64,
    /// Ash.
    pub ash: f64,
}

/// `[particle]`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ParticleSection {
    /// Diameter at the start (m).
    pub diameter: f64,
    /// Apparent density at the start (kg/m³).
    pub density: f64,
    /// Temperature at the start (K).
    pub temperature: f64,
    /// Mass fractions at the start; default the fuel as received.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub start: Option<Start>,
    /// Surface emissivity (default 0.9).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub emissivity: Option<f64>,
    /// Diameter after full devolatilisation over that before (default 1).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub swelling: Option<f64>,
    /// Burning mode α of the char, 0 constant size … 1 constant density
    /// (default 1).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub burning_mode: Option<f64>,
    /// Specific heats.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub specific_heat: Option<SpecificHeats>,
    /// Drying.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub drying: Option<Drying>,
    /// Devolatilisation (needed when the particle holds volatiles).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub devolatilisation: Option<Devolatilisation>,
    /// Char reactions (without them the char stays).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub char: Option<CharInput>,
}

/// `[gas.properties]`: fixed transport properties.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct GasProperties {
    /// Dynamic viscosity (Pa s).
    pub viscosity: f64,
    /// Thermal conductivity (W/(m K)).
    pub conductivity: f64,
    /// Specific heat (J/(kg K)).
    pub specific_heat: f64,
    /// Density (kg/m³); default p M/(R T) at the gas temperature.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub density: Option<f64>,
    /// Diffusion coefficients of `O2`, `CO2`, `H2O` (m²/s); a missing one
    /// is 0 (no film resistance: kinetics only).
    #[serde(default)]
    pub diffusivity: BTreeMap<String, f64>,
}

/// `[gas]`: the frozen surroundings.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct GasSection {
    /// Temperature (K).
    pub temperature: f64,
    /// Absolute pressure (Pa); default 101 325.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pressure: Option<f64>,
    /// Mole fractions over species of the mechanism (normalised).
    pub mole_fractions: BTreeMap<String, f64>,
    /// Speed of the gas relative to the particle (m/s); default 0.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub slip: Option<f64>,
    /// Black surroundings at this temperature (K); default the gas
    /// temperature.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub radiation_temperature: Option<f64>,
    /// Or the incident radiation G = ∫ I dΩ (W/m²).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub incident_radiation: Option<f64>,
    /// Fixed transport properties; default those of the mixture at the
    /// film temperature.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub properties: Option<GasProperties>,
}

/// A prescribed temperature: a ramp from the start temperature, then a
/// hold.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Prescribed {
    /// Heating rate (K/s); 0 holds the start temperature.
    pub rate: f64,
    /// The temperature held after the ramp (K).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hold: Option<f64>,
}

/// `[run]`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct RunSection {
    /// The time to follow the particle (s).
    pub end_time: f64,
    /// The output interval (s).
    pub output_interval: f64,
    /// The tolerance of the internal steps (default 0.02).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tolerance: Option<f64>,
    /// Most internal steps per output interval (default 10 000).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_inner: Option<u32>,
    /// A prescribed particle temperature instead of its heat balance.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature: Option<Prescribed>,
}

/// A particle case file.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ParticleCase {
    /// The fuel (as for `fuel.surrogate`; `[bed]` is not read).
    pub fuel: FuelSection,
    /// The particle.
    pub particle: ParticleSection,
    /// The gas around it.
    pub gas: GasSection,
    /// The run.
    pub run: RunSection,
}

/// Reads a particle case file; returns it and its folder.
pub fn read(path: &std::path::Path) -> Result<(ParticleCase, Option<std::path::PathBuf>)> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| bad("particle", format!("{}: {e}", path.display())))?;
    let c: ParticleCase = toml::from_str(&text)
        .map_err(|e| bad("particle", format!("{}: {}", path.display(), e.message())))?;
    Ok((c, path.parent().map(std::path::Path::to_path_buf)))
}

/// A gas slot of the particle.
#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct Slot {
    /// The species.
    pub species: String,
    /// Carried by the mechanism (else reported only).
    pub carried: bool,
}

/// A route of the devolatilisation as built.
#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct RouteReport {
    /// The fraction it belongs to (from 0).
    pub fraction: usize,
    /// Its share of the volatile matter (of the fraction).
    pub share: f64,
    /// Its rate.
    pub rate: String,
    /// Char formed per kg (kg/kg).
    pub char_yield: f64,
    /// Gas formed per kg (kg/kg), by species.
    pub products: BTreeMap<String, f64>,
    /// The heat of pyrolysis at 298.15 K it implies (J/kg; > 0
    /// endothermic): its products less the volatile matter.
    pub pyrolysis_heat: f64,
    /// The largest relative difference of its elements (C, H, O, N, S, Cl)
    /// against those of the volatile matter.
    pub element_difference: f64,
}

/// The particle at the start.
#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct StartState {
    /// Mass (kg).
    pub mass: f64,
    /// Diameter (m).
    pub diameter: f64,
    /// Temperature (K).
    pub temperature: f64,
    /// Mass fractions of moisture, volatile matter, char and ash.
    pub fractions: [f64; 4],
    /// The volatile matter of the analysis as received (for comparison
    /// with the element-based one used).
    pub volatile_matter_measured: f64,
}

/// One row of the history.
#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct Row {
    /// Time (s).
    pub t: f64,
    /// Particle temperature (K).
    pub temperature: f64,
    /// Diameter (m).
    pub diameter: f64,
    /// Mass over the start mass.
    pub mass: f64,
    /// Moisture over the start mass.
    pub water: f64,
    /// Volatiles over the start mass.
    pub volatiles: f64,
    /// Char over the start mass.
    pub char: f64,
    /// Carbon burnt over the start mass.
    pub burnt: f64,
    /// Gas released so far over the start mass, by slot.
    pub released: Vec<f64>,
}

/// The times of the events (s); `None` when not reached. The end of the
/// drying and the burnout fall inside an output interval: they are
/// extrapolated from the two outputs before, linearly in the water and in
/// q = m_c^γ (γ = 1 − 2α/3), exact on the drying plateau and for the char
/// in the kinetic limit; the volatile events are interpolated in the
/// volatiles left. A finer `output_interval` sharpens them elsewhere.
#[derive(Debug, Clone, Default, PartialEq, Serialize, JsonSchema)]
pub struct Events {
    /// The moisture is gone.
    pub drying_end: Option<f64>,
    /// 95 % of the volatiles are released.
    pub devolatilisation_95: Option<f64>,
    /// All volatiles are released (below 10⁻⁹ of the start mass).
    pub devolatilisation_end: Option<f64>,
    /// The char is gone (after it was there).
    pub burnout: Option<f64>,
    /// The highest particle temperature (K) and its time.
    pub peak_temperature: [f64; 2],
}

/// The closures of the run.
#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct Closures {
    /// |m₀ − m − Σ released| / m₀.
    pub mass: f64,
    /// |ΔH − (heat + radiation − enthalpy)| over the largest of them.
    pub energy: f64,
    /// Per element: |in − out| / in (particle and gas).
    pub elements: BTreeMap<String, f64>,
    /// |H(298.15 K) − m₀ h_fuel| / (m₀ LHV) at the start; `None` with
    /// `[particle.start]`.
    pub formation: Option<f64>,
}

/// The totals of the run (J, kg).
#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct Totals {
    /// Heat from the gas by convection (the heat needed when the
    /// temperature is prescribed).
    pub heat: f64,
    /// Radiation absorbed less emitted.
    pub radiation: f64,
    /// Enthalpy carried into the gas by the exchanged species.
    pub enthalpy: f64,
    /// Water evaporated.
    pub evaporated: f64,
    /// Volatile matter decomposed.
    pub devolatilised: f64,
    /// Char formed by the routes.
    pub char_formed: f64,
    /// Carbon taken by oxidation, by CO₂ and by H₂O.
    pub char_burnt: [f64; 3],
    /// Internal steps of the kernel.
    pub inner_steps: u64,
    /// Output intervals cut short by `max_inner`.
    pub capped: u64,
}

/// The report of `fuel.particle`.
#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct ParticleReport {
    /// `foehncraft.fuel-particle`.
    pub format: &'static str,
    /// The fuel's name.
    pub name: String,
    /// The mechanism.
    pub mechanism: String,
    /// The assumed inputs, with the defaults marked.
    pub assumed: Vec<AssumedValue>,
    /// The particle at the start.
    pub start: StartState,
    /// The gas, as given.
    pub gas: GasSection,
    /// The gas slots.
    pub slots: Vec<Slot>,
    /// The devolatilisation as built.
    pub routes: Vec<RouteReport>,
    /// Events.
    pub events: Events,
    /// Gas released per kg of particle at the end (kg/kg; < 0 taken), by
    /// species.
    pub released: BTreeMap<String, f64>,
    /// Totals.
    pub totals: Totals,
    /// Closures.
    pub closure: Closures,
    /// The state at the end.
    pub end: Row,
    /// The history.
    pub series: Vec<Row>,
    /// Notes.
    pub notes: Vec<String>,
}

fn positive(key: &str, v: f64) -> Result<f64> {
    if v > 0.0 && v.is_finite() {
        Ok(v)
    } else {
        Err(bad(key, format!("{v}: must be > 0")))
    }
}

fn non_negative(key: &str, v: f64) -> Result<f64> {
    if v >= 0.0 && v.is_finite() {
        Ok(v)
    } else {
        Err(bad(key, format!("{v}: must be ≥ 0")))
    }
}

fn rate_ok(key: &str, r: &Rate) -> Result<()> {
    non_negative(&format!("{key}.pre_exponential"), r.pre_exponential)?;
    non_negative(&format!("{key}.activation_energy"), r.activation_energy)?;
    Ok(())
}

/// A gas of constant c_p (J/(mol K)) and formation enthalpy `hf` (J/mol)
/// in NASA-7 form, for the species the mechanism does not carry.
fn constant_cp(molar_mass: f64, cp: f64, hf: f64) -> Species {
    let a1 = cp / R;
    let c = [a1, 0.0, 0.0, 0.0, 0.0, hf / R - a1 * sf::T_REF, 0.0];
    Species {
        molar_mass,
        t_range: [200.0, 1000.0, 6000.0],
        low: c,
        high: c,
        well_depth: 100.0,
        diameter: 3.5,
        dipole: 0.0,
        geometry: 0,
    }
}

/// The element composition of a species (atoms per molecule).
fn composition(m: &Mechanism, name: &str) -> BTreeMap<String, f64> {
    if let Some(k) = m.index(name) {
        return m
            .elements
            .iter()
            .enumerate()
            .filter(|(i, _)| m.atoms[*i][k] != 0.0)
            .map(|(i, e)| (e.clone(), m.atoms[i][k]))
            .collect();
    }
    match name {
        "S" => [("S".to_string(), 1.0)].into(),
        "HCl" => [("H".to_string(), 1.0), ("Cl".to_string(), 1.0)].into(),
        _ => species::database()
            .get(name)
            .map(|r| r.composition.clone())
            .unwrap_or_default(),
    }
}

fn atomic_weight(e: &str) -> f64 {
    match e {
        "S" => su::W_S,
        "Cl" => su::W_CL,
        _ => species::atomic_weight(e),
    }
}

/// The species and their thermochemistry for the gas slots.
struct Slots {
    names: Vec<String>,
    data: Vec<Species>,
    carried: Vec<bool>,
}

impl Slots {
    fn index_or_add(&mut self, m: &Mechanism, name: &str) -> Result<usize> {
        if let Some(j) = self.names.iter().position(|n| n == name) {
            return Ok(j);
        }
        if self.names.len() >= MAX_GAS {
            return Err(bad(
                "particle.devolatilisation",
                format!("more than {MAX_GAS} gas species (the kernel's limit)"),
            ));
        }
        let data = match name {
            "S" => constant_cp(su::W_S, 22.64, 0.0),
            "HCl" => constant_cp(
                su::W_CL + species::atomic_weight("H"),
                29.14,
                su::HCL_FORMATION,
            ),
            _ => species_data(m, name)?,
        };
        self.names.push(name.to_string());
        self.data.push(data);
        self.carried.push(m.index(name).is_some());
        Ok(self.names.len() - 1)
    }
}

/// The gas at the particle for one output interval.
struct Gas {
    t: f64,
    p: f64,
    x_mech: Vec<f64>,
    y_mech: Vec<f64>,
    sub: Vec<usize>,
    pairs: Vec<ks::Pair>,
    incident: f64,
    slip: f64,
    fixed: Option<GasProperties>,
    x3: [f64; 3],
    pos3: [Option<usize>; 3],
}

impl Gas {
    fn state(&self, m: &Mechanism, tp: f64) -> GasState {
        let w_mix: f64 = self
            .x_mech
            .iter()
            .enumerate()
            .map(|(k, x)| x * m.data[k].molar_mass)
            .sum();
        let (rho, mu, k, cp, diff) = match &self.fixed {
            Some(f) => {
                let rho = f.density.unwrap_or(self.p * w_mix / (R * self.t));
                let d = |s: &str| f.diffusivity.get(s).copied().unwrap_or(0.0);
                (
                    rho,
                    f.viscosity,
                    f.conductivity,
                    f.specific_heat,
                    [d("O2"), d("CO2"), d("H2O")],
                )
            }
            None => {
                let tf = 0.5 * (tp + self.t);
                let sp: Vec<Species> = self.sub.iter().map(|&k| m.data[k]).collect();
                let y: Vec<f64> = self.sub.iter().map(|&k| self.y_mech[k]).collect();
                let mix = ks::mixture(&sp, &y, tf);
                let mut d = vec![0.0; sp.len()];
                ks::mixture_diffusion(&sp, &self.pairs, &y, tf, self.p, &mut d, None);
                let mut diff = [0.0; 3];
                for (i, p) in self.pos3.iter().enumerate() {
                    if let Some(j) = p {
                        diff[i] = d[*j];
                    }
                }
                (
                    self.p * mix.molar_mass / (R * tf),
                    mix.viscosity,
                    mix.conductivity,
                    mix.cp,
                    diff,
                )
            }
        };
        GasState {
            t: self.t,
            p: self.p,
            rho,
            mu,
            k,
            cp,
            molar_mass: w_mix,
            x: self.x3,
            diffusivity: diff,
            slip: self.slip,
            incident: self.incident,
        }
    }
}

/// Runs the particle of `case`; `base` is the folder relative mechanism
/// files are read from.
pub fn compute(case: &ParticleCase, base: Option<&std::path::Path>) -> Result<ParticleReport> {
    let fuel = su::compute(
        &su::SurrogateCase {
            fuel: case.fuel.clone(),
            bed: None,
        },
        base,
    )?;
    let mech = Mechanism::load(&case.fuel.mechanism, base)?;
    let p = &case.particle;
    let d0 = positive("particle.diameter", p.diameter)?;
    let rho0 = positive("particle.density", p.density)?;
    let t0 = positive("particle.temperature", p.temperature)?;
    let mut assumed: Vec<AssumedValue> = fuel.assumed.clone();
    let mut push = |key: &str, value: String, default: bool| {
        assumed.push(AssumedValue {
            key: key.into(),
            value,
            default,
        })
    };

    // the constituents per kg as received
    let ar = &fuel.as_received;
    let vm_el = 1.0 - ar.moisture - ar.fixed_carbon - ar.ash;
    if !(vm_el > 0.0) {
        return Err(bad(
            "fuel.measured",
            "the analysis leaves no volatile matter",
        ));
    }
    let fractions = match &p.start {
        None => [ar.moisture, vm_el, ar.fixed_carbon, ar.ash],
        Some(s) => {
            let v = [s.water, s.volatiles, s.char, s.ash];
            for (k, x) in ["water", "volatiles", "char", "ash"].iter().zip(v) {
                non_negative(&format!("particle.start.{k}"), x)?;
            }
            let sum: f64 = v.iter().sum();
            if !((sum - 1.0).abs() < 1e-6) {
                return Err(bad(
                    "particle.start",
                    format!("the mass fractions sum to {sum}, not 1"),
                ));
            }
            [v[0] / sum, v[1] / sum, v[2] / sum, v[3] / sum]
        }
    };
    let m0 = rho0 * std::f64::consts::PI * d0 * d0 * d0 / 6.0;

    // the gas slots: the fixed five, then the volatile products
    let mut slots = Slots {
        names: Vec::new(),
        data: Vec::new(),
        carried: Vec::new(),
    };
    for name in ["H2O", "O2", "CO", "CO2", "H2"] {
        if mech.index(name).is_some() || species::database().contains_key(name) {
            slots.index_or_add(&mech, name)?;
        } else {
            return Err(bad(
                "fuel.mechanism",
                format!("no thermochemical data for `{name}`"),
            ));
        }
    }
    // the surrogate gas per kg of volatile matter
    let mut surrogate_gas: BTreeMap<String, f64> = BTreeMap::new();
    for a in &fuel.volatiles {
        *surrogate_gas.entry(a.species.clone()).or_default() += a.mass;
    }
    if let Some(n2) = fuel.fuel_gas.iter().find(|a| a.species == "N2") {
        *surrogate_gas.entry("N2".into()).or_default() += n2.mass;
    }
    if fuel.sulphur_not_carried > 0.0 {
        surrogate_gas.insert("S".into(), fuel.sulphur_not_carried);
    }
    if fuel.hcl_not_carried > 0.0 {
        surrogate_gas.insert("HCl".into(), fuel.hcl_not_carried);
    }
    let gas_sum: f64 = surrogate_gas.values().sum();
    let vm_gap = (gas_sum - vm_el).abs() / vm_el;
    if vm_gap > 1e-9 {
        return Err(bad(
            "fuel",
            format!(
                "the surrogate gas ({gas_sum:.9} kg/kg) is not the volatile matter ({vm_el:.9} \
                 kg/kg)"
            ),
        ));
    }
    for v in surrogate_gas.values_mut() {
        *v /= gas_sum;
    }
    // elements per kg of volatile matter (mass fractions)
    let w_c = species::atomic_weight("C");
    let mut el_vm: BTreeMap<String, f64> = BTreeMap::new();
    for (e, v) in &ar.elements {
        let mut x = *v;
        if e == "C" {
            x -= ar.fixed_carbon;
        }
        el_vm.insert(e.clone(), x / vm_el);
    }
    // the formation enthalpies (J/kg)
    let s_h2o = slots.data[slot::H2O];
    let h_wl = (h_molar(&s_h2o, sf::T_REF) - su::H2O_VAPORISATION) / s_h2o.molar_mass;
    let h_fuel = fuel.heating_value.formation_enthalpy;
    let h_vm = (h_fuel - ar.moisture * h_wl) / vm_el;

    // the routes: (fraction, share, rate, char yield, products)
    type Built = (usize, f64, Rate, f64, BTreeMap<String, f64>);
    let mut built: Vec<Built> = Vec::new();
    let dv = p.devolatilisation.clone().unwrap_or_default();
    let given = [
        dv.rate.is_some(),
        dv.fractions.is_some(),
        dv.routes.is_some(),
    ]
    .iter()
    .filter(|b| **b)
    .count();
    if given > 1 {
        return Err(bad(
            "particle.devolatilisation",
            "give one of `rate`, `fractions` and `routes`",
        ));
    }
    if given == 0 && fractions[1] > 0.0 {
        return Err(bad(
            "particle.devolatilisation",
            "the particle holds volatiles: give `rate`, `fractions` or `routes`",
        ));
    }
    let mut n_fractions = 0;
    if let Some(r) = &dv.rate {
        rate_ok("particle.devolatilisation.rate", r)?;
        built.push((0, 1.0, *r, 0.0, surrogate_gas.clone()));
        n_fractions = 1;
        push(
            "particle.devolatilisation",
            format!("single step, {}", r.text()),
            false,
        );
    }
    if let Some(fs) = &dv.fractions {
        if fs.is_empty() || fs.len() > MAX_FRACTIONS {
            return Err(bad(
                "particle.devolatilisation.fractions",
                format!("give 1 to {MAX_FRACTIONS} fractions"),
            ));
        }
        let sum: f64 = fs.iter().map(|f| f.share).sum();
        if !((sum - 1.0).abs() < 1e-6) || fs.iter().any(|f| !(f.share > 0.0)) {
            return Err(bad(
                "particle.devolatilisation.fractions",
                format!("the shares must be > 0 and sum to 1 (they sum to {sum})"),
            ));
        }
        for (i, f) in fs.iter().enumerate() {
            let r = Rate {
                pre_exponential: f.pre_exponential,
                activation_energy: f.activation_energy,
            };
            rate_ok("particle.devolatilisation.fractions", &r)?;
            built.push((i, f.share / sum, r, 0.0, surrogate_gas.clone()));
            push(
                &format!("particle.devolatilisation.fractions[{i}]"),
                format!("share {:.4}, {}", f.share / sum, r.text()),
                false,
            );
        }
        n_fractions = fs.len();
    }
    if let Some(rs) = &dv.routes {
        if rs.is_empty() || rs.len() > sf::MAX_ROUTES {
            return Err(bad(
                "particle.devolatilisation.routes",
                format!("give 1 or {} routes", sf::MAX_ROUTES),
            ));
        }
        for (i, r) in rs.iter().enumerate() {
            let key = format!("particle.devolatilisation.routes[{i}]");
            let rate = Rate {
                pre_exponential: r.pre_exponential,
                activation_energy: r.activation_energy,
            };
            rate_ok(&key, &rate)?;
            if !(0.0..1.0).contains(&r.char_yield) {
                return Err(bad(format!("{key}.char_yield"), "must lie in [0, 1)"));
            }
            let products = match &r.products {
                None if r.char_yield > 0.0 => {
                    return Err(bad(
                        format!("{key}.products"),
                        "a route that forms char needs its own `products`: the surrogate gas \
                         closes the elements only for the whole volatile matter",
                    ));
                }
                None => surrogate_gas.clone(),
                Some(pr) => {
                    let mut out = BTreeMap::new();
                    for (s, y) in pr {
                        if mech.index(s).is_none() {
                            return Err(bad(
                                format!("{key}.products"),
                                format!("`{s}` is not a species of the mechanism {}", mech.name),
                            ));
                        }
                        out.insert(s.clone(), non_negative(&format!("{key}.products"), *y)?);
                    }
                    let sum: f64 = out.values().sum::<f64>() + r.char_yield;
                    if !((sum - 1.0).abs() < 1e-6) {
                        return Err(bad(
                            format!("{key}.products"),
                            format!("products and char yield sum to {sum}, not 1"),
                        ));
                    }
                    // close the mass exactly
                    let k = (1.0 - r.char_yield) / (sum - r.char_yield);
                    out.values_mut().for_each(|v| *v *= k);
                    out
                }
            };
            built.push((0, 1.0, rate, r.char_yield, products));
            push(
                &key,
                format!(
                    "competing route, {}, char yield {}",
                    rate.text(),
                    r.char_yield
                ),
                false,
            );
        }
        n_fractions = 1;
    }
    // slots for the products
    for b in &built {
        for s in b.4.keys() {
            slots.index_or_add(&mech, s)?;
        }
    }

    // the kernel's fuel
    let defaults = SpecificHeats::default();
    let cps = p.specific_heat.clone().unwrap_or(defaults);
    let mut cp_of = |name: &str, v: Option<f64>, def: f64| -> Result<f64> {
        let x = v.unwrap_or(def);
        push(
            &format!("particle.specific_heat.{name}"),
            format!("{x} J/(kg K)"),
            v.is_none(),
        );
        positive(&format!("particle.specific_heat.{name}"), x)
    };
    let cp_water = cp_of("water", cps.water, 4186.0)?;
    let cp_vol = cp_of("volatiles", cps.volatiles, 1500.0)?;
    let cp_char = cp_of("char", cps.char, 1000.0)?;
    let cp_ash = cp_of("ash", cps.ash, 1000.0)?;
    let pressure = positive("gas.pressure", case.gas.pressure.unwrap_or(101_325.0))?;
    let dr = p.drying.clone().unwrap_or_default();
    let model = dr.model.unwrap_or(DryingModel::Thermal);
    push(
        "particle.drying.model",
        format!("{model:?}").to_lowercase(),
        dr.model.is_none(),
    );
    let te = match dr.temperature {
        Some(t) => positive("particle.drying.temperature", t)?,
        None => foehncraft_kernels::humid::water_dew_point(pressure),
    };
    if model != DryingModel::Kinetic {
        push(
            "particle.drying.temperature",
            format!("{te:.3} K"),
            dr.temperature.is_none(),
        );
    }
    let drying_rate = match (model, &dr.rate) {
        (DryingModel::Kinetic, Some(r)) => {
            rate_ok("particle.drying.rate", r)?;
            push("particle.drying.rate", r.text(), false);
            r.kernel()
        }
        (DryingModel::Kinetic, None) => {
            return Err(bad(
                "particle.drying.rate",
                "`kinetic` drying needs its `rate`",
            ));
        }
        _ => Arrhenius::default(),
    };
    let emissivity = p.emissivity.unwrap_or(0.9);
    push(
        "particle.emissivity",
        format!("{emissivity}"),
        p.emissivity.is_none(),
    );
    if !(0.0..=1.0).contains(&emissivity) {
        return Err(bad("particle.emissivity", "must lie in [0, 1]"));
    }
    let swelling = positive("particle.swelling", p.swelling.unwrap_or(1.0))?;
    push(
        "particle.swelling",
        format!("{swelling}"),
        p.swelling.is_none(),
    );
    let alpha = p.burning_mode.unwrap_or(1.0);
    if !(0.0..=1.0).contains(&alpha) {
        return Err(bad("particle.burning_mode", "must lie in [0, 1]"));
    }
    push(
        "particle.burning_mode",
        format!("{alpha}"),
        p.burning_mode.is_none(),
    );
    let arthur = Rate {
        pre_exponential: 2500.0,
        activation_energy: 51_800.0,
    };
    let (oxidation, co_co2, g_co2, g_h2o) = match &p.char {
        None => (
            Arrhenius::default(),
            arthur.kernel(),
            Arrhenius::default(),
            Arrhenius::default(),
        ),
        Some(c) => {
            rate_ok("particle.char.oxidation", &c.oxidation)?;
            push("particle.char.oxidation", c.oxidation.text(), false);
            let r = c.co_co2.unwrap_or(arthur);
            rate_ok("particle.char.co_co2", &r)?;
            push(
                "particle.char.co_co2",
                format!("{} (Arthur 1951)", r.text()),
                c.co_co2.is_none(),
            );
            let opt = |key: &str, r: &Option<Rate>| -> Result<Arrhenius> {
                match r {
                    Some(r) => {
                        rate_ok(key, r)?;
                        Ok(r.kernel())
                    }
                    None => Ok(Arrhenius::default()),
                }
            };
            (
                c.oxidation.kernel(),
                r.kernel(),
                opt("particle.char.gasification_co2", &c.gasification_co2)?,
                opt("particle.char.gasification_h2o", &c.gasification_h2o)?,
            )
        }
    };
    if g_h2o.a > 0.0 && mech.index("H2").is_none() {
        return Err(bad(
            "particle.char.gasification_h2o",
            format!("the mechanism {} has no H2 to carry", mech.name),
        ));
    }
    let mut spec = FuelSpec {
        gas: [slots.data[0]; MAX_GAS],
        n_gas: slots.names.len() as u32,
        carbon_molar_mass: w_c,
        fractions: [sf::Fraction::default(); MAX_FRACTIONS],
        n_fractions: n_fractions as u32,
        water_formation: h_wl,
        char_formation: 0.0,
        ash_formation: 0.0,
        cp_water,
        cp_volatiles: cp_vol,
        cp_char,
        cp_ash,
        drying_model: match model {
            DryingModel::Thermal => sf::drying::THERMAL,
            DryingModel::Kinetic => sf::drying::KINETIC,
            DryingModel::Diffusion => sf::drying::DIFFUSION,
        },
        evaporation_temperature: te,
        drying_rate,
        oxidation,
        co_co2,
        gasification_co2: g_co2,
        gasification_h2o: g_h2o,
        emissivity,
        swelling,
        burning_mode: alpha,
    };
    for (j, d) in slots.data.iter().enumerate() {
        spec.gas[j] = *d;
    }
    let mut route_reports = Vec::new();
    let mut counts = [0usize; MAX_FRACTIONS];
    for (fi, share, rate, chi, products) in &built {
        let fr = &mut spec.fractions[*fi];
        let r = counts[*fi];
        counts[*fi] += 1;
        fr.n_routes = counts[*fi] as u32;
        fr.formation = h_vm;
        let mut gas = [0.0; MAX_GAS];
        for (s, y) in products {
            let j = slots.names.iter().position(|n| n == s).unwrap_or(0);
            gas[j] += y;
        }
        fr.routes[r] = sf::Route {
            rate: rate.kernel(),
            char_yield: *chi,
            gas,
        };
        // the heat of pyrolysis at 298.15 K and the element closure
        let mut hp = 0.0;
        let mut el: BTreeMap<String, f64> = BTreeMap::new();
        for (s, y) in products {
            let j = slots.names.iter().position(|n| n == s).unwrap_or(0);
            let sp = &slots.data[j];
            hp += y * h_molar(sp, sf::T_REF) / sp.molar_mass;
            for (e, a) in composition(&mech, s) {
                *el.entry(e.clone()).or_default() += y / sp.molar_mass * a * atomic_weight(&e);
            }
        }
        *el.entry("C".into()).or_default() += chi;
        let mut worst: f64 = 0.0;
        for (e, x) in &el_vm {
            let got = el.get(e).copied().unwrap_or(0.0);
            if *x > 0.0 {
                worst = worst.max((got - x).abs() / x);
            }
        }
        route_reports.push(RouteReport {
            fraction: *fi,
            share: *share,
            rate: rate.text(),
            char_yield: *chi,
            products: products.clone(),
            pyrolysis_heat: hp - h_vm,
            element_difference: worst,
        });
    }

    // the start
    let mut vols = [0.0; MAX_FRACTIONS];
    let vm0 = fractions[1] * m0;
    if dv.fractions.is_some() {
        for (i, b) in built.iter().enumerate() {
            vols[i] = b.1 * vm0;
        }
    } else if n_fractions > 0 {
        vols[0] = vm0;
    }
    let s0 = ParticleState::new(
        t0,
        d0,
        fractions[0] * m0,
        vols,
        fractions[2] * m0,
        fractions[3] * m0,
    );

    // the gas
    let g = &case.gas;
    let tg = positive("gas.temperature", g.temperature)?;
    let mut x_mech = vec![0.0; mech.len()];
    for (s, x) in &g.mole_fractions {
        let k = mech.index(s).ok_or_else(|| {
            bad(
                "gas.mole_fractions",
                format!("`{s}` is not a species of the mechanism {}", mech.name),
            )
        })?;
        x_mech[k] = non_negative("gas.mole_fractions", *x)?;
    }
    let xs: f64 = x_mech.iter().sum();
    if !(xs > 0.0) {
        return Err(bad("gas.mole_fractions", "give at least one species"));
    }
    x_mech.iter_mut().for_each(|x| *x /= xs);
    let wsum: f64 = x_mech
        .iter()
        .enumerate()
        .map(|(k, x)| x * mech.data[k].molar_mass)
        .sum();
    let y_mech: Vec<f64> = x_mech
        .iter()
        .enumerate()
        .map(|(k, x)| x * mech.data[k].molar_mass / wsum)
        .collect();
    let mut sub: Vec<usize> = (0..mech.len()).filter(|&k| x_mech[k] > 0.0).collect();
    let mut pos3 = [None; 3];
    for (i, s) in ["O2", "CO2", "H2O"].iter().enumerate() {
        if let Some(k) = mech.index(s) {
            if !sub.contains(&k) {
                sub.push(k);
            }
            pos3[i] = sub.iter().position(|&q| q == k);
        }
    }
    let pairs: Vec<ks::Pair> = sub
        .iter()
        .flat_map(|&a| sub.iter().map(move |&b| (a, b)))
        .map(|(a, b)| ks::pair(&mech.data[a], &mech.data[b]))
        .collect();
    let xof = |s: &str| mech.index(s).map_or(0.0, |k| x_mech[k]);
    let incident = match (g.incident_radiation, g.radiation_temperature) {
        (Some(_), Some(_)) => {
            return Err(bad(
                "gas.incident_radiation",
                "give one of `incident_radiation` and `radiation_temperature`",
            ));
        }
        (Some(gv), None) => non_negative("gas.incident_radiation", gv)?,
        (None, tr) => {
            let tr = non_negative("gas.radiation_temperature", tr.unwrap_or(tg))?;
            4.0 * sf::SIGMA * tr * tr * tr * tr
        }
    };
    push(
        "gas.radiation",
        match (g.incident_radiation, g.radiation_temperature) {
            (Some(v), _) => format!("incident {v} W/m2"),
            (_, Some(t)) => format!("black surroundings at {t} K"),
            _ => format!("black surroundings at the gas temperature {tg} K"),
        },
        g.incident_radiation.is_none() && g.radiation_temperature.is_none(),
    );
    push(
        "gas.properties",
        if g.properties.is_some() {
            "fixed".into()
        } else {
            "the mixture at the film temperature".into()
        },
        g.properties.is_none(),
    );
    let gas = Gas {
        t: tg,
        p: pressure,
        x_mech: x_mech.clone(),
        y_mech,
        sub,
        pairs,
        incident,
        slip: g.slip.unwrap_or(0.0),
        fixed: g.properties.clone(),
        x3: [xof("O2"), xof("CO2"), xof("H2O")],
        pos3,
    };

    // the run
    let r = &case.run;
    let end = positive("run.end_time", r.end_time)?;
    let every = positive("run.output_interval", r.output_interval)?;
    if end / every > 1e6 {
        return Err(bad("run.output_interval", "more than 10⁶ output intervals"));
    }
    let tol = positive("run.tolerance", r.tolerance.unwrap_or(0.02))?;
    let max_inner = r.max_inner.unwrap_or(10_000).max(1);
    let prescribed = r.temperature.clone();
    let t_at = |t: f64| -> f64 {
        match &prescribed {
            None => f64::NAN,
            Some(pr) => {
                let tt = t0 + pr.rate * t;
                match pr.hold {
                    Some(h) if (pr.rate >= 0.0 && tt > h) || (pr.rate < 0.0 && tt < h) => h,
                    _ => tt,
                }
            }
        }
    };
    let kink = prescribed.as_ref().and_then(|pr| match pr.hold {
        Some(h) if pr.rate != 0.0 => Some((h - t0) / pr.rate).filter(|t| *t > 0.0),
        _ => None,
    });

    let n_slots = slots.names.len();
    let row = |t: f64, s: &ParticleState, rel: &[f64]| Row {
        t,
        temperature: s.t,
        diameter: sf::diameter(&spec, s),
        mass: s.mass() / m0,
        water: s.water / m0,
        volatiles: s.volatiles_left() / m0,
        char: s.char / m0,
        burnt: s.burnt / m0,
        released: rel.iter().map(|v| v / m0).collect(),
    };
    let mut released = vec![0.0; n_slots];
    let mut series = vec![row(0.0, &s0, &released)];
    let mut s = s0;
    let mut totals = Totals {
        heat: 0.0,
        radiation: 0.0,
        enthalpy: 0.0,
        evaporated: 0.0,
        devolatilised: 0.0,
        char_formed: 0.0,
        char_burnt: [0.0; 3],
        inner_steps: 0,
        capped: 0,
    };
    let mut events = Events {
        peak_temperature: [t0, 0.0],
        ..Events::default()
    };
    let gm = 1.0 - 2.0 * alpha / 3.0;
    let mut time = 0.0;
    let mut had_char = s.char > 0.0;
    // the output before the last one: (time, water, q = m_c^γ)
    let mut before: Option<(f64, f64, f64)> = None;
    while time < end * (1.0 - 1e-12) {
        let mut dt = every.min(end - time);
        if let Some(tk) = kink
            && tk > time + 1e-12 * every
            && tk < time + dt
        {
            dt = tk - time;
        }
        let gs = gas.state(&mech, s.t);
        let o = StepOptions {
            dt,
            tol,
            max_inner,
            prescribed: prescribed.is_some(),
            t_end: if prescribed.is_some() {
                t_at(time + dt)
            } else {
                0.0
            },
        };
        let prev = s;
        let res = sf::step(&spec, &gs, &s, &o);
        s = res.state;
        totals.heat += res.heat;
        totals.radiation += res.radiation;
        totals.enthalpy += res.enthalpy;
        totals.evaporated += res.evaporated;
        totals.devolatilised += res.devolatilised;
        totals.char_formed += res.char_formed;
        for k in 0..3 {
            totals.char_burnt[k] += res.char_burnt[k];
        }
        totals.inner_steps += res.inner as u64;
        totals.capped += res.capped as u64;
        for (j, v) in released.iter_mut().enumerate() {
            *v += res.gas[j];
        }
        let t1 = time + dt;
        // events: linear in the variable that is linear at the end
        let cross = |a: f64, b: f64, level: f64| -> f64 {
            if a > b {
                time + dt * ((a - level) / (a - b)).clamp(0.0, 1.0)
            } else {
                t1
            }
        };
        // a store that empties inside the interval: extrapolated from the
        // last two outputs (exact for the drying plateau and for q = m_c^γ
        // in the kinetic limit), else the end of the interval
        let empties = |b: Option<(f64, f64)>, a: f64| -> f64 {
            match b {
                Some((tb, vb)) if vb > a && a > 0.0 && time > tb => {
                    (time + a * (time - tb) / (vb - a)).clamp(time, t1)
                }
                _ => t1,
            }
        };
        if events.drying_end.is_none() && prev.water > 0.0 && s.water <= 0.0 {
            events.drying_end = Some(empties(before.map(|b| (b.0, b.1)), prev.water));
        }
        let v0 = s0.volatiles_left();
        if v0 > 0.0 {
            let (a, b) = (prev.volatiles_left(), s.volatiles_left());
            if events.devolatilisation_95.is_none() && b <= 0.05 * v0 {
                events.devolatilisation_95 = Some(cross(a, b, 0.05 * v0));
            }
            if events.devolatilisation_end.is_none() && b <= 1e-9 * m0 {
                events.devolatilisation_end = Some(cross(a, b, 1e-9 * m0));
            }
        }
        if s.char > 0.0 {
            had_char = true;
        }
        if events.burnout.is_none() && had_char && prev.char > 0.0 && s.char <= 0.0 {
            events.burnout = Some(empties(before.map(|b| (b.0, b.2)), prev.char.powf(gm)));
        }
        if s.t > events.peak_temperature[0] {
            events.peak_temperature = [s.t, t1];
        }
        before = Some((time, prev.water, prev.char.max(0.0).powf(gm)));
        time = t1;
        series.push(row(time, &s, &released));
    }

    // closures
    let mass_gap = (s0.mass() - s.mass() - released.iter().sum::<f64>()).abs() / s0.mass();
    let h0 = sf::enthalpy(&spec, &s0, s0.t);
    let h1 = sf::enthalpy(&spec, &s, s.t);
    let lhv = fuel.heating_value.measured_lower;
    let scale = h0
        .abs()
        .max(totals.heat.abs())
        .max(totals.enthalpy.abs())
        .max(m0 * lhv);
    let energy_gap = ((h1 - h0) - (totals.heat + totals.radiation - totals.enthalpy)).abs() / scale;
    let elements_of = |st: &ParticleState, gas: &[f64]| -> BTreeMap<String, f64> {
        let mut el: BTreeMap<String, f64> = BTreeMap::new();
        let mut add = |e: &str, kg: f64| *el.entry(e.to_string()).or_default() += kg;
        let w_h2o = s_h2o.molar_mass;
        add("H", st.water * 2.0 * species::atomic_weight("H") / w_h2o);
        add("O", st.water * species::atomic_weight("O") / w_h2o);
        for (e, x) in &el_vm {
            add(e, st.volatiles_left() * x);
        }
        add("C", st.char);
        for (j, m) in gas.iter().enumerate() {
            for (e, a) in composition(&mech, &slots.names[j]) {
                add(&e, m / slots.data[j].molar_mass * a * atomic_weight(&e));
            }
        }
        el
    };
    let zero = vec![0.0; n_slots];
    let e_in = elements_of(&s0, &zero);
    let e_out = elements_of(&s, &released);
    // the oxygen etc. the char took from the gas counts on the input side
    let mut elements = BTreeMap::new();
    for (e, a) in &e_in {
        let b = e_out.get(e).copied().unwrap_or(0.0);
        let total_scale = a.abs().max(1e-30);
        elements.insert(e.clone(), (b - a).abs() / total_scale);
    }
    let formation = if p.start.is_none() {
        let h_ref = sf::enthalpy(&spec, &s0, sf::T_REF);
        Some((h_ref - m0 * h_fuel).abs() / (m0 * lhv))
    } else {
        None
    };

    let mut rel_species: BTreeMap<String, f64> = BTreeMap::new();
    for (j, v) in released.iter().enumerate() {
        if *v != 0.0 {
            rel_species.insert(slots.names[j].clone(), v / m0);
        }
    }
    let mut notes = Vec::new();
    for (j, n) in slots.names.iter().enumerate() {
        if !slots.carried[j] && released[j] != 0.0 {
            notes.push(format!(
                "`{n}` ({:.3e} kg/kg) is released but not carried by the mechanism {}",
                released[j] / m0,
                mech.name
            ));
        }
    }
    if d0 > 1e-3 {
        notes.push(format!(
            "the particle is lumped (one temperature, Biot number small); at {:.1} mm the \
             drying and pyrolysis fronts of a thick particle matter (BFB-8b)",
            d0 * 1e3
        ));
    }
    if totals.capped > 0 {
        notes.push(format!(
            "{} output intervals reached `max_inner` before the tolerance: raise it or shorten \
             the interval",
            totals.capped
        ));
    }
    if (vm_el - ar.volatile_matter).abs() > 1e-6 {
        notes.push(format!(
            "the volatile matter from the elements, {vm_el:.5} kg/kg, differs from the measured \
             {:.5} kg/kg (the fixed carbon was given)",
            ar.volatile_matter
        ));
    }
    let end_row = series
        .last()
        .cloned()
        .unwrap_or_else(|| row(0.0, &s0, &zero));
    Ok(ParticleReport {
        format: "foehncraft.fuel-particle",
        name: fuel.name.clone(),
        mechanism: mech.name.clone(),
        assumed,
        start: StartState {
            mass: m0,
            diameter: d0,
            temperature: t0,
            fractions,
            volatile_matter_measured: ar.volatile_matter,
        },
        gas: case.gas.clone(),
        slots: slots
            .names
            .iter()
            .zip(&slots.carried)
            .map(|(n, c)| Slot {
                species: n.clone(),
                carried: *c,
            })
            .collect(),
        routes: route_reports,
        events,
        released: rel_species,
        totals,
        closure: Closures {
            mass: mass_gap,
            energy: energy_gap,
            elements,
            formation,
        },
        end: end_row,
        series,
        notes,
    })
}

/// Writes the history as CSV: t, T, d, the masses over the start mass and
/// the released gas by species.
pub fn write_csv(r: &ParticleReport, path: &std::path::Path) -> Result<()> {
    use std::fmt::Write as _;
    let mut s = String::from("t_s,temperature_K,diameter_m,mass,water,volatiles,char,burnt");
    for sl in &r.slots {
        let _ = write!(s, ",released_{}", sl.species);
    }
    s.push('\n');
    for row in &r.series {
        let _ = write!(
            s,
            "{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e}",
            row.t,
            row.temperature,
            row.diameter,
            row.mass,
            row.water,
            row.volatiles,
            row.char,
            row.burnt
        );
        for v in &row.released {
            let _ = write!(s, ",{v:.9e}");
        }
        s.push('\n');
    }
    if let Some(d) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
        std::fs::create_dir_all(d).map_err(|e| anyhow::anyhow!("{}: {e}", d.display()))?;
    }
    std::fs::write(path, s).map_err(|e| anyhow::anyhow!("{}: {e}", path.display()))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The generic refuse-derived fuel of the examples (no plant: numbers of
    /// the typical range of the literature) as one 1 mm particle in a lean
    /// flue gas at 850 °C.
    fn generic(extra: &str) -> ParticleCase {
        let text = format!(
            r#"
            [fuel]
            name = "generic refuse-derived fuel"
            mechanism = "westbrook-dryer-oxy-h2"
            [fuel.measured]
            basis = "dry"
            ultimate = {{ C = 50.0, H = 6.8, O = 29.4, N = 0.9, S = 0.3, Cl = 0.6 }}
            ash = 12.0
            moisture = 20.0
            volatile_matter = 77.0
            heating_value = 21.0
            heating_value_kind = "lower"
            heating_value_basis = "dry"
            [fuel.assumed]
            ratios = {{ "CO/CO2" = 10.0 }}
            [particle]
            diameter = 1.0e-3
            density = 600.0
            temperature = 293.15
            {extra}
            [particle.char]
            oxidation = {{ pre_exponential = 3.0e-3, activation_energy = 100.0e3 }}
            [gas]
            temperature = 1123.15
            mole_fractions = {{ O2 = 0.05, H2O = 0.15, CO2 = 0.12, N2 = 0.68 }}
            slip = 0.5
            radiation_temperature = 1173.15
            [run]
            end_time = 30.0
            output_interval = 0.05
            "#
        );
        toml::from_str(&text).expect("the test case parses")
    }

    const SINGLE: &str = r#"
        [particle.devolatilisation]
        rate = { pre_exponential = 1.0e8, activation_energy = 125.0e3 }
    "#;

    #[test]
    fn a_whole_particle_closes_mass_elements_and_energy() {
        let r = compute(&generic(SINGLE), None).expect("the particle runs");
        // step 35, "Multi-constituent particle": 1e-10
        assert!(r.closure.mass < 1e-10, "{:?}", r.closure);
        assert!(r.closure.energy < 1e-10, "{:?}", r.closure);
        let el = r.closure.elements.values().fold(0.0_f64, |a, b| a.max(*b));
        assert!(el < 1e-10, "{:?}", r.closure);
        // the particle at 298.15 K holds the formation enthalpy of the fuel
        assert!(r.closure.formation.expect("from the fuel") < 1e-12);
        let e = &r.events;
        let (dry, v95, burn) = (
            e.drying_end.expect("dries"),
            e.devolatilisation_95.expect("releases"),
            e.burnout.expect("burns out"),
        );
        assert!(dry < v95 && v95 < burn && burn < 30.0, "{e:?}");
        // all of it converted: ash is left
        let ash = r.start.fractions[3];
        assert!((r.end.mass - ash).abs() < 1e-9, "{} vs {ash}", r.end.mass);
        // oxygen taken from the gas, CO and CO2 given off
        assert!(r.released["O2"] < 0.0 && r.released["CO"] > 0.0);
    }

    #[test]
    fn competing_routes_form_char_by_their_rate_ratio() {
        let routes = r#"
            [particle.start]
            water = 0.0
            volatiles = 0.8
            char = 0.0
            ash = 0.2
            [[particle.devolatilisation.routes]]
            pre_exponential = 2.0e5
            activation_energy = 104.6e3
            char_yield = 0.7
            products = { CO = 0.1, CO2 = 0.05, H2O = 0.1, CH4 = 0.05 }
            [[particle.devolatilisation.routes]]
            pre_exponential = 1.3e7
            activation_energy = 167.0e3
        "#;
        let mut c = generic(routes);
        c.particle.temperature = 1500.0;
        c.gas.mole_fractions = [("N2".to_string(), 1.0)].into();
        c.run.temperature = Some(Prescribed {
            rate: 0.0,
            hold: None,
        });
        c.run.end_time = 1.0;
        c.run.output_interval = 0.01;
        let r = compute(&c, None).expect("the particle runs");
        let k = |a: f64, e: f64| a * (-e / (R * 1500.0)).exp();
        let (k1, k2) = (k(2.0e5, 104.6e3), k(1.3e7, 167.0e3));
        let exact = r.start.mass * 0.8 * 0.7 * k1 / (k1 + k2);
        assert!(
            (r.totals.char_formed / exact - 1.0).abs() < 1e-10,
            "{} vs {exact}",
            r.totals.char_formed
        );
        assert!(
            r.closure.mass < 1e-12 && r.closure.energy < 1e-10,
            "{:?}",
            r.closure
        );
    }

    #[test]
    fn bad_inputs_are_refused_with_the_key() {
        let code = |c: &ParticleCase| -> String {
            let d = diag::of_error(&compute(c, None).expect_err("refused"));
            format!("{} {} {}", d.code, d.key.unwrap_or_default(), d.message)
        };
        // volatiles without a rate
        let msg = code(&generic(""));
        assert!(
            msg.contains("FUE002") && msg.contains("particle.devolatilisation"),
            "{msg}"
        );
        // two forms of devolatilisation at once
        let both = format!(
            "{SINGLE}\nfractions = [{{ share = 1.0, pre_exponential = 1.0, activation_energy = 0.0 }}]"
        );
        let msg = code(&generic(&both));
        assert!(msg.contains("FUE002"), "{msg}");
        // a char-forming route without its products
        let route = r#"
            [[particle.devolatilisation.routes]]
            pre_exponential = 2.0e5
            activation_energy = 104.6e3
            char_yield = 0.3
        "#;
        let msg = code(&generic(route));
        assert!(msg.contains("products"), "{msg}");
        // start fractions that do not sum to 1
        let start = format!(
            "{SINGLE}\n[particle.start]\nwater = 0.5\nvolatiles = 0.5\nchar = 0.5\nash = 0.0"
        );
        let msg = code(&generic(&start));
        assert!(msg.contains("particle.start"), "{msg}");
        // kinetic drying without its rate
        let dry = format!("{SINGLE}\n[particle.drying]\nmodel = \"kinetic\"");
        let msg = code(&generic(&dry));
        assert!(msg.contains("particle.drying.rate"), "{msg}");
    }
}
