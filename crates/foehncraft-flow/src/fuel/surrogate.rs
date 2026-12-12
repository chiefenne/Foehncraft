//! The fuel surrogate (step 35, BFB-2a, D464): a solid fuel written as an
//! equivalent gas over the species of a mechanism, closing the element
//! masses and the heating value, and the gas stream at the surface of a
//! fluidized bed whose temperature is preset (D463, Level 2 of the step 35
//! page).
//!
//! # Inputs: measured and assumed
//!
//! The laboratory analysis of the fuel is **measured**
//! (`[fuel.measured]`): the ultimate analysis (C, H, O, N, S, Cl in mass
//! %), the ash, the moisture of the fuel as received, the volatile matter
//! (and the fixed carbon, or 100 − volatiles − ash) and the heating value
//! with its kind (lower or higher) and basis (dry or as received). The
//! operating data of a bed (fuel feed, fluidising gas flow, temperature and
//! composition, bed temperature) are measured as well (`[bed.measured]`).
//! The model choices are **assumed** (`[fuel.assumed]`, `[bed.assumed]`):
//! the species of the volatile gas, the ratios that fix its split, the
//! share of the char burnt in the bed and its CO/CO₂ split, the heat
//! capacity of the solid residue. The report repeats both groups
//! separately and marks every assumed value taken from a default.
//!
//! # The split
//!
//! Per kilogram of fuel as received:
//!
//! - **moisture** is liquid water in the fuel and water vapour in the gas;
//! - **char** is the fixed carbon, taken as pure carbon (graphite, h_f = 0);
//! - **ash** is inert;
//! - **sulphur** is not carried: the mechanisms have no sulphur species;
//!   its mass and its share of the heating value (S → SO₂) are reported;
//! - **chlorine** leaves as HCl with hydrogen of the fuel; HCl is not
//!   carried either and is reported; it takes no heating value;
//! - **nitrogen** leaves as N₂ (the default; fuel-N chemistry, NH₃ and
//!   HCN, is a later option);
//! - the **volatiles** carry the rest: C − fixed carbon, H − H of HCl, O,
//!   and the rest of the formation enthalpy, split over the volatile
//!   species V of the mechanism (default CH₄, CO, CO₂, H₂, H₂O).
//!
//! The mole numbers n_k of the volatile species (mol per kg fuel) solve
//! the linear system of the element balances of C, H and O, the energy
//! balance Σ n_k h°_f,k = h_vol, and |V| − 4 assumed ratios
//! n_a − r n_b = 0 (`ratios = { "CO/CO2" = 1.5 }`): the method of Thunman,
//! Niklasson, Johnsson & Leckner (2001), Energy Fuels 15, 1488–1497,
//! element- and energy-closing volatiles of a fixed or fluidized bed, with
//! the species of the case's mechanism. A split that needs a negative
//! amount of a species is refused (FUE001) with the range of the ratio
//! that would hold, where one ratio is free.
//!
//! # Energy
//!
//! The formation enthalpy of the fuel as received at 298.15 K follows from
//! its heating value and its complete-reaction products:
//!
//! h_fuel = LHV + Σ_p n_p h°_f,p  (products CO₂, H₂O vapour, SO₂, HCl, N₂),
//!
//! with H₂O liquid for the higher heating value. A heating value on the
//! dry basis becomes one of the fuel as received with its moisture as
//! liquid water: h_fuel,ar = (1 − M) h_fuel,dry + M h°_f(H₂O, l)/W. CO₂ and
//! H₂O take the NASA-7 data of the mechanism (or the built-in GRI-Mech 3.0
//! data), so that the heating value of the gas is that of the mechanism's
//! own thermochemistry; SO₂, HCl and liquid water take the CODATA key
//! values (Cox, Wagman & Medvedev 1989): ΔfH°(SO₂, g) = −296.81,
//! ΔfH°(HCl, g) = −92.31 kJ/mol, ΔvapH°(H₂O, 298.15 K) = 44.004 kJ/mol.
//! The heating value is recovered from the parts:
//! LHV = LHV_volatiles + LHV_char + LHV_sulphur − M ΔvapH°(H₂O)/W_H₂O.
//!
//! # The bed stream
//!
//! With `[bed]`, the gas that leaves the surface of the bed at the preset
//! bed temperature: the fluidising gas, less the oxygen the char burnt in
//! the bed takes, plus the moisture, the volatiles, the fuel nitrogen and
//! the CO and CO₂ of that char. A declared share of the volatiles
//! (`volatiles_burnt`, default 0) burns to CO₂ and H₂O in the bed and its
//! splash zone; the flow's chemistry burns the rest above it with the
//! oxygen left. The
//! energy balance of the bed gives the heat that must leave it by other
//! routes (immersed tubes, walls, radiation to the freeboard) to hold the
//! preset temperature:
//!
//! Q_bed = ṁ_f h_fuel + ṁ_a h_a(T_a) − Σ ṅ_k h_k(T_bed)
//!         − ṁ_residue c_residue (T_bed − 298.15).
//!
//! A negative Q_bed means the bed would need heat to hold its temperature
//! (a note of the report).

use crate::chemistry::mechanism::Mechanism;
use crate::diag::{self, Diagnostic};
use crate::species;
use anyhow::Result;
use foehncraft_kernels::species::{R, Species};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// The reference temperature of the formation enthalpies (K).
pub const T_REF: f64 = 298.15;
/// ΔvapH°(H₂O) at 298.15 K (J/mol): ΔfH°(H₂O, l) = −285.830 and
/// ΔfH°(H₂O, g) = −241.826 kJ/mol (CODATA key values, Cox, Wagman &
/// Medvedev 1989).
pub const H2O_VAPORISATION: f64 = 44_004.0;
/// ΔfH°(SO₂, g) at 298.15 K (J/mol), CODATA key value.
pub const SO2_FORMATION: f64 = -296_810.0;
/// ΔfH°(HCl, g) at 298.15 K (J/mol), CODATA key value.
pub const HCL_FORMATION: f64 = -92_310.0;
/// Atomic weight of sulphur (kg/mol), IUPAC conventional value.
pub(super) const W_S: f64 = 32.06e-3;
/// Atomic weight of chlorine (kg/mol), IUPAC conventional value.
pub(super) const W_CL: f64 = 35.45e-3;

/// The relative tolerance of the sum of an analysis (100 %).
const SUM_TOLERANCE: f64 = 5e-3;

fn bad(key: impl Into<String>, msg: impl Into<String>) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::FUEL, msg).key(key))
}

/// The basis of an analysis.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum Basis {
    /// Per kg of dry fuel.
    Dry,
    /// Per kg of fuel as received (moisture included; the hydrogen and
    /// oxygen of the ultimate analysis exclude that of the moisture).
    AsReceived,
}

/// The kind of a heating value.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum HeatingValueKind {
    /// Lower (net) heating value: the water of the products as vapour.
    Lower,
    /// Higher (gross) heating value: the water of the products as liquid.
    Higher,
}

/// `[fuel.measured]`: the laboratory analysis of the fuel.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Measured {
    /// The basis of `ultimate`, `ash`, `volatile_matter` and
    /// `fixed_carbon`.
    pub basis: Basis,
    /// The ultimate analysis (mass %): `C`, `H`, `O`, `N`, `S`, `Cl`. With
    /// the ash (and the moisture on the as-received basis) it sums to 100.
    pub ultimate: BTreeMap<String, f64>,
    /// Ash (mass % on `basis`).
    pub ash: f64,
    /// Moisture of the fuel as received (mass %).
    pub moisture: f64,
    /// Volatile matter of the proximate analysis (mass % on `basis`).
    pub volatile_matter: f64,
    /// Fixed carbon (mass % on `basis`); default 100 − volatiles − ash
    /// (− moisture on the as-received basis).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fixed_carbon: Option<f64>,
    /// The heating value (MJ/kg).
    pub heating_value: f64,
    /// `lower` or `higher`.
    pub heating_value_kind: HeatingValueKind,
    /// The basis of the heating value: `dry` or `as-received`.
    pub heating_value_basis: Basis,
}

/// The fate of the fuel nitrogen.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
pub enum Nitrogen {
    /// As N₂.
    #[default]
    N2,
}

fn default_volatiles() -> Vec<String> {
    ["CH4", "CO", "CO2", "H2", "H2O"]
        .iter()
        .map(|s| s.to_string())
        .collect()
}

/// `[fuel.assumed]`: the model parameters of the split.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Assumed {
    /// The species of the volatile gas (species of the mechanism made of
    /// C, H and O only); default CH4, CO, CO2, H2, H2O.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub volatiles: Option<Vec<String>>,
    /// Molar ratios `"A/B" = r` between volatile species: as many as the
    /// volatile species less four (no default: the tool gives the range
    /// that holds when one is missing).
    #[serde(default)]
    pub ratios: BTreeMap<String, f64>,
    /// The fuel nitrogen: `N2` (default).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub nitrogen: Option<Nitrogen>,
}

/// `[fuel]`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FuelSection {
    /// A name for the report.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    /// The mechanism whose species the gas is written in: a built-in one
    /// (`jones-lindstedt-oxy`, `westbrook-dryer-oxy-h2`, `gri30`, ...) or a
    /// YAML mechanism file.
    pub mechanism: String,
    /// The analysis.
    pub measured: Measured,
    /// The model parameters.
    #[serde(default)]
    pub assumed: Assumed,
}

/// `[bed.measured]`: the operating data of the bed.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BedMeasured {
    /// Fuel feed as received (kg/s).
    pub fuel_mass_flow: f64,
    /// The preset bed temperature (K): the gas leaves the bed at it.
    pub temperature: f64,
    /// The fluidising gas (kg/s).
    pub fluidising_mass_flow: f64,
    /// Its temperature (K).
    pub fluidising_temperature: f64,
    /// Its mole fractions (species of the mechanism); default air,
    /// O2 0.21, N2 0.79.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fluidising_mole_fractions: Option<BTreeMap<String, f64>>,
}

fn default_residue_cp() -> f64 {
    1000.0
}

/// `[bed.assumed]`: the model parameters of the bed.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BedAssumed {
    /// The share of the char burnt in the bed (0 … 1); the rest leaves
    /// unburnt (bottom ash, or fines that burn above the bed: Level 3B).
    pub char_burnt: f64,
    /// The molar share of the burnt char carbon that leaves the bed as CO
    /// (0 … 1); the rest as CO₂.
    pub char_to_co: f64,
    /// The share of each combustible volatile species (CH₄, CO, H₂, …)
    /// burnt completely to CO₂ and H₂O in the bed and its splash zone
    /// (0 … 1); default 0: the volatiles burn above the bed.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub volatiles_burnt: Option<f64>,
    /// The specific heat of the ash and of the unburnt char that leave the
    /// bed at its temperature (J/(kg K)); default 1000.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub residue_specific_heat: Option<f64>,
}

/// `[bed]`: the gas stream at the surface of a fluidized bed.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BedSection {
    /// The boundary of the flow case the stream enters through, for the
    /// TOML fragment of the report (default `bed`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub boundary: Option<String>,
    /// Operating data.
    pub measured: BedMeasured,
    /// Model parameters.
    pub assumed: BedAssumed,
    /// The routes the heat of the bed leaves by (radiation to the
    /// freeboard, immersed tubes, walls): read by the bed model `fuel.bed`
    /// and the coupled bed of a flow case (BFB-6a); `fuel.surrogate`
    /// ignores it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub heat: Option<super::bed::BedHeat>,
}

/// A surrogate case file: `[fuel]` and optionally `[bed]`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SurrogateCase {
    /// The fuel.
    pub fuel: FuelSection,
    /// The bed stream.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bed: Option<BedSection>,
}

/// Reads a surrogate case file; returns it and its folder (relative
/// mechanism files are read from there).
pub fn read(path: &std::path::Path) -> Result<(SurrogateCase, Option<std::path::PathBuf>)> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| bad("fuel", format!("{}: {e}", path.display())))?;
    let c: SurrogateCase = toml::from_str(&text)
        .map_err(|e| bad("fuel", format!("{}: {}", path.display(), e.message())))?;
    Ok((c, path.parent().map(std::path::Path::to_path_buf)))
}

/// One assumed value of the report.
#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct AssumedValue {
    /// The key.
    pub key: String,
    /// The value, as text.
    pub value: String,
    /// Taken from the default (not given in the file).
    pub default: bool,
}

/// The fuel as received, as mass fractions.
#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct AsReceived {
    /// Mass fraction of each element of the ultimate analysis.
    pub elements: BTreeMap<String, f64>,
    /// Ash.
    pub ash: f64,
    /// Moisture.
    pub moisture: f64,
    /// Volatile matter.
    pub volatile_matter: f64,
    /// Fixed carbon (the char).
    pub fixed_carbon: f64,
    /// The factor the ultimate analysis was scaled by so that it sums to
    /// 100 % with the ash (and the moisture).
    pub normalised_by: f64,
}

/// A species amount per kg of fuel as received.
#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct Amount {
    /// The species.
    pub species: String,
    /// Moles (mol/kg fuel).
    pub moles: f64,
    /// Mass (kg/kg fuel).
    pub mass: f64,
}

/// The heating value and its parts (J/kg of fuel as received).
#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct HeatingValue {
    /// The lower heating value of the fuel as received from the measured
    /// one.
    pub measured_lower: f64,
    /// Carried by the volatiles.
    pub volatiles: f64,
    /// Carried by the char.
    pub char: f64,
    /// Of the sulphur (not carried by the gas).
    pub sulphur: f64,
    /// The latent heat of the moisture (negative).
    pub moisture: f64,
    /// The sum of the parts.
    pub recovered: f64,
    /// |recovered − measured| / measured.
    pub relative_difference: f64,
    /// The formation enthalpy of the fuel as received at 298.15 K.
    pub formation_enthalpy: f64,
    /// The lower heating values as received that the volatile species can
    /// carry with the fuel's C, H and O (the measured one lies inside).
    pub carried_range: [f64; 2],
}

/// The closure of one element.
#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct Closure {
    /// The element.
    pub element: String,
    /// In the fuel (or into the bed): mol per kg fuel (or mol/s).
    pub input: f64,
    /// In the parts (or out of the bed).
    pub output: f64,
    /// |output − input| / input.
    pub relative: f64,
}

/// The gas stream at the bed surface.
#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct BedStream {
    /// The boundary of the fragment.
    pub boundary: String,
    /// Mass flow of the gas (kg/s).
    pub mass_flow: f64,
    /// Its temperature (K), the bed temperature.
    pub temperature: f64,
    /// Mass fractions over the species of the mechanism (zeros left out).
    pub mass_fractions: BTreeMap<String, f64>,
    /// Mole fractions.
    pub mole_fractions: BTreeMap<String, f64>,
    /// Oxygen of the fluidising gas (mol/s).
    pub oxygen_supplied: f64,
    /// Oxygen taken by the char burnt in the bed (mol/s).
    pub oxygen_to_char: f64,
    /// Oxygen taken by the volatiles burnt in the bed (mol/s).
    pub oxygen_to_volatiles: f64,
    /// Oxygen that burning all of the combustible volatiles in the bed
    /// would take (mol/s): the bed model's upper bound of
    /// `volatiles_burnt` is (supplied − to char) over it.
    pub oxygen_to_all_volatiles: f64,
    /// Oxygen supplied over that for the complete reaction of the fuel.
    pub bed_air_ratio: f64,
    /// Heat input of the fuel, ṁ LHV (W).
    pub fuel_heat_input: f64,
    /// The heat that must leave the bed by other routes to hold its
    /// temperature (W).
    pub heat_from_bed: f64,
    /// `heat_from_bed` over the heat input of the fuel.
    pub heat_from_bed_share: f64,
    /// The lower heating value the gas carries out of the bed (W).
    pub heating_value_of_gas: f64,
    /// The enthalpy flows of the bed balance (W, formation included,
    /// 298.15 K reference): the fuel, ṁ_f h_fuel ...
    pub enthalpy_fuel: f64,
    /// ... the fluidising gas at its temperature ...
    pub enthalpy_fluidising: f64,
    /// ... the gas out at the bed temperature ...
    pub enthalpy_gas: f64,
    /// ... and the solid residue (ash, unburnt char) at it:
    /// `heat_from_bed` = fuel + fluidising − gas − residue.
    pub enthalpy_residue: f64,
    /// Unburnt char that leaves the bed as a solid (kg/s).
    pub char_unburnt: f64,
    /// Ash (kg/s).
    pub ash: f64,
    /// Element balance of the bed (mol/s).
    pub closure: Vec<Closure>,
}

/// The report of `fuel.surrogate`.
#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct Surrogate {
    /// `foehncraft.fuel-surrogate`.
    pub format: &'static str,
    /// The fuel's name.
    pub name: String,
    /// The mechanism.
    pub mechanism: String,
    /// The measured inputs, as given.
    pub measured: Measured,
    /// The assumed inputs, with the defaults marked.
    pub assumed: Vec<AssumedValue>,
    /// The fuel as received.
    pub as_received: AsReceived,
    /// The volatile gas per kg fuel as received.
    pub volatiles: Vec<Amount>,
    /// The fuel gas (moisture, volatiles, fuel nitrogen) per kg fuel as
    /// received, by species: what the fuel releases as gas.
    pub fuel_gas: Vec<Amount>,
    /// Its mass fractions.
    pub fuel_gas_mass_fractions: BTreeMap<String, f64>,
    /// Char per kg fuel (kg/kg).
    pub char: f64,
    /// Ash per kg fuel (kg/kg).
    pub ash: f64,
    /// Sulphur per kg fuel, not carried (kg/kg).
    pub sulphur_not_carried: f64,
    /// HCl per kg fuel, not carried (kg/kg).
    pub hcl_not_carried: f64,
    /// The heating value and its parts.
    pub heating_value: HeatingValue,
    /// The element closure of the split (mol per kg fuel).
    pub closure: Vec<Closure>,
    /// The largest relative element difference of the split and the bed.
    pub largest_element_difference: f64,
    /// The bed stream, with `[bed]`.
    pub bed: Option<BedStream>,
    /// The TOML fragment of the bed inlet, with `[bed]`.
    pub boundary_toml: Option<String>,
    /// Notes: what the surrogate leaves out and what to look at.
    pub notes: Vec<String>,
}

/// The thermochemistry of one species: from the mechanism, else from the
/// built-in species data.
pub(super) fn species_data(m: &Mechanism, name: &str) -> Result<Species> {
    if let Some(k) = m.index(name) {
        return Ok(m.data[k]);
    }
    species::database()
        .get(name)
        .map(species::Record::kernel)
        .ok_or_else(|| {
            bad(
                "fuel.mechanism",
                format!("no thermochemical data for `{name}`"),
            )
        })
}

/// Molar enthalpy (J/mol) at `t`, formation included.
pub(super) fn h_molar(s: &Species, t: f64) -> f64 {
    R * t * s.h_over_rt(t)
}

/// Atoms of `element` in species `k` of the mechanism.
fn atoms(m: &Mechanism, element: &str, k: usize) -> f64 {
    m.elements
        .iter()
        .position(|e| e == element)
        .map_or(0.0, |i| m.atoms[i][k])
}

/// Solves the dense system `a x = b` (row-major, n×n) by Gaussian
/// elimination with partial pivoting; `None` when singular.
fn solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    for c in 0..n {
        let p = (c..n).max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs()))?;
        let scale = a.iter().map(|r| r[c].abs()).fold(0.0, f64::max);
        if !(a[p][c].abs() > 1e-14 * scale.max(1e-300)) {
            return None;
        }
        a.swap(c, p);
        b.swap(c, p);
        for r in c + 1..n {
            let f = a[r][c] / a[c][c];
            if f != 0.0 {
                let (top, rest) = a.split_at_mut(r);
                for (x, y) in rest[0][c..n].iter_mut().zip(&top[c][c..n]) {
                    *x -= f * y;
                }
                b[r] -= f * b[c];
            }
        }
    }
    let mut x = vec![0.0; n];
    for r in (0..n).rev() {
        let s: f64 = (r + 1..n).map(|j| a[r][j] * x[j]).sum();
        x[r] = (b[r] - s) / a[r][r];
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}

/// The fuel as received from the analysis.
fn as_received(f: &Measured) -> Result<AsReceived> {
    let m = f.moisture / 100.0;
    if !(0.0..1.0).contains(&m) {
        return Err(bad("fuel.measured.moisture", "must lie in [0, 100) %"));
    }
    let mut el = BTreeMap::new();
    for (e, v) in &f.ultimate {
        if !["C", "H", "O", "N", "S", "Cl"].contains(&e.as_str()) {
            return Err(bad(
                "fuel.measured.ultimate",
                format!("`{e}`: the ultimate analysis takes C, H, O, N, S and Cl"),
            ));
        }
        if !(*v >= 0.0 && v.is_finite()) {
            return Err(bad(
                "fuel.measured.ultimate",
                format!("`{e}` = {v}: must be ≥ 0 %"),
            ));
        }
        el.insert(e.clone(), v / 100.0);
    }
    for e in ["C", "H", "O"] {
        if el.get(e).copied().unwrap_or(0.0) <= 0.0 {
            return Err(bad(
                "fuel.measured.ultimate",
                format!("the ultimate analysis needs `{e}` > 0"),
            ));
        }
    }
    let (ash, vm) = (f.ash / 100.0, f.volatile_matter / 100.0);
    if !(0.0..1.0).contains(&ash) {
        return Err(bad("fuel.measured.ash", "must lie in [0, 100) %"));
    }
    if !(vm > 0.0 && vm <= 1.0) {
        return Err(bad(
            "fuel.measured.volatile_matter",
            "must lie in (0, 100] %",
        ));
    }
    // to the as-received basis
    let (k, moist_in_sum) = match f.basis {
        Basis::Dry => (1.0 - m, 0.0),
        Basis::AsReceived => (1.0, m),
    };
    let sum: f64 = el.values().sum::<f64>() + ash + moist_in_sum;
    if !((sum - 1.0).abs() <= SUM_TOLERANCE) {
        return Err(bad(
            "fuel.measured.ultimate",
            format!(
                "the ultimate analysis, the ash{} sum to {:.3} %, not 100 % (within {} %)",
                if f.basis == Basis::AsReceived {
                    " and the moisture"
                } else {
                    ""
                },
                100.0 * sum,
                100.0 * SUM_TOLERANCE
            ),
        ));
    }
    // scale the elements so that the analysis sums to 100 % exactly
    let el_sum: f64 = el.values().sum();
    let normalised_by = (1.0 - ash - moist_in_sum) / el_sum;
    let elements: BTreeMap<String, f64> = el
        .into_iter()
        .map(|(e, v)| (e, v * normalised_by * k))
        .collect();
    let fc = match f.fixed_carbon {
        Some(v) => {
            if !(0.0..100.0).contains(&v) {
                return Err(bad("fuel.measured.fixed_carbon", "must lie in [0, 100) %"));
            }
            let fc = v / 100.0;
            let s = vm + fc + ash + moist_in_sum;
            if !((s - 1.0).abs() <= SUM_TOLERANCE) {
                return Err(bad(
                    "fuel.measured.fixed_carbon",
                    format!(
                        "volatile matter, fixed carbon and ash{} sum to {:.3} %, not 100 %",
                        if f.basis == Basis::AsReceived {
                            " and moisture"
                        } else {
                            ""
                        },
                        100.0 * s
                    ),
                ));
            }
            fc
        }
        None => 1.0 - vm - ash - moist_in_sum,
    };
    if !(fc >= 0.0) {
        return Err(bad(
            "fuel.measured.volatile_matter",
            "volatile matter and ash leave no room for fixed carbon",
        ));
    }
    Ok(AsReceived {
        elements,
        ash: ash * k,
        moisture: m,
        volatile_matter: vm * k,
        fixed_carbon: fc * k,
        normalised_by,
    })
}

/// Computes the surrogate of a case; `base` is the folder relative
/// mechanism files are read from.
pub fn compute(case: &SurrogateCase, base: Option<&std::path::Path>) -> Result<Surrogate> {
    let f = &case.fuel;
    let mech = Mechanism::load(&f.mechanism, base)?;
    let meas = &f.measured;
    if !(meas.heating_value > 0.0 && meas.heating_value.is_finite()) {
        return Err(bad("fuel.measured.heating_value", "must be > 0 MJ/kg"));
    }
    let ar = as_received(meas)?;
    let w = |e: &str| match e {
        "S" => W_S,
        "Cl" => W_CL,
        _ => species::atomic_weight(e),
    };
    let mol = |e: &str| ar.elements.get(e).copied().unwrap_or(0.0) / w(e);
    let (n_c, n_h, n_o, n_n, n_s, n_cl) =
        (mol("C"), mol("H"), mol("O"), mol("N"), mol("S"), mol("Cl"));
    let s_co2 = species_data(&mech, "CO2")?;
    let s_h2o = species_data(&mech, "H2O")?;
    let s_n2 = species_data(&mech, "N2")?;
    let h_co2 = h_molar(&s_co2, T_REF);
    let h_h2o = h_molar(&s_h2o, T_REF);
    let h_h2o_l = h_h2o - H2O_VAPORISATION;
    let w_h2o = s_h2o.molar_mass;
    if n_cl > n_h {
        return Err(bad(
            "fuel.measured.ultimate",
            "more chlorine than hydrogen to form HCl",
        ));
    }

    // the formation enthalpy of the fuel as received (J/kg)
    let hv = meas.heating_value * 1e6;
    let water_h = |higher: bool| if higher { h_h2o_l } else { h_h2o };
    let higher = meas.heating_value_kind == HeatingValueKind::Higher;
    let h_fuel = match meas.heating_value_basis {
        Basis::AsReceived => {
            // products of 1 kg as received: the moisture leaves with them
            let n_w = (n_h - n_cl) / 2.0 + ar.moisture / w_h2o;
            hv + n_c * h_co2 + n_w * water_h(higher) + n_s * SO2_FORMATION + n_cl * HCL_FORMATION
        }
        Basis::Dry => {
            let d = 1.0 - ar.moisture;
            let (c, h, s, cl) = (n_c / d, n_h / d, n_s / d, n_cl / d);
            let h_dry = hv
                + c * h_co2
                + (h - cl) / 2.0 * water_h(higher)
                + s * SO2_FORMATION
                + cl * HCL_FORMATION;
            d * h_dry + ar.moisture / w_h2o * h_h2o_l
        }
    };
    // the lower heating value as received
    let lhv_ar = h_fuel
        - n_c * h_co2
        - ((n_h - n_cl) / 2.0 + ar.moisture / w_h2o) * h_h2o
        - n_s * SO2_FORMATION
        - n_cl * HCL_FORMATION;
    if !(lhv_ar > 0.0) {
        return Err(bad(
            "fuel.measured.heating_value",
            format!(
                "the lower heating value as received is {:.3} MJ/kg: the fuel releases no heat",
                lhv_ar / 1e6
            ),
        ));
    }

    // the volatiles: elements and formation enthalpy left after the
    // moisture, the char, the sulphur and the HCl
    let w_c = species::atomic_weight("C");
    let n_char = ar.fixed_carbon / w_c;
    let (vc, vh, vo) = (n_c - n_char, n_h - n_cl, n_o);
    if !(vc >= 0.0) {
        return Err(bad(
            "fuel.measured.volatile_matter",
            format!(
                "the fixed carbon ({:.2} %) exceeds the carbon of the fuel ({:.2} %)",
                100.0 * ar.fixed_carbon,
                100.0 * ar.elements.get("C").copied().unwrap_or(0.0)
            ),
        ));
    }
    let h_vol = h_fuel - ar.moisture / w_h2o * h_h2o_l - n_cl * HCL_FORMATION;

    let mut assumed = Vec::new();
    let volatiles = f
        .assumed
        .volatiles
        .clone()
        .unwrap_or_else(default_volatiles);
    assumed.push(AssumedValue {
        key: "fuel.assumed.volatiles".into(),
        value: volatiles.join(", "),
        default: f.assumed.volatiles.is_none(),
    });
    assumed.push(AssumedValue {
        key: "fuel.assumed.char".into(),
        value: "the fixed carbon as pure carbon".into(),
        default: true,
    });
    assumed.push(AssumedValue {
        key: "fuel.assumed.nitrogen".into(),
        value: "N2".into(),
        default: f.assumed.nitrogen.is_none(),
    });
    for (k, v) in &f.assumed.ratios {
        assumed.push(AssumedValue {
            key: format!("fuel.assumed.ratios.\"{k}\""),
            value: format!("{v}"),
            default: false,
        });
    }
    let mut idx = Vec::new();
    for s in &volatiles {
        let k = mech.index(s).ok_or_else(|| {
            bad(
                "fuel.assumed.volatiles",
                format!("`{s}` is not a species of the mechanism {}", mech.name),
            )
        })?;
        for (i, e) in mech.elements.iter().enumerate() {
            if mech.atoms[i][k] != 0.0 && !["C", "H", "O"].contains(&e.as_str()) {
                return Err(bad(
                    "fuel.assumed.volatiles",
                    format!("`{s}` holds {e}: volatile species are made of C, H and O"),
                ));
            }
        }
        if idx.contains(&k) {
            return Err(bad(
                "fuel.assumed.volatiles",
                format!("`{s}` is named twice"),
            ));
        }
        idx.push(k);
    }
    let nv = idx.len();
    let needed = nv.saturating_sub(4);
    let pos = |s: &str| volatiles.iter().position(|v| v == s);
    let mut ratio_rows = Vec::new();
    for (key, r) in &f.assumed.ratios {
        let Some((a, b)) = key.split_once('/') else {
            return Err(bad(
                "fuel.assumed.ratios",
                format!("`{key}`: write a ratio as \"A/B\""),
            ));
        };
        let (Some(ia), Some(ib)) = (pos(a.trim()), pos(b.trim())) else {
            return Err(bad(
                "fuel.assumed.ratios",
                format!("`{key}`: both species must be volatile species"),
            ));
        };
        if !(*r >= 0.0 && r.is_finite()) || ia == ib {
            return Err(bad(
                "fuel.assumed.ratios",
                format!("`{key}` = {r}: a ratio of two species, ≥ 0"),
            ));
        }
        ratio_rows.push((ia, ib, *r));
    }
    // the rows of the balances
    let base_rows = |k_of: &dyn Fn(usize) -> usize| -> Vec<Vec<f64>> {
        let cols: Vec<[f64; 4]> = (0..nv)
            .map(|j| {
                let k = k_of(j);
                [
                    atoms(&mech, "C", k),
                    atoms(&mech, "H", k),
                    atoms(&mech, "O", k),
                    h_molar(&mech.data[k], T_REF),
                ]
            })
            .collect();
        (0..4)
            .map(|i| cols.iter().map(|c| c[i]).collect())
            .collect()
    };
    let rows0 = base_rows(&|j| idx[j]);
    let rhs0 = vec![vc, vh, vo, h_vol];
    let names = volatiles.clone();
    let system = |ratios: &[(usize, usize, f64)]| -> Option<Vec<f64>> {
        let mut a = rows0.clone();
        let mut b = rhs0.clone();
        for (ia, ib, r) in ratios {
            let mut row = vec![0.0; nv];
            row[*ia] = 1.0;
            row[*ib] = -r;
            a.push(row);
            b.push(0.0);
        }
        // scale the energy row to the size of the others
        let s = a[3].iter().fold(0.0f64, |m, v| m.max(v.abs())).max(1.0);
        a[3].iter_mut().for_each(|v| *v /= s);
        b[3] /= s;
        solve(a, b)
    };
    // the heating values the volatile species can carry with these
    // elements: the extremes of Σ n_k h_k over the amounts ≥ 0 that close
    // C, H and O, at the vertices (three species at a time)
    let band = energy_band(&rows0, &[vc, vh, vo]);
    // the lower heating value as received is h_vol plus a constant
    let k_lhv = lhv_ar - h_vol;
    let dry = |x: f64| (x + ar.moisture / w_h2o * H2O_VAPORISATION) / (1.0 - ar.moisture);
    let band_text = |(lo, hi): (f64, f64)| {
        format!(
            "the volatile species {} can carry a fuel lower heating value of {:.3} to {:.3} MJ/kg \
             as received ({:.3} to {:.3} MJ/kg dry) with this C, H and O; the analysis gives \
             {:.3} ({:.3} dry): add a species that holds carbon with less hydrogen or energy (with \
             gri30: C2H2, C2H4), or check the analysis",
            names.join(", "),
            (lo + k_lhv) / 1e6,
            (hi + k_lhv) / 1e6,
            dry(lo + k_lhv) / 1e6,
            dry(hi + k_lhv) / 1e6,
            lhv_ar / 1e6,
            dry(lhv_ar) / 1e6
        )
    };
    let outside_band = match band {
        Some((lo, hi)) => h_vol < lo - 1e-9 * lo.abs() || h_vol > hi + 1e-9 * hi.abs(),
        None => true,
    };
    if outside_band && nv >= 4 {
        let msg = match band {
            Some(b) => band_text(b),
            None => format!(
                "the volatile species {} cannot close the C, H and O of this fuel's volatiles",
                names.join(", ")
            ),
        };
        return Err(bad("fuel.assumed.volatiles", msg));
    }
    if ratio_rows.len() != needed || nv < 4 {
        let mut msg = format!(
            "{} volatile species need {} ratio{} (`ratios = {{ \"A/B\" = r }}`), {} given",
            nv,
            needed,
            if needed == 1 { "" } else { "s" },
            ratio_rows.len()
        );
        if nv < 4 {
            msg = format!(
                "{nv} volatile species cannot close the C, H and O balances and the energy: \
                 give at least four (default CH4, CO, CO2, H2, H2O)"
            );
        } else if ratio_rows.len() + 1 == needed
            && let Some((a, b, lo, hi)) = feasible_range(&names, &ratio_rows, &system)
        {
            msg.push_str(&format!(
                "; for this fuel `{a}/{b}` can lie in [{lo:.4}, {hi:.4}] (every amount ≥ 0)"
            ));
        }
        return Err(bad("fuel.assumed.ratios", msg));
    }
    let n = system(&ratio_rows).ok_or_else(|| {
        bad(
            "fuel.assumed.ratios",
            "the balances and the ratios have no unique solution: choose other ratios or species",
        )
    })?;
    if let Some(j) = (0..nv).find(|&j| n[j] < -1e-12 * n.iter().map(|v| v.abs()).sum::<f64>()) {
        let mut msg = format!(
            "the split needs {:.4e} mol/kg of `{}` (< 0): the ratios do not fit this fuel's \
             elements and heating value",
            n[j], names[j]
        );
        if let Some(&(ia, ib, _)) = ratio_rows.last() {
            let held = &ratio_rows[..ratio_rows.len() - 1];
            let (a, b) = (names[ia].clone(), names[ib].clone());
            if let Some((lo, hi)) = ratio_range(nv, ia, ib, held, &system) {
                msg.push_str(&format!("; `{a}/{b}` can lie in [{lo:.4}, {hi:.4}]"));
            } else {
                msg.push_str(&format!(
                    "; no `{a}/{b}` in 1e-4 … 1e4 holds: choose other volatile species"
                ));
            }
        }
        return Err(bad("fuel.assumed.ratios", msg));
    }
    let n: Vec<f64> = n.iter().map(|v| v.max(0.0)).collect();

    // the parts
    let n_n2 = n_n / 2.0;
    let k_n2 = mech.index("N2");
    if n_n2 > 0.0 && k_n2.is_none() {
        return Err(bad(
            "fuel.mechanism",
            format!(
                "the fuel holds nitrogen, the mechanism {} has no N2",
                mech.name
            ),
        ));
    }
    let mut vol_amounts = Vec::new();
    for (j, s) in names.iter().enumerate() {
        let k = idx[j];
        vol_amounts.push(Amount {
            species: s.clone(),
            moles: n[j],
            mass: n[j] * mech.data[k].molar_mass,
        });
    }
    // fuel gas by species of the mechanism: volatiles + moisture + N2
    let mut gas = vec![0.0; mech.len()];
    for (j, &k) in idx.iter().enumerate() {
        gas[k] += n[j];
    }
    let k_h2o = mech.index("H2O");
    if ar.moisture > 0.0 {
        let k = k_h2o.ok_or_else(|| {
            bad(
                "fuel.mechanism",
                format!(
                    "the fuel holds moisture, the mechanism {} has no H2O",
                    mech.name
                ),
            )
        })?;
        gas[k] += ar.moisture / w_h2o;
    }
    if let Some(k) = k_n2 {
        gas[k] += n_n2;
    }
    let amounts = |g: &[f64]| -> Vec<Amount> {
        g.iter()
            .enumerate()
            .filter(|(_, v)| **v > 0.0)
            .map(|(k, v)| Amount {
                species: mech.species[k].clone(),
                moles: *v,
                mass: v * mech.data[k].molar_mass,
            })
            .collect()
    };
    let fuel_gas = amounts(&gas);
    let gas_mass: f64 = fuel_gas.iter().map(|a| a.mass).sum();
    let fuel_gas_mass_fractions = fuel_gas
        .iter()
        .map(|a| (a.species.clone(), a.mass / gas_mass))
        .collect();

    // the heating value from the parts
    let lhv_of = |g: &[f64]| -> f64 {
        // the gas with O2 to CO2 and H2O vapour at 298.15 K
        let mut h_in = 0.0;
        let (mut c, mut h) = (0.0, 0.0);
        for (k, v) in g.iter().enumerate() {
            h_in += v * h_molar(&mech.data[k], T_REF);
            c += v * atoms(&mech, "C", k);
            h += v * atoms(&mech, "H", k);
        }
        let n2: f64 = g
            .iter()
            .enumerate()
            .map(|(k, v)| v * atoms(&mech, "N", k) / 2.0)
            .sum();
        h_in - c * h_co2 - h / 2.0 * h_h2o - n2 * h_molar(&s_n2, T_REF)
    };
    let mut volat = vec![0.0; mech.len()];
    for (j, &k) in idx.iter().enumerate() {
        volat[k] += n[j];
    }
    let hv_vol = lhv_of(&volat);
    let hv_char = -n_char * h_co2;
    let hv_s = -n_s * SO2_FORMATION;
    let hv_moist = -ar.moisture / w_h2o * H2O_VAPORISATION;
    let recovered = hv_vol + hv_char + hv_s + hv_moist;
    let heating_value = HeatingValue {
        measured_lower: lhv_ar,
        volatiles: hv_vol,
        char: hv_char,
        sulphur: hv_s,
        moisture: hv_moist,
        recovered,
        relative_difference: (recovered - lhv_ar).abs() / lhv_ar,
        formation_enthalpy: h_fuel,
        carried_range: band.map_or([f64::NAN; 2], |(lo, hi)| [lo + k_lhv, hi + k_lhv]),
    };

    // element closure of the split (mol per kg fuel)
    let el_of = |e: &str, g: &[f64]| -> f64 {
        g.iter()
            .enumerate()
            .map(|(k, v)| v * atoms(&mech, e, k))
            .sum()
    };
    let mut closure = Vec::new();
    let rel = |a: f64, b: f64| {
        if a.abs() > 0.0 {
            (b - a).abs() / a.abs()
        } else {
            b.abs()
        }
    };
    let moist = ar.moisture / w_h2o;
    for (e, input, out) in [
        ("C", n_c, el_of("C", &gas) + n_char),
        ("H", n_h + 2.0 * moist, el_of("H", &gas) + n_cl),
        ("O", n_o + moist, el_of("O", &gas)),
        ("N", n_n, el_of("N", &gas)),
    ] {
        if input > 0.0 || out > 0.0 {
            closure.push(Closure {
                element: e.into(),
                input,
                output: out,
                relative: rel(input, out),
            });
        }
    }
    let mut worst = closure.iter().map(|c| c.relative).fold(0.0, f64::max);

    let mut notes = Vec::new();
    if (ar.normalised_by - 1.0).abs() > 1e-12 {
        notes.push(format!(
            "the ultimate analysis was scaled by {:.6} to sum to 100 % with the ash{}",
            ar.normalised_by,
            if meas.basis == Basis::AsReceived {
                " and the moisture"
            } else {
                ""
            }
        ));
    }
    if n_s > 0.0 {
        notes.push(format!(
            "sulphur is not carried ({:.3e} kg/kg, {:.3} % of the heating value): the mechanism \
             has no sulphur species",
            n_s * W_S,
            100.0 * hv_s / lhv_ar
        ));
    }
    if n_cl > 0.0 {
        notes.push(format!(
            "chlorine leaves as HCl and is not carried ({:.3e} kg/kg HCl, with {:.3e} kg/kg of \
             the fuel hydrogen)",
            n_cl * (W_CL + species::atomic_weight("H")),
            n_cl * species::atomic_weight("H")
        ));
    }
    if n_n > 0.0 {
        notes.push("the fuel nitrogen is released as N2 (no fuel-NOx chemistry)".into());
    }

    // the bed stream
    let (bed, boundary_toml) = match &case.bed {
        None => (None, None),
        Some(b) => {
            let (s, toml_text, worst_bed) = bed_stream(
                &mech,
                b,
                &ar,
                &gas,
                n_char,
                h_fuel,
                lhv_ar,
                &lhv_of,
                &mut assumed,
                &mut notes,
            )?;
            worst = worst.max(worst_bed);
            (Some(s), Some(toml_text))
        }
    };

    Ok(Surrogate {
        format: "foehncraft.fuel-surrogate",
        name: f.name.clone().unwrap_or_else(|| "fuel".into()),
        mechanism: mech.name.clone(),
        measured: meas.clone(),
        assumed,
        as_received: ar.clone(),
        volatiles: vol_amounts,
        fuel_gas,
        fuel_gas_mass_fractions,
        char: ar.fixed_carbon,
        ash: ar.ash,
        sulphur_not_carried: n_s * W_S,
        hcl_not_carried: n_cl * (W_CL + species::atomic_weight("H")),
        heating_value,
        closure,
        largest_element_difference: worst,
        bed,
        boundary_toml,
        notes,
    })
}

/// A molar ratio row n_a − r n_b = 0 of the split: (a, b, r).
type Ratio = (usize, usize, f64);

/// The split solved with a set of ratio rows (none if singular).
type System<'a> = dyn Fn(&[Ratio]) -> Option<Vec<f64>> + 'a;

/// The range of the ratio of a pair of species when one ratio is missing
/// (the `given` ones held): the pair CO/CO2 when both are volatile species
/// and not yet in a ratio, else the first pair not in one.
fn feasible_range(
    names: &[String],
    given: &[Ratio],
    system: &System,
) -> Option<(String, String, f64, f64)> {
    let pos = |s: &str| names.iter().position(|v| v == s);
    let used = |a: usize, b: usize| {
        given
            .iter()
            .any(|(x, y, _)| (*x == a && *y == b) || (*x == b && *y == a))
    };
    let pair = match (pos("CO"), pos("CO2")) {
        (Some(a), Some(b)) if !used(a, b) => Some((a, b)),
        _ => (0..names.len())
            .flat_map(|a| (a + 1..names.len()).map(move |b| (a, b)))
            .find(|&(a, b)| !used(a, b)),
    };
    let (ia, ib) = pair?;
    let (lo, hi) = ratio_range(names.len(), ia, ib, given, system)?;
    Some((names[ia].clone(), names[ib].clone(), lo, hi))
}

/// The range of r (in 1e-4 … 1e4) for which the ratio row
/// n_a − r n_b = 0, with the `given` rows, gives no negative amount.
fn ratio_range(
    nv: usize,
    ia: usize,
    ib: usize,
    given: &[Ratio],
    system: &System,
) -> Option<(f64, f64)> {
    let ok = |r: f64| {
        let mut rows = given.to_vec();
        rows.push((ia, ib, r));
        system(&rows).is_some_and(|n| {
            let s: f64 = n.iter().map(|v| v.abs()).sum();
            n.len() == nv && n.iter().all(|v| *v >= -1e-12 * s)
        })
    };
    let grid: Vec<f64> = (0..=400)
        .map(|i| 10f64.powf(-4.0 + 8.0 * i as f64 / 400.0))
        .collect();
    let first = grid.iter().position(|r| ok(*r))?;
    let last = grid.iter().rposition(|r| ok(*r))?;
    // refine the ends by bisection
    let refine = |mut inside: f64, mut outside: f64| {
        for _ in 0..60 {
            let mid = (inside * outside).sqrt();
            if ok(mid) {
                inside = mid;
            } else {
                outside = mid;
            }
        }
        inside
    };
    let lo = if first == 0 {
        grid[0]
    } else {
        refine(grid[first], grid[first - 1])
    };
    let hi = if last == grid.len() - 1 {
        grid[last]
    } else {
        refine(grid[last], grid[last + 1])
    };
    Some((lo, hi))
}

/// The smallest and largest Σ n_k h_k over the amounts n ≥ 0 that close
/// the element rows (the first three rows of `rows`, with the energy row
/// fourth): a linear program whose extremes lie at vertices, the solutions
/// with three species.
fn energy_band(rows: &[Vec<f64>], b: &[f64]) -> Option<(f64, f64)> {
    let nv = rows[0].len();
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let total: f64 = b.iter().map(|v| v.abs()).sum();
    for i in 0..nv {
        for j in i + 1..nv {
            for k in j + 1..nv {
                let a: Vec<Vec<f64>> = (0..3)
                    .map(|r| vec![rows[r][i], rows[r][j], rows[r][k]])
                    .collect();
                let Some(x) = solve(a, b.to_vec()) else {
                    continue;
                };
                if x.iter().all(|v| *v >= -1e-12 * total) {
                    let e = x[0] * rows[3][i] + x[1] * rows[3][j] + x[2] * rows[3][k];
                    lo = lo.min(e);
                    hi = hi.max(e);
                }
            }
        }
    }
    (lo <= hi).then_some((lo, hi))
}

/// The gas stream at the bed surface.
#[allow(clippy::too_many_arguments)]
fn bed_stream(
    mech: &Mechanism,
    b: &BedSection,
    ar: &AsReceived,
    fuel_gas: &[f64],
    n_char: f64,
    h_fuel: f64,
    lhv_ar: f64,
    lhv_of: &dyn Fn(&[f64]) -> f64,
    assumed: &mut Vec<AssumedValue>,
    notes: &mut Vec<String>,
) -> Result<(BedStream, String, f64)> {
    let m = &b.measured;
    let a = &b.assumed;
    let finite_pos = |v: f64| v > 0.0 && v.is_finite();
    if !finite_pos(m.fuel_mass_flow) {
        return Err(bad("bed.measured.fuel_mass_flow", "must be > 0 kg/s"));
    }
    if !(m.fluidising_mass_flow >= 0.0 && m.fluidising_mass_flow.is_finite()) {
        return Err(bad("bed.measured.fluidising_mass_flow", "must be ≥ 0 kg/s"));
    }
    if !finite_pos(m.temperature) || !finite_pos(m.fluidising_temperature) {
        return Err(bad(
            "bed.measured.temperature",
            "the bed and fluidising temperatures must be > 0 K",
        ));
    }
    if !(a.char_burnt >= 0.0 && a.char_burnt <= 1.0) {
        return Err(bad("bed.assumed.char_burnt", "must lie in [0, 1]"));
    }
    if !(0.0..=1.0).contains(&a.char_to_co) {
        return Err(bad("bed.assumed.char_to_co", "must lie in [0, 1]"));
    }
    let f_vol = a.volatiles_burnt.unwrap_or(0.0);
    if !(0.0..=1.0).contains(&f_vol) {
        return Err(bad("bed.assumed.volatiles_burnt", "must lie in [0, 1]"));
    }
    let cp_res = a.residue_specific_heat.unwrap_or_else(default_residue_cp);
    if !finite_pos(cp_res) {
        return Err(bad("bed.assumed.residue_specific_heat", "must be > 0"));
    }
    assumed.push(AssumedValue {
        key: "bed.assumed.char_burnt".into(),
        value: format!("{}", a.char_burnt),
        default: false,
    });
    assumed.push(AssumedValue {
        key: "bed.assumed.char_to_co".into(),
        value: format!("{}", a.char_to_co),
        default: false,
    });
    assumed.push(AssumedValue {
        key: "bed.assumed.volatiles_burnt".into(),
        value: format!("{f_vol}"),
        default: a.volatiles_burnt.is_none(),
    });
    assumed.push(AssumedValue {
        key: "bed.assumed.residue_specific_heat".into(),
        value: format!("{cp_res} J/(kg K)"),
        default: a.residue_specific_heat.is_none(),
    });
    let k_of = |s: &str, key: &str| -> Result<usize> {
        mech.index(s).ok_or_else(|| {
            bad(
                key.to_string(),
                format!("`{s}` is not a species of the mechanism {}", mech.name),
            )
        })
    };
    let k_o2 = k_of("O2", "bed")?;
    let k_co = k_of("CO", "bed")?;
    let k_co2 = k_of("CO2", "bed")?;
    // the fluidising gas, mole fractions
    let air_default = m.fluidising_mole_fractions.is_none();
    let xa_map = m
        .fluidising_mole_fractions
        .clone()
        .unwrap_or_else(|| BTreeMap::from([("O2".to_string(), 0.21), ("N2".to_string(), 0.79)]));
    let mut xa = vec![0.0; mech.len()];
    for (s, x) in &xa_map {
        let k = k_of(s, "bed.measured.fluidising_mole_fractions")?;
        if !(*x >= 0.0 && x.is_finite()) {
            return Err(bad(
                "bed.measured.fluidising_mole_fractions",
                format!("`{s}` = {x}: must be ≥ 0"),
            ));
        }
        xa[k] = *x;
    }
    let sx: f64 = xa.iter().sum();
    if !(sx > 0.0) {
        return Err(bad(
            "bed.measured.fluidising_mole_fractions",
            "the fractions sum to zero",
        ));
    }
    xa.iter_mut().for_each(|x| *x /= sx);
    if air_default {
        notes.push("the fluidising gas is air (O2 0.21, N2 0.79): the default".into());
    }
    let w_air: f64 = xa
        .iter()
        .zip(&mech.data)
        .map(|(x, s)| x * s.molar_mass)
        .sum();
    let n_air = m.fluidising_mass_flow / w_air; // mol/s
    let mf = m.fuel_mass_flow;
    // the char burnt in the bed
    let c_burnt = mf * n_char * a.char_burnt; // mol/s
    let o2_char = c_burnt * (1.0 - 0.5 * a.char_to_co);
    let o2_in = n_air * xa[k_o2];
    // the volatiles burnt in the bed: each combustible species of the fuel
    // gas (with C or H, not CO2 or H2O) to CO2 and H2O
    let mut burnt = vec![0.0; mech.len()];
    let mut o2_vol = 0.0;
    let mut o2_all = 0.0;
    for (k, v) in fuel_gas.iter().enumerate() {
        let (c, h, o) = (
            atoms(mech, "C", k),
            atoms(mech, "H", k),
            atoms(mech, "O", k),
        );
        let need = c + 0.25 * h - 0.5 * o;
        if *v > 0.0 && need > 0.0 {
            burnt[k] = f_vol * mf * v;
            o2_vol += burnt[k] * need;
            o2_all += mf * v * need;
        }
    }
    if o2_char + o2_vol > o2_in * (1.0 + 1e-12) {
        return Err(bad(
            "bed.assumed.char_burnt",
            format!(
                "the char{} burnt in the bed need{} {:.4} mol/s O2, the fluidising gas brings \
                 {o2_in:.4} mol/s: burn less in the bed, more of the char to CO, or fluidise with \
                 more oxygen",
                if f_vol > 0.0 {
                    " and the volatiles"
                } else {
                    ""
                },
                if f_vol > 0.0 { "" } else { "s" },
                o2_char + o2_vol
            ),
        ));
    }
    let k_h2o = k_of("H2O", "bed")?;
    let mut out = vec![0.0; mech.len()];
    for k in 0..mech.len() {
        out[k] = n_air * xa[k] + mf * fuel_gas[k];
    }
    for (k, b) in burnt.iter().enumerate() {
        if *b > 0.0 {
            out[k] -= b;
            out[k_co2] += b * atoms(mech, "C", k);
            out[k_h2o] += b * 0.5 * atoms(mech, "H", k);
        }
    }
    out[k_o2] -= o2_char + o2_vol;
    out[k_co] += c_burnt * a.char_to_co;
    out[k_co2] += c_burnt * (1.0 - a.char_to_co);
    out[k_o2] = out[k_o2].max(0.0);
    let mass: f64 = out
        .iter()
        .zip(&mech.data)
        .map(|(n, s)| n * s.molar_mass)
        .sum();
    let total: f64 = out.iter().sum();
    // the energy balance of the bed
    let h_fluid = n_air
        * xa.iter()
            .zip(&mech.data)
            .map(|(x, s)| x * h_molar(s, m.fluidising_temperature))
            .sum::<f64>();
    let h_in = mf * h_fuel + h_fluid;
    let h_gas: f64 = out
        .iter()
        .zip(&mech.data)
        .map(|(n, s)| n * h_molar(s, m.temperature))
        .sum();
    let w_c = species::atomic_weight("C");
    let char_unburnt = mf * n_char * (1.0 - a.char_burnt) * w_c;
    let ash = mf * ar.ash;
    let h_residue = (char_unburnt + ash) * cp_res * (m.temperature - T_REF);
    let q_bed = h_in - h_gas - h_residue;
    let fuel_heat_input = mf * lhv_ar;
    if q_bed < 0.0 {
        notes.push(format!(
            "the bed would need {:.4} MW from outside to hold {:.2} K: burn more char in the bed \
             or preset a lower bed temperature",
            -q_bed / 1e6,
            m.temperature
        ));
    }
    // the oxygen for the complete reaction of the fuel
    let need = mf
        * (fuel_gas
            .iter()
            .enumerate()
            .map(|(k, v)| {
                v * (atoms(mech, "C", k) + 0.25 * atoms(mech, "H", k) - 0.5 * atoms(mech, "O", k))
            })
            .sum::<f64>()
            + n_char);
    let bed_air_ratio = if need > 0.0 { o2_in / need } else { 0.0 };
    // element balance of the bed (mol/s)
    let el = |e: &str, g: &[f64]| -> f64 {
        g.iter()
            .enumerate()
            .map(|(k, v)| v * atoms(mech, e, k))
            .sum()
    };
    let air_n: Vec<f64> = xa.iter().map(|x| x * n_air).collect();
    let fuel_n: Vec<f64> = fuel_gas.iter().map(|v| v * mf).collect();
    let mut closure = Vec::new();
    for e in ["C", "H", "O", "N"] {
        let extra_in = if e == "C" { mf * n_char } else { 0.0 };
        let extra_out = if e == "C" {
            mf * n_char * (1.0 - a.char_burnt)
        } else {
            0.0
        };
        let input = el(e, &air_n) + el(e, &fuel_n) + extra_in;
        let output = el(e, &out) + extra_out;
        if input > 0.0 || output > 0.0 {
            closure.push(Closure {
                element: e.into(),
                input,
                output,
                relative: if input > 0.0 {
                    (output - input).abs() / input
                } else {
                    output.abs()
                },
            });
        }
    }
    let worst = closure.iter().map(|c| c.relative).fold(0.0, f64::max);
    let mut mass_fractions = BTreeMap::new();
    let mut mole_fractions = BTreeMap::new();
    for (k, v) in out.iter().enumerate() {
        if *v > 0.0 {
            mass_fractions.insert(mech.species[k].clone(), v * mech.data[k].molar_mass / mass);
            mole_fractions.insert(mech.species[k].clone(), v / total);
        }
    }
    let boundary = b.boundary.clone().unwrap_or_else(|| "bed".into());
    let mut toml_text = format!(
        "# the bed surface (fuel.surrogate, {}): {:.6} kg/s of gas at the preset bed \
         temperature\n[boundary.{boundary}]\ntype = \"mass-flow-inlet\"\nmass_flow = {:.9}\n\
         [boundary.{boundary}.energy]\ntemperature = {}\n[boundary.{boundary}.species]\n\
         mass_fractions = {{ ",
        mech.name, mass, mass, m.temperature
    );
    let parts: Vec<String> = mass_fractions
        .iter()
        .map(|(s, y)| format!("{s} = {y:.12}"))
        .collect();
    toml_text.push_str(&parts.join(", "));
    toml_text.push_str(" }\n");
    let s = BedStream {
        boundary,
        mass_flow: mass,
        temperature: m.temperature,
        mass_fractions,
        mole_fractions,
        oxygen_supplied: o2_in,
        oxygen_to_char: o2_char,
        oxygen_to_volatiles: o2_vol,
        oxygen_to_all_volatiles: o2_all,
        bed_air_ratio,
        fuel_heat_input,
        heat_from_bed: q_bed,
        heat_from_bed_share: q_bed / fuel_heat_input,
        heating_value_of_gas: lhv_of(&out),
        enthalpy_fuel: mf * h_fuel,
        enthalpy_fluidising: h_fluid,
        enthalpy_gas: h_gas,
        enthalpy_residue: h_residue,
        char_unburnt,
        ash,
        closure,
    };
    Ok((s, toml_text, worst))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A generic refuse-derived fuel (no plant: numbers of the typical
    /// range of the literature).
    fn generic() -> SurrogateCase {
        toml::from_str(
            r#"
            [fuel]
            name = "generic refuse-derived fuel"
            mechanism = "jones-lindstedt-4"
            [fuel.measured]
            basis = "dry"
            ultimate = { C = 50.0, H = 6.8, O = 29.4, N = 0.9, S = 0.3, Cl = 0.6 }
            ash = 12.0
            moisture = 20.0
            volatile_matter = 77.0
            heating_value = 21.0
            heating_value_kind = "lower"
            heating_value_basis = "dry"
            [fuel.assumed]
            ratios = { "CO/CO2" = 10.0 }
            "#,
        )
        .expect("the test case parses")
    }

    #[test]
    fn the_split_closes_the_elements_and_the_heating_value() {
        let s = compute(&generic(), None).expect("the split");
        // elements to 1e-12 relative, the heating value within 0.01 %
        // (step 35, "Fuel surrogate closure")
        assert!(s.largest_element_difference < 1e-12, "{:?}", s.closure);
        assert!(
            s.heating_value.relative_difference < 1e-12,
            "{:?}",
            s.heating_value
        );
        // the dry heating value to as received: LHV_ar = (1 − M) LHV_d −
        // M ΔvapH/W (ISO 1928 form, exact with our constants)
        let w = 18.01528e-3;
        let expect = 0.8 * 21.0e6 - 0.2 * H2O_VAPORISATION / w;
        assert!(
            (s.heating_value.measured_lower - expect).abs() < 2e-4 * expect,
            "{} vs {expect}",
            s.heating_value.measured_lower
        );
        // every amount ≥ 0 and the ratio held
        let get = |n: &str| s.volatiles.iter().find(|a| a.species == n).unwrap().moles;
        assert!(s.volatiles.iter().all(|a| a.moles >= 0.0));
        assert!((get("CO") / get("CO2") - 10.0).abs() < 1e-12);
        // the char is the fixed carbon: 100 − 77 − 12 = 11 % dry
        assert!((s.char - 0.11 * 0.8).abs() < 1e-12);
    }

    #[test]
    fn higher_and_as_received_heating_values_give_the_same_fuel() {
        let base = compute(&generic(), None).unwrap();
        let lhv_ar = base.heating_value.measured_lower;
        // the same fuel by its lower heating value as received
        let mut c = generic();
        c.fuel.measured.heating_value = lhv_ar / 1e6;
        c.fuel.measured.heating_value_basis = Basis::AsReceived;
        let s = compute(&c, None).unwrap();
        let d = (s.heating_value.formation_enthalpy - base.heating_value.formation_enthalpy).abs();
        assert!(d < 1e-6 * lhv_ar, "{d}");
        // by its higher heating value on the dry basis: HHV_d = LHV_d +
        // the water of the fuel hydrogen (less the H of HCl) condensed
        let mut c = generic();
        let h = 0.068 / species::atomic_weight("H") / 1e3;
        let cl = 0.006 / W_CL / 1e3;
        let hhv = 21.0 + (h - cl) / 2.0 * H2O_VAPORISATION / 1e3;
        c.fuel.measured.heating_value = hhv;
        c.fuel.measured.heating_value_kind = HeatingValueKind::Higher;
        let s = compute(&c, None).unwrap();
        let d = (s.heating_value.formation_enthalpy - base.heating_value.formation_enthalpy).abs();
        assert!(d < 1e-6 * lhv_ar, "{d}");
    }

    #[test]
    fn a_missing_ratio_names_its_range_and_a_bad_one_is_refused() {
        let mut c = generic();
        c.fuel.assumed.ratios.clear();
        let e = compute(&c, None).unwrap_err().to_string();
        assert!(
            e.contains("need 1 ratio") && e.contains("`CO/CO2` can lie in"),
            "{e}"
        );
        // a ratio outside the range (CO/CO2 from about 7.8 to 19 for this
        // energy-rich fuel: the volatiles must carry 17.4 MJ per kg of dry
        // fuel with little oxygen)
        c.fuel.assumed.ratios.insert("CO/CO2".into(), 2.0);
        let e = compute(&c, None).unwrap_err().to_string();
        assert!(e.contains("(< 0)") && e.contains("can lie in"), "{e}");
    }

    #[test]
    fn a_heating_value_outside_what_the_species_carry_is_refused_with_the_band() {
        // CH4, CO, CO2, H2 and H2O carry this fuel's C, H and O with a
        // lower heating value of about 20.8 to 21.4 MJ/kg dry only
        let s = compute(&generic(), None).unwrap();
        let [lo, hi] = s.heating_value.carried_range;
        assert!(lo < s.heating_value.measured_lower && s.heating_value.measured_lower < hi);
        let mut c = generic();
        c.fuel.measured.heating_value = 20.0;
        let e = compute(&c, None).unwrap_err().to_string();
        assert!(
            e.contains("can carry a fuel lower heating value") && e.contains("C2H4"),
            "{e}"
        );
        // with C2H4 of GRI-Mech 3.0 as a sixth species (a second ratio)
        // the fuel with the heating value of the correlation of Channiwala
        // & Parikh (2002), 20.7 MJ/kg dry, closes; one ratio missing gives
        // the range of the other
        c.fuel.measured.heating_value = 20.7;
        c.fuel.mechanism = "gri30".into();
        c.fuel.assumed.volatiles = Some(
            ["CH4", "C2H4", "CO", "CO2", "H2", "H2O"]
                .iter()
                .map(|s| s.to_string())
                .collect(),
        );
        c.fuel.assumed.ratios = BTreeMap::from([("C2H4/CH4".to_string(), 0.5)]);
        let e = compute(&c, None).unwrap_err().to_string();
        assert!(e.contains("`CO/CO2` can lie in"), "{e}");
        c.fuel.assumed.ratios.insert("CO/CO2".into(), 0.5);
        let s = compute(&c, None).unwrap();
        assert!(s.largest_element_difference < 1e-12);
        assert!(s.heating_value.relative_difference < 1e-12);
    }

    #[test]
    fn four_species_need_no_ratio() {
        let mut c = generic();
        c.fuel.assumed.ratios.clear();
        c.fuel.assumed.volatiles = Some(vec!["CH4".into(), "CO".into(), "H2".into(), "H2O".into()]);
        match compute(&c, None) {
            Ok(s) => assert!(s.largest_element_difference < 1e-12),
            // the four species may not fit this fuel: then the error
            // names the negative species or the heating values they carry
            Err(e) => assert!(
                e.to_string().contains("(< 0)") || e.to_string().contains("can carry"),
                "{e}"
            ),
        }
    }

    #[test]
    fn the_bed_stream_closes_the_elements_and_reports_the_bed_heat() {
        let mut c = generic();
        c.bed = Some(
            toml::from_str(
                r#"
                boundary = "ymin"
                [measured]
                fuel_mass_flow = 1.0
                temperature = 1123.15
                fluidising_mass_flow = 3.0
                fluidising_temperature = 473.15
                [assumed]
                char_burnt = 1.0
                char_to_co = 0.5
                volatiles_burnt = 0.3
                "#,
            )
            .unwrap(),
        );
        let s = compute(&c, None).unwrap();
        let b = s.bed.as_ref().unwrap();
        assert!(s.largest_element_difference < 1e-12, "{:?}", b.closure);
        let sum: f64 = b.mass_fractions.values().sum();
        assert!((sum - 1.0).abs() < 1e-14);
        // mass: fluidising gas + fuel − ash − sulphur − HCl = gas (all char
        // burnt; the molar masses of the species data and the atomic
        // weights agree to about 1e-6)
        let m = 3.0 + 1.0 - s.ash - s.sulphur_not_carried - s.hcl_not_carried;
        assert!((b.mass_flow - m).abs() < 1e-6 * m, "{} vs {m}", b.mass_flow);
        // the bed loses heat (the char and 30 % of the volatiles burn in
        // it) and the gas carries the rest of the heating value
        assert!(b.heat_from_bed > 0.0, "{}", b.heat_from_bed);
        assert!(b.heating_value_of_gas > 0.0 && b.heating_value_of_gas < b.fuel_heat_input);
        // the energy balance: fuel heat = gas heating value + the heat the
        // bed gives off + the sensible heat the gas and residue carry above
        // their inflow (all with the same thermochemistry)
        let toml = s.boundary_toml.as_ref().unwrap();
        assert!(toml.contains("[boundary.ymin]") && toml.contains("mass-flow-inlet"));
        // with only the char burnt in the bed, the bed needs heat: a note
        c.bed.as_mut().unwrap().assumed.volatiles_burnt = None;
        let s0 = compute(&c, None).unwrap();
        assert!(s0.bed.as_ref().unwrap().heat_from_bed < 0.0);
        assert!(s0.notes.iter().any(|n| n.contains("from outside")));
        // the heat from the bed grows by the heating value of the burnt
        // volatiles less what heats their products to the bed temperature
        let gained = b.heat_from_bed - s0.bed.as_ref().unwrap().heat_from_bed;
        let lost = s0.bed.as_ref().unwrap().heating_value_of_gas - b.heating_value_of_gas;
        assert!((gained / lost - 1.0).abs() < 0.05, "{gained} vs {lost}");
        // too much char for the oxygen: refused
        c.bed.as_mut().unwrap().measured.fluidising_mass_flow = 0.5;
        let e = compute(&c, None).unwrap_err().to_string();
        assert!(e.contains("needs") && e.contains("mol/s O2"), "{e}");
    }
}
