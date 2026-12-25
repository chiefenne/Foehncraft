//! Species transport of an ideal-gas mixture (steam furnace stage SF1).
//!
//! N species with mass fractions Y_i: N − 1 of them are transported on
//! the generic scalar equation of D116 with the density of the flow,
//!
//! ρ ∂Y_i/∂t + ∇·(ṁ Y_i) − Y_i ∇·ṁ = ∇·((ρ D_i + μ_t/Sc_t) ∇Y_i),
//!
//! and the last one, the *closure species* (in air N₂), is Y_N = 1 − Σ Y_i,
//! so Σ Y = 1 holds in every cell to round-off. The face diffusivity is
//! ρ D_i = μ/Sc_i (`diffusion = "schmidt"`) or λ/(c_p Le_i)
//! (`diffusion = "lewis"`); the turbulent part is μ_t/Sc_t. The diffusion
//! flux of the closure species is minus the sum of the others, so the mass
//! of the mixture is conserved. Convection is bounded by the vertex
//! limiter (MLP, D237) by default; the mass fractions are never clipped
//! after a solve.
//!
//! With `[energy] density = "variable"` the density follows the mixture,
//! ρ = p₀ M/(R T) with 1/M = Σ Y_i/M_i (stage 7c), and with
//! `properties = "mixture"` (the default) the energy equation and the flow
//! take the mixture's c_p = Σ Y_i c_p,i (NASA-7), λ (Mathur et al. 1967)
//! and μ (Wilke 1950) from kinetic theory
//! ([`foehncraft_kernels::species`]). The species data are those of
//! GRI-Mech 3.0 (53 species).
//!
//! The ledger (D119) gets one account per species and one per chemical
//! element: per boundary the convected and the diffusive mass flow, and
//! the continuity defect −Σ Y_P (∇·ṁ)_P V_P that the non-conservative form
//! carries, so that each account closes to the solver tolerance.
//!
//! Case file:
//!
//! ```toml
//! [species]
//! names = ["CH4", "O2", "N2"]        # the last one is the closure species
//! initial = { mole_fractions = { O2 = 0.21, N2 = 0.79 } }
//! diffusion = "schmidt"             # or "lewis"
//! schmidt = 0.7                     # or one per species: { CH4 = 0.71 }
//! turbulent_schmidt = 0.7
//!
//! [boundary.fuel.species]
//! mole_fractions = { CH4 = 1.0 }
//! ```

use crate::diag::{self, Diagnostic};
use crate::expr::Scalar;
use crate::scalar::{ScalarBoundary, ScalarSection, ThermalWallFunction};
use anyhow::Result;
use foehncraft_core::exact::ExactSumIter as _;
use foehncraft_kernels::realfluid as rf;
use foehncraft_kernels::species as ks;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::OnceLock;

/// The prefix of the scalar field of a transported species (`Y_CH4`).
pub const PREFIX: &str = "Y_";

/// The scalar field name of species `s`: `Y_` and the name with every
/// character other than a letter or a digit as `_` (`CH2(S)`: `Y_CH2_S`).
pub fn field_name(s: &str) -> String {
    let n: String = s
        .chars()
        .map(|c| if c.is_ascii_alphanumeric() { c } else { '_' })
        .collect();
    format!("{PREFIX}{}", n.trim_end_matches('_'))
}

/// Takes the species data of the mechanism of `[chemistry]` into
/// `[species]` (stage H0, [`SpeciesSection::records`]). A record equal to
/// the built-in one but for the rounding of its molar mass (the
/// mechanism's sum of the atomic weights) keeps the built-in record, so
/// that a GRI-Mech case gives the bits it gave before. A mechanism that
/// cannot be read is left to the validation of `[chemistry]`.
pub fn attach_mechanism_records(case: &mut crate::case::FlowCase) {
    let (Some(sp), Some(ch)) = (case.species.as_mut(), case.chemistry.as_ref()) else {
        return;
    };
    let Ok(m) = crate::chemistry::mechanism::Mechanism::load(&ch.mechanism, None) else {
        return;
    };
    let db = database();
    sp.records = m
        .species
        .iter()
        .zip(m.records)
        .filter(|(n, r)| match db.get(*n) {
            Some(d) => {
                let same_mass = (d.molar_mass - r.molar_mass).abs() <= 1e-12 * d.molar_mass;
                !(same_mass
                    && Record {
                        molar_mass: d.molar_mass,
                        ..r.clone()
                    } == *d)
            }
            None => true,
        })
        .map(|(n, r)| (n.clone(), r))
        .collect();
}

/// The species data file (GRI-Mech 3.0, written by
/// `tools/data/gri30_species.py`).
pub const DATA: &str = include_str!("../data/species-gri30.toml");

/// The vapours of the spray liquids (D320, written by
/// `tools/data/vapour_species.py`): NASA-7 fits to the NIST WebBook
/// ideal-gas heat capacities and Lennard-Jones data of Tee, Gotoh and
/// Stewart (1966). The entropy constant is set only where NIST lists a
/// standard entropy (n-dodecane); the other vapours are not for chemical
/// equilibrium. NC12H26 is the kernel's `fuels::N_DODECANE.ideal_gas`.
pub const DATA_VAPOURS: &str = include_str!("../data/species-vapours.toml");
/// Condensed species of a gas mixture (the fog liquid `H2O(L)`).
pub const DATA_CONDENSED: &str = include_str!("../data/species-condensed.toml");

/// One species of the data file.
#[derive(Debug, Clone, PartialEq, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Record {
    /// Atoms per molecule by element.
    pub composition: BTreeMap<String, f64>,
    /// Molar mass (kg/mol).
    pub molar_mass: f64,
    /// The limits of the two NASA-7 ranges (K).
    pub temperature: Vec<f64>,
    /// The NASA-7 coefficients of each range.
    pub coefficients: Vec<Vec<f64>>,
    /// `atom`, `linear`, `nonlinear` or `condensed` (a liquid carried in
    /// the gas, [`ks::CONDENSED`]).
    pub geometry: String,
    /// ε/k_B (K).
    pub well_depth: f64,
    /// σ (Å).
    pub diameter: f64,
    /// Dipole moment (Debye).
    #[serde(default)]
    pub dipole: f64,
    /// Polarizability (Å³).
    #[serde(default)]
    pub polarizability: f64,
    /// Rotational relaxation number at 298 K.
    #[serde(default)]
    pub rotational_relaxation: f64,
}

#[derive(Deserialize)]
struct DataFile {
    species: BTreeMap<String, Record>,
}

/// The species the solver knows, by name.
pub fn database() -> &'static BTreeMap<String, Record> {
    static DB: OnceLock<BTreeMap<String, Record>> = OnceLock::new();
    DB.get_or_init(|| {
        // the file is part of the build; a test reads it (an error here is
        // a broken data file, reported by `Resolved::of`)
        let mut db = toml::from_str::<DataFile>(DATA)
            .map(|d| d.species)
            .unwrap_or_default();
        if let Ok(v) = toml::from_str::<DataFile>(DATA_VAPOURS) {
            db.extend(v.species);
        }
        if let Ok(v) = toml::from_str::<DataFile>(DATA_CONDENSED) {
            db.extend(v.species);
        }
        db
    })
}

impl Record {
    /// The kernel form of the species.
    pub fn kernel(&self) -> ks::Species {
        let c = |i: usize| -> [f64; 7] {
            let mut a = [0.0; 7];
            for (k, v) in self.coefficients[i].iter().take(7).enumerate() {
                a[k] = *v;
            }
            a
        };
        ks::Species {
            molar_mass: self.molar_mass,
            t_range: [
                self.temperature[0],
                self.temperature[1],
                self.temperature[2],
            ],
            low: c(0),
            high: c(1),
            well_depth: self.well_depth,
            diameter: self.diameter,
            dipole: self.dipole,
            geometry: match self.geometry.as_str() {
                "atom" => 0,
                "linear" => 1,
                "condensed" => ks::CONDENSED,
                _ => 2,
            },
        }
    }
}

/// A composition: mole fractions (numbers) or mass fractions (numbers or
/// expressions of x, y, z and, in a transient case, t). A species left out
/// has the fraction 0; the closure species may be left out and takes the
/// rest.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Composition {
    /// Mole fractions x_i by species.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mole_fractions: Option<BTreeMap<String, f64>>,
    /// Mass fractions Y_i by species: numbers or expressions (D53).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mass_fractions: Option<BTreeMap<String, Scalar>>,
    /// In `[boundary.<name>.species]` of an inlet only: the species enter
    /// by convection only, with no diffusion (molecular or turbulent)
    /// across the faces (the Danckwerts inlet, as `convective_only` of a
    /// scalar; step 35, BFB-4a). Where the gas next to the inlet holds
    /// species the inlet gas does not (a volume source over a bed's air
    /// distributor), a plain inlet lets the turbulent diffusion carry them
    /// back out through it: 2.8 % of the volatiles of the generic furnace.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub convective_only: bool,
}

/// `[species] diffusion`: the molecular diffusivity of the species.
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum DiffusionModel {
    /// ρ D_i = μ/Sc_i.
    #[default]
    Schmidt,
    /// ρ D_i = λ/(c_p Le_i).
    Lewis,
    /// Mixture-averaged (stage H0): ρ D_km from the binary coefficients
    /// of kinetic theory (Chapman–Enskog with the Lennard-Jones data of
    /// each species), D_km = Σ_{j≠k} X_j W_j / (W̄ Σ_{j≠k} X_j/D_kj),
    /// with the flux j_k = −ρ D_km (∇Y_k + Y_k ∇ln W̄ [+ Θ_k (W_k/W̄) ∇ln T])
    /// and a correction velocity so that the fluxes sum to zero; the
    /// ∇Y_k part is implicit, the rest explicit at the last iterate. The
    /// diffusion of hydrogen (Le ≈ 0.3) and of the H atom needs it.
    MixtureAveraged,
}

/// `[species] properties`: where c_p, λ and μ come from.
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum PropertyModel {
    /// The mixture from kinetic theory: c_p = Σ Y_i c_p,i (NASA-7), μ by
    /// Wilke (1950), λ by Mathur, Tondon & Saxena (1967).
    #[default]
    Mixture,
    /// The fluid's own c_p, λ and μ (only the molar mass, and with it the
    /// density, follows the mixture).
    Fluid,
}

/// `[species] equation_of_state`: the density and the enthalpy of the
/// mixture (Spray A, SA5, D317).
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum MixtureEos {
    /// The ideal gas, ρ = p₀ M/(R T), h(T, Y) = Σ Y_i h_i(T).
    #[default]
    IdealGas,
    /// Peng and Robinson (1976) with van der Waals one-fluid mixing at the
    /// thermodynamic pressure: ρ = p₀ M/(Z R T), the enthalpy and c_p with
    /// their departure from the ideal gas.
    PengRobinson,
}

impl MixtureEos {
    fn is_ideal(&self) -> bool {
        *self == Self::IdealGas
    }
}

/// The Schmidt or Lewis number of a condensed species that `schmidt` or
/// `lewis` does not name: droplets do not diffuse like the molecules of a
/// gas. It gives about 10⁻⁹ m²/s in air, the default diffusivity of the
/// fog's moments (`[fog] diffusivity`), so that the fog liquid and its
/// droplets spread alike (C8, D513; with the 0.7 of a gas the liquid of a
/// settling fog ran 1 cm ahead of its droplets in 2 s).
pub const CONDENSED_NUMBER: f64 = 1.5e4;

/// A number for every species, or one per species.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(untagged)]
pub enum PerSpecies {
    /// The same for all gases (a condensed species takes
    /// [`CONDENSED_NUMBER`]).
    All(f64),
    /// By species; a gas left out takes 0.7 (Schmidt) or 1 (Lewis), a
    /// condensed species left out [`CONDENSED_NUMBER`].
    Each(BTreeMap<String, f64>),
}

impl PerSpecies {
    /// The value of species `s` (`default` where a table leaves it out).
    pub fn of(&self, s: &str, default: f64) -> f64 {
        match self {
            Self::All(v) => *v,
            Self::Each(m) => m.get(s).copied().unwrap_or(default),
        }
    }
}

fn default_sc() -> PerSpecies {
    PerSpecies::All(0.7)
}

fn default_le() -> PerSpecies {
    PerSpecies::All(1.0)
}

fn default_sct() -> f64 {
    0.7
}

/// `[species]`: the species of an ideal-gas mixture (SF1).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SpeciesSection {
    /// The species, names of the GRI-Mech 3.0 set (`CH4`, `O2`, `N2`,
    /// `H2O`, `CO2`, `CO`, `H2`, `AR`, …).
    pub names: Vec<String>,
    /// The closure species, Y = 1 − Σ of the others (default: the last
    /// name).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub closure: Option<String>,
    /// The start composition.
    pub initial: Composition,
    /// The molecular diffusivity model.
    #[serde(default)]
    pub diffusion: DiffusionModel,
    /// Schmidt numbers Sc_i = μ/(ρ D_i) of `diffusion = "schmidt"`.
    #[serde(default = "default_sc")]
    pub schmidt: PerSpecies,
    /// Lewis numbers Le_i = λ/(ρ c_p D_i) of `diffusion = "lewis"`.
    #[serde(default = "default_le")]
    pub lewis: PerSpecies,
    /// Turbulent Schmidt number Sc_t (with a turbulence model).
    #[serde(default = "default_sct")]
    pub turbulent_schmidt: f64,
    /// Where c_p, λ and μ come from.
    #[serde(default)]
    pub properties: PropertyModel,
    /// The equation of state of the mixture: `"ideal-gas"` (default) or
    /// `"peng-robinson"` (N2, O2, CO2, H2O, AR and NC12H26; with
    /// `[energy] density = "variable"` and `properties = "mixture"`).
    #[serde(default, skip_serializing_if = "MixtureEos::is_ideal")]
    pub equation_of_state: MixtureEos,
    /// Binary interaction parameters k_ij of `equation_of_state =
    /// "peng-robinson"` by pair, `{ "NC12H26-N2" = 0.205 }` (default: the
    /// built-in value of a fuel with a gas, else 0).
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub k_ij: BTreeMap<String, f64>,
    /// Thermal diffusion (the Soret effect) of the light species H and H₂
    /// (W < 5 g/mol) with `diffusion = "mixture-averaged"`: the thermal
    /// diffusion ratios Θ_k of kinetic theory (Chapman & Cowling), which
    /// drive hydrogen towards the hot side of a flame.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub soret: bool,
    /// The exact mass fractions of transported species, for the
    /// verification (expressions of x, y, z and, in a transient case, t):
    /// the report gives the L2 and largest error as for a scalar.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub exact: BTreeMap<String, Scalar>,
    /// The species data of the case's reaction mechanism (`[chemistry]
    /// mechanism`), filled in when the case is read (stage H0): the
    /// species of the mixture take the thermo and transport data of their
    /// mechanism, so that the heat of the kinetics and the energy equation
    /// use the same enthalpies; a species without a record here comes from
    /// the built-in data (GRI-Mech 3.0).
    #[serde(skip)]
    #[schemars(skip)]
    pub records: BTreeMap<String, Record>,
}

/// Moves the `[boundary.<name>.species]` sub-tables out of the boundary
/// tables (as the scalar sub-tables of D116).
pub fn extract_boundary_tables(v: &mut toml::Table) -> Result<BTreeMap<String, Composition>> {
    let mut out = BTreeMap::new();
    let Some(toml::Value::Table(bs)) = v.get_mut("boundary") else {
        return Ok(out);
    };
    for (name, b) in bs.iter_mut() {
        let toml::Value::Table(t) = b else { continue };
        let Some(s) = t.remove("species") else {
            continue;
        };
        let c: Composition = s.try_into().map_err(|e: toml::de::Error| {
            diag::err(
                Diagnostic::new(
                    diag::SPECIES,
                    format!("[boundary.{name}.species]: {}", e.message()),
                )
                .key(format!("boundary.{name}.species")),
            )
        })?;
        out.insert(name.clone(), c);
    }
    Ok(out)
}

fn bad(key: impl Into<String>, msg: impl Into<String>) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::SPECIES, msg).key(key))
}

/// The species of a case, resolved: the closure species last.
#[derive(Debug, Clone, PartialEq)]
pub struct Resolved {
    /// Names, the closure species last.
    pub names: Vec<String>,
    /// The kernel data, in the order of `names`.
    pub data: Vec<ks::Species>,
    /// The elements of the mixture and the mass of each per kg of each
    /// species (kg/kg), in the order of `names`.
    pub elements: Vec<(String, Vec<f64>)>,
    /// Sc_i or Le_i per species (by the diffusion model).
    pub number: Vec<f64>,
    /// The section.
    pub section: SpeciesSection,
    /// The Peng-Robinson mixture of `equation_of_state = "peng-robinson"`.
    pub real: Option<RealMixture>,
}

/// The gas mixture of `[species] equation_of_state = "peng-robinson"`
/// (D317): one phase, the vapour root of the cubic, at the thermodynamic
/// pressure p₀. Its enthalpy is h(T, Y) = Σ_i Y_i h_i^ig(T) + d(T, Y) with
/// the departure d of the equation of state, and c_p = ∂h/∂T.
#[derive(Debug, Clone, PartialEq)]
pub struct RealMixture {
    mix: rf::Mixture,
    /// The thermodynamic pressure p₀ (Pa).
    pub pressure: f64,
}

impl RealMixture {
    /// The mixture of the species `names` with the molar masses of `data`,
    /// at the pressure of [`with_pressure`](Self::with_pressure).
    fn of(s: &SpeciesSection, names: &[String], data: &[ks::Species]) -> Result<Option<Self>> {
        if s.equation_of_state == MixtureEos::IdealGas {
            if !s.k_ij.is_empty() {
                return Err(bad(
                    "species.k_ij",
                    "[species] k_ij needs equation_of_state = \"peng-robinson\"",
                ));
            }
            return Ok(None);
        }
        if names.len() > rf::MAX {
            return Err(bad(
                "species.equation_of_state",
                format!(
                    "[species] equation_of_state = \"peng-robinson\" takes at most {} species",
                    rf::MAX
                ),
            ));
        }
        let mut c = Vec::with_capacity(names.len());
        for (n, d) in names.iter().zip(data) {
            let known =
                rf::gases::by_name(n).or_else(|| rf::fuels::by_name(n).map(|f| f.component));
            let Some(k) = known else {
                return Err(bad(
                    "species.equation_of_state",
                    format!(
                        "[species] equation_of_state = \"peng-robinson\": no critical data for \
                         the species `{n}`; known: N2, O2, CO2, H2O, AR, NC12H26"
                    ),
                ));
            };
            // one molar mass per species: that of the species data
            c.push(rf::Component {
                molar_mass: d.molar_mass,
                ..k
            });
        }
        let mut mix = rf::Mixture::new(&c);
        for (i, a) in names.iter().enumerate() {
            for (j, b) in names.iter().enumerate() {
                if let (true, Some(f)) = (i != j, rf::fuels::by_name(a)) {
                    let k = f.k_with(b);
                    if k != 0.0 {
                        mix.set_k(i, j, k);
                    }
                }
            }
        }
        for (pair, k) in &s.k_ij {
            let at = pair.split_once('-').and_then(|(a, b)| {
                let i = |x: &str| names.iter().position(|n| n == x);
                Some((i(a)?, i(b)?))
            });
            match at {
                Some((i, j)) if i != j && k.is_finite() && k.abs() < 1.0 => mix.set_k(i, j, *k),
                _ => {
                    return Err(bad(
                        "species.k_ij",
                        format!(
                            "[species] k_ij: `{pair}` = {k} is not a pair `A-B` of two species \
                             of the mixture with |k_ij| < 1"
                        ),
                    ));
                }
            }
        }
        Ok(Some(Self {
            mix,
            pressure: 101_325.0,
        }))
    }

    /// The mole fractions and the molar mass of mass fractions, each held
    /// at ≥ 0.
    fn moles(&self, y: &dyn Fn(usize) -> f64) -> ([f64; rf::MAX], f64) {
        let mut x = [0.0; rf::MAX];
        let (mut mass, mut sum) = (0.0, 0.0);
        for (i, x) in x.iter_mut().enumerate().take(self.mix.n) {
            let y = y(i).max(0.0);
            *x = y / self.mix.c[i].molar_mass;
            mass += y;
            sum += *x;
        }
        x.iter_mut().for_each(|x| *x /= sum);
        (x, mass / sum)
    }

    /// The compressibility factor Z at `t` of the mass fractions `y`.
    pub fn z(&self, y: &dyn Fn(usize) -> f64, t: f64) -> f64 {
        let (x, _) = self.moles(y);
        self.mix.phase(&x, t, self.pressure, rf::Root::Vapour).z
    }

    /// The departure of the enthalpy from the ideal gas (J/kg).
    pub fn departure(&self, y: &dyn Fn(usize) -> f64, t: f64) -> f64 {
        let (x, m) = self.moles(y);
        self.mix.phase(&x, t, self.pressure, rf::Root::Vapour).h_dep / m
    }

    /// The departure of c_p from the ideal gas (J/(kg K)).
    pub fn cp_departure(&self, y: &dyn Fn(usize) -> f64, t: f64) -> f64 {
        let (x, m) = self.moles(y);
        self.mix
            .cp_departure(&x, t, self.pressure, rf::Root::Vapour)
            / m
    }

    /// The partial departure enthalpies of the species (J/kg of each), whose
    /// mean weighted with Y is the [`departure`](Self::departure).
    pub fn partial(&self, y: &dyn Fn(usize) -> f64, t: f64) -> [f64; rf::MAX] {
        let (x, _) = self.moles(y);
        let mut h = self
            .mix
            .partial_h_dep(&x, t, self.pressure, rf::Root::Vapour);
        for (h, c) in h.iter_mut().zip(&self.mix.c).take(self.mix.n) {
            *h /= c.molar_mass;
        }
        h
    }
}

/// Standard atomic weights (kg/mol), as in GRI-Mech 3.0.
pub fn atomic_weight(e: &str) -> f64 {
    match e {
        "H" => 1.00794e-3,
        "C" => 12.0107e-3,
        "O" => 15.9994e-3,
        "N" => 14.0067e-3,
        "Ar" => 39.948e-3,
        _ => f64::NAN,
    }
}

impl Resolved {
    /// The species of `s`, checked (SPE001).
    pub fn of(s: &SpeciesSection) -> Result<Self> {
        let db = database();
        if db.is_empty() {
            return Err(bad("species", "the species data file could not be read"));
        }
        if s.names.len() < 2 {
            return Err(bad(
                "species.names",
                "[species] names needs at least two species (a single gas is a [fluid])",
            ));
        }
        if s.names.len() > ks::MAX_SPECIES {
            return Err(bad(
                "species.names",
                format!("[species] names has more than {} species", ks::MAX_SPECIES),
            ));
        }
        let mut seen = std::collections::BTreeSet::new();
        for n in &s.names {
            if !seen.insert(n) {
                return Err(bad(
                    "species.names",
                    format!("species `{n}` is named twice"),
                ));
            }
            if !db.contains_key(n) && !s.records.contains_key(n) {
                let known: Vec<&str> = db.keys().map(String::as_str).collect();
                return Err(bad(
                    "species.names",
                    format!(
                        "species `{n}` is not in the species data (GRI-Mech 3.0) or in the \
                         mechanism of [chemistry]; known: {}",
                        known.join(", ")
                    ),
                ));
            }
        }
        let closure = s
            .closure
            .clone()
            .unwrap_or_else(|| s.names[s.names.len() - 1].clone());
        if !s.names.contains(&closure) {
            return Err(bad(
                "species.closure",
                format!("the closure species `{closure}` is not in [species] names"),
            ));
        }
        let mut names: Vec<String> = s.names.iter().filter(|n| **n != closure).cloned().collect();
        names.push(closure);
        let recs: Vec<&Record> = names
            .iter()
            .map(|n| s.records.get(n).unwrap_or_else(|| &db[n]))
            .collect();
        let mut els: Vec<String> = Vec::new();
        for r in &recs {
            for e in r.composition.keys() {
                if !els.contains(e) {
                    els.push(e.clone());
                }
            }
        }
        els.sort();
        let elements = els
            .iter()
            .map(|e| {
                let w = atomic_weight(e);
                (
                    e.clone(),
                    recs.iter()
                        .map(|r| r.composition.get(e).copied().unwrap_or(0.0) * w / r.molar_mass)
                        .collect(),
                )
            })
            .collect();
        let (model, default) = match s.diffusion {
            DiffusionModel::Schmidt | DiffusionModel::MixtureAveraged => (&s.schmidt, 0.7),
            DiffusionModel::Lewis => (&s.lewis, 1.0),
        };
        let key = match s.diffusion {
            DiffusionModel::Schmidt | DiffusionModel::MixtureAveraged => "species.schmidt",
            DiffusionModel::Lewis => "species.lewis",
        };
        if let PerSpecies::Each(m) = model {
            for k in m.keys() {
                if !s.names.contains(k) {
                    return Err(bad(key, format!("`{k}` is not in [species] names")));
                }
            }
        }
        for k in s.exact.keys() {
            if !names[..names.len() - 1].contains(k) {
                return Err(bad(
                    "species.exact",
                    format!("[species] exact: `{k}` is not a transported species"),
                ));
            }
        }
        let named = |n: &String| matches!(model, PerSpecies::Each(m) if m.contains_key(n));
        let number: Vec<f64> = names
            .iter()
            .zip(&recs)
            .map(|(n, r)| {
                if r.geometry == "condensed" && !named(n) {
                    CONDENSED_NUMBER
                } else {
                    model.of(n, default)
                }
            })
            .collect();
        if let Some(v) = number.iter().find(|v| !(**v > 0.0 && v.is_finite())) {
            return Err(bad(key, format!("{key} must be > 0, not {v}")));
        }
        if !(s.turbulent_schmidt > 0.0 && s.turbulent_schmidt.is_finite()) {
            return Err(bad(
                "species.turbulent_schmidt",
                "[species] turbulent_schmidt must be > 0",
            ));
        }
        let data: Vec<ks::Species> = recs.iter().map(|r| r.kernel()).collect();
        Ok(Self {
            real: RealMixture::of(s, &names, &data)?,
            data,
            names,
            elements,
            number,
            section: s.clone(),
        })
    }

    /// The number of species.
    pub fn len(&self) -> usize {
        self.names.len()
    }

    /// Never empty (at least two species).
    pub fn is_empty(&self) -> bool {
        self.names.is_empty()
    }

    /// The transported species (all but the closure).
    pub fn transported(&self) -> &[String] {
        &self.names[..self.names.len() - 1]
    }

    /// The mass fractions of the transported species of a composition
    /// (numbers or expressions); `key` names it in errors.
    pub fn mass_fractions(&self, c: &Composition, key: &str) -> Result<Vec<Scalar>> {
        let n = self.len();
        let closure = &self.names[n - 1];
        let check_names = |m: &mut dyn Iterator<Item = &String>| -> Result<()> {
            for k in m {
                if !self.names.contains(k) {
                    return Err(bad(key, format!("{key}: `{k}` is not in [species] names")));
                }
            }
            Ok(())
        };
        match (&c.mole_fractions, &c.mass_fractions) {
            (Some(_), Some(_)) | (None, None) => Err(bad(
                key,
                format!("{key}: give one of `mole_fractions` and `mass_fractions`"),
            )),
            (Some(x), None) => {
                check_names(&mut x.keys())?;
                let mut xs: Vec<f64> = self
                    .names
                    .iter()
                    .map(|s| x.get(s).copied().unwrap_or(0.0))
                    .collect();
                if let Some((s, v)) = x.iter().find(|(_, v)| !(**v >= 0.0 && **v <= 1.0)) {
                    return Err(bad(key, format!("{key}: the mole fraction of {s} is {v}")));
                }
                let rest: f64 = xs[..n - 1].iter().sum();
                close(&mut xs[n - 1], rest, x.contains_key(closure), key, closure)?;
                let mm: f64 = xs
                    .iter()
                    .zip(&self.data)
                    .map(|(x, d)| x * d.molar_mass)
                    .sum();
                Ok(xs[..n - 1]
                    .iter()
                    .zip(&self.data)
                    .map(|(x, d)| Scalar::Number(x * d.molar_mass / mm))
                    .collect())
            }
            (None, Some(y)) => {
                check_names(&mut y.keys())?;
                let mut out = Vec::with_capacity(n - 1);
                let mut sum = 0.0;
                let mut numbers = true;
                for s in self.transported() {
                    let v = y.get(s).cloned().unwrap_or(Scalar::Number(0.0));
                    match v.number() {
                        Some(x) if !(0.0..=1.0).contains(&x) => {
                            return Err(bad(
                                key,
                                format!("{key}: the mass fraction of {s} is {x}"),
                            ));
                        }
                        Some(x) => sum += x,
                        None => numbers = false,
                    }
                    out.push(v);
                }
                if numbers {
                    let mut last = y.get(closure).and_then(Scalar::number).unwrap_or(0.0);
                    close(&mut last, sum, y.contains_key(closure), key, closure)?;
                } else if y.contains_key(closure) {
                    return Err(bad(
                        key,
                        format!(
                            "{key}: with expressions leave out the closure species {closure}; \
                             it takes 1 − Σ of the others"
                        ),
                    ));
                }
                Ok(out)
            }
        }
    }
}

/// The closure fraction: `v` (given or not) against 1 − `rest`.
fn close(v: &mut f64, rest: f64, given: bool, key: &str, closure: &str) -> Result<()> {
    let left = 1.0 - rest;
    if given {
        if (*v + rest - 1.0).abs() > 1e-6 {
            return Err(bad(
                key,
                format!("{key}: the fractions sum to {}, not 1", *v + rest),
            ));
        }
    } else if left < -1e-12 {
        return Err(bad(
            key,
            format!(
                "{key}: the fractions of the others sum to {rest} > 1, so the closure species \
                 {closure} would be negative"
            ),
        ));
    }
    *v = left.max(0.0);
    Ok(())
}

/// The scalar sections and boundary sub-tables of a case with its species
/// added as scalars `Y_<name>` (the case's own scalars unchanged).
#[allow(clippy::type_complexity)]
pub fn scalar_sections(
    case: &crate::case::FlowCase,
) -> Result<(
    BTreeMap<String, ScalarSection>,
    BTreeMap<String, BTreeMap<String, ScalarBoundary>>,
)> {
    let mut sc = case.scalars.clone();
    let mut tb = case.boundary_scalar.clone();
    let Some(s) = &case.species else {
        return Ok((sc, tb));
    };
    let r = Resolved::of(s)?;
    let ini = r.mass_fractions(&s.initial, "species.initial")?;
    let mut bvals = BTreeMap::new();
    let convective: BTreeSet<&String> = case
        .boundary_species
        .iter()
        .filter(|(_, c)| c.convective_only)
        .map(|(b, _)| b)
        .collect();
    for (b, c) in &case.boundary_species {
        if !case.boundary.contains_key(b) {
            return Err(bad(
                format!("boundary.{b}.species"),
                format!("[boundary.{b}.species]: there is no boundary `{b}`"),
            ));
        }
        bvals.insert(
            b.clone(),
            r.mass_fractions(c, &format!("boundary.{b}.species"))?,
        );
    }
    for (i, n) in r.transported().iter().enumerate() {
        let f = field_name(n);
        if sc.contains_key(&f) {
            return Err(bad(
                format!("scalars.{f}"),
                format!("[scalars.{f}] has the name of the mass fraction of species {n}"),
            ));
        }
        sc.insert(
            f.clone(),
            ScalarSection {
                // the face diffusivity follows the mixture every outer
                // iteration; this is only its start
                diffusivity: Scalar::Number(1e-5),
                initial: ini[i].clone(),
                source: Scalar::Number(0.0),
                bounds: Some([0.0, 1.0]),
                exact: s.exact.get(n).cloned(),
                turbulent_prandtl: s.turbulent_schmidt,
                turbulent_prandtl_model: crate::scalar::PrandtlModel::Constant,
                wall_function: ThermalWallFunction::None,
            },
        );
        for (b, v) in &bvals {
            tb.entry(b.clone()).or_default().insert(
                f.clone(),
                ScalarBoundary {
                    value: Some(v[i].clone()),
                    convective_only: convective.contains(b),
                    ..Default::default()
                },
            );
        }
    }
    // the fog moments (fog track C2): no fog enters with the gas of an
    // inlet and none is there at the start unless its sizes are given (C8). They are bounded below by 0, so
    // that BDF2 falls back to first order in a cell where its
    // extrapolated old value would be negative (C5: the undershoot at a
    // nucleation front)
    if let Some(fog) = &case.fog {
        let mut extra: Vec<(String, f64, std::collections::BTreeMap<String, f64>)> = Vec::new();
        for n in &fog.nuclei {
            let ini = n.initial.unwrap_or(n.number) * crate::fog::NUCLEI_SCALE;
            let bc: std::collections::BTreeMap<String, f64> = bvals
                .keys()
                .map(|b| {
                    let v = n.boundary.get(b).copied().unwrap_or(n.number);
                    (b.clone(), v * crate::fog::NUCLEI_SCALE)
                })
                .collect();
            extra.push((crate::fog::nuclei_field(&n.name), ini, bc.clone()));
            extra.push((crate::fog::free_field(&n.name), ini, bc));
        }
        if !fog.nuclei.is_empty() {
            for f in [crate::fog::CORE_FIELD, crate::fog::SOLUTE_FIELD] {
                extra.push((f.to_string(), 0.0, Default::default()));
            }
        }
        let liquid = r.names.iter().position(|n| *n == fog.liquid);
        let names: Vec<(String, f64, std::collections::BTreeMap<String, f64>)> = (0..fog.moments())
            .map(|k| {
                // the droplets that are given (C8): their number from the
                // fog liquid of the same gas
                let of = |d: &crate::fog::DropletSizes, y: &[Scalar]| {
                    let y = liquid.and_then(|i| y.get(i)).and_then(|y| y.number());
                    d.moment(k, y.unwrap_or(0.0), fog.liquid_density)
                };
                let start = fog.initial.as_ref().map_or(0.0, |d| of(d, &ini));
                let bc: BTreeMap<String, f64> = fog
                    .boundary
                    .iter()
                    .filter_map(|(b, d)| bvals.get(b).map(|y| (b.clone(), of(d, y))))
                    .collect();
                (crate::fog::moment_field(k), start, bc)
            })
            .chain(extra)
            .collect();
        // the mixture fraction of the two streams and its variance (C7):
        // 1 in the gas of the `stream` boundaries, 0 in that of every other
        // boundary with species; a passive scalar in [0, 1] (its variance
        // in [0, ¼]) with the molecular diffusivity of the table
        let mut mixing: Vec<(String, f64, std::collections::BTreeMap<String, f64>, f64)> =
            Vec::new();
        if let Some(tu) = fog.pdf() {
            let bc: std::collections::BTreeMap<String, f64> = bvals
                .keys()
                .map(|b| (b.clone(), if tu.stream.contains(b) { 1.0 } else { 0.0 }))
                .collect();
            mixing.push((crate::fog::MIXTURE_FIELD.to_string(), tu.initial, bc, 1.0));
            if fog.transports_variance() {
                mixing.push((
                    crate::fog::VARIANCE_FIELD.to_string(),
                    0.0,
                    Default::default(),
                    0.25,
                ));
            }
        }
        let names = names
            .into_iter()
            .map(|(f, i, b)| (f, i, b, 1e300, fog.diffusivity))
            .chain(
                mixing
                    .into_iter()
                    .map(|(f, i, b, hi)| (f, i, b, hi, fog.pdf().map_or(0.0, |t| t.diffusivity))),
            );
        for (f, ini, bc, upper, diffusivity) in names {
            if sc.contains_key(&f) {
                return Err(bad(
                    format!("scalars.{f}"),
                    format!("[scalars.{f}] has the name of a fog field"),
                ));
            }
            sc.insert(
                f.clone(),
                ScalarSection {
                    diffusivity: Scalar::Number(diffusivity),
                    initial: Scalar::Number(ini),
                    source: Scalar::Number(0.0),
                    bounds: Some([0.0, upper]),
                    exact: None,
                    turbulent_prandtl: s.turbulent_schmidt,
                    turbulent_prandtl_model: crate::scalar::PrandtlModel::Constant,
                    wall_function: ThermalWallFunction::None,
                },
            );
            for b in bvals.keys() {
                let v = bc.get(b).copied().unwrap_or(0.0);
                tb.entry(b.clone()).or_default().insert(
                    f.clone(),
                    ScalarBoundary {
                        value: Some(Scalar::Number(v)),
                        convective_only: convective.contains(b),
                        ..Default::default()
                    },
                );
            }
        }
    }
    Ok((sc, tb))
}

/// The checks of `[species]` (SPE001, SPE002).
pub fn validate(case: &crate::case::FlowCase) -> Result<()> {
    let Some(s) = &case.species else {
        if let Some(b) = case.boundary_species.keys().next() {
            return Err(bad(
                format!("boundary.{b}.species"),
                format!("[boundary.{b}.species] without the table [species]"),
            ));
        }
        return Ok(());
    };
    scalar_sections(case)?;
    let unsupported = |key: &str, what: &str| {
        Err(diag::err(
            Diagnostic::new(
                diag::SPECIES_UNSUPPORTED,
                format!("[species] {what} (comes with a later furnace stage)"),
            )
            .key(key.to_string()),
        ))
    };
    // porous regions (the gas flows through them) with the properties of
    // the fluid: the mixture properties would replace the ε-scaled
    // material of the porous gas (crate::moisture, the drying baseline)
    let porous_only = !case.regions.is_empty()
        && case
            .regions
            .values()
            .all(|r| r.kind == crate::materials::RegionKind::Porous);
    if porous_only && case.fluid_view.is_none() {
        if s.properties == PropertyModel::Mixture && case.energy.is_some() {
            return unsupported(
                "species.properties",
                "with porous regions needs properties = \"fluid\" (the mixture properties \
                 of kinetic theory would replace the porous gas's ε ρ and ε λ)",
            );
        }
    } else if case.fluid_view.is_some() || !case.regions.is_empty() {
        return unsupported(
            "regions",
            "with regions (solids, several fluids, porous regions): species run in one \
             fluid region; conjugate walls come with SF5",
        );
    }
    // every inlet needs its composition
    for (b, bc) in &case.boundary {
        use crate::bc::BoundaryCondition as B;
        let inlet = matches!(
            bc,
            B::VelocityInlet { .. }
                | B::MassFlowInlet { .. }
                | B::StaticPressureInlet { .. }
                | B::TotalPressureInlet { .. }
        );
        if inlet && !case.boundary_species.contains_key(b) {
            return Err(bad(
                format!("boundary.{b}.species"),
                format!(
                    "the inlet `{b}` needs its composition: add [boundary.{b}.species] with \
                     `mole_fractions` or `mass_fractions`"
                ),
            ));
        }
        if !inlet
            && case
                .boundary_species
                .get(b)
                .is_some_and(|c| c.convective_only)
        {
            return Err(bad(
                format!("boundary.{b}.species.convective_only"),
                format!(
                    "[boundary.{b}.species] convective_only (the Danckwerts inlet) needs an \
                     inlet"
                ),
            ));
        }
    }
    if s.initial.convective_only {
        return Err(bad(
            "species.initial.convective_only",
            "[species] initial: convective_only belongs to [boundary.<name>.species] of an inlet",
        ));
    }
    let variable = crate::density::wanted(case);
    if s.equation_of_state == MixtureEos::PengRobinson {
        let key = "species.equation_of_state";
        let refuse = |what: &str| {
            Err(bad(
                key,
                format!("[species] equation_of_state = \"peng-robinson\" {what}"),
            ))
        };
        let e = case.energy.as_ref();
        if s.properties != PropertyModel::Mixture
            || e.is_none_or(|e| e.density != crate::density::DensityModel::Variable)
        {
            return refuse("needs [energy] density = \"variable\" and properties = \"mixture\"");
        }
        if e.is_some_and(|e| !e.thermodynamic_pressure.is_default()) {
            return refuse("takes a constant thermodynamic pressure (no closed volume yet)");
        }
        if case.chemistry.is_some() || case.fog.is_some() || !case.sources.is_empty() {
            return refuse("is not coupled to [chemistry], [fog] or [[sources]] yet");
        }
    }
    if s.properties == PropertyModel::Mixture && case.energy.is_none() {
        return Err(bad(
            "species.properties",
            "[species] properties = \"mixture\" needs the energy equation ([energy]) for the \
             temperature of the properties; without it set properties = \"fluid\" (an \
             isothermal mixture with the fluid's density and viscosity)",
        ));
    }
    if s.diffusion == DiffusionModel::Lewis && case.energy.is_none() {
        return Err(bad(
            "species.diffusion",
            "[species] diffusion = \"lewis\" needs the energy equation ([energy]) for λ and c_p",
        ));
    }
    if s.diffusion == DiffusionModel::MixtureAveraged {
        if case.energy.is_none() {
            return Err(bad(
                "species.diffusion",
                "[species] diffusion = \"mixture-averaged\" needs the energy equation \
                 ([energy]) for the temperature of the binary diffusion coefficients",
            ));
        }
        if crate::spray::VapourLink::of(case).is_some() {
            return Err(bad(
                "species.diffusion",
                "[species] diffusion = \"mixture-averaged\" is not yet coupled to the \
                 evaporation of a spray (which takes the vapour's Schmidt or Lewis number): \
                 use \"schmidt\" or \"lewis\"",
            ));
        }
        if let Some(n) = s.names.iter().find(|n| {
            s.records
                .get(*n)
                .map_or(database().get(*n), Some)
                .is_some_and(|r| r.diameter <= 0.0 || r.well_depth <= 0.0)
        }) {
            return Err(bad(
                "species.diffusion",
                format!(
                    "[species] diffusion = \"mixture-averaged\": species `{n}` has no \
                     Lennard-Jones data (σ, ε/k_B) for its binary diffusion coefficients"
                ),
            ));
        }
    }
    if s.soret && s.diffusion != DiffusionModel::MixtureAveraged {
        return Err(bad(
            "species.soret",
            "[species] soret = true needs diffusion = \"mixture-averaged\" (the thermal \
             diffusion ratios come from the same kinetic theory)",
        ));
    }
    if variable {
        let m = fluid_molar_mass(case)?;
        if m.is_none() {
            return Err(bad(
                "fluid.material",
                "the variable density of a mixture follows its molar mass: give the fluid a \
                 material with `molar_mass` and `density = { form = \"ideal-gas\" }`",
            ));
        }
    }
    Ok(())
}

/// The molar mass of the fluid's ideal-gas density form, if it has one.
pub fn fluid_molar_mass(case: &crate::case::FlowCase) -> Result<Option<f64>> {
    let Some(n) = &case.fluid.material else {
        return Ok(None);
    };
    let m = crate::materials::lookup(n, &case.materials)?;
    let ideal = m
        .density
        .as_ref()
        .is_some_and(|p| format!("{p:?}").to_ascii_lowercase().contains("ideal"));
    Ok(m.molar_mass.filter(|_| ideal))
}

/// The mixture state of the last refresh, on the host.
#[derive(Debug, Clone)]
pub struct Link {
    /// The species.
    pub res: Resolved,
    /// The index of each transported species' field in the scalars.
    pub fields: Vec<usize>,
    /// The temperature without the energy equation (K).
    pub t_fluid: f64,
    /// The fluid's μ, λ, c_p (properties = "fluid"; μ also without energy).
    pub fluid_props: (f64, f64, f64),
    /// The molar mass of the fluid's density form (kg/mol), with a variable
    /// density.
    pub m_fluid: Option<f64>,
    owner: Vec<u32>,
    neighbour: Vec<u32>,
    /// The first periodic face (the number of interior faces without
    /// periodic faces, D29): a periodic face stands once on each side of
    /// its pair, so its flux goes to its owner alone.
    periodic: usize,
    weight: Vec<f64>,
    /// |S|²/(d·S) per face: ρD_i times it times the difference of Y_i is
    /// the orthogonal diffusive flux of a species (and of its enthalpy).
    pub dgeo: Vec<f64>,
    /// Y per species (closure last) per cell (own and halo cells).
    pub y_cell: Vec<Vec<f64>>,
    /// Y per species per boundary face.
    pub y_bface: Vec<Vec<f64>>,
    /// The mixture per cell.
    pub cell: Vec<ks::Mixture>,
    /// The mixture per face.
    pub face: Vec<ks::Mixture>,
    /// The compressibility factor per cell and per boundary face of a
    /// real-gas mixture (D317; empty: an ideal gas).
    z: (Vec<f64>, Vec<f64>),
    /// The smallest closure fraction before it is held at zero (the sum of
    /// the transported fractions above 1 by this much).
    pub closure_min: f64,
    /// The factors of Wilke's rule per pair of species.
    pairs: Vec<f64>,
    /// The pressure of the binary diffusion coefficients (Pa; ρ D_km does
    /// not depend on it).
    pub pressure: f64,
    /// The own cells (the halo cells follow them).
    n_own: usize,
    /// The constants of the binary diffusion of each pair of species
    /// (`diffusion = "mixture-averaged"`).
    diff_pairs: Vec<ks::Pair>,
    /// ρ D_km per species (closure last) per face (mixture-averaged).
    rho_d: Vec<Vec<f64>>,
    /// The explicit part of the diffusive mass flux of each transported
    /// species into the owner per face (kg/s, mixture-averaged; zero on
    /// the boundary faces): ρ D_km |S|²/(d·S) (Y_k ∆ln W̄ + Θ_k (W_k/W̄)
    /// ∆ln T) − Y_k J with the sum J of all species' fluxes (the
    /// correction velocity). The closure species takes minus the sum.
    pub extra_face: Vec<Vec<f64>>,
    /// The net of `extra_face` per own cell (kg/s into the cell).
    pub extra_cell: Vec<Vec<f64>>,
}

impl Link {
    /// A new link for `res` with the faces of the mesh.
    pub fn new(
        res: Resolved,
        fields: Vec<usize>,
        disc: &foehncraft_fv::disc::Discretisation,
        t_fluid: f64,
        fluid_props: (f64, f64, f64),
        m_fluid: Option<f64>,
    ) -> Self {
        let ni = disc.n_interior;
        Self {
            res,
            fields,
            t_fluid,
            fluid_props,
            m_fluid,
            owner: disc.owner.clone(),
            neighbour: disc.neighbour[..ni].to_vec(),
            periodic: disc.periodic.min(ni),
            weight: disc.weight.clone(),
            dgeo: disc.dgeo.clone(),
            y_cell: Vec::new(),
            y_bface: Vec::new(),
            cell: Vec::new(),
            face: Vec::new(),
            z: (Vec::new(), Vec::new()),
            closure_min: 0.0,
            pairs: Vec::new(),
            pressure: 101_325.0,
            n_own: disc.n_cells,
            diff_pairs: Vec::new(),
            rho_d: Vec::new(),
            extra_face: Vec::new(),
            extra_cell: Vec::new(),
        }
    }

    /// True with `diffusion = "mixture-averaged"`.
    pub fn mixture_averaged(&self) -> bool {
        self.res.section.diffusion == DiffusionModel::MixtureAveraged
    }

    /// The mixture-averaged ρ D_km per face and the explicit fluxes
    /// (`extra_face`, `extra_cell`) of the current fractions and the
    /// temperature per cell `tc` and boundary face `tb`.
    fn mixture_averaged_fluxes(&mut self, tc: &[f64], tb: &[f64]) {
        let n = self.res.len();
        let sp = &self.res.data;
        if self.diff_pairs.len() != n * n {
            self.diff_pairs = (0..n * n)
                .map(|k| ks::pair(&sp[k / n], &sp[k % n]))
                .collect();
        }
        let ni = self.neighbour.len();
        let nf = self.owner.len();
        let p = self.pressure;
        let soret = self.res.section.soret;
        let (pairs, y_cell, y_bface) = (&self.diff_pairs, &self.y_cell, &self.y_bface);
        let (owner, neighbour, weight) = (&self.owner, &self.neighbour, &self.weight);
        // ρ D_km and Θ_k at the cells, interpolated to the interior faces
        // like the state; a boundary face is evaluated at its own state
        // where it differs from its cell's (inlets), else it takes the
        // cell's values (symmetry planes, walls, outlets)
        let nc = tc.len();
        let (cell, face) = (&self.cell, &self.face);
        let point = |yy: &[f64], t: f64, molar_mass: f64, d: &mut [f64], th: &mut [f64]| {
            ks::mixture_diffusion(sp, pairs, yy, t, p, d, soret.then_some(th));
            // ρ = p W̄/(R T)
            let rho = p * molar_mass / (ks::R * t);
            for v in d.iter_mut() {
                *v *= rho;
            }
        };
        let mut dc = vec![0.0; nc * n];
        let mut thc = vec![0.0; nc * n];
        dc.par_chunks_mut(n)
            .zip(thc.par_chunks_mut(n))
            .enumerate()
            .for_each(|(c, (d, th))| {
                let mut yy = [0.0; ks::MAX_SPECIES];
                for (v, y) in yy.iter_mut().zip(y_cell) {
                    *v = y[c];
                }
                point(&yy[..n], tc[c], cell[c].molar_mass, d, th);
            });
        let mut df = vec![0.0; nf * n];
        let mut thf = vec![0.0; nf * n];
        df.par_chunks_mut(n)
            .zip(thf.par_chunks_mut(n))
            .enumerate()
            .for_each(|(f, (d, th))| {
                let o = owner[f] as usize;
                let (co, to) = (&dc[o * n..(o + 1) * n], &thc[o * n..(o + 1) * n]);
                if f < ni {
                    let nn = neighbour[f] as usize;
                    let w = weight[f];
                    let (cn, tn) = (&dc[nn * n..(nn + 1) * n], &thc[nn * n..(nn + 1) * n]);
                    for k in 0..n {
                        d[k] = w * co[k] + (1.0 - w) * cn[k];
                        th[k] = w * to[k] + (1.0 - w) * tn[k];
                    }
                    return;
                }
                let fb = f - ni;
                if tb[fb] == tc[o] && (0..n).all(|k| y_bface[k][fb] == y_cell[k][o]) {
                    d.copy_from_slice(co);
                    th.copy_from_slice(to);
                } else {
                    let mut yy = [0.0; ks::MAX_SPECIES];
                    for (v, y) in yy.iter_mut().zip(y_bface) {
                        *v = y[fb];
                    }
                    point(&yy[..n], tb[fb], face[f].molar_mass, d, th);
                }
            });
        self.rho_d = (0..n)
            .map(|k| (0..nf).map(|f| df[f * n + k]).collect())
            .collect();
        // the explicit fluxes of the interior faces
        let nt = n - 1;
        let mut ef = vec![vec![0.0; nf]; nt];
        let mut ec = vec![vec![0.0; self.n_own]; nt];
        let cell = &self.cell;
        for f in 0..ni {
            let (o, nn) = (owner[f] as usize, neighbour[f] as usize);
            let w = weight[f];
            let g = self.dgeo[f];
            let (d, th) = (&df[f * n..(f + 1) * n], &thf[f * n..(f + 1) * n]);
            let dlnw = (cell[nn].molar_mass / cell[o].molar_mass).ln();
            let dlnt = (tc[nn] / tc[o]).ln();
            let wf = face[f].molar_mass;
            let mut add = [0.0; ks::MAX_SPECIES];
            let mut yf = [0.0; ks::MAX_SPECIES];
            let mut j = 0.0;
            for k in 0..n {
                let (yo, yn) = (y_cell[k][o], y_cell[k][nn]);
                yf[k] = w * yo + (1.0 - w) * yn;
                let base = d[k] * g;
                add[k] = base * (yf[k] * dlnw + th[k] * sp[k].molar_mass / wf * dlnt);
                j += base * (yn - yo) + add[k];
            }
            let ys: f64 = yf[..n].iter().sum();
            for k in 0..nt {
                let e = add[k] - yf[k] / ys * j;
                ef[k][f] = e;
                ec[k][o] += e;
                // (the partner of a periodic face gives the cell across
                // the period its share)
                if nn < self.n_own && f < self.periodic {
                    ec[k][nn] -= e;
                }
            }
        }
        self.extra_face = ef;
        self.extra_cell = ec;
    }

    /// The owner cell of boundary face `fb`.
    pub fn boundary_owner(&self, fb: usize) -> usize {
        self.owner[self.neighbour.len() + fb] as usize
    }

    /// The properties model.
    pub fn properties(&self) -> PropertyModel {
        self.res.section.properties
    }

    /// Recomputes the composition and the mixture per cell and face from
    /// the transported fractions `y` per cell (own and halo cells) and
    /// per boundary face `yb`, the temperature per cell `t` and per
    /// boundary face `tb` (`None`: the fluid temperature).
    pub fn compute(&mut self, y: &[Vec<f64>], yb: &[Vec<f64>], t: Option<(&[f64], &[f64])>) {
        let n = self.res.len();
        let nc = y.first().map_or(0, Vec::len);
        let nf = self.owner.len();
        let ni = self.neighbour.len();
        let nb = nf - ni;
        let close = |v: &mut Vec<Vec<f64>>, len: usize, min: &mut f64| {
            let mut last = vec![0.0; len];
            for (c, l) in last.iter_mut().enumerate() {
                let s: f64 = (0..n - 1).map(|i| v[i][c]).sum();
                let r = 1.0 - s;
                *min = min.min(r);
                *l = r.max(0.0);
            }
            v.push(last);
        };
        let mut min = 0.0f64;
        self.y_cell = y.to_vec();
        close(&mut self.y_cell, nc, &mut min);
        self.y_bface = yb.to_vec();
        close(&mut self.y_bface, nb, &mut min);
        self.closure_min = min;
        let tf = self.t_fluid;
        let tc = |c: usize| t.map_or(tf, |(t, _)| t[c]);
        let sp = &self.res.data;
        if self.pairs.len() != n * n {
            self.pairs = vec![0.0; n * n];
            ks::wilke_pairs(sp, &mut self.pairs);
        }
        let pairs = &self.pairs;
        let y_cell = &self.y_cell;
        // every point on its own: the same bits on any number of threads
        self.cell = (0..nc)
            .into_par_iter()
            .map(|c| {
                let mut yy = [0.0; ks::MAX_SPECIES];
                for (v, y) in yy.iter_mut().zip(y_cell) {
                    *v = y[c];
                }
                ks::mixture_with(sp, pairs, &yy[..n], tc(c))
            })
            .collect();
        let (owner, neighbour, weight, y_bface) =
            (&self.owner, &self.neighbour, &self.weight, &self.y_bface);
        let cell = &self.cell;
        self.face = (0..nf)
            .into_par_iter()
            .map(|f| {
                let mut yy = [0.0; ks::MAX_SPECIES];
                let tfv = if f < ni {
                    let (o, nn) = (owner[f] as usize, neighbour[f] as usize);
                    let w = weight[f];
                    for (v, y) in yy.iter_mut().zip(y_cell) {
                        *v = w * y[o] + (1.0 - w) * y[nn];
                    }
                    w * tc(o) + (1.0 - w) * tc(nn)
                } else {
                    let (fb, o) = (f - ni, owner[f] as usize);
                    let tb = t.map_or(tf, |(_, tb)| tb[fb]);
                    // a boundary face in the state of its cell (symmetry
                    // planes, walls, outlets): the same mixture, no new
                    // evaluation (the same bits)
                    if tb == tc(o) && (0..n).all(|k| y_bface[k][fb] == y_cell[k][o]) {
                        return cell[o];
                    }
                    for (v, y) in yy.iter_mut().zip(y_bface) {
                        *v = y[fb];
                    }
                    tb
                };
                ks::mixture_with(sp, pairs, &yy[..n], tfv)
            })
            .collect();
        self.real_gas(&tc, &|fb, o| {
            t.map_or(tf, |(_, tb)| tb.get(fb).copied().unwrap_or(tc(o)))
        });
        if self.mixture_averaged() {
            let tcv: Vec<f64> = (0..nc).map(tc).collect();
            let tbv: Vec<f64> = (0..nb).map(|fb| t.map_or(tf, |(_, tb)| tb[fb])).collect();
            self.mixture_averaged_fluxes(&tcv, &tbv);
        }
    }

    /// The compressibility factors and the c_p of a real-gas mixture (D317)
    /// at the temperatures `tc` per cell and `tb` per boundary face (with
    /// its owner cell).
    fn real_gas(
        &mut self,
        tc: &(dyn Fn(usize) -> f64 + Sync),
        tb: &(dyn Fn(usize, usize) -> f64 + Sync),
    ) {
        let Some(real) = &self.res.real else {
            return;
        };
        let ni = self.neighbour.len();
        let (yc, yb) = (&self.y_cell, &self.y_bface);
        let cell: Vec<(f64, f64)> = (0..self.cell.len())
            .into_par_iter()
            .map(|c| {
                let y = |i: usize| yc[i][c];
                (real.z(&y, tc(c)), real.cp_departure(&y, tc(c)))
            })
            .collect();
        let (owner, neighbour, weight) = (&self.owner, &self.neighbour, &self.weight);
        let face: Vec<(f64, f64)> = (0..self.face.len())
            .into_par_iter()
            .map(|f| {
                let o = owner[f] as usize;
                if f < ni {
                    // interior faces: the c_p of the cells, interpolated
                    let (w, n) = (weight[f], neighbour[f] as usize);
                    return (1.0, w * cell[o].1 + (1.0 - w) * cell[n].1);
                }
                let y = |i: usize| yb[i][f - ni];
                let t = tb(f - ni, o);
                (real.z(&y, t), real.cp_departure(&y, t))
            })
            .collect();
        for (m, r) in self.cell.iter_mut().zip(&cell) {
            m.cp += r.1;
        }
        for (m, r) in self.face.iter_mut().zip(&face) {
            m.cp += r.1;
        }
        self.z = (
            cell.iter().map(|r| r.0).collect(),
            face[ni..].iter().map(|r| r.0).collect(),
        );
    }

    /// ρ D_i per face of transported species `i` (μ/Sc_i or λ/(c_p Le_i):
    /// no density needed; mixture-averaged: ρ D_km with ρ = p W̄/(R T)).
    pub fn gamma(&self, i: usize) -> Vec<f64> {
        if self.mixture_averaged() {
            return self.rho_d[i].clone();
        }
        let num = self.res.number[i];
        let fluid = self.properties() == PropertyModel::Fluid;
        let (mu_f, k_f, cp_f) = self.fluid_props;
        self.face
            .iter()
            .map(|m| match self.res.section.diffusion {
                DiffusionModel::Schmidt => {
                    let mu = if fluid { mu_f } else { m.viscosity };
                    mu / num
                }
                DiffusionModel::Lewis => {
                    let (k, cp) = if fluid {
                        (k_f, cp_f)
                    } else {
                        (m.conductivity, m.cp)
                    };
                    k / (cp * num)
                }
                DiffusionModel::MixtureAveraged => f64::NAN,
            })
            .collect()
    }

    /// The owner cell of interior face `f`.
    pub fn owner_of(&self, f: usize) -> usize {
        self.owner[f] as usize
    }

    /// The neighbour cell of interior face `f`.
    pub fn neighbour_of(&self, f: usize) -> usize {
        self.neighbour[f] as usize
    }

    /// The mole fractions of the species `wanted` in the cells `cells` of
    /// the last mixture (0 for a species the mixture does not have):
    /// x_k = (Y_k/W_k)/Σ_i (Y_i/W_i), each Y held in [0, 1] first; and
    /// the number of mass fractions held (BFB-3c, the local composition of
    /// a radiating gas).
    pub fn mole_fractions(&self, wanted: &[&str], cells: &[u32]) -> (Vec<Vec<f64>>, u64) {
        let names = &self.res.names;
        let w: Vec<f64> = self.res.data.iter().map(|s| s.molar_mass).collect();
        let index: Vec<Option<usize>> = wanted
            .iter()
            .map(|n| names.iter().position(|x| x == n))
            .collect();
        let mut out = vec![vec![0.0; cells.len()]; wanted.len()];
        let mut held = 0u64;
        for (i, &c) in cells.iter().enumerate() {
            let c = c as usize;
            let mut sum = 0.0;
            let mut moles = vec![0.0; names.len()];
            for (k, m) in moles.iter_mut().enumerate() {
                let y = self
                    .y_cell
                    .get(k)
                    .and_then(|v| v.get(c))
                    .copied()
                    .unwrap_or(0.0);
                let yc = if y.is_finite() {
                    y.clamp(0.0, 1.0)
                } else {
                    0.0
                };
                if yc != y {
                    held += 1;
                }
                *m = yc / w[k];
                sum += *m;
            }
            for (o, k) in out.iter_mut().zip(&index) {
                o[i] = match k {
                    Some(k) if sum > 0.0 => moles[*k] / sum,
                    _ => 0.0,
                };
            }
        }
        (out, held)
    }

    /// The factor M/M_fluid (over Z of a real-gas mixture) of the density
    /// per cell and per boundary face, with a variable density.
    pub fn molar_factor(&self) -> Option<(Vec<f64>, Vec<f64>)> {
        let mf = self.m_fluid?;
        let ni = self.neighbour.len();
        let factor = |m: &[ks::Mixture], z: &[f64]| -> Vec<f64> {
            m.iter()
                .enumerate()
                .map(|(i, m)| m.molar_mass / mf / z.get(i).copied().unwrap_or(1.0))
                .collect()
        };
        Some((
            factor(&self.cell, &self.z.0),
            factor(&self.face[ni..], &self.z.1),
        ))
    }
}

/// The mass of species `i` per kg of mixture at every face of a boundary
/// summary: see [`accounts`].
#[derive(Debug, Clone, Default, PartialEq, Serialize)]
pub struct SpeciesFlow {
    /// The species.
    pub species: String,
    /// Per boundary: (name, convected, diffusive) mass flow into the
    /// domain (kg/s).
    pub boundaries: Vec<(String, f64, f64)>,
    /// −Σ Y_P (∇·ṁ)_P V_P (kg/s): the continuity defect of the
    /// non-conservative form (zero when the continuity is converged).
    pub defect: f64,
    /// The storage Σ ρ V ∂Y/∂t of a time step (kg/s), 0 steady: per cell
    /// the backward difference the equation took (second order, or first
    /// order where the bounded BDF2 fell back, D28 (1)).
    pub storage: f64,
    /// The net production by the reactions Σ ρ V S (kg/s) of the last
    /// reaction step (SF2b), 0 without chemistry.
    pub reaction: f64,
    /// The mass an evaporating spray gives the species (kg/s, SP5): the
    /// vapour S_v, the mixture the continuity source S_c; the continuity
    /// defect is then taken against S_c.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub spray: f64,
    /// The mass the fog hands over to parcels (kg/s, ≤ 0; fog track C3,
    /// D400): the liquid species and the mixture lose it.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub fog: f64,
    /// The mass the volume sources give the species (kg/s, `[[sources]]`,
    /// BFB-4a): S_m Y_s where mass comes in, S_m Y where it leaves; the
    /// mixture their net mass, against which the continuity defect is
    /// taken.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub sources: f64,
    /// Where the vapour of `spray` comes from (`spray`, `bed moisture`).
    #[serde(skip)]
    pub vapour_label: &'static str,
    /// Where the liquid of `fog` goes (`fog to parcels`, `fog deposition`).
    #[serde(skip)]
    pub fog_label: &'static str,
}

fn is_zero(x: &f64) -> bool {
    *x == 0.0
}

/// The ledger accounts of the species and of the elements (D119): one
/// account `species <name>` per species and one `element <E>` per
/// element, in kg.
pub fn accounts(flows: &[SpeciesFlow], res: &Resolved) -> Vec<crate::balance::Account> {
    use crate::balance::{Account, Term, TermKind};
    let book = |q: String, weights: &dyn Fn(usize) -> f64| {
        let mut a = Account::new(&q, "kg");
        if let Some(first) = flows.first() {
            for (bi, (b, _, _)) in first.boundaries.iter().enumerate() {
                let conv: f64 = flows
                    .iter()
                    .enumerate()
                    .map(|(i, s)| weights(i) * s.boundaries[bi].1)
                    .exact_sum();
                let dif: f64 = flows
                    .iter()
                    .enumerate()
                    .map(|(i, s)| weights(i) * s.boundaries[bi].2)
                    .exact_sum();
                a.terms.push(Term::boundary("convection", b, conv));
                a.terms.push(Term::boundary("diffusion", b, dif));
            }
        }
        let defect: f64 = flows
            .iter()
            .enumerate()
            .map(|(i, s)| weights(i) * s.defect)
            .exact_sum();
        a.terms
            .push(Term::volume("continuity defect", TermKind::Source, defect));
        if flows.iter().any(|s| s.reaction != 0.0) {
            let r: f64 = flows
                .iter()
                .enumerate()
                .map(|(i, s)| weights(i) * s.reaction)
                .exact_sum();
            a.terms.push(Term::volume("reaction", TermKind::Source, r));
        }
        if flows.iter().any(|s| s.spray != 0.0) {
            let spray: f64 = flows
                .iter()
                .enumerate()
                .map(|(i, s)| weights(i) * s.spray)
                .exact_sum();
            let label = flows
                .iter()
                .map(|s| s.vapour_label)
                .find(|l| !l.is_empty())
                .unwrap_or("spray");
            a.terms.push(Term::volume(
                &format!("{label} vapour"),
                TermKind::Source,
                spray,
            ));
        }
        if flows.iter().any(|s| s.fog != 0.0) {
            let fog: f64 = flows
                .iter()
                .enumerate()
                .map(|(i, s)| weights(i) * s.fog)
                .exact_sum();
            let label = flows
                .iter()
                .map(|s| s.fog_label)
                .find(|l| !l.is_empty())
                .unwrap_or("fog to parcels");
            a.terms.push(Term::volume(label, TermKind::Source, fog));
        }
        if flows.iter().any(|s| s.sources != 0.0) {
            let v: f64 = flows
                .iter()
                .enumerate()
                .map(|(i, s)| weights(i) * s.sources)
                .exact_sum();
            a.terms.push(Term::volume(
                crate::sources::LEDGER_ROW,
                TermKind::Source,
                v,
            ));
        }
        a.storage = Some(
            flows
                .iter()
                .enumerate()
                .map(|(i, s)| weights(i) * s.storage)
                .exact_sum(),
        );
        a
    };
    let mut out = Vec::new();
    for (i, s) in flows.iter().enumerate() {
        out.push(book(format!("species {}", s.species), &|j| {
            if j == i { 1.0 } else { 0.0 }
        }));
    }
    for (e, w) in &res.elements {
        out.push(book(format!("element {e}"), &|j| w[j]));
    }
    out
}

/// The mass fraction of `species` in the gas that leaves through the
/// outflow boundaries (those with a mass flow out of the domain), from
/// its convected and diffusive flows: the burnt side of a premixed flame
/// for its consumption speed (stage H0). `None` without an outflow.
pub fn outflow_fraction(
    flows: &[SpeciesFlow],
    species: &str,
    boundaries: &[crate::case::BoundarySummary],
) -> Option<f64> {
    let f = flows.iter().find(|f| f.species == species)?;
    let mut mass = 0.0;
    let mut out = 0.0;
    for (name, conv, dif) in &f.boundaries {
        let Some(b) = boundaries.iter().find(|b| &b.name == name) else {
            continue;
        };
        if b.mass_flow > 0.0 {
            mass += b.mass_flow;
            // the flows are into the domain
            out -= conv + dif;
        }
    }
    (mass > 0.0).then_some(out / mass)
}

/// The species part of the report: per species its extremes and its
/// mass flows, and the closure of each element account.
#[derive(Debug, Clone, Default, PartialEq, Serialize)]
pub struct SpeciesSummary {
    /// Per species (closure last): (name, min Y, max Y).
    pub extremes: Vec<(String, f64, f64)>,
    /// The mass flows per species.
    pub flows: Vec<SpeciesFlow>,
    /// Per element: (name, inflow kg/s, imbalance kg/s, relative).
    pub elements: Vec<(String, f64, f64, f64)>,
    /// The smallest closure fraction 1 − Σ Y_i before it is held at zero.
    pub closure_min: f64,
}

/// One log line per element of the summary.
pub fn summary_lines(s: &SpeciesSummary) -> Vec<String> {
    let mut out = Vec::new();
    for (n, lo, hi) in &s.extremes {
        out.push(format!("species {n:<6} Y in [{lo:.6e}, {hi:.6e}]"));
    }
    for (e, inflow, imb, rel) in &s.elements {
        out.push(if *inflow > 0.0 {
            format!(
                "element {e:<2} inflow {inflow:.6e} kg/s, imbalance {imb:.3e} kg/s ({rel:.2e} of the inflow)"
            )
        } else {
            format!("element {e:<2} no inflow, imbalance {imb:.3e} kg/s")
        });
    }
    out
}

/// The species of a solved state for the report and the ledger: the mass
/// flows of every species per boundary (convected as the scheme convects
/// them, diffusive as the assembly), the continuity defect and the storage
/// of the last time step; `None` without species.
pub fn summary(
    fl: &mut crate::simplec::Flow,
    mesh: &foehncraft_mesh::Mesh,
    geo: &foehncraft_mesh::Geometry,
    transient: bool,
) -> Result<Option<SpeciesSummary>> {
    summary_on(fl, mesh, geo, transient, None)
}

/// [`summary`] of a run on ranks (MPI step W7): `mesh` and `geo` are those
/// of the whole mesh, every array of this rank's part is gathered into the
/// order of the whole mesh and summed there by the code of one rank, so
/// the summary is bitwise that of one rank. Collective on ranks.
pub(crate) fn summary_on(
    fl: &mut crate::simplec::Flow,
    mesh: &foehncraft_mesh::Mesh,
    geo: &foehncraft_mesh::Geometry,
    transient: bool,
    on: Option<&crate::ranks::OnRanks>,
) -> Result<Option<SpeciesSummary>> {
    use crate::restart::FieldMap as _;
    let Some(sc) = fl.scalars.as_ref() else {
        return Ok(None);
    };
    let Some(link) = sc.species() else {
        return Ok(None);
    };
    let res = link.res.clone();
    let mut closure_min = link.closure_min;
    let mut closure_y = link.y_cell[res.len() - 1].clone();
    let mut data = sc.species_host(fl.dev.as_mut())?;
    // chemistry in the cells is refused on ranks (`ranks::supported`), so
    // the reaction rates are those of one rank whenever they exist
    let reaction = sc.species_reaction();
    let mut old = if transient {
        sc.species_old(fl.dev.as_mut())?
    } else {
        None
    };
    // the bounds of the bounded BDF2 per transported species: the storage
    // of a cell that fell back to first order is that of first order
    let bounds = sc.species_bounds();
    // the conservative storage of ρY with a variable density (stages AS7,
    // AS8c): (ρ_k − ρ)/(ρ Δt) of the levels n and n − 1 per cell, whose
    // part Σ_k b_k (ρ_k − ρ)(Y_k − Y) the rows store besides ρ Σ_k a_k Y_k
    let mut storage_rates: Option<Vec<[f64; 2]>> = if transient {
        sc.species_storage().map(<[[f64; 2]]>::to_vec)
    } else {
        None
    };
    let mut m = fl.dev.download(fl.f.mass_flux)?;
    let mut rho_cells = fl.phys.rho_var.as_ref().map(|r| r.0.to_vec());
    let dgeo = match on {
        Some(o) => {
            // the smallest closure value of all ranks (a minimum: the same
            // in any order)
            closure_min = o.comm.min(closure_min);
            let mut g = o.fields();
            closure_y = g.cells(&closure_y)?;
            for (phi, a, b, gamma, out) in &mut data {
                *phi = g.cells(phi)?;
                *a = g.boundary(a)?;
                *b = g.boundary(b)?;
                *gamma = g.faces(gamma)?;
                out.gather(&mut g)?;
            }
            if let Some((_, levels)) = old.as_mut() {
                for (o1, o2) in levels {
                    *o1 = g.cells(o1)?;
                    *o2 = g.cells(o2)?;
                }
            }
            m = g.faces(&m)?;
            if let Some(r) = rho_cells.as_mut() {
                *r = g.cells(r)?;
            }
            if let Some(r) = storage_rates.as_mut() {
                let r0 = g.cells(&r.iter().map(|v| v[0]).collect::<Vec<_>>())?;
                let r1 = g.cells(&r.iter().map(|v| v[1]).collect::<Vec<_>>())?;
                *r = r0.into_iter().zip(r1).map(|(a, b)| [a, b]).collect();
            }
            &o.disc.dgeo
        }
        None => &fl.disc.dgeo,
    };
    let nc = mesh.n_cells;
    let ni = mesh.n_interior_faces();
    let nf = mesh.n_faces();
    // (a periodic face stands once on each side of its pair, D29: its
    // flux counts for its owner alone)
    let inner = mesh.periodic_start();
    // the net mass outflow of every own cell, Σ_f ṁ_f out
    let mut div = vec![0.0; nc];
    for (f, &mf) in m.iter().enumerate().take(nf) {
        let o = mesh.owner[f] as usize;
        if o < nc {
            div[o] += mf;
        }
        if f < inner {
            let n = mesh.neighbour[f] as usize;
            if n < nc {
                div[n] -= mf;
            }
        }
    }
    // an evaporating spray (SP5): per spray cell (cell, a, b, S_c); the
    // vapour receives a − b Y, the mixture S_c (sprays are refused on ranks)
    let spray: Vec<(usize, f64, f64, f64)> = sc
        .spray_species()
        .map(|s| {
            s.rows
                .iter()
                .map(|&(c, a, b, m, _)| (c as usize, a, b, m))
                .collect()
        })
        .unwrap_or_default();
    let vapour_field = sc.spray_species().map(|s| s.vapour.clone());
    // the fog's liquid handed over to parcels (C3, D400): (cell, m ≥ 0)
    let fog: Vec<(usize, f64)> = sc
        .fog_sink()
        .map(|s| s.sinks().map(|&(c, m)| (c as usize, m)).collect())
        .unwrap_or_default();
    let fog_field = sc.fog_sink().map(|s| s.field.clone());
    let fog_label = sc.fog_sink().map_or("", |s| {
        match (
            s.rows.is_empty(),
            s.deposit.is_empty() && s.drift.is_empty(),
        ) {
            (_, true) => "fog to parcels",
            (true, false) => "fog deposition",
            (false, false) => "fog to parcels and walls",
        }
    });
    let vapour_label = sc.spray_species().map_or("", |s| s.origin.label());
    // the volume sources (`[[sources]]`, BFB-4a, refused on ranks): per
    // row (cell, S_m, the source whose composition comes in; `None` where
    // the mass leaves at the state of its cell)
    type VolumeRows = Vec<(usize, f64, Option<usize>)>;
    let (volume, volume_y): (VolumeRows, Vec<Vec<f64>>) = match fl.volume_sources.as_deref() {
        Some(v) => (
            v.rows
                .iter()
                .filter(|r| r.mass != 0.0)
                .map(|r| {
                    (
                        r.cell as usize,
                        r.mass,
                        (r.mass > 0.0).then_some(r.source as usize),
                    )
                })
                .collect(),
            v.carried.iter().map(|c| c.y.clone()).collect(),
        ),
        None => (Vec::new(), Vec::new()),
    };
    let rho_const = fl.phys.rho;
    let rho = |c: usize| rho_cells.as_ref().map_or(rho_const, |r| r[c]);
    let n = res.len();
    let mut flows: Vec<SpeciesFlow> = Vec::with_capacity(n);
    let mut extremes = Vec::with_capacity(n);
    // the closure: the mixture's total minus the transported
    let mut total = SpeciesFlow {
        species: res.names[n - 1].clone(),
        vapour_label,
        fog_label,
        ..Default::default()
    };
    for p in &mesh.boundaries {
        let conv: f64 = p.range().map(|f| -m[f]).exact_sum();
        total.boundaries.push((p.name.clone(), conv, 0.0));
    }
    total.defect = div.iter().exact_sum();
    if !spray.is_empty() {
        total.defect -= spray.iter().map(|r| r.3).exact_sum();
        total.spray = spray.iter().map(|r| r.3).exact_sum();
    }
    if !fog.is_empty() {
        total.defect += fog.iter().map(|r| r.1).exact_sum();
        total.fog = -fog.iter().map(|r| r.1).exact_sum();
    }
    if !volume.is_empty() {
        let net: f64 = volume.iter().map(|r| r.1).exact_sum();
        total.defect -= net;
        total.sources = net;
    }
    for (k, (phi, a, b, gamma, out)) in data.iter().enumerate() {
        let mut s = SpeciesFlow {
            species: res.names[k].clone(),
            vapour_label,
            fog_label,
            ..Default::default()
        };
        for p in &mesh.boundaries {
            let (mut conv, mut dif) = (Vec::new(), Vec::new());
            for f in p.range() {
                let fb = f - ni;
                let o = mesh.owner[f] as usize;
                let pf = a[fb] * phi[o] + b[fb];
                let v = if m[f] > 0.0 {
                    out.at(geo, f, o, phi[o], pf)
                } else {
                    pf
                };
                conv.push(-m[f] * v);
                dif.push(gamma[f] * dgeo[f] * (pf - phi[o]));
            }
            s.boundaries.push((
                p.name.clone(),
                conv.iter().exact_sum(),
                dif.iter().exact_sum(),
            ));
        }
        s.defect = (0..nc).map(|c| phi[c] * div[c]).exact_sum();
        if let Some((r, sp)) = reaction.as_ref().map(|r| r[k]) {
            s.reaction = (0..nc)
                .map(|c| rho(c) * geo.cell_volume[c] * (r[c] + sp.map_or(0.0, |p| p[c] * phi[c])))
                .exact_sum();
        }
        if !spray.is_empty() {
            s.defect -= spray.iter().map(|r| phi[r.0] * r.3).exact_sum();
            if vapour_field.as_deref() == Some(field_name(&res.names[k]).as_str()) {
                s.spray = spray.iter().map(|r| r.1 - r.2 * phi[r.0]).exact_sum();
            }
        }
        if !fog.is_empty() {
            s.defect += fog.iter().map(|r| phi[r.0] * r.1).exact_sum();
            if fog_field.as_deref() == Some(field_name(&res.names[k]).as_str()) {
                s.fog = -fog.iter().map(|r| r.1).exact_sum();
            }
        }
        if !volume.is_empty() {
            s.defect -= volume.iter().map(|r| phi[r.0] * r.1).exact_sum();
            s.sources = volume
                .iter()
                .map(|&(c, m, src)| match src {
                    Some(j) => m * volume_y[j].get(k).copied().unwrap_or(0.0),
                    None => m * phi[c],
                })
                .exact_sum();
        }
        if let Some((st, levels)) = &old {
            let (o1, o2) = &levels[k];
            let (lo, hi) = bounds
                .get(k)
                .copied()
                .unwrap_or((f64::NEG_INFINITY, f64::INFINITY));
            // with a variable density the rows also store
            // Σ_k b_k (ρ_k − ρ)(Y_k − Y)/Δt per unit volume, b the
            // coefficients of the row (those of first order where the
            // bounded BDF2 fell back), so that together they store the
            // change of ρY less Y times the change of ρ (scalar.rs)
            let rates = storage_rates.as_deref().filter(|r| r.len() >= nc);
            s.storage = (0..nc)
                .map(|c| {
                    let mut per_rho = foehncraft_kernels::scalar::bounded_difference(
                        st.a, phi[c], o1[c], o2[c], lo, hi,
                    ) / st.dt;
                    if let Some(r) = rates {
                        let [a0, a1, a2] = st.a;
                        let p2 = if a2 == 0.0 { 0.0 } else { o2[c] };
                        let star = -(a1 * o1[c] + a2 * p2) / a0;
                        let (b1, b2) = if star >= lo && star <= hi {
                            (a1, a2)
                        } else {
                            (-1.0, 0.0)
                        };
                        per_rho += b1 * r[c][0] * (o1[c] - phi[c]) + b2 * r[c][1] * (p2 - phi[c]);
                    }
                    rho(c) * geo.cell_volume[c] * per_rho
                })
                .exact_sum();
        }
        let (lo, hi) = phi[..nc]
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), &v| {
                (l.min(v), h.max(v))
            });
        extremes.push((res.names[k].clone(), lo, hi));
        flows.push(s);
    }
    // the closure species: total minus the sum of the others
    let mut cl = total.clone();
    for (bi, e) in cl.boundaries.iter_mut().enumerate() {
        e.1 -= flows.iter().map(|s| s.boundaries[bi].1).exact_sum();
        e.2 = -flows.iter().map(|s| s.boundaries[bi].2).exact_sum();
    }
    cl.defect -= flows.iter().map(|s| s.defect).exact_sum();
    cl.storage = -flows.iter().map(|s| s.storage).exact_sum();
    cl.reaction = -flows.iter().map(|s| s.reaction).exact_sum();
    cl.spray -= flows.iter().map(|s| s.spray).exact_sum();
    cl.fog -= flows.iter().map(|s| s.fog).exact_sum();
    cl.sources -= flows.iter().map(|s| s.sources).exact_sum();
    let (lo, hi) = closure_y[..nc]
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), &v| {
            (l.min(v), h.max(v))
        });
    extremes.push((res.names[n - 1].clone(), lo, hi));
    flows.push(cl);
    let accounts = accounts(&flows, &res);
    let elements = accounts
        .iter()
        .filter_map(|a| {
            let e = a.quantity.strip_prefix("element ")?;
            let c = a.close(a.storage.unwrap_or(0.0));
            let inflow: f64 = a
                .terms
                .iter()
                .filter(|t| {
                    (t.boundary.is_some() || t.name == crate::sources::LEDGER_ROW) && t.value > 0.0
                })
                .map(|t| t.value)
                .sum();
            let rel = if inflow > 0.0 {
                c.imbalance.abs() / inflow
            } else {
                c.relative
            };
            Some((e.to_string(), inflow, c.imbalance, rel))
        })
        .collect();
    Ok(Some(SpeciesSummary {
        extremes,
        flows,
        elements,
        closure_min,
    }))
}

/// The SPE003 warning of a summary, if the closure species went negative.
pub fn closure_finding(s: &SpeciesSummary) -> Option<Diagnostic> {
    (s.closure_min < -1e-4).then(|| {
        Diagnostic::new(
            diag::SPECIES_CLOSURE,
            format!(
                "the transported mass fractions summed to 1 + {:.3e} in some cells; the closure \
                 species was held at zero there",
                -s.closure_min
            ),
        )
        .key("species")
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn db(n: &str) -> ks::Species {
        database()[n].kernel()
    }

    #[test]
    fn the_data_file_has_the_53_species_of_gri_mech() {
        let d = database();
        assert_eq!(
            d.len(),
            53 + 3 + 1,
            "GRI-Mech 3.0, the three spray vapours and the liquid water of the fog"
        );
        assert!((d["CH4"].molar_mass - 0.01604246).abs() < 1e-8);
        assert!((d["N2"].molar_mass - 0.0280134).abs() < 1e-8);
        // NO, not the boolean `false` of a YAML 1.1 reader
        assert!(d.contains_key("NO") && !d.contains_key("False"));
        // the same species as the mechanism
        let m = crate::chemistry::Mechanism::load("gri30", None).unwrap();
        for s in &m.species {
            assert!(d.contains_key(s), "{s}");
        }
    }

    /// The spray vapours (D320): c_p of the fits against the NIST WebBook
    /// ideal-gas values (Scott 1974; for n-dodecane the reference equation
    /// of Lemmon and Huber (2004) at 1 Pa) and the kinetic-theory viscosity
    /// of n-heptane vapour against the NIST fluid table (7.209e-6 Pa s at
    /// 371.2 K, 0.1 MPa) and of n-dodecane vapour (7.660e-6 Pa s at 500 K,
    /// 1 Pa) within 5 %.
    #[test]
    fn the_spray_vapours_meet_the_nist_data() {
        for (n, t, cp) in [
            ("NC7H16", 400.0, 210.66),
            ("NC7H16", 800.0, 342.25),
            ("IC8H18", 500.0, 293.42),
            ("IC8H18", 1200.0, 494.55),
            ("NC12H26", 500.0, 426.12),
            ("NC12H26", 700.0, 532.92),
        ] {
            let s = db(n);
            let c = s.cp(t) * s.molar_mass;
            assert!((c / cp - 1.0).abs() < 6e-3, "{n} {t}: {c} against {cp}");
        }
        let mu = db("NC7H16").viscosity(371.208);
        assert!((mu / 7.20901e-6 - 1.0).abs() < 0.05, "{mu}");
        let mu = db("NC12H26").viscosity(500.0);
        assert!((mu / 7.65991e-6 - 1.0).abs() < 0.05, "{mu}");
    }

    /// The n-dodecane vapour of the data file is the ideal gas of the
    /// real-fluid kernel (both written from `tools/data/dodecane_ideal_gas.py`
    /// data), so that the spray's vapour and the flow's species agree.
    #[test]
    fn the_dodecane_vapour_is_the_kernel_ideal_gas() {
        let a = db("NC12H26");
        let b = foehncraft_kernels::realfluid::fuels::N_DODECANE.ideal_gas;
        assert_eq!(a.t_range, b.t_range);
        assert_eq!(a.low, b.low);
        assert_eq!(a.high, b.high);
        assert_eq!((a.well_depth, a.diameter), (b.well_depth, b.diameter));
        assert!((a.molar_mass / b.molar_mass - 1.0).abs() < 1e-5);
    }

    /// Pure-gas viscosities and conductivities at 300 K against measured
    /// values (Poling, Prausnitz & O'Connell 2001, appendix; Kadoya et al.
    /// 1985 for N₂): μ within 3 %, λ within 5 % (the mean of the Eucken
    /// and the modified Eucken relations, Poling et al. 2001, section 10-3).
    #[test]
    fn pure_gas_properties_match_measured_values() {
        // (species, μ measured Pa s, λ measured W/(m K)) at 300 K, 1 atm
        let cases = [
            ("N2", 1.79e-5, 0.0260),
            ("O2", 2.07e-5, 0.0267),
            ("CH4", 1.12e-5, 0.0343),
            ("AR", 2.27e-5, 0.0177),
            ("H2", 8.96e-6, 0.183),
            ("CO2", 1.50e-5, 0.0166),
        ];
        for (n, mu_m, k_m) in cases {
            let s = db(n);
            let mu = s.viscosity(300.0);
            let k = s.conductivity(300.0, mu);
            assert!(
                (mu / mu_m - 1.0).abs() < 0.03,
                "{n}: μ = {mu:e}, measured {mu_m:e}"
            );
            assert!((k / k_m - 1.0).abs() < 0.05, "{n}: λ = {k}, measured {k_m}");
        }
    }

    /// Air (x_O2 = 0.21, x_N2 = 0.78, x_Ar = 0.01) at 300 K: M = 28.97
    /// g/mol, c_p = 1005 J/(kg K), μ = 1.85e-5 Pa s, λ = 0.0263 W/(m K)
    /// (Lemmon et al. 2004, measured and correlated); c_p within 0.3 %, μ
    /// within 3 %, λ within 4 %.
    #[test]
    fn air_as_a_mixture() {
        let sp = [db("O2"), db("N2"), db("AR")];
        let x = [0.21, 0.78, 0.01];
        let mm: f64 = x.iter().zip(&sp).map(|(x, s)| x * s.molar_mass).sum();
        let y: Vec<f64> = x
            .iter()
            .zip(&sp)
            .map(|(x, s)| x * s.molar_mass / mm)
            .collect();
        let m = ks::mixture(&sp, &y, 300.0);
        assert!((m.molar_mass - 0.028_97).abs() < 2e-5, "{}", m.molar_mass);
        assert!((m.cp / 1005.0 - 1.0).abs() < 0.003, "{}", m.cp);
        assert!(
            (m.viscosity / 1.85e-5 - 1.0).abs() < 0.03,
            "{}",
            m.viscosity
        );
        assert!(
            (m.conductivity / 0.0263 - 1.0).abs() < 0.04,
            "{}",
            m.conductivity
        );
    }

    /// NASA-7: the enthalpy of formation of CH₄ at 298.15 K, −74.53 kJ/mol
    /// (Active Thermochemical Tables, Ruscic et al.), within 0.2 %, and
    /// c_p continuous at the middle temperature.
    #[test]
    fn nasa_polynomials_give_the_formation_enthalpy() {
        let s = db("CH4");
        let h = s.h_over_rt(298.15) * ks::R * 298.15;
        assert!((h / -74_530.0 - 1.0).abs() < 2e-3, "{h}");
        let t = s.t_range[1];
        let lo = s.cp_over_r(t);
        let hi = s.cp_over_r(t * (1.0 + 1e-12));
        assert!((lo - hi).abs() < 1e-3 * lo);
    }

    /// The binary diffusion coefficient of CH₄ in air at 298 K and 1 atm:
    /// measured 2.10e-5 to 2.20e-5 m²/s (Poling et al. 2001, table 11-2,
    /// CH₄–air 0.210 cm²/s; Marrero & Mason 1972), within 6 %.
    #[test]
    fn binary_diffusion_of_methane_in_nitrogen() {
        let d = ks::binary_diffusion(&db("CH4"), &db("N2"), 298.0, 101_325.0);
        assert!((d / 2.15e-5 - 1.0).abs() < 0.06, "{d:e}");
    }

    #[test]
    fn mole_fractions_become_mass_fractions_and_close() {
        let s = SpeciesSection {
            names: vec!["CH4".into(), "O2".into(), "N2".into()],
            closure: None,
            initial: Composition {
                convective_only: false,
                mole_fractions: Some([("O2".to_string(), 0.21)].into_iter().collect()),
                mass_fractions: None,
            },
            diffusion: DiffusionModel::Schmidt,
            schmidt: default_sc(),
            lewis: default_le(),
            turbulent_schmidt: 0.7,
            properties: PropertyModel::Mixture,
            equation_of_state: MixtureEos::IdealGas,
            k_ij: BTreeMap::new(),
            soret: false,
            exact: BTreeMap::new(),
            records: BTreeMap::new(),
        };
        let r = Resolved::of(&s).unwrap();
        assert_eq!(r.names, ["CH4", "O2", "N2"]);
        let y = r.mass_fractions(&s.initial, "species.initial").unwrap();
        let y_o2 = y[1].number().unwrap();
        assert!((y_o2 - 0.2330).abs() < 2e-3, "{y_o2}");
        assert_eq!(y[0].number(), Some(0.0));
        // a sum above one is an error
        let c = Composition {
            convective_only: false,
            mole_fractions: Some(
                [("O2".to_string(), 0.5), ("CH4".to_string(), 0.6)]
                    .into_iter()
                    .collect(),
            ),
            mass_fractions: None,
        };
        assert!(r.mass_fractions(&c, "x").is_err());
        // the element masses of each species sum to one
        for j in 0..r.len() {
            let s: f64 = r.elements.iter().map(|(_, w)| w[j]).sum();
            assert!((s - 1.0).abs() < 1e-6, "{} {s}", r.names[j]);
        }
    }
}
