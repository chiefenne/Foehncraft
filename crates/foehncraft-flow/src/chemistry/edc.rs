//! Turbulence–chemistry interaction (steam furnace stage SF3, D349): the
//! mean reaction rates of turbulent flames from the eddy dissipation
//! concept (EDC) with finite-rate chemistry in the fine structures, and the
//! eddy dissipation model (EDM) for global mechanisms.
//!
//! # Eddy dissipation concept
//!
//! Magnussen (1981), "On the structure of turbulence and a generalized eddy
//! dissipation concept for chemical reaction in turbulent flow", 19th AIAA
//! Aerospace Sciences Meeting, AIAA 81-0042; Gran & Magnussen (1996), "A
//! numerical study of a bluff-body stabilized diffusion flame. Part 2.
//! Influence of combustion modeling and finite-rate chemistry", Combust.
//! Sci. Technol. 119, 191–217; Magnussen (2005), "The eddy dissipation
//! concept — a bridge between science and technology", ECCOMAS Thematic
//! Conference on Computational Combustion, Lisbon. The reactions take
//! place in the fine structures, the regions of the dissipative eddies.
//! From the cascade model of the turbulence, with the kinematic viscosity
//! ν, k and ε of the mean flow:
//!
//! - the length scale of the fine structures relative to the flow,
//!   γ_λ = C_γ (ν ε/k²)^(1/4), C_γ = 2.1377;
//! - their mass fraction γ* = γ_λ² (version 2005; γ_λ³ in version 1981);
//! - their residence time τ* = C_τ (ν/ε)^(1/2), C_τ = 0.4083.
//!
//! The fine structures are a constant-pressure adiabatic reactor that
//! starts from the mean state (Y, T) and reacts over τ* (the plug-flow
//! reactor of Gran & Magnussen 1996), with the stiff integrator of SF2:
//! (Y, T) → (Y*, T*). The exchange of mass between the fine structures and
//! their surroundings at the rate 1/τ* per unit mass of fine structures
//! gives the mean rate (per unit volume, χ = 1: every fine structure
//! reacts)
//!
//! R_i = ρ κ (Y*_i − Y_i),  κ = γ*/(τ* (1 − γ*)),
//!
//! from ρ γ* (Y*_i − Y°_i)/τ* with the surroundings Y° and the mean
//! Y = γ* Y* + (1 − γ*) Y°. The heat release is
//! q = −ρ κ Σ_i h_i(T) (Y*_i − Y_i), h_i the absolute enthalpy per kg.
//! γ* is held below `max_fine_fraction` (a numerical guard, not a part of
//! the model: κ grows without bound as γ* → 1 where the turbulence is weak,
//! ν ε/k² large, as near walls); the cells held are counted.
//!
//! # Local constants (stage H3, D361)
//!
//! With `[chemistry.edc] constants = "local"` C_γ and C_τ follow the local
//! turbulent Reynolds number Re_t = k²/(ν ε) and the Damköhler number of
//! the Kolmogorov time, Da = τ_η/τ_c with τ_η = (ν/ε)^(1/2) and the
//! chemical time τ_c of the cell (below), held within [10⁻¹⁰, 10]:
//!
//! C_τ = min(c₁/√(Da (Re_t + 1)), 2.1377),
//! C_γ = min(max(c₂ √(Da (Re_t + 1)), 0.4082), 5),
//!
//! c₁ = 0.05774, c₂ = 0.5. Parente, Malik, Contino, Cuoci & Dally (2016),
//! "Extension of the Eddy Dissipation Concept for turbulence/chemistry
//! interactions to MILD combustion", Fuel 163, 98–111, derive the
//! dependence on Da and Re_t from the cascade (their eqs. 18 and 21 give
//! proportionalities only); the closed form and its constants are those of
//! the Sandia Fuego theory manual (section "Turbulent reacting mixing
//! models", the PARENTE model). The fine structures then follow as above
//! with these constants: slow chemistry (small Da, MILD and lifted flames)
//! gives smaller and longer-lived fine structures than the standard ones.
//!
//! # Partially stirred reactor
//!
//! `interaction = "pasr"`: a fraction κ of each cell reacts, the rest
//! only mixes (Chomiak & Karlsson 1996; the RANS form of Ferrarotti,
//! Fürst, Cuoci & Parente 2018, "Key modeling aspects in the simulation of
//! a quasi-industrial 20 kW moderate or intense low-oxygen dilution
//! combustion chamber", Energy Fuels 32, 10228):
//!
//! κ = τ_c/(τ_c + τ_mix),  τ_mix = C_mix k/ε,
//!
//! C_mix = 0.5 (`[chemistry.pasr] c_mix`; Ferrarotti et al. found 0.5 to
//! 0.7 best, and 0.5 is 1/C_d of the algebraic variance balance, whose
//! scalar dissipation time k/(C_d ε) is their dynamic mixing time). The
//! reacting part is the reactor of the mean state over a residence time
//! τ*, and the mean rate is R_i = ρ κ (Y*_i − Y_i)/τ*. Two residence times
//! (`[chemistry.pasr] residence`):
//!
//! - `"shorter"` (default): τ* = min(τ_c, τ_mix). Where the chemistry is
//!   slow (τ_c ≥ τ_mix, κ ≥ ½) the reactor runs over τ_mix and the rate is
//!   that of the mean state averaged over τ_mix; where it is fast the
//!   reactor runs over τ_c, κ/τ* = 1/(τ_c + τ_mix), and the rate
//!   (Y* − Y)/(τ_c + τ_mix) goes to the mixing rate (Y* − Y)/τ_mix, as the
//!   rate κ ω of the reacting structure of Chomiak & Karlsson does. The
//!   two branches meet at τ_c = τ_mix;
//! - `"mixing"`: τ* = τ_mix in every cell (Li, Cuoci & Parente 2018,
//!   "Finite-rate chemistry modelling of non-conventional combustion
//!   regimes using a Partially-Stirred Reactor closure", Appl. Energy
//!   225, 637). The same where τ_c ≥ τ_mix (their MILD flames), but where
//!   the chemistry is fast the reactor has already burnt out within τ_mix
//!   and κ ≈ τ_c/τ_mix lowers the rate once more, to (Y* − Y) τ_c/τ_mix²:
//!   the hydrogen jet flame of stage H3 died within 100 iterations with it.
//!
//! It runs through the same kernel as the eddy dissipation concept, with
//! the fraction κ and the rate coefficient κ/τ*.
//!
//! # Chemical time
//!
//! τ_c of a cell from the formation rates of its mean state,
//! τ_c = max_i Y_i/|dY_i/dt| over the active species (Ferrarotti et al.
//! 2018: the slowest of them): those of `[chemistry.pasr] species`, or
//! every species with Y_i ≥ 10⁻³; a species that does not react (N₂) is
//! dormant and left out. A cell where nothing reacts has τ_c = ∞ (κ = 1,
//! Da at its lower bound).
//!
//! # Eddy dissipation model
//!
//! Magnussen & Hjertager (1977), "On mathematical modeling of turbulent
//! combustion with special emphasis on soot formation and combustion",
//! 16th Symposium (International) on Combustion, 719–729: the reactions
//! are as fast as the turbulence mixes their reactants. Reaction j of a
//! global mechanism (forward only) has the mixing rate (mol/(m³ s))
//!
//! q_mix,j = A (ε/k) min( min_R C_R/ν'_R , B Σ_P ρ Y_P / Σ_P ν''_P W_P ),
//!
//! C_R = ρ Y_R/W_R the concentrations of its reactants and P its products,
//! A = 4, B = 0.5. With `kinetic_limit` the rate is the smaller of q_mix,j
//! and the rate of the mechanism q_kin,j (the kinetics hold the reactions
//! back where the gas is cold, as at the nozzle); without it, a reaction
//! runs wherever its reactants and products meet. A reaction and its exact
//! reverse (the CO oxidation and the CO₂ dissociation of Westbrook & Dryer)
//! are taken as a pair: the mixing rate caps their net kinetic rate in its
//! direction. Limiting each of the two alone lets a fast dissociation undo
//! a mixing-limited oxidation, and a jet flame then kept CO at the level of
//! CO₂ and released heat with the wrong sign where its hot pilot gas met
//! slow mixing. Without `kinetic_limit` nothing asks for the reverse: only
//! the first reaction of the pair runs. (Mixing alone would take the CO₂
//! of lean exhaust gas apart at any temperature and cool it: 200 K in the
//! jet pipe of an afterburner.)

use super::mechanism::bad;
use anyhow::Result;
use foehncraft_kernels::chemistry as kc;
use foehncraft_kernels::species::Species;
use serde::{Deserialize, Serialize};

/// `[chemistry] interaction`: how the mean reaction rate of a cell
/// follows from the chemistry.
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum Interaction {
    /// The rates of the mean state (laminar flames, SF2b).
    #[default]
    Laminar,
    /// The eddy dissipation concept with finite-rate chemistry (SF3).
    Edc,
    /// The eddy dissipation model of a global mechanism (SF3).
    Edm,
    /// A flamelet table (stage H2): the mixture fraction and the progress
    /// variable are transported, the rest is read from the table.
    Table,
    /// The partially stirred reactor (stage H3, D361).
    Pasr,
    /// A premixed hydrogen deflagration by its burning speed (relief
    /// valve plan, stage RV4): `[chemistry.deflagration]`.
    FlameSpeed,
}

impl Interaction {
    /// The name in the case file.
    pub fn name(self) -> &'static str {
        match self {
            Self::Laminar => "laminar",
            Self::Edc => "edc",
            Self::Edm => "edm",
            Self::Table => "table",
            Self::Pasr => "pasr",
            Self::FlameSpeed => "flame-speed",
        }
    }
}

/// `[chemistry.edc] version`.
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
pub enum EdcVersion {
    /// Magnussen (2005): γ* = γ_λ².
    #[default]
    #[serde(rename = "2005")]
    V2005,
    /// Magnussen (1981): γ* = γ_λ³.
    #[serde(rename = "1981")]
    V1981,
}

/// `[chemistry.edc] constants`.
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum EdcConstants {
    /// C_γ and C_τ as given (`c_gamma`, `c_tau`).
    #[default]
    Standard,
    /// C_γ and C_τ of each cell from its Damköhler and turbulent Reynolds
    /// numbers (Parente et al. 2016; stage H3, D361).
    Local,
}

/// `[chemistry.edc]`: the constants of the eddy dissipation concept.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct EdcSection {
    /// The version: `"2005"` (γ* = γ_λ², default) or `"1981"` (γ_λ³).
    #[serde(default)]
    pub version: EdcVersion,
    /// C_γ of the length scale γ_λ = C_γ (ν ε/k²)^(1/4).
    #[serde(default = "c_gamma")]
    pub c_gamma: f64,
    /// C_τ of the residence time τ* = C_τ (ν/ε)^(1/2).
    #[serde(default = "c_tau")]
    pub c_tau: f64,
    /// The largest mass fraction of fine structures γ* (a numerical guard).
    #[serde(default = "max_fine_fraction")]
    pub max_fine_fraction: f64,
    /// `"standard"` (C_γ and C_τ as given) or `"local"` (C_τ = min(c₁/√(Da
    /// (Re_t + 1)), 2.1377), C_γ = min(max(c₂ √(Da (Re_t + 1)), 0.4082), 5)
    /// of each cell, Da = (ν/ε)^(1/2)/τ_c; stage H3).
    #[serde(default)]
    pub constants: EdcConstants,
    /// c₁ of the local C_τ.
    #[serde(default = "c_one")]
    pub c1: f64,
    /// c₂ of the local C_γ.
    #[serde(default = "c_two")]
    pub c2: f64,
}

/// `[chemistry.pasr]`: the partially stirred reactor (stage H3).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PasrSection {
    /// C_mix of the mixing time τ_mix = C_mix k/ε.
    #[serde(default = "c_mix")]
    pub c_mix: f64,
    /// The residence time τ* of the reacting part: `"shorter"` (τ* =
    /// min(τ_c, τ_mix), the rate goes to the mixing rate where the
    /// chemistry is fast) or `"mixing"` (τ* = τ_mix, Li, Cuoci & Parente
    /// 2018).
    #[serde(default)]
    pub residence: PasrResidence,
    /// The species whose formation rates give the chemical time τ_c (the
    /// slowest of them); empty: every species with a mass fraction of at
    /// least 10⁻³ in the cell.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub species: Vec<String>,
}

fn c_mix() -> f64 {
    0.5
}
fn c_one() -> f64 {
    0.05774
}
fn c_two() -> f64 {
    0.5
}

/// `[chemistry.pasr] residence`: the residence time τ* of the reacting
/// part of a cell.
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum PasrResidence {
    /// τ* = min(τ_c, τ_mix): mixing-limited where the chemistry is fast.
    #[default]
    Shorter,
    /// τ* = τ_mix (Li, Cuoci & Parente 2018).
    Mixing,
}

impl Default for PasrSection {
    fn default() -> Self {
        Self {
            c_mix: c_mix(),
            residence: PasrResidence::default(),
            species: Vec::new(),
        }
    }
}

impl PasrSection {
    /// The checks of the constants (CHM001).
    pub fn check(&self) -> Result<()> {
        if !(self.c_mix > 0.0 && self.c_mix.is_finite()) {
            return Err(bad("chemistry.pasr.c_mix", "must be a number > 0"));
        }
        Ok(())
    }
}

fn c_gamma() -> f64 {
    2.1377
}
fn c_tau() -> f64 {
    0.4083
}
fn max_fine_fraction() -> f64 {
    0.75
}

impl Default for EdcSection {
    fn default() -> Self {
        Self {
            version: EdcVersion::default(),
            c_gamma: c_gamma(),
            c_tau: c_tau(),
            max_fine_fraction: max_fine_fraction(),
            constants: EdcConstants::default(),
            c1: c_one(),
            c2: c_two(),
        }
    }
}

impl EdcSection {
    /// The checks of the constants (CHM001).
    pub fn check(&self) -> Result<()> {
        if !(self.c_gamma > 0.0 && self.c_gamma.is_finite()) {
            return Err(bad("chemistry.edc.c_gamma", "must be a number > 0"));
        }
        if !(self.c_tau > 0.0 && self.c_tau.is_finite()) {
            return Err(bad("chemistry.edc.c_tau", "must be a number > 0"));
        }
        if !(self.max_fine_fraction > 0.0 && self.max_fine_fraction < 1.0) {
            return Err(bad("chemistry.edc.max_fine_fraction", "must lie in (0, 1)"));
        }
        for (key, v) in [("chemistry.edc.c1", self.c1), ("chemistry.edc.c2", self.c2)] {
            if !(v > 0.0 && v.is_finite()) {
                return Err(bad(key, "must be a number > 0"));
            }
        }
        Ok(())
    }
}

/// The fine structures of a cell.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FineStructure {
    /// The length scale γ_λ (unclipped).
    pub gamma_lambda: f64,
    /// The mass fraction γ* (held below the guard).
    pub fraction: f64,
    /// The residence time τ* (s).
    pub tau: f64,
    /// κ = γ*/(τ* (1 − γ*)) (1/s).
    pub kappa: f64,
    /// γ* was held at `max_fine_fraction`.
    pub clipped: bool,
}

/// The fine structures of a cell with the kinematic viscosity `nu` (m²/s),
/// k (m²/s²) and ε (m²/s³) and the constants C_γ and C_τ of `e`; `None`
/// without turbulence (k or ε not > 0).
pub fn fine_structure(e: &EdcSection, nu: f64, k: f64, eps: f64) -> Option<FineStructure> {
    fine_structure_with(e, e.c_gamma, e.c_tau, nu, k, eps)
}

/// The local C_γ and C_τ of a cell (Parente et al. 2016 in the closed form
/// of the Fuego theory manual): Da = (ν/ε)^(1/2)/τ_c within [10⁻¹⁰, 10],
/// Re_t = k²/(ν ε).
pub fn local_constants(e: &EdcSection, nu: f64, k: f64, eps: f64, tc: f64) -> (f64, f64) {
    let da = ((nu / eps).sqrt() / tc).clamp(1e-10, 10.0);
    let da = if da.is_finite() { da } else { 1e-10 };
    let re = k * k / (nu * eps);
    let x = (da * (re + 1.0)).sqrt();
    let c_gamma = (e.c2 * x).clamp(0.4082, 5.0);
    let c_tau = (e.c1 / x).min(2.1377);
    (c_gamma, c_tau)
}

/// The fine structures of a cell with local constants (stage H3) or the
/// standard ones; `tc` is the chemical time of the cell (s), used by the
/// local constants only.
pub fn fine_structure_at(
    e: &EdcSection,
    nu: f64,
    k: f64,
    eps: f64,
    tc: f64,
) -> Option<FineStructure> {
    if !(k > 0.0 && eps > 0.0 && nu > 0.0) {
        return None;
    }
    match e.constants {
        EdcConstants::Standard => fine_structure(e, nu, k, eps),
        EdcConstants::Local => {
            let (cg, ct) = local_constants(e, nu, k, eps, tc);
            fine_structure_with(e, cg, ct, nu, k, eps)
        }
    }
}

/// The reacting part of a cell of the partially stirred reactor: the
/// fraction κ = τ_c/(τ_c + τ_mix) with τ_mix = C_mix k/ε, the residence
/// time τ* over which the reactor runs (min(τ_c, τ_mix) or τ_mix, by
/// `residence`) and the rate coefficient κ/τ*; `None` without
/// turbulence.
pub fn pasr(p: &PasrSection, k: f64, eps: f64, tc: f64) -> Option<FineStructure> {
    if !(k > 0.0 && eps > 0.0) {
        return None;
    }
    let mix = p.c_mix * k / eps;
    let frac = if tc.is_finite() { tc / (tc + mix) } else { 1.0 };
    let tau = match p.residence {
        PasrResidence::Shorter if tc < mix => tc,
        _ => mix,
    };
    let v = FineStructure {
        gamma_lambda: frac,
        fraction: frac,
        tau,
        kappa: frac / tau,
        clipped: false,
    };
    (v.kappa.is_finite() && v.tau.is_finite() && tau > 0.0 && mix.is_finite()).then_some(v)
}

/// The chemical time τ_c of the state `z` = (Y, T) at the pressure `p`:
/// the largest Y_i/|dY_i/dt| over the active species (`active`: indices
/// of the mechanism; empty: every species with Y_i ≥ 10⁻³), a species
/// that does not react left out; ∞ where nothing reacts or the state has
/// no meaning. `f` (N + 1) and `work` (`kc::rhs_work_len`) are scratch.
pub fn chemical_time(
    prog: &kc::Program<'_>,
    p: f64,
    z: &[f64],
    active: &[usize],
    f: &mut [f64],
    work: &mut [f64],
) -> f64 {
    let n = prog.n();
    if !kc::reactor_rhs(prog, p, z, f, None, work) {
        return f64::INFINITY;
    }
    let time = |i: usize| {
        let (y, r) = (z[i], f[i].abs());
        (y > 0.0 && r > 0.0 && r.is_finite()).then_some(y / r)
    };
    let tc = if active.is_empty() {
        (0..n)
            .filter(|&i| z[i] >= 1e-3)
            .filter_map(time)
            .fold(f64::NEG_INFINITY, f64::max)
    } else {
        active
            .iter()
            .filter_map(|&i| time(i))
            .fold(f64::NEG_INFINITY, f64::max)
    };
    if tc > 0.0 { tc } else { f64::INFINITY }
}

fn fine_structure_with(
    e: &EdcSection,
    c_gamma: f64,
    c_tau: f64,
    nu: f64,
    k: f64,
    eps: f64,
) -> Option<FineStructure> {
    if !(k > 0.0 && eps > 0.0 && nu > 0.0) {
        return None;
    }
    let gl = c_gamma * (nu * eps / (k * k)).powf(0.25);
    let g = match e.version {
        EdcVersion::V2005 => gl * gl,
        EdcVersion::V1981 => gl * gl * gl,
    };
    let clipped = !(g <= e.max_fine_fraction);
    let g = if clipped { e.max_fine_fraction } else { g };
    let tau = c_tau * (nu / eps).sqrt();
    let v = FineStructure {
        gamma_lambda: gl,
        fraction: g,
        tau,
        kappa: g / (tau * (1.0 - g)),
        clipped,
    };
    (v.kappa.is_finite() && v.tau.is_finite()).then_some(v)
}

/// `[chemistry.edm]`: the constants of the eddy dissipation model.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct EdmSection {
    /// A of the mixing rate A ε/k.
    #[serde(default = "edm_a")]
    pub a: f64,
    /// B of the product term.
    #[serde(default = "edm_b")]
    pub b: f64,
    /// The rate of a reaction is at most that of its kinetics.
    #[serde(default = "yes")]
    pub kinetic_limit: bool,
}

fn edm_a() -> f64 {
    4.0
}
fn edm_b() -> f64 {
    0.5
}
fn yes() -> bool {
    true
}

impl Default for EdmSection {
    fn default() -> Self {
        Self {
            a: edm_a(),
            b: edm_b(),
            kinetic_limit: true,
        }
    }
}

impl EdmSection {
    /// The checks of the constants and of the mechanism (CHM001): the
    /// model needs reactions in one direction.
    pub fn check(&self, prog: &kc::Program<'_>, mech: &str) -> Result<()> {
        if !(self.a > 0.0 && self.a.is_finite()) {
            return Err(bad("chemistry.edm.a", "must be a number > 0"));
        }
        if !(self.b > 0.0 && self.b.is_finite()) {
            return Err(bad("chemistry.edm.b", "must be a number > 0"));
        }
        if let Some(j) = prog.reactions.iter().position(|r| r.reversible != 0) {
            return Err(bad(
                "chemistry.interaction",
                format!(
                    "the eddy dissipation model needs reactions in one direction (`=>`); reaction \
                     {} of `{mech}` is reversible: take interaction = \"edc\", or a global \
                     mechanism such as `westbrook-dryer-2`",
                    j + 1
                ),
            ));
        }
        Ok(())
    }
}

/// The length of the work array of [`edm_rates`] for `n` species.
pub const fn edm_work_len(n: usize) -> usize {
    2 * n + kc::rates_work_len(n)
}

/// The molar production rates ω̇_k (mol/(m³ s)) of the eddy dissipation
/// model in a cell of the mixture (Y, T) at the pressure `p` with the
/// turbulence rate ε/k (1/s), written to `wdot`; `work` holds
/// [`edm_work_len`] values. The density is that of the ideal gas.
#[allow(clippy::too_many_arguments)]
pub fn edm_rates(
    prog: &kc::Program<'_>,
    e: &EdmSection,
    p: f64,
    t: f64,
    y: &[f64],
    eps_over_k: f64,
    wdot: &mut [f64],
    work: &mut [f64],
) {
    let n = prog.n();
    let (c, rest) = work.split_at_mut(n);
    let (w1, rw) = rest.split_at_mut(n);
    let (rho, _) = kc::concentrations(prog.species, p, t, y, c);
    wdot[..n].iter_mut().for_each(|w| *w = 0.0);
    if !(eps_over_k > 0.0) || !(t > 0.0) {
        return;
    }
    let nr = prog.reactions.len();
    let terms_of = |j: usize| {
        let r = &prog.reactions[j];
        &prog.terms[r.terms[0] as usize..r.terms[1] as usize]
    };
    // the mixing rate of reaction j in its own direction (reactants, then
    // the product term), or with `back` in the opposite one
    let mixing = |j: usize, back: bool| {
        let mut lim = f64::INFINITY;
        let (mut yp, mut wp) = (0.0, 0.0);
        for s in terms_of(j) {
            let k = s.species as usize;
            let (nr_, np_) = if back {
                (s.product, s.reactant)
            } else {
                (s.reactant, s.product)
            };
            if nr_ > 0.0 {
                lim = lim.min(c[k].max(0.0) / nr_);
            }
            if np_ > 0.0 {
                yp += y[k].max(0.0);
                wp += np_ * prog.species[k].molar_mass;
            }
        }
        if wp > 0.0 {
            lim = lim.min(e.b * rho * yp / wp);
        }
        if lim.is_finite() {
            e.a * eps_over_k * lim
        } else {
            0.0
        }
    };
    // the rate of the mechanism of reaction j alone (mol/(m³ s)): its
    // production rates, divided by the net coefficient of one of its species
    let mut kinetic = |j: usize| {
        let one = kc::Program {
            reactions: &prog.reactions[j..j + 1],
            ..*prog
        };
        kc::rates(&one, t, c, w1, None, None, rw);
        terms_of(j)
            .iter()
            .find(|s| s.product != s.reactant)
            .map_or(0.0, |s| w1[s.species as usize] / (s.product - s.reactant))
            .max(0.0)
    };
    // a reaction and its exact reverse (the CO₂ dissociation of
    // Westbrook & Dryer) form a pair: with the kinetic limit the mixing
    // rate caps their net rate, in the direction of the kinetics, so that
    // the pair keeps the equilibrium of its kinetics where mixing is fast
    // and a mixing-limited forward step is not undone by an unlimited
    // reverse one
    let reverse_of = |j: usize| {
        (0..nr).find(|&i| {
            i != j && {
                let (a, b) = (terms_of(j), terms_of(i));
                let net = |t: &[kc::Term]| -> Vec<(u32, f64, f64)> {
                    let mut v: Vec<(u32, f64, f64)> = t
                        .iter()
                        .filter(|s| s.reactant != 0.0 || s.product != 0.0)
                        .map(|s| (s.species, s.reactant, s.product))
                        .collect();
                    v.sort_by_key(|x| x.0);
                    v
                };
                let (na, nb) = (net(a), net(b));
                na.len() == nb.len()
                    && na
                        .iter()
                        .zip(&nb)
                        .all(|(x, z)| x.0 == z.0 && x.1 == z.2 && x.2 == z.1)
            }
        })
    };
    for j in 0..nr {
        let q = match reverse_of(j) {
            // the pair is done with its first reaction
            Some(i) if i < j => continue,
            Some(i) if e.kinetic_limit => {
                let net = kinetic(j) - kinetic(i);
                if net >= 0.0 {
                    net.min(mixing(j, false))
                } else {
                    -(-net).min(mixing(j, true))
                }
            }
            // (without kinetics nothing asks for the reverse: the pair runs
            // forward, mixing does not take products apart)
            _ => {
                let q = mixing(j, false);
                if e.kinetic_limit {
                    q.min(kinetic(j))
                } else {
                    q
                }
            }
        };
        for s in terms_of(j) {
            wdot[s.species as usize] += (s.product - s.reactant) * q;
        }
    }
}

/// The absolute enthalpy h_i(T) per kg (J/kg) of each species.
pub fn enthalpies(sp: &[Species], t: f64) -> impl Iterator<Item = f64> + '_ {
    sp.iter()
        .map(move |s| s.h_over_rt(t) * foehncraft_kernels::species::R * t / s.molar_mass)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chemistry::Mechanism;

    /// PaSR (stage H3): κ = τ_c/(τ_c + τ_mix), τ_mix = C_mix k/ε, the rate
    /// coefficient κ/τ_mix; slow chemistry reacts the whole cell.
    #[test]
    fn pasr_fraction_follows_the_time_scales() {
        let p = PasrSection::default();
        let (k, eps) = (2.0, 400.0);
        let tm = 0.5 * k / eps;
        let f = pasr(&p, k, eps, tm).unwrap();
        assert!((f.tau - tm).abs() < 1e-18);
        assert!((f.fraction - 0.5).abs() < 1e-15);
        assert!((f.kappa - 0.5 / tm).abs() < 1e-12);
        let fast = pasr(&p, k, eps, 1e-3 * tm).unwrap();
        assert!((fast.fraction - 1e-3 / 1.001).abs() < 1e-15);
        let slow = pasr(&p, k, eps, f64::INFINITY).unwrap();
        assert!(slow.fraction == 1.0 && (slow.kappa - 1.0 / tm).abs() < 1e-12);
        let two = PasrSection {
            c_mix: 0.25,
            ..p.clone()
        };
        assert!((pasr(&two, k, eps, tm).unwrap().fraction - 2.0 / 3.0).abs() < 1e-15);
        assert!(pasr(&p, 0.0, eps, tm).is_none());
        assert!(pasr(&p, k, 0.0, tm).is_none());
        assert!(
            PasrSection {
                c_mix: 0.0,
                ..p.clone()
            }
            .check()
            .is_err()
        );
        // the shorter residence: the reactor over τ_c where the chemistry
        // is fast, κ/τ* = 1/(τ_c + τ_mix), the mixing rate in the limit;
        // over τ_mix where it is slow
        assert!((fast.tau - 1e-3 * tm).abs() < 1e-18);
        assert!((fast.kappa - 1.0 / (1.001 * tm)).abs() < 1e-9 / tm);
        assert!((slow.tau - tm).abs() < 1e-18);
        let li = PasrSection {
            residence: PasrResidence::Mixing,
            ..p.clone()
        };
        let fast_li = pasr(&li, k, eps, 1e-3 * tm).unwrap();
        assert!((fast_li.tau - tm).abs() < 1e-18);
        assert!((fast_li.kappa - 1e-3 / (1.001 * tm)).abs() < 1e-12 / tm);
        // the branches meet at τ_c = τ_mix
        let at = pasr(&li, k, eps, tm).unwrap();
        assert!((at.tau - f.tau).abs() < 1e-18 && (at.kappa - f.kappa).abs() < 1e-12);
    }

    /// The local constants (stage H3): C_τ = min(c₁/√(Da (Re_t + 1)),
    /// 2.1377), C_γ = min(max(c₂ √(Da (Re_t + 1)), 0.4082), 5); slow
    /// chemistry gives the bounds, and the fine structures use the local
    /// constants.
    #[test]
    fn local_constants_follow_da_and_re() {
        let e = EdcSection {
            constants: EdcConstants::Local,
            ..EdcSection::default()
        };
        let (nu, k, eps): (f64, f64, f64) = (1.5e-5, 2.0, 400.0);
        let (eta, re) = ((nu / eps).sqrt(), k * k / (nu * eps));
        // Da = 1e-3
        let tc = eta / 1e-3;
        let x = (1e-3_f64 * (re + 1.0)).sqrt();
        let (cg, ct) = local_constants(&e, nu, k, eps, tc);
        assert!((cg - 0.5 * x).abs() < 1e-12, "{cg}");
        assert!((ct - (0.05774_f64 / x).min(2.1377)).abs() < 1e-12, "{ct}");
        let f = fine_structure_at(&e, nu, k, eps, tc).unwrap();
        let gl = cg * (nu * eps / (k * k)).powf(0.25);
        assert!((f.gamma_lambda - gl).abs() < 1e-15);
        assert!((f.tau - ct * eta).abs() < 1e-18);
        // slow chemistry (Da held at 1e-10): the lower bound of C_γ and the
        // upper one of C_τ; fast chemistry (Da held at 10): C_γ at 5
        let (cg, ct) = local_constants(&e, nu, k, eps, f64::INFINITY);
        assert!(cg == 0.4082 && ct == 2.1377);
        let (cg, ct) = local_constants(&e, nu, k, eps, 1e-12);
        let x = (10.0_f64 * (re + 1.0)).sqrt();
        assert!(cg == 5.0 && (ct - 0.05774 / x).abs() < 1e-15);
        // the standard constants do not look at the chemistry
        let std = EdcSection::default();
        assert_eq!(
            fine_structure_at(&std, nu, k, eps, 1e-12),
            fine_structure(&std, nu, k, eps)
        );
        assert!(
            EdcSection {
                c1: -1.0,
                ..e.clone()
            }
            .check()
            .is_err()
        );
    }

    /// The chemical time is the largest Y_i/|dY_i/dt| over the active
    /// species; inert species and those below 10⁻³ are left out by default.
    #[test]
    fn chemical_time_is_the_slowest_active_species() {
        let m = Mechanism::load("konnov-h2", None).unwrap();
        let prog = m.program();
        let n = m.species.len();
        let ix = |s: &str| m.species.iter().position(|x| x == s).unwrap();
        // a burning lean mixture at 1500 K with some radicals
        let mut z = vec![0.0; n + 1];
        z[ix("H2")] = 0.01;
        z[ix("O2")] = 0.2;
        z[ix("H2O")] = 0.05;
        z[ix("H")] = 1e-5;
        z[ix("OH")] = 1e-4;
        z[ix("N2")] = 1.0 - 0.01 - 0.2 - 0.05 - 1e-5 - 1e-4;
        z[n] = 1500.0;
        let (mut f, mut w) = (vec![0.0; n + 1], vec![0.0; kc::rhs_work_len(n)]);
        let tc = chemical_time(&prog, 101_325.0, &z, &[], &mut f, &mut w);
        assert!(kc::reactor_rhs(&prog, 101_325.0, &z, &mut f, None, &mut w));
        let want = ["H2", "O2", "H2O"]
            .iter()
            .map(|s| z[ix(s)] / f[ix(s)].abs())
            .fold(0.0, f64::max);
        assert!((tc - want).abs() < 1e-12 * want, "{tc} {want}");
        assert!(f[ix("N2")] == 0.0);
        let h2 = chemical_time(&prog, 101_325.0, &z, &[ix("H2")], &mut f, &mut w);
        assert!((h2 - z[ix("H2")] / f[ix("H2")].abs()).abs() < 1e-12 * h2);
        assert!(h2 <= tc);
        // no meaning: no time
        z[n] = 0.0;
        assert!(chemical_time(&prog, 101_325.0, &z, &[], &mut f, &mut w).is_infinite());
    }

    /// The formulas of the fine structures, the versions and the guard.
    #[test]
    fn fine_structures_follow_the_cascade() {
        let e = EdcSection::default();
        let (nu, k, eps) = (1.5e-5, 2.0, 400.0);
        let f = fine_structure(&e, nu, k, eps).unwrap();
        let gl = 2.1377 * (nu * eps / (k * k)).powf(0.25);
        assert!((f.gamma_lambda - gl).abs() < 1e-15);
        assert!((f.fraction - gl * gl).abs() < 1e-15);
        assert!((f.tau - 0.4083 * (nu / eps).sqrt()).abs() < 1e-18);
        assert!((f.kappa - gl * gl / (f.tau * (1.0 - gl * gl))).abs() < 1e-9 * f.kappa);
        assert!(!f.clipped);
        let old = EdcSection {
            version: EdcVersion::V1981,
            ..e.clone()
        };
        let g = fine_structure(&old, nu, k, eps).unwrap();
        assert!((g.fraction - gl * gl * gl).abs() < 1e-15);
        // weak turbulence: γ* is held, κ = 3/τ* at the default guard 0.75
        let w = fine_structure(&e, 1e-3, 1e-4, 1e-2).unwrap();
        assert!(w.clipped && w.fraction == 0.75);
        assert!((w.kappa * w.tau - 3.0).abs() < 1e-12);
        assert!(fine_structure(&e, nu, 0.0, eps).is_none());
        assert!(fine_structure(&e, nu, k, -1.0).is_none());
    }

    /// The eddy dissipation model of the two-step mechanism: the fuel
    /// step is limited by the scarcer of fuel and oxygen, the products
    /// hold it back where there are none, the CO/CO₂ pair is capped by
    /// mixing as a pair, and every rate conserves the mass.
    #[test]
    fn edm_rates_are_mixing_limited_and_conserve_mass() {
        let m = Mechanism::load("westbrook-dryer-2", None).unwrap();
        let prog = m.program();
        let n = m.len();
        let mut y = vec![0.0; n];
        let ix = |s: &str| m.index(s).unwrap();
        y[ix("CH4")] = 0.03;
        y[ix("O2")] = 0.20;
        y[ix("CO2")] = 0.05;
        y[ix("H2O")] = 0.04;
        y[ix("N2")] = 1.0 - 0.32;
        let e = EdmSection {
            kinetic_limit: false,
            ..EdmSection::default()
        };
        let mut w = vec![0.0; n];
        let mut work = vec![0.0; edm_work_len(n)];
        let p = 101_325.0;
        edm_rates(&prog, &e, p, 1500.0, &y, 50.0, &mut w, &mut work);
        let mut c = vec![0.0; n];
        let (rho, _) = kc::concentrations(prog.species, p, 1500.0, &y, &mut c);
        // fuel step: min(C_CH4/1, C_O2/1.5, B ρ Y_P/(W_CO + 2 W_H2O)) with
        // no CO present, Y_P = Y_H2O
        let wco = prog.species[ix("CO")].molar_mass;
        let wh2o = prog.species[ix("H2O")].molar_mass;
        let q1 = 4.0
            * 50.0
            * (c[ix("CH4")])
                .min(c[ix("O2")] / 1.5)
                .min(0.5 * rho * y[ix("H2O")] / (wco + 2.0 * wh2o));
        assert!(
            (-w[ix("CH4")] - q1).abs() < 1e-9 * q1,
            "{} {q1}",
            w[ix("CH4")]
        );
        // mass: Σ W_k ω̇_k = 0
        let mass: f64 = (0..n).map(|k| prog.species[k].molar_mass * w[k]).sum();
        let scale: f64 = (0..n)
            .map(|k| (prog.species[k].molar_mass * w[k]).abs())
            .sum();
        assert!(mass.abs() < 1e-12 * scale);
        // without kinetics the CO₂ dissociation, the reverse of the CO step,
        // does not run: no CO, no change of CO₂ but by the fuel step
        let mut lean = y.clone();
        lean[ix("CH4")] = 0.0;
        lean[ix("N2")] += 0.03;
        edm_rates(&prog, &e, p, 1000.0, &lean, 50.0, &mut w, &mut work);
        assert!(w.iter().all(|x| *x == 0.0), "{w:?}");
        // no products: nothing burns
        let mut fresh = y.clone();
        fresh[ix("CO2")] = 0.0;
        fresh[ix("H2O")] = 0.0;
        fresh[ix("N2")] = 1.0 - 0.23;
        edm_rates(&prog, &e, p, 1500.0, &fresh, 50.0, &mut w, &mut work);
        assert!(w[ix("CH4")] == 0.0);
        // the kinetic limit: cold gas does not react
        let kin = EdmSection::default();
        edm_rates(&prog, &kin, p, 300.0, &y, 50.0, &mut w, &mut work);
        assert!(-w[ix("CH4")] < 1e-12 * q1);
        // the CO oxidation and the CO₂ dissociation are a pair: in burnt
        // gas without CO and with slow mixing the net dissociation is held
        // to the mixing rate of CO₂ towards CO and O₂ (its products, O₂,
        // are there), not to its Arrhenius rate alone
        let mut burnt = vec![0.0; n];
        burnt[ix("O2")] = 0.05;
        burnt[ix("CO2")] = 0.12;
        burnt[ix("H2O")] = 0.10;
        burnt[ix("N2")] = 1.0 - 0.27;
        let slow = 1.0;
        edm_rates(&prog, &kin, p, 2000.0, &burnt, slow, &mut w, &mut work);
        let (rho_b, _) = kc::concentrations(prog.species, p, 2000.0, &burnt, &mut c);
        let wo2 = prog.species[ix("O2")].molar_mass;
        let cap = 4.0 * slow * c[ix("CO2")].min(0.5 * rho_b * burnt[ix("O2")] / (wco + 0.5 * wo2));
        assert!(w[ix("CO")] > 0.0 && w[ix("CO")] <= cap * (1.0 + 1e-12));
        let mass: f64 = (0..n).map(|k| prog.species[k].molar_mass * w[k]).sum();
        assert!(mass.abs() < 1e-12 * cap * wco);
        // reversible reactions are refused
        let jl = Mechanism::load("jones-lindstedt-4", None).unwrap();
        assert!(kin.check(&jl.program(), "jones-lindstedt-4").is_err());
        assert!(kin.check(&prog, "westbrook-dryer-2").is_ok());
    }
}
