//! One-dimensional laminar flames, the flamelets of the tables (stage H2,
//! SF13 brought forward; D360, D364, D365): steady flames on a refined
//! grid with the mechanisms of [`super::mechanism`], mixture-averaged
//! diffusion with the thermal diffusion of the light species (stage H0)
//! or unit Lewis numbers.
//!
//! Four flames, all at one pressure:
//!
//! - `free`: a freely propagating premixed flame. The mass flux ṁ = ρu is
//!   an unknown, fixed by holding the temperature of one point (the
//!   eigenvalue of the flame speed, S_L = ṁ/ρ_u).
//! - `burner`: a burner-stabilised premixed flame with a given mass flux
//!   below ρ_u S_L. The flame sits on the burner and gives it heat: the
//!   flamelets with an enthalpy deficit of the tables.
//! - `counterflow-premixed`: fresh mixture against its own burnt products
//!   at a strain rate (the stretched premixed flamelets of the tables).
//! - `counterflow-diffusion`: fuel against oxidiser at a strain rate (the
//!   non-premixed flamelets).
//!
//! The counterflow flames use the similarity form of the axisymmetric
//! stagnation flow (Kee, Miller, Evans & Dixon-Lewis 1988, 22nd Symp.
//! (Int.) Combust., 1479; Kee, Coltrin & Glarborg 2003, chapter 6): the
//! axial mass flux U = ρu, the radial velocity gradient V = v/r and the
//! pressure-curvature eigenvalue Λ = (1/r) ∂p/∂r,
//!
//! - continuity: dU/dz + 2ρV = 0,
//! - radial momentum: U dV/dz + ρV² = −Λ + d/dz(μ dV/dz),
//! - energy: ρc_p u dT/dz = d/dz(λ dT/dz) − Σ_k j_k c_p,k dT/dz − Σ_k h_k ω̇_k,
//! - species: ρu dY_k/dz = −dj_k/dz + ω̇_k (ω̇_k in kg/(m³ s)),
//!
//! with plug flow at both nozzles (V = 0, the inflow of each species with
//! its diffusive flux). The premixed flames have V = 0 and no Λ. The
//! diffusive fluxes are those of the flow cells of stage H0: mixture-
//! averaged j_k = −ρ D_km (W_k/W̄) dX_k/dz − ρ D_km Θ_k (W_k/W̄) d ln T/dz
//! with the correction velocity that makes Σ j_k = 0 (Kee et al. 1986,
//! SAND86-8246), or j_k = −ρ (λ/(ρ c_p)) dY_k/dz with unit Lewis numbers.
//! Convection is upwind in a conservative cell form, diffusion central on
//! the non-uniform grid, the
//! properties of a mid-point at the mean state of its two points.
//!
//! The global strain rate of an opposed-jet flame (Seshadri & Williams
//! 1978, Int. J. Heat Mass Transfer 21:251) is a = (2 u_O/L)(1 + u_F
//! √ρ_F/(u_O √ρ_O)); with the momenta of the two streams balanced,
//! ρ_F u_F² = ρ_O u_O², it is a = 4 u_O/L, which sets the nozzle
//! velocities of a case.
//!
//! The solution method is [`super::oned`].

use super::equilibrium;
use super::mechanism::{Mechanism, bad};
use super::oned::{self, Problem};
use super::reactor;
use anyhow::Result;
use foehncraft_kernels::chemistry as kc;
use foehncraft_kernels::species as ks;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// The components of a point: U = ρu, V, T, Λ, then the mass fractions.
pub const C_U: usize = 0;
/// V = v/r (1/s).
pub const C_V: usize = 1;
/// T (K).
pub const C_T: usize = 2;
/// Λ (Pa/m²).
pub const C_L: usize = 3;
/// The first mass fraction.
pub const C_Y: usize = 4;

/// The kind of flame.
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum FlameKind {
    /// A freely propagating premixed flame.
    #[default]
    Free,
    /// A burner-stabilised premixed flame with a given mass flux.
    Burner,
    /// Fresh mixture against its burnt products at a strain rate.
    CounterflowPremixed,
    /// Fuel against oxidiser at a strain rate.
    CounterflowDiffusion,
}

impl FlameKind {
    /// A counterflow flame.
    pub fn counterflow(self) -> bool {
        matches!(self, Self::CounterflowPremixed | Self::CounterflowDiffusion)
    }

    /// The name of the kind.
    pub fn name(self) -> &'static str {
        match self {
            Self::Free => "free",
            Self::Burner => "burner",
            Self::CounterflowPremixed => "counterflow-premixed",
            Self::CounterflowDiffusion => "counterflow-diffusion",
        }
    }
}

/// The species transport of a flame.
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum Transport {
    /// Mixture-averaged diffusion coefficients (stage H0).
    #[default]
    MixtureAveraged,
    /// Every species with the thermal diffusivity λ/(ρ c_p).
    UnityLewis,
}

/// The differences of the convection terms.
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum Convection {
    /// Upwind first, then central (second order) on the refined grid.
    #[default]
    Central,
    /// Upwind (first order) only.
    Upwind,
}

/// `[flamelet.grid]`: the grid and its refinement.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct GridSection {
    /// Points of the first grid.
    #[serde(default = "d_points")]
    pub points: usize,
    /// Insert a point where a component changes by more than this
    /// fraction of its range between two points.
    #[serde(default = "d_slope")]
    pub slope: f64,
    /// Insert where the slope changes by more than this fraction of the
    /// range of the slopes.
    #[serde(default = "d_curve")]
    pub curve: f64,
    /// The largest ratio of neighbouring spacings.
    #[serde(default = "d_ratio")]
    pub ratio: f64,
    /// The most points.
    #[serde(default = "d_max_points")]
    pub max_points: usize,
}

fn d_points() -> usize {
    24
}
fn d_slope() -> f64 {
    0.05
}
fn d_curve() -> f64 {
    0.1
}
fn d_ratio() -> f64 {
    3.0
}
fn d_max_points() -> usize {
    800
}

impl Default for GridSection {
    fn default() -> Self {
        Self {
            points: d_points(),
            slope: d_slope(),
            curve: d_curve(),
            ratio: d_ratio(),
            max_points: d_max_points(),
        }
    }
}

/// `[flamelet.check]`: bands the result must meet.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FlameCheck {
    /// The range of the flame speed (m/s, free flames).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub flame_speed: Option<[f64; 2]>,
    /// The range of the consumption speed (m/s).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub consumption_speed: Option<[f64; 2]>,
    /// The range of the largest temperature (K).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_temperature: Option<[f64; 2]>,
    /// The largest relative drift of an element between inflow and
    /// outflow (premixed flames).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub element_drift: Option<f64>,
}

/// `[flamelet]`: one flame.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FlameletSection {
    /// A built-in mechanism or a YAML mechanism file (D103).
    pub mechanism: String,
    /// The flame.
    #[serde(default)]
    pub kind: FlameKind,
    /// Pressure (Pa).
    #[serde(default = "p_std")]
    pub pressure: f64,
    /// The fuel stream (mole fractions).
    pub fuel: BTreeMap<String, f64>,
    /// The oxidiser stream (mole fractions).
    pub oxidiser: BTreeMap<String, f64>,
    /// Premixed flames: the equivalence ratio of the fresh mixture.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub equivalence_ratio: Option<f64>,
    /// Premixed flames: the temperature of the fresh mixture (K).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature: Option<f64>,
    /// Diffusion flames: the temperature of the fuel (K).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fuel_temperature: Option<f64>,
    /// Diffusion flames: the temperature of the oxidiser (K).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub oxidiser_temperature: Option<f64>,
    /// Counterflow flames: the global strain rate (1/s).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub strain_rate: Option<f64>,
    /// Burner flames: the mass flux (kg/(m² s)).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mass_flux: Option<f64>,
    /// The width of the domain (m).
    #[serde(default = "d_width")]
    pub width: f64,
    /// Free flames: the first guess of the flame speed (m/s).
    #[serde(default = "d_guess")]
    pub speed_guess: f64,
    /// Species transport.
    #[serde(default)]
    pub transport: Transport,
    /// Thermal diffusion of the light species (mixture-averaged only).
    #[serde(default)]
    pub soret: bool,
    /// Convection: `"central"` (second order: the flame is first solved
    /// and refined with upwind differences, then solved again with central
    /// ones on that grid and refined further) or `"upwind"` (first order
    /// only; about 1 % fast on lean to stoichiometric hydrogen at the
    /// default grid).
    #[serde(default)]
    pub convection: Convection,
    /// The grid.
    #[serde(default)]
    pub grid: GridSection,
    /// The relative tolerance of the Newton norm.
    #[serde(default = "d_rtol")]
    pub rtol: f64,
    /// Bands the result must meet.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub check: Option<FlameCheck>,
}

fn p_std() -> f64 {
    101_325.0
}
fn d_width() -> f64 {
    0.02
}
fn d_guess() -> f64 {
    0.5
}
fn d_rtol() -> f64 {
    1e-5
}

/// A flamelet case file.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FlameletCase {
    /// The flame.
    pub flamelet: FlameletSection,
}

/// Reads a flamelet case file (TOML with `[flamelet]`); returns the case
/// and the folder relative mechanism files are read from.
pub fn read(path: &std::path::Path) -> Result<(FlameletCase, Option<std::path::PathBuf>)> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| bad("flamelet", format!("{}: {e}", path.display())))?;
    let c: FlameletCase = toml::from_str(&text)
        .map_err(|e| bad("flamelet", format!("{}: {}", path.display(), e.message())))?;
    Ok((c, path.parent().map(std::path::Path::to_path_buf)))
}

/// A stream entering the domain.
#[derive(Debug, Clone, PartialEq)]
pub struct Stream {
    /// Mass fractions.
    pub y: Vec<f64>,
    /// Temperature (K).
    pub t: f64,
}

/// The mole fractions of a map in the order of the mechanism, normalised.
fn mole_vector(m: &Mechanism, map: &BTreeMap<String, f64>, key: &str) -> Result<Vec<f64>> {
    let mut v = vec![0.0; m.len()];
    for (s, x) in map {
        let k = m.index(s).ok_or_else(|| {
            bad(
                key,
                format!("`{s}` is not a species of the mechanism {}", m.name),
            )
        })?;
        if !(*x >= 0.0 && x.is_finite()) {
            return Err(bad(key, format!("the fraction of `{s}` is {x}")));
        }
        v[k] = *x;
    }
    let s: f64 = v.iter().sum();
    if !(s > 0.0) {
        return Err(bad(key, "the fractions sum to zero"));
    }
    Ok(v.iter().map(|x| x / s).collect())
}

/// The fresh mixture of a premixed flame (mass fractions).
pub fn fresh_mixture(m: &Mechanism, s: &FlameletSection) -> Result<Vec<f64>> {
    let phi = s.equivalence_ratio.ok_or_else(|| {
        bad(
            "flamelet.equivalence_ratio",
            "a premixed flame needs `equivalence_ratio`",
        )
    })?;
    let r = reactor::ReactorSection {
        mechanism: s.mechanism.clone(),
        pressure: s.pressure,
        temperature: s.temperature.unwrap_or(300.0),
        end_time: 1.0,
        mole_fractions: None,
        mass_fractions: None,
        equivalence_ratio: Some(phi),
        fuel: Some(s.fuel.clone()),
        oxidiser: Some(s.oxidiser.clone()),
        samples: 1,
        spacing: reactor::Spacing::Linear,
        integrator: reactor::IntegratorSection::default(),
        check: None,
    };
    let x = reactor::mixture(m, &r)?;
    Ok(reactor::mass_of_mole(m, &x))
}

/// Bilger's mixture fraction (Bilger, Stårner & Kee 1990, Combust. Flame
/// 80:135) between the oxidiser and the fuel: Z = (β − β_O)/(β_F − β_O)
/// with β = 2 b_C + b_H/2 − b_O in moles of atoms per kg.
#[derive(Debug, Clone, PartialEq)]
pub struct Bilger {
    /// β per unit mass fraction of each species (mol/kg).
    pub beta: Vec<f64>,
    /// β of the oxidiser and of the fuel.
    pub ends: [f64; 2],
}

impl Bilger {
    /// The coupling function of the mechanism `m` between the mass
    /// fractions of the oxidiser `yo` and of the fuel `yf`.
    pub fn new(m: &Mechanism, yo: &[f64], yf: &[f64]) -> Result<Self> {
        let w = |e: &str| match e {
            "C" => 2.0,
            "H" => 0.5,
            "O" => -1.0,
            _ => 0.0,
        };
        let beta: Vec<f64> = (0..m.len())
            .map(|k| {
                m.elements
                    .iter()
                    .enumerate()
                    .map(|(i, e)| w(e) * m.atoms[i][k])
                    .sum::<f64>()
                    / m.data[k].molar_mass
            })
            .collect();
        let of = |y: &[f64]| y.iter().zip(&beta).map(|(y, b)| y * b).sum::<f64>();
        let ends = [of(yo), of(yf)];
        if !((ends[1] - ends[0]).abs() > 0.0) {
            return Err(bad(
                "flamelet.fuel",
                "the fuel and the oxidiser have the same coupling function: no mixture fraction",
            ));
        }
        Ok(Self { beta, ends })
    }

    /// Z of the mass fractions `y`.
    pub fn of(&self, y: &[f64]) -> f64 {
        let b: f64 = y.iter().zip(&self.beta).map(|(y, b)| y * b).sum();
        (b - self.ends[0]) / (self.ends[1] - self.ends[0])
    }

    /// Z of the stoichiometric mixture (β = 0).
    pub fn stoichiometric(&self) -> f64 {
        -self.ends[0] / (self.ends[1] - self.ends[0])
    }
}

/// The mixture of the streams `a` and `b` at the fraction `z` of `b`
/// (mass), with the temperature of the mixed enthalpy.
pub fn mix(m: &Mechanism, a: &Stream, b: &Stream, z: f64) -> Stream {
    let y: Vec<f64> =
        a.y.iter()
            .zip(&b.y)
            .map(|(p, q)| (1.0 - z) * p + z * q)
            .collect();
    let h =
        (1.0 - z) * equilibrium::enthalpy(m, &a.y, a.t) + z * equilibrium::enthalpy(m, &b.y, b.t);
    Stream {
        t: temperature_of(m, &y, h, (1.0 - z) * a.t + z * b.t),
        y,
    }
}

/// The temperature at which the mass fractions `y` have the enthalpy `h`
/// (J/kg), from the guess `t0`.
pub fn temperature_of(m: &Mechanism, y: &[f64], h: f64, t0: f64) -> f64 {
    let mut t = t0.clamp(150.0, 6000.0);
    for _ in 0..60 {
        let f = equilibrium::enthalpy(m, y, t) - h;
        let cp: f64 = y.iter().zip(&m.data).map(|(y, s)| y * s.cp(t)).sum();
        if !(cp > 0.0) {
            break;
        }
        let dt = -f / cp;
        t = (t + dt).clamp(100.0, 6000.0);
        if dt.abs() < 1e-9 * t {
            break;
        }
    }
    t
}

/// A converged flame on its grid.
#[derive(Debug, Clone, PartialEq, Serialize, schemars::JsonSchema)]
pub struct Profile {
    /// The kind.
    pub kind: FlameKind,
    /// The species of the mechanism.
    pub species: Vec<String>,
    /// Pressure (Pa).
    pub pressure: f64,
    /// Positions (m).
    pub z: Vec<f64>,
    /// Axial mass flux U = ρu (kg/(m² s)).
    pub mass_flux: Vec<f64>,
    /// Axial velocity (m/s).
    pub velocity: Vec<f64>,
    /// Radial velocity gradient V (1/s).
    pub radial: Vec<f64>,
    /// Temperature (K).
    pub temperature: Vec<f64>,
    /// Density (kg/m³).
    pub density: Vec<f64>,
    /// Mass fractions per point.
    pub mass_fractions: Vec<Vec<f64>>,
    /// Net production rates per point (kg/(m³ s)).
    pub production: Vec<Vec<f64>>,
    /// Diffusive mass fluxes per point (kg/(m² s)), the mean of the two
    /// mid-points.
    pub diffusive_flux: Vec<Vec<f64>>,
    /// Heat release rate −Σ h_k ω̇_k (W/m³).
    pub heat_release: Vec<f64>,
    /// Specific heat (J/(kg K)).
    pub cp: Vec<f64>,
    /// Thermal conductivity (W/(m K)).
    pub conductivity: Vec<f64>,
    /// Viscosity (Pa s).
    pub viscosity: Vec<f64>,
    /// Pressure-curvature eigenvalue Λ (Pa/m²).
    pub lambda: f64,
}

/// The result of a flamelet run.
#[derive(Debug, Clone, PartialEq, Serialize, schemars::JsonSchema)]
pub struct FlameResult {
    /// The mechanism.
    pub mechanism: String,
    /// The profile.
    pub profile: Profile,
    /// Free and burner flames: the speed of the fresh gas ṁ/ρ_u (m/s).
    pub flame_speed: Option<f64>,
    /// Premixed flames: the fuel consumption speed ∫ω̇_F dz/(ρ_u (Y_F,u − Y_F,b)) (m/s).
    pub consumption_speed: Option<f64>,
    /// Premixed flames: the thermal thickness (T_b − T_u)/max dT/dz (m).
    pub thermal_thickness: Option<f64>,
    /// Premixed flames: the thermal diffusivity λ/(ρ c_p) of the fresh
    /// mixture (m²/s), for the critical velocity gradient of flashback
    /// S_L²/(Pe_p α) (`[output.flashback]` of a flow case, stage H7).
    pub fresh_thermal_diffusivity: Option<f64>,
    /// The largest temperature (K).
    pub max_temperature: f64,
    /// Premixed flames: the adiabatic equilibrium temperature of the fresh
    /// mixture (K).
    pub equilibrium_temperature: Option<f64>,
    /// Counterflow flames: the global strain rate (1/s).
    pub strain_rate: Option<f64>,
    /// Counterflow premixed flames: the largest −du/dz in the fresh gas
    /// ahead of the flame (1/s).
    pub upstream_strain: Option<f64>,
    /// Diffusion flames: the stoichiometric mixture fraction.
    pub stoichiometric_mixture_fraction: Option<f64>,
    /// Diffusion flames: the scalar dissipation rate 2 (λ/(ρc_p)) |dZ/dz|²
    /// at the stoichiometric mixture fraction (1/s).
    pub stoichiometric_dissipation: Option<f64>,
    /// Premixed flames: the largest relative difference of an element
    /// mass flux between the inflow and the outflow.
    pub element_drift: Option<f64>,
    /// Points of the final grid.
    pub points: usize,
    /// Newton steps, Jacobians, time steps, refinements.
    pub work: [usize; 4],
    /// Wall time (s).
    pub seconds: f64,
}

/// The flame as a problem of [`super::oned`].
pub struct Flame<'m> {
    mech: &'m Mechanism,
    kind: FlameKind,
    p: f64,
    k: usize,
    transport: Transport,
    soret: bool,
    /// Central (second-order) convection instead of upwind.
    pub central: bool,
    /// The left stream (fresh mixture or fuel) and the right one (burnt
    /// products or oxidiser; free and burner flames: the outflow).
    left: Stream,
    right: Stream,
    /// The mass fluxes of the nozzles (counterflow), ṁ of a burner.
    mdot: [f64; 2],
    /// Free flames: the position and temperature of the fixed point.
    fix: Option<(f64, f64)>,
    jfix: usize,
    pairs: Vec<ks::Pair>,
    wilke: Vec<f64>,
    // work
    rho: Vec<f64>,
    cp: Vec<f64>,
    cpk: Vec<f64>,
    hk: Vec<f64>,
    wdot: Vec<f64>,
    xm: Vec<f64>,
    flux: Vec<f64>,
    lam: Vec<f64>,
    mu: Vec<f64>,
    cap: Vec<f64>,
    rwork: Vec<f64>,
}

impl<'m> Flame<'m> {
    /// A flame of `kind` between the streams.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        mech: &'m Mechanism,
        kind: FlameKind,
        p: f64,
        transport: Transport,
        soret: bool,
        left: Stream,
        right: Stream,
        mdot: [f64; 2],
    ) -> Self {
        let k = mech.len();
        let mut pairs = vec![ks::Pair::default(); k * k];
        for a in 0..k {
            for b in 0..k {
                pairs[a * k + b] = ks::pair(&mech.data[a], &mech.data[b]);
            }
        }
        let mut wilke = vec![0.0; k * k];
        ks::wilke_pairs(&mech.data, &mut wilke);
        Self {
            mech,
            kind,
            p,
            k,
            transport,
            soret: soret && transport == Transport::MixtureAveraged,
            central: false,
            left,
            right,
            mdot,
            fix: None,
            jfix: 0,
            pairs,
            wilke,
            rho: vec![],
            cp: vec![],
            cpk: vec![],
            hk: vec![],
            wdot: vec![],
            xm: vec![],
            flux: vec![],
            lam: vec![],
            mu: vec![],
            cap: vec![],
            rwork: vec![0.0; kc::rates_work_len(k) + k],
        }
    }

    fn sized(&mut self, n: usize) {
        let k = self.k;
        if self.rho.len() != n {
            self.rho = vec![0.0; n];
            self.cp = vec![0.0; n];
            self.cpk = vec![0.0; n * k];
            self.hk = vec![0.0; n * k];
            self.wdot = vec![0.0; n * k];
            self.xm = vec![0.0; n * k];
            self.flux = vec![0.0; n.saturating_sub(1) * k];
            self.lam = vec![0.0; n.saturating_sub(1)];
            self.mu = vec![0.0; n.saturating_sub(1)];
            self.cap = vec![0.0; n * (C_Y + k)];
        }
    }

    /// The point properties and the mid-point fluxes of the state `x`.
    fn properties(&mut self, z: &[f64], x: &[f64]) {
        let (n, k) = (z.len(), self.k);
        let nv = C_Y + k;
        self.sized(n);
        let sp = &self.mech.data;
        let prog = self.mech.program();
        let (cbuf, rest) = self.rwork.split_at_mut(k);
        let mut wd = vec![0.0; k];
        for j in 0..n {
            let t = x[j * nv + C_T].max(100.0);
            let y = &x[j * nv + C_Y..(j + 1) * nv];
            let (rho, wbar) = kc::concentrations(sp, self.p, t, y, cbuf);
            self.rho[j] = rho;
            let mut cp = 0.0;
            for i in 0..k {
                let c = sp[i].cp(t);
                self.cpk[j * k + i] = c;
                self.hk[j * k + i] = ks::R * t * sp[i].h_over_rt(t) / sp[i].molar_mass;
                cp += y[i] * c;
                self.xm[j * k + i] = y[i] * wbar / sp[i].molar_mass;
            }
            self.cp[j] = cp;
            kc::rates(&prog, t, cbuf, &mut wd, None, None, rest);
            for i in 0..k {
                self.wdot[j * k + i] = wd[i] * sp[i].molar_mass;
            }
        }
        let mut ym = vec![0.0; k];
        let mut d = vec![0.0; k];
        let mut th = vec![0.0; k];
        for j in 0..n.saturating_sub(1) {
            let (a, b) = (j * nv, (j + 1) * nv);
            let t = 0.5 * (x[a + C_T] + x[b + C_T]).max(200.0);
            for i in 0..k {
                ym[i] = 0.5 * (x[a + C_Y + i] + x[b + C_Y + i]);
            }
            let mix = ks::mixture_with(sp, &self.wilke, &ym, t);
            self.lam[j] = mix.conductivity;
            self.mu[j] = mix.viscosity;
            let wbar = mix.molar_mass;
            let rho = self.p * wbar / (ks::R * t);
            let h = z[j + 1] - z[j];
            match self.transport {
                Transport::UnityLewis => {
                    let dth = mix.conductivity / (rho * mix.cp);
                    for i in 0..k {
                        self.flux[j * k + i] = -rho * dth * (x[b + C_Y + i] - x[a + C_Y + i]) / h;
                    }
                }
                Transport::MixtureAveraged => {
                    ks::mixture_diffusion(
                        sp,
                        &self.pairs,
                        &ym,
                        t,
                        self.p,
                        &mut d,
                        self.soret.then_some(&mut th[..]),
                    );
                    let dlnt = (x[b + C_T].max(100.0) / x[a + C_T].max(100.0)).ln() / h;
                    for i in 0..k {
                        let wk = sp[i].molar_mass / wbar;
                        let dx = (self.xm[(j + 1) * k + i] - self.xm[j * k + i]) / h;
                        let mut f = -rho * d[i] * wk * dx;
                        if self.soret {
                            f -= rho * d[i] * th[i] * wk * dlnt;
                        }
                        self.flux[j * k + i] = f;
                    }
                }
            }
            // the correction velocity: Σ j_k = 0
            let s: f64 = (0..k).map(|i| self.flux[j * k + i]).sum();
            let ysum: f64 = ym.iter().map(|v| v.max(0.0)).sum::<f64>().max(1e-30);
            for (i, y) in ym.iter().take(k).enumerate() {
                self.flux[j * k + i] -= y.max(0.0) / ysum * s;
            }
        }
    }

    fn set_fix(&mut self, z: &[f64]) {
        if let Some((zf, _)) = self.fix {
            self.jfix = z
                .iter()
                .enumerate()
                .min_by(|a, b| (a.1 - zf).abs().total_cmp(&(b.1 - zf).abs()))
                .map_or(0, |p| p.0);
        }
    }
}

impl Problem for Flame<'_> {
    fn nv(&self) -> usize {
        C_Y + self.k
    }

    fn residual(&mut self, z: &[f64], x: &[f64], f: &mut [f64]) {
        self.properties(z, x);
        let (n, k) = (z.len(), self.k);
        let nv = C_Y + k;
        let cf = self.kind.counterflow();
        for v in self.cap.iter_mut() {
            *v = 0.0;
        }
        for j in 0..n {
            let r = j * nv;
            let u = x[r + C_U];
            let t = x[r + C_T];
            // U: continuity or the eigenvalue chain of the flame speed
            f[r + C_U] = match self.kind {
                FlameKind::Burner => u - self.mdot[0],
                FlameKind::Free => {
                    if j < self.jfix {
                        u - x[r + nv + C_U]
                    } else if j == self.jfix {
                        t - self.fix.map_or(t, |p| p.1)
                    } else {
                        u - x[r - nv + C_U]
                    }
                }
                // the left nozzle, then the continuity between j − 1 and j
                _ => {
                    if j == 0 {
                        u - self.mdot[0]
                    } else {
                        -(u - x[r - nv + C_U]) / (z[j] - z[j - 1])
                            - (self.rho[j] * x[r + C_V] + self.rho[j - 1] * x[r - nv + C_V])
                    }
                }
            };
            // Λ: one value (Λ_{j+1} − Λ_j = 0), and in the slot of the last
            // point the mass flux of the right nozzle; so each point's own
            // rows hold each of its unknowns and the diagonal blocks of the
            // block-tridiagonal Jacobian are regular
            f[r + C_L] = if cf {
                if j + 1 < n {
                    x[r + nv + C_L] - x[r + C_L]
                } else {
                    u + self.mdot[1]
                }
            } else {
                x[r + C_L]
            };
            if j == 0 || j + 1 == n {
                // boundaries
                let (s, m_in) = if j == 0 {
                    (&self.left, u)
                } else {
                    (&self.right, u)
                };
                if j == 0 || cf {
                    f[r + C_T] = t - s.t;
                    f[r + C_V] = x[r + C_V];
                    for i in 0..k {
                        // the inflow of the species: (U Y + j)(boundary) = U Y_in
                        let jb = if j == 0 {
                            self.flux[i]
                        } else {
                            self.flux[(j - 1) * k + i]
                        };
                        f[r + C_Y + i] = m_in * s.y[i] - (u * x[r + C_Y + i] + jb);
                    }
                } else {
                    // the outflow of a premixed flame: zero gradients
                    f[r + C_T] = t - x[r - nv + C_T];
                    f[r + C_V] = x[r + C_V];
                    for i in 0..k {
                        f[r + C_Y + i] = x[r + C_Y + i] - x[r - nv + C_Y + i];
                    }
                }
                continue;
            }
            let (hm, hp) = (z[j] - z[j - 1], z[j + 1] - z[j]);
            let dz = 0.5 * (hm + hp);
            // convection in the form ρu dφ/dz = d(ρuφ)/dz − φ d(ρu)/dz with
            // the upwind value of each face of the cell [z_{j−½}, z_{j+½}]:
            // conservative, so that a planar flame keeps its elements
            // exactly on any grid (the point form U (φ_j − φ_{j−1})/h_{j−1}
            // loses them where the spacing changes)
            let (um, upf) = (0.5 * (x[r - nv + C_U] + u), 0.5 * (u + x[r + nv + C_U]));
            let central = self.central;
            let ddz = |c: usize| {
                let (dp, dm) = (x[r + nv + c] - x[r + c], x[r + c] - x[r - nv + c]);
                if central {
                    return 0.5 * (upf * dp + um * dm) / dz;
                }
                let fp = if upf >= 0.0 { 0.0 } else { upf * dp };
                let fm = if um >= 0.0 { um * dm } else { 0.0 };
                (fp + fm) / dz
            };
            let rho = self.rho[j];
            // species
            for i in 0..k {
                let jp = self.flux[j * k + i];
                let jm = self.flux[(j - 1) * k + i];
                f[r + C_Y + i] = -ddz(C_Y + i) - (jp - jm) / dz + self.wdot[j * k + i];
                self.cap[r + C_Y + i] = rho;
            }
            // energy
            let dtc = (x[r + nv + C_T] - x[r - nv + C_T]) / (hm + hp);
            let cond = (self.lam[j] * (x[r + nv + C_T] - t) / hp
                - self.lam[j - 1] * (t - x[r - nv + C_T]) / hm)
                / dz;
            let mut sflux = 0.0;
            let mut heat = 0.0;
            for i in 0..k {
                let jbar = 0.5 * (self.flux[j * k + i] + self.flux[(j - 1) * k + i]);
                sflux += jbar * self.cpk[j * k + i];
                heat += self.hk[j * k + i] * self.wdot[j * k + i];
            }
            f[r + C_T] = -self.cp[j] * ddz(C_T) + cond - sflux * dtc - heat;
            self.cap[r + C_T] = rho * self.cp[j];
            // radial momentum
            if cf {
                let vv = x[r + C_V];
                let visc = (self.mu[j] * (x[r + nv + C_V] - vv) / hp
                    - self.mu[j - 1] * (vv - x[r - nv + C_V]) / hm)
                    / dz;
                f[r + C_V] = -ddz(C_V) - rho * vv * vv - x[r + C_L] + visc;
                self.cap[r + C_V] = rho;
            } else {
                f[r + C_V] = x[r + C_V];
            }
        }
    }

    fn capacity(&self, j: usize, v: usize) -> f64 {
        self.cap[j * (C_Y + self.k) + v]
    }

    fn atol(&self, v: usize) -> f64 {
        match v {
            C_U => 1e-9,
            C_V => 1e-6,
            C_T => 1e-6,
            C_L => 1e-6,
            _ => 1e-10,
        }
    }

    fn bounds(&self, v: usize) -> (f64, f64) {
        match v {
            C_T => (200.0, 6000.0),
            C_U | C_V | C_L => (-1e20, 1e20),
            _ => (-1e-5, 1.1),
        }
    }

    fn refine_components(&self) -> Vec<usize> {
        let mut v = vec![C_T];
        if self.kind.counterflow() {
            v.push(C_U);
            v.push(C_V);
        }
        v.extend(C_Y..C_Y + self.k);
        v
    }

    fn grid_changed(&mut self, z: &[f64]) {
        self.set_fix(z);
    }

    fn negligible(&self, v: usize, max_abs: f64) -> bool {
        v >= C_Y && max_abs < 1e-6
    }

    fn set_central(&mut self, on: bool) {
        self.central = on;
    }

    fn central(&self) -> bool {
        self.central
    }
}

/// The state and grid of a flame to start from.
#[derive(Debug, Clone, PartialEq)]
pub struct Start {
    /// Positions.
    pub z: Vec<f64>,
    /// The state, `C_Y + K` per point.
    pub x: Vec<f64>,
    /// Solved with central differences.
    pub central: bool,
}

impl Start {
    /// The start of a counterflow flame at the strain rate `a` from this
    /// one at `a0` on a domain `width/width0` as wide (the similarity
    /// scaling of strain continuation): z by the width ratio, U = ρu by
    /// (a/a0)·(width/width0), V = v/r by a/a0, Λ by (a/a0)²; temperature
    /// and mass fractions kept.
    pub fn scaled(&self, k: usize, a0: f64, a: f64, width0: f64, width: f64) -> Start {
        let nv = C_Y + k;
        let (ra, rl) = (a / a0, width / width0);
        let mut x = self.x.clone();
        for p in x.chunks_exact_mut(nv) {
            p[C_U] *= ra * rl;
            p[C_V] *= ra;
            p[C_L] *= ra * ra;
        }
        Start {
            z: self.z.iter().map(|z| z * rl).collect(),
            x,
            central: self.central,
        }
    }
}

/// The prepared flame of a section: streams, mass fluxes and first state.
pub struct Setup {
    /// The mechanism.
    pub mech: Mechanism,
    /// The left and right streams.
    pub left: Stream,
    /// The right stream.
    pub right: Stream,
    /// Nozzle mass fluxes (counterflow) or the burner's mass flux.
    pub mdot: [f64; 2],
    /// Premixed: the adiabatic equilibrium temperature.
    pub t_eq: Option<f64>,
    /// The fresh density (premixed) (kg/m³).
    pub rho_u: Option<f64>,
}

fn density(m: &Mechanism, s: &Stream, p: f64) -> f64 {
    let w: f64 = 1.0
        / s.y
            .iter()
            .zip(&m.data)
            .map(|(y, d)| y / d.molar_mass)
            .sum::<f64>();
    p * w / (ks::R * s.t)
}

/// The nozzle mass fluxes of a counterflow at the global strain `a` over
/// the width `l` with balanced momenta.
pub fn nozzle_mass_fluxes(rho_l: f64, rho_r: f64, a: f64, l: f64) -> [f64; 2] {
    let u_r = a * l / 4.0;
    let u_l = u_r * (rho_r / rho_l).sqrt();
    [rho_l * u_l, rho_r * u_r]
}

/// The streams and mass fluxes of a section.
pub fn setup(s: &FlameletSection, base: Option<&std::path::Path>) -> Result<Setup> {
    if !(s.pressure > 0.0 && s.pressure.is_finite() && s.width > 0.0 && s.width.is_finite()) {
        return Err(bad("flamelet", "pressure and width must be finite and > 0"));
    }
    if s.grid.points < 5 || s.grid.max_points < s.grid.points || s.grid.max_points > 5000 {
        return Err(bad(
            "flamelet.grid",
            "points must be ≥ 5 and max_points between points and 5000",
        ));
    }
    if !(s.grid.slope > 0.0 && s.grid.curve > 0.0 && s.grid.ratio >= 1.5) {
        return Err(bad(
            "flamelet.grid",
            "slope and curve must be > 0, ratio ≥ 1.5",
        ));
    }
    if !(s.rtol > 0.0 && s.rtol < 1e-2) {
        return Err(bad("flamelet.rtol", "rtol must lie in (0, 0.01)"));
    }
    let mech = Mechanism::load(&s.mechanism, base)?;
    let p = s.pressure;
    match s.kind {
        FlameKind::Free | FlameKind::Burner | FlameKind::CounterflowPremixed => {
            let t_u = s.temperature.ok_or_else(|| {
                bad(
                    "flamelet.temperature",
                    "a premixed flame needs the fresh `temperature`",
                )
            })?;
            if !(t_u > 0.0 && t_u.is_finite()) {
                return Err(bad("flamelet.temperature", "must be > 0"));
            }
            let y_u = fresh_mixture(&mech, s)?;
            let eq = equilibrium::hp(&mech, &y_u, t_u, p)?;
            let left = Stream { y: y_u, t: t_u };
            let right = Stream {
                y: eq.mass_fractions.clone(),
                t: eq.temperature,
            };
            let rho_u = density(&mech, &left, p);
            let mdot = match s.kind {
                FlameKind::Burner => {
                    let m = s.mass_flux.ok_or_else(|| {
                        bad("flamelet.mass_flux", "a burner flame needs `mass_flux`")
                    })?;
                    if !(m > 0.0 && m.is_finite()) {
                        return Err(bad("flamelet.mass_flux", "must be > 0"));
                    }
                    [m, 0.0]
                }
                FlameKind::CounterflowPremixed => {
                    let a = strain(s)?;
                    nozzle_mass_fluxes(rho_u, density(&mech, &right, p), a, s.width)
                }
                _ => [rho_u * s.speed_guess, 0.0],
            };
            Ok(Setup {
                left,
                right,
                mdot,
                t_eq: Some(eq.temperature),
                rho_u: Some(rho_u),
                mech,
            })
        }
        FlameKind::CounterflowDiffusion => {
            let tf = s.fuel_temperature.or(s.temperature).ok_or_else(|| {
                bad(
                    "flamelet.fuel_temperature",
                    "a diffusion flame needs `fuel_temperature`",
                )
            })?;
            let to = s.oxidiser_temperature.or(s.temperature).ok_or_else(|| {
                bad(
                    "flamelet.oxidiser_temperature",
                    "a diffusion flame needs `oxidiser_temperature`",
                )
            })?;
            if !(tf > 0.0 && to > 0.0 && tf.is_finite() && to.is_finite()) {
                return Err(bad("flamelet", "the stream temperatures must be > 0"));
            }
            let yf = reactor::mass_of_mole(&mech, &mole_vector(&mech, &s.fuel, "flamelet.fuel")?);
            let yo = reactor::mass_of_mole(
                &mech,
                &mole_vector(&mech, &s.oxidiser, "flamelet.oxidiser")?,
            );
            let left = Stream { y: yf, t: tf };
            let right = Stream { y: yo, t: to };
            let a = strain(s)?;
            let mdot = nozzle_mass_fluxes(
                density(&mech, &left, p),
                density(&mech, &right, p),
                a,
                s.width,
            );
            Ok(Setup {
                left,
                right,
                mdot,
                t_eq: None,
                rho_u: None,
                mech,
            })
        }
    }
}

fn strain(s: &FlameletSection) -> Result<f64> {
    let a = s.strain_rate.ok_or_else(|| {
        bad(
            "flamelet.strain_rate",
            "a counterflow flame needs `strain_rate`",
        )
    })?;
    if !(a > 0.0 && a.is_finite()) {
        return Err(bad("flamelet.strain_rate", "must be > 0"));
    }
    Ok(a)
}

/// The first state of a flame: ramps between the streams (premixed) or
/// the mixing line with the equilibrium of the stoichiometric mixture at
/// the stoichiometric mixture fraction (diffusion).
pub fn first_state(
    su: &Setup,
    kind: FlameKind,
    p: f64,
    width: f64,
    points: usize,
    speed_guess: f64,
) -> Result<(Start, Option<(f64, f64)>)> {
    let m = &su.mech;
    let k = m.len();
    let nv = C_Y + k;
    let mut z: Vec<f64> = (0..points)
        .map(|j| width * j as f64 / (points - 1) as f64)
        .collect();
    let (l, r) = (&su.left, &su.right);
    let rho_l = density(m, l, p);
    let rho_r = density(m, r, p);
    let mut fix = None;
    let ramp = |z: f64, a: f64, b: f64| ((z - a) / (b - a)).clamp(0.0, 1.0);
    let mut x = Vec::with_capacity(points * nv);
    match kind {
        FlameKind::Free | FlameKind::Burner | FlameKind::CounterflowPremixed => {
            let (z1, z2) = match kind {
                FlameKind::Burner => (0.05 * width, 0.25 * width),
                _ => (0.25 * width, 0.45 * width),
            };
            if kind == FlameKind::Free {
                let zf = z1 + 0.25 * (z2 - z1);
                let tf = l.t + 0.25 * (r.t - l.t);
                z.push(zf);
                z.sort_by(f64::total_cmp);
                z.dedup();
                fix = Some((zf, tf));
            }
            let u0 = match kind {
                FlameKind::Free => rho_l * speed_guess,
                _ => su.mdot[0],
            };
            let rho_m = 0.5 * (rho_l + rho_r);
            let v0 = (su.mdot[0] + su.mdot[1]) / (2.0 * rho_m * width);
            for &zz in &z {
                let w = ramp(zz, z1, z2);
                let u = if kind == FlameKind::CounterflowPremixed {
                    su.mdot[0] + (-su.mdot[1] - su.mdot[0]) * zz / width
                } else {
                    u0
                };
                x.push(u);
                x.push(if kind == FlameKind::CounterflowPremixed {
                    v0
                } else {
                    0.0
                });
                x.push(l.t + w * (r.t - l.t));
                x.push(if kind == FlameKind::CounterflowPremixed {
                    -rho_r * v0 * v0
                } else {
                    0.0
                });
                for i in 0..k {
                    x.push(l.y[i] + w * (r.y[i] - l.y[i]));
                }
            }
        }
        FlameKind::CounterflowDiffusion => {
            let bil = Bilger::new(m, &r.y, &l.y)?;
            let zst = bil.stoichiometric();
            let mst = mix(m, r, l, zst);
            let eq = equilibrium::hp(m, &mst.y, mst.t, p)?;
            let rho_m = 0.5 * (rho_l + rho_r);
            let v0 = (su.mdot[0] + su.mdot[1]) / (2.0 * rho_m * width);
            let delta = 0.12 * width;
            for &zz in &z {
                // Z from 1 at the fuel nozzle to 0 at the oxidiser nozzle
                let zf = 0.5 * libm_erfc((zz - 0.5 * width) / delta);
                let (y, t): (Vec<f64>, f64) = if zf <= zst {
                    let w = zf / zst;
                    (
                        (0..k)
                            .map(|i| r.y[i] + w * (eq.mass_fractions[i] - r.y[i]))
                            .collect(),
                        r.t + w * (eq.temperature - r.t),
                    )
                } else {
                    let w = (zf - zst) / (1.0 - zst);
                    (
                        (0..k)
                            .map(|i| eq.mass_fractions[i] + w * (l.y[i] - eq.mass_fractions[i]))
                            .collect(),
                        eq.temperature + w * (l.t - eq.temperature),
                    )
                };
                x.push(su.mdot[0] + (-su.mdot[1] - su.mdot[0]) * zz / width);
                x.push(v0);
                x.push(t);
                x.push(-rho_r * v0 * v0);
                x.extend(y);
            }
        }
    }
    Ok((
        Start {
            z,
            x,
            central: false,
        },
        fix,
    ))
}

/// erfc(x) (Numerical Recipes' Chebyshev fit, relative error < 1.2e-7).
fn libm_erfc(x: f64) -> f64 {
    let z = x.abs();
    let t = 1.0 / (1.0 + 0.5 * z);
    let r = t
        * (-z * z - 1.26551223
            + t * (1.00002368
                + t * (0.37409196
                    + t * (0.09678418
                        + t * (-0.18628806
                            + t * (0.27886807
                                + t * (-1.13520398
                                    + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277)))))))))
            .exp();
    if x >= 0.0 { r } else { 2.0 - r }
}

/// The settings of the solver of a section.
fn settings(s: &FlameletSection) -> oned::Settings {
    oned::Settings {
        rtol: s.rtol,
        slope: s.grid.slope,
        curve: s.grid.curve,
        ratio: s.grid.ratio,
        max_points: s.grid.max_points,
        ..oned::Settings::default()
    }
}

/// Solves the flame of `s` from `start` (or from the first state of the
/// section). Returns the profile, the solver's work and the final state.
pub fn solve(
    s: &FlameletSection,
    su: &Setup,
    start: Option<&Start>,
) -> Result<(Profile, [usize; 4], Start)> {
    let (first, fix0) = first_state(
        su,
        s.kind,
        s.pressure,
        s.width,
        s.grid.points,
        s.speed_guess,
    )?;
    let mut fl = Flame::new(
        &su.mech,
        s.kind,
        s.pressure,
        s.transport,
        s.soret,
        su.left.clone(),
        su.right.clone(),
        su.mdot,
    );
    let st = start.unwrap_or(&first);
    if s.kind == FlameKind::Free {
        fl.fix = match start {
            // keep the fixed point of the start: the point where it crosses
            // the fixed temperature of the first state
            Some(st0) => {
                let nv = C_Y + su.mech.len();
                let tf = fix0.map_or(0.0, |f| f.1);
                let jf = (0..st0.z.len())
                    .find(|&j| st0.x[j * nv + C_T] >= tf)
                    .unwrap_or(0);
                Some((st0.z[jf], st0.x[jf * nv + C_T]))
            }
            None => fix0,
        };
        fl.set_fix(&st.z);
    }
    // a start that was solved with central differences can go there at once
    fl.central = s.convection == Convection::Central && start.is_some_and(|st| st.central);
    let mut sol = oned::Solver::new(&mut fl, st.z.clone(), st.x.clone(), settings(s));
    let mut res = sol.solve();
    let mut central = sol.problem_central();
    if res.is_err() && central {
        // the central start failed: from the start with upwind differences
        sol.set_central(false);
        sol.z.clone_from(&st.z);
        sol.x.clone_from(&st.x);
        res = sol.solve();
        central = false;
    }
    if res.is_ok() && s.convection == Convection::Central && !central {
        let (z0, x0) = (sol.z.clone(), sol.x.clone());
        sol.set_central(true);
        match sol.solve() {
            Ok(()) => central = true,
            Err(_) => {
                // keep the upwind flame
                sol.set_central(false);
                sol.z = z0;
                sol.x = x0;
                sol.problem.grid_changed(&sol.z.clone());
            }
        }
    }
    let work = [
        sol.stats.newton,
        sol.stats.jacobians,
        sol.stats.time_steps,
        sol.stats.refinements,
    ];
    let (z, x) = (sol.z.clone(), sol.x.clone());
    drop(sol);
    fl.central = central;
    res.map_err(|e| {
        crate::diag::err(
            crate::diag::Diagnostic::new(
                crate::diag::CHEMISTRY_INTEGRATOR,
                format!("the {} flamelet did not converge: {e}", s.kind.name()),
            )
            .key("flamelet"),
        )
    })?;
    let prof = fl.profile(&z, &x);
    Ok((prof, work, Start { z, x, central }))
}

impl Flame<'_> {
    /// The profile of the state `x` on `z`.
    pub fn profile(&mut self, z: &[f64], x: &[f64]) -> Profile {
        self.properties(z, x);
        let (n, k) = (z.len(), self.k);
        let nv = C_Y + k;
        let sp = &self.mech.data;
        let mut prof = Profile {
            kind: self.kind,
            species: self.mech.species.clone(),
            pressure: self.p,
            z: z.to_vec(),
            mass_flux: vec![],
            velocity: vec![],
            radial: vec![],
            temperature: vec![],
            density: vec![],
            mass_fractions: vec![],
            production: vec![],
            diffusive_flux: vec![],
            heat_release: vec![],
            cp: vec![],
            conductivity: vec![],
            viscosity: vec![],
            lambda: x[C_L],
        };
        for j in 0..n {
            let r = j * nv;
            let t = x[r + C_T];
            let y: Vec<f64> = x[r + C_Y..r + nv].to_vec();
            let mix = ks::mixture_with(sp, &self.wilke, &y, t);
            prof.mass_flux.push(x[r + C_U]);
            prof.velocity.push(x[r + C_U] / self.rho[j]);
            prof.radial.push(x[r + C_V]);
            prof.temperature.push(t);
            prof.density.push(self.rho[j]);
            prof.production.push(self.wdot[j * k..(j + 1) * k].to_vec());
            prof.heat_release.push(
                -(0..k)
                    .map(|i| self.hk[j * k + i] * self.wdot[j * k + i])
                    .sum::<f64>(),
            );
            let fl: Vec<f64> = (0..k)
                .map(|i| {
                    let a = if j > 0 {
                        self.flux[(j - 1) * k + i]
                    } else {
                        self.flux[i]
                    };
                    let b = if j + 1 < n {
                        self.flux[j * k + i]
                    } else {
                        self.flux[(j - 1) * k + i]
                    };
                    0.5 * (a + b)
                })
                .collect();
            prof.diffusive_flux.push(fl);
            prof.mass_fractions.push(y);
            prof.cp.push(mix.cp);
            prof.conductivity.push(mix.conductivity);
            prof.viscosity.push(mix.viscosity);
        }
        prof
    }
}

/// Runs the flame of a case.
pub fn run(case: &FlameletCase, base: Option<&std::path::Path>) -> Result<FlameResult> {
    let s = &case.flamelet;
    let started = std::time::Instant::now();
    let su = setup(s, base)?;
    let (prof, work, _) = solve(s, &su, None)?;
    Ok(result(s, &su, prof, work, started.elapsed().as_secs_f64()))
}

/// The derived quantities of a converged flame.
pub fn result(
    s: &FlameletSection,
    su: &Setup,
    prof: Profile,
    work: [usize; 4],
    seconds: f64,
) -> FlameResult {
    let m = &su.mech;
    let n = prof.z.len();
    let tmax = prof.temperature.iter().copied().fold(f64::MIN, f64::max);
    let premixed = s.kind != FlameKind::CounterflowDiffusion;
    let trap = |f: &dyn Fn(usize) -> f64| -> f64 {
        (0..n - 1)
            .map(|j| 0.5 * (f(j) + f(j + 1)) * (prof.z[j + 1] - prof.z[j]))
            .sum()
    };
    let mut out = FlameResult {
        mechanism: m.name.clone(),
        flame_speed: None,
        consumption_speed: None,
        thermal_thickness: None,
        fresh_thermal_diffusivity: None,
        max_temperature: tmax,
        equilibrium_temperature: su.t_eq,
        strain_rate: s.kind.counterflow().then(|| s.strain_rate.unwrap_or(0.0)),
        upstream_strain: None,
        stoichiometric_mixture_fraction: None,
        stoichiometric_dissipation: None,
        element_drift: None,
        points: n,
        work,
        seconds,
        profile: prof.clone(),
    };
    if premixed {
        let rho_u = su.rho_u.unwrap_or(1.0);
        if matches!(s.kind, FlameKind::Free | FlameKind::Burner) {
            out.flame_speed = Some(prof.mass_flux[0] / rho_u);
        }
        // the fuel: the species of the fuel stream with the largest share
        let fuel = s
            .fuel
            .iter()
            .max_by(|a, b| a.1.total_cmp(b.1))
            .and_then(|(nm, _)| m.index(nm));
        if let Some(f) = fuel {
            let yu = su.left.y[f];
            let yb = match s.kind {
                FlameKind::CounterflowPremixed => su.right.y[f],
                _ => prof.mass_fractions[n - 1][f],
            };
            let burnt = trap(&|j| -prof.production[j][f]);
            if yu - yb > 0.0 {
                out.consumption_speed = Some(burnt / (rho_u * (yu - yb)));
            }
        }
        let t_u = su.left.t;
        let t_b = match s.kind {
            FlameKind::CounterflowPremixed => tmax,
            _ => prof.temperature[n - 1],
        };
        let gmax = (0..n - 1)
            .map(|j| {
                (prof.temperature[j + 1] - prof.temperature[j]).abs() / (prof.z[j + 1] - prof.z[j])
            })
            .fold(0.0, f64::max);
        if gmax > 0.0 {
            out.thermal_thickness = Some((t_b - t_u) / gmax);
        }
        let a_u = prof.conductivity[0] / (prof.density[0] * prof.cp[0]);
        if a_u.is_finite() && a_u > 0.0 {
            out.fresh_thermal_diffusivity = Some(a_u);
        }
        if s.kind == FlameKind::CounterflowPremixed {
            let lim = t_u + 0.05 * (tmax - t_u);
            let mut best: f64 = 0.0;
            for j in 0..n - 1 {
                if prof.temperature[j + 1] > lim {
                    break;
                }
                let d = -(prof.velocity[j + 1] - prof.velocity[j]) / (prof.z[j + 1] - prof.z[j]);
                best = best.max(d);
            }
            out.upstream_strain = Some(best);
        }
        if matches!(s.kind, FlameKind::Free | FlameKind::Burner) {
            // element mass fluxes at inflow and outflow: (U Y + j)
            let e_in = equilibrium::elements_of(m, &su.left.y);
            let last = n - 1;
            let tot: Vec<f64> = (0..m.len())
                .map(|i| {
                    prof.mass_flux[last] * prof.mass_fractions[last][i]
                        + prof.diffusive_flux[last][i]
                })
                .collect();
            let mf = prof.mass_flux[0];
            let e_out = equilibrium::elements_of(m, &tot);
            let drift = e_in
                .iter()
                .zip(&e_out)
                .filter(|(a, _)| **a > 1e-12)
                .map(|(a, b)| ((b / mf - a) / a).abs())
                .fold(0.0, f64::max);
            out.element_drift = Some(drift);
        }
    } else if let Ok(bil) = Bilger::new(m, &su.right.y, &su.left.y) {
        let zst = bil.stoichiometric();
        out.stoichiometric_mixture_fraction = Some(zst);
        let zz: Vec<f64> = prof.mass_fractions.iter().map(|y| bil.of(y)).collect();
        for j in 0..n - 1 {
            if (zz[j] - zst) * (zz[j + 1] - zst) <= 0.0 {
                let h = prof.z[j + 1] - prof.z[j];
                let g = (zz[j + 1] - zz[j]) / h;
                let d = 0.5
                    * (prof.conductivity[j] / (prof.density[j] * prof.cp[j])
                        + prof.conductivity[j + 1] / (prof.density[j + 1] * prof.cp[j + 1]));
                out.stoichiometric_dissipation = Some(2.0 * d * g * g);
                break;
            }
        }
    }
    out
}

/// The bands of `check` not met by `r`, one line each.
pub fn failures(check: &FlameCheck, r: &FlameResult) -> Vec<String> {
    let mut out = Vec::new();
    let band = |name: &str, v: Option<f64>, b: Option<[f64; 2]>, out: &mut Vec<String>| {
        if let Some([lo, hi]) = b {
            match v {
                Some(x) if x >= lo && x <= hi => {}
                Some(x) => out.push(format!("{name} {x:.5} outside [{lo}, {hi}]")),
                None => out.push(format!("no {name}")),
            }
        }
    };
    band("flame speed", r.flame_speed, check.flame_speed, &mut out);
    band(
        "consumption speed",
        r.consumption_speed,
        check.consumption_speed,
        &mut out,
    );
    band(
        "largest temperature",
        Some(r.max_temperature),
        check.max_temperature,
        &mut out,
    );
    if let Some(b) = check.element_drift {
        match r.element_drift {
            Some(d) if d <= b => {}
            Some(d) => out.push(format!("element drift {d:.3e} above {b}")),
            None => out.push("no element drift".into()),
        }
    }
    out
}

/// The CSV text of a profile: z, u, U, V, T, ρ, heat release, then the
/// mole fractions.
pub fn csv(p: &Profile, m: &Mechanism) -> String {
    let mut s = String::from("z,velocity,mass_flux,radial,temperature,density,heat_release");
    for n in &p.species {
        s.push_str(&format!(",X_{n}"));
    }
    s.push('\n');
    for j in 0..p.z.len() {
        s.push_str(&format!(
            "{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e}",
            p.z[j],
            p.velocity[j],
            p.mass_flux[j],
            p.radial[j],
            p.temperature[j],
            p.density[j],
            p.heat_release[j]
        ));
        for x in reactor::mole_of_mass(m, &p.mass_fractions[j]) {
            s.push_str(&format!(",{x:.9e}"));
        }
        s.push('\n');
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The similarity scaling of strain continuation: positions by the
    /// width ratio, U by (a/a0)(w/w0), V by a/a0, Λ by (a/a0)², the state
    /// kept; scaling back restores the start.
    #[test]
    fn strain_scaling_follows_similarity() {
        let k = 2;
        let nv = C_Y + k;
        let x: Vec<f64> = (0..3 * nv).map(|i| 1.0 + i as f64).collect();
        let s = Start {
            z: vec![0.0, 0.01, 0.02],
            x: x.clone(),
            central: true,
        };
        let t = s.scaled(k, 100.0, 400.0, 0.02, 0.01);
        assert_eq!(t.z, vec![0.0, 0.005, 0.01]);
        for (p, q) in s.x.chunks_exact(nv).zip(t.x.chunks_exact(nv)) {
            assert!((q[C_U] - 2.0 * p[C_U]).abs() < 1e-12);
            assert!((q[C_V] - 4.0 * p[C_V]).abs() < 1e-12);
            assert!((q[C_L] - 16.0 * p[C_L]).abs() < 1e-12);
            for v in 0..nv {
                if v != C_U && v != C_V && v != C_L {
                    assert_eq!(q[v], p[v]);
                }
            }
        }
        let back = t.scaled(k, 400.0, 100.0, 0.01, 0.02);
        for (a, b) in back.x.iter().zip(&x) {
            assert!((a - b).abs() < 1e-12 * b.abs());
        }
        assert!(back.central);
    }
}
